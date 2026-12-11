package Mods::SNP;
use warnings;
use strict;

use Mods::IO_Tamoc_progs qw(getProgPaths bgzfCmd);
use Mods::GenoMetaAss qw( gzipopen systemW filsizeMB readFasta readGFF writeFasta reverse_complement_IUPAC fileGZs fileGZe );
use Mods::Subm qw(qsubSystem emptyQsubOpt qsubSystem2);
use Mods::TamocFunc qw (cram2bsam mappingRetainedBytes);
use Mods::SampleCompletion qw(invalidate_sample_completion);
use File::Glob qw(bsd_glob);
use File::Path qw(make_path);


use Exporter qw(import);
our @EXPORT_OK = qw(SNPconsensus_vcf SVcall_vcf estimateConsensusCores
	$SNP_CALLER_VERSION snpStoneVersion snpCallsOutdated);

# Version of the consensus SNP calls: the reads they use and the caller settings. Raise it with a change after
# which existing calls should be made again. The SNP job writes it into its completion stone, and MATAF4.pl
# calls a sample again whose stone holds an older version or none (-SNPredoOutdated 1, the default).
#  1: MATAF4 4.2.29, with the calls of 4.2.28: discarded alignments taken back (-SNPreadmitFilter),
#     mpileup MAPQ 20, Q13, --count-orphans, no BAQ for short reads (calls before 4.2.29 record no version)
#  2: MATAF4 4.2.34: short reads called with bcftools call -m -A, records without ALT removed: minor alleles
#     reach vcf2fna (0.45), which masks them as N
our $SNP_CALLER_VERSION = 2;

# SNP caller version recorded in a completion stone; 0 if there is none (calls made before MATAF4 4.2.29)
sub snpStoneVersion {
	my ($stone) = @_;
	open my $fh, '<', $stone or return 0;
	my $version = 0;
	while (my $line = <$fh>) {
		if ($line =~ /^SNPcallerVersion\t(\d+)\s*$/) { $version = $1 + 0; last; }
	}
	close $fh;
	return $version;
}

# Why the existing SNP calls of a sample are outdated, or '' if they are not. Each scope is
# {stones => [completion stones], vcf => saved VCF or ''}: a stone with a version older than
# $SNP_CALLER_VERSION, or a saved VCF without any stone (its version is not known), is outdated.
sub snpCallsOutdated {
	my (@scopes) = @_;
	for my $scope (@scopes) {
		my @stones = grep { defined($_) && length($_) && -e $_ } @{$scope->{stones} || []};
		if (@stones) {
			for my $stone (@stones) {
				my $version = snpStoneVersion($stone);
				next if $version >= $SNP_CALLER_VERSION;
				return "$stone records "
					.($version ? "SNP caller version $version" : "no SNP caller version")
					.", the current one is $SNP_CALLER_VERSION";
			}
		} elsif (defined($scope->{vcf}) && length($scope->{vcf}) && fileGZe($scope->{vcf})) {
			return "$scope->{vcf} has no completion stone, so its SNP caller version is not known";
		}
	}
	return '';
}

sub estimateConsensusCores {
	my ($inputSizeMB, $maxCores) = @_;
	$inputSizeMB = 0 unless defined($inputSizeMB) && $inputSizeMB > 0;
	$maxCores = int($maxCores || 1);
	$maxCores = 1 if $maxCores < 1;

	# Tiered scaling gives modest mappings useful parallelism early, then adds
	# workers more gradually for large metagenomes. The final value remains
	# bounded by the user-configured SNP core ceiling.
	my @sizeThresholdsMB = (300, 600, 1024, 2048, 4096, 6144, 8192, 9216, 10240);
	my $cores = 1;
	$cores++ for grep { $inputSizeMB >= $_ } @sizeThresholdsMB;
	$cores = $maxCores if $cores > $maxCores;
	return $cores;
}

sub regionsFromFAI($){
	my ($inF) = @_;
	my @regions;
	open my $faiFH, '<', $inF or die "can't open fai $inF: $!\n";
	while (my $line = <$faiFH>){
		chomp $line;
		my @fields = split /\t/, $line;
		die "invalid FAI record in $inF: $line\n"
			unless @fields >= 2 && length($fields[0])
				&& $fields[1] =~ /^\d+$/ && $fields[1] > 0;
		push @regions, "$fields[0]:1-$fields[1]";
	}
	close $faiFH or die "can't close fai $inF: $!\n";
	return @regions;
}

sub getRegionsBamDepth{
	my ($depthPC, $totalSpl, $maxSNPcores) = @_;
	my (%lengthFor, %depthFor);
	my @contigs;
	my ($totalDepthBases, $totalLength, $allLengthsKnown) = (0, 0, 1);
	my ($depthFH, $status) = gzipopen($depthPC, "contig depth file", 0);
	return ([], []) unless $status && defined $depthFH;
	while (my $line = <$depthFH>){
		chomp $line;
		next if $line =~ /^\s*$/;
		my @fields = split /\t/, $line;
		die "invalid contig-depth record in $depthPC: $line\n"
			unless @fields >= 2 && length($fields[0])
				&& $fields[1] =~ /^\d+(?:\.\d+)?(?:[eE][+-]?\d+)?$/;
		my ($contig, $depth) = @fields[0, 1];
		die "duplicate contig '$contig' in $depthPC\n" if exists $lengthFor{$contig};
		my $length;
		if ($contig =~ /__C\d+_L=(\d+)=/) {
			$length = $1;
		} else {
			$length = 1;
			$allLengthsKnown = 0;
		}
		push @contigs, $contig;
		$lengthFor{$contig} = $length;
		$depthFor{$contig} = 0 + $depth;
		$totalLength += $length;
		$totalDepthBases += $length * $depth;
	}
	close $depthFH or die "can't close contig depth file $depthPC: $!\n";
	# A guessed length can omit or duplicate bases. Let the caller fall back to
	# the authoritative FASTA index when contig names do not encode lengths.
	return ([], []) unless @contigs && $totalLength > 0 && $allLengthsKnown;

	$totalSpl = int($totalSpl || 1);
	$maxSNPcores = int($maxSNPcores || 1);
	$totalSpl = $maxSNPcores if $totalSpl > $maxSNPcores;
	$totalSpl = 1 if $totalSpl < 1 || $totalDepthBases < 1e6;
	if ($totalDepthBases < 5e6) {
		my $cap = int($maxSNPcores / 3) || 1;
		$totalSpl = $cap if $totalSpl > $cap;
	} elsif ($totalDepthBases < 20e6) {
		my $cap = int($maxSNPcores / 2) || 1;
		$totalSpl = $cap if $totalSpl > $cap;
	}

	my $averageDepth = $totalDepthBases / $totalLength;
	my $targetCost = $totalDepthBases > 0 ? $totalDepthBases / $totalSpl : 0;
	my @regions;
	my ($regionIndex, $regionCost) = (0, 0);
	for my $contig (@contigs) {
		my $length = $lengthFor{$contig};
		my $weight = $depthFor{$contig};
		$weight *= 1.2 if $averageDepth > 0 && $depthFor{$contig} > $averageDepth * 0.85;
		$weight *= 0.8 if $averageDepth > 0 && $depthFor{$contig} < $averageDepth * 0.1;
		my $start = 0;
		while ($start < $length) {
			my $take = $length - $start;
			if ($weight > 0 && $regionIndex < $totalSpl - 1) {
				my $remainingCost = $targetCost - $regionCost;
				if ($remainingCost <= 0) {
					$regionIndex++;
					$regionCost = 0;
					next;
				}
				my $capacity = int($remainingCost / $weight);
				$capacity = 1 if $capacity < 1;
				$take = $capacity if $capacity < $take;
			}
			my $stop = $start + $take;
			$regions[$regionIndex] .= "$contig\t$start\t$stop\n";
			$regionCost += $take * $weight;
			$start = $stop;
			if ($regionIndex < $totalSpl - 1 && $targetCost > 0 && $regionCost >= $targetCost) {
				$regionIndex++;
				$regionCost = 0;
			}
		}
	}
	@regions = grep { defined($_) && length($_) } @regions;
	return (\@regions, \@contigs);
}

sub getRegionsBam{
	my ($splitFAsizeL, $refFA, $tmpD) = @_;
	die "reference FASTA is missing or empty: $refFA\n" unless -s $refFA;
	die "SNP region size must be positive\n"
		unless defined($splitFAsizeL) && $splitFAsizeL > 0;
	unless (-s "$refFA.fai") {
		my $smtBin = getProgPaths("samtools");
		systemW "$smtBin faidx $refFA";
	}
	my @indexedRegions = regionsFromFAI("$refFA.fai");
	my (@regions, @contigOrder);
	my ($regionBases, $regionIndex) = (0, 0);
	for my $indexedRegion (@indexedRegions) {
		my ($contig, $length) = $indexedRegion =~ /^(.+):1-(\d+)$/
			or die "invalid indexed region '$indexedRegion' for $refFA\n";
		push @contigOrder, $contig;
		my $start = 0;
		while ($start < $length) {
			my $capacity = $splitFAsizeL - $regionBases;
			my $remaining = $length - $start;
			my $take = $remaining < $capacity ? $remaining : $capacity;
			my $stop = $start + $take;
			$regions[$regionIndex] .= "$contig\t$start\t$stop\n";
			$regionBases += $take;
			$start = $stop;
			if ($regionBases == $splitFAsizeL) {
				$regionIndex++;
				$regionBases = 0;
			}
		}
	}
	return (\@regions, \@contigOrder);
}


sub pileupcall{
	
	my ($tarR,$tag,$SNPIHR,$QSBoptHR,$scrDir,$tmpOut,$myParL,$crAR, $varsOnly) = @_;
	die "SNP pileup mapping is not defined\n"
		unless ref($tarR) eq 'ARRAY' && @{$tarR} && defined($tarR->[0]) && length($tarR->[0]);
	my @curReg = @{$crAR};
	
	#die "@curReg\n";
	my $bcftBin = getProgPaths("bcftools");
	my $refFA = $SNPIHR->{assembly};
	my $tmpdir = $SNPIHR->{nodeTmpD};
	my $smplNm = $SNPIHR->{smpl};
	my $qsubDirE = $SNPIHR->{qsubDir};
	my $runLocalTmp = $SNPIHR->{runLocal};
	my $x = $SNPIHR->{JNUM};
	my $threads = 0;#$SNPIHR->{threads};
	my $run2ctg = $SNPIHR->{run2ctg};
	my $rdep = $SNPIHR->{rdep} ;
	my $normalizeIndel = 1; $normalizeIndel = $SNPIHR->{normIndels} if (exists($SNPIHR->{normIndels})) ;


	my $useFB = 1;	$useFB = 0 if (uc($SNPIHR->{SNPcaller}) eq "MPI");
	my $overwrite = $SNPIHR->{overwrite};

	#basic caller options: reads as the mapping filter (bamFilter.pl, MAPQ 20) and vcf2fna (-minMQ 20) keep them,
	#bases at bcftools' default Q13 (until 4.2.27: MAPQ 30, Q30). --count-orphans: a read whose mate the mapping
	#filter removed counts, as in the depth file vcf2fna reads; without it, such positions had depth but no call
	#and kept the assembly base (simulated strains 2-5x: 41 -> 6 consensus errors per 100 kb)
	my $minBQ=13; my $minMQ=20;
	#freebayes std options
	my $frAllOpts= "-u -i -m $minMQ -q $minBQ -C 1 -F 0.1 -k -X --pooled-continuous --report-monomorphic  --min-repeat-entropy 1 --use-best-n-alleles 2 -G 1 ";
	#bcftools options #-q = map qual -Q = base qual
	# Keep the pipe in uncompressed BCF and request only annotations accepted by
	# current bcftools mpileup. Bias INFO fields are emitted by the caller when
	# applicable and are not valid values for mpileup's --annotate option.
	my $bcfAllOpts = " -Ou --min-BQ $minBQ -d 12000 --threads $threads --min-MQ $minMQ --count-orphans -a FORMAT/DP,FORMAT/AD,FORMAT/ADF,FORMAT/ADR,FORMAT/SP";
	#--skip-indels #--count-orphans -a DP,AD,ADF,ADR,SP
	my $technology = ($tag eq "sup-") ? ($SNPIHR->{SeqTechSuppl} // "") : ($SNPIHR->{SeqTech} // "");
	my $longReads = ($technology eq "ONT" || $technology eq "PB") ? 1 : 0;
	#short reads: multi-allelic caller with every ALT the reads show (-A), so minor alleles and ties reach
	#vcf2fna, which masks them as N (since 4.2.34; simulated strains, vcf2fna 0.45: pure 2-5x 4.90 -> 3.42
	#consensus errors per 100 kb, mixtures at 20x 34.0 -> 19.4). With -m, --variants-only keeps only sites whose
	#genotype is ALT and would drop the minor alleles: records without any ALT are removed with view -e instead.
	#Long reads keep the consensus caller (-c): -m was not tested with their error rates.
	my $bcftCallOpts = $longReads
		? " --ploidy 1 -c -M --threads 0 -Ou ".($varsOnly ? "--variants-only " : "")
		: " --ploidy 1 -m -A -M --threads 0 -Ou ";
	my $callViewOpts = (!$longReads && $varsOnly) ? " -e 'ALT=\".\"'" : "";
	#-B (no BAQ) for short reads, as bcftools' own ont, pacbio-ccs and bgi profiles do: BAQ lowers the base
	#qualities of reads with many mismatches below --min-BQ, so in stretches where the strain differs from the
	#assembly a true SNP got no call and the consensus kept the assembly base (since 4.2.28; simulated strains at
	#10-40x with taken-back alignments: 11.3 -> 4.5 consensus errors per 100 kb, no more false SNPs)
	if ($technology eq "ONT"){$bcfAllOpts.=" -X ont ";
	} elsif ($technology eq "PB"){$bcfAllOpts.=" -X pacbio-ccs ";
	} else{$bcfAllOpts.=" -X illumina -B ";}
	
	my $cmd = "";  
	my $locXtrCmd = ""; $locXtrCmd = " &\npids+=(\$!)" if ($runLocalTmp);
	#my $tag = "primary";
	#
	#$cmd .= "mkdir -p $tmpdir\n";
	my $cmdAll2 = "";
	$cmdAll2 .= "echo \"Processing bams - mpileup $tag\"\n";
	$cmdAll2 .= "pids=()\n" if ($runLocalTmp);
	if ($useFB){
		my $frbBin = getProgPaths("freebayes");
		$cmd = "ulimit -s unlimited\n$frbBin -f $refFA  $frAllOpts ";
	} else {
		$cmd = "$bcftBin mpileup --fasta-ref $refFA $bcfAllOpts ";
	}
	my @allDeps2; my @chunkFiles;
	#implement in parallel as too slow in single core mode :/
	my @oldChunks = (
		bsd_glob("$tmpOut.$tag*.vcf.gz"),
		bsd_glob("$tmpOut.$tag*.vcf.gz.csi"),
		bsd_glob("$tmpOut.$tag*.vcf.gz.tbi"),
	);
	unlink @oldChunks if $overwrite && @oldChunks;
	make_path($qsubDirE) unless -d $qsubDirE;
	my $bedJobs = 0;
	for (my $i=0;$i<@curReg;$i++){ #go over regions in bed file, submit a job for each "region"
		#$tar[0] = bam file;  $bedF = bedfile with regions
		next if (!$run2ctg);
		my $cmd2 = $cmd ;
		my $bedF = $qsubDirE."$smplNm.${tag}$i.bed";
		my $chunkFile = "$tmpOut.$tag$i.vcf.gz";
		push @chunkFiles, $chunkFile;
		if (-s $chunkFile && (-s "$chunkFile.csi" || -s "$chunkFile.tbi") && !$overwrite) {
			# The job-time region planner rewrites every chunk's BED; a finished
			# chunk must still remove its own, or the final BED check exits 33.
			if ($run2ctg && $myParL) { $cmdAll2 .= "rm -f $bedF\n"; $bedJobs++; }
			next;
		}
		if ($myParL){
			if (-s $chunkFile && !$overwrite) {
				# A prior run may have completed the expensive call but failed before
				# concat. Repair that restart state by indexing the existing BGZF chunk.
				$cmd2 = "$bcftBin index -f $chunkFile && test -s $chunkFile.csi && rm -f $bedF $locXtrCmd\n";
			} elsif ($useFB){
				$cmd2 .= " -t $bedF $tarR->[0] | $bcftBin view -Oz -o $chunkFile - && test -s $chunkFile && $bcftBin index -f $chunkFile && test -s $chunkFile.csi && rm -f $bedF $locXtrCmd\n";
			}else{
				$cmd2 .= " -R $bedF $tarR->[0] | $bcftBin call $bcftCallOpts | $bcftBin view$callViewOpts -Oz -o $chunkFile - && test -s $chunkFile && $bcftBin index -f $chunkFile && test -s $chunkFile.csi && rm -f $bedF $locXtrCmd\n";
			}
		} else {
			die "incomplete control structure SNP.pm\n";
		}
		$cmdAll2 .= $cmd2."\n" if ($run2ctg);
		if (!$runLocalTmp){
			my ($dep,$qcmd) = qsubSystem($qsubDirE. $SNPIHR->{cmdFileTag} . ".ac$tag.$smplNm.$i.sh",$cmd2,1,"15G","FBC$x.$i",$rdep,"",1,[],$QSBoptHR);
			push (@allDeps2,$dep);
		}
		$bedJobs++;
		#last if ($i == 1000);
	}
	#$bedJobs =1 if ($bedJobs<1);
	$cmdAll2 .= "status=0\nfor pid in \"\${pids[\@]}\"; do if ! wait \"\$pid\"; then status=1; fi; done\ntest \"\$status\" -eq 0\n"
		if ($run2ctg && $runLocalTmp);
	$cmdAll2 .= "\necho \"Finished mpileup $tag\"\n\n";	
	#$cmdAll .= "rm -f $tarR->[0];\n" if ($run2ctg && $tarR->[0] ne "");
	if ($bedJobs ==0){$cmdAll2="";}
	return (\@allDeps2, \@chunkFiles, $cmdAll2);
}

# Clair3 (-SNPcaller CL3): one call over the whole mapping, in the MF4clair3 environment, instead of the
# region chunks of pileupcall. --haploid_sensitive reports every alternative allele Clair3 accepts, minor
# ones included (a 1/1 call needs the allele to dominate the reads), with FORMAT/AD and AF for vcf2fna.
# Returns the same (dependencies, chunk files, command) as pileupcall; the one "chunk" is the Clair3 VCF.
sub clair3call{
	my ($mapping, $tag, $SNPIHR, $tmpOut, $threads) = @_;
	die "Clair3 mapping is not defined\n" unless defined($mapping) && length($mapping);
	my $technology = $tag eq "sup-" ? ($SNPIHR->{SeqTechSuppl} // "") : ($SNPIHR->{SeqTech} // "");
	my ($platform, $modelKey) = $technology eq "ONT" ? ("ont", "clair3ModelONT")
		: $technology eq "PB" ? ("hifi", "clair3ModelPB")
		: ("ilmn", "clair3ModelIll");
	my $model = getProgPaths($modelKey);
	# a model name is a folder of the models the Clair3 package bundles
	$model = "\$CONDA_PREFIX/bin/models/$model" unless $model =~ m{/};
	my $clair3 = getProgPaths("clair3");
	my $qual = $SNPIHR->{minCallQual} // 2;
	$threads = 1 unless defined($threads) && $threads =~ /^\d+$/ && $threads > 0;
	my $chunk = "$tmpOut.${tag}0.vcf.gz";
	my $outDir = "$tmpOut.${tag}clair3";
	if (!$SNPIHR->{overwrite} && -s $chunk && (-s "$chunk.tbi" || -s "$chunk.csi")) {
		return ([], [$chunk], "");
	}
	my $cmd = "echo \"Clair3 calls on $tag$platform reads (model $model)\"\nrm -rf $outDir $chunk $chunk.tbi $chunk.csi\n";
	# a subshell: the MF4clair3 environment must not stay active for bcftools and vcf2fna
	$cmd .= "(\n$clair3 --bam_fn=$mapping --ref_fn=$SNPIHR->{assembly} --threads=$threads --platform=$platform "
		."--model_path=$model --output=$outDir --sample_name=$SNPIHR->{smpl} --include_all_ctgs "
		."--haploid_sensitive --no_phasing_for_fa --qual=$qual\n)\n";
	$cmd .= "test -s $outDir/merge_output.vcf.gz\n"
		."mv $outDir/merge_output.vcf.gz $chunk\nmv $outDir/merge_output.vcf.gz.tbi $chunk.tbi\n"
		."rm -rf $outDir\necho \"Finished Clair3 $tag\"\n\n";
	return ([], [$chunk], $cmd);
}

sub _coverage_file_for_mapping {
	my ($mapping, $label, $allowPendingInputs) = @_;
	my $coverage = $mapping;
	die "$label mapping has an unsupported suffix: $mapping\n"
		unless $coverage =~ s/\.(?:cram|bam)$/\.bam.coverage/;
	return "$coverage.gz" if -s "$coverage.gz";
	return $coverage if -s $coverage;
	# Canonical assembly mappings publish compressed coverage. When the mapping
	# job is an afterok dependency, use that known future path rather than
	# inspecting a file which cannot exist yet.
	return "$coverage.gz" if $allowPendingInputs;
	die "$label coverage is missing for $mapping (expected $coverage or $coverage.gz)\n";
}


sub SNPconsensus_vcf{
	my ($SNPIHR)  = @_;
	die "SNP consensus options must be a hash reference\n" unless ref($SNPIHR) eq 'HASH';
	for my $required (qw(assembly nodeTmpD smpl qsubDir scratch bamcram bpSplit maxCores SNPcaller ofas QSHR)) {
		die "SNP consensus option '$required' is missing\n"
			unless exists($SNPIHR->{$required}) && defined($SNPIHR->{$required}) && length($SNPIHR->{$required});
	}
	invalidate_sample_completion($SNPIHR->{sampleRoot}) if $SNPIHR->{sampleRoot};
	my $smtBin = getProgPaths("samtools");
	my $bcftBin = getProgPaths("bcftools");
	my $vcf2fnaBin = getProgPaths("vcf2fna");
	my $regionPlanner = getProgPaths("consVCF_region_planner");
	my $pigzBin = getProgPaths("pigz");
	# Thresholds (bamFilter.pl syntax) under which alignments the mapping filter discarded are taken back for
	# the consensus: CRAM short-read mappings that keep them QCFAIL-flagged (-retainAllCRAM). Empty or 0: off.
	my $readmitFilter = $SNPIHR->{readmitFilter} // "";
	$readmitFilter =~ s/^\s+|\s+$//g;
	$readmitFilter = "" if $readmitFilter eq "0";
	die "SNP readmitFilter must be bamFilter.pl thresholds (max edit rate, min query coverage, min MAPQ, min end clip): '$readmitFilter'\n"
		if length($readmitFilter) && $readmitFilter !~ /^(?:\d+(?:\.\d*)?|\.\d+)(?:\s+(?:\d+(?:\.\d*)?|\.\d+)){0,3}$/;

	my $memPJob =0;
	#get parameteres
	my $samcores = 12;
	#my %SNPinfo = %{$SNPIHR};
	my $QSBoptHR = $SNPIHR->{QSHR};
	my $immediateSubm = exists($SNPIHR->{immediateSubm}) ? $SNPIHR->{immediateSubm} : 1;
	my $submissionCommands = "";
	my $x = $SNPIHR->{JNUM};
	my $jdep = ""; $jdep = $SNPIHR->{jdeps} if (exists($SNPIHR->{jdeps}));
	my $allowPendingInputs = $SNPIHR->{allowPendingInputs} ? 1 : 0;
	my $smplNm = $SNPIHR->{smpl};
	my $refFA = $SNPIHR->{assembly};
	my $qsubDirE = $SNPIHR->{qsubDir};
	my $scrDir = $SNPIHR->{scratch};
	my $bamcram = $SNPIHR->{bamcram};
	my $splitFAsize = $SNPIHR->{bpSplit};
	my $overwrite = $SNPIHR->{overwrite} ? 1 : 0;
	my $runLocalTmp = $SNPIHR->{runLocal} ? 1 : 0;
	die "SNP consensus requires runLocal mode so preparation, chunks, and finalization share one checked allocation\n"
		unless $runLocalTmp;
	die "pending SNP inputs require scheduler dependencies for immediate submission\n"
		if ($allowPendingInputs && $immediateSubm && $jdep !~ /\S/);
	my $maxSNPcores= int($SNPIHR->{maxCores});
	die "maxCores must be positive\n" unless $maxSNPcores > 0;
	# A sample may have primary reads while this invocation requests only the
	# supplementary consensus. Keep physical read availability separate from
	# the requested SNP product so an already-complete primary call is not rerun.
	my $hasPrimaryRds = exists($SNPIHR->{callConsSNP})
		? ($SNPIHR->{callConsSNP} ? 1 : 0)
		: (exists($SNPIHR->{hasPrimaryRds}) ? ($SNPIHR->{hasPrimaryRds} ? 1 : 0) : 1);
	my $normalizeIndel = 1; $normalizeIndel = $SNPIHR->{normIndels} if (exists($SNPIHR->{normIndels})) ;
	my $onlyNormalize = 0;
	my $useClair3 = uc($SNPIHR->{SNPcaller}) eq "CL3" ? 1 : 0;

	$memPJob = $SNPIHR->{memPJob} || 0;
	my $SNPstone = $SNPIHR->{STOconSNP} // "";
	my $SNPsuppStone = $SNPIHR->{STOconSNPsupp} // "";
	my $minDepth = 0;
	$minDepth =$SNPIHR->{minDepth}  if (exists($SNPIHR->{minDepth} ));
	my $minCallQual = $SNPIHR->{minCallQual} // 20;
	#my $SNPstone = $ofasConsDir."SNP.cons.stone";
	#my $memReq = "20G";
	#my $memReq = $SNPIHR->{memReq};
	my $vcfFile = ""; $vcfFile = $SNPIHR->{vcfFile} if (exists ($SNPIHR->{vcfFile}));
	my $vcfFileS = ""; $vcfFileS = $SNPIHR->{vcfFileSupp} if (exists ($SNPIHR->{vcfFileSupp}));
	my $cmdFTag = $SNPIHR->{cmdFileTag} // "ConsSNP";
	my $actualCores  = $maxSNPcores;
	my $consensusInputMB = 0;
	for my $mappingSet (
		[$hasPrimaryRds, $SNPIHR->{MAR}],
		[length($SNPsuppStone), $SNPIHR->{MARsupp}],
	) {
		next unless $mappingSet->[0] && ref($mappingSet->[1]) eq 'ARRAY';
		for my $mapping (@{$mappingSet->[1]}) {
			next unless defined($mapping) && length($mapping) && -s $mapping;
			my $sizeMB = mappingRetainedBytes($mapping) / (1024 * 1024); #size without discarded alignments
			$consensusInputMB = $sizeMB if $sizeMB > $consensusInputMB;
		}
	}
	if ($consensusInputMB <= 0 && ($SNPIHR->{inputSizeMB} || 0) > 0) {
		$consensusInputMB = $SNPIHR->{inputSizeMB};
	}
	

	my $saveVCF = exists($SNPIHR->{saveVCF}) ? ($SNPIHR->{saveVCF} ? 1 : 0) : 1;
	if ($vcfFile eq ""){
		$saveVCF=0;
		$vcfFile = "$scrDir/$smplNm.fin.vcf.gz"; #switch back to vcf for vcf2fna
		$vcfFileS = "$scrDir/$smplNm.fin-sup.vcf.gz";
	}
	$vcfFile .= ".gz" unless $vcfFile =~ /\.gz$/;
	$vcfFileS .= ".gz" if length($vcfFileS) && $vcfFileS !~ /\.gz$/;
	# caller version of the calls an existing stone marks (or its .stone from before normalization): the new
	# stone keeps it when the job reuses the VCF instead of calling again
	my %recordedCallerVersion;
	for my $stone (grep { length } $SNPstone, $SNPsuppStone) {
		(my $plainStone = $stone) =~ s/\.norm\.stone$/.stone/;
		my ($normVersion, $plainVersion) = (snpStoneVersion($stone), snpStoneVersion($plainStone));
		$recordedCallerVersion{$stone} = $normVersion > $plainVersion ? $normVersion : $plainVersion;
	}
	if ($normalizeIndel && length($SNPstone)){
		my $SNPstone2 = $SNPstone; $SNPstone2 =~ s/\.norm\.stone/\.stone/;
		if (! -e $SNPstone && -e $SNPstone2){#can just do the normalization..
			$onlyNormalize = 1;
			unlink $SNPstone2 or die "can't remove obsolete SNP marker $SNPstone2: $!\n";
			$maxSNPcores=1;
		}
		#die "$onlyNormalize $SNPstone2 $SNPstone\n";
	}	
	


	
	#key change for C++ program vcf2fasta
	my $reportVCFonly=1; #was 0 before


	my $ofasCons = $SNPIHR->{ofas};
	my ($ofasConsDir) = $ofasCons =~ m{^(.*)/[^/]+$};
	die "SNP consensus output must include a directory: $ofasCons\n" unless defined($ofasConsDir) && length($ofasConsDir);
	$ofasConsDir .= "/";
	#$ofasCons .= ".gz" unless ($ofasCons =~ m/\.gz$/); #don't change, needed without..
	my $supportRequested = length($SNPsuppStone) ? 1 : 0;
	my $primaryVcfReady = !$hasPrimaryRds || fileGZe($vcfFile);
	my $supportVcfReady = !$supportRequested || fileGZe($vcfFileS);
	my $runPrimary = $hasPrimaryRds && ($overwrite || !$primaryVcfReady);
	my $runSupport = $supportRequested && ($overwrite || !$supportVcfReady);
	my $run2ctg = $runPrimary || $runSupport;
	my $primaryNormStone = "$vcfFile.norm.ok";
	my $supportNormStone = length($vcfFileS) ? "$vcfFileS.norm.ok" : "";
	my $primaryNormReady = $primaryVcfReady && -e $primaryNormStone
		&& (stat($primaryNormStone))[9] >= (stat($vcfFile))[9];
	my $supportNormReady = $supportVcfReady && length($supportNormStone)
		&& -e $supportNormStone
		&& (stat($supportNormStone))[9] >= (stat($vcfFileS))[9];
	# vcf2fna requires the gene annotation even when it is invoked only to
	# calculate consensus statistics. Resolve the canonical annotation at
	# submission time, but retain its future path while an afterok producer is
	# still pending.
	my $gffF = $SNPIHR->{gffFile} // "";
	die "SNP GFF is required for consensus statistics\n" unless length($gffF);
	if (!-s $gffF && $gffF =~ /\.gz$/) {
		(my $plainGff = $gffF) =~ s/\.gz$//;
		$gffF = $plainGff if -s $plainGff;
	} elsif (!-s $gffF && -s "$gffF.gz") {
		$gffF .= ".gz";
	}
	die "SNP GFF is missing or empty: $gffF\n"
		unless $allowPendingInputs || -s $gffF;
	my $contigDepthF = $SNPIHR->{depthF} // "";
	if ($runPrimary && length($contigDepthF)) {
		if (!-s $contigDepthF && $contigDepthF =~ /\.gz$/) {
			(my $plainDepth = $contigDepthF) =~ s/\.gz$//;
			$contigDepthF = $plainDepth if -s $plainDepth;
		} elsif (!-s $contigDepthF && -s "$contigDepthF.gz") {
			$contigDepthF .= ".gz";
		}
		die "SNP ContigStats depth is missing or empty: $contigDepthF\n"
			unless $allowPendingInputs || -s $contigDepthF;
	}
	if ($overwrite) {
		my @oldScratchVcfs = grep { -f $_ } bsd_glob("$scrDir/$smplNm*.vcf.gz");
		unlink @oldScratchVcfs if @oldScratchVcfs;
	}
	#first all important regions on finalDir
	my @curReg = ("1");
	my $myParL=0;
	if ($splitFAsize>0){$myParL=1;}
	if ($myParL && $run2ctg) {
		my $configuredJobs = int($SNPIHR->{split_jobs} || 0);
		my $runtimeJobs = $configuredJobs > 0
			? $configuredJobs
			: estimateConsensusCores($consensusInputMB, $maxSNPcores);
		$runtimeJobs = $maxSNPcores if ($runtimeJobs > $maxSNPcores);
		$runtimeJobs = 1 if ($runtimeJobs < 1);
		@curReg = (('runtime') x $runtimeJobs);
	}
	if ($runLocalTmp){
		$actualCores = scalar(@curReg);
		$samcores = $actualCores;#$SNPIHR->{split_jobs};
	}
	
	my $rdep=$jdep;
	#prepare files..
	my $cleanCmd = ""; 
	my $xtra = "";
	$xtra .= "echo \"Preparing data\"\n";
	$xtra .= "echo \"Consensus SNP allocation: $actualCores cores (input estimate: "
		.int($consensusInputMB + 0.5)." MB)\"\n";
	$xtra .= "mkdir -p $scrDir;\n";
	#$xtra .= "exit\n"; #DEBUG
	#$xtra .= "cp $refFA $refFA.fai $scrDir;\n";$refFA =~ m/\/([^\/]+$)/;$refFA = "$scrDir/$1";
	#my $preTar = 
	
	#my @tar = ("");$tar[0] = ${$SNPIHR->{MAR}}[0]; #$preTar;
	
	my @tar = $hasPrimaryRds && ref($SNPIHR->{MAR}) eq 'ARRAY' ? ($SNPIHR->{MAR}->[0]) : ();
	my @tarS = $supportRequested && ref($SNPIHR->{MARsupp}) eq 'ARRAY' ? ($SNPIHR->{MARsupp}->[0]) : ();
	my $cmdAll = "";
	my @allDeps2;
	my $tmpOut = "$scrDir/$smplNm.cons.vcf";
	my $tmpOut2 = "$scrDir/$smplNm.X.cons.vcf";
	my ($depthFile, $depthFileS) = ("", "");
	my @snpScopes = (
		{
			name => 'primary', reads_label => 'primary', tag => '',
			requested => $hasPrimaryRds, run => $runPrimary,
			mapping => $tar[0], vcf => $vcfFile, stone => $SNPstone,
			norm_stone => $primaryNormStone, norm_ready => $primaryNormReady,
			tmp_out => $tmpOut, depth_file => \$depthFile, chunks => [],
		},
		{
			name => 'supplementary', reads_label => 'supplemental', tag => 'sup-',
			requested => $supportRequested, run => $runSupport,
			mapping => $tarS[0], vcf => $vcfFileS, stone => $SNPsuppStone,
			norm_stone => $supportNormStone, norm_ready => $supportNormReady,
			tmp_out => $tmpOut2, depth_file => \$depthFileS, chunks => [],
		},
	);
	for my $scope (grep { $_->{requested} } @snpScopes) {
		die "$scope->{name} SNP mapping is missing\n"
			if !defined($scope->{mapping}) || !length($scope->{mapping})
				|| (!$allowPendingInputs && !-s $scope->{mapping});
	}
	# Depth of the reads a VCF was called from: written beside the VCF when discarded alignments were taken
	# back (they are not in the mapping's coverage file); strain_within.pl reads it as well.
	for my $scope (@snpScopes) {
		(my $consDepth = $scope->{vcf} // "") =~ s/\.vcf\.gz$/.depth.gz/;
		$scope->{cons_depth} = ($consDepth ne ($scope->{vcf} // "")) ? $consDepth : "";
		my $technology = $SNPIHR->{$scope->{name} eq 'primary' ? 'SeqTech' : 'SeqTechSuppl'} // "";
		$scope->{readmit} = (length($readmitFilter) && $bamcram eq "cram" && length($scope->{cons_depth})
			&& $technology ne "ONT" && $technology ne "PB") ? 1 : 0;
	}
	die "SNP reference is missing or empty: $refFA\n"
		unless $allowPendingInputs || -s $refFA;
	if ($allowPendingInputs) {
		$xtra .= "test -s $refFA\n";
		$xtra .= "test -s $_->{mapping}\n" for grep { $_->{requested} } @snpScopes;
		$xtra .= "test -s $gffF\n";
		$xtra .= "test -s $contigDepthF\n" if $runPrimary && length($contigDepthF);
	}
	$xtra .= "$smtBin faidx $refFA;\n" unless -s "$refFA.fai";
	#canonical CRAMs also hold discarded alignments (FLAG 0x200/0x400): planner and callers use a scratch copy without them
	for my $scope (grep { $_->{run} } @snpScopes) {
		$scope->{call_mapping} = $bamcram eq "cram" ? "$scrDir/$smplNm.$scope->{tag}retained.cram" : $scope->{mapping};
	}
	if ($myParL && $run2ctg) {
		my $runtimeJobs = scalar(@curReg);
		my $bedPrefix = "$qsubDirE/$smplNm.";
		$xtra .= "rm -f ${bedPrefix}*.bed\n";
		for my $scope (grep { $_->{run} && !$useClair3 } @snpScopes) {
			my $depthArg = $scope->{name} eq 'primary' && length($contigDepthF)
				? " --depth $contigDepthF" : "";
			my $outputPrefix = $bedPrefix.$scope->{tag};
			$scope->{region_cmd} =
				"$regionPlanner --fai $refFA.fai --mapping $scope->{call_mapping}$depthArg "
				."--jobs $runtimeJobs --output-prefix $outputPrefix "
				."--samtools $smtBin --pigz $pigzBin\n";
		}
	}
	
	my $memReqGB = 20; #memory requested overall
	my $bcramSiz = 0; 
	if ($hasPrimaryRds){$bcramSiz = mappingRetainedBytes($tar[0]) / (1024 * 1024);} 
	if (@tarS){my $tmpSI = mappingRetainedBytes($tarS[0]) / (1024 * 1024); $bcramSiz = $tmpSI if ($tmpSI > $bcramSiz);}
	my $refSize = filsizeMB($refFA);
	my @limits = (1500,3500,5500,7500,10000,12000); my @memRperLimit = (15,20,30,40,60,120);
	if ($bamcram eq "bam"){ for (my $i=0;$i<@limits;$i++){$limits[$i] *= 1.7;}} #increase limits for bams..
	for (my $i=0;$i<@limits;$i++){ last if (($bcramSiz+$refSize)<$limits[$i]); $memReqGB = $memRperLimit[$i];}
	$memReqGB = $memPJob if ($memPJob > 0);
	
	
	#die "hasPrimaryRds: $hasPrimaryRds\n";

	for my $scope (grep { $_->{requested} } @snpScopes) {
		# a VCF called now from taken-back alignments gets its own depth file; an existing VCF keeps the
		# depth file it was called with (its own, or else the mapping's coverage)
		my $ownDepth = $scope->{run} ? $scope->{readmit}
			: (length($scope->{cons_depth}) && -s $scope->{cons_depth});
		if ($ownDepth) {
			${$scope->{depth_file}} = $scope->{cons_depth};
			next;
		}
		${$scope->{depth_file}} = _coverage_file_for_mapping(
			$scope->{mapping}, "$scope->{name} SNP", $allowPendingInputs,
		);
		$xtra .= "test -s ${$scope->{depth_file}}\n" if $allowPendingInputs;
	}
	$cmdAll .= $xtra if $run2ctg && !$onlyNormalize;
	$SNPIHR->{run2ctg} = 1;
	$SNPIHR->{rdep} = $rdep;
	for my $scope (grep { $_->{run} } @snpScopes) {
		my $scopeCmd = "echo \"Creating c/bams indexes $scope->{reads_label} reads\"\n";
		$scopeCmd .= "rm -f $scope->{norm_stone}\n"
			if length($scope->{norm_stone});
		my $indexSuffix = $bamcram eq "cram" ? "crai" : "bai";
		$scopeCmd .= "if [ ! -e $scope->{mapping}.$indexSuffix ] "
			."|| [ ! -s $scope->{mapping}.$indexSuffix ]; then "
			."rm -f $scope->{mapping}.$indexSuffix; "
			."$smtBin index -@ $samcores  $scope->{mapping}; fi\n";
		if ($scope->{call_mapping} ne $scope->{mapping} && $scope->{readmit}) {
			# retained alignments plus the discarded (0x200) ones that pass $readmitFilter; duplicates stay out.
			# Only the discarded ones go through bamFilter.pl (as SAM text, on one core); the retained ones stay
			# binary and are merged back by position (since 4.2.30; before, every record went through bamFilter.pl,
			# which set the pace of the step). merge -c -p keeps the read group and @PG IDs of both inputs.
			my $bamFilterBin = getProgPaths("bamFilter_scr");
			my $sam2bed = getProgPaths("samcov2bed");
			my $readmitLog = "$scope->{call_mapping}.readmit.log";
			my $readmitted = "$scope->{call_mapping}.readmitted.bam";
			# the depth file goes beside the VCF, whose directory a sample's first call has not made yet
			my ($consDepthDir) = $scope->{cons_depth} =~ m{^(.+)/[^/]*$};
			$consDepthDir //= "";
			$scopeCmd .= "echo \"Taking back discarded alignments that pass $readmitFilter\"\n"
				."$smtBin view -h -@ $samcores -T $refFA -f 0x200 -F 0x400 $scope->{mapping} "
				."| $bamFilterBin --readmit $readmitFilter 2> $readmitLog "
				."| $smtBin view -1 -@ $samcores -o $readmitted -\n"
				."cat $readmitLog\nrm -f $readmitLog\n"
				."$smtBin view -u -@ $samcores -T $refFA -F 0x600 $scope->{mapping} "
				."| $smtBin merge -c -p -f -@ $samcores --reference $refFA -O cram -o $scope->{call_mapping} - $readmitted\n"
				."rm -f $readmitted\n"
				."$smtBin index -@ $samcores $scope->{call_mapping}\n"
				.(length($consDepthDir) ? "mkdir -p $consDepthDir\n" : "")
				."$smtBin depth --reference $refFA -aa -@ $samcores $scope->{call_mapping} | $sam2bed | "
				.bgzfCmd($samcores)." -c > $scope->{cons_depth}.tmp\n"
				."test -s $scope->{cons_depth}.tmp\nmv -f $scope->{cons_depth}.tmp $scope->{cons_depth}\n";
		} elsif ($scope->{call_mapping} ne $scope->{mapping}) {
			$scopeCmd .= "$smtBin view -@ $samcores -T $refFA -C -F 0x600 -o $scope->{call_mapping} $scope->{mapping}\n"
				."$smtBin index -@ $samcores $scope->{call_mapping}\n";
		}
		# a depth file from an earlier call with taken-back alignments does not belong to this VCF
		$scopeCmd .= "rm -f $scope->{cons_depth}\n" if !$scope->{readmit} && length($scope->{cons_depth});
		$scopeCmd .= $scope->{region_cmd} || "";
		my ($deps, $chunks, $pileCmd) = $useClair3
			? clair3call($scope->{call_mapping}, $scope->{tag}, $SNPIHR, $scope->{tmp_out}, $actualCores)
			: pileupcall(
				[$scope->{call_mapping}], $scope->{tag}, $SNPIHR, $QSBoptHR,
				$scrDir, $scope->{tmp_out}, $myParL, \@curReg, $reportVCFonly,
			);
		push @allDeps2, @{$deps};
		$scope->{chunks} = $chunks;
		$cmdAll .= $scopeCmd.$pileCmd if !$onlyNormalize;
	}
	
	# Every successful chunk removes its own BED file.
	$cmdAll .= "if ls $qsubDirE/$smplNm.*.bed 1> /dev/null 2>&1 ;then echo \"Bed files still present, probably incorrect run\"; exit 33; else echo \"bed files deleted, looks good\"; fi\n\n" if (@curReg);
		

	
	#from here on: merge XX vcf's into one
	if ($myParL && $cmdAll ne ""){
		$cmdAll .= "mkdir -p $ofasConsDir;\n";
		for my $scope (grep { $_->{run} } @snpScopes) {
			my @chunks = @{$scope->{chunks}};
			die "no $scope->{name} VCF chunks were planned\n" unless @chunks;
			$cmdAll .= "$bcftBin concat -a -Oz -o $scope->{vcf} "
				.join(" ", @chunks)."\n";
			my @chunkArtifacts = map { ($_, "$_.csi", "$_.tbi") } @chunks;
			push @chunkArtifacts, $scope->{call_mapping}, "$scope->{call_mapping}.crai" if $scope->{call_mapping} ne $scope->{mapping};
			$cmdAll .= "test -s $scope->{vcf}\nrm -f "
				.join(" ", @chunkArtifacts)."\n";
		}
	}
	
	my $bcfNormOpts = " -O z -f $refFA ";
	my @normalizeScopes = grep {
		$normalizeIndel && $_->{requested}
			&& ($_->{run} || $onlyNormalize || !$_->{norm_ready})
	} @snpScopes;
	if (@normalizeScopes) {
		$cmdAll .= "\necho \"left-normalizing indels\"\n";
		for my $scope (@normalizeScopes) {
			my $vcf = $scope->{vcf};
			my $normStone = $scope->{norm_stone};
			$cmdAll .= "$bcftBin index -f $vcf\n"
				."$bcftBin norm $bcfNormOpts -o $vcf.norm $vcf\n"
				."test -s $vcf.norm\nrm -f $vcf $vcf.csi; "
				."mv $vcf.norm $vcf; touch $normStone\n";
		}
		$cmdAll .= "\necho \"Done normalizing\"\n";
	}
	my $postcmd = "";
	my $vcf2fnaOpt = "";
	my $createFastas = $SNPIHR->{createFastas} ? 1 : 0;
	my $vcf2fnaOuts = $createFastas ? "-oCtg $ofasCons.gz" : "";
	my $createGeneFastas = $createFastas && defined($SNPIHR->{genefna}) && length($SNPIHR->{genefna})
		&& defined($SNPIHR->{genefaa}) && length($SNPIHR->{genefaa});
	if ($createGeneFastas && !fileGZe($SNPIHR->{genefna})){
		$vcf2fnaOuts .= " -oGeneNT $SNPIHR->{genefna} -oGeneAA $SNPIHR->{genefaa} ";
	}
	my $vcf2fnaIns = "-ref $refFA -gff $gffF ";
	
	my @consensusScopes = grep { $_->{requested} } @snpScopes;
	die "SNP consensus requires at least one requested read scope\n"
		unless @consensusScopes;
	my @platforms = map {
		my $technologyKey = $_->{name} eq 'primary' ? 'SeqTech' : 'SeqTechSuppl';
		my $technology = $SNPIHR->{$technologyKey} // '';
		length($technology) ? $technology : 'ill';
	} @consensusScopes;
	# vcf2fna reads -minCallDepth 0 as "no coverage masking" and writes reference bases where no read maps:
	# uncovered positions must be N, so the consensus needs at least one read
	my $vcfMinDepth = $minDepth < 1 ? 1 : $minDepth;
	$vcf2fnaOpt = "-seqPlatform ".join(',', @platforms)
		." -t 1 -minCallDepth ".join(',', map { $vcfMinDepth } @consensusScopes)
		." -minCallQual $minCallQual ";
	$vcf2fnaIns .= "-inVCF ".join(',', map { $_->{vcf} } @consensusScopes)
		." -depthF ".join(',', map { ${$_->{depth_file}} } @consensusScopes)." ";
	if (!$createFastas){
		$postcmd.="\n##In case you want to create consensus fastas, use (uncomment):\n##$vcf2fnaBin $vcf2fnaOpt $vcf2fnaIns $vcf2fnaOuts\n";
		$postcmd.="#create stats only of hypothetical consensus generations:\n$vcf2fnaBin $vcf2fnaOpt $vcf2fnaIns; \n\n"
	} else {
		$postcmd.="\n# Create consensus fastas\n";
		$postcmd.="$vcf2fnaBin $vcf2fnaOpt $vcf2fnaIns $vcf2fnaOuts;\n\n";
	}

	
	
	$postcmd .= "test -s $ofasCons.gz\n" if $createFastas;
	$postcmd .= "test -s $SNPIHR->{genefna}\ntest -s $SNPIHR->{genefaa}\n" if $createGeneFastas;
	$postcmd .= "rm -f $vcfFile.csi $vcfFileS.csi\n";
	$postcmd .= "rm -f $vcfFile $vcfFileS $primaryNormStone $supportNormStone "
		.join(" ", grep { length } map { $_->{cons_depth} } @snpScopes)."\n" if !$saveVCF;
	#} else {
	#	if ($SNPsuppStone ne "" ){die "support reads activated. combined SNP calling only works current with use of the \"-SNPsaveVCF 1\" MATAFILER option. Aborting\n";}
		#$postcmd .= "#DEBUG\ncp $tmpOut.lz4 $ofasConsDir\n\n";
	#	$postcmd .= "zcat `ls $tmpOut.*.gz $sortedFileList`  |   $vcfcnsScr $ofasCons.depStat $minDepth  $minCallQual | $pigzBin -p $samcores -c >$ofasCons.gz ;\n\n"; #$refFA.fai 
	#}
	
	$postcmd .= "\necho \"Finished depthStat\"\n\n";
	$postcmd .= "rm -f $tmpOut.*.vcf.gz $tmpOut2.*.vcf.gz\n";
	#$postcmd .= "$pigzBin -p $samcores $ofasCons;\n";

	$cmdAll .= "\n$postcmd\n" ;#always needs to run, to create seq stats in log file#if ($run2ctg != 0);


	if ($cmdAll ne ""){
		for my $scope (grep { $_->{requested} } @snpScopes) {
			$cmdAll .= "test -s $scope->{vcf}\n" if $saveVCF;
			next unless length($scope->{stone});
			# the stone records the caller version of the calls: the current one if they are made now,
			# else the version of the reused VCF's stone (0: not known)
			my $callerVersion = ($scope->{run} && !$onlyNormalize) ? $SNP_CALLER_VERSION
				: ($recordedCallerVersion{$scope->{stone}} // 0);
			$cmdAll .= "printf 'SNPcallerVersion\\t%s\\n' $callerVersion > $scope->{stone}\n";
		}
	}
	
	#die "$run2ctg\n$cmdAll\n";
	if ($myParL && !$runLocalTmp && $cmdAll ne ""){
		if ( ($overwrite || !-e "$ofasCons")){
			my ($dep,$qcmd) = qsubSystem($qsubDirE."$cmdFTag.cacSNP.sh",$postcmd,1,$memReqGB."G","Cons$x",join(";",@allDeps2),"",$immediateSubm,[],$QSBoptHR);
			$submissionCommands .= $qcmd unless ($immediateSubm);
			$rdep =$dep;
		}
	}
	#die "$cmdAll\n $SNPIHR->{genefna}\n";
	
	if ($runLocalTmp && $cmdAll ne ""){#qsub all together now
		#this is the new way of doing this
		my $tmpS = $QSBoptHR->{tmpSpace};
		$QSBoptHR->{tmpSpace} = 3*$memReqGB; #in GB
		my ($dep,$qcmd) = qsubSystem($qsubDirE."$cmdFTag.oSNPc.sh",$cmdAll,$actualCores,$memReqGB."G","Cons$x",join(";",$jdep,@allDeps2),"",$immediateSubm,[],$QSBoptHR);
		$submissionCommands .= $qcmd unless ($immediateSubm);
		$rdep =$dep;
		$QSBoptHR->{tmpSpace} = $tmpS;
	}
	#$SNPIHR->{intermedVCF} = $oVcfCons;
	$SNPIHR->{cleanCmd} = $cleanCmd;
	#die;
	return wantarray ? ($rdep,$submissionCommands) : $rdep;
}






sub SVcall_vcf{
	my ($SNPIHR) = @_;
	my $allowPendingInputs = $SNPIHR->{allowPendingInputs} ? 1 : 0;
	my $hasPrimary = exists($SNPIHR->{hasPrimaryRds}) ? ($SNPIHR->{hasPrimaryRds} ? 1 : 0) : 1;
	my $callPrimary = $hasPrimary && ($SNPIHR->{callSVs} || 0);
	my $callSupport = $SNPIHR->{callSVsSupp} || 0;
	my $mode = $callPrimary || $callSupport;
	if ($mode ==0 ){return ("");}
	die "primary and supplementary SV callers must use the same mode\n"
		if $callPrimary && $callSupport && $callPrimary != $callSupport;
	
	my $SVcallerFlag = "";
	if ($mode == 1){	$SVcallerFlag = "DL"; #delly
	}elsif ($mode == 2){	$SVcallerFlag = "SN"; #Sniffles2 for long reads, delly for short reads
	}else {die"Invalid callSVs option: $mode\n";}
	my $isLongRead = sub { my $technology = $_[0] // ""; return $technology eq "PB" || $technology eq "ONT"; };
	my $snifflesPrimary = $mode == 2 && $isLongRead->($SNPIHR->{SeqTech});
	my $snifflesSupport = $mode == 2 && $isLongRead->($SNPIHR->{SeqTechSuppl});
	invalidate_sample_completion($SNPIHR->{sampleRoot}) if $SNPIHR->{sampleRoot};
	my $bcftBin = getProgPaths("bcftools");

	
	#my $QSBoptHR = $SNPIHR->{QSHR};
	#my $x = $SNPIHR->{JNUM};
	my $jdep = ""; $jdep = $SNPIHR->{jdeps} if (exists($SNPIHR->{jdeps}));
	my $tmpdir = $SNPIHR->{nodeTmpD}."/SV.$SNPIHR->{smpl}";
	#my $smplNm = $SNPIHR->{smpl};
	my $refFA = $SNPIHR->{assembly};
	#my $qsubDirE = $SNPIHR->{qsubDir};
	#my $scrDir = $SNPIHR->{scratch};
	#my $bamcram = $SNPIHR->{bamcram};
	#my $splitFAsize = $SNPIHR->{bpSplit};
	#my $overwrite = $SNPIHR->{overwrite};
	#my $runLocalTmp = $SNPIHR->{runLocal};
	#my $SVout= $SNPIHR->{vcfSVfile};
	#my $cmdFTag = $SNPIHR->{cmdFileTag};
	my $maxSNPcores= $SNPIHR->{maxCores};
	$maxSNPcores=1 unless ($snifflesPrimary || $snifflesSupport); #delly runs single-threaded
	my $actualCores = $maxSNPcores;
	my $samCores = $maxSNPcores;
	#infer outdir
	my $finalSV = $callPrimary ? $SNPIHR->{vcfSVfile} : $SNPIHR->{vcfSVfileS};
	die "SV output file is not defined\n" unless defined($finalSV) && length($finalSV);
	my $outD = $finalSV;$outD =~ s/\/[^\/]+$/\//;

#path to tmp files
	my $bamTmp = "$tmpdir/$SNPIHR->{smpl}-smd.bam";
	my $tmpVCF = "$tmpdir/SV.$SNPIHR->{smpl}.bcf";
	my $bamTmpS = "";
	my $tmpVCFS = ""; 
	my @tar = $callPrimary && ref($SNPIHR->{MAR}) eq 'ARRAY' ? ($SNPIHR->{MAR}->[0]) : ();
#	$tar[0] = ${$SNPIHR->{MAR}}[0]; #$preTar;
	my @tarS = ();
	if ($callSupport && exists ($SNPIHR->{MARsupp} )){
		$bamTmpS = "$tmpdir/$SNPIHR->{smpl}-smd.suppl.bam";
		$tmpVCFS = "$tmpdir/SV.sup-$SNPIHR->{smpl}.bcf";
		@tarS = @{$SNPIHR->{MARsupp}}[0];
	}
	die "primary SV mapping is missing\n"
		if $callPrimary && (!@tar || (!$allowPendingInputs && !-s $tar[0]));
	die "supplementary SV mapping is missing\n"
		if $callSupport && (!@tarS || (!$allowPendingInputs && !-s $tarS[0]));
	die "SV reference is missing or empty: $refFA\n"
		unless defined($refFA) && ($allowPendingInputs || -s $refFA);
	

	my $smtBin = getProgPaths("samtools");


	my $xtra = "";$xtra .= "echo \"Preparing data\"\n";
	$xtra .= "rm -rf $tmpdir\nmkdir -p $tmpdir;\n";
	if ($allowPendingInputs) {
		$xtra .= "test -s $refFA\n";
		$xtra .= "test -s $tar[0]\n" if $callPrimary;
		$xtra .= "test -s $tarS[0]\n" if $callSupport;
	}
	$xtra .= "$smtBin faidx $refFA;\n" unless (-s "$refFA.fai");
	$xtra .= "echo \"Creating c/bams indexes primary reads\"\n";
	
	# Sniffles2 reads CRAM itself (with the reference); delly gets a BAM
	my $indexCram = sub {
		my ($cram) = @_;
		return "if [ ! -s $cram.crai ]; then rm -f $cram.crai; $smtBin index -@ $samCores $cram; fi\n";
	};
	if ($SNPIHR->{bamcram} eq "cram"){ #create index for bam/cram
		if ($callPrimary && $snifflesPrimary) {
			$xtra .= $indexCram->($tar[0]);
			$bamTmp = $tar[0];
		} elsif ($callPrimary) {
			$xtra .= "#uncramming already stored results..\n" . cram2bsam("$tar[0]",$refFA,$bamTmp,1,$samCores) ."\n" ;
			$xtra .= "$smtBin index -@ $samCores  $bamTmp;\n";
		}
		if (@tarS && $snifflesSupport) {
			$xtra .= $indexCram->($tarS[0]);
			$bamTmpS = $tarS[0];
		} elsif (@tarS ){
			##also consider creating bams for suppl mappings
			$xtra .= "#uncramming supplemental mappings ..\n" . cram2bsam("$tarS[0]",$refFA,$bamTmpS,1,$samCores) ."\n" ;
			$xtra .= "$smtBin index -@ $samCores  $bamTmpS;\n";
		}

	}  else {
		if ($callPrimary) {
			$xtra .= "ln -sf $tar[0] $bamTmp;\n";
			$xtra .= "$smtBin index -@ $samCores  $bamTmp;\n";
		}
		if (@tarS ){
			$xtra .= "ln -s $tarS[0] $bamTmpS;\n";
			$xtra .= "$smtBin index -@ $samCores  $bamTmpS;\n";
		}
	}
	
	
		

	my $cmd = "";
	# Sniffles2: --all-contigs, otherwise it skips every contig shorter than 1 Mb (most of a metagenome);
	# --mosaic with --mosaic-include-germline reports SVs carried by a minority of the reads as well as
	# those of the majority. The .snf file keeps the candidates for a later multi-sample call
	# ("sniffles --input a.snf b.snf ... --vcf multi.vcf"), e.g. across the samples of a time series.
	my $snifflesCmd = sub {
		my ($input, $outBcf, $snf, $label) = @_;
		my $snifflesBin = getProgPaths("sniffles");
		my $vcf = "$tmpdir/$label.sniffles.vcf.gz";
		return "echo \"$label Sniffles2 call\";\n$snifflesBin --input $input --reference $refFA --vcf $vcf --snf $snf "
			."--threads $samCores --sample-id $SNPIHR->{smpl} --all-contigs --mosaic --mosaic-include-germline\n"
			."$bcftBin view -O b -o $outBcf $vcf\ntest -s $outBcf\n";
	};
	my ($snfPrimary, $snfSupport) = ("", "");
	my $dellyCmd = sub {
		my ($technology, $input, $outBcf, $label) = @_;
		my $dellyBin = getProgPaths("delly");
		#delly call -g hg38.fa input.bam > delly.vcf
		my $dmode = $isLongRead->($technology) ? "lr" : "call";
		return "echo \"$label delly2 call\";\n$dellyBin $dmode -g $refFA $input | $bcftBin view -O b -o $outBcf -\ntest -s $outBcf\n";
	};
	if ($callPrimary) {
		if ($snifflesPrimary) {
			$snfPrimary = "$tmpdir/SV.$SNPIHR->{smpl}.snf";
			$cmd .= $snifflesCmd->($bamTmp, $tmpVCF, $snfPrimary, "main");
		} else {
			$cmd .= $dellyCmd->($SNPIHR->{SeqTech}, $bamTmp, $tmpVCF, "main");
		}
	}
	if (@tarS){#suppl mappings..
		if ($snifflesSupport) {
			$snfSupport = "$tmpdir/SV.sup-$SNPIHR->{smpl}.snf";
			$cmd .= $snifflesCmd->($bamTmpS, $tmpVCFS, $snfSupport, "supplemental");
		} else {
			$cmd .= $dellyCmd->($SNPIHR->{SeqTechSuppl}, $bamTmpS, $tmpVCFS, "supplemental");
		}
	}


	#cleanup..
	$cmd .= "if [ ! -d $outD ] ; then mkdir -p $outD; fi\n"; #create final outdir..
	my $finalSnf = sub { my ($bcf) = @_; (my $snf = $bcf) =~ s/\.bcf$//; return "$snf.snf"; };
	$cmd .= "mv $snfPrimary ".$finalSnf->($SNPIHR->{vcfSVfile})."\n" if length($snfPrimary);
	$cmd .= "mv $snfSupport ".$finalSnf->($SNPIHR->{vcfSVfileS})."\n" if length($snfSupport);
	$cmd .= "\n#Finalize by moving to final location\nmv $tmpVCF $SNPIHR->{vcfSVfile}\ntest -s $SNPIHR->{vcfSVfile}\n" if $callPrimary;
	if (@tarS){
		$cmd .= "mv $tmpVCFS $SNPIHR->{vcfSVfileS}\ntest -s $SNPIHR->{vcfSVfileS}\n";
	}
	
	$cmd .= "#cleanup..\nrm -rf $tmpdir\n";
	
	my $cmdAll = $xtra ."\n\n".$cmd;
	#print $cmdAll;

	my $immediateSubm = exists($SNPIHR->{immediateSubm}) ? $SNPIHR->{immediateSubm} : 1;
	die "pending SV inputs require scheduler dependencies for immediate submission\n"
		if ($allowPendingInputs && $immediateSubm && $jdep !~ /\S/);
	my ($dep,$qcmd) = qsubSystem($SNPIHR->{qsubDir} . "$SNPIHR->{cmdFileTag}.SV.sh",$cmdAll,int($actualCores),"20G","SV$SNPIHR->{JNUM}",$jdep,"",$immediateSubm,[],$SNPIHR->{QSHR});
	
	return wantarray ? ($dep, $immediateSubm ? "" : $qcmd) : $dep;
}
