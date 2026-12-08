#!/usr/bin/env perl
#builds from a contig file several stats to seperate contigs into single species
#$subparts =~ a=gene abundance g=GC e=essential k=kmer m=metabat s=microsats
#./separateContigs.pl /g/scb/bork/hildebra/SNP/GNMass/alien-11-374-0/
use warnings;
use strict;
#use Scalar::Util qw(looks_like_number);
use Getopt::Long qw( GetOptions );
use File::Path qw(make_path remove_tree);
use File::Spec;
use Fcntl qw(:flock);
use Mods::GenoMetaAss qw(systemW is_integer reverse_complement_IUPAC gzipopen fileGZs fileGZe contig_stats_coverage_complete);
use Mods::IO_Tamoc_progs qw(getProgPaths bgzfCmd bgzfFilesCmd);
use Mods::phyloTools qw( getE100);
use Mods::SampleCompletion qw(invalidate_sample_completion);
use Mods::MarkerGenes qw(gtdb_markers_status fmg_markers_complete fmg_write_stone);


sub readFasta;
sub geneAbundance; sub runMaxBin;
sub findMicrSat;


my $inD =  "";#$ARGV[0];
my $assD = "";#$ARGV[1];
my $subparts = "";#$ARGV[2];
my $readLength = 150;#$ARGV[3]; #primary read length
my $readLengthSup = 9000; # support reads length, eg PacBio would be ~9000
my $tmpD = "";#$inD."/tmp/";$tmpD =~ s/\$/\\\$/g;$tmpD = $ARGV[4] if (@ARGV > 4);#die "$tmpD\n";
my $Nthreads = 1; #$Nthreads = $ARGV[5] if (@ARGV > 5);
my $SmplNm = "";

GetOptions(
	"threads=i" => \$Nthreads,
	"inD=s" => \$inD,
	"assD=s" => \$assD,
	"tmpD=s" => \$tmpD,
	"subparts=s" => \$subparts,
	"readLength=i" => \$readLength,
	"readLengthSup=i" => \$readLengthSup,
	"smplID=s" => \$SmplNm,
	
) or die "Invalid separateContigs.pl options\n";
die "Unexpected positional arguments: @ARGV\n" if @ARGV;
$| = 1; #job logs show each step when it starts (e.g. waiting for the assembly lock)
die "-inD, -assD, -subparts and -smplID are required\n"
	unless length($inD) && length($assD) && length($subparts) && length($SmplNm);
die "-threads must be a positive integer\n" unless $Nthreads > 0;
$inD =~ s{[\\/]+$}{};
$assD =~ s{[\\/]+$}{};
invalidate_sample_completion($inD);
$inD .= "/";
$assD .= "/";
my $tmpRoot = length($tmpD) ? $tmpD : File::Spec->catdir($inD, 'tmp');
die "Refusing unsafe temporary root '$tmpRoot'\n"
	if $tmpRoot eq '/' || $tmpRoot =~ /^\s*\.\.?\s*$/;
make_path($tmpRoot) unless -d $tmpRoot;
$tmpD = File::Spec->catdir($tmpRoot, "separateContigs.$$");
remove_tree($tmpD) if -e $tmpD;
make_path($tmpD);

my $rdCovBin =getProgPaths("readCov");
my $pigzBin = getProgPaths("pigz");

my $inScaffs = "$assD/scaffolds.fasta.filt";
my $proteinsAA = "$assD/genePred/proteins.shrtHD.faa";
my $genesNT = "$assD/genePred/genes.shrtHD.fna";
my $genesGFF = "$assD/genePred/genes.gff";
my $genesAA = "$assD/genePred/proteins.shrtHD.faa";
my $rawINPUTf = $inD."input.txt";
my $outDab = $inD."/assemblies/metag/ContigStats/";
my $outD = $assD."/ContigStats/";
my $cmd = "";
my $cleanUp = 0;#1=do overwrite
if ($cleanUp){
	system "rm -r $outD";
}
system "mkdir -p $outD" unless (-d $outD);
system "mkdir -p $outDab" unless (-d $outDab);


#gzipped prot/gene files need to be unzipped for hmms etc
my $unzpped=0;

if ($subparts =~ m/[GgFE4]/){
	$proteinsAA .= ".gz" if (-e "$proteinsAA.gz" && !-e $proteinsAA);
	$genesNT .= ".gz" if (-e "$genesNT.gz" && !-e $genesNT);

	if ($proteinsAA =~ m/\.gz$/){
		my $newAA = "$tmpD/protsAA.faa"; $unzpped=1;
		my $cmd = "$pigzBin -d -p $Nthreads -c $proteinsAA > $newAA;";
		systemW $cmd;
		$proteinsAA = $newAA;
	}
	if ($genesNT =~ m/\.gz$/){
		my $newNT = "$tmpD/genesNT.fna"; $unzpped=1;
		my $cmd = "$pigzBin -d -p $Nthreads -c $genesNT > $newNT;";
		systemW $cmd;
		$genesNT = $newNT;
	}
}
$genesGFF .= ".gz" if (-e "$genesGFF.gz" && !-e $genesGFF);
if ($genesGFF =~ m/\.gz$/){
	my $newGFF = "$tmpD/genes.gff"; $unzpped=1;
	my $cmd = "$pigzBin -d -p $Nthreads -c $genesGFF > $newGFF;";
	systemW $cmd;
	$genesGFF = $newGFF;
}




#coverage (a) needs the reads mapped onto the assembly; the assembly-level parts do not
#(-mapReadsOntoAssembly 0 still needs the marker genes)
die "Mapping is not done yet (or not copied)\n" if ($subparts =~ m/a/ && !-e "$inD/mapping/done.sto");
#my $SmplNm = `cat $inD/mapping/done.sto`;
#$SmplNm =~ s/-smd.bam\n?//;
#my $inBAM = $inD."mapping/$SmplNm-smd.bam";
#die "$coverage\n";
#system "cp $inScaffs $outD";
######################### ini calcs
#$cmd = "";
#$cmd .= "cut -f1 -d \" \" $proteinsAA > $proteinsAA.shrtHD.faa\n" unless (-e "$proteins.shrtHD.faa");
#$cmd .= "cut -f1 -d \" \" $genesNT > $genesNT.shrtHD.fna\n" unless (-e "$genesNT.shrtHD.fna");
#systemW $cmd unless ($cmd eq "");
###############################   Coverage per gene  ###############################



if ($subparts =~ m/a/){
	my $primaryCoverage = $inD."mapping/$SmplNm-smd.bam.coverage";
	my $supportCoverage = $inD."mapping/$SmplNm.sup-smd.bam.coverage";
	my $anyCoverageAvailable =
		fileGZe($primaryCoverage)
		|| fileGZe($supportCoverage)
		|| contig_stats_coverage_complete($outDab, "Coverage")
		|| contig_stats_coverage_complete($outDab, "Cov.sup");
	die "Could not find primary or supplementary coverage for $SmplNm in $inD/mapping\n"
		unless $anyCoverageAvailable;

	geneAbundance($inD,0,$readLength) ;
	geneAbundance($inD,1,$readLengthSup);
}
#print "$covSup\n";

# The parts below write the assembly's shared ContigStats/. Several members of an
# assembly group can run this script at the same time (reruns, consensus SNP calling),
# so they take turns; each part checks under the lock whether it is already done.
my $assemblyLock;
if ($subparts =~ m/[gGFEk4s]/) {
	my $lockF = "$outD/assemblyParts.lock";
	open $assemblyLock, '>>', $lockF or die "Cannot open $lockF: $!\n";
	unless (flock($assemblyLock, LOCK_EX | LOCK_NB)) {
		print "Waiting for another ContigStats job that writes $outD\n";
		flock($assemblyLock, LOCK_EX) or die "Cannot lock $lockF: $!\n";
	}
}

###############################   GC content  ###############################
if ((!-e "$outD/scaff.GC.gz" || !-e "$outD/scaff.pergene.GC.gz"|| !-e "$outD/scaff.pergene.GC3.gz") && $subparts =~ m/g/){
	if (-s "$outD/scaff.GC" && -s "$outD/scaff.pergene.GC" && -s "$outD/scaff.pergene.GC3"){
		systemW bgzfFilesCmd($Nthreads, "$outD/scaff.*");
	} else {
		print "Analyzing GC content\n";
		my $GCP = getProgPaths("calcGC_scr");
		systemW "$GCP $inScaffs $outD/scaff.GC";
		systemW "$GCP $genesNT $outD/scaff.pergene.GC $genesGFF"; 
		systemW bgzfFilesCmd($Nthreads, "$outD/scaff.*");
		#systemW $cmd."\n";
	}
	
} elsif ($subparts =~ m/g/) {
	print "GC content already calculated\n";
}
###############################   essential GTDB proteins  ###############################
my $oDess = "$outD/ess100genes/";my $outDFMG = "$outD/FMG/"; my $outDGTDB = "$outD/GTDBmg/";
if ($subparts =~ m/G/){ #GTDB bac120/ar53 markers
	# complete only with the provenance stone of the current extractor and marker HMMs;
	# tables of the former extract_gtdb_mg.py or of another GTDB release are made again
	my ($state, $why) = gtdb_markers_status($outDGTDB);
	if ($state eq 'current') {
		print "GTDB marker genes already extracted: $why\n";
	} else {
		print "Extracting GTDB marker genes" . ($state eq 'stale' ? " again: $why" : "") . "\n";
		remove_tree($outDGTDB) if -e $outDGTDB;
		make_path($outDGTDB);
		my $GTDBmgScr = getProgPaths("GTDBmg_scr");
		$cmd = "$GTDBmgScr -threads $Nthreads -aa $proteinsAA -o $outDGTDB -tmp $tmpD\n";
		print $cmd;
		systemW $cmd;
		($state, $why) = gtdb_markers_status($outDGTDB);
		die "GTDB marker extraction did not complete in $outDGTDB: $why\n" unless $state eq 'current';
	}
} else {
	print "No GTDB core genes requested\n";
}


	###############################   fetchMG  ###############################
if ( $subparts =~ m/F/ && !fmg_markers_complete($outDFMG)){
	my $FMGd = getProgPaths("FMGdir");#"/g/bork5/hildebra/bin/fetchMG/";
	my $FMGrwkScr = getProgPaths("FMGrwk_scr");
	remove_tree($outDFMG) if -e $outDFMG;
	make_path($outDFMG);
	if (!fastaHasSequence($proteinsAA)) {
		# no predicted proteins, so no marker genes: an empty table is the result
		print "No predicted proteins in $proteinsAA: empty FetchMG table\n";
		open my $emptyFMG, '>', "$outDFMG/FMGids.txt" or die "Cannot write $outDFMG/FMGids.txt: $!\n";
		close $emptyFMG;
	} else {
		print "Searching for fetch MG core proteins in predicted genes..    ";
		$cmd = "perl $FMGd/fetchMG.pl -m extraction -o $outDFMG -l $FMGd/lib -t $Nthreads -d $genesNT $proteinsAA"; # -x $FMGd/bin  -b $FMGd/lib/MG_BitScoreCutoffs.uncalibrated.txt
		$cmd .= "; $FMGrwkScr $outDFMG";
		systemW $cmd;
		system "rm  -rf $assD/genePred/*.cidx $outDFMG/COG0* $outDFMG/temp $outDFMG/hmmResults";
	}
	die "fetchMG completed without producing $outDFMG/FMGids.txt\n"
		unless -e "$outDFMG/FMGids.txt";
	# an assembly without marker genes leaves FMGids.txt empty: the stone marks it complete
	fmg_write_stone($outDFMG);
} elsif ($subparts !~ m/F/) {
	print "No FetchMG essential proteins requested\n";
} else {
	print "FetchMG essential proteins already exists: $outDFMG/FMGids.txt\n";
}

	############################### essential 100 proteins ###############################
if ( $subparts =~ m/E/ && !-e "$oDess/e100split.sto"){
	getE100($oDess,$proteinsAA,$genesNT,$Nthreads);
	sleep (3);
	systemW("touch $oDess/e100split.sto;");
	#required for maxbin
	#rm $oDess/assembly.hmm*");
	#die ($protIDs[0]."\n");

	print "Done\n";
}

###############################   growth prediction of sample  ###############################
if ($subparts =~ m/g/){
	#currently deactivated..
	#my $growthBin =getProgPaths("growthP");
	#systemW("cat $oDess/*.fna >$oDess/alle100.fna") unless (-e "$oDess/alle100.fna");
	#$cmd = "$growthBin -f $oDess/alle100.fna -g $genesNT -c 0 -T $Nthreads -m";
}

###############################   kmer content  ###############################
#print $cmd."\n";
if (!-s "$outD/scaff.4kmer.gz" && $subparts =~ m/k/){
	print "Analyzing kmer content\n";
	my $KCPbin = getProgPaths("kmerFreqs");#"perl /g/bork5/hildebra/bin/multi-metagenome-master/R.data.generation/calc.kmerfreq.pl";
	systemW "$KCPbin -i $inScaffs -m 100 -o $outD/scaff.4kmer";
	systemW bgzfCmd($Nthreads)." $outD/scaff.4kmer";
}
if (!-s "$outD/scaff.pergene.4kmer.gz" && $subparts =~ m/4/){
	my $KCPbin = getProgPaths("kmerFreqs");#"perl /g/bork5/hildebra/bin/multi-metagenome-master/R.data.generation/calc.kmerfreq.pl";
	systemW "$KCPbin -i $genesNT -m 100 -o $outD/scaff.pergene.4kmer";
	systemW bgzfCmd($Nthreads)." $outD/scaff.pergene.4kmer\n";
}
if (!-s "$outD/scaff.pergene.4kmer.pm5.gz" && $subparts =~ m/4/){
	my $KperGenes = getProgPaths("kmerGeneWin");
	systemW "$KperGenes $outD/scaff.pergene.4kmer.gz 5\n";
}
sleep(1);
###############################   binning  ###############################
if ($subparts =~ m/s/ && (!-e "$outD/microsat.txt" || !-s "$outD/microsat.txt")){
	findMicrSat($inScaffs,"$outD/microsat.txt");
}
close($assemblyLock) if ($assemblyLock);

remove_tree($tmpD);

print "all done\n";
exit(0);

sub fastaHasSequence {
	my ($fasta) = @_;
	return 0 unless -s $fasta;
	my ($fh) = gzipopen($fasta, "protein FASTA", 1, 0);
	my $found = 0;
	while (my $line = <$fh>) {
		if ($line =~ /^>/) { $found = 1; last; }
	}
	close $fh;
	return $found;
}

sub findMicrSat{
	my ($scaffs,$rep) = @_;
	my $mrepsB = getProgPaths("mreps");#"/g/bork3/home/hildebra/bin/mreps/./mreps";
	#through a temporary file: an interrupted search must not leave a partial table
	my $cmd = "$mrepsB -fasta -minperiod 2 -maxperiod 13 -maxsize 200 $scaffs > $rep.tmp.$$ && mv $rep.tmp.$$ $rep\n";
	#die $cmd;
	print "Searching for microsattelites..";
	systemW $cmd;
	print "Done\n";
}



sub runMaxBin {
	print "Running MaxBin..\n";
	my $maxBin = getProgPaths("maxBin");#"perl /g/bork5/hildebra/bin/MaxBin-1.4.2/run_MaxBin.pl";
	my $rwkMB = getProgPaths("maxBinFrmt");# "perl /g/bork3/home/hildebra/dev/Perl/reAssemble2Spec/secScripts/maxBin_rewrk.pl";
	my $covCtgs = "$outDab/Coverage.median.percontig";
	my $essHMM = "$outD/ess100genes/assembly.hmm.orfs.txt";
	my $outF = "MB";
	my $outD2 = $inD."Binning/MaxBin/";

	print "Binning contigs with MaxBin\n";
	system ("mkdir -p $outD2");

	my $cmd  = "$maxBin -contig $inScaffs -out $outD2/$outF -abund $covCtgs -thread $Nthreads -HMM $essHMM -AA $genesAA -min_contig_length 400\n";
	$cmd .= "$rwkMB $outD2 $outF";
	system $cmd;
}

sub calcGeneCov($ $ $){
	my ($arr,$hr,$curChr) = @_;
	#print "geneCov\n";
	my %gff = %{$hr}; my $retStr = "";
	my @cov = @{$arr};
	my $cnt=1;
	unless (exists($gff{$curChr})){
		print "$curChr chromosome doesn't exist\n" ;
		return "";
	}
	foreach my $ge (keys %{$gff{$curChr}} ){
		my $st = $gff{$curChr}{$ge}{start}; my $en = $gff{$curChr}{$ge}{stop};
		if ($en > @cov){print "$en in $curChr ".@cov."\n";}
		my $gcov = 0; for ($st .. $en){ $gcov += $cov[$_];}
		$gcov /= ($en-$st);
		#die $gcov."\n";
		$retStr .= $curChr."_$cnt\t$gcov\n";
		$cnt++;
	}
	#die();
	return $retStr;
}

sub geneAbundance{
	my ($inD, $isSupport, $readL) = @_;
	
	my $oPrefix = "Coverage";
	my $inF = $inD."mapping/$SmplNm-smd.bam.coverage";
	if ($isSupport){
		$inF = $inD."mapping/$SmplNm.sup-smd.bam.coverage";
		$oPrefix = "Cov.sup";
	}
	if (contig_stats_coverage_complete($outDab, $oPrefix)){
		print "$oPrefix coverage was already calculated in $outDab\n";
		return;
	}
	if (!fileGZe($inF)){
		my $kind = $isSupport ? "supplementary" : "primary";
		print "No $kind-read coverage found for $SmplNm, skipping $kind coverage\n";
		return;
	}
	my $kind = $isSupport ? "supplementary" : "primary";
	die "$kind read length must be a positive integer\n" unless $readL > 0;
	print "prefi: $oPrefix $isSupport\n";
	#die "$inF\n";
	#my $hr = readGFF($inD."assemblies/metag/genePred/genes.gff");
	my $outF = $inF . ".pergene"; 	my $outF2 = $inF . ".percontig";	
	my $outF3 = $inF . ".window";	my $outF4 = $inF . ".geneStats";
	my $outF5 = $inF . ".count_pergene"; my $outF6 = $inF . ".median.pergene";
	my $outF7 = $inF . ".median.percontig";
	my $fileEnd2 = "";
	my $outFfin = $outDab . "$oPrefix.pergene$fileEnd2"; 	my $outF2fin = $outDab . "$oPrefix.percontig$fileEnd2";	
	my $outF3fin = $outDab . "$oPrefix.window$fileEnd2";	my $outF4fin = $outDab . "GeneStats.txt";	
	my $outF5fin = $outDab . "$oPrefix.count_pergene$fileEnd2";	my $outF6fin = $outDab . "$oPrefix.median.pergene$fileEnd2";
	my $outF7fin = $outDab . "$oPrefix.median.percontig$fileEnd2";	
	my $stone = "$outDab/$oPrefix.stone";
	#print $stone."\n\n";
	my $inFG = $inF.".gz";
	my $assemblyPointer = "$inD/assemblies/metag/assembly.txt";
	unless (-e $assemblyPointer){
		open(my $assemblyFH, ">", $assemblyPointer)
			or die "Could not write $assemblyPointer: $!\n";
		print {$assemblyFH} "$assD\n";
		close($assemblyFH)
			or die "Could not close $assemblyPointer: $!\n";
	}
	print "Calculating coverage of assemblies..\n";
	my $clnCmd = "";
	if (!-e $inFG && -s $inF){systemW bgzfCmd($Nthreads)." $inF";}
	if (-e $inFG && !-s $inF){system "rm -f $inF";}
	
	#no longer needed, rdCov can also read in .gz 
	#if (-e $inFG && !-e $inF){systemW("gunzip -c $inFG > $inF"); $clnCmd .= "rm -f $inF\n";
	#} elsif (-e $inF && !-e $inFG){$clnCmd .= "$pigzBin -p $Nthreads $inF\n";}
	
	#open I,"<$inF" or die "Can't open $inF\n";	open O,">$outF" or die "Can't open output $outF\n";	open O2,">$outF2" or die "Can't open output $outF2\n";
	#1st delinearize	my $curChr = ""; my $cont=1; my $fresh = 1; my $expLength = 0;	my @chrCov=();	my $start = time; my $ctgCnt = 0; my $ccov = 0; #contig coverage
	#while (my $line = <I>){		chomp $line; 		my @spl = split(/\t/,$line);		my $chr = $spl[0];		if ($curChr ne $chr ){			unless  ($curChr eq ""){				#print "1";				$curChr =~ m/_length_(\d+)_/;				#if (length(@chrCov)<= $1){@chrCov = (@chrCov,(0)x($1-@chrCov+1)); }								#for (0 .. (@chrCov-1)){ $ccov += $chrCov[$_];} $ccov /= (@chrCov-1);				print O2 "$curChr\t$ccov\n"; $ccov = 0;				#print @chrCov." @chrCov $1\n";				#next if ($1 < 500); #because no gene calls on these				print O calcGeneCov(\@chrCov,$hr,$curChr);				$ctgCnt++;				if ($ctgCnt == 500){					my $duration2 = time - $start;					die "Time for 500 : ". $duration2." s\n";				}			}			#die $outF."\n";			$curChr = $chr;  $fresh = 1;			$curChr =~ m/_length_(\d+)_/;			$expLength = $1; @chrCov = ((0)x($expLength+1));			#my @test = (int($spl[1])..(int($spl[2])-1)); print "@test X $spl[3]\n";		}		#print $spl[3]."\n";		#if ($fresh){$fresh = 0;	if ($spl[1] != 0){@chrCov = (@chrCov,(0)x($spl[1]));}}
		#@chrCov = push(@chrCov,($spl[3])x($spl[2]-$spl[1]));		my $fill = $spl[3];		#$ccov += $spl[3] * ($spl[2] - $spl[1]-1);		foreach ($spl[1] .. ($spl[2]-1)){ $chrCov[$_] = $fill }		#if (!is_integer($spl[2])){die $spl[2]."  2 \n";}		#if (!is_integer($spl[1])){die $spl[1]."  1 \n";}		#if (!is_integer($spl[3])){die $spl[3]."  3 \n";}		#$chrCov[$spl[1]..$spl[2]-1] = $spl[3];		#$chrCov[11..22] = int($spl[3]);				#die @chrCov." @chrCov\n" if ($spl[3] == 6);	}
	#close I; close O; close O2;
	#my $duration = time - $start;
	#print "Gene abundances calculated in $duration s\n";
	#die ("$clnCmd");
	
	#print "$rdCovBin $inF $assD/genePred/genes.gff $readLength";
	my $cmd = "rm -f ${inFG}.*;$rdCovBin $inFG $genesGFF $readL;\n";
	#die $cmd;
	systemW $cmd;
	#$cmd .= "gzip -f $outF $outF2 $outF3\nmv $outF.gz $outFfin\n mv $outF2.gz $outF2fin\nmv $outF3.gz $outF3fin\n";
	
	$cmd = "rm -f ${inFG}.*.gz;\n".bgzfFilesCmd($Nthreads, $outF, $outF2, $outF3, $outF4, $outF5, $outF6, $outF7); $fileEnd2 = ".gz";
	systemW $cmd;
	
	$cmd =  "mv $outF$fileEnd2 $outFfin$fileEnd2\nmv $outF2$fileEnd2 $outF2fin$fileEnd2\nmv $outF3$fileEnd2 $outF3fin$fileEnd2\nmv $outF4$fileEnd2 $outF4fin$fileEnd2\nmv $outF5$fileEnd2 $outF5fin$fileEnd2\n";
	$cmd .= "mv $outF6$fileEnd2 $outF6fin$fileEnd2\nmv $outF7$fileEnd2 $outF7fin$fileEnd2\n";
	#die $cmd;
	systemW $cmd;
	
	#die $cmd."\n";
	#systemW $cmd;
	#print "cont";
	systemW($clnCmd);
	systemW "touch $stone\n";
	#print $stone."\n\n";
	return;
}
