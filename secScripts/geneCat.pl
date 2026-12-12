#!/usr/bin/env perl
#script to create secondary summary stats over MATAFILER runs
#1) creates a gene catalog from predicted genes using cd-hit-est
#2) sums up diamond tables -> moved to helper script "combine_DIA.pl"
#3) makes marker genes to proteins
#4) assigns diamond(FuncAssign) / FOAM to gene finished gene catalog
#usage: ./geneCat.pl [mappingFile] [in/outdir] [numCore] [cdhit-ID]
#ex ./geneCat.pl /g/bork3/home/hildebra/dev/Perl/reAssemble2Spec/maps/soil_ex.map,/g/scb/bork/hildebra/data2/refData/Soil/PNAS_refs/other_soil.map,/g/scb/bork/hildebra/data2/refData/Soil/howe2014/iowa.map,/g/scb/bork/hildebra/data2/Soil_finland/soil_map.txt /g/scb/bork/hildebra/SNP/GCs/SoilCatv3 1 95 /g/bork3/home/hildebra/data/TAMOC/FinSoil/GlbMap/extraGenes_all.fna /g/bork3/home/hildebra/data/TAMOC/FinSoil/GlbMap/extraGenes_all.faa
#faa generation from gene  catalog 
#ex ./geneCat.pl ? /g/bork1/hildebra/SNP/GC/T2_GNM3_ABR protExtract 
#./geneCat.pl ? /g/scb/bork/hildebra/SNP/GNMass2_singl/ 1 95
#./geneCat.pl MGS /g/scb/bork/hildebra/SNP/GCs/  #canopy clustering
#./geneCat.pl FuncAssign /g/scb/bork/hildebra/SNP/GCs/ #FAOM eggNOG assignment of genes
#./geneCat.pl FMG_extr /g/scb/bork/hildebra/SNP/GCs/SimuGC/  #gets FMGs in separate folder
use warnings;
use strict;
use File::Basename;
use File::stat;
use File::Path qw(make_path remove_tree);
use File::Spec;
use Fcntl qw(O_CREAT O_EXCL O_WRONLY);
use Errno qw(EEXIST ENOENT);
use IO::Handle;

use Getopt::Long qw( GetOptions );

use Cwd; use English;
use Mods::FlagReference qw(printFlagHelp helpRequested);
use Mods::GenoMetaAss qw( readFasta ensureFastaIndex fileGZe gzipopen gzipwrite splitFastas clenSplitFastas readMapS systemW readGFF getAssemblPath resolve_path);
use Mods::Subm qw(qsubSystem emptyQsubOpt qsubSystemJobAlive numLiveUserJobs
	submissionDependencyDeferred submissionDependencyFailed);
use Sys::Hostname qw(hostname);
use Mods::IO_Tamoc_progs qw(getProgPaths buildMapperIdx bgzfCmd bgzfFilesCmd);
use Mods::TamocFunc qw(getSpecificDBpaths readTabbed3 checkMF);
use Mods::FuncTools qw(assignFuncPerGene calc_modules vfTabStale bigFuncDB);
use Mods::JobGraph qw(newJobGraph runJobGraph jobGraphReport);
use Digest::MD5 ();
use Mods::geneCat qw(readGeneIdx  readGeneIdxSpl sortFNA attachProteins3 );
use Mods::Binning qw(getBinSubdirName);
use Mods::Checkpoint qw(write_checkpoint checkpoint_valid read_checkpoint);
use Mods::WorkflowResilience qw(
	retry_unlink retry_rename atomic_write_text write_workflow_record read_workflow_record
	preflight_directory preflight_capacity
);
use Mods::CatalogPaths qw(catalog_identity catalog_map_specs_match resolve_catalog_maps write_catalog_maps);
use Mods::FuncTables qw(default_function_table_schemes function_table_scheme_names parse_function_table_list);

sub geneCatFlow;
sub addingSmpls;
sub announceGeneCat; sub printL;
sub mergeClsSam;
sub clusterFNA;
#sub systemW; #system execution (stops this program upon error)
sub protExtract; #extracts proteins seqs for each cluster
sub combineClstr;#rewrites cd-hit cluster names to my gene Idx numbers
sub FOAMassign;
sub geneCatFunc; sub geneCatFunc_emapper;
sub collateGenes; #gets genes from single dirs, sorts into new files, prepares library layout
sub getCanopyDir; sub canopyCluster; #MGS creation
sub krakenTax; #assign tax to each gene via kraken
sub kaijuTax; #assign tax to each gene via kraken
sub specITax;
sub ntMatchGC;
sub clusterSingleStep;

#declared here (not next to the changelog) so -help can report it without
#running the main body; the changelog entry for it is further down this file
our $version = 0.75; #0.75: marker-gene taxonomy (MG_LCA.pl 0.12) searches with vsearch, per-marker LCA cutoffs of the GTDB markers (data/GTDB_LCAcutoffs.txt)
#0.74: -mode KOfam (alias FOAM) and -mode AMRFinder (alias ABR) replace FOAM and Resfams; ACL is mobileOG-db, CZy dbCAN's CAZyDB
#0.73: -SNPcaller CL3 (Clair3) is accepted; Kraken 1 leftovers removed from krakenTax
#0.72: compressed outputs are BGZF (bgzip)
#0.71: forwards -funcTables/-funcTablesModules and the FuncAssign checkpoint to MGS.pl for per-MAG function tables (yoke)
#0.70: -binSpeciesMG defaults to the binner found in the assemblies' Binning/ folders (MGS output in Bin_<binner>/)
#0.69: the node-local eggnog.db copy reserves its disk space first; without it, the shared data dir
#0.68: eggNOG-mapper chunks search, then annotate from a node-local eggnog.db; retried annotations skip the search
#0.67: CD-HIT -M within its job; -ntMatchGC samtools threads beside minimap2
#0.66: FuncAssign DIAMOND --mid-sensitive (mode recorded in .<DB>.params); KGM/NOG chunks 32G
#0.65: marker-gene mmseqs clustering sized to its own job; -ntMatchGC maps with the asm20 preset (no prebuilt .mmi)
#0.64: functional stages supervised until done; OOM-killed jobs resubmitted with more memory
#0.63: smaller catalog chunks for the KEGG/eggNOG diamond searches (-fastaSplitBigDB)
#0.62: eggNOG-mapper v3 (eggNOG 7), VFDB sets in the default -functDB
#0.61: functional annotation robustness, query-or-subject coverage, eggNOG-mapper KOs/modules, VFDB set A/B

sub _print_help {
	#option tables come from docs/flag_reference.md so this list cannot drift
	printFlagHelp(
		script  => "geneCat.pl",
		version => $version,
		usage   => ["geneCat.pl -mode geneCat -map FILE[,FILE...] -GCd DIR [options]",
			"geneCat.pl -mode MODE -GCd DIR [mode options]",
			"geneCat.pl -help | -h | -?"],
		summary => "Build or operate on a MATAFILER gene catalog. Existing catalogs are resumed "
			."by default; -continue 0 deletes and rebuilds the selected catalog after "
			."validating the mapping input.",
	);
}

sub _preview_list {
	my ($values, $limit) = @_;
	$limit = 5 unless defined $limit;
	my @items = @{$values // []};
	my @preview = @items > $limit ? @items[0 .. $limit - 1] : @items;
	my $text = join(", ", @preview);
	$text .= " (+" . (@items - $limit) . " more)" if @items > $limit;
	return $text;
}

if (helpRequested(@ARGV)) {
	_print_help();
	exit 0;
}

sub _read_single_line_file {
	my ($file) = @_;
	open my $fh, '<', $file or die "Cannot open $file: $!\n";
	my $value = <$fh>;
	close $fh or die "Cannot close $file: $!\n";
	die "Expected a path in $file, but the file is empty\n" unless defined $value;
	chomp $value;
	return $value;
}

sub _validate_map_files {
	my ($map_spec) = @_;
	my @files = _map_spec_files($map_spec);
	for my $file (@files) {
		die "Could not find supplied map: $file\n" unless -f $file;
	}
	return @files;
}
sub _map_spec_files {
	my ($map_spec) = @_;
	my @files = split /,\s*|\r?\n/, $map_spec, -1;
	die "No mapping file was specified\n" unless @files;
	for my $file (@files) {
		$file =~ s/^\s+|\s+$//g;
		die "Empty mapping-file entry in: $map_spec\n" unless length $file;
	}
	return @files;
}


sub _count_lines {
	my ($file) = @_;
	open my $fh, '<', $file or die "Cannot open $file: $!\n";
	my $count = 0;
	$count++ while <$fh>;
	close $fh or die "Cannot close $file: $!\n";
	return $count;
}

sub _count_fasta_records {
	my ($file) = @_;
	open my $fh, '<', $file or die "Cannot open $file: $!\n";
	my $count = 0;
	while (my $line = <$fh>) {
		$count++ if $line =~ /^>/;
	}
	close $fh or die "Cannot close $file: $!\n";
	return $count;
}

sub _matrix_sample_count {
	my ($file) = @_;
	my ($fh, $ok) = gzipopen($file, 'gene abundance matrix', 1, 0);
	die "Cannot open gene abundance matrix $file\n" unless $ok && defined $fh;
	my $header = <$fh>;
	# Header-only reads intentionally stop pigz before the matrix body. Its
	# resulting SIGPIPE is not an input failure, so do not require close success.
	close $fh;
	die "Gene abundance matrix is empty: $file\n" unless defined $header;
	chomp $header;
	my @fields = split /\t/, $header, -1;
	pop @fields while @fields && $fields[-1] eq '';
	die "Gene abundance matrix has no feature column: $file\n" unless @fields;
	shift @fields;
	die "Gene abundance matrix has no sample columns: $file\n" unless @fields;
	return scalar @fields;
}

sub _for_each_fasta_record {
	my ($file, $header_separator, $callback) = @_;
	my ($fh, $ok) = gzipopen($file, 'streaming FASTA input', 1, 0);
	die "Cannot open FASTA input $file\n" unless $ok && defined $fh;
	my ($header, $sequence);
	my $records = 0;
	while (my $line = <$fh>) {
		chomp $line;
		if ($line =~ /^>(.*)$/) {
			$callback->($header, $sequence) if defined $header;
			$records++ if defined $header;
			$header = $1;
			$header =~ s/$header_separator.*// if defined $header_separator;
			$sequence = '';
			next;
		}
		die "Sequence data appeared before the first FASTA header in $file\n"
			unless defined $header;
		$sequence .= $line;
	}
	if (defined $header) {
		$callback->($header, $sequence);
		$records++;
	}
	close $fh or die "Cannot close FASTA input $file: $!\n";
	return $records;
}

sub _touch_file {
	my ($file, $cluster_id, $stage, @outputs) = @_;
	write_checkpoint($file,
		parameters => { cluster_id => $cluster_id, stage => $stage },
		outputs => \@outputs,
	);
}

sub _stone_valid {
	my ($file, $cluster_id) = @_;
	return checkpoint_valid($file, parameters => { cluster_id => $cluster_id });
}

sub _shell_quote {
	my ($value) = @_;
	$value = '' unless defined $value;
	$value =~ s/'/'"'"'/g;
	return "'$value'";
}

#binner that MATAF4.pl (-Binner) ran in the assembly phase: its MAGs are in <assembly>/Binning/<MB2|SB|MD|GF|SC>/<sample>
#(one set per assembly group, named after its last sample). Returns the -binSpeciesMG number found in most assembly groups
sub _detect_assembly_binner {
	my ($mapHR, $samplesAR) = @_;
	my %assemblyGroups; my %found;
	foreach my $smpl (@{$samplesAR}) {
		my $entry = $mapHR->{$smpl};
		next unless ref($entry) eq 'HASH';
		next if defined($entry->{ExcludeAssem}) && $entry->{ExcludeAssem} eq "1";
		my $dir = $entry->{wrdir};
		$dir = $entry->{prefix} if !defined($dir) || $dir eq "";
		next if !defined($dir) || $dir eq "" || !-e "$dir/assemblies/metag/assembly.txt";
		my $metaGD = getAssemblPath($dir, "", 0);
		next if $metaGD eq "";
		$assemblyGroups{$metaGD} = 1;
		foreach my $binner (1 .. 5) {
			my $base = "$metaGD/Binning/" . getBinSubdirName($binner) . "/$smpl";
			$found{$binner}{$metaGD} = 1 if -e $base || -e "$base.assStat";
		}
	}
	my $numGroups = scalar(keys %assemblyGroups);
	my @binners = sort { scalar(keys %{$found{$b}}) <=> scalar(keys %{$found{$a}}) || $a <=> $b } keys %found;
	unless (@binners) {
		warn "-binSpeciesMG: no binner output found in the Binning/ folders of $numGroups assembly groups; "
			. "using SemiBin (2). Set -binSpeciesMG to the binner used with MATAF4.pl -Binner\n";
		return 2;
	}
	my $chosen = $binners[0];
	my $hits = scalar(keys %{$found{$chosen}});
	my $summary = join ", ", map { getBinSubdirName($_) . "=" . scalar(keys %{$found{$_}}) } @binners;
	print "-binSpeciesMG: assembly-phase binner " . getBinSubdirName($chosen) . " ($chosen) found in $hits/$numGroups assembly groups; "
		. "MGS output goes to Bin_" . getBinSubdirName($chosen) . "/\n";
	warn "-binSpeciesMG: several binners have outputs (assembly groups: $summary); using "
		. getBinSubdirName($chosen) . ". Set -binSpeciesMG to choose another\n" if @binners > 1;
	warn "-binSpeciesMG: " . ($numGroups - $hits) . " of $numGroups assembly groups have no "
		. getBinSubdirName($chosen) . " binning output\n" if $hits < $numGroups;
	return $chosen;
}

sub _command_option_value {
	my ($command, $option) = @_;
	return unless defined($command) && defined($option) && length($option);

	if ($command =~ /(?:^|\s)\Q$option\E\s+(\x27(?:[^\x27\r\n]|\x27"\x27"\x27)*\x27)/) {
		my $value = $1;
		$value =~ s/^\x27|\x27$//g;
		$value =~ s/\x27"\x27"\x27/\x27/g;
		return $value;
	}
	if ($command =~ /(?:^|\s)\Q$option\E\s+(\S+)/) {
		return $1 unless $1 =~ /^\x27/;
	}
	return;
}

sub _catalog_path_for_compare {
	my ($path) = @_;
	return unless defined($path) && length($path);

	my $absolute = File::Spec->rel2abs($path);
	my $resolved = -e $absolute ? Cwd::abs_path($absolute) : undef;
	my $comparison = defined($resolved) ? $resolved : File::Spec->canonpath($absolute);
	$comparison =~ s{/+$}{} unless $comparison eq File::Spec->rootdir();
	return $comparison;
}

sub _checkpoint_command {
	my ($writer, $stone, $cluster_id, $stage, @outputs) = @_;
	my @args = ('--stone', $stone,
		'--param', "cluster_id=$cluster_id", '--param', "stage=$stage");
	push @args, map { ('--output', $_) } @outputs;
	return $writer . ' ' . join(' ', map { _shell_quote($_) } @args) . "\n";
}

sub _sync_file {
	my ($file) = @_;
	open my $fh, '<', $file or die "Cannot open $file for synchronization: $!\n";
	binmode $fh;
	$fh->sync() or die "Cannot synchronize $file to storage: $!\n";
	close $fh or die "Cannot close $file after synchronization: $!\n";
}

sub _new_gzip_output {
	my ($final_file) = @_;
	my $partial_file = "$final_file.part.gz";
	retry_unlink($partial_file, label => 'remove stale gene-catalog gzip partial')
		if -e $partial_file;
	my $gzip = gzipwrite(
		$partial_file,
		'gene-catalog batch FASTA',
		{ level => 3, threads => 1 },
	);
	return ($gzip, $partial_file);
}

sub _publish_gzip_output {
	my ($gzip, $partial_file, $final_file) = @_;
	close $gzip or die "bgzip failed while writing $partial_file (status $?)\n";
	die "gzip produced an empty file: $partial_file\n" unless -s $partial_file;
	_sync_file($partial_file);
	retry_rename($partial_file, $final_file,
		label => 'publish completed gene-catalog gzip batch');
}

# Appends are serialised with an O_EXCL lock file. The holder refreshes the
# lock's mtime while it copies, so a lock is only "stale" once nothing has
# touched it for _lock_stale_seconds() - i.e. its job was killed. Waiting behind a
# live holder is never an error (the destination grows to many GB, so a queue of
# batches legitimately waits for hours); only a lock that stopped being
# refreshed is broken, after undoing whatever partial append it left behind.
# The lock records the destination size before the first byte was written.
sub _lock_stale_seconds { return $ENV{GENECAT_LOCK_STALE_SECONDS} || 1800; }
sub _lock_heartbeat_seconds { return 30; }

sub _lock_holder_label {
	my ($record) = @_;
	return 'unknown holder' unless $record && %{$record};
	return join(' ', map { defined $record->{$_} ? "$_=$record->{$_}" : () } qw(host pid job));
}

sub _read_append_lock {
	my ($lock_file) = @_;
	open my $in, '<', $lock_file or return {};
	my %record;
	while (my $line = <$in>) {
		chomp $line;
		$record{$1} = $2 if $line =~ /^(\w+)=(.*)$/;
	}
	close $in;
	return \%record;
}

# An append is complete once its marker exists, or (markerless callers) once
# the source it consumed is gone.
sub _append_complete {
	my ($record) = @_;
	return 1 if length($record->{marker} // '') && -e $record->{marker};
	return 0 if length($record->{source} // '') && -e $record->{source};
	return 1;
}

# Returns true when the lock was removed (or vanished), false if another
# waiter is already breaking it or the holder turned out to be alive.
sub _break_stale_append_lock {
	my ($lock_file, $stale_seconds) = @_;
	my $guard = "$lock_file.break";
	my $guard_mtime = (stat $guard)[9];
	unlink $guard if defined($guard_mtime) && time - $guard_mtime > 300;
	my $guard_fh;
	return 0 unless sysopen($guard_fh, $guard, O_CREAT | O_EXCL | O_WRONLY);
	close $guard_fh;
	my $broke = eval {
		my $mtime = (stat $lock_file)[9];
		return 1 unless defined $mtime;
		return 0 if time - $mtime < $stale_seconds; # refreshed, or a new holder took over
		my $record = _read_append_lock($lock_file);
		my $destination = $record->{dest} // '';
		if (length($destination) && defined($record->{size}) && $record->{size} =~ /^\d+$/
				&& -e $destination && !_append_complete($record)) {
			my $size = (-s $destination) || 0;
			if ($size > $record->{size}) {
				truncate($destination, $record->{size})
					or die "Cannot roll back interrupted append to $destination: $!\n";
				warn "Rolled back interrupted append to $destination ("
					. ($size - $record->{size}) . " bytes from "
					. _lock_holder_label($record) . ")\n";
			}
		}
		warn "Removing stale append lock $lock_file left by " . _lock_holder_label($record)
			. " (untouched for " . (time - $mtime) . "s)\n";
		unlink $lock_file or ($! == ENOENT) or die "Cannot remove stale lock $lock_file: $!\n";
		1;
	};
	my $error = $@;
	unlink $guard;
	die $error if $error;
	return $broke;
}

sub _append_file_locked {
	my ($source, $destination, $lock_file, $marker) = @_;
	$marker = '' unless defined $marker;
	my $started = time;
	my $lock_fh;
	my $announced = 0;
	while (!sysopen($lock_fh, $lock_file, O_CREAT | O_EXCL | O_WRONLY)) {
		die "Cannot create lock $lock_file: $!\n" unless $! == EEXIST;
		my $mtime = (stat $lock_file)[9];
		if (defined($mtime) && time - $mtime >= _lock_stale_seconds()) {
			next if _break_stale_append_lock($lock_file, _lock_stale_seconds());
		}
		if (time - $started >= 24 * 3600) {
			my $holder = _lock_holder_label(_read_append_lock($lock_file));
			die "Gave up after 24h waiting for lock $lock_file (held by $holder, still refreshed)\n";
		}
		if (!$announced++ || ($announced % 120) == 0) {
			print "Waiting for append lock $lock_file held by "
				. _lock_holder_label(_read_append_lock($lock_file)) . "\n";
		}
		sleep 5;
	}
	my $destination_size = (-e $destination ? -s $destination : 0) || 0;
	my $host = $ENV{HOSTNAME} || $ENV{HOST} || 'unknown';
	my $job = $ENV{SLURM_JOB_ID} || $ENV{JOB_ID} || $ENV{LSB_JOBID} || '';
	print {$lock_fh} "host=$host\npid=$PROCESS_ID\njob=$job\nsize=$destination_size\n"
		. "dest=$destination\nsource=$source\nmarker=$marker\n"
		or die "Cannot write lock $lock_file: $!\n";
	close $lock_fh or die "Cannot close lock $lock_file: $!\n";

	my $ok = eval {
		_sync_file($source);
		open my $in, '<', $source or die "Cannot open $source: $!\n";
		open my $out, '>>', $destination or die "Cannot open $destination: $!\n";
		binmode $in;
		binmode $out;
		my $buffer;
		my $last_beat = time;
		while (1) {
			my $bytes = read($in, $buffer, 1024 * 1024);
			die "Cannot read $source: $!\n" unless defined $bytes;
			last unless $bytes;
			print {$out} $buffer or die "Cannot append to $destination: $!\n";
			if (time - $last_beat >= _lock_heartbeat_seconds()) {
				utime(undef, undef, $lock_file);
				$last_beat = time;
			}
		}
		close $in or die "Cannot close $source: $!\n";
		$out->flush() or die "Cannot flush $destination: $!\n";
		utime(undef, undef, $lock_file);
		$out->sync() or die "Cannot synchronize $destination to storage: $!\n";
		close $out or die "Cannot close $destination: $!\n";
		if (length $marker) {
			open my $done, '>', $marker or die "Cannot write append marker $marker: $!\n";
			print {$done} "appended\n";
			close $done or die "Cannot close append marker $marker: $!\n";
		}
		1;
	};
	my $error = $@;
	if (!$ok && ((-s $destination) || 0) > $destination_size
			&& !(length($marker) && -e $marker)) {
		# We are alive to see the failure: undo our partial append instead of
		# leaving it for the next holder.
		truncate($destination, $destination_size)
			or warn "Cannot roll back failed append to $destination: $!\n";
	}
	retry_unlink($lock_file, label => 'release gene-catalog append lock');
	die $error unless $ok;
	retry_unlink($source, label => 'remove transferred gene-catalog batch');
}

sub _merge_missed_sample_files {
	my ($dir) = @_;
	opendir my $dh, $dir or die "Cannot open $dir: $!\n";
	my @parts = sort grep { /^Missed_samples\.txt\.\d+$/ && -f "$dir/$_" } readdir $dh;
	closedir $dh or die "Cannot close $dir: $!\n";
	return unless @parts;

	my $destination = "$dir/Missed_samples.txt";
	open my $out, '>', $destination or die "Cannot open $destination: $!\n";
	my %seen;
	for my $part (@parts) {
		my $path = "$dir/$part";
		open my $in, '<', $path or die "Cannot open $path: $!\n";
		while (my $line = <$in>) {
			chomp $line;
			next unless length $line;
			print {$out} "$line\n" or die "Cannot write $destination: $!\n"
				unless $seen{$line}++;
		}
		close $in or die "Cannot close $path: $!\n";
		unlink $path or die "Cannot remove $path: $!\n";
	}
	close $out or die "Cannot close $destination: $!\n";
}

sub _safe_reset_dir {
	my ($dir, $label) = @_;
	my $absolute = File::Spec->rel2abs($dir);
	$absolute =~ s{/+$}{};
	my @parts = grep { length } File::Spec->splitdir($absolute);
	die "Refusing to reset unsafe $label path: $dir\n"
		unless File::Spec->file_name_is_absolute($absolute) && @parts >= 3;
	remove_tree($absolute, {error => \my $errors});
	if (@$errors) {
		my @messages;
		for my $entry (@$errors) {
			my ($path, $message) = %$entry;
			push @messages, "$path: $message";
		}
		die "Failed to reset $label directory $absolute:\n" . join("\n", @messages) . "\n";
	}
	make_path($absolute);
	return "$absolute/";
}

#.1: : FH
#.27: added external genes support
#.28: gene length filter
#.34: switched to explicit arg parsing and minimap2
#.35: submitLocal added
#.36: bugs, bugs and 
#.37: mmseqs DNA clust
#.38: single step clustering 
#.39: MMseq2 updates
#.40: checkM2, semiBin, proGenomes3, FMG & GTDB MG support
#.41: MG framework, LCA for MGs, decluter check reworked, GTDBmg extraction in GC
#.42: split preprocessing in multiple jobs
#.43: deactivate decluter by default, extrAllE100GC.pl parallelized, more LOGandSUB subfolders for greater clarity, highmem cluster submissions
#.44: eggNOGmapper integration
#.45: 1.5.24: -calcSupplCovSmpls and functionality added
#.46: 23.5.24: added foldseek first trial implementation
#.47: small debugs to fix foldseek integration
#.48: 28.7.24: bugfix for resuming checkpointed GC
#.49: 13.11.24: auto remove canopies if <10 samples
#.50: 21.11.24: small fix to intial gene capturing step (subprepSmpls)
#.51: 26.3.25: small fix to ensure preprocessing takes the right start sample (could skip large numbers sometimes, due to rounding errors)
#.52: streamed FASTA collation, durable gzip publication, checkpoint manifests, and cluster-ID propagation
#.53: use matrix cardinality for sparse-stage skips, preserve dry-run commands, and accept empty Canopy/Kraken results
#.56: lightweight HPC filesystem checks, stage/failure records, and bounded retries for
#     recovery-critical catalogue publication
#.57: do not preflight environment-wrapped executables; allow configured commands to run
#.58: repair workflow dependency/recovery contracts and forward the selected strain SNP caller
#$version is declared near the top of this file, so -help can print it before
#the main body runs; keep it in sync with the changelog above.
$| = 1;
my $geneCatWorkflowActive = 0;
my $geneCatWorkflowStage = 'startup';
my $geneCatHeartbeatPath = '';
my $geneCatFailurePath = '';


END {
	my $exitStatus = $?;
	if ($geneCatWorkflowActive) {
		if ($exitStatus == 0) {
			write_workflow_record($geneCatHeartbeatPath,
				status => 'completed', stage => $geneCatWorkflowStage);
			retry_unlink($geneCatFailurePath, fatal => 0,
				label => 'clear obsolete gene-catalog failure record');
		} else {
			my $reason = $@ || "controller exit status $exitStatus";
			write_workflow_record($geneCatFailurePath,
				status => 'failed', stage => $geneCatWorkflowStage,
				reason => $reason);
		}
	}
	$? = $exitStatus;
}

my $justCDhit = 1; #always set default to 0, to dangerous otherwise..
my $doSubmit = 1; my $qsubNow = 1;
my $doStrains = 0; #flag if SNP calling was done on metag (and should be processed here)
my $SNPcaller = "MPI"; #consensus variant caller used by the downstream strain workflow
my $funcTablesSpec = default_function_table_schemes(); #annotation schemes for the per-MAG function tables of each MGS (MGS.pl -funcTables)
my $funcTablesModules = "BSB,GBM"; #yoke module sets scored for KEGG ortholog schemes (MGS.pl -funcTablesModules)
my $doMags = 1; #flag whether to start canopy clustering, metabat2 & subsequent merging..
my $oldNameFolders= -1;
my $doFMGseparation = 1; #cluster FMGs separately?
my $doGeneMatrix =1; #in case of SOIL I really don't need to have a gene abudance matrix / sample
my $numCor = 20; my $totMem = 200; #in G
my $modeStone = ""; #if a stone needs to be touched in that mode..
my $numCor3 = -1; my $numCor0 = -1;
my $totMem3=-1;
my $totMem5=-1;
my $useGTDBmg = "FMG";#FMG, GTDB
my $bactGenesOnly = 0; #set to zero if no double euk/bac predication was made
my $canopyAutoCorr=0.15;
my $minCanopySamples=10;
my $ignoreIncompleteMAGs = 1;
my $batchNum = -1;
my $smplSep = "__"; #separator of samples and gene id in all MF fastas.. pretty static by now, do not modify!

my $rtkFunDelims = "-funcHieraSep \";\" -funcHAnnoAND \",\" -funcAnnoOR \"|\" "; #used to define for rtk how tax annotation strings treat hierachies, and annotations that should be summed (AND) or should be treated as equally likely (OR)


#diamond func assigns:
my $minBitSc = 45;
my $minAlLeng=30;
my $minPercSbjCov=0.5; #fraction of the DB protein covered by the alignment
my $minPercQueryCov=0.8; #fraction of the catalog protein covered. A hit passes if EITHER coverage cutoff is met,
                         #so partial genes (incompl) that align over most of their length are kept
my $redoFunc = 0; #FuncAssign: 1 = delete and recompute existing alignments, assignments and matrices
#per-database overrides of the cutoffs above (keys as in -functDB; unlisted databases use the values above)
#VFDB: many virulence factors are homologous to housekeeping proteins (flagella, pili, LPS, iron uptake, secretion),
#so the permissive defaults would call "virulence factors" in most commensals. Set A and B use identical cutoffs,
#so the two outputs differ only in the reference set.
my %funcDBcutoffs = (
	VFA => {percID => 60, minPercSbjCov => 0.7, minPercQueryCov => 0.8, eval => 1e-10, minBitScore => 60, minAlignLen => 50},
	VFB => {percID => 60, minPercSbjCov => 0.7, minPercQueryCov => 0.8, eval => 1e-10, minBitScore => 60, minAlignLen => 50},
);
$funcDBcutoffs{VDB} = $funcDBcutoffs{VFB}; #legacy name for set B
my $minPerID = 25;
my $minEVal=1e-8;





#check all correct
checkMF();

#
#--------------------------------------------------------------program Paths--------------------------------------------------------------
my $magPi = getProgPaths("MAGpipe");
my $mmseqs2Bin = getProgPaths("mmseqs2");
my $cdhitBin = getProgPaths("cdhit_est");#/g/bork5/hildebra/bin/cd-hit-v4.6.1-2012-08-27/cd-hit
my $hmmBin3 = getProgPaths("hmmsearch");#  hmmer3  <- might need this explicit version if problem
my $hmmBestHitScr = getProgPaths("hmmBestHit_scr");#needed for HMMer based func assignments
#my $tabixBin = "/g/bork5/hildebra/bin/samtools-1.2/tabix-0.2.6/./tabix";
#my $bgzipBin = "/g/bork5/hildebra/bin/samtools-1.2/tabix-0.2.6/./bgzip";
my $pigzBin = getProgPaths("pigz");
my $catBin = getProgPaths("cat");
my $cpBin = getProgPaths("cp");
my $mvBin = getProgPaths("mv");
my $rmBin = getProgPaths("rm");
my $mkdirBin = getProgPaths("mkdir");
my $awkBin = getProgPaths("awk");
my $sedBin = getProgPaths("sed");
my $sortBin = getProgPaths("sort");
my $headBin = getProgPaths("head");
my $tailBin = getProgPaths("tail");
my $cutBin = getProgPaths("cut");
my $touchBin = getProgPaths("touch");
my $envsubstBin = getProgPaths("envsubst");
my $decluterGC = getProgPaths("decluterGC_scr");
my $kmerScr = getProgPaths("kmerPerGene_scr");
my $rareBin = getProgPaths("rare");#"/g/bork3/home/hildebra/dev/C++/rare/rare";
my $GCcalc = getProgPaths("calcGC_scr");#"perl $thisDir/secScripts/calcGC.pl";
my $extre100Scr = getProgPaths("extre100_scr");#"perl $thisDir/helpers/extrAllE100GC.pl";
my $genelengthScript = getProgPaths("genelength_scr");#= "/g/bork3/home/hildebra/dev/Perl/reAssemble2Spec/secScripts/geneLengthFasta.pl";
my $GCscr = getProgPaths("geneCat_scr");
my $checkpointWriter = getProgPaths("writeCheckpoint_scr");
my $mini2Bin = getProgPaths("minimap2"); #a lot faster than bowtie2 and better suited..

my $avx2Constr = getProgPaths("avx2_constraint",0); #"avx2"; #keyword that can be cluster specific

# ---------------------------  general constants --------------------------------
my $countMatrixP = "Matrix";
my $countMatrixF = "$countMatrixP.mat";

my $NodeTmpDir = getProgPaths("nodeTmpDir",0);



#die "$extre100Scr\n";
#my $thisDir = "/g/bork3/home/hildebra/dev/Perl/reAssemble2Spec/";

#databases (installer.sh prepares both with helpers/install/funcDBs.pl)
my $FOAMhmm = getProgPaths("FOAMhmm_DB");#KOfam: kofam.hmm, with KOfam's ko_list next to it
my $ABresHMM = getProgPaths("ABresHMM_DB");#AMRFinderPlus: AMR.LIB, with AMR.LIB.anno.tsv next to it

#constant path to important files in metagenomic assemblies
my $path2nt = "/genePred/genes.shrtHD.fna";
my $path2GPdir = "/genePred/";
my $path2CS = "/ContigStats/";
my $path2aa = "/genePred/proteins.shrtHD.faa";
my $path2gff = "/genePred/genes.gff";
my $path2FMGids = "ContigStats/FMG/FMGids.txt";
my $COGdir = "COG";
 

if ($bactGenesOnly){
	$path2nt = "/genePred/genes.bac.shrtHD.fna";
	$path2aa = "/genePred/proteins.bac.shrtHD.faa";
	$path2gff = "/genePred/genes.bac.gff";
}
#--------------------------------------------------------------program Paths--------------------------------------------------------------

#global vars
my %FMGfileList;



my $mapF = "?";#$ARGV[0];#"/g/bork5/hildebra/data/metaGgutEMBL/MM.txt";
my $GCdir = "";
my $cdhID = 95; my $minGeneL = 100;
my $clusterCov = 0.9; #fraction of the shorter (member) gene that must be covered by its alignment to the representative
my $extraRdsFNA = "";
#only used in MGS.pl script:
my $useCheckM1= 0; my $useCheckM2 =1;
#only in MGS.pl:
my $binSpeciesMG = -1;#-1=auto (binner used in the assembly phase), 0=no, 1=metaBat2, 2=SemiBin, 3: MetaDecoder, 4: GenomeFace, 5: SCGBinner

#$justCDhit = $ARGV[4] if (@ARGV > 4);
#$extraRdsFNA = $ARGV[5] if (@ARGV > 5);#FNA with (predicted) genes, that are to be artificially added to the new gene catalog (and clutered with new genes)
my $extraRdsFAA = "";
#$extraRdsFAA = $ARGV[6] if (@ARGV > 6);#FAA with proteins corresponding to  $extraRdsFNA
#die $cdhID."\n";
my $clustMMseq = 1;#mmseqs2Bin
#$oldNameFolders = $ARGV[4] if (@ARGV>=4 && $ARGV[2] eq "protExtract" );
my $GLBtmp = getProgPaths("globalTmpDir") . "/GC/";
my $tmpDir = $GLBtmp;#getProgPaths("nodeTmpDir") .  "/GC/";
my $tmpDirDef= $tmpDir;
my $mode = "geneCat";
my $fastaSplits="500M";
my $fastaSplitsBig="100M"; #chunks for the KEGG/eggNOG searches (bigFuncDB): DIAMOND's temporary files grow with the chunk
my $funcAligner = "diamond"; #diamond or foldseek
#DIAMOND mode of the functional searches: the parser accepts hits down to 25% identity, DIAMOND's default mode
#targets >60%; mid-sensitive covers >40% at a moderate cost (recorded in Anno/Func/.<DB>.params)
my $funcDiaSensitivity = "mid-sensitive";
my $curDB_o = ""; #-functDB; empty: $funcDBdefault
my $funcDBdefault = "KGM,TCDB,CZy,ABRc,VFA,VFB";#NOG,#,ACL"; #"mp3,PTV,KGM,TCDB,CZy,NOG,ABRc,ACL,VFA,VFB" #default databases to use in functional assignments
my %funcDBoptional = (VFA => 1, VFB => 1); #default databases that are skipped with a note if not installed (an explicit -functDB needs all of its databases)
my $submitLocal = 1; #default mode now
my $submSys = "";
my $out = ""; my $refDB = ""; #for nt matches via minimap2
my $requireAllAssemblies = 1; #break if some assemblies not present?
my $SmplStart= -1; my $SmplStop= -1; my $SmplBatch= -1; #related to subSmplPrep
my $skipPreCheck = 0;
my $doDecluter = 0;
my $CalcgGneMatSuppl = 1;#calc supplementary coverage samples?



GetOptions(
#Directories/files
	"o|GCd=s"  => \$GCdir, #main save location for gene catalog and supporting files
	"tmp=s" => \$tmpDir, #tmp dir, global availalbe
	"glbTmp=s" => \$GLBtmp, #global tmp dir, same as -tmp usually
	"map=s" => \$mapF, #mapping file, can be a combination of several .map files to combine different datasets (e.g. -map file1.map,f2.map)
#run modes
	"m|mode=s" => \$mode, #possible modes: mergeCLs CANOPY specI kraken kaiju FMG_extr KOfam (alias FOAM) AMRFinder (alias ABR) FuncAssign protExtract ntMatchGC geneCat subprepSmpls
#cluster options
	"clusterID=i" => \$cdhID, #identity at which to cluster gene catalog, default: 0.95
	"clusterCov=f" => \$clusterCov, #minimum fraction of the shorter gene that must be covered by its alignment to the cluster representative (mmseqs2 --cov-mode 1); fragments inside a longer gene still join it. 0 disables the coverage filter. Default: 0.9
	"minGeneL=i" => \$minGeneL, #minimal gene length for gene to be included in gene catalog, default: 100
	"extraGenesNT=s" => \$extraRdsFNA, #add genes (nt) from external sources, e.g. from complete genomes
	"extraGenesAA=s" => \$extraRdsFAA, #add genes (AA) from external sources, e.g. from complete genomes
	"mmseqC=i" => \$clustMMseq, #1: use mmseqs2 instead of CD-HIT for gene clustering
	"decluterMatrix=i" => \$doDecluter, #declutering of gene matrix? by default deactivated, was more useful for canopy based MGS, can intro unwanted biases as long as gene/prots don't get removed
#flow control

	"submitLocal=i" => \$submitLocal, #pretty important run mode switch, to submit jobs while geneCat is runnning single core 
	"submSystem=s" => \$submSys,
	"continue|justCDhit=i" => \$justCDhit, #flow control, 1: continue with found files 0: delete existing (partial) gene cat, start again
	"c|cores=i" => \$numCor,
	"c0|cores0=i" => \$numCor0, #specifcally cores only for the big main clustering job..
	"c3|cores3=i" => \$numCor3, #for small jobs that really don't require that much power.. 
	"mem=i" => \$totMem, #max mem
	"stone=s" => \$modeStone,
	"mem3=i" => \$totMem3, #max mem for smaller jobs
#sample processing related
	"calcSupplCovSmpls=i" => \$CalcgGneMatSuppl, #if suppl reads were mapped, report gene abundances in these as separate samples (columns?)
	"oldStyleFolders=i" => \$oldNameFolders, #deprecated. only used for results calculated with an older MATAFILER version
	"requireAllAssemblies=i" => \$requireAllAssemblies, #normally not exposed, continues even if some assemblies not present..
	"sampleBatches=i" => \$batchNum, #how many batches to use for initial accumulation of genes? (200-500 samples per batch recommended)
#Binning/MGS related
	"binSpeciesMG=i" => \$binSpeciesMG, #binner whose MAGs create the MGS: -1=auto (binner found in the assemblies' Binning/ folders), 1= metaBat2, 2=SemiBin, 3=metaDecoder, 4=GF, 5=SC
	"useCheckM2=i" => \$useCheckM2, #1: use checkM2 completeness predictions, Default: 1
	"useCheckM1=i" => \$useCheckM1, #1: use checkM completeness predictions, Default: 0
	"doStrains=i" => \$doStrains, #1: calculate intraSpecific phylogenies on each MGS
	"SNPcaller=s" => \$SNPcaller, #MPI (mpileup) or FB (FreeBayes), matching MATAF4/strain_within
	"doMags=i" => \$doMags, #1: start canopy clustering, metabat2 & subsequent merging into MGS
	"canopyAutoCorr=f" => \$canopyAutoCorr, #canopy clustering parameter to filter autocorrelated genes prior to canopy clustering
	"funcTables=s" => \$funcTablesSpec, #annotation schemes for per-MAG function tables of each MGS (yoke); 0: none
	"funcTablesModules=s" => \$funcTablesModules, #yoke module sets scored for KEGG ortholog schemes; 0: none
#Marker Genes/ taxonomy
	"MGset=s" => \$useGTDBmg, #use either FMG or GTDB marker genes to compare and merge MAGs and calculate their abundance
#flags for specific modes
	"out=s" => \$out, #output dir, only used in modes protExtract ntMatchGC 
	"functDB=s" => \$curDB_o, #for FuncAssign mode: functional DBs to annotate gene cat to (default KGM,TCDB,CZy,ABRc,VFA,VFB; VFA/VFB skipped if VFDB is not installed)
	"refDB=s" => \$refDB, #for ntMatchGC mode: reference fasta DB 
	"fastaSplit=s" => \$fastaSplits, #for FuncAssign mode: target FASTA chunk size (for example 500M)
	"fastaSplitBigDB=s" => \$fastaSplitsBig, #for FuncAssign mode: chunk size for the KEGG (KGM, KGE, KGB) and eggNOG (NOG) searches
	"functAligner=s" => \$funcAligner, #either "diamond" or "foldseek"
	"SmplStart=i" => \$SmplStart, #for subprepSmpls
	"SmplStop=i" => \$SmplStop, #for subprepSmpls
	"SmplBatch=i" => \$SmplBatch, #for subprepSmpls
#flags for functional assignment
	"FuncMinBitSc=f" => \$minBitSc,
	"FuncMinAlLeng=i" => \$minAlLeng,
	"FuncMinPercSbjCov=f" => \$minPercSbjCov,
	"FuncMinPercQueryCov=f" => \$minPercQueryCov,
	"redoFunc=i" => \$redoFunc,
	"FuncMinPerID=f" => \$minPerID,
	"FuncMinEVal=f" => \$minEVal,


) or die "Invalid geneCat.pl option(s)\n";

die "Unexpected positional argument(s): @ARGV\n" if @ARGV;
die "-cores must be a positive integer\n" unless $numCor > 0;
die "-cores0 must be -1 or a positive integer\n" unless $numCor0 == -1 || $numCor0 > 0;
die "-cores3 must be -1 or a positive integer\n" unless $numCor3 == -1 || $numCor3 > 0;
die "-mem must be positive\n" unless $totMem > 0;
die "-mem3 must be -1 or positive\n" unless $totMem3 == -1 || $totMem3 > 0;
die "-clusterID must be between 1 and 100\n" unless $cdhID >= 1 && $cdhID <= 100;
die "-clusterCov must be between 0 and 1\n" unless $clusterCov >= 0 && $clusterCov <= 1;
die "-minGeneL must not be negative\n" unless $minGeneL >= 0;
die "-FuncMinPercSbjCov must be between 0 and 1\n"
	unless $minPercSbjCov >= 0 && $minPercSbjCov <= 1;
die "-FuncMinPercQueryCov must be between 0 and 1\n"
	unless $minPercQueryCov >= 0 && $minPercQueryCov <= 1;
die "-redoFunc must be 0 or 1\n" unless $redoFunc == 0 || $redoFunc == 1;
die "-fastaSplit must be a positive count or a size in M or G such as 500M\n" #splitFastas only knows upper-case M and G
	unless $fastaSplits =~ /^\d+[MG]?$/ && $fastaSplits !~ /^0+[MG]?$/;
die "-fastaSplitBigDB must be a positive count or a size in M or G such as 100M\n"
	unless $fastaSplitsBig =~ /^\d+[MG]?$/ && $fastaSplitsBig !~ /^0+[MG]?$/;
die "-SNPcaller must be MPI, FB or CL3\n"
	unless $SNPcaller eq "MPI" || $SNPcaller eq "FB" || $SNPcaller eq "CL3";
die "-doMags must be 0 or 1\n" unless $doMags == 0 || $doMags == 1;
die "-doStrains must be 0 or 1\n" unless $doStrains == 0 || $doStrains == 1;
parse_function_table_list($funcTablesSpec, "-funcTables scheme", function_table_scheme_names()); #dies on an unknown scheme
parse_function_table_list($funcTablesModules, "-funcTablesModules set");
die "-useCheckM1 and -useCheckM2 must each be 0 or 1\n"
	unless ($useCheckM1 == 0 || $useCheckM1 == 1)
		&& ($useCheckM2 == 0 || $useCheckM2 == 1);
die "-binSpeciesMG must be one of -1..5\n"
	unless $binSpeciesMG >= -1 && $binSpeciesMG <= 5;
if ($mode eq 'geneCat' && $doMags) {
	die "-doMags 1 requires -binSpeciesMG -1 (auto) or one of 1..5; use -doMags 0 when no binner was run\n"
		unless $binSpeciesMG != 0;
	die "Select exactly one quality checker: -useCheckM1 1 -useCheckM2 0, or vice versa\n"
		unless $useCheckM1 + $useCheckM2 == 1;
}
die "-doStrains 1 requires -doMags 1\n"
	if $mode eq 'geneCat' && $doStrains && !$doMags;


checkMF(2);
my $binnerShrt; #Bin_<binnerShrt>/ is the MGS output folder; set once the map is read (-binSpeciesMG -1 needs the assemblies)
#default -functDB: drop optional databases that are not installed. The main run forwards the resolved list to
#FuncAssign, so it also decides the functional checkpoint (installing VFDB later adds VFA/VFB on the next run)
if ($curDB_o eq ""){
	$curDB_o = ($mode eq 'geneCat' || $mode eq 'FuncAssign') ? _defaultFuncDBs() : $funcDBdefault;
}

if ($numCor3 == -1){
	$numCor3 = $numCor;
	if ($numCor > 10){
		$numCor3 = int($numCor/3);
	}
	if ($numCor3 < 1){$numCor3 = 1;}
}
if ($numCor0 == -1){
	$numCor0 = $numCor;
}
if ($totMem3 == -1){
	$totMem3 = $totMem;
	if ($totMem3 > 150){
		$totMem3 = int($totMem/5);
	}
	if ($totMem3 < 40){$totMem3 = 40;}
}
if ($totMem5 == -1){
	$totMem5 = $totMem3;
	if ($totMem5 > 40){
		$totMem5 = int($totMem5/2);
	}
	if ($totMem5 < 10){$totMem5 = 10;}
}




#basic outdir handling..
die "no valid output (gene cat) dir specified\n" unless length $GCdir;
$GCdir.="/" unless ($GCdir =~ m/\/$/);
#print "\n\n$GCdir\n";

$GCdir = resolve_path($GCdir);
$GCdir = File::Spec->rel2abs($GCdir);
$GCdir .= "/" unless $GCdir =~ m{/$};

#die "\n\n$GCdir\n";

my $usesCatalogDefaultTmp = $tmpDirDef eq $tmpDir;

my $qsubDir = $GCdir."LOGandSUB/";

#prep base dirs..
if ($justCDhit==0){
	die "A concrete -map is required when -continue 0 resets the catalog\n"
		if $mapF =~ m/^\??$/;
	_validate_map_files($mapF); #validate inputs before deleting any prior outputs
	print "Resetting existing output directory $GCdir\n" if -d $GCdir && -d $qsubDir;
	$GCdir = _safe_reset_dir($GCdir, 'gene catalog');
	$qsubDir = $GCdir."LOGandSUB/";
} 

my $catalogIdentity = catalog_identity($GCdir);
if ($usesCatalogDefaultTmp) {
	$tmpDir .= "$catalogIdentity/";
	$GLBtmp .= "$catalogIdentity/";
}
$tmpDir = File::Spec->rel2abs(resolve_path($tmpDir));
$tmpDir .= "/" unless $tmpDir =~ m{/$};
$tmpDir = _safe_reset_dir($tmpDir, 'temporary') if $justCDhit == 0;

my $primaryClusterFNA= "compl.incompl.$cdhID.fna";
my $primaryClusterCLS= "compl.incompl.$cdhID.fna.clstr";

#FMG or GTDB marker genes?
die "-MGset option has to be \"GTDB\" or \"FMG\"\n" unless ($useGTDBmg eq "GTDB" || $useGTDBmg eq "FMG");
my $speciesCutoff = "specI_cutoff";
#my $speciesGTDB = "specI_GTDB"; my $speciesDir = "specIPath";my $speciesLink = "specI_lnks"; 
if ($mapF !~ m/^\??$/) {
	$mapF = join ',', _map_spec_files($mapF);
}
if ($useGTDBmg eq "GTDB"){ 
	$path2FMGids = "ContigStats/GTDBmg/marker_genes_meta.tsv";
	$COGdir = "GTDBmg";$speciesCutoff = "GTDB_cutoff";
	#$speciesLink = "GTDB_lnks"; $speciesGTDB = "GTDB_GTDB"; $speciesDir = "GTDBPath";
}

#my $logdir = $GCdir."LOGandSUB";
if ($mapF eq "" ){
	die "empty mapfile given\n";
}
$mapF =~ s/\/\//\//g;
if ($mapF =~ m/^\??$/){
	$mapF = resolve_catalog_maps($GCdir);
} elsif (-e "$qsubDir/inmap.txt" && -e "$qsubDir/GCmaps.ori"){
	my $mapFInf = resolve_catalog_maps($GCdir);$mapFInf =~ s/\/\//\//g;
	my $mapFOri = _read_single_line_file("$qsubDir/GCmaps.ori");$mapFOri =~ s/\/\//\//g;
	if (catalog_map_specs_match($mapFOri, $mapF)
		|| catalog_map_specs_match($mapFInf, $mapF)) { #same as in input arg.. great, replace with local copies!
		$mapF = $mapFInf;
	} else {
		die "input maps changed. Catalog-local list:\n$mapFInf\nOriginal list:\n$mapFOri\nRequested list:\n$mapF\nAborting run..\n";
		#die "Continuing run, but inmap does not seem to match!\nOriginal map: $mapFOri\n-map arg: $mapF\nExiting.. delete gene cat folder before proceeding (or use original map)\n";
	}
}

my %map; my %AsGrps; my @samples; my $numSmpls=0;
$mapF = join ',', _validate_map_files($mapF);
my ($hr,$hr2) = readMapS($mapF,$oldNameFolders);
%map = %{$hr};
die "Mapping parser did not return assembly-group data\n" unless ref($hr2) eq 'HASH';
die "Mapping input did not define an opt section\n" unless ref($map{opt}) eq 'HASH';
die "Mapping input did not define a sample order\n" unless ref($map{opt}{smpl_order}) eq 'ARRAY';
$oldNameFolders = $map{opt}{folderStruct};
@samples = @{$map{opt}{smpl_order}};
%AsGrps = %{$hr2};
$numSmpls=scalar(@samples);
die "No samples were found in the mapping input: $mapF\n" unless $numSmpls;
if ($mode eq 'geneCat' && $binSpeciesMG == -1) {
	$binSpeciesMG = _detect_assembly_binner(\%map, \@samples);
}
$binnerShrt = getBinSubdirName($binSpeciesMG);

#my $defaultsCDH =""; 
my $bucketCnt = 0; my $cnt = 0; my @bucketDirs = ();
my $bdir = $GCdir."B$bucketCnt/";#dir where to write the output files..
make_path($qsubDir) unless -d $qsubDir;
my $geneCatRunTag = $mode eq 'geneCat' ? 'geneCat' : "geneCat.$mode";
$geneCatRunTag .= ".batch-$SmplBatch" if $mode eq 'subprepSmpls' && $SmplBatch >= 0;
$geneCatRunTag =~ s/[^A-Za-z0-9_.-]+/_/g;
$geneCatHeartbeatPath = "$qsubDir/$geneCatRunTag.heartbeat.tsv";
$geneCatFailurePath = "$qsubDir/$geneCatRunTag.failure.tsv";
$geneCatWorkflowActive = 1;
$SIG{TERM} = sub { die "geneCat controller received SIGTERM\n" };
$SIG{INT} = sub { die "geneCat controller received SIGINT\n" };
$SIG{HUP} = sub { die "geneCat controller received SIGHUP\n" };
_gene_cat_workflow_stage('preflight');
retry_unlink($geneCatFailurePath, fatal => 0, label => 'clear stale geneCat failure record');
my $QSBoptHR = emptyQsubOpt($doSubmit,"",$submSys);#,"bash"
$QSBoptHR->{qsubDir} = $qsubDir;
if ($mode eq 'geneCat') {
	preflight_directory($GCdir, 'gene-catalog output directory');
	preflight_directory($tmpDir, 'gene-catalog temporary directory');
	preflight_capacity($GCdir, 'gene-catalog output filesystem');
	preflight_capacity($tmpDir, 'gene-catalog temporary filesystem');
}
_gene_cat_workflow_stage("mode-$mode");
#my %QSBopt = %{$QSBoptHR};

#$defaultsCDH = "-d 0 -c 0.$cdhID -g 0 -T $numCor -M ".int(($totMem+30)*1024) if (@ARGV>3);

if ($mode eq "mergeCLs"){
	mergeClsSam($tmpDir,$cdhID,$GCdir);
	exit(0);
} elsif ($mode eq "subprepSmpls"){ #subpart sample gene extractions..
	my $state = addingSmpls($SmplStart,$SmplStop,$SmplBatch);
	if ($state){print "error in addingSmpls(), exiting...\n";exit(33);} #throw error
	exit(0);
} elsif($mode eq "CANOPY"){ #create MGS/MGU with canopy clustering
	my $numCor2 = $numCor;
	#if (@ARGV > 2){$numCor2 = $ARGV[2];}
	#die "$numCor2\n";
	my $canopyDep = canopyCluster($GCdir,$tmpDir,$numCor2,$modeStone);
	if (length $modeStone) {
		qsubSystemJobAlive([$canopyDep], $QSBoptHR) if length $canopyDep;
		die "Canopy completed without a valid checkpoint: $modeStone\n"
			unless _stone_valid($modeStone, $cdhID);
	}
	exit(0);
}elsif ($mode eq "specI" || $mode eq "kraken" || $mode eq "kaiju" ){ #tax assigns
	my $numCor2 = $numCor;
	#if (@ARGV > 2){$numCor2 = $ARGV[2];}
	if ($mode eq "kraken"){
		krakenTax($GCdir,$tmpDir,$numCor2);
	}elsif($mode eq "specI"){
		specITax($GCdir,$numCor2);
	} else {
		kaijuTax($GCdir,$tmpDir,$numCor2);
	}
	exit(0);
}elsif ($mode eq "FMG_extr"){
	die "deprecated, use helpers/extrAllE100GC.pl\n";
	writeMG_COGs($GCdir);
	exit(0);
} elsif($mode =~ /^(?:KOfam|FOAM|AMRFinder|ABR)$/){ #HMM-based functional assignment: KOfam, AMRFinderPlus
	#FOAM and Resfams were replaced by KOfam and AMRFinderPlus; the old mode names are aliases
	my $DB = ($mode eq "FOAM" || $mode eq "KOfam") ? "KOfam" : "AMRFinder";
	FOAMassign($GCdir,"$tmpDir/${DB}_"._gcTmpTag()."/",$DB);
	exit(0);
} elsif($mode eq "FuncAssign"){ #eggNOG/KEGG/CAZy functional assignment
	$QSBoptHR->{doSubmit} = 1;
	my @DBs = split /,/,$curDB_o;
	@DBs = do { my %seen; grep { !$seen{$_}++ } @DBs };
	print "NOTE: KGM is not in -functDB: no diamond KEGG KO/module tables (eggNOG-mapper KOs are produced by FuncEMAP)\n" unless (grep {$_ eq "KGM"} @DBs);
	#check every database before submitting anything, so one missing database can't leave a partial run
	my @missing;
	foreach my $curDB (@DBs){
		if ($curDB eq "mp3"){ #no DB files, but needs the mp3 program
			my $mp3P = eval { getProgPaths("mp3",0) };
			push(@missing,"  mp3: program path 'mp3' is not configured\n") unless (defined($mp3P) && $mp3P ne "");
			next;
		}
		eval { getSpecificDBpaths($curDB,0); 1 } or push(@missing,"  $curDB: $@");
	}
	die "FuncAssign: missing/invalid functional databases, nothing submitted:\n".join("",@missing) if (@missing);
	#not again while jobs of an earlier submission are queued or running (see _submitStageOnce); supervised until done
	_submitStageOnce('FuncAssign', sub { _superviseFuncStage('FuncAssign', sub {
		#databases with the same chunk size share one split of the catalog (catalog-specific directories: one for
		#-fastaSplit, one for the KEGG/eggNOG -fastaSplitBigDB); removed by the final job
		my $query = "$GCdir/compl.incompl.$cdhID.prot.faa";
		my @splitDirs = do { my %seen; grep { !$seen{$_}++ } map { _funcSplitDir(_funcSplitSize($_)) } @DBs };
		foreach my $splitDir (@splitDirs){
			my @oldSplits = glob("$splitDir/*");
			if (@oldSplits && -e $query && (-M $oldSplits[0]) > (-M $query)){ #splits older than the catalog: stale
				print "Removing stale catalog splits in $splitDir\n";
				clenSplitFastas($query,$splitDir);
			}
		}
		my @funcDeps; my @funcOuts;
		foreach my $curDB (@DBs){
			my $numCor2 = $numCor;
			if ($curDB eq "mp3"){$numCor2=1;}
			my ($funcDep,$geneAss) = geneCatFunc($GCdir,_funcTmpDir(),$curDB,$numCor2,$QSBoptHR);
			push @funcDeps, $funcDep if defined($funcDep) && length($funcDep);
			push @funcOuts, $geneAss;
			push @funcOuts, "$GCdir/Anno/Func/.${curDB}.matrix.done"; #written last by the matrix job: no stone after a failed matrix
		}
		#final job: runs only after every annotation/matrix job succeeded; removes the shared splits and writes the stone
		my $doneCmd = "$rmBin -rf ".join(" ", @splitDirs)."\n";
		if (length $modeStone) {
			#checkpoint fails if a per-gene assignment file is missing; records databases, aligner and cutoffs
			my $stoneCmd = _checkpoint_command($checkpointWriter, $modeStone, $cdhID, 'functional-annotation', @funcOuts);
			my %fp = _funcStoneParams();
			my $extra = join(' ', map { _shell_quote($_) } map { ('--param', "$_=$fp{$_}") } sort keys %fp);
			$stoneCmd =~ s/\n$/ $extra\n/;
			$doneCmd .= $stoneCmd;
		}
		$doneCmd .= "$rmBin -f "._inflightMarker('FuncAssign')."\n"; #stage finished
		make_path("$qsubDir/Funct/") unless -d "$qsubDir/Funct/";
		my ($doneDep, $doneQcmd) = qsubSystem("$qsubDir/Funct/FuncAssign.done.sh", $doneCmd,
			1, "1G", "funcDone", join(";", @funcDeps), "", 1, [], $QSBoptHR);
		print "All function-assignment jobs prepared\n";
		return $doneDep;
	}); });
	exit(0);
} elsif($mode eq "FuncEMAP"){ #eggNOG functional assignment
	$QSBoptHR->{doSubmit} = 1;
	my $clean=1;
	if ($fastaSplits eq "500M"){$fastaSplits="150M";}
	#supervised until done, see _superviseFuncStage
	_submitStageOnce('FuncEMAP', sub { _superviseFuncStage('FuncEMAP', sub {
		return geneCatFunc_emapper($GCdir,$NodeTmpDir."/GCannoEMAP_"._gcTmpTag()."/",$numCor,$clean,$fastaSplits,$modeStone);
	}); });
	exit(0);
} elsif ($mode eq "protExtract"){#
	protExtract($GCdir,$extraRdsFAA,$out); #GCdir
	exit(0);
} elsif ($mode eq "ntMatchGC"){
	ntMatchGC($GCdir,$refDB,$out);
	exit(0);
} elsif ($mode ne "geneCat" ){
	die "wrong mode called $mode\n";
}


#start logging big genecat run..
make_path($qsubDir) unless -d $qsubDir;
open LOG, ">", "$qsubDir/GeneCat.log" or die "Cannot open $qsubDir/GeneCat.log: $!\n";
atomic_write_text("$GCdir/version.txt", "$version\n", label => 'publish gene-catalog version');
#autoset batchnum
if ($batchNum <1){
	$batchNum = int(scalar(@samples) / 200 )+1;
}
if ($batchNum <1){$batchNum = 1;}
$batchNum = $numSmpls if $batchNum > $numSmpls;
announceGeneCat();


#test if base folders even exist..
my $stoneDir = "$GCdir/checkpoints/";#store checkpoints
make_path($stoneDir) unless -d $stoneDir;


#copying genes from dirs into prep files..
_gene_cat_workflow_stage('collate-genes');
collateGenes();

#big main step
_gene_cat_workflow_stage('cluster-and-annotate-catalogue');
geneCatFlow($bdir,$bucketCnt,$GCdir,$map{opt}{outDir});#,$GCdir);

print "FInished GC step\n";
_gene_cat_workflow_stage('controller-complete');
close LOG;
exit(0);










#####################################################################
#####################################################################
sub _gene_cat_workflow_stage {
	$geneCatWorkflowStage = $_[0] if defined($_[0]) && length($_[0]);
	return unless $geneCatWorkflowActive;
	write_workflow_record($geneCatHeartbeatPath, status => 'running', stage => $geneCatWorkflowStage);
}


sub gzifelscat{
	my ($inF) = @_;
	if (-e "$inF.gz" && !-e "$inF"){
		return "$pigzBin -dc " . _shell_quote("$inF.gz");
	} else {
		return "$catBin " . _shell_quote($inF);
	}

}
sub _catalog_backup_command {
	my ($source_dir, $backup_dir, $prefix, $cores) = @_;
	my $move = getProgPaths("mv");
	my $command = '';
	for my $name ($primaryClusterFNA, $primaryClusterCLS) {
		my $source = File::Spec->catfile($source_dir, $name);
		my $destination = File::Spec->catfile($backup_dir, "$prefix$name.gz");
		$command .= bgzfCmd($cores) . " -f -c " . _shell_quote($source)
			. ' > ' . _shell_quote("$destination.part.gz") . "\n";
		$command .= "$move -- " . _shell_quote("$destination.part.gz") . ' '
			. _shell_quote($destination) . "\n";
	}
	return $command;
}

sub _merged_catalog_backup_valid {
	my ($stone, $cluster_id) = @_;
	my $manifest = read_checkpoint($stone) or return 0;
	return 0 unless ($manifest->{parameters}{stage} // '') eq 'merged-clustering';
	return _stone_valid($stone, $cluster_id);
}

sub clusterSingleStep{
	my ($complStone,$incomplStone,$clnLnStone,$cogStone,$bdir,$OutD,$cmd,$dep1) = @_;
	my $DB = "$tmpDir/compl.35inc.fna.gz";
	return "" if _merged_catalog_backup_valid($incomplStone, $cdhID);
	
	#these steps dont use local SSD, tmpsapce is on scratch..
	my $preHDDspace = ${$QSBoptHR}{tmpSpace};
	${$QSBoptHR}{tmpSpace} = "0";#"${totMem}G"; #$totMem #doesn't need much, stores on scrach
	my $dep =""; my $qcmd = "";
	
	my $OFcompl = "$bdir/compl.fna.gz";my $OFincompl = "$bdir/incompl.fna.gz";my $OF5in = "$bdir/5Pcompl.fna.gz";my $OF3in = "$bdir/3Pcompl.fna.gz";
	
	$cmd .= "echo \"Concatenating input files of complete & incomplete genes..\"\n";
	$cmd .= "$rmBin -f $DB; $cpBin $OFcompl $DB; $catBin $OFincompl $OF5in $OF3in >> $DB\n";
	#previously worked on unzipped files..
	#$cmd .= gzifelscat("$bdir/compl.fna"). " > $DB;\n";$cmd .= gzifelscat("$bdir/5Pcompl.fna"). " >> $DB;\n";
	#$cmd .= gzifelscat("$bdir/3Pcompl.fna"). " >> $DB;\n";$cmd .= gzifelscat("$bdir/incompl.fna"). " >> $DB;\n";
	#now on zipped ones
	$cmd .= _checkpoint_command($checkpointWriter, $clnLnStone, $cdhID, 'clean-cluster-lines');
	
	
	#already done? skip this..
	if (_stone_valid($complStone, $cdhID) || (_stone_valid($clnLnStone, $cdhID) && -e $DB) ){
		$cmd = "" ;
	} else {#submit as single core job..
		#my $tmpSHDD = $QSBopt{tmpSpace};	$QSBopt{tmpSpace} = "0"; 
		#($dep,$qcmd) = qsubSystem($qsubDir."prepFiles.sh",$cmd,1,"10G","prepFiles","","",1,[],$QSBoptHR); $cmd = "";
		#$QSBopt{tmpSpace} =$tmpSHDD;
	}
	#cat stuff can run on single core..
	if ($submitLocal && $cmd ne ""){
		#die "$cmd\n";
		print "Will merg pre files..\n";
		systemW $cmd;$cmd="";
	}

	$cmd .= clusterFNA( "$DB", "$tmpDir/$primaryClusterFNA" ,$clusterCov,0.0,"$cdhID",$numCor0,0,$tmpDir."/fullCL/",$clustMMseq,$totMem);
	
	$cmd .= _catalog_backup_command($tmpDir, $bdir, 'unmerged.', $numCor0);
	$cmd .= _checkpoint_command($checkpointWriter, $complStone, $cdhID, 'complete-clustering',
		"$bdir/unmerged.$primaryClusterFNA.gz", "$bdir/unmerged.$primaryClusterCLS.gz");
	if (_stone_valid($complStone, $cdhID)){
		$cmd = "$mkdirBin -p $tmpDir\n" ;
		$cmd .= gzifelscat((-e "$bdir/unmerged.$primaryClusterCLS.gz" ? "$bdir/unmerged.$primaryClusterCLS" : "$bdir/$primaryClusterCLS")). " > $tmpDir/$primaryClusterCLS;\n";
		$cmd .= gzifelscat((-e "$bdir/unmerged.$primaryClusterFNA.gz" ? "$bdir/unmerged.$primaryClusterFNA" : "$bdir/$primaryClusterFNA")). " > $tmpDir/$primaryClusterFNA;\n";
		if ($submitLocal){systemW $cmd;$cmd="";}
	}
	
	if ($submitLocal && $cmd ne ""){
		my @preCons = @{$QSBoptHR->{constraint}};
		#die "@preCons\n";
		my $tmpSHDD = $QSBoptHR->{tmpSpace};	$QSBoptHR->{tmpSpace} = "0"; 
		push(@{$QSBoptHR->{constraint}}, $avx2Constr) if ($clustMMseq);
		$QSBoptHR->{useHiMemQueue} = 1 if ($totMem > 1000);
		my ($dep,$qcmd) = qsubSystem($qsubDir."fullClust.sh",$cmd,$numCor0,int($totMem)."G","fullGC",$dep,"",1,[],$QSBoptHR); $cmd = "";
		$QSBoptHR->{tmpSpace} =$tmpSHDD;
		$QSBoptHR->{useHiMemQueue} = 0;
		@{$QSBoptHR->{constraint}} = @preCons;
		qsubSystemJobAlive( [$dep,$dep1],$QSBoptHR ) ; 
	die "Can't find valid Stone $complStone\n" unless _stone_valid($complStone, $cdhID);
	} elsif ($dep1 ne "") {
		qsubSystemJobAlive( [$dep1],$QSBoptHR ) ; 
	}
	die "clustering failed\n" if $submitLocal && !_stone_valid($complStone, $cdhID);
	${$QSBoptHR}{tmpSpace} = $preHDDspace;
	
	$cmd .= "$GCscr -mode mergeCLs -MGset $useGTDBmg -o " . _shell_quote($OutD)
		. " -tmp " . _shell_quote($tmpDir) . " -clusterID $cdhID -c $numCor0 -map " . _shell_quote($mapF) . "\n";
	$cmd .= _catalog_backup_command($tmpDir, $bdir, '', $numCor0);
	$cmd .= _checkpoint_command($checkpointWriter, $incomplStone, $cdhID, 'merged-clustering',
		"$bdir/$primaryClusterFNA.gz", "$bdir/$primaryClusterCLS.gz");

	if ($submitLocal){
	die "Can't find valid $cogStone\n" unless _stone_valid($cogStone, $cdhID);
		systemW $cmd;$cmd="";
	}

	#die $cmd;
	
	return $cmd;

}


sub _gene_matrix_commands {
	my ($out_dir, $assembly_dirs, $cores) = @_;
	my $base = "$rareBin geneMat -i " . _shell_quote("$out_dir/$primaryClusterCLS")
		. " -t $cores -map " . _shell_quote($mapF)
		. " -refD " . _shell_quote($assembly_dirs);
	$base .= " -oldMapStyle" if $oldNameFolders > 0;
	$base .= " -calcSupplCov" if $CalcgGneMatSuppl;

	my @commands;
	for my $variant ([$countMatrixP, ''], ['Mat.cov', '-useCoverage'], ['Mat.med', '-useCovMedian']) {
		my ($prefix, $coverage_option) = @$variant;
		my $command = "$base -o " . _shell_quote("$out_dir/$prefix");
		$command .= " $coverage_option" if length $coverage_option;
		$command .= " -gz\n";
		$command .= "$rmBin " . _shell_quote("$out_dir/$prefix.genes2rows.txt") . "\n"
			if length $coverage_option;
		push @commands, $command;
	}
	return @commands;
}

sub geneCatFlow($ $ $ $ ){
	my ($bdir,$nm,$OutD,$assDirs) = @_;
	my $cmd = "";
	my $totMemL = $totMem; if ($totMem > 50){$totMemL=50;}
	my $totMemS = int($totMem/4); if ($totMemS <50){$totMemS = 50;}
	#my %FMGfileList = %{$hr}; <- is globally defined 
	
	
		#stones to track progress..
	my $complStone = "$stoneDir/2.complCl.stone";
	my $cogStone = "$stoneDir/2.COGclust.stone";
	my $incomplStone="$stoneDir/3.incomplCl.stone";
	my $clnLnStone = "$stoneDir/1.clnLines.stone";
	my $matrixSton = "$stoneDir/5.matrix1.stone";
	my $moveStone = "$stoneDir/6.moveRel.stone";
	my $protStone = "$stoneDir/6.protExtr.stone";
	my $declStone = "$stoneDir/7.decluter.stone";
	my $FMGstone = "$stoneDir/8.FMG.stone";
	my $cogLCAStone = "$stoneDir/8.COG.LCA.stone";
	my $geneStatsStone = "$stoneDir/9.geneStats.stone";
	my $krakStone = "$stoneDir/10.krak.stone";my $SIstone="$stoneDir/10.specI.stone"; 
	my $canopyStone = "$stoneDir/10.canopy.stone";
	my $funcStone = "$stoneDir/10.func.stone";
	my $emapStone = "$stoneDir/10.emap.stone";
	my $preMGSstone="$stoneDir/11.preMGS.stone";
	
	my $COGdep="";my @COGlst=();
	if (!_stone_valid($protStone, $cdhID) || !_stone_valid($cogStone, $cdhID)){
		#get list of potential COGs
		if (-d "$bdir/$COGdir") { #COGs were created
			opendir(DIR, "$bdir/$COGdir/") or die $!;
			my @cogfiles = grep {/^preclus\..*\.fna$/ && -f "$bdir/$COGdir/$_" } readdir(DIR); close DIR;
			for (my $i=0; $i<@cogfiles; $i++){
				$cogfiles[$i] =~ m/^preclus\.(.*)\.fna$/;
				$FMGfileList{$1} = "$bdir/$COGdir/".$cogfiles[$i] unless (-e "$bdir/$1.fna.clstr" || -e "$bdir/$1.fna.ctsv");
			}
		}

		#load marker gene specific cutoffs
		my $dir2cutoffs = getProgPaths($speciesCutoff,0);
		#DEBUG: print "$dir2cutoffs\n\n";open I,"<$dir2cutoffs" or die "Cant open $dir2cutoffs\n";;
		
		my %FMGcutoffs = %{readTabbed3($dir2cutoffs,1)};
		#die;
		if (0){ #DEBUG
			my @kk = keys %FMGcutoffs;
			die "$kk[0]: $FMGcutoffs{$kk[0]} ". @kk ."\n @kk\n";
		}
		my $relaxFMG = 0;#0.005;


		
	$cmd .= "$rmBin -rf $tmpDir\n" unless (_stone_valid($clnLnStone, $cdhID) && !_stone_valid($complStone, $cdhID));
		$cmd .="$mkdirBin -p $tmpDir\n";
		#die "$clnLnStone\n$complStone\n$cmd\n";
	if ($submitLocal && !_stone_valid($moveStone, $cdhID)){systemW $cmd;$cmd="";}
		
		#cluster FMGs
		my %FMGFL2 ; my $dirflag=0; my $cpFromP = -1;
		@COGlst = keys %FMGfileList;
		#die "@COGlst\n";
		$cmd .= "$mkdirBin -p $bdir/$COGdir/\n" ;
		$cmd .= "$mkdirBin -p $tmpDir/$COGdir/\n" ;
		my $preclustMMseq = $clustMMseq;
		my $useMMSEQs4COG = 1;
		print "Using mmseqs2 for COG clustering: $useMMSEQs4COG\n";
		#resources of the separate marker clustering job (submitLocal); mmseqs threads and
		#--split-memory-limit must fit that job, not the main job
		my $memCOG = int($totMemL/2);if ($memCOG < 50){$memCOG=50;}
		my $cogCores = int($numCor/2); $cogCores = 1 if $cogCores < 1;
		my ($cogThreads, $cogMem) = $submitLocal ? ($cogCores, $memCOG/2) : ($numCor3, $totMemL);
		foreach my $cog ( @COGlst){
			
			die "can't find $cog in FMGcutoffs list\n" unless (exists $FMGcutoffs{$cog});
			$FMGFL2{$cog} = "$bdir/$COGdir/$cog.$cdhID.fna";
			#print "$FMGFL2{$cog} \n";
			if (!-e $FMGFL2{$cog} || !-s  $FMGFL2{$cog}){#"$bdir/COG/$cog.$cdhID.fna"){
				#$cmd .= $cdhitBin." -i $FMGfileList{$cog} -o $tmpDir/COG/$cog.$cdhID.fna -n 9 -G 1 -aS 0.95 -aL 0.6 -d 0 -c ". $FMGcutoffs{$cog}/100 ." -g 0 -T $numCor\n";
				# $clustMMseq = 0; #use mmseq, and use it's slow mode instead..  
				$cmd .= clusterFNA($FMGfileList{$cog},$FMGFL2{$cog},0.9,0.0,($FMGcutoffs{$cog}/100)-$relaxFMG,$cogThreads,1,"$NodeTmpDir/$cog/",$useMMSEQs4COG,$cogMem);
				$cpFromP=0;
			} else {
				$cpFromP = 1 if ($cpFromP == -1);
				#$cmd .= "cp $bdir/COG/$cog.$cdhID.fna* $tmpDir/COG/;"; 
			}
		}
		$clustMMseq = $preclustMMseq;
		
		$cmd .= "$cpBin $bdir/$COGdir/*.$cdhID.fna* $tmpDir/$COGdir/\n";
		$cmd .= _checkpoint_command($checkpointWriter, $cogStone, $cdhID, 'marker-clustering');
		$cmd .= "\n";
		#die $cpFromP;
		if ($submitLocal ){ #this loop submits marker gene clusterings
			if (!$cpFromP){
				my @preCons = @{$QSBoptHR->{constraint}};
				push(@{$QSBoptHR->{constraint}}, $avx2Constr) if ($useMMSEQs4COG);
				my $preHDDspace = ${$QSBoptHR}{tmpSpace};
				${$QSBoptHR}{tmpSpace} = "50G";#"${totMem}G"; #$totMem #doesn't need much, stores on scrach
				my ($dep,$qcmd) = qsubSystem($qsubDir."cogCluster.sh",$cmd,$cogCores,($memCOG/2)."G","cCLGC","","",1,[],$QSBoptHR);
				@{$QSBoptHR->{constraint}} = @preCons;
				${$QSBoptHR}{tmpSpace} = $preHDDspace;
				$COGdep = $dep;
			} else { 
				systemW $cmd;}
			
			$cmd = "";
		}
	}
	#die $cmd."\n";
#		$cmd .=  "cp $tmpDir/COG/COG*.$cdhID.fna* $bdir/COG\n";

	#die "$stoneDir/complCl.stone";

	
	
	my $published_catalog = -s "$OutD/$primaryClusterFNA" && -s "$OutD/$primaryClusterCLS"
		&& (_stone_valid($moveStone, $cdhID) || _stone_valid($protStone, $cdhID));
	if (!$published_catalog && (!_stone_valid($incomplStone, $cdhID)
		|| ((!-s "$OutD/$primaryClusterFNA" || !-s "$OutD/$primaryClusterCLS")
			&& !_merged_catalog_backup_valid($incomplStone, $cdhID)))) {
		$cmd .= clusterSingleStep($complStone,$incomplStone,$clnLnStone,$cogStone,$bdir,$OutD,"",$COGdep);
	} elsif (!-s "$OutD/$primaryClusterFNA" || !-s "$OutD/$primaryClusterCLS"
			|| ($doDecluter && !_stone_valid($declStone, $cdhID))) { #restore files for publication/post-processing
		$cmd .= "$pigzBin -dc $bdir/$primaryClusterFNA.gz > $tmpDir/$primaryClusterFNA;\n" unless (-e "$tmpDir/$primaryClusterFNA");
		$cmd .= "$pigzBin -dc $bdir/$primaryClusterCLS.gz > $tmpDir/$primaryClusterCLS;\n" unless (-e "$tmpDir/$primaryClusterCLS");
		if ($submitLocal){systemW $cmd;$cmd="";}
	}
	qsubSystemJobAlive( [$COGdep],$QSBoptHR ); 
	#from now on all single core jobs..
	#die;
	
	$cmd .= "$cpBin $tmpDir/cluster.ids* $OutD 2>/dev/null || : \n" unless (-e "$OutD/cluster.ids.primary" || _stone_valid($matrixSton, $cdhID));
	if ($submitLocal){systemW $cmd; $cmd ="";}
	#remove blank lines..
#	if (!-e $clnLnStone){
#		$cmd .= "\nsed '/^\$/d' $tmpDir/compl.incompl.$cdhID.fna > $tmpDir/compl.incompl.$cdhID.fna.tmp;rm $tmpDir/compl.incompl.$cdhID.fna;mv $tmpDir/compl.incompl.$cdhID.fna.tmp $tmpDir/compl.incompl.$cdhID.fna\n";
#	}

	if ($submitLocal && !-e "$GCdir/LOGandSUB/${COGdir}.clusN.log"){
		die "Can;t find $GCdir/LOGandSUB/${COGdir}.clusN.log\nDid merge happen?";
	}
	
		#move to final location
	if (!_stone_valid($moveStone, $cdhID)
			|| !-s "$OutD/$primaryClusterFNA" || !-s "$OutD/$primaryClusterCLS"){
		$cmd .= "#cp relevant files to outdir and zip the rest\n";
		$cmd .= "$mvBin $tmpDir/${primaryClusterFNA}* $OutD\n"
			unless (-s "$OutD/$primaryClusterFNA" && -s "$OutD/$primaryClusterCLS");
		$cmd .= "$mkdirBin -p $qsubDir/${COGdir}\n$cpBin $tmpDir/$COGdir/*.fna.c* $tmpDir/${COGdir}.clusN.log $qsubDir/${COGdir} 2>/dev/null || :\n" if (@COGlst > 0);
		$cmd .= _checkpoint_command($checkpointWriter, $moveStone, $cdhID, 'publish-catalog',
			"$OutD/$primaryClusterFNA", "$OutD/$primaryClusterCLS");
		if ($submitLocal){systemW $cmd;		$cmd = "";}
		die "Can't find valid $moveStone\n"
			if $submitLocal && !_stone_valid($moveStone, $cdhID);

	}
	if ($submitLocal && (!_stone_valid($moveStone, $cdhID)
			|| !-s "$OutD/$primaryClusterFNA" || !-s "$OutD/$primaryClusterCLS")) {
		die "GC Files not found at final location $OutD; missing $moveStone\n";
	}
	

	
	my @matDeps = ();
	#calc gene matrix.. can as well be run later on finished file..
	#requires genes2row file
	if (!_stone_valid($matrixSton, $cdhID) && $doGeneMatrix){
		my $numCorL = 4;
		if ($submitLocal){die"Can;t find $OutD/$primaryClusterCLS" unless (-e "$OutD/$primaryClusterCLS");}
		my @matrixCommands = _gene_matrix_commands($OutD, $assDirs, $numCorL);
		my $doneCommand = _checkpoint_command($checkpointWriter, $matrixSton, $cdhID, 'gene-matrices',
			"$OutD/$countMatrixF.gz", "$OutD/$countMatrixP.genes2rows.txt",
			"$OutD/Mat.cov.mat.gz", "$OutD/Mat.med.mat.gz");
		if ($submitLocal){
			my $tmpSHDD = $QSBoptHR->{tmpSpace}; $QSBoptHR->{tmpSpace} = "0";
			my @matrix_jobs;
			for my $i (0 .. $#matrixCommands) {
				my $job = $i + 1;
				my ($dep, $qcmd) = qsubSystem($qsubDir."genemat$job.sh", $matrixCommands[$i],
					$numCorL, int($totMem3)."G", "GM$job", "", "", 1, [], $QSBoptHR);
				push @matrix_jobs, $dep;
			}
			$QSBoptHR->{tmpSpace} = $tmpSHDD;
			my ($done_dep, $done_cmd) = qsubSystem(
				$qsubDir."genemat.done.sh", $doneCommand, 1, "1G", "GMdone",
				join(";", @matrix_jobs), "", 1, [], $QSBoptHR
			);
			@matDeps = ($done_dep);
		} else {
			$cmd .= join("\n", @matrixCommands, $doneCommand);
		}
	}


	qsubSystemJobAlive( \@matDeps,$QSBoptHR ); 
	die "Matrices were not created or validated, $matrixSton\n" if ($submitLocal && !_stone_valid($matrixSton, $cdhID));
	#check matrix..
	my $matrixFile = "$OutD/$countMatrixF.gz";
	my $matrixSampleCountKnown =
		_stone_valid($matrixSton, $cdhID) && -s $matrixFile ? 1 : 0;
	my $matrixSampleCount;
	if ($matrixSampleCountKnown) {
		$matrixSampleCount = _matrix_sample_count($matrixFile);
		printL "Gene matrix contains $matrixSampleCount abundance sample column(s)\n";
	} elsif ($submitLocal) {
		die "Gene matrix is missing after its completion job: $matrixFile\n";
	} else {
		# Fire-and-forget mode may still be composing the command which creates the
		# matrix.  Canopy and MGS recount it when they actually run.
		$matrixSampleCount = $numSmpls;
		printL "Gene matrix is not materialized yet; using $matrixSampleCount mapped sample(s) only for command planning\n";
	}



	#get protein sequences for each gene & rewrite seq names to numbers
	unless (-e "$OutD/compl.incompl.$cdhID.prot.faa" && _stone_valid($protStone, $cdhID)){
		$cmd .= "$GCscr -mode protExtract -tmp $tmpDir -MGset $useGTDBmg -c $numCor3 -clusterID $cdhID -map \"?\" -o $OutD -extraGenesAA \"$extraRdsFAA\" -oldStyleFolders $oldNameFolders\n";
		$cmd .= _checkpoint_command($checkpointWriter, $protStone, $cdhID, 'extract-proteins', "$OutD/compl.incompl.$cdhID.prot.faa");
		#die "$cmd\n\n";
		if ($submitLocal){
			my $tmpSHDD = $QSBoptHR->{tmpSpace};	$QSBoptHR->{tmpSpace} = "0"; 
			my ($dep,$qcmd) = qsubSystem($qsubDir."protExtr.sh",$cmd,1,$totMem3."G","protExt","","",1,[],$QSBoptHR); @matDeps = ($dep);
			$QSBoptHR->{tmpSpace} =$tmpSHDD;
			#systemW $cmd;		
			$cmd = "";
			
		}
	}
	print "Waiting for protein extraction..\n";
	qsubSystemJobAlive( \@matDeps,$QSBoptHR ); 
	die "Prot extraction unsuccessful\n"
		if $submitLocal && !(_stone_valid($protStone, $cdhID) && -e "$OutD/compl.incompl.$cdhID.prot.faa");
	# Protein extraction rewrites both published core files to numeric identifiers.
	my $publishedCommand = _checkpoint_command($checkpointWriter, $moveStone, $cdhID,
		'publish-catalog', "$OutD/$primaryClusterFNA", "$OutD/$primaryClusterCLS");
	if ($submitLocal) { systemW $publishedCommand; } else { $cmd .= $publishedCommand; }
	#die;
	
	#now decluter based on proteins.
	if (!$matrixSampleCountKnown && !_stone_valid($declStone, $cdhID) && $doDecluter) {
		my $localExe = 1;
		# awk stops after the header, so pigz is killed by SIGPIPE. That is not an
		# input failure, but "set -eo pipefail" in the submitted script would treat
		# it as one, so absorb pigz's status before the pipe.
		$cmd .= 'matrix_sample_count=$( { ' . $pigzBin . ' -dc -- ' . _shell_quote($matrixFile)
			. ' || true; } | ' . $awkBin . q! -F '\t' 'NR == 1 { print NF - 1; exit }' )! . "\n";
		$cmd .= "case \"\$matrix_sample_count\" in ''|*[!0-9]*) echo 'Cannot determine gene-matrix sample count' >&2; exit 1;; esac\n";
		$cmd .= "if [ \"\$matrix_sample_count\" -gt 2 ]; then\n";
		$cmd .= "  $decluterGC $OutD $tmpDir $numCor $localExe $totMem3 $declStone $cdhID\n";
		$cmd .= "else\n  " . _checkpoint_command($checkpointWriter, $declStone, $cdhID, 'declutter-skipped-low-sample-count');
		$cmd .= "fi\n";
	} elsif ($matrixSampleCount > 2 && !_stone_valid($declStone, $cdhID) && $doDecluter){
		my $localExe=1;$localExe=0 if ($submitLocal);
		$cmd .= "$decluterGC $OutD $tmpDir $numCor $localExe $totMem3 $declStone $cdhID\n";
		#$cmd .= "touch $declStone\n";
		if ($submitLocal){systemW $cmd;		$cmd = "";}
		#$GCd/decluter/declut.stone
		die "Can't find valid $declStone\n" if ($submitLocal && !_stone_valid($declStone, $cdhID));
	}elsif (!$doDecluter){
		_touch_file($declStone, $cdhID, 'declutter-disabled') unless _stone_valid($declStone, $cdhID);
	} elsif ($matrixSampleCount <= 2) {
		_touch_file($declStone, $cdhID, 'declutter-skipped-low-sample-count') unless _stone_valid($declStone, $cdhID);
		printL "Skipping matrix decluttering for $matrixSampleCount sample column(s); at least 3 are required\n";
	}

	#get 100 marker genes
	my $depExtr = "";
	#single cores...
	if (!_stone_valid($FMGstone, $cdhID)){
		$cmd .= "#get marker genes and create matrices for these\n";
		$cmd .= "$extre100Scr $OutD $tmpDir/FMG1/ $cdhID\n";
		$cmd .= _checkpoint_command($checkpointWriter, $FMGstone, $cdhID, 'extract-marker-genes');
		if ($submitLocal) {
			my $tmpSHDD = $QSBoptHR->{tmpSpace};	$QSBoptHR->{tmpSpace} = "0";
			my ($dep,$qcmd) = qsubSystem($qsubDir."GC_ExtrE100.sh",$cmd,1,int($totMem3*2)."G","GCe100","","",1,[],$QSBoptHR);
			$QSBoptHR->{tmpSpace} =$tmpSHDD;
			$depExtr = $dep; $cmd = "";
		}
	}
	
	#start LCA for marker genes..
	
	unless (_stone_valid($cogLCAStone, $cdhID)){
		$cmd .= getProgPaths("MG_LCA_scr") . " -GCd $OutD -tmp $tmpDir/LCA/ -MGset $useGTDBmg -c $numCor ;\n" ;
		$cmd .= _checkpoint_command($checkpointWriter, $cogLCAStone, $cdhID, 'marker-lca');
		if ($submitLocal && !_stone_valid($cogLCAStone, $cdhID)){
			#this is now a control script, that submits further jobs..
			print "submitting MG LCA\n";
			my $tmpSHDD = $QSBoptHR->{tmpSpace};	$QSBoptHR->{tmpSpace} = "0"; 
			my ($dep1,$qcmd1) = qsubSystem($qsubDir."MG_LCA.sh",$cmd,1,"10G","MG_LCA",$depExtr,"",1,[],$QSBoptHR);
			$QSBoptHR->{tmpSpace} =$tmpSHDD;
#			my ($dep1,$qcmd1) = qsubSystem($qsubDir."MG_LCA.sh",$cmd,$numCor,int($totMem3/$numCor)."G","MG_LCA",$depExtr,"",1,[],$QSBoptHR);
			$depExtr = $dep1;$cmd="";
		}
	}
	#die;
	#and get specI's.. the road to SNP genes then
	#some dependencies..
	my $SIdep=""; 
	#deactivated for now, this part is no longer needed..
	if (0 && !_stone_valid($SIstone, $cdhID)){
		my $siScr = getProgPaths("specIGC_scr");
		$cmd .= "$siScr -GCd $OutD -cores $numCor3 -tmp $tmpDir/SI/ -MGset $useGTDBmg \n\n";

		$cmd .= _checkpoint_command($checkpointWriter, $SIstone, $cdhID, 'species-taxonomy');
		if ($submitLocal && $cmd ne ""){
			print "submitting specI tax abundance..\n";
			my $tmpSHDD = $QSBoptHR->{tmpSpace};	$QSBoptHR->{tmpSpace} = "0"; 
			my ($dep,$qcmd) = qsubSystem($qsubDir."specI_GC.sh",$cmd,1,int(5)."G","SIGC","$depExtr","",1,[],$QSBoptHR);
			$cmd="";$SIdep = $dep;
			$QSBoptHR->{tmpSpace} = $tmpSHDD;
		}
	}
	#and calculate kmer per gene
	if (!_stone_valid($geneStatsStone, $cdhID)){
		my $cmd1="";my $cmd3="";my $cmd2="";
		# kmerPerGene.pl writes no table when MATAF4 did not compute per-gene k-mers
		$cmd1 = "$kmerScr $OutD $numCor $cdhID\nif [ -e $OutD/$primaryClusterFNA.kmer ]; then ".bgzfCmd($numCor)." $OutD/$primaryClusterFNA.kmer; fi\n" unless (-e "$OutD/$primaryClusterFNA.kmer.gz");
		$cmd2 = "$GCcalc $OutD/$primaryClusterFNA $OutD/compl.incompl.$cdhID.fna.GC \n" unless (-e "$OutD/compl.incompl.$cdhID.fna.GC");
		$cmd3 = "$genelengthScript $OutD/$primaryClusterFNA $OutD/$primaryClusterFNA.length \n" unless (-e "$OutD/$primaryClusterFNA.length");
		if ($submitLocal){
			my $tmpSHDD = $QSBoptHR->{tmpSpace};	$QSBoptHR->{tmpSpace} = "0"; 
			my ($dep,$qcmd) = qsubSystem($qsubDir."GC_GC.sh",$cmd2,1,int(30/1)."G","GCGC","","",1,[],$QSBoptHR);
			my $dep2="";
			#my ($dep2,$qcmd2) = qsubSystem($qsubDir."kmer_GC.sh",$cmd1,1,int($totMem/1)."G","kmGC","","",1,[],$QSBoptHR);
			my ($dep3,$qcmd3) = qsubSystem($qsubDir."len_GC.sh",$cmd3,1,int(30/1)."G","leGC","","",1,[],$QSBoptHR);
			($dep,$qcmd) = qsubSystem($qsubDir."CheckGstats.sh",_checkpoint_command($checkpointWriter, $geneStatsStone, $cdhID, 'gene-statistics'),1,"1G","GeStats","$dep;$dep2;$dep3","",1,[],$QSBoptHR);
			$QSBoptHR->{tmpSpace} =$tmpSHDD;

		} else {
			$cmd .= $cmd1.$cmd2.$cmd3;
			$cmd .= _checkpoint_command($checkpointWriter, $geneStatsStone, $cdhID, 'gene-statistics');
		}
		#do not check since this is just running in the background till exhaustion..
		#die "Can't find $geneStatsStone\n" if ($submitLocal && !-e $geneStatsStone);
	}

	#MAG related..
	unless (_stone_valid($krakStone, $cdhID)) {
		my $stageCmd = "#taxonomic assignments of all genes via kraken\n";
		$stageCmd .= "$GCscr -mode kraken -MGset $useGTDBmg -o $OutD -c $numCor3 -clusterID $cdhID\n";
		$stageCmd .= _checkpoint_command($checkpointWriter, $krakStone, $cdhID, 'kraken-annotation');
		if ($submitLocal) {
			print "submitting kraken tax abundance..\n";
			my $tmpSHDD = $QSBoptHR->{tmpSpace};	$QSBoptHR->{tmpSpace} = "0";
			my ($dep,$qcmd) = qsubSystem($qsubDir."krak_GC.sh",$stageCmd,$numCor3,int($totMem5)."G","krakGC","","",1,[],$QSBoptHR);
			$QSBoptHR->{tmpSpace} =$tmpSHDD;
		} else {
			$cmd .= $stageCmd;
		}
	}
	
	#functional annotations.. just run some by default
	#a changed database list, aligner or cutoff invalidates the functional stone (per-database products are checked in geneCatFunc)
	#legacy empty stones carry no parameters, so they no longer count as valid; -redoFunc 1 forces the stage
	#the subprocess gets the scheduler and tmp dirs of this run, so its split/chunk dirs are the ones this run manages
	my $funcFwd = " -tmp " . _shell_quote($tmpDir) . " -glbTmp " . _shell_quote($GLBtmp);
	$funcFwd .= " -submSystem $submSys" if ($submSys ne "");
	#a stage whose jobs from an earlier run are still queued or running is not submitted again (also not with -redoFunc)
	my $funcBusy = _stageInFlight('FuncAssign');
	my $emapBusy = _stageInFlight('FuncEMAP');
	print "$funcBusy\n" if ($funcBusy ne "");
	print "$emapBusy\n" if ($emapBusy ne "");
	if ($funcBusy eq "" && ($redoFunc || !(-s $funcStone && checkpoint_valid($funcStone, parameters => { cluster_id => $cdhID, _funcStoneParams() })))) {
		my $stageCmd = "#functional assignments of all genes via diamond\n";
		$stageCmd .= "$GCscr -mode FuncAssign -MGset $useGTDBmg -o $OutD -c $numCor3 -clusterID $cdhID -functDB $curDB_o -functAligner $funcAligner -fastaSplit $fastaSplits -fastaSplitBigDB $fastaSplitsBig -FuncMinBitSc $minBitSc -FuncMinAlLeng $minAlLeng -FuncMinPercSbjCov $minPercSbjCov -FuncMinPercQueryCov $minPercQueryCov -FuncMinPerID $minPerID -FuncMinEVal $minEVal -redoFunc $redoFunc$funcFwd -stone $funcStone\n";
		if ($submitLocal) {
			print "submitting diamond func abundance..\n";
			$QSBoptHR->{useLongQueue} = 1; #the controller supervises the stage's jobs until all finished
			my ($dep,$qcmd) = qsubSystem($qsubDir."func_GC.sh",$stageCmd,1,int($totMem3)."G","funcGC","","",1,[],$QSBoptHR);
		} else {
			$cmd .= $stageCmd;
		}
	}


	#annotations from other eggNOG-mapper data (eggNOGm_path_DB changed, e.g. eggNOG 5 -> 7) are redone
	my $emapDataChanged = _emapDataChanged($GCdir);
	print "eggNOG-mapper data (eggNOGm_path_DB) changed since the catalog was annotated: re-annotating\n"
		if ($emapDataChanged && $emapBusy eq "");
	if ($emapBusy eq "" && ($emapDataChanged || !(-s $emapStone && _stone_valid($emapStone, $cdhID)))) { #legacy empty stone: rerun once to build the KO/module tables
		retry_unlink($emapStone, label => 'invalidate stale eggNOG checkpoint')
			if -e $emapStone;
		my $stageCmd = "#functional assignments via eggNOGmapper\n";
		#-c: cores (and emapper --cpu) per chunk job. eggNOG-mapper v3 also annotates in parallel (2.x had a single-core
		#final step); DIAMOND peak ~ 4 x 6 + 23 GB / 2 + 0.5 GB per thread = 41.5 GB with 12 threads, within the 55 GB jobs
		$stageCmd .= "$GCscr -mode FuncEMAP -MGset $useGTDBmg -o $OutD -c 12 -clusterID $cdhID$funcFwd -stone $emapStone \n";
		if ($submitLocal) {
			print "submitting eggNOGmapper func abundance..\n";
			$QSBoptHR->{useLongQueue} = 1; #the controller supervises the stage's jobs until all finished
			my ($dep,$qcmd) = qsubSystem($qsubDir."emap_GC.sh",$stageCmd,1,int($totMem3)."G","emapGC","","",1,[],$QSBoptHR);
		} else {
			$cmd .= $stageCmd;
		}
	}
	
	
	
	#die;

	
	my $CANdep="";
	if (!$doMags && !_stone_valid($canopyStone, $cdhID)) {
		_touch_file($canopyStone, $cdhID, 'canopy-disabled');
	} elsif ($matrixSampleCountKnown && $matrixSampleCount < $minCanopySamples
			&& !_stone_valid($canopyStone, $cdhID)) {
		$CANdep = canopyCluster($GCdir, "$tmpDir/cano/", $numCor, $canopyStone);
		printL "Skipping Canopy clustering for $matrixSampleCount matrix samples (minimum $minCanopySamples)\n";
	} elsif ($doMags && !_stone_valid($canopyStone, $cdhID)) {
		if ($submitLocal) {
			print "submitting canopy clustering..\n";
			$CANdep = canopyCluster($GCdir,"$tmpDir/cano/",$numCor,$canopyStone);
		} else {
			$cmd .= "#Canopy clustering\n";
			$cmd .= "$GCscr -mode CANOPY -o $OutD -c $numCor -tmp $tmpDir/MGS -clusterID $cdhID -canopyAutoCorr $canopyAutoCorr -stone $canopyStone\n";
		}
		#this needs to call the canopy function here, in order to get the correct dependency for the canopy call..
		#my ($dep,$qcmd) = qsubSystem($qsubDir."canopy_GC.sh",$cmd,$numCor,int($totMem3/$numCor)."G","canGC","","",1,[],$QSBoptHR);
		#$CANdep = $dep;
	}
	$cmd .= "\n" . _checkpoint_command($checkpointWriter, $preMGSstone, $cdhID, 'pre-mgs');
	my $canopyExpectedDir = getCanopyDir($OutD);
	#$cmd .= "#MetaBat2 single sample (sample group) MAGs\n";
	#cross compare MB2, extract more genes via canopy, fix via correlation stats
	$cmd .= "\n\n";
	$cmd .= "echo \"cleaning up B0 tmp dir\"\n$rmBin -rf $bdir\n"; #not really needed any longer
	#die $cmd;
	#single cores...
	if ($submitLocal){systemW $cmd;		$cmd = "";}
	$cmd .= "\n\n#next step - MAG creation\n#MGS and MAG creation - can take awhile...\n";
	$cmd .= "#" unless ($doMags);
	#mem before was $totMem, but this is more a limiatation of checkM that should be used..
	
	#estimate ram size..
	my $MGSoutD = "$OutD/Bin_${binnerShrt}/"; 
	#if ($submitLocal){systemW $cmd;		$cmd = "";}
	if (-e $qsubDir."MGS.sh"){
		my $tmpS = "";
		if (open my $old_mgs_fh, '<', $qsubDir."MGS.sh") {
			$tmpS = join '', grep { !/^\s*#/ } <$old_mgs_fh>;
			warn "Cannot close prior MGS submission script $qsubDir"."MGS.sh: $!\n"
				unless close $old_mgs_fh;
		} else {
			warn "Cannot inspect prior MGS submission script $qsubDir"."MGS.sh: $!; using the current output directory\n";
		}
		my $oldOutD = _command_option_value($tmpS, '-outD');
		if (defined $oldOutD) {
			my $oldBinner = _command_option_value($tmpS, '-binSpeciesMG');
			my $oldGCd = _command_option_value($tmpS, '-GCd');
			my $oldClusterID = _command_option_value($tmpS, '-clusterID');
			my $oldGCdIdentity = _catalog_path_for_compare($oldGCd);
			my $currentGCdIdentity = _catalog_path_for_compare($OutD);
			if (defined($oldBinner) && $oldBinner =~ /^\d+$/ && $oldBinner == $binSpeciesMG
					&& defined($oldGCdIdentity) && defined($currentGCdIdentity)
					&& $oldGCdIdentity eq $currentGCdIdentity
					&& defined($oldClusterID) && $oldClusterID =~ /^\d+$/ && $oldClusterID == $cdhID) {
				$MGSoutD = $oldOutD;
			} else {
				warn "Ignoring stale MGS output directory $oldOutD from a command with a different binner, catalogue, or cluster identity\n";
			}
		}
	}
	my $canoStr = "-canopies " . _shell_quote("$canopyExpectedDir/clusters.txt") . " ";
	$canoStr = "" if ($matrixSampleCountKnown && $matrixSampleCount < $minCanopySamples);
	#$cmd .= "#wait for eggnogmapper to finish\nuntil [ -f $emapStone ];do sleep 5; done\n" unless (-e $emapStone);
	$cmd .= "$magPi -mem 150 -GCd " . _shell_quote($OutD)
		. " -tmp " . _shell_quote("$tmpDir/MAGs/")
		. " -bottleneckCores $numCor $canoStr-strains $doStrains -SNPcaller $SNPcaller"
		. " -useCheckM2 $useCheckM2 -useCheckM1 $useCheckM1 -wait4stone " . _shell_quote($emapStone)
		. " -wait4funcStone " . _shell_quote($funcStone)
		. " -funcTables " . _shell_quote($funcTablesSpec) . " -funcTablesModules " . _shell_quote($funcTablesModules)
		. " -binSpeciesMG $binSpeciesMG -ignoreIncompleteMAGs $ignoreIncompleteMAGs"
		. " -MGset $useGTDBmg -clusterID $cdhID -outD " . _shell_quote($MGSoutD) . "\n";

	if ($submitLocal && $cmd ne ""){
		print "Submitting downstream MGS workflow\n";
		my $idx_file = "$OutD/$primaryClusterCLS.idx";
		die "Cannot size missing cluster index $idx_file\n" unless -e $idx_file;
		my $idxFileSize = -s $idx_file; $idxFileSize /= (1024*1024 * 1024); #bytes to GB
		$QSBoptHR->{useLongQueue} = 1;
		#is a single core script, should be treated and submitted differently from gene cat script 
		my $tmpSHDD = $QSBoptHR->{tmpSpace};	$QSBoptHR->{tmpSpace} = "0"; 
		
		my ($dep,$qcmd) = qsubSystem($qsubDir."MGS.sh",$cmd,1,int($idxFileSize*10+15)."G","MGSgc",$CANdep.";".$depExtr,"",1,[],$QSBoptHR); $cmd="";
		$QSBoptHR->{tmpSpace} =$tmpSHDD;
		$QSBoptHR->{useLongQueue} = 0;

	}

	#$cmd .= "$magPi $GCd $tmpDir/MAGs $numCor\n";
	#add gc calcs
	#these incompletes have to be added to big gene catalog in last step by themselves (avoid mis-center clustering

	#tabix prep of matrix
	#tabix doesn't work properly.. use sed idx'ing instead
	#$cmd.= "$bgzipBin $OutD/Matrix.mat\n" ;
	#$cmd.= "$tabixBin -S 1 -s 1 $OutD/Matrix.mat.gz\n";
	#die $cmd."\n";
	#with -submitLocal 0 the functional stages above only submitted their jobs, which may still be queued:
	#keep their catalog split and chunk outputs (their own final jobs remove them)
	$cmd .= "if [ -d $tmpDir ]; then find $tmpDir -mindepth 1 -maxdepth 1 ! -name 'funcSplit_*' ! -name 'GCanno_*' ! -name 'eggNOGmapper_*' -exec $rmBin -rf {} +; fi\n";
	
	$cmd .= "\n\necho \"=======================================\"\necho \"Finished Gene Catalog script\"\necho \"=======================================\"\n\n";
	my $jobName = "CD_$nm";
	
	#die "$cmd\n";


	if (!$submitLocal){
		print "Preparing gene-catalog workflow script: $qsubDir/CDHITexe.sh\n";
		my $jobd = "";
		$QSBoptHR->{useLongQueue} = 1;
		my ($dep,$qcmd) = qsubSystem($qsubDir."CDHITexe.sh",$cmd,$numCor,int($totMem)."G",$jobName,$jobd,"",$qsubNow,[],$QSBoptHR);
	}
	#die ($cmd);
	
}

sub ntMatchGC{
	my ($GCdir,$refDB,$out) = @_;
	die "No -refDB given\n" if ($refDB eq "");
	die "No -GCd given\n" if ($GCdir eq "");
	die "No -out given\n" if ($out eq "");
	my $pctID = 0.1; my $pctCov=0.75; my $mapQual=15;
	my $smtBin = getProgPaths("samtools");
	my $bamfilter = getProgPaths("bamFilter_scr");
	my $geneFNA = "$GCdir/$primaryClusterFNA";
	die "Reference database does not exist: $refDB\n" unless -f $refDB;
	die "Gene catalog FASTA does not exist: $geneFNA\n" unless -s $geneFNA;
	my $outD = dirname($out);
	make_path($outD) unless -d $outD;
	my $iTO = "$out.bam";
	my $iTO2 = "$out.txt";
	my ($tmpCmd,$bwtIdxT) =  buildMapperIdx($refDB,$numCor,1,3);
	my $cmd = "";
	$cmd .= "$tmpCmd\n";
	my $mini2Base = "$mini2Bin -2 -a -t $numCor --secondary=no -Y -x asm20 "; #--sam-hit-only
	#samtools compresses alongside minimap2 in the same $numCor-core job: a quarter of the cores
	my $smtCores = int($numCor / 4); $smtCores = 1 if ($smtCores < 1);
	$cmd .= "$mini2Base $bwtIdxT $geneFNA | $bamfilter $pctID $pctCov $mapQual | $smtBin view -b1 -@ $smtCores -F 4 - > $iTO\n";
	#die "$cmd\n\n";
	#convert bam to txt file
	$cmd .= "$smtBin view $iTO | $cutBin -f1,3 > $iTO2 \n";

	$cmd .= "$rareBin sumMat -i $GCdir/$countMatrixF.gz -o $out.mat -t $numCor -refD $iTO2 \n"; #$rtkFunDelims
	my ($dep,$qcmd) = qsubSystem($qsubDir."NucMap.sh",$cmd,$numCor,int($totMem5)."G","IDXmGC","","",1,[],$QSBoptHR);
	#die $cmd;
}

sub addingSmpls{
	my ($startSmpl,$stopSmpl,$batch) = @_;
	print "Collating gene-catalog sample batch $batch (map indexes $startSmpl.." . ($stopSmpl - 1) . ")\n";
	my @skippedSmpls;my $wrongSmplNms = ""; my @rmSrcDirs;
	my %uniqueSampleNames; 	my $doubleSmplWarnString = ""; 
	my $wrongSmplWarnCount = 0; my $doubleSmplWarnCount = 0;
	my $skippedInputExamples = 0;
	my $reportSkippedInput = sub {
		my ($message) = @_;
		$skippedInputExamples++;
		warn "$message\n" if $skippedInputExamples <= 5;
		warn "No more skipped-sample input examples will be shown; see the batch summary and Missed_samples report\n"
			if $skippedInputExamples == 6;
	};
	my $combinedMembersSkipped = 0;
	my $emptySamplesSkipped = 0;
	my $processedAssemblies = 0;
	open QLOG, '>', "$qsubDir/GeneCompleteness.txt.$batch"
		or die "Cannot open $qsubDir/GeneCompleteness.txt.$batch: $!\n";
	#print QLOG "Smpl\tComplete\t3'_compl\t5'_compl\tIncomplete\tTotalGenes\n";

	my %allFMGs; #stores FMGs, seperated by COG subsets 
	my $OFcompl = "$tmpDir/compl.fna.gz";my $OFincompl = "$tmpDir/incompl.fna.gz";my $OF5in = "$tmpDir/5Pcompl.fna.gz";my $OF3in = "$tmpDir/3Pcompl.fna.gz";
	my $OFcomplF = "$bdir/compl.fna.gz";my $OFincomplF = "$bdir/incompl.fna.gz";my $OF5inF = "$bdir/5Pcompl.fna.gz";my $OF3inF = "$bdir/3Pcompl.fna.gz";
	#prep system
	make_path($tmpDir) unless -d $tmpDir;
	make_path($bdir) unless -d $bdir;
	my ($OC, $OCpartial) = _new_gzip_output("$OFcompl.$batch");
	my ($O5, $O5partial) = _new_gzip_output("$OF5in.$batch");
	my ($O3, $O3partial) = _new_gzip_output("$OF3in.$batch");
	my ($OI, $OIpartial) = _new_gzip_output("$OFincompl.$batch");
	print "Writing compressed batch FASTA files directly\n";

	#now really add all files together
	my $JNUM= -1; my @stopAndRedo=();
	my @missedSmpls=();
	#foreach my $smpl(@samples){
	for (my $JNUM=$startSmpl; $JNUM<$stopSmpl ; $JNUM++){
		next if ($JNUM >= @samples);
		my $smpl = $samples[$JNUM];
		#last if ($justCDhit==1);
		my $dir2rd = $map{$smpl}{wrdir};
		$dir2rd = $map{$smpl}{prefix} if ($dir2rd eq "");
		#die "\n".$smpl."X\n";
		if ($map{$smpl}{ExcludeAssem} eq "1"){next;}
		if ($dir2rd eq "" ){#very specific read dir..
			if ($map{$smpl}{SupportReads} ne ""){
				$dir2rd = "$GCdir$smpl/";	
			}elsif (!$requireAllAssemblies){
				$reportSkippedInput->("No valid input path for $smpl; skipping sample");
				push(@missedSmpls, $smpl);next;
			} else {
				die "Can't find valid path for $smpl\n";
			}
		} 
		if (-e "$dir2rd/SMPL.empty"){
			$emptySamplesSkipped++;
			next;
		}
		
		#check if mult assembly and adapt
		my $assGo = 0;
		my $cAssGrp = $map{$smpl}{AssGroup};
		$AsGrps{$cAssGrp}{CntAss} ++;	
		if ($AsGrps{$cAssGrp}{CntAss}  >= $AsGrps{$cAssGrp}{CntAimAss} || 
				$map{$smpl}{assFinSmpl} eq $smpl){ 
			$assGo = 1;
		}
		unless ($assGo){$combinedMembersSkipped++; next;}
		my $SmplName = $map{$smpl}{SmplID};
		#$dir2rd = "/g/scb/bork/hildebra/SNP/SimuL/sample-0/";
		my $metaGD = "$dir2rd/assemblies/metag/";
		if (!-e "$metaGD/longReads.fasta.filt.sto" && !-e "$metaGD/scaffolds.fasta.filt") {
			my $assembly_pointer = "$dir2rd/assemblies/metag/assembly.txt";
			$metaGD = _read_single_line_file($assembly_pointer) if -e $assembly_pointer;
		}
		my $inFMGd = "$metaGD/ContigStats/FMG/";
		#print "\n$metaGD\n";
		#print "$dir2rd/assemblies/metag/scaffolds.fasta.filt\n";
		#print "$metaGD/scaffolds.fasta.filt";
		if ( !fileGZe("$metaGD/scaffolds.fasta.filt") && ! fileGZe("$metaGD/longReads.fasta.filt")){# && -d $inFMGd){
			my $message = "No usable assembly for $smpl in $metaGD (expected scaffolds.fasta.filt or longReads.fasta.filt)";
			die "$message\n" if $requireAllAssemblies;
			$reportSkippedInput->("$message; skipping sample");
			push(@skippedSmpls,$map{$smpl}{dir});
			push(@missedSmpls,$smpl);
			next;
		}
		my @missing_inputs;
		push @missing_inputs, "$metaGD/$path2nt" unless fileGZe("$metaGD/$path2nt");
		push @missing_inputs, "$metaGD/$path2gff" unless fileGZe("$metaGD/$path2gff");
		push @missing_inputs, "$metaGD/$path2FMGids"
			if $doFMGseparation && !-e "$metaGD/$path2FMGids";
		if (@missing_inputs) {
			my $message = "Missing required gene-catalog inputs for $smpl:\n" . join("\n", @missing_inputs);
			die "$message\n" if $requireAllAssemblies;
			$reportSkippedInput->("$message\nSkipping sample because -requireAllAssemblies 0 was selected");
			push(@missedSmpls,$smpl);
			next;
		}

		#next;
		#print LOG "==== ".$dir2rd." ====\n";
		my $inGenesF = "$metaGD/$path2nt";
		my @scnts = (0,0,0,0,0);
		my $gffHref= readGFF("$metaGD/$path2gff");
		my %gff = %{$gffHref};
		my %curFMGs; #FMGs and their ID
		my %curFMGsTag; #checks that all FMGs were present in fasta.. can point to corrupted files
		my $FMGfile = "$metaGD/$path2FMGids";
		if ($doFMGseparation){
			open I, "<$FMGfile" or die "cant open FMGids:\n$FMGfile\n";
			my $cnt = 0;
			while (my $line = <I>){
				chomp $line; my @spl = split(/\s+/,$line); #MM1__C104459_L=563;_1 COG0552
				if ($cnt ==0 ){ 
					die "wrong FMGid: $line\n" unless ($spl[0] =~ m/(^.*)__C/);
					#check that samples was only used once
					if (!$oldNameFolders && $SmplName ne $1 && !exists($map{altNms}{$1})){
						my $errStr = "expected Sample name $SmplName, found $1\n";
						$wrongSmplWarnCount++;
						$wrongSmplNms .= $errStr if $wrongSmplWarnCount <= 5;
						push (@rmSrcDirs, $dir2rd,$metaGD) ;
					}
					if (exists($uniqueSampleNames{$1})){
						my $errStr = "$dir2rd: Can't use sample names twice: $1\n$spl[0]\ndblTo:$uniqueSampleNames{$1}\n";
						$doubleSmplWarnCount++;
						$doubleSmplWarnString .= $errStr if $doubleSmplWarnCount <= 5;
					} else { $uniqueSampleNames{$1} = $dir2rd;}
					
				}
				die "fasta headers are not in required format:$spl[0]\n$metaGD/$path2FMGids\n" unless ($spl[0] =~ m/.*__.*L=\d+=_\d/);
				$curFMGs{$spl[0]} = $spl[1];
				$curFMGsTag{$spl[0]} = 0;
				#die "$spl[0]\n";
				$cnt++;
			}	
			close I;
		}
		#split into buckets
		my $tooShrtCnt=0; my $prevSmpID = "";
		my $missingGffCount = 0;
		_for_each_fasta_record($inGenesF, qr/\|/, sub {
			my ($hd, $sequence) = @_;
			if (length($sequence) < $minGeneL && !exists $curFMGs{$hd}){$tooShrtCnt++;return;}
			die "fasta headers are not in required format:$hd\n$inGenesF\n" unless ($hd =~ m/.*__.*L=\d+=_\d/);
			my @spl = split /__/,$hd;
			if ($spl[0] ne $prevSmpID){if ($prevSmpID eq "") {$prevSmpID = $spl[0];} else {die "Mix of several samples?? $hd, $spl[0] detected, expected sample $prevSmpID !! Aborting\n\n";} }
			unless (exists $gff{$hd}){
				$missingGffCount++;
				warn "Missing GFF entry for $hd in $metaGD/$path2gff\n"
					if $missingGffCount <= 5;
				return;
			}
			die "Incorrect gene format for gene $hd \n in file $inGenesF\n"
				unless $gff{$hd} =~ m/;partial=(\d)(\d);/;
			my ($partial5, $partial3) = ($1, $2);
			if (exists $curFMGs{$hd} && $doFMGseparation){
				$allFMGs{$curFMGs{$hd}}{$hd} = $sequence; $scnts[4] ++;
				$curFMGsTag{$hd} = 1;
			} elsif ($partial5==0 && $partial3==0){ #complete genes
				print $OC ">".$hd."\n".$sequence."\n";
				$scnts[0] ++;
			} elsif ($partial5==0 && $partial3==1){ #3' complete
				print $O3 ">".$hd."\n".$sequence."\n";
				$scnts[1] ++;
			} elsif ($partial5==1 && $partial3==0){ #5' complete
				print $O5 ">".$hd."\n".$sequence."\n";
				$scnts[2] ++;
			} else { #gene fragments, just map
				print $OI ">".$hd."\n".$sequence."\n";
				$scnts[3] ++;
			}
		});
		if ($missingGffCount) {
			warn "No more missing-GFF examples will be shown for $smpl\n"
				if $missingGffCount > 5;
			warn "Sample $smpl has $missingGffCount gene(s) without GFF entries; source files were left untouched for inspection/repair\n";
			push(@stopAndRedo,$smpl);
		}
		
		
		my $totCnt = $scnts[0] + $scnts[1] + $scnts[2] + $scnts[3] ;
		my $ostr= "SmplID::$SmplName:$prevSmpID : ";
		if ($totCnt>0){
			$ostr .= $totCnt."+$scnts[4] genes: ".sprintf("%.3f",($scnts[0]/$totCnt*100)). "% complete, ";
			$ostr.=sprintf("%.1f",$scnts[1]/$totCnt*100)."% 3' compl, ";
			$ostr.=sprintf("%.1f",$scnts[2]/$totCnt*100). "% 5' compl, ";
			$ostr.=sprintf("%.1f",$scnts[3]/$totCnt*100). "% incompl, ";
			$ostr.=sprintf("%.1f",$tooShrtCnt). " < $minGeneL";
			
		} else {
			$ostr = "0 genes found.\n";
		}
		
		if ($doFMGseparation){
			my $FATALcnt=0;
			foreach my $k (keys %curFMGsTag){
				if ($curFMGsTag{$k} == 0){
					if ($FATALcnt <5) {
						warn "Predicted marker gene is absent from the assembly gene FASTA: $k\n";
					} elsif($FATALcnt == 5){
						warn "No more missing-marker-gene examples will be shown for $smpl\n";
					}
					$FATALcnt++;
				}
			}
			if ($FATALcnt){
				warn "Marker-gene/assembly prediction mismatch for $smpl: $FATALcnt of "
					. scalar(keys(%curFMGsTag)) . " predicted marker gene(s) are absent\n";
				#my $statFMH = stat($FMGfile) or die "Cannot stat $FMGfile: $!";
				#my $statGF = stat("$metaGD/scaffolds.fasta.filt") or die "Cannot stat $metaGD/scaffolds.fasta.filt: $!";
				
				warn "Marker-gene mismatch in $metaGD; source files were left untouched for inspection/repair\n";
				push(@stopAndRedo,$smpl);
			}
		}
		$processedAssemblies++;
		if ($processedAssemblies <= 5 || $processedAssemblies % 25 == 0) {
			print $ostr."\n";
		} elsif ($processedAssemblies == 6) {
			print "Per-sample completeness output is now shown every 25 assemblies; all rows are retained in GeneCompleteness.txt.$batch\n";
		}
		print QLOG "$SmplName\t$prevSmpID\t$scnts[0]\t$scnts[1]\t$scnts[2]\t$scnts[3]\t$totCnt\t$tooShrtCnt\n";
		$cnt++;

	}
	print "Batch $batch collation summary: $processedAssemblies assembly group(s) processed";
	print ", $combinedMembersSkipped non-final combined-assembly member(s) skipped"
		if $combinedMembersSkipped;
	print ", $emptySamplesSkipped sample(s) marked SMPL.empty skipped"
		if $emptySamplesSkipped;
	print "\n";
	if (@missedSmpls){
		my $missed_file = "$qsubDir/Missed_samples.txt.$batch";
		open SMR, '>', $missed_file or die "Cannot open $missed_file: $!\n";
		print SMR join("\n",@missedSmpls), "\n" or die "Cannot write $missed_file: $!\n";
		close SMR or die "Cannot close $missed_file: $!\n";
		print scalar(@missedSmpls) . " sample(s) lacked assembly/gene predictions: "
			. _preview_list(\@missedSmpls, 10) . "\n";
		print "Complete list: $missed_file\n";

	}
	if ($doubleSmplWarnCount || $wrongSmplWarnCount){
		warn "Unrecoverable sample-name conflicts occurred\n";
		warn "Recommended to remove: \n'rm -r @rmSrcDirs'\n\n" if (@rmSrcDirs > 0);
		warn $doubleSmplWarnString if $doubleSmplWarnCount;
		warn "No more duplicate-sample-name examples will be shown ($doubleSmplWarnCount total)\n"
			if $doubleSmplWarnCount > 5;
		warn $wrongSmplNms if $wrongSmplWarnCount;
		warn "No more unexpected-sample-name examples will be shown ($wrongSmplWarnCount total)\n"
			if $wrongSmplWarnCount > 5;
		warn "Gene collation is incomplete and will abort after the diagnostic summary\n";
		push(@stopAndRedo,"unspecific");
		
		#exit(21);
	}
	if (@stopAndRedo){
		my %seen_problem;
		@stopAndRedo = grep { !$seen_problem{$_}++ } @stopAndRedo;
		print "Something went wrong while extracting metagenomic genes. Source assemblies were not modified; inspect/repair them and rerun MATAFILER.\n";
		print "Potentially problematic samples (" . scalar(@stopAndRedo) . "): "
			. _preview_list(\@stopAndRedo, 10) . "\n";
		return 1;
	}

	#any extra reads (e.g. from ref genomes?)


	if ($batch == 0 && $extraRdsFNA ne ""){
		my $xcnts = 0; my $tooShrtCnt=0;
		_for_each_fasta_record($extraRdsFNA, qr/\|/, sub {
			my ($hd, $sequence) = @_;
			if (length($sequence) < $minGeneL){$tooShrtCnt++;return;}
			my $shrtHd = $hd; $shrtHd =~ s/\s.*//;
			#
			#just assume that every gene is complete
			print $OC ">".$shrtHd."\n".$sequence."\n";
			$xcnts ++;
		});
		print "Added $xcnts genes from external source\nSkipped $tooShrtCnt Genes (too short $minGeneL)\n";
		print QLOG "Added $xcnts genes from external source\n";
	}
	_publish_gzip_output($O3, $O3partial, "$OF3in.$batch");
	_publish_gzip_output($OC, $OCpartial, "$OFcompl.$batch");
	_publish_gzip_output($O5, $O5partial, "$OF5in.$batch");
	_publish_gzip_output($OI, $OIpartial, "$OFincompl.$batch");
	close QLOG;

	print scalar(@skippedSmpls) . " sample(s) were skipped because no usable assembly was available\n"
		if @skippedSmpls;

	#die();
	#write marker genes separate
	foreach my $cog (keys (%allFMGs)){
		make_path("$bdir/$COGdir/") unless -d "$bdir/$COGdir/";
		my %cogFMG = %{$allFMGs{$cog}};
		my $ccogf = "$tmpDir/$COGdir/preclus.$cog.fna";
		open Ox,">$ccogf.$batch" or die "Can't open COG output file $ccogf.$batch\n";
		#$FMGfileList{$cog} =  "$ccogf";
		foreach my $geK (sort { length($cogFMG{$b}) <=> length($cogFMG{$a}) } keys %cogFMG) {
			print Ox ">".$geK."\n".$cogFMG{$geK}."\n";
		}
		close Ox;
	}

#	die;
	#already in this process start appending files.. faster than waiting..
	print "###\n###\n###\nData collection finished.. adding to main files\n###\n";
	my @transferFiles = ($OFcompl,$OFincompl,$OF5in,$OF3in);
	my @destFiles = ($OFcomplF,$OFincomplF,$OF5inF,$OF3inF);
	
	for (my $i=0;$i<@transferFiles;$i++){
		my $curTransfer = $transferFiles[$i];
		my $dest = $destFiles[$i];
		my $lockFile = $curTransfer.".lock";
		my $source = "$curTransfer.$batch";
		# A resubmitted batch must not append the same genes twice.
		my $marker = "$source.appended";
		if (-e $marker) {
			print "$source was already appended to $dest by an earlier attempt\n";
			retry_unlink($source, label => 'remove already-transferred gene-catalog batch');
			next;
		}
		print "Appending $source to $dest\n";
		_append_file_locked($source, $dest, $lockFile, $marker);
	}
	return 0;
}

sub _reset_collation_outputs {
	my ($bucket_dir, $temporary_dir, $log_dir, $marker_dir) = @_;
	_safe_reset_dir($bucket_dir, 'gene-catalog collation');
	_safe_reset_dir(File::Spec->catdir($temporary_dir, $marker_dir), 'marker collation');
	for my $kind (qw(compl incompl 5Pcompl 3Pcompl)) {
		retry_unlink(File::Spec->catfile($temporary_dir, "$kind.fna.gz.$_"),
			label => 'remove interrupted collation lock') for qw(lock lock.break);
	}
	if (opendir my $scratch, $temporary_dir) {
		my @markers = grep { /^(?:compl|incompl|5Pcompl|3Pcompl)\.fna\.gz\.\d+\.appended$/ } readdir $scratch;
		closedir $scratch;
		retry_unlink(File::Spec->catfile($temporary_dir, $_), label => 'remove stale append marker')
			for @markers;
	}
	opendir my $logs, $log_dir or die "Cannot open $log_dir: $!\n";
	my @obsolete = grep { /^(?:GeneCompleteness\.txt\.\d+|Missed_samples\.txt(?:\.\d+)?)$/ } readdir $logs;
	closedir $logs or die "Cannot close $log_dir: $!\n";
	retry_unlink(File::Spec->catfile($log_dir, $_), label => 'remove interrupted batch report') for @obsolete;
}

# ---- supervision of the parallel sample-collation (subprepSmpls) batches ----
# The controller itself watches every batch job instead of submitting a
# dependent "check" job: a dependent job with afterok never starts when a single
# batch fails, silently blocking the whole pipeline. Each batch job writes
# geneCat.subprepSmpls.batch-N.heartbeat.tsv (status=completed on a clean exit,
# see the END block) and .failure.tsv (with the die message) into $qsubDir, so
# those records - not the scheduler's exit code - decide success. A job that
# leaves the queue without a completed record was killed (OOM, time limit, node
# failure) and is resubmitted, with more memory when it looks like an OOM kill.

sub _prep_record_paths {
	my ($batch) = @_;
	my $tag = "geneCat.subprepSmpls.batch-$batch";
	return ("$qsubDir/$tag.heartbeat.tsv", "$qsubDir/$tag.failure.tsv");
}

sub _prep_batch_range {
	my ($batch, $total, $batches) = @_;
	# Multiply before dividing: e.g. 2008/11*11 evaluates to 2007.99.. and
	# int() then silently dropped the last sample.
	return (int($total * $batch / $batches), int($total * (1 + $batch) / $batches));
}

sub _tail_lines {
	my ($path, $count) = @_;
	return () unless defined($path) && -s $path;
	open my $in, '<', $path or return ();
	my @ring;
	while (my $line = <$in>) {
		$line =~ s/[\r\n]+\z//;
		next unless $line =~ /\S/;
		$line = substr($line, 0, 300) . ' [...]' if length($line) > 300;
		push @ring, $line;
		shift @ring if @ring > $count;
	}
	close $in;
	return @ring;
}

sub _prep_job_accounting {
	my ($job_id, $optHR) = @_;
	return {} unless ($optHR->{qmode} // '') eq 'slurm' && defined($job_id) && $job_id =~ /^\d+$/;
	my $command = "sacct -X -n -P -j $job_id --format=State,ExitCode,Elapsed";
	my ($output, $status);
	if ($optHR->{jobAccountingRunner}) {
		($output, $status) = $optHR->{jobAccountingRunner}->($command);
	} else {
		$output = `$command 2>&1`;
		$status = $?;
	}
	return {} if $status || !defined($output);
	my ($line) = grep { /\S/ } split /\n/, $output;
	return {} unless defined $line;
	my ($state, $exit, $elapsed) = map { defined $_ ? $_ : '' } split /\|/, $line, 3;
	$state =~ s/^\s+//; $state =~ s/[\s+].*$//;
	$state = uc $state;
	return {
		state => $state, exit => $exit, elapsed => $elapsed,
		summary => "scheduler state $state, exit code $exit, run time $elapsed",
	};
}

# Decide whether a batch whose job left the queue succeeded. Returns a hash:
# ok, or reason/retryable/oom/scheduler/output for the report.
sub _prep_batch_outcome {
	my ($batch, $job_id, $script, %o) = @_;
	my ($heartbeat_file, $failure_file) = _prep_record_paths($batch);
	my ($heartbeat, $failure);
	my $tries = defined $o{settle_tries} ? $o{settle_tries} : 4;
	for my $try (0 .. $tries) {
		$heartbeat = read_workflow_record($heartbeat_file);
		$failure = read_workflow_record($failure_file);
		last if $failure || ($heartbeat && $heartbeat->{status} eq 'completed');
		# Shared filesystems can show a finished job's records a few seconds late.
		sleep(defined $o{settle_seconds} ? $o{settle_seconds} : 5) if $try < $tries;
	}
	return {ok => 1} if !$failure && $heartbeat && $heartbeat->{status} eq 'completed';

	my %result = (ok => 0, retryable => 1, oom => 0);
	if ($failure) {
		$result{reason} = "batch reported failure in stage '" . ($failure->{stage} // '?') . "': "
			. (length($failure->{reason} // '') ? $failure->{reason} : 'no reason recorded');
		# Exit 33 = data problem found while collating (sample-name conflicts,
		# marker-gene mismatches); another attempt would fail identically.
		$result{retryable} = 0 if $result{reason} =~ /controller exit status 33\b/;
	} elsif ($heartbeat) {
		$result{reason} = "job left the queue while still in stage '" . ($heartbeat->{stage} // '?')
			. "' with no completion record (last heartbeat "
			. scalar(localtime($heartbeat->{timestamp} || 0))
			. "); it was most likely killed by the scheduler (memory, time limit or node failure)";
		$result{oom} = 1;
	} else {
		$result{reason} = "job left the queue without ever starting the batch (no heartbeat written)";
	}
	my $accounting = _prep_job_accounting($job_id, $o{opts});
	if ($accounting->{state}) {
		$result{scheduler} = $accounting->{summary};
		$result{oom} = 1 if $accounting->{state} =~ /^OUT_OF_M/;
		$result{oom} = 0 if $accounting->{state} =~ /^(?:COMPLETED|TIMEOUT|NODE_FAIL|CANCELLED)/;
	}
	my @output = _tail_lines("$script.etxt", 8);
	@output = _tail_lines("$script.otxt", 5) unless @output;
	$result{output} = \@output;
	$result{output_file} = "$script.etxt";
	return \%result;
}

sub _prep_failure_report {
	my ($batch, $state, $describe) = @_;
	my $last = $state->{failures}[-1];
	my @lines = ("Sample preprocessing batch $batch failed"
		. " after $state->{attempts} attempt(s)" . ($describe ? " ($describe)" : '') . ":");
	push @lines, "  job(s): " . join(', ', @{$state->{jobs}});
	push @lines, "  reason: $last->{reason}";
	push @lines, "  scheduler: $last->{scheduler}" if $last->{scheduler};
	if (@{$last->{output} || []}) {
		push @lines, "  last lines of $last->{output_file}:";
		push @lines, map { "    | $_" } @{$last->{output}};
	}
	push @lines, "  retrying was skipped: this is not a transient error" unless $last->{retryable};
	return join("\n", @lines) . "\n";
}

# %o: count, memory (GB), max_attempts, rtag, describe(batch), submit(batch,
# attempt, memory_gb) -> job id, cleanup(batch, attempt), outcome(batch, job,
# attempt) -> hash, wait(\@jobs) -> \@still_queued, pause(seconds).
sub _supervise_prep_batches {
	my (%o) = @_;
	my $max_attempts = $o{max_attempts} || 3;
	my $rtag = defined $o{rtag} ? $o{rtag} : '';
	my %state = map { $_ => {attempts => 0, memory => $o{memory}, jobs => [], failures => []} }
		0 .. $o{count} - 1;
	my (%pending, %running, %failed, %done, %retried);
	$pending{$_} = 1 for keys %state;
	my $announced_done = -1;
	while (%pending || %running) {
		for my $batch (sort { $a <=> $b } keys %pending) {
			my $s = $state{$batch};
			$o{cleanup}->($batch, $s->{attempts});
			$s->{attempts}++;
			my $job = $o{submit}->($batch, $s->{attempts}, $s->{memory});
			if (defined($job) && $job ne '' && submissionDependencyDeferred($job)) {
				$s->{attempts}--; # postponed by the concurrent-job limit, not an attempt
				next;
			}
			delete $pending{$batch};
			if (!defined($job) || $job eq '' || submissionDependencyFailed($job)) {
				my $result = {ok => 0, retryable => 0, reason => 'the scheduler rejected the submission'};
				push @{$s->{failures}}, $result;
				$failed{$batch} = 1;
				next;
			}
			push @{$s->{jobs}}, do { (my $bare = $job) =~ s/^\Q$rtag\E//; $bare };
			$running{$batch} = $job;
		}
		unless (%running) {
			$o{pause}->(30) if %pending; # only deferred submissions are left
			next;
		}
		my $queued = $o{wait}->([values %running]) || [];
		my %alive = map { $_ => 1 } @{$queued};
		for my $batch (sort { $a <=> $b } keys %running) {
			(my $bare = $running{$batch}) =~ s/^\Q$rtag\E//;
			next if $alive{$bare};
			my $job = delete $running{$batch};
			my $s = $state{$batch};
			my $result = $o{outcome}->($batch, $bare, $s->{attempts});
			if ($result->{ok}) {
				$done{$batch} = 1;
				next;
			}
			push @{$s->{failures}}, $result;
			warn "Preprocessing batch $batch (job $bare) failed on attempt $s->{attempts}/$max_attempts: $result->{reason}\n";
			if ($result->{retryable} && $s->{attempts} < $max_attempts) {
				if ($result->{oom}) {
					my $more = int($s->{memory} * 1.5 + 0.5);
					$more = $o{max_memory} if $o{max_memory} && $more > $o{max_memory};
					warn "  raising the memory request for batch $batch from $s->{memory}G to ${more}G\n"
						if $more != $s->{memory};
					$s->{memory} = $more;
				}
				warn "  resubmitting batch $batch (attempt " . ($s->{attempts} + 1) . "/$max_attempts)\n";
				$retried{$batch} = 1;
				$pending{$batch} = 1;
			} else {
				$failed{$batch} = 1;
			}
		}
		if (scalar(keys %done) != $announced_done) {
			$announced_done = scalar keys %done;
			print "Preprocessing progress: $announced_done/$o{count} batches finished, "
				. scalar(keys %running) . " running/queued"
				. (%pending ? ", " . scalar(keys %pending) . " awaiting resubmission" : '')
				. (%failed ? ", " . scalar(keys %failed) . " failed" : '') . "\n";
		}
	}
	return {
		ok => !%failed,
		failed => [sort { $a <=> $b } keys %failed],
		retried => [sort { $a <=> $b } keys %retried],
		state => \%state,
	};
}

sub collateGenes(){

	
	my $prepStone = "$stoneDir/GenesCollated.stone";
	my $prep_valid = _stone_valid($prepStone, $cdhID);
	if (!$prep_valid && (!-e "$GCdir/B0//compl.fna" || !-e "$GCdir/B0//compl.fna.gz" || !-e "$GCdir/B0/compl.srt.fna.gz") ){
		printL "Genes were not collated, therefore switching to creation mode\n" if ($justCDhit == 1 );
		$justCDhit = 0;
	}

	return if ($prep_valid && $justCDhit );
	make_path($GCdir) unless -d $GCdir;
	make_path($qsubDir) unless -d $qsubDir;

	#copy maps
	my @maps = split(/,/,$mapF);
	my @newMaps;my $cntMaps=0;
	foreach my $mm (@maps){
		#system "cp $mm $qsubDir/map.$cntMaps.txt"; 
		#print "envsubst < $mm  > $qsubDir/map.$cntMaps.txt\n";
		systemW "$envsubstBin < $mm > $qsubDir/map.$cntMaps.txt"
			unless -s "$qsubDir/map.$cntMaps.txt";
		push (@newMaps,"$qsubDir/map.$cntMaps.txt"); $cntMaps++;
	}
	write_catalog_maps($GCdir, \@newMaps);
	open O, '>', "$qsubDir/GCmaps.ori" or die "Cannot open $qsubDir/GCmaps.ori: $!\n";
	print O join ",",@maps or die "Cannot write $qsubDir/GCmaps.ori: $!\n";
	close O or die "Cannot close $qsubDir/GCmaps.ori: $!\n";
	$mapF = join ",",@newMaps; #always work with copied versions of maps
	#die();

	 my @probSample=();
	my $problemExamplesShown = 0;
	#detecting and removing wrong / corrupted samples..
	#first check if all input is present
	my $JNUM= -1;
	foreach my $smpl(@samples){
		$JNUM++;
		last if ($justCDhit==1 || $skipPreCheck);
		print "Checking if all requires input files are present..\n" if ($JNUM==0);
		my $dir2rd = $map{$smpl}{wrdir};
		$dir2rd = $map{$smpl}{prefix} if ($dir2rd eq "");
		if ($map{$smpl}{ExcludeAssem} eq "1"){next;}
		if ($dir2rd eq "" ){#very specific read dir..
			if ($map{$smpl}{SupportReads} ne ""){
				$dir2rd = "$GCdir$smpl/";	
			} else {
				if (!$requireAllAssemblies) {
					push @probSample, $smpl;
					next;
				}
				die "Can't find valid path for $smpl\n";
			}
		} 
		if (-e "$dir2rd/SMPL.empty"){print "Sample $smpl marked as emtpy\n";next;}
		my $assGo = 0;
		my $cAssGrp = $map{$smpl}{AssGroup};
		$AsGrps{$cAssGrp}{CntAss} ++;	
		my $metaGD  = getAssemblPath($dir2rd,"",0);#"$dir2rd/assemblies/metag/";
		if ($metaGD eq ""){ #something wrong..
			print "No assmebly file: $map{$smpl}{wrdir}\n" ;
			push @probSample, $smpl;
			next;
		}
		#my $inFMGd = "$metaGD/ContigStats/FMG/";
		if ($AsGrps{$cAssGrp}{CntAss} >= $AsGrps{$cAssGrp}{CntAimAss}
				|| $map{$smpl}{assFinSmpl} eq $smpl) {
			$assGo = 1;
			$AsGrps{$cAssGrp}{CntAss}=0;
		}
		unless ($assGo){ next;}#print "Not last in comb assembly: ".$map{$smpl}{dir}."\n";
		my $inGenesF = "$metaGD/$path2nt";
		my $inGenesGFF = "$metaGD/$path2gff";
		my $problem = 0;
		my @missingRequired;
		if (!fileGZe("$metaGD/scaffolds.fasta.filt") && !fileGZe("$metaGD/longReads.fasta.filt")) {
			push @missingRequired, "assembly";
			$problem = 1;
		}
		if (! fileGZe($inGenesF)){
			push @missingRequired, "gene predictions";
			$problem = 1;
		}
		if (! fileGZe($inGenesGFF)){
			push @missingRequired, "gene annotations";
			$problem = 1;
		}
		my $FMGf = "$metaGD/$path2FMGids";#"$inFMGd/FMGids.txt";
		if ($doFMGseparation && !-e $FMGf ){
			push @missingRequired, "$COGdir marker IDs";
			$problem = 1;
		}
		if ($problem ){
			push @probSample, $smpl;
			if ($problemExamplesShown < 5) {
				warn "Incomplete gene-catalog input for $smpl in $metaGD: "
					. join(", ", @missingRequired) . "\n";
				$problemExamplesShown++;
			} elsif ($problemExamplesShown == 5) {
				warn "No more incomplete-input examples will be shown; the final summary retains affected sample IDs\n";
				$problemExamplesShown++;
			}
		}

	}
	if (@probSample){
		print "Found " . scalar(@probSample) . " problematic sample(s): "
			. _preview_list(\@probSample, 20) . "\nPlease check mapping and contig statistics.\n";
		exit (23) if ($requireAllAssemblies);
	} else {	print "All required input files seem to be presents.\n"; }

	if ($justCDhit == 0 || !$prep_valid){ #recreate input files..
		_reset_collation_outputs($bdir, $tmpDir, $qsubDir, $COGdir);
	
		my $maxSmpls = scalar(@samples);
		print "Preparing splitting preprocessing of $maxSmpls metagenomes in $batchNum batches.\n";
		my $batch = 0;
		if (!$QSBoptHR->{doSubmit} && $batchNum > 1) {
			die "Job submission is disabled, so the sample preprocessing batches cannot run.\n";
		}
		make_path("$tmpDir/$COGdir") unless -d "$tmpDir/$COGdir";
		make_path("$qsubDir/preprocess/") unless -d "$qsubDir/preprocess/";
		my $batchCommand = sub {
			my ($b) = @_;
			my ($locFrom, $locTo) = _prep_batch_range($b, $maxSmpls, $batchNum);
			my $cmd = "$GCscr -mode subprepSmpls -GCd $GCdir -map $mapF -tmp $tmpDir -SmplStart $locFrom -SmplStop $locTo -SmplBatch $b -minGeneL $minGeneL -clusterID $cdhID -MGset $useGTDBmg -oldStyleFolders $oldNameFolders -requireAllAssemblies $requireAllAssemblies";
			$cmd .= " -extraGenesNT \"$extraRdsFNA\"" if $b == 0 && length $extraRdsFNA;
			return $cmd;
		};
		if ($batchNum == 1){
			systemW $batchCommand->(0)."\n";
		} else {
			my $prepMemGB = 30;
			my $prepAttempts = $ENV{GENECAT_PREP_ATTEMPTS} || 3;
			my $scriptOf = sub { "$qsubDir/preprocess/Preprocess.$_[0].sh" };
			my $supervision = _supervise_prep_batches(
				count => $batchNum, memory => $prepMemGB, max_memory => 400,
				max_attempts => $prepAttempts, rtag => $QSBoptHR->{rTag},
				submit => sub {
					my ($b, $attempt, $memGB) = @_;
					my $tmpSHDD = $QSBoptHR->{tmpSpace}; $QSBoptHR->{tmpSpace} = "0";
					my ($jdep) = qsubSystem($scriptOf->($b), $batchCommand->($b), 3,
						int($memGB)."G", "PrPr$b", "", "", 1, [], $QSBoptHR);
					$QSBoptHR->{tmpSpace} = $tmpSHDD;
					return $jdep;
				},
				# Fresh records per attempt; keep the failed attempt's logs, which the
				# scheduler script would otherwise delete on resubmission.
				cleanup => sub {
					my ($b, $attemptsSoFar) = @_;
					retry_unlink($_, fatal => 0, label => 'clear preprocessing batch record')
						for _prep_record_paths($b);
					return unless $attemptsSoFar;
					for my $ext (qw(etxt otxt)) {
						my $log = $scriptOf->($b) . ".$ext";
						rename $log, "$log.attempt$attemptsSoFar" if -e $log;
					}
				},
				outcome => sub {
					my ($b, $job) = @_;
					return _prep_batch_outcome($b, $job, $scriptOf->($b), opts => $QSBoptHR);
				},
				wait => sub { qsubSystemJobAlive($_[0], $QSBoptHR, 0, -1, 300) },
				pause => sub { sleep $_[0] },
			);
			if (@{$supervision->{failed}}) {
				for my $b (@{$supervision->{failed}}) {
					my ($locFrom, $locTo) = _prep_batch_range($b, $maxSmpls, $batchNum);
					warn _prep_failure_report($b, $supervision->{state}{$b},
						"samples " . ($locFrom + 1) . "-$locTo of $maxSmpls; script "
						. $scriptOf->($b));
				}
				die "Sample preprocessing failed for " . scalar(@{$supervision->{failed}}) . " of $batchNum batch(es): "
					. join(", ", @{$supervision->{failed}})
					. ". Fix the reported cause and rerun geneCat; the collation restarts cleanly from the assemblies.\n";
			}
			print "All $batchNum preprocessing batches finished"
				. (@{$supervision->{retried}} ? " (batches needing a resubmission: "
					. join(", ", @{$supervision->{retried}}) . ")" : "") . ".\n";
		}
		_merge_missed_sample_files($qsubDir);

		#die;
		
		my $OFcompl = "$bdir/compl.fna.gz";my $OFincompl = "$bdir/incompl.fna.gz";my $OF5in = "$bdir/5Pcompl.fna.gz";my $OF3in = "$bdir/3Pcompl.fna.gz";
		if (1){
			#this is now down within the "addingSmpls()" function..
		}elsif ($batch == 0 ){ #only 1 round, simple move
			#system "mv $OFcompl.0 $OFcompl; mv $OFincompl.0 OFincompl; mv $OF5in.0 $OF5in; mv $OF3in.0 $OF3in;";
		} else {
			#print "Concatenating main gene files\n";systemW "cat $OFcompl.* > $OFcompl; rm -f $OFcompl.*;";systemW "cat $OFincompl.* > $OFincompl;rm -f $OFincompl.*;";systemW "cat $OF5in.* > $OF5in;rm -f $OF5in.*";systemW" cat $OF3in.* > $OF3in;rm -f $OF3in.*";
		}
				
		if (-d "$tmpDir/$COGdir") { #COGs were created
			print "Concatenating FMG/GTDB gene files\n";
			opendir(DIR, "$tmpDir/$COGdir/") or die $!;
			my @cogfiles = grep {/^preclus\..*\.fna\.\d+/ && -f "$tmpDir/$COGdir/$_" } readdir(DIR); close DIR;
			for (my $i=0; $i<@cogfiles; $i++){
				my $outfile = $cogfiles[$i];
				$outfile =~ s/\.\d+$//;
				next if (-e "$bdir/$COGdir/$outfile");
				#print "$bdir/$COGdir/$outfile\n";
				systemW "$catBin $tmpDir/$COGdir/$outfile.* > $bdir/$COGdir/$outfile; $rmBin -f $tmpDir/$COGdir/$outfile.* ";
			}
		}
		
		open QLOG,">$qsubDir/GeneCompleteness.txt";
		print QLOG "Smpl\tinternalID\tComplete\t3'_compl\t5'_compl\tIncomplete\tTotalGenes\tGenesTooShort\n";
		close QLOG;
		systemW "$catBin $qsubDir/GeneCompleteness.txt.* >> $qsubDir/GeneCompleteness.txt; $rmBin $qsubDir/GeneCompleteness.txt.*";
		print "Done concatenating\n";
		
		# B0 FASTA files are intentionally removed after catalog publication, so
		# only durable collation metadata belongs in this resumable manifest.
		_touch_file($prepStone, $cdhID, 'GenesCollated',
			"$qsubDir/GeneCompleteness.txt", "$qsubDir/inmap.txt",
			"$qsubDir/catalog.sha256");
	}

}

sub krakenTax{
	my ($GCd,$tmpD,$NC) = @_;
	my $krk2Bin = getProgPaths("kraken2");
	my $oriKrakDir = getProgPaths("Kraken2_path_DB");
	my $ete3taxid = getProgPaths("taxid2tax_scr");
	my $miniDB = getProgPaths("Kraken2_mini");
	my $outD = $GCd."/Anno/Tax/";
	make_path($outD) unless -d $outD;
	make_path($tmpD) unless -d $tmpD;
	my $geneFNA = "$GCd/$primaryClusterFNA";
	my $curDB = "$oriKrakDir/$miniDB";
	#die $curDB."\n";
	#kraken2
	#--use-names --use-mpa-style --report $tmpD/rawKrak.rep
	my $cmd = "";
	my $awkBin = getProgPaths("awk");
	$cmd .= "$krk2Bin --threads $NC --db " . _shell_quote($curDB) . ' ' . _shell_quote($geneFNA)
		. ' --confidence 0.0 | ' . $awkBin . q! 'BEGIN { FS=OFS="\t" } $1 == "C" { print $2, $3 }' > !
		. _shell_quote("$outD/krak2.out.part") . "\n";

	#die "$cmd\n";
	print "Starting kraken assignments of the gene catalog\n";
	unless (-e "$outD/krak2.out") {
		systemW $cmd;
		retry_rename("$outD/krak2.out.part", "$outD/krak2.out", label => 'publish Kraken classifications');
	}
	my $krakTaxFile = "$outD/krak2.txt";
	if (!-e $krakTaxFile || -M $krakTaxFile > -M "$outD/krak2.out"){
		my %allTaxs; my %gene2tax;
		open I,"<$outD/krak2.out" or die "Can't open kraken2 output\n$outD/krak2.out\n";
		while (<I>){chomp;my @spl=split/\t/;$gene2tax{$spl[0]} = $spl[1]; $allTaxs{$spl[1]}=1;}
		close I;
		my @tax_ids = keys %allTaxs;
		die "Kraken output contains a non-numeric taxonomy ID\n"
			if grep { !/^\d+$/ } @tax_ids;
		my @taxLvl = qw( d__ p__ c__ o__ f__ g__ s__);
		my @allTs;
		if (@tax_ids) {
			# taxid2ranks.pl reads the lineages from the same Kraken2 database
			# (taxo.k2d) that assigned the IDs; one call parses it once.
			my $idFile = "$outD/krak2.taxids.tmp";
			open my $idFH, '>', $idFile or die "Cannot write $idFile: $!\n";
			print {$idFH} join("\n", sort { $a <=> $b } @tax_ids), "\n";
			close $idFH or die "Cannot close $idFile: $!\n";
			$cmd = "$ete3taxid -db " . _shell_quote($curDB) . " -in " . _shell_quote($idFile);
			my $strings = `$cmd`;
			die "Taxonomy expansion failed: $cmd\n" if $CHILD_ERROR != 0;
			unlink $idFile;
			push @allTs, split /\n/, $strings;
		}
		print "All kraken assignments are done\n";
		for (my $x=0;$x<@allTs;$x++){
			my @spl = split /\t/,$allTs[$x]; my $tID = shift @spl;
			for (my $i=0;$i<@spl;$i++){
				last if $i >= @taxLvl;
				$spl[$i] = $taxLvl[$i].$spl[$i];
			}
			$allTaxs{$tID} = join(";",@spl);
		}
		#print rewriting with extended tax
		open O,">$krakTaxFile" or die $!;
		foreach my $k (keys %gene2tax){
			print O "$k\t$allTaxs{$gene2tax{$k}}\n";
		}
		close O;
	}
	#die "$strings\n";
	$cmd = "$rareBin sumMat -i $GCd/$countMatrixF.gz -o $outD/krak.mat -t $NC -refD $krakTaxFile $rtkFunDelims \n";
	if (-s $krakTaxFile) {
		systemW $cmd;
	} else {
		warn "Kraken classified no catalog genes; leaving taxonomy outputs empty and skipping taxonomy aggregation\n";
	}
}


sub printL{
	my ($msg) = @_;
	print $msg;
	print LOG $msg;
}

sub announceGeneCat{
	printL "===================================\n";
	printL "GeneCat pipeline v$version\n";
	printL "Mode: $mode; " . ($justCDhit ? "resume" : "rebuild")
		. "; execution=" . ($submitLocal ? "incremental submission" : "fire-and-forget script")
		. "; scheduler=$QSBoptHR->{qmode}\n";
	printL "Inputs: map=$mapF; samples=$numSmpls; marker set=$useGTDBmg\n";
	printL "Paths: output=$GCdir; temporary=$tmpDir; log=$qsubDir/GeneCat.log\n";
	printL "Clustering: identity=$cdhID%; shorter-gene coverage=$clusterCov; minimum gene length=$minGeneL nt; binner=$binnerShrt\n";
	printL "Resources: main cores=$numCor; clustering cores=$numCor0; small-job cores=$numCor3; "
		. "main memory=${totMem}G; small-job memory=${totMem3}G\n";
	printL "Batches: $batchNum; require all assemblies=" . ($requireAllAssemblies ? "yes" : "no")
		. "; gene matrix=" . ($doGeneMatrix ? "yes" : "no") . "\n";
	printL "Downstream: quality=" . ($useCheckM2 ? "CheckM2" : "CheckM1")
		. "; strains=" . ($doStrains ? "yes" : "no")
		. "; SNP caller=$SNPcaller"
		. "; Canopy minimum samples=$minCanopySamples\n";
	printL "===================================\n";
	
}

sub specITax{
	my ($GCd,$nc) = @_;
	my $siScr = getProgPaths("specIGC_scr");
	my $cmd = "$siScr -GCd $GCd -cores $nc -tmp $tmpDir -MGset $useGTDBmg \n";
	#die "$cmd";
	print "Calculating taxonomic abundance via marker species\n";
	systemW $cmd;
}
sub kaijuTax{#different tax assignment for gene catalog
	my ($GCd,$tmpD,$NC) = @_;
	my $kaijBin = getProgPaths("kaiju");
	my $kaijTaxNames = getProgPaths("kaiju_addTaxonNames");
	my $KaDir = getProgPaths("Kaiju_path_DB");
	my $outD = $GCd."/Anno/Tax/";
	make_path($outD) unless -d $outD;
	make_path($tmpD) unless -d $tmpD;
	my @thrs = (0.01,0.02,0.04,0.06,0.1,0.2,0.3);
	my $geneFNA = "$GCd/$primaryClusterFNA";
	#die $curDB."\n";
	#paired read tax assign
	my $kaDB = "-t $KaDir/nodes.dmp -f $KaDir/kaiju_db.fmi";
	my $cmd = "$kaijBin $kaDB -z $NC -i  $geneFNA -o $tmpD/rawKaiju.out\n";
	$kaDB = "-t $KaDir/nodes.dmp -n $KaDir/names.dmp";
	$cmd .= "$kaijTaxNames $kaDB -i $tmpD/rawKaiju.out -o $tmpD/Kaiju1.anno -u -p \n";
	$cmd .= "$sortBin $tmpD/Kaiju1.anno > $outD/Kaiju.anno\n";
	print "Starting kaiju assignments of the gene catalog\n";
	systemW $cmd;
	die "Kaiju completed without producing $outD/Kaiju.anno\n" unless -s "$outD/Kaiju.anno";
	print "All kaiju assignments are done\n";
}
sub getCanopyDir{
	my ($GCd) = @_;
	my $oD = "$GCd/Canopy";
	my $xtraLstr = "";
	if ($canopyAutoCorr > 0){
		$xtraLstr = "_AC";
	}
	$oD .= "$xtraLstr/";
	return $oD;
}
sub canopyCluster{
	my ($GCd,$tmpD,$NC) = @_;
	my $canopyStone = "";
	if (@_ > 3){$canopyStone = $_[3];}
	my $matF_pre = "$GCd/$countMatrixF.gz";
	my $matF = "$GCd/$countMatrixP.mat.scaled";
	my $cmd = "";
	my $doDeepCanopy = 0;
	my $matrixSampleCount = _matrix_sample_count($matF_pre);
	my $oD = getCanopyDir($GCd);
	make_path($oD) unless -d $oD;
	if ($matrixSampleCount < $minCanopySamples) {
		my $skip_file = "$oD/SKIPPED.txt";
		open my $skip_fh, '>', $skip_file or die "Cannot write $skip_file: $!\n";
		print {$skip_fh} "Canopy clustering skipped: the gene matrix has $matrixSampleCount sample columns; at least $minCanopySamples are required.\n"
			or die "Cannot write $skip_file: $!\n";
		close $skip_fh or die "Cannot close $skip_file: $!\n";
		_touch_file($canopyStone, $cdhID, 'canopy-skipped-low-sample-count', $skip_file)
			if length $canopyStone;
		print "Canopy clustering skipped for $matrixSampleCount matrix samples (minimum $minCanopySamples)\n";
		return "";
	}
	my $canBin = getProgPaths("canopy");#"/g/bork3/home/hildebra/bin/canclus/cc_x64.bin";
	my $canGuide = $doDeepCanopy ? getProgPaths("makeCanoGuides_scr") : "";
	unless (-e "$matF.gz"){
		print "Normalizing GC matrix.\n";
		$cmd .= "$rareBin normalize -i $matF_pre -t $NC -o $matF -gz\n";
		#print "Done\n";
	}
	# The directory was created before the cardinality check so skipped runs have
	# a durable explanation alongside ordinary Canopy output.
	my $jdeps = "";
	#die "Can't find matrix infile $matF\n" unless (-e $matF);
	#./cc.bin -i Matrix.mat.scaled.txt -o Matrix.mat.scaled.clusters -c Matrix.mat.scaled.profiles -p MGS:drama -n 32  --profile_measure 75Q --stop_criteria 0 --filter_max_top3_sample_contribution 0.7 --max_canopy_dist 0.1 --max_merge_dist 0.1
	if (!-s "$oD/clusters.txt" || !-s "$oD/profiles.txt"){
		print "Initial Canopy clustering\n";
		my $xtra = "";
		if ($canopyAutoCorr > 0){
			$xtra .= " --sampleDistMatFile $oD/smpl_dist.mat --sampleDistLog $oD/autocorr.log --sampleMinDist $canopyAutoCorr ";
		}
		$cmd .= "$rmBin -f $oD/SKIPPED.txt\n";
		$cmd .= "$canBin -i $matF.gz -o $oD/clusters.txt -c $oD/profiles.txt -p MGS $xtra --dont_use_mmap -n $NC --progress_stat_file $oD/progress.txt --profile_measure 75Q -b --stop_criteria 100000 --filter_max_top3_sample_contribution 0.7 --max_canopy_dist 0.1 --max_merge_dist 0.1 || exit \$?\n\n";
	}
	$cmd .= "if [ -s $oD/clusters.txt ] && [ -s $oD/profiles.txt ]; then\n";
	if ($doDeepCanopy) {
		$cmd .= "  $canGuide $oD/clusters.txt $oD/profiles.txt $oD/guideMGS.txt 100\n" unless (-s "$oD/guideMGS.txt");
		$cmd .= "  test -s $oD/guideMGS.txt || exit 1\n";
	} else {
		$cmd .= "  : # ordinary Canopy output is sufficient; no deep-clustering guide is required\n";
	}
	$cmd .= "elif [ -s $oD/clusters.txt ] || [ -s $oD/profiles.txt ]; then\n";
	$cmd .= "  echo 'Canopy produced only one of clusters.txt and profiles.txt' >&2\n  exit 1\n";
	$cmd .= "else\n";
	$cmd .= "  echo 'Canopy clustering completed but found no clusters' > $oD/SKIPPED.txt\n";
	$cmd .= "  $rmBin -f $oD/clusters.txt $oD/profiles.txt $oD/guideMGS.txt\n";
	$cmd .= "fi\n";
	#deep canopy prep
	if ($doDeepCanopy && !-e "$oD/deepClus_spea.txt"){
		$cmd .= "echo \"Deep Canopy clustering Phase II\"\n";
		$cmd .= "$canBin -i $matF.gz -o $oD/deepClus_spea.txt -r $oD/deepClus_spea_partial.txt --dont_use_mmap -n $NC -g $oD/guideMGS.txt -b --stop_criteria 0 --filter_max_top3_sample_contribution 1 --max_canopy_dist 0.5 --max_canopy_dist_part 0.2 --cag_filter_min_sample_obs 2 --dont_create_progress_stat_file --use_spearman \n";
	}
	if ($doDeepCanopy && !-e "$oD/deepClus_pear.txt"){
		$cmd .= "echo \"Deep Canopy clustering Phase III\"\n";
		$cmd .= "$canBin -i $matF.gz -o $oD/deepClus_pear.txt -r $oD/deepClus_pear_partial.txt --dont_use_mmap -n $NC -g $oD/guideMGS.txt -b --stop_criteria 0 --filter_max_top3_sample_contribution 1 --cag_filter_min_sample_obs 2 --max_canopy_dist 0.5 --max_canopy_dist_part 0.2 --dont_create_progress_stat_file \n";
	}
	#my own old options..
	#--die_on_kill --stop_criteria 250000 --cag_filter_min_sample_obs 5 --cag_filter_max_top3_sample_contribution 1 --filter_max_top3_sample_contribution 1\n";
	#die $cmd ;
	$cmd .= "\n" . _checkpoint_command($checkpointWriter, $canopyStone, $cdhID, 'canopy-clustering') . "\n" if length $canopyStone;
	my $effectiveMem = $totMem < 250 ? 250 : $totMem;
	my $canMem = int($effectiveMem/5);
	my $canDep = "";
	if (1){
		$QSBoptHR->{useLongQueue} = 0;
		my $tmpSHDD = $QSBoptHR->{tmpSpace};
		$QSBoptHR->{tmpSpace} = "0"; #set option how much tmp space is required, and reset afterwards

		my ($jdep,$txtBSUB) = qsubSystem($qsubDir."Canopy2CL.sh",$cmd,$NC,int($canMem)."G","CAN",$jdeps,"",1,[],$QSBoptHR);
		print "Canopy MGS call send off\n"; 
		$QSBoptHR->{useLongQueue} = 0;
		$QSBoptHR->{tmpSpace} = $tmpSHDD;
		$canDep = $jdep;
	} else {
		#die $cmd."\n";
		systemW $cmd;
		print "Finished Canopy clustering.\n";
	}
	return $canDep;
	#exit(0);
}





#simply rewrites original fasta names to counts used in my genecats
sub rewriteFastaHdIdx {
	my ($inf, $gene2num, $sep) = @_;
	my $temporary = "$inf.tmp";
	open my $out, '>', $temporary or die "Cannot create $temporary: $!\n";
	_for_each_fasta_record($inf, qr/\s/, sub {
		my ($name, $sequence) = @_;
		my @parts = split /\Q$sep\E/, $name, 2;
		my $ids = @parts == 2 ? $gene2num->{$parts[0]}{$parts[1]}
			: $gene2num->{xtraSmpls}{$name};
		$ids = [$name] if !defined($ids) && $name =~ /^\d+$/;
		die "Cannot identify gene '$name' in the gene index while rewriting $inf\n"
			unless ref($ids) eq 'ARRAY' && @$ids;
		for my $id (@$ids) {
			print {$out} ">$id\n$sequence\n" or die "Cannot write $temporary: $!\n";
		}
	});
	close $out or die "Cannot close $temporary: $!\n";
	_sync_file($temporary);
	retry_rename($temporary, $inf, label => 'publish numbered nucleotide catalogue');
}

sub protExtract{
	my ($inD,$protXtrF) =@_;
	#gets the AA seqs for each "master" protein
	#1 read 
	#die keys %map;
	my $start = time;
	my $protF = $inD."compl.incompl.$cdhID.prot.faa";
	
	print "Checking files for consistency\n";

	my $gene_rows_file = "${inD}/${countMatrixP}.genes2rows.txt";
	my $catalog_fasta = "${inD}/$primaryClusterFNA";
	my $mt2gerowsN = _count_lines($gene_rows_file);
	my $gcGeneNum = _count_fasta_records($catalog_fasta);
	
	if ( ($mt2gerowsN-1) != $gcGeneNum){
		die "unequal numbers of gene clusters ($gcGeneNum) and $countMatrixP.genes2rows.txt lines ($mt2gerowsN)\nAborting protExtract..\n";
	} else {
		print "protExtract: gene numbers match between fna and txt\n";
	}
	unlink $protF or die "Cannot remove old protein catalog $protF: $!\n" if -e $protF;
	

	print "Reading gene index\n";
	my ($geneIdxH,$numGenes) = readGeneIdxSpl($inD."${countMatrixP}.genes2rows.txt","__");


	rewriteFastaHdIdx($inD.$primaryClusterFNA,$geneIdxH,$smplSep); #"compl.incompl.$cdhID.fna"
	#my %geneIdx = %{$geneIdxH};
	
	print "Writing to new proteins file: \n$protF\n";
	
	#temp DEBUG
	#my @ordG = ('Va48.6M6__C64835_L=218572=_153');
	#if ($numProts != $numGenes){ print "NUmber of genes read ($numProts) not equal to actual number of genes ($numGenes). Not enough mem?\n";}
	my $cnt=0;
	print "Starting Protein Extraction from source assembly folders\n";
	my @proteinSamples = grep { $_ ne "xtraSmpls" } keys %{$geneIdxH};
	my $proteinSampleCount = scalar @proteinSamples;
	my $proteinSamplesDone = 0;
	#collects all genes from a given sample, that is serving as seed gene for clustering
	foreach my $curSmpl (@proteinSamples){
		my $curSmpl2 = $curSmpl;
		#fix MX tag at end of sample
		unless (exists ($map{$curSmpl})){$curSmpl2 = $map{altNms}{$curSmpl} if (exists ($map{altNms}{$curSmpl}));}
		#print "SMPL  $curSmpl\n";
		my $metaGD = getAssemblPath($map{$curSmpl2}{wrdir});
		my $protIn = $metaGD."/".$path2aa;
		die "prot file $protIn doesnt exits\n" unless ( fileGZe( $protIn ));
		attachProteins3($curSmpl,$protF,$protIn,$geneIdxH->{$curSmpl},"__", { require_all => 1 });
		$cnt += scalar(keys(%{$geneIdxH->{$curSmpl}}));
		$proteinSamplesDone++;
		if ($proteinSamplesDone == 1 || $proteinSamplesDone % 25 == 0
				|| $proteinSamplesDone == $proteinSampleCount) {
			print "Protein extraction: $proteinSamplesDone/$proteinSampleCount samples, "
				. "$cnt proteins, " . (time - $start) . " s elapsed\n";
		}
		$geneIdxH->{$curSmpl} = undef;
	}
	
	
	print "rewritten $cnt proteins, expected $numGenes\n";
	
	#extra added proteins (not from MATAFILER assembly)
	my $extra_index = $geneIdxH->{xtraSmpls};
	if (ref($extra_index) eq 'HASH' && keys %{$extra_index}) {
		die "The catalog contains external genes, but -extraGenesAA was not supplied\n"
			unless length $protXtrF;
		attachProteins3('', $protF, $protXtrF, $extra_index, '', { require_all => 1 });
	}

	#new cluster numbers and one new file, my format, with Idx
	combineClstr("$inD/compl.incompl.$cdhID.fna","$inD/$countMatrixP.genes2rows.txt") ;
	print "Creating reusable indexes for final nucleotide and protein gene catalogues\n";
	ensureFastaIndex($catalog_fasta);
	ensureFastaIndex($protF);

}
sub combineClstr(){
	my ($clstr1,$idx) = @_;
	my $clusMode=2;my $clstr = $clstr1.".ctsv";
	if (-e "$clstr1.clstr"){
		$clusMode = 1;$clstr = $clstr1.".clstr";
	}
	
	#Accept original or already-numbered cluster headers when resuming.
	print "Combining cluster strings.. $clstr\n$idx\n";
	#tmp out files, copied over to correct locations later!
	open I, '<', $clstr or die "Cannot open cluster file $clstr: $!\n";
	open O, '>', "$clstr.2" or die "Cannot open $clstr.2: $!\n";
	open Oi, '>', "$clstr.idx2" or die "Cannot open $clstr.idx2: $!\n";
	open C, '<', $idx or die "Cannot open gene index $idx: $!\n";
	my $chLine = <C>; my $newOil=0;
	#counts if already formated?
	my $oil = ""; #collects for current cluster genes
	print Oi "#Gene	members\n";
	while (my $line = <I>){
		chomp $line;
		if ($line =~ m/^>/){
			$line =~ m/^>(.*)/;
			#chop $oil;
			print Oi $oil."\n" if ($oil ne "");
			$chLine = <C>;
			die "Gene index $idx ended before cluster file $clstr\n" unless defined $chLine;
			my @spl = split(/\t/,$chLine);
			die "Malformed gene-index line in $idx: $chLine" unless @spl >= 2;
			chomp $spl[1];
			die "Cannot match cluster '$line' to '$spl[1]' or numeric ID '$spl[0]' in $idx\n"
				unless $line eq $spl[1] || $line eq ">$spl[0]";

			$line = ">$spl[0]";
			$oil = $spl[0]."\t";
			$newOil = 1;
			#die "FND :: $line\n";
		} else {
			die "Malformed cluster member in $clstr: $line\n"
				unless $line =~ m/\s+(>.*)\.\.\.\s.*/;
			if ($newOil){
				$oil.=$1;
				$newOil=0;
			} else {
				$oil.=",".$1;
			}
		}
		print O $line."\n";
	}
	#insert last entry
	print Oi $oil."\n";
	close I or die "Cannot close $clstr: $!\n";
	close O or die "Cannot close $clstr.2: $!\n";
	close C or die "Cannot close $idx: $!\n";
	close Oi or die "Cannot close $clstr.idx2: $!\n";
	_sync_file("$clstr.2");
	_sync_file("$clstr.idx2");
	retry_rename("$clstr.2", $clstr, label => 'publish numbered cluster file');
	retry_rename("$clstr.idx2", "$clstr.idx", label => 'publish cluster member index');
	print "Done rewriting cluster numbers & creating cluster index\n";
}



sub clusterFNA($ $ $ $ $ $ $ $ $ $){
	my ($inFNA, $oFNA, $aS,$aL, $ID, $numCor, $gfac, $tmpD, $useMMseqs, $totMemCl) = @_;
	my $cmd = "";
	my $mmS2clstr = getProgPaths("mmS2clstr");
	if ($ID >1){$ID=$ID/100;}
	
	if ($useMMseqs){#mmseq2 clustering  #$clustMMseq
		my $tmpD2 = "$tmpD/mmS/";
		$cmd .= "$rmBin -rf $tmpD2\n$mkdirBin -p $tmpD2\n";
		# Coverage semantics follow CD-HIT: aS = fraction of the shorter sequence,
		# aL = fraction of the longer sequence that must be aligned. mmseqs2 places
		# the longer sequence as representative (query) and the shorter as member
		# (target), so --cov-mode 1 (alnRes/member length) matches aS: a fragment
		# contained in a longer gene still joins it, while genes that only share a
		# local block do not. --cov-mode 0 (alnRes/longer length) matches aL.
		my ($covMin, $covMode) = (0, 0);
		if ($aL > 0) {
			($covMin, $covMode) = ($aL, 0);
			warn "clusterFNA: mmseqs2 cannot combine aS=$aS and aL=$aL; enforcing aL only\n" if ($aS > $aL);
		} elsif ($aS > 0) {
			($covMin, $covMode) = ($aS, 1);
		}
		if ($gfac){
			$cmd .= "$mmseqs2Bin easy-cluster $inFNA $oFNA $tmpD2 -c $covMin --cov-mode $covMode  --min-seq-id $ID --alignment-mode 3 --threads $numCor --dbtype 2 --spaced-kmer-mode 1 --mask 0 --split-memory-limit ". (int(${totMemCl}*0.85) || 1)."G --min-aln-len 100 --sort-results 1 --cluster-reassign 0 -v 3 \n";
		} else {
			$cmd .= "$mmseqs2Bin easy-linclust $inFNA $oFNA $tmpD2 -c $covMin --cov-mode $covMode  --min-seq-id $ID --alignment-mode 3 --threads $numCor --dbtype 2 --spaced-kmer-mode 1 --mask 0 --split-memory-limit ". (int(${totMemCl}*0.85) || 1)."G --min-aln-len 100 --sort-results 1 -v 3 \n"; #--cluster-reassign 1 
		}
		$cmd .= "$mmS2clstr ${oFNA}_cluster.tsv $oFNA.clstr\n";
		#die $cmd;
		$cmd .= " $rmBin -f $oFNA ${oFNA}_all_seqs.fasta ${oFNA}_cluster.tsv;\n $mvBin ${oFNA}_rep_seq.fasta $oFNA;\n\n";
	} else {
		#	$defaultsCDH = "-d 0 -c 0.$cdhID -g 0 -T $numCor -M ".int(($totMem+30)*1024) if (@ARGV>3);
		#-M (MB) within the job's memory: above it the scheduler kills the job before cd-hit's own check
		$cmd .= $cdhitBin." -i $inFNA -o $oFNA -n 9 -mask NX -G 1 -r 0 -aS $aS -aL $aL -d 0 -c $ID -g $gfac -T $numCor -M ".(int($totMemCl*0.9*1024) || 1024)."\n";
	}

	return $cmd;
}


sub rewriteClusNumbers($ $ ){
	my ($infna,$newCnt) = @_;
	print "Rewriting Cluster numbers: $newCnt in $infna.clstr\n";
	my $incls = $infna.".clstr";
	my $ocls = $infna.".clstr.new";
	my $mem = 0;
	open I,"<$incls" or die "RewriteClusNum: Can't open i $incls\n";
	open O,">$ocls" or die "RewriteClusNum: Can't open o $ocls\n";
	while(my $line = <I>){
		if ($line =~ m/^>Cluster/){
			#>Cluster 0
			#$line =~ s/>Cluster \d/>Cluster 0/;
			print O ">Cluster $newCnt\n";
			$newCnt++;
		} else {
			$mem++;
			print O $line;
		}
	}
	close I; close O;
	retry_rename($ocls, $incls, label => 'publish marker cluster numbers');
	$newCnt--; #to keep accurate track of clus numbers..
	return($newCnt,$mem);
}

sub addCOGgenes{
	my ($inD,$GCd,$inCclN,$outFfna,$outFcls) = @_;
	#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
	#look for COG genes
	print "Adding marker-gene clusters from $inD/$COGdir/\n";
	opendir(DIR, "$inD/$COGdir/") or die $!;
	my @cogfiles = sort (grep {/.*\.fna\.clstr$/ } readdir(DIR)); close DIR;#&& -f "$inD/COG/$_" 
	my $logstr = ""; my $inCclNmember = 0;
	#print "@cogfiles"."\n";
	if (@cogfiles < 40){die"\n\nless than 40 FMG genes!\n".@cogfiles."\n@cogfiles\n";}
	my $COGcnt =0; my $inCclN2 = 0; 
	open Oc,">$GCdir/${COGdir}.subset.cats1";  #DEBUG.. switch to .cats later..
	foreach my $cogFNAcl (@cogfiles){
		$inCclN+=100; $COGcnt++;
		my $cogFNA = $cogFNAcl; $cogFNA =~ s/\.clstr//;
		($inCclN2,$inCclNmember) = rewriteClusNumbers("$inD/$COGdir/".$cogFNA,$inCclN);
		#die "$cogFNA\ncogFNA\n";
		systemW("$catBin $inD/$COGdir/$cogFNAcl >> $outFcls");
		systemW("$catBin $inD/$COGdir/$cogFNA  >> $outFfna");
		$cogFNA =~ /([^\.]+)\./; my $cog = $1;
		$logstr .= "$cog	$inCclN	$inCclN2\n";
		my @tmpA = ($inCclN .. $inCclN2);
		print Oc $cog . "\t". scalar(@tmpA) . "\t" . join(",",@tmpA)."\n"; 
		$inCclN = $inCclN2;
	}
	close Oc;
	print "\nFound $COGcnt $COGdir genes\n";
	#print "$logstr\n";
	print "added IDs to $outFcls\n\n";
	open O,">$GCdir/LOGandSUB/${COGdir}.clusN.log" or die $!; print O $logstr; close O;
}

sub mergeClsSam {
	my ($inD, $idP, $GCd) = @_;
	my $outFfna = File::Spec->catfile($inD, $primaryClusterFNA);
	my $outFcls = File::Spec->catfile($inD, $primaryClusterCLS);
	open my $clusters, '<', $outFcls or die "Cannot read $outFcls: $!\n";
	my $last_cluster;
	while (my $line = <$clusters>) {
		$last_cluster = $1 if $line =~ /^>Cluster (\d+)\s*$/;
	}
	close $clusters or die "Cannot close $outFcls: $!\n";
	die "Can't determine the last cluster number in $outFcls\n" unless defined $last_cluster;
	addCOGgenes($inD, $GCd, $last_cluster, $outFfna, $outFcls);
}


sub geneCatFunc_emapper{
	#tmpD is node-local tmp
	my ($GCd,$tmpD, $ncore,$doClean,$fastaSplits,$stone) = @_;
	unless (length $stone) {
		make_path("$GCd/checkpoints") unless -d "$GCd/checkpoints";
		$stone = "$GCd/checkpoints/10.emap.stone";
	}
	
	my $query = "$GCd/compl.incompl.$cdhID.prot.faa";
	die "Cannot find protein catalog $query\n" unless -s $query;
	my $mem = 55; #default mem/job
	my $outD = $GCd."/Anno/Func/emapper/";
	my $curDB = getProgPaths("eggNOGm_path_DB");
	my $emapper = getProgPaths("emapper");
	#eggNOG-mapper v3 sizes its DIAMOND blocks from the node's total RAM, not from the job's allocation:
	#set them for $mem (upstream bands; peak RAM ~ block size x 6 + 23 GB DB / index chunks + 0.5 GB per thread)
	my ($dmndBlock,$dmndChunks) = ($mem >= 96) ? (8,1) : (($mem >= 64) ? (6,2) : (($mem >= 32) ? (4,2) : (2,4)));
	my $qsubDir2 = "$qsubDir/Funct/";
	my $shrtDB = "emap";
	make_path($qsubDir2) unless -d $qsubDir2;
	make_path($outD) unless -d $outD;
	#local copy of the submission options (use a different dir for qsub jobs to keep main qsub dir clean)
	my $QSB = _qsbCopy($QSBoptHR);
	$QSB->{qsubDir} = $qsubDir2;
	my @jdeps;
	my $jdep = "";
	my $tarAnno3 = "$outD/MF.emapper.annotations";
	my $splDir = _emapSplitDir(); #catalog-specific, so catalogues can't pick up each other's chunks
	my $cmd = "";
	#annotations and chunk results are reused only if made with the configured eggNOG-mapper data
	my $paramF = _emapParamF($GCd);
	my $dataID = _emapDataID($curDB);
	my $oldID = _readInflight($paramF)->{data_dir};
	if (defined($oldID) && $oldID ne $dataID){
		print "eggNOG-mapper data changed ($oldID -> $dataID): existing annotations are not reused\n";
		unlink($tarAnno3, "$tarAnno3.gz");
		remove_tree($splDir) if (-d $splDir);
	}
	#existing merged annotations: plain, or already compressed by a previous cleanup
	my $annoIn = (-s $tarAnno3) ? $tarAnno3 : ((-s "$tarAnno3.gz") ? "$tarAnno3.gz" : "");
	print "Reusing $annoIn (made before eggNOG-mapper data were recorded); delete it to re-annotate with $dataID\n"
		if ($annoIn ne "" && !defined($oldID));
	if ($annoIn eq ""){
		#chunk results of an interrupted run from before the data were recorded: older eggNOG-mapper, not mixed in
		if (!defined($oldID) && -d $splDir){
			print "Removing unrecorded eggNOG-mapper chunk results in $splDir\n";
			remove_tree($splDir);
		}
		_writeFuncParams($paramF, {data_dir => $dataID});
		#setup cluster for diamond focused job
		my $chunkQSB = _qsbCopy($QSB);
		push(@{$chunkQSB->{constraint}}, $avx2Constr) if (defined($avx2Constr) && $avx2Constr ne "");#--constraint=sse4
		$chunkQSB->{tmpSpace} = "500G"; #eggNOG diamond temp files, same as the NOG/KEGG diamond jobs
		print "Splitting FASTAs into $fastaSplits chunks in $splDir\n";
		my $ar = splitFastas($query,$fastaSplits,$splDir);
		my @subFls = @{$ar};
		die "FASTA splitting produced no inputs from $query\n" unless @subFls;
		print "Done splitting, submitting ".scalar(@subFls)." jobs\n";
		my $i=0; my @chunkAnnos; my $nResumed = 0; my $nSalvaged = 0;
		foreach my $f (@subFls){
			my $ccmd = "";
			my $wd = "$tmpD/$i/";
			my $seeds = "$f.seeds"; #seed orthologs of the chunk's finished DIAMOND search
			$ccmd .= "$mkdirBin -p $wd\n";
			#1) DIAMOND search, renamed on success: a resubmitted chunk (e.g. after an annotation failure) only repeats the annotation
			$ccmd .= "if [ ! -s $seeds ]; then\n";
			$ccmd .= "  $emapper -m diamond --no_annot --dmnd_block_size $dmndBlock --dmnd_index_chunks $dmndChunks --override --itype proteins --temp_dir $wd --data_dir $curDB --no_file_comments --cpu $ncore -i $f -o $f.srch\n";
			$ccmd .= "  $mvBin $f.srch.emapper.seed_orthologs $seeds\n  $rmBin -f $f.srch.emapper.hits\nfi\n";
			#2) annotation. Its workers read eggnog.db at random; on a network filesystem a sub-batch can exceed eggNOG-mapper's
			#fixed per-task deadline (250 s), which aborts the chunk. Read a node-local copy of eggnog.db (~23 GB) instead,
			#the other data files are linked
			$ccmd .= "$rmBin -rf ${wd}data/\n$mkdirBin -p ${wd}data/\nln -s $curDB/* ${wd}data/\n$rmBin -f ${wd}data/eggnog.db\n";
			#the scratch request does not keep other jobs on the node off the disk: reserve the copy's space first (fallocate)
			#and write into it, so jobs sharing a node cannot fill the disk between them. Without the space: the shared data
			#dir (a timeout there is retried)
			$ccmd .= "emapData=$curDB\n";
			$ccmd .= "if fallocate -l \$(stat -L -c %s $curDB/eggnog.db) ${wd}data/eggnog.db; then\n";
			$ccmd .= "  dd if=$curDB/eggnog.db of=${wd}data/eggnog.db bs=64M conv=notrunc status=none\n";
			#eggNOG-mapper finds a field-presence cache it built itself by the DB's size and mtime (kept for the copy) and
			#the path of the GO OBO: name the data dir's OBO, so the copy uses the cache of the shared data dir instead of
			#rebuilding it in every chunk (~50 min on eggNOG 7)
			$ccmd .= "  touch -r $curDB/eggnog.db ${wd}data/eggnog.db\n  emapData=${wd}data/\n";
			$ccmd .= "else\n  echo \"No node-local space for eggnog.db on \$HOSTNAME: annotating from the shared data dir\" >&2\n  df -h $wd >&2 || true\nfi\n";
			$ccmd .= "if [ -f $curDB/go-basic.obo ]; then export EGGNOG_GO_OBO=\"\$(readlink -f $curDB)/go-basic.obo\"; fi\n";
			#eggNOG-mapper writes its annotations in place (no end marker with --no_file_comments): run under a .part
			#prefix and rename on success, so a killed chunk never leaves a file the resume test accepts
			$ccmd .= "$emapper -m no_search --annotate_hits_table $seeds --override --temp_dir $wd --data_dir \$emapData --no_file_comments --cpu $ncore -o $f.part\n";
			$ccmd .= "$mvBin $f.part.emapper.annotations $f.emapper.annotations\n";
			$ccmd .= "$rmBin -rf $wd\n";
			my $outF = "$f.emapper.annotations"; #complete chunk annotations
			push(@chunkAnnos,$outF);
			#resume: skip chunks whose annotations exist and are newer than the chunk FASTA
			if (-s $outF && (-M $outF) <= (-M $f)){
				$nResumed++;
			} else {
				unlink($seeds) if (-e $seeds && (-M $seeds) > (-M $f)); #search of an older chunk FASTA
				$nSalvaged++ if (_emapSalvageSeeds($f));
				my ($jobName,$mptCmd) = qsubSystem($qsubDir2."D$shrtDB.$i.sh",$ccmd,$ncore,($mem)."G","eMAP$i","","",1,[],$chunkQSB);
				push(@jdeps,$jobName) if (defined($jobName) && $jobName ne "");
			}
			$i++;
		}
		print "eggNOG-mapper: $nResumed of ".scalar(@subFls)." chunks already finished\n" if ($nResumed);
		print "eggNOG-mapper: reusing the finished DIAMOND search of $nSalvaged failed chunk(s)\n" if ($nSalvaged);
		#merge only this run's chunks (explicit list, no glob), keep one "#query" header, write atomically
		$cmd .= "#concatenating eggNOG-mapper chunks\n";
		#grep exit 1 (no rows) is fine, exit 2 (a chunk file is missing) aborts the job
		$cmd .= "{ grep -m 1 '^#query' $chunkAnnos[0] || true; grep -hv '^#' ".join(" ",@chunkAnnos)." || [ \$? -eq 1 ]; } > $tarAnno3.tmp\n";
		$cmd .= "$mvBin $tarAnno3.tmp $tarAnno3\n";
		$annoIn = $tarAnno3;
	}
	my $eSpl = getProgPaths("eggNOGspl_scr");
	#always (re)split, so the per-category files match the merged annotations
	$cmd .= "#splitting eggNOG annotations in multiple categories that can be summed up to matrices\n$eSpl $annoIn\n";
	my ($jobName,$mptCmd) = qsubSystem($qsubDir2."CombineEMAP.sh",$cmd,1,(80)."G","${shrtDB}_comb",join(";",@jdeps),"",1,[],$QSB);
	$jdep = $jobName;

# create abundance tables now..
	my $matThr = 8; #rtk2 sumMat threads (parallel gzip reading and row parsing) and cores of the matrix jobs
	#KO: KO-only table, same layout as the diamond KGM table, used for KEGG modules
	my @emapCats  = ("eggNOGmapper_CAZy","eggNOGmapper_EC","eggNOGmapper_GO","eggNOGmapper_NOG","eggNOGmapper_BIGG","eggNOGmapper_PFAM",
	"eggNOGmapper_KGM", "eggNOGmapper_KGP", "eggNOGmapper_KO");
	@jdeps = ();
	foreach my $EMC (@emapCats){
		$EMC =~ m/_(\S+)/; my $shrt = "EM.$1";
		my $mcmd = "";
		if ($shrt eq "EM.KO"){
			$mcmd .= "$rareBin sumMat -i $GCd/$countMatrixF.gz -o $outD/$shrt -t $matThr -refD $outD/$EMC.geneAss $rtkFunDelims \n";
			#KEGG modules from eggNOG-mapper KOs (diamond KGM modules are in Anno/Func/modules/)
			$mcmd .= calc_modules("$outD/${shrt}L0.txt","$outD/modules/",0.5,0.5,0);
		} else {
			#no -extHiera: it splits "KOs;modules" on "," before the hierarchy, so L1 rows were KO;module paths, not module sums
			$mcmd .= "$rareBin sumMat -i $GCd/$countMatrixF.gz -o $outD/$shrt -t $matThr -refD $outD/$EMC.geneAss $rtkFunDelims\n";
		}
		$mcmd .= "echo \"DONE matrix creation\"\n";
		my ($jobNameM,$mptCmdM) = qsubSystem($qsubDir2."$shrt.sh",$mcmd,$matThr,(50)."G","${shrt}_mat",$jdep,"",1,[],$QSB);
		push(@jdeps,$jobNameM);
	}
	#clean up and marking stone that all worked out fine..
	my $clnCores = 4;
	$cmd = "";
	#compress the merged annotations (if uncompressed) and the per-category tables (-f: replace .gz copies from an earlier run)
	my @toZip = map { "$outD/$_.geneAss" } @emapCats;
	unshift(@toZip, $tarAnno3) if ($annoIn eq $tarAnno3);
	$cmd .= bgzfFilesCmd($clnCores, @toZip);
	$cmd .= "$rmBin -f -r $splDir;\n";
	$cmd .= _checkpoint_command($checkpointWriter, $stone, $cdhID, 'eggnog-annotation', "$tarAnno3.gz");
	$cmd .= "$rmBin -f "._inflightMarker('FuncEMAP')."\n"; #stage finished
	($jobName,$mptCmd) = qsubSystem($qsubDir2."CleanEMAP.sh",$cmd,$clnCores,(70)."G","${shrtDB}_CLN",join(";",@jdeps),"",1,[],$QSB);

	print "Done geneCat FuncEMAP sub, submitted all jobs\n";
	return $jobName; #final job of the stage
}

sub geneCatFunc{
	#annotates the protein catalog against one database (diamond/foldseek) and submits the rtk matrix job
	#returns (ID of the last submitted job, per-gene assignment file)
	my ($GCd,$tmpD, $DB, $ncore,$QSBopt) = @_;
	my $query = "$GCd/compl.incompl.$cdhID.prot.faa";
	die "Cannot find protein catalog $query\n" unless -s $query;
	my $outD = $GCd."/Anno/Func/";
	die "-functAligner has to be \"diamond\" or \"foldseek\"!\n" if ($funcAligner ne "diamond" && $funcAligner ne "foldseek");
	my $curDB = $DB; #"NOG";#CZy,ABRc,KGM,NOG
	my $qsubDir2 = "$qsubDir/Funct/";
	make_path($qsubDir2) unless -d $qsubDir2;
	#local copy of the submission options, so settings don't leak into other jobs
	my $QSB = _qsbCopy($QSBopt);
	$QSB->{qsubDir} = $qsubDir2;
		
	my $splitSize = _funcSplitSize($curDB);
	my %optsDia = (eval=>$minEVal,percID=>$minPerID,minPercSbjCov=>$minPercSbjCov,minPercQueryCov=>$minPercQueryCov,
			fastaSplits => $splitSize,ncore=>$ncore,align=>$funcAligner,
			#the catalog split is shared by all databases with this chunk size and removed by the final FuncAssign job
			splitPath=>_funcSplitDir($splitSize),keepSplits=>1,redo=>$redoFunc, minAlignLen=>$minAlLeng, minBitScore=>$minBitSc);
	if (exists $funcDBcutoffs{$curDB}){ #database specific cutoffs
		my $cut = $funcDBcutoffs{$curDB};
		$optsDia{$_} = $cut->{$_} foreach (keys %{$cut});
		print "$curDB cutoffs: ".join(", ", map {"$_=$optsDia{$_}"} sort keys %{$cut})."\n";
	}
	#matrix completion marker: written only by a successful matrix job (an existing L0 file alone can be partial)
	my $matDone = "$outD/.${curDB}.matrix.done";
	my $geneAssF = "$outD/DIAass_$curDB.srt.gzgeneAss.gz"; #name as in assignFuncPerGene
	#per-database record of the aligner and cutoffs behind the existing products. The stage stone only says that
	#something changed; here the database is realigned only if the aligner changed or the e-value became less strict
	#(the alignments lack hits between the old and the new cutoff). Any other change, including a stricter e-value,
	#re-interprets the existing alignments: the alignment e-value (alnEval) is kept and also used for chunks that are
	#still to be aligned, so all alignments share it. Products without a record (older runs) are kept.
	my $paramF = "$outD/.${curDB}.params";
	my @parseKeys = qw(eval percID minBitScore minAlignLen minPercSbjCov minPercQueryCov);
	#DIAMOND sensitivity of the alignments. Alignments made before it was recorded (DIAMOND default mode) are kept
	#and recorded as "default-kept"; a recorded sensitivity that differs from the current one realigns
	my %cur = (aligner => $funcAligner, alnEval => $optsDia{eval},
		sensitivity => ($funcAligner eq "diamond" ? $funcDiaSensitivity : "none"),
		map { $_ => $optsDia{$_} } @parseKeys);
	my $old = _readFuncParams($paramF);
	my $reparse = 0;
	$cur{sensitivity} = 'default-kept' if (!defined($old) && !$optsDia{redo} && -e $geneAssF);
	if (defined($old) && !$optsDia{redo}){
		my $oldSens = $old->{sensitivity} // 'default-kept';
		if ($old->{aligner} ne $cur{aligner} || $cur{eval} > $old->{alnEval}
				|| ($oldSens ne 'default-kept' && $oldSens ne $cur{sensitivity})){
			print "$curDB: aligner $old->{aligner} -> $cur{aligner}, alignment e-value $old->{alnEval} -> $cur{eval}, sensitivity $oldSens -> $cur{sensitivity}: realigning\n";
			$optsDia{redo} = 1;
		} else {
			$cur{alnEval} = $old->{alnEval};
			$cur{sensitivity} = $oldSens; #chunks still to be aligned match the existing ones
			my @changed = grep { "$old->{$_}" ne "$cur{$_}" } @parseKeys;
			if (@changed){
				print "$curDB: ".join(", ", map { "$_ $old->{$_} -> $cur{$_}" } @changed).": re-interpreting the existing alignments\n";
				unlink($geneAssF, $matDone);
				$reparse = 1;
			}
		}
	}
	$optsDia{alnEval} = $cur{alnEval}; #diamond/foldseek -e; the parser filters with $optsDia{eval}
	$optsDia{sensitivity} = $cur{sensitivity}; #diamond sensitivity mode ("default-kept": no flag)
	#geneAss missing although the marker exists (intermediates deleted): recompute instead of dying in the stone job
	my $doMatrix = ($optsDia{redo} || !-e $matDone || !-e $geneAssF) ? 1 : 0;
	_writeFuncParams($paramF,\%cur) if ($doMatrix || !defined($old));
	remove_tree("$outD/modules/") if ($curDB eq "KGM" && ($optsDia{redo} || $reparse) && -d "$outD/modules/"); #rtk module skips existing tables
	my ($allAss,$jdep) = assignFuncPerGene($query,$outD,$tmpD,$curDB,\%optsDia,$QSB,$doMatrix) ;
	my $tarAnno = "${allAss}geneAss"; #per-gene assignments are "$tarAnno.gz"
	my $matThr = 8; #rtk2 sumMat threads (parallel gzip reading and row parsing) and cores of the matrix jobs
	$QSB->{tmpSpace} = "0";
	my $matrixDep = $jdep;
	if ($doMatrix){
		my $tmpAnno = "$tarAnno.rtk.tmp"; #uncompressed, rtk-formatted copy
		my $cmd = "$rmBin -f $matDone\n";
		if ($curDB eq "ABRc"){
			$cmd .= "$pigzBin -dc $tarAnno.gz | $sedBin 's/,/\\|/g' |$sedBin 's/\\t/;/g' | $sedBin 's/;/\\t/' > $tmpAnno\n";
		} else {
			$cmd .= "$pigzBin -dc $tarAnno.gz | $sedBin 's/\\t/;/g' | $sedBin 's/;/\\t/' > $tmpAnno\n";
		}
		$cmd .= "$rareBin sumMat -i $GCd/$countMatrixF.gz -o $outD/$curDB -t $matThr -refD $tmpAnno $rtkFunDelims \n";
		$cmd .= "$rmBin -f $tmpAnno\n";
		if ($curDB eq "KGM"){ #KEGG modules from the diamond KO matrix (stale module tables were removed above)
			$cmd .= calc_modules("$outD/${curDB}L0.txt","$outD/modules/",0.5,0.5,0);
		}
		$cmd .= "$touchBin $matDone\n";
		my ($submittedDep,$submittedCmd) = qsubSystem($qsubDir2."${curDB}_matrix.sh",$cmd,$matThr,"12G","${curDB}_mat",$jdep,"",1,[],$QSB);
		$matrixDep = $submittedDep if (defined($submittedDep) && $submittedDep ne "");
	} elsif ($curDB eq "KGM"){ #matrix done, but module tables may be missing
		my $modCmd = calc_modules("$outD/${curDB}L0.txt","$outD/modules/",0.5,0.5,0);
		if ($modCmd ne ""){ #rtk2 module runs single-threaded
			my ($modDep,$modQcmd) = qsubSystem($qsubDir2."${curDB}_modules.sh",$modCmd,1,"12G","${curDB}_mod",$jdep,"",1,[],$QSB);
			$matrixDep = $modDep if (defined($modDep) && $modDep ne "");
		}
	}
	return ($matrixDep, "$tarAnno.gz");
}


#the files of an HMM database that FOAMassign reads: the HMM library (config key) and the table next to it
sub hmmAnnotationFiles{
	my ($DB) = @_;
	my ($hmm, $key, $table) = $DB eq "KOfam" ? ($FOAMhmm, "FOAMhmm_DB", "ko_list") : ($ABresHMM, "ABresHMM_DB", "AMR.LIB.anno.tsv");
	$table = dirname($hmm)."/$table";
	for my $need ($hmm, $table){
		die "$DB annotation needs $need ($key in the MATAFILER config names the HMM library). "
			. "helpers/install/installer.sh installs the $DB database (helpers/install/funcDBs.pl)\n" unless (-s $need);
	}
	return ($hmm, $table);
}

#the lowest threshold of KOfam's ko_list: hmmsearch reports no hit below it (-T), so no KO loses a hit that reaches its own
sub kofamMinThreshold{
	my ($koList) = @_;
	my $min;
	open my $in, '<', $koList or die "Cannot read $koList: $!\n";
	while (my $line = <$in>){
		my (undef, $thr, $type) = split /\t/, $line;
		next unless (defined($type) && $thr =~ /^\d+(?:\.\d+)?$/ && $thr > 0);
		$min = $thr if (!defined($min) || $thr < $min);
	}
	close $in;
	die "No KO with a threshold in $koList\n" unless (defined($min));
	return $min;
}

#KOfam (-mode KOfam, alias FOAM) and AMRFinderPlus (-mode AMRFinder, alias ABR): hmmsearch over the protein
#catalogue, best hit per gene, gene x annotation matrix (<DB>.mat). KOfam keeps a hit that reaches the
#threshold of its KO in ko_list (as KofamScan); AMRFinderPlus searches with the models' trusted cutoffs
#(--cut_tc, as AMRFinderPlus) and annotates each model's hits with family;subclass;class;subtype of
#AMR.LIB.anno.tsv; models that AMRFinderPlus does not report leave their genes unannotated.
sub FOAMassign{
	my ($GCd,$tmpD, $DB) = @_;
	my $query = "$GCd/compl.incompl.$cdhID.prot.faa";
	die "Cannot find protein catalog $query\n" unless -s $query;
	my ($hmmLib, $table) = hmmAnnotationFiles($DB);
	my $fastaSplits=10;
	my $splitDir = "$GLBtmp/${DB}split_"._gcTmpTag()."/"; #per mode: KOfam and AMRFinder may be queued at the same time
	my $ar = splitFastas($query,$fastaSplits,$splitDir);
	my @subFls = @{$ar};
	my @jdeps; my @allFiles;
	my $N = 20;my $jdep="";
	my $QSB = _qsbCopy($QSBoptHR); #local copy of the submission options
	$QSB->{tmpSpace} = "150G"; #tmp space required by the hmmsearch jobs
	my $minThr = $DB eq "KOfam" ? kofamMinThreshold($table) : 0;

	for (my $i =0 ; $i< @subFls;$i++){
		my $tmpOut = "$tmpD/$DB.hmm.dom.$i";
		my $outF = "$GCd/assig.$DB.$i";
		my $cmd = "$mkdirBin -p $tmpD\n";
		my $modelCol = '$4'; #KOfam: the profile name is the KO
		if ($DB eq "KOfam"){
			$cmd .= "$hmmBin3 --cpu $N -T $minThr --noali --domtblout $tmpOut $hmmLib $subFls[$i] > /dev/null\n";
			$cmd .= "$hmmBestHitScr -k $table $tmpOut > $tmpOut.BH\n";
		} else {
			$cmd .= "$hmmBin3 --cpu $N --cut_tc --noali --domtblout $tmpOut $hmmLib $subFls[$i] > /dev/null\n";
			#every reported hit passed its model's cutoffs: the best is the one with the highest full-sequence score
			$cmd .= "$hmmBestHitScr -c 8 -s 0 $tmpOut > $tmpOut.BH\n";
			$modelCol = '($5 == "-" ? $4 : $5)'; #AMR.LIB.anno.tsv names a model by its accession, else by its name
		}
		#best hit per gene (the helper does not need sorted input)
		$cmd .= "$awkBin '{printf (\"%s\\t%s\\n\", \$1, $modelCol)}' $tmpOut.BH | LC_ALL=C $sortBin > $outF.tmp\n$mvBin $outF.tmp $outF\n";
		$cmd .= "$rmBin -f -r $tmpOut*\n"; #the catalog chunks are removed by the collect job
		my $jobName = "$DB"."_$i";
		#die $cmd."\n";
		my ($jobDep,$jobCmd) = qsubSystem($qsubDir."$DB$i.sh",$cmd,$N,"1G",$jobName,"","",1,[],$QSB);
		push(@jdeps,$jobDep);
		push(@allFiles,$outF);
		#if ($i==5){die;}
	}
	#last job that converges all
	my $assigns = "$GCd/$DB.assign.txt";
	my $cmd = "";
	if ($DB eq "KOfam"){
		$cmd .= "$catBin ".join(" ",@allFiles). " > $assigns.tmp\n$mvBin $assigns.tmp $assigns\n";
	} else {
		#gene -> model (AMRFinder.models.txt), then gene -> family;subclass;class;subtype of the reported models
		my $models = "$GCd/$DB.models.txt";
		$cmd .= "$catBin ".join(" ",@allFiles). " > $models.tmp\n$mvBin $models.tmp $models\n";
		$cmd .= "$awkBin -F'\\t' 'NR==FNR { if (\$1 !~ /^#/ && \$2 != \"\") anno[\$1] = \$2; next } (\$2 in anno) { print \$1 \"\\t\" anno[\$2] }' $table $models > $assigns.tmp\n";
		$cmd .= "$mvBin $assigns.tmp $assigns\n";
	}
	$cmd .= "$rmBin -f ".join(" ",@allFiles) . "\n";
	$cmd .= "$rmBin -rf $splitDir\n";
	#tr [:blank:] \\t
	$cmd .= "$rareBin sumMat -i $GCd/$countMatrixF.gz -o $GCd/$DB.mat -t 1 -refD $assigns $rtkFunDelims \n";
	$QSB->{tmpSpace} = "0";
	my ($collectDep,$collectCmd) = qsubSystem($qsubDir."collect$DB.sh",$cmd,1,"40G","$DB"."Col",join(";",@jdeps),"",1,[],$QSB);
	#return $jdep,$outF;
}



# minlengthpercent=0    (mlp) Smaller contig must be at least this percent of larger contig's len    gth to be absorbed.
# minoverlappercent=0   (mop) Overlap must be at least this percent of smaller contig's length to     cluster and merge.
# minoverlap=200        (mo) Overlap must be at least this long to cluster and merge.


# /g/bork3/home/hildebra/bin/bbmap/./dedupe.sh in=/g/scb/bork/hildebra/SNP/GCs/SimuB/B0/compl.fna out=/g/scb/bork/hildebra/SNP/GCs/SimuB/X0/ddtest.compl.fna exact=f threads=20 outd=/g/scb/bork/hildebra/SNP/GCs/SimuB/X0/drop.fna minidentity=95 storename=t renameclusters=t usejni=t cluster=t k=18 -Xmx50g


#--------------------------- functional annotation helpers ---------------------------
#catalog-specific tag for shared temp dirs, so two catalogues never share split files
sub _gcTmpTag{
	my $p = Cwd::abs_path($GCdir); $p = $GCdir unless (defined $p);
	return substr(Digest::MD5::md5_hex("$p|$cdhID"),0,10);
}
#catalog chunk size for a -functDB database: smaller for KEGG/eggNOG, whose DIAMOND temp files grow with the chunk
sub _funcSplitSize{
	my ($db) = @_;
	return bigFuncDB($db) ? $fastaSplitsBig : $fastaSplits;
}
#catalog split shared by all -functDB databases with the same chunk size
sub _funcSplitDir{
	my ($size) = @_;
	my $d = "$GLBtmp/funcSplit_"._gcTmpTag();
	$d .= "_$size" if (defined($size) && $size ne $fastaSplits);
	return "$d/";
}
sub _funcTmpDir{
	return "$tmpDir/GCanno_"._gcTmpTag()."/";
}
sub _emapSplitDir{
	return "$GLBtmp/eggNOGmapper_"._gcTmpTag()."/";
}
#record of the eggNOG-mapper data dir behind a catalog's eggNOG-mapper annotations ("data_dir<TAB>path"),
#written when annotation jobs are submitted. Annotations without a record (older runs) are kept.
sub _emapParamF{
	my ($GCd) = @_;
	return "$GCd/Anno/Func/emapper/.emapper.params";
}
sub _emapDataID{
	my ($d) = @_;
	my $p = Cwd::abs_path($d); $p = $d unless (defined $p);
	$p =~ s{/+$}{};
	return $p;
}
#1 if the catalog's eggNOG-mapper annotations were made with other data than the configured eggNOGm_path_DB
sub _emapDataChanged{
	my ($GCd) = @_;
	my $old = _readInflight(_emapParamF($GCd))->{data_dir}; #plain "key<TAB>value" reader
	return 0 unless (defined($old));
	return ($old ne _emapDataID(getProgPaths("eggNOGm_path_DB"))) ? 1 : 0;
}
#a chunk that failed in the annotation of a one-step run (geneCat 0.64) still has its finished DIAMOND search: before
#annotating, eggNOG-mapper wrote the complete .seed_orthologs and sorted it (atomically) into .seed_orthologs.sorted.
#Reused as the chunk's seed file if both are newer than the chunk FASTA, the sorted file the newer. 1 if reused
sub _emapSalvageSeeds{
	my ($f) = @_;
	return 0 if (-s "$f.seeds");
	my $so = "$f.part.emapper.seed_orthologs";
	return 0 unless (-s "$so.sorted" && -e $so && (-M "$so.sorted") <= (-M $so) && (-M $so) <= (-M $f));
	return rename("$so.sorted", "$f.seeds") ? 1 : 0;
}
#parameters recorded in (and required by) the functional-annotation checkpoint
sub _funcStoneParams{
	return (functDB => $curDB_o, functAligner => $funcAligner,
		cutoffs => join(",", $minEVal, $minPerID, $minBitSc, $minAlLeng, $minPercSbjCov, $minPercQueryCov));
}
#$funcDBdefault without the optional databases that are not installed
sub _defaultFuncDBs{
	my @keep;
	foreach my $db (split /,/, $funcDBdefault){
		if ($funcDBoptional{$db}){
			my $why = _optionalFuncDBmissing($db);
			if ($why ne ""){
				print "NOTE: optional functional database $db not installed, skipped ($why)\n";
				next;
			}
		}
		push @keep, $db;
	}
	return join(",", @keep);
}
#"" if a -functDB database can be used, else why not
sub _optionalFuncDBmissing{
	my ($db) = @_;
	my ($DBpath) = eval { getSpecificDBpaths($db,0) };
	unless (defined($DBpath)){
		my $e = $@; $e =~ s/^getSpecificDBpaths:: //; $e =~ s/\s+$//;
		return $e;
	}
	if ($db =~ m/^(VDB|VFA|VFB)$/ && vfTabStale($DBpath)){ #VF.tab is built from both VFDB sets
		foreach my $set (qw(VFDB_setA_pro.fas VFDB_setB_pro.fas)){
			return "$DBpath$set is needed to build VF.tab" unless (-e "$DBpath$set" || -e "$DBpath$set.gz");
		}
	}
	return "";
}
#------ in-progress markers of the functional stages (FuncAssign, FuncEMAP) ------
#Before submitting, a stage creates Anno/Func/.<stage>.inflight (exclusively) and then records its final job in it;
#that job removes the marker after writing the stage stone. While the final job is queued or running, the stage is
#not submitted again (a second geneCat run would otherwise duplicate every job and the first run's final job would
#delete the catalog split under the second run's jobs). A final job that can never run (Slurm
#DependencyNeverSatisfied after a failed job), a finished one, or a submitter that died make the marker stale.
sub _inflightMarker{
	my ($stage) = @_;
	return "$GCdir/Anno/Func/.$stage.inflight";
}
sub _readInflight{
	my ($f) = @_;
	open my $fh, '<', $f or return {};
	my %r;
	while (my $l = <$fh>){
		$l =~ s/[\r\n]+$//;
		my ($k,$v) = split /\t/, $l, 2;
		$r{$k} = $v if (defined($v));
	}
	close $fh;
	return \%r;
}
#state of a submitted job: 'alive' (queued or running), 'dead' (pending on a dependency that failed) or 'gone'
sub _stageJobState{
	my ($job, $seen) = @_;
	my $qmode = $QSBoptHR->{qmode} // 'slurm';
	return 'gone' if ($qmode eq 'bash');
	my $id = $job;
	my $rTag = $QSBoptHR->{rTag} // '';
	$id =~ s/^\Q$rTag\E// if ($rTag ne '');
	return 'gone' unless ($id =~ /^\d+$/);
	if ($qmode eq 'slurm'){
		my $out = `squeue -h -j $id -o "%T|%r|%E" 2>&1`;
		if ($? == 0){
			return 'gone' unless ($out =~ /\S/);
			return 'dead' if ($out =~ /DependencyNeverSatisfied/i);
			#runs before supervision chained a stage's jobs with afterok: behind a failed job, Slurm reports
			#DependencyNeverSatisfied only for its direct dependents and "Dependency" for every job further down,
			#so a final job waiting on a stuck job is stuck too
			if ($out =~ /^PENDING\|Dependency\|(.*)$/m){
				my $deps = $1;
				$seen ||= { $id => 1 };
				foreach my $dep ($deps =~ /(\d+)/g){
					next if ($seen->{$dep}++);
					return 'dead' if (_stageJobState($dep, $seen) eq 'dead');
				}
			}
			return 'alive';
		}
		return 'gone' if ($out =~ /Invalid job id/i); #purged from the controller
	}
	return numLiveUserJobs($QSBoptHR, 0, $id) ? 'alive' : 'gone'; #other schedulers, or a transient squeue error
}
#"" if the stage may be submitted (a stale marker is removed), else why not
sub _stageInFlight{
	my ($stage) = @_;
	my $f = _inflightMarker($stage);
	return "" unless (-e $f);
	my $r = _readInflight($f);
	if (defined($r->{job}) && $r->{job} ne ""){
		my $state = _stageJobState($r->{job});
		return "$stage jobs from an earlier submission are still queued or running (final job $r->{job})" if ($state eq 'alive');
		print "$stage: final job $r->{job} of an earlier submission waits on a failed job and can never run; cancel it with your scheduler\n" if ($state eq 'dead');
	} else { #being submitted right now, or the submitter died before recording its final job
		my $host = $r->{host} // ''; my $pid = $r->{pid} // '';
		my $sameHost = ($host eq hostname() && $pid =~ /^\d+$/);
		my @st = CORE::stat($f); #File::stat overrides stat in this script
		my $age = time - ($st[9] // 0);
		if (($sameHost && kill(0, $pid)) || (!$sameHost && $age < 7200)){
			return "$stage is being submitted by another process ($host, pid $pid)";
		}
	}
	print "Removing stale $stage in-progress marker $f\n";
	unlink $f;
	return "";
}
#creates the marker exclusively; 0 if another process created it first
sub _inflightAcquire{
	my ($stage) = @_;
	my $f = _inflightMarker($stage);
	make_path(dirname($f)) unless (-d dirname($f));
	sysopen(my $fh, $f, O_WRONLY|O_CREAT|O_EXCL) or return 0;
	print {$fh} "host\t".hostname()."\npid\t$$\ntime\t".time."\n";
	close $fh;
	return 1;
}
sub _inflightRecordJob{
	my ($stage,$job) = @_;
	my $f = _inflightMarker($stage);
	return unless (-e $f); #already removed: the final job ran synchronously (local execution)
	if (!defined($job) || $job eq ""){ unlink $f; return; }
	open my $fh, '>>', $f or die "Cannot update $f: $!\n";
	print {$fh} "job\t$job\n";
	close $fh;
}
#runs a functional stage under supervision: while $build runs, qsubSystem records its jobs (Mods::JobGraph); they are
#then submitted as their prerequisites complete, and jobs killed for lack of memory (or lost to a node failure) are
#resubmitted, with 1.5x memory after an OOM, up to GENECAT_FUNC_ATTEMPTS (3) attempts; so are jobs that failed with a
#known transient error (an eggNOG-mapper annotation worker timeout). This process stays alive until every job finished;
#the stage's final job writes the stone and removes the in-flight marker. Dies with a report if a job failed for good
#(its dependents are not run, the others are).
sub _superviseFuncStage{
	my ($stage, $build) = @_;
	my $graph = newJobGraph();
	{
		local $QSBoptHR->{jobGraph} = $graph;
		$build->();
	}
	#a second geneCat run sees the stage busy while this controller job is alive
	_inflightRecordJob($stage, $ENV{SLURM_JOB_ID}) if (defined($ENV{SLURM_JOB_ID}) && $ENV{SLURM_JOB_ID} =~ /^\d+$/);
	my $res = runJobGraph($graph, $QSBoptHR, max_attempts => ($ENV{GENECAT_FUNC_ATTEMPTS} || 3), label => $stage,
		transient => qr/Annotation worker timed out/);
	die jobGraphReport($res) . "Fix the reported cause and rerun geneCat; finished jobs are not repeated.\n" unless ($res->{ok});
	print "$stage: all jobs finished" . (@{$res->{retried}} ? " (" . scalar(@{$res->{retried}}) . " needed a resubmission)" : "") . "\n";
	return "";
}
#runs a stage's submission under its marker; $submit returns the final job id
sub _submitStageOnce{
	my ($stage,$submit) = @_;
	my $busy = _stageInFlight($stage);
	if ($busy ne ""){ print "$busy: not submitting again\n"; return; }
	unless (_inflightAcquire($stage)){ print "$stage was just submitted by another process: not submitting again\n"; return; }
	my $finalJob = eval { $submit->() };
	if ($@){ my $err = $@; unlink _inflightMarker($stage); die $err; }
	_inflightRecordJob($stage, $finalJob);
}

#per-database parameter record (Anno/Func/.<DB>.params), "key<TAB>value" lines: aligner, alnEval (e-value the
#alignments were made with) and the parser cutoffs. Returns a hash ref, or undef if missing or incomplete.
sub _readFuncParams{
	my ($f) = @_;
	return undef unless (-s $f);
	open my $fh, '<', $f or return undef;
	my %r;
	while (my $l = <$fh>){
		$l =~ s/[\r\n]+$//;
		my ($k,$v) = split /\t/, $l, 2;
		$r{$k} = $v if (defined($v));
	}
	close $fh;
	for my $k (qw(aligner alnEval eval percID minBitScore minAlignLen minPercSbjCov minPercQueryCov)){
		return undef unless (defined($r{$k}) && $r{$k} ne "");
	}
	return undef unless ($r{alnEval} =~ /^[-+.eE\d]+$/); #compared numerically
	return \%r;
}
sub _writeFuncParams{
	my ($f,$p) = @_;
	my $tmp = "$f.tmp.$$";
	open my $fh, '>', $tmp or die "Cannot write $tmp: $!\n";
	print {$fh} map { "$_\t$p->{$_}\n" } sort keys %{$p} or die "Cannot write $tmp: $!\n";
	close $fh or die "Cannot close $tmp: $!\n";
	rename($tmp, $f) or die "Cannot rename $tmp to $f: $!\n";
}
#copy of the qsub options hash: per-job settings (constraints, tmp space, qsubDir) don't leak into later jobs
sub _qsbCopy{
	my ($h) = @_;
	my %c = %{$h};
	$c{constraint} = [ @{ $h->{constraint} || [] } ];
	return \%c;
}
