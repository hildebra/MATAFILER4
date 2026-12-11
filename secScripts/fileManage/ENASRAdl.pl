#!/usr/bin/env perl
use strict;
use warnings;

use Digest::MD5;
use File::Basename qw(basename dirname);
use File::Copy qw(move);
use File::Find ();
use File::Path qw(make_path remove_tree);
use File::Spec;
use FindBin qw($RealBin);
use Getopt::Long qw(GetOptions);
use IO::Uncompress::Gunzip qw($GunzipError);
use JSON::PP;
use POSIX qw(strftime);
use Text::ParseWords qw(parse_line);

use lib "$RealBin/../..";
use Mods::IO_Tamoc_progs qw(getProgPaths setConfigFile);

my %opt = (threads => 4, retries => 3);
GetOptions(
	'provider=s' => \$opt{provider}, 'accession=s' => \$opt{accession},
	'output-dir=s' => \$opt{output_dir}, 'metadata-out=s' => \$opt{metadata_out},
	'config=s' => \$opt{config},
	'threads=i' => \$opt{threads}, 'retries=i' => \$opt{retries},
	'wget=s' => \$opt{wget}, 'prefetch=s' => \$opt{prefetch},
	'fasterq-dump=s' => \$opt{fasterq_dump},
	'vdb-validate=s' => \$opt{vdb_validate},
	'compressor=s' => \$opt{compressor}, 'help' => \$opt{help},
	'exclude-strategy=s' => \$opt{exclude_strategy},
	'library-strategy=s' => \$opt{library_strategy},
) or die "Invalid arguments; use --help for usage\n";

setConfigFile($opt{config})
	if defined($opt{config}) && $opt{config} ne '';

if ($opt{help}) {
	print <<'USAGE';
Usage:
  ENASRAdl.pl --provider ena|sra|gsa --accession ID[,ID...]
               --output-dir DIR --metadata-out FILE [--threads N]
               [--config MATAFILER_CONFIG]
               [--exclude-strategy LIST] [--library-strategy LIST]

A study or project accession resolves to every run it contains, which
for many studies mixes 16S amplicon with shotgun libraries. Assembling
amplicon reads does not fail, it produces nonsense, so the strategy
breakdown is always reported and can be filtered:
  --exclude-strategy AMPLICON   drop these ENA library_strategy values
  --library-strategy WGS        keep only these values
Both take a comma-separated list and are empty by default. Prefer
excluding: library_strategy is submitter-declared and unreliable, so
shotgun runs are sometimes labelled OTHER or WGA and a WGS-only filter
would select nothing.

ENA downloads use the ENA Portal API and verify archive-supplied byte counts
and MD5 checksums. SRA downloads use NCBI prefetch, vdb-validate and
fasterq-dump. GSA (CNCB-NGDC Genome Sequence Archive) downloads take
CRA, CRR, CRX, SAMC or PRJC* accessions, or runs with their project
(CRA000000/CRR000000). Runs, sizes, platform and library strategy come
from GSA's run table on ngdc.cncb.ac.cn, the MD5 checksums from the
project's md5sum.txt on download.cncb.ac.cn. If the run table fails, CRA
and CRA/CRR accessions are downloaded from md5sum.txt alone (no platform:
SeqTech defaults to illumina; no strategy filters).
Every gzip FASTQ is decompressed and structurally validated before an
atomic completion manifest is published.
USAGE
	exit 0;
}
for my $required (qw(provider accession output_dir metadata_out)) {
	(my $flag = $required) =~ s/_/-/g;
	die "--$flag is required\n"
		unless defined($opt{$required}) && $opt{$required} ne '';
}
$opt{provider} = lc $opt{provider};
die "--provider must be 'ena', 'sra' or 'gsa'\n"
	unless $opt{provider} =~ /^(?:ena|sra|gsa)$/;
die "--threads must be a positive integer\n"
	unless $opt{threads} =~ /^\d+$/ && $opt{threads} > 0;
die "--retries must be a positive integer\n"
	unless $opt{retries} =~ /^\d+$/ && $opt{retries} > 0;

sub normalise_accessions {
	my ($value) = @_;
	my @ids = grep { length } split /[\s,;]+/, $value;
	die "No archive accessions were supplied\n" unless @ids;
	my %seen;
	# GSA runs are named with their project: CRA000000/CRR000000
	my $part = qr/[A-Za-z0-9][A-Za-z0-9_.-]*/;
	my $allowed = $opt{provider} eq 'gsa' ? qr{^$part(?:/$part)?$} : qr{^$part$};
	for my $id (@ids) {
		die "Unsafe or unsupported accession '$id'\n"
			unless $id =~ $allowed;
	}
	return [grep { !$seen{$_}++ } @ids];
}

my $accessions = normalise_accessions($opt{accession});
my $accession_key = join(',', @{$accessions});
make_path($opt{output_dir}) unless -d $opt{output_dir};
die "Output directory is not writable: $opt{output_dir}\n"
	unless -d $opt{output_dir} && -w $opt{output_dir};

sub atomic_write {
	my ($path, $text) = @_;
	my $dir = dirname($path);
	make_path($dir) unless -d $dir;
	my $temporary = "$path.tmp.$$";
	open my $fh, '>', $temporary or die "Cannot write $temporary: $!\n";
	print {$fh} $text or die "Cannot write $temporary: $!\n";
	close $fh or die "Cannot close $temporary: $!\n";
	rename $temporary, $path or die "Cannot replace $path: $!\n";
}

sub read_json {
	my ($path) = @_;
	return unless -s $path;
	open my $fh, '<', $path or return;
	local $/;
	my $text = <$fh>;
	close $fh;
	my $decoded = eval { JSON::PP->new->decode($text) };
	return ref($decoded) eq 'HASH' ? $decoded : undef;
}

sub executable {
	my (@names) = grep { defined($_) && $_ ne '' } @_;
	for my $name (@names) {
		if (File::Spec->file_name_is_absolute($name) || $name =~ m{[\\/]}) {
			return $name if -f $name && -x $name;
			next;
		}
		for my $dir (File::Spec->path()) {
			my $candidate = File::Spec->catfile($dir, $name);
			return $candidate if -f $candidate && -x $candidate;
		}
	}
	return;
}

sub configured_executable {
	my ($override, $config_key, $description) = @_;
	my @configured;
	if (defined($override) && $override ne '') {
		@configured = ($override);
	} elsif (ref($config_key) eq 'ARRAY') {
		@configured = @{getProgPaths($config_key, 0)};
	} else {
		@configured = (getProgPaths($config_key));
	}
	my $resolved = executable(@configured);
	die "Configured $description executable is unavailable: "
		.join(', ', grep { defined($_) && $_ ne '' } @configured)."\n"
		unless defined $resolved;
	return $resolved;
}

sub run_checked {
	my (@command) = @_;
	my $status = system(@command);
	return if $status == 0;
	my $detail = $status == -1 ? "could not execute: $!"
		: ($status & 127) ? "signal ".($status & 127)
		: "exit code ".($status >> 8);
	die "Command failed ($detail): ".join(' ', @command)."\n";
}

sub md5_file {
	my ($path) = @_;
	open my $fh, '<', $path or die "Cannot read $path: $!\n";
	binmode $fh;
	my $digest = Digest::MD5->new->addfile($fh)->hexdigest;
	close $fh;
	return $digest;
}

sub validate_fastq {
	my ($path) = @_;
	my $fh;
	if ($path =~ /\.gz$/i) {
		$fh = IO::Uncompress::Gunzip->new($path, MultiStream => 1)
			or die "Cannot decompress $path: $GunzipError\n";
	} else {
		open $fh, '<', $path or die "Cannot read $path: $!\n";
	}
	my $records = 0;
	while (1) {
		my $header = <$fh>;
		last unless defined $header;
		my $sequence = <$fh>;
		my $plus = <$fh>;
		my $quality = <$fh>;
		die "Truncated FASTQ record in $path after $records complete record(s)\n"
			unless defined($sequence) && defined($plus) && defined($quality);
		die "Invalid FASTQ header in $path at record ".($records + 1)."\n"
			unless $header =~ /^\@/;
		die "Invalid FASTQ separator in $path at record ".($records + 1)."\n"
			unless $plus =~ /^\+/;
		chomp($sequence, $quality);
		$sequence =~ s/\r$//;
		$quality =~ s/\r$//;
		die "Sequence/quality length mismatch in $path at record ".($records + 1)."\n"
			unless length($sequence) == length($quality);
		$records++;
	}
	close $fh or die "Cannot finish reading $path: $!\n";
	die "FASTQ contains no records: $path\n" unless $records;
	return $records;
}

sub validate_record {
	my ($record, $directory) = @_;
	return 0 unless ref($record) eq 'HASH';
	my $filename = $record->{filename} // '';
	return 0 if $filename eq '' || basename($filename) ne $filename;
	my $path = File::Spec->catfile($directory, $filename);
	my @stat = stat($path);
	return 0 unless @stat && $stat[7] > 0;
	return 0 if defined($record->{bytes}) && $record->{bytes} ne ''
		&& $stat[7] != $record->{bytes};
	return 0 if ($record->{md5} || '') ne ''
		&& lc(md5_file($path)) ne lc($record->{md5});
	my $records = eval { validate_fastq($path) };
	return 0 unless defined($records) && $records > 0 && !$@;
	$record->{records} = $records;
	return 1;
}

sub metadata_reusable {
	my ($metadata) = @_;
	return 0 unless ref($metadata) eq 'HASH'
		&& ($metadata->{schema} || 0) == 1
		&& ($metadata->{provider} || '') eq $opt{provider}
		&& ($metadata->{accession} || '') eq $accession_key
		&& ref($metadata->{files}) eq 'ARRAY' && @{$metadata->{files}};
	for my $record (@{$metadata->{files}}) {
		return 0 unless validate_record($record, $opt{output_dir});
	}
	return 1;
}

my $internal_manifest = File::Spec->catfile($opt{output_dir}, 'download.json');
for my $candidate ($internal_manifest, $opt{metadata_out}) {
	my $metadata = read_json($candidate);
	next unless metadata_reusable($metadata);
	my $json = JSON::PP->new->canonical->pretty->encode($metadata);
	atomic_write($internal_manifest, $json);
	atomic_write($opt{metadata_out}, $json);
	print "Validated existing $opt{provider} download for $accession_key in $opt{output_dir}\n";
	exit 0;
}

my $wget;
sub wget_tool {
	$wget ||= configured_executable($opt{wget}, 'wget', 'wget');
	return $wget;
}

sub url_encode {
	my ($value) = @_;
	$value =~ s/([^A-Za-z0-9_.~-])/sprintf("%%%02X", ord($1))/ge;
	return $value;
}

# Options: post_data (sent as a POST body), user_agent.
sub fetch_url {
	my ($url, $destination, %options) = @_;
	my $temporary = "$destination.part.$$";
	unlink $temporary if -e $temporary;
	my @extra;
	push @extra, '--post-data', $options{post_data} if defined $options{post_data};
	push @extra, '--user-agent', $options{user_agent} if defined $options{user_agent};
	# GSA's download host refuses or resets a share of connections at random;
	# wget retries a refused connection only with --retry-connrefused.
	run_checked(
		wget_tool(), '--quiet', '--https-only', '--tries', $opt{retries},
		'--retry-connrefused', '--waitretry', '10',
		'--timeout', '60', @extra, '--output-document', $temporary, $url,
	);
	die "Download produced an empty file: $url\n" unless -s $temporary;
	rename $temporary, $destination
		or die "Cannot publish download $destination: $!\n";
}

sub seqtech_for_platform {
	my ($platform) = @_;
	$platform = uc($platform // '');
	return 'PB'  if $platform =~ /PACBIO/;
	return 'ONT' if $platform =~ /OXFORD[_ ]NANOPORE/;
	return '454' if $platform =~ /(?:^|_)LS454$/ || $platform eq '454';
	return 'ill';
}

sub infer_seqtech {
	my (@platforms) = @_;
	my %technologies = map { seqtech_for_platform($_) => 1 }
		grep { defined($_) && $_ ne '' } @platforms;
	die "Archive metadata mixes incompatible sequencing technologies: "
		.join(', ', sort keys %technologies)."\n" if keys(%technologies) > 1;
	return (keys(%technologies))[0] || 'ill';
}

sub ena_role {
	my ($layout, $uri, $index, $count) = @_;
	return 'single' unless uc($layout || '') eq 'PAIRED';
	my $name = basename($uri);
	return 'r1' if $name =~ /(?:^|[_.])1(?:[_.]|\.f(?:ast)?q)/i;
	return 'r2' if $name =~ /(?:^|[_.])2(?:[_.]|\.f(?:ast)?q)/i;
	# Positional fallback only for exactly two unnamed mates: ENA lists
	# SRRx.fastq.gz;SRRx_1..;SRRx_2.. for runs with an extra unpaired file.
	return 'r1' if $index == 0 && $count == 2;
	return 'r2' if $index == 1 && $count == 2;
	return 'single';
}

# Downloads one manifest file unless a valid copy is already in place, then
# checks it against the archive's MD5 (and byte count, where the archive
# gives one) and validates the FASTQ records. Files without an archive byte
# count record the size of the validated download.
sub obtain_record {
	my ($record, $archive) = @_;
	my $filename = $record->{filename};
	my $destination = File::Spec->catfile($opt{output_dir}, $filename);
	if (!validate_record($record, $opt{output_dir})) {
		unlink $destination if -e $destination;
		my $last_error = '';
		for my $attempt (1 .. $opt{retries}) {
			my $ok = eval {
				fetch_url($record->{url}, $destination);
				die "$archive byte-count mismatch for $filename\n"
					if defined($record->{bytes})
						&& -s $destination != $record->{bytes};
				die "$archive MD5 mismatch for $filename\n"
					unless lc(md5_file($destination)) eq $record->{md5};
				$record->{records} = validate_fastq($destination);
				1;
			};
			last if $ok;
			$last_error = $@ || 'unknown validation failure';
			unlink $destination if -e $destination;
		}
		die "Could not download and validate $archive file $filename: $last_error"
			unless -s $destination;
	}
	$record->{bytes} = 0 + (-s $destination) unless defined $record->{bytes};
	return $record;
}

# Library-strategy selection (--exclude-strategy, --library-strategy) for the
# archives whose metadata gives one (ENA, GSA's run table).
my (%strategy_seen, %strategy_dropped);
my %drop_strategy = map { uc($_) => 1 }
	grep { $_ ne '' } split /\s*,\s*/, ($opt{exclude_strategy} || '');
my %keep_strategy = map { uc($_) => 1 }
	grep { $_ ne '' } split /\s*,\s*/, ($opt{library_strategy} || '');

sub strategy_selected {
	my ($strategy) = @_;
	$strategy = uc($strategy || 'UNKNOWN');
	$strategy_seen{$strategy}++;
	if ((%keep_strategy && !$keep_strategy{$strategy}) || $drop_strategy{$strategy}) {
		$strategy_dropped{$strategy}++;
		return 0;
	}
	return 1;
}

sub report_strategies {
	my ($archive) = @_;
	if (%strategy_seen) {
		print "$archive library_strategy: "
			.join(', ', map { "$_: $strategy_seen{$_}" }
				sort keys %strategy_seen)."\n";
	}
	if (%strategy_dropped) {
		print 'Excluded by library_strategy: '
			.join(', ', map { "$_: $strategy_dropped{$_}" }
				sort keys %strategy_dropped)."\n";
	} elsif (keys(%strategy_seen) > 1
			&& !length($opt{exclude_strategy} || '')
			&& !length($opt{library_strategy} || '')) {
		#a mixed study with no selection is the case that silently
		#assembles amplicon reads, so say so plainly
		warn "This accession mixes several library strategies and no "
			."selection was requested; every run above will be "
			."downloaded. Use --exclude-strategy AMPLICON to drop "
			."amplicon runs.\n";
	}
}

sub download_ena {
	my (@files, @platforms);
	my (%runs, %filenames);
	my @no_files;
	for my $requested (@{$accessions}) {
		my $report = File::Spec->catfile(
			$opt{output_dir}, ".ena-report-$requested-$$.tsv",
		);
		my $url = 'https://www.ebi.ac.uk/ena/portal/api/filereport?'
			.'accession='.url_encode($requested)
			.'&result=read_run&fields=run_accession,instrument_platform,library_layout,library_strategy,fastq_ftp,fastq_md5,fastq_bytes'
			.'&format=tsv&download=true';
		fetch_url($url, $report);
		open my $fh, '<', $report or die "Cannot read ENA report $report: $!\n";
		my $header = <$fh>;
		die "ENA returned no metadata for accession $requested\n" unless defined $header;
		chomp $header;
		$header =~ s/\r$//;
		my @headers = split /\t/, $header, -1;
		my %column;
		@column{@headers} = (0 .. $#headers);
		for my $required (qw(run_accession instrument_platform library_layout library_strategy fastq_ftp fastq_md5 fastq_bytes)) {
			die "ENA report for $requested lacks '$required'\n"
				unless exists $column{$required};
		}
		my $rows = 0;
		while (my $line = <$fh>) {
			chomp $line;
			$line =~ s/\r$//;
			next if $line eq '';
			my @values = split /\t/, $line, -1;
			my $run = $values[$column{run_accession}] || '';
			next if $run eq '';
			$rows++;
			next if $runs{$run}++;
			my $platform = $values[$column{instrument_platform}] || '';
			my $layout = $values[$column{library_layout}] || '';
			next unless strategy_selected($values[$column{library_strategy}]);
			my @uris = split /;/, ($values[$column{fastq_ftp}] || '');
			my @md5s = split /;/, ($values[$column{fastq_md5}] || '');
			my @bytes = split /;/, ($values[$column{fastq_bytes}] || '');
			#ENA accumulates runs that exist but expose nothing to download.
			#Skip them loudly rather than aborting the whole study.
			if (!@uris || $uris[0] eq '') {
				warn "Skipping run $run (requested as $requested): ENA exposes no public FASTQ files\n";
				push @no_files, $run;
				next;
			}
			die "ENA metadata has inconsistent file/checksum/size counts for run $run\n"
				unless @uris == @md5s && @uris == @bytes;
			push @platforms, $platform if $platform ne '';
			for my $index (0 .. $#uris) {
				my $uri = $uris[$index];
				$uri =~ s{^ftp://}{};
				my $download_url = $uri =~ m{^https://} ? $uri : "https://$uri";
				die "ENA returned a non-EBI FASTQ location for $run: $download_url\n"
					unless $download_url =~ m{^https://(?:[^/]+\.)?(?:ebi\.ac\.uk|sra\.ebi\.ac\.uk)/}i;
				my $filename = basename($uri);
				die "Unsafe ENA FASTQ filename for $run: $filename\n"
					if $filename eq '' || $filename =~ m{[\\/]};
				die "ENA FASTQ filename collision: $filename\n" if $filenames{$filename}++;
				die "Invalid ENA byte count for $run/$filename\n"
					unless $bytes[$index] =~ /^\d+$/ && $bytes[$index] > 0;
				die "Invalid ENA MD5 for $run/$filename\n"
					unless $md5s[$index] =~ /^[0-9a-fA-F]{32}$/;
				my $record = {
					run => $run, filename => $filename,
					role => ena_role($layout, $uri, $index, scalar @uris),
					layout => uc($layout || 'UNKNOWN'),
					bytes => 0 + $bytes[$index], md5 => lc($md5s[$index]),
					url => $download_url,
				};
				obtain_record($record, 'ENA');
				push @files, $record;
			}
		}
		close $fh;
		unlink $report;
		die "ENA returned no read runs for accession $requested\n" unless $rows;
	}
	report_strategies('ENA');
	warn 'Skipped '.scalar(@no_files)." run(s) with no downloadable "
		."files: ".join(', ', @no_files)."\n" if @no_files;
	die "No runs remain after selection; check the library_strategy "
		."breakdown above\n" unless @files;
	return (\@files, \@platforms);
}

sub ncbi_run_info {
	my @records;
	for my $requested (@{$accessions}) {
		my $report = File::Spec->catfile(
			$opt{output_dir}, ".sra-runinfo-$requested-$$.csv",
		);
		my $url = 'https://trace.ncbi.nlm.nih.gov/Traces/sra/sra.cgi?'
			.'save=efetch&db=sra&rettype=runinfo&term='.url_encode($requested);
		my $fetched = eval { fetch_url($url, $report); 1 };
		if (!$fetched) {
			unlink $report if -e $report;
			die "NCBI RunInfo lookup failed for non-run accession $requested: $@"
				unless $requested =~ /^[SED]RR\d+$/i;
			warn "NCBI RunInfo lookup failed for $requested; using the run accession and default sequencing technology\n";
			push @records, {run => uc($requested), platform => '', layout => 'UNKNOWN'};
			next;
		}
		open my $fh, '<', $report or die "Cannot read NCBI RunInfo $report: $!\n";
		my $header = <$fh>;
		die "NCBI returned no RunInfo for $requested\n" unless defined $header;
		chomp $header;
		$header =~ s/\r$//;
		my @headers = parse_line(',', 0, $header);
		my %column;
		@column{@headers} = (0 .. $#headers);
		die "NCBI RunInfo lacks a Run column for $requested\n" unless exists $column{Run};
		my $rows = 0;
		while (my $line = <$fh>) {
			chomp $line;
			$line =~ s/\r$//;
			next if $line eq '';
			my @values = parse_line(',', 0, $line);
			my $run = $values[$column{Run}] || '';
			next unless $run =~ /^[SED]RR\d+$/i;
			push @records, {
				run => uc($run),
				platform => exists($column{Platform}) ? ($values[$column{Platform}] || '') : '',
				layout => exists($column{LibraryLayout}) ? ($values[$column{LibraryLayout}] || 'UNKNOWN') : 'UNKNOWN',
			};
			$rows++;
		}
		close $fh;
		unlink $report;
		die "NCBI returned no run accessions for $requested\n" unless $rows;
	}
	my %seen;
	return [grep { !$seen{$_->{run}}++ } @records];
}

sub find_sra_path {
	my ($cache, $run) = @_;
	for my $candidate (
		File::Spec->catfile($cache, "$run.sra"),
		File::Spec->catfile($cache, $run),
		File::Spec->catfile($cache, $run, "$run.sra"),
	) {
		return $candidate if -f $candidate && -s $candidate;
	}
	my @matches;
	File::Find::find({
		no_chdir => 1,
		wanted => sub {
			return unless -f $_ && -s _;
			my $name = basename($_);
			push @matches, $File::Find::name if $name eq $run || $name eq "$run.sra";
		},
	}, $cache);
	die "prefetch completed but no SRA object was found for $run in $cache\n"
		unless @matches == 1;
	return $matches[0];
}

sub compress_fastq {
	my ($path, $compressor) = @_;
	my $name = basename($compressor);
	if ($name =~ /bgzip/i) {
		run_checked($compressor, '-f', '-@', $opt{threads}, $path);
	} elsif ($name =~ /pigz/i) {
		run_checked($compressor, '-f', '-p', $opt{threads}, $path);
	} else {
		run_checked($compressor, '-f', $path);
	}
	my $compressed = "$path.gz";
	die "Compression did not produce $compressed\n" unless -s $compressed;
	return $compressed;
}

sub sra_role {
	my ($run, $filename) = @_;
	return 'r1' if $filename eq $run.'_1.fastq';
	return 'r2' if $filename eq $run.'_2.fastq';
	return 'single' if $filename eq $run.'.fastq';
	die "Unexpected fasterq-dump output for $run: $filename\n";
}

sub download_sra {
	my $prefetch = configured_executable(
		$opt{prefetch}, 'prefetch', 'NCBI SRA prefetch',
	);
	my $fasterq = configured_executable(
		$opt{fasterq_dump}, 'fasterq-dump', 'NCBI fasterq-dump',
	);
	my $validator = configured_executable(
		$opt{vdb_validate}, 'vdb-validate', 'NCBI vdb-validate',
	);
	my $compressor = configured_executable(
		$opt{compressor}, [qw(bgzip pigz gzip)], 'FASTQ compressor',
	);
	my $runs = ncbi_run_info();
	my $cache = File::Spec->catdir($opt{output_dir}, '.ncbi-cache');
	my $conversion_root = File::Spec->catdir($opt{output_dir}, '.fasterq');
	make_path($cache, $conversion_root);
	my (@files, @platforms);
	for my $record (@{$runs}) {
		my $run = $record->{run};
		push @platforms, $record->{platform} if $record->{platform} ne '';
		my $run_cache = File::Spec->catdir($cache, $run);
		run_checked($prefetch, '--max-size', 'u', '--output-directory', $run_cache, $run);
		my $sra_path = find_sra_path($run_cache, $run);
		my $validated = eval { run_checked($validator, $sra_path); 1 };
		if (!$validated) {
			my $validation_error = $@ || 'unknown validation failure';
			remove_tree($run_cache);
			die "NCBI SRA validation failed for $run; removed the invalid cache: "
				.$validation_error;
		}
		my $conversion = File::Spec->catdir($conversion_root, $run);
		remove_tree($conversion) if -d $conversion;
		make_path($conversion);
		run_checked(
			$fasterq, '--split-3', '-e', $opt{threads},
			'--outdir', $conversion, '-t', $conversion, $sra_path,
		);
		opendir my $dh, $conversion
			or die "Cannot inspect fasterq-dump output $conversion: $!\n";
		my @fastqs = sort grep {
			/^\Q$run\E(?:_[12])?\.fastq$/
				&& -f File::Spec->catfile($conversion, $_)
		} readdir $dh;
		closedir $dh;
		die "fasterq-dump produced no FASTQ files for $run\n" unless @fastqs;
		my %role_counts;
		for my $filename (@fastqs) {
			my $role = sra_role($run, $filename);
			my $plain = File::Spec->catfile($conversion, $filename);
			my $records = validate_fastq($plain);
			my $compressed = compress_fastq($plain, $compressor);
			my $destination_name = "$filename.gz";
			my $destination = File::Spec->catfile($opt{output_dir}, $destination_name);
			unlink $destination if -e $destination;
			move($compressed, $destination)
				or die "Cannot publish $destination: $!\n";
			my $file_record = {
				run => $run, filename => $destination_name, role => $role,
				layout => uc($record->{layout} || 'UNKNOWN'),
				bytes => 0 + (-s $destination),
				md5 => md5_file($destination), records => $records,
			};
			die "Published SRA FASTQ failed validation: $destination\n"
				unless validate_record($file_record, $opt{output_dir});
			push @files, $file_record;
			$role_counts{$role} = $records;
		}
		die "SRA paired FASTQs contain different record counts for $run\n"
			if exists($role_counts{r1}) != exists($role_counts{r2})
				|| (exists($role_counts{r1}) && $role_counts{r1} != $role_counts{r2});
	}
	remove_tree($cache, $conversion_root);
	return (\@files, \@platforms);
}

# GSA (CNCB-NGDC Genome Sequence Archive).
# - The runs, their files and sizes, platform, layout and library strategy
#   come from GSA's run table on ngdc.cncb.ac.cn (not a documented API). That
#   host refuses wget's own user agent (HTTP 445) but not a client that names
#   itself, so these requests say MATAFILER4.
# - The MD5 checksums come from the project's md5sum.txt on the download host,
#   which lists every file of every run (/CRA000000/CRR000000/CRR000000_f1.fq.gz).
#   A project lives in one of several storage areas (gsa, gsa2, ...).
# - When the run table fails or has no runs, a project (CRA) or its runs
#   (CRA/CRR) are still downloaded from md5sum.txt alone, without platform,
#   sizes or library strategy.
my $gsa_host = 'https://download.cncb.ac.cn';
my $gsa_meta = 'https://ngdc.cncb.ac.cn/gsa';
my $gsa_agent = 'MATAFILER4';
my @gsa_areas = qw(gsa gsa2 gsa3 gsa4 gsa5 gsa6 gsa1);
my $gsa_table_limit = 9999;
my @gsa_columns = qw(Run FileName FileSize Download_path LibraryStrategy LibraryLayout Platform);

sub slurp_and_remove {
	my ($path) = @_;
	open my $fh, '<', $path or die "Cannot read $path: $!\n";
	local $/;
	my $text = <$fh>;
	close $fh;
	unlink $path;
	return $text;
}

# CSV as GSA writes it: fields in double quotes may hold commas, newlines and
# doubled quotes.
sub parse_csv {
	my ($text) = @_;
	$text =~ s/^\xEF\xBB\xBF//;
	$text =~ s/\r\n/\n/g;
	my (@rows, @row);
	pos($text) = 0;
	while (pos($text) < length $text) {
		if ($text =~ /\G"((?:[^"]|"")*)"/gc) {
			(my $value = $1) =~ s/""/"/g;
			push @row, $value;
		} else {
			$text =~ /\G([^,\n"]*)/gc;
			push @row, $1;
		}
		next if $text =~ /\G,/gc;
		if ($text =~ /\G\n/gc || pos($text) >= length $text) {
			push @rows, [@row];
			@row = ();
			next;
		}
		die "Malformed CSV near '".substr($text, pos($text), 40)."'\n";
	}
	return \@rows;
}

sub gsa_table {
	my ($label, $url, $post) = @_;
	my $file = File::Spec->catfile($opt{output_dir}, ".gsa-table-$$.csv");
	fetch_url($url, $file, user_agent => $gsa_agent, post_data => $post);
	my $rows = parse_csv(slurp_and_remove($file));
	my $header = shift @{$rows};
	die "GSA's run table for $label is empty\n" unless $header && @{$header};
	my @missing = grep { my $name = $_; !grep { $_ eq $name } @{$header} } @gsa_columns;
	die "GSA's run table for $label lacks ".join(', ', @missing)
		." (has its format changed?)\n" if @missing;
	my @records;
	for my $row (@{$rows}) {
		my %record;
		@record{@{$header}} = map { defined($_) ? $_ : '' } @{$row}[0 .. $#{$header}];
		push @records, \%record if $record{Run} ne '';
	}
	die "GSA's run table for $label has $gsa_table_limit runs, the most GSA returns; "
		."name smaller accessions\n" if @records >= $gsa_table_limit;
	return \@records;
}

sub gsa_project_table {
	my ($project) = @_;
	return gsa_table($project, "$gsa_meta/search/getRunInfoByCra",
		"searchTerm=$project&totalDatas=$gsa_table_limit&downLoadCount=$gsa_table_limit");
}

# Experiment (CRX), sample (SAMC) and BioProject (PRJC*) accessions
sub gsa_lookup_table {
	my ($id) = @_;
	return gsa_table($id, "$gsa_meta/search/getRunInfo",
		'searchTerm=%26quot%3B'.$id.'%26quot%3B'
		."&totalDatas=$gsa_table_limit&downLoadCount=$gsa_table_limit");
}

sub gsa_project_of_run {
	my ($run) = @_;
	my $page = File::Spec->catfile($opt{output_dir}, ".gsa-search-$run-$$.html");
	eval { fetch_url("$gsa_meta/search?searchTerm=$run", $page, user_agent => $gsa_agent); 1 }
		or die "GSA's search page did not answer for run $run; give it with its project "
			."as CRA000000/$run. $@";
	my %projects = map { $_ => 1 } slurp_and_remove($page) =~ m{browse/(CRA\d+)/\Q$run\E\b}g;
	die "GSA's search page gives ".(keys(%projects) ? 'several projects' : 'no project')
		." for run $run; give it with its project as CRA000000/$run\n"
		unless keys(%projects) == 1;
	return (keys %projects)[0];
}

# md5sum.txt of a project: {area, runs => {CRR => [{filename, md5}]}, order => [CRR...]}.
# With an area, only that one is read; without, the areas are tried in turn.
my %gsa_listing;
sub gsa_listing {
	my ($project, $known_area) = @_;
	my $key = $project.'/'.($known_area || '');
	return $gsa_listing{$key} if $gsa_listing{$key};
	my $listing = File::Spec->catfile($opt{output_dir}, ".gsa-md5-$project-$$.txt");
	my $area;
	AREA: for my $candidate ($known_area ? ($known_area) : @gsa_areas) {
		for my $attempt (1 .. $opt{retries}) {
			my $fetched = eval {
				fetch_url("$gsa_host/$candidate/$project/md5sum.txt", $listing); 1;
			};
			if ($fetched) { $area = $candidate; last AREA; }
			my $error = $@ || 'unknown error';
			unlink $listing if -e $listing;
			# wget exit 8: the server answered with an error (404: not in this area)
			next AREA if $error =~ /\(exit code 8\)/;
			die "Cannot reach the GSA download host for $project: $error"
				if $attempt == $opt{retries};
		}
	}
	die "GSA lists no md5sum.txt for $project in storage area(s) "
		.join(', ', $known_area ? ($known_area) : @gsa_areas)
		." of $gsa_host: is it a public, released CRA project?\n" unless defined $area;
	my (%runs, @order);
	for my $line (split /\r?\n/, slurp_and_remove($listing)) {
		next if $line =~ /^\s*$/;
		die "Unexpected line in GSA md5sum.txt of $project: $line\n"
			unless $line =~ m{^([0-9a-fA-F]{32})\s+\*?/?(CRA\d+)/(CRR\d+)/([^/\s]+)\s*$};
		my ($md5, $listed_project, $run, $filename) = (lc $1, $2, $3, $4);
		die "GSA md5sum.txt of $project lists a file of $listed_project\n"
			unless $listed_project eq $project;
		push @order, $run unless $runs{$run};
		push @{$runs{$run}}, {filename => $filename, md5 => $md5};
	}
	die "GSA md5sum.txt of $project lists no files\n" unless @order;
	return $gsa_listing{$key} = {area => $area, runs => \%runs, order => \@order};
}

# A run from the run table: its files (with sizes and locations), MD5s from
# the md5sum.txt of the storage area the table names.
sub gsa_run_from_table {
	my ($record) = @_;
	my $run = $record->{Run};
	my @names = split /\|/, $record->{FileName};
	my @sizes = split /\|/, $record->{FileSize};
	my @paths = split /\|/, $record->{Download_path};
	die "GSA's run table has inconsistent file, size and location counts for $run\n"
		unless @names && @names == @sizes && @names == @paths;
	my (@files, $project, $area);
	for my $index (0 .. $#names) {
		die "GSA's run table gives an unexpected location for $run: $paths[$index]\n"
			unless $paths[$index] =~ m{^(?:ftp|https?)://download\.(?:big|cncb)\.ac\.cn/(gsa\d*)/(CRA\d+)/\Q$run\E/([^/]+)$};
		my ($file_area, $file_project, $filename) = ($1, $2, $3);
		die "GSA's run table names $filename for $run, but its location holds $names[$index]\n"
			unless $filename eq $names[$index];
		die "GSA's run table puts the files of $run in several projects or areas\n"
			if defined($project) && ($project ne $file_project || $area ne $file_area);
		($project, $area) = ($file_project, $file_area);
		die "Invalid GSA byte count for $run/$filename\n"
			unless $sizes[$index] =~ /^\d+$/ && $sizes[$index] > 0;
		push @files, {filename => $filename, bytes => 0 + $sizes[$index]};
	}
	my $listing = gsa_listing($project, $area);
	my %md5 = map { $_->{filename} => $_->{md5} } @{$listing->{runs}{$run} || []};
	for my $file (@files) {
		$file->{md5} = $md5{$file->{filename}}
			or die "GSA's md5sum.txt of $project gives no checksum for $run/$file->{filename}\n";
	}
	return {
		run => $run, project => $project, area => $area, files => \@files,
		platform => $record->{Platform}, layout => uc($record->{LibraryLayout} || ''),
	};
}

sub gsa_runs_from_listing {
	my ($project, $wanted) = @_;
	my $listing = gsa_listing($project);
	my @missing = sort grep { $_ ne '*' && !$listing->{runs}{$_} } keys %{$wanted};
	die "GSA project $project has no run(s) ".join(', ', @missing)."\n" if @missing;
	return map {
		{run => $_, project => $project, area => $listing->{area},
		 files => [map { {%{$_}} } @{$listing->{runs}{$_}}], platform => '', layout => ''}
	} grep { $wanted->{'*'} || $wanted->{$_} } @{$listing->{order}};
}

sub gsa_role {
	my ($run, $filename) = @_;
	return 'r1' if $filename =~ /^\Q$run\E_[fr]?1\.f(?:ast)?q(?:\.gz)?$/i;
	return 'r2' if $filename =~ /^\Q$run\E_[fr]?2\.f(?:ast)?q(?:\.gz)?$/i;
	return 'single' if $filename =~ /^\Q$run\E\.f(?:ast)?q(?:\.gz)?$/i;
	return '';
}

sub download_gsa {
	# what was asked for: runs of projects (CRA, CRA/CRR, CRR) and other accessions
	my (%selected, @projects, @lookups);
	for my $requested (@{$accessions}) {
		my $id = uc $requested;
		die "GSA-Human accession $requested is controlled access: request it at "
			."https://ngdc.cncb.ac.cn/gsa-human/ , download it yourself and give "
			."the files with Path or SmplPrefix\n" if $id =~ m{^HR[ARX]\d+};
		my ($project, $run);
		if ($id =~ m{^(CRA\d+)(?:/(CRR\d+))?$}) {
			($project, $run) = ($1, $2);
		} elsif ($id =~ m{^CRR\d+$}) {
			($project, $run) = (gsa_project_of_run($id), $id);
		} elsif ($id =~ m{^(?:CRX\d+|SAMC\d+|PRJC[A-Z]\d+)$}) {
			push @lookups, $id;
			next;
		} else {
			die "GSAdownload takes GSA accessions CRA, CRR, CRX, SAMC or PRJC*, "
				."or runs with their project (CRA000000/CRR000000), not '$requested'\n";
		}
		push @projects, $project unless $selected{$project};
		$selected{$project} ||= {};
		if (!defined $run) {
			$selected{$project} = {'*' => 1};
		} elsif (!$selected{$project}{'*'}) {
			$selected{$project}{$run} = 1;
		}
	}

	# the runs, from the run table where it answers
	my (@runs, %run_seen, @without_table);
	for my $project (@projects) {
		my $table = eval { gsa_project_table($project) };
		my $error = $@;
		if (!$table || !@{$table}) {
			# the first line of the error, without the wget command line
			my ($reason) = ($error || 'no runs') =~ /^(.*?\(exit code \d+\)|[^\n]*)/;
			warn "GSA's run table is not available for $project ($reason"
				."); downloading from its md5sum.txt, without platform, sizes or library strategy\n";
			push @without_table, $project;
			push @runs, gsa_runs_from_listing($project, $selected{$project});
			next;
		}
		my %in_table = map { $_->{Run} => 1 } @{$table};
		my @missing = sort grep { $_ ne '*' && !$in_table{$_} } keys %{$selected{$project}};
		die "GSA project $project has no run(s) ".join(', ', @missing)."\n" if @missing;
		push @runs, map { gsa_run_from_table($_) } grep {
			($selected{$project}{'*'} || $selected{$project}{$_->{Run}})
				&& !$run_seen{$_->{Run}}++ && strategy_selected($_->{LibraryStrategy})
		} @{$table};
	}
	for my $id (@lookups) {
		my $table = gsa_lookup_table($id);
		die "GSA's run table has no runs for $id\n" unless @{$table};
		push @runs, map { gsa_run_from_table($_) } grep {
			!$run_seen{$_->{Run}}++ && strategy_selected($_->{LibraryStrategy})
		} @{$table};
	}
	report_strategies('GSA');
	warn "--exclude-strategy and --library-strategy do not apply to "
		.join(', ', @without_table)." (no run table)\n"
		if @without_table
			&& (length($opt{exclude_strategy} || '') || length($opt{library_strategy} || ''));

	my (@files, @platforms, %filenames, @no_files, %entry_seen);
	for my $entry (@runs) {
		my $run = $entry->{run};
		next if $entry_seen{$run}++;
		my @fastqs = grep { $_->{filename} =~ /\.f(?:ast)?q(?:\.gz)?$/i } @{$entry->{files}};
		if (!@fastqs) {
			warn "Skipping run $run of $entry->{project}: GSA has no FASTQ files for it ("
				.join(', ', map { $_->{filename} } @{$entry->{files}}).")\n";
			push @no_files, $run;
			next;
		}
		$_->{role} = gsa_role($run, $_->{filename}) for @fastqs;
		$fastqs[0]{role} = 'single' if @fastqs == 1 && $entry->{layout} eq 'SINGLE';
		if (grep { $_->{role} eq '' } @fastqs) {
			# Names that do not follow GSA's CRR_f1/CRR_r2 scheme
			die "Cannot tell the read mates of GSA run $run apart: "
				.join(', ', map { $_->{filename} } @fastqs)."\n" if @fastqs > 2;
			@fastqs = sort { $a->{filename} cmp $b->{filename} } @fastqs;
			my @roles = @fastqs == 1 ? ('single') : qw(r1 r2);
			$fastqs[$_]{role} = $roles[$_] for 0 .. $#fastqs;
			warn "GSA run $run: file names do not show the read mates; using "
				.join(', ', map { "$_->{filename}=$_->{role}" } @fastqs)."\n";
		}
		my %count;
		$count{$_->{role}}++ for @fastqs;
		die "GSA run $run has unequal read-mate files: "
			.join(', ', map { $_->{filename} } @fastqs)."\n"
			if ($count{r1} || 0) != ($count{r2} || 0);
		push @platforms, $entry->{platform} if $entry->{platform} ne '';
		my $layout = $count{r1} ? 'PAIRED' : 'SINGLE';
		for my $file (sort { $a->{filename} cmp $b->{filename} } @fastqs) {
			die "GSA FASTQ filename collision: $file->{filename}\n"
				if $filenames{$file->{filename}}++;
			my $record = {
				run => $run, filename => $file->{filename}, role => $file->{role},
				layout => $layout, md5 => $file->{md5},
				url => "$gsa_host/$entry->{area}/$entry->{project}/$run/$file->{filename}",
			};
			$record->{bytes} = $file->{bytes} if defined $file->{bytes};
			obtain_record($record, 'GSA');
			push @files, $record;
		}
	}
	warn 'Skipped '.scalar(@no_files)." GSA run(s) without FASTQ files: "
		.join(', ', @no_files)."\n" if @no_files;
	die "No GSA runs with FASTQ files remain; check the library_strategy breakdown above\n"
		unless @files;
	print "GSA's run table was not used for ".join(', ', @without_table)
		.": no sequencing platform, so SeqTech=ill unless the map declares it.\n"
		if @without_table;
	return (\@files, \@platforms);
}

my ($files, $platforms) = $opt{provider} eq 'ena' ? download_ena()
	: $opt{provider} eq 'gsa' ? download_gsa() : download_sra();
die "Archive download produced no validated FASTQ files\n"
	unless ref($files) eq 'ARRAY' && @{$files};

my %platform_seen;
my @unique_platforms = grep { !$platform_seen{$_}++ } @{$platforms};
my $total_bytes = 0;
$total_bytes += $_->{bytes} for @{$files};
my $metadata = {
	schema => 1, provider => $opt{provider}, accession => $accession_key,
	requested_accessions => $accessions,
	downloaded_at => strftime('%Y-%m-%dT%H:%M:%SZ', gmtime()),
	seqtech => infer_seqtech(@unique_platforms),
	platforms => \@unique_platforms, total_bytes => 0 + $total_bytes,
	files => $files,
};
my $json = JSON::PP->new->canonical->pretty->encode($metadata);
atomic_write($internal_manifest, $json);
atomic_write($opt{metadata_out}, $json);
printf "Downloaded and validated %d FASTQ file(s) for %s:%s (%.2f GiB, SeqTech=%s)\n",
	scalar(@{$files}), $opt{provider}, $accession_key,
	$total_bytes / (1024 ** 3), $metadata->{seqtech};
