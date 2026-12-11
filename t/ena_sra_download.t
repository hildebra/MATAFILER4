use strict;
use warnings;

use Digest::MD5;
use File::Copy qw(copy);
use File::Path qw(make_path);
use File::Spec;
use File::Temp qw(tempdir);
use IO::Compress::Gzip qw(gzip $GzipError);
use JSON::PP;
use FindBin qw($Bin);
use Test::More;

my $root = tempdir(CLEANUP => 1);
my $fixtures = File::Spec->catdir($root, 'fixtures');
my $tools = File::Spec->catdir($root, 'tools');
make_path($fixtures, $tools);
my $downloader = File::Spec->catfile(
	$Bin, '..', 'secScripts', 'fileManage', 'ENASRAdl.pl',
);

sub write_file {
	my ($path, $content) = @_;
	open my $fh, '>', $path or die "Cannot write $path: $!";
	print {$fh} $content;
	close $fh;
}

sub write_tool {
	my ($name, $content) = @_;
	my $path = File::Spec->catfile($tools, $name);
	write_file($path, $content);
	chmod 0755, $path or die "Cannot chmod $path: $!";
	return $path;
}

sub read_json {
	my ($path) = @_;
	open my $fh, '<', $path or die "Cannot read $path: $!";
	local $/;
	my $decoded = JSON::PP->new->decode(<$fh>);
	close $fh;
	return $decoded;
}

sub md5_file {
	my ($path) = @_;
	open my $fh, '<', $path or die $!;
	binmode $fh;
	my $md5 = Digest::MD5->new->addfile($fh)->hexdigest;
	close $fh;
	return $md5;
}

my $fake_wget = write_tool('fake-wget', <<'PERL');
#!/usr/bin/env perl
use strict;
use warnings;
use File::Basename qw(basename);
use File::Copy qw(copy);
exit 73 if $ENV{FAKE_WGET_FAIL};
my ($output, $url, $post, $agent);
for (my $i = 0; $i < @ARGV; $i++) {
	$output = $ARGV[++$i] if $ARGV[$i] eq '--output-document';
	$post = $ARGV[++$i] if $ARGV[$i] eq '--post-data';
	$agent = $ARGV[++$i] if $ARGV[$i] eq '--user-agent';
}
$url = $ARGV[-1];
my $source;
if ($url =~ /ena\/portal\/api\/filereport/) {
	$source = $ENV{FAKE_ENA_REPORT};
} elsif ($url =~ m{^https://ngdc\.cncb\.ac\.cn/gsa/(.+)$}) {
	#GSA's metadata host refuses wget's own user agent (HTTP 445)
	my $what = $1;
	exit 8 unless defined($agent) && $agent !~ /wget/i;
	my $name;
	if ($what eq 'search/getRunInfoByCra' && ($post // '') =~ /^searchTerm=(\w+)&/) {
		$name = "byCra_$1.csv";
	} elsif ($what eq 'search/getRunInfo' && ($post // '') =~ /^searchTerm=%26quot%3B(\w+)%26quot%3B&/) {
		$name = "runinfo_$1.csv";
	} elsif ($what =~ /^search\?searchTerm=(\w+)$/) {
		$name = "search_$1.html";
	}
	exit 8 unless defined($name) && defined($ENV{FAKE_GSA_META});
	$source = "$ENV{FAKE_GSA_META}/$name";
	exit 8 unless -f $source;
} elsif ($url =~ m{^https://download\.cncb\.ac\.cn/(.+)$}) {
	#mirrors the GSA download host; a missing file is a 404 (wget exit 8)
	$source = "$ENV{FAKE_GSA_DIR}/$1";
	exit 8 unless -f $source;
} elsif ($url =~ /trace\.ncbi\.nlm\.nih\.gov/) {
	$source = $ENV{FAKE_SRA_RUNINFO};
} else {
	$source = "$ENV{FAKE_ARCHIVE_DIR}/".basename($url);
}
die "No fixture for $url\n" unless defined($source) && -f $source;
copy($source, $output) or die "copy $source -> $output failed: $!\n";
PERL

my %ena_fastq = (
	'ERR900001_1.fastq.gz' => "\@r1/1\nACGT\n+\nIIII\n",
	'ERR900001_2.fastq.gz' => "\@r1/2\nTGCA\n+\nIIII\n",
);
for my $name (keys %ena_fastq) {
	my $path = File::Spec->catfile($fixtures, $name);
	gzip \$ena_fastq{$name} => $path
		or die "Cannot gzip fixture: $GzipError";
}
my @ena_names = sort keys %ena_fastq;
my @ena_md5 = map { md5_file(File::Spec->catfile($fixtures, $_)) } @ena_names;
my @ena_bytes = map { -s File::Spec->catfile($fixtures, $_) } @ena_names;
my $ena_report = File::Spec->catfile($fixtures, 'ena.tsv');
write_file(
	$ena_report,
	join("\t", qw(run_accession instrument_platform library_layout library_strategy fastq_ftp fastq_md5 fastq_bytes))."\n"
	.join("\t",
		'ERR900001', 'ILLUMINA', 'PAIRED', 'WGS',
		join(';', map { "ftp.sra.ebi.ac.uk/vol1/fastq/$_" } @ena_names),
		join(';', @ena_md5), join(';', @ena_bytes),
	)."\n",
);

my $ena_output = File::Spec->catdir($root, 'ena-download');
my $ena_metadata = File::Spec->catfile($root, 'ena-metadata.json');
{
	local $ENV{FAKE_ENA_REPORT} = $ena_report;
	local $ENV{FAKE_ARCHIVE_DIR} = $fixtures;
	is(system(
		$^X, $downloader,
		'--provider', 'ena', '--accession', 'ERR900001',
		'--output-dir', $ena_output, '--metadata-out', $ena_metadata,
		'--wget', $fake_wget, '--threads', 2,
	), 0, 'ENA download and validation succeeds');
}
my $ena = read_json($ena_metadata);
is($ena->{seqtech}, 'ill', 'ENA ILLUMINA platform maps to MATAFILER ill');
is($ena->{provider}, 'ena', 'ENA provenance records the selected provider');
is_deeply([map { $_->{role} } @{$ena->{files}}], [qw(r1 r2)],
	'ENA paired files receive explicit manifest roles');
is(scalar(grep { !-s File::Spec->catfile($ena_output, $_->{filename}) } @{$ena->{files}}),
	0, 'all ENA manifest files are present and non-empty');

{
	local $ENV{FAKE_WGET_FAIL} = 1;
	is(system(
		$^X, $downloader,
		'--provider', 'ena', '--accession', 'ERR900001',
		'--output-dir', $ena_output, '--metadata-out', $ena_metadata,
		'--wget', $fake_wget,
	), 0, 'a fully validated ENA download is reused without network access');
}

my $corrupt = File::Spec->catfile($ena_output, $ena_names[0]);
write_file($corrupt, "corrupt\n");
{
	local $ENV{FAKE_ENA_REPORT} = $ena_report;
	local $ENV{FAKE_ARCHIVE_DIR} = $fixtures;
	is(system(
		$^X, $downloader,
		'--provider', 'ena', '--accession', 'ERR900001',
		'--output-dir', $ena_output, '--metadata-out', $ena_metadata,
		'--wget', $fake_wget,
	), 0, 'a corrupt ENA file is detected and downloaded again');
}
is(md5_file($corrupt), md5_file(File::Spec->catfile($fixtures, $ena_names[0])),
	'recovered ENA file matches the archive checksum');

# GSA without its run table (CRA900001 has none on the fake metadata host):
# the project is downloaded from its md5sum.txt alone. It sits in the second
# storage area (gsa2), so the first md5sum.txt probe gets a 404. CRR900001 is
# paired (plus an .sra object that is not downloaded), CRR900002 has only a
# BAM, CRR900003 is single-end.
my $gsa_root = File::Spec->catdir($fixtures, 'gsa-host');
my $gsa_meta = File::Spec->catdir($fixtures, 'gsa-meta');
make_path($gsa_meta);
my %gsa_fastq = (
	'CRR900001/CRR900001_f1.fq.gz' => "\@g1/1\nACGTAC\n+\nIIIIII\n",
	'CRR900001/CRR900001_r2.fq.gz' => "\@g1/2\nGTACGT\n+\nIIIIII\n",
	'CRR900003/CRR900003.fastq.gz' => "\@g3\nAACCGGTT\n+\nIIIIIIII\n",
);
my @gsa_listing;
for my $name (sort keys %gsa_fastq) {
	my $path = File::Spec->catfile($gsa_root, 'gsa2', 'CRA900001', split m{/}, $name);
	make_path(File::Spec->catdir($gsa_root, 'gsa2', 'CRA900001', (split m{/}, $name)[0]));
	gzip \$gsa_fastq{$name} => $path or die "Cannot gzip fixture: $GzipError";
	push @gsa_listing, md5_file($path)."\t/CRA900001/$name";
}
push @gsa_listing, ('0' x 32)."\t/CRA900001/CRR900001/CRR900001.sra",
	('1' x 32)."\t/CRA900001/CRR900002/CRR900002.bam";
write_file(File::Spec->catfile($gsa_root, 'gsa2', 'CRA900001', 'md5sum.txt'),
	join("\n", @gsa_listing)."\n");

sub run_gsa {
	my ($accession, $output, $metadata, @extra) = @_;
	local $ENV{FAKE_GSA_DIR} = $gsa_root;
	local $ENV{FAKE_GSA_META} = $gsa_meta;
	return system($^X, $downloader, '--provider', 'gsa', '--accession', $accession,
		'--output-dir', $output, '--metadata-out', $metadata,
		'--wget', $fake_wget, '--retries', 1, @extra);
}

my $gsa_output = File::Spec->catdir($root, 'gsa-download');
my $gsa_metadata = File::Spec->catfile($root, 'gsa-metadata.json');
is(run_gsa('CRA900001', $gsa_output, $gsa_metadata), 0,
	'GSA project download and validation succeeds');
my $gsa = read_json($gsa_metadata);
is($gsa->{provider}, 'gsa', 'GSA provenance records the selected provider');
is($gsa->{seqtech}, 'ill', 'GSA downloads default to illumina');
is_deeply([map { "$_->{run}:$_->{filename}:$_->{role}" } @{$gsa->{files}}],
	['CRR900001:CRR900001_f1.fq.gz:r1', 'CRR900001:CRR900001_r2.fq.gz:r2',
	 'CRR900003:CRR900003.fastq.gz:single'],
	'GSA FASTQs get read-mate roles from their names; .sra and BAM-only runs are left out');
like($gsa->{files}[0]{url}, qr{^https://download\.cncb\.ac\.cn/gsa2/CRA900001/CRR900001/},
	'GSA files are fetched over HTTPS from the storage area that holds the project');
is($gsa->{files}[2]{bytes}, -s File::Spec->catfile($gsa_output, 'CRR900003.fastq.gz'),
	'GSA records the size of the validated download');
my $gsa_sum = 0;
$gsa_sum += $_->{bytes} for @{$gsa->{files}};
is($gsa->{total_bytes}, $gsa_sum, 'GSA total size is the sum of its files');
{
	local $ENV{FAKE_WGET_FAIL} = 1;
	is(run_gsa('CRA900001', $gsa_output, $gsa_metadata), 0,
		'a fully validated GSA download is reused without network access');
}

my $gsa_run_output = File::Spec->catdir($root, 'gsa-run');
my $gsa_run_metadata = File::Spec->catfile($root, 'gsa-run.json');
is(run_gsa('CRA900001/CRR900003', $gsa_run_output, $gsa_run_metadata), 0,
	'a single GSA run is downloaded when named with its project');
is_deeply([map { $_->{filename} } @{read_json($gsa_run_metadata)->{files}}],
	['CRR900003.fastq.gz'], 'only the named GSA run is downloaded');

isnt(run_gsa('CRA900001/CRR900009', File::Spec->catdir($root, 'gsa-missing'),
	File::Spec->catfile($root, 'gsa-missing.json')), 0,
	'a run that is not in the GSA project is refused');
for my $refused (['CRR900003', 'a bare run whose project GSA does not give'],
		['HRA000001', 'controlled-access GSA-Human data'], ['CRX900003', 'an experiment without a run table']) {
	isnt(run_gsa($refused->[0], File::Spec->catdir($root, "gsa-$refused->[0]"),
		File::Spec->catfile($root, "gsa-$refused->[0].json")), 0,
		"GSA refuses $refused->[1] ($refused->[0])");
}

# A file that does not match GSA's MD5 is not published
my $bad_root = File::Spec->catdir($root, 'gsa-bad-download');
{
	my $listing = File::Spec->catfile($gsa_root, 'gsa2', 'CRA900001', 'md5sum.txt');
	my $original = do { local (@ARGV, $/) = ($listing); <> };
	(my $tampered = $original) =~ s/^[0-9a-f]{32}(\t\/CRA900001\/CRR900003\/)/('f' x 32).$1/me;
	write_file($listing, $tampered);
	isnt(run_gsa('CRA900001/CRR900003', $bad_root,
		File::Spec->catfile($root, 'gsa-bad.json')), 0,
		'a GSA file whose MD5 does not match is refused');
	ok(!-e File::Spec->catfile($bad_root, 'CRR900003.fastq.gz'),
		'the mismatching GSA file is removed');
	write_file($listing, $original);
}

# GSA with its run table. CRA900010 (storage area gsa): CRR900011 paired WGS,
# CRR900012 single-end AMPLICON, CRR900013 a BAM. CRA900020 (area gsa3):
# CRR900021 single-end nanopore, also reachable as sample SAMC900021 and as a
# bare run through the search page. Quoted fields with commas and quotes
# check the CSV parsing.
my @gsa_header = qw(Run Center ReleaseDate FileType FileName FileSize Download_path
	Experiment Title LibraryName LibraryStrategy LibrarySelection LibrarySource
	LibraryLayout InsertSize InsertDev Platform BioProject BioSample SampleType TaxID
	ScientificName SampleName Submission Organization);
my %gsa_size;
sub gsa_host_file {
	my ($area, $project, $run, $name, $content) = @_;
	my $dir = File::Spec->catdir($gsa_root, $area, $project, $run);
	make_path($dir);
	my $path = File::Spec->catfile($dir, $name);
	if ($name =~ /\.gz$/) {
		gzip \$content => $path or die "Cannot gzip fixture: $GzipError";
	} else {
		write_file($path, $content);
	}
	$gsa_size{$name} = -s $path;
	return md5_file($path)."\t/$project/$run/$name";
}
sub gsa_row {
	my (%row) = @_;
	my @names = @{$row{files}};
	my %value = (
		Run => $row{run}, Center => 'NGDC', ReleaseDate => '2026-01-01',
		FileType => ($names[0] =~ /\.bam$/ ? 'bam' : 'fastq'),
		FileName => join('|', @names), FileSize => join('|', map { $gsa_size{$_} } @names),
		Download_path => join('|', map { "ftp://download.big.ac.cn/$row{area}/$row{project}/$row{run}/$_" } @names),
		Title => '"gut, ""fresh"" sample"', LibraryStrategy => $row{strategy},
		LibraryLayout => $row{layout}, Platform => $row{platform},
		Submission => $row{project}, Organization => '"Institute, City"',
	);
	return join(',', map { $value{$_} // '' } @gsa_header);
}
my @listing10 = (
	gsa_host_file('gsa', 'CRA900010', 'CRR900011', 'CRR900011_f1.fq.gz', "\@a/1\nACGT\n+\nIIII\n"),
	gsa_host_file('gsa', 'CRA900010', 'CRR900011', 'CRR900011_r2.fq.gz', "\@a/2\nTGCA\n+\nIIII\n"),
	gsa_host_file('gsa', 'CRA900010', 'CRR900012', 'CRR900012.fastq.gz', "\@b\nAAAA\n+\nIIII\n"),
	gsa_host_file('gsa', 'CRA900010', 'CRR900013', 'CRR900013.bam', "not a fastq\n"),
);
write_file(File::Spec->catfile($gsa_root, 'gsa', 'CRA900010', 'md5sum.txt'), join("\n", @listing10)."\n");
my $table10 = join("\n", join(',', @gsa_header),
	gsa_row(run => 'CRR900011', area => 'gsa', project => 'CRA900010', strategy => 'WGS',
		layout => 'Paired', platform => 'ILLUMINA', files => [qw(CRR900011_f1.fq.gz CRR900011_r2.fq.gz)]),
	gsa_row(run => 'CRR900012', area => 'gsa', project => 'CRA900010', strategy => 'AMPLICON',
		layout => 'Single', platform => 'ILLUMINA', files => ['CRR900012.fastq.gz']),
	gsa_row(run => 'CRR900013', area => 'gsa', project => 'CRA900010', strategy => 'WGS',
		layout => 'Single', platform => 'ILLUMINA', files => ['CRR900013.bam']),
)."\n";
write_file(File::Spec->catfile($gsa_meta, 'byCra_CRA900010.csv'), $table10);
my @listing20 = (
	gsa_host_file('gsa3', 'CRA900020', 'CRR900021', 'CRR900021.fastq.gz', "\@ont\nACGTACGTAC\n+\nIIIIIIIIII\n"),
);
write_file(File::Spec->catfile($gsa_root, 'gsa3', 'CRA900020', 'md5sum.txt'), join("\n", @listing20)."\n");
my $row21 = gsa_row(run => 'CRR900021', area => 'gsa3', project => 'CRA900020', strategy => 'WGS',
	layout => 'Single', platform => 'OXFORD_NANOPORE', files => ['CRR900021.fastq.gz']);
write_file(File::Spec->catfile($gsa_meta, $_), join(',', @gsa_header)."\n$row21\n")
	for qw(byCra_CRA900020.csv runinfo_SAMC900021.csv);
write_file(File::Spec->catfile($gsa_meta, 'search_CRR900021.html'),
	qq{<td><a href="browse/CRA900020/CRR900021">CRR900021</a></td>\n});

my $table_json = File::Spec->catfile($root, 'gsa-table.json');
is(run_gsa('CRA900010', File::Spec->catdir($root, 'gsa-table'), $table_json,
	'--exclude-strategy', 'AMPLICON'), 0,
	'GSA project download through the run table succeeds (sent with a non-wget user agent)');
my $table_meta = read_json($table_json);
is_deeply([map { "$_->{run}:$_->{filename}:$_->{role}" } @{$table_meta->{files}}],
	['CRR900011:CRR900011_f1.fq.gz:r1', 'CRR900011:CRR900011_r2.fq.gz:r2'],
	'the run table drops the AMPLICON run on request and leaves the BAM-only run out');
is_deeply([map { $_->{bytes} } @{$table_meta->{files}}],
	[@gsa_size{qw(CRR900011_f1.fq.gz CRR900011_r2.fq.gz)}],
	'GSA file sizes come from the run table');
is_deeply($table_meta->{platforms}, ['ILLUMINA'], 'the platform comes from the run table');

my $one_json = File::Spec->catfile($root, 'gsa-one.json');
is(run_gsa('CRA900010/CRR900012', File::Spec->catdir($root, 'gsa-one'), $one_json), 0,
	'a single run is taken from its project\'s run table');
is_deeply([map { "$_->{filename}:$_->{role}" } @{read_json($one_json)->{files}}],
	['CRR900012.fastq.gz:single'], 'only the named run, single-end as the table says');

for my $case (['CRR900021', 'a bare run, its project found through the search page'],
		['SAMC900021', 'a sample, through getRunInfo']) {
	my $json = File::Spec->catfile($root, "gsa-$case->[0].json");
	is(run_gsa($case->[0], File::Spec->catdir($root, "gsa-$case->[0]"), $json), 0,
		"GSA downloads $case->[1]");
	my $meta = read_json($json);
	is($meta->{seqtech}, 'ONT', "$case->[0]: OXFORD_NANOPORE in the run table maps to ONT");
	like($meta->{files}[0]{url}, qr{/gsa3/CRA900020/CRR900021/CRR900021\.fastq\.gz$},
		"$case->[0]: fetched from the storage area the run table names");
}

isnt(run_gsa('CRA900010/CRR900011,CRR900021', File::Spec->catdir($root, 'gsa-mixed'),
	File::Spec->catfile($root, 'gsa-mixed.json')), 0,
	'Illumina and nanopore runs in one sample are refused');

{
	(my $wrong_size = $table10) =~ s/(CRR900012\.fastq\.gz,)(\d+)/$1.($2 + 1)/e;
	write_file(File::Spec->catfile($gsa_meta, 'byCra_CRA900010.csv'), $wrong_size);
	isnt(run_gsa('CRA900010/CRR900012', File::Spec->catdir($root, 'gsa-size'),
		File::Spec->catfile($root, 'gsa-size.json')), 0,
		'a GSA file whose size differs from the run table is refused');
	write_file(File::Spec->catfile($gsa_meta, 'byCra_CRA900010.csv'), $table10);
}

my $sra_runinfo = File::Spec->catfile($fixtures, 'sra.csv');
write_file($sra_runinfo,
	"Run,Platform,LibraryLayout\nSRR900001,OXFORD_NANOPORE,SINGLE\n");
my $fake_prefetch = write_tool('prefetch', <<'PERL');
#!/usr/bin/env perl
use strict;
use warnings;
use File::Path qw(make_path);
my ($output, $run);
for (my $i = 0; $i < @ARGV; $i++) {
	$output = $ARGV[++$i] if $ARGV[$i] eq '--output-directory';
}
$run = $ARGV[-1];
make_path($output);
die "prefetch resume cache was discarded\n"
	unless -e "$output/.partial";
open my $fh, '>', "$output/$run.sra" or die $!;
print {$fh} "validated sra object\n";
close $fh;
PERL
my $fake_validator = write_tool('vdb-validate', <<'PERL');
#!/usr/bin/env perl
use strict;
use warnings;
use File::Basename qw(basename);
#receives the resolved SRA object (find_sra_path), not the prefetch cache directory
my $object = $ARGV[0];
exit((-f $object && -s $object && basename($object) =~ /^[SED]RR\d+(?:\.sra)?$/) ? 0 : 1);
PERL
my $fake_fasterq = write_tool('fasterq-dump', <<'PERL');
#!/usr/bin/env perl
use strict;
use warnings;
use File::Basename qw(basename);
my ($output, $temporary, $threads, $source);
for (my $i = 0; $i < @ARGV; $i++) {
	if ($ARGV[$i] eq '--outdir') {
		$output = $ARGV[++$i];
	} elsif ($ARGV[$i] eq '-t') {
		$temporary = $ARGV[++$i];
	} elsif ($ARGV[$i] eq '-e') {
		$threads = $ARGV[++$i];
	}
}
$source = $ARGV[-1];
#the resolved SRA object: given the prefetch cache directory, real fasterq-dump misses the QUALITY column
die "fasterq-dump did not receive the resolved SRA object\n"
	unless -f $source && basename($source) =~ /^([SED]RR\d+)(?:\.sra)?$/;
my $run = $1;
die "fasterq-dump thread or temporary-directory options are invalid\n"
	unless defined($threads) && $threads > 0
		&& defined($temporary) && $temporary eq $output;
open my $fh, '>', "$output/$run.fastq" or die $!;
print {$fh} "\@ont1\nACGTA\n+\nIIIII\n";
close $fh;
PERL
my $fake_gzip = write_tool('gzip', <<'PERL');
#!/usr/bin/env perl
use strict;
use warnings;
use IO::Compress::Gzip qw(gzip $GzipError);
my $input = $ARGV[-1];
gzip $input => "$input.gz" or die $GzipError;
unlink $input or die $!;
PERL
my $tool_config = File::Spec->catfile($root, 'downloader-config.txt');
write_file(
	$tool_config,
	join("\n",
		"MFLRDir\t$root",
		"BINDir\t$root/bin",
		"DBDir\t$root/db",
		"MGSTKDir\t$root/mgs",
		"CONDcmd\tmicromamba",
		'CONDA' . "\t" . 'eval "$(micromamba shell hook -s bash)"',
		"CONDAbaseEnv\tMF4",
		"Rscript\tRscript",
		"Rpath\t[MFLRDir]/R",
		"wget\t$fake_wget",
		"prefetch\t$fake_prefetch",
		"fasterq-dump\t$fake_fasterq",
		"vdb-validate\t$fake_validator",
		"pigz\t$fake_gzip",
		"bgzip\t" . File::Spec->catfile($Bin, 'bin', 'bgzip'),
	), "\n",
);

my $sra_output = File::Spec->catdir($root, 'sra-download');
my $sra_metadata = File::Spec->catfile($root, 'sra-metadata.json');
my $sra_resume_cache = File::Spec->catdir(
	$sra_output, '.ncbi-cache', 'SRR900001',
);
make_path($sra_resume_cache);
write_file(File::Spec->catfile($sra_resume_cache, '.partial'), 'resume');
{
	local $ENV{FAKE_SRA_RUNINFO} = $sra_runinfo;
	is(system(
		$^X, $downloader,
		'--provider', 'sra', '--accession', 'SRR900001',
		'--output-dir', $sra_output, '--metadata-out', $sra_metadata,
		'--config', $tool_config,
	), 0, 'SRA tools resolve through getProgPaths and the selected config');
}
my $sra = read_json($sra_metadata);
is($sra->{seqtech}, 'ONT', 'NCBI OXFORD_NANOPORE platform maps to ONT');
is($sra->{files}[0]{role}, 'single', 'split-3 singleton output is explicit');
ok(-s File::Spec->catfile($sra_output, 'SRR900001.fastq.gz'),
	'validated SRA FASTQ is published as gzip');
{
	open my $published, '<:raw', File::Spec->catfile($sra_output, 'SRR900001.fastq.gz') or die $!;
	read($published, my $header, 14);
	close $published;
	is(substr($header, 12, 2), 'BC', 'the published FASTQ is BGZF, compressed with the configured bgzip');
}
ok(!-d File::Spec->catdir($sra_output, '.ncbi-cache')
	&& !-d File::Spec->catdir($sra_output, '.fasterq'),
	'SRA object and conversion intermediates are removed after validation');

done_testing();
