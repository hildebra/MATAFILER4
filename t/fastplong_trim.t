use strict;
use warnings;
no warnings qw(once redefine prototype); #subroutine stubs for the extracted pipeline code
use Test::More;
use File::Temp qw(tempdir);
use File::Path qw(make_path);
use File::Basename qw(basename dirname);
use File::Spec;
use Cwd qw(abs_path);
use FindBin qw($Bin);
use List::Util qw(max sum);
use IO::Compress::Gzip qw(gzip $GzipError);
use IO::Uncompress::Gunzip qw(gunzip $GunzipError);
use lib "$Bin/..", "$Bin/lib";
use MFTestConfig;
use Mods::GenoMetaAss qw(iniCleanSeqSetHR checkSeqTech is3rdGenSeqTech parseSupportReads discoverReadFiles);
use Mods::ReadLibrary qw(newReadLibrary readLibrariesFromArrays syncSeqSetLegacy);
use Mods::IO_Tamoc_progs qw(bgzfCmd); #as imported by MATAF4.pl
use Mods::WorkflowControl qw(source_input_files missing_input_files commands_are_lightweight_filesystem normalise_job_dependencies);

# -useFastplong: fastplong trims the adapters of long reads while they are staged (it replaced Porechop).
# The staging code of MATAF4.pl runs here on small FASTQ files, with a stand-in for fastplong and
# job submission replaced by a recorder; the generated job is then executed.

my $root = File::Spec->rel2abs("$Bin/..");
my $tmp = tempdir(CLEANUP => 1);
sub read_file { open my $fh, '<', $_[0] or die "$_[0]: $!"; local $/; return scalar <$fh>; }
sub write_file { open my $fh, '>', $_[0] or die "$_[0]: $!"; print {$fh} $_[1]; close $fh or die $!; }
sub read_gzip { my $out = ''; gunzip($_[0] => \$out, MultiStream => 1) or die $GunzipError; return $out; }
sub is_bgzf { my $head = substr(read_file($_[0]), 0, 16); return substr($head, 0, 4) eq "\x1f\x8b\x08\x04" && substr($head, 12, 2) eq 'BC'; }

is(Mods::IO_Tamoc_progs::getProgPaths('fastplong'), 'fastplong', 'the configuration has the key fastplong');

my $sourceText = read_file("$root/MATAF4.pl");
our (%MFconfig, %MFopt, %map, %HDDspace, %runOptions);
our ($curSmpl, $QSBoptHR, $logDir, $JNUM, $pigzBin);
our $GTDB_MARKER_EXTRACTOR_VERSION = 'test'; #read by sampleCompletionRequestSignature (Mods::MarkerGenes)
for my $name (qw(_shell_quote _shell_command complexGunzCpMv discoverSampleInputs
		longReadTrimPending fastplongTrimCmd seedUnzip2tmp sampleCompletionRequestSignature)) {
	my ($body) = $sourceText =~ /(^sub \Q$name\E[^\n]*\{.*?^\})/ms;
	die "Missing sub $name" unless defined $body;
	eval $body; die "$name: $@" if $@;
}

# Stand-in for fastplong: cuts the adapter off both read ends. Like fastplong it reads -i (plain or gzip),
# writes plain FASTQ to stdout with --stdout, its log to stderr, and the reports to -j and -h.
my $adapter = 'TTTTGGGGAA';
my $fastplong = "$tmp/fastplong";
write_file($fastplong, <<'FAKE');
#!/usr/bin/env perl
use strict;
use warnings;
use IO::Uncompress::Gunzip qw($GunzipError);
my @given = @ARGV;
my (%value, %switch);
while (@ARGV) {
	my $arg = shift @ARGV;
	if ($arg =~ /^-[iwjh]$/) { $value{$arg} = shift @ARGV; } else { $switch{$arg} = 1; }
}
open my $log, '>>', $ENV{FASTPLONG_LOG} or die "$ENV{FASTPLONG_LOG}: $!";
print {$log} join(' ', @given), "\n";
close $log or die $!;
die "stand-in fastplong: --stdout is required\n" unless $switch{'--stdout'};
print STDERR "Detecting adapter sequence\n";
my $in = IO::Uncompress::Gunzip->new($value{'-i'}, MultiStream => 1) or die "$value{'-i'}: $GunzipError\n";
while (defined(my $name = <$in>)) {
	my ($seq, $plus, $qual) = (scalar <$in>, scalar <$in>, scalar <$in>);
	chomp($seq, $qual);
	if ($seq =~ s/^\Q$ENV{FASTPLONG_ADAPTER}\E//) { $qual = substr($qual, length $ENV{FASTPLONG_ADAPTER}); }
	if ($seq =~ s/\Q$ENV{FASTPLONG_ADAPTER}\E$//) { $qual = substr($qual, 0, length $seq); }
	print "$name$seq\n+\n$qual\n";
}
for my $report (qw(-j -h)) {
	open my $out, '>', $value{$report} or die "$value{$report}: $!";
	print {$out} "report\n";
	close $out or die $!;
}
exit(($ENV{FASTPLONG_FAIL} && $value{'-i'} =~ /\Q$ENV{FASTPLONG_FAIL}\E/) ? 3 : 0);
FAKE
chmod 0755, $fastplong;
$ENV{FASTPLONG_ADAPTER} = $adapter;
$ENV{FASTPLONG_LOG} = "$tmp/fastplong.calls";
write_file($ENV{FASTPLONG_LOG}, '');
sub fastplong_calls { return grep { length } split /\n/, read_file($ENV{FASTPLONG_LOG}); }

sub getProgPaths { return $_[0] eq 'fastplong' ? $fastplong : "missing_$_[0]"; }
my @submissions;
sub qsubSystem { push @submissions, [@_]; return ('job'.scalar(@submissions), ''); }
sub systemW { die "local staging failed\n" if system('bash', '-eo', 'pipefail', '-c', $_[0]); }
my %readsets;
sub sampleReadSet { my ($s, $phase, $value) = @_; $readsets{$s}{$phase} = $value if @_ > 2; return $readsets{$s}{$phase}; }
my $signatureRequest;
sub completion_request_signature { $signatureRequest = $_[0]; return 'f' x 64; }
sub _smpl_stats_columns { return ('DIR'); }
sub current_gtdb_marker_hmms { return {fingerprint => 'test'}; }
my $runIndex = 0;
sub run_job { #as a scheduler job: Mods::Subm starts every job script with "set -eo pipefail"
	my ($cmd) = @_;
	my $script = "$tmp/job".(++$runIndex).'.sh';
	write_file($script, "#!/bin/bash\nset -eo pipefail\n".$cmd);
	return system('bash', '-c', 'bash "$1" >"$2" 2>&1', 'test', $script, "$script.log") >> 8;
}

sub fastq { return join('', map { "\@$_->[0]\n$_->[1]\n+\n".('I' x length($_->[1]))."\n" } @_); }
my @readsA = (['a1', "${adapter}ACGTACGTAGCTAGCTAGGATC"], ['a2', "GGATCCGATCGATTTAGC$adapter"]);
my @readsB = (['b1', "${adapter}CCGGAATTCCGGAATT$adapter"], ['b2', 'ACCGGTTAACCGGTTAA']);
my %trimmed = (
	a => fastq(['a1', 'ACGTACGTAGCTAGCTAGGATC'], ['a2', 'GGATCCGATCGATTTAGC']),
	b => fastq(['b1', 'CCGGAATTCCGGAATT'], ['b2', 'ACCGGTTAACCGGTTAA']),
);
sub gz_file { my ($path, $text) = @_; gzip(\$text => $path) or die $GzipError; }

$JNUM = 1; $logDir = "$tmp/log/"; $pigzBin = 'pigz'; make_path($logDir, "$tmp/node");
$QSBoptHR = {tmpSpace => 0, General_Hosts => []};
%HDDspace = (kraken => '1G');
%MFopt = (unzipCores => 2, useUnmapped => 0, useFastplong => 1);
sub configure { #filterFromSource => 1 is the controller's default
	my (%pairs) = @_;
	%MFconfig = (readsRpairs => 0, rawFileSrchStr1 => '', rawFileSrchStr2 => '', rawFileSrchStrSingl => '\\.fq(?:\\.gz)?$',
		rawFileBamSrchSing => '', prefSinglFQgreps => 0, doDateFileCheck => 0, filterFromSource => 1, splitFastaInput => 0,
		abortOnEmptyInput => 1, defaultReadLength => 400, defaultReadLengthX => 400, uploadRawRds => '',
		inputCramReference => '', inputCramReferenceSuppl => '', %pairs);
}
sub add_sample {
	my ($sample, $tech) = @_;
	make_path("$tmp/reads_$sample");
	$map{$sample} = {hasPrimaryRds => 1, rddir => "$tmp/reads_$sample", prefix => '', SeqTech => $tech, SupportReads => '', clip => ''};
}
sub stage { #one controller pass over the staging of a sample
	my ($sample, $trim) = @_;
	@submissions = ();
	seedUnzip2tmp("$tmp/reads_$sample", $sample, '', "$tmp/node", "$tmp/staged_$sample", 1, '', $trim,
		"$tmp/inputs_$sample.txt", {primary_passes => 1});
	return map { $_->{files}{single} } grep { $_->{files}{single} } @{sampleReadSet($sample, 'raw')->{libraries}};
}

# ---------------- an ONT sample with two FASTQ files, one gzip and one plain ----------------
configure();
add_sample('ont', 'ONT');
gz_file("$tmp/reads_ont/a.fq.gz", fastq(@readsA));
write_file("$tmp/reads_ont/b.fq", fastq(@readsB));
my $raw = "$tmp/staged_ont/rawRds";
ok(longReadTrimPending($raw), 'reads not staged yet: the trimming is to do');
my @staged = stage('ont', 1);
is(scalar(@submissions), 1, 'the trimming is submitted as the staging job');
is_deeply(\@staged, ["$raw/a.fq.gz", "$raw/b.fq.gz"], 'each file is staged under its own name, with .gz');
is(run_job($submissions[0][1]), 0, 'the generated staging job runs') or diag read_file("$tmp/job$runIndex.sh.log");
is_deeply([fastplong_calls()], [
	"-i $tmp/reads_ont/a.fq.gz --stdout -Q -L -w 2 -j $tmp/log/fastplong.lib0.json -h /dev/null",
	"-i $tmp/reads_ont/b.fq --stdout -Q -L -w 2 -j $tmp/log/fastplong.lib1.json -h /dev/null",
], 'fastplong: source file, stdout, quality (-Q) and length (-L) filters off, threads, JSON report in the logs, no HTML report');
is(read_gzip("$raw/a.fq.gz"), $trimmed{a}, 'gzip input: the trimmed reads are staged');
is(read_gzip("$raw/b.fq.gz"), $trimmed{b}, 'plain input: the trimmed reads are staged');
ok(is_bgzf("$raw/a.fq.gz") && is_bgzf("$raw/b.fq.gz"), 'the staged reads are BGZF');
ok(-s "$tmp/log/fastplong.lib0.json" && -s "$tmp/log/fastplong.lib1.json", 'one JSON report per file in the sample logs');
ok(-e "$raw/adapterTrimmed.stone" && -e "$raw/done.sto", 'the job writes the trimming and the staging marker');
ok(!longReadTrimPending($raw), 'the trimming is done');
is(read_gzip("$tmp/reads_ont/a.fq.gz"), fastq(@readsA), 'the source file is untouched');

@staged = stage('ont', 1);
is(scalar(@submissions), 0, 'a later pass submits nothing');
is_deeply(\@staged, ["$raw/a.fq.gz", "$raw/b.fq.gz"], 'a later pass still uses the trimmed files');
ok(sampleReadSet('ont', 'raw')->{stagedReadsMaterialized}, 'the trimmed files count as staged copies (cleaned up after use)');

# staged reads removed after cleaning (ClnUnzip), then needed again: they are trimmed again, not copied
unlink "$raw/a.fq.gz", "$raw/b.fq.gz" or die $!;
write_file($ENV{FASTPLONG_LOG}, '');
@staged = stage('ont', 1);
is(scalar(@submissions), 1, 'missing staged reads are staged again');
is(run_job($submissions[0][1]), 0, 'the staging job runs again');
is(scalar(fastplong_calls()), 2, 'both files are trimmed again');
is(read_gzip("$raw/b.fq.gz"), $trimmed{b}, 'the reads are trimmed and not duplicated');

# a failure at the second file leaves no marker
unlink "$raw/b.fq.gz" or die $!;
@staged = stage('ont', 1);
{
	local $ENV{FASTPLONG_FAIL} = 'b.fq';
	isnt(run_job($submissions[0][1]), 0, 'a failing fastplong fails the job');
}
ok(!-e "$raw/adapterTrimmed.stone" && !-e "$raw/done.sto", 'a failed job leaves neither marker');
ok(longReadTrimPending($raw), 'the trimming is to do again');

# ---------------- reads staged as a link by a run without -useFastplong ----------------
add_sample('linked', 'ONT');
gz_file("$tmp/reads_linked/c.fq.gz", fastq(@readsA));
@staged = stage('linked', 0);
ok(-l "$tmp/staged_linked/rawRds/c.fq.gz", 'without -useFastplong a single file is linked');
unlink "$tmp/staged_linked/rawRds/done.sto" or die $!;
@staged = stage('linked', 1);
is(run_job($submissions[0][1]), 0, 'the trimming job runs on the linked sample');
ok(!-l "$tmp/staged_linked/rawRds/c.fq.gz", 'the link is replaced by the trimmed file');
is(read_gzip("$tmp/staged_linked/rawRds/c.fq.gz"), $trimmed{a}, 'the staged reads are trimmed');
is(read_gzip("$tmp/reads_linked/c.fq.gz"), fastq(@readsA), 'the source file behind the link is untouched');

# ---------------- reads trimmed by Porechop in an earlier run ----------------
add_sample('porechop', 'ONT');
gz_file("$tmp/reads_porechop/c.fq.gz", fastq(@readsA));
make_path("$tmp/staged_porechop/rawRds");
gz_file("$tmp/staged_porechop/rawRds/c.fq.gz", $trimmed{a});
write_file("$tmp/staged_porechop/rawRds/$_", '') for qw(poreChopped.stone done.sto);
ok(!longReadTrimPending("$tmp/staged_porechop/rawRds"), 'the Porechop marker counts: trimming is not to do');
write_file($ENV{FASTPLONG_LOG}, '');
@staged = stage('porechop', 1);
is(scalar(@submissions), 0, 'reads trimmed by Porechop are not staged or trimmed again');
is_deeply(\@staged, ["$tmp/staged_porechop/rawRds/c.fq.gz"], 'the Porechop-trimmed file is used');
is(scalar(fastplong_calls()), 0, 'fastplong is not run');

# ---------------- samples that are not declared as long reads are staged as without the option ----------------
for my $case (['short', 'hiSeq'], ['notech', '']) {
	my ($sample, $tech) = @{$case};
	add_sample($sample, $tech);
	gz_file("$tmp/reads_$sample/s.fq.gz", fastq(@readsA));
	@staged = stage($sample, 1);
	is(scalar(@submissions), 0, "SeqTech '$tech': no staging job");
	is_deeply(\@staged, ["$tmp/staged_$sample/rawRds/s.fq.gz"], "SeqTech '$tech': the reads keep their staged path");
	ok(-l "$tmp/staged_$sample/rawRds/s.fq.gz", "SeqTech '$tech': a single file is linked, as without the option");
	ok(-e "$tmp/staged_$sample/rawRds/done.sto" && !-e "$tmp/staged_$sample/rawRds/adapterTrimmed.stone",
		"SeqTech '$tech': staging marker, no trimming marker");
}
is(scalar(fastplong_calls()), 0, 'fastplong is not run on these samples');

# ---------------- read pairs ----------------
configure(readsRpairs => 1, rawFileSrchStr1 => '_1\\.fq\\.gz$', rawFileSrchStr2 => '_2\\.fq\\.gz$', rawFileSrchStrSingl => '');
add_sample('pairs', 'hiSeq');
gz_file("$tmp/reads_pairs/p_$_.fq.gz", fastq(@readsA)) for 1, 2;
ok(eval { stage('pairs', 1); 1 }, 'short read pairs are staged in a run with -useFastplong') or diag $@;
ok(-l "$tmp/staged_pairs/rawRds/p_1.fq.gz" && -l "$tmp/staged_pairs/rawRds/p_2.fq.gz" && -e "$tmp/staged_pairs/rawRds/done.sto",
	'the read pairs are linked, as without the option');
add_sample('ontpairs', 'ONT');
gz_file("$tmp/reads_ontpairs/p_$_.fq.gz", fastq(@readsA)) for 1, 2;
ok(!eval { stage('ontpairs', 1); 1 }, 'a long-read sample with read pairs stops the run');
like($@, qr/-useFastplong trims single-end long reads only, but the ONT sample ontpairs has read pairs/,
	'the message names the option, the technology and the sample');
ok(eval { stage('ontpairs', 0); 1 }, 'the same sample is staged without -useFastplong') or diag $@;
is(scalar(fastplong_calls()), 0, 'fastplong is not run on read pairs');

# ---------------- completion signature ----------------
# Closed samples carry a signature of the requested workflow. It still names the option usePorechop, so
# renaming the option does not reopen them.
%runOptions = (operationMode => 'main');
sampleCompletionRequestSignature('ont');
is($signatureRequest->{requested}{usePorechop}, 1, 'the signature records -useFastplong under the former option name');
ok(!exists $signatureRequest->{requested}{useFastplong}, 'the signature has no new option key');

# ---------------- command line ----------------
# Both names are accepted: parsing goes on to the option checks, which stop on -mapper 4.
write_file("$tmp/start.map", "#SmplID\tPath\nS1\tS1\n");
for my $name (qw(useFastplong usePorechop)) {
	local $ENV{PERL5OPT} = "-I$root";
	my $out = `$^X $root/MATAF4.pl -config $root/t/MATAFILERcfg.txt -map $tmp/start.map -$name 1 -mapper 4 2>&1`;
	ok($out !~ /Invalid MATAF4\.pl option|Unknown option/ && $out =~ /-mapper 4 \(kma\) was removed/, "MATAF4.pl accepts -$name")
		or diag $out;
}

done_testing();
