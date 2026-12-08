use strict;
use warnings;
no warnings qw(once redefine prototype); #subroutine stubs for the extracted pipeline code
use Test::More;
use File::Temp qw(tempdir);
use File::Path qw(make_path);
use File::Spec;
use FindBin qw($Bin);
use IO::Compress::Gzip qw(gzip $GzipError);
use IO::Uncompress::Gunzip qw(gunzip $GunzipError);
use lib "$Bin/..", "$Bin/lib";
use MFTestConfig;
use Mods::IO_Tamoc_progs qw(bgzfFilesCmd); #as imported by MATAF4.pl

# Kraken 1 was removed. Host reads are filtered with Kraken2 (-filterHostRds 1) or hostile (3); the former
# value 2 stops MATAF4.pl at the option checks, and so does -predictEukGenes, whose contig split ran on Kraken 1.

my $root = File::Spec->rel2abs("$Bin/..");
my $tmp = tempdir(CLEANUP => 1);
sub read_file { open my $fh, '<', $_[0] or die "$_[0]: $!"; local $/; return scalar <$fh>; }
sub write_file { open my $fh, '>', $_[0] or die "$_[0]: $!"; print {$fh} $_[1]; close $fh or die $!; }
sub read_gzip { my $out = ''; gunzip($_[0] => \$out, MultiStream => 1) or die $GunzipError; return $out; }
sub is_bgzf { my $head = substr(read_file($_[0]), 0, 16); return substr($head, 0, 4) eq "\x1f\x8b\x08\x04" && substr($head, 12, 2) eq 'BC'; }

# ---------------- command line ----------------
write_file("$tmp/start.map", "#SmplID\tPath\nS1\tS1\n");
sub mataf4 {
	my ($options) = @_;
	local $ENV{PERL5OPT} = "-I$root";
	my $out = `$^X $root/MATAF4.pl -config $root/t/MATAFILERcfg.txt -map $tmp/start.map $options 2>&1`;
	return ($? >> 8, $out);
}
for my $options ('-filterHostRds 2', '-filterHumanRds 2', '-filterHostRds 4') {
	my ($status, $out) = mataf4($options);
	my ($value) = $options =~ /(\d)$/;
	ok($status != 0, "$options stops MATAF4.pl");
	like($out, qr/-filterHostRds $value is not supported: use 0 \(no host filtering\), 1 \(Kraken2\) or 3 \(hostile\)/,
		"$options: the message names the remaining values") or diag $out;
}
like((mataf4('-filterHostRds 2'))[1], qr/2 \(Kraken 1\) was removed/, 'the message says that Kraken 1 was removed');
for my $value (0, 1, 3) { #the option checks go on to the next one, which stops on the search tool
	my ($status, $out) = mataf4("-filterHostRds $value -DiaSearchTool none");
	ok($out !~ /-filterHostRds/ && $out =~ /-DiaSearchTool must be diamond or mmseqs/, "-filterHostRds $value is accepted") or diag $out;
}
{
	my ($status, $out) = mataf4('-predictEukGenes 1');
	ok($status != 0, '-predictEukGenes 1 stops MATAF4.pl');
	like($out, qr/-predictEukGenes is not available: its contig split used Kraken 1, which was removed/, 'the message gives the reason')
		or diag $out;
}

# ---------------- configuration ----------------
for my $key (qw(kraken unsplitKrak_scr contigKgdSplit_scr Kraken_path_DB)) {
	is(Mods::IO_Tamoc_progs::getProgPaths($key, 0), '', "the configuration has no key $key");
}
is(Mods::IO_Tamoc_progs::getProgPaths('kraken2'), 'kraken2', 'kraken2 is still configured');
ok(Mods::IO_Tamoc_progs::getProgPaths('Kraken2_path_DB') ne '', 'Kraken2_path_DB is still configured');

# ---------------- the host filter of MATAF4.pl ----------------
my $sourceText = read_file("$root/MATAF4.pl");
our (%MFopt, %MFglobal);
for my $name (qw(prepKraken hostRmBase)) {
	my ($body) = $sourceText =~ /(^sub \Q$name\E[^\n]*\{.*?^\})/ms;
	die "Missing sub $name" unless defined $body;
	eval $body; die "$name: $@" if $@;
}
my (%progs, @lookups);
sub getProgPaths { push @lookups, $_[0]; return exists $progs{$_[0]} ? $progs{$_[0]} : ''; }

# Stand-in for kraken2: a read (pair) with ten G in a row is "host". Like kraken2 it writes the other reads as
# plain FASTQ to --unclassified-out (# becomes _1/_2 for pairs) and needs --gzip-compressed for gzip input.
my $kraken2 = "$tmp/kraken2";
write_file($kraken2, <<'FAKE');
#!/usr/bin/env perl
use strict;
use warnings;
use IO::Uncompress::Gunzip qw($GunzipError);
my @given = @ARGV;
my (%value, %switch, @files);
while (@ARGV) {
	my $arg = shift @ARGV;
	if ($arg =~ /^--(?:threads|unclassified-out|db|output|confidence)$/) { $value{$arg} = shift @ARGV; }
	elsif ($arg =~ /^--/) { $switch{$arg} = 1; }
	else { push @files, $arg; }
}
open my $log, '>>', $ENV{KRAKEN2_LOG} or die "$ENV{KRAKEN2_LOG}: $!";
print {$log} join(' ', @given), "\n";
close $log or die $!;
die "stand-in kraken2: --paired and two files go together\n" if (@files == 2) != ($switch{'--paired'} ? 1 : 0);
my @reads;
for my $file (@files) {
	die "stand-in kraken2: --gzip-compressed does not fit $file\n" if ($file =~ /\.gz$/ ? 1 : 0) != ($switch{'--gzip-compressed'} ? 1 : 0);
	my $in = IO::Uncompress::Gunzip->new($file, MultiStream => 1) or die "$file: $GunzipError\n";
	my @records;
	while (defined(my $name = <$in>)) { push @records, [$name, map { scalar <$in> } 1 .. 3]; }
	push @reads, \@records;
}
my @out;
for my $mate (1 .. @files) {
	my $path = $value{'--unclassified-out'};
	$path =~ s/#/_$mate/ if @files == 2;
	open my $fh, '>', $path or die "$path: $!";
	push @out, $fh;
}
for my $i (0 .. $#{$reads[0]}) {
	next if grep { $_->[$i][1] =~ /G{10}/ } @reads;
	print {$out[$_]} @{$reads[$_][$i]} for 0 .. $#files;
}
close $_ or die $! for @out;
FAKE
chmod 0755, $kraken2;
$ENV{KRAKEN2_LOG} = "$tmp/kraken2.calls";
write_file($ENV{KRAKEN2_LOG}, '');
sub kraken2_calls { return grep { length } split /\n/, read_file($ENV{KRAKEN2_LOG}); }
my $runIndex = 0;
sub run_job { #as a scheduler job: Mods::Subm starts every job script with "set -eo pipefail"
	my ($cmd) = @_;
	my $script = "$tmp/job".(++$runIndex).'.sh';
	write_file($script, "#!/bin/bash\nset -eo pipefail\n".$cmd);
	return system('bash', '-c', 'bash "$1" >"$2" 2>&1', 'test', $script, "$script.log") >> 8;
}
sub fastq { return join('', map { "\@$_->[0]\n$_->[1]\n+\n".('I' x length($_->[1]))."\n" } @_); }
my $host = 'ACGT'.('G' x 10).'ACGT';
my @mate1 = (['p1/1', 'ACGTACGTACGTAAC'], ['p2/1', 'TTGACCATGCATGCA'], ['p3/1', 'CATGCATTTGACCAA']);
my @mate2 = (['p1/2', 'GGTTAACCGGTTAAC'], ['p2/2', $host], ['p3/2', 'AACCTTGGAACCTTG']);
my @single = (['s1', $host], ['s2', 'ACGTTGCAACGTTGC']);

%progs = (kraken2 => $kraken2, hostile => 'hostile', hostileDB => "$tmp/hostileDB", Kraken2_path_DB => "$tmp/k2");
%MFopt = (filterHostKr2QuickMode => {0 => '', 1 => ''}, krakHostConf => 0.01, hostileIndex => 'human-t2t-hla');
make_path("$tmp/work", "$tmp/reads", "$tmp/k2/hum1stTry");
my ($r1, $r2, $s) = ("$tmp/reads/r.1.fq.gz", "$tmp/reads/r.2.fq.gz", "$tmp/reads/s.fq");
gzip(\fastq(@mate1) => $r1) or die $GzipError;
gzip(\fastq(@mate2) => $r2) or die $GzipError;
write_file($s, fastq(@single));

# -filterHostRds 1: Kraken2, read pairs
my $cmd = hostRmBase($r1, $r2, 1, 0, 4, "$tmp/work", "$tmp/k2/hum1stTry");
is(run_job($cmd), 0, 'Kraken2, read pairs: the generated commands run') or diag read_file("$tmp/job$runIndex.sh.log");
is_deeply([kraken2_calls()],
	["--threads 4 --gzip-compressed --paired --unclassified-out $tmp/work/krak.tmp#.fq --db $tmp/k2/hum1stTry --output - --confidence 0.01 $r1 $r2"],
	'Kraken2, read pairs: one kraken2 call on both mates');
is(read_gzip($r1), fastq(@mate1[0, 2]), 'mate 1: the pair with a host mate is gone');
is(read_gzip($r2), fastq(@mate2[0, 2]), 'mate 2: the pair with a host mate is gone');
ok(is_bgzf($r1) && is_bgzf($r2), 'the filtered read pairs are BGZF');

# -filterHostRds 1: Kraken2, single-end reads in a plain FASTQ
write_file($ENV{KRAKEN2_LOG}, '');
$cmd = hostRmBase($s, '', 1, 0, 4, "$tmp/work", "$tmp/k2/hum1stTry");
is(run_job($cmd), 0, 'Kraken2, single-end reads: the generated commands run') or diag read_file("$tmp/job$runIndex.sh.log");
is(read_file($s), fastq($single[1]), 'single-end reads: the host read is gone');
is_deeply([glob("$tmp/work/*")], [], 'no temporary file is left');

# -filterHostRds 3: hostile
$cmd = hostRmBase($r1, $r2, 3, 0, 10, "$tmp/work", '');
like($cmd, qr{^export HOSTILE_CACHE_DIR=\Q$tmp\E/hostileDB\nhostile clean --fastq1 \Q$r1\E --fastq2 \Q$r2\E\s+--index \Q$tmp\E/hostileDB/human-t2t-hla },
	'hostile: the command is built as before');

# the former value 2 builds nothing, and none of these calls asks for a Kraken 1 tool
@lookups = ();
is(hostRmBase($r1, $r2, 2, 0, 4, "$tmp/work", "$tmp/k2/hum1stTry"), '', 'the former value 2 builds no command');
hostRmBase($r1, $r2, 1, 0, 4, "$tmp/work", "$tmp/k2/hum1stTry");
hostRmBase($r1, $r2, 3, 0, 4, "$tmp/work", '');

# the Kraken2 databases at startup
%MFopt = (%MFopt, humanFilter => 1, filterHostDB1 => '', DoKraken => 0, globalKraTaxkDB => '');
prepKraken();
is($MFglobal{krakenDBDirGlobal}, "$tmp/k2/", 'Kraken2 host filter: the databases are read from Kraken2_path_DB');
$MFopt{humanFilter} = 3;
prepKraken();
is($MFglobal{krakenDBDirGlobal}, '', 'hostile needs no Kraken2 database');
$MFopt{humanFilter} = 1;
$progs{Kraken2_path_DB} = '';
ok(!eval { prepKraken(); 1 }, 'Kraken2 host filter without Kraken2_path_DB stops the run');
like($@, qr/Kraken2_path_DB is not configured/, 'the message names the configuration key');
is_deeply([grep { /^(?:kraken|unsplitKrak_scr|Kraken_path_DB)$/ } @lookups], [], 'no Kraken 1 program or database is looked up');

done_testing();
