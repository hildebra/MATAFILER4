use strict;
use warnings;
no warnings qw(once redefine);
use Test::More;
use File::Temp qw(tempdir);
use File::Path qw(make_path);
use File::Basename qw(basename dirname);
use FindBin qw($Bin);
use lib "$Bin/..", "$Bin/lib";
use Mods::ReadLibrary qw(newReadLibrary libraryFiles libraryPairs libraryTechnology);
use Mods::IO_Tamoc_progs qw(decideMapper buildMapperIdx mapperDBbuilt bgzfArgs bgzfCmd bgzfFilesCmd bgzfTreeCmd);
use Mods::StatsLogReader qw(read_stats_log_excerpt parse_bam_filter_counters);
use Mods::SampleCompletion qw(completion_request_signature);

# The mapping step with the real mappers: index (buildMapperIdx), the mapping job as mapReadsToRef
# writes it (with alignPostTreat, getRgStr and bamFilter.pl), and getMapStats on its log.
# Runs with the tools on PATH (e.g. the MF4 environment active) or in MF4_MAPPER_BIN; mappers that
# are not installed are skipped. Inputs: paired + single-end Illumina libraries, an unaligned SAM
# streamed through samtools fastq, a gzipped reference, and HiFi reads (minimap2, minibwa).
sub find_tool {
	my ($name) = @_;
	for my $dir (grep { defined && length } $ENV{MF4_MAPPER_BIN}, split /:/, $ENV{PATH} // '') {
		return "$dir/$name" if -f "$dir/$name" && -x _;
	}
	return;
}
my $samtools = find_tool('samtools');
plan skip_all => 'samtools is not installed (activate MF4 or set MF4_MAPPER_BIN)' unless $samtools;
my $root = "$Bin/..";
my %prog = (samtools => $samtools, bamFilter_scr => "$^X $root/secScripts/assemblies/bamFilter.pl",
	bamHdFilt_scr => "$^X $root/secScripts/assemblies/correctBamHD.pl");
my %mapperTools = (1 => ['bwt2', 'bowtie2', 'bowtie2-build'], 2 => ['bwa', 'bwa'], 3 => ['minimap2', 'minimap2'],
	5 => ['strobealign', 'strobealign'], 6 => ['minibwa', 'minibwa']);
my %installed;
for my $mapper (sort keys %mapperTools) {
	my ($key, @tools) = @{$mapperTools{$mapper}};
	next if grep { !find_tool($_) } @tools;
	$prog{$key} = find_tool($tools[0]);
	$installed{$mapper} = 1;
}
sub progPath { $prog{$_[0]} // die "unexpected program $_[0]\n" }
*Mods::IO_Tamoc_progs::getProgPaths = \&progPath;
sub getProgPaths { progPath(@_) }

our (%MFconfig, %MFopt, %map, %AsGrps, %MFcontstants, %make2ndMapDecoy, %map2ndTogRefDB, %locStats);
our ($curSmpl, $QSBoptHR, $logDir, $JNUM, $pigzBin, $smtBin);
my $source = do { local $/; open my $fh, '<', "$root/MATAF4.pl" or die $!; <$fh> };
for my $name (qw(_shell_quote _shell_command alignmentFileStamp alignmentCacheIdentity alignmentCacheComplete
		alignmentFastqCommand alignmentCacheCommand alignmentMappingCommand
		getAlgnCmdBase getRgStr getMapProgNm alignPostTreat mapReadsToRef bwtLogRd getMapStats)) {
	my ($body) = $source =~ /(^sub \Q$name\E\b[^\{;]*\{.*?^\})/ms or die "cannot find sub $name\n";
	$body =~ s/^(sub \Q$name\E)\(\)/$1/;
	eval $body; die "$name: $@" if $@;
}
sub check_map_done { 0 }
sub qsubSystem { die "the mapping step submits nothing itself\n" }
$curSmpl = 'S1'; $JNUM = 1; $pigzBin = 'gzip'; $smtBin = $samtools; $QSBoptHR = {};
%MFcontstants = (bwt2IdxFileSuffix => '.bw2');
%MFconfig = (mateInsertLength => 500);
%map = (S1 => {inputFileSizeMB => 1, inputXFileSizeMB => 1});
%MFopt = (MapperMemory => 2, mapModeTogether => 0, DoMapModeDecoy => 0, largeMapperDB => 0, retainAllCRAM => 0,
	doBam2Cram => 0, bamfilterIll => '0.05 0.75 20 3', bamfilterPB => '0.05 0.5 30 0', bamfilterONT => '0.15 0.5 10 0',
	bamfilterHybridIll => '0.03 0.90 40 5');

my $tmp = tempdir(CLEANUP => 1);
sub write_file { my $d = dirname($_[0]); make_path($d) unless -d $d; open my $fh, '>', $_[0] or die "$_[0]: $!"; print {$fh} $_[1]; close $fh or die $! }
srand(7);
my @base = qw(A C G T);
sub rseq { join '', map { $base[int rand 4] } 1 .. $_[0] }
sub rc { my $s = reverse $_[0]; $s =~ tr/ACGT/TGCA/; $s }
sub mutate { my $s = $_[0]; for (1 .. $_[1]) { my $p = 10 + int rand(length($s) - 20); (my $c = substr($s, $p, 1)) =~ tr/ACGT/CATG/; substr($s, $p, 1) = $c } $s }
my %ctg = (ctg1 => rseq(30000), ctg2 => rseq(20000));
my $fasta = join '', map { ">$_\n" . join("\n", unpack '(A60)*', $ctg{$_}) . "\n" } sort keys %ctg;
sub fragment { my $c = $_[0] % 2 ? 'ctg1' : 'ctg2'; substr($ctg{$c}, int rand(length($ctg{$c}) - 400), 280 + int rand 60) }
my $q = 'I' x 150;
my ($r1, $r2, $se, $sam, $hifi) = ('', '', '', "\@HD\tVN:1.6\tSO:unknown\n", '');
for my $i (1 .. 320) { #300 pairs from the contigs (two mismatches per read), 20 random pairs
	my ($m1, $m2) = (rseq(150), rseq(150));
	if ($i <= 300) { my $f = fragment($i); ($m1, $m2) = (mutate(substr($f, 0, 150), 2), mutate(rc(substr($f, -150)), 2)) }
	$r1 .= "\@p$i/1\n$m1\n+\n$q\n"; $r2 .= "\@p$i/2\n$m2\n+\n$q\n";
}
for my $i (1 .. 160) { #150 single reads from the contigs, 10 random
	my $s = $i <= 150 ? mutate(substr(fragment($i), 0, 150), 2) : rseq(150);
	$s = rc($s) if $i % 2;
	$se .= "\@s$i\n$s\n+\n$q\n";
	$sam .= "u$i\t4\t*\t0\t0\t*\t*\t0\t0\t$s\t$q\n";
}
for my $i (1 .. 20) { #HiFi-like reads, 5 kb with five substitutions
	my $c = $i % 2 ? 'ctg1' : 'ctg2';
	my $s = mutate(substr($ctg{$c}, int rand(length($ctg{$c}) - 6000), 5000), 5);
	$s = rc($s) if $i % 3 == 0;
	$hifi .= "\@h$i\n$s\n+\n" . ('I' x length $s) . "\n";
}
write_file("$tmp/reads/r1.fq", $r1); write_file("$tmp/reads/r2.fq", $r2); write_file("$tmp/reads/se.fq", $se);
write_file("$tmp/reads/unaligned.sam", $sam); write_file("$tmp/reads/hifi.fq", $hifi);
system("cd $tmp/reads && gzip r1.fq r2.fq se.fq hifi.fq") == 0 or die "gzip failed\n";

sub library { my ($id, $tec, %files) = @_; my $meta = delete $files{metadata};
	return newReadLibrary(id => $id, sample => 'S1', scope => 'primary', phase => 'staged', technology => $tec,
		label => "lib_$id", files => \%files, $meta ? (metadata => $meta) : ()) }
my %cases = (
	short => {tec => 'hiSeq', simulated => 750, libraries => [
		library('pe', 'hiSeq', r1 => "$tmp/reads/r1.fq.gz", r2 => "$tmp/reads/r2.fq.gz"),
		library('se', 'hiSeq', single => "$tmp/reads/se.fq.gz")]},
	stream => {tec => 'hiSeq', simulated => 150, libraries => [
		library('aln', 'hiSeq', single => "$tmp/reads/none.fq.gz", bam => "$tmp/reads/unaligned.sam",
			metadata => {alignment_cache_required => 0})]},
	hifi => {tec => 'PB', simulated => 20, libraries => [library('hifi', 'PB', single => "$tmp/reads/hifi.fq.gz")]},
);
$cases{gz} = $cases{short};
my $randomRead = qr/^(?:p(?:30[1-9]|31\d|320)|[su]1(?:5[1-9]|60))\t/m;

sub samtools_out { my $out = `$samtools @_`; die "samtools @_ failed\n" if $?; return $out }
sub map_case {
	my ($mapper, $ref, $case) = @_;
	my $dir = "$tmp/m$mapper/$case";
	make_path("$dir/log");
	$logDir = "$dir/log/";
	$MFopt{MapperProg} = $mapper;
	my (undef, undef, $params) = mapReadsToRef({smplName => 'S1', assGrp => 'g1', is2ndMap => 0, cramAlig => 0, submNow => 0,
		unalDir => '', mapCores => 2, mapSupport => 0, sbj => $ref, libraries => $cases{$case}{libraries},
		glbMapDir => "$dir/map", nodeTmp => "$dir/node", readTec => $cases{$case}{tec}, glbTmp => "$dir/work",
		outDir => "$dir/final", qsubDir => "$dir/log/"});
	my $cmd = $params->{mappingCommand};
	ok(length $cmd, "$case: mapping command") or return;
	write_file("$dir/log/map.sh", "#!/bin/bash\nset -eo pipefail\n$cmd");
	my $status = system('bash', '-c', 'bash "$1" > "$1.otxt" 2> "$1.etxt"', 'map', "$dir/log/map.sh") >> 8;
	is($status, 0, "$case: mapping job succeeds") or diag(`tail -20 $dir/log/map.sh.etxt`);
	my $bam = "$dir/work/S1.iniAlignment.bam";
	ok(-s $bam, "$case: alignment written") or return;
	my $records = samtools_out("view $bam");
	my $primary = grep { (split /\t/)[1] & 0x904 ? 0 : 1 } split /\n/, $records;
	my $expected = $cases{$case}{simulated};
	cmp_ok($primary, '>=', $expected - 5, "$case: simulated reads map ($primary of $expected)");
	is(scalar(() = $records =~ /$randomRead/g), 0, "$case: random reads stay unmapped");
	is(samtools_out("view -c -f 4 $bam") + 0, 0, "$case: unmapped records filtered out");
	like(samtools_out("view -H $bam"), qr/^\@RG\tID:S1\b/m, "$case: read group header");
	is(scalar(grep { !/\tRG:Z:S1(?:\t|$)/ } split /\n/, $records), 0, "$case: every record has the read group");
	my $stats = getMapStats("$dir/log");
	is($stats->{AlignedReads}, scalar(() = $records =~ /\n/g), "$case: getMapStats reads the filter counts of the log");
}

for my $mapper (sort { $a <=> $b } keys %mapperTools) {
	my $name = getMapProgNm($mapper);
	subtest "mapper $mapper ($name)" => sub {
		plan skip_all => "$name is not installed" unless $installed{$mapper};
		my $ref = "$tmp/m$mapper/asm/scaffolds.fasta.filt";
		write_file($ref, $fasta);
		my $gz = "$tmp/m$mapper/gzref/ref.fa.gz";
		make_path(dirname($gz)); system("gzip -c $ref > $gz") == 0 or die "gzip failed\n";
		for my $fa ($ref, $gz) {
			my ($cmd) = buildMapperIdx($fa, 2, 0, $mapper);
			next if $cmd eq '';
			is(system('bash', '-c', "{ $cmd} > $fa.index.log 2>&1"), 0, 'index builds for ' . basename($fa))
				or diag(`tail -20 $fa.index.log`);
		}
		ok(mapperDBbuilt($ref, $mapper) && mapperDBbuilt($gz, $mapper), 'indexes complete');
		{
			local *STDOUT; open STDOUT, '>', '/dev/null' or die $!; #minimap2's short-read warning
			map_case($mapper, $ref, 'short');
			map_case($mapper, $ref, 'stream');
			map_case($mapper, $gz, 'gz');
			map_case($mapper, $ref, 'hifi') if ($mapper == 3 || $mapper == 6);
		}
	};
}
done_testing();
