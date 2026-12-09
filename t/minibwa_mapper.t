use strict;
use warnings;
no warnings qw(once redefine prototype);
use Test::More;
use File::Temp qw(tempdir);
use File::Path qw(make_path);
use FindBin qw($Bin);
use lib "$Bin/..", "$Bin/lib";
use MFTestConfig;
use Mods::IO_Tamoc_progs qw(decideMapper buildMapperIdx mapperDBbuilt);

# minibwa: -mapper 6 and the short-read mapper of -mapper -1 (MATAF4 4.2.12) and -2 (4.2.13).
# Mapping commands are run in t/alignment_input.t.
my $tmp = tempdir(CLEANUP => 1);
sub write_file { my ($p, $c) = @_; open my $fh, '>', $p or die "$p: $!"; print {$fh} $c // ''; close $fh or die $!; }
sub read_file { my ($p) = @_; open my $fh, '<', $p or die "$p: $!"; local $/; my $c = <$fh>; close $fh; return $c // ''; }
sub sparse_file { my ($p, $size) = @_; open my $fh, '>', $p or die "$p: $!"; truncate($fh, $size) or die $!; close $fh; }

subtest 'mapper selection' => sub {
	is(decideMapper(-1, 'hiSeq'), 6, '-mapper -1 maps short reads with minibwa');
	is(decideMapper(-1, ''), 6, '... also when no technology is given (index builds)');
	is(decideMapper(-1, $_), 3, "-mapper -1 keeps minimap2 for $_ reads") for qw(PB ONT);
	is(decideMapper(-2, 'hiSeq'), 6, '-mapper -2 also maps short reads with minibwa (strobealign before 4.2.13)');
	is(decideMapper(-2, $_), 3, "-mapper -2 keeps minimap2 for $_ reads") for qw(PB ONT);
	is(decideMapper(5, 'hiSeq'), 5, 'strobealign stays available as -mapper 5');
	is(decideMapper(6, 'PB'), 6, 'an explicit -mapper 6 is kept for long reads');
	ok(!eval { decideMapper(7, ''); 1 } && $@ =~ /unknown MapperProg/, 'mapper 7 is refused');
	ok(!eval { decideMapper(4, ''); 1 } && $@ =~ /6 \(minibwa\)/, 'the kma message names minibwa');
};

# stand-in for "minibwa index [-l] -t N <in.fasta> <prefix>": logs its arguments and,
# like minibwa, writes <prefix>.l2b and then <prefix>.mbw; MINIBWA_FAIL stops after .l2b
my $fake = "$tmp/minibwa";
write_file($fake, <<'FAKE');
#!/usr/bin/env perl
open my $log, '>>', $ENV{MINIBWA_LOG} or die $!; print {$log} "@ARGV\n"; close $log;
my $prefix = $ARGV[-1];
open my $o, '>', "$prefix.l2b" or die $!; print {$o} "l2b\n"; close $o;
exit 1 if $ENV{MINIBWA_FAIL};
open $o, '>', "$prefix.mbw" or die $!; print {$o} "mbw\n"; close $o;
FAKE
chmod 0755, $fake;
$ENV{MINIBWA_LOG} = "$tmp/minibwa.log";
*Mods::IO_Tamoc_progs::getProgPaths = sub { return $_[0] eq 'minibwa' ? $fake : die "unexpected program $_[0]\n" };
sub index_args { my $log = read_file($ENV{MINIBWA_LOG}); write_file($ENV{MINIBWA_LOG}, ''); return $log; }
write_file($ENV{MINIBWA_LOG}, '');

subtest 'index' => sub {
	make_path("$tmp/asm");
	my $ref = "$tmp/asm/scaffolds.fasta.filt";
	write_file($ref, ">c\nACGT\n");
	ok(!mapperDBbuilt($ref, 6), 'no index yet');
	ok(!mapperDBbuilt($ref, -1), 'the default short-read mapper needs the minibwa index');
	my ($cmd, undef, $chk) = buildMapperIdx($ref, 4, 0, 6);
	is($chk, "$ref.mbw", 'completeness is judged by .mbw, which is moved in last');
	is(system('bash', '-c', $cmd), 0, 'index command runs');
	like(index_args(), qr/^index +-t 4 \Q$ref\E \Q$ref\E\.mf4tmp\n\z/, 'small FASTA: default builder, temporary prefix');
	is(read_file("$ref.l2b"), "l2b\n", '.l2b moved next to the FASTA');
	is(read_file("$ref.mbw"), "mbw\n", '.mbw moved next to the FASTA');
	ok(!-e "$ref.mf4tmp.l2b" && !-e "$ref.mf4tmp.mbw", 'no temporary index files left');
	ok(mapperDBbuilt($ref, 6), 'complete index accepted');
	ok(mapperDBbuilt($ref, -1), '... also for -mapper -1');
	is((buildMapperIdx($ref, 4, 0, 6))[0], '', 'a complete index is not rebuilt');

	unlink "$ref.mbw";
	ok(!mapperDBbuilt($ref, 6), '.l2b alone is not a complete index');
	write_file("$ref.mbw", '');
	ok(!mapperDBbuilt($ref, 6), 'an empty .mbw is not a complete index');
	unlink "$ref.mbw";
	($cmd) = buildMapperIdx($ref, 4, 0, 6);
	isnt($cmd, '', 'an incomplete index is rebuilt');
	{
		local $ENV{MINIBWA_FAIL} = 1;
		isnt(system('bash', '-c', $cmd), 0, 'a failed build fails the command (deployMapDB.pl checks it)');
	}
	index_args();
	ok(!-e "$ref.mbw", 'a failed build leaves no .mbw, so the next pass rebuilds');
	is(system('bash', '-c', $cmd), 0, 'rebuild after a failed build');
	ok(mapperDBbuilt($ref, 6) && !-e "$ref.mf4tmp.l2b", 'rebuilt index is complete, its temporary .l2b replaced');
	index_args();
};

subtest 'low-memory builder for large FASTAs' => sub {
	my $atLimit = "$tmp/limit.fa";
	sparse_file($atLimit, $Mods::IO_Tamoc_progs::minibwaLowMemBytes);
	my ($cmd) = buildMapperIdx($atLimit, 2, 0, 6);
	is(system('bash', '-c', $cmd), 0, 'index command runs');
	like(index_args(), qr/^index +-t 2 /, 'a FASTA at the limit uses the default builder');

	my $large = "$tmp/large.fa";
	sparse_file($large, $Mods::IO_Tamoc_progs::minibwaLowMemBytes + 1);
	($cmd) = buildMapperIdx($large, 2, 0, 6);
	is(system('bash', '-c', $cmd), 0, 'index command runs');
	like(index_args(), qr/^index -l -t 2 \Q$large\E \Q$large\E\.mf4tmp$/m, 'a larger FASTA uses the low-memory builder (-l)');
	ok(mapperDBbuilt($large, 6), 'low-memory index complete');

	my $gz = "$tmp/ref.fa.gz";
	sparse_file($gz, int($Mods::IO_Tamoc_progs::minibwaLowMemBytes / 4) + 1);
	($cmd) = buildMapperIdx($gz, 2, 0, 6);
	is(system('bash', '-c', $cmd), 0, 'gzipped FASTA index command runs');
	like(index_args(), qr/^index -l -t 2 \Q$gz\E /m, 'a gzipped FASTA counts four bases per compressed byte');
	ok(-s "$gz.mbw" && -s "$gz.l2b", 'the index of a gzipped FASTA is named after the .gz (staged with it for mapping)');
};

# command pieces from MATAF4.pl
our %MFconfig = (mateInsertLength => 500);
sub getProgPaths { return 'minibwa' }
my $mfSrc = read_file("$Bin/../MATAF4.pl");
for my $name (qw(getAlgnCmdBase getRgStr getMapProgNm)) {
	my ($body) = $mfSrc =~ /(^sub \Q$name\E\b[^\n]*\{.*?^\})/ms;
	die "cannot find sub $name\n" unless defined $body;
	eval $body; die "$name: $@" if $@;
}
subtest 'mapping command pieces' => sub {
	is(getAlgnCmdBase(6, 8, 'hiSeq', 0, ''), 'minibwa map -t 8 -x sr ', 'short reads: minibwa map with the sr preset');
	is(getAlgnCmdBase(6, 8, 'PB', 0, ''), 'minibwa map -t 8 -x lr ', 'PacBio HiFi: lr preset');
	my $out = '';
	{
		local *STDOUT;
		open STDOUT, '>', \$out or die $!;
		is(getAlgnCmdBase(6, 8, 'ONT', 0, ''), 'minibwa map -t 8 -x lr ', 'ONT: lr preset');
	}
	like($out, qr/minimap2/, 'ONT with minibwa warns to use minimap2');
	is(getRgStr('S1', 'lib1', 'lib1', 1, 6, 'hiSeq'), q{'@RG\tID:S1\tSM:S1\tPL:ILLUMINA\tLB:lib1'},
		'read group in bwa style for minibwa -R (escaped tabs, starts with @RG, has ID)');
	is(getMapProgNm(6), 'minibwa', 'mapper name');
};

# With a real minibwa (MF4 environment, or MINIBWA=/path/to/minibwa): index and map a small
# simulated assembly with the commands above and pass the SAM through bamFilter.pl, as the pipeline does.
my ($realMinibwa) = grep { defined($_) && -x $_ && `$_ version 2>/dev/null` =~ /^\d/ }
	($ENV{MINIBWA}, map { "$_/minibwa" } split /:/, $ENV{PATH} // '');
subtest 'real minibwa' => sub {
	plan skip_all => 'minibwa is not installed (set MINIBWA to run these checks)' unless $realMinibwa;
	local *Mods::IO_Tamoc_progs::getProgPaths = sub { $_[0] eq 'minibwa' ? $realMinibwa : die "unexpected program $_[0]\n" };
	local *main::getProgPaths = sub { $_[0] eq 'minibwa' ? $realMinibwa : die "unexpected program $_[0]\n" };
	srand(42);
	my @base = qw(A C G T);
	my $rseq = sub { join '', map { $base[int rand 4] } 1 .. $_[0] };
	my $rc = sub { my $s = reverse $_[0]; $s =~ tr/ACGT/TGCA/; $s };
	my %ctg = (ctg1 => $rseq->(30000), ctg2 => $rseq->(20000));
	make_path("$tmp/real");
	my $ref = "$tmp/real/scaffolds.fasta.filt";
	write_file($ref, join '', map { ">$_\n$ctg{$_}\n" } sort keys %ctg);
	my ($r1, $r2, $se, $q) = ('', '', '', 'I' x 150);
	for my $i (1 .. 120) { #100 pairs from the contigs (one mismatch per read), 20 random pairs
		my ($m1, $m2) = ($rseq->(150), $rseq->(150));
		if ($i <= 100) {
			my $c = $i % 2 ? 'ctg1' : 'ctg2';
			my $frag = substr($ctg{$c}, int rand(length($ctg{$c}) - 400), 300 + int rand 50); #minibwa sets no proper pairs without insert-size spread
			($m1, $m2) = (substr($frag, 0, 150), $rc->(substr($frag, -150)));
			substr($_, 70, 1) =~ tr/ACGT/CATG/ for ($m1, $m2);
		}
		$r1 .= "\@p$i/1\n$m1\n+\n$q\n"; $r2 .= "\@p$i/2\n$m2\n+\n$q\n"; $se .= "\@s$i\n$m1\n+\n$q\n";
	}
	write_file("$tmp/real/r1.fq", $r1); write_file("$tmp/real/r2.fq", $r2); write_file("$tmp/real/se.fq", $se);
	my $samRecords = sub {
		my ($file) = @_; open my $fh, '<', $file or die "$file: $!";
		return [map { chomp; [split /\t/] } grep { !/^@/ } <$fh>];
	};
	my $tags = sub { join ' ', @{$_[0]}[11 .. $#{$_[0]}] };

	my ($cmd) = buildMapperIdx($ref, 2, 0, 6);
	is(system('bash', '-c', "{ $cmd} 2> $tmp/real/index.log"), 0, 'index builds') or diag(read_file("$tmp/real/index.log"));
	ok(mapperDBbuilt($ref, 6) && !glob("$ref.mf4tmp*"), 'index complete, no temporary files');
	{
		local $Mods::IO_Tamoc_progs::minibwaLowMemBytes = 10;
		my $low = "$tmp/real/low.fa"; write_file($low, read_file($ref));
		($cmd) = buildMapperIdx($low, 2, 0, 6);
		is(system("{ $cmd} 2> $tmp/real/low.log"), 0, 'low-memory index builds through /bin/sh, as in deployMapDB.pl')
			or diag(read_file("$tmp/real/low.log"));
		like(read_file("$tmp/real/low.log"), qr/ index -l /, '... with -l');
		ok(read_file("$low.mbw") eq read_file("$ref.mbw"), '... to the same index');
	}

	my $map = getAlgnCmdBase(6, 2, 'hiSeq', 0, '').'-R '.getRgStr('S1', 'lib1', 'lib1', 1, 6, 'hiSeq')
		." $ref $tmp/real/r1.fq $tmp/real/r2.fq";
	is(system('bash', '-c', "$map > $tmp/real/pe.sam 2> $tmp/real/pe.log"), 0, 'paired reads map') or diag(read_file("$tmp/real/pe.log"));
	like(read_file("$tmp/real/pe.sam"), qr/^\@RG\tID:S1\tSM:S1\tPL:ILLUMINA\tLB:lib1$/m, 'read group header from -R');
	my $rec = $samRecords->("$tmp/real/pe.sam");
	is(scalar(@$rec), 240, 'one record per read: unmapped reads kept, no secondary alignments');
	is(scalar(grep { $tags->($_) !~ /\bRG:Z:S1\b/ } @$rec), 0, 'every record has the read group');
	is(scalar(grep { !($_->[1] & 4) && $tags->($_) !~ /\bNM:i:\d/ } @$rec), 0, 'mapped records have NM:i (bamFilter.pl needs it)');
	cmp_ok(scalar(grep { ($_->[1] & 2) && $_->[0] =~ /^p(\d+)/ && $1 <= 100 } @$rec), '>=', 196, 'simulated pairs map as proper pairs');
	like(read_file("$tmp/real/pe.log"), qr/^\[M::worker_pipeline::\S+\] mapped \d+ bp in 240 sequences$/m,
		'log line read by getMapStats');
	is(system("perl $Bin/../secScripts/assemblies/bamFilter.pl 0.05 0.75 20 3 < $tmp/real/pe.sam > $tmp/real/pe.filt.sam 2> $tmp/real/filter.log"), 0,
		'bamFilter.pl reads minibwa SAM') or diag(read_file("$tmp/real/filter.log"));
	like(read_file("$tmp/real/filter.log"), qr/Newly filtered records: 0\b/, 'no simulated alignment filtered');

	$map = "cat $tmp/real/se.fq | ".getAlgnCmdBase(6, 2, 'hiSeq', 0, '').'-R '.getRgStr('S1', 'lib1', 'lib1', 0, 6, 'hiSeq')." $ref -";
	is(system('bash', '-c', "set -o pipefail; $map > $tmp/real/se.sam 2> $tmp/real/se.log"), 0, 'single-end reads map from stdin')
		or diag(read_file("$tmp/real/se.log"));
	$rec = $samRecords->("$tmp/real/se.sam");
	is(scalar(grep { !($_->[1] & 1) } @$rec), 120, 'all stdin reads reported, unpaired');
};

done_testing();
