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

# minibwa: -mapper 6 and the short-read mapper of -mapper -1 (MATAF4 4.3.0).
# Mapping commands are run in t/alignment_input.t.
my $tmp = tempdir(CLEANUP => 1);
sub write_file { my ($p, $c) = @_; open my $fh, '>', $p or die "$p: $!"; print {$fh} $c // ''; close $fh or die $!; }
sub read_file { my ($p) = @_; open my $fh, '<', $p or die "$p: $!"; local $/; my $c = <$fh>; close $fh; return $c // ''; }
sub sparse_file { my ($p, $size) = @_; open my $fh, '>', $p or die "$p: $!"; truncate($fh, $size) or die $!; close $fh; }

subtest 'mapper selection' => sub {
	is(decideMapper(-1, 'hiSeq'), 6, '-mapper -1 maps short reads with minibwa');
	is(decideMapper(-1, ''), 6, '... also when no technology is given (index builds)');
	is(decideMapper(-1, $_), 3, "-mapper -1 keeps minimap2 for $_ reads") for qw(PB ONT);
	is(decideMapper(-2, 'hiSeq'), 5, '-mapper -2 still selects strobealign');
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
	like($out, qr/minimap2/, 'ONT with minibwa warns that minimap2 is more robust');
	is(getRgStr('S1', 'lib1', 'lib1', 1, 6, 'hiSeq'), q{'@RG\tID:S1\tSM:S1\tPL:ILLUMINA\tLB:lib1'},
		'read group in bwa style for minibwa -R (escaped tabs, starts with @RG, has ID)');
	is(getMapProgNm(6), 'minibwa', 'mapper name');
};

done_testing();
