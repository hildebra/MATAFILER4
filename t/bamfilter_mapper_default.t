use strict;
use warnings;
no warnings qw(once redefine);
use Test::More;
use File::Temp qw(tempdir);
use FindBin qw($Bin);
use lib "$Bin/..", "$Bin/lib";

# -mapperFilterIll without a value: the Illumina filter gets MAPQ 10 with bowtie2 (-mapper 1), whose MAPQ
# puts unique alignments with a few mismatches below 20, and MAPQ 20 with the other short-read mappers.
# A given -mapperFilterIll applies to every mapper; hybrid-preassembly coverage keeps its own set.
# The defaults come from setDefaultMFconfig, the filter command from alignPostTreat, and the filtering
# itself from bamFilter.pl run with the arguments alignPostTreat wrote.
my $root = "$Bin/..";
my $source = do { local $/; open my $fh, '<', "$root/MATAF4.pl" or die $!; <$fh> };
our (%MFopt, %MFconfig, %MFglobal, %progStats, %HDDspace, $smtBin);
for my $name (qw(setDefaultMFconfig alignPostTreat)) {
	my ($body) = $source =~ /(^sub \Q$name\E\b[^\{;]*\{.*?^\})/ms or die "cannot find sub $name\n";
	eval "no strict 'vars'; $body"; die "$name: $@" if $@;
}
sub getProgPaths { return $_[0] eq 'bamFilter_scr' ? 'BAMFILTER' : "prog_$_[0]" }
$smtBin = 'samtools';
{
	open my $quiet, '>', \my $printed or die;
	my $stdout = select $quiet;
	main::setDefaultMFconfig();
	select $stdout;
}
my %defaults = %MFopt;
my $tmp = tempdir(CLEANUP => 1);

# alignPostTreat's bamFilter.pl arguments for one mapping
sub filter_args {
	my (%o) = @_;
	my ($cmd) = main::alignPostTreat({MapperProg => $o{mapper}, readTec => $o{tec} // 'hiSeq', NcoreL => 4,
		nodeTmp => "$tmp/n", tmpOut21 => "$tmp/o", subBamsAR => [], unaligned => '', baseN => 'b',
		xtraSamSteps1 => '', decoyModeActive => 0, map2ndTogether => 0, regsAR => [], reg_lcsAR => [],
		doCram => 0, finalDSar => [], outNmsAR => [], mappDirAR => [], keepDiscarded => 0, discardPartsAR => [],
		strictHybridCoverage => $o{hybrid} // 0}, 0, 0);
	my ($args) = $cmd =~ /\| BAMFILTER ([^|]*?)\s*\|/ or die "no bamFilter step in: $cmd\n";
	return $args;
}

# perfect 20 bp alignments with MAPQ 5, 15 and 30: the names of those bamFilter.pl keeps
my $sam = "$tmp/in.sam";
{
	open my $fh, '>', $sam or die $!;
	print {$fh} "\@SQ\tSN:c1\tLN:100\n";
	for my $mapq (5, 15, 30) {
		print {$fh} join("\t", "mapq$mapq", 0, 'c1', 1, $mapq, '20M', '*', 0, 0, 'A' x 20, 'I' x 20, 'NM:i:0'), "\n";
	}
	close $fh or die $!;
}
sub kept {
	my ($args) = @_;
	my @kept;
	open my $out, '-|', "$^X $root/secScripts/assemblies/bamFilter.pl $args < $sam 2> $tmp/filter.log" or die $!;
	while (<$out>) {
		next if /^\@/;
		my @f = split /\t/;
		push @kept, $f[0] unless $f[1] & 4;
	}
	close $out or die "bamFilter.pl $args failed\n";
	return join ',', @kept;
}

is($defaults{bamfilterIll}, '', '-mapperFilterIll is unset by default');
%MFopt = %defaults;
is(filter_args(mapper => 1), '0.05 0.75 10 3', 'bowtie2: MAPQ 10');
is(kept(filter_args(mapper => 1)), 'mapq15,mapq30', 'bowtie2: a MAPQ 15 alignment is kept');
for my $mapper ([6, 'minibwa'], [2, 'bwa'], [5, 'strobealign']) {
	is(filter_args(mapper => $mapper->[0]), '0.05 0.75 20 3', "$mapper->[1]: MAPQ 20");
}
is(kept(filter_args(mapper => 6)), 'mapq30', 'minibwa: a MAPQ 15 alignment is filtered');

$MFopt{bamfilterIll} = '0.05 0.75 20 3';
is(filter_args(mapper => 1), '0.05 0.75 20 3', 'a given -mapperFilterIll applies to bowtie2 too');
$MFopt{bamfilterIll} = '0.1 0.5 5 0';
is(filter_args(mapper => 6), '0.1 0.5 5 0', 'a given -mapperFilterIll applies to minibwa');

%MFopt = %defaults;
is(filter_args(mapper => 1, hybrid => 1), $defaults{bamfilterHybridIll}, 'hybrid coverage keeps -mapperFilterHybridIll with bowtie2');
is(filter_args(mapper => 6, hybrid => 1), $defaults{bamfilterHybridIll}, 'and with minibwa');
is(filter_args(mapper => 3, tec => 'ONT'), $defaults{bamfilterONT}, 'ONT reads keep -mapperFilterONT');
is(filter_args(mapper => 3, tec => 'PB'), $defaults{bamfilterPB}, 'PacBio reads keep -mapperFilterPB');

done_testing();
