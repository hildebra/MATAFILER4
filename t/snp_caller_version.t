use strict;
use warnings;

# SNP caller version (Mods::SNP, since MATAFILER 4.2.29): the consensus SNP job records it in its completion
# stone, and MATAF4.pl calls a sample again (-SNPredoOutdated 1) whose calls snpCallsOutdated finds outdated:
# a stone with an older version or none, or a saved VCF without a stone.

use File::Spec;
use File::Temp qw(tempdir);
use FindBin qw($Bin);
use Test::More;

use lib File::Spec->catdir($Bin, '..');
use Mods::SNP qw($SNP_CALLER_VERSION snpStoneVersion snpCallsOutdated);

my $dir = tempdir(CLEANUP => 1);
sub write_file {
	my ($file, $text) = @_;
	open my $fh, '>', $file or die "$file: $!";
	print {$fh} $text;
	close $fh;
	return $file;
}

like($SNP_CALLER_VERSION, qr/^[1-9]\d*$/, 'the caller version is a positive integer');
my $current = write_file("$dir/current.norm.stone", "SNPcallerVersion\t$SNP_CALLER_VERSION\n");
my $older = write_file("$dir/older.norm.stone", "SNPcallerVersion\t" . ($SNP_CALLER_VERSION - 1) . "\n");
my $newer = write_file("$dir/newer.norm.stone", "SNPcallerVersion\t" . ($SNP_CALLER_VERSION + 1) . "\n");
my $empty = write_file("$dir/empty.norm.stone", '');
my $vcf = write_file("$dir/allSNP.MPI.vcf.gz", "x");

is(snpStoneVersion($current), $SNP_CALLER_VERSION, 'a stone gives its version');
is(snpStoneVersion($empty), 0, 'a stone from before caller versions (touched, empty) is version 0');
is(snpStoneVersion("$dir/absent.stone"), 0, 'a missing stone is version 0');

is(snpCallsOutdated({stones => [$current], vcf => $vcf}), '', 'calls of the current version are kept');
is(snpCallsOutdated({stones => [$newer], vcf => $vcf}), '', 'calls of a newer version are kept');
like(snpCallsOutdated({stones => [$older], vcf => $vcf}),
	qr/\Q$older\E records .*, the current one is $SNP_CALLER_VERSION/, 'an older version is outdated');
like(snpCallsOutdated({stones => [$empty], vcf => ''}), qr/records no SNP caller version/,
	'calls without a version are outdated, also without a saved VCF');
like(snpCallsOutdated({stones => [$current, $empty], vcf => $vcf}), qr/\Q$empty\E/,
	'any outdated stone of a scope counts (the .stone kept from before normalization)');
like(snpCallsOutdated({stones => ["$dir/absent.norm.stone"], vcf => "$dir/allSNP.MPI.vcf"}),
	qr/has no completion stone/, 'a saved VCF (.gz found for the plain name) without a stone has no known version');
is(snpCallsOutdated({stones => ["$dir/absent.norm.stone"], vcf => "$dir/none.vcf"}), '',
	'nothing called yet: nothing to call again');
is(snpCallsOutdated({stones => ["$dir/absent.norm.stone"], vcf => ''}), '', 'no stone and VCFs not saved: nothing to call again');
like(snpCallsOutdated({stones => [$current], vcf => $vcf}, {stones => [$older], vcf => ''}), qr/\Q$older\E/,
	'the support scope is checked as well');
is(snpCallsOutdated(), '', 'no scope requested');

done_testing();
