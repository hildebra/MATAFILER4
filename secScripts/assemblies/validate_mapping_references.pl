#!/usr/bin/env perl

use warnings;
use strict;
use File::Spec;
use FindBin qw($Bin);
use Getopt::Long qw(GetOptions);

use lib File::Spec->catdir($Bin, '..', '..');
use Mods::IO_Tamoc_progs qw(getProgPaths setConfigFile);
use Mods::MappingReference qw(reference_dictionary alignment_dictionary dictionary_differences);

my ($assembly, $samtools, $sample_dirs, $config) = ('', '', '', '');
GetOptions(
	'assembly=s'    => \$assembly,
	'samtools=s'    => \$samtools,
	'sample-dirs=s' => \$sample_dirs,
	'config=s'      => \$config,
) or die "Invalid options\n";
setConfigFile($config) if length($config);
$samtools ||= getProgPaths('samtools');
die "Unexpected positional arguments: @ARGV\n" if @ARGV;
die "--assembly and --sample-dirs are required\n"
	unless length($assembly) && length($sample_dirs);
die "Assembly is missing or empty: $assembly\n" unless -s $assembly;
my $reference = reference_dictionary($assembly);

my (@alignments, %seen_alignment);
for my $sample_dir (split /,/, $sample_dirs) {
	$sample_dir =~ s{/+$}{};
	die "Empty sample directory in --sample-dirs\n" unless length $sample_dir;
	my $marker = "$sample_dir/mapping/done.sto";
	open my $marker_fh, '<', $marker
		or die "Missing mapping completion marker $marker: $!\n";
	my $mapped_name = <$marker_fh>;
	close $marker_fh;
	chomp $mapped_name if defined $mapped_name;
	die "Invalid mapping filename in $marker\n"
		unless defined($mapped_name) && $mapped_name =~ /^[^\\\/\r\n]+\.(?:bam|cram)$/i;

	my $named_mapping = "$sample_dir/mapping/$mapped_name";
	my @candidates = ($named_mapping);
	# A sample with no primary reads legitimately publishes its supplementary
	# mapping in done.sto.  Only derive a supplementary sibling when the marker
	# names a primary mapping; otherwise this would invent *.sup.sup-smd.*.
	if ($mapped_name !~ /\.sup-smd\./i) {
		(my $supplemental = $named_mapping) =~ s/-smd\./.sup-smd./i;
		push @candidates, $supplemental if $supplemental ne $named_mapping;
	}
	my $mapping_found = 0;
	for my $candidate (@candidates) {
		if (!-s $candidate && $candidate =~ /\.bam$/i) {
			(my $alternate = $candidate) =~ s/\.bam$/.cram/i;
			$candidate = $alternate if -s $alternate;
		} elsif (!-s $candidate && $candidate =~ /\.cram$/i) {
			(my $alternate = $candidate) =~ s/\.cram$/.bam/i;
			$candidate = $alternate if -s $alternate;
		}
		next unless -s $candidate;
		$mapping_found = 1;
		push @alignments, $candidate unless $seen_alignment{$candidate}++;
	}
	die "No non-empty BAM or CRAM named by or associated with $marker\n" unless $mapping_found;
}

die "No alignment files were found\n" unless @alignments;
my @failures;
for my $alignment (@alignments) {
	my ($dictionary, $error) = alignment_dictionary($alignment, $samtools);
	if (!$dictionary) {
		push @failures, "$alignment: could not read its sequence dictionary ($error)";
		next;
	}
	my @differences = dictionary_differences($reference, $dictionary, 5);
	push @failures, "$alignment: " . join('; ', @differences) if @differences;
}

if (@failures) {
	die "Binning mapping/reference mismatch: these mappings were not made against the "
		."current assembly ($assembly). The next MATAFILER pass remaps them:\n  "
		.join("\n  ", @failures)."\n";
}

print "Validated ".scalar(@alignments)." mapping file(s) against $assembly\n";
