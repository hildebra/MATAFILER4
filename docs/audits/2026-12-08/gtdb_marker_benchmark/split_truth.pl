#!/usr/bin/env perl
# Regroups the extracted GTDB marker genes by genome: <truth>/by_genome/<gtdb accession>.tsv
# with marker, nucleotide sequence, protein sequence (one row per marker GTDB reports).
# Usage: split_truth.pl <truth dir>
use strict;
use warnings;
use File::Path qw(make_path);

my ($T, @sets) = @ARGV;
@sets = grep { -d "$T/$_/fna" } map { (split m{/}, $_)[-1] } glob("$T/*") unless @sets;
my %rec; # gacc => marker => {fna, faa}
for my $set (@sets) {
	for my $type (qw(fna faa)) {
		for my $f (glob "$T/$set/$type/*.$type") {
			my ($marker) = $f =~ m{/([^/]+)\.$type$};
			open my $fh, '<', $f or die;
			my $id;
			while (<$fh>) {
				chomp;
				if (/^>(\S+)/) { $id = $1; die "$id twice in $f\n" if exists $rec{$id}{$marker}{$type}; $rec{$id}{$marker}{$type} = ''; next }
				$rec{$id}{$marker}{$type} .= $_;
			}
			close $fh;
		}
	}
}
make_path("$T/by_genome");
for my $g (sort keys %rec) {
	open my $o, '>', "$T/by_genome/$g.tsv" or die;
	for my $m (sort keys %{$rec{$g}}) {
		my $r = $rec{$g}{$m};
		die "$g $m lacks fna or faa\n" unless defined($r->{fna}) && defined($r->{faa});
		print {$o} join("\t", $m, $r->{fna}, $r->{faa}), "\n";
	}
	close $o or die;
}
print scalar(keys %rec), " genomes with GTDB marker genes\n";
