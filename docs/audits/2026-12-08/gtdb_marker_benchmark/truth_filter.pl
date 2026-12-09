#!/usr/bin/env perl
# tar --to-command filter: keeps the records of wanted genomes from one member of a GTDB
# <set>_marker_genes_<all|reps>_<release>.tar.gz archive (fna/<marker>.fna, faa/<marker>.faa).
# Usage: tar -I pigz -xf archive --to-command='perl truth_filter.pl wanted.txt <outdir>'
# wanted.txt: one GTDB accession (RS_GCF_..., GB_GCA_...) per line.
# Writes <outdir>/<set>/<fna|faa>/<marker>.<fna|faa>.
use strict;
use warnings;
use File::Path qw(make_path);

my ($wantF, $out) = @ARGV;
my $name = $ENV{TAR_FILENAME} // die "no TAR_FILENAME\n";
my ($set, $type, $marker) = $name =~ m{^(\w+?)_marker_genes_\w+?/(fna|faa)/(.+)\.(?:fna|faa)$};
unless ($set) { 1 while read(STDIN, my $buf, 1 << 20); exit 0 }
open my $w, '<', $wantF or die "$wantF: $!";
my %want; while (<$w>) { chomp; $want{$_} = 1 if length }
close $w;
make_path("$out/$set/$type");
open my $o, '>', "$out/$set/$type/$marker.$type" or die;
my $keep = 0;
while (my $l = <STDIN>) {
	if ($l =~ /^>(\S+)/) { $keep = $want{$1} ? 1 : 0 }
	print {$o} $l if $keep;
}
close $o or die;
