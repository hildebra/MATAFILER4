#!/usr/bin/env perl
# How far above the model cutoff do false positives score? Bitscore / sequence cutoff.
# Usage: fp_margin.pl <bench dir> [scenario]
use strict;
use warnings;
my ($B, $scen) = @ARGV;
$scen //= 'genome';
my %cut;
for my $f (glob("$B/markerHMMs/pfam/*.hmm"), glob("$B/markerHMMs/tigrfam/*.HMM")) {
	my ($m) = $f =~ m{/([^/]+)\.(?:hmm|HMM)$};
	open my $h, '<', $f or die;
	while (<$h>) { last if /^HMM\s/; $cut{$m} = $1 if ($m =~ /^PF/ ? /^GA\s+(\S+)/ : /^NC\s+(\S+)/) }
	close $h;
}
open my $e, '<', "$B/score/errors_$scen.tsv" or die;
<$e>;
my %bin;
my @edges = (1.1, 1.25, 1.5, 2, 1e9);
while (<$e>) {
	chomp; my @f = split /\t/;
	next unless $f[3] =~ /^FP/;
	my $r = $f[5] / $cut{$f[2]};
	my ($b) = grep { $r < $_ } @edges;
	$bin{$f[3]}{$b}++;
}
for my $k (sort keys %bin) {
	my $n = 0; $n += $_ for values %{$bin{$k}};
	print "$k ($n): ", join(', ', map { sprintf('<%sx cutoff: %d', $_ > 100 ? 'inf' : $_, $bin{$k}{$_} // 0) } @edges), "\n";
}
