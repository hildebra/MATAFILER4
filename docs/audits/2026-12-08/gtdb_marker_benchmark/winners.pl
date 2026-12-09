#!/usr/bin/env perl
# Which non-marker families beat a marker in the competition variant, and how often:
# the decoy models that would give gtdbMarkers.pl the same precision.
# Usage: winners.pl <bench dir> [scenario]
use strict;
use warnings;
my ($B, $scen) = @ARGV;
$scen //= 'genome';
my $W = "$B/compete/$scen";
my (%top, %name);
open my $t, '<', "$W/tigr.tbl" or die;
while (<$t>) {
	next if /^#/;
	my @f = split ' ';
	$top{$f[0]} = [$f[3] ne '-' ? $f[3] : $f[2], $f[5]] if !$top{$f[0]} || $f[5] > $top{$f[0]}[1];
}
close $t;
my %desc;
open my $l, '-|', "grep -E '^(ACC|DESC) ' $B/compete/TIGRFAMs_15.0_HMM.LIB" or die;
my $acc;
while (<$l>) { chomp; if (/^ACC\s+(\S+)/) { $acc = $1 } elsif (/^DESC\s+(.*)/) { $desc{$acc} = $1 } }
close $l;
my (%win, %pairs, $removed);
for my $run (glob "$B/runs/$scen/*") {
	next unless -e "$run/GTDBmg_compete/marker_genes_meta.tsv";
	my %kept;
	open my $k, '<', "$run/GTDBmg_compete/marker_genes_meta.tsv" or die;
	while (<$k>) { my @f = split /\t/; $kept{"$f[0]\t$f[1]"} = 1 }
	close $k;
	open my $a, '<', "$run/GTDBmg/marker_genes_meta.tsv" or die;
	while (<$a>) {
		my @f = split /\t/;
		next if $kept{"$f[0]\t$f[1]"};
		$removed++;
		my $w = $f[1] =~ /^TIGR/ ? ($top{"$run|$f[0]"}[0] // 'none') : 'Pfam clan competitor';
		$pairs{"$f[1]\t$w"}++;
		$win{$w}++;
	}
	close $a;
}
print "removed assignments: $removed; distinct winning families: ", scalar(keys %win), "\n";
print "marker\twinner\tn\twinner description\n";
for my $p (sort { $pairs{$b} <=> $pairs{$a} } keys %pairs) {
	my ($m, $w) = split /\t/, $p;
	print "$m\t$w\t$pairs{$p}\t", ($desc{$w} // ''), " | marker: ", ($desc{$m} // ''), "\n";
}
