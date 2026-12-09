#!/usr/bin/env perl
# Variant for comparison: GTDB-Tk's competition applied to gtdbMarkers.pl's hits.
# All proteins gtdbMarkers.pl assigned to a marker are searched against the whole
# TIGRFAMs 15.0 (--cut_nc) and Pfam 33.1 (--cut_ga) libraries, then
#   TIGRFAM marker kept only if it is the protein's top TIGRFAM hit (bitscore), as
#     GTDB-Tk's tigrfam top-hit step does;
#   Pfam marker kept only if one of its domains survives Pfam clan competition
#     (overlapping domains of families in one clan: the lowest i-Evalue wins, as pfam_scan).
# Competition only removes assignments, so searching only the assigned proteins is exact.
# Writes runs/<scen>/<acc>/GTDBmg_compete/marker_genes_meta.tsv.
# Usage: compete.pl -bench <dir> -scenarios genome[,frag] -hmmsearch bin [-cpu 6]
use strict;
use warnings;
use Getopt::Long;
use File::Path qw(make_path);

my %o = (cpu => 6, scenarios => 'genome');
GetOptions(\%o, 'bench=s', 'scenarios=s', 'hmmsearch=s', 'cpu=i') or die;
my $B = $o{bench};
my $L = "$B/compete";
my $W = "$L/" . join('_', split /,/, $o{scenarios});
make_path($W);

for my $lib (['Pfam-A.hmm', 'pfam'], ['TIGRFAMs_15.0_HMM.LIB', 'tigr']) {
	my $f = "$L/$lib->[0]";
	next if -s $f;
	system("zcat '$B/libs/$lib->[0].gz' > '$f.tmp' && mv '$f.tmp' '$f'") == 0 or die "unpack $lib->[0]\n";
}
my %clan;
{
	open my $c, '-|', 'zcat', "$B/libs/Pfam-A.clans.tsv.gz" or die;
	while (<$c>) { chomp; my @f = split /\t/; $clan{$f[0]} = $f[1] if length($f[1] // '') }
	close $c;
}

my (%rows, %want); # want: db => run => gene
for my $scen (split /,/, $o{scenarios}) {
	for my $run (grep { -e "$_/done" } glob("$B/runs/$scen/*")) {
		open my $t, '<', "$run/GTDBmg/marker_genes_meta.tsv" or die;
		while (<$t>) {
			chomp; my @f = split /\t/; push @{$rows{$run}}, \@f;
			$want{$f[1] =~ /^TIGR/ ? 'tigr' : 'pfam'}{$run}{$f[0]} = 1;
		}
		close $t;
		$rows{$run} //= [];
	}
}
# a protein assigned to a TIGRFAM marker competes with all TIGRFAMs, one assigned to a
# Pfam marker with all Pfam families
for my $db (qw(tigr pfam)) {
	my $pool = "$W/pool.$db.faa";
	open my $po, '>', $pool or die;
	my $nPool = 0;
	for my $run (sort keys %{$want{$db}}) {
		open my $f, '<', "$run/proteins.shrtHD.faa" or die;
		my $keep = 0;
		while (<$f>) {
			if (/^>(\S+)/) { $keep = $want{$db}{$run}{$1}; if ($keep) { print {$po} ">$run|$1\n"; $nPool++ } next }
			print {$po} $_ if $keep;
		}
		close $f;
	}
	close $po or die;
	print STDERR "$nPool proteins assigned to $db markers pooled\n";
}

my @base = ($o{hmmsearch}, '--cpu', $o{cpu}, '--noali', '--notextw', '-o', '/dev/null');
unless (-s "$W/tigr.tbl.done") {
	system(@base, '--cut_nc', '--tblout', "$W/tigr.tbl", "$L/TIGRFAMs_15.0_HMM.LIB", "$W/pool.tigr.faa") == 0 or die "tigr search\n";
	system("echo ok > '$W/tigr.tbl.done'");
}
unless (-s "$W/pfam.domtbl.done") {
	system(@base, '--cut_ga', '--domtblout', "$W/pfam.domtbl", "$L/Pfam-A.hmm", "$W/pool.pfam.faa") == 0 or die "pfam search\n";
	system("echo ok > '$W/pfam.domtbl.done'");
}

my %top; # protein => [tigr acc, score]
open my $tt, '<', "$W/tigr.tbl" or die;
while (<$tt>) {
	next if /^#/;
	my @f = split ' ';
	my ($p, $q, $qa, $score) = @f[0, 2, 3, 5];
	my $id = $qa ne '-' ? $qa : $q;
	$top{$p} = [$id, $score] if !$top{$p} || $score > $top{$p}[1];
}
close $tt;

my %dom; # protein => [[family acc, clan, from, to, ievalue]]
open my $pd, '<', "$W/pfam.domtbl" or die;
while (<$pd>) {
	next if /^#/;
	my @f = split ' ';
	my ($p, $fam, $ie, $from, $to) = @f[0, 4, 12, 19, 20];
	(my $base = $fam) =~ s/\.\d+$//;
	push @{$dom{$p}}, [$fam, $clan{$base} // '', $from, $to, $ie];
}
close $pd;
my %pfKept; # protein => family base => 1
for my $p (keys %dom) {
	my @kept;
	for my $d (sort { $a->[4] <=> $b->[4] } @{$dom{$p}}) {
		next if length($d->[1]) && grep { $_->[1] eq $d->[1] && $_->[0] ne $d->[0]
			&& $_->[2] <= $d->[3] && $d->[2] <= $_->[3] } @kept;
		push @kept, $d;
	}
	for (@kept) { (my $b = $_->[0]) =~ s/\.\d+$//; $pfKept{$p}{$b} = 1 }
}

my ($in, $out) = (0, 0);
for my $run (sort keys %rows) {
	make_path("$run/GTDBmg_compete");
	open my $o2, '>', "$run/GTDBmg_compete/marker_genes_meta.tsv" or die;
	for my $r (@{$rows{$run}}) {
		my ($g, $m) = @$r;
		my $p = "$run|$g";
		$in++;
		my $keep;
		if ($m =~ /^TIGR/) { $keep = $top{$p} && $top{$p}[0] eq $m }
		else { (my $b = $m) =~ s/\.\d+$//; $keep = $pfKept{$p}{$b} }
		next unless $keep;
		$out++;
		print {$o2} join("\t", @$r), "\n";
	}
	close $o2 or die;
}
print STDERR "competition kept $out of $in marker assignments\n";
