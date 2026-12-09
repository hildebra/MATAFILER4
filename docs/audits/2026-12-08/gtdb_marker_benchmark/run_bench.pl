#!/usr/bin/env perl
# Runs bench_genome.pl for every selected genome and scenario, -jobs at a time.
# Usage: run_bench.pl -bench <dir> -repo <MATAFILER4> -prodigal bin [-jobs 6]
#        [-scenarios genome,frag] [-only acc,acc] [-limit N]
use strict;
use warnings;
use Getopt::Long;
use FindBin qw($Bin);

my %o = (jobs => 6, scenarios => 'genome,frag', only => '', limit => 0);
GetOptions(\%o, 'bench=s', 'repo=s', 'prodigal=s', 'jobs=i', 'scenarios=s', 'only=s', 'limit=i', 'dry') or die;
my $B = $o{bench};
my %only = map { $_ => 1 } grep { length } split /,/, $o{only};
open my $fh, '<', "$B/selected.tsv" or die;
my $h = <$fh>; chomp $h; my @h = split /\t/, $h;
my @todo;
while (<$fh>) {
	chomp; my %r; @r{@h} = split /\t/;
	next if %only && !$only{$r{accession}};
	my $truth = "$B/truth/by_genome/$r{gtdb_accession}.tsv";
	unless (-e $truth) { warn "no GTDB truth for $r{accession}, skipped\n"; next }
	for my $s (split /,/, $o{scenarios}) {
		my $out = "$B/runs/$s/$r{accession}";
		next if -e "$out/done";
		push @todo, [$s, \%r, $out, $truth];
	}
}
close $fh;
if ($o{dry}) { print scalar(@todo), " runs to do\n"; exit 0 }
@todo = @todo[0 .. $o{limit} - 1] if $o{limit} && @todo > $o{limit};
print STDERR scalar(@todo), " runs to do\n";
my (%running, $failed, $done);
my $t0 = time;
while (@todo || %running) {
	while (@todo && keys(%running) < $o{jobs}) {
		my ($s, $r, $out, $truth) = @{shift @todo};
		my $pid = fork() // die;
		if (!$pid) {
			exec $^X, "$Bin/bench_genome.pl", -acc => $r->{accession}, -gacc => $r->{gtdb_accession},
				-genome => "$B/genomes/$r->{accession}.fna.gz", -truth => $truth, -out => $out,
				-scenario => $s, -repo => $o{repo}, -cfg => "$B/bench.cfg", -hmmDir => "$B/markerHMMs",
				-prodigal => $o{prodigal};
		}
		$running{$pid} = "$s $r->{accession}";
	}
	my $pid = waitpid(-1, 0);
	last if $pid <= 0;
	my $what = delete $running{$pid};
	if ($?) { $failed++; warn "FAILED: $what\n" } else { $done++ }
	printf STDERR "%d done, %d failed, %d left, %.1f min\n", $done // 0, $failed // 0, scalar(@todo) + keys(%running), (time - $t0) / 60
		if (($done // 0) + ($failed // 0)) % 25 == 0;
}
printf STDERR "finished: %d done, %d failed in %.1f min\n", $done // 0, $failed // 0, (time - $t0) / 60;
