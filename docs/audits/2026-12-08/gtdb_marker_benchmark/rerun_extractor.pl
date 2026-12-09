#!/usr/bin/env perl
# Runs secScripts/assemblies/gtdbMarkers.pl again on the proteins of finished benchmark
# runs (runs/<scenario>/<acc>/proteins.shrtHD.faa), into runs/<scenario>/<acc>/<table>/,
# e.g. to score a new extractor version with score.pl -table <table>. Runs -jobs at a
# time, in batches of -batch; with -lock, each batch holds that lock (flock), so other
# CPU-heavy jobs on the machine can take turns between batches. Finished runs (with
# <table>/marker_genes.sto) are skipped, so the script can be restarted.
# Usage: rerun_extractor.pl -bench <dir> -repo <MATAFILER4> -hmmDir <dir> -table <name>
#        [-scenarios genome,frag] [-jobs 6] [-batch 60] [-lock file]
use strict;
use warnings;
use Getopt::Long;
use Fcntl qw(:flock);

my %o = (scenarios => 'genome,frag', jobs => 6, batch => 60, lock => '');
GetOptions(\%o, 'bench=s', 'repo=s', 'hmmDir=s', 'table=s', 'scenarios=s', 'jobs=i', 'batch=i', 'lock=s') or die;
for (qw(bench repo hmmDir table)) { die "-$_ needed\n" unless defined $o{$_} }
my $B = $o{bench};

my @todo;
for my $s (split /,/, $o{scenarios}) {
	for my $run (sort grep { -e "$_/done" } glob("$B/runs/$s/*")) {
		push @todo, $run unless -e "$run/$o{table}/marker_genes.sto";
	}
}
print STDERR scalar(@todo), " runs to do\n";
my ($done, $failed, $t0) = (0, 0, time);
while (@todo) {
	my @batch = splice(@todo, 0, $o{batch});
	my $lk;
	if (length $o{lock}) {
		open $lk, '>>', $o{lock} or die "Cannot open $o{lock}: $!\n";
		flock($lk, LOCK_EX) or die "Cannot lock $o{lock}: $!\n";
	}
	my %running;
	while (@batch || %running) {
		while (@batch && keys(%running) < $o{jobs}) {
			my $run = shift @batch;
			my $pid = fork() // die "Cannot fork: $!\n";
			if (!$pid) {
				open STDOUT, '>', "$run/$o{table}.log" or die;
				open STDERR, '>&', \*STDOUT or die;
				exec $^X, "-I$o{repo}", "-MMods::IO_Tamoc_progs=setConfigFile", '-e',
					'my $c = shift; { local *STDOUT; open STDOUT, ">", "/dev/null"; setConfigFile($c) } $0 = shift; do $0; die $@ if $@;',
					"$B/bench.cfg", "$o{repo}/secScripts/assemblies/gtdbMarkers.pl",
					'-aa', "$run/proteins.shrtHD.faa", '-o', "$run/$o{table}", '-threads', 1, '-tmp', $run,
					'-hmmDir', $o{hmmDir};
			}
			$running{$pid} = $run;
		}
		my $pid = waitpid(-1, 0);
		last if $pid <= 0;
		my $run = delete $running{$pid};
		if ($?) { $failed++; warn "FAILED: $run (see $run/$o{table}.log)\n" } else { $done++ }
	}
	close $lk if $lk; # releases the lock between batches
	printf STDERR "%d done, %d failed, %d left, %.1f min\n", $done, $failed, scalar(@todo), (time - $t0) / 60;
}
printf STDERR "finished: %d done, %d failed in %.1f min\n", $done, $failed, (time - $t0) / 60;
