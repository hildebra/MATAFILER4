#!/usr/bin/env perl
# Downloads the test genomes picked by select_genomes.pl: per (domain, phylum) the first
# -perBac / -perAr representatives (in rank order) that download and pass gzip -t; local
# strain genomes are linked. Writes <out>/genomes/<acc>.fna.gz and <out>/selected.tsv.
# Usage: download_genomes.pl -in candidates.tsv -out <dir> [-perBac 2] [-perAr 4] [-jobs 4]
use strict;
use warnings;
use Getopt::Long;
use File::Path qw(make_path);

my ($in, $out) = ('', '');
my ($perBac, $perAr, $jobs) = (2, 4, 4);
GetOptions('in=s' => \$in, 'out=s' => \$out, 'perBac=i' => \$perBac, 'perAr=i' => \$perAr,
	'jobs=i' => \$jobs) or die "bad options\n";
make_path("$out/genomes");

open my $fh, '<', $in or die "$in: $!";
my $head = <$fh>; chomp $head; my @h = split /\t/, $head; my %c; @c{@h} = 0 .. $#h;
my (%groups, @strains);
while (<$fh>) {
	chomp; my @f = split /\t/; my %r; @r{@h} = @f;
	if ($r{set} eq 'strain') { push @strains, \%r; next }
	push @{$groups{"$r{domain}\t$r{phylum}"}}, \%r;
}
close $fh;

my @selected;
for my $s (@strains) {
	my $dest = "$out/genomes/$s->{accession}.fna.gz";
	symlink $s->{source}, $dest unless -e $dest;
	push @selected, $s;
}

# round r: try the r-th candidate of every group that still needs genomes
my %got;
my $maxRank = 0;
for my $g (values %groups) { $maxRank = @$g if @$g > $maxRank }
for my $round (0 .. $maxRank - 1) {
	my @todo;
	for my $k (sort keys %groups) {
		my $need = ($k =~ /^ar53/ ? $perAr : $perBac) - ($got{$k} // 0);
		next if $need <= 0;
		my $r = $groups{$k}[$round] or next;
		push @todo, [$k, $r];
	}
	last unless @todo;
	my %ok = fetch_all(map { $_->[1] } @todo);
	for my $t (@todo) {
		my ($k, $r) = @$t;
		next unless $ok{$r->{accession}};
		$got{$k}++;
		push @selected, $r;
	}
	printf STDERR "round %d: %d tried, %d ok\n", $round + 1, scalar(@todo), scalar(grep { $ok{$_->[1]{accession}} } @todo);
}

open my $o, '>', "$out/selected.tsv" or die;
print {$o} "$head\n";
for my $r (sort { $a->{domain} cmp $b->{domain} || $a->{phylum} cmp $b->{phylum} || $a->{accession} cmp $b->{accession} } @selected) {
	print {$o} join("\t", map { $r->{$_} // '' } @h), "\n";
}
close $o;
my %n; $n{"$_->{domain} $_->{set}"}++ for @selected;
print STDERR "selected: ", join(', ', map { "$_=$n{$_}" } sort keys %n), "\n";

sub fetch_all {
	my @rows = @_;
	my (%ok, %running);
	my @queue = @rows;
	while (@queue || %running) {
		while (@queue && keys(%running) < $jobs) {
			my $r = shift @queue;
			my $dest = "$out/genomes/$r->{accession}.fna.gz";
			if (-s $dest && system('gzip', '-t', $dest) == 0) { $ok{$r->{accession}} = 1; next }
			my $pid = fork() // die "fork: $!";
			if (!$pid) {
				my $rc = system('wget', '-q', '-T', '60', '-t', '3', $r->{source}, '-O', "$dest.part");
				$rc = system('gzip', '-t', "$dest.part") if $rc == 0;
				if ($rc == 0) { rename "$dest.part", $dest; exit 0 }
				unlink "$dest.part"; exit 1;
			}
			$running{$pid} = $r->{accession};
		}
		my $pid = waitpid(-1, 0);
		last if $pid <= 0;
		my $acc = delete $running{$pid};
		$ok{$acc} = 1 if defined($acc) && $? == 0;
	}
	return %ok;
}
