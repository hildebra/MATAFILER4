#!/usr/bin/env perl
# Best hit per sequence from a HMMER --domtblout table (replaces bmn-HMMerBestHit.py, which needed python2
# and kept the wrong hit for every gene but the first).
# Per target sequence (column 1) the line with the highest score in the score column is printed
# (default 14 = domain score; on ties the later line wins); hits below the minimum score are ignored.
# The input does not need to be sorted; output is sorted by sequence name.
#
# -k ko_list (KOfam, geneCat.pl -mode KOfam): each profile (column 4) has its own threshold and score type
# in KOfam's ko_list, as KofamScan applies them. A hit counts when its full-sequence score (column 8,
# score_type "full") or its domain score (column 14, score_type "domain") reaches the threshold of its
# KO; profiles without a threshold in ko_list ("-") never count, and -c/-s are not used. The best hit
# of a sequence is the one whose score is highest relative to its KO's threshold.
use strict;
use warnings;
use Getopt::Long;

my $usage = "Usage: $0 [-c score_column (default 14)] [-s min_score (default 25)] [-k ko_list] <domtblout>\n";
my ($col, $minScore, $koList) = (14, 25, '');
GetOptions("c|column=i" => \$col, "s|minscore=f" => \$minScore, "k|kolist=s" => \$koList) or die $usage;
die $usage unless @ARGV == 1;
die "-c must be at least 1\n" if $col < 1;
my $in = $ARGV[0];
my $number = qr/^[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?$/;

# ko_list: knum, threshold, score_type (full|domain), ... with a header line; "-": no threshold
my %threshold;
if ($koList ne '') {
	open my $ko, '<', $koList or die "KOfam ko_list not found or unreadable: $koList\n";
	while (my $line = <$ko>) {
		my ($knum, $thr, $type) = split /\t/, $line;
		next unless defined $type && $thr =~ $number && $thr > 0 && $type =~ /^(?:full|domain)$/;
		$threshold{$knum} = [$thr, $type eq 'full' ? 8 : 14];
	}
	close $ko;
	die "No KO with a threshold in $koList\n" unless %threshold;
}

open my $fh, '<', $in or die "HMM output file not found or unreadable: $in\n";
my (%best, %bestScore);
while (my $line = <$fh>) {
	next if $line =~ /^#/ || $line !~ /\S/;
	$line .= "\n" unless $line =~ /\n\z/;
	my @f = split ' ', $line;
	my ($score, $column);
	if (%threshold) {
		die "Line $. of $in has " . scalar(@f) . " columns, a --domtblout line has at least 22\n" if @f < 22;
		my $ko = $threshold{$f[3]} or next;
		$column = $ko->[1];
		$score = $f[$column - 1];
	} else {
		die "Line $. of $in has " . scalar(@f) . " columns, score column $col is missing\n" if @f < $col;
		$column = $col;
		$score = $f[$col - 1];
	}
	die "Non-numeric score '$score' in line $. of $in\n" unless $score =~ $number;
	if (%threshold) {
		my $thr = $threshold{$f[3]}[0];
		next if $score < $thr;
		$score /= $thr;
	} else {
		next if $score < $minScore;
	}
	my $seq = $f[0];
	if (!exists $bestScore{$seq} || $score >= $bestScore{$seq}) {
		$best{$seq} = $line;
		$bestScore{$seq} = $score;
	}
}
close $fh or die "Cannot close $in: $!\n";
print $best{$_} for sort keys %best;
