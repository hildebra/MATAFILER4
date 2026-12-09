#!/usr/bin/env perl
# Explains the FN_nohit misses of score.pl: the protein at the GTDB marker locus got no hit
# above the model's cutoff. For each one: is our protein the same sequence GTDB used
# (prodigal agreement), and what do sequence and best domain score against the marker HMM
# (without cutoffs) look like next to the cutoffs (Pfam GA, TIGRFAM NC)?
# Usage: diag_fn.pl -bench <dir> -scen genome -hmmsearch bin [-errors file]
use strict;
use warnings;
use Getopt::Long;
use File::Temp qw(tempdir);

my %o = (scen => 'genome');
GetOptions(\%o, 'bench=s', 'scen=s', 'hmmsearch=s', 'errors=s') or die;
my $B = $o{bench};
$o{errors} //= "$B/score/errors_$o{scen}.tsv";
my $tmp = tempdir(CLEANUP => 1);

my %cut; # marker => [seq, dom]
for my $f (glob("$B/markerHMMs/pfam/*.hmm"), glob("$B/markerHMMs/tigrfam/*.HMM")) {
	my ($m) = $f =~ m{/([^/]+)\.(?:hmm|HMM)$};
	open my $h, '<', $f or die;
	while (<$h>) {
		last if /^HMM\s/;
		if ($m =~ /^PF/ && /^GA\s+(\S+)\s+(\S+?);?$/) { $cut{$m} = [$1, $2] }
		if ($m =~ /^TIGR/ && /^NC\s+(\S+)\s+(\S+?);?$/) { $cut{$m} = [$1, $2] }
	}
	close $h;
}

open my $e, '<', $o{errors} or die "$o{errors}: $!";
<$e>;
my @rows;
while (<$e>) { chomp; my @f = split /\t/; push @rows, \@f if $f[3] eq 'FN_nohit' }
close $e;
print join("\t", qw(accession phylum marker gene same_as_gtdb seq_score dom_score seq_cut dom_cut verdict)), "\n";
my %verdicts;
for my $r (@rows) {
	my ($acc, $ph, $m, undef, $genes) = @$r;
	my $run = "$B/runs/$o{scen}/$acc";
	my %want = map { $_ => 1 } split /,/, $genes;
	my %md5;
	open my $g, '<', "$run/genes.tsv" or die; <$g>;
	while (<$g>) { my @f = split /\t/; chomp $f[-1]; $md5{$f[0]} = $f[7] if $want{$f[0]} }
	close $g;
	my %truthMd5;
	open my $t, '<', "$run/truth_loci.tsv" or die; <$t>;
	while (<$t>) { chomp; my @f = split /\t/; $truthMd5{$f[6]} = 1 if $f[0] eq $m }
	close $t;
	my $faa = "$tmp/q.faa";
	open my $in, '<', "$run/proteins.shrtHD.faa" or die;
	open my $out, '>', $faa or die;
	my $keep = 0;
	while (<$in>) { $keep = $want{$1} if /^>(\S+)/; print {$out} $_ if $keep }
	close $in; close $out;
	my ($hmm) = grep { -e $_ } ("$B/markerHMMs/pfam/$m.hmm", "$B/markerHMMs/tigrfam/$m.HMM");
	system($o{hmmsearch}, '--noali', '-T', '-1000', '--domT', '-1000', '--tblout', "$tmp/t.tbl",
		'--domtblout', "$tmp/d.tbl", '-o', '/dev/null', $hmm, $faa) == 0 or die "hmmsearch\n";
	my (%seq, %dom);
	open my $tb, '<', "$tmp/t.tbl" or die;
	while (<$tb>) { next if /^#/; my @f = split ' '; $seq{$f[0]} = $f[5] }
	close $tb;
	open my $db, '<', "$tmp/d.tbl" or die;
	while (<$db>) { next if /^#/; my @f = split ' '; $dom{$f[0]} = $f[13] if !defined($dom{$f[0]}) || $f[13] > $dom{$f[0]} }
	close $db;
	for my $gene (sort keys %want) {
		my $same = $truthMd5{$md5{$gene} // ''} ? 'yes' : 'no';
		my ($s, $d) = ($seq{$gene} // 'none', $dom{$gene} // 'none');
		my ($sc, $dc) = @{$cut{$m} // ['NA', 'NA']};
		my $v = $s eq 'none' ? 'no alignment'
			: $s < $sc ? 'sequence score below cutoff'
			: $d < $dc ? 'domain score below cutoff'
			: 'above both cutoffs?';
		$v = "$v (different protein than GTDB's)" if $same eq 'no';
		$verdicts{$v}++;
		print join("\t", $acc, $ph, $m, $gene, $same, $s, $d, $sc, $dc, $v), "\n";
	}
}
print STDERR "$_: $verdicts{$_}\n" for sort { $verdicts{$b} <=> $verdicts{$a} } keys %verdicts;
