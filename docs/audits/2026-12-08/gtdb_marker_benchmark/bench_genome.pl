#!/usr/bin/env perl
# One genome, one scenario of the GTDB marker benchmark:
#   genome: prodigal -p single on the genome (table 11, or 4 by GTDB-Tk's coding density rule)
#   frag:   the genome shredded into assembly-like contigs (log-normal lengths, median
#           -fragMedian bp, sigma -fragSigma, >= -fragMin bp), prodigal -p meta as MATAFILER4 does
# then secScripts/assemblies/gtdbMarkers.pl on the proteins (short headers, as in MATAFILER4),
# and the GTDB truth genes located in the genome by exact nucleotide match.
# Writes into <out>: genes.tsv (gene contig start end strand partial aa_len aa_md5),
# GTDBmg/marker_genes_meta.tsv + marker_genes.sto, truth_loci.tsv, info.tsv, done.
# Usage: bench_genome.pl -acc A -gacc RS_A -genome g.fna.gz -truth truth.tsv -out dir
#        -scenario genome|frag -repo <MATAFILER4> -cfg bench.cfg -hmmDir dir -prodigal bin
use strict;
use warnings;
use Getopt::Long;
use File::Path qw(make_path remove_tree);
use Digest::MD5 qw(md5_hex);
use List::Util qw(sum0);

my %o = (fragMedian => 5000, fragSigma => 1.0, fragMin => 1000, fragMax => 200000);
GetOptions(\%o, 'acc=s', 'gacc=s', 'genome=s', 'truth=s', 'out=s', 'scenario=s', 'repo=s',
	'cfg=s', 'hmmDir=s', 'prodigal=s', 'fragMedian=i', 'fragSigma=f', 'fragMin=i', 'fragMax=i')
	or die "bad options\n";
for (qw(acc genome truth out scenario repo cfg hmmDir prodigal)) { die "-$_ needed\n" unless defined $o{$_} }
my $out = $o{out};
remove_tree($out) if -d $out;
make_path($out);

# ---- genome
my (@ctg, %seq);
{
	open my $fh, '-|', 'zcat', '-f', $o{genome} or die "$o{genome}: $!";
	my $cur;
	while (<$fh>) {
		chomp;
		if (/^>(\S+)/) { $cur = $1; push @ctg, $cur; $seq{$cur} = ''; next }
		s/\s+//g; $seq{$cur} .= uc $_;
	}
	close $fh;
}
my $gsize = sum0(map { length $seq{$_} } @ctg);

# ---- input for prodigal: whole contigs, or fragments with their offsets
my (@pieces); # [name, contig, offset, seq]
my $fasta = "$out/input.fna";
if ($o{scenario} eq 'genome') {
	@pieces = map { ["c$_", $ctg[$_ - 1], 0] } 1 .. @ctg;
} elsif ($o{scenario} eq 'frag') {
	srand(hex(substr(md5_hex($o{acc}), 0, 8)));
	my $n = 0;
	for my $c (@ctg) {
		my $len = length $seq{$c};
		my $pos = 0;
		while ($pos < $len) {
			my $z = sqrt(-2 * log(1 - rand())) * cos(6.283185307179586 * rand());
			my $l = int(exp(log($o{fragMedian}) + $o{fragSigma} * $z));
			$l = $o{fragMin} if $l < $o{fragMin};
			$l = $o{fragMax} if $l > $o{fragMax};
			$l = $len - $pos if $pos + $l > $len;
			push @pieces, ["f" . ++$n, $c, $pos, $l] if $l >= $o{fragMin};
			$pos += $l;
		}
	}
} else { die "unknown scenario $o{scenario}\n" }
{
	open my $fh, '>', $fasta or die;
	for my $p (@pieces) {
		my $s = defined($p->[3]) ? substr($seq{$p->[1]}, $p->[2], $p->[3]) : $seq{$p->[1]};
		$p->[3] = length $s;
		print {$fh} ">$p->[0]\n";
		print {$fh} substr($s, $_ * 80, 80), "\n" for 0 .. int((length($s) - 1) / 80);
	}
	close $fh or die;
}
my %piece = map { $_->[0] => $_ } @pieces;
my $inSize = sum0(map { $_->[3] } @pieces);

# ---- gene prediction
my ($table, $genes);
if ($o{scenario} eq 'genome') {
	$genes = prodigal('single', 11);
	$table = 11;
	my $cd11 = density($genes);
	if ($cd11 < 0.7) {
		my $g4 = prodigal('single', 4);
		if (density($g4) - $cd11 > 0.05) { $genes = $g4; $table = 4 }
	}
} else {
	$genes = prodigal('meta', 11);
	$table = 'meta';
}
# proteins with short headers, as MATAF4.pl writes proteins.shrtHD.faa
my $faa = "$out/proteins.shrtHD.faa";
{
	open my $in, '<', "$genes.faa" or die;
	open my $o2, '>', $faa or die;
	open my $gt, '>', "$out/genes.tsv" or die;
	print {$gt} join("\t", qw(gene contig start end strand partial aa_len aa_md5)), "\n";
	my ($id, $hdr, $aa) = ('', '', '');
	my $flush = sub {
		return unless length $id;
		my ($start, $end, $strand) = $hdr =~ /# (\d+) # (\d+) # (-?1) #/ or die "odd header $hdr\n";
		my ($partial) = $hdr =~ /partial=(\d\d)/;
		my ($pname) = $id =~ /^(.+)_\d+$/;
		my $p = $piece{$pname} or die "no piece for $id\n";
		(my $clean = $aa) =~ s/\*$//;
		print {$gt} join("\t", $id, $p->[1], $start + $p->[2], $end + $p->[2], $strand > 0 ? '+' : '-',
			$partial // '', length($clean), md5_hex($clean)), "\n";
	};
	while (<$in>) {
		if (/^>(\S+)(.*)/) { $flush->(); ($id, $hdr, $aa) = ($1, $2, ''); print {$o2} ">$id\n"; next }
		print {$o2} $_; chomp; $aa .= $_;
	}
	$flush->();
	close $o2 or die; close $gt or die;
}
unlink glob("$out/prod.*");

# ---- the marker extractor under test
my @cmd = ($^X, "-I$o{repo}", "-MMods::IO_Tamoc_progs=setConfigFile",
	'-e', 'my $c = shift; { local *STDOUT; open STDOUT, ">", "/dev/null"; setConfigFile($c) } $0 = shift; do $0; die $@ if $@;',
	$o{cfg}, "$o{repo}/secScripts/assemblies/gtdbMarkers.pl",
	'-aa', $faa, '-o', "$out/GTDBmg", '-threads', 1, '-tmp', $out, '-hmmDir', $o{hmmDir});
my $t0 = time;
system(join(' ', map { "'$_'" } @cmd) . " > '$out/gtdbMarkers.log' 2>&1") == 0
	or die "gtdbMarkers.pl failed for $o{acc} $o{scenario}, see $out/gtdbMarkers.log\n";
my $tMarkers = time - $t0;

# ---- truth loci: exact matches of GTDB's marker gene nucleotides in the genome
my %rc;
open my $tl, '>', "$out/truth_loci.tsv" or die;
print {$tl} join("\t", qw(marker contig start end strand n_loci aa_md5)), "\n";
my ($nTruth, $nUnplaced) = (0, 0);
open my $tf, '<', $o{truth} or die "$o{truth}: $!";
while (<$tf>) {
	chomp;
	my ($marker, $nt, $aa) = split /\t/;
	$nTruth++;
	$nt = uc $nt;
	(my $aaC = $aa // '') =~ s/\*$//;
	my @loci;
	for my $c (@ctg) {
		my $s = $seq{$c};
		my $pos = -1;
		while (($pos = index($s, $nt, $pos + 1)) >= 0) { push @loci, [$c, $pos + 1, $pos + length($nt), '+'] }
		$rc{$c} //= do { (my $r = reverse $s) =~ tr/ACGT/TGCA/; $r };
		$pos = -1;
		while (($pos = index($rc{$c}, $nt, $pos + 1)) >= 0) {
			my $L = length $s;
			push @loci, [$c, $L - $pos - length($nt) + 1, $L - $pos, '-'];
		}
	}
	if (!@loci) { $nUnplaced++; print {$tl} join("\t", $marker, '', '', '', '', 0, md5_hex($aaC)), "\n"; next }
	print {$tl} join("\t", $marker, @$_, scalar(@loci), md5_hex($aaC)), "\n" for @loci;
}
close $tf;
close $tl or die;

open my $inf, '>', "$out/info.tsv" or die;
print {$inf} "acc\t$o{acc}\nscenario\t$o{scenario}\ngenome_size\t$gsize\ncontigs\t" . scalar(@ctg)
	. "\npieces\t" . scalar(@pieces) . "\ninput_bp\t$inSize\ntable\t$table\ntruth_genes\t$nTruth"
	. "\ntruth_unplaced\t$nUnplaced\nmarker_seconds\t$tMarkers\n";
close $inf or die;
unlink $fasta;
open my $d, '>', "$out/done" or die; close $d;

sub prodigal {
	my ($mode, $tt) = @_;
	my $pre = "$out/prod.$mode.$tt";
	my @c = ($o{prodigal}, '-q', '-p', $mode, '-i', $fasta, '-a', "$pre.faa", '-o', "$pre.gff", '-f', 'gff');
	push @c, '-g', $tt if $mode eq 'single';
	system(@c) == 0 or die "prodigal failed for $o{acc}: @c\n";
	return $pre;
}

sub density {
	my ($pre) = @_;
	my $cod = 0;
	open my $g, '<', "$pre.gff" or die;
	while (<$g>) { next if /^#/; my @f = split /\t/; $cod += $f[4] - $f[3] + 1 if @f > 4 }
	close $g;
	return $inSize ? $cod / $inSize : 0;
}
