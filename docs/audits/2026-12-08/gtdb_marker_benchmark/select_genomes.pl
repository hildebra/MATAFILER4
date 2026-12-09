#!/usr/bin/env perl
# Picks the held-out test genomes for the GTDB marker benchmark from GTDB metadata.
#   reps:    per phylum, a random order of species representatives (seeded); the
#            downloader takes the first -perBac (bacteria) / -perAr (archaea) that download.
#   strains: the local genomes listed in a strains.tsv (accession, file columns).
# Output (tab): accession  gtdb_accession  domain  phylum  taxonomy  set  rank  url_or_file
#               genome_size  contig_count  ncbi_translation_table  checkm2_completeness
# Usage: select_genomes.pl -gtdb <GTDB release dir> [-strains strains.tsv -strainDir dir]
#        [-candidates 6] [-seed 42] > genomes.tsv
use strict;
use warnings;
use Getopt::Long;
use List::Util qw(shuffle);

my ($gtdb, $strains, $strainDir) = ('', '', '');
my ($cand, $seed, $onlyPhylum, $setName, $exclude) = (6, 42, '', 'rep', '');
GetOptions('gtdb=s' => \$gtdb, 'strains=s' => \$strains, 'strainDir=s' => \$strainDir,
	'candidates=i' => \$cand, 'seed=i' => \$seed, 'phylum=s' => \$onlyPhylum, 'set=s' => \$setName,
	'exclude=s' => \$exclude) or die "bad options\n";
# -phylum P -set S: only representatives of phylum P, labelled S; -exclude: a genomes table
# whose accessions are not picked again
my %excluded;
if ($exclude) { open my $x, '<', $exclude or die; while (<$x>) { $excluded{(split /\t/)[0]} = 1 } close $x }
die "-gtdb needed\n" unless $gtdb;

my %wantStrain;
if ($strains) {
	open my $fh, '<', $strains or die "$strains: $!";
	my $h = <$fh>; chomp $h; my @h = split /\t/, $h; my %c; @c{@h} = 0 .. $#h;
	while (<$fh>) {
		chomp; my @f = split /\t/;
		my $file = "$strainDir/$f[$c{file}]";
		next unless -s $file;
		$wantStrain{$f[$c{accession}]} = $file;
	}
}

my %byPhylum; # domain => phylum => [rows]
my @strainRows;
for my $d (qw(bac120 ar53)) {
	my $f = (glob("$gtdb/${d}_metadata_r*.tsv.gz"))[0] or die "no $d metadata in $gtdb\n";
	open my $fh, '-|', 'zcat', $f or die;
	my $h = <$fh>; chomp $h; my @h = split /\t/, $h; my %c; @c{@h} = 0 .. $#h;
	while (<$fh>) {
		chomp; my @f = split /\t/;
		my $gacc = $f[$c{accession}];
		(my $acc = $gacc) =~ s/^(?:RS|GB)_//;
		my $tax = $f[$c{gtdb_taxonomy}];
		my ($p) = $tax =~ /p__([^;]*)/;
		my %r = (acc => $acc, gacc => $gacc, domain => $d, phylum => $p, tax => $tax,
			size => $f[$c{genome_size}], contigs => $f[$c{contig_count}],
			tt => $f[$c{ncbi_translation_table}], compl => $f[$c{checkm2_completeness}],
			asm => $f[$c{ncbi_assembly_name}]);
		if (exists $wantStrain{$acc}) {
			push @strainRows, {%r, set => 'strain', rank => 0, src => $wantStrain{$acc}};
		}
		next unless $f[$c{gtdb_representative}] eq 't';
		next if $excluded{$acc} || (length($onlyPhylum) && $p ne $onlyPhylum);
		next if exists $wantStrain{$acc};
		next if !defined($r{asm}) || $r{asm} eq '' || $r{asm} eq 'none';
		push @{$byPhylum{$d}{$p}}, \%r;
	}
}

srand($seed);
print join("\t", qw(accession gtdb_accession domain phylum taxonomy set rank source genome_size
	contig_count ncbi_translation_table checkm2_completeness)), "\n";
for my $d (sort keys %byPhylum) {
	for my $p (sort keys %{$byPhylum{$d}}) {
		my @rows = sort { $a->{acc} cmp $b->{acc} } @{$byPhylum{$d}{$p}};
		my @pick = (shuffle(@rows))[0 .. ($#rows < $cand - 1 ? $#rows : $cand - 1)];
		my $rank = 0;
		for my $r (@pick) {
			$rank++;
			out({%{$r}, set => $setName, rank => $rank, src => ncbi_url($r->{acc}, $r->{asm})});
		}
	}
}
out($_) for sort { $a->{acc} cmp $b->{acc} } @strainRows;
my %seen = map { $_->{acc} => 1 } @strainRows;
warn "strain genome not in GTDB metadata: $_\n" for grep { !$seen{$_} } sort keys %wantStrain;

sub out {
	my ($r) = @_;
	print join("\t", map { defined($_) ? $_ : '' } @{$r}{qw(acc gacc domain phylum tax set rank src size contigs tt compl)}), "\n";
}

# NCBI FTP path: genomes/all/GCx/ddd/ddd/ddd/<acc>_<asm>/<acc>_<asm>_genomic.fna.gz,
# with every character of the assembly name outside [A-Za-z0-9._-] replaced by '_'.
sub ncbi_url {
	my ($acc, $asm) = @_;
	(my $a = $asm) =~ s/[^A-Za-z0-9._-]/_/g;
	my ($pre, $num) = $acc =~ /^(GC[AF])_(\d{9})\.\d+$/ or die "odd accession $acc\n";
	my $dir = join('/', $pre, substr($num, 0, 3), substr($num, 3, 3), substr($num, 6, 3), "${acc}_$a");
	return "https://ftp.ncbi.nlm.nih.gov/genomes/all/$dir/${acc}_${a}_genomic.fna.gz";
}
