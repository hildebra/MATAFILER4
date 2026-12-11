use strict;
use warnings;
no warnings qw(once redefine);
use Test::More;
use File::Temp qw(tempdir);
use File::Path qw(make_path);
use FindBin qw($Bin);
use lib "$Bin/..", "$Bin/lib";
use Mods::SNP ();

# The short-read chunk command of the consensus SNP job (Mods::SNP::pileupcall, -SNPcaller MPI), run with a real
# bcftools on a small BAM: since 4.2.34 it calls with the multi-allelic caller (call -m -A) and removes records
# without any ALT (view -e 'ALT="."'), so minor alleles and ties reach vcf2fna, which writes them as N.
# strain_within.pl's -minAltReads 2 keeps a single-read error from doing so.
# Runs with samtools and bcftools on PATH (e.g. the MF4 environment active) or in MF4_MAPPER_BIN.
sub find_tool {
	my ($name) = @_;
	for my $dir (grep { defined && length } $ENV{MF4_MAPPER_BIN}, split /:/, $ENV{PATH} // '') {
		return "$dir/$name" if -f "$dir/$name" && -x _;
	}
	return;
}
my $samtools = find_tool('samtools');
my $bcftools = find_tool('bcftools');
plan skip_all => 'samtools and bcftools are not installed (activate MF4 or set MF4_MAPPER_BIN)'
	unless $samtools && $bcftools;

my $root = tempdir(CLEANUP => 1);
sub write_file {
	my ($file, $text) = @_;
	open my $fh, '>', $file or die "$file: $!";
	print {$fh} $text;
	close $fh;
}
sub run_out { my $out = `@_`; die "failed: @_\n" if $?; return $out }

# 400 bp reference; five groups of ten 50 bp reads, each with one test site at read offset 24:
#   pos  25: 1 of 10 reads ALT (a single-read error)      pos 100: 2 of 10 ALT (a minor allele)
#   pos 200: 9 of 10 ALT (a major SNP)                     pos 300: all REF
#   pos 350: 5 of 10 ALT (a tie: no read majority)
srand(11);
my $ref = join '', map { (qw(A C G T))[int rand 4] } 1 .. 400;
my %altBase;
make_path("$root/q");
write_file("$root/ref.fa", ">c1\n$ref\n");
run_out("$samtools faidx $root/ref.fa");
my $sam = "\@HD\tVN:1.6\tSO:coordinate\n\@SQ\tSN:c1\tLN:400\n";
for my $site ([25, 1], [100, 2], [200, 9], [300, 0], [350, 5]) {
	my ($pos, $altReads) = @$site;
	my $start = $pos - 24;
	my $alt = substr($ref, $pos - 1, 1) eq 'A' ? 'C' : 'A';
	$altBase{$pos} = $alt;
	for my $i (1 .. 10) {
		my $seq = substr($ref, $start - 1, 50);
		substr($seq, 24, 1) = $alt if $i <= $altReads;
		$sam .= join("\t", "r${pos}_$i", 0, 'c1', $start, 60, '50M', '*', 0, 0, $seq, 'I' x 50) . "\n";
	}
}
write_file("$root/in.sam", $sam);
run_out("$samtools view -b -o $root/in.bam $root/in.sam");
run_out("$samtools index $root/in.bam");

sub chunk_command {
	my ($seqTech, $out) = @_;
	local *Mods::SNP::getProgPaths = sub { return $_[0] eq 'bcftools' ? $bcftools : $_[0] };
	my (undef, $chunks, $command) = Mods::SNP::pileupcall(
		["$root/in.bam"], '', {
			assembly => "$root/ref.fa", nodeTmpD => $root, smpl => 'S1',
			qsubDir => "$root/q/", runLocal => 1, JNUM => 1,
			SNPcaller => 'MPI', overwrite => 0, deferRegionPlanning => 0,
			SeqTech => $seqTech, run2ctg => 1, rdep => '', normIndels => 1,
		}, {}, $root, $out, 1, ["c1\t0\t400\n"], 1,
	);
	return ($chunks->[0], $command);
}

# the region planner writes each chunk's BED at job time; the chunk removes it when it succeeded
sub run_chunk {
	my ($seqTech, $out) = @_;
	my ($vcf, $command) = chunk_command($seqTech, $out);
	write_file("$root/q/S1.0.bed", "c1\t0\t400\n");
	write_file("$root/$seqTech.sh", "set -e\n$command");
	is(system('bash', "$root/$seqTech.sh"), 0, "$seqTech chunk command runs");
	ok(-s $vcf && -s "$vcf.csi", "$seqTech chunk VCF is written and indexed");
	ok(!-e "$root/q/S1.0.bed", "$seqTech chunk removes its BED file");
	my %records;
	for my $line (split /\n/, run_out("$bcftools query -f '%POS\\t%ALT\\t[%GT]\\n' $vcf")) {
		my ($pos, $alt, $gt) = split /\t/, $line;
		$records{$pos} = { alt => $alt, gt => $gt };
	}
	return ($vcf, \%records);
}

my ($vcf, $records) = run_chunk('ill', "$root/short");
is_deeply([sort { $a <=> $b } keys %$records], [25, 100, 200, 350],
	'short reads: every site with an ALT is kept, sites with only REF reads are removed');
is($records->{$_}{alt}, $altBase{$_}, "short reads: position $_ holds the reads' ALT") for 25, 100, 200, 350;
is($records->{100}{gt}, '0', 'short reads: a minor allele is kept with genotype REF');
is($records->{200}{gt}, '1', 'short reads: a major SNP has genotype ALT');
ok(!grep({ $_->{alt} eq '.' || $_->{alt} =~ /<\*>/ } values %$records), 'short reads: no record without a real ALT');

my (undef, $longRecords) = run_chunk('ONT', "$root/long");
ok(exists $longRecords->{200}, 'long reads: the major SNP is called');
ok(!exists $longRecords->{100} && !exists $longRecords->{25},
	'long reads: the consensus caller with --variants-only reports no minor allele');

# vcf2fna (the one in bin/, 0.45 or later) writes the consensus: minor allele and tie N, the major SNP its ALT,
# REF sites the reference; with -minAltReads 2 (strain_within.pl) a single-read ALT stays REF
my $vcf2fna = "$Bin/../bin/vcf2fna";
SKIP: {
	my ($version) = (`$vcf2fna -v 2>/dev/null` // '') =~ /vcf2fna v(\d+\.\d+)/;
	skip 'bin/vcf2fna 0.45 or later does not run here', 5 unless defined $version && $version >= 0.45;
	run_out("$samtools depth -aa $root/in.bam | $^X $Bin/../helpers/samcovToBedGraph.pl > $root/depth.bed");
	write_file("$root/genes.gff", "##gff-version 3\n");
	my $consensus = sub {
		my ($extra) = @_;
		run_out("$vcf2fna -seqPlatform ill -t 1 -minCallDepth 2$extra -minCallQual 20 -ref $root/ref.fa"
			." -inVCF $vcf -depthF $root/depth.bed -gff $root/genes.gff -oCtg $root/cons.fna > $root/cons.log 2>&1");
		my ($seq) = run_out("cat $root/cons.fna") =~ /^>[^\n]*\n(.*)\z/s;
		$seq =~ s/\s+//g;
		return { map { $_ => substr($seq, $_ - 1, 1) } 25, 100, 200, 300, 350 };
	};
	my $base = $consensus->(' -minAltReads 2');
	is($base->{100}, 'N', 'vcf2fna: a minor allele (2 of 10 reads) is N');
	is($base->{350}, 'N', 'vcf2fna: a site without a read majority is N');
	is($base->{200}, $altBase{200}, 'vcf2fna: a major SNP is written as its ALT');
	is($base->{300}, substr($ref, 299, 1), 'vcf2fna: a site with only REF reads keeps the reference');
	# (without it, whether the single read passes depends on the file's ALT-quality baseline)
	is($base->{25}, substr($ref, 24, 1), 'vcf2fna -minAltReads 2: a single-read ALT keeps the reference');
}

done_testing();
