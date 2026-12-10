use strict;
use warnings;

# Consensus SNP job (Mods::SNP::SNPconsensus_vcf) as MATAFILER 4.2.27 writes it:
#  - discarded alignments of a CRAM (QCFAIL, 0x200) that pass -SNPreadmitFilter are taken back for the calls,
#    and the calls get their own depth file beside the VCF (allSNP.<caller>.depth.gz);
#  - a VCF keeps the depth file it was called with on a rerun;
#  - vcf2fna gets at least -minCallDepth 1, so positions without reads are N;
#  - mpileup filters reads at MAPQ 20 (as bamFilter.pl and vcf2fna) and bases at Q13, and counts reads whose
#    mate was filtered (--count-orphans), as the depth file does;
#  - short reads are called without BAQ (-B, since 4.2.28);
#  - the completion stone records the SNP caller version of the calls (since 4.2.29);
#  - only the discarded alignments go through bamFilter.pl; the retained ones are merged back (since 4.2.30).
# t/snp_readmit_pipe.t runs these commands with a real samtools.

use File::Path qw(make_path);
use File::Spec;
use File::Temp qw(tempdir);
use FindBin qw($Bin);
use Test::More;

use lib File::Spec->catdir($Bin, '..');
use Mods::SNP ();

my $root = tempdir(CLEANUP => 1);
$root =~ s{\\}{/}g;

my @submitted;
{
	no warnings qw(redefine prototype);
	*Mods::SNP::getProgPaths = sub { return $_[0] };
	*Mods::SNP::qsubSystem = sub { push @submitted, $_[1]; return ('JOB1', '') };
	*Mods::SNP::bgzfCmd = sub { return "bgzip -@ $_[0]" };
	*Mods::SNP::mappingRetainedBytes = sub { return 1024 * 1024 };
}

sub touch {
	my ($file, $text) = @_;
	(my $dir = $file) =~ s{/[^/]+$}{};
	make_path($dir) unless -d $dir;
	open my $fh, '>', $file or die "$file: $!";
	print {$fh} $text // "x\n";
	close $fh;
}

my $map = "$root/S1/mapping";
touch("$root/assembly/contigs.fna", ">c1\nACGT\n");
touch("$root/assembly/contigs.fna.fai", "c1\t4\t4\t4\t5\n");
touch("$root/assembly/genes.gff");
touch("$map/S1-smd.cram");
touch("$map/S1-smd.cram.crai");
touch("$map/S1-smd.bam.coverage.gz");

sub consensus_job {
	my (%over) = @_;
	my $snpDir = $over{snpDir} // "$root/S1/SNP";
	make_path($snpDir) unless -d $snpDir;
	my %snp = (
		assembly => "$root/assembly/contigs.fna", nodeTmpD => "$root/tmp", smpl => 'S1',
		qsubDir => "$root/S1/LOGandSUB/", scratch => "$root/tmp/SNP/", bamcram => 'cram',
		bpSplit => 1e6, maxCores => 4, SNPcaller => 'MPI', ofas => "$snpDir/contig.SNPc.MPI.fna",
		QSHR => {}, runLocal => 1, JNUM => 1, MAR => ["$map/S1-smd.cram"], hasPrimaryRds => 1,
		vcfFile => "$snpDir/allSNP.MPI.vcf", gffFile => "$root/assembly/genes.gff",
		SeqTech => 'ill', minDepth => 0, minCallQual => 20, saveVCF => 1,
		STOconSNP => "$snpDir/cons.norm.stone", readmitFilter => '0.10 0.75 20 3',
		%over,
	);
	delete $snp{snpDir};
	@submitted = ();
	Mods::SNP::SNPconsensus_vcf(\%snp);
	is(scalar(@submitted), 1, 'one consensus job') or return '';
	return $submitted[0];
}

my $snpDir = "$root/S1/SNP";
my $consDepth = "$snpDir/allSNP.MPI.depth.gz";
my $cmd = consensus_job();
like($cmd, qr{^samtools view -h -@ \d+ -T \Q$root\E/assembly/contigs\.fna -f 0x200 -F 0x400 \Q$map\E/S1-smd\.cram \| bamFilter_scr --readmit 0\.10 0\.75 20 3 2> \S+ \| samtools view -1 -@ \d+ -o (\S+retained\.cram)\.readmitted\.bam -$}m,
	'only the discarded alignments, without duplicates, go through bamFilter.pl');
my ($scratch) = $cmd =~ /-o (\S+retained\.cram)\.readmitted\.bam -$/m;
like($cmd, qr{^samtools view -u -@ \d+ -T \S+ -F 0x600 \Q$map\E/S1-smd\.cram \| samtools merge -c -p -f -@ \d+ --reference \S+contigs\.fna -O cram -o \Q$scratch\E - \Q$scratch\E\.readmitted\.bam$}m,
	'the calls read the retained alignments merged with the taken-back ones');
like($cmd, qr{^rm -f \Q$scratch\E\.readmitted\.bam$}m, 'the taken-back alignments are removed after the merge');
like($cmd, qr{^samtools depth --reference \S+contigs\.fna -aa -@ \d+ \Q$scratch\E \| samcov2bed \| bgzip -@ \d+ -c > \Q$consDepth\E\.tmp$}m,
	'their read depth goes beside the VCF');
like($cmd, qr{^mv -f \Q$consDepth\E\.tmp \Q$consDepth\E$}m, 'the depth file appears complete or not at all');
like($cmd, qr{^mkdir -p \Q$snpDir\E\n\S+ depth }m,
	'the SNP directory is made before the depth file is written into it (since 4.2.31)');
unlike($cmd, qr/-C -F 0x600/, 'no plain retained-only copy when alignments are taken back');
like($cmd, qr{vcf2fna .*-depthF \Q$consDepth\E }, 'vcf2fna reads the depth of the reads that were called');
like($cmd, qr{vcf2fna .*-minCallDepth 1 }, '-SNPconsMinDepth 0 is read as 1: positions without reads are N');
like($cmd, qr{bcftools mpileup .*--min-BQ 13 .*--min-MQ 20 --count-orphans }, 'mpileup keeps reads at MAPQ 20, bases at Q13, and reads whose mate was filtered');
like($cmd, qr{bcftools mpileup .* -X illumina -B }, 'short reads: no BAQ, which dropped the bases of reads with many mismatches');
like($cmd, qr{^printf 'SNPcallerVersion\\t%s\\n' \Q$Mods::SNP::SNP_CALLER_VERSION\E > \Q$snpDir\E/cons\.norm\.stone$}m,
	'new calls: the stone records the current SNP caller version');

$cmd = consensus_job(readmitFilter => '');
like($cmd, qr{^samtools view -@ \d+ -T \S+ -C -F 0x600 -o \S+retained\.cram \Q$map\E/S1-smd\.cram$}m,
	'without a filter the calls read the retained alignments only');
like($cmd, qr{^rm -f \Q$consDepth\E$}m, 'and a depth file of earlier calls is removed');
like($cmd, qr{vcf2fna .*-depthF \Q$map\E/S1-smd\.bam\.coverage\.gz }, 'vcf2fna reads the mapping coverage');
unlike($cmd, qr/--readmit/, 'nothing is taken back');

$cmd = consensus_job(SeqTech => 'ONT');
unlike($cmd, qr/--readmit/, 'long reads: nothing is taken back');
like($cmd, qr{bcftools mpileup .* -X ont }, 'long reads: the ont profile');
unlike($cmd, qr{ -X illumina| -B }, 'and no short-read options');
$cmd = consensus_job(minDepth => 3, readmitFilter => 0);
unlike($cmd, qr/--readmit/, 'a filter of 0 is off');
like($cmd, qr{vcf2fna .*-minCallDepth 3 }, 'a minimum depth above 1 is passed on');

# a VCF that exists is not called again and keeps its depth file
touch("$snpDir/allSNP.MPI.vcf.gz");
touch("$snpDir/allSNP.MPI.vcf.gz.norm.ok");
touch("$snpDir/cons.norm.stone");
$cmd = consensus_job();
unlike($cmd, qr/bcftools mpileup/, 'an existing VCF is not called again');
like($cmd, qr{vcf2fna .*-depthF \Q$map\E/S1-smd\.bam\.coverage\.gz },
	'an existing VCF without its own depth file was called from the mapping: its coverage');
like($cmd, qr{^printf 'SNPcallerVersion\\t%s\\n' 0 > \Q$snpDir\E/cons\.norm\.stone$}m,
	'a reused VCF is not stamped current: its stone recorded no caller version, so 0');
touch($consDepth);
touch("$snpDir/cons.norm.stone", "SNPcallerVersion\t$Mods::SNP::SNP_CALLER_VERSION\n");
$cmd = consensus_job(readmitFilter => '');
like($cmd, qr{vcf2fna .*-depthF \Q$consDepth\E }, 'an existing VCF with its own depth file keeps it');
like($cmd, qr{^printf 'SNPcallerVersion\\t%s\\n' \Q$Mods::SNP::SNP_CALLER_VERSION\E > }m,
	'and its stone keeps the caller version it recorded');

eval { consensus_job(readmitFilter => '0.1 x') };
like($@, qr/readmitFilter must be bamFilter\.pl thresholds/, 'a malformed filter stops');

done_testing();
