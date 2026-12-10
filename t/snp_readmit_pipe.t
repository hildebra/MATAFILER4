use strict;
use warnings;
no warnings qw(once redefine prototype);
use Test::More;
use File::Temp qw(tempdir);
use File::Path qw(make_path);
use FindBin qw($Bin);
use lib "$Bin/..", "$Bin/lib";
use Mods::SNP ();

# The commands of the consensus SNP job that take back discarded alignments (Mods::SNP::SNPconsensus_vcf,
# -SNPreadmitFilter), run with a real samtools on a small CRAM: since 4.2.30 only the discarded (0x200)
# alignments go through bamFilter.pl --readmit, and the retained ones are merged back by samtools merge.
# Runs with samtools on PATH (e.g. the MF4 environment active) or in MF4_MAPPER_BIN.
sub find_tool {
	my ($name) = @_;
	for my $dir (grep { defined && length } $ENV{MF4_MAPPER_BIN}, split /:/, $ENV{PATH} // '') {
		return "$dir/$name" if -f "$dir/$name" && -x _;
	}
	return;
}
my $samtools = find_tool('samtools');
my $bgzip = find_tool('bgzip');
plan skip_all => 'samtools and bgzip are not installed (activate MF4 or set MF4_MAPPER_BIN)' unless $samtools && $bgzip;

my $root = tempdir(CLEANUP => 1);
my %prog = (samtools => $samtools, bamFilter_scr => "$^X $Bin/../secScripts/assemblies/bamFilter.pl",
	samcov2bed => "$^X $Bin/../helpers/samcovToBedGraph.pl");
my @submitted;
{
	*Mods::SNP::getProgPaths = sub { return $prog{$_[0]} // $_[0] };
	*Mods::SNP::qsubSystem = sub { push @submitted, $_[1]; return ('JOB1', '') };
	*Mods::SNP::bgzfCmd = sub { return "$bgzip -@ $_[0]" };
	*Mods::SNP::mappingRetainedBytes = sub { return 1024 * 1024 };
}
sub write_file {
	my ($file, $text) = @_;
	open my $fh, '>', $file or die "$file: $!";
	print {$fh} $text;
	close $fh;
}
sub samtools_out { my $out = `$samtools @_`; die "samtools @_ failed\n" if $?; return $out }

# reference and 50 bp single-end reads: retained, discarded (0x200) that pass or fail 0.10 0.75 20 3 again,
# and duplicates (0x400), which stay out; r2 and r6 start at the same position
srand(7);
my $ref = join '', map { (qw(A C G T))[int rand 4] } 1 .. 400;
# no S1/SNP: a sample's first consensus call makes it (before 4.2.31 the depth file was written before that)
make_path("$root/assembly", "$root/S1/mapping", "$root/tmp/SNP");
write_file("$root/assembly/contigs.fna", ">c1\n$ref\n");
samtools_out("faidx $root/assembly/contigs.fna");
write_file("$root/assembly/genes.gff", "x\n");
sub record {
	my ($name, $flag, $pos, $mapq, @mismatches) = @_;
	my $seq = substr($ref, $pos - 1, 50);
	substr($seq, $_, 1) = substr($seq, $_, 1) eq 'A' ? 'C' : 'A' for @mismatches;
	return join("\t", $name, $flag, 'c1', $pos, $mapq, '50M', '*', 0, 0, $seq, 'I' x 50,
		'NM:i:' . scalar(@mismatches), 'RG:Z:S1') . "\n";
}
write_file("$root/in.sam", "\@HD\tVN:1.6\tSO:coordinate\n\@SQ\tSN:c1\tLN:400\n\@RG\tID:S1\tSM:S1\n"
	. record('r1', 0, 1, 60)
	. record('r2', 512, 20, 60, 5, 15, 25)                   # 3 edits in 50: 0.06, taken back
	. record('r6', 16, 20, 60)
	. record('r3', 512, 40, 5)                               # MAPQ 5: stays out
	. record('r4', 1024, 60, 60)                             # duplicate
	. record('r5', 1536, 80, 60)                             # discarded duplicate
	. record('r7', 512, 100, 60, 1, 7, 13, 19, 25, 31, 37, 43));  # 8 edits in 50: 0.16, stays out
my $cram = "$root/S1/mapping/S1-smd.cram";
samtools_out("view -C -T $root/assembly/contigs.fna -o $cram $root/in.sam");
samtools_out("index $cram");
write_file("$root/S1/mapping/S1-smd.bam.coverage.gz", "x\n");

my $snpDir = "$root/S1/SNP";
Mods::SNP::SNPconsensus_vcf({
	assembly => "$root/assembly/contigs.fna", nodeTmpD => "$root/tmp", smpl => 'S1',
	qsubDir => "$root/S1/LOGandSUB/", scratch => "$root/tmp/SNP/", bamcram => 'cram',
	bpSplit => 1e6, maxCores => 2, SNPcaller => 'MPI', ofas => "$snpDir/contig.SNPc.MPI.fna",
	QSHR => {}, runLocal => 1, JNUM => 1, MAR => [$cram], hasPrimaryRds => 1,
	vcfFile => "$snpDir/allSNP.MPI.vcf", gffFile => "$root/assembly/genes.gff",
	SeqTech => 'ill', minDepth => 0, minCallQual => 20, saveVCF => 1,
	STOconSNP => "$snpDir/cons.norm.stone", readmitFilter => '0.10 0.75 20 3',
});
is(scalar(@submitted), 1, 'one consensus job');
my ($block) = ($submitted[0] // '') =~ /^(echo "Taking back.*?^mv -f \S+\.depth\.gz\.tmp \S+\.depth\.gz\n)/ms;
ok(defined $block, 'the job takes back discarded alignments') or BAIL_OUT('no readmit commands in the job');
my ($callMapping) = $block =~ /-O cram -o (\S+) - /;
write_file("$root/readmit.sh", "set -eo pipefail\n$block");
my $log = `bash $root/readmit.sh 2>&1`;
is($?, 0, 'the commands run') or diag($log);
like($log, qr/^Input records: 3$/m, 'only the discarded alignments, not the duplicates, went through bamFilter.pl');
like($log, qr/^Flagged \(0x200\) records readmitted: 1$/m, 'one was taken back');
like($log, qr/^Flagged \(0x200\) records dropped: 2$/m, 'two stayed out');

my @records = map { [split /\t/] } split /\n/, samtools_out("view -T $root/assembly/contigs.fna $callMapping");
is_deeply([sort map { $_->[0] } @records], [qw(r1 r2 r6)], 'retained and taken-back alignments, no duplicates');
is_deeply([map { $_->[3] } @records], [1, 20, 20], 'sorted by position');
my ($r2) = grep { $_->[0] eq 'r2' } @records;
is($r2->[1], 0, 'the taken-back alignment has no QCFAIL flag');
is(scalar(grep { /^RG:Z:S1$/ } map { @$_[11 .. $#$_] } @records), 3, 'read groups are kept, not renamed by merge');
my @rg = grep { /^\@RG/ } split /\n/, samtools_out("view -H $callMapping");
is(scalar(@rg), 1, 'one read group in the header');
ok(!-e "$callMapping.readmitted.bam" && !-e "$callMapping.readmit.log", 'temporary files are removed');

# the depth of the called reads, beside the VCF, in a SNP directory the job made itself
my $depth = "$snpDir/allSNP.MPI.depth.gz";
ok(-s $depth && !-e "$depth.tmp", 'the depth file is written into the new SNP directory');
my @depthLines = split /\n/, `$bgzip -dc $depth`;
ok(scalar(@depthLines), 'and holds the depth of the called reads');

done_testing();
