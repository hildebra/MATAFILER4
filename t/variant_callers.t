use strict;
use warnings;

# Clair3 as consensus caller (-SNPcaller CL3) and Sniffles2 as SV caller (-SVcaller 2) in Mods::SNP: the job
# commands they generate. A real run of these commands needs the MF4clair3 environment; the options that
# matter were checked on synthetic long reads (Sniffles2 skips contigs < 1 Mb without --all-contigs, and
# reports minority SVs only in mosaic mode).

use File::Spec;
use File::Temp qw(tempdir);
use FindBin qw($Bin);
use Test::More;

use lib File::Spec->catdir($Bin, '..');
use Mods::SNP ();

my $root = tempdir(CLEANUP => 1);
$root =~ s{\\}{/}g;

my %prog = (
	clair3 => "ACTIVATE_MF4clair3\nrun_clair3.sh", clair3ModelONT => 'r1041_e82_400bps_sup_v520',
	clair3ModelPB => 'hifi_revio', clair3ModelIll => '/models/my_ilmn',
	sniffles => 'sniffles', delly => 'delly', bcftools => 'bcftools', samtools => 'samtools',
);
no warnings 'redefine';
local *Mods::SNP::getProgPaths = sub { exists $prog{$_[0]} ? $prog{$_[0]} : die "unexpected config key $_[0]\n" };
my @submitted;
local *Mods::SNP::qsubSystem = sub { push @submitted, { script => $_[0], cmd => $_[1], cores => $_[2] }; return ('JOB1', '') };
local *Mods::SNP::cram2bsam = sub { return "CRAM2BAM $_[0] -> $_[2]" };
use warnings 'redefine';

# --- Clair3
my %snp = (assembly => "$root/ref.fa", smpl => 'S1', SeqTech => 'ONT', SeqTechSuppl => 'PB', minCallQual => 2);
my ($deps, $chunks, $cmd) = Mods::SNP::clair3call("$root/S1.cram", '', \%snp, "$root/S1.cons.vcf", 8);
is_deeply($deps, [], 'Clair3 runs inside the consensus job, no extra job');
is_deeply($chunks, ["$root/S1.cons.vcf.0.vcf.gz"], 'Clair3 delivers one VCF where pileup delivers its chunks');
like($cmd, qr/\(\nACTIVATE_MF4clair3\nrun_clair3\.sh .*\n\)\n/s,
	'Clair3 runs in a subshell, so its environment does not stay active for bcftools and vcf2fna');
for my $option ('--bam_fn=' . "$root/S1.cram", "--ref_fn=$root/ref.fa", '--threads=8', '--platform=ont',
		'--model_path=$CONDA_PREFIX/bin/models/r1041_e82_400bps_sup_v520', '--include_all_ctgs',
		'--haploid_sensitive', '--no_phasing_for_fa', '--qual=2', '--sample_name=S1') {
	like($cmd, qr/\Q$option\E(?:\s|$)/m, "Clair3 gets $option");
}
unlike($cmd, qr/haploid_precise/, 'not --haploid_precise, which drops alleles below the majority');
like($cmd, qr/mv \S+\/merge_output\.vcf\.gz \Q$root\E\/S1\.cons\.vcf\.0\.vcf\.gz\nmv \S+merge_output\.vcf\.gz\.tbi \S+\.0\.vcf\.gz\.tbi/,
	"Clair3's indexed VCF becomes the chunk that bcftools concat reads");

($deps, $chunks, $cmd) = Mods::SNP::clair3call("$root/S1.sup.cram", 'sup-', \%snp, "$root/S1.X.cons.vcf", 0);
like($cmd, qr/--platform=hifi .*--model_path=\$CONDA_PREFIX\/bin\/models\/hifi_revio/, 'support reads use their own technology and model');
like($cmd, qr/--threads=1 /, 'at least one thread');
is_deeply($chunks, ["$root/S1.X.cons.vcf.sup-0.vcf.gz"], 'support chunk carries the sup- tag');
($deps, $chunks, $cmd) = Mods::SNP::clair3call("$root/S1.cram", '', { %snp, SeqTech => 'ILL' }, "$root/S1.cons.vcf", 4);
like($cmd, qr/--platform=ilmn --model_path=\/models\/my_ilmn /, 'a model given as a path is used as it is');

# a finished Clair3 VCF is not called again
for my $file ("$root/done.vcf.0.vcf.gz", "$root/done.vcf.0.vcf.gz.tbi") {
	open my $fh, '>', $file or die $!; print {$fh} "x\n"; close $fh;
}
($deps, $chunks, $cmd) = Mods::SNP::clair3call("$root/S1.cram", '', \%snp, "$root/done.vcf", 4);
is($cmd, '', 'an existing indexed Clair3 VCF is reused on a rerun');
($deps, $chunks, $cmd) = Mods::SNP::clair3call("$root/S1.cram", '', { %snp, overwrite => 1 }, "$root/done.vcf", 4);
like($cmd, qr/run_clair3\.sh/, 'with overwrite it is called again');

# --- Sniffles2 / delly
for my $file ("$root/ref.fa", "$root/S1.cram", "$root/S1.sup.cram") {
	open my $fh, '>', $file or die $!; print {$fh} "x\n"; close $fh;
}
my %sv = (
	assembly => "$root/ref.fa", smpl => 'S1', nodeTmpD => "$root/tmp", maxCores => 6, bamcram => 'cram',
	hasPrimaryRds => 1, callSVs => 2, callSVsSupp => 2, MAR => ["$root/S1.cram"], MARsupp => ["$root/S1.sup.cram"],
	vcfSVfile => "$root/SV/allSV.SN.bcf", vcfSVfileS => "$root/SV/allSV-sup.SN.bcf",
	SeqTech => 'ILL', SeqTechSuppl => 'ONT', qsubDir => "$root/q/", cmdFileTag => 'T', JNUM => 1, QSHR => {},
);
@submitted = ();
Mods::SNP::SVcall_vcf(\%sv);
is(scalar(@submitted), 1, 'one SV job');
my $sv = $submitted[0]{cmd};
like($sv, qr/^delly call -g \Q$root\E\/ref\.fa \S+-smd\.bam /m, 'short primary reads: delly call on an uncrammed BAM');
like($sv, qr/^CRAM2BAM \Q$root\E\/S1\.cram /m, 'delly gets the primary CRAM as BAM');
unlike($sv, qr/CRAM2BAM \Q$root\E\/S1\.sup\.cram/, 'Sniffles2 reads the support CRAM itself');
like($sv, qr/^sniffles --input \Q$root\E\/S1\.sup\.cram --reference \Q$root\E\/ref\.fa --vcf \S+\.vcf\.gz --snf \S+\.snf --threads 6 --sample-id S1 --all-contigs --mosaic --mosaic-include-germline$/m,
	'long support reads: Sniffles2 on all contigs, minority SVs included, with a .snf file');
like($sv, qr/^bcftools view -O b -o \S+SV\.sup-S1\.bcf \S+\.vcf\.gz$/m, 'the Sniffles2 VCF becomes the BCF the pipeline expects');
like($sv, qr/^mv \S+\.snf \Q$root\E\/SV\/allSV-sup\.SN\.snf$/m, 'the .snf is kept next to the BCF');
like($sv, qr/^mv \S+SV\.sup-S1\.bcf \Q$root\E\/SV\/allSV-sup\.SN\.bcf$/m, 'the BCF is moved to its final place');
is($submitted[0]{cores}, 6, 'Sniffles2 gets the SNP cores');

@submitted = ();
Mods::SNP::SVcall_vcf({ %sv, SeqTech => 'PB', callSVsSupp => 0, MARsupp => undef });
$sv = $submitted[0]{cmd};
like($sv, qr/^sniffles --input \Q$root\E\/S1\.cram /m, 'long primary reads: Sniffles2');
like($sv, qr/^if \[ ! -s \Q$root\E\/S1\.cram\.crai \]/m, 'a missing CRAM index is made first');
unlike($sv, qr/delly/, 'no delly when every scope is long reads');

@submitted = ();
Mods::SNP::SVcall_vcf({ %sv, callSVs => 1, callSVsSupp => 1 });
$sv = $submitted[0]{cmd};
like($sv, qr/^delly lr -g /m, '-SVcaller 1 keeps delly lr for long reads');
unlike($sv, qr/sniffles/, '-SVcaller 1 never runs Sniffles2');
is($submitted[0]{cores}, 1, 'delly alone runs on one core');

my $err = '';
eval { Mods::SNP::SVcall_vcf({ %sv, callSVs => 3, callSVsSupp => 3 }) };
like($@, qr/Invalid callSVs option: 3/, 'an unknown SV caller stops');

done_testing();
