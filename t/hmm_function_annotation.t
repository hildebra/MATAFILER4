use strict;
use warnings;
no warnings qw(once redefine); #subroutine stubs for the extracted geneCat code
use Test::More;
use File::Temp qw(tempdir);
use File::Path qw(make_path);
use File::Spec;
use FindBin qw($Bin);
use lib "$Bin/..", "$Bin/lib";

# geneCat.pl -mode KOfam (alias FOAM) and -mode AMRFinder (alias ABR): hmmsearch jobs, best hit per gene
# (secScripts/functions/hmmBestHit.pl) and the gene -> annotation table that rtk sums into <DB>.mat.
my $repo = File::Spec->rel2abs("$Bin/..");
my $tmp = tempdir(CLEANUP => 1);
my $bestHit = "$repo/secScripts/functions/hmmBestHit.pl";

sub write_file { my ($p, $c) = @_; open my $fh, '>', $p or die "$p: $!"; print {$fh} $c; close $fh or die $!; }
sub read_file { my ($p) = @_; open my $fh, '<', $p or die "$p: $!"; local $/; my $c = <$fh>; close $fh; return $c; }
sub source_sub {
	my ($src, $name) = @_;
	my ($s) = $src =~ /^(sub \Q$name\E\b[^\n]*\{.*?^\})/ms;
	die "cannot find sub $name\n" unless defined $s;
	return $s;
}
# one --domtblout line: gene, profile name, profile accession, full-sequence score, domain score
sub dom {
	my ($g, $name, $acc, $full, $domain) = @_;
	return join(' ', $g, '-', 300, $name, $acc, 200, '1e-30', $full, 0.1, 1, 1, '1e-30', '1e-30', $domain, 0.1,
		1, 200, 1, 300, 1, 300, 0.95, 'a profile description') . "\n";
}
sub best_hits {
	my (@args) = @_;
	my $out = `"$^X" "$bestHit" @args 2>&1`;
	return ($? >> 8, $out);
}

# ---------------- hmmBestHit.pl -k ko_list: KofamScan's per-KO thresholds ----------------
my $koList = "$tmp/ko_list";
write_file($koList, join('', "knum\tthreshold\tscore_type\tprofile_type\tF-measure\tnseq\tnseq_used\talen\tmlen\teff_nseq\tre/pos\tdefinition\n",
	"K00001\t100.00\tfull\tall\t0.9\t10\t10\t300\t290\t5\t0.6\talcohol dehydrogenase\n",
	"K00002\t50.00\tdomain\ttrim\t0.9\t10\t10\t300\t290\t5\t0.6\talcohol dehydrogenase (NADP+)\n",
	"K00003\t-\t-\t-\t-\t1\t1\t300\t290\t1\t0.6\thomoserine dehydrogenase\n"));
my $domtbl = "$tmp/hits.domtbl";
write_file($domtbl, join('', "# target name accession tlen query name accession qlen\n",
	dom('g1', 'K00001', '-', 150, 10),   # full 150 / 100 = 1.5
	dom('g1', 'K00002', '-', 0, 60),     # domain 60 / 50 = 1.2
	dom('g2', 'K00001', '-', 90, 90),    # full 90 < 100: no hit
	dom('g2', 'K00002', '-', 20, 55),    # domain 55 >= 50
	dom('g3', 'K00003', '-', 1000, 1000),# no threshold: never a hit
	dom('g4', 'K00002', '-', 500, 40),   # score_type domain: the full score does not count
	dom('g5', 'K00001', '-', 100, 1),    # exactly the threshold
	dom('g6', 'K99999', '-', 900, 900),  # a profile that is not in ko_list
));
my ($rc, $out) = best_hits('-k', $koList, $domtbl);
is($rc, 0, 'hmmBestHit.pl -k runs');
is_deeply([map { join ' ', (split ' ')[0, 3] } split /\n/, $out], ['g1 K00001', 'g2 K00002', 'g5 K00001'],
	'the KO threshold and score type of ko_list decide; the best hit has the highest score relative to its threshold');
like($out, qr/^g1 - 300 K00001 - 200 1e-30 150 /m, 'the domtblout line is printed as it is');
($rc, $out) = best_hits($domtbl);
is_deeply([map { join ' ', (split ' ')[0, 3] } split /\n/, $out], ['g1 K00002', 'g2 K00001', 'g3 K00003', 'g4 K00002', 'g6 K99999'],
	'without -k the domain score column and the minimum score of 25 are used, as before');
write_file("$tmp/short.domtbl", "g1 - 300 K00001 - 200 1e-30 150\n");
($rc, $out) = best_hits('-k', $koList, "$tmp/short.domtbl");
isnt($rc, 0, 'a table that is not --domtblout is refused with -k');
like($out, qr/at least 22/, 'and the message says so');
write_file("$tmp/ko_list.none", "knum\tthreshold\tscore_type\nK00003\t-\t-\n");
($rc, $out) = best_hits('-k', "$tmp/ko_list.none", $domtbl);
isnt($rc, 0, 'a ko_list without any threshold is refused');

# ---------------- geneCat.pl FOAMassign: the job scripts, run with stand-in hmmsearch and rtk ----------------
my $gcSrc = read_file("$repo/secScripts/geneCat.pl");
my $code = join("\n", 'package GCtest; use strict; use warnings; use File::Basename qw(dirname);',
	'our ($FOAMhmm, $ABresHMM, $cdhID, $GLBtmp, $QSBoptHR, $hmmBin3, $hmmBestHitScr, $mkdirBin, $awkBin, $sortBin, $mvBin,',
	'	$rmBin, $catBin, $rareBin, $qsubDir, $countMatrixF, $rtkFunDelims, @jobs);',
	map({ source_sub($gcSrc, $_) } qw(hmmAnnotationFiles kofamMinThreshold FOAMassign)), '1;');
eval $code or BAIL_OUT("geneCat.pl's HMM annotation subs do not compile: $@");

my $bin = "$tmp/bin";
make_path($bin);
# hmmsearch: writes the hits of $FAKE_HMM_HITS for the genes in its sequence chunk, logs its arguments
write_file("$bin/hmmsearch", <<'FAKE');
#!/usr/bin/env perl
use strict; use warnings;
my @args = @ARGV;
my ($out) = map { $args[$_ + 1] } grep { $args[$_] eq '--domtblout' } 0 .. $#args;
my $seqs = $args[-1];
open my $log, '>>', $ENV{FAKE_HMM_LOG} or die; print {$log} "@args\n"; close $log;
my %genes;
open my $fa, '<', $seqs or die "no $seqs"; while (<$fa>) { $genes{$1} = 1 if /^>(\S+)/ } close $fa;
open my $o, '>', $out or die; print {$o} "# target name\n";
open my $h, '<', $ENV{FAKE_HMM_HITS} or die;
while (my $l = <$h>) { print {$o} $l if $genes{(split ' ', $l)[0]} }
close $h; close $o;
FAKE
write_file("$bin/rare", "#!/usr/bin/env perl\nopen my \$l, '>>', \$ENV{FAKE_RARE_LOG} or die; print {\$l} \"\@ARGV\\n\";\n");
chmod 0755, "$bin/hmmsearch", "$bin/rare";
$ENV{FAKE_HMM_LOG} = "$tmp/hmmsearch.log";
$ENV{FAKE_RARE_LOG} = "$tmp/rare.log";

sub tool { my ($name) = @_; my ($p) = grep { -x "$_/$name" } split /:/, $ENV{PATH}; return defined $p ? "$p/$name" : $name; }
{
	no strict 'refs';
	${"GCtest::$_->[0]"} = $_->[1] for (['cdhID', 95], ['countMatrixF', 'Matrix.mat'], ['rtkFunDelims', '-funcHieraSep ";"'],
		['hmmBin3', "$bin/hmmsearch"], ['hmmBestHitScr', "$^X $bestHit"], ['rareBin', "$bin/rare"],
		['mkdirBin', tool('mkdir')], ['awkBin', tool('awk')], ['sortBin', tool('sort')], ['mvBin', tool('mv')],
		['rmBin', tool('rm')], ['catBin', tool('cat')]);
}
$GCtest::QSBoptHR = {constraint => []};
*GCtest::_gcTmpTag = sub { 'tag' };
*GCtest::_qsbCopy = sub { return { %{ $_[0] } } };
# two catalogue chunks: genes alternate between them
*GCtest::splitFastas = sub {
	my ($fasta, $n, $dir) = @_;
	make_path($dir);
	my @chunks = map { "$dir/chunk$_.faa" } 0, 1;
	my @recs = split /(?=^>)/m, read_file($fasta);
	for my $c (0, 1) { write_file($chunks[$c], join '', @recs[grep { $_ % 2 == $c } 0 .. $#recs]); }
	return \@chunks;
};
*GCtest::qsubSystem = sub {
	my ($file, $cmd, $cores, $mem, $name, $deps) = @_;
	write_file($file, "set -e\n$cmd");
	push @GCtest::jobs, [$file, $name, $deps // ''];
	return ("job_$name", $cmd);
};

sub run_mode {
	my ($DB, $hits) = @_;
	my $gc = "$tmp/GC_$DB";
	make_path("$gc/qsub");
	write_file("$gc/compl.incompl.95.prot.faa", join '', map { ">g$_\nMKV\n" } 1 .. 6);
	write_file("$tmp/hits_$DB", $hits);
	local $ENV{FAKE_HMM_HITS} = "$tmp/hits_$DB";
	unlink $ENV{FAKE_HMM_LOG}, $ENV{FAKE_RARE_LOG};
	@GCtest::jobs = ();
	$GCtest::qsubDir = "$gc/qsub/";
	$GCtest::GLBtmp = "$tmp/glbtmp_$DB";
	GCtest::FOAMassign($gc, "$tmp/tmp_$DB/", $DB);
	my @failed = grep { system('bash', $_->[0]) != 0 } @GCtest::jobs;
	return ($gc, \@failed);
}

# KOfam
my $kofamDir = "$tmp/DBs/Funct/KOfam/2026-10-01";
make_path($kofamDir);
write_file("$kofamDir/kofam.hmm", "HMMER3/f\nNAME  K00001\n//\n");
system('cp', $koList, "$kofamDir/ko_list") == 0 or die;
$GCtest::FOAMhmm = "$kofamDir/kofam.hmm";
$GCtest::ABresHMM = "$tmp/DBs/Funct/AMRFinderPlus/2026-10-29.1/AMR.LIB";
my ($gc, $failed) = run_mode('KOfam', join '', dom('g1', 'K00001', '-', 150, 10), dom('g1', 'K00002', '-', 0, 60),
	dom('g2', 'K00002', '-', 20, 55), dom('g3', 'K00003', '-', 1000, 1000), dom('g4', 'K00001', '-', 99, 99));
is_deeply([map { $_->[1] } @GCtest::jobs], [qw(KOfam_0 KOfam_1 KOfamCol)], 'KOfam: one job per catalogue chunk and a collect job');
is($GCtest::jobs[2][2], 'job_KOfam_0;job_KOfam_1', 'the collect job waits for the hmmsearch jobs');
is_deeply($failed, [], 'the KOfam job scripts run');
like(read_file($ENV{FAKE_HMM_LOG}), qr/^--cpu \d+ -T 50\.00 --noali --domtblout \S+ \Q$kofamDir\E\/kofam\.hmm /m,
	'hmmsearch reports hits down to the lowest KO threshold');
is(sorted_lines("$gc/KOfam.assign.txt"), "g1\tK00001\ng2\tK00002\n", 'KOfam.assign.txt: gene -> KO of the best hit that reaches its threshold');
like(read_file($ENV{FAKE_RARE_LOG}), qr/^sumMat -i \Q$gc\E\/Matrix\.mat\.gz -o \Q$gc\E\/KOfam\.mat -t 1 -refD \Q$gc\E\/KOfam\.assign\.txt /m,
	'rtk sums the gene abundances into KOfam.mat');
ok(!-e "$tmp/glbtmp_KOfam/KOfamsplit_tag" && !glob("$gc/assig.KOfam.*"), 'the chunks and per-chunk tables are removed');

# AMRFinderPlus: models named by their accession; a model AMRFinderPlus does not report leaves its genes unannotated
my $amrDir = dirname_of($GCtest::ABresHMM);
make_path($amrDir);
write_file($GCtest::ABresHMM, "HMMER3/f\nNAME  blaTEM\nACC   NF000001.1\n//\n");
write_file("$amrDir/AMR.LIB.anno.tsv", "#model\tannotation\treportable\ttype\tfamily_name\n"
	. "NF000001.1\tblaTEM;BETA-LACTAM;BETA-LACTAM;AMR\t1\tAMR\tTEM family class A beta-lactamase\n"
	. "NF000002.1\taac6;AMIKACIN;AMINOGLYCOSIDE,QUINOLONE;AMR\t1\tAMR\taminoglycoside acetyltransferase\n"
	. "NF000003.1\t\t0\tAMR\tnot reported efflux family\n");
($gc, $failed) = run_mode('AMRFinder', join '', dom('g1', 'blaTEM', 'NF000001.1', 600, 590), dom('g1', 'aac6', 'NF000002.1', 400, 400),
	dom('g2', 'aac6', 'NF000002.1', 350, 340), dom('g3', 'efflux', 'NF000003.1', 800, 800), dom('g5', 'blaTEM', 'NF000001.1', 510, 505));
is_deeply($failed, [], 'the AMRFinder job scripts run');
like(read_file($ENV{FAKE_HMM_LOG}), qr/^--cpu \d+ --cut_tc --noali --domtblout \S+ \Q$GCtest::ABresHMM\E /m, 'hmmsearch uses the trusted cutoffs of the models');
is(sorted_lines("$gc/AMRFinder.models.txt"), "g1\tNF000001.1\ng2\tNF000002.1\ng3\tNF000003.1\ng5\tNF000001.1\n",
	'AMRFinder.models.txt: gene -> model of the highest full-sequence score');
is(sorted_lines("$gc/AMRFinder.assign.txt"), "g1\tblaTEM;BETA-LACTAM;BETA-LACTAM;AMR\ng2\taac6;AMIKACIN;AMINOGLYCOSIDE,QUINOLONE;AMR\ng5\tblaTEM;BETA-LACTAM;BETA-LACTAM;AMR\n",
	'AMRFinder.assign.txt: gene -> family;subclass;class;subtype; genes of unreported models are left out');
like(read_file($ENV{FAKE_RARE_LOG}), qr/-o \Q$gc\E\/AMRFinder\.mat -t 1 -refD \Q$gc\E\/AMRFinder\.assign\.txt /, 'rtk writes AMRFinder.mat');

# a missing annotation table names the config key and the installer
unlink "$kofamDir/ko_list";
eval { GCtest::FOAMassign($gc, "$tmp/tmp_x/", 'KOfam') };
like($@, qr/KOfam annotation needs \S+\/ko_list \(FOAMhmm_DB in the MATAFILER config.*installer\.sh installs the KOfam database/s,
	'without ko_list next to the HMM library the run stops and says how to install KOfam');

sub dirname_of { my ($p) = @_; $p =~ s{/[^/]+$}{}; return $p; }
# the collect job concatenates the per-chunk tables; rtk reads them as a map, so their order does not matter
sub sorted_lines { my ($p) = @_; return join '', sort map { "$_\n" } split /\n/, read_file($p); }

done_testing();
