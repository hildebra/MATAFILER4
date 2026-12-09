#!/usr/bin/env perl
# ContigStats marker steps and gene prediction on small fixtures (audit 2026-12-08):
# - separateContigs.pl extracts again a GTDB marker table without provenance stone
#   (from extract_gtdb_mg.py), and runs its marker steps without read mapping;
# - an empty marker table with its stone is complete for the worker and the controller;
# - members of an assembly group take turns on the shared ContigStats/ (a lock);
# - the gene prediction job succeeds when prodigal finds no gene.
use strict;
use warnings;
use FindBin qw($Bin);
use lib "$Bin/..";
use lib "$Bin/lib";
use MFTestConfig;
use File::Path qw(make_path remove_tree);
use File::Temp qw(tempdir);
use Fcntl qw(:flock);
use POSIX qw(WNOHANG);
use Time::HiRes qw(sleep);
use Test::More;

use Mods::GenoMetaAss qw(fileGZs fileGZe contig_stats_coverage_complete);
use Mods::IO_Tamoc_progs qw(bgzfCmd setConfigFile);
use Mods::MarkerGenes qw(gtdb_markers_status gtdb_markers_complete fmg_markers_complete
	read_marker_stone write_marker_stone gtdb_marker_sets);

plan skip_all => 'bash is needed' unless system('bash -c true >/dev/null 2>&1') == 0;

my $root = "$Bin/..";
my $tmp = tempdir(CLEANUP => 1);
my $markers = gtdb_marker_sets();

sub write_file {
	my ($path, $text) = @_;
	open my $fh, '>', $path or die "Cannot write $path: $!\n";
	print {$fh} $text;
	close $fh or die "Cannot close $path: $!\n";
}

sub read_file {
	my ($path) = @_;
	open my $fh, '<', $path or die "Cannot read $path: $!\n";
	local $/;
	my $text = <$fh>;
	close $fh;
	return $text;
}

sub exe { write_file(@_); chmod 0755, $_[0]; }

# marker HMMs in MATAFILER4's own layout (header fields only), with competition libraries:
# all TIGRFAM markers, and the Pfam marker PF00380.20 alone in its clan
my $hmmDir = "$tmp/GTDBmarkerHMMs";
my $hmm = sub {
	my ($id) = @_;
	return "HMMER3/f\nNAME  $id\nACC   $id\nLENG  100\nCKSUM " . unpack('%32C*', $id) . "\nHMM  A\n//\n";
};
for my $id (keys %{$markers}) {
	my $db = $markers->{$id}{db};
	make_path("$hmmDir/$db");
	write_file("$hmmDir/$db/$id." . ($db eq 'pfam' ? 'hmm' : 'HMM'), $hmm->($id));
}
write_file("$hmmDir/VERSION", "release=Pfam33.1+TIGRFAMs15.0\n");
make_path("$hmmDir/competition");
write_file("$hmmDir/competition/tigrfam.HMM",
	join('', map { $hmm->($_) } sort grep { $markers->{$_}{db} eq 'tigrfam' } keys %{$markers}));
write_file("$hmmDir/competition/pfam_clans.hmm", $hmm->('PF00380.20'));
write_file("$hmmDir/competition/pfam_clans.tsv", "#name\taccession\tclan\tnested\nPF00380.20\tPF00380.20\tCL0001\t\n");
write_file("$hmmDir/competition/MANIFEST", "format\t1\n");

# stand-ins: hmmsearch (a protein hits the models of the HMM file that its FASTA
# description lists) and mreps
make_path("$tmp/bin");
exe("$tmp/bin/hmmsearch", <<'STANDIN');
#!/usr/bin/env perl
my ($tbl, $dom, @pos);
for (my $i = 0; $i < @ARGV; $i++) {
	if ($ARGV[$i] =~ /^(?:--tblout|--domtblout|-o|--cpu|-Z|--domZ)$/) {
		$tbl = $ARGV[$i + 1] if $ARGV[$i] =~ /tblout$/;
		$dom = 1 if $ARGV[$i] eq '--domtblout';
		$i++;
		next;
	}
	next if $ARGV[$i] =~ /^--/;
	push @pos, $ARGV[$i];
}
open my $h, '<', $pos[0] or die;
my @ids = map { /^ACC\s+(\S+)/ ? $1 : () } <$h>;
close $h;
open my $in, '<', $pos[1] or die;
open my $out, '>', $tbl or die;
while (<$in>) {
	next unless /^>(\S+)\s*(.*)/;
	my ($gene, %listed) = ($1, map { $_ => 1 } split /,/, $2);
	for my $id (grep { $listed{$_} } @ids) {
		print {$out} $dom ? "$gene - 300 $id $id 100 1e-20 60 0.1 1 1 1e-20 1e-20 60 0.1 1 100 1 100 1 100 0.9 -\n"
			: "$gene - $id $id 1e-20 60 0.1\n";
	}
}
print {$out} "# [ok]\n";
STANDIN
exe("$tmp/bin/mreps", "#!/bin/sh\necho 'microsatellite 1'\n");

# Worker scripts read the default config: this runner selects the test config first.
write_file("$tmp/run_with_cfg.pl", <<'RUNNER');
use strict;
use warnings;
my ($lib, $cfg, $script) = splice(@ARGV, 0, 3);
unshift @INC, $lib;
require Mods::IO_Tamoc_progs;
{
	my $quiet = '';
	open my $q, '>', \$quiet or die;
	local *STDOUT = $q;
	Mods::IO_Tamoc_progs::setConfigFile($cfg);
}
$0 = $script;
my $ok = do $script;
die $@ if $@;
die "Cannot run $script: $!\n" unless defined $ok;
RUNNER

my $cfg = "$tmp/cfg.txt";
my $runner = "$^X $tmp/run_with_cfg.pl $root $cfg";
write_file($cfg, join('', map { "$_\n" }
	"hmmsearch\t$tmp/bin/hmmsearch", "mreps\t$tmp/bin/mreps",
	"GTDBtk_DB\t$tmp/noGTDBtk", "GTDBmarkerHMMs\t$hmmDir",
	"GTDBmg_scr\t$runner $root/secScripts/assemblies/gtdbMarkers.pl",
) . read_file("$Bin/MATAFILERcfg.txt"));
{
	# this process judges completeness with the same marker HMMs as the jobs
	my $quiet = '';
	open my $q, '>', \$quiet or die;
	local *STDOUT = $q;
	setConfigFile($cfg);
	Mods::IO_Tamoc_progs::getProgPaths('pigz'); # loads the config quietly
}

# one sample S1 whose co-assembly lives in AssmblGrp_1
my $assD = "$tmp/AssmblGrp_1/metag";
my $inD = "$tmp/S1";
make_path("$assD/genePred", "$inD/assemblies/metag/ContigStats");
write_file("$assD/scaffolds.fasta.filt", ">S1__C1_L=900=\nACGTACGTAC\n");
my $proteins = ">S1__C1_L=900=_1 PF00380.20,TIGR00006\nMKV\n>S1__C2_L=900=_1\nMKV\n";
write_file("$assD/genePred/proteins.shrtHD.faa", $proteins);
write_file("$assD/genePred/genes.shrtHD.fna", ">S1__C1_L=900=_1\nATGAAAGTGTAA\n");
write_file("$assD/genePred/genes.gff", "");
my $gtdbD = "$assD/ContigStats/GTDBmg";
my $fmgD = "$assD/ContigStats/FMG";

sub separate_contigs {
	my ($subparts) = @_;
	my $log = "$tmp/separateContigs.log";
	my $rc = system("$runner $root/secScripts/assemblies/separateContigs.pl -inD $inD -assD $assD"
		. " -subparts $subparts -smplID S1 -tmpD $tmp/scratch > $log 2>&1") >> 8;
	return ($rc, read_file($log));
}

subtest 'a GTDB marker table of extract_gtdb_mg.py is extracted again, without read mapping' => sub {
	make_path($gtdbD);
	write_file("$gtdbD/marker_genes_meta.tsv", "S1__C2_L=900=_1\tPF99999\tBAC\t1e-5\t20\n");
	ok(!gtdb_markers_complete($gtdbD), 'the old table is not complete');
	ok(!-e "$inD/mapping/done.sto", 'no read mapping');
	my ($rc, $log) = separate_contigs('G');
	is($rc, 0, 'ContigStats G runs without mapping/done.sto') or diag($log);
	like($log, qr/Extracting GTDB marker genes again: .*extract_gtdb_mg/, 'and says why it extracts again');
	is(read_file("$gtdbD/marker_genes_meta.tsv"),
		"S1__C1_L=900=_1\tPF00380.20\tBAC\t1e-20\t60\nS1__C1_L=900=_1\tTIGR00006\tBAC\t1e-20\t60\n",
		'the table is the new extraction');
	ok(gtdb_markers_complete($gtdbD), 'and complete with its stone');
	($rc, $log) = separate_contigs('G');
	is($rc, 0, 'a rerun exits 0');
	like($log, qr/GTDB marker genes already extracted/, 'and leaves the table alone');

	write_marker_stone("$gtdbD/marker_genes.sto",
		%{read_marker_stone("$gtdbD/marker_genes.sto")}, hmm_fingerprint => 'other');
	($rc, $log) = separate_contigs('G');
	like($log, qr/again: the marker HMMs changed/, 'other marker HMMs: extracted again');
	ok(gtdb_markers_complete($gtdbD), 'complete again');
};

subtest 'coverage (a) still needs the read mapping' => sub {
	my ($rc, $log) = separate_contigs('a');
	isnt($rc, 0, 'ContigStats a fails without mapping/done.sto');
	like($log, qr/Mapping is not done yet/, 'with the mapping message');
};

subtest 'an assembly without proteins: empty marker tables are complete' => sub {
	remove_tree($gtdbD, $fmgD);
	write_file("$assD/genePred/proteins.shrtHD.faa", '');
	my ($rc, $log) = separate_contigs('FG');
	is($rc, 0, 'ContigStats FG exits 0') or diag($log);
	ok(-e "$fmgD/FMGids.txt" && !-s _, 'empty fetchMG table');
	ok(-e "$gtdbD/marker_genes_meta.tsv" && !-s _, 'empty GTDB marker table');
	is(read_marker_stone("$fmgD/FMG.sto")->{rows}, 0, 'fetchMG stone');
	ok(gtdb_markers_complete($gtdbD), 'GTDB stone');
	($rc, $log) = separate_contigs('FG');
	like($log, qr/FetchMG essential proteins already exists/, 'a rerun keeps the empty fetchMG table');
	like($log, qr/GTDB marker genes already extracted/, 'and the empty GTDB table');
	write_file("$assD/genePred/proteins.shrtHD.faa", $proteins);
};

subtest 'an old non-empty fetchMG table is adopted' => sub {
	remove_tree($fmgD);
	make_path($fmgD);
	write_file("$fmgD/FMGids.txt", "S1__C1_L=900=_1 COG0012\n");
	my ($rc, $log) = separate_contigs('F');
	is($rc, 0, 'ContigStats F exits 0') or diag($log);
	like($log, qr/already exists/, 'fetchMG does not run again');
	is(read_marker_stone("$fmgD/FMG.sto")->{adopted}, 1, 'the table gets its stone');
};

subtest 'group members take turns on the shared ContigStats/' => sub {
	unlink "$assD/ContigStats/microsat.txt";
	open my $lock, '>>', "$assD/ContigStats/assemblyParts.lock" or die;
	flock($lock, LOCK_EX) or die;
	my $log = "$tmp/locked.log";
	my $pid = fork();
	die "Cannot fork: $!\n" unless defined $pid;
	if ($pid == 0) {
		exec("$runner $root/secScripts/assemblies/separateContigs.pl -inD $inD -assD $assD"
			. " -subparts s -smplID S1 -tmpD $tmp/scratch > $log 2>&1") or POSIX::_exit(127);
	}
	my $waiting = 0;
	for (1 .. 300) {
		$waiting = 1, last if -e $log && read_file($log) =~ /Waiting for another ContigStats job/;
		last if waitpid($pid, WNOHANG) > 0;
		sleep(0.1);
	}
	ok($waiting, 'a second job waits while another holds the lock');
	is(waitpid($pid, WNOHANG), 0, 'and has not finished');
	ok(!-e "$assD/ContigStats/microsat.txt", 'nor written microsat.txt');
	close $lock;
	waitpid($pid, 0);
	is($? >> 8, 0, 'it finishes once the lock is free') or diag(read_file($log));
	is(read_file("$assD/ContigStats/microsat.txt"), "microsatellite 1\n", 'microsat.txt is written');
	is_deeply([glob("$assD/ContigStats/microsat.txt.tmp.*")], [], 'through a temporary file');
};

# ---------------------------------------------------------------- controller
my $src = read_file("$root/MATAF4.pl");
sub source_sub {
	my ($name) = @_;
	my ($code) = $src =~ /^(sub \Q$name\E\b[^\n]*\{.*?^\})/ms;
	die "sub $name not found in MATAF4.pl\n" unless $code;
	return $code;
}
our (%preDIRs, %MFopt, %MFconfig, %map, $JNUM, $logDir, $QSBoptHR, $baseOut, %MFglobal, $krakDeps);
%preDIRs = (dir_ContigStats => '/assemblies/metag/ContigStats/');
%MFconfig = (inspectState => 0);
($JNUM, $logDir, $QSBoptHR, $baseOut, $krakDeps) = (0, "$tmp/log/", {}, "$tmp/", '');
eval source_sub('contigStatsOutputsComplete');
die $@ if $@;

subtest 'the controller counts marker tables with their stones' => sub {
	%MFopt = (map2Assembly => 0, kmerPerGene => 0);
	%map = (S1 => {hasPrimaryRds => 0});
	remove_tree($gtdbD, $fmgD);
	make_path($gtdbD, $fmgD);
	write_file("$fmgD/FMGids.txt", '');
	write_file("$gtdbD/marker_genes_meta.tsv", '');
	is(contigStatsOutputsComplete($inD, $assD, 'FG', 1, 'S1', 0), 0, 'empty tables without stones: incomplete');
	my ($rc, $log) = separate_contigs('FG');
	is($rc, 0, 'the worker makes them') or diag($log);
	is(contigStatsOutputsComplete($inD, $assD, 'FG', 1, 'S1', 0), 1, 'complete with their stones');
	write_file("$gtdbD/marker_genes.sto", read_file("$gtdbD/marker_genes.sto") =~ s/^extractor_version\t\S+/extractor_version\t0/mr);
	is(contigStatsOutputsComplete($inD, $assD, 'G', 1, 'S1', 0), 0,
		'a table of an older extractor makes ContigStats incomplete, so it is resubmitted');
};

# ---------------------------------------------------------------- gene prediction
subtest 'the gene prediction job succeeds when prodigal finds no gene' => sub {
	%MFopt = (GenePredGZ => 1, DoEukGenePred => 0);
	# stand-in pprodigal: writes what prodigal writes, with FAKE_GENES genes
	exe("$tmp/bin/pprodigal", <<'EOS');
#!/usr/bin/env perl
my %a;
for (my $i = 0; $i < @ARGV; $i++) { $a{$ARGV[$i]} = $ARGV[$i + 1] if $ARGV[$i] =~ /^-/ }
my $genes = $ENV{FAKE_GENES} // 0;
open my $g, '>', $a{'-o'} or die;
print {$g} "##gff-version  3\n# Sequence Data: seqnum=1;seqlen=600;seqhdr=\"c1\"\n# Model Data: version=Prodigal.v2.6.3\n";
print {$g} "c1\tProdigal_v2.6.3\tCDS\t1\t300\t10.0\t+\t0\tID=1_1;partial=10\n" if $genes;
close $g;
open my $p, '>', $a{'-a'} or die; print {$p} ">c1_1 # 1 # 300 # 1 # ID=1_1\nMKKK*\n" if $genes; close $p;
open my $d, '>', $a{'-d'} or die; print {$d} ">c1_1 # 1 # 300 # 1 # ID=1_1\nATGAAATAA\n" if $genes; close $d;
EOS
	{
		no warnings qw(redefine once);
		*main::getProgPaths = sub { return $_[0] eq 'pprodigal' ? "$tmp/bin/pprodigal"
			: Mods::IO_Tamoc_progs::getProgPaths(@_) };
	}
	eval source_sub('genePredictions');
	die $@ if $@;
	for my $genes (1, 0) {
		my $gp = "$tmp/gp$genes";
		make_path($gp);
		write_file("$gp/scaffolds.fasta.filt", ">c1\n" . ('ACGT' x 150) . "\n");
		my $cmd = &genePredictions("$gp/scaffolds.fasta.filt", "$gp/genePred/", '', $gp, '', '', 0);
		write_file("$tmp/job$genes.sh", "set -eo pipefail\n$cmd");
		local $ENV{FAKE_GENES} = $genes;
		my $out = `bash $tmp/job$genes.sh 2>&1`;
		is($? >> 8, 0, "job exits 0 with $genes gene(s)") or diag($out);
		ok(fileGZe("$gp/genePred/proteins.shrtHD.faa") && fileGZe("$gp/genePred/genes.gff"),
			"the controller sees the gene prediction of $genes gene(s) as done");
	}
};

done_testing();
