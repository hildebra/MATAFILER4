#!/usr/bin/env perl
# Audit probes for gene prediction and ContigStats (2026-12-08).
# Runs the real separateContigs.pl and the real genePredictions/contigStatsOutputsComplete
# subs from MATAF4.pl with stand-in tools. Needs Linux (WSL is fine).
# Usage: perl docs/audits/2026-12-08/probe.pl <repository root>
use strict;
use warnings;
use File::Temp qw(tempdir);
use File::Path qw(make_path);

my $root = shift or die "usage: $0 <repo root>\n";
chdir $root or die "$root: $!";
unshift @INC, $root, "$root/t/lib";
require MFTestConfig;
require Mods::GenoMetaAss; Mods::GenoMetaAss->import(qw(fileGZs fileGZe contig_stats_coverage_complete));
require Mods::IO_Tamoc_progs; Mods::IO_Tamoc_progs->import(qw(bgzfCmd));

my $tmp = tempdir(CLEANUP => 1);
sub wf { my ($p, $c) = @_; open my $h, '>', $p or die "$p: $!"; print $h $c; close $h or die }
sub exe { wf(@_); chmod 0755, $_[0] }
my $src = do { local $/; open my $h, '<', "$root/MATAF4.pl" or die; <$h> };
sub source_sub { my ($n) = @_; my ($s) = $src =~ /^(sub \Q$n\E\b[^\n]*\{.*?^\})/ms; die "no sub $n\n" unless $s; $s }

our (%preDIRs, %MFopt, %map, $JNUM, $logDir, $QSBoptHR, $baseOut, %MFglobal, $krakDeps);
$baseOut = "$tmp/"; $krakDeps = "";
%preDIRs = (dir_ContigStats => "/assemblies/metag/ContigStats/");
$JNUM = 0; $logDir = "$tmp/log/"; $QSBoptHR = {};
my %stub = ();
{ no warnings qw(redefine once); *main::getProgPaths = sub { return $stub{$_[0]} // $_[0] }; }

# ---------------------------------------------------------------- 1. empty marker tables
print "=== 1. zero marker hits: worker vs controller ===\n";
my $assD = "$tmp/AssmblGrp_1/metag"; my $inD = "$tmp/S1";
make_path("$assD/genePred", "$assD/ContigStats/FMG", "$assD/ContigStats/GTDBmg",
	"$inD/mapping", "$inD/assemblies/metag/ContigStats");
wf("$assD/scaffolds.fasta.filt", ">c1\nACGTACGTAC\n");
wf("$assD/genePred/proteins.shrtHD.faa", ">c1_1\nM*\n");
wf("$assD/genePred/genes.shrtHD.fna", ">c1_1\nATGTAA\n");
wf("$assD/genePred/genes.gff", "");
wf("$inD/mapping/done.sto", "S1-smd.bam\n");
wf("$assD/ContigStats/FMG/FMGids.txt", "");                 # FMG_rwk.pl with no *.IDs.txt
wf("$assD/ContigStats/GTDBmg/marker_genes_meta.tsv", "");   # extract_gtdb_mg -l -m, no hits
my $worker = `$^X -I$root -I$root/t/lib -MMFTestConfig secScripts/assemblies/separateContigs.pl -inD $inD -assD $assD -subparts FG -smplID S1 -tmpD $tmp/scratch 2>&1`;
print "worker exit=", $? >> 8, "\n$worker";
%MFopt = (map2Assembly => 0, kmerPerGene => 0); %map = (S1 => {hasPrimaryRds => 0});
eval source_sub('contigStatsOutputsComplete'); die $@ if $@;
print "controller contigStatsOutputsComplete(FG) = ", contigStatsOutputsComplete($inD, $assD, 'FG', 1, 'S1', 0), "\n";
wf("$assD/ContigStats/FMG/FMGids.txt", "c1_1 COG0012\n");
wf("$assD/ContigStats/GTDBmg/marker_genes_meta.tsv", "c1_1\tPF00001\n");
print "controller with one row each          = ", contigStatsOutputsComplete($inD, $assD, 'FG', 1, 'S1', 0), "\n";

# ---------------------------------------------------------------- 2. ContigStats without mapping
print "\n=== 2. -mapReadsOntoAssembly 0: ContigStats for markers only ===\n";
unlink "$inD/mapping/done.sto";
unlink "$assD/ContigStats/FMG/FMGids.txt", "$assD/ContigStats/GTDBmg/marker_genes_meta.tsv";
$worker = `$^X -I$root -I$root/t/lib -MMFTestConfig secScripts/assemblies/separateContigs.pl -inD $inD -assD $assD -subparts sgFG -smplID S1 -tmpD $tmp/scratch 2>&1`;
print "worker exit=", $? >> 8, "\n$worker";
print "controller contigStatsOutputsComplete = ", contigStatsOutputsComplete($inD, $assD, 'asgFG', 1, 'S1', 0), "\n";

# ---------------------------------------------------------------- 3. gene prediction job
print "\n=== 3. gene prediction job script ===\n";
%MFopt = (GenePredGZ => 1, DoEukGenePred => 0);
my $fakeProdigal = "$tmp/pprodigal";
# stand-in: writes what prodigal writes for an assembly in which it finds no gene
exe($fakeProdigal, <<'EOS');
#!/usr/bin/env perl
my %a;
for (my $i = 0; $i < @ARGV; $i++) { $a{$ARGV[$i]} = $ARGV[$i+1] if $ARGV[$i] =~ /^-/ }
my $genes = $ENV{FAKE_GENES} // 0;
open my $g, '>', $a{'-o'} or die; print $g "##gff-version  3\n# Sequence Data: seqnum=1;seqlen=600;seqhdr=\"c1\"\n# Model Data: version=Prodigal.v2.6.3;run_type=Metagenomic\n";
print $g "c1\tProdigal_v2.6.3\tCDS\t1\t300\t10.0\t+\t0\tID=1_1;partial=10\n" if $genes;
close $g;
open my $p, '>', $a{'-a'} or die; print $p ">c1_1 # 1 # 300 # 1 # ID=1_1\nMKKK*\n" if $genes; close $p;
open my $d, '>', $a{'-d'} or die; print $d ">c1_1 # 1 # 300 # 1 # ID=1_1\nATGAAAAAAAAATAA\n" if $genes; close $d;
EOS
$stub{pprodigal} = $fakeProdigal;
eval source_sub('genePredictions'); die $@ if $@;
for my $genes (1, 0) {
	my $gp = "$tmp/gp$genes"; make_path($gp);
	wf("$gp/scaffolds.fasta.filt", ">c1\n" . ("ACGT" x 150) . "\n");
	my $cmd = &genePredictions("$gp/scaffolds.fasta.filt", "$gp/genePred/", "", $gp, "", "", 0);
	wf("$tmp/job$genes.sh", "set -eo pipefail\n$cmd");
	local $ENV{FAKE_GENES} = $genes;
	my $log = `bash $tmp/job$genes.sh 2>&1`; my $rc = $? >> 8;
	my @out = map { s{^\Q$gp/genePred/\E}{}r } glob("$gp/genePred/*");
	print "assembly with $genes gene(s): job exit=$rc; published: @out\n";
	print "  controller boolGenePredOK = ", (fileGZe("$gp/genePred/proteins.shrtHD.faa") && fileGZe("$gp/genePred/genes.gff") ? 1 : 0), "\n";
}

# ---------------------------------------------------------------- 4. -predictEukGenes 1
print "\n=== 4. -predictEukGenes 1 ===\n";
%MFopt = (GenePredGZ => 1, DoEukGenePred => 1);
my $gp = "$tmp/gpEuk"; make_path($gp); wf("$gp/scaffolds.fasta.filt", ">c1\nACGT\n");
eval { &genePredictions("$gp/scaffolds.fasta.filt", "$gp/genePred/", "", $gp, "", "", 1) };
print "controller died with: $@";
