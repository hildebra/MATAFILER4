#!/usr/bin/env perl
#uses a multi sample assembly to bin contigs with metabat
# perl /g/bork3/home/hildebra/dev/Perl/reAssemble2Spec//MGS.pl /g/scb/bork/hildebra/SNP/GCs/alienGC2/ /local/bork/hildebra/MB2test/ /g/scb/bork/hildebra/SNP/GCs/alienGC2/Canopy2/clusters.txt
# perl /g/bork3/home/hildebra/dev/Perl/reAssemble2Spec//helpers/MGS/compoundBinning.pl /g/scb/bork/hildebra/SNP/GCs/DramaGCv5/ /local/bork/hildebra/MB2test/ /g/scb/bork/hildebra/SNP/GCs/DramaGCv5/Canopy4_AC/clusters.txt
#perl /hpc-home/hildebra/dev/Perl/MATAF3//MGS.pl -GCd /g/bork3/home/hildebra/data/SNP/GCs/alienGC2/ -tmp /scratch/hildebra//GC/GC_Chicken//MAGs/ -nc 24 -canopies /g/bork3/home/hildebra/data/SNP/GCs/alienGC2/Canopy2/clusters.txt

use warnings;
use strict;
use Data::Dumper;
use Getopt::Long qw( GetOptions );
use File::Path qw(make_path remove_tree);
use File::Basename qw(dirname);
use File::Spec;
use Cwd qw(abs_path);

#.12: checkm2, mem optimizations
#.13: semiBin included
#.14: proGenomes3 added
#.15: GTDBmg added
#.17: process streamlining, HDD usage updates
#.18: updated to "jelly core" MGS clustering, advanced stats on MGS
#.19: set GTDBmg as default, strain resolution updated
#.20: added .LCA MG info to proritize MAGs ("tax clean" MAGs)
#.22: -outD flag. complete rework of clusterMAGs.pl script (single processing)
#.23: clusterMAG binary
#.24: no-canopy fix
#.25: 9.12.23: added extraction of representative MGS genome in contigs (highest qual MAG)
#.26: 13.8.24: added -genomesPerFamily flag & function
#.27: 12.11.24: removed necessity for -canopies flag
#.28: 28.12.25: multi scaling flags for strainScr1 added
#.31: propagate catalog identity and store validated checkpoint manifests
#.32: remove deprecated hierarchical/deep-correlation post-clustering path
#.33: harden sparse Canopy/MAG/MGS outcomes, singleton output, weighted resumes, and phylogeny skips
#.34: restore the documented GTDB default and fingerprint workflow-defining checkpoint options
#.35: invalidate stale input-derived products and validate sparse/downstream outputs before resuming
#.36: consolidate repetitive MAG diagnostics and make stage progress easier to scan
#.37: launch the between-MGS tree immediately after Stage I and defer only its
#     abundance-dependent visualization.
#.38: exclude samples marked SMPL.empty before resolving assembly-group paths
#.39: stream large MGS inputs/outputs and record per-job wall time and peak RSS
#.40: announce startup before configuration and input metadata loading
#.41: use the clusterMAGs binary directly unless the Perl compatibility path is requested
#.42: consume the clusterMAGs binary's compressed MAG report without recompressing it
#.43: precompute catalogue-validated mosaic loci and consolidated outgroups
#.44: remove inline timing wrappers; rely on scheduler sacct accounting
#.45: standardize MAGvsGC.txt.gz in the Bin_<binner> directory
#.46: use the catalog map manifest/identity and isolate binner-specific annotations
#.47: build the between-MGS tree from the selected FMG or predefined GTDB markers
#.48: keep mosaic catalogues, diagnostics, and logs in the binner-local mosaic directory
#.49: bulk-align only genes with mosaic or outgroup comparison potential
#.50: allow strain analysis to run without mosaic preprocessing
#.52: add HPC filesystem checks, durable controller records, bounded filesystem
#     retries, and atomic publication for recovery-critical files
#.53: remove local executable checks that reject environment-wrapped tool commands
#.54: consolidate controller lifecycle and no-usable-MGS state records
#.55: enter tree-only strain resume only after durable Phase-I completion
#.56: per-MAG function tables for every MGS with yoke (-funcTables), after the MGS and the
#     catalogue annotations are final
#.57: GTDB-Tk gets one skani sketch folder per data path (sketches from another
#     GTDBtk_DB path crashed classify_wf); GTDBTK_DATA_PATH also in an active MF4gtdbtk
#.58: the between-MGS tree job (between_phylo/btw<set>tree.sh) draws the tree PDF itself once
#     the MGS abundance table is ready; btw<set>treeViz.sh beside it replaces
#     LOGandSUB/interMGSphyloViz.sh for a tree that finished first
#.59: the tree PDF (MGSTree_visual.R) fills its page: page and fonts scale with the MGS,
#     a lone very long branch is drawn shortened, labels no longer overlap
#.60: the strain launcher marks within_phylo as strain output, so a first strain run
#     (-onlySubmit 0) no longer stops with "Refusing to remove unowned custom output directory";
#     -SNPcaller CL3 (Clair3) is accepted and forwarded

my $MGSpipelineVersion = '0.60'; # a string: as a number it reads "0.6" in output and checkpoints
# Earlier releases whose checkpoints this release reuses unchanged: each changed only
# controller steps downstream of the checkpointed stages (0.55, 0.60: strain launcher;
# 0.56: added the function table stage; 0.58, 0.59: tree drawing), or let a failing
# stage run (0.57: GTDB sketches).
my %compatibleCheckpointReleases = map { $_ => 1 } qw(0.54 0.55 0.56 0.57 0.58 0.59);
my $clusterID = 95;
my %checkpointParameters;
my %stageCheckpointContract = (
	'extract-bin-contigs' => 1,
	'gtdb-taxonomy'       => 1,
	'mgs-function-tables' => 1,
);
my %stageCheckpointCompatibilityLogged;
my %funcTablesCheckpointParameters; #schemes and annotation fingerprints of the function table stage

use Mods::FlagReference qw(printFlagHelp helpRequested);
use Mods::IO_Tamoc_progs qw(getProgPaths);
use Mods::GenoMetaAss qw(getDirsPerAssmblGrp getAssemblPath systemW gzipopen);
use Mods::Subm qw(qsubSystem emptyQsubOpt qsubSystemJobAlive);
use Mods::TamocFunc qw(checkMF);
use Mods::Binning qw (getBinSubdirName createBin2 createBinCtgs runCheckM runCheckM2 createBinFAA MB2assignedBinIds);
use Mods::Checkpoint qw(write_checkpoint checkpoint_valid read_checkpoint);
use Mods::WorkflowResilience qw(
	retry_unlink retry_rename atomic_write_text
	write_workflow_record acquire_workflow_lock preflight_directory preflight_capacity
);
use Mods::CatalogPaths qw(catalog_identity resolve_catalog_maps filter_catalog_maps);
use Mods::FuncTables qw(
	default_function_table_schemes function_table_scheme_names parse_function_table_list
	function_table_scheme function_table_stage_stones plan_function_tables
);

sub getGoodMBstats;
sub printL;
sub CanopyPrep;
sub _representative_contig_outputs_valid;

$| = 1;
my $mgsWorkflowActive = 0;
my $mgsWorkflowStage = 'startup';
my $mgsWorkflowStatePath = '';
my $mgsWorkflowStatus = 'running';
my $mgsWorkflowReason = '';
my $legacyMgsHeartbeatPath = '';
my $legacyMgsFailurePath = '';
my $legacyNoMGSStone = '';

END {
	my $exitStatus = $?;
	if ($mgsWorkflowActive) {
		if ($exitStatus == 0) {
			$mgsWorkflowStatus = 'completed' if $mgsWorkflowStatus eq 'running';
			$mgsWorkflowReason = '' if $mgsWorkflowStatus eq 'completed';
		} else {
			$mgsWorkflowStatus = 'failed';
			$mgsWorkflowReason = $@ || "controller exit status $exitStatus";
		}
		_mgs_write_workflow_state();
	}
	$? = $exitStatus;
}

#answered before the first getProgPaths() below, so -help needs no site config
if (helpRequested(@ARGV)) {
	printFlagHelp(
		script  => "MGS.pl",
		version => $MGSpipelineVersion,
		usage   => ["MGS.pl -GCd DIR [options]",
			"MGS.pl -help | -h | -?"],
		summary => "MGS/MAG dereplication, abundance and taxonomy on a finished gene catalog, "
			."plus optional orchestration of the within-MGS strain workflow.",
		exit    => 1,
	);
}

print "Starting MGS pipeline v$MGSpipelineVersion; parsing configuration before loading inputs.\n";

#my $metab2Bin = getProgPaths("metabat2");



#add this? https://www.ncbi.nlm.nih.gov/pmc/articles/PMC4748697/figure/fig-1/
my $inD = "";#$ARGV[0];
my $outD = "";

#$inD.="/" unless($inD =~ m/\/$/);
my $doSubmit = 1;
my $numCore = 4;
my $canCore = 12;
my $memG = 150;#used only for binner
my $legacyV = 0;#legacy (pre Dec `22) parameters
my $perlClusterMAGs = 0; #compatibility/debug implementation; binary is the default
my $doStrains = 0;
my $redo = "none";
my $prepareMosaicLoci = 1;
my $SNPcaller = "MPI";
my $tmpD = ""; 
my $canopyF = "";
my $nodeTmpD = getProgPaths("nodeTmpDir");
my $useCheckM2 = 0; my $useCheckM1 = 1;
my $binSpeciesMG = 2; #defaults to semibin
my $ignoIncomplMAGs = 1; #if 1, will ignore if no Bin in MF3
my $useGTDBmg = "FMG";
my $treeMGset = "FMG"; #between-MGS tree markers, independent of -MGset: 40 FMGs are far faster than GTDB's 120
my $wait4stone = "";
my $wait4stoneTimeout = 86400;
my $wait4funcStone = ""; #FuncAssign (diamond) checkpoint of the gene catalogue; geneCat.pl passes it
my $funcTablesSpec = default_function_table_schemes(); #annotation schemes for per-MAG function tables (yoke); 0 = none
my $funcTablesModules = "BSB,GBM"; #yoke bundled module sets scored for KEGG ortholog schemes; 0 = none
my $useWeightedMGSscores = 1;
my $doBinCtgsPerFam =0 ; #extract bins for each family (or assembly_grp/sample if family missing)
my $customBinFile = ""; #overrides default per GC global behaviour


my $stopAfterCluster = 0; #DEBUG flag!!

#options to pipeline..
GetOptions(
	"GCd=s"      => \$inD, 				#gene catalog dir
	"clusterID=i" => \$clusterID,			#gene-catalog clustering identity percentage
	"outD=s"     => \$outD,				#defaults to $inD/Bin_<binner>/ (Bin_SB, Bin_SC, ... from -binSpeciesMG)
	"tmp=s" => \$tmpD,					#temp dir
	"submit=i" => \$doSubmit,			#1:submit jobs, 0: dry run. Default: 1
	"canopies=s" => \$canopyF,			#location of canopy clustering output file (clusters.txt)
	"smallCores=i" => \$numCore,		#cores used for normal jobs (not intensive)
	"bottleneckCores=i" => \$canCore,	#cores for compute intensive jobs
	"MGset=s" => \$useGTDBmg,			#GTDB or FMG, which marker genes are used? Default: FMG
	"treeMGset=s" => \$treeMGset,		#FMG or GTDB markers for the between-MGS tree (independent of -MGset). Default: FMG
	"wait4stone=s" => \$wait4stone,     #eggNOG-mapper checkpoint of the catalogue; the strain workflow and the eggNOG-mapper function tables wait for it
	"wait4stoneTimeout=i" => \$wait4stoneTimeout, #maximum wait in seconds; 0 retains unlimited waiting
	"wait4funcStone=s" => \$wait4funcStone, #wait for this FuncAssign (diamond) checkpoint before the function tables
	"funcTables=s" => \$funcTablesSpec, #annotation schemes for per-MAG function tables of each MGS (yoke); 0: none
	"funcTablesModules=s" => \$funcTablesModules, #yoke module sets scored for KEGG ortholog schemes; 0: none
	"mem=i" => \$memG,					#memory used for intensive jobs
	"strains=i" => \$doStrains,			#1: calc instra species strain phylogenies. Default: 0
	"redo=s" => \$redo,				#rebuild mode: none, cluster, tax, tree, input, or all
	"prepareMosaicLoci=i" => \$prepareMosaicLoci, #1: confirm mosaic loci/outgroups before strain analysis; 0: keep seed clusters separate
	"SNPcaller=s" => \$SNPcaller,		#strain SNP caller: MPI or FB. Default: MPI
	"useCheckM2=i" => \$useCheckM2,		#CheckM2 default qual checking of MAGs/MGS
	"useCheckM1=i" => \$useCheckM1,		#CheckM default qual checking of MAGs/MGS
	"binSpeciesMG=i" => \$binSpeciesMG,	#0=no, 1=metaBat2, 2=SemiBin, 3: MetaDecoder, 4 ,5
	"ignoreIncompleteMAGs=i" => \$ignoIncomplMAGs,	#1: assemblies without MAG calculations are ignored. Default: 1
	"legacy=i" => \$legacyV,			#1: use legacy code as pre Dec `22 (clustering is a bit more muddy, reported abundances slightly different, remember to use -MGset FMG). No longer supported. Default: 0
	"perlClusterMAGs!" => \$perlClusterMAGs,	#explicit compatibility/debug path; default uses the clusterMAGs binary directly
	"genomesPerFamily=i" => \$doBinCtgsPerFam,
	#"customBinFile=s" => \$customBinFile, #take all genes per bin from this file -> need to go to withinStr.pl
) or die "Invalid MGS.pl options\n";
die "Unexpected positional arguments: @ARGV\n" if @ARGV;

#check all correct
checkMF();
die "Select exactly one quality checker: -useCheckM1 1 -useCheckM2 0, or vice versa\n"
	unless ($useCheckM1 ? 1 : 0) + ($useCheckM2 ? 1 : 0) == 1;
die "-wait4stoneTimeout must be zero or a positive number of seconds\n" if $wait4stoneTimeout < 0;
die "Core and memory requests must be positive\n" unless $numCore > 0 && $canCore > 0 && $memG > 0;
die "-binSpeciesMG must be one of 1..5\n" unless $binSpeciesMG >= 1 && $binSpeciesMG <= 5;
die "-clusterID must be between 1 and 100\n" unless $clusterID >= 1 && $clusterID <= 100;
die "-prepareMosaicLoci must be 0 or 1\n"
	unless $prepareMosaicLoci == 0 || $prepareMosaicLoci == 1;
die "-SNPcaller must be one of: MPI, FB, CL3\n"
	unless $SNPcaller eq "MPI" || $SNPcaller eq "FB" || $SNPcaller eq "CL3";
die "-redo must be one of: none, cluster, tax, tree, input, all\n"
	unless grep { $redo eq $_ } qw(none cluster tax tree input all);
my @funcTableSchemes = parse_function_table_list($funcTablesSpec, '-funcTables scheme',
	function_table_scheme_names());
my @funcTableModuleSets = parse_function_table_list($funcTablesModules, '-funcTablesModules set');
my $rewrClusterMAGs = $redo eq 'cluster' || $redo eq 'all';
my $rewrTAX = $redo eq 'tax' || $redo eq 'all';
my $strainRedo = $redo =~ /^(?:tree|input|all)$/ ? $redo : 'none';

#die "$useCheckM2 $useCheckM1\n";

die "-MGset option has to be \"GTDB\" or \"FMG\"\n" unless ($useGTDBmg eq "GTDB" || $useGTDBmg eq "FMG");
die "-treeMGset option has to be \"GTDB\" or \"FMG\"\n" unless ($treeMGset eq "GTDB" || $treeMGset eq "FMG");

%checkpointParameters = (
	cluster_id             => $clusterID,
	pipeline_version       => $MGSpipelineVersion,
	marker_set             => $useGTDBmg,
	binner                 => $binSpeciesMG,
	quality_checker        => $useCheckM2 ? 'checkm2' : 'checkm1',
	legacy_mode            => $legacyV ? 1 : 0,
	perl_cluster_mags      => $perlClusterMAGs ? 1 : 0,
	weighted_mgs_scores    => $useWeightedMGSscores ? 1 : 0,
	ignore_incomplete_mags => $ignoIncomplMAGs ? 1 : 0,
	genomes_per_family     => $doBinCtgsPerFam ? 1 : 0,
	canopy_file            => $canopyF,
);

die "Needs input dir arg (-GCd)!" if ($inD eq "");
die "Gene catalog directory does not exist: $inD\n" unless -d $inD;
die "-legacy is no longer supported\n" if $legacyV;
$inD = abs_path($inD);
$inD .= "/" unless $inD =~ m{/$};
my $catalogIdentity = catalog_identity($inD);
#die "$doStrains\n";
#set up basic structures
$tmpD = $inD."/tmp/" if ($tmpD eq "");
$tmpD = File::Spec->rel2abs($tmpD);
$tmpD .= "/" unless $tmpD =~ m{/$};
$tmpD .= "$catalogIdentity/";
my $QSBoptHR = emptyQsubOpt($doSubmit,"");
my %QSBopt = %{$QSBoptHR};

my $singleSample = 0;

die "No MGS set: -binSpeciesMG 0 \n" if ($binSpeciesMG == 0);
my $BinnerShrt = getBinSubdirName($binSpeciesMG);

#my $BinnerShrt = "MB2";
#if ($binSpeciesMG == 2){$BinnerShrt = "SB";}#SemiBin
#if ($binSpeciesMG == 3){$BinnerShrt = "MD";}
my $COGdir = "FMG";
if ($useGTDBmg eq "GTDB"){ 
	$COGdir = "GTDBmg";
}

$outD = $inD."/Bin_$BinnerShrt/" if ($outD eq "");
$outD = File::Spec->rel2abs($outD);
$outD .= "/" unless ($outD =~ m/\/$/);
my $logDir = $outD."LOGandSUB/";
my $annoDir = $outD."Annotation/";
#checkpoints
my $chkpDir = "$logDir/checkpoints/"; 
my $checkpointWriter = dirname(abs_path($0))."/../helpers/writeCheckpoint.pl";
my $ABmgsSton = "$chkpDir/abund.mgs.stone";
my $ABmgsSton2 = "$chkpDir/abund.mgs_core.stone";
my $st1ston = "$chkpDir/Stage1.stone";
my $iniMB2sto = "$chkpDir/$BinnerShrt.cm.stone";
my $GTDBtaxSto = "$chkpDir/GTDBTK.stone";
my $BinExtrSto = "$chkpDir/BinExtr.stone";
my $funcTablesSto = "$chkpDir/funcTables.stone";
my $funcTablesDir = "$annoDir/FunctionTables/";
$legacyNoMGSStone = "$chkpDir/no-usable-mgs.stone";
my $noMGSReport = "$outD/NO_MGS.txt";

#main guide files for MGS
my $finalClusters2 = "$outD/$BinnerShrt.clusters";
my $finalClustersW = "$outD/$BinnerShrt.Wclusters"; #unweighted verssion..
my $finalClustersFilt = $finalClusters2.".core";


if (-e "$inD/LOGandSUB/inmap.txt"){ #this is the outdir of a whole MATAFILER run, or geneCat, doesn't matter
	$singleSample = 0;
	print "Compound Assembly MetaBatting..\n";
} 

make_path($tmpD, $outD, $logDir, $annoDir, $chkpDir);

$mgsWorkflowStatePath = "$logDir/MGS.state.tsv";
$legacyMgsHeartbeatPath = "$logDir/MGS.heartbeat.tsv";
$legacyMgsFailurePath = "$logDir/MGS.failure.tsv";
$mgsWorkflowActive = 1;
$SIG{TERM} = sub { die "MGS controller received SIGTERM\n" };
$SIG{INT} = sub { die "MGS controller received SIGINT\n" };
$SIG{HUP} = sub { die "MGS controller received SIGHUP\n" };
_mgs_workflow_stage('preflight');
preflight_directory($outD, 'MGS output directory');
preflight_directory($tmpD, 'MGS temporary directory');
preflight_capacity($outD, 'MGS output filesystem');
preflight_capacity($tmpD, 'MGS temporary filesystem');
die "Checkpoint writer is missing: $checkpointWriter\n" unless -f $checkpointWriter;


my $GCd = $inD;
my $mapF = resolve_catalog_maps($GCd);
$checkpointParameters{catalog_identity} = $catalogIdentity;

open LOG, '>', "$logDir/pipeline.log" or die "Cannot open $logDir/pipeline.log: $!\n";
printL "=====================================================\n";
printL "MGS pipeline v$MGSpipelineVersion\n";
printL "Mode: " . ($doSubmit ? "submit" : "dry run") . "; scheduler: $QSBopt{qmode}\n";
printL "Legacy parameter mode: " . ($legacyV ? "yes" : "no") . "\n";
printL "Inputs: gene catalog=$inD; map=$mapF\n";
printL "Paths: output=$outD; temporary=$tmpD; log=$logDir/pipeline.log\n";
printL "Clustering: binner=$BinnerShrt; marker set=$useGTDBmg; identity=$clusterID%; weighted scores="
	. ($useWeightedMGSscores ? "yes" : "no") . "\n";
printL "MAG clustering engine: "
	. ($perlClusterMAGs ? "Perl compatibility path (explicitly enabled)" : "clusterMAGs binary") . "\n";
printL "Quality: " . ($useCheckM2 ? "CheckM2" : "CheckM1")
	. "; ignore incomplete MAGs=" . ($ignoIncomplMAGs ? "yes" : "no") . "\n";
printL "Resources: standard cores=$numCore; bottleneck cores=$canCore; binner memory=${memG}G\n";
printL "Optional analyses: strains=" . ($doStrains ? "yes" : "no")
	. "; mosaic checks=" . ($prepareMosaicLoci ? "yes" : "no")
	. "; strain SNP caller=$SNPcaller"
	. "; family genomes=" . ($doBinCtgsPerFam ? "yes" : "no") . "\n";
printL "Function tables (yoke): "
	. (@funcTableSchemes
		? join(",", @funcTableSchemes) . "; module sets="
			. (@funcTableModuleSets ? join(",", @funcTableModuleSets) : "none")
		: "none")
	. "\n";
printL "Requested rebuilds: redo=$redo; clustering=" . ($rewrClusterMAGs ? "yes" : "no")
	. "; taxonomy=" . ($rewrTAX ? "yes" : "no") . "; strains=$strainRedo\n";
printL "Requested Canopy assignments: $canopyF\n" if $canopyF ne "";
printL "Configuration accepted; checking catalogue metadata...\n";

# Fast provenance fingerprints for the primary biological inputs.  Size plus
# mtime avoids hashing very large catalogues on every resume while detecting
# normal replacements and rewrites.
my @checkpointInputs = (
	['matrix',      "$GCd/Matrix.mat.gz"],
	['catalog_fna', "$GCd/compl.incompl.$clusterID.fna"],
	['catalog_faa', "$GCd/compl.incompl.$clusterID.prot.faa"],
);
my $mapIndex = 0;
push @checkpointInputs, ["map_".$mapIndex++, $_] for grep { length } split /,/, $mapF;
push @checkpointInputs, ['canopy', $canopyF] if length($canopyF) && -e $canopyF;
for my $input (@checkpointInputs) {
	my ($label, $path) = @$input;
	my @stat = stat($path);
	die "Cannot fingerprint required MGS input $path\n" unless @stat;
	$checkpointParameters{"${label}_size"} = 0 + $stat[7];
	$checkpointParameters{"${label}_mtime"} = 0 + $stat[9];
}

my $profileSamples = _matrix_sample_count("$GCd/Matrix.mat.gz");
my $numSamples = $profileSamples;
my (%map, %DOs, @emptySamples, @DoosD);
my ($hrM, $rawNumSamples, $inputMetadataLoaded) = (undef, 0, 0);
my $loadInputMetadata = sub {
	return if $inputMetadataLoaded;
	printL "Loading mapping metadata required for unfinished MGS work...\n";
	my ($hrD, $loadedMap) = getDirsPerAssmblGrp($mapF);
	%map = %{$loadedMap};
	%DOs = %{$hrD};
	$rawNumSamples = scalar(@{$map{opt}{smpl_order}});
	@emptySamples = _exclude_empty_samples(\%DOs, \%map);
	$hrM = \%map;
	@DoosD = sort keys %DOs;
	$numSamples = scalar(@{$map{opt}{smpl_order}});
	die "No non-empty samples were found in the mapping input: $mapF\n" unless $numSamples;
	$checkpointParameters{empty_samples} = join(",", @emptySamples);
	$inputMetadataLoaded = 1;
};
my $useCanopies=1;
if ($profileSamples<10 || $canopyF eq ""){$useCanopies=0;}
if ($useCanopies && !-s $canopyF) {
	warn "Requested Canopy assignments are missing or empty; continuing without Canopy MGS: $canopyF\n";
	$useCanopies = 0;
}

my @existingClusterProducts = grep { -e $_ } (
	glob("$outD/$BinnerShrt.clusters*"),
	glob("$outD/$BinnerShrt.Wclusters*"),
);
my @stage1AssignmentFiles = ($finalClusters2, "${finalClusters2}UW", $finalClustersW);
my $stage1AssignmentsPresent = grep { _mgs_count($_, 1) } @stage1AssignmentFiles;
my $stage1CheckpointValid = _checkpoint_valid_for_resume($st1ston);
# The primary assignments are the expensive Stage I product; .core is a cheap
# derivative regenerated below.  Weighted handoff files are also recoverable.
# The explicit -redo cluster option remains the way to discard assignments after
# an input change.
my $stage1ResumeValid = !$rewrClusterMAGs && $stage1AssignmentsPresent;
if ($stage1ResumeValid && !$stage1CheckpointValid) {
	printL "Stage I checkpoint is missing or differs from the current inputs/outputs; retaining existing MGS assignments for recovery. Use -redo cluster to rebuild them.\n";
}
$loadInputMetadata->() unless $stage1ResumeValid;
my $stage1ProvenanceInvalid =
	@existingClusterProducts && !$stage1ResumeValid && !_checkpoint_valid($st1ston);
warn "Existing MGS clustering does not match the current inputs/options; invalidating it before reclustering\n"
	if $stage1ProvenanceInvalid && !$rewrClusterMAGs;

if ($inputMetadataLoaded) {
	printL "Input metadata loaded successfully.\n";
	printL "Canopy assignments: $canopyF\n" if ($canopyF ne "" && $useCanopies);
	if (!$useCanopies){
		my $reason = $profileSamples < 10 ? "N<10 matrix samples (N=$profileSamples)" : "no usable Canopy assignment file";
		printL "No Canopies used: $reason\n";
	}
	if (@emptySamples) {
		printL "Excluded " . scalar(@emptySamples)
			. " sample(s) marked SMPL.empty: " . join(", ", @emptySamples) . "\n";
	}
	printL "Samples in map: $rawNumSamples; eligible non-empty samples: $numSamples; "
		. "abundance profiles in matrix: $profileSamples\n";
} else {
	printL "Reusing existing $BinnerShrt MGS clusters; deferring assembly-group and MAG availability checks.\n";
}
printL "=====================================================\n";
_mgs_workflow_stage('stage-1-clustering');
my $cmSuffix = ".cm"; $cmSuffix = ".cm2" if ($useCheckM2); 

my $invalidateMGSDerivatives = sub {
	# strain_within keeps this sibling lock for its complete parent lifetime.
	# Acquire the identical lock before invalidating anything, including when
	# within_phylo is currently absent, so a clustering redo cannot partially
	# delete an active strain generation or its upstream tree inputs.
	my $strainOutput = "$outD/within_phylo/";
	my $lockBase = File::Spec->canonpath(File::Spec->rel2abs($strainOutput));
	$lockBase =~ s{[\\/]+\z}{};
	my $strainLockPath = "$lockBase.strain_within.lock";
	my $host = $ENV{HOSTNAME} // $ENV{HOST} // 'unknown';
	my $job = $ENV{SLURM_JOB_ID} // $ENV{JOB_ID} // $ENV{LSB_JOBID} // 'none';
	my $strainInvalidationLock = acquire_workflow_lock(
		$strainLockPath,
		label => "MGS derivative invalidation for $strainOutput",
		owner => join(' ', "pid=$$", "host=$host", "job=$job",
			'started='.time, "redo=$redo"),
	);

	for my $derived ($finalClustersFilt, "${finalClustersFilt}.cnts", "${finalClusters2}.ext") {
		retry_unlink($derived, label => 'invalidate MGS assignment derivative')
			if -e $derived;
	}
	for my $checkpoint ($st1ston, $GTDBtaxSto, $BinExtrSto, $ABmgsSton, $ABmgsSton2, $funcTablesSto) {
		retry_unlink($checkpoint, label => 'invalidate downstream MGS checkpoint')
			if -e $checkpoint;
	}
	# The Mosaic catalogue is derived from the invalidated MGS clusters and is
	# otherwise reused verbatim by strain_within.pl. Function tables describe
	# the MAGs of the old MGS.
	for my $phyloDir ("$outD/between_phylo", "$outD/within_phylo", "$outD/mosaic", $funcTablesDir) {
		remove_tree($phyloDir) if -d $phyloDir;
	}
};

my $activatedOnlyWeighted = 0;
my $recoverMissingActiveMGS = sub {
	return if _mgs_count($finalClusters2);
	my $weightedCount = _mgs_count($finalClustersW);
	my $preservedCount = _mgs_count("${finalClusters2}UW");
	return unless $weightedCount || $preservedCount;

	$invalidateMGSDerivatives->();
	if ($useWeightedMGSscores && $preservedCount && $weightedCount) {
		warn "Completing an interrupted weighted MGS handoff\n";
		retry_rename($finalClustersW, $finalClusters2,
			label => "complete weighted MGS assignment handoff");
	} elsif ($preservedCount) {
		warn "Restoring preserved unweighted MGS assignments after an incomplete weighted handoff\n";
		retry_rename("${finalClusters2}UW", $finalClusters2,
			label => "restore unweighted MGS assignments");
	} else {
		warn "Activating the only available weighted MGS assignments\n";
		retry_rename($finalClustersW, $finalClusters2,
			label => "activate weighted MGS assignments");
		$activatedOnlyWeighted = 1;
	}
};

my $ph1flag = $stage1ResumeValid ? 0 : 1;
# Any Stage I rebuild starts without old derivatives, even when a legacy
# checkpoint recorded only a surviving .core file and therefore looked valid.
if ($ph1flag) {
	for my $file (glob("$outD/$BinnerShrt.clusters*"), glob("$outD/$BinnerShrt.Wclusters*")) {
		retry_unlink($file, label => 'invalidate stale MGS cluster product') if -f $file;
	}
	$invalidateMGSDerivatives->();
	retry_unlink($noMGSReport, label => 'remove stale no-MGS report') if -e $noMGSReport;
}
$recoverMissingActiveMGS->() unless $ph1flag;
#my $FMGsubs = `wc -l $GCd/Matrix.$COGdir.mat | cut -f1 -d' '`; chomp $FMGsubs; $FMGsubs = int($FMGsubs);
# a whole lot faster.. but imprecise!
if ($ph1flag) {
	my @marker_lca_files = glob("$GCd/$COGdir/*.LCA");
	die "No marker-gene LCA files found in $GCd/$COGdir\n" unless @marker_lca_files;
	my $FMGsubs = _count_lines_up_to(20, @marker_lca_files);
	if ($FMGsubs < 20) {
		_finish_without_mgs("only $FMGsubs marker-gene LCA assignments were available for $profileSamples abundance profile(s)", $noMGSReport)
			if $profileSamples < 10;
		die "$GCd/$COGdir/*.LCA suspiciously small (N=$FMGsubs)\nPlease ensure correctness\n";
	}
} #$GCd/Matrix.$COGdir.mat
#die;
my $usableCanopyCount = 0;
if ($ph1flag && $useCanopies) {
	my $CanoDir = $canopyF;$CanoDir=~s/\/[^\/]+$/\//; $CanoDir .= "Bins/";
	#die "$CanoDir";
	$usableCanopyCount = CanopyPrep($canopyF,$CanoDir);
	if ($usableCanopyCount) {
		$canopyF .= ".filt";
	} else {
		warn "No Canopy MGS passed size/quality preparation; continuing with MAGs only\n";
		$useCanopies = 0;
	}
}

#check that really all cm 's are there
my $cnt=0; my @missedMAGs=(); my $usableMAGcount=0;
if ($ph1flag) {
	printL "Checking $BinnerShrt MAG availability across " . scalar(@DoosD) . " assembly groups\n";
	foreach my $Doo (@DoosD){
	my @paths = @{$DOs{$Doo}{wrdir}};#split /,/,$allPaths;
	my @smplIDs = @{$DOs{$Doo}{SmplID}};#split /,/,$smplIDtmp;
	my $metaGD = getAssemblPath($paths[-1]);
	my $MBout = "$metaGD/Binning/$BinnerShrt/$smplIDs[-1]";
	if ($ignoIncomplMAGs && (!-e $MBout || -s $MBout ==0 ) ){
		push (@missedMAGs, $smplIDs[-1]);
		next; 
	}
	#check if maybe emtpy Bin?
	if (!-e "$MBout$cmSuffix" ){
		_touch_empty_file("$MBout$cmSuffix") if _bin_assignments_are_empty($MBout);
	}
	die "Bin $MBout seems incomplete\n" unless (-e "$MBout$cmSuffix" && -e "$MBout.assStat");
	my ($bin_assignments, $bin_quality) = MB2assignedBinIds($MBout, "$MBout$cmSuffix");
	for my $bin (keys %{$bin_assignments}) {
		next unless exists $bin_quality->{$bin};
		$usableMAGcount++
			if $bin_quality->{$bin}{compl} >= 60 && $bin_quality->{$bin}{conta} <= 10;
	}
		$cnt++;
	}
	printL "MAG availability summary: $cnt usable assembly group(s), "
	. scalar(@missedMAGs) . " missing/empty, $usableMAGcount bin(s) passed the 60% completeness/10% contamination screen\n";
if (@missedMAGs) {
	my @examples = @missedMAGs > 5 ? @missedMAGs[0 .. 4] : @missedMAGs;
	printL "Missing/empty MAG examples: " . join(", ", @examples) . "\n";
	printL "No more missing/empty MAG examples are shown here; the complete list is retained in pipeline.log\n"
		if @missedMAGs > 5;
	print LOG "All missing/empty MAG assembly groups: " . join(", ", @missedMAGs) . "\n";
}
retry_unlink($iniMB2sto, label => 'invalidate stale MAG-quality checkpoint')
	if @missedMAGs && -e $iniMB2sto;
_touch_checkpoint($iniMB2sto, 'per-sample-mag-quality') unless _checkpoint_valid($iniMB2sto) || @missedMAGs;

_finish_without_mgs("no assigned MAG passed the minimum 60% completeness/10% contamination screen and no usable Canopy MGS was available", $noMGSReport)
	unless $usableMAGcount || $usableCanopyCount;
}

#if ($cnt){	print "Waiting for jobs to finish.. restart when done\n";	exit(0);}

#----------------------------------------------------------------------------------------------------
#from here merging of MAGs into MGS

#just writes MAG.$BinnerShrt.assStat.summary, important for  reading in %valMBs
getGoodMBstats() if (!-e $finalClusters2 );#die;


#cluster MAGs based on shared genes between them
if ($ph1flag  || !-e "$outD/$BinnerShrt.clusters" ){
	my $cmd;
	if ($perlClusterMAGs) {
		my $clusscr = getProgPaths("clusterMGS_scr");
		my $canoIncl = $useCanopies ? "-canopies $canopyF" : "";
		$cmd = "$clusscr -GCd $GCd -BinDir $outD -logDir $logDir -binSpeciesMG $binSpeciesMG -MGset $useGTDBmg -clusterID $clusterID -useCheckM1 $useCheckM1 -useCheckM2 $useCheckM2 -legacy $legacyV -perlClusterMAGs -cores 1 $canoIncl ";
		$cmd .= "1>&2 > $logDir/clusterMGS_scr.log\n";
		warn "Using the explicitly requested Perl clusterMAGs compatibility path; this is slower and intended only for debugging or result comparison\n";
		printL "Clustering MAGs into MGS with the Perl compatibility implementation; detailed output: $logDir/clusterMGS_scr.log\n";
	} else {
		my $clusterBinary = getProgPaths("clusterMAGs");
		my $clusteringMapF = filter_catalog_maps(
			$mapF, \@emptySamples, "$logDir/nonempty_maps",
		);
		my $canoIncl = $useCanopies ? "-canopyDir $canopyF" : "";
		$cmd = "$clusterBinary -CMsuffix $cmSuffix -path2Bins Binning/$BinnerShrt/ -FILEtag $BinnerShrt -MGStag MGS. -geneCatIdx $GCd/compl.incompl.$clusterID.fna.clstr.idx -log $logDir/clusterMGS_scr.log -LCAdir $GCd/$COGdir -outDir $outD -map $clusteringMapF $canoIncl -MGfile $GCd/$COGdir.subset.cats \n";
		$cmd .= "test -s $outD/MAGvsGC.txt.gz\n";
		printL "Clustering MAGs into MGS directly with the clusterMAGs binary; detailed output: $logDir/clusterMGS_scr.log\n";
	}
	systemW $cmd;
}

die if ($stopAfterCluster); #DEBUGing only!!

#decide between weighted and unweighted scores for binning
$recoverMissingActiveMGS->();
my $activeMGSCount = _mgs_count($finalClusters2);
my $weightedMGSCount = _mgs_count($finalClustersW);
my $preservedMGSCount = _mgs_count("${finalClusters2}UW");
if ($useWeightedMGSscores && !$preservedMGSCount && !$activatedOnlyWeighted){
	retry_unlink("${finalClusters2}UW", label => 'remove empty preserved MGS assignments')
		if -e "${finalClusters2}UW";
	if ($activeMGSCount && $weightedMGSCount) {
		$invalidateMGSDerivatives->();
		retry_rename($finalClusters2, "${finalClusters2}UW", label => 'preserve unweighted MGS assignments');
		retry_rename($finalClustersW, $finalClusters2,
			label => 'activate preferred weighted MGS assignments');
		$activeMGSCount = $weightedMGSCount;
		$weightedMGSCount = 0;
	} elsif ($activeMGSCount) {
		warn "Weighted MGS assignments were not produced; retaining the valid unweighted assignments\n";
	}
	#system "touch $finalClustersW.mov";
}

_finish_without_mgs("MAG/Canopy clustering produced no MGS assignments", $noMGSReport)
	unless $activeMGSCount;

my $observation_file = "$outD/$BinnerShrt.clusters.obs";
if (!-s $observation_file) {
	if ($activeMGSCount == 1) {
		_write_single_mgs_observations($finalClusters2, $observation_file);
		printL "Synthesized the missing observation table for a single MGS\n";
	} else {
		die "MGS observation file is missing for $activeMGSCount MGS: $observation_file\n";
	}
}

#alt motulizer?
#system "motulizer"
#$hr = readmotulizertable();

#create a core of metabat2 clusters, based on gene occurrence (between different samples)
my $RfilterMB2 = getProgPaths("filterMB2core");
my $postCmd = "$RfilterMB2 $finalClusters2\n" ; #creates $outD/MB2.clusters.core & $outD/MB2.clusters.ext
die "MGS cluster file is missing or empty: $finalClusters2\n" unless -s $finalClusters2;
systemW $postCmd if !-s $finalClustersFilt;
my $coreMGSCount = _mgs_count($finalClustersFilt);
_finish_without_mgs("no MGS retained any core genes after post-filtering", $noMGSReport)
	unless $coreMGSCount;
unlink $noMGSReport or die "Cannot remove stale $noMGSReport: $!\n" if -e $noMGSReport;
retry_unlink($legacyNoMGSStone, label => 'clear obsolete no-usable-MGS checkpoint')
	if -e $legacyNoMGSStone;

#die;

printL "---------------------------------------------------------------------\n";
_mgs_workflow_stage('stage-2-phylogeny-and-annotation');
printL "Stage I clustering done, MGS calculated.\nProgressing to Stage II: annotations, phylogenies and abundances\n";
printL "Using $finalClustersFilt as MGS rep\n";
printL "---------------------------------------------------------------------\n";
# Only a clustering performed in this invocation may establish current-input
# provenance.  A recovered mismatched assignment must retain its warning stone.
_touch_checkpoint($st1ston, 'stage-1', $finalClusters2, $finalClustersFilt)
	if $ph1flag;

# Start the between-MGS tree as soon as the newly published MGS core set exists.
# Tree inference depends only on the selected marker proteins and MGS membership, so
# taxonomy and abundance run concurrently with the tree. The tree job (btw<set>tree.sh)
# draws the PDF itself if the MGS abundance table, which labels it, is ready by then;
# _submit_between_tree_drawing covers a tree that finished first.
my $treeMem = "120";
if ($numSamples > 2000){ #scale with the number of assembly groups
	$treeMem = "200";
}
my $phyloBetween = getProgPaths("MGSPhyloBetween_scr");
my $baseTreeCmd = "$phyloBetween -GCd $GCd -MGS $finalClustersFilt -MGset $treeMGset -mem $treeMem -c $canCore -MSAprogram 4 -fast 0 ";
my $wait4tree = 2;
my $outDphylo = "$outD/between_phylo/";
my $iniTree = "$outDphylo/phylo/IQtree_allsites.treefile";
my $treePdf = "$outDphylo/phylo/IQtree_allsites.pdf";
my $ph1Cmd = "$baseTreeCmd -outD $outDphylo -wait2finish $wait4tree -visualize 2 -vizReady $ABmgsSton2 ";
my $treedep = "";
my $betweenTreeSkipped = 0;

if ($coreMGSCount < 3) {
	$betweenTreeSkipped = 1;
	printL "Skipping between-MGS phylogeny: at least 3 MGS are required, but only $coreMGSCount were retained\n";
} elsif (!-s $iniTree) {
	printL "Preparing between-MGS phylogeny immediately after MGS creation in $outDphylo\n";

	if ($treeMGset eq "FMG") {
		my $refTreeMsg = "\n################\n# If you want to include custom reference genomes, use\n# $baseTreeCmd -outD $outD/customRefs/ -refGenos [refs]\n################\n";
		print $refTreeMsg;
		$refTreeMsg = "#If you want to include custom reference genomes, use $baseTreeCmd -outD $outD/customRefs/ -refGenos [refs]";
		$ph1Cmd .= " -xtraMsg \"$refTreeMsg\";";
	} else {
		printL "Custom reference genomes are unavailable for predefined GTDB-marker trees; use -treeMGset FMG for FMG extraction from references\n";
	}

	if (!$doSubmit) {
		print "Dry run: between-MGS launcher was not executed.\n";
	} else {
		my $ph1OUT = `$ph1Cmd`;
		my $ph1Status = $?;
		die "Between-MGS phylogeny command failed (exit " . ($ph1Status >> 8) . "):\n$ph1Cmd\n$ph1OUT\n"
			if $ph1Status != 0;
		if ($ph1OUT =~ m/WAITID=(\d+)/) {
			$treedep = $1;
			printL "Between-MGS phylogeny submitted as job $treedep\n";
		} elsif ($ph1OUT =~ m/^SKIPPED=(.+)$/m) {
			$betweenTreeSkipped = 1;
			printL "Between-MGS phylogeny was skipped by its launcher: $1\n";
		} else {
			die "Between-MGS phylogeny command reported neither WAITID nor SKIPPED:\n$ph1OUT\n";
		}
	}
} else {
	printL "Reusing existing between-MGS phylogeny: $iniTree\n";
}


#get checkM quality for new Bins
my $binD = "$outD/Genomes/MGS_GC/";
my $binDctg = "$outD/Genomes/MGS_ctg/";
my $binDctgFam = "$outD/Genomes/MGS_ctg_fam/";
_mgs_workflow_stage('representative-genome-extraction');
make_path($binD, $binDctg, $binDctgFam);
my $binExtractionValid = _checkpoint_valid_for_stage($BinExtrSto, 'extract-bin-contigs');
$binExtractionValid &&= _representative_contig_outputs_valid($binDctg);
$binExtractionValid &&= _representative_contig_outputs_valid($binDctgFam)
	if $doBinCtgsPerFam;
$loadInputMetadata->() unless $binExtractionValid;
unless ($binExtractionValid) {
	# Prevent removed/renamed MGS from surviving as stale genomes after a
	# clustering or catalogue change.
	remove_tree($_) for grep { -d $_ } ($binD, $binDctg, $binDctgFam);
	make_path($binD, $binDctg, $binDctgFam);
}

#gget repr genomes for each MGS
if (!$binExtractionValid){
	print "Creating reference genome fasta's for all MGS based on gene cat genes in\n$binD\n";
	createBin2($binD,"$finalClustersFilt","$GCd/compl.incompl.$clusterID.prot.faa","faa");
	createBin2($binD,"$finalClustersFilt","$GCd/compl.incompl.$clusterID.fna","fna");
}



#clean up a bit..
if ($rewrTAX) {
	for my $path (
		glob("$annoDir/GTDB*"), glob("$annoDir/kraken2*"), glob("$annoDir/specI*"),
		"$annoDir/${COGdir}_MGS",
		$ABmgsSton, $ABmgsSton2
	) {
		if (-d $path) { remove_tree($path); }
		elsif (-f $path) { unlink $path or die "Cannot remove $path: $!\n"; }
	}
}
my @jobs2wait=();

#basic quality checks are done at this point
#now get 1) taxonomy 2) phylogeny #) abundance matrix of MGS 4)abundance matrix MGS + specI (to capture unbinned species)

#GTDB tax & kraken2 tax
my $GTDBtaxF = "$annoDir/GTDBTK.tax";
my $gtdbTaxonomyValid = -s $GTDBtaxF
	&& -s "$annoDir/gtdbtk.summary.tsv"
	&& _checkpoint_valid_for_stage($GTDBtaxSto, 'gtdb-taxonomy');
if (!$gtdbTaxonomyValid){
	my $GTDBtax = getProgPaths("taxPerMGSgtdb_scr");
_mgs_workflow_stage('taxonomy-and-abundance');
	my $memGTDB = 230; 
	#$memGTDB = 300;#high mem situation..
	my $cmd = "$GTDBtax $binD $canCore $nodeTmpD/GTDBmgs/ $outD\n";
	$cmd .= "test -s $outD/GTDBTK.tax\ntest -s $outD/gtdbtk.summary.tsv\n";
	$cmd .= "mv $outD/GTDBTK.tax $outD/gtdbtk.summary.tsv $annoDir\n";
	$cmd .= "test -s $GTDBtaxF\ntest -s $annoDir/gtdbtk.summary.tsv\n";
	$cmd .= _checkpoint_command($checkpointWriter, $GTDBtaxSto, 'gtdb-taxonomy',
		$GTDBtaxF, "$annoDir/gtdbtk.summary.tsv", $finalClustersFilt);
	#changed mem from 370 to 100 with GTDB-TK 2.1.0
	my $tmpSHDD = $QSBopt{tmpSpace};	$QSBopt{tmpSpace} = "150G"; 
	my ($jobName2, $tmpCmd) = qsubSystem($logDir."/GTDB.sh",
		$cmd,
		$canCore,int($memGTDB)."G","GTDB_MGS","","",1,[],\%QSBopt);
	$QSBopt{tmpSpace} =$tmpSHDD;
	push(@jobs2wait,$jobName2);
}

if (!$binExtractionValid){
	print "\n\nCreating reference genome fasta's for all MGS based on contigs in\n$binDctg\n\n";
	if ($doBinCtgsPerFam){
	#do I really need per family genomes??
		print "Also creating family-wise ref genomes\n";
		createBinCtgs($binDctgFam,$hrM,"$outD/MAGvsGC.txt.gz",1,$BinnerShrt);
		#die;
	}

	createBinCtgs($binDctg,$hrM,"$outD/MAGvsGC.txt.gz",0,$BinnerShrt);
	# GTDB-Tk writes GTDBtk.tar.gz into its input directory.  That archive is
	# a downstream consumer artifact, not a bin-extraction output.
	my @geneBinFiles = grep { -f $_ && /\.(?:fna|faa)\z/i } glob("$binD/*");
	my @contigBinFiles = grep { -f $_ } glob("$binDctg/*");
	my @familyBinFiles = $doBinCtgsPerFam ? grep { -f $_ } glob("$binDctgFam/*") : ();
	die "Bin extraction produced no gene-based MGS genomes in $binD\n" unless @geneBinFiles;
	die "Bin extraction produced no representative contig genomes in $binDctg\n" unless @contigBinFiles;
	_touch_checkpoint($BinExtrSto, 'extract-bin-contigs',
		$finalClustersFilt, @geneBinFiles, @contigBinFiles, @familyBinFiles);
}

#wait for checkm/GTDB
qsubSystemJobAlive( \@jobs2wait,\%QSBopt ) if $doSubmit;
if ($doSubmit) {
	die "GTDB taxonomy stage incomplete\n$GTDBtaxF\n$annoDir/gtdbtk.summary.tsv\n$GTDBtaxSto\n"
		unless -s $GTDBtaxF && -s "$annoDir/gtdbtk.summary.tsv"
		&& _checkpoint_valid_for_stage($GTDBtaxSto, 'gtdb-taxonomy');
}
#if (!-e "$finalClusters2$cmSuffix" && -e "$finalClusters3$cmSuffix"){system "mv $finalClusters3$cmSuffix $finalClusters2$cmSuffix";} #needs to be moved
die "Bin-quality scores missing\n$finalClusters2$cmSuffix\n" if (!-e "$finalClusters2$cmSuffix" );
#die "$cmSuffix\n";

#get only MGS at >$complThre compl, <5 contamination (middle qual), to be used in abundance, strains etc
#create filtered down final liste

#generate taxonomy from kraken2 assignments
my @kraken_jobs;
my $krakenInput = "$GCd/Anno/Tax/krak2.txt";
my $krakenSkipped = 0;
if (!-s "$annoDir/kraken2.LCA" || !-s "$annoDir/kraken2.tax"){
	if (!-s $krakenInput) {
		$krakenSkipped = 1;
		warn "Optional Kraken input is missing or empty; skipping MGS Kraken taxonomy:\n$krakenInput\n";
	} else {
		my $kr2taxScr = getProgPaths("taxPerMGS_scr");
		my $cmd =  "$kr2taxScr $finalClustersFilt $GCd $annoDir/kraken2\n";# unless (-e "$finalClusters2.LCA");
		my $tmpSHDD = $QSBopt{tmpSpace};	$QSBopt{tmpSpace} = "0";
		my ($jobName2, $tmpCmd) = qsubSystem($logDir."/krak2MGS.sh",
			$cmd,
			1,int(200/1)."G","KR2_MGS","","",1,[],\%QSBopt) ;
		$QSBopt{tmpSpace} =$tmpSHDD;
		push @kraken_jobs, $jobName2 if $jobName2;
	}
}


#redo tree and abundance:
#system "rm -r $outD/between_phylo/ $GCd//Anno/Tax/SpecI_MGS/ $outD/specI.tax";

#once all tax annotations are done, infer consensus tax for MAGs
#annotate specI's with MAGs added..


my $specIoutDir = $legacyV ? "$GCd/Anno/Tax/SpecI_MGS" : "$annoDir/${COGdir}_MGS";
my $specIabundance = "$specIoutDir/specI.mat";
my @annotation_jobs;
unless (_checkpoint_valid_for_resume($ABmgsSton) && -s $specIabundance && -s "$annoDir/specI.tax"){
	my $specIabu = getProgPaths("specIGC_scr");
	my $cmdSI = "$specIabu -GCd $GCd -cores $canCore -MGS $finalClustersFilt -MGStax $GTDBtaxF -MGset $useGTDBmg -outD $specIoutDir\n";
	$cmdSI .= "cp $specIoutDir/MGS2speci.txt $annoDir/specI.tax\n";
	$cmdSI .= "test -s $specIabundance\n";
	$cmdSI .= "test -s $annoDir/specI.tax\n";
	$cmdSI .= _checkpoint_command($checkpointWriter, $ABmgsSton, 'mgs-abundance',
		$specIabundance, "$annoDir/specI.tax", $finalClustersFilt, $GTDBtaxF);
	printL "Merge with SpecI & get abundance \n";
	#print "$cmdSI\n";

	# The selected marker-set LCA inputs were validated before clustering.  Always
	# run this expensive aggregation through the configured submission backend;
	# the previous FMG/tax/*.tmp.m8 shortcut was unrelated to GTDB marker runs and
	# could execute a large job directly on the launcher node.
	my $tmpSHDD = $QSBopt{tmpSpace};	$QSBopt{tmpSpace} = "0";
	my ($jobName2, $tmpCmd) = qsubSystem($logDir."/abundMGS.sh",
		$cmdSI,
		$canCore,"64G","AB2_MGS","","",1,[],\%QSBopt) ;
	$QSBopt{tmpSpace} =$tmpSHDD;
	push @annotation_jobs, $jobName2 if $jobName2;
}

qsubSystemJobAlive( \@annotation_jobs,\%QSBopt ) if $doSubmit && @annotation_jobs;
if ($doSubmit) {
	die "MGS/specI annotation stage incomplete\n$specIabundance\n$annoDir/specI.tax\n$ABmgsSton\n"
		unless -s $specIabundance && -s "$annoDir/specI.tax" && _checkpoint_valid_for_resume($ABmgsSton);
}

my @marker_jobs;
unless (_checkpoint_valid_for_resume($ABmgsSton2) && -s "$outD/Annotation/Abundance/MGS.matL0.txt" && -s "$outD/Annotation/Abundance/MGS.matL7.txt"){
	# A running tree job draws its PDF as soon as this table's checkpoint exists: drop
	# the stale checkpoint, and the PDF drawn from the old table.
	if ($doSubmit) {
		for my $stale ($ABmgsSton2, $treePdf) {
			retry_unlink($stale, label => 'remove output of the old MGS abundance table') if -e $stale;
		}
	}
	my $MMLscr = getProgPaths("MAGMGSLCA_scr");
	my $cmdSI2 = "$MMLscr -GCd $GCd -cores $numCore -MGset $useGTDBmg -Binner $BinnerShrt -binD $outD\n";
	$cmdSI2 .= "test -s $outD/Annotation/Abundance/MGS.matL0.txt\n";
	$cmdSI2 .= "test -s $outD/Annotation/Abundance/MGS.matL7.txt\n";
	$cmdSI2 .= _checkpoint_command($checkpointWriter, $ABmgsSton2, 'marker-mgs-abundance',
		"$outD/Annotation/Abundance/MGS.matL0.txt", "$outD/Annotation/Abundance/MGS.matL7.txt",
		$finalClustersFilt, $GTDBtaxF);
	my $tmpSHDD = $QSBopt{tmpSpace};	$QSBopt{tmpSpace} = "0"; 
	# qsubSystem's memory argument is emitted as total memory by the Slurm
	# backend; keep the intended 100 GiB request independent of thread count.
	my ($jobName2, $tmpCmd) = qsubSystem($logDir."/abundMGS_core.sh",
		$cmdSI2,
		$numCore,"100G","AB_MGS_core","","",1,[],\%QSBopt) ;
	$QSBopt{tmpSpace} =$tmpSHDD;
	push @marker_jobs, $jobName2 if $jobName2;
}

qsubSystemJobAlive( \@kraken_jobs,\%QSBopt ) if $doSubmit && @kraken_jobs;
qsubSystemJobAlive( \@marker_jobs,\%QSBopt ) if $doSubmit && @marker_jobs;
if ($doSubmit) {
	warn "Optional Kraken MGS taxonomy stage incomplete; continuing without Kraken-derived MGS taxonomy\n"
		unless $krakenSkipped || (-s "$annoDir/kraken2.LCA" && -s "$annoDir/kraken2.tax");
	die "Marker-based MGS abundance stage incomplete\n" unless _checkpoint_valid_for_resume($ABmgsSton2)
		&& -s "$outD/Annotation/Abundance/MGS.matL0.txt"
		&& -s "$outD/Annotation/Abundance/MGS.matL7.txt";
}

_submit_between_tree_drawing($iniTree, $treePdf, "$outD/Annotation/Abundance/MGS.matL7.txt",
	$treedep, "${outDphylo}btw${treeMGset}treeViz.sh") unless $betweenTreeSkipped;





#die;



#process ends here unless strains need to be calculated
if ($doStrains == 0){
	_submit_function_tables();
	printL "\n\nCompound Binning script finished.. no strain analysis set\n";
	_mgs_workflow_stage('controller-complete');
	close LOG;
	exit(0);
}
_mgs_workflow_stage('within-MGS-strain-submission');
print "\n\n########################\nStarting strain delineation MGS\n########################\n";

if ($wait4stone ne "" && !_wait_for_stone($wait4stone)){
	die "Timed out after $wait4stoneTimeout seconds waiting for $wait4stone. Check the producing job before rerunning.\n";
}
#die "XX\n";

my $strain1scr = getProgPaths("MGS_strain1_scr");
my $memUsage = 30; #in Gb
my $NsubJobs = 0 ; #split job up?
my $preCompCons = 0;

if ($numSamples > 1500){#scale with the number of assembly groups
	$memUsage = 15; $NsubJobs = 30; $preCompCons = 0; 
} elsif ($numSamples > 700){
	$memUsage = 12; $NsubJobs = 10; $preCompCons = 0;#at a certain size it makes more sense to handle  preCompCons this in-job
} elsif ($numSamples > 400){
	$memUsage = 7; $NsubJobs = 4; $preCompCons = 10;
} elsif ($numSamples > 150){ #
	$memUsage = 5; $NsubJobs = 0; $preCompCons = 5;
}
#my $prunTree = "$outD/between_phylo/prunned.nwk";
#
#my $ph2Cmd = "$strain1scr $GCd $finalClustersFilt.mgs $canCore $iniTree 0 1\n";#$outD/between_phylo/phylo/IQtree.treefile\n";
my $mosaicDir = "$outD/mosaic/";
my $mosaicCatalogue = "$mosaicDir/$BinnerShrt.clusters.mosaic_loci.$clusterID.confirmed.tsv";
my $strainOutD = "$outD/within_phylo/";
my $strainPhaseISummary = "$strainOutD/LOGandSUB/strainSampleStats.summary.tsv";
my $strainOnlySubmit = -s $strainPhaseISummary ? 1 : 0;
my @strainArguments = (
	'-GCd', $GCd,
	'-MGS', $finalClustersFilt,
	'-mosaicMGS', $finalClusters2,
	'-MGSabundance', "$outD/Annotation/Abundance/MGS.matL7.txt",
	'-MGset', $useGTDBmg,
	'-clusterID', $clusterID,
	'-maxCores', $canCore,
	'-preCompConsSNP', $preCompCons,
	'-SNPcaller', $SNPcaller,
	'-selfMemGb', $memUsage,
	'-mosaicMemGb', $memG,
	'-onlySubmit', $strainOnlySubmit,
	'-redo', $strainRedo,
	'-submit', $doSubmit,
	'-maxSubJob', $NsubJobs,
	'-outD', $strainOutD,
	'-prepareMosaicLoci', $prepareMosaicLoci,
);
push @strainArguments, ('-mosaicLoci', $mosaicCatalogue) if $prepareMosaicLoci;
push @strainArguments, ('-MGSphylo', $iniTree) if -s $iniTree || $treedep ne "";
my $ph2Cmd = _strain_launcher_command($strainOutD, $strain1scr, @strainArguments);

$ph2Cmd .= "#consider adapting further options: \n#-presortGenes 1700 -maxGenes 500 -MGSminGenesPSmpl 5 -multiGeneSmplMax 0.15 -conspGeneSmplMax 0.05 -tmpD [path]\n";#$outD/between_phylo/phylo/IQtree.treefile\n";
$ph2Cmd .= "#-minSNPCallQual 20 -GenesPerSpecies 0.1 -GeneLengthMin 0.5 -skipIndels 0 -minSNPDepth 2 -SNPdepthFilterScale 0.1 -SNPindelRangeFilt 5 -SNPadaptiveQual 0.0";
#systemW $ph2Cmd;
my $launcherCores = 1;
my $launcherMemory = $memUsage;
printL "Preparing within-MGS strain analysis in $outD/within_phylo/ "
	. "($launcherCores cores, ${launcherMemory}G launcher memory, "
	. ($prepareMosaicLoci
		? "mosaic checks delegated to a ${canCore}-core prerequisite job"
		: "mosaic checks disabled")
	. ", $NsubJobs subjob partition(s))\n";
my $tmpSHDD = $QSBopt{tmpSpace};	$QSBopt{tmpSpace} = "20"; #needs some tmp space for on the fly creations.. 
my ($jobName2, $tmpCmd) = qsubSystem($logDir."/strainMGS.sh",
	$ph2Cmd,
	$launcherCores,int($launcherMemory)."G","strainKickoff",$treedep,"",1,[],\%QSBopt) ;
$QSBopt{tmpSpace} =$tmpSHDD;

#get phylogenies intra-species.. this requires a lot of power and best called from big cluster..
printL "Within-MGS strain jobs were prepared in $logDir/strainMGS.sh\n";
#after the strain kickoff, so waiting for the annotation stages never delays strains
_submit_function_tables();
printL "Compound Binning script finished\n";
_mgs_workflow_stage('controller-complete');
close LOG;
exit(0);




















#####################################################################
#####################################################################
# Subroutines

sub _mgs_write_workflow_state {
	return unless $mgsWorkflowActive && length($mgsWorkflowStatePath);
	my $written = write_workflow_record($mgsWorkflowStatePath,
		status => $mgsWorkflowStatus, stage => $mgsWorkflowStage,
		reason => $mgsWorkflowReason);
	if ($written) {
		for my $legacy ($legacyMgsHeartbeatPath, $legacyMgsFailurePath,
			$legacyNoMGSStone) {
			next unless length($legacy) && (-e $legacy || -l $legacy);
			retry_unlink($legacy, fatal => 0,
				label => "remove legacy MGS state $legacy");
		}
	}
	return $written;
}

sub _mgs_workflow_stage {
	my ($stage, %options) = @_;
	$mgsWorkflowStage = $stage if defined($stage) && length($stage);
	$mgsWorkflowStatus = $options{status} // 'running';
	$mgsWorkflowReason = $options{reason} // '';
	_mgs_write_workflow_state();
}

sub _read_one_line {
	my ($file) = @_;
	open my $fh, '<', $file or die "Cannot open $file: $!\n";
	my $line = <$fh>;
	close $fh or die "Cannot close $file: $!\n";
	die "Expected content in $file, but it is empty\n" unless defined $line;
	chomp $line;
	return $line;
}

sub _count_lines_up_to {
	my ($limit, @files) = @_;
	die "Line-count limit must be positive\n" unless defined($limit) && $limit > 0;
	my $count = 0;
	for my $file (@files) {
		open my $fh, '<', $file or die "Cannot open $file: $!\n";
		while (<$fh>) {
			$count++;
			last if $count >= $limit;
		}
		close $fh or die "Cannot close $file: $!\n";
		last if $count >= $limit;
	}
	return $count;
}

sub _matrix_sample_count {
	my ($file) = @_;
	my ($fh, $ok) = gzipopen($file, 'gene abundance matrix', 1, 0);
	die "Cannot open gene abundance matrix $file\n" unless $ok && defined $fh;
	my $header = <$fh>;
	# This is deliberately a header-only read. Closing the pipe before pigz has
	# emitted the multi-GB matrix body gives pigz SIGPIPE and therefore a false
	# close() status; that is expected here and must not abort a resumed run.
	close $fh;
	die "Gene abundance matrix is empty: $file\n" unless defined $header;
	chomp $header;
	my @fields = split /\t/, $header, -1;
	pop @fields while @fields && $fields[-1] eq '';
	shift @fields if @fields;
	die "Gene abundance matrix has no sample columns: $file\n" unless @fields;
	return scalar @fields;
}

sub _exclude_empty_samples {
	my ($groups, $map) = @_;
	my %empty;

	for my $sample (@{$map->{opt}{smpl_order} || []}) {
		my $work_dir = $map->{$sample}{wrdir};
		next unless defined($work_dir) && length($work_dir);
		$empty{$sample} = 1 if -e "$work_dir/SMPL.empty";
	}

	for my $group (keys %{$groups}) {
		my @sample_ids = @{$groups->{$group}{SmplID} || []};
		my @work_dirs = @{$groups->{$group}{wrdir} || []};
		die "Assembly group $group has mismatched sample and working-directory lists\n"
			unless @sample_ids == @work_dirs;

		my (@eligible_ids, @eligible_dirs);
		for my $index (0 .. $#sample_ids) {
			if (-e "$work_dirs[$index]/SMPL.empty") {
				$empty{$sample_ids[$index]} = 1;
				next;
			}
			push @eligible_ids, $sample_ids[$index];
			push @eligible_dirs, $work_dirs[$index];
		}

		if (@eligible_ids) {
			$groups->{$group}{SmplID} = \@eligible_ids;
			$groups->{$group}{wrdir} = \@eligible_dirs;
		} else {
			delete $groups->{$group};
		}
	}

	@{$map->{opt}{smpl_order}} =
		grep { !$empty{$_} } @{$map->{opt}{smpl_order} || []};
	delete $map->{$_} for keys %empty;
	return sort keys %empty;
}

sub _checkpoint_parameters_for_stage {
	my ($stage) = @_;
	my %parameters;
	if (exists $stageCheckpointContract{$stage}) {
		my @keys;
		if ($stage eq 'extract-bin-contigs') {
			@keys = qw(
				catalog_identity cluster_id binner genomes_per_family
				catalog_fna_size catalog_fna_mtime
				catalog_faa_size catalog_faa_mtime
			);
			push @keys, sort grep { /^map_\d+_(?:size|mtime)$/ } keys %checkpointParameters;
		} elsif ($stage eq 'gtdb-taxonomy') {
			# GTDB-Tk consumes the nucleotide MGS genomes. Protein, matrix,
			# Canopy, strain, and scheduler settings do not change its result.
			@keys = qw(
				catalog_identity cluster_id binner
				catalog_fna_size catalog_fna_mtime
			);
		} elsif ($stage eq 'mgs-function-tables') {
			# The tables depend on the MAG report (below), the schemes and the
			# annotation stages behind them (set by _submit_function_tables).
			@keys = qw(catalog_identity cluster_id binner);
			%parameters = %funcTablesCheckpointParameters;
		}
		for my $key (@keys) {
			$parameters{$key} = $checkpointParameters{$key}
				if exists $checkpointParameters{$key};
		}
		if ($stage eq 'extract-bin-contigs' || $stage eq 'mgs-function-tables') {
			# Representative contigs and function tables depend directly on the
			# selected MAG report, even when the core MGS table itself is unchanged.
			my @reportStat = stat("$outD/MAGvsGC.txt.gz");
			$parameters{mag_report_size} = @reportStat ? 0 + $reportStat[7] : -1;
			$parameters{mag_report_mtime} = @reportStat ? 0 + $reportStat[9] : -1;
		}
		$parameters{stage_contract} = $stageCheckpointContract{$stage};
	} else {
		%parameters = %checkpointParameters;
		# Abundance stages are validated with _checkpoint_valid_for_resume: the
		# empty-sample list is only known when sample metadata was loaded in this
		# pass, and an emptiness change also changes the catalogue identity.
		delete $parameters{empty_samples}
			if $stage eq 'mgs-abundance' || $stage eq 'marker-mgs-abundance';
	}
	$parameters{stage} = $stage;
	return \%parameters;
}

sub _legacy_bin_extraction_checkpoint_valid {
	my ($manifest, $parameters) = @_;
	return 0 unless ref($manifest) eq "HASH"
		&& ref($manifest->{parameters}) eq "HASH"
		&& ref($manifest->{outputs}) eq "ARRAY";
	for my $key (keys %{$parameters}) {
		my $expected = defined($parameters->{$key}) ? "$parameters->{$key}" : "";
		return 0 unless exists($manifest->{parameters}{$key})
			&& "$manifest->{parameters}{$key}" eq $expected;
	}

	my $corePath = File::Spec->canonpath($finalClustersFilt);
	my $archivePath = File::Spec->canonpath("$binD/GTDBtk.tar.gz");
	my $geneDir = File::Spec->canonpath($binD);
	my $contigDir = File::Spec->canonpath($binDctg);
	my $familyDir = File::Spec->canonpath($binDctgFam);
	my ($coreSeen, $geneFnaSeen, $geneFaaSeen, $contigSeen, $familySeen) = (0, 0, 0, 0, 0);

	for my $record (@{$manifest->{outputs}}) {
		return 0 unless ref($record) eq "HASH" && defined($record->{path});
		my $path = $record->{path};
		my $canonicalPath = File::Spec->canonpath($path);
		# Old MGS submitted GTDB-Tk before collecting BinExtr outputs, so a
		# synchronous/fast taxonomy run could add its archive to this manifest.
		# It is the sole known downstream artifact in the extraction directory.
		next if $canonicalPath eq $archivePath;

		my $parent = File::Spec->canonpath(dirname($canonicalPath));
		if ($canonicalPath eq $corePath) {
			$coreSeen = 1;
		} elsif ($parent eq $geneDir && $canonicalPath =~ /\.fna\z/i) {
			$geneFnaSeen = 1;
		} elsif ($parent eq $geneDir && $canonicalPath =~ /\.faa\z/i) {
			$geneFaaSeen = 1;
		} elsif ($parent eq $contigDir && $canonicalPath =~ /\.(?:fa|fna|fasta)\.gz\z/i) {
			$contigSeen = 1;
		} elsif ($parent eq $familyDir && $canonicalPath =~ /\.(?:fa|fna|fasta)\.gz\z/i) {
			$familySeen = 1;
		} else {
			return 0;
		}

		my @stat = stat($path);
		return 0 unless @stat && $stat[7] == ($record->{size} // -1);
		if (exists $record->{mtime}) {
			return 0 unless defined($record->{mtime})
				&& "$record->{mtime}" =~ /\A-?\d+\z/
				&& $stat[9] == $record->{mtime};
		}
	}
	return $coreSeen && $geneFnaSeen && $geneFaaSeen && $contigSeen
		&& (!$doBinCtgsPerFam || $familySeen);
}

sub _checkpoint_valid_for_stage {
	my ($file, $stage) = @_;
	return 0 unless defined($file) && -s $file;
	return 0 unless exists $stageCheckpointContract{$stage};
	my $parameters = _checkpoint_parameters_for_stage($stage);
	return 1 if checkpoint_valid($file, parameters => $parameters);

	# JSON checkpoints written before stage contracts existed (0.54/0.55)
	# remain valid for these unchanged stages when every direct parameter and
	# recorded output still matches. Empty/older stones are deliberately not
	# adopted here.
	my $manifest = read_checkpoint($file) or return 0;
	my $recordedParameters = $manifest->{parameters};
	return 0 unless ref($recordedParameters) eq 'HASH';
	return 0 if exists $recordedParameters->{stage_contract};
	return 0 unless $compatibleCheckpointReleases{$recordedParameters->{pipeline_version} // ''};
	return 0 unless ($recordedParameters->{stage} // '') eq $stage;

	my %legacyParameters = %{$parameters};
	delete $legacyParameters{stage_contract};
	if ($stage eq 'extract-bin-contigs') {
		my @reportStat = stat("$outD/MAGvsGC.txt.gz");
		return 0 unless @reportStat && $reportStat[7] > 0;
		return 0 unless ($manifest->{created_epoch} // '') =~ /\A\d+\z/
			&& $reportStat[9] <= $manifest->{created_epoch};
		delete @legacyParameters{qw(mag_report_size mag_report_mtime)};
	}
	my $legacyCheckpointValid = $stage eq "extract-bin-contigs"
		? _legacy_bin_extraction_checkpoint_valid($manifest, \%legacyParameters)
		: checkpoint_valid($file, parameters => \%legacyParameters);
	return 0 unless $legacyCheckpointValid;
	unless ($stageCheckpointCompatibilityLogged{$file}++) {
		printL "Reusing $stage checkpoint from compatible MGS "
			."$recordedParameters->{pipeline_version} stage outputs\n";
	}
	return 1;
}

sub _touch_checkpoint {
	my ($file, $stage, @outputs) = @_;
	write_checkpoint($file,
		parameters => _checkpoint_parameters_for_stage($stage),
		outputs => \@outputs,
	);
}

sub _touch_empty_file {
	my ($file) = @_;
	open my $fh, '>', $file or die "Cannot create checkpoint $file: $!\n";
	close $fh or die "Cannot close checkpoint $file: $!\n";
}

sub _checkpoint_valid_for_compatible_release {
	my ($file, $parameters) = @_;
	# Empty legacy stones cannot encode marker-set, binner, or QC provenance.
	# Rebuild them in this workflow instead of silently accepting stale state.
	return 0 unless defined($file) && -s $file;
	return 1 if checkpoint_valid($file, parameters => $parameters);

	# Releases in %compatibleCheckpointReleases changed only downstream
	# controller steps (0.55: strain launcher, commit 458fc6a; 0.56: function
	# tables; 0.58, 0.59: tree drawing) or let a failing stage run (0.57: GTDB-Tk skani sketches).
	# Preserve their JSON checkpoints when every biological parameter
	# and recorded output still matches. No older, future, or empty legacy
	# checkpoint is accepted.
	my $manifest = read_checkpoint($file) or return 0;
	my $recordedParameters = $manifest->{parameters};
	return 0 unless ref($recordedParameters) eq "HASH";
	my $recordedRelease = $recordedParameters->{pipeline_version} // "";
	return 0 unless $compatibleCheckpointReleases{$recordedRelease};
	return 0 unless length($recordedParameters->{stage} // "");

	my %compatibleParameters = %{$parameters};
	delete $compatibleParameters{pipeline_version};
	return 0 unless checkpoint_valid($file, parameters => \%compatibleParameters);
	unless ($stageCheckpointCompatibilityLogged{$file}++) {
		printL "Reusing $recordedParameters->{stage} checkpoint from compatible "
			."MGS $recordedRelease outputs\n";
	}
	return 1;
}

sub _checkpoint_valid {
	my ($file) = @_;
	return _checkpoint_valid_for_compatible_release($file, \%checkpointParameters);
}

sub _checkpoint_valid_for_resume {
	my ($file) = @_;
	# Empty-sample membership is derived from a per-sample filesystem scan.  A
	# completed cluster set remains reproducible from its recorded catalogue and
	# map fingerprints, so do not perform that scan solely to resume later work.
	# A requested cluster rebuild still uses the full parameter set above.
	my %resumeParameters = %checkpointParameters;
	delete $resumeParameters{empty_samples};
	return _checkpoint_valid_for_compatible_release($file, \%resumeParameters);
}

sub _representative_contig_outputs_valid {
	my ($directory) = @_;
	return 0 unless defined($directory) && -d $directory;
	my @outputs = grep { -f $_ } glob("$directory/*");
	return 0 unless @outputs;
	return !grep {
		$_ !~ /\.(?:fa|fna|fasta)\.gz\z/i
	} @outputs;
}

sub _shell_quote {
	my ($value) = @_;
	$value = '' unless defined $value;
	$value =~ s/'/'"'"'/g;
	return "'$value'";
}

# The strain launcher job creates within_phylo before strain_within.pl starts.
# A first run (-onlySubmit 0) clears its output directory for the rebuild, and
# strain_within.pl clears a custom -outD only when it carries the ownership
# marker; without it, every first run stopped there. within_phylo belongs to
# the strain workflow (a clustering redo removes it), so the launcher marks it.
sub _strain_launcher_command {
	my ($strainOutD, $strainScript, @arguments) = @_;
	my $owner = File::Spec->catfile($strainOutD, '.matafiler-strain-workdir');
	# Keep the configured launcher command raw because it may include environment
	# setup, but quote each controlled argument as one shell word.
	return "mkdir -p "._shell_quote($strainOutD)." || exit 65\n"
		."touch "._shell_quote($owner)." || exit 65\n"
		.join(" ", $strainScript, map { _shell_quote($_) } @arguments)."\n";
}

sub _checkpoint_command {
	my ($writer, $stone, $stage, @outputs) = @_;
	my %parameters = %{_checkpoint_parameters_for_stage($stage)};
	my @args = ('perl', $writer, '--stone', $stone);
	for my $key (sort keys %parameters) {
		push @args, ('--param', "$key=$parameters{$key}");
	}
	push @args, map { ('--output', $_) } @outputs;
	return join(' ', map { _shell_quote($_) } @args) . "\n";
}

# Draws the between-MGS tree PDF when the tree job could not: the tree was made by an
# earlier run, or finished before the MGS abundance table was ready. A tree job still
# running draws it itself, since the table is ready by the time this is called.
sub _submit_between_tree_drawing {
	my ($tree, $pdf, $table, $treeJob, $script) = @_;
	return if -s $pdf;
	if (!$doSubmit) {
		print "Dry run: between-MGS tree drawing was not submitted.\n";
		return;
	}
	if ($treeJob ne "" && !-s $tree) {
		printL "The between-MGS tree job $treeJob draws $pdf when the tree is done\n";
		return;
	}
	die "Cannot draw the between-MGS tree without the abundance matrix: $table\n" unless -s $table;
	my $vizTree = getProgPaths("vizBtwPhylo_R");
	# the tree job may still be drawing: this job waits for it and skips a drawn PDF
	my $cmd = "if [ -s $pdf ]; then\n"
		. "echo \"$pdf was drawn by the tree job\"\n"
		. "else\n"
		. "$vizTree $table $tree $pdf || { rm -f $pdf; exit 1; }\n"
		. "test -s $pdf\n"
		. "fi\n";
	my ($job) = qsubSystem($script, $cmd, 1, "20G", "MGSphyloViz", $treeJob, "", 1, [], \%QSBopt);
	printL "Between-MGS tree drawing submitted as job $job"
		. ($treeJob ne "" ? " after tree job $treeJob" : "") . ": $script\n";
}

# Waits until $stone exists. Returns 0 when -wait4stoneTimeout passes first.
sub _wait_for_stone {
	my ($stone) = @_;
	my $waitStart = time;
	my $announced = 0;
	while (!-e $stone) {
		unless ($announced++) {
			print "\n\nWaiting for process generating $stone\nIf the process aborted with error, please exit this routine as well\n\n";
		}
		return 0 if $wait4stoneTimeout > 0 && time - $waitStart >= $wait4stoneTimeout;
		sleep(10);
	}
	return 1;
}

# Per-MAG function tables for every MGS (yoke, secScripts/MGS/funcTablesMGS.pl).
# Runs once the MGS are final and the catalogue annotations of a scheme are
# complete, as one job the controller does not wait for. A checkpoint passed
# by geneCat.pl (-wait4funcStone, -wait4stone) is waited for; without one, the
# schemes whose annotation stage has already finished are used.
sub _submit_function_tables {
	return unless @funcTableSchemes;
	_mgs_workflow_stage('function-table-submission');
	my $stones = function_table_stage_stones($GCd);
	my %passed = (func => $wait4funcStone, emap => $wait4stone);
	for my $stage (sort keys %passed) {
		next unless length $passed{$stage};
		$stones->{$stage} = $passed{$stage};
		next unless $doSubmit && grep { function_table_scheme($_)->{stage} eq $stage } @funcTableSchemes;
		printL "Function tables: annotation stage '$stage' did not finish within ${wait4stoneTimeout}s "
			. "($passed{$stage}); its schemes are skipped\n"
			unless _wait_for_stone($passed{$stage});
	}
	my ($ready, $skipped) = plan_function_tables($GCd, \@funcTableSchemes, $stones);
	printL "Function tables: $_->[0] skipped, $_->[1]\n" for @{$skipped};
	unless (@{$ready}) {
		printL "Function tables: no annotation scheme is ready; nothing submitted\n";
		return;
	}

	# The checkpoint records the schemes and the annotation checkpoints behind
	# them, so a re-annotated catalogue or a newly finished stage reruns it.
	%funcTablesCheckpointParameters = (
		schemes => join(',', @{$ready}),
		module_sets => join(',', @funcTableModuleSets),
	);
	my %usedStages = map { function_table_scheme($_)->{stage} => 1 } @{$ready};
	for my $stage (sort keys %usedStages) {
		my @stat = stat($stones->{$stage});
		$funcTablesCheckpointParameters{"${stage}_stone_size"} = @stat ? 0 + $stat[7] : -1;
		$funcTablesCheckpointParameters{"${stage}_stone_mtime"} = @stat ? 0 + $stat[9] : -1;
	}
	if (_checkpoint_valid_for_stage($funcTablesSto, 'mgs-function-tables')) {
		printL "Function tables (" . join(',', @{$ready}) . ") are up to date in $funcTablesDir\n";
		return;
	}

	my $manifest = "$funcTablesDir/function_tables.manifest.tsv";
	my @outputs = ($manifest, map { "$funcTablesDir/$_.tsv" } @{$ready});
	my $cmd = "rm -f " . _shell_quote($manifest) . "\n";
	# keep the configured launcher raw (it may set up an environment); quote the arguments
	$cmd .= join(' ', getProgPaths("funcTablesMGS_scr"), map { _shell_quote($_) }
		'-GCd', $GCd, '-binD', $outD, '-outD', $funcTablesDir,
		'-schemes', join(',', @{$ready}),
		'-modules', (@funcTableModuleSets ? join(',', @funcTableModuleSets) : '0')) . "\n";
	$cmd .= "test -s " . _shell_quote($_) . "\n" for @outputs;
	$cmd .= _checkpoint_command($checkpointWriter, $funcTablesSto, 'mgs-function-tables', @outputs);
	retry_unlink($funcTablesSto, label => 'invalidate function table checkpoint') if -e $funcTablesSto;
	my $tmpSHDD = $QSBopt{tmpSpace}; $QSBopt{tmpSpace} = "0";
	my ($job) = qsubSystem($logDir."/funcTablesMGS.sh", $cmd, 1, "64G", "funcTabMGS", "", "", 1, [], \%QSBopt);
	$QSBopt{tmpSpace} = $tmpSHDD;
	printL "Function tables (" . join(',', @{$ready}) . ") "
		. ($doSubmit ? "submitted" . (defined($job) && length($job) ? " as job $job" : "") : "prepared (dry run)")
		. ": $logDir/funcTablesMGS.sh -> $funcTablesDir\n";
}

sub _bin_assignments_are_empty {
	my ($file) = @_;
	open my $fh, '<', $file or die "Cannot open bin assignments $file: $!\n";
	while (my $line = <$fh>) {
		chomp $line;
		next unless length $line;
		my @fields = split /\t/, $line;
		next if @fields >= 2 && $fields[0] eq 'Sequence ID';
		if (defined $fields[1] && $fields[1] ne '0') {
			close $fh;
			return 0;
		}
	}
	close $fh or die "Cannot close $file: $!\n";
	return 1;
}

sub _mgs_ids {
	my ($file, $maximum_ids) = @_;
	return () unless defined($file) && -f $file;
	open my $fh, '<', $file or die "Cannot open MGS assignments $file: $!\n";
	my %ids;
	my $sawAssignment = 0;
	while (my $line = <$fh>) {
		chomp $line;
		next if $line =~ /^\s*$/;
		next if $line =~ /^#/;
		my @fields = split /\t/, $line, -1;
		# The clusterMAGs binary heads its assignment tables with "MGS", the Perl
		# compatibility path with "Bin", and the post-filtered .core tables carry
		# no header at all.  Neither token can be a real assignment: the binary
		# tags MGS as "<MGStag><n>" and Canopy bins as "Cano__<n>".  Only the
		# leading row is treated as a header, so a header written by a future
		# engine cannot be mistaken for an MGS and inflate every count by one.
		next if !$sawAssignment && ($fields[0] eq 'MGS' || $fields[0] eq 'Bin');
		die "Malformed MGS assignment in $file at line $.\n"
			unless @fields >= 2 && length($fields[0]) && length($fields[1]);
		$ids{$fields[0]} = 1;
		$sawAssignment = 1;
		last if defined($maximum_ids)
			&& $maximum_ids > 0
			&& scalar(keys %ids) >= $maximum_ids;
	}
	close $fh or die "Cannot close MGS assignments $file: $!\n";
	return sort keys %ids;
}

sub _mgs_count {
	my ($file, $maximum_ids) = @_;
	my @ids = _mgs_ids($file, $maximum_ids);
	return scalar @ids;
}

sub _write_single_mgs_observations {
	my ($cluster_file, $observation_file) = @_;
	my @ids = _mgs_ids($cluster_file);
	die "Cannot synthesize observations for " . scalar(@ids) . " MGS in $cluster_file\n"
		unless @ids == 1;
	open my $fh, '>', $observation_file
		or die "Cannot write single-MGS observations $observation_file: $!\n";
	print {$fh} "Bin\tObservations\tQualTier\tMembers\n$ids[0]\t1\t1\t\n"
		or die "Cannot write single-MGS observations $observation_file: $!\n";
	close $fh or die "Cannot close $observation_file: $!\n";
}

sub _finish_without_mgs {
	my ($reason, $report_file) = @_;
	atomic_write_text($report_file,
		"MGS reconstruction completed without a usable MGS.\nReason: $reason\n",
		label => 'publish no-usable-MGS report');
	printL "MGS reconstruction completed without a usable MGS: $reason\n";
	_mgs_workflow_stage('valid-no-usable-MGS',
		status => 'valid_no_mgs', reason => $reason);
	close LOG or die "Cannot close MGS pipeline log: $!\n";
	exit 0;
}

sub CanopyPrep{
	my ($inFc,$binCanDir) = @_;
	return 0 unless defined($inFc) && length($inFc);
	my $ChkMevalF = "$inFc.filt$cmSuffix";
	my $canopyStone = "$inFc.filt.checkpoint";
	my $proteinCatalog = "$GCd/compl.incompl.$clusterID.prot.faa";
	my $minimumGenes = 700;
	my %canopyParameters = (
		stage => 'canopy-preparation', contract => 1,
		canopy_file => File::Spec->rel2abs($inFc),
		protein_catalog => File::Spec->rel2abs($proteinCatalog),
		minimum_genes => $minimumGenes,
		quality_checker => $useCheckM2 ? 'checkm2' : 'checkm',
		quality_command => getProgPaths($useCheckM2 ? 'checkm2' : 'checkm'),
		quality_database => $useCheckM2 ? getProgPaths('checkm2DB') : '',
	);
	# Unlike a legacy empty stone, this cache must have a manifest tying both
	# direct inputs to its filtered assignments and (when nonempty) QC table.
	if (!$rewrClusterMAGs && read_checkpoint($canopyStone)
		&& checkpoint_valid($canopyStone, parameters => \%canopyParameters)) {
		return _mgs_count("$inFc.filt");
	}
	for my $stale ($canopyStone, $ChkMevalF) {
		retry_unlink($stale, label => 'invalidate Canopy preparation') if -e $stale;
	}
	# createBinFAA only writes current bins; remove previous protein bins so
	# the quality checker cannot include Canopies dropped by this generation.
	if (-d $binCanDir) {
		opendir my $bins, $binCanDir or die "Cannot read Canopy bin directory $binCanDir: $!\n";
		my @oldBins = grep { /\.faa\z/ && -f "$binCanDir/$_" } readdir $bins;
		closedir $bins or die "Cannot close Canopy bin directory $binCanDir: $!\n";
		retry_unlink("$binCanDir/$_", label => 'invalidate Canopy protein bin') for @oldBins;
	}
	my %canCnts;
	printL "Prepping Canopy MGS (format, Bin quality)..\n";
	printL "$inFc\n";
	open my $canopy_input, '<', $inFc or die "can't open canopy file $inFc\n";
	while (my $line = <$canopy_input>){
		chomp $line;
		next if $line =~ /^\s*$/;
		my @spl = split /\t/, $line;
		die "Malformed Canopy assignment in $inFc at line $.\n" unless @spl >= 2 && length($spl[0]) && length($spl[1]);
		$canCnts{$spl[0]} ++;
	}
	close $canopy_input or die "Cannot close canopy file $inFc: $!\n";

	my %kept_canopies = map { $_ => 1 } grep { $canCnts{$_} >= $minimumGenes } keys %canCnts;
	my $canCNT = scalar keys %kept_canopies;
	my $filtered_tmp = "$inFc.filt.tmp.$$";
	open $canopy_input, '<', $inFc or die "can't reopen canopy file $inFc\n";
	open my $filtered_output, '>', $filtered_tmp
		or die "Cannot write filtered Canopy assignments $filtered_tmp: $!\n";
	while (my $line = <$canopy_input>) {
		next if $line =~ /^\s*$/;
		my ($canopy) = split /\t/, $line, 2;
		next unless $kept_canopies{$canopy};
		print {$filtered_output} $line
			or die "Cannot write filtered Canopy assignments $filtered_tmp: $!\n";
	}
	close $canopy_input or die "Cannot close canopy file $inFc: $!\n";
	close $filtered_output
		or die "Cannot close filtered Canopy assignments $filtered_tmp: $!\n";
	retry_rename($filtered_tmp, "$inFc.filt",
		label => 'publish filtered Canopy assignments');
	printL "Kept $canCNT/". scalar(keys(%canCnts)) . " Canopy MGS\n";
	my @cacheFiles = ($inFc, $proteinCatalog, "$inFc.filt");
	if ($canCNT) {
		createBinFAA($binCanDir, "$inFc.filt", $proteinCatalog, "faa");
		my $qualityCores = $useCheckM2 ? $canCore : $numCore;
		my $qualityMemory = $useCheckM2 ? '50G' : '200G';
		my $qualityCommand = $useCheckM2
			? runCheckM2($binCanDir, $ChkMevalF, "$nodeTmpD/cmCANO/", $qualityCores, 0)
			: runCheckM($binCanDir, $ChkMevalF, "$nodeTmpD/cmCANO/", $qualityCores, 0);
		printL "Running $canopyParameters{quality_checker} on prepared Canopy MGS..\n";
		my ($qualityJob) = qsubSystem($logDir."/checkM.cano0.sh",
			$qualityCommand, $qualityCores, $qualityMemory, "ChMcano", "", "", 1, [], \%QSBopt);
		my @qualityJobs = $qualityJob ? ($qualityJob) : ();
		qsubSystemJobAlive(\@qualityJobs, \%QSBopt) if @qualityJobs;
		die "Canopy quality checking completed without producing $ChkMevalF\n" unless -s $ChkMevalF;
		push @cacheFiles, $ChkMevalF;
	}
	write_checkpoint($canopyStone, parameters => \%canopyParameters, outputs => \@cacheFiles);

	return $canCNT;
}


sub getGoodMBstats{
	my $logfile = "$outD/MAG.$BinnerShrt.assStat.summary";
	printL "\n\nPer sample MAG stats are in $logfile\n\n";
	return if (-e $logfile && -s $logfile>0);# && -e $finalClusters);
	printL "recording per MAG assembly stats..";
	open L,">$logfile.1" or die $!;
	my $headWritten=0;
	foreach my $Doo (sort keys %DOs){
		my @smplIDs = @{$DOs{$Doo}{SmplID}}; my @paths = @{$DOs{$Doo}{wrdir}};
		my $metaGD = getAssemblPath($paths[-1]);
		my $MBf = $metaGD."/Binning/$BinnerShrt/$smplIDs[-1]";	my $MBfQual = $MBf.$cmSuffix;
		next unless (-e $MBfQual);
		my ($hr1,$hr2) = MB2assignedBinIds($MBf,$MBfQual);
		my %MB = %{$hr1};my %MBQ = %{$hr2}; my %valMBs;
		next if (scalar(keys %MB) == 0); #empty MAG file..
		foreach my $bin (keys %MB){
			if ($MBQ{$bin}{compl}< 80 || $MBQ{$bin}{conta}> 5 ){next;}
			$valMBs{$bin} = "$MBQ{$bin}{compl}\t$MBQ{$bin}{conta}";
		}
		open I,"<$MBf.assStat" or die "Can't open assStat $MBf.assStat\n";
		if (!$headWritten){
			$headWritten=1;
			my $hd = <I>; chomp $hd;
			print L "Sample\t$hd\tCM_Compl\tCM_Conta\n";
		}
		while (my $li = <I>){
			chomp $li;
			$li =~ m/^(\S+)\t/; next unless (exists($valMBs{$1}));
			print L "$smplIDs[-1]\t$li\t$valMBs{$1}\n";
		}
		close I;
	}
	close L;
	rename "$logfile.1", $logfile or die "Cannot replace $logfile with $logfile.1: $!\n";
	print " Done\n";
}




sub printL{
	my ($msg) = @_;
	print $msg;
	print LOG $msg;
}
