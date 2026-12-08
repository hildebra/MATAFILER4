#!/usr/bin/perl
#script to get predefined FMG or GTDB marker genes from each MGS and build a phylogenetic tree
#relatively simple, since can use genes directly from gene cat, no need to get SNP called genes
#FMG trees can also include reference genomes
# v0.2 (2026-07-22): handle sparse MGS sets and exclude ambiguous paralogs deterministically.
# v0.3 (2026-07-27): decouple tree inference from abundance-dependent visualization and
#                    harden the multi-phyla phylogeny defaults.
# v0.4 (2026-07-28): normalize custom output paths.
# v0.5 (2026-07-28): support predefined GTDB markers in addition to FMGs.
# v0.6 (2026-08-04): retain all prepared marker loci in broad multi-phyla trees.
# v0.7 (2026-08-04): retain rare lineage-specific loci and relax broad species filters.
# v0.8 (2026-11-19): fixed LG+F+G partition models by default; IQ-TREE MFP+MERGE
#                    partition testing is opt-in via -AutoModel 1 (too slow by default).
# v0.9 (2026-12-08): -visualize 2: the tree job draws the PDF itself once the MGS abundance
#                    table is ready (-vizReady marker); a failed drawing does not fail the job.
#perl /hpc-home/hildebra/dev/Perl/MATAF3//secScripts/MGS/phylo_MGS_between.pl -GCd /ei/projects/3/3c24aae4-5ce2-4156-a31a-82d4602c2176/data/GC_PDD1/ -MGS /ei/projects/3/3c24aae4-5ce2-4156-a31a-82d4602c2176/data/GC_PDD1//Binning//MB2.clusters.ext.can.Rhcl.filt -c 10 -outD /ei/projects/3/3c24aae4-5ce2-4156-a31a-82d4602c2176/data/GC_PDD1//Binning//customRefs/ -refGenos '/hpc-home/hildebra/geneCats/Chicken2/Cultured_genomes/99_ani_dRep/*.fasta'

use warnings;
use strict;
use Getopt::Long qw( GetOptions );
use File::Path qw(make_path);
use File::Spec;
use File::Compare qw(compare);
use Cwd qw(abs_path);

use Mods::GenoMetaAss qw( readClstrRev systemW readMapS readFasta);
use Mods::Subm qw(qsubSystem emptyQsubOpt qsubSystemJobAlive);
use Mods::IO_Tamoc_progs qw(getProgPaths );
use Mods::phyloTools qw(calcDisPos2 getGenoGenes getFMG readFMGdir);
use Mods::geneCat qw(calculate_spearman_correlation read_matrix correlation checkAntiOcc);

if (@ARGV < 2){
	die "Not enough input args: use \n./phylo_MGS_between.pl -GCd [path to GC] -MGS [MGS file] -MGset FMG|GTDB -AutoModel 0|1\n";
}

my $wait4job = 0;#wait till tree is done? only neccessary in pipeline...
my $numCores = 20;
my $GCd = "";#$ARGV[0];
my $btout = "";#"$GCd/MGS/phylo/";#main output dir
my $MGSfile = "";#$ARGV[1];
$numCores = 1;#$ARGV[2] if (@ARGV > 2);
my $addRefGenos="";
my $fastphylo = 0;
my $MSAprog = 4; #4:MUSCLE5, 2:mafft
my $xtraMessageInSH = "";
my $mem = 120; #memory request in GB
my $visualize = 1; #0: no PDF; 1: draw after the tree; 2: draw only if the abundance table is ready
my $vizReady = ""; #with -visualize 2: the table counts as ready only when this file exists too
my $markerSet = "FMG"; #40 FMGs; GTDB (120 markers) is much slower
my $autoModel = 0; #0: fixed LG+F+G per partition; 1: IQ-TREE MFP+MERGE (very slow)
#$btout = $ARGV[3] if (@ARGV > 3);
#$wait4job = $ARGV[4] if (@ARGV > 4);

#options to pipeline..
GetOptions(
	"GCd=s"      => \$GCd,
	"MGS=s" => \$MGSfile,
	#"submit=i" => \$doSubmit,
	"outD=s" => \$btout,
	"c|cores=i" => \$numCores,
	"wait2finish=i" => \$wait4job,
	"refGenos=s" => \$addRefGenos,
	"fast=i" => \$fastphylo,
	"MSAprogram=i" => \$MSAprog,
	"xtraMsg=s" => \$xtraMessageInSH,
	"mem=i" => \$mem,
	"visualize=i" => \$visualize,
	"vizReady=s" => \$vizReady,
	"MGset=s" => \$markerSet,
	"AutoModel=i" => \$autoModel,
) or die "Invalid phylo_MGS_between.pl options\n";
die "Unexpected positional arguments: @ARGV\n" if @ARGV;

die "No input args\n" if ($GCd eq "" || $MGSfile eq "");
die "Gene-catalog directory not found: $GCd\n" unless -d $GCd;
die "MGS file missing or empty: $MGSfile\n" unless -s $MGSfile;
die "Core and memory requests must be positive\n" unless $numCores > 0 && $mem > 0;
die "Unsupported MSA program: $MSAprog\n" unless $MSAprog == 2 || $MSAprog == 4;
die "-visualize must be 0, 1 or 2\n" unless $visualize =~ /^[012]$/;
die "-AutoModel must be 0 or 1\n" unless $autoModel == 0 || $autoModel == 1;
die "-MGset option has to be \"GTDB\" or \"FMG\"\n"
	unless $markerSet eq "GTDB" || $markerSet eq "FMG";
die "-refGenos currently supports only -MGset FMG; GTDB trees use the predefined gene-catalog markers\n"
	if $markerSet eq "GTDB" && $addRefGenos ne "";
$GCd = abs_path($GCd);
$MGSfile = abs_path($MGSfile);
$btout = "$GCd/MGS/phylo/" if ($btout eq "");#main output dir
$btout = File::Spec->rel2abs($btout);
$btout .= "/" unless $btout =~ m{/$};


#main objects to store dna/cats
my %FAAfmg; my %FNAfmg;my %catT; 
my %MGS; my %MGSFMG; my %dblList; my %totDbls; my %ambiguousMGSFMG;


#is there any ref genomes to add?
if ($addRefGenos ne ""){
	my $ncore = 1;
	my @sfiles = glob($addRefGenos);
	print "External Genomes: $addRefGenos\nProcessing ".scalar(@sfiles)." genomes\n";
	my $cnt=0;
	foreach my $tarG(@sfiles){
	#my $tarG = "$tarDir/$genoN";
		my $tag = $tarG;
		$tag =~ s/.*\///;
		$tag =~ s/\.[^\.]*$//;
		#print "$tarG\n";
		my ($genes,$prots) = getGenoGenes($tarG);
		my $FMGdir = getFMG("",$prots,$genes,$ncore);
		my ($hrN,$hrA,$hrC) = readFMGdir( "$FMGdir",$tag ,".");
		$cnt++;
		my %FAA=%{$hrA};
		my %COGcat=%{$hrC};
		#add to categories..
		foreach my $k (keys %FAA){
			$FAAfmg{$k}=$FAA{$k};
			die "unkown key $k \n" unless (exists($COGcat{$k}));
			$MGSFMG{$tag}{$COGcat{$k}} = $k;
		}
		#print " $tag ";
		#die;
		#last if ($cnt>5);#DEBUG
	}
}

# Select the predefined marker designation and protein files created with the
# gene catalog. GTDB is exposed as "GTDB" to users but stored under GTDBmg.
my $markerTag = $markerSet eq "GTDB" ? "GTDBmg" : "FMG";
my $markerSubset = "$GCd/$markerTag.subset.cats";
my $markerProteinGlob = "$GCd/$markerTag/*.faa";

#read marker designation
my %FMG2COG;
open I,"<$markerSubset" or die "Can't open $markerSubset\n";
while (<I>){
	chomp;
	my @spl = split /\t/;
	my @s2 = split /,/,$spl[2];
	foreach my $x (@s2){
		$FMG2COG{$x} = $spl[0];
	}
}
close I;

print "Found ". scalar(keys(%FMG2COG)) ." $markerSet marker genes in total gene cat\n";

#read MGS genes
my $mfdbl=0;
open I,"<$MGSfile" or die "Can't open MGS input\n";
while (<I>){
	chomp; my @spl = split /\t/;
	next if (@spl <2);
	my @genes = split /,/,$spl[1];
	#not needed here..
	#$MGS{$spl[0]} = \@genes;
	foreach my $x (@genes){
		if (exists($FMG2COG{$x})){
			my $cog = $FMG2COG{$x};
			if (exists($ambiguousMGSFMG{$spl[0]})
					&& exists($ambiguousMGSFMG{$spl[0]}{$cog})){
				$mfdbl++;
				$dblList{$spl[0]}{$cog}{$x} = 1;
				$totDbls{$x} = 1;
			} elsif (exists($MGSFMG{$spl[0]}{$cog})){
				my $first = delete $MGSFMG{$spl[0]}{$cog};
				$mfdbl++;
				$dblList{$spl[0]}{$cog}{$x} = 1;
				$dblList{$spl[0]}{$cog}{$first} = 1;
				$totDbls{$x} = 1; $totDbls{$first} = 1;
				$ambiguousMGSFMG{$spl[0]}{$cog} = 1;
			} else {
				$MGSFMG{$spl[0]}{$cog} = $x;
			}
		}
	}
}
close I;
my @marker_bearing_mgs = grep { scalar keys %{$MGSFMG{$_}} } keys %MGSFMG;
my $mgs_with_fmg = scalar @marker_bearing_mgs;
my $usable_fmg = 0;
$usable_fmg += scalar keys %{$MGSFMG{$_}} for @marker_bearing_mgs;
my $ambiguous_cells = 0;
$ambiguous_cells += scalar keys %{$ambiguousMGSFMG{$_}} for keys %ambiguousMGSFMG;
if ($mgs_with_fmg < 3) {
	make_path($btout) unless -d $btout;
	my $skip_file = "$btout/SKIPPED.txt";
	open my $skip_fh, '>', $skip_file or die "Cannot write $skip_file: $!\n";
	print {$skip_fh} "Between-MGS phylogeny skipped: only $mgs_with_fmg marker-bearing MGS were available; at least 3 are required.\n"
		or die "Cannot write $skip_file: $!\n";
	close $skip_fh or die "Cannot close $skip_file: $!\n";
	print "SKIPPED=too_few_marker_bearing_MGS:$mgs_with_fmg\n";
	exit 0;
}
my $bts = getProgPaths("buildTree_scr");
print "Retained $usable_fmg unambiguous $markerSet marker genes in $mgs_with_fmg MGS (".
	int(10*$usable_fmg/$mgs_with_fmg)/10 ." on average); excluded $ambiguous_cells MGS-marker cells with $mfdbl extra copies\n";
unlink "$btout/SKIPPED.txt" or die "Cannot remove stale $btout/SKIPPED.txt: $!\n"
	if -e "$btout/SKIPPED.txt";


#routine to do double checking etc and also find targets for merging gene clusters..
if (0){
	my $hr = read_matrix("$GCd/Matrix.FMG.mat","\t",\%totDbls); my %FMGm = %{$hr};
	$hr = readFasta("$GCd/FMG/COG*.fna"); %FNAfmg = %{$hr};
	my $sdir = "$GCd/MGS/dbls/"; system "mkdir -p $sdir" unless (-d $sdir);
	my $mergeList = "";
	#take care of double list
	print scalar(keys %dblList)." MGS in double list\n";
	my @hist; my @hist2;
	foreach my $mg (sort keys %dblList){
		my $dcnt=0;
		my @avgIDs;
		open O,">$sdir/$mg.fna" or die $!;
		#$hist[scalar(keys (%{$dblList{$mg}}))]++;
		my @dblKeys = sort keys %{$dblList{$mg}};
		for (my $j=0;$j<@dblKeys;$j++){
			my $c  = $dblKeys[$j];
			open O2 ,">>$sdir/$mg.$c.fna" or die $!;
			foreach my $x (keys %{$dblList{$mg}{$c}}){
				print O ">$c.$x\n$FNAfmg{$x}\n";
				print O2 ">$c.$x\n$FNAfmg{$x}\n";
			}
			close O2;
			my $avgID = calcDisPos2("$sdir/$mg.$c.fna","",1,10,$sdir);
			$avgIDs[$j] = $avgID;
			unlink("$sdir/$mg.$c.fna");
		}
		close O;
		my $avgID = calcDisPos2("$sdir/$mg.fna","$sdir/$mg.dist",1);
		$hist[$dcnt] ++;
		#get summary stat on MGS
		my $merge=0; my $couldMerge=0; my $nomerge=0;
		for (my $i=0;$i<@avgIDs;$i++){
			if ($avgIDs[$i] > 90){ #candidate for merging..
				my @potDG = keys %{$dblList{$mg}{$dblKeys[$i]}};
				$hr = checkAntiOcc(\@potDG,\%FMGm); my %mrgMat = %{$hr};
				foreach my $mk (keys %mrgMat){
					foreach my $mk2 (keys %mrgMat){
						if ( (exists($mrgMat{$mk}{$mk2}) && $mrgMat{$mk}{$mk2} > 0.9) ||
							(exists($mrgMat{$mk2}{$mk}) && $mrgMat{$mk2}{$mk} > 0.9)
						){
							$merge++ ;
							$mergeList .= "$mk\t$mk2\n";
						} else {
							$couldMerge++;
						}
					}
				}
				
			} else {
				$nomerge++ ;
			}
		}
		print "$mg ($merge/$couldMerge/$nomerge)\t@avgIDs\n";
		foreach my $ids (@avgIDs){
			$hist2[int($ids)]++;
		}
	}
	#print histogram
	for (my $h=0;$h<@hist2;$h++){
		last;
		print "$h:$hist2[$h] ";
	}
	open O,">$GCd/FMG/merges.FMG.txt" or die $!; print O $mergeList; close O;
	print "\n";
	die;
}


print "reading $markerSet marker genes..";
my $hr = readFasta($markerProteinGlob); %FAAfmg = (%FAAfmg,%{$hr});
print "done\n";

make_path($btout) unless -d $btout;

#open ON,">$btout/all.fna";
# buildTree5 -continue fingerprints its inputs by size and mtime: rewriting an
# unchanged all.faa/all.cats would discard every finished per-locus alignment.
# Write to temporaries and replace the published files only when they differ.
my $publishIfChanged = sub {
	my ($tmpF, $finalF) = @_;
	if (-e $finalF && compare($tmpF, $finalF) == 0) {
		unlink $tmpF or die "Cannot remove $tmpF: $!\n";
		return;
	}
	rename($tmpF, $finalF) or die "Cannot publish $finalF: $!\n";
};
open OA,">$btout/all.faa.tmp"  or die "Can't open faa out file $btout/all.faa.tmp\n";
my $SaSe = "|";
foreach my $mg (sort keys %MGSFMG){
	foreach my $cog (sort keys %{$MGSFMG{$mg}}){
		my $ng = "$mg$SaSe$cog";
#		print ON ">$ng\n$FNAfmg{$MGSFMG{$mg}{$cog}}\n";
		die "$MGSFMG{$mg}{$cog}\n" unless (exists( $FAAfmg{$MGSFMG{$mg}{$cog}} ));
		print OA ">$ng\n$FAAfmg{$MGSFMG{$mg}{$cog}}\n";
		push(@{$catT{$cog}},"$ng");
	}
}
close OA or die "Can't close $btout/all.faa.tmp: $!\n";
$publishIfChanged->("$btout/all.faa.tmp", "$btout/all.faa");

open OC,">$btout/all.cats.tmp" or die "Can't open cat file $btout/all.cats.tmp\n";
foreach my $cg (sort keys %catT){
	print OC join("\t",@{$catT{$cg}})."\n";
}
close OC or die "Can't close $btout/all.cats.tmp: $!\n";
$publishIfChanged->("$btout/all.cats.tmp", "$btout/all.cats");
my $QSBoptHR = emptyQsubOpt(1,"");
$QSBoptHR->{useLongQueue} = 1;
my $treeFile = "$btout/phylo/IQtree_allsites.treefile";
my $workflowStateFile = "$btout/buildTree.state.tsv";
my $broadLocusRetentionCurrent = 0;
if (-s $workflowStateFile) {
	open my $stateFH, "<", $workflowStateFile
		or die "Cannot read BuildTree state $workflowStateFile: $!\n";
	my %state;
	while (my $line = <$stateFH>) {
		chomp $line;
		my ($key, $value) = split /\t/, $line, 2;
		$state{$key} = $value if defined($key) && defined($value);
	}
	close $stateFH
		or die "Cannot close BuildTree state $workflowStateFile: $!\n";
	my %policy = map { split /=/, $_, 2 }
		split /\t/, ($state{msa_selection_policy} // "");
	# compare the policy values, not the buildTree5 schema number (13 was one
	# release; comparing it literally made this reuse check permanently false)
	$broadLocusRetentionCurrent = ($policy{schema} // "") ne ""
		&& ($policy{enabled} // "") eq "0"
		&& ($policy{scope} // "") eq "between"
		&& ($policy{per_gene_length_fraction} // "") eq "0.4"
		&& ($policy{minimum_category_q90_fraction} // "") eq "0"
		&& ($policy{backbone_nt_fraction} // "") eq "0.5"
		&& ($policy{backbone_gene_fraction} // "") eq "0.3"
		&& ($policy{backbone_minimum_nt} // "") eq "3000";
}

my $cmd = "";
if (!-s $treeFile || !$broadLocusRetentionCurrent){
	print "Creating phylogeny for found specI's//\n";
	$cmd .= "$bts -aa $btout/all.faa -smplSep '\\$SaSe' -cats $btout/all.cats "
		. "-outD $btout -runIQtree 1 -runFastTree 0 -runRaxMLng 0 -cores $numCores "
		. "-AAtree 1 -bootstrap 1000 -NTfiltCount 3000 -relativeNTFraction 0.5 "
		. "-NTfiltPerGene 0.4 -GenesPerSpecies 0.3 -fracMaxGenes90pct 0 "
		. "-postAlignmentLocusQC 0 "
		. "-MSAprogram $MSAprog "
		. "-AutoModel $autoModel -iqFast 0 -continue 1\n";
} else {
	print "Found existing tree with current broad-locus retention policy, skipping tree building\n";
}
$cmd .= "\n\n\n$xtraMessageInSH\n" if ($xtraMessageInSH ne "");
$cmd .= "test -s $treeFile\n";

if ($visualize) {
	# The PDF is labelled with the MGS taxonomy from the abundance table. MGS.pl starts
	# the tree before that table exists, so it uses -visualize 2 and draws a tree that
	# finished first with btw<set>treeViz.sh, written next to this job's script.
	$cmd .= "\n#draw the tree as PDF, labelled with the MGS taxonomy\n";
	my $abundMatrix = $MGSfile;  $abundMatrix =~ s/\/[^\/]+$/\//; $abundMatrix .= "Annotation/Abundance/MGS.matL7.txt";
	my $treePdf = "$btout/phylo/IQtree_allsites.pdf";
	$cmd .= _tree_drawing_cmd(getProgPaths("vizBtwPhylo_R"), $abundMatrix, $treeFile, $treePdf,
		$visualize == 2, $vizReady);
}

#handle submission
my $scrNm = "btw${markerSet}tree";
$scrNm = "btwCusFMGTree" if ($addRefGenos ne "");
my $tmpSHDD = $QSBoptHR->{tmpSpace};	$QSBoptHR->{tmpSpace} = "0"; 
my ($dep,$qcmd) = qsubSystem($btout.$scrNm.".sh",$cmd,$numCores,int($mem)."G",$scrNm,"","",1,[],$QSBoptHR);

if ($wait4job==1){
	qsubSystemJobAlive( [$dep],$QSBoptHR );
}
if ($wait4job==2){
	my $externalDep = $dep;
	my $localTag = $QSBoptHR->{rTag} // '';
	$externalDep =~ s/^\Q$localTag\E// if length $localTag;
	die "Cannot export non-numeric between-tree dependency '$externalDep'\n"
		unless $externalDep =~ /^\d+$/;
	print "WAITID=$externalDep\n";
}


# Shell lines that draw $tree as $pdf. Without $onlyIfReady the job fails when no PDF
# results. With it, the drawing runs only if $table (and $readyMarker) exist, and a failed
# drawing leaves no PDF but does not fail the job: MGS.pl's strain jobs wait for the tree job.
sub _tree_drawing_cmd {
	my ($vizTree, $table, $tree, $pdf, $onlyIfReady, $readyMarker) = @_;
	my $draw = "$vizTree $table $tree $pdf";
	return "$draw\ntest -s $pdf\n" unless $onlyIfReady;
	my $ready = "[ -s $table ]";
	$ready .= " && [ -e $readyMarker ]" if $readyMarker ne "";
	return "if $ready; then\n"
		. "(\n$draw\n) || { rm -f $pdf; echo \"WARNING: drawing $pdf failed; the next MGS.pl run draws it again\" >&2; }\n"
		. "else\n"
		. "echo \"$table is not ready yet; MGS.pl draws $pdf after the MGS abundance job\"\n"
		. "fi\n";
}
