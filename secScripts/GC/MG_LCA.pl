#!/usr/bin/env perl
#annotates all marker genes in gene catalog


use warnings;
use strict;

use Mods::GenoMetaAss qw( readClstrRev systemW median readFasta);
use Mods::Subm qw(qsubSystem emptyQsubOpt qsubSystemJobAlive);
use Mods::geneCat qw(calculate_spearman_correlation read_matrix correlation);
use Mods::TamocFunc qw( readTabbed3);
use Mods::MarkerGenes qw(read_marker_lca_cutoffs marker_lca_id $MARKER_LCA_FLAGS marker_lca_search_cmd);


use Mods::IO_Tamoc_progs qw(getProgPaths);
use List::Util;
use Getopt::Long qw( GetOptions );

sub reformatGTDBtax;
sub submitJobs; sub missingLCAs;

my $LCAbin = getProgPaths("LCA");

#0.1: 7.12.23: added lambda3 support
#0.11: 13.2.26: version switching betweeen GTDB
#0.12: 12.12.26: vsearch global alignments instead of lambda3 (Mods::MarkerGenes marker_lca_search_cmd);
#      LCA -LCAfrac 0.9 -cover 0.8; GTDB markers take per-marker species to order cutoffs from
#      data/GTDB_LCAcutoffs.txt, FMG markers genus 88, family 78 (hold-out of GTDB r226; Mods::MarkerGenes)
my $version = 0.12;

my $GCd ="";#$ARGV[0]."/";
my $cores = 1;#$ARGV[1];
my $useGTDBmg = "FMG"; #GTDB or FMG
my $tmpD = "";
my $qsubDir = "";
my $totMem = "10"; #vsearch needs about 1.5G for a marker of 670k reference genes

#options to pipeline..
GetOptions(
	"GCd=s"      => \$GCd,
	"tmp=s"      => \$tmpD,
	"cores=i"    => \$cores,
	"MGset=s"    => \$useGTDBmg,#GTDB or FMG
);


#submission system setup
$qsubDir = $GCd."/LOGandSUB/MarkerGenes/";
system "mkdir -p $qsubDir" unless (-d $qsubDir);
my $doSubmit = 1;my $submSys = "";

my $QSBoptHR = emptyQsubOpt($doSubmit,"",$submSys);#,"bash"
$QSBoptHR->{qsubDir} = $qsubDir;



#prep MGS related paths..
my $speciesLink = "specI_lnks"; my $speciesCutoff = "specI_cutoff";
my $speciesGTDB = "specI_GTDB"; my $speciesDir = "specIPath";my $subsetFile = "FMG.subset.cats";
my $MGtag = "FMG";
#GTDB marker genes instead of FMG?? 
die "-MGset option has to be \"GTDB\" or \"FMG\"\n" unless ($useGTDBmg eq "GTDB" || $useGTDBmg eq "FMG");
if ($useGTDBmg eq "GTDB"){ 
	$speciesLink = "GTDB_lnks"; $speciesCutoff = "GTDB_cutoff"; $subsetFile = "GTDBmg.subset.cats";
	$speciesGTDB = "GTDB_GTDB"; $speciesDir = "GTDBPath"; $MGtag = "GTDBmg";
}
#make the distinction here, as not all Marker genes might be present in a certain experiment (e.g. no Archaea)
my %FMGkeys = %{readTabbed3("$GCd/$subsetFile",1)};


my $inSImap = getProgPaths($speciesLink);
my $GTDBspecI = getProgPaths($speciesGTDB);
my $SpecID=getProgPaths($speciesDir);#directoy with all 40 SpecI marker genes
my %FMGcutoffs = %{readTabbed3(getProgPaths($speciesCutoff,0),1)};
#GTDB markers: per-marker LCA cutoffs, species to domain
my $LCAcutoffs = $useGTDBmg eq "GTDB" ? read_marker_lca_cutoffs(getProgPaths("GTDB_LCAcutoff")) : undef;

my $taxPerGene = "$SpecID/$MGtag.tax";
reformatGTDBtax($taxPerGene, $inSImap,$GTDBspecI);
#die;

#set up file structure
system "mkdir -p $tmpD";# or die "MG_LCA.pl:: can't create tmpdir $tmpD\n";


my $MGdir = "$GCd/$MGtag/";
my $redo = 0;
my $blPerJob = 40;my $xtrLab = "";

my $jobrounds=0;
while (missingLCAs() ){
	submitJobs();
	$jobrounds++;
	if ($jobrounds>2){
		die "Something really wrong, more than 2 jobrounds..";
	}
}

system "rm -r $tmpD";
print "Done with $MGtag LCAs\n\n"; 

system " cat $MGdir/*.LCA | cut -f2,3,4,5,6,7,8 | sort | uniq -c | sort -r -n -k1 > $MGdir/$MGtag.freqs.txt";

exit(0);




sub missingLCAs{
	
	my $miss =0;
	foreach my $COG (keys %FMGkeys){#(@catsPre){
		my $ifna = "$MGdir/$COG.fna";
		my $CogTaxF = $ifna; $CogTaxF =~ s/\.fna$/\.LCA/;
		$miss++ unless (-e $CogTaxF);
	}
	
	print "Missing $miss of " . scalar(keys %FMGkeys) . " MG LCAs\n";
	return $miss;
}



sub submitJobs{
	my $COGcnt = 0; my @Deps;
	my $cmd = ""; my $collectJobs=0;
	#print "Start subm\n";
	my $avx2Constr = getProgPaths("avx2_constraint",0);
	my @preCons = @{$QSBoptHR->{constraint}};push(@{$QSBoptHR->{constraint}}, $avx2Constr);
	foreach my $COG (keys %FMGkeys){#(@catsPre){
		my $ifna = "$MGdir/$COG.fna";
		die "Could not find input fna: $ifna\n" unless (-e $ifna);
		my $m8file = "$tmpD/$COG${xtrLab}.tmp.m8";
		my $CogTaxF = $ifna; $CogTaxF =~ s/\.fna$/\.LCA/;
		# Without the LCA output a leftover .m8 is from an interrupted (possibly
		# partial) job; it must not block the retry of this COG.
		unlink $m8file if (-e $m8file && ($redo || !-e $CogTaxF));
		unless (-e $CogTaxF){
			#print "XX\n";
			$cmd .= "\n\n#At $COG\n";
			$cmd .= marker_lca_search_cmd($ifna,"$SpecID/$COG${xtrLab}.fna",$m8file,$cores)."\n" unless (-e $m8file);
			$cmd .= "$LCAbin -i $m8file -r $taxPerGene -o $CogTaxF -t $cores $MARKER_LCA_FLAGS -id " . marker_lca_id($COG, $FMGcutoffs{$COG}, $LCAcutoffs) . ";\n";
			$cmd .= "rm -f $m8file\n";
			$collectJobs++;
		}
		$COGcnt++;
		#die $cmd."\n$m8file\n";
		
		if ( ($COGcnt % $blPerJob) == 0 && $collectJobs>= $blPerJob){
			my $tmpSHDD = $QSBoptHR->{tmpSpace};	$QSBoptHR->{tmpSpace} = "0"; 
			my ($dep1,$qcmd1) = qsubSystem($qsubDir."MG_LCA.$COGcnt.sh",$cmd,$cores,int($totMem)."G","MLCA$COGcnt","","",1,[],$QSBoptHR);
			$QSBoptHR->{tmpSpace} =$tmpSHDD;
			push (@Deps,$dep1);
			#die;
			$cmd = "";
			$collectJobs=0;
			print "Submitted $COG blast ($COGcnt / ". scalar(keys(%FMGcutoffs)) . ")\n";
		}
	}
	#submit remainder..
	if ($cmd ne ""){
		print "SUB\n\n";
		my $tmpSHDD = $QSBoptHR->{tmpSpace};	$QSBoptHR->{tmpSpace} = "0"; 
		my ($dep1,$qcmd1) = qsubSystem($qsubDir."MG_LCA.$COGcnt.sh",$cmd,$cores,int($totMem)."G","MLCA$COGcnt","","",1,[],$QSBoptHR) ;
		$QSBoptHR->{tmpSpace} =$tmpSHDD;
		push (@Deps,$dep1);
		#print $cmd."\n";
		$cmd = "";
	}
	@{$QSBoptHR->{constraint}} = @preCons;
	#print "Submitted $COGcnt / ". scalar(keys(%FMGcutoffs)) . " \n";

	print "Waiting for MG LCA's..\n";
	qsubSystemJobAlive( \@Deps,$QSBoptHR ); 
}




sub reformatGTDBtax{
	my ($taxPerGene, $inSImap,$GTDBspecI ) = @_;
	return if (-e $taxPerGene);
	my %sp2id = %{readTabbed3($inSImap,1)};
	open O,">$taxPerGene";
	open I, "<$GTDBspecI";
	while (my $line = <I>){
		chomp $line; my @spl = split /\t/,$line;
		my $spec = shift @spl; shift @spl;
		if (!exists $sp2id{$spec}){
			die "MG_LCA::Can't find $spec\n";
		}
		print O $sp2id{$spec} . "\t" . join (";",@spl) . "\n";
	}
	close I;
	close O;
	print "Wrote $taxPerGene\n";
	#die;
}
