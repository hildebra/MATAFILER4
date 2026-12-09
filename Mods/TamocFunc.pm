package Mods::TamocFunc;
use warnings;
#use Cwd 'abs_path';
use strict;
#use List::MoreUtils 'first_index'; 


use Exporter qw(import);
our @EXPORT_OK = qw( sortgzblast uniq  readTabbed readTabbed2 bam2cram cram2bsam mappingRetainedBytes checkMF
					readTabbed3 readTable getSpecificDBpaths  getFileStr displayPOTUS 
					checkMFFInstall
					);
use Mods::GenoMetaAss qw(systemW readFasta renameFastHD gzipwrite gzipopen resolveExistingFile);
use Mods::IO_Tamoc_progs qw(getProgPaths bgzfCmd bgzfFilesCmd);



#gets required FA genes via samtools faidx and saves them to file
#Usage: [text file with target genes] [out faa] [in faa(search genes in this fna)] [new names for output]



sub checkMFProgVers{
	my $progSet = 1;
	$progSet = $_[0] if (@_ >= 1);
	#print "Checking essential binaries ..";
	my @progs;
	if ($progSet == 1){
		@progs = ("sdm","LCA","readCov");
	} elsif ($progSet == 2){
		@progs = ("LCA","rare","clusterMAGs","canopy","MSAfix");
	} else {
		die "TamocFunc:::checkMFProgVers:: unknown \$progSet var: $progSet\n Aborting..\n";
	}
	foreach my $prog (@progs){
		#print "$prog\n";
		my $binary = getProgPaths($prog,1);
		die "Could not find $prog! Aborting\n" if ($binary eq "");
		my $cmd = "$binary -v  > /dev/null";
		#my $cmd = "$binary -v 2&>1"; #my $ver = `$cmd `;
		#if ($ver !~ m/.*$binary /){
		if (system($cmd)){die "Program $prog ($binary) failed!\nPlease check that the program is executable before continuing to run MATAFILER\n";}
		
	}
	
	#print "looks good!\n";
	
}


sub checkVersion($ $){
	my ($progN, $progI) = @_;
	
	#print "Checking $progN..";
	my $bin1 = getProgPaths($progI);
	
	my $versS = `$bin1 -v`;
	if ($versS =~ m/version ([\.\d]+)/){
		return $1;
	} elsif ($versS =~ m/([\.\d]+)/){
		return $1;
	}
	#print "$versS\n\n$progN found $1 \n";
	return "";
}

#$optional: how to install a tool the installer adds only on request; such a tool is reported when missing, not fatal
sub checkProg($ $ $;$){
	my ($progN, $progI, $doVer, $optional) = @_;

	print "Checking $progN..";
	my $bin1 = getProgPaths($progI);
	print "$bin1\n";
	my @bin = split /\n/,$bin1;
	my $q = $optional ? " 2>/dev/null" : ""; #a missing optional environment would print micromamba/which errors
	my $idxA = 0; my $binA="";
	for (my $i=0;$i<@bin;$i++){if ($bin[$i] =~ m/micromamba\s*activate\s/){
			$idxA=$i;$binA=`{ $bin[$idxA];which $bin[$idxA+1]; }$q`;
			#die "\n\n".$binA."\n\n\n";
			$idxA++;last;
		}
	}
	#print "@bin\n\nwhich $bin[$idxA]\n$idxA\n";
	$binA = `which $bin[$idxA]$q` if ($idxA==0);
	unless ($binA){
		if ($optional){
			print "   WARNING: not installed. Optional, $optional\n";
			return 0;
		}
		die "Fatal: Could not excectute: $bin[$idxA] ! Please check MATAFILER install!\nExiting MATAFILER\n";
	}
	my $ver = "";
	if ($doVer){$ver = checkVersion($progN, $progI); $ver = "ver $ver"; }
	print "   $ver Present and excecutable\n";
	return 1;
}


# version of conda package $pkg in the environment $bin activates (else the current one), from its conda-meta
# record: "checkm2 --version" alone takes minutes (it loads TensorFlow)
sub condaPkgVersion{
	my ($bin,$pkg) = @_;
	my ($env) = $bin =~ m/micromamba\s+activate\s+([\w.-]+)/;
	my @pre = ($ENV{CONDA_PREFIX} // "");
	if (defined $env){ #named environments sit next to the active one, or in the root prefix's envs/
		@pre = ();
		push @pre, "$ENV{MAMBA_ROOT_PREFIX}/envs/$env" if $ENV{MAMBA_ROOT_PREFIX};
		push @pre, ($ENV{CONDA_PREFIX} =~ s{/[^/]+/*$}{}r) . "/$env" if $ENV{CONDA_PREFIX};
	}
	for my $p (@pre){
		for (glob("$p/conda-meta/$pkg-*.json")){ return $1 if m{/\Q$pkg\E-(\d[^-/]*)-[^-/]+\.json$}; }
	}
	return undef;
}

# CheckM2 and GTDB-Tk need databases that match their version (table in helpers/install/dbVersions.pl).
# Reports, never stops: a missing or unsuitable database only matters to runs that use the tool.
sub checkDatabaseVersions{
	my $dbDir = getProgPaths("DBDir",0);
	if ($dbDir eq "" || $dbDir !~ m{^/} || !-d $dbDir){
		print "\nWARNING: DBDir in the MATAFILER config is '$dbDir', not an existing directory: the databases "
			. "are looked up below it. Set DBDir and rerun helpers/install/installer.sh.\n";
	}
	my $helper = getProgPaths("MFLRDir") . "/helpers/install/dbVersions.pl";
	return unless -e $helper;
	require $helper;
	print "\nChecking mOTUs, CheckM2 and GTDB-Tk databases against the tool versions\n";
	for my $spec (["mOTUs","motus","motus2","motus2_DB"],["CheckM2","checkm2","checkm2","checkm2DB"],["GTDB-Tk","gtdbtk","GTDBtk","GTDBtk_DB"]){
		my ($name,$tool,$progKey,$dbKey) = @{$spec};
		my $db = getProgPaths($dbKey,0);
		my $bin = getProgPaths($progKey,0);
		my $ver = condaPkgVersion($bin,$tool);
		($ver) = `$bin --version 2>&1` =~ m/(\d+\.\d+(?:\.\d+)?)/ unless defined $ver;
		if (!defined $ver){ print "   $name: version not determined, database not checked\n"; next; }
		my $folder = MF4DBVersions::folder_for($tool,$ver) // "(not in dbVersions.pl)";
		if ($db eq "" || !-e $db){
			print "   WARNING: $name $ver: no database at '$db' ($dbKey); this version needs the $folder database\n";
			next;
		}
		my ($st,$msg) = MF4DBVersions::check($tool,$ver,$db);
		print "   " . ($st == 1 ? "WARNING: " : "") . "$msg\n";
	}
	# every assembly gets its GTDB marker genes (ContigStats G) from these HMMs
	require Mods::MarkerGenes;
	my $markerHMMs = Mods::MarkerGenes::current_gtdb_marker_hmms();
	if ($markerHMMs->{error}){
		print "   WARNING: GTDB marker HMMs: $markerHMMs->{error}. Runs with an assembly stop until they are installed.\n"
			. Mods::MarkerGenes::gtdb_marker_install_hint();
	} else {
		my $comp = $markerHMMs->{competition};
		print "   GTDB marker HMMs: " . scalar(keys %{$markerHMMs->{files}}) . " models in $markerHMMs->{root} ($markerHMMs->{source}"
			. ($markerHMMs->{release} ? ", $markerHMMs->{release}" : "") . "); competition: "
			. ($comp->{info}{tigrfam_models} // '?') . " TIGRFAMs, " . ($comp->{info}{pfam_models} // '?')
			. " Pfam clan families in $comp->{dir}\n";
	}
}

sub checkMFFInstall{
	my ($instSto,$doExit) = @_;
	print "\n";
	print "Checking essential programs for presence and excecutability\n\n---------------------------------------------------\n";
	checkProg("simple demultiplexer (sdm)","sdm",1);
	#checkProg("neg test","noneeneoneono");
	checkProg("read Coverage estimator","readCov",1);
	checkProg("MSAfix","MSAfix",1);
	checkProg("clusterMAGs","clusterMAGs",1);
	checkProg("rarefaction toolkit2 (rtk2)","rare",1);
	checkProg("least common ancestor (LCA)","LCA",1);
	#legacy binner environment
	checkProg("canopy clustering genome binner","canopy",0);
	
	checkProg("pigz","pigz",0);
	checkProg("bgzip (BGZF compression)","bgzip",0);
	checkProg("bzip2","bzip2",0);
	checkProg("rsync","rsync",0);

	
	#mappers
	checkProg("bowtie2 mapper","bwt2",0);
	checkProg("strobealign mapper","strobealign",0);
	checkProg("foldseek mapper","foldseek",0);
	checkProg("diamond mapper","diamond",0);
	checkProg("lambda mapper","lambda",0);
	checkProg("minimap2 mapper","minimap2",0);
	checkProg("bwa mapper","bwa",0);
	checkProg("minibwa mapper","minibwa",0);
	#checkProg("vsearch mapper","vsearch",1);
	checkProg("hmmsearch","hmmsearch",0);
	
	checkProg("samtools","samtools",0);
	
	#assemblers
	checkProg("pprodigal gene prediction","pprodigal",0);
	checkProg("spades assembler","spades",1);
	checkProg("megahit assembler","megahit",1);
	checkProg("flye assembler","flye",1);
	checkProg("metaMDBG assembler","metaMDBG",1);
	
	checkProg("mmseqs2 seq clustering","mmseqs2",1);
	
	#clustering
	checkProg("cdhit seq clustering","cdhit",1);
	
	

	
	#binners
	checkProg("metabat2 genome binner","metabat2",0);
	checkProg("SemiBin2 genome binner","SemiBin2",1);
	checkProg("GenomeFace genome binner", "GenomeFace", 0,
		"needed only for -Binner 4: install with helpers/install/installer.sh --with-genomeface");
	checkProg("SCGBinner genome binner", "SCGBinner", 0);
	#checkProg("MetaDecoder","MetaDecoder",1);

	#variant callers
	checkProg("delly SV caller","delly",0);
	checkProg("Sniffles2 SV caller (long reads)","sniffles",0);
	checkProg("Clair3 variant caller", "clair3", 0,
		"needed only for -SNPcaller CL3: rerun helpers/install/installer.sh (environment MF4clair3)");
	
	checkProg("checkm2 MAG qual","checkm2",0);
	checkProg("GTDBtk profiler MAGs","GTDBtk",1);
	#checkVersion("GTDBtk profiler MAGs","GTDBtk",1);
	checkProg("MetaPhlan profiler","metPhl2",1);
	checkProg("mOTUs profiler","motus2",0);
	checkProg("sylph profiler","sylph",0);
	checkProg("sylph-tax (taxonomy of sylph profiles)","sylphTax",0);
	checkProg("Protal profiler","protal",0);
	checkProg("Protal profile merger","protalProfileUtils",0);
	
	
	

	checkProg("clustalo MSA","clustalo",0);
	checkProg("MUSCLE5 MSA","MUSCLE5",0);

	
	
	
	
		#env MFFphylo
	checkProg("trimal","trimal",0);
	checkProg("mafft MSA","mafft",0);
	checkProg("raxmlng phylogeny","raxmlng",0);
	checkProg("fasttree phylogeny","fasttree",0);
	checkProg("iqtree phylogeny","iqtree",1);
	checkProg("ete3","ete3",0);
	checkProg("eggNOGmapper","emapper",1);
	
	checkProg("Kraken2 read classifier","kraken2",1);

	checkDatabaseVersions();

	print "\n\n---------------------------------------------------\n";
	print "All essential tools seem to be present and working\n";
	
	if ($instSto eq ""){
		my $MF3Dir = getProgPaths("MFLRDir");
		$instSto ="$MF3Dir/helpers/install/progsChecked.sto";
	}
	system "touch $instSto";
	if ($doExit){
		print "Exiting MATAFILER\n";
		exit(0);
	}
}

sub checkMF{
	my $progSet = 1;
	$progSet = $_[0] if (@_ >= 1);
	#die "XX$progSet\n";
	my $expEnv = getProgPaths("CONDAbaseEnv");
	my $curEnv = `echo \$CONDA_DEFAULT_ENV`;
	chomp $curEnv;
	if ($curEnv ne $expEnv){
		print "Current Conda/Mamba environment ($curEnv) is not the expected one: $expEnv\nUse \"micromamba activate $expEnv\" and rerun MATAFILER\n";
		exit(23);
	}
	

	
	checkMFProgVers($progSet);

	my $MF3Dir = getProgPaths("MFLRDir");
	my $instSto ="$MF3Dir/helpers/install/progsChecked.sto";
	#print "$instSto\n";die;
	if (!-e $instSto){
		#die;
		print "Seems like MATAFILER did not yet check install paths, doing this now..\n";
		checkMFFInstall($instSto,0);
	}


	#die;
}




sub bam2cram($ $ $ $ $ $){#save further space: convert the bam to cram
	my ($iBAM,$REF,$del,$doCram, $stone, $numCore) = @_;
	my $ret = "";
	my $nxtCRAM = $iBAM;
	my $smtBin = getProgPaths("samtools");#"/g/bork5/hildebra/bin/samtools-1.2/samtools";

	if (!$doCram){return ($ret,"");}
	$nxtCRAM =~ s/\.bam$/\.cram/;
	if (!-e $iBAM && -s $nxtCRAM){
		$ret .= "$smtBin quickcheck $nxtCRAM\n";
		$ret .= "touch $stone\n" if ($stone ne "");
		return ($ret,$nxtCRAM);
	}
	# The BAM is commonly produced by an upstream scheduler job in node-local
	# scratch.  Validate it in the generated job, after the dependency has run;
	# checking it here rejects valid paths such as $SLURM_LOCAL_SCRATCH/...
	# while MATAF4 is still constructing the submission plan.
	$ret .= "if [ ! -s \"$iBAM\" ]; then\n";
	$ret .= "  echo \"bam2cram: input BAM does not exist or is empty: $iBAM\" >&2\n";
	$ret .= "  exit 3\n";
	$ret .= "fi\n";
	#my $stone = $iBAM;	$stone =~ s/\.bam$/\.cram\.sto/;
	$ret.="rm -f $nxtCRAM\n" if (-e $nxtCRAM);
	$ret.="$smtBin view -@ $numCore -T $REF -C -o $nxtCRAM $iBAM\n";
	$ret.="test -s $nxtCRAM\n$smtBin quickcheck $nxtCRAM\n";
	$ret.="rm -f $iBAM\n" if ($del);
	$ret .= "touch $stone\n" if ($stone ne "");
	#die $ret;
	return ($ret,$nxtCRAM);
}

#size of a mapping without its discarded (FLAG 0x600) alignments, i.e. the size
#MATAFILER's size heuristics were tuned on; written next to the CRAM by bamDepth
sub mappingRetainedBytes{
	my ($mapping) = @_;
	return 0 unless -s $mapping; #a size record without its CRAM (e.g. after cleanup) is stale
	if (open my $fh, '<', "$mapping.retained.size") {
		my $bytes = <$fh>; close $fh;
		return 0 + $1 if defined($bytes) && $bytes =~ /^\s*(\d+)\s*$/;
	}
	return -s $mapping || 0;
}

sub cram2bsam{
	#doBAMSAM 1:bam 2:sam
	#-F 0x600: drop alignments the CRAM only keeps as discarded (QCFAIL / duplicate)
	my ($iCRAM,$REF,$oBSAM,$doBAMSAM, $numCore) = @_;
	my $ret = "";
	my $smtBin = getProgPaths("samtools");#"/g/bork5/hildebra/bin/samtools-1.2/samtools";
	if (!$doBAMSAM){return ($ret,"");}
	die "cram2bsam: output mode must be 1 (BAM) or 2 (SAM)\n"
		unless ($doBAMSAM == 1 || $doBAMSAM == 2);
	if ($doBAMSAM == 2){#SAM output
		$ret.="$smtBin view -h -F 0x600 -@ $numCore -T $REF -o $oBSAM $iCRAM\n";
	} elsif ($doBAMSAM == 1){
		$ret.="$smtBin view -h -F 0x600 -@ $numCore -T $REF -bo $oBSAM $iCRAM\n";
	}
	
	return ($ret);
}


sub getFileStr{
	my $inF = $_[0];
	my $req = 1;
	my $str = "";$req = $_[1] if (@_ > 1);
	my $tailN = -1;$tailN = $_[2] if (@_ > 2);
	my ($resolved, $fileStat) = resolveExistingFile($inF);
	if (!defined($resolved)) {
		die "getFileStr: Can't open $inF\n" if $req;
		return $str;
	}
	if ($tailN > 0 && $resolved !~ m/\.gz$/) {
		open my $tailFH, '-|', 'tail', '-n', $tailN, '--', $resolved
			or die "getFileStr: Can't start tail for $resolved: $!\n";
		$str .= $_ while (<$tailFH>);
		close $tailFH or die "getFileStr: tail failed for $resolved\n";
		chomp $str;
		return $str;
	}
	my $fsMB = $fileStat->[7] / (1024 * 1024);
	my ($I,$OK) = gzipopen($resolved,"",$req,$req,1,$fileStat) ;
	die "getFileStr: Can't open $resolved\n" if (!$OK && $req);
	return $str if (!$OK);
	if ($tailN > 0) {
		my @tail;
		while (my $line = <$I>) {
			push @tail, $line;
			shift @tail if @tail > $tailN;
		}
		close $I;
		$str = join('', @tail);
		chomp $str;
		return $str;
	}
	if ($fsMB > 5){
		print "getFileStr:: Very large file: ${fsMB}Mb $resolved .. reading header only\n";
		my $lineCount = 0;
		while (my $line = <$I>) {
			$str .= $line;
			last if (++$lineCount >= 2000);
		}
		close $I;
		chomp $str;
		return $str;
	}
	while (my $l = <$I>){$str.=$l;}
	close $I;
	return $str;
}
sub displayPOTUS(){
	print "______ _____ _____ _   _ _____ \n| ___ \  _  |_   _| | | /  ___|\n| |_/ / | | | | | | | | \ `--. \n|  __/| | | | | | | | | |`--. \n";
	print "| |   \ \\_/ / | | | |_| /\\__/ /\n\\_|    \\___/  \\_/  \\___/\\____/ \n                               \n";
	#and ascii art
	print "II????????I??:...........~?I?IIIIIIIIIII\nIIII??I??I~,...,............:?IIIIIIIIII\nIIIIII??=,..,,.,..............=IIIIIIIII\nIIIII??:,,,,,..,.,..............+IIIIIII\n";
	print "IIIII,,,,,,,.,,,,.................IIIIII\nIII?..,,:======+=~::::::,,,,,.....,IIIII\nIIII:,,~=++++++++===~~~~~::::,,....?IIII\nIII.,,:=+++++++++++==~=~~~::::,,....IIII\n";
	print "II?,:~~=++?????+++++====~~::::,,,,,.IIII\nII=,~:==++????????++====~~::::,,,,..IIII\nII,,~:=+++????++++?+===~~~~:::::,,:.IIII\nII:,~+++++??????+++++====~~:::::,:,.IIII\n";
	print "II=,=+++++??????+?++?+==~~~~::,:::,,IIII\nIII,+++=+=~==~~==++==~:,......:,::..7III\n?~~:+++~,:~~,,::=+?=::~~~~~:,,.,::.,:,+I\n?+??=+=++~.=.,::=??=:,:,I..~..,:::::~:,I\n";
	print "++I?=++===?==~~==+?~:,,:~~~:,,::::~,~~,I\nI=?==++?+++??++??++~:::~~:~~~~::::~,:~7I\nI?==+=+?????????+++=,::~~~~==~::::~.,,77\nII+~+=+???+?????+++~::,,~~~~~~:::::::777\n";
	print "II?++=+????+?+=++?+=~::,,~~~~:::::~~7777\nIII+?=++???+=++?=+=:,,:::~=~::::,:,=7777\nIIIIII++++++=??++==~:::~~:~~::::,?777777\nIIIIII++++==+??++=~+~::::::::::,:7I77777\n";
	print "IIIIII?+++:+=++++=~~::,:,,:,~::,77777777\nIIIIIII+++~=.::::,:.,,,.,,:,~,,~77777777\nIIIIIIII=++=++++===~::::::,:.,:777777777\nIIIIIIIII===+?+++=~:~::::,,,,:~?77777777\n";
	print "IIIIIIIII+==++=+===~::::::,,:::I.7777777\nIIIIIIII?++=++++++==~~~:,,,,:,II..777777\nIIIIIII~.I++==++++==~~:,,,,:~III...?7777\nIII~...,.7=+++~~=~~~::,,,,,??I?,.....777\n";
	print "........?77?++++==~::::::??II?~.........\n......,.7777+++++~~=~:IIIIIII=..........\n........77777.++===~77777III+..........."
}

sub readTabbed($){
	my ($inF) = @_;
	my %ret;
	#open It,"<$inF" or die "Cant open tabbed infile $inF\n";
	my ($It,$OK) = gzipopen($inF,"Table file",1);

	while (<$It>){
		chomp;
		my @spl = split /\t/;
		$ret{$spl[0]} = $spl[1];
	}
	close $It;
	return \%ret;
}

sub readTable{
	my ($inF,$sep) = @_;
	my $merg = "";#can also merg into string..
	$merg = $_[2] if (@_>2);
	#skip lines?
	my $skip=0;
	$skip = $_[3] if (@_>3);#not used currently

	my %ret;
	my ($It,$OK) = gzipopen($inF,"Table file",1);
	#open It,"<$inF" or die "Cant open tabbed infile $inF\n";
	my $cnt=-1;
	while (my$l = <$It>){
		$cnt ++;
		next if ($cnt < $skip);
		#chomp;
		next if ($l =~ m/^#/);
		$l =~ s/\n$//;
		my @spl = split /$sep/,$l,-1;
		#if (@spl < $col){die"Requested column $col, but file $inF has only ".@spl." columns\n";}
		my $id = shift @spl;
		if ($merg eq ""){
			$ret{$id} = \@spl;
		} else {
			$ret{$id} = join($merg,@spl);
		}
	}
	close $It;
	return \%ret;
}



sub readTabbed3($ $){
	my ($inF,$col) = @_;
	my %ret;
	my ($It,$OK) = gzipopen($inF,"Tabbed file",1);
	#open It,"<$inF" or die "Cant open tabbed infile $inF\n";
	while (my$l = <$It>){
		#chomp;
		$l =~ s/\n$//;
		my @spl = split /\t/,$l,-1;
		if (@spl < $col){die"Requested column $col, but file $inF has only ".@spl." columns\n";}
		$ret{$spl[0]} = $spl[$col];
	}
	close $It;
	return \%ret;
}
sub readTabbed2{
	my $inF = $_[0];
	my $useLast = 0;
	$useLast = $_[1] if (@_>1);#not used currently
	
	my %ret;my $maxDepth=0;
	open It,"<$inF" or die "Cant open tabbed infile $inF\n";
	
	while (my $l=<It>){
		chomp $l;
		my @spl = split /\t/,$l,-1;
		my $ke;
		if ($useLast==1){
			$ke	= pop @spl;
		} else {
			$ke	= shift @spl;
		}
		#print "$ke\n";
		#print $ke." ";
		$ret{$ke} = \@spl;
		#die "@spl\n";
		if (scalar(@spl) > $maxDepth){$maxDepth=scalar(@spl);}
	}
	close It;
	return (\%ret,$maxDepth);
}


sub getSpecificDBpaths($ $){
	my ($curDB,$checkDBpreped) = @_;
	if ($curDB eq "mp3"){return "","",$curDB;}
	my $DBpath = "";	my $refDB = ""; my $shrtDB = "";
	#if ($curDB eq "NOG"){$DBpath = "/g/bork3/home/hildebra/DB/FUNCT/eggNOG10/";	$refDB = "eggnog4.proteins.all.fa"; $shrtDB = $curDB;}
	#elsif ($curDB eq "MOH"){$DBpath = "/g/bork3/home/hildebra/DB/FUNCT/MohFuncts/"; $refDB = "Extra_functions.fna";$shrtDB = $curDB;}
	#elsif ($curDB eq "CZy"){$DBpath = "/g/bork3/home/hildebra/DB/FUNCT/CAZy/"; $refDB = "Cazys_2015.fasta";$shrtDB = $curDB;}
	#elsif ($curDB eq "ABR"){$DBpath = "/g/bork3/home/hildebra/DB/FUNCT/ABR_FORS/"; $refDB = "ardb_and_reforghits.fa";$shrtDB = $curDB;}
	#elsif ($curDB eq "ABRc"){$DBpath = "/g/bork3/home/hildebra/DB/FUNCT/ABR_Card/"; $refDB = "f11_and_card.faa";$shrtDB = $curDB; }
	#elsif ($curDB eq "KGE"){$DBpath = "/g/bork3/home/hildebra/DB/FUNCT/KEGG/"; $refDB = "genus_eukaryotes.pep";$shrtDB = $curDB; }
	#elsif ($curDB eq "KGB"){$DBpath = "/g/bork3/home/hildebra/DB/FUNCT/KEGG/"; $refDB = "species_prokaryotes.pep";$shrtDB = $curDB; }
	#elsif ($curDB eq "ACL"){$DBpath = "/g/bork3/home/hildebra/DB/FUNCT/Aclame/"; $refDB = "aclame_proteins_all_0.4.fasta";$shrtDB = $curDB; }
	#elsif ($curDB eq "KGM"){$DBpath = "/g/bork3/home/hildebra/DB/FUNCT/KEGG/"; $refDB = "euk_pro.pep";$shrtDB = $curDB; }
	if ($curDB eq "NOG"){$DBpath = getProgPaths("eggNOG40_path_DB",0);	$refDB = "eggnog4.proteins.all.fa"; $shrtDB = $curDB;}
	elsif ($curDB eq "MOH"){$DBpath = getProgPaths("Moh_path_DB"); $refDB = "Extra_functions.faa";$shrtDB = $curDB;}
	elsif ($curDB eq "MOH2"){$DBpath = getProgPaths("Moh_path_DB"); $refDB = "Nitrogen_cycl_genes.faa";$shrtDB = $curDB;}
	elsif ($curDB eq "CZy"){$DBpath = getProgPaths("CAZy_path_DB"); $refDB = "CAZyDB.fa";$shrtDB = $curDB;} #dbCAN's CAZyDB, prepared by helpers/install/funcDBs.pl
	elsif ($curDB eq "ABR"){$DBpath = getProgPaths("ABRfors_path_DB"); $refDB = "ardb_and_reforghits.fa";$shrtDB = $curDB;}
	elsif ($curDB eq "ABRc"){$DBpath = getProgPaths("ABRcard_path_DB"); $refDB = "card.parsed.f11.faa";$shrtDB = $curDB; }
	elsif ($curDB eq "KGE"){$DBpath = getProgPaths("KEGG_path_DB"); $refDB = "genus_eukaryotes.pep";$shrtDB = $curDB; }
	elsif ($curDB eq "KGB"){$DBpath = getProgPaths("KEGG_path_DB"); $refDB = "species_prokaryotes.pep";$shrtDB = $curDB; }
	elsif ($curDB eq "ACL"){$DBpath = getProgPaths("ACL_path_DB");$refDB = "mobileOG-db.faa";$shrtDB = $curDB; } #mobileOG-db (replaced ACLAME), prepared by helpers/install/funcDBs.pl
	elsif ($curDB eq "KGM"){$DBpath = getProgPaths("KEGG_path_DB"); $refDB = "euk_pro.pep";$shrtDB = $curDB; }
	elsif ($curDB eq "TCDB"){$DBpath = getProgPaths("TCDB_path_DB"); $refDB = "tcdb.faa";$shrtDB = $curDB; }
	elsif ($curDB eq "PTV"){$DBpath = getProgPaths("PATRIC_VIR_path_DB"); $refDB = "PATRIC_VF.faa";$shrtDB = $curDB; }
	elsif ($curDB eq "PAB"){$DBpath = getProgPaths("ABprod_path_DB"); $refDB = "dedup_best_prod_predictions.faa";$shrtDB = $curDB; }
	elsif ($curDB eq "VDB"){$DBpath = getProgPaths("VirDB_path_DB"); $refDB = "VFDB_setB_pro.fas";$shrtDB = $curDB; } #legacy name, same as VFB
	elsif ($curDB eq "VFA"){$DBpath = getProgPaths("VirDB_path_DB"); $refDB = "VFDB_setA_pro.fas";$shrtDB = $curDB; } #VFDB set A: core, experimentally verified VFs
	elsif ($curDB eq "VFB"){$DBpath = getProgPaths("VirDB_path_DB"); $refDB = "VFDB_setB_pro.fas";$shrtDB = $curDB; } #VFDB set B: full dataset (verified + predicted)
	elsif ($curDB eq "URE"){$DBpath = getProgPaths("URE_path_DB"); $refDB = "ualpha_gtdb_proteins.faa";$shrtDB = $curDB; }
	elsif ($curDB eq "URacc"){$DBpath = getProgPaths("URE_path_DB"); $refDB = "urease_accessory_gtdb_proteins.faa";$shrtDB = $curDB; }
	elsif ($curDB eq "AMI"){$DBpath = getProgPaths("URE_path_DB"); $refDB = "amidohydrolase_gtdb_proteins.faa";$shrtDB = $curDB; }
	else {die"Unknown DB for func assignments: $curDB\n";}
	#callers build "$DBpath$refDB": a configured path without trailing slash would pass the checks below but not work
	$DBpath .= "/" if (defined($DBpath) && $DBpath ne "" && $DBpath !~ m{/$});

	#basic file checks
	unless (-d $DBpath) {die "getSpecificDBpaths:: Specified DB ($curDB) did not have valid DBpath: $DBpath\n";}
	unless (-e "$DBpath/$refDB") {die "getSpecificDBpaths:: Specified DB ($curDB) did not have valid file: $DBpath/$refDB\n";}
	
	if ($checkDBpreped){
		die "getSpecificDBpaths:: Can't find prepared diamond database at:\n$DBpath$refDB.db.dmnd" unless (-e "$DBpath$refDB.db.dmnd");
		die "getSpecificDBpaths:: Can't find length file at:\n$DBpath$refDB.length" unless (-e "$DBpath$refDB.length");
	}
	return ($DBpath ,$refDB ,$shrtDB);
}


sub uniq {
    my %seen;
    grep !$seen{$_}++, @_;
}
sub sortgzblast{ #function that checks if the diamond output was already sorted (required for paired end stuff with reads)
	my ($input) = @_;
	#print "$input\n";
	if ( $input =~ m/\.srt\.gz$/ ) { #redo srt in case there's a $trial file
		my $trial = $input; $trial =~ s/\.srt//; my $trialuse=0;
		my @inputStat = stat($input);
		my @trialStat = stat($trial);
		if (!@inputStat && !@trialStat){die "$input doesn't exist!\n";}
		if (@trialStat && @inputStat && $trialStat[7] > $inputStat[7]){
			$input = $trial; $trialuse=1;
		}
		if (@inputStat && !$trialuse){return $input; }
		if (@trialStat && !@inputStat){$input = $trial;}
		die "something went wrong in gzip sort 1\n$input\n"
			unless ($trialuse || @trialStat || @inputStat);
	}
	my $tmpd=""; 
	my $cmd = "";
	my @chars = ("A".."Z", "a".."z");my $randstring;
	$randstring .= $chars[rand @chars] for 1..8;
	my $tmpDset=0;
	if (@_ >= 2){
		$tmpd = $_[1];$tmpDset=1;
	} 
	if ($tmpd eq ""){
		$input =~ m/^(.*\/)[^\/]+$/;$tmpd = $1;
	}
	my $input2=$input;
	$input2 =~ s/\.gz$//;
	my $input3=$input;
	$input3 =~ s/\.srt\.gz$//;
	if (!-e $input){ #maybe already something done here..
		if (!-e "$input2.srt.gz" && -e "$input.srt.gz"){system "mv $input.srt.gz $input2.srt.gz";}
		if (-e "$input2.srt.gz"){$input = "$input2.srt.gz";
		} elsif ( -e $input3 ){$input = $input3;
		}
	}
	#print $input."\n";
	my $target = $input;
	unless ($input =~ m/\.srt\.gz$/){ #do sort (and maybe gz)
		if ($input =~ m/\.srt$/){
			$target = "$input.gz";
			$cmd = bgzfFilesCmd(1, $input);
		} elsif ($input =~ m/\.gz$/) { #not sorted, but gz
			system "mkdir -p $tmpd" unless (-d "$tmpd");
			$target = "$input2.srt.gz";
			my $tmpf = "$target.tmp.$randstring";
			$cmd = "gzip -cd $input | sort | ".bgzfCmd(1)." -c > $tmpf\n";
			$cmd .= "test -s $tmpf\ngzip -t $tmpf\nmv $tmpf $target\nrm -f $input\n";
			if (!-e $input){die "Wrong file as input provided: $input\n";}
		} else { #not gz, not sort
			$target = "$input.srt.gz";
			my $tmpf = "$target.tmp.$randstring";
			$cmd = "sort $input | ".bgzfCmd(1)." -c > $tmpf\n";
			$cmd .= "test -s $tmpf\ngzip -t $tmpf\nmv $tmpf $target\nrm -f $input\n";
		}
	} else {
		$target = $input;
	}
	#die $cmd."\n$input\n";
	unless ($cmd eq ""){
		systemW($cmd);
	}
	$input = $target;
	die "Something went wrong in sortgzblast 2\n" if (!-e $input);
	return $input;
}

