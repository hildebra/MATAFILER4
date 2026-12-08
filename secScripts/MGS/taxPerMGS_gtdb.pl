#!/usr/bin/perl
#uses MGS to cluster genes and kraken tax assignments
# 2026-07-22: isolate GTDB-Tk attempts and validate merged bacterial/archaeal taxonomy output.
#./taxPerMGS.pl /g/scb/bork/hildebra/SNP/GCs/DramaGCv5//Binning/MetaBat//MB2.clusters.ext.can.Rhcl /g/scb/bork/hildebra/SNP/GCs/DramaGCv5/
use warnings; use strict;

use Mods::IO_Tamoc_progs qw(getProgPaths );
use Mods::GenoMetaAss qw(systemW);
use Mods::GTDBTaxonomy qw(merge_gtdb_summaries);
use File::Path qw(make_path remove_tree);
use File::Temp qw(tempdir);
use Digest::MD5 qw(md5_hex);


#my $COND = getProgPaths("CONDA"); #source conda..
#my $py3activate = getProgPaths("py3activate"); #source conda.. 
my $GTDBtkBin = getProgPaths("GTDBtk");
my $GTDBtkDB = getProgPaths("GTDBtk_DB");
my $GTDBtkMash = "";# getProgPaths("GTDBtk_mash",0);  #deactivated, since GTDBtk uses skani and no longer mash
my $GTDBtkskani = getProgPaths("GTDBtk_skani",0);

die "Usage: $0 genome-dir cores temporary-root output-dir\n" unless @ARGV == 4;
my $refMGd = $ARGV[0];
my $ncore = $ARGV[1];
my $tmpD = $ARGV[2];
my $Bdir = $ARGV[3];
die "Genome directory does not exist: $refMGd\n" unless -d $refMGd;
die "Core count must be positive\n" unless defined($ncore) && $ncore =~ /^\d+$/ && $ncore > 0;
die "Temporary root and output directory are required\n" unless length($tmpD) && length($Bdir);

my $pplacer_cores = $ncore;
$pplacer_cores = 2 if ($ncore > 2);

$tmpD.="/GTDB/";
make_path($tmpD, $Bdir);
# Each attempt receives a private output directory.  Reusing GTDBTK/ allowed a
# failed rerun to discover summaries left by an earlier attempt (and made two
# concurrent jobs share intermediate state).
my $runD = tempdir("run-XXXXXX", DIR => $tmpD, CLEANUP => 0);
my $oDir = "$runD/GTDBTK/";
make_path($oDir);

my $summaryOut = "$Bdir/gtdbtk.summary.tsv";
my $taxonomyOut = "$Bdir/GTDBTK.tax";
# Do not let the surrounding shell's output tests accept results from a failed
# earlier attempt if this invocation exits before publishing new files.
for my $oldOutput ($summaryOut, $taxonomyOut) {
	next unless -e $oldOutput;
	unlink $oldOutput or die "Cannot remove stale GTDB taxonomy output $oldOutput: $!\n";
}



# getProgPaths() places environment setup on the lines before the executable.
my $GTDBtkSetup = "";
if ($GTDBtkBin =~ /\A(.*\n)([^\n]+)\z/s) {
	($GTDBtkSetup, $GTDBtkBin) = ($1, $2);
}
# Export after the whole setup, not inside it: the env: prologue activates MF4gtdbtk only
# when it is not active yet, and activating it sets the conda package's own GTDBTK_DATA_PATH.
$GTDBtkSetup .= "export GTDBTK_DATA_PATH=$GTDBtkDB\n";


#get GTDBtk version
#bash: the env: prologue of getProgPaths uses [[ ]], which /bin/sh (dash) lacks
my $verSt = "";
if (open(my $vfh, '-|', 'bash', '-c', "$GTDBtkSetup$GTDBtkBin --version")) {
	local $/; $verSt = <$vfh> // ""; close($vfh);
}
die "Could not run GTDB-Tk version command\n" if $? != 0;
my ($version_text) = $verSt =~ /(\d+(?:\.\d+)+)/;
die "Could not parse GTDB-Tk version from: $verSt\n" unless defined $version_text;
my ($major, $minor) = split /\./, $version_text;
my $GTDBver = "$major.$minor" + 0;

#print "$verSt\n\n$1\n";

print "Using GTDBtk ver $GTDBver\n";
#print "$GTDBtkBin --version\n";
#die;

my $cmd = "";
#$cmd .= "$COND\n$py3activate\n";
#--scratch_dir $tmpD 
#$cmd .= "export GTDBTK_DATA_PATH=$GTDBtkDB\n";

my $DBsaveArg="" ;my $hook = "";
if ($GTDBtkMash ne "" && $GTDBver >= 2.1 && $GTDBver < 2.5){ #for newer GTDBtk versions not supported
	#the setup runs first in the job: mash is installed only in the GTDB-Tk environment
	$DBsaveArg = "--mash_db $GTDBtkMash/\$MVERSION/";
	$hook = "MVERSION=\$(mash --version | grep -oE '[0-9]+(\\.[0-9]+)+' | head -n1)\n";
	$hook .= "test -n \"\$MVERSION\"\n";
} elsif ($GTDBtkskani ne "" && $GTDBver >= 2.5){
	$DBsaveArg  = "--skani_sketch_dir ".skaniSketchDir($GTDBtkskani, $GTDBver, $GTDBtkDB)." ";
}

$cmd .= $GTDBtkSetup;
$cmd .= $hook;
$cmd .= "$GTDBtkBin classify_wf -x fna $DBsaveArg --cpus $ncore --pplacer_cpus $pplacer_cores --genome_dir $refMGd --out_dir $oDir"; #--scratch_dir $tmpD/GTtmp/ --genes

print "\n".$cmd."\n";
#die;
systemW $cmd;

my @summaries = sort glob("$oDir/gtdbtk.*.summary.tsv");
die "GTDB-Tk produced no summary files in $oDir\n" unless @summaries;
my $taxonomyRows = merge_gtdb_summaries(\@summaries, $summaryOut, $taxonomyOut);
print "Published $taxonomyRows GTDB taxonomy assignments\n";
systemW "tar -zcvf $refMGd/GTDBtk.tar.gz $oDir";
remove_tree($runD) if -d $runD;

# skani sketches keep the reference paths under GTDBTK_DATA_PATH as they were when sketched,
# and GTDB-Tk maps skani's hits back to genomes by exact path text. Sketches made under another
# data path (gtdb/release226 before MATAF4 4.2.4, gtdb/r226 since; a symlink does not help)
# crash classify_wf with "'NoneType' object has no attribute 'startswith'". GTDB-Tk reuses a
# sketch folder by its file names alone, so each GTDB-Tk version and data path gets its own.
sub skaniSketchDir {
	my ($base, $ver, $dataPath) = @_;
	$base =~ s{/+\z}{};
	my $release = "";
	if (open(my $mfh, '<', "$dataPath/metadata/metadata.txt")) {
		while (<$mfh>) {
			if (/^\s*VERSION_DATA\s*=\s*(\S+)/) { $release = "_$1"; last; }
		}
		close($mfh);
	}
	my $dir = "$base/GTDB_${ver}${release}_".substr(md5_hex($dataPath), 0, 8);
	# The data path is noted beside the folder: GTDB-Tk refuses a sketch folder with other files.
	my $note = "$dir.datapath";
	if (!-e $note) {
		make_path($base, {error => \my $mkErr});
		if (open(my $nfh, '>', $note)) { print $nfh "$dataPath\n"; close($nfh); }
		else { warn "Cannot write $note: $!\n"; }
	}
	return "$dir/";
}

#transfer files
