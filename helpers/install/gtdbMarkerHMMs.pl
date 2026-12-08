#!/usr/bin/env perl
# Builds MATAFILER4's own folder of the 168 GTDB marker HMMs (config key GTDBmarkerHMMs),
# used by secScripts/assemblies/gtdbMarkers.pl when no GTDB-Tk reference data
# (GTDBtk_DB) is installed. With GTDB-Tk data, its markers/ folder is used directly and
# this folder is not needed: without -o or --force, the script does nothing when the
# configured GTDB-Tk data or GTDBmarkerHMMs folder already holds all 168 models.
#
# The models are taken from whole Pfam and TIGRFAM HMM libraries (plain or gzipped):
#   --pfam FILE --tigrfam FILE   local libraries
#   --download                   Pfam 33.1 Pfam-A.hmm.gz (261 MB, EBI) and TIGRFAMs 15.0
#                                (106 MB, NCBI), the releases of GTDB's marker models
# Without these options the libraries of a former extract_gtdb_mg checkout
# (<MATAFILER4>/gits/XGTDB/hmm/) are used when present, else the libraries are downloaded.
#
# Output: <dir>/pfam/<marker>.hmm, <dir>/tigrfam/<marker>.HMM and <dir>/VERSION, written
# into a temporary folder that replaces <dir> only when all 168 models were found.
#
# Usage: gtdbMarkerHMMs.pl [-o <dir>] [-config <MATAFILER config>] [--pfam F --tigrfam F | --download]
#                          [--tmp <dir>] [--force]
use strict;
use warnings;
use FindBin qw($Bin);
use lib "$Bin/../..";
use Cwd qw(abs_path);
use Getopt::Long qw(GetOptions);
use File::Basename qw(dirname);
use File::Path qw(make_path remove_tree);
use File::Spec;
use POSIX qw(strftime);

use Mods::IO_Tamoc_progs qw(getProgPaths setConfigFile);
use Mods::GenoMetaAss qw(gzipopen);
use Mods::MarkerGenes qw(gtdb_marker_sets gtdb_marker_id resolve_gtdb_marker_hmms);

my %URL = (
	pfam => 'https://ftp.ebi.ac.uk/pub/databases/Pfam/releases/Pfam33.1/Pfam-A.hmm.gz',
	tigrfam => 'https://ftp.ncbi.nlm.nih.gov/hmm/TIGRFAMs/release_15.0/TIGRFAMs_15.0_HMM.LIB.gz',
);
my ($outD, $config, $pfam, $tigrfam, $tmpD) = ('', '', '', '', '');
my ($download, $force) = (0, 0);
GetOptions(
	'o=s' => \$outD, 'config=s' => \$config, 'pfam=s' => \$pfam, 'tigrfam=s' => \$tigrfam,
	'download' => \$download, 'tmp=s' => \$tmpD, 'force' => \$force,
) or die "Invalid gtdbMarkerHMMs.pl options\n";
die "--pfam and --tigrfam go together\n" if (length($pfam) xor length($tigrfam));

my $mfDir = abs_path("$Bin/../..");
$ENV{MF4DIR} = "$mfDir/" unless defined $ENV{MF4DIR} && $ENV{MF4DIR} ne '';
if (length $config) {
	my $progress = '';
	open my $quiet, '>', \$progress or die;
	local *STDOUT = $quiet;
	setConfigFile($config);
}
my $explicitOut = length $outD;
$outD = getProgPaths('GTDBmarkerHMMs', 0) unless $explicitOut;
die "No output folder: set GTDBmarkerHMMs in the MATAFILER config or give -o\n" unless length $outD;
$outD =~ s{/+$}{};

if (!$force) {
	# without -o, the markers/ folder of installed GTDB-Tk data is just as good
	my $present = resolve_gtdb_marker_hmms($explicitOut ? (hmm_dir => $outD) : ());
	if (!$present->{error}) {
		print "GTDB marker HMMs are complete in $present->{root} ($present->{source}"
			. ($present->{release} ? ", $present->{release}" : '') . "); --force rebuilds $outD\n";
		exit 0;
	}
}

my $source;
if (length $pfam) {
	$source = "local libraries $pfam, $tigrfam";
} elsif (!$download && -s "$mfDir/gits/XGTDB/hmm/pfam/Pfam-A.hmm" && -s "$mfDir/gits/XGTDB/hmm/tigrfam/tigrfam.hmm") {
	($pfam, $tigrfam) = ("$mfDir/gits/XGTDB/hmm/pfam/Pfam-A.hmm", "$mfDir/gits/XGTDB/hmm/tigrfam/tigrfam.hmm");
	$source = "libraries of the former extract_gtdb_mg checkout ($mfDir/gits/XGTDB/hmm)";
} else {
	$tmpD = dirname($outD) . "/gtdbMarkerHMMs.download" unless length $tmpD;
	make_path($tmpD);
	($pfam, $tigrfam) = map { fetch($URL{$_}, "$tmpD/" . (split m{/}, $URL{$_})[-1]) } qw(pfam tigrfam);
	$source = "Pfam 33.1 ($URL{pfam}) and TIGRFAMs 15.0 ($URL{tigrfam})";
}

my $stage = "$outD.tmp.$$";
remove_tree($stage) if -e $stage;
make_path("$stage/pfam", "$stage/tigrfam");
my $markers = gtdb_marker_sets();
my %found;
my @versionNotes;
for my $lib ([$pfam, 'pfam'], [$tigrfam, 'tigrfam']) {
	my ($path, $db) = @{$lib};
	my ($in) = gzipopen($path, "$db HMM library", 1, 0);
	my ($record, $acc, $name) = ('', '', '');
	while (my $line = <$in>) {
		$record .= $line;
		$acc = $1 if $line =~ /^ACC\s+(\S+)/;
		$name = $1 if $line =~ /^NAME\s+(\S+)/;
		next unless $line =~ m{^//};
		my $id = gtdb_marker_id($acc) // gtdb_marker_id($name);
		if (defined($id) && $markers->{$id}{db} eq $db && !$found{$id}) {
			my $file = "$stage/$db/$id." . ($db eq 'pfam' ? 'hmm' : 'HMM');
			open my $out, '>', $file or die "Cannot write $file: $!\n";
			print {$out} $record;
			close $out or die "Cannot close $file: $!\n";
			$found{$id} = 1;
			push @versionNotes, "$id from $acc" if length($acc) && $acc ne $id;
		}
		($record, $acc, $name) = ('', '', '');
	}
	close $in;
}
my @missing = sort grep { !$found{$_} } keys %{$markers};
if (@missing) {
	remove_tree($stage);
	die scalar(@missing) . " GTDB marker HMMs are not in the libraries ($source): @missing\n";
}
open my $v, '>', "$stage/VERSION" or die "Cannot write $stage/VERSION: $!\n";
print {$v} "release=Pfam33.1+TIGRFAMs15.0\n" if $source =~ /^Pfam 33\.1/;
print {$v} "release=GTDB marker HMMs from $source\n" unless $source =~ /^Pfam 33\.1/;
print {$v} "source=$source\ncreated=" . strftime('%Y-%m-%d', localtime) . "\n";
print {$v} "note=other model version: @versionNotes\n" if @versionNotes;
close $v or die "Cannot close $stage/VERSION: $!\n";

remove_tree($outD) if -e $outD;
make_path(dirname($outD));
rename $stage, $outD or die "Cannot rename $stage to $outD: $!\n";
my $check = resolve_gtdb_marker_hmms(hmm_dir => $outD);
die "Marker HMM folder $outD is incomplete after writing: $check->{error}\n" if $check->{error};
print "Wrote " . scalar(keys %found) . " GTDB marker HMMs to $outD ($source)\n";
print "Models with another version than GTDB's list: @versionNotes\n" if @versionNotes;
remove_tree($tmpD) if length($tmpD) && $tmpD =~ /gtdbMarkerHMMs\.download$/ && -d $tmpD;
exit 0;

sub fetch {
	my ($url, $dest) = @_;
	return $dest if -s $dest && !-e "$dest.part";
	my @cmd;
	if (system('wget --version >/dev/null 2>&1') == 0) {
		@cmd = ('wget', '-q', '-c', $url, '-O', "$dest.part");
	} elsif (system('curl --version >/dev/null 2>&1') == 0) {
		@cmd = ('curl', '-fsSL', '-C', '-', '-o', "$dest.part", $url);
	} else {
		die "Neither wget nor curl is available to download $url\n";
	}
	print "Downloading $url\n";
	for my $try (1 .. 3) {
		last if system(@cmd) == 0;
		die "Download of $url failed 3 times\n" if $try == 3;
		sleep 10 * $try;
	}
	rename "$dest.part", $dest or die "Cannot rename $dest.part: $!\n";
	return $dest;
}
