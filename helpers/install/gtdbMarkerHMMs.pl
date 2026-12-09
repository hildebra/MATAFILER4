#!/usr/bin/env perl
# Builds MATAFILER4's own folder of GTDB marker HMMs (config key GTDBmarkerHMMs), used by
# secScripts/assemblies/gtdbMarkers.pl:
#   pfam/<marker>.hmm, tigrfam/<marker>.HMM   the 168 bac120/ar53 marker models
#   competition/tigrfam.HMM                   all TIGRFAM models
#   competition/pfam_clans.hmm                the Pfam families of the clans that hold a
#                                             Pfam marker, and their clans and nested
#   competition/pfam_clans.tsv                families (from Pfam-A.hmm.dat)
#   competition/MANIFEST                      model counts and identities (written last)
#   VERSION                                   release and sources
# The competition libraries are what GTDB-Tk's marker step compares each marker hit
# with. gtdbMarkers.pl reads the marker models from installed GTDB-Tk reference data
# (GTDBtk_DB) when present, but the competition libraries always from this folder.
# Without -o or --force, the script does nothing when the configured folders already
# hold the marker models and the competition libraries.
#
# The models are taken from whole Pfam and TIGRFAM HMM libraries (plain or gzipped):
#   --pfam FILE --tigrfam FILE [--pfamdat FILE]   local libraries (the Pfam-A.hmm.dat
#                                 next to --pfam is used when --pfamdat is not given)
#   --download                    Pfam 33.1 Pfam-A.hmm.gz (261 MB) and Pfam-A.hmm.dat.gz
#                                 (EBI), TIGRFAMs 15.0 (106 MB, NCBI): the releases of
#                                 GTDB's marker models
# Without these options, the libraries of installed GTDB-Tk reference data (GTDBtk_DB:
# markers/pfam/Pfam-A.hmm(.dat), markers/tigrfam/tigrfam.hmm) are used, else those of a
# former extract_gtdb_mg checkout (<MATAFILER4>/gits/XGTDB/hmm/), else the libraries are
# downloaded. A missing Pfam-A.hmm.dat is downloaded (Pfam 33.1).
#
# Everything is written into a temporary folder that replaces <dir> only when all 168
# marker models and the competition libraries are complete. Downloads are removed after.
#
# Usage: gtdbMarkerHMMs.pl [-o <dir>] [-config <MATAFILER config>]
#                          [--pfam F --tigrfam F [--pfamdat F] | --download] [--tmp <dir>] [--force]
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
use Digest::SHA qw(sha256_hex);

use Mods::IO_Tamoc_progs qw(getProgPaths setConfigFile);
use Mods::GenoMetaAss qw(gzipopen);
use Mods::MarkerGenes qw(gtdb_marker_sets gtdb_marker_id resolve_gtdb_marker_hmms hmm_header_identity
	%GTDB_COMPETITION_FILES);

my %URL = (
	pfam => 'https://ftp.ebi.ac.uk/pub/databases/Pfam/releases/Pfam33.1/Pfam-A.hmm.gz',
	pfamdat => 'https://ftp.ebi.ac.uk/pub/databases/Pfam/releases/Pfam33.1/Pfam-A.hmm.dat.gz',
	tigrfam => 'https://ftp.ncbi.nlm.nih.gov/hmm/TIGRFAMs/release_15.0/TIGRFAMs_15.0_HMM.LIB.gz',
);
my ($outD, $config, $pfam, $tigrfam, $pfamDat, $tmpD) = ('', '', '', '', '', '');
my ($download, $force) = (0, 0);
GetOptions(
	'o=s' => \$outD, 'config=s' => \$config, 'pfam=s' => \$pfam, 'tigrfam=s' => \$tigrfam,
	'pfamdat=s' => \$pfamDat, 'download' => \$download, 'tmp=s' => \$tmpD, 'force' => \$force,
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
	# without -o, the marker models of installed GTDB-Tk data are just as good
	my $present = resolve_gtdb_marker_hmms($explicitOut ? (hmm_dir => $outD) : ());
	if (!$present->{error}) {
		print "GTDB marker HMMs are complete in $present->{root} ($present->{source}"
			. ($present->{release} ? ", $present->{release}" : '') . "), competition libraries in "
			. "$present->{competition}{dir}; --force rebuilds $outD\n";
		exit 0;
	}
}

my $source;
my $tk = length($pfam) || $download ? '' : getProgPaths('GTDBtk_DB', 0) // '';
$tk =~ s{/+$}{};
sub dat_next_to {
	my ($lib) = @_;
	(my $plain = $lib) =~ s/\.gz$//;
	return (grep { -s $_ } ("$plain.dat", "$plain.dat.gz"))[0] // '';
}
if (length $pfam) {
	$source = "local libraries $pfam, $tigrfam";
} elsif (!$download && length($tk) && -s "$tk/markers/pfam/Pfam-A.hmm" && -s "$tk/markers/tigrfam/tigrfam.hmm") {
	($pfam, $tigrfam) = ("$tk/markers/pfam/Pfam-A.hmm", "$tk/markers/tigrfam/tigrfam.hmm");
	$source = "libraries of the GTDB-Tk reference data ($tk/markers)";
} elsif (!$download && -s "$mfDir/gits/XGTDB/hmm/pfam/Pfam-A.hmm" && -s "$mfDir/gits/XGTDB/hmm/tigrfam/tigrfam.hmm") {
	($pfam, $tigrfam) = ("$mfDir/gits/XGTDB/hmm/pfam/Pfam-A.hmm", "$mfDir/gits/XGTDB/hmm/tigrfam/tigrfam.hmm");
	$source = "libraries of the former extract_gtdb_mg checkout ($mfDir/gits/XGTDB/hmm)";
} else {
	($pfam, $tigrfam) = map { fetch($URL{$_}) } qw(pfam tigrfam);
	$source = "Pfam 33.1 ($URL{pfam}) and TIGRFAMs 15.0 ($URL{tigrfam})";
}
$pfamDat = dat_next_to($pfam) unless length $pfamDat;
my $datSource = $pfamDat;
unless (length $pfamDat) {
	$pfamDat = fetch($URL{pfamdat});
	$datSource = "$URL{pfamdat} (no Pfam-A.hmm.dat next to $pfam)";
	print "Using the clans of Pfam 33.1: $datSource\n";
}

# Pfam families: name => {acc, clan, nested names}; the clans of the Pfam markers
my $markers = gtdb_marker_sets();
my (%family, %nameOfAcc);
{
	my ($in) = gzipopen($pfamDat, 'Pfam-A.hmm.dat', 1, 0);
	my %cur;
	while (my $line = <$in>) {
		if ($line =~ m{^//}) {
			if (defined $cur{ID}) {
				$family{$cur{ID}} = {acc => $cur{AC} // '', clan => $cur{CL} // '', nested => $cur{NE} // []};
				(my $base = $cur{AC} // '') =~ s/\.\d+$//;
				$nameOfAcc{$base} = $cur{ID} if length $base;
			}
			%cur = ();
			next;
		}
		next unless $line =~ /^#=GF\s+(ID|AC|CL|NE)\s+(\S+?);?\s*$/;
		if ($1 eq 'NE') { push @{$cur{NE}}, $2 } else { $cur{$1} = $2 }
	}
	close $in;
}
die "No Pfam families in $pfamDat\n" unless %family;
my %markerClan;
for my $id (grep { $markers->{$_}{db} eq 'pfam' } keys %{$markers}) {
	my $name = $nameOfAcc{$markers->{$id}{base}};
	$markerClan{$family{$name}{clan}} = 1 if defined($name) && length $family{$name}{clan};
}
my %inClans = map { $_ => 1 } grep { $markerClan{$family{$_}{clan}} } keys %family;

my $stage = "$outD.tmp.$$";
remove_tree($stage) if -e $stage;
my $compD = "$stage/$GTDB_COMPETITION_FILES{dir}";
make_path("$stage/pfam", "$stage/tigrfam", $compD);
my (%found, @versionNotes, %compIdentity, %compCount);
my %compFile = (pfam => "$compD/$GTDB_COMPETITION_FILES{pfam}", tigrfam => "$compD/$GTDB_COMPETITION_FILES{tigrfam}");
my %clanWritten; # Pfam-A.hmm.dat name => the model's NAME in the library (what hmmsearch reports)
for my $lib ([$pfam, 'pfam'], [$tigrfam, 'tigrfam']) {
	my ($path, $db) = @{$lib};
	my ($in) = gzipopen($path, "$db HMM library", 1, 0);
	open my $comp, '>', $compFile{$db} or die "Cannot write $compFile{$db}: $!\n";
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
		# competition: every TIGRFAM; the Pfam families of the marker clans
		my $fam;
		if ($db eq 'pfam') {
			(my $base = $acc) =~ s/\.\d+$//;
			$fam = $nameOfAcc{$base} // ($family{$name} ? $name : undef);
			$fam = undef unless defined($fam) && $inClans{$fam} && !exists $clanWritten{$fam};
		}
		if ($db eq 'tigrfam' || defined $fam) {
			print {$comp} $record;
			my $identity = hmm_header_identity($record);
			if (defined $fam) {
				$clanWritten{$fam} = $name;
				$identity .= "\t$family{$fam}{clan}";
			}
			push @{$compIdentity{$db}}, $identity;
			$compCount{$db}++;
		}
		($record, $acc, $name) = ('', '', '');
	}
	close $in;
	close $comp or die "Cannot close $compFile{$db}: $!\n";
}
my @missing = sort grep { !$found{$_} } keys %{$markers};
if (@missing) {
	remove_tree($stage);
	die scalar(@missing) . " GTDB marker HMMs are not in the libraries ($source): @missing\n";
}
die "No TIGRFAM models in $tigrfam\n" unless $compCount{tigrfam};
my @clanMissing = sort grep { !exists $clanWritten{$_} } keys %inClans;
print scalar(@clanMissing) . " Pfam families of the marker clans are not in $pfam: @clanMissing\n"
	if @clanMissing;

# nested families, both ways (Pfam-A.hmm.dat may list them by name or accession), by
# the names of the models written
my %nested;
for my $fam (keys %clanWritten) {
	for my $ne (@{$family{$fam}{nested}}) {
		(my $base = $ne) =~ s/\.\d+$//;
		my $other = $family{$ne} ? $ne : $nameOfAcc{$base};
		next unless defined($other) && exists $clanWritten{$other};
		$nested{$clanWritten{$fam}}{$clanWritten{$other}} = 1;
		$nested{$clanWritten{$other}}{$clanWritten{$fam}} = 1;
	}
}
my $clanTable = "$compD/$GTDB_COMPETITION_FILES{clans}";
open my $ct, '>', $clanTable or die "Cannot write $clanTable: $!\n";
print {$ct} "#name\taccession\tclan\tnested\n";
my @clanLines;
for my $fam (sort { $clanWritten{$a} cmp $clanWritten{$b} } keys %clanWritten) {
	my $name = $clanWritten{$fam};
	push @clanLines, join("\t", $name, $family{$fam}{acc}, $family{$fam}{clan},
		join(',', sort keys %{$nested{$name} // {}}));
}
print {$ct} "$_\n" for @clanLines;
close $ct or die "Cannot close $clanTable: $!\n";

# MANIFEST: what identifies the competition libraries (nothing about paths or dates, so
# the same models from another source give the same identity)
open my $mf, '>', "$compD/$GTDB_COMPETITION_FILES{manifest}" or die "Cannot write MANIFEST: $!\n";
print {$mf} "format\t1\n";
print {$mf} "tigrfam_models\t$compCount{tigrfam}\n";
print {$mf} "tigrfam_identity\t" . sha256_hex(join("\n", sort @{$compIdentity{tigrfam}})) . "\n";
print {$mf} "pfam_clans\t" . scalar(keys %markerClan) . "\n";
print {$mf} "pfam_models\t" . ($compCount{pfam} // 0) . "\n";
print {$mf} "pfam_identity\t" . sha256_hex(join("\n", sort(@{$compIdentity{pfam} // []}), @clanLines)) . "\n";
close $mf or die "Cannot close MANIFEST: $!\n";

open my $v, '>', "$stage/VERSION" or die "Cannot write $stage/VERSION: $!\n";
print {$v} "release=Pfam33.1+TIGRFAMs15.0\n" if $source =~ /^Pfam 33\.1/;
print {$v} "release=GTDB marker HMMs from $source\n" unless $source =~ /^Pfam 33\.1/;
print {$v} "source=$source\nclans=$datSource\ncreated=" . strftime('%Y-%m-%d', localtime) . "\n";
print {$v} "note=other model version: @versionNotes\n" if @versionNotes;
close $v or die "Cannot close $stage/VERSION: $!\n";

remove_tree($outD) if -e $outD;
make_path(dirname($outD));
rename $stage, $outD or die "Cannot rename $stage to $outD: $!\n";
my $check = resolve_gtdb_marker_hmms(hmm_dir => $outD);
die "Marker HMM folder $outD is incomplete after writing: $check->{error}\n" if $check->{error};
print "Wrote " . scalar(keys %found) . " GTDB marker HMMs to $outD ($source)\n";
print "Competition libraries: $compCount{tigrfam} TIGRFAMs; " . ($compCount{pfam} // 0)
	. " Pfam families of " . scalar(keys %markerClan) . " clans\n";
print "Models with another version than GTDB's list: @versionNotes\n" if @versionNotes;
remove_tree($tmpD) if length($tmpD) && $tmpD =~ /gtdbMarkerHMMs\.download$/ && -d $tmpD;
exit 0;

# Downloads into the download folder (--tmp, else gtdbMarkerHMMs.download next to the output).
sub fetch {
	my ($url) = @_;
	$tmpD = dirname($outD) . "/gtdbMarkerHMMs.download" unless length $tmpD;
	make_path($tmpD);
	my $dest = "$tmpD/" . (split m{/}, $url)[-1];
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
