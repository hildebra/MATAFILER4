#!/usr/bin/env perl
# The functional-annotation databases that installer.sh downloads, and the files the pipeline reads
# from them. One table holds version, source and target of each database; "install" downloads the
# source files into the database folder and writes there exactly what the consumers open:
#
#   kofam      FOAMhmm_DB        geneCat.pl -mode KOfam (alias FOAM): kofam.hmm (the profiles that have
#                                a threshold, one library for hmmsearch) and ko_list (threshold and
#                                score type per KO, applied by secScripts/functions/hmmBestHit.pl -k)
#   amrfinder  ABresHMM_DB       geneCat.pl -mode AMRFinder (alias ABR): AMR.LIB (every model with a
#                                TC cutoff, for hmmsearch --cut_tc) and AMR.LIB.anno.tsv (model ->
#                                family;subclass;class;subtype from fam.tsv)
#   mobileog   ACL_path_DB       -DiaDBs/-functDB ACL: mobileOG-db.faa
#   card       ABRcard_path_DB   ABRc: card.parsed.f11.faa, card.parsed.f11.tab.map (id, ARO, name, drug
#                                classes, bit-score cutoff), card.version.txt
#   vfdb       VirDB_path_DB     VFA/VFB: VFDB_setA_pro.fas, VFDB_setB_pro.fas, VF.tab (prepVFDB.pl)
#   tcdb       TCDB_path_DB      TCDB: tcdb.faa, TCDBhir.txt
#   cazy       CAZy_path_DB      CZy: CAZyDB.fa (headers "family;family|accession"),
#                                cazy_substrate_info.txt, MohCzy.tax
# Each DIAMOND database also gets <fasta>.db.dmnd and <fasta>.length, which the pipeline would
# otherwise build on first use (and for which DBDir would have to be writable for every user).
# KEGG (KEGG_path_DB) is licensed and is not downloaded here.
#
# Usage:
#   funcDBs.pl table                         id, name, config key, version, folder under [DBDir]/Funct/,
#                                            size, licence note (tab separated)
#   funcDBs.pl dir <id> <config value>       the database folder for the value of the config key
#   funcDBs.pl complete <id> <folder>        exit 0 if every file the pipeline needs is there
#   funcDBs.pl install <id> <folder> [--threads N] [--diamond CMD] [--refresh 1]
#       downloads what is missing (wget, else curl), prepares, indexes. A source file that is already
#       in the folder under its download name is used instead of downloading it: so a file a server
#       only hands to a browser can be put there by hand.
#
# Sources, checked 2026-12-08:
#   KOfam        https://www.genome.jp/ftp/db/kofam/archives/<date>/{ko_list.gz,profiles.tar.gz};
#                profiles/Kxxxxx.hmm carry no GA/TC lines, the cutoffs are in ko_list (threshold,
#                score_type full|domain; "-" = no threshold). KofamScan (github.com/takaram/kofam_scan)
#                runs "hmmsearch -T 0 --tblout" and keeps a hit when the full-sequence score (or, for
#                score_type domain, the best domain score) reaches the threshold.
#   AMRFinderPlus https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/AMRFinderPlus/database/4.2/<version>/
#                {AMR.LIB,fam.tsv}; the models carry TC lines equal to fam.tsv's hmm_tc1/hmm_tc2, and
#                AMRFinderPlus itself searches with "hmmsearch --cut_tc".
#   mobileOG-db  release beatrix-1.6. The project only offers it on its download page, as a link
#                signed for 15 minutes: the page is read and its link to beatrix-1-6_v1_all.zip followed.
#   CARD         https://card.mcmaster.ca/download/0/broadstreet-v<version>.tar.bz2 (card.json)
#   VFDB         https://www.mgc.ac.cn/VFs/Down/VFDB_set{A,B}_pro.fas.gz (no releases; the server may
#                answer a script with a browser check page, which is detected and reported)
#   TCDB         https://www.tcdb.org/public/tcdb and .../cgi-bin/projectv/public/families.py (no releases)
#   CAZy         dbCAN's copy: https://dbcan.s3.us-west-2.amazonaws.com/<release>/{CAZyDB.<date>.fa,
#                fam-substrate-mapping.tsv}
package MF4FuncDBs;

use strict;
use warnings;
no warnings 'once'; # $IO::Uncompress::*Error of the modules required at run time
use Cwd qw(abs_path);
use File::Basename qw(basename dirname);
use File::Path qw(make_path remove_tree);
use FindBin qw($Bin);

my $KOFAM = '2026-10-01';
my $AMRFINDER = '2026-10-29.1';
my $CARD = '4.0.2';
my $DBCAN = 'db_v5-2-9_11-3-2026';
my $CAZYDB = '08052026';
my $MOBILEOG_PAGE = 'https://mobileogdb.flsi.cloud.vt.edu/entries/database_download';
my $AMR_URL = "https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/AMRFinderPlus/database/4.2/$AMRFINDER";

# sources: [name in the folder, URL (or code giving it), kind for the content check, files made from it]
# files: what "complete" asks for; diamond: FASTA files that get <fasta>.db.dmnd and <fasta>.length;
# keyfile: the file the config key names, when it is not the folder
our @DATABASES = (
	{ id => 'kofam', name => 'KOfam', key => 'FOAMhmm_DB', version => $KOFAM, folder => "KOfam/$KOFAM",
		keyfile => 'kofam.hmm', files => [qw(kofam.hmm ko_list)], diamond => [],
		size => '1.5 GB download, about 7 GB installed',
		licence => 'KO definitions are copyrighted by Kanehisa Laboratories; KEGG licence terms apply (commercial use needs a licence, www.kegg.jp/kegg/legal.html)',
		sources => [
			['ko_list.gz', "https://www.genome.jp/ftp/db/kofam/archives/$KOFAM/ko_list.gz", 'gzip', ['ko_list']],
			['profiles.tar.gz', "https://www.genome.jp/ftp/db/kofam/archives/$KOFAM/profiles.tar.gz", 'gzip', ['kofam.hmm']],
		],
		prepare => \&prepare_kofam },
	{ id => 'amrfinder', name => 'AMRFinderPlus HMM', key => 'ABresHMM_DB', version => $AMRFINDER,
		folder => "AMRFinderPlus/$AMRFINDER", keyfile => 'AMR.LIB', files => [qw(AMR.LIB AMR.LIB.anno.tsv)], diamond => [],
		size => '110 MB', licence => 'public domain (NCBI)',
		sources => [
			['fam.tsv', "$AMR_URL/fam.tsv", 'text', ['AMR.LIB.anno.tsv']],
			['AMR.LIB.download', "$AMR_URL/AMR.LIB", 'hmm', ['AMR.LIB']],
		],
		prepare => \&prepare_amrfinder },
	{ id => 'mobileog', name => 'mobileOG-db', key => 'ACL_path_DB', version => 'beatrix-1.6',
		folder => 'mobileOG/beatrix-1.6', files => ['mobileOG-db.faa'], diamond => ['mobileOG-db.faa'],
		size => 'about 440 MB download, 0.8 GB installed', licence => 'GPL-3.0 (project repository)',
		sources => [['beatrix-1-6_v1_all.zip', \&mobileog_url, 'zip', ['mobileOG-db.faa']]],
		prepare => \&prepare_mobileog },
	{ id => 'card', name => 'CARD', key => 'ABRcard_path_DB', version => $CARD, folder => "CARD/$CARD",
		files => [qw(card.parsed.f11.faa card.parsed.f11.tab.map card.version.txt)], diamond => ['card.parsed.f11.faa'],
		size => '5 MB download, 10 MB installed',
		licence => 'free for academic use; any use by a commercial organisation needs a licence from McMaster University (card.mcmaster.ca/about)',
		sources => [["broadstreet-v$CARD.tar.bz2", "https://card.mcmaster.ca/download/0/broadstreet-v$CARD.tar.bz2", 'bzip2',
			[qw(card.parsed.f11.faa card.parsed.f11.tab.map card.version.txt)]]],
		prepare => \&prepare_card },
	{ id => 'vfdb', name => 'VFDB', key => 'VirDB_path_DB', version => 'current', folder => 'VIRDB',
		files => [qw(VFDB_setA_pro.fas VFDB_setB_pro.fas VF.tab)], diamond => [qw(VFDB_setA_pro.fas VFDB_setB_pro.fas)],
		size => '10 MB download, 40 MB installed', licence => 'free to use, cite VFDB',
		sources => [
			['VFDB_setA_pro.fas.gz', 'https://www.mgc.ac.cn/VFs/Down/VFDB_setA_pro.fas.gz', 'gzip', ['VFDB_setA_pro.fas']],
			['VFDB_setB_pro.fas.gz', 'https://www.mgc.ac.cn/VFs/Down/VFDB_setB_pro.fas.gz', 'gzip', ['VFDB_setB_pro.fas']],
		],
		hint => 'The VFDB server may hand its files only to a browser. Then download VFDB_setA_pro.fas.gz and VFDB_setB_pro.fas.gz from https://www.mgc.ac.cn/VFs/download.htm, put them into the folder above and rerun the installer.',
		prepare => \&prepare_vfdb },
	{ id => 'tcdb', name => 'TCDB', key => 'TCDB_path_DB', version => 'current', folder => 'TCDB',
		files => [qw(tcdb.faa TCDBhir.txt)], diamond => ['tcdb.faa'],
		size => '14 MB download, 40 MB installed', licence => 'CC BY-SA 3.0',
		sources => [
			['tcdb.download.faa', 'https://www.tcdb.org/public/tcdb', 'fasta', ['tcdb.faa']],
			['tcdb.families.tsv', 'https://www.tcdb.org/cgi-bin/projectv/public/families.py', 'text', ['TCDBhir.txt']],
		],
		prepare => \&prepare_tcdb },
	{ id => 'cazy', name => 'CAZy (dbCAN)', key => 'CAZy_path_DB', version => "dbCAN_$CAZYDB", folder => "CAZy/dbCAN_$CAZYDB",
		files => [qw(CAZyDB.fa cazy_substrate_info.txt MohCzy.tax)], diamond => ['CAZyDB.fa'],
		size => '2.5 GB download, about 5.5 GB installed', licence => 'CAZy data as redistributed by dbCAN; cite CAZy and dbCAN',
		sources => [
			['fam-substrate-mapping.tsv', "https://dbcan.s3.us-west-2.amazonaws.com/$DBCAN/fam-substrate-mapping.tsv", 'text', ['cazy_substrate_info.txt']],
			["CAZyDB.$CAZYDB.fa", "https://dbcan.s3.us-west-2.amazonaws.com/$DBCAN/CAZyDB.$CAZYDB.fa", 'fasta', [qw(CAZyDB.fa cazy_substrate_info.txt)]],
		],
		prepare => \&prepare_cazy },
);

# TC classes and subclasses (https://www.tcdb.org/browse.php, 2026-12-08); TCDB has no table of them
my %TC_CLASS = (1 => 'Channels/Pores', 2 => 'Electrochemical Potential-driven Transporters',
	3 => 'Primary Active Transporters', 4 => 'Group Translocators', 5 => 'Transmembrane Electron Carriers',
	6 => 'Membrane Transporter Metabolons (MTM)', 8 => 'Accessory Factors Involved in Transport',
	9 => 'Incompletely Characterized Transport Systems');
my %TC_SUBCLASS = (
	'1.A' => 'alpha-Type Channels', '1.B' => 'beta-Barrel Porins', '1.C' => 'Pore-Forming Toxins (Proteins and Peptides)',
	'1.D' => 'Non-Ribosomally Synthesized Channels', '1.E' => 'Holins', '1.F' => 'Vesicle Fusion Pores',
	'1.G' => 'Viral Fusion Pores', '1.H' => 'Paracellular Channels', '1.I' => 'Membrane-bounded Channels',
	'1.J' => 'Virion Egress Pyramidal Apertures', '1.K' => 'Phage DNA Injection Channels', '1.L' => 'Tunneling Nanotubes, TNTs',
	'1.M' => 'Membrane Fusion-mediating Spanins', '1.N' => 'Cell Fusion Pores',
	'1.O' => 'Physical Force (Sonoporation/Electroporation/Voltage, etc.)-induced Pores',
	'1.P' => 'Non-Envelop Virus Penetration Complex', '1.Q' => 'Fungal Septal Pores',
	'1.R' => 'Membrane Contact Site (MCS) for Interorganellar Transport',
	'1.S' => 'Bacterial/Archaeal Micro/NanoCompartment Shell Protein Pores', '1.U' => 'Cell-Permeable Peptide (CPP)',
	'1.V' => 'Filamentous Cyanobacterial Septal Pores', '1.W' => 'Phage Portal Protein Subclass',
	'1.X' => 'Intra-flagellar/Intra-ciliary Transport (If/IcT) Family',
	'2.A' => 'Porters (uniporters, symporters, antiporters)', '2.B' => 'Non-ribosomally Synthesized Porters',
	'2.C' => 'Ion-gradient-driven energizers', '2.D' => 'Transcompartment Lipid Carrier',
	'3.A' => 'P-P-bond-hydrolysis-driven transporters', '3.B' => 'Decarboxylation-driven transporters',
	'3.C' => 'Methyltransfer-driven transporters', '3.D' => 'Oxidoreduction-driven transporters',
	'3.E' => 'Light absorption-driven transporters', '3.F' => 'Artificial (Unusual energy sources) Active Transporters',
	'4.A' => 'Phosphotransfer-driven Group Translocators (PTS)', '4.B' => 'Nicotinamide ribonucleoside uptake transporters',
	'4.C' => 'Acyl CoA ligase-coupled transporters', '4.D' => 'Polysaccharide Synthase/Exporters',
	'4.E' => 'Vacuolar Polyphosphate Polymerase-catalyzed Group Translocators',
	'4.F' => 'Choline/EthanolaminePhosphotransferase 1 (CEPT1)',
	'4.G' => 'Integral Membrane Protease Peptide Release (IMP-PR Translocators)',
	'4.H' => 'Lysylphosphatidylglycerol Synthase/Flippases',
	'5.A' => 'Transmembrane 2-electron transfer carriers', '5.B' => 'Transmembrane 1-electron transfer carriers',
	'6.A' => 'Natural Membrane Transporter Metabolons (NMTM)', '6.B' => 'Artificial Membrane Transporter Metabolons (AMTM)',
	'8.A' => 'Auxiliary transport proteins',
	'8.B' => 'Ribosomally synthesized protein/peptide toxins/agonists that target channels and carriers',
	'8.C' => 'Non-ribosomally synthesized toxins that target channels, carriers and pumps',
	'8.D' => 'Mimetic Membranes for Solubilizing Integral Membrane Proteins',
	'8.E' => 'Lipid-Protein Interactions That Influence Transport', '8.F' => 'Alternative Splicing Influencing Transport',
	'8.G' => 'Accessory Chemical Factors Involved in Transport',
	'8.H' => 'MicroRNAs that Influence the Activities of Transporters (mRNA-TA) Families',
	'9.A' => 'Recognized transporters of unknown biochemical mechanism', '9.B' => 'Putative transport proteins',
	'9.C' => 'Functionally characterized transporters lacking identified sequences');

my %OPT = (threads => 1, diamond => 'diamond', refresh => 0);

sub database {
	my ($id) = @_;
	my ($db) = grep { $_->{id} eq ($id // '') } @DATABASES;
	die "Unknown database '" . ($id // '') . "' (known: " . join(', ', map { $_->{id} } @DATABASES) . ")\n" unless $db;
	return $db;
}

# the folder a database goes to, from the value of its config key
sub target_dir {
	my ($db, $value) = @_;
	$value =~ s/\s+$//;
	die "$db->{key} is not set.\n" if $value eq '';
	if (defined $db->{keyfile}) {
		die "$db->{key} in config.txt is $value, not a file named $db->{keyfile}: its folder may hold another database.\n"
			unless basename($value) eq $db->{keyfile};
		return dirname($value);
	}
	$value =~ s{/+$}{};
	return $value;
}

sub missing_files {
	my ($db, $dir) = @_;
	my @need = (@{ $db->{files} }, map { ("$_.db.dmnd", "$_.length") } @{ $db->{diamond} });
	return grep { !-s "$dir/$_" } @need;
}

sub slurp { my ($file) = @_; open my $in, '<', $file or die "Cannot read $file: $!\n"; local $/; my $text = <$in>; close $in; return $text // ''; }

sub write_atomic {
	my ($file, $text) = @_;
	open my $out, '>', "$file.tmp" or die "Cannot write $file.tmp: $!\n";
	print {$out} $text or die "Cannot write $file.tmp: $!\n";
	close $out or die "Cannot write $file.tmp: $!\n";
	rename "$file.tmp", $file or die "Cannot rename $file.tmp: $!\n";
}

# names become rtk features: no hierarchy (;), AND (,) or OR (|) separators, no blanks
sub clean {
	my ($s) = @_;
	$s = '' unless defined $s;
	$s =~ s/^\s+|\s+$//g;
	$s =~ s/[;,|]+/_/g;
	$s =~ s/\s+/_/g;
	return $s;
}

# whether a downloaded file is what was asked for: a server error page or a browser check arrives with exit status 0
sub looks_like {
	my ($file, $kind) = @_;
	open my $in, '<:raw', $file or return 0;
	read($in, my $head, 512);
	close $in;
	$head //= '';
	return 0 if $head eq '';
	return $head =~ /^\x1f\x8b/ if $kind eq 'gzip';
	return $head =~ /^BZh/ if $kind eq 'bzip2';
	return $head =~ /^PK\x03\x04/ if $kind eq 'zip';
	return $head =~ /^>/ if $kind eq 'fasta';
	return $head =~ /^HMMER3/ if $kind eq 'hmm';
	return 1 if $kind eq 'html'; # a web page that is read for a link (mobileOG-db)
	return $head !~ /^\s*<(?:!DOCTYPE|html|\?xml)/i; # text
}

sub tool_available { my ($tool) = @_; return scalar grep { -x "$_/$tool" } split /:/, ($ENV{PATH} // ''); }

sub download {
	my ($url, $dest, $kind) = @_;
	my $part = "$dest.part";
	my @cmd = tool_available('wget') ? ('wget', '-q', '--tries=2', '--timeout=60', '-O', $part, $url)
		: tool_available('curl') ? ('curl', '-fsSL', '--retry', '1', '--connect-timeout', '60', '-o', $part, $url)
		: die "Neither wget nor curl is in PATH.\n";
	if (system(@cmd) != 0) {
		unlink $part;
		(my $shown = $url) =~ s/\?.*//;
		die "Download of $shown failed.\n";
	}
	unless (looks_like($part, $kind)) {
		unlink $part;
		(my $shown = $url) =~ s/\?.*//;
		die "$shown did not deliver a $kind file (an error or browser-check page instead).\n";
	}
	rename $part, $dest or die "Cannot rename $part: $!\n";
}

# mobileOG-db: the download page carries a link to the release archive that is signed for 15 minutes
sub mobileog_url {
	my ($dir) = @_;
	my $page = "$dir/.mobileOG-download-page";
	download($MOBILEOG_PAGE, $page, 'html');
	my $html = slurp($page);
	unlink $page;
	my ($link) = $html =~ m{href="([^"]*/beatrix-1-6_v1_all\.zip[^"]*)"};
	die "No link to beatrix-1-6_v1_all.zip on $MOBILEOG_PAGE: download the 'All Data' archive of Beatrix 1.6 there, "
		. "put it into $dir as beatrix-1-6_v1_all.zip and rerun the installer.\n" unless defined $link;
	$link =~ s/&amp;/&/g;
	return $link;
}

sub fetch {
	my ($db, $dir) = @_;
	for my $source (@{ $db->{sources} }) {
		my ($name, $url, $kind, $products) = @$source;
		my $have = !grep { !-s "$dir/$_" } @$products;
		next if $have && !$OPT{refresh};
		if (-s "$dir/$name" && looks_like("$dir/$name", $kind) && !$OPT{refresh}) {
			print "Using $dir/$name\n";
			next;
		}
		$url = $url->($dir) if ref $url;
		(my $shown = $url) =~ s/\?.*//;
		print "Downloading $shown\n";
		download($url, "$dir/$name", $kind);
	}
}

# a prepared file is written again when it is missing, when its source was downloaded again, or on --refresh
sub stale {
	my ($dir, $product, @sources) = @_;
	return 1 if $OPT{refresh} || !-s "$dir/$product";
	return scalar grep { -e "$dir/$_" && (stat "$dir/$_")[9] > (stat "$dir/$product")[9] } @sources;
}

sub gunzip_to {
	my ($from, $to) = @_;
	require IO::Uncompress::Gunzip;
	IO::Uncompress::Gunzip::gunzip($from => "$to.tmp", MultiStream => 1)
		or die "Cannot decompress $from: $IO::Uncompress::Gunzip::GunzipError\n";
	rename "$to.tmp", $to or die "Cannot rename $to.tmp: $!\n";
}

# ko_list: knum, threshold, score_type, ...; KOs without a threshold ("-") are left out
sub read_ko_list {
	my ($file) = @_;
	my %ko;
	open my $in, '<', $file or die "Cannot read $file: $!\n";
	while (my $line = <$in>) {
		my ($knum, $threshold, $type) = split /\t/, $line;
		next unless defined $type && $knum =~ /^K\d+$/ && $threshold =~ /^\d+(?:\.\d+)?$/;
		$ko{$knum} = [$threshold, $type];
	}
	close $in;
	die "No KO with a threshold in $file\n" unless %ko;
	return \%ko;
}

sub prepare_kofam {
	my ($dir) = @_;
	gunzip_to("$dir/ko_list.gz", "$dir/ko_list") if stale($dir, 'ko_list', 'ko_list.gz');
	return unless stale($dir, 'kofam.hmm', 'profiles.tar.gz');
	my $ko = read_ko_list("$dir/ko_list");
	# the archive holds one profile per KO (profiles/K00001.hmm) and two lists of KOs (*.hal)
	open my $in, '-|', 'tar', '-xzOf', "$dir/profiles.tar.gz" or die "Cannot run tar: $!\n";
	open my $out, '>', "$dir/kofam.hmm.tmp" or die "Cannot write $dir/kofam.hmm.tmp: $!\n";
	my ($kept, $seen) = (0, 0);
	{
		local $/ = "//\n";
		while (my $record = <$in>) {
			next unless $record =~ s/\A.*?(?=^HMMER3\/)//ms && $record =~ m{//\n\z};
			$seen++;
			my ($name) = $record =~ /^NAME\s+(\S+)/m;
			next unless defined $name && $ko->{$name};
			print {$out} $record or die "Cannot write $dir/kofam.hmm.tmp: $!\n";
			$kept++;
		}
	}
	close $in or die "tar could not read $dir/profiles.tar.gz\n";
	close $out or die "Cannot write $dir/kofam.hmm.tmp: $!\n";
	die "No KOfam profile with a threshold found in $dir/profiles.tar.gz\n" unless $kept;
	rename "$dir/kofam.hmm.tmp", "$dir/kofam.hmm" or die "Cannot rename $dir/kofam.hmm.tmp: $!\n";
	print "KOfam: $kept of $seen profiles have a threshold in ko_list and are in kofam.hmm\n";
	unlink "$dir/profiles.tar.gz";
}

# fam.tsv: one row per family; rows with an hmm_id describe a model of AMR.LIB
sub read_fam {
	my ($file) = @_;
	my (%col, %fam);
	open my $in, '<', $file or die "Cannot read $file: $!\n";
	while (my $line = <$in>) {
		$line =~ s/[\r\n]+\z//;
		my @f = split /\t/, $line, -1;
		if (!%col) {
			$f[0] =~ s/^#//;
			@col{@f} = (0 .. $#f);
			for my $need (qw(node_id hmm_id hmm_tc1 hmm_tc2 reportable type subtype class subclass family_name)) {
				die "$file has no column $need\n" unless defined $col{$need};
			}
			next;
		}
		my %row = map { $_ => $f[$col{$_}] // '' } keys %col;
		next if $row{hmm_id} eq '' || $row{hmm_id} eq '-';
		$fam{$row{hmm_id}} = \%row;
	}
	close $in;
	die "No HMM family in $file\n" unless %fam;
	return \%fam;
}

sub prepare_amrfinder {
	my ($dir) = @_;
	my $fam = read_fam("$dir/fam.tsv");
	my $number = qr/^-?\d+(?:\.\d+)?$/;
	my @models;
	if (stale($dir, 'AMR.LIB', 'AMR.LIB.download')) {
		# hmmsearch --cut_tc stops at a model without TC line: such a model gets the cutoffs of fam.tsv, or is left out
		open my $in, '<', "$dir/AMR.LIB.download" or die "Cannot read $dir/AMR.LIB.download: $!\n";
		open my $out, '>', "$dir/AMR.LIB.tmp" or die "Cannot write $dir/AMR.LIB.tmp: $!\n";
		my ($added, $dropped) = (0, 0);
		local $/ = "//\n";
		while (my $record = <$in>) {
			next unless $record =~ /^HMMER3/;
			my ($acc) = $record =~ /^ACC\s+(\S+)/m;
			my ($name) = $record =~ /^NAME\s+(\S+)/m;
			my $id = $acc // $name // next;
			if ($record !~ /^TC\s+\S+\s+\S+/m) {
				my $row = $fam->{$id};
				if ($row && $row->{hmm_tc1} =~ $number && $row->{hmm_tc2} =~ $number
					&& $record =~ s/^(?=(?:STATS|HMM) )/TC    $row->{hmm_tc1} $row->{hmm_tc2};\n/m) {
					$added++;
				} else {
					$dropped++;
					next;
				}
			}
			print {$out} $record or die "Cannot write $dir/AMR.LIB.tmp: $!\n";
			push @models, $id;
		}
		close $in;
		close $out or die "Cannot write $dir/AMR.LIB.tmp: $!\n";
		die "No HMM in $dir/AMR.LIB.download\n" unless @models;
		rename "$dir/AMR.LIB.tmp", "$dir/AMR.LIB" or die "Cannot rename $dir/AMR.LIB.tmp: $!\n";
		print "AMRFinderPlus: " . scalar(@models) . " models in AMR.LIB ($added got their TC cutoff from fam.tsv, $dropped without cutoff left out)\n";
		unlink "$dir/AMR.LIB.download";
	} else {
		open my $in, '<', "$dir/AMR.LIB" or die "Cannot read $dir/AMR.LIB: $!\n";
		my $name;
		while (my $line = <$in>) {
			$name = $1 if $line =~ /^NAME\s+(\S+)/;
			if ($line =~ /^ACC\s+(\S+)/) { push @models, $1; undef $name; }
			if ($line =~ m{^//}) { push @models, $name if defined $name; undef $name; }
		}
		close $in;
	}
	# model -> family;subclass;class;type. Families AMRFinderPlus does not report (reportable 0) keep an
	# empty annotation: a gene whose best model is one of them is not annotated.
	my $table = "#model\tannotation\treportable\ttype\tfamily_name\n";
	for my $id (sort @models) {
		my $row = $fam->{$id} or next;
		my @levels = (clean($row->{node_id}), map { my $v = clean($_); $v =~ s{/}{,}g; $v eq '' ? 'NA' : $v } @$row{qw(subclass class subtype)});
		my $annotation = ($row->{reportable} =~ /^[12]$/) ? join(';', @levels) : '';
		$table .= join("\t", $id, $annotation, $row->{reportable}, clean($row->{type}), $row->{family_name}) . "\n";
	}
	write_atomic("$dir/AMR.LIB.anno.tsv", $table);
}

# headers: mobileOG ID|gene name|best hit accession|major category|minor categories|source database|evidence type.
# DIAMOND reports a subject up to its first blank, so blanks inside a header become "_".
sub prepare_mobileog {
	my ($dir) = @_;
	my $zip = "$dir/beatrix-1-6_v1_all.zip";
	return unless stale($dir, 'mobileOG-db.faa', 'beatrix-1-6_v1_all.zip');
	require IO::Uncompress::Unzip;
	my $z = IO::Uncompress::Unzip->new($zip) or die "Cannot read $zip: $IO::Uncompress::Unzip::UnzipError\n";
	my ($found, $records) = ('', 0);
	for (my $status = 1; $status > 0; $status = $z->nextStream()) {
		my $member = $z->getHeaderInfo()->{Name} // '';
		next unless $member =~ /\.faa$/ && basename($member) !~ /^\._/;
		$found = $member;
		open my $out, '>', "$dir/mobileOG-db.faa.tmp" or die "Cannot write $dir/mobileOG-db.faa.tmp: $!\n";
		while (defined(my $line = $z->getline())) {
			$line =~ s/[\r\n]+\z//;
			if ($line =~ /^>/) {
				die "Unexpected header in $member of $zip: $line\n" unless $line =~ /^>mobileOG_\d+\|(?:[^|]*\|){3}/;
				$line =~ s/\s+/_/g;
				$records++;
			}
			print {$out} "$line\n" or die "Cannot write $dir/mobileOG-db.faa.tmp: $!\n";
		}
		close $out or die "Cannot write $dir/mobileOG-db.faa.tmp: $!\n";
		last;
	}
	$z->close();
	die "No protein FASTA (*.faa) with sequences in $zip\n" unless $found ne '' && $records;
	rename "$dir/mobileOG-db.faa.tmp", "$dir/mobileOG-db.faa" or die "Cannot rename $dir/mobileOG-db.faa.tmp: $!\n";
	print "mobileOG-db: $records proteins from $found\n";
	unlink $zip;
}

# card.json: the protein homolog models (the set CARD recommends for metagenomes: no resistance by
# mutation), each with its curated BLASTP bit-score cutoff
sub prepare_card {
	my ($dir) = @_;
	my $archive = "$dir/broadstreet-v$CARD.tar.bz2";
	return unless grep { stale($dir, $_, basename($archive)) } qw(card.parsed.f11.faa card.parsed.f11.tab.map card.version.txt);
	require JSON::PP;
	my $json;
	for my $member ('./card.json', 'card.json') {
		$json = qx{tar -xjOf "$archive" "$member" 2>/dev/null};
		last if $? == 0 && $json ne '';
	}
	die "Cannot read card.json from $archive (tar and bzip2 are needed)\n" unless defined $json && $json ne '';
	my $card = JSON::PP->new->utf8->decode($json);
	my ($fasta, $map, %seen) = ('', '');
	for my $model_id (sort { $a <=> $b } grep { /^\d+$/ } keys %$card) {
		my $model = $card->{$model_id};
		next unless ref $model eq 'HASH' && ($model->{model_type} // '') eq 'protein homolog model';
		my $cutoff = $model->{model_param}{blastp_bit_score}{param_value};
		next unless defined $cutoff && $cutoff =~ /^\d+(?:\.\d+)?$/;
		my $name = clean($model->{CARD_short_name} // $model->{model_name});
		my (%category, @drugs);
		for my $c (values %{ $model->{ARO_category} // {} }) {
			push @{ $category{ $c->{category_aro_class_name} // '' } }, clean($c->{category_aro_name});
		}
		@drugs = sort @{ $category{'Drug Class'} // [] };
		my $sequences = $model->{model_sequences}{sequence} // {};
		for my $sid (sort keys %$sequences) {
			my $protein = $sequences->{$sid}{protein_sequence} // next;
			my ($acc, $seq) = (clean($protein->{accession}), $protein->{sequence} // '');
			next if $seq eq '';
			my $id = join('|', ($acc eq '' ? "model$model_id" : $acc), "ARO:$model->{ARO_accession}", $name);
			next if $seen{$id}++;
			$fasta .= ">$id\n$seq\n";
			$map .= join("\t", $id, "ARO:$model->{ARO_accession}", $name, join(',', @drugs), $cutoff,
				join(',', sort @{ $category{'AMR Gene Family'} // [] }), join(',', sort @{ $category{'Resistance Mechanism'} // [] })) . "\n";
		}
	}
	die "No protein homolog model with a bit-score cutoff in card.json of $archive\n" if $fasta eq '';
	write_atomic("$dir/card.parsed.f11.faa", $fasta);
	write_atomic("$dir/card.parsed.f11.tab.map", $map);
	write_atomic("$dir/card.version.txt", "CARD " . ($card->{_version} // $CARD) . ", protein homolog models: " . scalar(keys %seen)
		. " sequences\nhttps://card.mcmaster.ca/download - use by commercial organisations needs a licence from McMaster University\n");
	print "CARD " . ($card->{_version} // $CARD) . ": " . scalar(keys %seen) . " protein homolog sequences\n";
}

sub repository { return abs_path("$Bin/../.."); }

sub prepare_vfdb {
	my ($dir) = @_;
	for my $set (qw(VFDB_setA_pro.fas VFDB_setB_pro.fas)) {
		next unless stale($dir, $set, "$set.gz");
		gunzip_to("$dir/$set.gz", "$dir/$set");
		die "$dir/$set.gz does not hold a protein FASTA\n" unless looks_like("$dir/$set", 'fasta');
	}
	return unless stale($dir, 'VF.tab', qw(VFDB_setA_pro.fas VFDB_setB_pro.fas));
	my $repo = repository();
	system($^X, "-I$repo", "$repo/secScripts/functions/prepVFDB.pl", $dir) == 0 or die "prepVFDB.pl failed for $dir\n";
}

sub prepare_tcdb {
	my ($dir) = @_;
	if (stale($dir, 'tcdb.faa', 'tcdb.download.faa')) {
		# subjects are read as gnl|TC-DB|<accession>|<TC number>
		open my $in, '<', "$dir/tcdb.download.faa" or die "Cannot read $dir/tcdb.download.faa: $!\n";
		open my $out, '>', "$dir/tcdb.faa.tmp" or die "Cannot write $dir/tcdb.faa.tmp: $!\n";
		my (%seen, $keep, $records);
		while (my $line = <$in>) {
			$line =~ s/[\r\n]+\z//;
			if ($line =~ /^>(\S+)/) {
				my $id = $1;
				$keep = $id =~ /^gnl\|TC-DB\|[^|]+\|\d+\.[A-Z]+\.\d+/ && !$seen{$id}++;
				$records++ if $keep;
			}
			print {$out} "$line\n" or die "Cannot write $dir/tcdb.faa.tmp: $!\n" if $keep;
		}
		close $in;
		close $out or die "Cannot write $dir/tcdb.faa.tmp: $!\n";
		die "No gnl|TC-DB|accession|TC-number sequence in $dir/tcdb.download.faa\n" unless $records;
		rename "$dir/tcdb.faa.tmp", "$dir/tcdb.faa" or die "Cannot rename $dir/tcdb.faa.tmp: $!\n";
		print "TCDB: $records proteins\n";
		unlink "$dir/tcdb.download.faa";
	}
	return unless stale($dir, 'TCDBhir.txt', 'tcdb.families.tsv');
	# TCDBhir.txt: blocks separated by an empty line; "subclass - its name - class name", then "family - name"
	my %families;
	open my $in, '<', "$dir/tcdb.families.tsv" or die "Cannot read $dir/tcdb.families.tsv: $!\n";
	while (my $line = <$in>) {
		$line =~ s/[\r\n]+\z//;
		my ($family, $name) = split /\t/, $line, 2;
		next unless defined $name && $family =~ /^(\d+\.[A-Z]+)\.\d+$/;
		$name =~ s/^\s+|\s+$//g;
		$name =~ s/\s+-\s+/-/g; # " - " separates the fields of TCDBhir.txt
		$families{$1}{$family} = $name;
	}
	close $in;
	die "No TC family in $dir/tcdb.families.tsv\n" unless %families;
	my $text = '';
	for my $subclass (sort keys %families) {
		my ($class) = $subclass =~ /^(\d+)/;
		$text .= "\n$subclass - " . ($TC_SUBCLASS{$subclass} // $subclass) . " - " . ($TC_CLASS{$class} // $class) . "\n";
		my $block = $families{$subclass};
		$text .= "$_ - $block->{$_}\n" for sort { ($a =~ /(\d+)$/)[0] <=> ($b =~ /(\d+)$/)[0] } keys %$block;
	}
	write_atomic("$dir/TCDBhir.txt", $text);
}

# dbCAN headers are accession|family|family|...|EC number. The pipeline reads the families of a
# subject from its first "|" field, separated by ";".
sub prepare_cazy {
	my ($dir) = @_;
	my $raw = "CAZyDB.$CAZYDB.fa";
	return unless stale($dir, 'CAZyDB.fa', $raw) || stale($dir, 'cazy_substrate_info.txt', 'fam-substrate-mapping.tsv') || !-s "$dir/MohCzy.tax";
	my %substrates;
	open my $map, '<', "$dir/fam-substrate-mapping.tsv" or die "Cannot read $dir/fam-substrate-mapping.tsv: $!\n";
	while (my $line = <$map>) {
		$line =~ s/[\r\n]+\z//;
		my ($high, undef, $family) = split /\t/, $line, -1;
		next unless defined $family && $family =~ /^[A-Z]+\d+/;
		$substrates{$family}{ clean($_) } = 1 for grep { /\S/ } split /;/, $high;
	}
	close $map;
	die "No family in $dir/fam-substrate-mapping.tsv\n" unless %substrates;
	my %families;
	if (stale($dir, 'CAZyDB.fa', $raw)) {
		open my $in, '<', "$dir/$raw" or die "Cannot read $dir/$raw: $!\n";
		open my $out, '>', "$dir/CAZyDB.fa.tmp" or die "Cannot write $dir/CAZyDB.fa.tmp: $!\n";
		my ($keep, $records, $skipped) = (0, 0, 0);
		while (my $line = <$in>) {
			$line =~ s/[\r\n]+\z//;
			if ($line =~ /^>(\S+)/) {
				my ($acc, @fields) = split /\|/, $1;
				my %dup;
				my @fam = grep { !$dup{$_}++ } grep { $_ ne '' && !/^\d+\.[\d-]+\.[\w-]+\.[\w-]+$/ } map { clean($_) } @fields;
				$keep = @fam > 0;
				if ($keep) { $records++; $families{$_} = 1 for @fam; $line = '>' . join(';', @fam) . "|$acc"; }
				else { $skipped++; }
			}
			print {$out} "$line\n" or die "Cannot write $dir/CAZyDB.fa.tmp: $!\n" if $keep;
		}
		close $in;
		close $out or die "Cannot write $dir/CAZyDB.fa.tmp: $!\n";
		die "No sequence with a CAZy family in $dir/$raw\n" unless $records;
		rename "$dir/CAZyDB.fa.tmp", "$dir/CAZyDB.fa" or die "Cannot rename $dir/CAZyDB.fa.tmp: $!\n";
		print "CAZy: $records proteins" . ($skipped ? " ($skipped without family left out)" : '') . "\n";
		unlink "$dir/$raw";
	} else {
		open my $in, '<', "$dir/CAZyDB.fa" or die "Cannot read $dir/CAZyDB.fa: $!\n";
		while (my $line = <$in>) { next unless $line =~ /^>([^|\s]+)/; $families{$_} = 1 for split /;/, $1; }
		close $in;
	}
	# one row per family or subfamily of the FASTA; a subfamily (GH13_14) has the substrates of its family
	my $table = "#family\tsubstrates (dbCAN fam-substrate-mapping, Substrate_high_level)\n";
	for my $family (sort keys %families) {
		(my $parent = $family) =~ s/_\d+$//;
		my $s = $substrates{$family} // $substrates{$parent} // {};
		$table .= "$family\t" . join(',', sort keys %$s) . "\n";
	}
	write_atomic("$dir/cazy_substrate_info.txt", $table);
	# dbCAN's FASTA names no organism: no kingdom table, all hits are counted as unclassified
	write_atomic("$dir/MohCzy.tax", "#organism\tkingdom (none: the dbCAN FASTA does not name organisms)\n") unless -s "$dir/MohCzy.tax";
}

sub index_fasta {
	my ($dir, $fasta) = @_;
	my $fa = "$dir/$fasta";
	my $repo = repository();
	if ($OPT{refresh} || !-s "$fa.length" || (stat "$fa.length")[9] < (stat $fa)[9]) {
		system($^X, "-I$repo", "$repo/secScripts/assemblies/geneLengthFasta.pl", $fa, "$fa.length") == 0
			or die "Cannot write the sequence lengths of $fa\n";
	}
	if ($OPT{refresh} || !-s "$fa.db.dmnd" || (stat "$fa.db.dmnd")[9] < (stat $fa)[9]) {
		unlink "$fa.db.tmp.dmnd";
		system("$OPT{diamond} makedb --in '$fa' -d '$fa.db.tmp' -p $OPT{threads} --quiet") == 0 && -s "$fa.db.tmp.dmnd"
			or die "Cannot build the DIAMOND index of $fa ($OPT{diamond} makedb)\n";
		rename "$fa.db.tmp.dmnd", "$fa.db.dmnd" or die "Cannot rename $fa.db.tmp.dmnd: $!\n";
	}
}

sub install {
	my ($db, $dir) = @_;
	make_path($dir) unless -d $dir;
	die "$dir is not a directory.\n" unless -d $dir;
	fetch($db, $dir);
	$db->{prepare}->($dir);
	index_fasta($dir, $_) for @{ $db->{diamond} };
	my @missing = missing_files($db, $dir);
	die "$db->{name}: still missing in $dir: @missing\n" if @missing;
	write_atomic("$dir/MF4.source.txt", "$db->{name} $db->{version}, installed " . localtime() . " by helpers/install/funcDBs.pl\n"
		. join('', map { (ref $_->[1] ? $MOBILEOG_PAGE : $_->[1]) . "\n" } @{ $db->{sources} }) . "Licence: $db->{licence}\n");
	print "$db->{name} $db->{version} is ready in $dir\n";
}

sub main {
	my ($command, @args) = @_;
	$command //= '';
	if ($command eq 'table') {
		print join("\t", @$_{qw(id name key version folder size licence)}) . "\n" for @DATABASES;
		return 0;
	}
	my $db = database(shift @args);
	my $where = shift @args;
	die "Usage: $0 table | dir <id> <config value> | complete <id> <folder> | install <id> <folder> [--threads N] [--diamond CMD] [--refresh 1]\n"
		unless defined $where && $command =~ /^(?:dir|complete|install)$/;
	while (@args) {
		my $option = shift @args;
		$option =~ s/^--// && exists $OPT{$option} && @args or die "Unknown or incomplete option $option\n";
		$OPT{$option} = shift @args;
	}
	if ($command eq 'dir') {
		print target_dir($db, $where) . "\n";
		return 0;
	}
	$where =~ s{/+$}{};
	if ($command eq 'complete') {
		my @missing = missing_files($db, $where);
		print "missing: @missing\n" if @missing;
		return @missing ? 1 : 0;
	}
	eval { install($db, $where); 1 } or do {
		my $error = $@;
		$error .= "$db->{hint}\n" if $db->{hint};
		die $error;
	};
	return 0;
}

unless (caller) {
	my $status = eval { main(@ARGV) };
	if (!defined $status) {
		print STDERR $@;
		exit 2;
	}
	exit $status;
}

1;
