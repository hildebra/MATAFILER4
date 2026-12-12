package Mods::MarkerGenes;

# Marker-gene tables of an assembly: ContigStats/GTDBmg (GTDB bac120/ar53 markers)
# and ContigStats/FMG (fetchMG). This module holds the GTDB marker sets, finds the
# marker HMMs of the installed GTDB release, and decides when a table is complete.
#
# A table is complete only when the stone written after it exists. An empty table
# is a valid result (an assembly without marker genes). The GTDB stone also records
# which extractor and which marker HMMs made the table, so a table made by an older
# extractor or from another GTDB release is extracted again.
#
# Besides the 168 marker models, the extractor needs the competition libraries of
# GTDB-Tk's top-hit step: all TIGRFAM models, and the Pfam families of the clans that
# hold a Pfam marker (with their clan table). They live in the competition/ folder of
# MATAFILER4's own marker folder (GTDBmarkerHMMs), written by gtdbMarkerHMMs.pl, also
# when the marker models themselves come from GTDB-Tk data.

use strict;
use warnings;

use Exporter qw(import);
use File::Basename qw(basename);
use File::Spec;
use Digest::SHA qw(sha256_hex);

use Mods::IO_Tamoc_progs qw(getProgPaths);

our @EXPORT_OK = qw(
	gtdb_marker_sets gtdb_marker_id
	resolve_gtdb_marker_hmms current_gtdb_marker_hmms
	require_gtdb_marker_hmms gtdb_marker_install_hint
	read_marker_stone write_marker_stone
	gtdb_markers_status gtdb_markers_complete
	fmg_markers_complete fmg_write_stone
	hmm_header_identity read_pfam_clans
	$GTDB_MARKER_EXTRACTOR_VERSION $GTDB_MARKER_TABLE $GTDB_MARKER_STONE
	$FMG_TABLE $FMG_STONE %GTDB_COMPETITION_FILES
	read_marker_lca_cutoffs marker_lca_id $MARKER_LCA_FLAGS @MARKER_LCA_RANKS
	marker_lca_search_cmd $MARKER_LCA_SEARCH
);

# Raise when the extractor's output changes: every table is then extracted again.
# 2: GTDB-Tk's competition against all TIGRFAMs and the Pfam marker clans.
our $GTDB_MARKER_EXTRACTOR_VERSION = '2';
our $GTDB_MARKER_TABLE = 'marker_genes_meta.tsv';
our $GTDB_MARKER_STONE = 'marker_genes.sto';
our $FMG_TABLE = 'FMGids.txt';
our $FMG_STONE = 'FMG.sto';

# Files of a competition/ folder. MANIFEST (written last by gtdbMarkerHMMs.pl) holds the
# model counts and identities; its checksum is part of the HMM fingerprint.
our %GTDB_COMPETITION_FILES = (
	dir => 'competition',
	tigrfam => 'tigrfam.HMM',
	pfam => 'pfam_clans.hmm',
	clans => 'pfam_clans.tsv',
	manifest => 'MANIFEST',
);

# GTDB-Tk's BAC120_MARKERS and AR53_MARKERS (gtdbtk/config/common.py). The names are
# the ones data/GTDBcutoffs.txt and the GTDB reference marker genes use.
my @BAC120 = (
	qw(PF00380.20 PF00410.20 PF00466.21 PF01025.20 PF02576.18 PF03726.15),
	map { "TIGR$_" } qw(
		00006 00019 00020 00029 00043 00054 00059 00061 00064 00065 00082 00083
		00084 00086 00088 00090 00092 00095 00115 00116 00138 00158 00166 00168
		00186 00194 00250 00337 00344 00362 00382 00392 00396 00398 00414 00416
		00420 00431 00435 00436 00442 00445 00456 00459 00460 00468 00472 00487
		00496 00539 00580 00593 00615 00631 00634 00635 00643 00663 00717 00755
		00810 00922 00928 00959 00963 00964 00967 01009 01011 01017 01021 01029
		01032 01039 01044 01059 01063 01066 01071 01079 01082 01087 01128 01146
		01164 01169 01171 01302 01391 01393 01394 01510 01632 01951 01953 02012
		02013 02027 02075 02191 02273 02350 02386 02397 02432 02729 03263 03594
		03625 03632 03654 03723 03725 03953)
);
my @AR53 = (
	qw(PF04919.13 PF07541.13 PF01000.27 PF00687.22 PF00466.21 PF00827.18
		PF01280.21 PF01090.20 PF01200.19 PF01015.19 PF00900.21 PF00410.20),
	map { "TIGR$_" } qw(
		00037 00064 00111 00134 00279 00291 00323 00335 00373 00405 00448 00483
		00491 00522 00967 00982 01008 01012 01018 01020 01028 01046 01052 01171
		01213 01952 02236 02338 02389 02390 03626 03627 03628 03629 03670 03671
		03672 03673 03674 03676 03680)
);

my %MARKERS;
for my $id (@BAC120) { $MARKERS{$id}{bac} = 1 }
for my $id (@AR53) { $MARKERS{$id}{ar} = 1 }
for my $id (keys %MARKERS) {
	my $m = $MARKERS{$id};
	$m->{type} = $m->{bac} && $m->{ar} ? 'BOTH' : $m->{bac} ? 'BAC' : 'AR';
	$m->{db} = $id =~ /^PF/ ? 'pfam' : 'tigrfam';
	($m->{base} = $id) =~ s/\.\d+$//;
}
my %BY_BASE = map { $MARKERS{$_}{base} => $_ } keys %MARKERS;

# marker id => {type => BAC|AR|BOTH, db => pfam|tigrfam, base => accession without version}
sub gtdb_marker_sets { return {map { $_ => {%{$MARKERS{$_}}} } keys %MARKERS} }

# The marker id for an HMM name or accession, with or without version; undef if it is
# not a GTDB marker. Another Pfam version of a marker maps to the listed name.
sub gtdb_marker_id {
	my ($name) = @_;
	return undef unless defined($name) && length($name);
	$name =~ s/\.(?:hmm|HMM)$//;
	return $name if exists $MARKERS{$name};
	(my $base = $name) =~ s/\.\d+$//;
	return $BY_BASE{$base};
}

sub _read_key_values {
	my ($path) = @_;
	my %kv;
	open my $fh, '<', $path or return {};
	while (my $line = <$fh>) {
		$line =~ s/[\r\n]+$//;
		next if $line =~ /^\s*(?:#|$)/;
		my ($k, $v) = $line =~ /^\s*([^=\t]+?)\s*[=\t]\s*(.*?)\s*$/ or next;
		$kv{$k} = $v;
	}
	close $fh;
	return \%kv;
}

# Marker HMMs in one of two layouts:
#  - GTDB-Tk reference data (GTDBtk_DB): markers/pfam/individual_hmms/*.hmm and
#    markers/tigrfam/individual_hmms/*.HMM, release in metadata/metadata.txt
#  - MATAFILER4's own folder (GTDBmarkerHMMs, written by helpers/install/gtdbMarkerHMMs.pl):
#    pfam/*.hmm and tigrfam/*.HMM, release in VERSION
sub _marker_dirs {
	my ($root) = @_;
	return () unless defined($root) && length($root) && -d $root;
	my @tk = map { File::Spec->catdir($root, 'markers', $_, 'individual_hmms') } qw(pfam tigrfam);
	if (grep { -d $_ } @tk) {
		my $meta = _read_key_values(File::Spec->catfile($root, 'metadata', 'metadata.txt'));
		my $release = $meta->{VERSION_DATA} // '';
		return ('GTDB-Tk', $release, @tk);
	}
	my @own = map { File::Spec->catdir($root, $_) } qw(pfam tigrfam);
	if (grep { -d $_ } @own) {
		my $version = _read_key_values(File::Spec->catfile($root, 'VERSION'));
		return ('MATAFILER4', $version->{release} // '', @own);
	}
	return ();
}

# The competition libraries in <dir>/competition, or undef when one of them is missing.
# Returns {dir, tigrfam, pfam, clans, manifest => paths, identity => sha256 of MANIFEST,
# info => MANIFEST key/values}.
sub _competition_libraries {
	my ($root) = @_;
	return undef unless defined($root) && length($root);
	my $dir = File::Spec->catdir($root, $GTDB_COMPETITION_FILES{dir});
	my %lib = (dir => $dir);
	for my $key (qw(tigrfam pfam clans manifest)) {
		$lib{$key} = File::Spec->catfile($dir, $GTDB_COMPETITION_FILES{$key});
		return undef unless -s $lib{$key};
	}
	open my $fh, '<', $lib{manifest} or return undef;
	my $manifest = do { local $/; <$fh> };
	close $fh;
	$lib{identity} = sha256_hex($manifest);
	$lib{info} = _read_key_values($lib{manifest});
	return \%lib;
}

# Finds the 168 GTDB marker HMMs and the competition libraries. Arguments (all optional;
# unset ones are read from the configuration): hmm_dir (an explicit folder, used alone),
# gtdbtk_db, fallback_dir. The competition libraries are taken from the marker folder's
# competition/ folder, else from the one in fallback_dir (GTDBmarkerHMMs).
# Returns {source, root, release, files => {id => path}, competition => {...}, fingerprint},
# or {error => text}.
sub resolve_gtdb_marker_hmms {
	my (%args) = @_;
	my (@roots, $own);
	if (defined($args{hmm_dir}) && length($args{hmm_dir})) {
		@roots = ($args{hmm_dir});
	} else {
		my $tk = exists($args{gtdbtk_db}) ? $args{gtdbtk_db} : getProgPaths('GTDBtk_DB', 0);
		$own = exists($args{fallback_dir}) ? $args{fallback_dir} : getProgPaths('GTDBmarkerHMMs', 0);
		@roots = grep { defined($_) && length($_) } ($tk, $own);
	}
	my @tried;
	for my $root (@roots) {
		my ($source, $release, @dirs) = _marker_dirs($root);
		unless ($source) {
			push @tried, "$root (no marker HMM folders)";
			next;
		}
		my %files;
		for my $dir (grep { -d $_ } @dirs) {
			opendir(my $dh, $dir) or next;
			for my $entry (sort readdir $dh) {
				next unless $entry =~ /\.(?:hmm|HMM)$/;
				my $id = gtdb_marker_id($entry) or next;
				my $path = File::Spec->catfile($dir, $entry);
				next unless -s $path;
				# the exactly named file wins over another version of the same family
				next if exists($files{$id}) && basename($files{$id}) =~ /^\Q$id\E\./;
				$files{$id} = $path;
			}
			closedir $dh;
		}
		my @missing = sort grep { !exists $files{$_} } keys %MARKERS;
		if (@missing) {
			push @tried, "$root (" . scalar(@missing) . " of " . scalar(keys %MARKERS)
				. " marker HMMs missing, e.g. @missing[0 .. ($#missing < 4 ? $#missing : 4)])";
			next;
		}
		my $competition = _competition_libraries($root) // _competition_libraries($own);
		unless ($competition) {
			my @where = map { File::Spec->catdir($_, $GTDB_COMPETITION_FILES{dir}) }
				grep { defined($_) && length($_) } ($root, (defined($own) && $own ne $root ? $own : ()));
			push @tried, "$root (marker HMMs complete, but no competition libraries in "
				. join(' or ', @where) . ")";
			next;
		}
		my $fp = sha256_hex(join("\n", "extractor=$GTDB_MARKER_EXTRACTOR_VERSION",
			"competition=$competition->{identity}",
			map { join("\t", $_, _hmm_identity($files{$_})) } sort keys %files));
		return {source => $source, root => $root, release => $release,
			files => \%files, competition => $competition, fingerprint => $fp};
	}
	my $error = @tried ? "no complete set of GTDB marker HMMs in: " . join('; ', @tried)
		: "neither GTDBtk_DB nor GTDBmarkerHMMs is set in the MATAFILER config";
	return {error => $error};
}

# What identifies a model, read from its HMMER3 header: name, accession, length,
# checksum and score cutoffs. The same model in a GTDB-Tk folder and in MATAFILER4's
# own folder gives the same identity, so switching folders does not re-extract tables.
sub _hmm_identity {
	my ($path) = @_;
	my $header = '';
	open my $fh, '<', $path or return 'unreadable';
	while (my $line = <$fh>) {
		last if $line =~ /^HMM\s/;
		$header .= $line;
	}
	close $fh;
	return hmm_header_identity($header, 'size:' . (-s $path));
}

# The identity of a model from the text of its header (or its whole record); $noCksum
# stands in for a missing CKSUM line.
sub hmm_header_identity {
	my ($text, $noCksum) = @_;
	my %h;
	for my $line (split /\n/, $text) {
		last if $line =~ /^HMM\s/;
		$h{$1} = $2 if $line =~ /^(NAME|ACC|LENG|CKSUM|GA|TC|NC)\s+(.*?)\s*;?\s*$/;
	}
	$h{CKSUM} //= $noCksum if defined $noCksum;
	return join("\t", map { $h{$_} // '' } qw(NAME ACC LENG CKSUM GA TC NC));
}

# competition/pfam_clans.tsv: family name, accession, clan, nested families (names,
# comma-separated). Returns {name => {acc, clan, nested => {name => 1}}}.
sub read_pfam_clans {
	my ($path) = @_;
	my %fam;
	open my $fh, '<', $path or die "Cannot read $path: $!\n";
	while (my $line = <$fh>) {
		next if $line =~ /^#/;
		$line =~ s/[\r\n]+$//;
		my ($name, $acc, $clan, $nested) = split /\t/, $line;
		next unless defined($clan) && length($clan);
		$fam{$name} = {acc => $acc, clan => $clan,
			nested => {map { $_ => 1 } grep { length } split /,/, $nested // ''}};
	}
	close $fh;
	return \%fam;
}

# How to install the marker HMMs, for error messages.
sub gtdb_marker_install_hint {
	return "Install the GTDB marker HMMs and the TIGRFAM/Pfam competition libraries with\n"
		. "  perl \$MF4DIR/helpers/install/gtdbMarkerHMMs.pl\n"
		. "(writes the folder of config key GTDBmarkerHMMs; it takes the libraries from the GTDB-Tk\n"
		. "reference data in GTDBtk_DB when installed, else downloads Pfam 33.1 and TIGRFAMs 15.0).\n";
}

# The configured marker HMMs, or die with how to install them.
sub require_gtdb_marker_hmms {
	my $res = current_gtdb_marker_hmms();
	die "GTDB marker genes (ContigStats G) need the GTDB marker HMMs: $res->{error}\n"
		. gtdb_marker_install_hint() if $res->{error};
	return $res;
}

# resolve_gtdb_marker_hmms with the configured folders, looked up once per process.
my $CURRENT;
sub current_gtdb_marker_hmms {
	$CURRENT = resolve_gtdb_marker_hmms() unless $CURRENT && !$_[0];
	return $CURRENT;
}

sub read_marker_stone {
	my ($path) = @_;
	return undef unless -e $path;
	return _read_key_values($path);
}

# Writes key\tvalue lines through a temporary file, so a stone is never partial.
sub write_marker_stone {
	my ($path, %values) = @_;
	my $tmp = "$path.tmp.$$";
	open my $fh, '>', $tmp or die "Cannot write $tmp: $!\n";
	print {$fh} "$_\t$values{$_}\n" for sort keys %values;
	close $fh or die "Cannot close $tmp: $!\n";
	rename $tmp, $path or die "Cannot rename $tmp to $path: $!\n";
	return 1;
}

# State of ContigStats/GTDBmg: ('current'|'missing'|'stale', reason). The expected HMM
# fingerprint is the configured one unless given; when no HMMs can be found, a table
# with a stone from the current extractor version still counts as current.
sub gtdb_markers_status {
	my ($dir, %args) = @_;
	my $table = File::Spec->catfile($dir, $GTDB_MARKER_TABLE);
	my $stonePath = File::Spec->catfile($dir, $GTDB_MARKER_STONE);
	my $hasTable = -e $table;
	my $stone = read_marker_stone($stonePath);
	return ('missing', 'no GTDB marker table') if !$hasTable && !$stone;
	return ('stale', 'the table was made by the former extract_gtdb_mg.py or was interrupted (no provenance stone)')
		unless $stone;
	return ('stale', 'the provenance stone has no table') unless $hasTable;
	my $version = $stone->{extractor_version} // '';
	return ('stale', "made by marker extractor version '$version', current is $GTDB_MARKER_EXTRACTOR_VERSION")
		if $version ne $GTDB_MARKER_EXTRACTOR_VERSION;
	my $expected = exists($args{expected}) ? $args{expected} : do {
		my $res = current_gtdb_marker_hmms();
		$res->{error} ? undef : $res;
	};
	if (ref($expected) eq 'HASH') {
		my $fp = $stone->{hmm_fingerprint} // '';
		if ($fp ne $expected->{fingerprint}) {
			my $from = $stone->{gtdb_release} || 'unknown release';
			my $to = $expected->{release} || 'unknown release';
			return ('stale', "the marker HMMs changed ($from -> $to, $expected->{root})");
		}
	}
	return ('current', 'GTDB markers ' . ($stone->{gtdb_release} || '') . " from $GTDB_MARKER_STONE");
}

sub gtdb_markers_complete {
	my ($status) = gtdb_markers_status(@_);
	return $status eq 'current' ? 1 : 0;
}

# fetchMG table: complete once FMG.sto exists. A non-empty FMGids.txt from before the
# stone existed is adopted (the stone is written) unless adopt => 0.
sub fmg_markers_complete {
	my ($dir, %args) = @_;
	my $table = File::Spec->catfile($dir, $FMG_TABLE);
	return 0 unless -e $table;
	return 1 if -e File::Spec->catfile($dir, $FMG_STONE);
	return 0 unless -s $table;
	my $adopt = exists($args{adopt}) ? $args{adopt} : 1;
	eval { fmg_write_stone($dir, adopted => 1) } if $adopt;
	return 1;
}

sub fmg_write_stone {
	my ($dir, %values) = @_;
	my $table = File::Spec->catfile($dir, $FMG_TABLE);
	my $rows = 0;
	if (open my $fh, '<', $table) { while (<$fh>) { $rows++ if /\S/ } close $fh }
	return write_marker_stone(File::Spec->catfile($dir, $FMG_STONE), rows => $rows, %values);
}

# Taxonomy of catalogue marker genes (secScripts/GC/MG_LCA.pl): bin/LCA's flags and its
# identity cutoffs (-id, species down to domain) per marker. The GTDB markers take their row
# of data/GTDB_LCAcutoffs.txt (config key GTDB_LCAcutoff): per-marker species, genus, family and
# order cutoffs, class 50, phylum 30. A per-marker cutoff lies 0.01 above the 95th percentile of
# the identity of a gene's best hit outside its taxon at that rank, with the taxon held out (the
# order cutoff at least 60). A marker without a row (the FMG set) takes its species cutoff and the
# default cutoffs of the higher ranks. Flags and cutoffs come from a hold-out of GTDB r226
# (doc/changelog.md, geneCat 0.75; docs/audits/2026-12-12/marker_lca_holdout.md).
our $MARKER_LCA_FLAGS = '-LCAfrac 0.9 -cover 0.8 -minAlignLen 70';
our @MARKER_LCA_RANKS = qw(species genus family order class phylum domain);
our @MARKER_LCA_HIGHER_IDS = (88, 78, 60, 50, 30, 0);   # genus .. domain

# The search before bin/LCA: vsearch global alignments of the catalogue genes against the
# marker's reference genes (one per genome). vsearch aligns the references that share the most
# k-mers with a gene until 300 reach 60% identity over at least 80% of the gene (or 300 fail)
# and keeps the 30 most identical. The cutoffs were calibrated on hits of at least 60%; with 50%,
# genes of a genus missing from GTDB got twice as many wrong phylum calls on TIGR00064 (2.4 vs
# 1.2%), at the same speed. The coverage rule is bin/LCA's -cover 0.8: without it, short
# reference fragments of high identity could take the 30 places and LCA would drop them all.
# It replaced lambda3 (--num-matches 30), whose local hits often covered too little of a gene
# and which missed the closest references of genes from a new genus or family (hold-out of
# GTDB r226, doc/changelog.md, MG_LCA 0.12). The 11 columns are those bin/LCA reads; its -cover
# needs the aligned stretch of the gene, qilo-qihi (qlo-qhi of a global alignment always span
# the whole gene, also against a fragment).
our $MARKER_LCA_SEARCH = '--id 0.6 --query_cov 0.8 --strand plus --maxaccepts 300 --maxrejects 300 --maxhits 30';
our $MARKER_LCA_FIELDS = 'query+target+id+alnlen+mism+opens+qilo+qihi+tilo+tihi+ql';

# Shell command (for a job script) that searches $query against the reference FASTA $db and
# writes the hits to $out, only when vsearch succeeded.
sub marker_lca_search_cmd {
	my ($query, $db, $out, $threads) = @_;
	my $vsearch = getProgPaths('vsearch');
	$threads = 1 unless $threads && $threads > 0;
	return "$vsearch --usearch_global $query --db $db $MARKER_LCA_SEARCH --threads $threads --no_progress "
		. "--userout $out.tmp --userfields $MARKER_LCA_FIELDS && mv $out.tmp $out";
}

# marker => [species .. domain cutoffs] from a table with a header line
# "marker species genus family order class phylum domain" (further columns are notes).
sub read_marker_lca_cutoffs {
	my ($file) = @_;
	open my $fh, '<', $file or die "Cannot read marker LCA cutoffs $file: $!\n";
	my %cut;
	my $head = <$fh> // '';
	$head =~ s/^#//;
	die "$file: header must start with marker and the ranks @MARKER_LCA_RANKS\n"
		unless index($head, join("\t", 'marker', @MARKER_LCA_RANKS)) == 0;
	while (my $l = <$fh>) {
		$l =~ s/\r?\n$//;
		next unless $l =~ /\S/;
		my ($m, @v) = split /\t/, $l;
		@v = @v[0 .. $#MARKER_LCA_RANKS];
		for my $i (0 .. $#v) {
			die "$file: $m: $MARKER_LCA_RANKS[$i] cutoff is not a number 0-100\n"
				unless defined $v[$i] && $v[$i] =~ /^\d+(\.\d+)?$/ && $v[$i] <= 100;
			die "$file: $m: $MARKER_LCA_RANKS[$i] cutoff is above the $MARKER_LCA_RANKS[$i-1] cutoff\n"
				if $i && $v[$i] > $v[$i - 1];
		}
		die "$file: $m is listed twice\n" if $cut{$m};
		$cut{$m} = \@v;
	}
	close $fh;
	return \%cut;
}

# bin/LCA's -id value for a marker: its row of the cutoff table, else its species cutoff
# followed by the default higher-rank cutoffs.
sub marker_lca_id {
	my ($marker, $species_cut, $table) = @_;
	return join(',', @{$table->{$marker}}) if $table && $table->{$marker};
	die "No species cutoff for marker $marker\n" unless defined $species_cut && length $species_cut;
	return join(',', $species_cut, @MARKER_LCA_HIGHER_IDS);
}

1;
