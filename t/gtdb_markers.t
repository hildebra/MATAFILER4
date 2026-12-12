#!/usr/bin/env perl
# GTDB marker genes of an assembly (ContigStats G and F): Mods::MarkerGenes, the
# extractor secScripts/assemblies/gtdbMarkers.pl (which replaced extract_gtdb_mg.py) and
# the HMM installer helpers/install/gtdbMarkerHMMs.pl, run with a stand-in hmmsearch.
use strict;
use warnings;
use FindBin qw($Bin);
use lib "$Bin/..";
use lib "$Bin/lib";
use MFTestConfig;
use File::Path qw(make_path remove_tree);
use File::Temp qw(tempdir);
use Test::More;

use Mods::MarkerGenes qw(
	gtdb_marker_sets gtdb_marker_id resolve_gtdb_marker_hmms
	read_marker_stone write_marker_stone gtdb_markers_status gtdb_markers_complete
	fmg_markers_complete fmg_write_stone $GTDB_MARKER_EXTRACTOR_VERSION
	read_marker_lca_cutoffs marker_lca_id $MARKER_LCA_FLAGS marker_lca_search_cmd
);

my $root = "$Bin/..";
my $tmp = tempdir(CLEANUP => 1);
my $markers = gtdb_marker_sets();

sub write_file {
	my ($path, $text) = @_;
	open my $fh, '>', $path or die "Cannot write $path: $!\n";
	print {$fh} $text;
	close $fh or die "Cannot close $path: $!\n";
}

sub read_file {
	my ($path) = @_;
	open my $fh, '<', $path or die "Cannot read $path: $!\n";
	local $/;
	my $text = <$fh>;
	close $fh;
	return $text;
}

# A stand-in HMMER3 model: the header fields that identify a model, no real profile.
sub hmm_text {
	my ($id, %o) = @_;
	my $m = $markers->{$id};
	my $acc = $o{acc} // $id;
	my $name = $m->{db} eq 'pfam' ? "Fam_$m->{base}" : $m->{base};
	my $cksum = 1000 + unpack('%32C*', $id) + ($o{change} ? 1 : 0);
	return "HMMER3/f [3.1b2 | February 2015]\nNAME  $name\nACC   $acc\nDESC  stand-in model\n"
		. "LENG  100\nALPH  amino\nCKSUM $cksum\nGA    25.00 25.00;\nTC    26.00 26.00;\n"
		. "NC    24.00 24.00;\nHMM          A        C\n  COMPO   2.5   2.5\n//\n";
}

# A stand-in model of a family outside the marker sets.
sub other_hmm {
	my ($name, $acc) = @_;
	return "HMMER3/f [3.1b2 | February 2015]\nNAME  $name\nACC   $acc\nDESC  stand-in model\n"
		. "LENG  100\nALPH  amino\nCKSUM 77\nGA    25.00 25.00;\nTC    26.00 26.00;\n"
		. "NC    24.00 24.00;\nHMM          A        C\n  COMPO   2.5   2.5\n//\n";
}

# The competition: every TIGRFAM marker and the rival TIGR09999; Pfam clan CL0001 with the
# marker PF00380.20, its rival PF90001.1 and PF90002.1 (nested with the marker), and clan
# CL0002 with the marker PF00466.21. The other Pfam markers have no clan.
my %CLAN_FAMILIES = (
	'PF00380.20' => ['Fam_PF00380', 'CL0001', 'Nest_B'],
	'PF90001.1' => ['Rival_A', 'CL0001', ''],
	'PF90002.1' => ['Nest_B', 'CL0001', 'Fam_PF00380'],
	'PF00466.21' => ['Fam_PF00466', 'CL0002', ''],
);
my @TIGR = grep { $markers->{$_}{db} eq 'tigrfam' } sort keys %{$markers};
my @PFAM = grep { $markers->{$_}{db} eq 'pfam' } sort keys %{$markers};
my $CLAN_TABLE = "#name\taccession\tclan\tnested\n" . join('', map { join("\t", $CLAN_FAMILIES{$_}[0], $_,
	@{$CLAN_FAMILIES{$_}}[1, 2]) . "\n" } sort { $CLAN_FAMILIES{$a}[0] cmp $CLAN_FAMILIES{$b}[0] } keys %CLAN_FAMILIES);

sub make_competition {
	my ($dir, %o) = @_;
	my $c = "$dir/competition";
	make_path($c);
	write_file("$c/tigrfam.HMM", join('', map { hmm_text($_) } @TIGR) . other_hmm('TIGR09999', 'TIGR09999'));
	write_file("$c/pfam_clans.hmm", join('', map { $markers->{$_} ? hmm_text($_) : other_hmm($CLAN_FAMILIES{$_}[0], $_) }
		sort keys %CLAN_FAMILIES));
	write_file("$c/pfam_clans.tsv", $CLAN_TABLE);
	write_file("$c/MANIFEST", "format\t1\ntigrfam_models\t" . (@TIGR + 1) . "\npfam_clans\t2\npfam_models\t4\n"
		. "pfam_identity\t" . ($o{manifest} // 'fixture') . "\n");
}

# The 168 marker HMMs in the GTDB-Tk layout ('tk') or in MATAFILER4's own ('own', with
# the competition libraries unless competition => 0).
sub make_hmm_dir {
	my ($dir, $layout, %o) = @_;
	for my $id (keys %{$markers}) {
		next if defined($o{skip}) && $o{skip} eq $id;
		my $db = $markers->{$id}{db};
		my $sub = $layout eq 'tk' ? "$dir/markers/$db/individual_hmms" : "$dir/$db";
		make_path($sub);
		write_file("$sub/$id." . ($db eq 'pfam' ? 'hmm' : 'HMM'),
			hmm_text($id, change => (defined($o{change}) && $o{change} eq $id)));
	}
	if ($layout eq 'tk') {
		make_path("$dir/metadata");
		write_file("$dir/metadata/metadata.txt", "VERSION_DATA=r226\n");
	} else {
		write_file("$dir/VERSION", "release=Pfam33.1+TIGRFAMs15.0\n");
	}
	make_competition($dir, %o) if $o{competition} // ($layout eq 'own');
}

subtest 'the marker sets are GTDB-Tk bac120 and ar53' => sub {
	open my $fh, '<', "$root/data/GTDBcutoffs.txt" or die "Cannot read GTDBcutoffs.txt: $!\n";
	my %cutoffs = map { ((split /\t/)[0] => 1) } grep { /\S/ } <$fh>;
	close $fh;
	is_deeply([sort keys %{$markers}], [sort keys %cutoffs],
		'the 168 markers are those of data/GTDBcutoffs.txt');
	my %n;
	$n{$_->{type}}++ for values %{$markers};
	is($n{BAC} + $n{BOTH}, 120, '120 bacterial markers');
	is($n{AR} + $n{BOTH}, 53, '53 archaeal markers');
	is($n{BOTH}, 5, '5 markers are in both sets');
	is(gtdb_marker_id('PF00380.20.hmm'), 'PF00380.20', 'a Pfam marker file name');
	is(gtdb_marker_id('PF00380.21'), 'PF00380.20', 'another Pfam version maps to the listed marker');
	is(gtdb_marker_id('TIGR00006.HMM'), 'TIGR00006', 'a TIGRFAM marker file name');
	is(gtdb_marker_id('PF99999.1'), undef, 'a family outside the marker sets');
};

subtest 'marker-gene LCA cutoffs (MG_LCA.pl)' => sub {
	my $table = read_marker_lca_cutoffs("$root/data/GTDB_LCAcutoffs.txt");
	is_deeply([sort keys %{$table}], [sort keys %{$markers}], 'a row for each of the 168 GTDB markers');
	my @off = grep { my $s = $table->{$_}[0]; $s < 95 || $s > 99.9 } sort keys %{$table};
	is_deeply(\@off, [], 'species cutoffs between 95 and 99.9');
	# per-marker cutoffs species to order (order at least 60), class 50, phylum 30, domain 0
	my @rowOff = grep { my ($s, $g, $f, $o, @hi) = @{$table->{$_}};
		$g < 70 || $g >= $s || $f < 60 || $o < 60 || $o > $f || "@hi" ne '50 30 0' } sort keys %{$table};
	is_deeply(\@rowOff, [], 'genus 70 or more, family and order 60 or more, class 50, phylum 30, domain 0');
	like(marker_lca_id('TIGR00006', 96, $table), qr/^[\d.]+(,[\d.]+){6}$/, 'a GTDB marker: its row, seven cutoffs');
	isnt((split /,/, marker_lca_id('TIGR00006', 1, $table))[0], 1, 'the row wins over the clustering cutoff');
	is(marker_lca_id('COG0012', 97.5, undef), '97.5,88,78,60,50,30,0', 'an FMG marker: species cutoff, default higher ranks');
	ok(!eval { marker_lca_id('COG0012', undef, undef); 1 }, 'no cutoff at all is an error');
	like($MARKER_LCA_FLAGS, qr/-LCAfrac 0\.9 -cover 0\.8 -minAlignLen 70/, 'LCA flags');

	my $head = join("\t", qw(marker species genus family order class phylum domain n)) . "\n";
	write_file("$tmp/lca_ok.tsv", $head . "M1\t97.5\t88\t78\t60\t50\t30\t0\t120\n");
	is_deeply(read_marker_lca_cutoffs("$tmp/lca_ok.tsv"), {M1 => [97.5, 88, 78, 60, 50, 30, 0]}, 'notes column ignored');
	my %bad = (
		header => "marker\tspecies\n" . "M1\t97\t88\t78\t60\t50\t30\t0\n",
		rising => $head . "M1\t87\t88\t78\t60\t50\t30\t0\n",
		short => $head . "M1\t97\t88\t78\n",
		twice => $head . "M1\t97\t88\t78\t60\t50\t30\t0\nM1\t97\t88\t78\t60\t50\t30\t0\n",
	);
	for my $k (sort keys %bad) {
		write_file("$tmp/lca_$k.tsv", $bad{$k});
		ok(!eval { read_marker_lca_cutoffs("$tmp/lca_$k.tsv"); 1 }, "refused: $k");
	}
};

# Stand-in vsearch: one hit per query to ref1; logs its arguments; FAKE_VSEARCH_FAIL makes it
# fail after writing its output.
subtest 'marker-gene LCA search: vsearch, hit table only on success (MG_LCA.pl)' => sub {
	my $bin = "$tmp/vsbin";
	make_path($bin);
	write_file("$bin/vsearch", <<'STANDIN');
#!/usr/bin/env perl
use strict;
use warnings;
my %o;
my @a = @ARGV;
while (@a) { my $k = shift @a; $k =~ s/^--//; $o{$k} = $k eq 'no_progress' ? 1 : shift @a; }
if (defined $ENV{FAKE_VSEARCH_LOG}) { open my $l, '>>', $ENV{FAKE_VSEARCH_LOG} or die; print {$l} "@ARGV\n"; close $l; }
open my $out, '>', $o{userout} or die "no userout\n";
open my $q, '<', $o{usearch_global} or die "no query\n";
while (<$q>) { print {$out} join("\t", $1, 'ref1', '99.0', 100, 1, 0, 1, 100, 1, 100, 100), "\n" if /^>(\S+)/; }
close $out;
exit(($ENV{FAKE_VSEARCH_FAIL} // 0) ? 3 : 0);
STANDIN
	chmod 0755, "$bin/vsearch";
	local $ENV{PATH} = "$bin:$ENV{PATH}";
	local $ENV{FAKE_VSEARCH_LOG} = "$tmp/vsearch.log";
	write_file("$tmp/mg.fna", ">g1\nACGT\n>g2\nACGT\n");
	my $cmd = marker_lca_search_cmd("$tmp/mg.fna", "$tmp/ref.fna", "$tmp/mg.m8", 4);
	is(system('bash', '-c', $cmd), 0, 'the search runs');
	is(scalar(grep { /\S/ } split /\n/, read_file("$tmp/mg.m8")), 2, 'one line per hit');
	ok(!-e "$tmp/mg.m8.tmp", 'no temporary file left');
	my $args = read_file("$tmp/vsearch.log");
	like($args, qr/--usearch_global \Q$tmp\E\/mg\.fna --db \Q$tmp\E\/ref\.fna /, 'global alignments against the reference FASTA');
	like($args, qr/--id 0\.6 --query_cov 0\.8 /, 'hits of 60% identity over 80% of the gene, as in the calibration');
	like($args, qr/--maxaccepts 300 --maxrejects 300 --maxhits 30 /, '300 accepted references, the 30 most identical kept');
	like($args, qr/--threads 4 /, 'threads');
	unlink "$tmp/mg.m8";
	local $ENV{FAKE_VSEARCH_FAIL} = 1;
	isnt(system('bash', '-c', $cmd), 0, 'a failing search fails the command');
	ok(!-e "$tmp/mg.m8", 'and leaves no hit table');
};

# The real vsearch and bin/LCA: catalogue genes against a small reference of four genomes.
subtest 'marker-gene LCA search: vsearch hits give bin/LCA its calls (real tools)' => sub {
	my $vs = $ENV{MF4_VSEARCH} // `command -v vsearch 2>/dev/null`;
	chomp $vs;
	plan skip_all => 'vsearch is not installed (set MF4_VSEARCH)' unless $vs && -x $vs;
	plan skip_all => 'bin/LCA runs on Linux only' unless $^O eq 'linux' && -x "$root/bin/LCA";
	local $ENV{PATH} = ($vs =~ m{^(.*)/[^/]+$} ? $1 : '.') . ":$ENV{PATH}";
	srand(7);
	my $x = join('', map { (qw(A C G T))[int rand 4] } 1 .. 600);
	# $n substitutions, evenly spaced from $off on
	my $mut = sub {
		my ($s, $n, $off) = @_;
		for my $k (0 .. $n - 1) {
			my $p = (int(($k + 0.5) * 600 / $n) + $off) % 600;
			my $b = substr($s, $p, 1);
			substr($s, $p, 1) = $b eq 'A' ? 'C' : $b eq 'C' ? 'G' : $b eq 'G' ? 'T' : 'A';
		}
		return $s;
	};
	my $f1 = 'd__Bacteria;p__P1;c__C1;o__O1;f__F1';
	my @ref = (['R1', $x, "$f1;g__G1;s__G1 alpha"], ['R2', $mut->($x, 3, 1), "$f1;g__G1;s__G1 alpha"],
		['R3', $mut->($x, 30, 2), "$f1;g__G1;s__G1 beta"],
		['R4', $mut->($x, 150, 3), 'd__Bacteria;p__P1;c__C1;o__O1;f__F2;g__G2;s__G2 gamma']);
	write_file("$tmp/lcaref.fna", join('', map { ">$_->[0]\n$_->[1]\n" } @ref));
	write_file("$tmp/lcaref.tax", join('', map { "$_->[0]\t$_->[2]\n" } @ref));
	write_file("$tmp/lcaq.fna", ">close\n" . $mut->($x, 2, 4) . "\n>genus\n" . $mut->($x, 54, 5) . "\n");
	my $cmd = '(' . marker_lca_search_cmd("$tmp/lcaq.fna", "$tmp/lcaref.fna", "$tmp/lcaq.m8", 2)
		. ") > $tmp/lcaq.log 2>&1 && $root/bin/LCA -i $tmp/lcaq.m8 -r $tmp/lcaref.tax -o $tmp/lcaq.LCA -t 1 "
		. "$MARKER_LCA_FLAGS -id " . marker_lca_id('M1', 97, undef) . " >> $tmp/lcaq.log 2>&1";
	is(system('bash', '-c', $cmd), 0, 'vsearch and LCA run') or diag(read_file("$tmp/lcaq.log"));
	my %call = map { my ($q, @r) = split /\t/; ($q => join(';', @r)) } split /\n/, read_file("$tmp/lcaq.LCA");
	is($call{close}, 'Bacteria;P1;C1;O1;F1;G1;G1 alpha', 'a gene 99.7% identical to a species: that species');
	is($call{genus}, 'Bacteria;P1;C1;O1;F1;G1;?', 'a gene 91% identical: its genus, no species');

	# reference fragments: bin/LCA's -cover reads the aligned stretch of the gene from columns 7
	# and 8; hits covering less than 80% of the gene are not kept
	write_file("$tmp/frag.fna", ">F1\n" . substr($x, 200, 100) . "\n>F2\n" . substr($x, 30, 540) . "\n");
	is(system('bash', '-c', '(' . marker_lca_search_cmd("$tmp/lcaq.fna", "$tmp/frag.fna", "$tmp/frag.m8", 1)
		. ") > $tmp/frag.log 2>&1"), 0, 'search against gene fragments');
	my @close = map { [split /\t/] } grep { /^close\t/ } split /\n/, read_file("$tmp/frag.m8");
	is_deeply([map { join(' ', @{$_}[1, 3, 6, 7, 10]) } @close], ['F2 540 31 570 600'],
		'a fragment of 90% of the gene: 540 columns, gene bases 31-570 of 600; one of 17% is not kept');
};

my %dirs = (tk => "$tmp/gtdbtk/r226", own => "$tmp/GTDBmarkerHMMs");
make_hmm_dir($dirs{tk}, 'tk');
make_hmm_dir($dirs{own}, 'own');

subtest 'marker HMMs are found in the GTDB-Tk and in the MATAFILER4 layout' => sub {
	my $tk = resolve_gtdb_marker_hmms(gtdbtk_db => $dirs{tk}, fallback_dir => $dirs{own});
	ok(!$tk->{error}, 'GTDB-Tk data resolves') or diag($tk->{error});
	is($tk->{source}, 'GTDB-Tk', 'GTDB-Tk data comes first');
	is($tk->{release}, 'r226', 'the release is read from metadata.txt');
	is(scalar(keys %{$tk->{files}}), 168, 'all 168 models');
	like($tk->{files}{'PF00380.20'}, qr{markers/pfam/individual_hmms/PF00380\.20\.hmm$}, 'Pfam model path');
	is($tk->{competition}{dir}, "$dirs{own}/competition",
		'the competition libraries come from the own folder');
	like($tk->{competition}{tigrfam}, qr{/competition/tigrfam\.HMM$}, 'the TIGRFAM library');
	is($tk->{competition}{info}{pfam_models}, 4, 'MANIFEST is read');

	my $own = resolve_gtdb_marker_hmms(gtdbtk_db => '', fallback_dir => $dirs{own});
	is($own->{source}, 'MATAFILER4', "MATAFILER4's own folder");
	is($own->{release}, 'Pfam33.1+TIGRFAMs15.0', 'the release is read from VERSION');
	is($own->{fingerprint}, $tk->{fingerprint},
		'the same models give the same fingerprint in both layouts');

	my $noComp = resolve_gtdb_marker_hmms(gtdbtk_db => $dirs{tk}, fallback_dir => "$tmp/absent");
	like($noComp->{error}, qr{marker HMMs complete, but no competition libraries in \Q$dirs{tk}\E/competition},
		'without competition libraries the markers are not enough');
	my $otherComp = "$tmp/GTDBmarkerHMMs_otherCompetition";
	make_hmm_dir($otherComp, 'own', manifest => 'other');
	isnt(resolve_gtdb_marker_hmms(gtdbtk_db => '', fallback_dir => $otherComp)->{fingerprint}, $own->{fingerprint},
		'other competition libraries change the fingerprint');
	my $tkComp = "$tmp/gtdbtk_competition";
	make_hmm_dir($tkComp, 'tk', competition => 1);
	is(resolve_gtdb_marker_hmms(gtdbtk_db => $tkComp, fallback_dir => "$tmp/absent")->{competition}{dir},
		"$tkComp/competition", 'competition libraries next to the markers come first');

	my $part = "$tmp/gtdbtk_partial";
	make_hmm_dir($part, 'tk', skip => 'TIGR00006');
	my $fallback = resolve_gtdb_marker_hmms(gtdbtk_db => $part, fallback_dir => $dirs{own});
	is($fallback->{source}, 'MATAFILER4', 'incomplete GTDB-Tk data falls back to the own folder');
	my $none = resolve_gtdb_marker_hmms(gtdbtk_db => $part, fallback_dir => "$tmp/absent");
	like($none->{error}, qr/1 of 168 marker HMMs missing, e\.g\. TIGR00006/, 'the error names the missing model');

	my $changed = "$tmp/gtdbtk_changed";
	make_hmm_dir($changed, 'tk', change => 'PF00380.20', competition => 1);
	isnt(resolve_gtdb_marker_hmms(hmm_dir => $changed)->{fingerprint}, $tk->{fingerprint},
		'a changed model changes the fingerprint');
	like(resolve_gtdb_marker_hmms(hmm_dir => "$tmp/absent")->{error}, qr/no marker HMM folders/,
		'a folder without models');
};

my $expected = resolve_gtdb_marker_hmms(gtdbtk_db => $dirs{tk}, fallback_dir => $dirs{own});

subtest 'a GTDB marker table is current only with the stone of the current extractor and HMMs' => sub {
	my $d = "$tmp/status";
	make_path($d);
	is((gtdb_markers_status($d, expected => $expected))[0], 'missing', 'no table');
	write_file("$d/marker_genes_meta.tsv", "S1__C1_L=900=_1\tPF00380.20\tBAC\t1e-20\t50\n");
	my ($state, $why) = gtdb_markers_status($d, expected => $expected);
	is($state, 'stale', 'a table without stone (extract_gtdb_mg.py) is made again');
	like($why, qr/extract_gtdb_mg/, 'and the reason says so');
	my %stone = (extractor_version => $GTDB_MARKER_EXTRACTOR_VERSION,
		hmm_fingerprint => $expected->{fingerprint}, gtdb_release => 'r226');
	write_marker_stone("$d/marker_genes.sto", %stone);
	is((gtdb_markers_status($d, expected => $expected))[0], 'current', 'table and matching stone');
	ok(gtdb_markers_complete($d, expected => $expected), 'gtdb_markers_complete agrees');
	is((gtdb_markers_status($d, expected => undef))[0], 'current',
		'without configured HMMs, the stone of the current extractor is enough');
	write_marker_stone("$d/marker_genes.sto", %stone, hmm_fingerprint => 'other');
	($state, $why) = gtdb_markers_status($d, expected => $expected);
	is($state, 'stale', 'other marker HMMs: made again');
	like($why, qr/marker HMMs changed/, 'and the reason says so');
	write_marker_stone("$d/marker_genes.sto", %stone, extractor_version => 0);
	is((gtdb_markers_status($d, expected => $expected))[0], 'stale', 'an older extractor: made again');
	write_marker_stone("$d/marker_genes.sto", %stone);
	unlink "$d/marker_genes_meta.tsv";
	is((gtdb_markers_status($d, expected => $expected))[0], 'stale', 'a stone without table');
};

subtest 'a fetchMG table is complete with its stone, also when empty' => sub {
	my $d = "$tmp/fmg";
	make_path($d);
	write_file("$d/FMGids.txt", '');
	ok(!fmg_markers_complete($d), 'an empty table without stone is not finished');
	fmg_write_stone($d);
	ok(fmg_markers_complete($d), 'an empty table with stone is a result');
	is(read_marker_stone("$d/FMG.sto")->{rows}, 0, 'the stone counts no rows');

	my $old = "$tmp/fmgOld";
	make_path($old);
	write_file("$old/FMGids.txt", "S1__C1_L=900=_1 COG0012\n");
	ok(fmg_markers_complete($old, adopt => 0), 'a non-empty table from before the stone counts');
	ok(!-e "$old/FMG.sto", 'adopt => 0 writes nothing');
	ok(fmg_markers_complete($old), 'counted again');
	is(read_marker_stone("$old/FMG.sto")->{adopted}, 1, 'and is adopted with a stone');
};

# ---------------------------------------------------------------- gtdbMarkers.pl
# Stand-in hmmsearch: the models are the ACC lines of the HMM file (one marker model or a
# competition library); a protein hits the models listed in its FASTA description as
# acc:score[:evalue[:from-to]] (an accession listed twice gives two domains). Writes
# --tblout or --domtblout and logs the file name, the cutoff option, -Z and the table kind.
make_path("$tmp/bin");
write_file("$tmp/bin/hmmsearch", <<'STANDIN');
#!/usr/bin/env perl
use strict;
use warnings;
my ($tbl, $dom, $cut, $Z, @pos);
for (my $i = 0; $i < @ARGV; $i++) {
	my $a = $ARGV[$i];
	if ($a =~ /^(?:--tblout|--domtblout|-o|--cpu|-Z|--domZ)$/) {
		my $v = $ARGV[++$i];
		$tbl = $v if $a =~ /tblout$/;
		$dom = 1 if $a eq '--domtblout';
		$Z = $v if $a eq '-Z';
		next;
	}
	if ($a =~ /^--cut_/) { $cut = $a; next }
	next if $a =~ /^--/;
	push @pos, $a;
}
my ($hmm, $faa) = @pos;
my ($file) = $hmm =~ m{([^/]+)\.(?:hmm|HMM)$};
open my $h, '<', $hmm or die "no $hmm\n";
my ($name, @models) = ('');
while (<$h>) {
	$name = $1 if /^NAME\s+(\S+)/;
	push @models, [$name, $1] if /^ACC\s+(\S+)/;
}
close $h;
if (defined $ENV{FAKE_HMMSEARCH_LOG}) {
	open my $log, '>>', $ENV{FAKE_HMMSEARCH_LOG} or die;
	print {$log} join("\t", $file, $cut, $Z // '', $dom ? 'dom' : 'seq'), "\n";
	close $log;
}
exit 3 if ($ENV{FAKE_HMMSEARCH_FAIL} // '') eq $file;
open my $in, '<', $faa or die "no $faa\n";
open my $out, '>', $tbl or die "no $tbl\n";
print {$out} "# target name  accession  query name  accession  E-value  score  bias\n";
while (my $line = <$in>) {
	next unless $line =~ /^>(\S+)\s*(.*)/;
	my ($gene, $desc, %seen) = ($1, $2);
	for my $hit (split /,/, $desc) {
		my ($acc, $score, $evalue, $range) = split /:/, $hit;
		$evalue //= '1e-20';
		my ($from, $to) = split /-/, $range // '1-100';
		for my $m (grep { $_->[1] eq $acc } @models) {
			if ($dom) {
				print {$out} "$gene - 300 $m->[0] $m->[1] 100 $evalue $score 0.1 1 1 $evalue $evalue $score 0.1"
					. " 1 100 $from $to $from $to 0.9 -\n";
			} elsif (!$seen{$acc}++) {
				print {$out} "$gene - $m->[0] $m->[1] $evalue $score 0.1 $evalue $score 0.1 1.0 1 0 0 1 1 1 1 -\n";
			}
		}
	}
}
print {$out} "#\n# [ok]\n" unless ($ENV{FAKE_HMMSEARCH_TRUNCATE} // '') eq $file;
close $out;
STANDIN
chmod 0755, "$tmp/bin/hmmsearch";

# Worker scripts read the default config: this runner selects the test config first.
write_file("$tmp/run_with_cfg.pl", <<'RUNNER');
use strict;
use warnings;
my ($lib, $cfg, $script) = splice(@ARGV, 0, 3);
unshift @INC, $lib;
require Mods::IO_Tamoc_progs;
{
	my $quiet = '';
	open my $q, '>', \$quiet or die;
	local *STDOUT = $q;
	Mods::IO_Tamoc_progs::setConfigFile($cfg);
}
$0 = $script;
my $ok = do $script;
die $@ if $@;
die "Cannot run $script: $!\n" unless defined $ok;
RUNNER

sub write_cfg {
	my ($path, %keys) = @_;
	my $base = read_file("$Bin/MATAFILERcfg.txt");
	write_file($path, join('', map { "$_\t$keys{$_}\n" } sort keys %keys) . $base);
	return $path;
}
my $cfg = write_cfg("$tmp/cfg.txt", hmmsearch => "$tmp/bin/hmmsearch",
	GTDBtk_DB => $dirs{tk}, GTDBmarkerHMMs => $dirs{own});
my $extractor = "$root/secScripts/assemblies/gtdbMarkers.pl";

sub run_script {
	my ($config, $script, @args) = @_;
	my $log = "$tmp/run.log";
	my $rc = system("$^X $tmp/run_with_cfg.pl $root $config $script @args > $log 2>&1") >> 8;
	return ($rc, read_file($log));
}

my $proteins = "$tmp/proteins.faa";
write_file($proteins, join('',
	">S1__C1_L=900=_1 PF00380.20:50,TIGR00006:80,TIGR00019:90\nMKV\n",
	">S1__C2_L=900=_1 TIGR00037:70:1e-30\nMKV\n",
	">S1__C3_L=900=_1 PF00466.21:40:1e-12,PF00410.20:40:1e-15\nMKV\n",
	">S1__C4_L=900=_1\nMKV\n",
));

subtest 'gtdbMarkers.pl searches each marker HMM with its GTDB cutoff' => sub {
	my $out = "$tmp/GTDBmg";
	local $ENV{FAKE_HMMSEARCH_LOG} = "$tmp/hmmsearch.log";
	my ($rc, $log) = run_script($cfg, $extractor, -aa => $proteins, -o => $out, -threads => 4, -tmp => "$tmp/scratch");
	is($rc, 0, 'extractor exits 0') or diag($log);
	is(read_file("$out/marker_genes_meta.tsv"), join('',
		"S1__C1_L=900=_1\tPF00380.20\tBAC\t1e-20\t50\n",
		"S1__C3_L=900=_1\tPF00410.20\tBOTH\t1e-15\t40\n",
		"S1__C1_L=900=_1\tTIGR00019\tBAC\t1e-20\t90\n",
		"S1__C2_L=900=_1\tTIGR00037\tAR\t1e-30\t70\n",
	), 'best Pfam and best TIGRFAM hit per protein, ties broken by e-value');
	my %calls;
	for my $line (grep { /\S/ } split /\n/, read_file("$tmp/hmmsearch.log")) {
		my @f = split /\t/, $line, -1;
		push @{$calls{$f[0]}}, [@f[1 .. 3]];
	}
	is(scalar(grep { /^(?:PF|TIGR)\d/ && @{$calls{$_}} == 1 } keys %calls), 168, 'one hmmsearch per marker HMM');
	is_deeply($calls{'PF00380.20'}, [['--cut_ga', '', 'dom']], 'Pfam models use the GA cutoff, by domain');
	is_deeply($calls{TIGR00006}, [['--cut_nc', '', 'seq']], 'TIGRFAM models use the NC cutoff');
	is_deeply($calls{tigrfam}, [['--cut_nc', '', 'seq']], 'one search against all TIGRFAMs');
	is_deeply($calls{pfam_clans}, [['--cut_ga', 1, 'dom']], 'one against the Pfam clans, with -Z 1');
	my $stone = read_marker_stone("$out/marker_genes.sto");
	is($stone->{extractor_version}, $GTDB_MARKER_EXTRACTOR_VERSION, 'stone: extractor version');
	is($stone->{gtdb_release}, 'r226', 'stone: GTDB release of the installed GTDB-Tk data');
	is($stone->{hmm_fingerprint}, $expected->{fingerprint}, 'stone: HMM fingerprint');
	is($stone->{rows}, 4, 'stone: rows');
	is($stone->{proteins}, 4, 'stone: proteins searched');
	is($stone->{competition_proteins}, 4, 'stone: 2 proteins with TIGRFAM and 2 with clan Pfam markers compete');
	is($stone->{competition_removed}, 0, 'stone: nothing removed');
	like($stone->{competition}, qr{\Q$dirs{own}\E/competition \(153 TIGRFAMs, 4 Pfam families of 2 clans\)},
		'stone: the competition libraries');
	is((gtdb_markers_status($out, expected => $expected))[0], 'current', 'the table is current');
	is_deeply([glob("$tmp/scratch/gtdbMarkers.*")], [], 'the temporary folder is removed');

	local $ENV{FAKE_HMMSEARCH_FAIL} = 'TIGR00006';
	($rc, $log) = run_script($cfg, $extractor, -aa => $proteins, -o => $out, -threads => 2);
	isnt($rc, 0, 'a failing hmmsearch fails the extractor');
	like($log, qr/hmmsearch failed for 1 search\(es\): TIGR00006/, 'and names the model');
	ok(!-e "$out/marker_genes.sto", 'the former stone is gone, so the table is made again');
	local $ENV{FAKE_HMMSEARCH_FAIL} = 'tigrfam';
	($rc, $log) = run_script($cfg, $extractor, -aa => $proteins, -o => $out, -threads => 2);
	isnt($rc, 0, 'a failing competition search fails the extractor');
	like($log, qr/hmmsearch failed for 1 search\(es\): TIGRFAM competition 0/, 'and says which');
	ok(!-e "$out/marker_genes.sto", 'no stone');
	delete $ENV{FAKE_HMMSEARCH_FAIL};

	local $ENV{FAKE_HMMSEARCH_TRUNCATE} = 'PF00380.20';
	($rc, $log) = run_script($cfg, $extractor, -aa => $proteins, -o => $out);
	isnt($rc, 0, 'a table without "# [ok]" fails the extractor');
	like($log, qr/table for PF00380\.20 is incomplete/, 'and says so');
	ok(!-e "$out/marker_genes.sto", 'no stone');
};

# Proteins for GTDB-Tk's competition (see make_competition for the families)
my $competing = "$tmp/competing.faa";
write_file($competing, join('',
	">G1 TIGR00006:80,TIGR09999:85\nMKV\n",                          # a TIGRFAM outscores the marker
	">G2 TIGR00006:80,TIGR09999:80\nMKV\n",                          # a tie: the smaller accession wins
	">G3 PF00380.20:50:1e-10:1-100,PF90001.1:60:1e-12:50-150\nMKV\n", # clan rival overlaps, lower e-value
	">G4 PF00380.20:50:1e-10:1-100,PF90001.1:60:1e-12:101-200\nMKV\n",# clan rival next to the marker
	">G5 PF00380.20:50:1e-10:1-100,PF90001.1:60:1e-12:100-200\nMKV\n",# one residue overlaps
	">G6 PF00380.20:50:1e-10:1-100,PF90002.1:60:1e-12:1-100\nMKV\n",  # a nested family does not compete
	">G7 PF00380.20:50:1e-12:1-100,PF90001.1:60:1e-10:1-100\nMKV\n",  # the marker has the lower e-value
	">G8 PF00410.20:40:1e-10,TIGR00006:80,PF90001.1:60:1e-30\nMKV\n", # a marker without clan
	">G9 PF00380.20:50:1e-10:1-100,PF90001.1:60:1e-12:1-100,PF00380.20:45:1e-9:200-280,TIGR00006:80\nMKV\n",
));

subtest "gtdbMarkers.pl removes marker hits that lose GTDB-Tk's competition" => sub {
	my $out = "$tmp/GTDBmgCompete";
	my ($rc, $log) = run_script($cfg, $extractor, -aa => $competing, -o => $out, -threads => 3);
	is($rc, 0, 'extractor exits 0') or diag($log);
	is(read_file("$out/marker_genes_meta.tsv"), join('',
		"G4\tPF00380.20\tBAC\t1e-10\t50\n",
		"G6\tPF00380.20\tBAC\t1e-10\t50\n",
		"G7\tPF00380.20\tBAC\t1e-12\t50\n",
		"G9\tPF00380.20\tBAC\t1e-10\t50\n",
		"G8\tPF00410.20\tBOTH\t1e-10\t40\n",
		"G2\tTIGR00006\tBAC\t1e-20\t80\n",
		"G8\tTIGR00006\tBAC\t1e-20\t80\n",
		"G9\tTIGR00006\tBAC\t1e-20\t80\n",
	), 'top TIGRFAM hit and Pfam clan overlaps decide (G1, G3, G5 lose; G9 keeps its second domain)');
	like($log, qr/the competition removed 3 of 11/, 'the log counts the removed hits');
	my $stone = read_marker_stone("$out/marker_genes.sto");
	is($stone->{competition_removed}, 3, 'stone: removed');
	is($stone->{competition_proteins}, 4 + 6, 'stone: 4 proteins with TIGRFAM and 6 with clan Pfam markers');
};

subtest 'no proteins: an empty table is the result' => sub {
	my $out = "$tmp/GTDBmgEmpty";
	write_file("$tmp/empty.faa", '');
	my ($rc, $log) = run_script($cfg, $extractor, -aa => "$tmp/empty.faa", -o => $out);
	is($rc, 0, 'extractor exits 0') or diag($log);
	ok(-e "$out/marker_genes_meta.tsv" && !-s _, 'empty table');
	is(read_marker_stone("$out/marker_genes.sto")->{rows}, 0, 'stone with zero rows');
	is((gtdb_markers_status($out, expected => $expected))[0], 'current', 'and it is complete');
};

subtest 'without marker HMMs the extractor says how to install them' => sub {
	my $noHMMs = write_cfg("$tmp/cfgNone.txt", hmmsearch => "$tmp/bin/hmmsearch",
		GTDBtk_DB => "$tmp/absentTK", GTDBmarkerHMMs => "$tmp/absentOwn");
	my ($rc, $log) = run_script($noHMMs, $extractor, -aa => $proteins, -o => "$tmp/GTDBmgNone");
	isnt($rc, 0, 'extractor fails');
	like($log, qr/gtdbMarkerHMMs\.pl/, 'and names the installer');
};

# ---------------------------------------------------------------- gtdbMarkerHMMs.pl
subtest 'gtdbMarkerHMMs.pl cuts the marker models and the competition out of Pfam and TIGRFAM libraries' => sub {
	my $installer = "$root/helpers/install/gtdbMarkerHMMs.pl";
	my $pfamLib = join('', map { hmm_text($_, $_ eq 'PF01025.20' ? (acc => 'PF01025.21') : ()) } @PFAM)
		. other_hmm('Rival_A', 'PF90001.1') . other_hmm('Nest_B', 'PF90002.1')
		. "HMMER3/f\nNAME  Other\nACC   PF99999.1\nHMM\n//\n";
	# Pfam-A.hmm.dat: clans and nesting (Nest_B nests in Fam_PF00380), next to Pfam-A.hmm
	my %dat = (Fam_PF00380 => ['PF00380.20', 'CL0001', 'Nest_B'], Rival_A => ['PF90001.1', 'CL0001'],
		Nest_B => ['PF90002.1', 'CL0001'], Fam_PF00466 => ['PF00466.21', 'CL0002'],
		Other => ['PF99999.1', 'CL0999'], Fam_PF00410 => ['PF00410.20']);
	my $datText = join('', map { my ($acc, $clan, $ne) = @{$dat{$_}};
		"# STOCKHOLM 1.0\n#=GF ID   $_\n#=GF AC   $acc\n#=GF DE   family\n#=GF GA   25.00; 25.00;\n"
		. (defined $ne ? "#=GF NE   $ne\n" : '') . (defined $clan ? "#=GF CL   $clan\n" : '') . "//\n" } sort keys %dat);
	write_file("$tmp/Pfam-A.hmm", $pfamLib);
	write_file("$tmp/Pfam-A.hmm.dat", $datText);
	write_file("$tmp/tigrfam.hmm", join('', map { hmm_text($_) } @TIGR) . other_hmm('TIGR09999', 'TIGR09999'));

	my $out = "$tmp/built/GTDBmarkerHMMs";
	my $cmd = "$^X $installer -o $out --pfam $tmp/Pfam-A.hmm --tigrfam $tmp/tigrfam.hmm";
	my $log = `$cmd 2>&1`;
	is($? >> 8, 0, 'installer exits 0') or diag($log);
	my $built = resolve_gtdb_marker_hmms(hmm_dir => $out);
	ok(!$built->{error}, 'the folder holds all 168 models and the competition') or diag($built->{error});
	is($built->{source}, 'MATAFILER4', 'in the MATAFILER4 layout');
	is_deeply([glob("$out/pfam/PF99999*")], [], 'families outside the marker sets are left out');
	like(read_file("$out/pfam/PF00380.20.hmm"), qr/\AHMMER3\/f.*ACC   PF00380\.20\n.*^\/\/\n\z/ms,
		'one whole model per file');
	my $version = read_file("$out/VERSION");
	like($version, qr/^source=local libraries/m, 'VERSION records the source');
	like($version, qr/^clans=\Q$tmp\E\/Pfam-A\.hmm\.dat$/m, 'and the Pfam-A.hmm.dat found next to the library');
	like($version, qr/PF01025\.20 from PF01025\.21/, 'and models of another version');

	my $comp = "$out/competition";
	my @tigrNames = read_file("$comp/tigrfam.HMM") =~ /^NAME\s+(\S+)/mg;
	is(scalar(@tigrNames), @TIGR + 1, 'competition: all TIGRFAMs, markers and others');
	my @pfamNames = sort(read_file("$comp/pfam_clans.hmm") =~ /^NAME\s+(\S+)/mg);
	is_deeply(\@pfamNames, [qw(Fam_PF00380 Fam_PF00466 Nest_B Rival_A)],
		'competition: the Pfam families of the marker clans, not the clan CL0999 nor markers without clan');
	is(read_file("$comp/pfam_clans.tsv"), $CLAN_TABLE, 'the clan table, with nesting both ways');
	my $manifest = read_file("$comp/MANIFEST");
	like($manifest, qr/^tigrfam_models\t153$/m, 'MANIFEST: TIGRFAM models');
	like($manifest, qr/^pfam_clans\t2\npfam_models\t4$/m, 'MANIFEST: Pfam clans and models');

	# the built folder gives the extractor the same result as the test fixture
	my ($rc, $xlog) = run_script($cfg, $extractor, -aa => $competing, -o => "$tmp/GTDBmgBuilt", -hmmDir => $out);
	is($rc, 0, 'the extractor runs with the built folder') or diag($xlog);
	is(read_file("$tmp/GTDBmgBuilt/marker_genes_meta.tsv"), read_file("$tmp/GTDBmgCompete/marker_genes_meta.tsv"),
		'and finds the same marker genes');

	$log = `$cmd 2>&1`;
	like($log, qr/complete in \Q$out\E/, 'a complete folder is left as it is');
	$log = `$cmd --force 2>&1`;
	is($? >> 8, 0, '--force rebuilds') or diag($log);
	is(resolve_gtdb_marker_hmms(hmm_dir => $out)->{fingerprint}, $built->{fingerprint},
		'a rebuild of the same libraries keeps the fingerprint');

	write_file("$tmp/tigrShort.hmm", join('', map { hmm_text($_) } grep { $_ ne 'TIGR00006' } @TIGR));
	my $short = "$tmp/built/short";
	$log = `$^X $installer -o $short --pfam $tmp/Pfam-A.hmm --tigrfam $tmp/tigrShort.hmm 2>&1`;
	isnt($? >> 8, 0, 'a library without a marker fails');
	like($log, qr/TIGR00006/, 'and names it');
	ok(!-e $short, 'and leaves no folder');
	is_deeply([glob("$short.tmp.*")], [], 'nor a temporary one');

	# without -o: GTDB-Tk data with markers but no competition; its libraries are used
	my $tkLibs = "$tmp/gtdbtkLibs/r226";
	make_hmm_dir($tkLibs, 'tk');
	make_path("$tkLibs/markers/pfam", "$tkLibs/markers/tigrfam");
	write_file("$tkLibs/markers/pfam/Pfam-A.hmm", $pfamLib);
	write_file("$tkLibs/markers/pfam/Pfam-A.hmm.dat", $datText);
	write_file("$tkLibs/markers/tigrfam/tigrfam.hmm", read_file("$tmp/tigrfam.hmm"));
	my $fromCfg = "$tmp/built/fromConfig";
	my $tkCfg = write_cfg("$tmp/cfgTK.txt", GTDBtk_DB => $tkLibs, GTDBmarkerHMMs => $fromCfg);
	$log = `$^X $installer -config $tkCfg 2>&1`;
	is($? >> 8, 0, 'installer exits 0 with GTDB-Tk data') or diag($log);
	like($log, qr/libraries of the GTDB-Tk reference data/, 'and takes the libraries from it');
	my $res = resolve_gtdb_marker_hmms(gtdbtk_db => $tkLibs, fallback_dir => $fromCfg);
	is($res->{source}, 'GTDB-Tk', 'the marker models still come from GTDB-Tk');
	is($res->{competition}{dir}, "$fromCfg/competition", 'the competition from the built folder');
	$log = `$^X $installer -config $tkCfg 2>&1`;
	like($log, qr/complete in \Q$tkLibs\E \(GTDB-Tk, r226\), competition libraries in \Q$fromCfg\E\/competition/,
		'a second run has nothing to do');
};

done_testing();
