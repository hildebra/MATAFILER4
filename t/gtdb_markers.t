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

# The 168 marker HMMs in the GTDB-Tk layout ('tk') or in MATAFILER4's own ('own').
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

	my $own = resolve_gtdb_marker_hmms(gtdbtk_db => '', fallback_dir => $dirs{own});
	is($own->{source}, 'MATAFILER4', "MATAFILER4's own folder");
	is($own->{release}, 'Pfam33.1+TIGRFAMs15.0', 'the release is read from VERSION');
	is($own->{fingerprint}, $tk->{fingerprint},
		'the same models give the same fingerprint in both layouts');

	my $part = "$tmp/gtdbtk_partial";
	make_hmm_dir($part, 'tk', skip => 'TIGR00006');
	my $fallback = resolve_gtdb_marker_hmms(gtdbtk_db => $part, fallback_dir => $dirs{own});
	is($fallback->{source}, 'MATAFILER4', 'incomplete GTDB-Tk data falls back to the own folder');
	my $none = resolve_gtdb_marker_hmms(gtdbtk_db => $part, fallback_dir => "$tmp/absent");
	like($none->{error}, qr/1 of 168 marker HMMs missing, e\.g\. TIGR00006/, 'the error names the missing model');

	my $changed = "$tmp/gtdbtk_changed";
	make_hmm_dir($changed, 'tk', change => 'PF00380.20');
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
# Stand-in hmmsearch: the marker is the HMM file name; a protein hits the markers listed
# in its FASTA description as marker:score[:evalue]. Logs the model and its cutoff option.
make_path("$tmp/bin");
write_file("$tmp/bin/hmmsearch", <<'STANDIN');
#!/usr/bin/env perl
use strict;
use warnings;
my ($tbl, $cut, @pos);
for (my $i = 0; $i < @ARGV; $i++) {
	my $a = $ARGV[$i];
	if ($a eq '--tblout' || $a eq '-o' || $a eq '--cpu') { $tbl = $ARGV[$i + 1] if $a eq '--tblout'; $i++; next }
	if ($a =~ /^--cut_/) { $cut = $a; next }
	next if $a =~ /^--/;
	push @pos, $a;
}
my ($hmm, $faa) = @pos;
my ($id) = $hmm =~ m{([^/]+)\.(?:hmm|HMM)$};
if (defined $ENV{FAKE_HMMSEARCH_LOG}) {
	open my $log, '>>', $ENV{FAKE_HMMSEARCH_LOG} or die;
	print {$log} "$id\t$cut\n";
	close $log;
}
exit 3 if ($ENV{FAKE_HMMSEARCH_FAIL} // '') eq $id;
open my $in, '<', $faa or die "no $faa\n";
open my $out, '>', $tbl or die "no $tbl\n";
print {$out} "# target name  accession  query name  accession  E-value  score  bias\n";
while (my $line = <$in>) {
	next unless $line =~ /^>(\S+)\s*(.*)/;
	my ($gene, $desc) = ($1, $2);
	for my $hit (split /,/, $desc) {
		my ($m, $score, $evalue) = split /:/, $hit;
		next unless defined($m) && $m eq $id;
		$evalue //= '1e-20';
		print {$out} "$gene - $id - $evalue $score 0.1 $evalue $score 0.1 1.0 1 0 0 1 1 1 1 -\n";
	}
}
print {$out} "#\n# [ok]\n" unless ($ENV{FAKE_HMMSEARCH_TRUNCATE} // '') eq $id;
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
	my %calls = map { chomp; split /\t/ } grep { /\S/ } split /^/, read_file("$tmp/hmmsearch.log");
	is(scalar(keys %calls), 168, 'one hmmsearch per marker HMM');
	is($calls{'PF00380.20'}, '--cut_ga', 'Pfam models use the GA cutoff');
	is($calls{TIGR00006}, '--cut_nc', 'TIGRFAM models use the NC cutoff');
	my $stone = read_marker_stone("$out/marker_genes.sto");
	is($stone->{extractor_version}, $GTDB_MARKER_EXTRACTOR_VERSION, 'stone: extractor version');
	is($stone->{gtdb_release}, 'r226', 'stone: GTDB release of the installed GTDB-Tk data');
	is($stone->{hmm_fingerprint}, $expected->{fingerprint}, 'stone: HMM fingerprint');
	is($stone->{rows}, 4, 'stone: rows');
	is($stone->{proteins}, 4, 'stone: proteins searched');
	is((gtdb_markers_status($out, expected => $expected))[0], 'current', 'the table is current');
	is_deeply([glob("$tmp/scratch/gtdbMarkers.*")], [], 'the temporary folder is removed');

	local $ENV{FAKE_HMMSEARCH_FAIL} = 'TIGR00006';
	($rc, $log) = run_script($cfg, $extractor, -aa => $proteins, -o => $out, -threads => 2);
	isnt($rc, 0, 'a failing hmmsearch fails the extractor');
	like($log, qr/hmmsearch failed for 1 marker HMM\(s\): TIGR00006/, 'and names the model');
	ok(!-e "$out/marker_genes.sto", 'the former stone is gone, so the table is made again');
	delete $ENV{FAKE_HMMSEARCH_FAIL};

	local $ENV{FAKE_HMMSEARCH_TRUNCATE} = 'PF00380.20';
	($rc, $log) = run_script($cfg, $extractor, -aa => $proteins, -o => $out);
	isnt($rc, 0, 'a table without "# [ok]" fails the extractor');
	like($log, qr/table for PF00380\.20 is incomplete/, 'and says so');
	ok(!-e "$out/marker_genes.sto", 'no stone');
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
subtest 'gtdbMarkerHMMs.pl cuts the marker models out of Pfam and TIGRFAM libraries' => sub {
	my $installer = "$root/helpers/install/gtdbMarkerHMMs.pl";
	my @pfam = grep { $markers->{$_}{db} eq 'pfam' } sort keys %{$markers};
	my @tigr = grep { $markers->{$_}{db} eq 'tigrfam' } sort keys %{$markers};
	my $pfamLib = join('', map { hmm_text($_, $_ eq 'PF01025.20' ? (acc => 'PF01025.21') : ()) } @pfam)
		. "HMMER3/f\nNAME  Other\nACC   PF99999.1\nHMM\n//\n";
	write_file("$tmp/Pfam-A.hmm", $pfamLib);
	write_file("$tmp/tigrfam.hmm", join('', map { hmm_text($_) } @tigr));

	my $out = "$tmp/built/GTDBmarkerHMMs";
	my $cmd = "$^X $installer -o $out --pfam $tmp/Pfam-A.hmm --tigrfam $tmp/tigrfam.hmm";
	my $log = `$cmd 2>&1`;
	is($? >> 8, 0, 'installer exits 0') or diag($log);
	my $built = resolve_gtdb_marker_hmms(hmm_dir => $out);
	ok(!$built->{error}, 'the folder holds all 168 models') or diag($built->{error});
	is($built->{source}, 'MATAFILER4', 'in the MATAFILER4 layout');
	is_deeply([glob("$out/pfam/PF99999*")], [], 'families outside the marker sets are left out');
	like(read_file("$out/pfam/PF00380.20.hmm"), qr/\AHMMER3\/f.*ACC   PF00380\.20\n.*^\/\/\n\z/ms,
		'one whole model per file');
	my $version = read_file("$out/VERSION");
	like($version, qr/^source=local libraries/m, 'VERSION records the source');
	like($version, qr/PF01025\.20 from PF01025\.21/, 'and models of another version');

	$log = `$cmd 2>&1`;
	like($log, qr/complete in \Q$out\E/, 'a complete folder is left as it is');

	write_file("$tmp/tigrShort.hmm", join('', map { hmm_text($_) } grep { $_ ne 'TIGR00006' } @tigr));
	my $short = "$tmp/built/short";
	$log = `$^X $installer -o $short --pfam $tmp/Pfam-A.hmm --tigrfam $tmp/tigrShort.hmm 2>&1`;
	isnt($? >> 8, 0, 'a library without a marker fails');
	like($log, qr/TIGR00006/, 'and names it');
	ok(!-e $short, 'and leaves no folder');
	is_deeply([glob("$short.tmp.*")], [], 'nor a temporary one');

	# without -o, installed GTDB-Tk data is enough: nothing is built
	my $tkCfg = write_cfg("$tmp/cfgTK.txt", GTDBtk_DB => $dirs{tk},
		GTDBmarkerHMMs => "$tmp/built/fromConfig");
	$log = `$^X $installer -config $tkCfg 2>&1`;
	is($? >> 8, 0, 'installer exits 0 with GTDB-Tk data') or diag($log);
	like($log, qr/complete in \Q$dirs{tk}\E \(GTDB-Tk, r226\)/, 'and reports the GTDB-Tk models');
	ok(!-e "$tmp/built/fromConfig", 'without building its own copy');
};

done_testing();
