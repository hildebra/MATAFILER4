use strict;
use warnings;

# helpers/install/installer.sh downloads the Hostile, CheckM2, MetaPhlAn and mOTUs databases to the
# locations of the MATAFILER config (hostileDB, checkm2DB, metPhl2_db, motus2_DB), read through
# helpers/install/configPath.pl, and never into an environment's default location.

use Cwd qw(abs_path);
use File::Temp qw(tempdir);
use FindBin qw($Bin);
use Test::More;

plan skip_all => 'bash is not available' if system('bash', '-c', 'true') != 0;

my $repo = abs_path("$Bin/..");
$repo =~ s{\\}{/}g;
my $helper = "$repo/helpers/install/configPath.pl";
my $installer = "$repo/helpers/install/installer.sh";
my $root = tempdir(CLEANUP => 1);
$root =~ s{\\}{/}g;

sub write_file { my ($path, $text) = @_; open my $w, '>', $path or die "$path: $!\n"; print {$w} $text; close $w; }

# a site config as installer.sh creates it from Mods/config.old: DBDir under $MF4DIR, here moved elsewhere
sub site_config {
	my ($name, $dbDir, @extra) = @_;
	my $path = "$root/$name";
	write_file($path, join '', map { "$_\n" } "MFLRDir\t\$MF4DIR", "DBDir\t$dbDir", "CONDcmd\tmicromamba",
		"CONDA\teval \"\$([CONDcmd] shell hook -s bash)\"", "CONDAbaseEnv\tMF4", "Rscript\tRscript", @extra);
	return $path;
}

sub config_values {
	my ($config, @keys) = @_;
	my @out = `perl "$helper" "$config" @keys`;
	chomp @out;
	return ($? >> 8, @out);
}

my $shared = "$root/shared/DBs";
my $config = site_config('moved.cfg', $shared);
my ($status, @values) = config_values($config, qw(hostileDB checkm2DB metPhl2_db motus2_DB));
is($status, 0, 'configPath.pl reads a site config') or diag("@values");
is_deeply(\@values, ["$shared/hostile/", "$shared/CM2/db_v3/CheckM2_database/uniref100.KO.1.dmnd",
	"$shared/MP4/mpa_vJan26_CHOCOPhlAnSGB_202611", "$shared/mOTUs/db_v4.1"],
	'the database keys follow the DBDir of the site config, one line per key, without progress output');

{
	local $ENV{MF4DIR};
	delete $ENV{MF4DIR};
	my $default = site_config('default.cfg', '$MF4DIR/data/DBs/');
	($status, @values) = config_values($default, 'motus2_DB');
	is($status, 0, 'a config using $MF4DIR is read before ~/.bashrc exports it') or diag("@values");
	like($values[0], qr{^\Q$repo\E/+data/DBs/+mOTUs/db_v4.1$}, '$MF4DIR defaults to the MATAFILER4 directory');
}

my $custom = site_config('custom.cfg', $shared, "metPhl2_db\t/big/MetaPhlAn/mpa_vJun23_CHOCOPhlAnSGB_202307",
	"checkm2DB\t/big/cm2/CheckM2_database/uniref100.KO.2.dmnd\t#comment", 'motus2_DB', "hostileDB\t/big/hostile/ ");
($status, @values) = config_values($custom, qw(hostileDB checkm2DB metPhl2_db motus2_DB));
is_deeply(\@values, ['/big/hostile/', '/big/cm2/CheckM2_database/uniref100.KO.2.dmnd',
	'/big/MetaPhlAn/mpa_vJun23_CHOCOPhlAnSGB_202307', ''],
	'site config entries override the bundled database paths; an empty entry stays empty; trailing blanks are dropped');

# installer.sh's own function, run with bash
open my $fh, '<', $installer or die "Cannot read $installer: $!\n";
my $source = do { local $/; <$fh> };
close $fh;
my $functions = '';
for my $name (qw(die read_database_locations)) {
	$source =~ /^(\Q$name\E\(\) \{\n.*?^\}\n)/ms or BAIL_OUT("installer.sh has no function $name");
	$functions .= $1;
}
my $script = "$root/locations.sh";
write_file($script, join "\n", 'set -Eeuo pipefail', "INSTdir='$repo/helpers/install'", $functions,
	'read_database_locations "$1"',
	'for v in HOSTILE_DB CM2_DIAMOND_DB CM2DB METAPHLAN_DB MP4DB METAPHLAN_DB_INDEX MOTUSDB GTDBTK_DB SYLPH_DB SYLPH_TAXDB; do printf "%s=%s\n" "$v" "${!v}"; done', '');

sub locations {
	my ($cfg) = @_;
	my $out = `bash "$script" "$cfg" 2>&1`;
	my %loc = map { /^(\w+)=(.*)$/ ? ($1 => $2) : () } split /\n/, $out;
	return ($? >> 8, $out, %loc);
}

my ($rc, $out, %loc) = locations($config);
is($rc, 0, 'read_database_locations reads config.txt') or diag($out);
is_deeply(\%loc, {
	HOSTILE_DB => "$shared/hostile",
	CM2_DIAMOND_DB => "$shared/CM2/db_v3/CheckM2_database/uniref100.KO.1.dmnd",
	CM2DB => "$shared/CM2/db_v3",
	METAPHLAN_DB => "$shared/MP4/mpa_vJan26_CHOCOPhlAnSGB_202611",
	MP4DB => "$shared/MP4",
	METAPHLAN_DB_INDEX => 'mpa_vJan26_CHOCOPhlAnSGB_202611',
	MOTUSDB => "$shared/mOTUs/db_v4.1",
	GTDBTK_DB => "$shared/MarkerG/GTDB_r226_MGTK/gtdb/r226",
	SYLPH_DB => "$shared/sylph/gtdb-r232/gtdb-r232-c200-dbv2.syl2db",
	SYLPH_TAXDB => "$shared/sylph/gtdb-r232/gtdb_r232_metadata.tsv.gz",
}, 'download directories, MetaPhlAn --db_dir/--index, the CheckM2 --download path and the sylph files come from the config');

($rc, $out, %loc) = locations($custom);
is($loc{MP4DB}, '/big/MetaPhlAn', 'a configured MetaPhlAn database gives its --db_dir');
is($loc{METAPHLAN_DB_INDEX}, 'mpa_vJun23_CHOCOPhlAnSGB_202307', 'and its --index');
is($loc{CM2DB}, '/big/cm2', 'CheckM2 is downloaded to the directory that holds CheckM2_database/');
is($loc{MOTUSDB}, '', 'an unset mOTUs location stays empty, so nothing is downloaded');

my $odd = site_config('odd.cfg', $shared, "checkm2DB\t/big/uniref100.KO.1.dmnd", "metPhl2_db\tmpa_only");
($rc, $out, %loc) = locations($odd);
is($loc{CM2DB}, '', 'a CheckM2 file outside a CheckM2_database directory gives no download directory');
is($loc{MP4DB}, '', 'a MetaPhlAn entry without a directory gives no --db_dir');

($rc, $out) = locations("$root/missing.cfg");
isnt($rc, 0, 'an unreadable config stops the installer');
like($out, qr/Cannot read the database locations from \Q$root\E\/missing\.cfg/, 'and says which config');

# The installer does not run without DBDir: set, absolute, an existing directory
my $dirFns = '';
for my $name (qw(die directory_writable check_database_dir)) {
	$source =~ /^(\Q$name\E\(\) \{\n.*?^\}\n)/ms or BAIL_OUT("installer.sh has no function $name");
	$dirFns .= $1;
}
my $dirScript = "$root/dbdir.sh";
write_file($dirScript, join "\n", 'set -Eeuo pipefail', "INSTdir='$repo/helpers/install'", "MFdir='$root/MF4'",
	$dirFns, 'check_database_dir "$1"', 'echo "DB_DIR=$DB_DIR"', '');
sub dbdir_run {
	my ($cfg, %env) = @_;
	local @ENV{keys %env} = values %env;
	my $o = `bash "$dirScript" "$cfg" 2>&1`;
	return ($? >> 8, $o);
}
my $home = "$root/home";
system('mkdir', '-p', "$shared", "$root/MF4/data/DBs", $home) == 0 or die;

my $noDB = "$root/nodbdir.cfg";
write_file($noDB, join '', map { "$_\n" } "MFLRDir\t\$MF4DIR", "CONDcmd\tmicromamba",
	"CONDA\teval \"\$([CONDcmd] shell hook -s bash)\"", "Rscript\tRscript");
($rc, $out) = dbdir_run($noDB, HOME => $home);
isnt($rc, 0, 'the installer stops when DBDir is not set');
like($out, qr/DBDir is not set correctly in .*nodbdir\.cfg/, 'and says so');
unlike($out, qr/DB_DIR=/, 'before anything else runs');

($rc, $out) = dbdir_run(site_config('relative.cfg', 'DBs/here'), HOME => $home);
isnt($rc, 0, 'the installer stops on a relative DBDir');
like($out, qr/not an absolute path/, 'and says so');

($rc, $out) = dbdir_run(site_config('missing.cfg', "$root/no/such/dir"), HOME => $home);
isnt($rc, 0, 'the installer stops when DBDir does not exist');
like($out, qr/which does not exist.*mkdir -p \Q$root\E\/no\/such\/dir/s, 'and says how to create it');

($rc, $out) = dbdir_run(site_config('unsetvar.cfg', '$MF4_NO_SUCH_VARIABLE/DBs'), HOME => $home);
isnt($rc, 0, 'the installer stops when DBDir uses an unset variable');
like($out, qr/MF4_NO_SUCH_VARIABLE/, 'and names it');

($rc, $out) = dbdir_run($config, HOME => $home);
is($rc, 0, 'an existing absolute DBDir is accepted') or diag($out);
like($out, qr/^DB_DIR=\Q$shared\E$/m, 'and is set');
unlike($out, qr/WARNING/, 'without warnings outside the home and MATAFILER4 directories');

($rc, $out) = dbdir_run(site_config('inhome.cfg', "$root/MF4/data/DBs/"), HOME => $home);
is($rc, 0, 'a DBDir in the MATAFILER4 directory is accepted');
like($out, qr/WARNING: DBDir .* is in your home or MATAFILER4 directory/, 'with a warning about its size');

# DBDir as a symlink (e.g. from the home directory to project storage): judged by its target
symlink $shared, "$home/DBlink" or die "symlink: $!";
($rc, $out) = dbdir_run(site_config('link.cfg', "$home/DBlink/"), HOME => $home);
is($rc, 0, 'a symlinked DBDir is accepted') or diag($out);
like($out, qr/kept in DBDir \Q$home\E\/DBlink \(-> \Q$shared\E\)/, 'and its target is shown');
unlike($out, qr/WARNING/, 'a link in the home directory to storage elsewhere gives no warning');
symlink "$root/MF4/data/DBs", "$root/DBelsewhere" or die "symlink: $!";
($rc, $out) = dbdir_run(site_config('link2.cfg', "$root/DBelsewhere"), HOME => $home);
like($out, qr/is in your home or MATAFILER4 directory/, 'a link to the MATAFILER4 directory gives the warning');

# writability is tried with a probe file, not judged from mode bits (which ignore ACLs)
$source =~ /^(directory_writable\(\) \{\n.*?^\}\n)/ms or BAIL_OUT('installer.sh has no function directory_writable');
my $probeScript = "$root/probe.sh";
write_file($probeScript, join "\n", 'set -Eeuo pipefail', $1, 'directory_writable "$1"', '');
system('bash', $probeScript, $shared);
is($? >> 8, 0, 'a writable directory is found writable');
SKIP: {
	skip 'running as root: every directory is writable', 2 if $> == 0;
	my $ro = "$root/readonly";
	system('mkdir', '-p', $ro) == 0 or die;
	chmod 0555, $ro;
	system('bash', $probeScript, $ro);
	isnt($? >> 8, 0, 'a read-only directory is not');
	opendir my $dh, $ro or die; my @left = grep { !/^\.\.?$/ } readdir $dh; closedir $dh;
	is(scalar @left, 0, 'and the probe leaves no file behind');
	chmod 0755, $ro;
}

# paths through a DBDir ending in "/" are shown without "//"
($status, @values) = config_values(site_config('slash.cfg', "$shared/"), 'hostileDB');
is($values[0], "$shared/hostile/", 'no double slash after a DBDir ending in "/"');

# A DBDir shared by several installations: version checks, links instead of moves, markers of other users
my $shareFns = '';
for my $name (qw(write_marker database_fits adopt_database database_folder)) {
	$source =~ /^(\Q$name\E\(\) \{\n.*?^\}\n)/ms or BAIL_OUT("installer.sh has no function $name");
	$shareFns .= $1;
}
my $shareScript = "$root/share.sh";
write_file($shareScript, join "\n", 'set -Eeuo pipefail', "INSTdir='$repo/helpers/install'", $shareFns,
	'"$@"', 'echo "status=$?"', '');
sub share_run { my $o = `bash "$shareScript" @_ 2>&1`; return ($? >> 8, $o); }

my $db = "$root/sharedDB";
system('mkdir', '-p', "$db/CM2/db_v3/CheckM2_database", "$db/gtdb/r226/metadata") == 0 or die;
write_file("$db/gtdb/r226/metadata/metadata.txt", "VERSION_DATA=r226\n");
($rc, $out) = share_run('database_fits', 'gtdbtk', '2.6.1', "$db/gtdb/r226");
like($out, qr/GTDB-Tk 2\.6\.1 can use the r226 database.*status=0/s, 'a fitting GTDB-Tk database is accepted');
($rc, $out) = share_run('database_fits', 'gtdbtk', '2.7.0', "$db/gtdb/r226");
like($out, qr/WARNING: .*needs r232$/m, 'GTDB-Tk 2.7 is told it needs the R232 data folder');
isnt($rc, 0, 'and the database does not fit');
($rc, $out) = share_run('database_fits', 'checkm2', '1.1.0', "$db/custom/uniref100.KO.1.dmnd");
is($rc, 0, 'a database of undetermined version is not rejected');
($rc, $out) = share_run('database_folder', 'checkm2', '1.1.0');
like($out, qr/^db_v3$/m, 'the folder name of the database a version needs');

chmod 0555, "$db/CM2/db_v3/CheckM2_database";
($rc, $out) = share_run('write_marker', "$db/CM2/db_v3/CheckM2_database/.mf4-checkm2-version", '1.1.0');
SKIP: {
	skip 'running as root: the folder stays writable', 2 if $> == 0;
	like($out, qr/NOTE: could not write .*status=0/s, 'a marker in a folder of another user does not stop the installer');
	ok(!-e "$db/CM2/db_v3/CheckM2_database/.mf4-checkm2-version", 'and is not written');
}
chmod 0755, "$db/CM2/db_v3/CheckM2_database";

# an earlier, unversioned CheckM2 install is linked, not moved
system('mkdir', '-p', "$db/old/CM2/CheckM2_database") == 0 or die;
write_file("$db/old/CM2/CheckM2_database/uniref100.KO.1.dmnd", "dmnd\n");
write_file("$db/old/CM2/.mf4-checkm2-version", "1.1.0\n");
($rc, $out) = share_run('adopt_database', 'checkm2', "$db/old/CM2/db_v3/CheckM2_database/uniref100.KO.1.dmnd");
like($out, qr/linked .*existing db_v3 database/, 'an earlier CheckM2 database of the same version is adopted');
ok(-l "$db/old/CM2/db_v3/CheckM2_database", 'through a link under the versioned folder');
ok(-f "$db/old/CM2/db_v3/CheckM2_database/uniref100.KO.1.dmnd", 'which reaches the database');
ok(-f "$db/old/CM2/CheckM2_database/uniref100.KO.1.dmnd", 'while the original stays for other installations');

# sylph: the database and the taxonomy of its genomes are two downloaded files (wget in MF4, here a stand-in)
my $sylphFns = join "\n", $source =~ /^(SYLPH_(?:DB|TAX)_SOURCE=.*)$/mg;
for my $name (qw(die retry_command directory_writable ensure_writable_directory skip_database share_database write_marker
		database_current sylph_source_url download_database_file install_sylph_database)) {
	$source =~ /^(\Q$name\E\(\) \{\n.*?^\}\n)/ms or BAIL_OUT("installer.sh has no function $name");
	$sylphFns .= "\n$1";
}
my $wgetLog = "$root/wget.log";
write_file("$root/micromamba_wget", <<'FAKE');
#!/bin/bash
# stand-in for "micromamba run -n MF4 wget -c -nv -O FILE URL": writes FILE, or fails with a partial file
[ "$1 $2 $3 $4" = "run -n MF4 wget" ] || { echo "unexpected call: $*" >&2; exit 2; }
shift 4
while [ $# -gt 0 ]; do
	case "$1" in -O) out=$2; shift 2 ;; -c|-nv) shift ;; *) url=$1; shift ;; esac
done
echo "$url" >> "$FAKE_WGET_LOG"
if [ -n "${FAKE_WGET_FAIL:-}" ]; then printf 'partial' >> "$out"; exit 4; fi
printf 'data of %s\n' "$url" > "$out"
FAKE
chmod 0755, "$root/micromamba_wget";
my $sylphScript = "$root/sylph.sh";
write_file($sylphScript, join "\n", 'set -Eeuo pipefail', "MAMBA_E='$root/micromamba_wget'", 'REFRESH_DATABASES=${REFRESH:-0}',
	$sylphFns, 'sleep() { :; }', 'SYLPH_DB=$1; SYLPH_TAXDB=$2', 'install_sylph_database', 'echo "status=$?"', '');
sub sylph_run {
	my ($dbFile, $taxFile, %env) = @_;
	local @ENV{keys %env} = values %env;
	local $ENV{FAKE_WGET_LOG} = $wgetLog;
	unlink $wgetLog;
	my $o = `bash "$sylphScript" "$dbFile" "$taxFile" 2>&1`;
	my @urls = -e $wgetLog ? do { open my $l, '<', $wgetLog or die; map { chomp; $_ } <$l> } : ();
	return ($? >> 8, $o, @urls);
}
my $sylDir = "$root/DBsyl/sylph/gtdb-r232";
my ($sylDB, $sylTax) = ("$sylDir/gtdb-r232-c200-dbv2.syl2db", "$sylDir/gtdb_r232_metadata.tsv.gz");
my @urls;
($rc, $out, @urls) = sylph_run($sylDB, $sylTax);
is($rc, 0, 'the sylph database is installed') or diag($out);
is_deeply(\@urls, ['https://faust.compbio.cs.cmu.edu/sylph-stuff/gtdb-r232-c200-dbv2.syl2db',
	'https://zenodo.org/records/19646381/files/gtdb_r232_metadata.tsv.gz'],
	'the database comes from the sylph authors\' host, the taxonomy from the record sylph-tax uses');
ok(-s $sylDB && -s $sylTax, 'both files are where the config puts them');
ok(!-e "$sylDB.part" && !-e "$sylTax.part", 'under their final names');
my $sylMarker = "$sylDir/.mf4-sylph-version";
ok(-s $sylMarker, 'and a marker names what was installed');
($rc, $out, @urls) = sylph_run($sylDB, $sylTax);
is(scalar @urls, 0, 'an installed sylph database is not downloaded again');
($rc, $out, @urls) = sylph_run($sylDB, $sylTax, REFRESH => 1);
is(scalar @urls, 2, '--refresh-databases downloads both files again');

unlink $sylMarker;
($rc, $out, @urls) = sylph_run($sylDB, $sylTax);
is(scalar @urls, 0, 'files another installation downloaded to a shared DBDir are used');
like($out, qr/Using existing sylph file \Q$sylDB\E/, 'and reported');
ok(-s $sylMarker, 'with the marker written');

($rc, $out, @urls) = sylph_run("$sylDir/gtdb-r232-c1000-dbv1.syldb", $sylTax);
is_deeply(\@urls, ['https://faust.compbio.cs.cmu.edu/sylph-stuff/gtdb-r232-c1000-dbv1.syldb'],
	'another prebuilt R232 database named in the config is downloaded; the taxonomy file is there already');

my $ownDir = "$root/own";
system('mkdir', '-p', $ownDir) == 0 or die;
($rc, $out, @urls) = sylph_run("$ownDir/my_mags.syldb", "$ownDir/my_mags.tsv");
is($rc, 0, 'a database of the user that is not there does not stop the installer');
is(scalar @urls, 0, 'nothing is downloaded for it');
like($out, qr/WARNING: \Q$ownDir\E\/my_mags\.syldb .* is not a file the installer downloads/s, 'and the user is told to provide it');
ok(!-e "$ownDir/.mf4-sylph-version", 'no marker for an incomplete database');
write_file("$ownDir/my_mags.syldb", "db\n"); write_file("$ownDir/my_mags.tsv", "tax\n");
($rc, $out, @urls) = sylph_run("$ownDir/my_mags.syldb", "$ownDir/my_mags.tsv", REFRESH => 1);
is(scalar @urls, 0, 'a database of the user that is there is used, also with --refresh-databases');
unlike($out, qr/WARNING/, 'without a warning');

my $failDir = "$root/DBfail/sylph/gtdb-r232";
($rc, $out, @urls) = sylph_run("$failDir/gtdb-r232-c200-dbv2.syl2db", "$failDir/gtdb_r232_metadata.tsv.gz", FAKE_WGET_FAIL => 1);
is($rc, 0, 'a failed download does not stop the installer');
is(scalar @urls, 10, 'each file is tried five times');
like($out, qr/WARNING: the download of https:\/\/faust\S+ failed; continuing without it/, 'and is reported');
ok(!-e "$failDir/gtdb-r232-c200-dbv2.syl2db", 'a partial download does not get the name of the database');
ok(!-e "$failDir/.mf4-sylph-version", 'and no marker is written');

($rc, $out, @urls) = sylph_run('', $sylTax);
like($out, qr/sylph_DB or sylph_taxDB is not set in config\.txt; the sylph database is not installed/,
	'without sylph_DB in the config nothing is installed');
is(scalar @urls, 0, 'and nothing is downloaded');

done_testing();
