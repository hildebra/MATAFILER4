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
	"$shared/MP4/mpa_vJan25_CHOCOPhlAnSGB_202503", "$shared/mOTUs/db_v4.1"],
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
	'for v in HOSTILE_DB CM2_DIAMOND_DB CM2DB METAPHLAN_DB MP4DB METAPHLAN_DB_INDEX MOTUSDB GTDBTK_DB; do printf "%s=%s\n" "$v" "${!v}"; done', '');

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
	METAPHLAN_DB => "$shared/MP4/mpa_vJan25_CHOCOPhlAnSGB_202503",
	MP4DB => "$shared/MP4",
	METAPHLAN_DB_INDEX => 'mpa_vJan25_CHOCOPhlAnSGB_202503',
	MOTUSDB => "$shared/mOTUs/db_v4.1",
	GTDBTK_DB => "$shared/MarkerG/GTDB_r226_MGTK/gtdb/r226",
}, 'download directories, MetaPhlAn --db_dir/--index and the CheckM2 --download path come from the config');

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

done_testing();
