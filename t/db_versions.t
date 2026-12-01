use strict;
use warnings;

# helpers/install/dbVersions.pl: which CheckM2 and GTDB-Tk versions can use which database, the
# versioned folder of each database, how a database's version is read, and that earlier unversioned
# installs are linked (never moved: a DBDir can be shared by several installations).

use Cwd qw(abs_path);
use File::Path qw(make_path);
use File::Temp qw(tempdir);
use FindBin qw($Bin);
use Test::More;

my $repo = abs_path("$Bin/..");
my $helper = "$repo/helpers/install/dbVersions.pl";
require $helper;

sub write_file { my ($path, $text) = @_; open my $w, '>', $path or die "$path: $!\n"; print {$w} $text; close $w; }
sub read_file { my ($path) = @_; open my $r, '<', $path or return ''; local $/; my $t = <$r>; close $r; return $t; }

# version table
is(MF4DBVersions::folder_for('checkm2', '1.1.0'), 'db_v3', 'CheckM2 1.1.0 uses database v3 in db_v3');
is(MF4DBVersions::folder_for('checkm2', '1.0.2'), 'db_v2', 'CheckM2 1.0.2 uses database v2 in db_v2');
is(MF4DBVersions::folder_for('gtdbtk', '2.6'), 'r226', 'GTDB-Tk 2.6 (as pinned) uses R226');
is(MF4DBVersions::folder_for('gtdbtk', '2.6.1'), 'r226', 'GTDB-Tk 2.6.1 uses R226');
is(MF4DBVersions::folder_for('gtdbtk', '2.4.0'), 'r220', 'GTDB-Tk 2.4.0 predates R226 and uses R220');
is(MF4DBVersions::folder_for('gtdbtk', '2.8.0'), 'r232', 'GTDB-Tk 2.8.0 uses R232');
is(MF4DBVersions::folder_for('gtdbtk', '0.9'), undef, 'no database for versions outside the table');
is(MF4DBVersions::compare_versions('2.6', '2.6.0'), 0, '2.6 equals 2.6.0');
is(MF4DBVersions::compare_versions('2.10.0', '2.9.9'), 1, 'versions compare numerically');

# reading a database's version
my $tmp = tempdir(CLEANUP => 1);
make_path("$tmp/anyname/metadata");
write_file("$tmp/anyname/metadata/metadata.txt", "VERSION_DATA=r232\n");
is(MF4DBVersions::database_of('gtdbtk', "$tmp/anyname"), 'r232', 'GTDB-Tk data: release from metadata/metadata.txt');
is(MF4DBVersions::database_of('gtdbtk', '/x/gtdb/release220'), 'r220', 'GTDB-Tk data: release<N> folder of its archive');
is(MF4DBVersions::database_of('gtdbtk', '/x/gtdb/r226/'), 'r226', 'GTDB-Tk data: versioned folder');
is(MF4DBVersions::database_of('checkm2', '/x/CM2/db_v2/CheckM2_database/uniref100.KO.1.dmnd'), 'db_v2',
	'CheckM2: versioned folder');
make_path("$tmp/cm2old/CheckM2_database");
write_file("$tmp/cm2old/.mf4-checkm2-version", "1.0.2\n");
is(MF4DBVersions::database_of('checkm2', "$tmp/cm2old/CheckM2_database/uniref100.KO.1.dmnd"), 'db_v2',
	"CheckM2: the installer's version marker of an unversioned install");
is(MF4DBVersions::database_of('checkm2', '/x/custom.dmnd'), undef, 'undetermined without folder name or marker');

# checks, also through the command line (exit 0/1/2)
my ($st, $msg) = MF4DBVersions::check('checkm2', '1.1.0', '/x/CM2/db_v2/CheckM2_database/uniref100.KO.1.dmnd');
is($st, 1, 'CheckM2 1.1.0 cannot use database v2');
like($msg, qr/for CheckM2 1\.0\.0-1\.0\.2; CheckM2 1\.1\.0 needs db_v3$/, 'and is told which folder it needs');
is((MF4DBVersions::check('gtdbtk', '2.5.2', '/x/gtdb/r226'))[0], 0, 'GTDB-Tk 2.5.2 can use R226');
is((MF4DBVersions::check('gtdbtk', '2.6.1', '/x/custom'))[0], 2, 'an undetermined database is reported as such');
my $out = `perl "$helper" check gtdbtk 2.7.0 /x/gtdb/r226`;
is($? >> 8, 1, 'command line: exit 1 for an unsuitable database');
like($out, qr/needs r232$/m, 'command line: names the needed folder');
$out = `perl "$helper" folder checkm2 1.1.0`;
is($out, "db_v3\n", 'command line: folder');

# adopting earlier unversioned installs: links, never moves
make_path("$tmp/DB/CM2/CheckM2_database", "$tmp/DB/gtdb/release226/metadata", "$tmp/DB/gtdb2/release220/metadata");
write_file("$tmp/DB/CM2/CheckM2_database/uniref100.KO.1.dmnd", "v3\n");
write_file("$tmp/DB/CM2/.mf4-checkm2-version", "1.1.0\n");
write_file("$tmp/DB/gtdb/release226/metadata/metadata.txt", "VERSION_DATA=r226\n");
write_file("$tmp/DB/gtdb2/release220/metadata/metadata.txt", "VERSION_DATA=r220\n");

($st, $msg) = MF4DBVersions::adopt('checkm2', "$tmp/DB/CM2/db_v3/CheckM2_database/uniref100.KO.1.dmnd");
is($st, 0, 'CheckM2 database v3 of an earlier install is adopted') or diag($msg);
ok(-l "$tmp/DB/CM2/db_v3/CheckM2_database", 'as a link');
is(read_file("$tmp/DB/CM2/db_v3/CheckM2_database/uniref100.KO.1.dmnd"), "v3\n", 'that reaches the database');
ok(-f "$tmp/DB/CM2/CheckM2_database/uniref100.KO.1.dmnd", 'the original stays in place');

($st, $msg) = MF4DBVersions::adopt('checkm2', "$tmp/DB/CM2/db_v2/CheckM2_database/uniref100.KO.1.dmnd");
is($st, 1, 'a database of another version is not adopted');
ok(!-e "$tmp/DB/CM2/db_v2/CheckM2_database", 'and nothing is linked');

($st, $msg) = MF4DBVersions::adopt('gtdbtk', "$tmp/DB/gtdb/r226");
is($st, 0, 'GTDB-Tk R226 data in gtdb/release226 is adopted') or diag($msg);
is(readlink("$tmp/DB/gtdb/r226"), 'release226', 'as a relative link next to it');
ok(-d "$tmp/DB/gtdb/release226", 'the original stays in place');
($st) = MF4DBVersions::adopt('gtdbtk', "$tmp/DB/gtdb2/r226");
is($st, 1, 'no adoption without release226');
($st, $msg) = MF4DBVersions::adopt('gtdbtk', "$tmp/DB/gtdb/r226");
is($st, 0, 'an existing versioned folder is left alone');

# mOTUs: motus2_DB is the folder holding db_mOTU/; the version is in db_mOTU/mOTUsv<version>.db
is(MF4DBVersions::folder_for('motus', '4.1.0'), 'db_v4.1', 'mOTUs 4.1.0 downloads database 4.1');
is(MF4DBVersions::folder_for('motus', '4.0.4'), 'db_v4.0', 'mOTUs 4.0.4 uses database 4.0');
is(MF4DBVersions::folder_for('motus', '3.1.0'), undef, 'mOTUs 3.x is not in the table');
is((MF4DBVersions::check('motus', '4.1.0', '/x/mOTUs/db_v4.0'))[0], 0, 'mOTUs 4.1 still reads database 4.0');
is((MF4DBVersions::check('motus', '4.0.4', '/x/mOTUs/db_v4.1'))[0], 1, 'mOTUs 4.0 cannot use database 4.1');
make_path("$tmp/DB/mOTUs/db_mOTU");
write_file("$tmp/DB/mOTUs/db_mOTU/$_", "x\n") for qw(mOTUsv4.1.db mOTUsv4.1.annotation.db db_mOTU.downloaded);
is(MF4DBVersions::database_of('motus', "$tmp/DB/mOTUs"), 'db_v4.1', 'the database version is read from mOTUsv<version>.db');
($st, $msg) = MF4DBVersions::adopt('motus', "$tmp/DB/mOTUs/db_v4.1");
is($st, 0, 'an earlier unversioned mOTUs database is adopted') or diag($msg);
ok(-l "$tmp/DB/mOTUs/db_v4.1/db_mOTU", 'as a link db_v4.1/db_mOTU');
ok(-f "$tmp/DB/mOTUs/db_v4.1/db_mOTU/db_mOTU.downloaded", 'that reaches the database');
($st) = MF4DBVersions::adopt('motus', "$tmp/DB/mOTUs/db_v4.0");
is($st, 1, 'but not under the name of another database version');

# the shipped config points at the folders of the pinned tool versions
my $dbs = read_file("$repo/Mods/config_DBs.txt");
my ($cm2Pin) = read_file("$repo/helpers/install/checkm2.yml") =~ /^\s*-\s*checkm2\s*=\s*([\d.]+)/m;
my ($tkPin) = read_file("$repo/helpers/install/GTDBTK.yml") =~ /^\s*-\s*gtdbtk\s*=\s*([\d.]+)/m;
ok(defined $cm2Pin && defined $tkPin, 'checkm2.yml and GTDBTK.yml pin their tool');
my ($cm2Default) = $dbs =~ /^checkm2DB\t([^\t#\n]+)/m;
my ($tkDefault) = $dbs =~ /^GTDBtk_DB\t([^\t#\n]+)/m;
my $cm2Folder = MF4DBVersions::folder_for('checkm2', $cm2Pin);
my $tkFolder = MF4DBVersions::folder_for('gtdbtk', $tkPin);
like($cm2Default, qr{/\Q$cm2Folder\E/CheckM2_database/}, "default checkm2DB is the folder of the pinned CheckM2 $cm2Pin");
like($tkDefault, qr{/\Q$tkFolder\E/?\s*$}, "default GTDBtk_DB is the folder of the pinned GTDB-Tk $tkPin");
my ($motusPin) = read_file("$repo/helpers/install/MF4.yml") =~ /^\s*-\s*motus\s*=\s*([\d.]+)/m;
my ($motusDefault) = $dbs =~ /^motus2_DB\t([^\t#\n]+)/m;
my $motusFolder = MF4DBVersions::folder_for('motus', $motusPin);
like($motusDefault, qr{/\Q$motusFolder\E/?\s*$}, "default motus2_DB is the folder of the pinned mOTUs $motusPin");

done_testing();
