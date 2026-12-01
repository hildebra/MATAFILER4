#!/usr/bin/env perl
# Which CheckM2 and GTDB-Tk versions can use which reference database, and the folder each database
# is kept in. installer.sh, get_gtdb.pl and "MATAF4.pl -checkInstall" use this table, so a tool
# update that needs another database is noticed before a run fails on it.
#
# Folders are named after the tool version line that introduced the database, plus the database:
# v<major.minor>_<database>, e.g. CM2/v1.1_db3/ (CheckM2 >= 1.1.0) or gtdb/v2.4_r226/ (GTDB-Tk
# 2.4.1-2.6.1). A database keeps its folder name for every tool version that can use it.
#
# Usage:
#   dbVersions.pl table                                 the table
#   dbVersions.pl folder <checkm2|gtdbtk> <tool version>  folder name of the newest usable database
#   dbVersions.pl check  <checkm2|gtdbtk> <tool version> <database path>
#       exit 0: compatible; 1: the database is for other tool versions; 2: not determined
#   dbVersions.pl adopt  <checkm2|gtdbtk> <configured database path>
#       links a database of the unversioned layout of earlier installs under the configured
#       versioned name; exit 0 if the configured path now exists
#
# A database directory (DBDir) can be shared by several MATAFILER4 installations, e.g. of different
# users on one HPC file system: each tool version finds its own folder, and one download serves all.
# Nothing here moves or deletes a database, since other installations may still use its old path.
#
# Sources (checked 2026-12-01):
#   CheckM2 releases https://github.com/chklovski/CheckM2/releases: 1.0.x use DIAMOND database
#     version 2 (zenodo 5571251); 1.1.0 uses version 3 (zenodo 14897628), not usable below 1.1.0.
#     Both are CheckM2_database/uniref100.KO.1.dmnd.
#   GTDB-Tk https://ecogenomics.github.io/GTDBTk/installing/index.html ("GTDB-Tk reference data").
#     GTDB-Tk reads the release from <GTDBTK_DATA_PATH>/metadata/metadata.txt (VERSION_DATA=r226).
package MF4DBVersions;

use strict;
use warnings;
use File::Basename qw(basename dirname);

# per tool: newest database first; max '' = no known last version
our %DATABASES = (
	checkm2 => [
		{ db => 'db3', min => '1.1.0', max => '', source => 'https://zenodo.org/records/14897628' },
		{ db => 'db2', min => '1.0.0', max => '1.0.2', source => 'https://zenodo.org/records/5571251' },
	],
	gtdbtk => [
		{ db => 'r232', min => '2.7.0', max => '', release => 232 },
		{ db => 'r226', min => '2.4.1', max => '2.6.1', release => 226 },
		{ db => 'r220', min => '2.4.0', max => '2.6.1', release => 220 },
		{ db => 'r214', min => '2.1.0', max => '2.3.2', release => 214 },
		{ db => 'r207_v2', min => '2.1.0', max => '2.3.2', release => 207.2 },
		{ db => 'r207', min => '2.0.0', max => '2.0.0', release => 207 },
		{ db => 'r202', min => '1.5.0', max => '1.7.0', release => 202 },
	],
);

# marker installer.sh writes next to the CheckM2 database: the CheckM2 version it was installed for
our $CHECKM2_MARKER = '.mf4-checkm2-version';

sub _entries {
	my ($tool) = @_;
	my $list = $DATABASES{lc($tool // '')} or die "Unknown tool '" . ($tool // '') . "' (checkm2 or gtdbtk)\n";
	return @$list;
}

# -1/0/1; missing parts count as 0 (2.6 == 2.6.0)
sub compare_versions {
	my ($a, $b) = @_;
	my @a = map { int } ($a =~ /(\d+)/g);
	my @b = map { int } ($b =~ /(\d+)/g);
	while (@a || @b) {
		my ($x, $y) = (shift(@a) // 0, shift(@b) // 0);
		return $x <=> $y if $x != $y;
	}
	return 0;
}

sub supports {
	my ($entry, $version) = @_;
	return 0 if compare_versions($version, $entry->{min}) < 0;
	return 0 if $entry->{max} ne '' && compare_versions($version, $entry->{max}) > 0;
	return 1;
}

sub entry {
	my ($tool, $db) = @_;
	my ($e) = grep { $_->{db} eq $db } _entries($tool);
	return $e;
}

# the databases a tool version can use, newest first
sub databases_for {
	my ($tool, $version) = @_;
	return grep { supports($_, $version) } _entries($tool);
}

sub folder_name {
	my ($tool, $db) = @_;
	my $e = entry($tool, $db) or return undef;
	my ($major, $minor) = $e->{min} =~ /^(\d+)\.(\d+)/;
	return "v$major.${minor}_$db";
}

sub folder_for {
	my ($tool, $version) = @_;
	my ($newest) = databases_for($tool, $version);
	return $newest ? folder_name($tool, $newest->{db}) : undef;
}

sub _read_first_line_match {
	my ($file, $re) = @_;
	open my $fh, '<', $file or return undef;
	while (my $l = <$fh>) { return $1 if $l =~ $re }
	return undef;
}

# database id of a path: GTDB-Tk metadata, then a versioned folder name in the path, then
# (CheckM2) the installer's marker; undef if not determined
sub database_of {
	my ($tool, $path) = @_;
	$tool = lc $tool;
	$path =~ s{/+$}{};
	my %known = map { $_->{db} => 1 } _entries($tool);
	if ($tool eq 'gtdbtk') {
		my $v = _read_first_line_match("$path/metadata/metadata.txt", qr/^\s*VERSION_DATA\s*=\s*(\S+)/);
		if (defined $v) {
			$v = lc $v;
			$v = "r$v" if $v =~ /^\d/;
			return $v if $known{$v};
		}
	}
	for my $part (reverse split m{/+}, $path) {
		return $1 if $part =~ /^v\d+\.\d+_(\w+)$/ && $known{$1};
		if ($tool eq 'gtdbtk') {
			return "r$1" if $part =~ /^release(\d+)$/ && $known{"r$1"};
		}
	}
	if ($tool eq 'checkm2') {
		my $dir = dirname($path);
		for my $marker ("$dir/$CHECKM2_MARKER", dirname($dir) . "/$CHECKM2_MARKER") {
			my $ver = _read_first_line_match($marker, qr/^\s*(\d+(?:\.\d+)*)/);
			next unless defined $ver;
			my ($e) = databases_for('checkm2', $ver);
			return $e->{db} if $e;
		}
	}
	return undef;
}

# (status, message): 0 compatible, 1 incompatible, 2 not determined
sub check {
	my ($tool, $version, $path) = @_;
	my $name = lc($tool) eq 'checkm2' ? 'CheckM2' : 'GTDB-Tk';
	my @usable = databases_for($tool, $version);
	my $usable = join(', ', map { "$_->{db} (" . folder_name($tool, $_->{db}) . ')' } @usable);
	my $db = database_of($tool, $path);
	return (2, "$name $version: unknown database version of $path; this version uses " . ($usable || 'no database in the table'))
		unless defined $db;
	return (2, "$name $version is not in the database table; $path holds $db") unless @usable;
	return (0, "$name $version can use the $db database in $path") if grep { $_->{db} eq $db } @usable;
	my $e = entry($tool, $db);
	my $range = $e->{min} . ($e->{max} eq '' ? ' and later' : "-$e->{max}");
	return (1, "$path holds the $db database, for $name $range; $name $version needs $usable");
}

# Earlier installs kept CheckM2 in <root>/CheckM2_database/ and GTDB-Tk in gtdb/release<N>/. When such
# a database is the one the configured versioned folder names, a relative symlink gives it that name;
# the original stays where other installations may still look for it.
sub adopt {
	my ($tool, $path) = @_;
	$tool = lc $tool;
	$path =~ s{/+$}{};
	return (0, "$path exists") if -e $path;
	my ($folder, $dest, $source);
	if ($tool eq 'checkm2') {
		# <root>/v1.1_db3/CheckM2_database/uniref100.KO.1.dmnd
		my $dbDir = dirname($path);                   # .../v1.1_db3/CheckM2_database
		$dest = dirname($dbDir);                      # .../v1.1_db3
		$folder = basename($dest);
		$source = dirname($dest) . '/' . basename($dbDir);   # .../CheckM2_database
		return (1, "no earlier CheckM2 database at $source/" . basename($path))
			unless -f "$source/" . basename($path);
	} else {
		$dest = $path;
		$folder = basename($dest);
		my ($rel) = $folder =~ /_r(\d+)/;
		return (1, "$folder is not a versioned GTDB-Tk folder") unless defined $rel;
		$source = dirname($dest) . "/release$rel";
		return (1, "no earlier GTDB-Tk data at $source") unless -d $source;
	}
	my ($want) = $folder =~ /^v\d+\.\d+_(\w+)$/;
	return (1, "$folder is not a versioned database folder") unless defined $want;
	my $found = database_of($tool, $tool eq 'checkm2' ? "$source/" . basename($path) : $source);
	return (1, "$source holds " . ($found // 'an unknown database') . ", not $want; left in place")
		unless defined $found && $found eq $want;
	my ($link, $target);
	if ($tool eq 'checkm2') {
		mkdir $dest or return (1, "cannot create $dest: $!") unless -d $dest;
		($link, $target) = ("$dest/" . basename($source), '../' . basename($source));
	} else {
		($link, $target) = ($dest, basename($source));
	}
	symlink $target, $link or return (1, "cannot link $link to $source: $!");
	return (0, "linked $link to the existing $want database in $source");
}

sub main {
	my ($cmd, @a) = @_;
	$cmd //= '';
	if ($cmd eq 'table') {
		for my $tool (sort keys %DATABASES) {
			for my $e (@{ $DATABASES{$tool} }) {
				printf "%s\t%s\t%s\t%s\t%s\n", $tool, $e->{db}, $e->{min}, ($e->{max} eq '' ? 'current' : $e->{max}),
					folder_name($tool, $e->{db});
			}
		}
		return 0;
	} elsif ($cmd eq 'folder' && @a == 2) {
		my $f = folder_for(@a);
		if (!defined $f) { print STDERR "No database known for $a[0] $a[1]\n"; return 2; }
		print "$f\n";
		return 0;
	} elsif ($cmd eq 'check' && @a == 3) {
		my ($st, $msg) = check(@a);
		print "$msg\n";
		return $st;
	} elsif ($cmd eq 'adopt' && @a == 2) {
		my ($st, $msg) = adopt(@a);
		print "$msg\n";
		return $st;
	}
	print STDERR "Usage: $0 table | folder <checkm2|gtdbtk> <version> | check <checkm2|gtdbtk> <version> <path>"
		. " | adopt <checkm2|gtdbtk> <path>\n";
	return 2;
}

exit(main(@ARGV)) unless caller;
1;
