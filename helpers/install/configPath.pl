#!/usr/bin/env perl
# Prints MATAFILER config values for installer.sh, one line per key, as the pipeline reads them
# (getProgPaths: site config first, then Mods/config_internal.txt and Mods/config_DBs.txt, with
# [DBDir] and the other placeholders expanded). A key that is not set prints an empty line.
#
# Usage: configPath.pl <site config> KEY [KEY ...]
use strict;
use warnings;
use Cwd qw(abs_path);
use FindBin qw($Bin);
use lib "$Bin/../..";
use Mods::IO_Tamoc_progs qw(getProgPaths setConfigFile);

die "Usage: $0 <site config> KEY [KEY ...]\n" if @ARGV < 2;
my ($config, @keys) = @ARGV;

# installer.sh adds MF4DIR to ~/.bashrc, which the shell running it may not have read yet
$ENV{MF4DIR} = abs_path("$Bin/../..") . '/' unless defined $ENV{MF4DIR} && $ENV{MF4DIR} ne '';

my @values;
{
	# the config loader reports its progress on STDOUT
	my $progress = '';
	open my $quiet, '>', \$progress or die "Cannot capture config output: $!\n";
	local *STDOUT = $quiet;
	setConfigFile($config);
	@values = map { getProgPaths($_, 0) } @keys;
}
s/\s+$// for @values;
# "[DBDir]/x" with a DBDir ending in "/" gives "DB//x": the same path, shown tidily
s{(?<!:)/{2,}}{/}g for grep { m{^/} } @values;
print "$_\n" for @values;
