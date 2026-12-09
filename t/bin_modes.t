#!/usr/bin/env perl
# The programs in bin/ (Linux binaries and scripts with a #! line) must be stored as
# executable (mode 100755) in git. Files added on Windows get 100644, and a Linux clone
# then cannot run them (sdm, LCA, fetchMG's hmmsearch, ...).
use strict;
use warnings;
use FindBin qw($Bin);
use Test::More;

my $root = "$Bin/..";
my @tracked;
if (-e "$root/.git" && open(my $git, '-|', 'git', '-C', $root, 'ls-files', '-s', '--', 'bin')) {
	while (my $line = <$git>) {
		chomp $line;
		my ($mode, $path) = $line =~ /^(\d+) \S+ \d+\t(.+)$/ or next;
		push @tracked, [$mode, $path];
	}
	close $git;
}
plan skip_all => 'not a git checkout (or git is not available)' unless @tracked;

my $programs = 0;
for my $entry (@tracked) {
	my ($mode, $path) = @$entry;
	open(my $fh, '<:raw', "$root/$path") or next;
	my $got = read($fh, my $head, 4);
	close $fh;
	next unless $got && ($head eq "\x7fELF" || substr($head, 0, 2) eq '#!');
	$programs++;
	is($mode, '100755', "$path is executable in git");
}
cmp_ok($programs, '>', 0, 'bin/ holds programs');
done_testing();
