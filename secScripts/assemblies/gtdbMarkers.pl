#!/usr/bin/env perl
# Finds the GTDB bac120/ar53 marker genes among an assembly's predicted proteins and
# writes ContigStats/GTDBmg/marker_genes_meta.tsv. Replaces extract_gtdb_mg.py.
#
# The marker HMMs come from the installed GTDB-Tk reference data (GTDBtk_DB) or from
# MATAFILER4's own copy (GTDBmarkerHMMs, helpers/install/gtdbMarkerHMMs.pl); see
# Mods::MarkerGenes. Only the 168 marker HMMs are searched, each by its own hmmsearch
# process, as GTDB-Tk does with its cutoffs: Pfam models with --cut_ga, TIGRFAM models
# with --cut_nc. Every protein keeps its best Pfam and its best TIGRFAM marker hit
# (bitscore, then e-value). Unlike GTDB-Tk, the search does not compete with the
# families outside the marker sets.
#
# Output, one row per protein and marker database, no header (as extract_gtdb_mg -l -m):
#   protein  marker  BAC|AR|BOTH  e-value  bitscore
# The table and then marker_genes.sto (extractor version, GTDB release, HMM fingerprint)
# are written through temporary files; an empty table is a valid result.
#
# Usage: gtdbMarkers.pl -aa proteins.faa[.gz] -o <outdir> [-threads N] [-tmp <dir>] [-hmmDir <dir>]
use strict;
use warnings;
use FindBin qw($Bin);
use File::Spec;
use lib File::Spec->catdir($Bin, '..', '..');
use Getopt::Long qw(GetOptions);
use File::Path qw(make_path remove_tree);
use File::Temp qw(tempdir);
use POSIX qw(WNOHANG);

use Mods::GenoMetaAss qw(gzipopen);
use Mods::IO_Tamoc_progs qw(getProgPaths);
use Mods::MarkerGenes qw(resolve_gtdb_marker_hmms gtdb_marker_sets write_marker_stone gtdb_marker_install_hint
	$GTDB_MARKER_EXTRACTOR_VERSION $GTDB_MARKER_TABLE $GTDB_MARKER_STONE);

my ($aa, $outD, $tmpRoot, $hmmDir) = ('', '', '', '');
my $threads = 1;
GetOptions(
	'aa=s' => \$aa, 'o=s' => \$outD, 'threads=i' => \$threads,
	'tmp=s' => \$tmpRoot, 'hmmDir=s' => \$hmmDir,
) or die "Invalid gtdbMarkers.pl options\n";
die "Usage: $0 -aa proteins.faa[.gz] -o <outdir> [-threads N] [-tmp <dir>] [-hmmDir <dir>]\n"
	unless length($aa) && length($outD) && !@ARGV;
die "-threads must be a positive integer\n" unless $threads > 0;
die "Protein file $aa does not exist\n" unless -e $aa;

my $hmms = resolve_gtdb_marker_hmms(length($hmmDir) ? (hmm_dir => $hmmDir) : ());
die "GTDB marker HMMs not found: $hmms->{error}\n" . gtdb_marker_install_hint()
	if $hmms->{error};
my $markers = gtdb_marker_sets();

make_path($outD) unless -d $outD;
my $table = File::Spec->catfile($outD, $GTDB_MARKER_TABLE);
my $stone = File::Spec->catfile($outD, $GTDB_MARKER_STONE);
unlink $stone; # a rerun is unfinished until the new stone is written

$tmpRoot = $outD unless length $tmpRoot;
make_path($tmpRoot) unless -d $tmpRoot;
my $tmp = tempdir('gtdbMarkers.XXXXXX', DIR => $tmpRoot, CLEANUP => 1);

# hmmsearch reads its target file once per model: give it a plain file
my $faa = File::Spec->catfile($tmp, 'proteins.faa');
my $nSeq = 0;
{
	my ($in, $ok) = gzipopen($aa, 'proteins', 1, 0);
	open my $out, '>', $faa or die "Cannot write $faa: $!\n";
	while (my $line = <$in>) {
		$nSeq++ if $line =~ /^>/;
		print {$out} $line;
	}
	close $in;
	close $out or die "Cannot close $faa: $!\n";
}

my %best; # protein => db => [marker, evalue, score]
if ($nSeq > 0) {
	my $hmmsearch = getProgPaths('hmmsearch');
	die "hmmsearch is configured as a multi-line command ('$hmmsearch'); give the executable\n"
		if $hmmsearch =~ /\n/;
	my @cmdBase = split ' ', $hmmsearch;
	# largest models first, so the pool ends evenly
	my @jobs = sort { -s $hmms->{files}{$b} <=> -s $hmms->{files}{$a} || $a cmp $b } keys %{$hmms->{files}};
	my (%running, @failed);
	my $reap = sub {
		my ($block) = @_;
		my $pid = waitpid(-1, $block ? 0 : WNOHANG);
		return 0 if $pid <= 0;
		my $id = delete $running{$pid};
		push @failed, "$id (exit " . ($? >> 8) . ")" if defined($id) && $?;
		return 1;
	};
	for my $id (@jobs) {
		$reap->(1) while keys(%running) >= $threads;
		my $cut = $markers->{$id}{db} eq 'pfam' ? '--cut_ga' : '--cut_nc';
		my $tbl = File::Spec->catfile($tmp, "$id.tbl");
		my $pid = fork();
		die "Cannot fork: $!\n" unless defined $pid;
		if ($pid == 0) {
			open STDOUT, '>', File::Spec->devnull();
			{ exec @cmdBase, '--cpu', 1, '--noali', '--notextw', $cut, '-o', File::Spec->devnull(),
				'--tblout', $tbl, $hmms->{files}{$id}, $faa; }
			print STDERR "Cannot run $cmdBase[0]: $!\n";
			POSIX::_exit(127); # no END blocks: the parent owns the temporary folder
		}
		$running{$pid} = $id;
	}
	$reap->(1) while keys %running;
	die "hmmsearch failed for " . scalar(@failed) . " marker HMM(s): @failed\n" if @failed;

	for my $id (sort @jobs) {
		my $db = $markers->{$id}{db};
		my $tbl = File::Spec->catfile($tmp, "$id.tbl");
		open my $fh, '<', $tbl or die "hmmsearch wrote no table for $id: $!\n";
		my $done = 0;
		while (my $line = <$fh>) {
			$done = 1 if $line =~ /^# \[ok\]/;
			next if $line =~ /^#/;
			my @f = split ' ', $line;
			next unless @f >= 6;
			my ($gene, $evalue, $score) = @f[0, 4, 5];
			my $cur = $best{$gene}{$db};
			if (!$cur || $score > $cur->[2] || ($score == $cur->[2]
					&& ($evalue < $cur->[1] || ($evalue == $cur->[1] && $id lt $cur->[0])))) {
				$best{$gene}{$db} = [$id, $evalue, $score];
			}
		}
		close $fh;
		# hmmsearch ends every complete table with "# [ok]"
		die "hmmsearch table for $id is incomplete ($tbl)\n" unless $done;
	}
}

my @rows;
for my $gene (keys %best) {
	for my $hit (values %{$best{$gene}}) {
		push @rows, [$gene, $hit->[0], $markers->{$hit->[0]}{type}, $hit->[1], $hit->[2]];
	}
}
@rows = sort { $a->[1] cmp $b->[1] || $a->[0] cmp $b->[0] } @rows;
my $tmpTable = "$table.tmp.$$";
open my $out, '>', $tmpTable or die "Cannot write $tmpTable: $!\n";
print {$out} join("\t", @{$_}), "\n" for @rows;
close $out or die "Cannot close $tmpTable: $!\n";
rename $tmpTable, $table or die "Cannot rename $tmpTable to $table: $!\n";

my %perType;
$perType{$_->[1]}++ for @rows;
write_marker_stone($stone,
	extractor => 'gtdbMarkers.pl',
	extractor_version => $GTDB_MARKER_EXTRACTOR_VERSION,
	gtdb_release => $hmms->{release} || 'unknown',
	hmm_source => "$hmms->{source} $hmms->{root}",
	hmm_fingerprint => $hmms->{fingerprint},
	markers_searched => scalar(keys %{$hmms->{files}}),
	markers_found => scalar(keys %perType),
	proteins => $nSeq,
	rows => scalar(@rows),
);
print "GTDB markers (" . ($hmms->{release} || 'release unknown') . ", $hmms->{source}): "
	. scalar(@rows) . " marker genes of " . scalar(keys %perType) . " markers in $nSeq proteins\n";
