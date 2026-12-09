#!/usr/bin/env perl
# Finds the GTDB bac120/ar53 marker genes among an assembly's predicted proteins and
# writes ContigStats/GTDBmg/marker_genes_meta.tsv. Replaces extract_gtdb_mg.py.
#
# The marker HMMs come from the installed GTDB-Tk reference data (GTDBtk_DB) or from
# MATAFILER4's own copy (GTDBmarkerHMMs, helpers/install/gtdbMarkerHMMs.pl); see
# Mods::MarkerGenes. Two passes, with GTDB-Tk's cutoffs (Pfam --cut_ga, TIGRFAM --cut_nc):
#  1. each of the 168 marker HMMs is searched against all proteins, one hmmsearch each;
#  2. the proteins hit in pass 1 compete as in GTDB-Tk's marker step:
#     - TIGRFAM: a protein keeps a TIGRFAM marker only if the marker is its top hit among
#       all TIGRFAMs (full-sequence bitscore, then e-value, then the smaller accession);
#     - Pfam: the protein's domains from the families of the clans that hold a Pfam marker
#       are resolved as PfamScan does: by rising domain e-value, a domain is dropped when
#       its alignment overlaps a kept domain of a family of the same clan (nested families
#       excepted). A Pfam marker is kept if one of its domains survives; markers without a
#       clan do not compete. The domain e-values are computed with -Z 1 --domZ 1 (p-values),
#       which keeps them comparable between families.
#     Competition only removes marker hits, so searching only the pass-1 proteins against
#     the competition libraries (competition/ of the marker folder) gives GTDB-Tk's result.
# Every protein keeps its best surviving Pfam and its best surviving TIGRFAM marker
# (bitscore, then e-value).
#
# Output, one row per protein and marker database, no header (as extract_gtdb_mg -l -m):
#   protein  marker  BAC|AR|BOTH  e-value  bitscore
# (full-sequence values of the marker's own search). The table and then marker_genes.sto
# (extractor version, GTDB release, HMM fingerprint) are written through temporary files;
# an empty table is a valid result.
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
use Mods::MarkerGenes qw(resolve_gtdb_marker_hmms gtdb_marker_sets gtdb_marker_id write_marker_stone
	gtdb_marker_install_hint read_pfam_clans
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
my $comp = $hmms->{competition};
my $clans = read_pfam_clans($comp->{clans});
my %clanFamily; # Pfam marker in a clan => its family name in the clan table
for my $name (keys %{$clans}) {
	my $id = gtdb_marker_id($clans->{$name}{acc});
	$clanFamily{$id} = $name if defined($id) && $markers->{$id}{db} eq 'pfam';
}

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

my %hit; # protein => marker => [evalue, score] (pass 1)
my (%top, %surviving, %tigrCand, %pfamCand);
my @cmdBase;
if ($nSeq > 0) {
	my $hmmsearch = getProgPaths('hmmsearch');
	die "hmmsearch is configured as a multi-line command ('$hmmsearch'); give the executable\n"
		if $hmmsearch =~ /\n/;
	@cmdBase = (split(' ', $hmmsearch), '--cpu', 1, '--noali', '--notextw', '-o', File::Spec->devnull());

	# pass 1: the marker models, largest first so the pool ends evenly
	my @jobs;
	for my $id (sort { -s $hmms->{files}{$b} <=> -s $hmms->{files}{$a} || $a cmp $b } keys %{$hmms->{files}}) {
		my $pfam = $markers->{$id}{db} eq 'pfam';
		my $tbl = File::Spec->catfile($tmp, "$id.tbl");
		# Pfam markers by domain table: as in PfamScan, a protein counts only with a domain above GA
		push @jobs, {label => $id, table => $tbl, args => [$pfam ? ('--cut_ga', '--domtblout') : ('--cut_nc', '--tblout'),
			$tbl, $hmms->{files}{$id}, $faa]};
	}
	run_pool(@jobs);
	for my $job (@jobs) {
		my $id = $job->{label};
		my $pfam = $markers->{$id}{db} eq 'pfam';
		for my $f (read_table($job->{table}, $id)) {
			# full-sequence e-value and bitscore: tblout columns 5-6, domtblout columns 7-8
			my ($evalue, $score) = $pfam ? @{$f}[6, 7] : @{$f}[4, 5];
			$hit{$f->[0]}{$id} //= [$evalue, $score];
		}
	}

	# pass 2: competition of the proteins with a TIGRFAM marker, or with a Pfam marker of a clan
	for my $gene (keys %hit) {
		for my $id (keys %{$hit{$gene}}) {
			if ($markers->{$id}{db} eq 'tigrfam') { $tigrCand{$gene} = 1 }
			elsif (exists $clanFamily{$id}) { $pfamCand{$gene} = 1 }
		}
	}
	# the TIGRFAM library takes ~25 s to read per hmmsearch: chunks of >= 400 proteins
	my @tigrChunks = write_chunks('tigr', \%tigrCand, int(keys(%tigrCand) / 400));
	my @pfamChunks = write_chunks('pfam', \%pfamCand, int(keys(%pfamCand) / 2000));
	my @compJobs;
	for my $i (0 .. $#tigrChunks) {
		my $tbl = File::Spec->catfile($tmp, "compete.tigr.$i.tbl");
		push @compJobs, {label => "TIGRFAM competition $i", kind => 'tigr', table => $tbl,
			args => ['--cut_nc', '--tblout', $tbl, $comp->{tigrfam}, $tigrChunks[$i]]};
	}
	for my $i (0 .. $#pfamChunks) {
		my $tbl = File::Spec->catfile($tmp, "compete.pfam.$i.tbl");
		push @compJobs, {label => "Pfam competition $i", kind => 'pfam', table => $tbl,
			args => ['--cut_ga', '-Z', 1, '--domZ', 1, '--domtblout', $tbl, $comp->{pfam}, $pfamChunks[$i]]};
	}
	run_pool(@compJobs);

	my %domains; # protein => [[family, evalue, bitscore, from, to]]
	for my $job (@compJobs) {
		for my $f (read_table($job->{table}, $job->{label})) {
			if ($job->{kind} eq 'tigr') {
				my $id = $f->[3] ne '-' ? $f->[3] : $f->[2];
				my ($gene, $evalue, $score) = @{$f}[0, 4, 5];
				my $cur = $top{$gene};
				# GTDB-Tk's top hit: bitscore, then e-value, then the smaller accession
				$top{$gene} = [$id, $evalue, $score] if !$cur || $score > $cur->[2] || ($score == $cur->[2]
					&& ($evalue < $cur->[1] || ($evalue == $cur->[1] && $id lt $cur->[0])));
			} else {
				# domain i-Evalue, domain bitscore, alignment start and end
				push @{$domains{$f->[0]}}, [$f->[3], @{$f}[12, 13, 17, 18]];
			}
		}
	}
	for my $gene (keys %domains) {
		my @kept;
		for my $d (sort { $a->[1] <=> $b->[1] || $b->[2] <=> $a->[2] || $a->[0] cmp $b->[0] || $a->[3] <=> $b->[3] }
				@{$domains{$gene}}) {
			my $c = $clans->{$d->[0]};
			next if $c && grep {
				my $k = $clans->{$_->[0]};
				$k && $k->{clan} eq $c->{clan} && !$c->{nested}{$_->[0]} && !$k->{nested}{$d->[0]}
					&& $_->[3] <= $d->[4] && $d->[3] <= $_->[4]
			} @kept;
			push @kept, $d;
			$surviving{$gene}{$d->[0]} = 1;
		}
	}
}

# best marker per protein and database, with and without the competition
my (%best, %bestAll);
for my $gene (keys %hit) {
	for my $id (keys %{$hit{$gene}}) {
		my $db = $markers->{$id}{db};
		my $entry = [$id, @{$hit{$gene}{$id}}];
		keep_best(\%bestAll, $gene, $db, $entry);
		my $keep;
		if ($db eq 'tigrfam') {
			$keep = $top{$gene} && (gtdb_marker_id($top{$gene}[0]) // '') eq $id;
		} elsif (exists $clanFamily{$id}) {
			$keep = $surviving{$gene}{$clanFamily{$id}};
		} else {
			$keep = 1;
		}
		keep_best(\%best, $gene, $db, $entry) if $keep;
	}
}

my @rows;
for my $gene (keys %best) {
	for my $hit (values %{$best{$gene}}) {
		push @rows, [$gene, $hit->[0], $markers->{$hit->[0]}{type}, $hit->[1], $hit->[2]];
	}
}
@rows = sort { $a->[1] cmp $b->[1] || $a->[0] cmp $b->[0] } @rows;
my $rowsAll = 0;
$rowsAll += keys %{$bestAll{$_}} for keys %bestAll;
my $tmpTable = "$table.tmp.$$";
open my $out, '>', $tmpTable or die "Cannot write $tmpTable: $!\n";
print {$out} join("\t", @{$_}), "\n" for @rows;
close $out or die "Cannot close $tmpTable: $!\n";
rename $tmpTable, $table or die "Cannot rename $tmpTable to $table: $!\n";

my %perType;
$perType{$_->[1]}++ for @rows;
my $info = $comp->{info};
write_marker_stone($stone,
	extractor => 'gtdbMarkers.pl',
	extractor_version => $GTDB_MARKER_EXTRACTOR_VERSION,
	gtdb_release => $hmms->{release} || 'unknown',
	hmm_source => "$hmms->{source} $hmms->{root}",
	hmm_fingerprint => $hmms->{fingerprint},
	competition => "$comp->{dir} (" . ($info->{tigrfam_models} // '?') . ' TIGRFAMs, '
		. ($info->{pfam_models} // '?') . ' Pfam families of ' . ($info->{pfam_clans} // '?') . ' clans)',
	competition_proteins => scalar(keys %tigrCand) + scalar(keys %pfamCand),
	competition_removed => $rowsAll - scalar(@rows),
	markers_searched => scalar(keys %{$hmms->{files}}),
	markers_found => scalar(keys %perType),
	proteins => $nSeq,
	rows => scalar(@rows),
);
print "GTDB markers (" . ($hmms->{release} || 'release unknown') . ", $hmms->{source}): "
	. scalar(@rows) . " marker genes of " . scalar(keys %perType) . " markers in $nSeq proteins; "
	. "the competition removed " . ($rowsAll - scalar(@rows)) . " of $rowsAll\n";

# Keeps the better of two marker hits of a protein in one database: bitscore, then
# e-value, then the smaller marker id.
sub keep_best {
	my ($best, $gene, $db, $entry) = @_;
	my $cur = $best->{$gene}{$db};
	$best->{$gene}{$db} = $entry if !$cur || $entry->[2] > $cur->[2] || ($entry->[2] == $cur->[2]
		&& ($entry->[1] < $cur->[1] || ($entry->[1] == $cur->[1] && $entry->[0] lt $cur->[0])));
}

# Writes the proteins in %$want into up to $n files (at least one, at most -threads),
# dealt out in turn; no files when no protein is wanted.
sub write_chunks {
	my ($name, $want, $n) = @_;
	return () unless %{$want};
	$n = $threads if $n > $threads;
	$n = 1 if $n < 1;
	my @paths = map { File::Spec->catfile($tmp, "compete.$name.$_.faa") } 0 .. $n - 1;
	my @fh;
	for my $p (@paths) {
		open my $fh, '>', $p or die "Cannot write $p: $!\n";
		push @fh, $fh;
	}
	open my $in, '<', $faa or die "Cannot read $faa: $!\n";
	my ($cur, $count) = (undef, 0);
	while (my $line = <$in>) {
		if ($line =~ /^>(\S+)/) {
			$cur = $want->{$1} ? $fh[$count++ % $n] : undef;
		}
		print {$cur} $line if $cur;
	}
	close $in;
	for my $i (0 .. $#fh) { close $fh[$i] or die "Cannot close $paths[$i]: $!\n" }
	return @paths;
}

# Runs the hmmsearch jobs, at most -threads at a time; dies if one failed.
sub run_pool {
	my (@jobs) = @_;
	my (%running, @failed);
	my $reap = sub {
		my $pid = waitpid(-1, 0);
		return if $pid <= 0;
		my $label = delete $running{$pid};
		push @failed, "$label (exit " . ($? >> 8) . ")" if defined($label) && $?;
	};
	for my $job (@jobs) {
		$reap->() while keys(%running) >= $threads;
		my $pid = fork();
		die "Cannot fork: $!\n" unless defined $pid;
		if ($pid == 0) {
			open STDOUT, '>', File::Spec->devnull();
			{ exec @cmdBase, @{$job->{args}}; }
			print STDERR "Cannot run $cmdBase[0]: $!\n";
			POSIX::_exit(127); # no END blocks: the parent owns the temporary folder
		}
		$running{$pid} = $job->{label};
	}
	$reap->() while keys %running;
	die "hmmsearch failed for " . scalar(@failed) . " search(es): @failed\n" if @failed;
}

# The rows of an hmmsearch --tblout/--domtblout table, split on blanks. hmmsearch ends
# every complete table with "# [ok]".
sub read_table {
	my ($path, $label) = @_;
	open my $fh, '<', $path or die "hmmsearch wrote no table for $label: $!\n";
	my ($done, @rows) = (0);
	while (my $line = <$fh>) {
		$done = 1 if $line =~ /^# \[ok\]/;
		next if $line =~ /^#/;
		my @f = split ' ', $line;
		push @rows, \@f if @f >= 6;
	}
	close $fh;
	die "hmmsearch table for $label is incomplete ($path)\n" unless $done;
	return @rows;
}
