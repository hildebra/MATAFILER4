use strict;
use warnings;

use File::Spec;
use File::Temp qw(tempdir);
use FindBin qw($Bin);
use IO::Compress::Gzip qw(gzip $GzipError);
use IO::Uncompress::Gunzip qw(gunzip $GunzipError);
use Test::More;

use lib File::Spec->catdir($Bin, '..');
use lib File::Spec->catdir($Bin, 'lib');
use MFTestConfig;
use Mods::StrainParts qw(
	balance_assembly_groups choose_auto_worker_count choose_tree_core_count exact_worker_parts write_split_generation write_worker_completion
	split_generation_complete clear_split_generation
	resolve_fasta_artifact append_fasta_records_atomic
	sort_fasta_by_locus resolve_distance_matrices
);
use Cwd qw(getcwd);
use File::Basename qw(basename dirname);
use File::Path qw(make_path);

is(choose_tree_core_count(3, 45), 4,
	'small accepted strain trees retain the historical four-core floor');
is(choose_tree_core_count(100, 45), 10,
	'tree cores scale with the square root of submitted samples');
is(choose_tree_core_count(401, 45), 21,
	'non-square sample counts round core guidance upward');
is(choose_tree_core_count(2_500, 45), 45,
	'sample-guided tree cores are capped by maxCores');
is(choose_tree_core_count(100, 2), 2,
	'a maxCores setting below the normal floor remains authoritative');
eval { choose_tree_core_count(-1, 45) };
like($@, qr/sample count must be a non-negative integer/,
	'invalid submitted-sample counts fail clearly');

is_deeply([choose_auto_worker_count(0, 0)], [0, 0],
	'automatic splitting keeps an empty input in the main process');
is_deeply([choose_auto_worker_count(50, 75)], [0, 100],
	'automatic splitting avoids a separate worker for at most 50 assembly groups');
is_deeply([choose_auto_worker_count(2_952, 5_313)], [30, 100],
	'automatic splitting uses roughly 100 groups per worker for typical sparse metagenome groups');
is_deeply([choose_auto_worker_count(600, 4_200)], [12, 50],
	'automatic splitting uses smaller group slices when sample-specific work is dense');
is_deeply([choose_auto_worker_count(600, 600)], [4, 150],
	'automatic splitting amortizes catalogue loading across sparse groups');

my %unbalanced_groups = (
	A_big => [map { "A$_" } 1 .. 10],
	B_small => ['B1'],
	C_big => [map { "C$_" } 1 .. 9],
	D_small => ['D1'],
);
my ($group_worker, $worker_load) =
	balance_assembly_groups(\%unbalanced_groups, 2);
is_deeply($worker_load, [11, 10],
	'sample-aware balancing uses sample count as the Phase-I work unit');
is_deeply($group_worker,
	{ A_big => 0, B_small => 1, C_big => 1, D_small => 0 },
	'largest assembly groups are assigned first to the currently lightest worker');

my %estimated_work = (
	A_big => 5,
	B_small => 12,
	C_big => 4,
	D_small => 11,
);
my ($weighted_worker, $weighted_load) =
	balance_assembly_groups(\%unbalanced_groups, 2, \%estimated_work);
is_deeply($weighted_load, [16, 16],
	'explicit Phase-I work estimates are balanced independently of sample count');
is_deeply($weighted_worker,
	{ A_big => 1, B_small => 0, C_big => 0, D_small => 1 },
	'largest estimated workloads are assigned first to the lightest worker');
eval { balance_assembly_groups(\%unbalanced_groups, 2, { A_big => 1 }) };
like($@, qr/workload must be a positive number/,
	'missing assembly-group workload estimates fail clearly');

my @round_robin_load = (0, 0);
my @sorted_groups = sort keys %unbalanced_groups;
for my $index (0 .. $#sorted_groups) {
	$round_robin_load[$index % 2] += scalar(@{$unbalanced_groups{$sorted_groups[$index]}});
}
cmp_ok(abs($worker_load->[0] - $worker_load->[1]), '<',
	abs($round_robin_load[0] - $round_robin_load[1]),
	'sample-aware assignment improves on sorted assembly-group round robin');
eval { balance_assembly_groups({ broken => 'not-an-array' }, 2) };
like($@, qr/samples must be an array reference/,
	'invalid assembly-group sample collections fail clearly');

sub write_file {
	my ($path, $contents) = @_;
	open my $fh, '>', $path or die "Cannot write $path: $!";
	print {$fh} $contents;
	close $fh or die "Cannot close $path: $!";
}

my $tmp = tempdir(CLEANUP => 1);
my $prefix = File::Spec->catfile($tmp, 'allFNAs.fna');
write_file("$prefix.0", "worker zero\n");
write_file("$prefix.2", "worker two\n");
write_file("$prefix.3", "old out-of-range worker\n");
write_file("$prefix.merge.1234", "abandoned partial merge\n");
write_file("$prefix.not-a-worker", "noise\n");

is_deeply(
	[exact_worker_parts($prefix, 3)],
	["$prefix.0", "$prefix.2"],
	'only exact in-range numeric worker suffixes are merge inputs',
);

my $manifest = File::Spec->catfile($tmp, 'mainExtr.generation');
my $stone_prefix = File::Spec->catfile($tmp, 'mainExtr');
write_split_generation($manifest, 'gen.1', 3);
write_worker_completion("$stone_prefix.0.stone", 'gen.1');
write_worker_completion("$stone_prefix.1.stone", 'gen.1');
ok(!split_generation_complete($manifest, $stone_prefix, 3),
	'a generation is incomplete while a worker completion is missing');

write_worker_completion("$stone_prefix.2.stone", 'older.gen');
ok(!split_generation_complete($manifest, $stone_prefix, 3),
	'a completion from another generation cannot complete the set');

write_worker_completion("$stone_prefix.2.stone", 'gen.1');
ok(split_generation_complete($manifest, $stone_prefix, 3),
	'all workers from the same generation complete the set');
ok(!split_generation_complete($manifest, $stone_prefix, 2),
	'a manifest made for another worker count is rejected');

write_file("$stone_prefix.not-a-worker.stone", "keep\n");
clear_split_generation($manifest, $stone_prefix);
ok(!-e $manifest && !-e "$stone_prefix.0.stone" && !-e "$stone_prefix.2.stone",
	'clearing generation state removes its manifest and numeric worker stones');
ok(-e "$stone_prefix.not-a-worker.stone",
	'clearing generation state leaves unrelated files alone');

my $plain_fasta = File::Spec->catfile($tmp, 'plain.fna');
write_file($plain_fasta, ">sample\nACGT");
is(append_fasta_records_atomic($plain_fasta, ">outgroup\nTGCA\n"), $plain_fasta,
	'plain FASTA append keeps the canonical artifact path');
open my $plain_fh, '<', $plain_fasta or die "Cannot read $plain_fasta: $!";
my $plain_contents = do { local $/; <$plain_fh> };
close $plain_fh;
is($plain_contents, ">sample\nACGT\n>outgroup\nTGCA\n",
	'plain FASTA rewrite separates and preserves existing records');

my $gzip_nominal = File::Spec->catfile($tmp, 'compressed.faa');
gzip \">sample\nMPEP\n" => "$gzip_nominal.gz"
	or die "Cannot create gzip fixture: $GzipError";
is(resolve_fasta_artifact($gzip_nominal), "$gzip_nominal.gz",
	'FASTA resolution exposes the existing compressed artifact for duplicate checks');
is(append_fasta_records_atomic($gzip_nominal, ">outgroup\nMTEST\n"), "$gzip_nominal.gz",
	'compressed FASTA append resolves and retains the gzip artifact');
ok(!-e $gzip_nominal, 'compressed append does not create a shadowing plain sidecar');
my $gzip_contents = '';
gunzip "$gzip_nominal.gz" => \$gzip_contents, MultiStream => 1
	or die "Cannot read gzip fixture: $GunzipError";
is($gzip_contents, ">sample\nMPEP\n>outgroup\nMTEST\n",
	'compressed FASTA rewrite preserves original and appended records');

my $ambiguous = File::Spec->catfile($tmp, 'ambiguous.fna');
write_file($ambiguous, ">plain\nAAAA\n");
gzip \">gzip1\nCCCC\n>gzip2\nGGGG\n" => "$ambiguous.gz"
	or die "Cannot create ambiguous gzip fixture: $GzipError";
my $sidecar_warning = '';
{
	local $SIG{__WARN__} = sub { $sidecar_warning .= shift };
	is(resolve_fasta_artifact($ambiguous), "$ambiguous.gz",
		'ambiguous FASTA sidecars choose the candidate with the most records');
}
like($sidecar_warning, qr/Ambiguous FASTA sidecars.*?using .*?\.gz with the most FASTA records/s,
	'ambiguous FASTA selection emits a recovery warning');
is(append_fasta_records_atomic($ambiguous, ">new\nTTTT\n"), "$ambiguous.gz",
	'ambiguous sidecars continue by appending to the fuller FASTA candidate');

my $unsorted_fasta = File::Spec->catfile($tmp, 'unsorted.fna');
write_file($unsorted_fasta,
	">sampleB|COG2|gene9\nCCCC\n"
	. ">sampleC|COG1|gene2\nGG\nGG\n"
	. ">sampleA|COG1|gene2\nAAAA\n"
	. ">sampleA|COG1|gene1\nTTTT\n");
is(sort_fasta_by_locus($unsorted_fasta, '|'), 4,
	'locus sorting reports its FASTA record count');
open my $sorted_fh, '<', $unsorted_fasta or die "Cannot read $unsorted_fasta: $!";
my $sorted_contents = do { local $/; <$sorted_fh> };
close $sorted_fh;
is($sorted_contents,
	">sampleA|COG1|gene1\nTTTT\n"
	. ">sampleA|COG1|gene2\nAAAA\n"
	. ">sampleC|COG1|gene2\nGG\nGG\n"
	. ">sampleB|COG2|gene9\nCCCC\n",
	'FASTA records sort by eggNOG, gene-catalogue ID, then sample without changing multiline sequences');

# Distance matrices for MG-STK's Mantel tests (-DistanceTests).
{
	my $distDir = tempdir(CLEANUP => 1);
	my $matrix = "\tP1\tP2\nP1\t0\t3.5\nP2\t3.5\t0\n";
	my $put = sub {
		my ($relative, $content) = @_;
		my $path = File::Spec->catfile($distDir, $relative);
		make_path(dirname($path));
		open my $out, '>', $path or die "Cannot write $path: $!";
		print {$out} $content;
		close $out or die "Cannot close $path: $!";
		return $path;
	};
	my $geo = $put->('geo.tsv', $matrix);
	my $soil = $put->('soil.tsv', $matrix);
	$put->('d2/geo.txt', $matrix);
	$put->('a.b.tsv', $matrix);
	$put->('a_b.tsv', $matrix);
	$put->('empty.tsv', '');

	is_deeply([resolve_distance_matrices('')], [], 'no distance matrices for an empty list');
	is_deeply([resolve_distance_matrices(undef)], [], 'no distance matrices when the option is not given');

	my $cwd = getcwd();
	chdir $distDir or die "Cannot enter $distDir: $!";
	my @resolved = eval { resolve_distance_matrices(' geo.tsv ,, soil.tsv,geo.tsv') };
	my $error = $@;
	chdir $cwd or die "Cannot return to $cwd: $!";
	is($error, '', 'relative distance-matrix paths resolve');
	is(scalar(@resolved), 2, 'blank entries and a repeated file are dropped');
	ok(!grep({ !File::Spec->file_name_is_absolute($_) } @resolved),
		'distance matrices are returned as absolute paths for the R jobs');
	is_deeply([map { basename($_) } @resolved], ['geo.tsv', 'soil.tsv'],
		'distance matrices keep their order');

	my $refused = sub {
		my ($list, $pattern, $name) = @_;
		my $ok = eval { resolve_distance_matrices($list); 1 };
		ok(!$ok && $@ =~ $pattern, $name) or diag($@ || 'no error');
	};
	$refused->(File::Spec->catfile($distDir, 'missing.tsv'),
		qr/missing\.tsv does not exist/, 'a missing distance matrix is refused');
	$refused->(File::Spec->catfile($distDir, 'empty.tsv'),
		qr/empty\.tsv is empty/, 'an empty distance matrix is refused');
	$refused->(join(',', $geo, File::Spec->catfile($distDir, 'd2', 'geo.txt')),
		qr/both be named 'geo'/, 'two matrices that differ only in folder and extension are refused');
	$refused->(join(',', map { File::Spec->catfile($distDir, $_) } qw(a.b.tsv a_b.tsv)),
		qr/both be named 'a_b'/, 'MG-STK replaces dots by underscores in matrix names');
}

done_testing();
