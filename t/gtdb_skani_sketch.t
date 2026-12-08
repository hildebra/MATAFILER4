#!/usr/bin/env perl
# taxPerMGS_gtdb.pl: GTDB-Tk sees the configured GTDBtk_DB, and every data path gets its own
# skani sketch folder (sketches made under another path crash classify_wf in GTDB-Tk 2.6.1).
use strict;
use warnings;
use FindBin qw($Bin);
use lib "$Bin/..";
use lib "$Bin/lib";
use File::Path qw(make_path);
use File::Temp qw(tempdir);
use Test::More;

my $root = "$Bin/..";
my $script = "$root/secScripts/MGS/taxPerMGS_gtdb.pl";
plan skip_all => 'bash and tar are needed'
	unless system('bash -c "command -v tar" >/dev/null 2>&1') == 0;

my $tmp = tempdir(CLEANUP => 1);

sub write_file {
	my ($path, $text) = @_;
	open my $fh, '>', $path or die "Cannot write $path: $!\n";
	print {$fh} $text;
	close $fh;
}

sub read_lines {
	my ($path) = @_;
	open my $fh, '<', $path or die "Cannot read $path: $!\n";
	chomp(my @lines = <$fh>);
	return @lines;
}

# Stand-in gtdbtk: reports a version, records the data path and sketch folder it was given,
# writes a bacterial summary.
make_path("$tmp/bin");
my $calls = "$tmp/gtdbtk.calls";
write_file("$tmp/bin/gtdbtk", <<"STANDIN");
#!/usr/bin/env perl
use strict; use warnings;
if (grep { \$_ eq '--version' } \@ARGV) { print "gtdbtk: version 2.6.1 Copyright\\n"; exit 0; }
my %arg;
for my \$i (0 .. \$#ARGV - 1) { \$arg{\$ARGV[\$i]} = \$ARGV[\$i + 1] if \$ARGV[\$i] =~ /^--/; }
open my \$log, '>>', '$calls' or die;
print {\$log} join("\\t", \$ENV{GTDBTK_DATA_PATH} // '', \$arg{'--skani_sketch_dir'} // ''), "\\n";
close \$log;
open my \$out, '>', "\$arg{'--out_dir'}/gtdbtk.bac120.summary.tsv" or die;
print {\$out} "user_genome\\tclassification\\nMGS.1\\td__Bacteria;p__Firmicutes\\n";
close \$out;
STANDIN
chmod 0755, "$tmp/bin/gtdbtk";

my $skani = "$tmp/DB/GTDBtk/Skani";
my $genomes = "$tmp/genomes";
make_path($genomes);
write_file("$genomes/MGS.1.fna", ">c1\nACGT\n");

# Two locations of the same R226 data, as before and after MATAF4 4.2.4.
my %data = (old => "$tmp/DB/gtdb/release226", new => "$tmp/DB/gtdb/r226");
for my $path (values %data) {
	make_path("$path/metadata");
	write_file("$path/metadata/metadata.txt", "VERSION_DATA=r226\n");
}

# Run the script with a config whose GTDBtk entry activates MF4gtdbtk.
my $run = 0;
sub run_gtdb {
	my ($dataPath) = @_;
	$run++;
	my $cfg = "$tmp/cfg$run.txt";
	write_file($cfg, join('', map { "$_\n" }
		"MFLRDir\t$root", "BINDir\t$root/bin", "DBDir\t$tmp/DB", "Rpath\tR",
		# the env: prologue runs these in bash; the loader wants "shell hook" in CONDA
		"CONDcmd\ttrue", "CONDA\ttrue shell hook", "CONDAbaseEnv\tbase", "Rscript\tRscript",
		"GTDBtk\t$tmp/bin/gtdbtk\tenv:MF4gtdbtk",
		"GTDBtk_DB\t$dataPath", "GTDBtk_skani\t$skani/"));
	my $runner = 'use Mods::IO_Tamoc_progs qw(setConfigFile);'
		.' my ($cfg, $log) = splice(@ARGV, 0, 2); open(STDOUT, ">", $log) or die;'
		.' open(STDERR, ">&", \*STDOUT) or die; setConfigFile($cfg); $0 = shift @ARGV;'
		.' do $0; die $@ if $@;';
	my $outD = "$tmp/out$run";
	my $status = system($^X, "-I$root", '-e', $runner, $cfg, "$tmp/run$run.log",
		$script, $genomes, 2, "$tmp/scratch$run", $outD);
	diag(join("\n", read_lines("$tmp/run$run.log"))) if $status;
	is($status, 0, "run $run finishes");
	ok(-s "$outD/GTDBTK.tax", "run $run publishes the taxonomy");
	my @calls = read_lines($calls);
	return split /\t/, $calls[-1], -1;
}

# Inside an active MF4gtdbtk the env: prologue skips activation; the configured path must
# still reach GTDB-Tk, not the one the environment holds.
local $ENV{CONDA_DEFAULT_ENV} = 'MF4gtdbtk';
local $ENV{GTDBTK_DATA_PATH} = "$tmp/conda_share_gtdbtk/db";

my ($seenOld, $sketchOld) = run_gtdb($data{old});
is($seenOld, $data{old}, 'GTDB-Tk gets the configured data path in an active MF4gtdbtk');
like($sketchOld, qr{\A\Q$skani\E/GTDB_2\.6_r226_[0-9a-f]{8}/\z},
	'sketch folder named by GTDB-Tk version, release and data path');
(my $noteOld = $sketchOld) =~ s{/\z}{.datapath};
is((read_lines($noteOld))[0], $data{old}, 'the data path is noted beside the sketch folder');
ok(!-e $sketchOld, 'nothing is put into the sketch folder itself');

my ($seenNew, $sketchNew) = run_gtdb($data{new});
is($seenNew, $data{new}, 'a moved data path reaches GTDB-Tk');
isnt($sketchNew, $sketchOld, 'a moved data path gets its own sketch folder');
like($sketchNew, qr{/GTDB_2\.6_r226_[0-9a-f]{8}/\z}, 'same version and release in its name');

my (undef, $sketchAgain) = run_gtdb($data{old});
is($sketchAgain, $sketchOld, 'the same data path reuses its sketch folder');

done_testing();
