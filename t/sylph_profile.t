use strict;
use warnings;
no warnings qw(once redefine prototype); #subroutine stubs for the extracted pipeline code
use Test::More;
use File::Temp qw(tempdir);
use File::Path qw(make_path);
use FindBin qw($Bin);
use IO::Compress::Gzip qw(gzip $GzipError);
use lib "$Bin/..", "$Bin/lib";
use Mods::ReadLibrary qw(newReadLibrary libraryPairs libraryFiles);

# -profileSylph: the per-sample job (sylph sketch, sylph profile, sylph-tax taxprof) as sylphProfiling
# writes it, and the merge of all samples (sylph-tax merge) as mergeSylphTables writes it. The jobs run
# here with stand-ins for both tools, and again with the real sylph and sylph-tax when they are on
# PATH or in MF4_SYLPH_BIN (e.g. the MF4 environment); the same results are expected from both.
plan skip_all => 'bash is not available' if system('bash', '-c', 'true') != 0;

my $root = "$Bin/..";
my $tmp = tempdir(CLEANUP => 1);
sub write_file { my ($p, $c) = @_; open my $fh, '>', $p or die "$p: $!"; print {$fh} $c; close $fh or die $!; }
sub read_file { my ($p) = @_; open my $fh, '<', $p or die "$p: $!"; local $/; my $c = <$fh>; close $fh; return $c; }
sub executable { my ($p, $c) = @_; write_file($p, $c); chmod 0755, $p; }
#two gzip members in one file, as in the BGZF read files the pipeline writes
sub write_gz {
	my ($p, $text) = @_;
	my $cut = int(length($text) / 2); $cut = index($text, "\n\@", $cut) + 1;
	my ($a, $b) = (substr($text, 0, $cut), substr($text, $cut));
	my ($za, $zb);
	gzip(\$a => \$za) or die $GzipError; gzip(\$b => \$zb) or die $GzipError;
	open my $fh, '>:raw', $p or die "$p: $!"; print {$fh} $za, $zb; close $fh or die $!;
}

our (%MFopt, %map, %progStats, %progs, @jobs, @libraries);
our ($baseOut, $curSmpl, $QSBoptHR, $logDir, $JNUM);
sub getProgPaths { my ($key, $required) = @_; return $progs{$key} if defined $progs{$key}; die "unexpected program $key\n" unless defined $required; return ''; }
sub sampleReadSet { return {} }
sub readLibrariesByScope { return [@libraries] }
sub qsubSystem {
	my ($script, $cmd, $cores, $mem, $name, $deps, undef, undef, undef, $opt) = @_;
	push @jobs, {script => $script, cmd => $cmd, cores => $cores, mem => $mem, name => $name, deps => $deps, tmpSpace => $opt->{tmpSpace}};
	return ($name, $cmd);
}
my $source = read_file("$root/MATAF4.pl");
for my $name (qw(prepSylph sylphSamplePaths sylphProfiling mergeSylphTables)) {
	my ($body) = $source =~ /(^sub \Q$name\E\b[^\n]*\{.*?^\})/ms or die "cannot find sub $name\n";
	eval $body; die "$name: $@" if $@;
}
$QSBoptHR = {tmpSpace => '15G'}; $logDir = "$tmp/log/"; $JNUM = 3;
%MFopt = (DoSylph => 1);
%map = map { $_ => {inputFileSizeMB => 4096} } qw(S1 007 S3 S4);

# ---------------- fixture: two genomes, their taxonomy, four samples ----------------
srand(11);
my @base = qw(A C G T);
sub rseq { join '', map { $base[int rand 4] } 1 .. $_[0] }
sub rc { my $s = reverse $_[0]; $s =~ tr/ACGT/TGCA/; $s }
my %genome = (A => rseq(40000), B => rseq(40000));
my %accession = (A => 'GCA_000000001.1', B => 'GCF_000000002.1');
my %species = (A => 'd__Bacteria;p__Pa;c__Ca;o__Oa;f__Fa;g__Ga;s__Ga alpha', B => 'd__Bacteria;p__Pa;c__Ca;o__Ob;f__Fb;g__Gb;s__Gb beta');
make_path("$tmp/genomes", "$tmp/reads", "$tmp/log");
my %genomeFile;
for my $g (sort keys %genome) { #named as the genomes of the GTDB databases are
	$genomeFile{$g} = "$tmp/genomes/$accession{$g}_genomic.fna";
	write_file($genomeFile{$g}, ">contig$g\n" . join("\n", unpack '(A80)*', $genome{$g}) . "\n");
}
my $taxDB = "$tmp/taxonomy.tsv.gz";
{ my $t = join '', map { "$accession{$_}\t$species{$_}\n" } sort keys %genome; gzip(\$t => $taxDB) or die $GzipError; }
#12x of 150 bp pairs, or 10x of 2 kb reads
sub pairs {
	my ($g, $tag) = @_;
	my ($r1, $r2, $q) = ('', '', 'I' x 150);
	for my $i (0 .. 1585) {
		my $f = substr($genome{$g}, $i * 25, 350);
		$r1 .= "\@$tag$i/1\n" . substr($f, 0, 150) . "\n+\n$q\n"; $r2 .= "\@$tag$i/2\n" . rc(substr($f, -150)) . "\n+\n$q\n";
	}
	return ($r1, $r2);
}
my ($a1, $a2) = pairs('A', 'a'); my ($b1, $b2) = pairs('B', 'b');
write_gz("$tmp/reads/A.1.fq.gz", $a1); write_gz("$tmp/reads/A.2.fq.gz", $a2);
write_gz("$tmp/reads/B.1.fq.gz", $b1); write_gz("$tmp/reads/B.2.fq.gz", $b2);
write_gz("$tmp/reads/A.singl.fq.gz", "\@s1\n" . substr($genome{B}, 900, 150) . "\n+\n" . ('I' x 150) . "\n\@s2\n" . rseq(150) . "\n+\n" . ('I' x 150) . "\n");
write_gz("$tmp/reads/Blong.fq.gz", join '', map { "\@l$_\n" . substr($genome{B}, $_ * 200, 2000) . "\n+\n" . ('I' x 2000) . "\n" } 0 .. 189);
write_gz("$tmp/reads/none.1.fq.gz", join '', map { "\@n$_/1\n" . rseq(150) . "\n+\n" . ('I' x 150) . "\n" } 1 .. 200);
write_gz("$tmp/reads/none.2.fq.gz", join '', map { "\@n$_/2\n" . rseq(150) . "\n+\n" . ('I' x 150) . "\n" } 1 .. 200);
sub library {
	my ($id, %files) = @_;
	return newReadLibrary(id => $id, sample => 'S', scope => 'primary', phase => 'clean', label => $id,
		technology => ($files{r1} ? 'hiSeq' : 'ONT'), is_long => ($files{r1} ? 0 : 1),
		files => {map { $_ => "$tmp/reads/$files{$_}" } keys %files});
}
my %sampleLibraries = (
	S1 => [library('l1', r1 => 'A.1.fq.gz', r2 => 'A.2.fq.gz', single => 'A.singl.fq.gz')], #pairs of genome A; a singleton of B
	'007' => [library('l1', single => 'Blong.fq.gz')],                                         #long reads of genome B
	S3 => [library('l1', r1 => 'none.1.fq.gz', r2 => 'none.2.fq.gz')],                         #reads of neither genome
	S4 => [library('l1', r1 => 'A.1.fq.gz', r2 => 'A.2.fq.gz'), library('l2', r1 => 'B.1.fq.gz', r2 => 'B.2.fq.gz')],
);

# ---------------- stand-ins ----------------
#sylph: "sketch" keeps the reads under the sample name, "profile" reports the genomes whose marker a read holds
executable("$tmp/standin_sylph", <<'SYLPH');
#!/usr/bin/env perl
use strict; use warnings;
use IO::Uncompress::Gunzip qw($GunzipError);
my $mode = shift @ARGV;
if (my $log = $ENV{SYLPH_STANDIN_LOG}) { open my $l, '>>', $log or die; print {$l} join(' ', $mode, @ARGV), "\n"; close $l; }
my (%o, @files, $cur);
for my $arg (@ARGV) { if ($arg =~ /^-([12rSdto])$/) { $cur = $1 } elsif (defined $cur) { push @{$o{$cur}}, $arg } else { push @files, $arg } }
if ($mode eq 'sketch') {
	my @in = $o{1} ? (@{$o{1}}, @{$o{2}}) : @{$o{r}};
	die "stand-in sylph sketches one sample per call\n" unless @{$o{S}} == 1 && @in == ($o{1} ? 2 : 1);
	my @reads;
	for my $f (@in) {
		my $z = IO::Uncompress::Gunzip->new($f, MultiStream => 1) or die "$f: $GunzipError";
		while (defined(my $h = <$z>)) { my $s = <$z>; <$z>; <$z>; chomp $s; push @reads, $s }
	}
	open my $out, '>', "$o{d}[0]/$o{S}[0]" . ($o{1} ? '.paired' : '') . '.sylsp' or die $!;
	print {$out} map { "$_\n" } $o{S}[0], @reads;
} elsif ($mode eq 'profile') {
	my ($db) = grep { /\.syl2?db$/ } @files; my ($sketch) = grep { /\.sylsp$/ } @files;
	open my $in, '<', $sketch or die "$sketch: $!"; chomp(my ($sample, @reads) = <$in>); close $in;
	open my $d, '<', $db or die "$db: $!"; my (@hit, $total);
	while (<$d>) {
		chomp; my ($file, $contig, $marker) = split /\t/;
		(my $rc = reverse $marker) =~ tr/ACGT/TGCA/;
		my $n = grep { index($_, $marker) >= 0 || index($_, $rc) >= 0 } @reads;
		if ($n) { push @hit, [$file, $contig, $n]; $total += $n }
	}
	open my $out, '>', $o{o}[0] or die $!;
	print {$out} join("\t", qw(Sample_file Genome_file Taxonomic_abundance Sequence_abundance Adjusted_ANI Eff_cov ANI_5-95_percentile
		Eff_lambda Lambda_5-95_percentile Median_cov Mean_cov_geq1 Containment_ind Naive_ANI kmers_reassigned Contig_name)), "\n";
	print {$out} join("\t", $sample, $_->[0], (sprintf('%.4f', 100 * $_->[2] / $total)) x 2, '99.90', '12.000', 'NA-NA', 'HIGH', 'NA-NA', 12, '12.000',
		'200/200', '99.90', 0, $_->[1]), "\n" for @hit;
} else { die "stand-in sylph: unknown mode $mode\n" }
SYLPH
#sylph-tax 1.9.2: taxprof names its output after the Sample_file column, which it reads as a number where it can,
#and writes none for a profile without genomes; merge takes the column name from the first line of each profile
executable("$tmp/standin_sylph-tax", <<'SYLPHTAX');
#!/usr/bin/env perl
use strict; use warnings;
use IO::Uncompress::Gunzip qw($GunzipError);
die "stand-in sylph-tax: --no-config expected first\n" unless (shift(@ARGV) // '') eq '--no-config';
my $mode = shift @ARGV;
if ($ENV{SYLPHTAX_STANDIN_FAIL}) { print "ERROR: Could not read sylph results file. Exiting.\n"; exit 1 }
my (%o, @files);
while (@ARGV) { my $arg = shift @ARGV; if ($arg =~ /^(-t|-o|--column)$/) { $o{$arg} = shift @ARGV } else { push @files, $arg } }
if ($mode eq 'taxprof') {
	my %lineage;
	my $z = IO::Uncompress::Gunzip->new($o{-t}, MultiStream => 1) or die "$o{-t}: $GunzipError";
	while (<$z>) { chomp; my ($acc, $lin) = split /\t/; $lineage{$acc} = "$lin;t__$acc" }
	for my $tsv (@files) {
		open my $in, '<', $tsv or die "$tsv: $!";
		chomp(my $head = <$in>); my @head = split /\t/, $head; my %col = map { $head[$_] => $_ } 0 .. $#head;
		my (%tax, %seq, $sample);
		while (<$in>) {
			chomp; my @f = split /\t/; $sample = $f[$col{Sample_file}];
			(my $acc = $f[$col{Genome_file}]) =~ s{.*/}{}; $acc =~ s/_genomic.*//;
			my $clade = '';
			for my $level (split /;/, $lineage{$acc} // "NO_TAXONOMY;t__$acc") {
				$clade .= ($clade eq '' ? '' : '|') . $level;
				$tax{$clade} += $f[$col{Taxonomic_abundance}]; $seq{$clade} += $f[$col{Sequence_abundance}];
			}
		}
		next unless defined $sample;
		$sample += 0 if $sample =~ /^\d+$/;
		my $out = "$o{-o}$sample.sylphmpa";
		if (-e $out) { print "ERROR! A .sylphmpa file exists with the sample name ($sample)\n"; exit 1 }
		open my $w, '>', $out or die "$out: $!";
		print {$w} "#SampleID\t$sample\tTaxonomies_used:['$o{-t}']\n",
			"clade_name\trelative_abundance\tsequence_abundance\tANI (if strain-level)\tCoverage (if strain-level)\n";
		print {$w} "$_\t$tax{$_}\t$seq{$_}\tNA\tNA\n" for sort { ($a =~ tr/|//) <=> ($b =~ tr/|//) || $a cmp $b } keys %tax;
	}
} elsif ($mode eq 'merge') {
	my $column = {relative_abundance => 1, sequence_abundance => 2}->{$o{'--column'}} // die "stand-in: column\n";
	my (@samples, %value);
	for my $file (@files) {
		open my $in, '<', $file or die "$file: $!";
		my $sample = (split /\t/, scalar <$in>)[1]; push @samples, $sample; <$in>;
		while (<$in>) { chomp; my @f = split /\t/; $value{$f[0]}{$sample} = $f[$column] }
	}
	open my $w, '>', $o{-o} or die "$o{-o}: $!";
	print {$w} join("\t", 'clade_name', @samples), "\n";
	for my $clade (sort keys %value) { print {$w} join("\t", $clade, map { $value{$clade}{$_} // '0.0' } @samples), "\n" }
} else { die "stand-in sylph-tax: unknown mode $mode\n" }
SYLPHTAX

sub find_tool {
	my ($name) = @_;
	for my $dir (grep { defined && length } $ENV{MF4_SYLPH_BIN}, split /:/, $ENV{PATH} // '') {
		return "$dir/$name" if -f "$dir/$name" && -x _;
	}
	return;
}

#submits and runs the profiling job of one sample
sub profile_sample {
	my ($smp) = @_;
	$curSmpl = $smp; @libraries = @{$sampleLibraries{$smp}}; @jobs = ();
	my $name = main::sylphProfiling("$tmp/node/$smp/sylph/", $smp, 2, 'cleanJob');
	my $job = $jobs[0] or return;
	write_file("$tmp/job.sh", "set -eo pipefail\n$job->{cmd}");
	my $log = `bash $tmp/job.sh 2>&1`;
	return ($? >> 8, $log, $job, $name);
}
sub table {
	my ($path, $comment) = @_;
	my @lines = grep { !/^#/ } split /\n/, read_file($path);
	my @head = split /\t/, shift @lines;
	return (\@head, {map { my @f = split /\t/; ($f[0] => {map { $head[$_] => $f[$_] } 1 .. $#f}) } @lines});
}
my %clade = map { my $g = $_; (my $c = $species{$g}) =~ s/;/|/g; ($g => $c) } keys %species;

#the four samples through profiling and merge, with the given sylph and sylph-tax
sub run_tools {
	my ($label, $sylph, $sylphTax, $db) = @_;
	%progs = (sylph => $sylph, sylphTax => $sylphTax, sylph_DB => $db, sylph_taxDB => $taxDB);
	$baseOut = "$tmp/$label/out/"; make_path("$baseOut/LOGandSUB");
	my $dir = "${baseOut}pseudoGC/Phylo/sylph/";
	%progStats = (sylphFailCnts => 0, sylphComplCnts => 0);

	my ($rc, $log, $job, $name) = profile_sample('S1');
	is($rc, 0, "$label: the job of a paired-end sample runs") or diag($log);
	is($name, 'syl3', 'the job name is returned for the dependencies of later jobs');
	is($job->{deps}, 'cleanJob', 'the job waits for the read cleaning');
	is($job->{cores}, 2, 'and gets the cores it is told to use');
	ok(-e "$dir/S1.sylph.sto", 'completion marker');
	my ($head, $genomes) = table("$dir/S1.sylph.tsv");
	is_deeply([sort keys %{$genomes}], ['S1'], 'the genome profile is written under the sample name, not the read file name');
	like($genomes->{S1}{Genome_file}, qr/\Q$accession{A}\E_genomic\.fna$/, 'the genome the pairs come from is found');
	unlike(read_file("$dir/S1.sylph.tsv"), qr/\Q$accession{B}\E/, 'the singletons of a paired library are not profiled');
	like(read_file("$dir/S1.sylphmpa"), qr/\A#SampleID\tS1\t/, 'the taxonomic profile names the sample');
	my (undef, $taxa) = table("$dir/S1.sylphmpa");
	cmp_ok($taxa->{$clade{A}}{relative_abundance}, '>', 99.9, 'the species has all of the abundance');
	ok(exists $taxa->{"$clade{A}|t__$accession{A}"}, 'the genome is listed below its species');
	ok(exists $taxa->{'d__Bacteria'}, 'every rank has its row');
	ok(!-e "$tmp/node/S1/sylph", 'the node directory is removed');

	@jobs = ();
	main::sylphProfiling("$tmp/node/S1/sylph/", 'S1', 2, '');
	is(scalar @jobs, 0, 'a profiled sample is not submitted again');

	($rc, $log) = profile_sample('007');
	is($rc, 0, "$label: long reads of a sample with a number as name") or diag($log);
	like(read_file("$dir/007.sylphmpa"), qr/\A#SampleID\t007\t/, 'the taxonomic profile keeps the sample name');
	(undef, $taxa) = table("$dir/007.sylphmpa");
	cmp_ok($taxa->{$clade{B}}{relative_abundance} // 0, '>', 99.9, 'and the species of the long reads');
	ok(!-e "$dir/7.sylphmpa", 'no profile under the name sylph-tax derives from the number');

	($rc, $log) = profile_sample('S3');
	is($rc, 0, "$label: a sample without detected genomes completes") or diag($log);
	ok(-e "$dir/S3.sylph.sto", 'with its marker');
	is(read_file("$dir/S3.sylphmpa"), "#SampleID\tS3\tTaxonomies_used:$taxDB\n"
		. "clade_name\trelative_abundance\tsequence_abundance\tANI (if strain-level)\tCoverage (if strain-level)\n",
		'and a taxonomic profile holding the header alone');

	($rc, $log, $job) = profile_sample('S4');
	is($rc, 0, "$label: a sample with two libraries") or diag($log);
	(undef, $taxa) = table("$dir/S4.sylphmpa");
	cmp_ok($taxa->{$clade{A}}{relative_abundance} // 0, '>', 20, 'the species of the first library');
	cmp_ok($taxa->{$clade{B}}{relative_abundance} // 0, '>', 20, 'and of the second are in one profile');
	is($job->{tmpSpace}, '11G', 'joined libraries are counted in the node storage request');
	is($QSBoptHR->{tmpSpace}, '15G', 'which is then set back');

	#merge: only once every sample has its profile
	%progStats = (sylphFailCnts => 1, sylphComplCnts => 3); @jobs = ();
	{ open my $o, '>', \my $out or die; local *STDOUT = $o; main::mergeSylphTables(); }
	is(scalar @jobs, 0, "$label: no merge while a sample lacks its profile");
	%progStats = (sylphFailCnts => 0, sylphComplCnts => 4);
	{ open my $o, '>', \my $out or die; local *STDOUT = $o; main::mergeSylphTables(); }
	is(scalar @jobs, 1, 'one merge job when all samples are profiled');
	write_file("$tmp/merge.sh", "set -eo pipefail\n$jobs[0]{cmd}");
	$log = `bash $tmp/merge.sh 2>&1`;
	is($? >> 8, 0, 'the merge job runs') or diag($log);
	my $merged = "${baseOut}pseudoGC/Phylo/sylph.taxonomic_abundance.tsv";
	($head, $taxa) = table($merged);
	is_deeply([sort @{$head}[1 .. $#{$head}]], [qw(007 S1 S3 S4)], 'the merged table has a column per sample, also for the one without genomes');
	cmp_ok($taxa->{$clade{A}}{S1}, '>', 99.9, 'species abundances per sample');
	cmp_ok($taxa->{$clade{A}}{'007'}, '==', 0, 'zero where a species is absent');
	cmp_ok($taxa->{$clade{B}}{'007'}, '>', 99.9, 'the long-read sample under its own name');
	cmp_ok($taxa->{$clade{A}}{S3}, '==', 0, 'zeros for the sample without genomes');
	ok(-s "${baseOut}pseudoGC/Phylo/sylph.sequence_abundance.tsv", 'a second table holds the sequence abundances');
	@jobs = ();
	{ open my $o, '>', \my $out or die; local *STDOUT = $o; main::mergeSylphTables(); }
	is(scalar @jobs, 0, 'a merge of the same samples is not repeated');
	%progStats = (sylphFailCnts => 0, sylphComplCnts => 5);
	{ open my $o, '>', \my $out or die; local *STDOUT = $o; main::mergeSylphTables(); }
	is(scalar @jobs, 1, 'a further sample starts a new merge');
}

subtest 'stand-in tools' => sub {
	my $db = "$tmp/standin.syl2db";
	write_file($db, join '', map { "$genomeFile{$_}\tcontig$_\t" . substr($genome{$_}, 1000, 31) . "\n" } sort keys %genome);
	local $ENV{SYLPH_STANDIN_LOG} = "$tmp/sylph.calls";
	run_tools('standin', "$tmp/standin_sylph", "$tmp/standin_sylph-tax", $db);

	#the command lines, as the sylph documentation gives them
	my @calls = split /\n/, read_file("$tmp/sylph.calls");
	my $node = "$tmp/node";
	is($calls[0], "sketch -1 $tmp/reads/A.1.fq.gz -2 $tmp/reads/A.2.fq.gz -S S1 -d $node/S1/sylph -t 2", 'pairs: sylph sketch -1 -2, named with -S');
	is($calls[1], "profile $db $node/S1/sylph/S1.paired.sylsp -t 2 -o $node/S1/sylph/S1.sylph.tsv", 'then sylph profile <database> <sketch>');
	is($calls[2], "sketch -r $tmp/reads/Blong.fq.gz -S 007 -d $node/007/sylph -t 2", 'single-end and long reads: sylph sketch -r');
	like($calls[3], qr{^profile \Q$db\E \Q$node\E/007/sylph/007\.sylsp }, 'whose sketch has no .paired in its name');
	is($calls[6], "sketch -1 $node/S4/sylph/reads.1.fq.gz -2 $node/S4/sylph/reads.2.fq.gz -S S4 -d $node/S4/sylph -t 2",
		'several libraries are joined to one pair of files, so that sylph sees one sample');

	#a failing sylph-tax: no marker, nothing published
	$baseOut = "$tmp/fail/out/";
	local $ENV{SYLPHTAX_STANDIN_FAIL} = 1;
	my ($rc) = profile_sample('S1');
	isnt($rc, 0, 'the job fails when sylph-tax fails');
	ok(!-e "${baseOut}pseudoGC/Phylo/sylph/S1.sylph.sto", 'and leaves no completion marker');
	ok(!-e "${baseOut}pseudoGC/Phylo/sylph/S1.sylphmpa", 'nor a taxonomic profile');
};

subtest 'memory request and startup check' => sub {
	$baseOut = "$tmp/mem/out/"; $curSmpl = 'S1'; @libraries = @{$sampleLibraries{S1}};
	for my $case (['gtdb.syl2db', 20, '16G', 'a two-stage database of 20 GB: 16 GB'], ['gtdb.syldb', 24, '36G', 'a .syldb is held in memory: 24 GB on disk, 36 GB'],
			['small.syldb', 1, '16G', 'at least 16 GB']) {
		my ($file, $gb, $mem, $what) = @{$case};
		open my $h, '>', "$tmp/$file" or die $!; truncate($h, $gb * 1024**3) or die $!; close $h;
		%progs = (sylph => 'sylph', sylphTax => 'sylph-tax', sylph_DB => "$tmp/$file", sylph_taxDB => $taxDB);
		@jobs = ();
		main::sylphProfiling("$tmp/node/mem", 'S1', 4, '');
		is($jobs[0]{mem}, $mem, $what);
		is($jobs[0]{tmpSpace}, '15G', 'one library: the default node storage') if $gb == 1;
		unlink "$tmp/$file";
	}
	write_file("$tmp/db.syl2db", "x\n");
	%progs = (sylph_DB => "$tmp/db.syl2db", sylph_taxDB => $taxDB);
	ok(eval { main::prepSylph(); 1 }, 'database and taxonomy present: the run starts') or diag($@);
	%progs = (sylph_DB => "$tmp/db.syl2db", sylph_taxDB => "$tmp/no_such_taxonomy.tsv.gz");
	ok(!eval { main::prepSylph(); 1 }, 'a missing taxonomy file stops the run before any job');
	like($@, qr/sylph_taxDB .*no_such_taxonomy\.tsv\.gz, which does not exist.*installer\.sh/s, 'naming the config key, the file and the installer');
	%progs = (sylph_DB => '', sylph_taxDB => $taxDB);
	ok(!eval { main::prepSylph(); 1 } && $@ =~ /sylph_DB .* is not set/s, 'as does a database that is not configured');
	local $MFopt{DoSylph} = 0;
	ok(eval { main::prepSylph(); 1 }, 'without -profileSylph nothing is checked');
	@jobs = ();
	main::sylphProfiling("$tmp/node/off", 'S1', 4, '');
	is(scalar @jobs, 0, 'and no job is submitted');
};

subtest 'sylph and sylph-tax as installed' => sub {
	my ($sylph, $sylphTax) = (find_tool('sylph'), find_tool('sylph-tax'));
	plan skip_all => 'sylph and sylph-tax are not installed (activate MF4 or set MF4_SYLPH_BIN)' unless $sylph && $sylphTax;
	make_path("$tmp/real");
	my $log = `$sylph sketch -g $genomeFile{A} $genomeFile{B} -o $tmp/real/genomes -t 2 2>&1`;
	ok(-s "$tmp/real/genomes.syldb", 'a database of the two genomes is built') or diag($log);
	run_tools('real', $sylph, $sylphTax, "$tmp/real/genomes.syldb");
};

done_testing();
