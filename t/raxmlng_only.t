use strict;
use warnings;
no warnings 'once';
use FindBin qw($Bin);
use lib "$Bin/..", "$Bin/lib";
use MFTestConfig;
use File::Path qw(make_path);
use File::Basename qw(dirname);
use File::Temp qw(tempdir);
use File::Spec;
use JSON::PP qw(decode_json);
use Test::More;
use Mods::phyloTools qw(MSA runRaxMLng epaNgPlacementCmd getTreeLeafs);

# RAxML-NG is the only RAxML (RAxML 8 was removed), EPA-ng does what "raxml -f v" did, and MSAProbs
# (aligner 0) is gone. The tools are stand-ins that accept only the options the real programs have
# (RAxML-NG 2.0, EPA-ng 0.3.8), record their calls and write the files the real programs write.

my $root = File::Spec->rel2abs("$Bin/..");
my $tmp = tempdir('raxmlng-only-XXXXXX', TMPDIR => 1, CLEANUP => 1);
sub put {
	my ($path, $text) = @_;
	make_path(dirname($path));
	open my $out, '>', $path or die "$path: $!";
	print {$out} $text or die $!;
	close $out or die $!;
}
sub slurp { open my $in, '<', $_[0] or die "$! $_[0]"; local $/; my $text = <$in>; return $text // ''; }
sub sq { my $s = shift; $s =~ s/'/'"'"'/g; return "'$s'"; }
sub run {
	my ($log, @cmd) = @_;
	my $pid = fork(); die $! unless defined $pid;
	if (!$pid) {
		open STDOUT, '>', $log or die $!;
		open STDERR, '>', "$log.err" or die $!;
		exec @cmd; die "Cannot execute $cmd[0]: $!";
	}
	waitpid($pid, 0); return $?;
}
#runs a wrapper function without its progress lines in the TAP stream
sub quiet {
	my ($code) = @_;
	open my $capture, '>', \my $buffer or die $!;
	my $previous = select($capture);
	my @result = eval { $code->() };
	my $error = $@;
	select($previous);
	die $error if $error;
	return @result;
}
#the recorded calls of a stand-in: one array of arguments per call
sub calls {
	my ($file) = @_;
	return () unless -e $file;
	return map { [split /\t/] } grep { length } split /\n/, slurp($file);
}
sub optionValue {
	my ($call, $option) = @_;
	for my $i (0 .. $#{$call} - 1) { return $call->[$i + 1] if $call->[$i] eq $option; }
	return undef;
}
sub hasOption { my ($call, $option) = @_; return scalar grep { $_ eq $option } @{$call}; }
sub filesLike {
	my ($dir, $pattern) = @_;
	opendir(my $handle, $dir) or die "$dir: $!";
	my @found = sort grep { $_ =~ $pattern } readdir($handle);
	closedir $handle;
	return @found;
}

my $fakeRaxmlNg = "$tmp/tools/raxml-ng.pl";
put($fakeRaxmlNg, <<'FAKE');
use strict; use warnings;
my %takesValue = map { $_ => 1 } qw(--msa --model --prefix --threads --outgroup --bs-trees --site-repeats --tree --seed);
my %isFlag = map { $_ => 1 } qw(--all --evaluate --search --force --redo);
my %opt;
my @args = @ARGV;
while (@args) {
	my $arg = shift @args;
	if ($takesValue{$arg}) {
		die "raxml-ng stand-in: $arg needs a value\n" unless @args;
		$opt{$arg} = shift @args;
	} elsif ($isFlag{$arg}) {
		$opt{$arg} = 1;
	} else {
		die "raxml-ng stand-in: unknown option $arg\n";
	}
}
if ($ENV{RAXNG_CALLS}) {
	open my $calls, '>>', $ENV{RAXNG_CALLS} or die $!;
	print {$calls} join("\t", @ARGV), "\n";
	close $calls;
}
for my $need (qw(--msa --model --prefix --threads)) {
	die "raxml-ng stand-in: $need is required\n" unless defined $opt{$need};
}
die "raxml-ng stand-in: bad --threads $opt{'--threads'}\n" unless $opt{'--threads'} =~ /^(?:\d+|auto\{\d+\})\z/;
my $prefix = $opt{'--prefix'};
die "raxml-ng stand-in: result files with prefix $prefix exist, use --redo\n"
	if !$opt{'--redo'} && -e "$prefix.raxml.bestTree";
open my $msa, '<', $opt{'--msa'} or die "raxml-ng stand-in: cannot read $opt{'--msa'}: $!\n";
my @names;
while (<$msa>) { push @names, $1 if /^>(\S+)/; }
die "raxml-ng stand-in: fewer than 4 sequences\n" if @names < 4;
sub out {
	my ($suffix, $text) = @_;
	open my $o, '>', "$prefix.raxml.$suffix" or die "raxml-ng stand-in: $prefix.raxml.$suffix: $!\n";
	print {$o} $text;
	close $o;
}
my $mode = $ENV{RAXNG_TEST_MODE} // '';
out('log', "RAxML-NG stand-in\n");
my $star = '(' . join(',', map { "$_:0.1" } @names) . ");\n";
if ($mode eq 'fail') { out('startTree', $star); exit 3; }
if ($opt{'--evaluate'}) {
	die "raxml-ng stand-in: --evaluate needs --tree\n" unless defined $opt{'--tree'} && -s $opt{'--tree'};
	out('bestModel', $opt{'--model'}."{fitted}, noname = 1-8\n");
	out('bestTree', $star);
	exit 0;
}
out('startTree', $star);
out('mlTrees', $star);
out('rba', "binary\n");
out('bestModel', "$opt{'--model'}, noname = 1-8\n");
out('bestTree', $star);
if ($opt{'--all'}) {
	die "raxml-ng stand-in: --all needs --bs-trees N\n" unless ($opt{'--bs-trees'} // '') =~ /^\d+\z/;
	out('bootstraps', $star x $opt{'--bs-trees'});
	my @rest = @names;
	my ($first, $second) = splice(@rest, 0, 2);
	out('support', "(($first:0.1,$second:0.1)87:0.1," . join(',', map { "$_:0.1" } @rest) . ");\n")
		unless $mode eq 'nosupport';
} elsif (defined $opt{'--bs-trees'}) {
	die "raxml-ng stand-in: --bs-trees without --all\n";
}
FAKE

my $fakeEpaNg = "$tmp/tools/epa-ng.pl";
put($fakeEpaNg, <<'FAKE');
use strict; use warnings;
if ($ENV{EPA_CALLS}) {
	open my $calls, '>>', $ENV{EPA_CALLS} or die $!;
	print {$calls} join("\t", @ARGV), "\n";
	close $calls;
}
my (%opt, @split);
my @args = @ARGV;
while (@args) {
	my $arg = shift @args;
	if ($arg eq '--split') {
		push @split, shift @args while @args && $args[0] !~ /^--/;
	} elsif ($arg eq '--redo') {
		$opt{redo} = 1;
	} elsif ($arg =~ /^--(ref-msa|tree|query|outdir|model|threads)\z/) {
		die "epa-ng stand-in: $arg needs a value\n" unless @args;
		$opt{$1} = shift @args;
	} else {
		die "epa-ng stand-in: unknown option $arg\n";
	}
}
sub readAlignment {
	my ($file) = @_;
	open my $in, '<', $file or die "epa-ng stand-in: cannot read $file: $!\n";
	my (@names, %seq, $name);
	while (my $line = <$in>) {
		chomp $line;
		if ($line =~ /^>(\S+)/) { $name = $1; push @names, $name; $seq{$name} = ''; }
		elsif (defined $name) { $seq{$name} .= $line; }
	}
	return (\@names, \%seq);
}
sub writeAlignment {
	my ($file, $names, $seq) = @_;
	open my $out, '>', $file or die "epa-ng stand-in: $file: $!\n";
	print {$out} ">$_\n$seq->{$_}\n" for @{$names};
	close $out;
}
die "epa-ng stand-in: --outdir must be an existing directory\n"
	unless defined $opt{outdir} && -d $opt{outdir};
if (@split) {
	die "epa-ng stand-in: --split takes the reference and the combined alignment\n" unless @split == 2;
	my ($refNames) = readAlignment($split[0]);
	my ($names, $seq) = readAlignment($split[1]);
	my %isRef = map { $_ => 1 } @{$refNames};
	for my $ref (@{$refNames}) {
		die "epa-ng stand-in: reference $ref is missing from the combined alignment\n" unless exists $seq->{$ref};
	}
	writeAlignment("$opt{outdir}/reference.fasta", [grep { $isRef{$_} } @{$names}], $seq);
	writeAlignment("$opt{outdir}/query.fasta", [grep { !$isRef{$_} } @{$names}], $seq);
	exit 0;
}
for my $need (qw(ref-msa tree query model threads)) {
	die "epa-ng stand-in: --$need is required\n" unless defined $opt{$need};
}
for my $file (qw(ref-msa tree query model)) {
	die "epa-ng stand-in: --$file $opt{$file} is missing or empty\n" unless -s $opt{$file};
}
die "epa-ng stand-in: $opt{outdir}/epa_info.log exists, use --redo\n"
	if -e "$opt{outdir}/epa_info.log" && !$opt{redo};
my ($refNames, $refSeq) = readAlignment($opt{'ref-msa'});
my ($queryNames, $querySeq) = readAlignment($opt{query});
my %width = map { length($_) => 1 } (values %{$refSeq}, values %{$querySeq});
die "epa-ng stand-in: reference and query alignments differ in width\n" unless keys(%width) == 1;
open my $log, '>', "$opt{outdir}/epa_info.log" or die $!;
print {$log} "EPA-ng stand-in\n";
close $log;
exit 4 if ($ENV{EPA_TEST_MODE} // '') eq 'fail';
open my $model, '<', $opt{model} or die $!;
my $modelLine = <$model>; chomp $modelLine;
close $model;
my $edge = 0;
my $tree = '(' . join(',', map { "$_:0.1{" . $edge++ . "}" } @{$refNames}) . ');';
open my $jplace, '>', "$opt{outdir}/epa_result.jplace" or die $!;
print {$jplace} '{"tree":"' . $tree . '","placements":['
	. join(',', map { '{"p":[[0,-10,1,0.05,0.01]],"n":["' . $_ . '"]}' } @{$queryNames})
	. '],"metadata":{"model":"' . $modelLine . '","width":' . (keys %width)[0] . '}}' . "\n";
close $jplace;
FAKE

my $fakeModelTest = "$tmp/tools/modeltest-ng.pl";
put($fakeModelTest, <<'FAKE');
use strict; use warnings;
if ($ENV{MODELTEST_CALLS}) {
	open my $calls, '>>', $ENV{MODELTEST_CALLS} or die $!;
	print {$calls} join("\t", @ARGV), "\n";
	close $calls;
}
print "Commands:\n  > phyml  -i in.fna -m 010232 -f m -v e -a e -c 4 -o tlr\n";
print "  > raxml-ng --msa in.fna --model TIM2+I+G4\n  > iqtree -s in.fna -m TIM2+I+G4\n";
FAKE

my %tool = (
	raxmlng   => "$^X ".sq($fakeRaxmlNg),
	'epa-ng'  => "$^X ".sq($fakeEpaNg),
	modeltest => "$^X ".sq($fakeModelTest),
);
my $lookup = sub {
	my ($key) = @_;
	die "unexpected tool lookup: $key\n" unless exists $tool{$key};
	return $tool{$key};
};
my $nt = "$tmp/nt alignment.fna";
put($nt, join('', map { ">$_\n".('ACGT' x 10)."\n" } qw(A B C D E)));

subtest 'runRaxMLng publishes the best tree, or the bootstrap-support tree, and keeps the model' => sub {
	no warnings 'redefine';
	local *Mods::phyloTools::getProgPaths = $lookup;
	local $ENV{RAXNG_CALLS} = "$tmp/raxng.calls";
	local $ENV{MODELTEST_CALLS} = "$tmp/modeltest.calls";
	my $dir = "$tmp/tree dir with 'quote";
	make_path($dir);

	my $tree = "$dir/RXng_allsites.nwk";
	quiet(sub { runRaxMLng({inMSA => $nt, RAXNGtreeout => $tree, ncore => 3, outgr => 'A',
		bootStrap => 0, useAA => 0, autoModel => 0, cont => 0}) });
	my ($call) = calls($ENV{RAXNG_CALLS});
	is_deeply([sort keys %{getTreeLeafs($tree)}], [qw(A B C D E)], 'the best ML tree is published at the requested path');
	unlike(slurp($tree), qr/\)\d/, 'a tree without bootstraps carries no support values');
	is(optionValue($call, '--model'), 'GTR+G4+I', 'nucleotide default model');
	is(optionValue($call, '--msa'), $nt, 'the alignment path survives as one argument');
	is(optionValue($call, '--outgroup'), 'A', 'the outgroup is passed');
	is(optionValue($call, '--threads'), 3, 'the core count is passed');
	ok(hasOption($call, '--redo'), 'a fresh run overwrites earlier RAxML-NG files');
	ok(!hasOption($call, '--all') && !hasOption($call, '--bs-trees'), 'no bootstrap run unless requested');
	like(slurp("$dir/RXng_allsites.bestModel"), qr/^GTR\+G4\+I/, 'the fitted model file is kept beside the tree for EPA-ng');
	ok(-s "$dir/RXng_allsites.log", 'the RAxML-NG log is kept');
	is_deeply([filesLike($dir, qr/\.raxml\./)], [], 'transient RAxML-NG files are removed');

	unlink $ENV{RAXNG_CALLS};
	my $bsTree = "$dir/RXng_allsites_BS100.nwk";
	quiet(sub { runRaxMLng({inMSA => $nt, RAXNGtreeout => $bsTree, ncore => 2, outgr => '',
		bootStrap => 100, useAA => 1, autoModel => 0, cont => 1}) });
	($call) = calls($ENV{RAXNG_CALLS});
	ok(hasOption($call, '--all'), 'bootstraps run as ML search plus bootstrapping');
	is(optionValue($call, '--bs-trees'), 100, 'the replicate count is passed');
	is(optionValue($call, '--model'), 'LG+I+G', 'protein default model');
	ok(!hasOption($call, '--outgroup'), 'no outgroup option without an outgroup');
	ok(!hasOption($call, '--redo'), 'a continued run lets RAxML-NG resume its checkpoint');
	like(slurp($bsTree), qr/\)87:/, 'the published tree is the one with bootstrap support');
	is_deeply([sort keys %{getTreeLeafs($bsTree)}], [qw(A B C D E)], 'the support tree holds every taxon');
	is_deeply([filesLike($dir, qr/\.raxml\./)], [], 'bootstrap replicates and other transient files are removed');

	unlink $ENV{RAXNG_CALLS};
	my $autoTree = "$dir/RXng_auto.nwk";
	quiet(sub { runRaxMLng({inMSA => $nt, RAXNGtreeout => $autoTree, ncore => 2, outgr => '',
		bootStrap => 0, useAA => 0, autoModel => 1, cont => 0}) });
	($call) = calls($ENV{RAXNG_CALLS});
	my ($modelTestCall) = calls($ENV{MODELTEST_CALLS});
	is(optionValue($call, '--model'), 'TIM2+I+G4', 'the ModelTest-NG choice becomes the RAxML-NG model');
	is(optionValue($modelTestCall, '-d'), 'nt', 'ModelTest-NG is told the data type');
	is(optionValue($modelTestCall, '-i'), $nt, 'ModelTest-NG reads the alignment');
	ok(-s $autoTree, 'the tree of the selected model is published');

	for my $case (['fail', 0], ['nosupport', 20]) {
		my ($mode, $bootstraps) = @{$case};
		local $ENV{RAXNG_TEST_MODE} = $mode;
		my $failed = "$dir/RXng_$mode.nwk";
		my $ok = eval { quiet(sub { runRaxMLng({inMSA => $nt, RAXNGtreeout => $failed, ncore => 2,
			outgr => '', bootStrap => $bootstraps, useAA => 0, autoModel => 0, cont => 0}) }); 1 };
		ok(!$ok, "RAxML-NG run in mode '$mode' is reported as failed");
		ok(!-e $failed, "no tree is published for mode '$mode'");
	}
};

subtest 'epaNgPlacementCmd places the queries of a combined alignment on the reference tree' => sub {
	no warnings 'redefine';
	local *Mods::phyloTools::getProgPaths = $lookup;
	local $ENV{RAXNG_CALLS} = "$tmp/epa.raxng.calls";
	local $ENV{EPA_CALLS} = "$tmp/epa.calls";
	my $db = "$tmp/refdb"; my $work = "$tmp/placement/work"; my $out = "$tmp/placement/out";
	make_path($out);
	my $refMSA = "$db/outMSA.faa"; my $refTree = "$db/IQtree_fast_allsites.treefile";
	put($refMSA, join('', map { ">$_\nMKVLAAGG\n" } qw(R1 R2 R3 R4)));
	put($refTree, "(R1:0.1,R2:0.1,(R3:0.1,R4:0.1):0.1);\n");
	#the profile alignment of reads to the reference: two more columns than the reference alone
	my $combined = "$tmp/placement/dom.msa.faa";
	put($combined, join('', map { ">$_\nMKV-LAAG-G\n" } qw(R1 R2 R3 R4)).">Q1\nMKVILAAGSG\n>Q2\nMKV-LAAGSG\n");
	my $jplace = "$out/dom_place.jplace";
	my %arguments = (refMSA => $refMSA, refTree => $refTree, combinedMSA => $combined,
		workDir => $work, jplace => $jplace, model => 'LG+G4', threads => 4);
	my $cmd = epaNgPlacementCmd(%arguments);
	is(system('bash', '-e', '-c', $cmd), 0, 'the generated job lines run');
	my $result = decode_json(slurp($jplace));
	is_deeply([sort map { @{$_->{n}} } @{$result->{placements}}], [qw(Q1 Q2)],
		'the placement file holds the queries and none of the references');
	is($result->{metadata}{width}, 10, 'references and queries were placed at the width of the combined alignment');
	like($result->{metadata}{model}, qr/^LG\+G4\{fitted\}/, 'EPA-ng got the model RAxML-NG fitted on the reference');
	my ($evaluate) = calls($ENV{RAXNG_CALLS});
	ok(hasOption($evaluate, '--evaluate'), 'the model is fitted with raxml-ng --evaluate');
	is(optionValue($evaluate, '--msa'), $refMSA, 'on the reference alignment');
	is(optionValue($evaluate, '--tree'), $refTree, 'and the reference tree');
	is(optionValue($evaluate, '--threads'), 'auto{4}', 'with a thread count RAxML-NG may lower');
	my ($split, $place) = calls($ENV{EPA_CALLS});
	is_deeply([@{$split}[0 .. 2]], ['--split', $refMSA, $combined], 'the combined alignment is split by the reference names');
	is(optionValue($place, '--tree'), $refTree, 'placement uses the unchanged reference tree');
	is(optionValue($place, '--threads'), 4, 'placement uses the requested threads');
	ok(!-e "$work/epa_result.jplace", 'the result was moved out of the work directory');

	unlink $jplace;
	is(system('bash', '-e', '-c', $cmd), 0, 'a rerun over the same work directory succeeds');
	ok(-s $jplace, 'and publishes the placement again');

	unlink $jplace;
	{
		local $ENV{EPA_TEST_MODE} = 'fail';
		isnt(system('bash', '-c', "( $cmd ) 2>/dev/null"), 0, 'a failed placement fails the job lines, also without set -e');
		ok(!-e $jplace, 'and publishes no placement file');
	}
	put($combined, join('', map { ">$_\nMKV-LAAG-G\n" } qw(R1 R2 R3)).">Q1\nMKVILAAGSG\n");
	isnt(system('bash', '-e', '-c', "( $cmd ) 2>/dev/null"), 0,
		'a reference sequence missing from the combined alignment stops the job');
	ok(!-e $jplace, 'without a placement file');

	my $ok = eval { epaNgPlacementCmd(%arguments, model => ''); 1 };
	ok(!$ok && $@ =~ /missing model/, 'the model must be given: EPA-ng fits none itself');
};

subtest 'aligner 0 (MSAProbs) is rejected with the list of the remaining aligners' => sub {
	no warnings 'redefine';
	local *Mods::phyloTools::getProgPaths = sub { return 'aligner'; };
	my $ok = eval { MSA($nt, "$tmp/aligned.fna", 2, 0, 5); 1 };
	ok(!$ok, 'MSA() no longer builds an MSAProbs command');
	like($@, qr/1 \(Clustal Omega\), 2 \(MAFFT\), 4 \(MUSCLE5\) or 5 \(FAMSA2\)/, 'the error lists the aligners');
};

my $config = "$tmp/config.txt";
put($config, slurp("$Bin/MATAFILERcfg.txt")."\nraxmlng\t$^X ".sq($fakeRaxmlNg)."\n");
my $wrapper = "$tmp/run-script.pl";
put($wrapper, 'use Mods::IO_Tamoc_progs qw(setConfigFile); setConfigFile(shift @ARGV); my $s = shift @ARGV; do $s; die $@ if $@;');
my $buildTree = "$root/secScripts/phylo/buildTree5.pl";
my $input = "$tmp/single.fna";
put($input, join('', map { ">$_\n".('ACGT' x 30)."\n" } qw(A B C D)));
sub buildTreeCmd {
	my ($output, @more) = @_;
	return ($^X, "-I$root", $wrapper, $config, $buildTree,
		'-fna', $input, '-outD', $output, '-isAligned', 1,
		'-runLengthCheck', 0, '-postAlignmentLocusQC', 0, '-postAlignmentSequenceOutlierMask', 0,
		'-taxonAwareLocusSelection', 0, '-rateMergePartitions', 0,
		'-completionMarker', "$output/treeDone.sto", @more);
}

subtest 'the scripts reject aligner 0 before doing any work' => sub {
	my $log = "$tmp/aligner0.log";
	my $output = "$tmp/aligner0";
	ok(run($log, buildTreeCmd($output, '-isAligned', 0, '-runFastTree', 1, '-MSAprogram', 0)),
		'buildTree5.pl -MSAprogram 0 fails');
	like(slurp("$log.err"), qr/-MSAprogram 0 \(MSAProbs\) was removed: use 1 \(Clustal Omega\), 2 \(MAFFT\), 4 \(MUSCLE5\) or 5 \(FAMSA2\)/,
		'and names the aligners that remain');
	ok(!-e "$output/phylo", 'no tree directory was started');
	ok(run($log, $^X, "-I$root", $wrapper, $config, "$root/secScripts/MGS/strain_within.pl", '-MSAprog', 0),
		'strain_within.pl -MSAprog 0 fails');
	like(slurp("$log.err"), qr/-MSAprog 0 \(MSAProbs\) was removed: use 1 \(Clustal Omega\), 2 \(MAFFT\) or 4 \(MUSCLE5\)/,
		'and names the aligners that remain');
	ok(run($log, $^X, "-I$root", $wrapper, $config, "$root/secScripts/MGS/strain_within.pl", '-MSAprog', 3),
		'strain_within.pl still rejects other unknown aligner numbers');
	like(slurp("$log.err"), qr/-MSAprog must be 1 \(Clustal Omega\), 2 \(MAFFT\) or 4 \(MUSCLE5\)/,
		'with the same list');
};

subtest 'buildTree5.pl -runRAxML is a deprecated alias that runs RAxML-NG' => sub {
	local $ENV{RAXNG_CALLS} = "$tmp/buildtree.raxng.calls";
	my $log = "$tmp/alias.log";
	my $output = "$tmp/alias output";
	my $status = run($log, buildTreeCmd($output, '-runRAxML', 1));
	is($status, 0, 'buildTree5.pl -runRAxML 1 succeeds') or diag(slurp($log), slurp("$log.err"));
	return unless $status == 0;
	like(slurp("$log.err"), qr/-runRAxML is deprecated.*-runRaxMLng/s, 'the deprecation is announced');
	is_deeply([sort keys %{getTreeLeafs("$output/phylo/RXng_allsites.nwk")}], [qw(A B C D)],
		'the tree is the RAxML-NG tree');
	is_deeply([filesLike("$output/phylo", qr/^RXML/)], [], 'no RAxML 8 tree name appears');
	my @calls = calls($ENV{RAXNG_CALLS});
	is(scalar(@calls), 1, 'RAxML-NG ran once');
	ok(!hasOption($calls[0], '--all'), 'without bootstraps');

	is(run($log, buildTreeCmd($output, '-runRaxMLng', 1, '-continue', 1)), 0,
		'the same run requested as -runRaxMLng 1 continues') or diag(slurp("$log.err"));
	is(scalar(calls($ENV{RAXNG_CALLS})), 1, 'and reuses the tree: alias and option are the same request');

	my $bootstrapped = "$tmp/alias bootstrap";
	$status = run($log, buildTreeCmd($bootstrapped, '-runRAxML', 1, '-bootstrap', 100));
	is($status, 0, 'buildTree5.pl -runRAxML 1 -bootstrap 100 succeeds') or diag(slurp($log), slurp("$log.err"));
	@calls = calls($ENV{RAXNG_CALLS});
	is(optionValue($calls[-1], '--bs-trees'), 100, 'the bootstrap count reaches RAxML-NG');
	like(slurp("$bootstrapped/phylo/RXng_allsites_BS100.nwk"), qr/\)87:/,
		'the published tree carries the bootstrap support');

	ok(run($log, buildTreeCmd("$tmp/cfml", '-runClonalFrameML', 1, '-runFastTree', 1)),
		'ClonalFrameML without a RAxML-NG tree is refused');
	like(slurp("$log.err"), qr/-runClonalFrameML 1 .*-runRaxMLng 1/, 'and the message names the option to add');
};

done_testing();
