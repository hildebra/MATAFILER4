use strict;
use warnings;

# Drawing the between-MGS tree as PDF. The tree job (between_phylo/btw<set>tree.sh,
# written by phylo_MGS_between.pl -visualize 2) draws it once the MGS abundance table
# is ready; a failed drawing must not fail that job, since MGS.pl's strain jobs wait
# for it. MGS.pl's _submit_between_tree_drawing covers a tree that finished first.
# The generated shell runs here under the job header's "set -eo pipefail", with a
# stand-in drawing tool.

use File::Path qw(make_path);
use File::Spec;
use File::Temp qw(tempdir);
use FindBin qw($Bin);
use Test::More;
use lib "$Bin/..", "$Bin/lib";
use MFTestConfig;

my $root = File::Spec->rel2abs("$Bin/..");
my $tmp = tempdir(CLEANUP => 1);

sub write_file {
	my ($path, $text) = @_;
	make_path((File::Spec->splitpath($path))[1]);
	open my $fh, '>', $path or die "$path: $!";
	print {$fh} $text;
	close $fh or die "$path: $!";
}
sub slurp {
	open my $fh, '<', $_[0] or die "$_[0]: $!";
	local $/;
	return <$fh>;
}
sub isolate_sub {
	my ($file, $name) = @_;
	my ($sub) = slurp($file) =~ /(^sub \Q$name\E \{.*?^\})/ms;
	BAIL_OUT("cannot isolate $name in $file") unless defined $sub;
	return $sub;
}
# Runs $body like a job script; returns (exit code, stdout, stderr).
sub run_job {
	my ($body, %env) = @_;
	my $script = "$tmp/job.sh";
	write_file($script, "set -eo pipefail\n$body\necho JOB_REACHED_END\n");
	local @ENV{keys %env} = values %env;
	my $status = system("bash '$script' > '$tmp/job.out' 2> '$tmp/job.err'");
	return ($status >> 8, slurp("$tmp/job.out"), slurp("$tmp/job.err"));
}

# Stand-in for MGSTree_visual.R: writes a PDF, or writes part of one and fails.
my $drawTool = "$tmp/draw_tree.pl";
write_file($drawTool, <<'EOF');
#!/usr/bin/env perl
my ($table, $tree, $pdf) = @ARGV;
open my $fh, '>', $pdf or die "$pdf: $!";
print {$fh} "%PDF tree=$tree table=$table\n";
close $fh;
open my $log, '>>', "$pdf.calls" or die; print {$log} "drawn\n"; close $log;
exit($ENV{DRAW_FAILS} ? 1 : 0);
EOF
chmod 0755, $drawTool;
# like an env: config value: an activation line, then the command
my $vizTree = "true;if [[ \${CONDA_DEFAULT_ENV:-} != MF4checkm2 ]]; then true; fi\nperl $drawTool";

my $phyloDir = "$tmp/Bin_SB/between_phylo";
my $tree = "$phyloDir/phylo/IQtree_allsites.treefile";
my $pdf = "$phyloDir/phylo/IQtree_allsites.pdf";
my $table = "$tmp/Bin_SB/Annotation/Abundance/MGS.matL7.txt";
my $stone = "$tmp/Bin_SB/LOGandSUB/checkpoints/abund.mgs_core.stone";
sub reset_files { unlink grep { -e } ($pdf, "$pdf.calls", $table, $stone, $tree); }

# ---------------------------------------------------------- the tree job's drawing
my $between = "$root/secScripts/MGS/phylo_MGS_between.pl";
eval 'package BetweenTree; use strict; use warnings; ' . isolate_sub($between, '_tree_drawing_cmd') . '; 1;'
	or BAIL_OUT("_tree_drawing_cmd does not compile: $@");
my $inTreeJob = BetweenTree::_tree_drawing_cmd($vizTree, $table, $tree, $pdf, 1, $stone);

reset_files();
write_file($tree, "(a,b,c);\n");
my ($code, $out, $err) = run_job($inTreeJob);
is($code, 0, 'tree job: no abundance table yet, the job still succeeds');
like($out, qr/MGS\.matL7\.txt is not ready yet/, 'and says the PDF is drawn later');
ok(!-e $pdf, 'and draws nothing');

write_file($table, "Bacteria;Phylum;C;O;F;G;S;MGS.1\t1\n");
($code, $out) = run_job($inTreeJob);
ok(!-e $pdf, 'tree job: a table without its checkpoint (still being written) is not used');

write_file($stone, "{}\n");
($code, $out, $err) = run_job($inTreeJob);
is($code, 0, 'tree job: table ready, the job succeeds');
like(-e $pdf ? slurp($pdf) : '', qr/tree=\Q$tree\E table=\Q$table\E/, 'and draws the tree with the table');
like($out, qr/JOB_REACHED_END/, 'and goes on to the rest of the job');

unlink $pdf;
($code, $out, $err) = run_job($inTreeJob, DRAW_FAILS => 1);
is($code, 0, 'tree job: a failed drawing does not fail the tree job');
like($out, qr/JOB_REACHED_END/, 'which runs to its end');
ok(!-e $pdf, 'the partly written PDF is removed, so MGS.pl draws it again');
like($err, qr/WARNING: drawing \Q$pdf\E failed/, 'and the failure is reported');

my $standalone = BetweenTree::_tree_drawing_cmd($vizTree, $table, $tree, $pdf, 0, '');
unlink $pdf;
($code) = run_job($standalone);
is($code, 0, 'standalone (-visualize 1): draws after the tree');
ok(-s $pdf, 'and the PDF exists');
unlink $pdf;
($code) = run_job($standalone, DRAW_FAILS => 1);
isnt($code, 0, 'standalone: a failed drawing fails the job');

like(scalar qx('$^X' -I'$root' '$between' -GCd '$tmp' -MGS '$table' -visualize 3 2>&1),
	qr/-visualize must be 0, 1 or 2/, 'phylo_MGS_between.pl rejects -visualize 3');

# ------------------------------------------------- MGS.pl: a tree that finished first
package MGSTreeDrawing;
our ($doSubmit, @submissions, @log, %QSBopt);
sub printL { push @log, @_; }
sub getProgPaths { return $vizTree if $_[0] eq 'vizBtwPhylo_R'; die "unexpected tool $_[0]\n"; }
sub qsubSystem { push @submissions, [@_]; return ('4712', $_[1]); }
eval 'package MGSTreeDrawing; use strict; use warnings; '
	. main::isolate_sub("$root/secScripts/MGS.pl", '_submit_between_tree_drawing') . '; 1;'
	or Test::More::BAIL_OUT("_submit_between_tree_drawing does not compile: $@");
my $vizScript = "$phyloDir/btwFMGtreeViz.sh";
sub draw { @submissions = (); @log = (); _submit_between_tree_drawing($tree, $pdf, $table, @_, $vizScript); }

main::reset_files();
main::write_file($table, "Bacteria;Phylum;C;O;F;G;S;MGS.1\t1\n");
$doSubmit = 1;
draw('9001');
Test::More::is(scalar @submissions, 0, 'MGS.pl: the tree job is still running, so it draws the PDF itself');
Test::More::like(join('', @log), qr/tree job 9001 draws/, 'and MGS.pl says so');

main::write_file($tree, "(a,b,c);\n");
draw('9001');
Test::More::is(scalar @submissions, 1, 'MGS.pl: the tree is done but not drawn: a drawing job is submitted');
my ($script, $cmd, $cores, $mem, $name, $dep) = @{$submissions[0]};
Test::More::is($script, $vizScript, 'its script is next to btwFMGtree.sh');
Test::More::is($dep, '9001', 'and it waits for the tree job');
my ($code2, $out2) = main::run_job($cmd);
Test::More::ok($code2 == 0 && -s $pdf, 'the job draws the PDF');
($code2, $out2) = main::run_job($cmd);
Test::More::like($out2, qr/was drawn by the tree job/, 'and skips a PDF the tree job drew');
Test::More::is(main::slurp("$pdf.calls"), "drawn\n", 'without drawing it again');

draw('9001');
Test::More::is(scalar @submissions, 0, 'MGS.pl: nothing to do once the PDF exists');

unlink $pdf;
draw('');
Test::More::is($submissions[0][5], '', 'a tree from an earlier run: the job has no dependency');
($code2) = main::run_job($submissions[0][1], DRAW_FAILS => 1);
Test::More::isnt($code2, 0, 'a failed drawing fails that job');
Test::More::ok(!-e $pdf, 'and leaves no partial PDF');

unlink $table;
Test::More::ok(!eval { draw(''); 1 } && $@ =~ /without the abundance matrix/, 'no abundance table: MGS.pl stops');

$doSubmit = 0;
{
	open my $capture, '>', \my $printed or die;
	local *STDOUT = $capture;
	draw('');
	Test::More::like($printed, qr/Dry run/, 'dry run: says so');
}
Test::More::is(scalar @submissions, 0, 'dry run: nothing is submitted');

Test::More::done_testing();
