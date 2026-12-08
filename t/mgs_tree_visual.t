use strict;
use warnings;

# secScripts/R_scripts/MGSTree_visual.R draws the between-MGS tree. Its page and fonts
# scale with the number of tips, a lone very long branch is drawn shortened, labels on
# the ring never overlap their neighbours, and tip labels stay inside the page.
# Needs an Rscript with ape, ggplot2, ggtree and phytools (the MF4checkm2 environment):
# Rscript on PATH, or MF4_TEST_RSCRIPT. Skipped otherwise.

use File::Spec;
use File::Temp qw(tempdir);
use FindBin qw($Bin);
use Test::More;

my $root = File::Spec->rel2abs("$Bin/..");
my $script = "$root/secScripts/R_scripts/MGSTree_visual.R";
my $rscript = $ENV{MF4_TEST_RSCRIPT} || 'Rscript';
my $probe = qx("$rscript" -e "suppressPackageStartupMessages({library(ape); library(ggtree); library(phytools)}); cat('ok')" 2>&1);
plan skip_all => "needs Rscript with ape, ggtree and phytools (set MF4_TEST_RSCRIPT)"
	unless defined $probe && $probe =~ /ok\s*\z/;

# a Windows R run from Git Bash needs Windows paths
sub r_path {
	my ($path) = @_;
	return $path unless $^O eq 'msys' || $^O eq 'cygwin';
	chomp(my $native = qx(cygpath -m "$path"));
	return $native;
}
$script = r_path($script);
my $tmp = r_path(tempdir(CLEANUP => 1));
sub write_file {
	my ($path, $text) = @_;
	open my $fh, '>', $path or die "$path: $!";
	print {$fh} $text;
	close $fh or die "$path: $!";
}
sub run_r {
	my ($code) = @_;
	write_file("$tmp/probe.R", $code);
	my $out = qx("$rscript" "$tmp/probe.R" 2>&1);
	return ($? >> 8, $out);
}
my $load = qq{src <- readLines("$script")\neval(parse(text = src[!grepl("^main\\\\(commandArgs", src)]))\n};

# 29 Bacteria in four phyla and one archaeon on a branch 20 times deeper than the rest
my @phyla = ([Bacillota => 12], [Bacteroidota => 8], [Pseudomonadota => 6], [Actinomycetota => 3]);
my ($next, @rows, @clades) = (1);
for my $phylum (@phyla) {
	my ($name, $count) = @$phylum;
	my @tips = map { 'MGS.' . $next++ } 1 .. $count;
	my $newick = "$tips[0]:0.2";
	$newick = "($newick,$_:0.15):0.1" for @tips[1 .. $#tips];
	push @clades, $newick;
	push @rows, map { "Bacteria;$name;c;o;f;Genus$name;Genus$name species$_;$_\t1\t2\n" } @tips;
}
my $archaeon = 'MGS.' . $next;
push @rows, "Archaea;Methanobacteriota;c;o;f;Methanobrevibacter;Methanobrevibacter smithii;$archaeon\t3\t4\n";
write_file("$tmp/tree.nwk", "($archaeon:20," . join(',', @clades) . ");\n");
write_file("$tmp/MGS.matL7.txt", "L7\tS1\tS2\n-1\t5\t5\n" . join('', @rows));

my $pdf = "$tmp/tree.pdf";
my $log = qx("$rscript" "$script" "$tmp/MGS.matL7.txt" "$tmp/tree.nwk" "$pdf" 2>&1);
is($? >> 8, 0, 'the drawing succeeds') or diag($log);
like($log, qr/rooted between superkingdoms using 1 Archaea/, 'the tree is rooted on the archaeon');
like($log, qr/Wrote phylogeny plots \((\d+\.\d) x (\d+\.\d) in\)/, 'and the page size is reported');
my ($width, $height) = $log =~ /\((\d+\.\d) x (\d+\.\d) in\)/;
ok(defined $height && $height >= 8 && $height < 10, 'a small tree gets the smallest page');
open my $fh, '<:raw', $pdf or die "$pdf: $!";
my $bytes = do { local $/; <$fh> };
close $fh;
like($bytes, qr/\A%PDF/, 'a PDF is written');
is(scalar(() = $bytes =~ m{/Type\s*/Page\b(?!s)}g), 3, 'with three pages');

my ($code, $out) = run_r($load . <<EOR);
tree <- ape::read.tree("$tmp/tree.nwk")
tree <- ape::root(tree, outgroup = "$archaeon", resolve.root = TRUE)
drawn <- shorten_long_branches(tree)
depth <- ape::node.depth.edgelength(drawn\$tree)[seq_along(tree\$tip.label)]
limit <- 1.3 * quantile(ape::node.depth.edgelength(tree)[seq_along(tree\$tip.label)], 0.95)
cat("shortened", drawn\$tree\$tip.label[drawn\$nodes], "\\n")
cat("fits", max(depth) <= limit * (1 + 1e-9), "\\n")
cat("others", isTRUE(all.equal(depth[-match("$archaeon", tree\$tip.label)],
	ape::node.depth.edgelength(tree)[seq_along(tree\$tip.label)][-match("$archaeon", tree\$tip.label)])), "\\n")
plain <- ape::compute.brlen(ape::stree(16, "balanced"), 1)
cat("untouched", length(shorten_long_branches(plain)\$nodes), "\\n")
for (n in c(12, 439, 3000)) {
	fit <- fit_tip_labels(min(max(0.62 * sqrt(n), 8), 40), n, 1.6)
	side <- min(max(0.62 * sqrt(n), 8), 40)
	cat("tips", n, fit\$r + fit\$gap + 0.16 * fit\$pt <= side / 2 - 0.12 + 1e-9,
		fit\$r + fit\$gap <= 0.4 * side, fit\$pt <= arc_pt(fit\$r + fit\$gap, 1, n) + 1e-9 || fit\$pt == 1, "\\n")
}
centres <- c(1, 2, 3.5, 40, 41, 200)
ring <- fit_ring_labels(13, 439, centres, rep(1.2, 6))
gap_in <- function(a, b) { d <- abs(a - b); min(d, 439 - d) / 439 * 2 * pi * (ring\$r + ring\$gap) * 72 }
ok <- TRUE
for (i in seq_along(centres)) for (j in seq_along(centres)) if (i < j && ring\$fits[i] && ring\$fits[j])
	ok <- ok && (ring\$pt[i] + ring\$pt[j]) / 2 <= gap_in(centres[i], centres[j]) + 1e-9
cat("ring", ok, all(ring\$pt <= 11), "\\n")
EOR
is($code, 0, 'the layout helpers run') or diag($out);
like($out, qr/^shortened \Q$archaeon\E\s*$/m, 'only the archaeal branch is shortened');
like($out, qr/^fits TRUE/m, 'its tip then ends within the other tips');
like($out, qr/^others TRUE/m, 'the other tips keep their depth');
like($out, qr/^untouched 0/m, 'a tree without long branches is drawn unchanged');
like($out, qr/^tips $_ TRUE TRUE TRUE/m, "$_ tips: labels fit the page, start inside the scale and do not overlap")
	for 12, 439, 3000;
like($out, qr/^ring TRUE TRUE/m, 'neighbouring clade labels never overlap');

done_testing();
