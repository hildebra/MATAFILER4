#!/usr/bin/env perl
# Scores gtdbMarkers.pl against GTDB r226's own marker gene calls.
#
# Units: a cell is (genome, marker of the genome's domain set: bac120 for Bacteria, ar53 for
# Archaea). GTDB lists a marker gene for a genome only when it found exactly one copy (or
# identical copies); "absent" in GTDB means no hit or several different hits.
# A predicted protein matches a truth gene when it lies on the same contig and strand and
# overlaps it by >= 50% of the shorter of the two.
#
# View A, all hits (what gtdbMarkers.pl writes; every protein assigned to a marker):
#   recall    = truth cells with a matching prediction / truth cells
#   precision = matching predictions / scored predictions, where scored predictions are
#               matches + extra proteins in cells GTDB has as single copy + the lone
#               prediction in a cell GTDB has none of (with GTDB's cutoffs and our model
#               set a lone hit cannot be a GTDB multi-copy). Predictions in GTDB-absent cells
#               with >= 2 predicted proteins may be GTDB multi-copy cells and are left out;
#               precision_strict counts them as false.
# View B, single copy (GTDB's own reporting rule applied to our hits: a cell is present when
#   its predictions have exactly one distinct protein sequence): a full confusion matrix.
# 95% intervals: 1000 bootstrap resamples of genomes.
# Usage: score.pl -bench <dir> -repo <MATAFILER4> [-scenarios genome,frag] [-out <dir>]
use strict;
use warnings;
use Getopt::Long;
use List::Util qw(sum0 min max);

my %o = (scenarios => "genome,frag", boot => 1000, seed => 7, table => "GTDBmg", tag => "");
GetOptions(\%o, 'bench=s', 'repo=s', 'scenarios=s', 'out=s', 'boot=i', 'seed=i', 'table=s', 'tag=s') or die;
my $B = $o{bench};
$o{out} //= "$B/score";
unshift @INC, $o{repo};
require Mods::MarkerGenes;
my $M = Mods::MarkerGenes::gtdb_marker_sets();
mkdir $o{out};

my @DPANN = qw(Nanobdellota Micrarchaeota Aenigmatarchaeota Iainarchaeota Nanohalarchaeota
	Altiarchaeota Undinarchaeota Huberarchaeota);
my %DPANN = map { $_ => 1 } @DPANN;
sub group_of {
	my ($r) = @_;
	if ($r->{domain} eq 'ar53') { return $DPANN{$r->{phylum}} ? 'Archaea: DPANN' : 'Archaea: other' }
	return 'Bacteria: Patescibacteriota (CPR)' if $r->{phylum} eq 'Patescibacteriota';
	return 'Bacteria: other';
}

my (%meta);
open my $sf, '<', "$B/selected.tsv" or die;
my $h = <$sf>; chomp $h; my @h = split /\t/, $h;
while (<$sf>) { chomp; my %r; @r{@h} = split /\t/; $meta{$r{accession}} = \%r }
close $sf;

sub read_tsv {
	my ($f, $hasHeader) = @_;
	open my $fh, '<', $f or die "$f: $!";
	my @rows; my @hh;
	if ($hasHeader) { my $l = <$fh>; chomp $l; @hh = split /\t/, $l }
	while (<$fh>) { chomp; next unless length; my @f = split /\t/, $_, -1; push @rows, $hasHeader ? do { my %r; @r{@hh} = @f; \%r } : \@f }
	close $fh;
	return \@rows;
}
sub overlaps {
	my ($a, $b) = @_;
	return 0 unless $a->{contig} eq $b->{contig} && $a->{strand} eq $b->{strand};
	my $ov = min($a->{end}, $b->{end}) - max($a->{start}, $b->{start}) + 1;
	return $ov > 0 && $ov >= 0.5 * min($a->{end} - $a->{start} + 1, $b->{end} - $b->{start} + 1);
}

my @COUNT = qw(cells truth_cells tp_cells fn_cells pred tp_pred fp_extra fp_absent ambig_pred
	sc_tp sc_fp sc_fn sc_tn sc_fpfn unplaced offdomain_pred fn_nogene fn_other fn_nohit
	fn_frag_intact fn_frag_broken truth_intact truth_broken tp_intact tp_broken);

for my $scen (split /,/, $o{scenarios}) {
	my (%perGenome, %perMarker, %fnOther, %fpWhy, %offDomain, %phylumOf, @errs);
	my @runs = grep { -e "$_/done" } glob("$B/runs/$scen/*");
	for my $run (@runs) {
		my ($acc) = $run =~ m{/([^/]+)$};
		my $r = $meta{$acc} or next;
		my $dom = $r->{domain};
		my $flag = $dom eq 'ar53' ? 'ar' : 'bac';
		my @set = grep { $M->{$_}{$flag} } sort keys %$M;
		my %inSet = map { $_ => 1 } @set;
		my %gene = map { $_->{gene} => $_ } @{read_tsv("$run/genes.tsv", 1)};
		my %byContig;
		push @{$byContig{$_->{contig}}}, $_ for values %gene;
		my %pred;  # marker => [gene rows]
		my %assigned; # gene => [markers]
		for my $row (@{read_tsv("$run/$o{table}/marker_genes_meta.tsv", 0)}) {
			my ($g, $m) = @$row;
			my $sc = $row->[4];
			my $gr = $gene{$g} or die "$run: predicted gene $g not in genes.tsv\n";
			push @{$assigned{$g}}, $m; $gene{$g}{score}{$m} = $sc;
			if ($inSet{$m}) { push @{$pred{$m}}, $gr } else { $offDomain{$m}++; $perGenome{$acc}{offdomain_pred}++ }
		}
		my %truth; my %unplaced;
		for my $t (@{read_tsv("$run/truth_loci.tsv", 1)}) {
			if (!$t->{n_loci}) { $unplaced{$t->{marker}} = 1; next }
			push @{$truth{$t->{marker}}}, $t;
		}
		my $c = $perGenome{$acc} //= {};
		$c->{$_} //= 0 for @COUNT;
		$phylumOf{$acc} = $r;
		for my $m (@set) {
			my $pm = $perMarker{$m} //= {};
			if ($unplaced{$m}) { $c->{unplaced}++; $pm->{unplaced}++; next }
			$c->{cells}++; $pm->{cells}++;
			my @T = @{$truth{$m} // []};
			my @P = @{$pred{$m} // []};
			my @hit = map { my $p = $_; (grep { overlaps($p, $_) } @T) ? 1 : 0 } @P;
			my $nMatch = sum0(@hit);
			$c->{pred} += @P; $pm->{pred} += @P;
			if (@T) {
				$c->{truth_cells}++; $pm->{truth_cells}++;
				# is the truth gene intact on one input sequence (frag: not cut by a contig break)?
				my $intact = 0;
				for my $t (@T) {
					my ($tl) = grep { $_->{start} <= $t->{start} && $_->{end} >= $t->{end} } @{$byContig{$t->{contig}} // []};
					$intact = 1 if $tl && $tl->{partial} eq '00';
				}
				$c->{$intact ? 'truth_intact' : 'truth_broken'}++;
				$c->{tp_pred} += $nMatch; $pm->{tp_pred} += $nMatch;
				$c->{fp_extra} += @P - $nMatch; $pm->{fp_extra} += @P - $nMatch;
				$fpWhy{$m}{extra} += @P - $nMatch;
				for my $i (grep { !$hit[$_] } 0 .. $#P) { push @errs, [$acc, $r->{phylum}, $m, "FP_extra", $P[$i]{gene}, $P[$i]{score}{$m}] }
				if ($nMatch) {
					$c->{tp_cells}++; $pm->{tp_cells}++;
					$c->{$intact ? 'tp_intact' : 'tp_broken'}++;
				} else {
					$c->{fn_cells}++; $pm->{fn_cells}++;
					# why: no protein at the truth locus, the protein went to another marker, or no hit
					my @g = map { my $t = $_; grep { overlaps($_, $t) } @{$byContig{$t->{contig}} // []} } @T;
					if (!@g) { $c->{fn_nogene}++; $pm->{fn_nogene}++; push @errs, [$acc, $r->{phylum}, $m, "FN_nogene", "", ""] }
					elsif (my @o = grep { $_ ne $m } map { @{$assigned{$_->{gene}} // []} } @g) {
						$c->{fn_other}++; $pm->{fn_other}++; $fnOther{"$m -> $o[0]"}++; push @errs, [$acc, $r->{phylum}, $m, "FN_other:$o[0]", join(",", map { $_->{gene} } @g), ""];
					} else { $c->{fn_nohit}++; $pm->{fn_nohit}++; push @errs, [$acc, $r->{phylum}, $m, "FN_nohit", join(",", map { $_->{gene} } @g), ""] }
				}
			} elsif (@P == 1) {
				$c->{fp_absent}++; $pm->{fp_absent}++; $fpWhy{$m}{absent}++; push @errs, [$acc, $r->{phylum}, $m, "FP_absent", $P[0]{gene}, $P[0]{score}{$m}];
			} elsif (@P > 1) {
				$c->{ambig_pred} += @P; $pm->{ambig_pred} += @P; push @errs, [$acc, $r->{phylum}, $m, "AMBIG", join(",", map { $_->{gene} } @P), join(",", map { $_->{score}{$m} } @P)];
			}
			# view B: GTDB's single-copy rule on our hits
			my %md5 = map { $_->{aa_md5} => 1 } @P;
			my $predSC = keys(%md5) == 1;
			if ($predSC && @T) {
				if ($nMatch) { $c->{sc_tp}++; $pm->{sc_tp}++ } else { $c->{sc_fpfn}++; $pm->{sc_fpfn}++; $c->{sc_fp}++; $c->{sc_fn}++; $pm->{sc_fp}++; $pm->{sc_fn}++ }
			} elsif ($predSC) { $c->{sc_fp}++; $pm->{sc_fp}++ }
			elsif (@T) { $c->{sc_fn}++; $pm->{sc_fn}++ }
			else { $c->{sc_tn}++; $pm->{sc_tn}++ }
		}
	}

	open my $ef, ">", "$o{out}/errors_$scen$o{tag}.tsv" or die;
	print {$ef} join("\t", qw(accession phylum marker kind genes scores)), "\n";
	print {$ef} join("\t", map { $_ // "" } @$_), "\n" for @errs;
	close $ef;

	my @acc = sort keys %perGenome;
	my %groups;
	push @{$groups{'All genomes'}}, @acc;
	push @{$groups{group_of($phylumOf{$_})}}, $_ for @acc;
	my %setName = (strain => 'Set: local strains (40 species)', rep => 'Set: phylum-stratified reps',
		cpr => 'Set: CPR supplement');
	push @{$groups{$setName{$phylumOf{$_}{set}} // "Set: $phylumOf{$_}{set}"}}, $_ for @acc;

	open my $rep, '>', "$o{out}/summary_$scen$o{tag}.tsv" or die;
	print {$rep} join("\t", qw(group genomes cells truth_cells recall recall_ci precision precision_ci
		precision_strict f1 f1_ci sc_precision sc_recall sc_f1 sc_f1_ci sc_specificity tp_cells fn_cells
		tp_pred fp_extra fp_absent ambig_pred fn_nogene fn_other fn_nohit unplaced offdomain_pred
		recall_intact recall_broken)), "\n";
	srand($o{seed});
	for my $gname (sort { $a eq 'All genomes' ? -1 : $b eq 'All genomes' ? 1 : $a cmp $b } keys %groups) {
		my @g = @{$groups{$gname}};
		my $s = sum_counts(\%perGenome, \@g);
		my $m = metrics($s);
		my @boot;
		for (1 .. $o{boot}) { push @boot, metrics(sum_counts(\%perGenome, [map { $g[int rand @g] } @g])) }
		my %ci = map { my $k = $_; $k => ci([map { $_->{$k} } @boot]) } qw(recall precision f1 sc_f1);
		print {$rep} join("\t", $gname, scalar(@g), $s->{cells}, $s->{truth_cells},
			f($m->{recall}), $ci{recall}, f($m->{precision}), $ci{precision}, f($m->{precision_strict}),
			f($m->{f1}), $ci{f1}, f($m->{sc_precision}), f($m->{sc_recall}), f($m->{sc_f1}), $ci{sc_f1},
			f($m->{sc_specificity}), @{$s}{qw(tp_cells fn_cells tp_pred fp_extra fp_absent ambig_pred
			fn_nogene fn_other fn_nohit unplaced offdomain_pred)},
			f(ratio($s->{tp_intact}, $s->{truth_intact})), f(ratio($s->{tp_broken}, $s->{truth_broken}))), "\n";
	}
	close $rep;

	# per phylum (macro view)
	open my $ph, '>', "$o{out}/phyla_$scen$o{tag}.tsv" or die;
	print {$ph} join("\t", qw(domain phylum genomes truth_cells recall precision f1 sc_f1 fp_extra fp_absent fn_cells)), "\n";
	my %byPh;
	push @{$byPh{"$phylumOf{$_}{domain}\t$phylumOf{$_}{phylum}"}}, $_ for @acc;
	my (@macroF1, @macroR, @macroP);
	for my $k (sort keys %byPh) {
		my $s = sum_counts(\%perGenome, $byPh{$k});
		my $m = metrics($s);
		push @macroF1, $m->{f1}; push @macroR, $m->{recall}; push @macroP, $m->{precision};
		print {$ph} join("\t", $k, scalar(@{$byPh{$k}}), $s->{truth_cells}, f($m->{recall}), f($m->{precision}),
			f($m->{f1}), f($m->{sc_f1}), $s->{fp_extra}, $s->{fp_absent}, $s->{fn_cells}), "\n";
	}
	close $ph;

	open my $pmF, '>', "$o{out}/markers_$scen$o{tag}.tsv" or die;
	print {$pmF} join("\t", qw(marker type truth_cells recall precision f1 sc_f1 tp_cells fn_cells
		fn_nogene fn_other fn_nohit fp_extra fp_absent ambig_pred)), "\n";
	for my $mk (sort { (metrics(fill($perMarker{$a}))->{f1} // 2) <=> (metrics(fill($perMarker{$b}))->{f1} // 2) || $a cmp $b } keys %perMarker) {
		my $s = fill($perMarker{$mk});
		my $m = metrics($s);
		print {$pmF} join("\t", $mk, $M->{$mk}{type}, $s->{truth_cells}, f($m->{recall}), f($m->{precision}),
			f($m->{f1}), f($m->{sc_f1}), @{$s}{qw(tp_cells fn_cells fn_nogene fn_other fn_nohit fp_extra fp_absent ambig_pred)}), "\n";
	}
	close $pmF;

	open my $cf, '>', "$o{out}/confusions_$scen$o{tag}.tsv" or die;
	print {$cf} "truth -> assigned\tcells\n";
	print {$cf} "$_\t$fnOther{$_}\n" for sort { $fnOther{$b} <=> $fnOther{$a} } keys %fnOther;
	print {$cf} "\noff-domain marker\tpredicted proteins\n";
	print {$cf} "$_\t$offDomain{$_}\n" for sort { $offDomain{$b} <=> $offDomain{$a} } keys %offDomain;
	close $cf;

	open my $pg, '>', "$o{out}/genomes_$scen$o{tag}.tsv" or die;
	print {$pg} join("\t", 'accession', 'domain', 'phylum', 'set', @COUNT), "\n";
	print {$pg} join("\t", $_, @{$phylumOf{$_}}{qw(domain phylum set)}, @{$perGenome{$_}}{@COUNT}), "\n" for @acc;
	close $pg;
	printf "%s: %d genomes; macro over %d phyla: recall %.4f precision %.4f F1 %.4f\n", $scen, scalar(@acc),
		scalar(@macroF1), mean(@macroR), mean(@macroP), mean(@macroF1);
}

sub fill { my ($h) = @_; $h->{$_} //= 0 for @COUNT; return $h }
sub sum_counts {
	my ($pg, $list) = @_;
	my %s = map { $_ => 0 } @COUNT;
	for my $a (@$list) { $s{$_} += $pg->{$a}{$_} // 0 for @COUNT }
	return \%s;
}
sub ratio { my ($a, $b) = @_; return $b ? $a / $b : undef }
sub metrics {
	my ($s) = @_;
	my %m;
	$m{recall} = ratio($s->{tp_cells}, $s->{truth_cells});
	$m{precision} = ratio($s->{tp_pred}, $s->{tp_pred} + $s->{fp_extra} + $s->{fp_absent});
	$m{precision_strict} = ratio($s->{tp_pred}, $s->{tp_pred} + $s->{fp_extra} + $s->{fp_absent} + $s->{ambig_pred});
	$m{f1} = f1($m{precision}, $m{recall});
	$m{sc_precision} = ratio($s->{sc_tp}, $s->{sc_tp} + $s->{sc_fp});
	$m{sc_recall} = ratio($s->{sc_tp}, $s->{sc_tp} + $s->{sc_fn});
	$m{sc_f1} = f1($m{sc_precision}, $m{sc_recall});
	$m{sc_specificity} = ratio($s->{sc_tn}, $s->{sc_tn} + $s->{sc_fp} - $s->{sc_fpfn});
	return \%m;
}
sub f1 { my ($p, $r) = @_; return undef unless defined($p) && defined($r) && $p + $r > 0; return 2 * $p * $r / ($p + $r) }
sub f { my ($x) = @_; return defined($x) ? sprintf('%.4f', $x) : 'NA' }
sub mean { my @x = grep { defined } @_; return @x ? sum0(@x) / @x : 0 }
sub ci {
	my ($v) = @_;
	my @s = sort { $a <=> $b } grep { defined } @$v;
	return 'NA' unless @s;
	return sprintf('%.4f-%.4f', $s[int(0.025 * $#s)], $s[int(0.975 * $#s)]);
}
