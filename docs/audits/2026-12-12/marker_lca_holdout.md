# Marker-gene taxonomy (MG_LCA): hold-out benchmark of GTDB r226

Date: 2026-12-12. Code: `secScripts/GC/MG_LCA.pl` 0.12, `Mods/MarkerGenes.pm`, `bin/LCA` 0.37,
geneCat 0.75. Result: `data/GTDB_LCAcutoffs.txt`.

## Question

`geneCat.pl` names catalogue marker genes with `MG_LCA.pl`: a search of each marker's genes
against that marker's genes in every GTDB genome, then `bin/LCA` with an identity cutoff per rank.
Until geneCat 0.74 the search was lambda3 (`searchn --percent-identity 30 --num-matches 30`) and
the call `LCA -LCAfrac 0.8 -cover 0.9 -minAlignLen 70 -id S,90,80,60,50,30,0`, where `S` is the
marker's species cutoff from `data/GTDBcutoffs.txt` (96 for most markers). How often are the calls
right or wrong for a gene of a known genome, and of a species, genus or family missing from GTDB,
and which cutoffs are better?

## Design

- **Markers:** all 168 GTDB r226 markers (bac120 and ar53; 5 are in both).
- **Reference:** each marker's genes in all GTDB r226 genomes (the files `get_gtdb.pl` builds),
  identical sequences stored once and expanded back to their genomes after the search.
- **Queries:** 300 bacterial and 200 archaeal GTDB genomes, one per genus, from genera with at
  least two species (species with at least two genomes, families with at least two genera), each
  carrying at least 75% of its domain's markers: 32,645 bacterial and 9,258 archaeal genes.
- **Hold-outs:** for each gene, four runs without (a) its genome, (b) its species, (c) its genus,
  (d) its family. Hits of the held-out taxon are removed and the 30 most identical of the rest go
  to `bin/LCA`.
- **Search:** vsearch `--usearch_global --id 0.6 --query_cov 0.8 --strand plus --maxaccepts 0
  --maxrejects 1000 --maxhits 0` (all hits of at least 60% identity over 80% of the gene, with a
  cap of 1,000 rejected references per gene). On 6 markers this cap gave the same per-marker
  cutoffs as an exhaustive search (`--maxrejects 0`, 12 to 50 times slower); the best hit was lower
  for a few percent of genes, never where the exhaustive best hit was 90% or more. On 2 markers run
  end to end both ways, every per-gene score differed by at most 2.2 percentage points. The search
  took about 20 h on 6 threads.
- **Scoring:** per gene and rank, against the deepest rank of the gene's lineage still present in
  the reference after the hold-out. Down to that rank a right taxon is correct, a wrong one too
  deep, no call too shallow; below it any call is too deep.
- **Cutoffs from the data:** for each marker and rank, the identity of each gene's best hit outside
  its taxon at that rank, with that taxon held out (species from (b), genus from (c), family from
  (d); order, class and phylum from (d): the best hit outside the gene's order, class or phylum).
  The cutoff is 0.01 above the 95th percentile, so 95% of such hits fall below it. Settings marked
  "cv" take each marker's cutoffs from one half of the genomes and score the other half (2-fold).
- **MGS rule:** `secScripts/MGS/markersPerMGS.pl` names the species of an MGS when at least 70%
  of its marker calls reach species and one species has more than 75% of them; applied to each
  query genome's markers.

## Results

Bacteria | Archaea, % of genes. "Right" counts calls at the rank with the taxon below it held out
(species: genome held out; genus: species; family: genus; order: family); "wrong" counts calls of
a held-out taxon (species: species held out; genus: genus; family and order, class, phylum: family).

| Setting | species right | species wrong | genus right | genus wrong | family right | family wrong | order right | order wrong | class wrong | phylum wrong |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.74: S,90,80,60,50,30,0, LCAfrac 0.8 | 92.4 \| 95.5 | 9.3 \| 9.4 | 38.8 \| 38.6 | 1.5 \| 0.9 | 20.3 \| 17.2 | 4.7 \| 2.3 | 54.3 \| 63.6 | 16.8 \| 9.7 | 4.6 \| 5.1 | 3.5 \| 2.7 |
| LCAfrac 0.9, cover 0.8, genus 88, family 78 (species S, 98 where S is the default 96) | 92.6 \| 93.3 | 9.1 \| 4.2 | 45.9 \| 46.0 | 2.2 \| 1.4 | 27.4 \| 24.0 | 6.4 \| 2.5 | 53.1 \| 63.3 | 14.8 \| 7.9 | 4.4 \| 4.1 | 3.4 \| 2.4 |
| per-marker species, then genus 88, family 78 | 89.3 \| 93.1 | 4.0 \| 3.5 | 45.9 \| 46.0 | 2.2 \| 1.4 | 27.4 \| 24.0 | 6.4 \| 2.5 | 53.1 \| 63.3 | 14.8 \| 7.9 | 4.4 \| 4.1 | 3.4 \| 2.4 |
| + per-marker genus, family | 89.3 \| 93.1 | 4.0 \| 3.5 | 51.7 \| 51.4 | 2.5 \| 1.5 | 22.1 \| 13.5 | 3.2 \| 1.4 | 53.1 \| 63.3 | 14.8 \| 7.9 | 4.4 \| 4.1 | 3.4 \| 2.4 |
| **+ per-marker order (0.75)** | 89.3 \| 93.1 | 4.0 \| 3.5 | 51.7 \| 51.4 | 2.5 \| 1.5 | 22.1 \| 13.5 | 3.2 \| 1.4 | 17.7 \| 30.1 | 2.8 \| 0.8 | 4.4 \| 4.1 | 3.4 \| 2.4 |
| same, cv | 89.2 \| 92.9 | 4.6 \| 4.8 | 51.7 \| 52.7 | 2.7 \| 2.1 | 22.4 \| 15.3 | 3.4 \| 1.5 | 17.8 \| 30.6 | 2.9 \| 0.8 | 4.4 \| 4.1 | 3.4 \| 2.4 |
| + per-marker class, phylum | 89.3 \| 93.1 | 4.0 \| 3.5 | 51.7 \| 51.4 | 2.5 \| 1.5 | 22.1 \| 13.5 | 3.2 \| 1.4 | 17.7 \| 30.1 | 2.8 \| 0.8 | 1.7 \| 1.0 | 1.6 \| 0.7 |

- **Species:** per-marker cutoffs (95.8 to 99.8, median 97.7) halve the wrong species calls for
  genes of a species missing from GTDB. Genes of a known genome are named to species a little
  less often.
- **Genus:** per-marker cutoffs (71 to 94, median 86) give more genus calls than a fixed 88 for
  about the same number of wrong ones.
- **Family:** per-marker cutoffs (65 to 90, median 80) halve the wrong family calls and cost about
  a fifth of the right ones.
- **Order:** with a family missing from GTDB, the best hit outside the gene's order is often as
  close as one inside it (71 to 76% identity). At 60, 15% of such genes got a wrong order.
  Per-marker cutoffs (60 to 88, median 74) cut that to 3% and the right order calls from 53% to
  18%. For genes of a known genome, 98.4% still get the right order (was 99.7%).
- **Class and phylum:** per-marker cutoffs would halve the few wrong calls but drop the right ones
  from about 73% to 27% (class) and 76% to 35% (phylum). Kept at 50 and 30.
- **Cross-validation:** cutoffs taken from the other half of the genomes score within 0.6 points,
  so the per-marker cutoffs are not fitted to these genomes.
- **MGS rule** (genomes named to species, right / wrong): genome held out 252 → 242 of 300 right
  (Bacteria), 182 → 171 of 200 (Archaea); species held out 1 → 1 of 300 and 5 → 1 of 200 wrong.

`data/GTDB_LCAcutoffs.txt` has the setting in bold: per-marker species, genus, family and order
cutoffs (order at least 60, the lowest identity the benchmark saw), class 50, phylum 30, domain 0.
Its notes columns give each marker's set and the number of genes it was calibrated on.

## lambda3 against vsearch

The lambda3 search (`--num-matches 30`, the 0.74 pipeline) was run on 56 of the markers with the
same genomes. On these 56 markers, at the 0.74 cutoffs, Bacteria:

| | lambda3 | vsearch |
|---|---|---|
| species right / wrong | 93.1 / 9.4 | 93.1 / 9.4 |
| genus right / wrong | 38.1 / 1.2 | 37.8 / 1.1 |
| family right / wrong | 18.6 / 3.7 | 16.5 / 3.4 |
| order right / wrong | 37.1 / 10.2 | 52.4 / 16.3 |
| genes without a call, genus held out | 30.7 | 8.0 |
| MGS rule, genome held out: named right | 263 of 300 | 259 of 300 |

lambda3's local hits often covered too little of the gene for `-cover`, and it missed the closest
references of genes from a new genus or family, so those genes got no call. vsearch's global
alignments keep them; the per-marker order cutoff then removes most of the wrong order calls this
adds. With both changes (vsearch and the 0.75 cutoffs) on the 56 markers, Bacteria: species
93.1/9.4 → 89.6/4.0, genus 38.1/1.2 → 52.9/2.5, family 18.6/3.7 → 23.5/3.4, order 37.1/10.2 →
18.3/2.9, class wrong 2.4 → 4.1, phylum wrong 1.6 → 3.1, genes without a call (genus held out)
30.7 → 6.8%.

## The pipeline's own search

The benchmark took the 30 most identical of all hits of at least 60%. The pipeline cannot search
that exhaustively: `marker_lca_search_cmd` lets vsearch stop after 300 accepted (or 300 rejected)
references and keeps the 30 most identical of those. To check that the benchmark's numbers hold
for the pipeline, its exact search and `bin/LCA` call were run on 3 markers (PF00380.20,
PF00410.20, TIGR00064) against every genome's gene, without the held-out taxa of all query genomes
at once (somewhat harsher than the benchmark, which removes one gene's taxon at a time).

| Held out | same call as the benchmark | where they differ |
|---|---|---|
| genome | 99.6 to 99.8% | the pipeline a rank shallower |
| species | 99.6, 99.8, 96.7% (TIGR00064) | mostly a rank shallower |
| genus | 99.3, 97.3, 86.8% (TIGR00064) | 43 of 58 differing TIGR00064 genes shallower, 12 deeper, 3 another taxon |

Scored against the true lineages, the pipeline's calls are within about a point of the
benchmark's at every rank. The largest gap: TIGR00064 with the genus held out, wrong phylum
1.2 against 0.5%, right phylum 97.4 against 98.2%.

The identity floor matters. With `--id 0.5`, the first version of this search, TIGR00064 with the
genus held out got 2.4% wrong phylum calls (species held out: 1.1 against 0.2% at 0.6), at the
same speed; the floor is now 0.6, the lowest identity the cutoffs were calibrated on.
`--maxaccepts 1000 --maxrejects 1000` (with `--id 0.6`) brings TIGR00064 to the benchmark (0.5%
wrong phylum) but takes 2.3 times as long (94 against 40 s for 463 genes on 6 threads), so 300 is
kept. Search times of the pipeline's search for about 300 to 470 genes on 6 threads: 6 to 9 s for
the ribosomal proteins, about 45 s for TIGR00064 (ftsY).

## Not covered

- The FMG marker set (`-MGset FMG`): it gets the new search and LCA flags, genus 88, family 78,
  order 60, class 50, phylum 30, but was not benchmarked.
- Catalogue genes are cluster representatives and may be partial or chimeric; the queries here
  are GTDB's own complete marker genes.
- Taxa outside GTDB r226 at ranks above family were not simulated.
