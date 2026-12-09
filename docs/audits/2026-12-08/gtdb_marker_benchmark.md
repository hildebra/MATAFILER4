# Hold-out benchmark of the GTDB marker gene extractor (`gtdbMarkers.pl`)

Date: 2026-12-08. Tested: `secScripts/assemblies/gtdbMarkers.pl`, extractor version 1 as
released in MATAF4 4.2.21 (unchanged up to 4.2.24), and extractor version 2 (MATAF4 4.2.25). Version 2
adds GTDB-Tk's competition against the other TIGRFAM and Pfam families, which the first round of
this benchmark recommended. Harness, inputs list and result tables: `gtdb_marker_benchmark/`
(`results/*_v2.tsv`: version 2; without suffix: version 1).

## Summary

On 550 GTDB r226 genomes from all 204 bacterial and archaeal phyla, `gtdbMarkers.pl`
finds GTDB's own marker gene calls with these scores (95% bootstrap intervals over genomes):

| Extractor, scenario | Recall | Precision | F1 |
|---|---|---|---|
| **Version 2** (MATAF4 4.2.25), whole genomes (Prodigal single mode) | 0.9999 (0.9998-1.0000) | 0.9993 (0.9989-0.9996) | **0.9996** (0.9994-0.9997) |
| **Version 2**, assembly-like fragments (contigs of about 5.5 kb, Prodigal `-p meta`, as in MATAFILER4) | 0.9781 (0.9766-0.9796) | 0.9963 (0.9955-0.9969) | **0.9871** (0.9862-0.9880) |
| Version 1 (MATAF4 4.2.21-4.2.24), whole genomes | 0.9999 (0.9999-1.0000) | 0.9912 (0.9904-0.9920) | 0.9955 (0.9952-0.9959) |
| Version 1, assembly-like fragments | 0.9782 (0.9766-0.9796) | 0.9893 (0.9883-0.9902) | 0.9837 (0.9828-0.9846) |

- **Recall** is complete on whole genomes: version 1 finds 51,943 of the 51,946 GTDB marker
  genes, version 2 finds 51,941. On fragmented assemblies every intact gene is found (0.9998).
  The losses (recall 0.892 for genes cut by a contig end) are partial proteins that score below
  the full-length model cutoffs.
- **Precision:** version 1 loses 0.9 points. Almost all of its false positives are paralogs
  scoring just above the cutoff: HslU called ClpX, HolB called DnaX, Mpl called MurC, ParE
  called GyrB, RsmB called NusB. GTDB-Tk removes these because it lets every protein compete
  against all TIGRFAM and Pfam families, while version 1 searched only the 168 marker models.
  Version 2 adds that competition. It removes 424 of the 462 false positives on whole genomes
  (precision 0.9912 → 0.9993) and 366 of the 558 on fragments (0.9893 → 0.9963). That costs 2
  true genes on whole genomes and 3 on fragments.
- Version 2's tables are identical to those of a separately written competition variant
  (`compete.pl`, applied to the version 1 tables) on all 550 genomes.
- No lineage is a weak spot. With version 2, DPANN archaea (F1 0.998), CPR / Patescibacteriota
  (0.999) and the worst single phyla (0.983) all score within about 2 points of the average.

## What was compared

- **Under test:** `gtdbMarkers.pl -aa proteins.shrtHD.faa -o GTDBmg -threads 1 -hmmDir <models>`,
  run through MATAFILER4's own configuration code. The 168 models were built by
  `helpers/install/gtdbMarkerHMMs.pl` from Pfam 33.1 and TIGRFAMs 15.0, the releases GTDB uses.
  For version 2 the same script also built the competition libraries: all 4,488 TIGRFAMs, and
  the 496 Pfam families of the 5 clans that hold a Pfam marker, with clans and nesting from
  Pfam 33.1's `Pfam-A.hmm.dat`. Version 2 ran on the same proteins as version 1
  (`rerun_extractor.pl`). HMMER 3.2.1, Prodigal 2.6.3.
- **Truth:** GTDB r226's marker genes (`genomic_files_all/{bac120,ar53}_marker_genes_all_r226.tar.gz`).
  GTDB made them with its own pipeline: Prodigal 2.6.3, HMMER 3.1b1, the same models, and top-hit
  competition against all TIGRFAM and Pfam families. GTDB lists a marker for a genome only when
  it found exactly one copy, or identical copies. "Absent" in GTDB means no hit **or** several
  different hits. Each truth gene was placed in its genome by an exact match of GTDB's nucleotide
  sequence on either strand. All 51,946 were placed.
- **Why this is a hold-out test:** `gtdbMarkers.pl` has no fitted parameters. Its cutoffs are
  the models' own (Pfam GA, TIGRFAM NC), and its rule (best Pfam and best TIGRFAM marker per
  protein) was fixed before any of these genomes was seen. The genomes were drawn at random with
  fixed seeds. None was used while writing the extractor. The truth was produced independently
  by GTDB. So the benchmark measures agreement with GTDB-Tk's procedure, not biological truth.
  Version 2's competition is GTDB-Tk's published rule, not a choice tuned on these results.
  No list of competitors was derived from the winners below.
- **Domain sets:** a bacterial genome is scored on the 120 bac120 markers, an archaeal genome on
  the 53 ar53 markers. GTDB does not report the other domain's markers, so hits to them (2,350
  proteins with version 1, 2,172 with version 2, e.g. bacterial L1 on PF00687, the archaeal L1
  model) are counted but not scored.

## Test genomes (`results/test_genomes.tsv`)

| Set | Genomes | How chosen |
|---|---|---|
| Phylum-stratified representatives | 427 | 2 random GTDB species representatives per bacterial phylum (183 phyla; 1 where a phylum has only one), 4 per archaeal phylum (21 phyla), seed 42 |
| CPR supplement | 20 | 20 more random Patescibacteriota representatives (seed 43), because CPR is a single GTDB phylum |
| Local strains | 103 | Non-representative isolate genomes of 40 species, 95-97% ANI to their representative (protal strain test set) |

The 550 genomes are 465 bacterial and 85 archaeal, including 29 DPANN and 22 CPR genomes.
Sizes range from 0.4 to 12.8 Mb.

## Scenarios

- **genome:** Prodigal single mode on the genome, translation table 11, or 4 by GTDB-Tk's
  coding-density rule. This isolates the marker detection from gene calling.
- **frag:** each genome is cut into contigs with log-normal lengths (median 5 kb, sigma 1,
  1-200 kb). End pieces shorter than 1 kb are dropped. That gives on average 472 contigs with a
  mean length of 5.5 kb per genome. Prodigal then runs in meta mode, as MATAF4.pl does on assemblies.
  Results per protein do not depend on the other proteins (bit-score cutoffs, per-protein
  best hit), so scoring each genome alone equals scoring it inside a metagenome.

## Metrics

A *cell* is a (genome, marker) pair from the genome's domain set: 60,305 cells, of which
51,946 have a GTDB marker gene. A predicted protein matches the truth gene when it lies on the
same contig and strand and overlaps it by at least 50% of the shorter of the two. Partial
fragments of a cut gene match too.

- **Recall** = truth cells with a matching prediction / truth cells.
- **Precision** = matching predictions / scored predictions. False positives are the extra
  proteins in cells where GTDB has a single copy, plus a lone prediction in a cell where GTDB
  has none. Given GTDB's cutoffs, a lone hit cannot be one of GTDB's multi-copy cells. Cells
  where GTDB has nothing and we predict two or more different proteins (1,041 cells, 2,226
  proteins) may be GTDB's own multi-copy cells. They are left out of precision.
  `precision_strict` in the tables counts them as false, a lower bound: 0.951 for whole
  genomes with version 1, 0.959 with version 2. With competition, 2,170 of these 2,226
  predictions remain, so they are almost all genuine multi-copy genes, which GTDB also
  leaves out.
- **Single-copy view** (`sc_*` columns): GTDB's own reporting rule applied to our hits. A
  marker is present when its hits have exactly one distinct protein sequence. This gives a
  complete confusion matrix with no ambiguous cells.

  | Extractor | Scenario | Precision | Recall | F1 | Specificity |
  |---|---|---|---|---|---|
  | Version 2 | whole genomes | 0.9993 | 0.9999 | 0.9996 | 0.9958 |
  | Version 2 | fragments | 0.9965 | 0.9634 | 0.9797 | 0.9792 |
  | Version 1 | whole genomes | 0.9978 | 0.9933 | 0.9955 | 0.9861 |
  | Version 1 | fragments | 0.9950 | 0.9579 | 0.9761 | 0.9712 |

  Version 2's single-copy recall is higher: a paralog hit no longer turns a single-copy
  marker into a multi-copy one.
- 95% intervals: 1000 bootstrap resamples of genomes. Macro F1 over the 204 phyla:
  version 2 0.9995 (genome), 0.9860 (frag); version 1 0.9953 (genome), 0.9826 (frag).

## Results by lineage

Version 2, whole genomes / fragments (recall / precision / F1):

| Group | Genomes | Whole genomes: R / P / F1 | Fragments: R / P / F1 |
|---|---|---|---|
| Archaea: DPANN | 29 | 1.0000 / 0.9956 / 0.9978 | 0.9568 / 0.9936 / 0.9749 |
| Archaea: other | 56 | 1.0000 / 0.9996 / 0.9998 | 0.9792 / 0.9960 / 0.9875 |
| Bacteria: CPR (Patescibacteriota) | 22 | 0.9989 / 0.9989 / 0.9989 | 0.9507 / 0.9972 / 0.9734 |
| Bacteria: other | 443 | 0.9999 / 0.9994 / 0.9996 | 0.9797 / 0.9963 / 0.9879 |
| Local strains (40 species) | 103 | 1.0000 / 0.9997 / 0.9999 | 0.9853 / 0.9975 / 0.9913 |

Version 1, for comparison:

| Group | Genomes | Whole genomes: R / P / F1 | Fragments: R / P / F1 |
|---|---|---|---|
| Archaea: DPANN | 29 | 1.0000 / 0.9956 / 0.9978 | 0.9568 / 0.9936 / 0.9749 |
| Archaea: other | 56 | 1.0000 / 0.9992 / 0.9996 | 0.9792 / 0.9956 / 0.9873 |
| Bacteria: CPR (Patescibacteriota) | 22 | 0.9989 / 0.9979 / 0.9984 | 0.9507 / 0.9967 / 0.9732 |
| Bacteria: other | 443 | 1.0000 / 0.9904 / 0.9952 | 0.9797 / 0.9886 / 0.9841 |
| Local strains (40 species) | 103 | 1.0000 / 0.9918 / 0.9959 | 0.9853 / 0.9902 / 0.9878 |

Reduced genomes (DPANN, CPR) lose a bit more recall on fragments, but their precision is
higher, since they carry fewer paralogs; the competition changes them least. With version 1
the lowest phyla on whole genomes (Schekmanbacteria 0.979, Nitrospinota 0.982; 2 genomes each)
were all limited by precision. With version 2 the lowest are Huberarchaeota (0.983, one genome
with 28 marker genes), Undinarchaeota (0.986) and UBP18 (0.986). Per phylum:
`results/phyla_*.tsv`; per marker: `results/markers_*.tsv`.

## Errors

**False positives of version 1 (whole genomes: 462; 346 extra copies, 116 lone calls).** 326
of the 346 extra copies score less than 1.25 times the model's cutoff
(`results/fp_margin_genome.txt`). TIGR00382 (ClpX) alone gives 176, then TIGR02397 (DnaX, 71),
TIGR01082 (MurC, 51), TIGR01059 (GyrB, 25) and TIGR01951 (NusB, 18). The competition variant
removed 660 assignments; 37 families won (`results/competition_winners_genome.tsv`). The
family that beats the marker is the known paralog:

| Marker | Beaten by | Proteins |
|---|---|---|
| TIGR00382 clpX | TIGR00390 hslU | 217 |
| TIGR02397 dnaX | TIGR00678 holB | 77 |
| TIGR00431 truB | TIGR00425 CBF5 (archaeal; an off-domain call) | 68 |
| TIGR00344 alaS | TIGR03683 archaeal alaS (off-domain) | 60 |
| TIGR01082 murC | TIGR01081 mpl | 51 |
| PF04919 (DUF655) | Pfam clan competitor | 38 |
| TIGR01059 gyrB | TIGR01058 parE | 23 |
| TIGR01951 nusB | TIGR00563 rsmB | 18 |

**Version 2 on whole genomes.** Version 2 removed 623 marker assignments. The other 37 of the
variant's 660 are Pfam hits whose sequence passes GA but none of whose domains does; version 2
already drops these in its first pass, as PfamScan does. 38 false positives remain (3 extra
copies, 35 lone calls). On fragments, 553 assignments were removed and 192 false positives
remain (18 extra copies, 174 lone calls; version 1: 317 and 241).

**Misses on whole genomes (version 1: 3, version 2: 5).** Two CPR genes where our Prodigal
protein differs from GTDB's, so the sequence scores below the cutoff (TIGR00083 ribF 87.8 vs
NC 95.2; TIGR01066 rplM 19.5 vs 72.5). One uL15 locus (TIGR01071) whose protein was assigned
to uS5 (TIGR01021), because the extractor keeps one TIGRFAM marker per protein. Version 2 loses
two more to the competition:

- uL24 (TIGR01079) in GCA_002478245.1 (UBP18): our Prodigal protein starts earlier than GTDB's
  (288 vs 108 amino acids) and also covers the neighbouring uL14, which wins (TIGR01067, 169.0
  vs 124.8).
- bL17 (TIGR00059) in GCA_947170005.1 (Elusimicrobiota): GTDB's own 472-amino-acid protein
  scores 498.2 on MreB (TIGR00904) and 64.7 on bL17. GTDB-Tk's top-hit rule as published drops
  it too, so GTDB's reference pipeline must differ from GTDB-Tk here.

**Misses on fragments (version 1: 1,134; version 2: 1,137).** For version 1: 975 cells have
only partial proteins, and all 1,726 of those score below the full-length cutoff
(`diag_fn.pl`). 143 cells have no protein at the locus
(the gene lies in a dropped end piece under 1 kb, or the stub was too short to call). 16 went
to another marker. Long genes are hit hardest: TIGR02390 (archaeal RNA polymerase A') recall
0.76, TIGR03670 (archaeal rpoB) 0.81, TIGR00963 (secA) 0.84, TIGR01059 (gyrB) 0.85,
TIGR01063 (gyrA) 0.86.

## Caveats

- The truth is GTDB's pipeline, not curated biology. Where both agree on a paralog, the
  benchmark cannot see it.
- HMMER 3.2.1 here, 3.1b1 at GTDB. Bit scores differ slightly near the cutoffs.
- Version 2 follows GTDB-Tk's rules as its source states them (`gtdbtk/external/pypfam`,
  `tophit`):
  - TIGRFAM: the top hit by full-sequence bitscore, then e-value, then the smaller accession.
  - Pfam: clan overlaps resolved by rising domain i-Evalue on alignment coordinates, with
    nested families exempt.

  It differs in one detail. GTDB-Tk's domain e-values grow with the number of proteins each
  Pfam family hits in the genome; version 2 computes them at a fixed search size
  (`-Z 1 --domZ 1`), so they compare per protein. The variant written first (`compete.pl`)
  differed more: whole Pfam-A, envelope coordinates, default e-values, no nesting
  exemptions. It still gave the same tables on all 550 genomes, so these details did not
  matter here. Both search only the proteins that hit a marker. Competition can only remove
  assignments, so this equals a full search.
- The fragment scenario models contig breaks only: no chimeras, no strain mixtures, no
  assembly errors.
- Some Patescibacteria use genetic code 25, which neither GTDB-Tk nor MATAFILER4 handles.
  The two CPR misses may come from that.

## Implications for `gtdbMarkers.pl`

- Version 1 had essentially complete recall and 99.1% precision. Its false positives were
  extra paralog copies in otherwise single-copy markers, so they mostly affected multi-copy
  handling downstream.
- Version 2 (MATAF4 4.2.25) adds GTDB-Tk's competition as a second pass. Only the proteins that
  hit a marker are searched against all TIGRFAMs and the Pfam marker clans. A TIGRFAM marker is
  kept only if it is the protein's top TIGRFAM hit, and a Pfam marker only if a domain survives
  clan competition. It adds no fitted parameter. It brings whole-genome precision to 99.93% and
  agrees with GTDB on 99.96% (F1).
- The libraries live in `GTDBmarkerHMMs/competition/` (660 MB). `gtdbMarkerHMMs.pl` cuts them
  out of the GTDB-Tk reference data's own libraries (`markers/tigrfam/tigrfam.hmm`,
  `markers/pfam/Pfam-A.hmm` and `.dat`), else out of the downloaded Pfam 33.1 and TIGRFAMs 15.0.
- Cost: about 20 s per genome on one core instead of about 5 s, mostly to read the 667 MB
  TIGRFAM library once. On an assembly this is a fixed cost of about 25 s per chunk of at least
  400 competing proteins, run in parallel.
- A "decoy model" list built from the winners above is no longer needed.
- Partial genes on short contigs are the remaining recall loss. Scaling the cutoff by the
  covered model fraction would recover some, but GTDB-Tk does not do this, and it would trade
  away precision.

## Reproduce

```bash
LOCK=<optional flock file> bash docs/audits/2026-12-08/gtdb_marker_benchmark/run_all.sh \
    <work dir> <GTDB r226 release dir> <dir with prodigal and hmmsearch>
```

The GTDB release dir needs the bac120/ar53 metadata and `genomic_files_all/*_marker_genes_all_*.tar.gz`.
Local strains are optional: `STRAINS=<strains.tsv> STRAIN_DIR=<dir>`. `run_all.sh` measures the
extractor of the checkout it lives in (version 2 from MATAF4 4.2.25). The competition variant
on version 1 tables needs a 4.2.24 checkout and `V1_VARIANT=1`.

To score another extractor version on the proteins of an existing work dir:

```bash
perl gtdb_marker_benchmark/rerun_extractor.pl -bench <work dir> -repo <MATAFILER4> \
    -hmmDir <marker folder> -table GTDBmg_v2 [-lock <flock file>]
perl gtdb_marker_benchmark/score.pl -bench <work dir> -repo <MATAFILER4> -table GTDBmg_v2 -tag _v2
```

On 6 cores, the 2026-12-08 runs took:

- about 20 min to stream the GTDB marker archives once;
- 45 min for the 1100 genome runs with version 1;
- 12 min for the competition variant;
- about 1 h to rerun version 2 on the 1100 protein sets (3.6 min per 60 runs).
