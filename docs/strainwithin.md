<!-- Documentation navigation -->
[Home](../README.md) | [Quick start](quickstart.md) | [Installation](install.md) | [Configuration](configuration.md) | [Mapping files](mapping_files.md) | [Workflows](common_workflows.md) | [Examples](examples.md) | [Profiling tutorial](profiling_tutorial.md) | [Strain-within guide](strainwithin.md) | [Outputs](outputs.md) | [Flag reference](flag_reference.md) | [FAQ](FAQ.md) | [Glossary](glossary.md)

---

# Strain-within workflow guide

Quick links: [Before starting](#before-starting) | [Tutorial](#tutorial) | [`strain_within.pl` flags](#strain_withinpl-flag-groups) | [`strain_within_2.2.pl` flags](#strain_within_22pl-flags) | [Outputs to review](#outputs-to-review)

This guide covers the two strain workflow scripts (the wrapper is sometimes called `strainwithin.sh` in run notes; its repository entry point is `strain_within.pl`):

- `secScripts/MGS/strain_within.pl` prepares strain-resolved MGS inputs, filters loci and samples, submits tree jobs, and then launches postprocessing.
- `secScripts/MGS/strain_within_2.2.pl` combines completed within-MGS trees with metadata, runs `strainStats` and optional `PopGenStats`, and produces cohort-level summaries.

Normally `MGS.pl` launches `strain_within.pl` with the catalogue-specific paths already filled in. Run either script directly only when those inputs are known and a restart or targeted postprocessing operation is intended.

## Before starting

You need a completed gene catalogue (`-GCd`), a nonempty MGS guide (`-MGS`), a sample metadata map, and completed per-MGS phylogenies or the inputs from which they can be built. The wrapper derives its default output structure from the MGS guide; use `-outD` when resuming an existing strain-workflow directory.

A run with `-onlySubmit 0` rebuilds from scratch and first deletes the output directory. A custom `-outD` is deleted only if it is empty or holds the file `.matafiler-strain-workdir`, which marks it as strain output: `strain_within.pl` writes it into every output directory it uses, and `MGS.pl`'s launcher job (`LOGandSUB/strainMGS.sh`) writes it into `within_phylo` when it creates the folder. Any other directory stops the run with "Refusing to remove unowned custom output directory". Use an empty `-outD`, or create the marker file if the directory holds only earlier strain output.

Start with `-submit 0`. It validates paths and writes planned job commands without submitting them. Re-run the same command with `-submit 1` after reviewing the generated commands and scheduler configuration.

## Tutorial

### 1. Run the tree-building wrapper

The following is an illustrative direct invocation. Replace every path with paths from the current gene-catalogue run.

```bash
perl "$MF4DIR/secScripts/MGS/strain_within.pl" \
  -GCd /project/gene_catalogue \
  -MGS /project/gene_catalogue/Binning/Bin_SB/SB.clusters.core \
  -outD /project/gene_catalogue/within_phylo \
  -map2 /project/samples.map \
  -MGSabundance /project/gene_catalogue/Annotation/Abundance/MGS.matL7.txt \
  -submit 0
```

The wrapper extracts and QC-filters strain loci (Phase I), prepares each MGS tree (Phase II), waits for submitted jobs, and launches `strain_within_2.2.pl` for statistics. Use the same command with `-submit 1` to submit jobs.

By default, the wrapper builds one tree from the complete retained alignment. EPA-ng placement is **disabled**. To infer a well-covered backbone and place eligible sparse strains afterward, explicitly add `-placeOnBackbone 1`.

Split Phase-I workers share one locus model. Same-COG catalogue seeds merge into a single locus using catalogue-wide co-occurrence and synteny context, which no worker can reconstruct from its own sample slice, so the parent builds the model once over the complete cluster index and publishes it to shared scratch before submitting workers. Each worker loads that model and derives only the member contexts of its own samples. The `locus-group construction` step reports `model_source=`: `published_common_model` for the normal path, `catalogue_wide_build` for the parent that built and published it, `catalogue_wide_rebuild` when a worker had to rebuild it because the published copy was missing, and `local_build` for unsplit runs.

On Slurm, split Phase-I workers that fail validation use one shared bounded retry path. When scheduler accounting confirms `OUT_OF_MEMORY`, the affected worker's memory request doubles on its next retry, up to `-treeOOMMaxMemGB`; non-OOM failures retain the previous request. Strain BuildTree jobs request node-local scratch at five times the compressed input size, with a 20 GiB minimum, when node-local scratch is configured. When `-maxCores` is positive, a full BuildTree job requests `ceil(sqrt(submitted samples))` cores, with the existing four-core floor and `-maxCores` cap; the submitted-sample count is reused from input preparation rather than inferred from file size. EPA-only recovery remains single-threaded.

To generate only the per-locus alignments, add `-onlyMSA 1`. Each locus follows the normal localized pipeline—alignment filtering, NT backtranslation, MSAfix, and compressed checkpoint publication—and successful MGS retain the resulting non-merged `MSA/*.fna.gz` files plus `msaOnly.complete.tsv`. BuildTree exits before combined-MSA postprocessing and concatenation, while the wrapper skips phylogeny, EPA-ng placement, and `strain_within_2.2.pl`. Resume an interrupted alignment-only run with the same option plus `-onlySubmit 1`. Because no backbone exists in this mode, it cannot be combined with `-placeOnBackbone 1`.

### 2. Two independent reasons a sample leaves a tree

These are separate mechanisms and it is worth keeping them apart when reading the reports.

**Mixed strain** — extraction QC judges whether a sample describes *one* strain. A sample is flagged when at least `-minBadLociPSmpl` (3) of its loci are bad in one of two ways, and those exceed a fraction of its evaluable loci:

- unresolvable same-COG paralogs, above `-multiGeneSmplMax` (0.10);
- conspecific SNP-consensus calls, above `-conspGeneSmplMax` (0.05).

With `-excludeMixedStrainSamples 1` (the default) such samples are dropped from that MGS's tree, before any length or prevalence statistic is taken, so they cannot shift the per-locus Q90 length reference or the locus occupancy that the retained samples are judged against. Set it to `0` to keep them. **This never looks at how many loci a sample has.** Per-sample verdicts and their exact fractions are in `<MGS>/sampleQC.tsv`; run-wide counts are in `LOGandSUB/strainRecovery.tsv` (`qc_status`, `ambiguous_failure`, `conspecific_failure`) and in `selection_attrition.tsv` (`qc_excluded_samples`, `qc_excluded_sequences`, `qc_emptied_loci`).

**Too little data** — a clean but sparse sample is judged only by coverage, and it is never flagged as mixed strain. Two gates act in sequence, and it is worth knowing which one is the policy:

- `-MGSminGenesPSmpl` (8) during extraction is a cheap absolute prefilter. It only avoids writing and aligning records that could not clear any inclusion threshold; it cannot tell three well-covered loci from eight fragments, because at that point nothing is aligned yet.
- `-GenesPerSpecies`, `-relativeNTFraction` and `-NTfiltCount` at tree time are the **primary inclusion policy**. A cheap candidate-stage screen avoids aligning samples that cannot possibly pass, then the policy is checked again on the final overlap-filtered concatenation after locus QC. With `-enforceSampleCoverage 1` (the default) a sample failing the exact final counts is removed; with `-placeOnBackbone 1` it is deferred to EPA-ng placement instead.

`-minLociPerMGS` (8) is a third, unrelated threshold: the distinct loci an MGS needs before a tree is attempted at all. It used to share `-MGSminGenesPSmpl`'s value even though it asks about the MGS rather than about a sample.

Before lowering `-MGSminGenesPSmpl`, inspect the retained-locus distribution — and remember that recovered samples still have to clear the tree-time thresholds, so lowering the prefilter alone changes nothing unless `-GenesPerSpecies` is lowered with it:

```bash
awk -F'\t' '$4=="too_few_after_abundance"{n[$5]++} END{c=0; for(k=7;k>=1;k--){c+=n[k]+0; printf "%d loci: %8d rows | -MGSminGenesPSmpl %d recovers %d\n", k, n[k]+0, k, c}}' LOGandSUB/strainRecovery.tsv
```

### 3. Choose sample-inclusion stringency

These values control inclusion after locus QC. `-GenesPerSpecies` is the relative retained-locus floor, `-relativeNTFraction` is the relative informative-nucleotide floor, and `-NTfiltCount` is an absolute informative-nucleotide floor. Larger values retain fewer, better-covered strains. The exact final decision is reported in `<MGS>/phylo/final_alignment_sample_qc.tsv`; for nucleotide trees `informative_positions` and `informative_nt` are identical, while amino-acid positions are converted to nucleotide equivalents for the thresholds.

Per-locus QC and MSA inclusion now share a `0.4` default gate. Unless explicitly supplied, `-GeneLengthIncludeMin` inherits the final `-GeneLengthMin` value, including a custom value given on the command line. You can still set `-GeneLengthIncludeMin` lower to recover partial observations after QC, but that is an explicit opt-in; recovered-only observations do not increase the QC locus/NT totals that admitted the sample and remain subject to MSAfix and post-alignment QC.

Within-species post-alignment QC also enables MSAfix's isolated sequence-outlier masker. It removes a complete sample record from one locus only when that record has enough comparable sites, exceeds both an absolute divergence floor and a within-locus modified-Z threshold, and the candidate set covers no more than 10% of evaluable ingroup sequences. A larger divergent set is retained as a possible biological subgroup. The configured outgroup is excluded from the detection cohort and can never be removed. Use `-postAlignmentSequenceOutlierMask 0` to disable this step; `phylo/post_alignment_sequence_outliers.tsv` records masked candidates and divergent groups retained by the 10% safeguard.

#### Lenient inclusion

Use this only when sparse sampling is expected and you will inspect the resulting coverage/attrition reports carefully.

```bash
  -MGSminGenesPSmpl 5 \
  -GeneLengthMin 0.20 \
  -GeneLengthIncludeMin 0.20 \
  -GenesPerSpecies 0.10 \
  -relativeNTFraction 0.05 \
  -NTfiltCount 0 \
  -treeLocusBudget 400
```

This lowers the per-sample locus and relative-NT gates but leaves locus QC active. It does not enable EPA-ng placement; add `-placeOnBackbone 1` only if sparse strains should be placed against a backbone.

#### Conservative inclusion

Use this when the primary tree should contain only well-supported strains.

```bash
  -MGSminGenesPSmpl 15 \
  -GeneLengthMin 0.50 \
  -GeneLengthIncludeMin 0.50 \
  -GenesPerSpecies 0.35 \
  -relativeNTFraction 0.20 \
  -NTfiltCount 10000 \
  -treeLocusBudget 400
```

These are example presets, not universal biological cutoffs. Inspect `phylo/selection_attrition.tsv`, `phylo/gene_length_filter.samples.tsv`, and the sample-attrition reports before choosing a preset for a new cohort. Taxon-aware diagnostics apply only when that optional selector is enabled (or when rate-partition auditing is active).

### 4. Enable optional sparse-strain placement

Placement is separate from basic sample inclusion. It requires an IQ-TREE backbone and enough overlap with that backbone.

```bash
  -placeOnBackbone 1 \
  -strictBackboneFraction 0.35 \
  -placementGenesPerSpecies 0.04 \
  -placementRelativeNTFraction 0.03 \
  -placementMinOverlap 10000 \
  -epaThreads 2
```

`-placeOnBackbone 1` is opt-in. Eligible sparse strains are placed with EPA-ng; samples that fail the placement coverage or overlap checks stay excluded from the published tree. With `-placeOnBackbone 0` (the default), `-strictBackboneFraction`, `-strictBackboneMinSamples`, and every `-placement*`/EPA-specific filter are inactive; the ordinary tree-inclusion and locus-QC settings still apply. `-redoEPAfilter 1` is a resume-only operation for refreshing retained EPA placement filtering and requires `-placeOnBackbone 1`.

### 5. Redo statistics only

Run the second script directly when trees already exist and only R-based summaries need recomputation:

```bash
perl "$MF4DIR/secScripts/MGS/strain_within_2.2.pl" \
  -GCd /project/gene_catalogue \
  -FMGdir /project/gene_catalogue/within_phylo \
  -map /project/samples.map \
  -MGSmatrix /project/gene_catalogue/Annotation/Abundance/MGS.matL7.txt \
  -submit 1 \
  -redoStrainStats 1
```

Use `-redoPopGenStats 1` instead to redo only population-genetic statistics. It requires `-popGenStats 1`. `-reSubmit 1` remains the broad reset: it clears all within-MGS postprocessing state and both statistics types.

### 6. Test distance matrices against the strain phylogeny

`-DistanceTests` takes a comma-separated list of distance matrices, for example geographic distances between participants or differences in their diet. For every MGS, MG-STK's `strainStats.R` compares each matrix with the strain phylogeny's distances in Mantel tests (Spearman and Pearson). Both `strain_within.pl` and `strain_within_2.2.pl` accept the option:

```bash
perl "$MF4DIR/secScripts/MGS/strain_within.pl" ... \
  -DistanceTests /project/meta/geo_km.tsv,/project/meta/diet.tsv \
  -mantelPerms 999
```

- **File format.** Each matrix is square and tab-separated, with a header row and row names in its first column. It needs at least two individuals that also occur in the tree.
- **Individuals, not samples.** The rows and columns are individual IDs: the map's `AssmblGrps2` column, or `AssmblGrps` if there is none. For an individual with several samples in a tree, one sample is chosen at random (seed 1), and the same sample is used for every matrix of that MGS.
- **Names.** Each matrix's results are named after its file: the file name without its extension, with `.` replaced by `_` (`geo_km.tsv` → `geo_km`). The wrappers check the files when they start, pass them on as absolute paths, and refuse two files that would get the same name.
- **Results.** `<MGS>/within/mantel_results.tsv` (one row per matrix), the result store `strainStats.output.Rds`, and the columns `<name>.mantel.spearman.coeff`, `.spearman.pval`, `.pearson.coeff` and `.pearson.pval` in the strain statistics.
- **Permutations.** `-mantelPerms` sets the permutations of these Mantel tests and of the Mantel tests of the `-DiscTests` variables. `-permanovaPerms` sets those of the PERMANOVA (`-DiscTests`) and phylogenetic-signal (`-ContTests`) tests. If an option is not given (or is `0`), MG-STK's default applies: 9999 for PERMANOVA, and the PERMANOVA count for Mantel.
- **MG-STK version.** These three options need an MG-STK from 14 August 2026 or later (commit `1bec70a`). The wrappers pass an option on only when it is set, so runs without them also work with older MG-STK versions.
- **Existing results.** MGS that already have `strainStats.output.Rds` are not analysed again. To add matrices to a finished run, call `strain_within_2.2.pl` as in step 5 with `-redoStrainStats 1 -DistanceTests ...`.

## Reading the recovery and sample reports

The unit of recovery is a **sample–MGS pair**: SNP-consensus gene sequences from one metagenomic sample assigned to one MGS. An MGS can have many such pairs, and one sample can contribute to many MGS. These observations are not assembled MAGs or SemiBin bins. A **locus** is a selected gene/locus group; counts across pairs are sample–locus observations, not unique catalogue genes.

The summary separates three stages:

| Stage | What is counted | Interpretation |
|---|---|---|
| Extraction | Recovered or filtered sample–MGS pairs | Recovered pairs pass the extraction locus minimum and have sequences written for alignment. Mixed-strain flags can still lead to later exclusion. Only evaluated pairs are counted; the denominator is not all samples × all selected MGS. |
| Localized MSA (`-onlyMSA 1`) | Distinct ingroup samples with informative sequence in at least one retained primary locus alignment | A sample counts once per MGS, regardless of its number of loci. Outgroups, fully masked records, protein copies of nucleotide alignments, and synonymous/nonsynonymous subsets do not inflate the count. Combined-alignment filtering and tree inference have not run. |
| Tree input | Samples selected for inference or optional placement | These are selection counts. Check `output_status` separately for completed trees, pending placement, or missing output. |

In older summaries, `recovered_MAGs.genes_gt_2000` means **recovered sample–MGS pairs with strictly more than 2,000 retained loci at extraction**. Thus the supplied example's `70845` represents 70,845 pairs, not 70,845 assembled genomes or necessarily that many distinct samples. All `>N` thresholds are cumulative and overlap. The new machine-readable name is `recovered_pairs.loci_gt_2000`, under the `recovery` scope in `strainSelectionAttrition.tsv`. Mean and median locus counts also refer to the extraction stage.

The `single_strain` and `mixed_strain` labels are extraction QC verdicts; they do not count unique strains or guarantee final inclusion. Likewise, `too_few_after_abundance` means that too few loci remain at the check after abundance filtering. It includes pairs that already had fewer than the minimum before this filter; it does not establish that abundance filtering alone caused their loss.

`LOGandSUB/strain_within.summary.log` contains the concise run summary and paths to the detailed reports. STDOUT prints the same summary once, without replaying the histograms and paths from each report. Submission eligibility is saved separately from observed output completion. MSA-only completion messages distinguish missing/incomplete job outputs from successful processing and from `-submit 0` command generation.

| Report in `LOGandSUB/` | Use |
|---|---|
| `strainRecovery.tsv` | Per-pair extraction outcome, reason, retained loci, and mixed-strain QC flags. Its existing columns and values remain compatible. |
| `strainSampleStats.tsv` / `strainSampleStats.summary.tsv` | Per-sample and per-worker extraction counters, including the original encoded locus histogram. Saved sample-processing totals describe that Phase-I run; a subset resume's recovery summary is restricted to the selected MGS. |
| `strainSelectionAttrition.tsv` | Exact recovery thresholds and QC totals, extraction filter totals, submission dispositions, and per-MGS alignment/tree attrition totals. Each aggregated metric retains its contributing-report count. |
| `strainMGSSampleCounts.tsv` | One row for every selected MGS. Existing columns remain in place; appended fields identify `msa_samples`, `sample_count_stage`, `output_status`, and the completion-marker fingerprint used to reuse counts. |
| `strainMGSSampleHistogram.tsv` | One applicable distribution (`msa` or ordinary `tree`), or separate `backbone` and `placement` distributions when placement is enabled. `counted_MGS` and `missing_MGS` make the denominator explicit. |
| `strainGeneLengthFilter.samples.tsv` | Sample-level length-filter counts and MGS-qualified gene lists. These are filter-stage audits, not final MSA sample counts. |
| `tree_job_outcomes.tsv` / `tree_input_resolution.tsv` | Job output checks versus input readiness. Filenames retain their historical `tree` prefix in MSA-only mode. Ready input or an eligible job does not establish completed output. |

In the sample-count table, `NA` means unavailable or inapplicable. For MSA-only runs, backbone, placement, and excluded-sample counts are `NA`; `included_samples` equals the measured `msa_samples`. Terminal insufficient-data MGS contribute zero to the applicable histogram, while missing measurements are excluded from its denominator. Tree-mode `included_samples` is the sum of selected backbone and placement samples, not a verified count of tips in the final tree. The historical `backbone_samples` column also holds ordinary inference samples when placement is off; the histogram labels this role `tree`.

New MSA-only jobs write their measured sample counts into `msaOnly.complete.tsv` and publish `phylo/selection_attrition.tsv` before exiting. Older completed outputs remain reusable without a migration or alignment scan. The wrapper uses counts saved in the completion marker, or previously measured counts from `strainMGSSampleCounts.tsv` when its marker fingerprint still matches. Otherwise the sample count is `NA`; it is not inferred from extraction counts or reconstructed by rereading every alignment. A normal resume can still retry incomplete MGS jobs; it is not a statistics-only operation.

Completion checks use the requested MSA marker and retained locus files, or a nonempty `treeDone.sto` and the selected program's primary tree. Existing marker formats and plain/gzipped tree files remain supported. Completed outputs no longer require the intermediate extraction inputs that BuildTree may have cleaned up. The final input-resolution report uses `msa_output_complete` or `tree_output_complete` for these cases, with input states `not_required`; unfinished inputs are refreshed after jobs finish. A retained backbone with valid EPA inputs can be `placement_retry_ready`, including older runs without a pending marker.

`strain_within.state.tsv` keeps the existing columns (`status`, `stage`, `timestamp`, `pid`, `reason`). Status distinguishes `running`, `completed`, `failed`, `partial` (repair or missing job outputs), and `planned` (submission disabled). A partial result preserves the existing successful controller exit code and completed outputs; check the status and diagnostic tables when deciding whether further work remains. Completion here describes the controller and its per-MGS jobs; downstream cohort analysis has its own submitted job.

The controller audit adds no sequence-content checks or catalogue scans on resume. Completed MGS bypass extraction-sidecar and scratch-input checks; only unfinished MGS refresh their input state. EPA resource sizing uses alignment size in MiB consistently and retains the existing memory floors, caps, and retry escalation.

## `strain_within.pl` flag groups

This is a task-oriented summary. See the [complete `strain_within.pl` flag reference](flag_reference.md#strain_withinpl) for every parsed option, type and source default.

| Group | Important flags | Purpose |
|---|---|---|
| Inputs and execution | `-GCd`, `-MGS`, `-outD`, `-map2`, `-MGSabundance`, `-submit`, `-submissionMode` | Define catalogue inputs, output location, metadata, abundance matrix, and submission mode. |
| Resume and redo | `-onlySubmit`, `-onlyMSA`, `-redo` | Resume completed work normally, stop after localized per-locus MSAs, or explicitly rebuild tree outputs, incomplete inputs, or all selected results. |
| Extraction QC | `-maxGenes`, `-treeLocusBudget`, `-MGSminGenesPSmpl`, `-GeneLengthMin`, `-GeneLengthIncludeMin`, `-multiGeneSmplMax`, `-conspGeneSmplMax`, `-excludeMixedStrainSamples`, `-minLociPerMGS` | Use one 40% locus-length gate for QC and MSA inclusion by default; a lower explicit inclusion gate opts into partial-locus recovery. Set `-maxGenes 0` to remove only the gene-count cap; QC remains active. |
| Tree inclusion | `-GenesPerSpecies`, `-relativeNTFraction`, `-NTfiltCount`, `-enforceSampleCoverage`, `-taxonAwareLocusSelection`, `-taxonAwareRescueMinPrevalence` | The primary sample-inclusion policy. Hard 30%-of-Q90 locus prevalence filtering is the default; taxon-aware locus selection is opt-in. |
| Post-alignment QC | `-postAlignmentSequenceOutlierMask` | Remove only isolated, strongly divergent ingroup records from individual loci during MSAfix QC. Enabled by default; set to `0` to disable. |
| Sparse placement | `-placeOnBackbone`, `-strictBackboneFraction`, `-placementGenesPerSpecies`, `-placementRelativeNTFraction`, `-placementNTfiltCount`, `-placementMinOverlap`, `-epaThreads` | Optional EPA-ng placement controls. Off by default; enable with `-placeOnBackbone 1`. When disabled, all other options in this group are inactive. |
| Mosaic/outgroups | `-mosaicLoci`, `-mosaicMGS`, `-prepareMosaicLoci`, `-outgroupCoreMinLoci`, `-preferredCoreGenes` | Manage Mosaic discovery and choose broadly supported outgroup loci. |
| Tree resources | `-maxCores`, `-selfMemGb`, `-mosaicMemGb`, `-treeOOMMaxMemGB`, `-rateMergePartitions` | Set scheduler and tree-inference resources. |
| Downstream analyses | `-popGenStats`, `-popGenCategory`, `-popGenStrictOutgroup`, `-popGenGeneticCode`, `-popGenCodonStart`, `-popGenSeed`, `-individualVar`, `-DiscTests`, `-ContTests`, `-DistanceTests`, `-permanovaPerms`, `-mantelPerms` | Forward population-genetic and association-analysis configuration to postprocessing. |

The `-redo` values are deliberately short: `-redo tree` deletes and rebuilds tree-stage outputs while reusing complete inputs, `-redo input` rebuilds missing or incomplete strain inputs and their dependent trees, and `-redo all` deletes and rebuilds all strain inputs and trees for the selected MGS. The default is `-redo none`. Combine a redo with `-MGSsubset` to restrict it to explicit MGS identifiers.

## `strain_within_2.2.pl` flags

This table covers the options normally used for restarts and analysis. See the [complete `strain_within_2.2.pl` flag reference](flag_reference.md#strain_within_22pl) for every parsed option.

| Flag | Default | Purpose |
|---|---:|---|
| `-GCd`, `-FMGdir`, `-map`, `-MGSmatrix` | required | Gene catalogue, within-phylogeny directory, sample map, and MGS abundance matrix. |
| `-submit` | `1` | Submit analyses; use `0` to generate a dry-run plan. |
| `-cores`, `-Hcores` | `4`, `12` | Standard R-analysis cores and heavy downstream-analysis cores. |
| `-popGenStats` | `0` | Enable per-MGS population-genetic analysis. Off by default: PopGenStats is much slower than the strain statistics, so ordinary runs produce `strainStats` only. |
| `-popGenSubsample` | `10,20,30,100,200,500` | Subsample sizes used by PopGenStats. |
| `-popGenCategory` | empty | Metadata columns whose levels each receive their own population-genetic analysis (`popGenStats.R --category`). Requires `-popGenStats 1`. |
| `-popGenStrictOutgroup` | `0` | Require the requested outgroup for population-genetic analysis. |
| `-popGenGeneticCode`, `-popGenCodonStart`, `-popGenSeed` | `1`, `1`, `1` | Genetic-code, codon-start, and reproducibility settings. |
| `-reSubmit` | `0` | Broadly clear and redo within-MGS postprocessing and both summary types. |
| `-redoStrainStats` | `0` | Redo only `strainStats`, its combined overview, and dependent network/treeWAS/figure checkpoints. |
| `-redoPopGenStats` | `0` | Redo only `PopGenStats` stores and population summaries; requires `-popGenStats 1`. |
| `-individualVar`, `-familyVar`, `-groupStabilityVars`, `-DiscTests`, `-ContTests` | empty except `individualVar=AssmblGrps` | Metadata columns used by population genetics, stability, and association analyses. |
| `-DistanceTests` | empty | Distance matrices tested against each strain phylogeny with Mantel tests; see [step 6](#6-test-distance-matrices-against-the-strain-phylogeny). |
| `-permanovaPerms`, `-mantelPerms` | MG-STK default | Permutations of the PERMANOVA/phylogenetic-signal tests and of the Mantel tests. |

## Outputs to review

- `<FMGdir>/Results/strainStats.tsv`: combined strain-statistics overview.
- `<FMGdir>/Results/popGenStats.tsv` and `popGenStats.subsamples.tsv`: population-genetic overviews when enabled.
- `<MGS>/within/strainStats.output.Rds` and `popGenStats.output.Rds`: durable per-MGS result stores.
- `<MGS>/within/mantel_results.tsv`: Mantel tests of the `-DistanceTests` matrices against the strain phylogeny, when given.
- `<MGS>/phylo/gene_length_filter.samples.tsv`: per-sample counts and gene lists for both length gates and MSA recovery.
- `<MGS>/phylo/final_alignment_sample_qc.tsv`: exact per-sample informative loci/positions after final locus and overlap QC, the applied relative/absolute thresholds, and whether the sample was retained, excluded, or deferred to backbone placement.
- `<MGS>/phylo/post_alignment_sequence_outliers.tsv`: per-sample/per-locus MSAfix divergence decisions, including isolated records that were masked and larger divergent groups retained by the anti-clade safeguard.
- `<MGS>/phylo/taxon_aware_diagnostics.tsv` and `selection_attrition.tsv`: retained-locus and sample-inclusion decisions, including `qc_excluded_samples` (mixed strain) and `coverage_excluded_samples` (below the inclusion thresholds).
- `<MGS>/phylo/taxon_aware_backbone_eligibility.tsv`: per-sample selected loci, informative NT, and the thresholds they were judged against.
- `<MGS>/sampleQC.tsv`: per-sample mixed-strain verdict with its ambiguous and conspecific locus fractions.
- `<FMGdir>/LOGandSUB/strainGeneLengthFilter.samples.tsv`: run-wide sample report with MGS-qualified dropped/recovered gene lists.
- `<FMGdir>/Results/networks/` and `<FMGdir>/Results/GeneEnrich/`: downstream network and treeWAS results. Significant-phylogeny PDFs and their `phyloFigures.sto` checkpoint are also published under `<FMGdir>/Results/`.

For the full tree-engine option reference, see [BuildTree5 flags](flag_reference.md#buildtree5pl). For generic output locations, see [Outputs](outputs.md).
