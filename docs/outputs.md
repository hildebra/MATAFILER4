<!-- Documentation navigation -->
[Home](../README.md) | [Quick start](quickstart.md) | [Installation](install.md) | [Configuration](configuration.md) | [Mapping files](mapping_files.md) | [Workflows](common_workflows.md) | [Examples](examples.md) | [Profiling tutorial](profiling_tutorial.md) | [Strain-within guide](strainwithin.md) | [Outputs](outputs.md) | [Flag reference](flag_reference.md) | [FAQ](FAQ.md) | [Glossary](glossary.md)

---

# MATAFILER4 outputs

MATAFILER4 creates many intermediate and final files. For most downstream analyses, start with the following outputs.

## Start here: primary files

| Output | Typical location | Use first for |
|---|---|---|
| `metagStatsReport.html` | `#OutPath/#RunID/` | Browser-based run overview and QC. |
| `metagStats.txt` | `#OutPath/#RunID/` | Text summary of run completion and sample statistics. |
| `Matrix.mat.scaled.gz` | Gene catalog directory passed to `geneCat.pl -GCd` | Normalized gene abundance matrix. |
| `Matrix.mat.gz` | Gene catalog directory passed to `geneCat.pl -GCd` | Raw gene count matrix. |
| Functional abundance matrices | Gene catalog annotation folders or `pseudoGC/`, depending on workflow | KEGG, eggNOG, CAZy, ARG and other functional profiles. |
| MGS abundance and taxonomy tables | Gene catalog MGS/MAG output folders | Genome-resolved and species-level interpretation. |
| Sample-level `LOGandSUB/` | `#OutPath/#RunID/<SmplID>/LOGandSUB/` | Debugging failed or incomplete jobs. |

## Completion checklists

### Assembly-dependent MATAF4.pl run

```text
#OutPath/#RunID/metagStats.txt
#OutPath/#RunID/metagStatsReport.html
#OutPath/#RunID/<SmplID>/MF4.sentinel.<SmplID>.json
#OutPath/#RunID/<SmplID>/assemblies/
#OutPath/#RunID/<SmplID>/assemblies/metag/genePred/
#OutPath/#RunID/<SmplID>/assemblies/metag/ContigStats/
#OutPath/#RunID/<SmplID>/mapping/
```

### Gene catalog run

```text
<GCd>/compl.incompl.95.fna
<GCd>/compl.incompl.95.prot.faa
<GCd>/Matrix.mat.gz
<GCd>/Matrix.mat.scaled.gz
<GCd>/Anno/
<GCd>/Bin_<binner>/ (e.g. Bin_SB/, Bin_SC/)  # when MAG/MGS processing was enabled
```


This page summarizes where MATAFILER4 writes its major outputs and which files are most useful for downstream analyses. MATAFILER4 can run in assembly-dependent and assembly-independent modes, so not every file listed here is produced in every run.

## Quick output map

| Output class | Typical location | What it contains | Usually used for |
|---|---|---|---|
| Run-level output | `#OutPath/#RunID/` | Sample folders, logs, assembly-independent profiles, and run summaries | Checking run completion; finding sample-level outputs |
| Sample assemblies | `#OutPath/#RunID/<SmplID>/assemblies/` | Assembly FASTA files, assembly statistics, filtered scaffolds | Assembly QC; input for gene prediction and binning |
| Gene predictions | `#OutPath/#RunID/<SmplID>/assemblies/metag/genePred/` | Nucleotide and amino-acid genes, GFF files, per-contig gene tables | Building the gene catalog; linking genes back to contigs |
| Contig and gene coverage | `#OutPath/#RunID/<SmplID>/assemblies/metag/ContigStats/` | Coverage, GC, k-mer, marker-gene and per-gene statistics | Abundance estimation; binning; QC |
| Read mappings | `#OutPath/#RunID/<SmplID>/mapping/` | Read-to-assembly mappings, normally CRAM/SAM/BAM-derived files | Coverage estimation; troubleshooting mapping |
| Assembly-independent profiles | `#OutPath/#RunID/pseudoGC/` and related run folders | miTAG, mOTUs, MetaPhlAn, Kraken2 and functional read-based profiles, depending on flags | Taxonomic/functional profiling without assembly |
| Gene catalog | Path given to `geneCat.pl -GCd` | Non-redundant genes, gene abundance matrices, annotations and MGS outputs | Main integrated gene-level analysis |
| Functional annotations | `<gene_catalog>/Anno/Func/` | KEGG, eggNOG, CAZy, ARG and other functional abundance matrices | Functional interpretation |
| Taxonomic annotations | `<gene_catalog>/Anno/Tax/` | Taxonomic abundance matrices from gene-level or MGS-level assignments | Taxonomic interpretation |
| MAG/MGS output | `<gene_catalog>/Bin_<binner>/` (`Bin_SB/` for SemiBin, `Bin_SC/` for SCGBinner, ...; older catalogs: `Binning/`) | MAG/MGS clusters, quality estimates, taxonomies, phylogenies, MGS abundance matrices | Genome-resolved analysis and strain/species tracking |

## General conventions

Most final result tables are tab-separated feature abundance matrices. Rows are features, columns are samples, and values are abundances or counts. Features can be genes, functions, taxa, MAGs, MGS, or marker genes.

Common conventions:

- `*.mat*` usually denotes a matrix.
- `*.gz` files are gzip-compressed. Files MATAFILER4 compresses itself are BGZF (written by `bgzip`): any gzip tool (`zcat`, `gzip -d`, `pigz -d`) reads them, and they can be indexed for random access (`bgzip -r`, `samtools faidx` for FASTA). Files written directly by external tools, such as `sdm`'s filtered reads, are plain gzip.
- `L0`, `L1`, `L2`, etc. denote hierarchical levels. `L0` is usually the most specific level and higher numbers are broader summaries, unless a tool-specific file states otherwise.
- `?` usually denotes an unknown or unresolved assignment at a given level.
- `-1` usually denotes unassigned genes or reads.
- `*.scaled*` matrices are normalized, commonly so that each sample column sums to 1.
- Raw or intermediate assignment files are useful for debugging, but summarized matrices are usually preferable for downstream analysis.

## Run-level output directory

The main run directory is defined by the mapping file:

```text
#OutPath /path/to/output_base
#RunID   run_name
```

The run-level output is therefore:

```text
#OutPath/#RunID/
```

This directory typically contains one subdirectory per sample, global log and submission folders, and outputs from assembly-independent profiling. Each sample directory is named after the `#SmplID` value from the mapping file, so the choice of sample IDs affects all downstream file names and matrix column names.

## Sample-level assembly outputs

For an assembly-dependent run, each sample or assembly group receives its own output folder:

```text
#OutPath/#RunID/<SmplID>/
```

Common subdirectories are:

```text
assemblies/
input_fil.txt
input_raw.txt
LOGandSUB/
mapping/
```

The exact files depend on the run flags. A minimal completed assembly usually contains the assembly FASTA files, assembly statistics, contig statistics, gene predictions and mapping-derived coverage information.

### Sample completion sentinel

After every requested sample output and final cleanup check succeeds, or an empty, empty-after-cleaning, or too-small sample reaches its terminal cleanup, MATAFILER4 atomically publishes:

```text
#OutPath/#RunID/<SmplID>/MF4.sentinel.<SmplID>.json
```

This versioned JSON record is the authoritative closed-sample marker. It keeps only independently useful state: the sample identity, the requested-workflow signature, terminal outcome and input sizes, assembly presence, per-component output checks, compact statistics-family status, and the complete `DIR` plus named values needed for the sample row in `metagStats.txt`. Contract inventories, per-field availability copies, component status strings, and workflow-specific summary booleans are intentionally omitted because they are derivable from those records.

Every matched file check records `size_bytes`; checks with alternative paths also record the matched path. If a valid sentinel for an already-complete sample lacks a recorded size, the next visit refreshes only the component evidence and rewrites the JSON while reusing its cached metagStats values. It does not rerun sample statistics collection. Later loop visits can therefore confirm completion with one small read, and run-level summary generation does not rescan sample outputs or large log files.

MATAFILER4 removes the sentinel before proceeding when the workflow signature changes, a redo request is active, or the record is invalid. ContigStats, SNP, and binner entry points also remove it before modifying sample outputs; assembly-group binning invalidates every member sample. The sentinel is recreated only after the full completion and cleanup gate passes again. It should not be created or edited manually.

If SDM quality/host filtering leaves no primary FASTQ records, MATAFILER4 writes `SMPL.empty` with the reason `cleaned_primary_reads_empty`, closes the sample as `skipped_cleaned_empty`, and omits it from assembly work. MEGAHIT also checks the actual cleaned FASTQ content at runtime, so a nonzero gzip header alone cannot produce an empty assembly.

### `assemblies/`

The `assemblies/` directory contains the metagenomic assembly and assembly statistics. Common files include:

| File | Meaning |
|---|---|
| `scaffolds.fasta.gz` | Final scaffold FASTA, often compressed. |
| `scaffolds.fasta.filt.gz` | Scaffold FASTA after length filtering. |
| `AssemblyStats.txt` | Assembly statistics for the full assembly. |
| `AssemblyStats.500.txt` | Assembly statistics after filtering to scaffolds above the configured length threshold, often 500 bp. |
| `AssemblyStats.ini.txt` | Assembly statistics before scaffold length filtering. |
| `ass.done.sto` | Stone/checkpoint file indicating that the assembly step finished. |
| `preassmblDone.sto` | Stone written after the pre-assembly stage of a hybrid (`-assembleMG 5`) run. |
| `metag/` | Main assembly post-processing directory. |

### `assemblies/metag/ContigStats/`

`ContigStats/` stores abundance and sequence-composition files used by later steps, especially binning and gene catalog construction.

Common files include:

| File | Meaning |
|---|---|
| `Coverage.pergene` | Per-gene coverage estimated from mapped reads. |
| `Coverage.count_pergene` | Per-gene read counts. |
| `Coverage.median.pergene` | Median per-base coverage per gene. |
| `Coverage.percontig` | Per-contig coverage. |
| `Coverage.median.percontig` | Median per-base coverage per contig. |
| `Coverage.window` | Coverage in windows across contigs. |
| `GeneStats.txt` | Summary statistics for predicted genes. |
| `FMG` | Forty universal marker genes used in several MATAFILER routines (fetchMG): `FMGids.txt` (protein and COG) and the stone `FMG.sto`. |
| `GTDBmg` | GTDB bac120/ar53 marker genes: `marker_genes_meta.tsv` (protein, marker, `BAC`/`AR`/`BOTH`, e-value, bitscore). A protein keeps its best Pfam and its best TIGRFAM marker that survive GTDB-Tk's competition against the other TIGRFAM and Pfam clan families. The stone `marker_genes.sto` records the extractor version, the GTDB release, the model fingerprint and how many assignments the competition removed. See [Configuration](configuration.md#gtdb-marker-hmms). |

`FMG/`, `GTDBmg/`, the GC and k-mer files and `microsat.txt` belong to the assembly and sit in the
assembly's `ContigStats/` (for a co-assembly, in `AssmblGrp_<group>/metag/ContigStats/`). An empty
marker table with its stone is a finished result: the assembly has no such marker genes.
| `ess100genes` | Essential marker-gene set. |
| `scaff.GC.gz`, `scaff.pergene.GC3.gz` | GC and codon-position GC statistics. |
| `scaff.4mer.gz`, `scaff.pergene.4mer.gz` | k-mer composition statistics. |

### `assemblies/metag/genePred/`

`genePred/` contains the predicted genes for the sample assembly.

| File | Meaning |
|---|---|
| `genes.shrtHD.fna` | Nucleotide sequences of predicted genes with MATAFILER-shortened headers. |
| `proteins.shrtHD.faa` | Amino-acid sequences of predicted proteins with MATAFILER-shortened headers. |
| `genes.gff` | GFF file linking predicted genes to their contigs and coordinates. |
| `genes.per.ctg` | Number and identity of genes per contig. |

The shortened gene headers are important because they encode the sample, contig and gene position. A typical header has the form:

```text
>DLF0001__C1263_L=114017=_35
```

This identifies the originating sample (`DLF0001`), the contig (`C1263`), the contig length (`L=114017`) and the gene number on that contig (`35`). These identifiers allow MATAFILER to trace genes back from the gene catalog to individual samples and contigs.

### `mapping/`

The `mapping/` directory stores sample-named read mappings to the assembly, usually in compressed alignment formats such as CRAM. If `-saveReadsNotMap2Assembly 1` was used, unmapped reads are saved in a subdirectory such as:

```text
mapping/unaligned/
```

Next to each mapping, `<SmplID>-smd.reference.stat` (and `<SmplID>.sup-smd.reference.stat` for support reads) records the size and modification time of the assembly file it was mapped to. When a rerun finds that the assembly has changed since (for example a hybrid preassembly replaced by the final assembly, or a rebuilt assembly with the same contig prefix), MATAFILER compares the contig names and lengths in the BAM/CRAM header with the assembly. If they differ, it deletes the mapping with its coverage, SNP and SV results and maps the sample again. A matching mapping gets a `verified` line in this file, so later passes skip the comparison.

A sample is ready to be incorporated into a gene catalog when assembly, gene prediction, contig statistics and mapping-derived coverage outputs are complete.

## Gene catalog outputs

The gene catalog output directory is not automatically the same as `#OutPath/#RunID/`. It is set when running `geneCat.pl`, for example:

```bash
perl $MF4DIR/secScripts/geneCat.pl \
  -map /path/to/mapping_file.map \
  -GCd /path/to/results/genecat \
  -mem 200 -cores 24 -clusterID 95
```

The directory passed to `-GCd` stores the integrated gene catalog and its derived summaries.

### Core gene catalog files

Every current catalog also stores two durable workflow descriptors under
`LOGandSUB/`:

| File | Meaning |
| --- | --- |
| `inmap.txt` | Map manifest. It contains one relocatable catalog-local `map.N.txt` path per line, so catalogs constructed from multiple mapping files retain the complete ordered set. Older single-map catalogs whose `inmap.txt` is itself a mapping table remain readable. |
| `catalog.sha256` | Persistent catalog identity. The same SHA-256 value is reused by MGS and strain workflows, including after the complete catalog directory is moved. |

`GCmaps.inf` is still emitted as a write-only, comma-separated compatibility and
logging artifact, but current code does not read it. Existing catalogs that have
`map.N.txt` copies but no `inmap.txt` are migrated automatically when their maps
are next resolved.

| File | Meaning |
|---|---|
| `compl.incompl.95.fna` | Nucleotide representation of non-redundant genes clustered at 95% identity. |
| `compl.incompl.95.prot.faa` | Amino-acid representation of the same clustered genes. |
| `*.GC` | GC content for gene catalog entries. |
| `*.kmer` | k-mer frequencies for gene catalog entries. |
| `*.length` | Gene lengths. |
| `Matrix.mat.gz` | Main gene abundance matrix: read counts per gene per sample. |
| `Matrix.mat.scaled.gz` | Normalized gene abundance matrix, typically with each sample column summing to 1. |
| `Matrix.mat.sum` | Column sums of `Matrix.mat.gz`, useful for normalization checks. |
| `Matrix.FMG.mat` | Subset of the gene matrix containing universal bacterial marker genes. |
| `Mat.cov.mat.gz` | Gene coverage matrix, typically reads mapped per gene length. |
| `Mat.med.mat.gz` | Median per-base coverage matrix for genes. |

For routine biological interpretation, the summarized taxonomic, functional and MGS-level matrices are usually more convenient than the raw full gene matrix.

## Functional annotation outputs

Functional annotations are usually stored in:

```text
<gene_catalog>/Anno/Func/
```

MATAFILER can summarize functional annotations from several databases. Common prefixes include:

| Prefix | Database / category |
|---|---|
| `KGM` or `KEGG` | KEGG orthologs or modules |
| `NOG` | eggNOG |
| `CZy` | CAZy carbohydrate-active enzymes (dbCAN's CAZyDB). Levels: L0 CAZy families (`,` between the families of a multi-domain protein), L1 dbCAN substrates |
| `ABR` / `ABRc` | Antibiotic resistance annotations (`ABRc`: CARD protein homolog models) |
| `ACL` | mobile genetic elements (mobileOG-db). Levels: L0 mobileOG ID, L1 major category |
| `TCDB` | Transporter Classification Database |
| `VFA` / `VFB` | VFDB virulence factors: set A (core, experimentally verified) and set B (full dataset). Levels: L0 gene_VFID, L1 virulence factor, L2 VF category |
| `PAB`, `PTV`, `MOH` | Other optional functional databases, depending on installation and flags |

For hierarchical databases, MATAFILER writes one matrix per level, for example:

```text
CZyL0.txt
CZyL1.txt
NOG.L0.txt
NOG.L1.txt
```

`L0` is normally the most specific annotation level. Higher levels are broader summaries.

### VFDB (virulence factor) outputs

`VFA` and `VFB` are in the default `geneCat.pl -functDB` (`KGM,TCDB,CZy,ABRc,VFA,VFB`). Without the VFDB files (see *Database setup*) the default skips both sets and prints a note. Installing VFDB later adds them on the next run of an existing catalogue; only `VFA` and `VFB` are then aligned. An explicit `-functDB` that names `VFA` or `VFB` stops if the files are missing. Each set writes its own tables to `<gene_catalog>/Anno/Func/`:

| File | Meaning |
|---|---|
| `VFAL0.txt` / `VFBL0.txt` | Abundance per VFDB gene, named `gene_VFID` (e.g. `ssaQ_VF0036`). |
| `VFAL1.txt` / `VFBL1.txt` | Abundance per virulence factor (e.g. `VF0036_TTSS_(SPI-2_encode)`). |
| `VFAL2.txt` / `VFBL2.txt` | Abundance per VF category (e.g. `VFC0086_Effector_delivery_system`). |
| `DIAass_VFA.srt.gzgeneAss.gz` / `DIAass_VFB.srt.gzgeneAss.gz` | Gene-to-VF assignments (`gene<TAB>L0<TAB>L1<TAB>L2`). |

**Database setup:** `helpers/install/installer.sh` downloads `VFDB_setA_pro.fas` and `VFDB_setB_pro.fas` into `VirDB_path_DB` (default `[DBDir]/Funct/VIRDB/`) and builds their diamond indexes, `.length` files and `VF.tab` (see [Functional annotation databases](install.md#functional-annotation-databases); if the VFDB server answers with a browser check, put the two `.fas.gz` files from the [VFDB download page](https://www.mgc.ac.cn/VFs/download.htm) there and rerun the installer). Both files are needed even if only one set is used. `secScripts/functions/prepVFDB.pl` builds `VF.tab`, the table mapping each VFDB protein to its gene, virulence factor and VF category. Both the gene catalogue and read-based profiling (`-DiaDBs VFA`) build it, and rebuild it when a VFDB FASTA is newer or the table has the old column layout.

**Cutoffs:** set A is a subset of set B, so `VFA` is the conservative profile and `VFB` the more sensitive one. Both use the same, stricter cutoffs: identity ≥ 60 %, e-value ≤ 1e-10, bit score ≥ 60 and alignment ≥ 50 aa. The hit must also cover either ≥ 70 % of the VFDB protein or ≥ 80 % of the catalog protein. The cutoffs are set in `%funcDBcutoffs` in `secScripts/geneCat.pl`. A VFDB hit shows homology to a known virulence factor, not that the organism is pathogenic.

### HMM annotations: KOfam and AMRFinderPlus

`geneCat.pl -mode KOfam -GCd <gene_catalog>` and `geneCat.pl -mode AMRFinder -GCd <gene_catalog>` (the former mode names `FOAM` and `ABR` are aliases) search the catalogue proteins with hmmsearch and write to `<gene_catalog>/`:

| File | Meaning |
|---|---|
| `KOfam.assign.txt` | gene → KO. A hit counts when it reaches its KO's threshold in KOfam's `ko_list` (full-sequence or domain score, as KofamScan); the best hit is the one highest relative to its threshold. |
| `KOfam.matL0.txt` | KO abundance matrix (gene abundances summed per KO). |
| `AMRFinder.models.txt` | gene → AMRFinderPlus HMM (accession) of the best hit; hmmsearch runs with the models' trusted cutoffs (`--cut_tc`), as AMRFinderPlus does. |
| `AMRFinder.assign.txt` | gene → `family;subclass;class;subtype` of that model (a `/` between drug classes becomes `,`). Genes whose model AMRFinderPlus does not report are left out. |
| `AMRFinder.matL0.txt` – `AMRFinder.matL3.txt` | abundance per family (L0), subclass, class and subtype (L3). |

The databases (`FOAMhmm_DB`, `ABresHMM_DB`) are installed by the installer; the former FOAM and Resfams libraries are no longer read. The HMM search finds AMR gene families only; point mutations need AMRFinderPlus itself.

### KEGG and module outputs

Module-style outputs are written one directory per module database, each holding a
file set named after that database:

```text
<gene_catalog>/Anno/Func/modules/modules/   modKEEG.*   KEGG modules
<gene_catalog>/Anno/Func/modules/BSB/       modGMM.*    gut metabolic modules
<gene_catalog>/Anno/Func/modules/SEED/      modSEED.*   SEED subsystems
<gene_catalog>/Anno/Func/modules/GBM/       modGBM.*    gut brain modules
```

The eggNOG-mapper route writes the same layout under `Anno/Func/emapper/modules/`.
The module definitions come from `Module_path_DB` and are not installed by the installer; a module set whose
`.list`, `.descr` or `_hiera.txt` file is missing is skipped with a warning.

Taking `modules/modules/` as the example, the files are:

| File | Meaning |
|---|---|
| `modKEEG.mat` | Module abundance matrix. |
| `modKEEG.descr` | Module hierarchy and descriptions. |
| `modKEEG.KOused` | KEGG orthologs used to infer each module in each sample. |
| `modKEEG.MODscore` | Module completeness score per sample. |
| `KGML0.txt` | KEGG ortholog abundance matrix (in `Anno/Func/`, not in `modules/`). |

The metaCyc module set is currently skipped, so no `metaCyc/` directory is produced.
`KEGG.descr`, a symlink to the KEGG ortholog descriptions, is placed next to the
KEGG ortholog matrix rather than in a module directory.

### Gene-to-function assignments

To inspect which genes were assigned to which functions, use assignment files such as:

```text
Anno/Func/DIAass_<db>.srt.gzgeneAss.gz
```

where `<db>` is the database of interest. These files list gene catalog IDs and their assigned lowest-level functional annotations. A single gene can have more than one annotation.

### Assignment cutoffs (diamond / foldseek)

A hit is accepted when e-value ≤ `-FuncMinEVal` (1e-8), identity ≥ `-FuncMinPerID` (25 %), bit score ≥ `-FuncMinBitSc` (45) and alignment length ≥ `-FuncMinAlLeng` (30 aa). It must also meet **either** coverage cutoff:

- at least `-FuncMinPercSbjCov` (50 %) of the reference protein aligned, or
- at least `-FuncMinPercQueryCov` (80 %) of the catalog protein aligned.

The query-coverage alternative keeps partial (incomplete) genes. Changing `-functDB`, `-functAligner` or a cutoff invalidates `checkpoints/10.func.stone`, and the next run recomputes only what the change affects. `Anno/Func/.<db>.params` records the aligner and cutoffs behind each database's results:

- a changed aligner, or a less strict `-FuncMinEVal` than the alignments were made with, realigns that database;
- any other change, including a stricter `-FuncMinEVal`, re-interprets its existing alignments (`DIAass_<db>.srt.gz`) and rebuilds its matrix. The alignment e-value stays recorded (`alnEval`) and is also used for chunks still to be aligned, so all alignments of a database share it;
- results from runs before this record existed are kept as they are. Use `-redoFunc 1` (also forwarded from the main geneCat run) to recompute them.

The catalog is aligned in chunks, one job each: `-fastaSplit` (500M) for most databases, `-fastaSplitBigDB` (100M) for KEGG (`KGM`, `KGE`, `KGB`) and eggNOG (`NOG`). DIAMOND's temporary files on node-local scratch grow with the chunk size and with the number of homologs per gene. 500M chunks against KEGG exceeded the 500 GB scratch a job requests. DIAMOND deletes these files right after opening them, so they do not show up in `ls` or `du` while the job runs. Chunk size does not change the results. After a chunk size changes, chunk outputs from the old split are recomputed.

**Supervision.** Each functional stage (`FuncAssign`: diamond databases, `FuncEMAP`: eggNOG-mapper) runs under a controller job (`func_GC.sh`, `emap_GC.sh`, on the long queue). The controller stays alive until all of the stage's jobs have finished:
- It submits each job once its prerequisites have completed. There are no scheduler dependencies, so a failed job cannot leave the rest of the stage pending.
- A job succeeds when it writes its completion marker (`<script>.done`) as its last command, whatever Slurm reports.
- A job killed for exceeding its memory (Slurm `OUT_OF_MEMORY`, or killed by signal 9) is resubmitted with 1.5× the memory. A job lost to a node failure or preemption, or an eggNOG-mapper chunk whose annotation timed out, is resubmitted with the same memory. A job is tried at most `GENECAT_FUNC_ATTEMPTS` times (default 3); logs of failed attempts are kept as `<script>.etxt.attempt<n>`.
- A job that fails for good only stops the jobs that depend on it; the rest of the stage still runs. The controller then exits with a report: failed jobs, their scheduler state and the last lines of their error log. Rerunning geneCat repeats only what is missing.

While a stage runs, `Anno/Func/.FuncAssign.inflight` / `.FuncEMAP.inflight` holds the controller's job ID, and geneCat does not submit that stage again (also not with `-redoFunc 1`). The stage's final job removes the marker; so does a controller that stops on a failure. A marker whose job has finished, can never run (Slurm `DependencyNeverSatisfied`, left by runs before supervision), or whose submitting process died is ignored and removed.

`Anno/Func/.<db>.matrix.done` marks a completed matrix. A database without this marker, or without its `DIAass_<db>.srt.gzgeneAss.gz`, is recomputed on the next `FuncAssign` run. The stone records both files, so it is only written after every matrix succeeded.

### KEGG from diamond and from eggNOG-mapper

Both KEGG routes run by default and are kept separate:

| Route | KO matrix | Modules |
|---|---|---|
| diamond against the KEGG database (`-functDB` containing `KGM`) | `Anno/Func/KGML0.txt` | `Anno/Func/modules/*/` |
| eggNOG-mapper (`FuncEMAP`) | `Anno/Func/emapper/EM.KOL0.txt` | `Anno/Func/emapper/modules/*/` |

The eggNOG-mapper tables `EM.KGM*` (KO;module) and `EM.KGP*` (KO;pathway) are still written: level 0 holds KOs, level 1 the eggNOG-mapper module or pathway assignments, summed over genes (before 1 October 2026, level 1 held `KO;module` path names). `eggNOGmapper_KO.geneAss.gz` holds the per-gene KOs from eggNOG-mapper.

### eggNOG-mapper v3 (eggNOG 7)

`FuncEMAP` runs eggNOG-mapper v3 (3.0.0-beta6) against the eggNOG 7 database in `eggNOGm_path_DB` (default `[DBDir]/Funct/eggNOGmapper/v3.0/`). v3 does not work with the eggNOG 5 data of eggNOG-mapper 2.1.x. To install the data (about 45 GB), run:

```bash
mkdir -p <DBDir>/Funct/eggNOGmapper/v3.0/
download_eggnog_data.py -y --data_dir <DBDir>/Funct/eggNOGmapper/v3.0/
```

`secScripts/GC/eggNOG_split.sh` turns `MF.emapper.annotations` into the per-category `eggNOGmapper_<category>.geneAss` tables. It reads v3 and v2.1.x output, and gives the v3 values the v2 formats:

| Table | v3 handling |
|---|---|
| `EC` | `ec:` prefix removed. |
| `PFAM` | Domain names only: v3 coordinates (`POR_425_608`) and repeated domains removed. |
| `KGP` | Pathways as `ko00010` (v3 lists bare numbers). |
| `NOG` | The gene's COG (v3 `COG_category`, e.g. `COG0674`). eggNOG 7 OGs are domain families, so genes without a COG get their first, broadest OG, written as `name@taxid.cluster` (e.g. `Oxidored_nitro@131567.Zm-16`). In v2.1.x this was the root-level OG (`COG…`/`ENOG…`). |
| `KO`, `KGM`, `GO`, `CAZy`, `BIGG` | Unchanged. |

A merge of chunks annotated by different eggNOG-mapper versions is rejected. `Anno/Func/emapper/.emapper.params` records the data directory behind the annotations. Pointing `eggNOGm_path_DB` at other data re-annotates the catalogue on the next run; chunk results of an interrupted run are discarded rather than mixed in. Catalogues annotated before this record existed (eggNOG-mapper 2.1.x) keep their annotations. To re-annotate one with v3, delete `checkpoints/10.emap.stone` and `Anno/Func/emapper/MF.emapper.annotations.gz`.

v3 picks its DIAMOND block size from the node's total RAM, not from the job's memory, so geneCat passes `--dmnd_block_size 4 --dmnd_index_chunks 2` (about 40 GB peak) for its 55 GB eggNOG jobs.

Each chunk job runs eggNOG-mapper in two steps:
1. **Search.** The DIAMOND search (`--no_annot`) writes the chunk's seed orthologs to `<chunk>.seeds`. A resubmitted chunk that has this file skips the search.
2. **Annotation.** The annotation (`-m no_search`) reads a copy of `eggnog.db` on node-local scratch. Its workers read the database at random, and eggNOG-mapper aborts a run when a worker needs more than 250 s for a batch of 125 seeds; reading over the network filesystem exceeded that. A run aborted this way is resubmitted.
   - Jobs on the same node share its disk whatever scratch they requested, so the copy reserves its space (`fallocate`) before writing.
   - A job that cannot reserve the space annotates from the shared data dir and writes `df` of its scratch to its error log. Chunks that failed this way in an earlier one-step run (geneCat ≤ 0.67) reuse their finished search.

## Taxonomic annotation outputs

Taxonomic summaries are usually stored in:

```text
<gene_catalog>/Anno/Tax/
```

These are feature abundance matrices derived from gene abundances and taxonomic annotation. Feature names are usually full or partial lineages separated by semicolons. Unresolved ranks are denoted with `?`.

Common taxonomic outputs include:

| Output | Meaning |
|---|---|
| `GTDBmg` or `GTDBmg_MGS` | GTDB-marker-gene-derived taxonomy outputs; some older files may be deprecated depending on the current workflow. |
| `krak*` | Kraken2-derived taxonomic summaries. |
| `specI*` | specI-style marker-gene taxonomic summaries, historically used in MATAFILER. |
| `MGS.matL*.txt` | MGS-based abundance matrices by taxonomic level, in current MGS workflows. |

### Marker-gene taxonomy (`GTDBmg/`, `FMG/`)

`geneCat.pl` names the catalogue genes of the marker set chosen with `-MGset` (`secScripts/GC/MG_LCA.pl`); `MGS.pl` uses these calls to name MGS to species (`markersPerMGS.pl`).

| File | Meaning |
|---|---|
| `<gene_catalog>/GTDBmg/<marker>.LCA` (`FMG/` with `-MGset FMG`) | One line per gene with a usable hit: the gene, then its domain to species; `?` where the call stops. A gene without a hit of at least 60% identity over 80% of its length has no line. |
| `<gene_catalog>/GTDBmg/GTDBmg.freqs.txt` | How many genes got each lineage. |

Each marker's genes are aligned with vsearch (global alignments; of the first 300 reference genes with at least 60% identity over 80% of the gene, the 30 most identical are kept) to that marker's genes in every GTDB genome. `bin/LCA` then takes the lineage that 90% of the hits share (`-LCAfrac 0.9`, hits covering at least 80% of the gene) down to the deepest rank whose identity cutoff the hits reach. The GTDB markers have their own species, genus, family and order cutoffs (`data/GTDB_LCAcutoffs.txt`, config key `GTDB_LCAcutoff`; species 95.8 to 99.8, genus 71 to 94, family 65 to 90, order 60 to 88), then class 50 and phylum 30. FMG markers take their species cutoff, then genus 88, family 78, order 60, class 50, phylum 30.

In a hold-out of GTDB r226 (500 genomes, 168 markers; [report](audits/2026-12-12/marker_lca_holdout.md)), Bacteria | Archaea: a gene of a known genome is named to species in 89 | 93% of cases. A gene of a species missing from GTDB gets a wrong species in 4.0 | 3.5% and the right genus in 52 | 51%. A gene of a genus missing from GTDB gets the right family in 22 | 14%; one of a missing family gets the right order in 18 | 30% and a wrong one in 2.8 | 0.8%.

`MG_LCA.pl` keeps a marker's existing `.LCA` file. To get the calls of a newer geneCat (0.75 changed the search and the cutoffs), delete `GTDBmg/*.LCA` and rerun `geneCat.pl`. The lambda3 indexes of geneCat 0.74 and older (`*.lba.gz` beside the GTDB marker FASTAs) are no longer read.

For current MGS-based taxonomic abundance, prefer the matrices generated from the MGS workflow, commonly under:

```text
<gene_catalog>/Bin_SB/Annotation/Abundance/
```

or the equivalent current MGS output directory configured with `MGS.pl -outD`.

## MAG and MGS outputs

MATAFILER reconstructs MAGs from single-sample assemblies and clusters them into MGS, usually at species-level resolution. Depending on the MATAFILER version and selected workflow, these outputs are commonly under one of:

```text
<gene_catalog>/Bin_SB/
<gene_catalog>/Binning/
```

The output directory can also be changed with:

```bash
MGS.pl -outD <output_directory>
```

### Important MGS files

| File | Meaning |
|---|---|
| `MB2.clusters.ext.can.Rhcl.matL0.txt` | MGS abundance across samples. |
| `MB2.clusters.ext.can.Rhcl` | Assignment of gene-catalog genes to MGS, combining MetaBAT2, canopy clustering and MATAFILER post-filtering. |
| `MB2.clusters.ext.can.Rhcl.cm` | CheckM quality and contamination estimates for MGS. |
| `GTDBTK.tax` | GTDB-Tk taxonomic assignment; generally the preferred modern taxonomy output when available. |
| `kraken2.LCA` | Kraken2 lowest-common-ancestor taxonomic assignment. |
| `between_phylo/phylo/IQtree_allsites.treefile` | De novo phylogeny of MGS. |
| `between_phylo/phylo/IQtree_allsites.pdf` | The tree drawn with the MGS taxonomy from `Annotation/Abundance/MGS.matL7.txt` (`MGSTree_visual.R`), on three pages: branches coloured by phylum with MGS IDs; phylum clades shaded with species names; phylum names around the tree. The page grows with the number of MGS (8 in for up to about 170 MGS, 13 in for 440) and the fonts follow the room each MGS gets; zoom in for the tip labels. A few very long branches (e.g. a lone archaeal MGS) are drawn shortened and dashed so the other MGS are not squeezed into the centre; the caption says how many. The tree job `between_phylo/btwFMGtree.sh` (`btwGTDBtree.sh` with `-treeMGset GTDB`) draws it after the tree if that table is ready by then; otherwise `MGS.pl` submits `between_phylo/btwFMGtreeViz.sh`. To redraw, delete the PDF and rerun `MGS.pl`. |
| `RhclClust/*.faa` | Proteins found in each MGS, stored separately per MGS. |
| `MAG.MB2.assStat.summary` | Summary of MetaBAT2 bins found in each sample. |
| `Bin_SB/MAGvsGC.txt.gz` | Links MAGs, MGS, marker genes and other gene-catalog genes. |
| `Bin_SB/Annotation/GTDBmg_MGS/` | MGS-specific SpecI annotation and abundance intermediates. These are kept inside the selected binner output so different MGS definitions cannot reuse one another's results. |

Sparse runs can finish successfully without manufacturing cluster or tree data:

- `Canopy_AC/SKIPPED.txt` (or `Canopy/SKIPPED.txt`) explains that Canopy was skipped because the abundance matrix had too few sample columns, or that Canopy completed without finding clusters.
- `Bin_<binner>/NO_MGS.txt` explains why no usable MGS could be reconstructed (for example, no minimally usable MAGs or no retained core genes).
- `Bin_<binner>/between_phylo/SKIPPED.txt` records that fewer than three marker-bearing MGS were available for a meaningful between-MGS phylogeny.

These files represent completed, expected low-cardinality outcomes. Missing or partial paired outputs (for example, only one of the Canopy cluster and profile files) remain errors.

The between-MGS tree starts immediately after Stage I publishes the MGS core set and runs concurrently with taxonomy and abundance. It is inferred from concatenated amino-acid alignments of the 40 FMGs (independent of `-MGset`; `MGS.pl -treeMGset GTDB` uses the 120 GTDB markers instead) with per-locus partitions, a fixed `LG+F+G` model per partition (`phylo_MGS_between.pl -AutoModel 1` enables the much slower `MFP+MERGE` partition testing), 1,000 ultrafast bootstrap replicates, and minimum marker/column occupancy filters. The topology is unrooted unless the standalone launcher is given suitable reference genomes and an explicit downstream rooting strategy.

### MGS abundance matrices

Current MGS workflows commonly write abundance matrices by taxonomic level:

```text
Bin_SB/Annotation/Abundance/MGS.matL0.txt
Bin_SB/Annotation/Abundance/MGS.matL1.txt
...
Bin_SB/Annotation/Abundance/MGS.matL7.txt
```

Typical interpretation:

| File | Interpretation |
|---|---|
| `MGS.matL0.txt` | Broadest rank, often domain-level. |
| `MGS.matL1.txt` - `MGS.matL6.txt` | Intermediate taxonomic ranks. |
| `MGS.matL7.txt` | Individual MGS-level abundance. |

At MGS level, features ending in `?` are taxa inferred through marker-gene LCA assignments for which no reconstructed MGS was available.

### MAG/MGS gene content

`Bin_SB/MAGvsGC.txt.gz` links MAGs and MGS to their gene content. Important columns include:

| Column | Meaning |
|---|---|
| `MAG` | MAG identifier. |
| `MGS` | MGS identifier to which the MAG belongs. |
| `Representative4MGS` | Marks the representative MAG for an MGS, often with `*`. |
| Marker-gene columns | Gene IDs matching individual marker genes. |
| `other_genes` | Comma-separated list of other genes in the MAG. Double commas indicate the start of a new contig. |

This file is useful for linking MGS or MAGs to functional annotations from `Anno/Func/`.

### MGS function tables (yoke)

`MGS.pl` counts how many genes of each function every MAG carries, one table per MGS, using
[yoke](https://github.com/falklab/yoke) on `MAGvsGC.txt.gz` and the catalogue annotations. The job
(`LOGandSUB/funcTablesMGS.sh`) starts once the MGS are final and an annotation stage the tables use
has finished: the diamond FuncAssign stage (`checkpoints/10.func.stone`) for `KEGG`, `CZy`, `TCDB`,
`ABRc`, `VFA` and `VFB`, and eggNOG-mapper (`checkpoints/10.emap.stone`) for `emKO` and `emNOG`. A
scheme whose database was not annotated is skipped, and a later run adds the schemes of an
annotation stage that finished in the meantime. `-funcTables` selects the schemes (`0`: none),
`-funcTablesModules` the module sets.

Outputs, in `Bin_<binner>/Annotation/FunctionTables/`:

| File | Meaning |
|---|---|
| `<scheme>/<MGS>.tsv.gz` | Genes per function (rows) in each MAG (columns) of the MGS. |
| `<scheme>/presence.<MGS>.tsv.gz` | The same table as presence/absence. |
| `<scheme>.tsv` | Mean count per MAG of each function, one column per MGS. |
| `modules/<scheme>/<MGS>.<set>.MODscore` | Module completeness per MAG for the KEGG ortholog schemes (`KEGG`, `emKO`); `.mat`, `.KOused` and `.descr` as for the catalogue modules. Sets: yoke's bundled `BSB` (gut metabolic) and `GBM` (gut-brain). |
| `summarised/<scheme>/<rank>.tsv`, `<rank>/<taxon>.tsv` | Mean counts per taxon at each rank from Domain to Species; needs the taxonomy columns of the `clusterMAGs` binary's report. |
| `input/` | yoke's inputs: `MAGvsGC.byMGS.txt.gz` (MAGs grouped by MGS; MAGs without MGS, with 0 completeness or with 100% contamination left out) and per scheme one `gene<TAB>function` row per function. |
| `function_tables.manifest.tsv` | What was made; written last. |

yoke counts one function per gene. A gene annotated with several functions (e.g. two KOs) counts
for one of them, so these tables can differ slightly from the catalogue matrices in `Anno/Func/`.
For hierarchical annotations only the most specific level is used. Functions without a description
in `KEGG.descr`, `NOG.descr` or `TCDB.anno` are described by their ID. A re-clustering
(`-redo cluster`) deletes the tables; a re-annotation of the catalogue or a new `MAGvsGC.txt.gz`
rebuilds them on the next run.

## Assembly-independent outputs

Assembly-independent profiling uses raw or filtered reads directly and is useful when assemblies are not feasible, for example in highly complex soil metagenomes.

Depending on flags, MATAFILER can write outputs from:

| Method | Typical purpose |
|---|---|
| Kraken2 | Read-based taxonomic profiling. |
| mOTUs | Marker-gene-based taxonomic profiling. |
| MetaPhlAn | Marker-gene-based taxonomic profiling. |
| sylph | Species-level profiling of the cleaned reads (short or long) against whole genomes, by default the GTDB R232 species representatives, with a taxonomic profile per sample and merged abundance tables. |
| Protal | Marker-gene taxonomic profiling of raw reads (paired-end, single-end, PacBio or ONT), with a multi-sample abundance table and, with `-profileProtal 2`, strain MSAs. |
| miTAG / ribosomal profiling | Ribosomal small- or large-subunit profiling. |
| DIAMOND functional profiling | Read-based functional profiling against selected databases. |

These outputs are commonly summarized in or near:

```text
#OutPath/#RunID/pseudoGC/
```

and related run-level folders. The precise file names depend on flags such as `-profileFunct`, `-DiaDBs`, `-profileRibosome`, `-profileMOTU2`, `-profileSylph`, `-profileMetaphlan` or `-profileKraken`.

With `-profileSylph 1`, the run has under `#OutPath/#RunID/pseudoGC/Phylo/`:

| Output | Meaning |
|---|---|
| `sylph/<sample>.sylph.tsv` | sylph's profile of the sample: one row per detected genome of the database, with taxonomic and sequence abundance (percent), ANI to the reads and coverage. It holds the header alone when no genome is detected. |
| `sylph/<sample>.sylphmpa` | Taxonomic profile by sylph-tax: one row per clade of every rank (`d__...\|p__...\|...\|s__...\|t__<genome>`), with `relative_abundance` (taxonomic abundance) and `sequence_abundance`, and ANI and coverage on the genome rows. The first line names the sample. |
| `sylph/<sample>.sylph.sto` | Completion marker, written after both files. |
| `sylph.taxonomic_abundance.tsv` | All samples merged by `sylph-tax merge --column relative_abundance`: clades of all ranks in rows (`clade_name`), samples in columns, zero where a clade was not detected. |
| `sylph.sequence_abundance.tsv` | The same for `sequence_abundance`. |
| `sylph.Smpl.cnts.stone` | Number of samples in the last merge; the tables are merged again when more samples have a profile. |

The taxonomy is that of `sylph_taxDB`, by default GTDB R232, while the MAG and MGS
taxonomy of GTDB-Tk in the same run is GTDB R226. To use the species rows alone, keep
the rows of a merged table whose `clade_name` contains `|s__` but not `|t__`.

With `-profileProtal 1` or `2`, each sample has:

| Output | Meaning |
|---|---|
| `<sample_output>/Tax/Protal/profiles/<sample>.profile` | Headerless per-sample species-abundance profile; it may legitimately be empty. |
| `<sample_output>/Tax/Protal/<sample>.sam.zst` | Mode `2` only: Protal's alignments of the sample's reads to the marker genes (zstd-compressed SAM; `zstdcat` reads it), from which the strain MSAs are built. Protal profiles it again without aligning, e.g. for another `--knob` or model. In mode `1` the SAM is deleted after profiling. |
| `<sample_output>/Tax/Protal/<sample>.sam.zst.err` | Mode `2` only: reads whose alignment does not fit the database; written only when there are any. |
| `<sample_output>/Tax/Protal/<sample>.Protal.sto` | Completion evidence, written once the profile (and in mode `2` the SAM) exists. |
| `<sample_output>/Tax/Protal/<sample>.Protal.skip` | Request-scoped evidence that the sample has no reads Protal can profile (tolerant mode). |

The profile logs (`.profile.log`, ...) and Protal's statistics (`misc/`) are not kept.
The run-level outputs are under `<controller_base>/pseudoGC/protal/`:

| Output | Meaning |
|---|---|
| `Protal.abundance.tsv` | Profiles of the selected range merged by `protal_profile_utils merge`. |
| `Protal.merge.sto` | Successful merge evidence. |
| `strains/<cohort_signature>/` | Mode `2`: Protal's strain MSAs of the cohort (`<species>.raw.msa.fna`, the qcmsa-filtered `<species>.msa.fna`, `species.tsv`, ...). |
| `strains/current` | Mode `2`: symlink to the latest cohort's strain directory. |
| `Protal.strains.current` | Mode `2`: signature of that cohort. |
| `Protal.strains.<cohort_signature>.sto` | Mode `2`: completion evidence of that cohort's MSAs; a later run over the same samples does not build them again. |
| `LOGandSUB/ProtalBatch.*.map.tsv`, `.sh` | Map and job of each batch of local samples. |
| `LOGandSUB/ProtalStrains.<cohort_signature>.map.tsv` | Mode `2`: the map of kept SAMs the strain job ran on. |

The merge waits for the Protal jobs of the run and is deferred if a selected sample
has neither a profile, current skip evidence, nor a submitted job. The strain MSAs are
built only in a run over the complete mapped cohort, from the SAMs, by a Protal job that
does not load the index. Their signature covers the samples, their SAMs and their
request signatures, so adding or re-aligning a sample builds a new strain directory.
`<controller_base>` is the stable run root derived from the first mapped sample, not
whichever sample happens to be processed last. Samples explicitly ignored or marked
`SMPL.empty` are excluded.

## Recommended files for common downstream questions

| Question | Start with these files |
|---|---|
| Did my samples assemble and map correctly? | `metagStats.txt`, `metagStatsReport.html`, sample `LOGandSUB/`, `AssemblyStats*.txt`, `Coverage.*` files. |
| What genes are present and abundant? | `<gene_catalog>/Matrix.mat.gz` and `<gene_catalog>/Matrix.mat.scaled.gz`. |
| What functions are present? | `<gene_catalog>/Anno/Func/*L0.txt` and broader `L*.txt` summaries. |
| What taxa are present? | Current MGS abundance matrices under `Bin_SB/Annotation/Abundance/`, or selected `Anno/Tax/` matrices. |
| Which MGS are present? | `MGS.matL7.txt` and MGS taxonomy files such as `GTDBTK.tax`. |
| Which genes belong to a MAG or MGS? | `Bin_SB/MAGvsGC.txt.gz` and `MB2.clusters.ext.can.Rhcl`. |
| Which functions does each MAG of an MGS carry? | `Bin_SB/Annotation/FunctionTables/<scheme>/<MGS>.tsv.gz` and the module scores in `FunctionTables/modules/`. |
| What is the taxonomy of MGS? | `GTDBTK.tax`, `kraken2.LCA`, and MGS abundance feature names. |
| What are the proteins in an MGS? | `Binning/RhclClust/*.faa` or equivalent `Bin_SB` MGS protein folders. |

## Deprecated or lower-priority outputs

Some historical outputs remain in the directory structure for compatibility. Prefer current GTDB-Tk and MGS workflow outputs where available.

- `Anno/Tax/GTDBmg_MGS`: older gene-catalog/specI-style MGS abundance summaries; often superseded by `Bin_SB/Annotation/Abundance/`.
- `Anno/Tax/GTDBmg`: older marker-gene-only taxonomic summaries.
- `EstCoverage`: historical k-mer-based coverage estimation; generally deprecated.
- Intermediate DIAMOND folders such as `CNT_*` and `DIAass_*`: useful for debugging, but final `Anno/Func/*` matrices are usually easier to use.

## Minimal output checklist

Before moving to downstream analyses, check that the expected outputs exist for the workflow you ran.

For assembly-dependent gene catalog analysis:

1. Sample folders exist under `#OutPath/#RunID/<SmplID>/`.
2. Each included sample has an assembly and gene prediction outputs.
3. Coverage files exist under `assemblies/metag/ContigStats/`.
4. The gene catalog directory contains `Matrix.mat.gz` and annotation folders.
5. Functional summaries exist in `Anno/Func/` if functional annotation was requested.
6. Taxonomic or MGS summaries exist in `Anno/Tax/`, `Binning/`, or `Bin_SB/`, depending on the workflow.
7. Run logs do not indicate failed jobs that were not rerun.

For assembly-independent analysis:

1. Requested read-based profilers completed.
2. Corresponding abundance matrices exist in `pseudoGC/` or the relevant run-level output folder.
3. `metagStats.txt` and `metagStatsReport.html` are present if post-processing completed and every sample of the map is closed. If a sample is still open, the final message of the run says `metagStats.txt NOT written` and names the open samples; `-forceWriteStats 1` writes the table for the closed samples.
