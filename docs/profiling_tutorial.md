<!-- Documentation navigation -->
[Home](../README.md) | [Quick start](quickstart.md) | [Installation](install.md) | [Configuration](configuration.md) | [Mapping files](mapping_files.md) | [Workflows](common_workflows.md) | [Examples](examples.md) | [Profiling tutorial](profiling_tutorial.md) | [Strain-within guide](strainwithin.md) | [Outputs](outputs.md) | [Flag reference](flag_reference.md) | [FAQ](FAQ.md) | [Glossary](glossary.md)

---

# Read-based profiling tutorial

This tutorial covers RiboFind, DIAMOND functional profiling, MetaPhlAn 4,
mOTUs 4, sylph, and Protal in `MATAF4.pl`. These workflows can be run with
`-assembleMG 0`; they do not require a metagenome assembly.

## What each profiler reads

| Function | Main flag | Input used by MATAFILER | Job layout |
|---|---|---|---|
| RiboFind (SSU/LSU) | `-profileRibosome 1` | Primary SDM-cleaned short reads | Per sample, followed by run-level SSU/LSU merges |
| Functional profiles | `-profileFunct 1 -DiaDBs ...` | Primary SDM-cleaned reads | Per sample and database, followed by run-level matrices |
| MetaPhlAn | `-profileMetaphlan 1` | Primary SDM-cleaned reads | Per sample, followed by run-level matrices |
| mOTUs | `-profileMOTU2 1` | Primary SDM-cleaned reads | Per sample, followed by run-level matrices |
| sylph | `-profileSylph 1` | Primary SDM-cleaned reads: the read pairs, else the single-end or long reads | Per sample, followed by two run-level tables |
| Protal | `-profileProtal 1` | Every primary raw library of one kind (paired-end, single-end, PacBio or ONT), from the source files | A job per downloaded sample, batch map jobs for local samples, followed by one profile merge |
| Protal with strains | `-profileProtal 2` | As mode 1 | As mode 1 but keeping each sample's SAM, then one job building the strain MSAs from them |

Protal is deliberately the exception: it profiles the raw reads, straight from the
source files, so it needs no staging job. The other functions use the cleaned read
set produced by the normal MATAFILER read stage.

## 1. Install or update the profilers

Run the installer before configuring the database paths:

```bash
bash helpers/install/installer.sh
```

The installed versions are:

| Program | Bundled version | Conda environment | Database used by this tutorial |
|---|---:|---|---|
| MetaPhlAn | 4.3 | `MF4checkm2` | `mpa_vJan26_CHOCOPhlAnSGB_202611` |
| mOTUs | 4.1.0 | `MF4` | mOTUs marker-gene DB 4.1 |
| sylph, with sylph-tax | 1.1.0 and 1.9.2 (checked 8 December 2026) | `MF4` | GTDB R232 species representatives, `gtdb-r232-c200-dbv2.syl2db` |
| Protal | 0.6.0a (MATAFILER needs 0.7.8 or later, see [configuration](configuration.md#protal-database)) | `MF4` | A compatible Protal full or mini database |

MetaPhlAn 4.3 (since MATAF4 4.2.21) and mOTUs 4.1.0 were the current upstream
releases on 8 December 2026. See the [MetaPhlAn releases](https://github.com/biobakery/MetaPhlAn/releases)
and [mOTUs releases](https://github.com/motu-tool/mOTUs/releases) when updating
the pins later.

The installer downloads the MetaPhlAn, mOTUs and sylph databases on a best-effort
basis, to the `metPhl2_db`, `motus2_DB`, `sylph_DB` and `sylph_taxDB` locations of
`config.txt` (by default under `DBDir`, see the entries below), never into an
environment. A network or permission failure leaves the version marker absent, so a
later installer run retries it. To force the downloads again:

```bash
bash helpers/install/installer.sh --refresh-databases
```

Equivalent manual database commands are below. Always give the database
directory; without it, MetaPhlAn and mOTUs install their database inside the
environment:

```bash
micromamba run -n MF4checkm2 metaphlan --install \
  --db_dir /path/to/DBs/MP4 \
  --index mpa_vJan26_CHOCOPhlAnSGB_202611

micromamba run -n MF4 motus downloadMGDB \
  -db /path/to/DBs/mOTUs/db_v4.1

# sylph: the database (20 GB) and the GTDB taxonomy of its genomes (5 MB)
mkdir -p /path/to/DBs/sylph/gtdb-r232
wget -c -P /path/to/DBs/sylph/gtdb-r232 \
  https://faust.compbio.cs.cmu.edu/sylph-stuff/gtdb-r232-c200-dbv2.syl2db \
  https://zenodo.org/records/19646381/files/gtdb_r232_metadata.tsv.gz
```

The sylph files are listed on the
[pre-built databases page](https://sylph-docs.github.io/pre-built-databases/) of the
sylph documentation, which asks to download from the host above and not from its
mirror.

For Protal, download a database using the
[official Protal instructions](https://protal.earlham.ac.uk/main.php?site=documentation#download-the-database).
The MATAFILER installer installs the program, not that external database.

Verify the programs after installation:

```bash
micromamba run -n MF4checkm2 metaphlan --version
micromamba run -n MF4 motus --help
micromamba run -n MF4 sylph --version
micromamba run -n MF4 sylph-tax --version
micromamba run -n MF4 protal --help
perl MATAF4.pl -checkInstall
```

## 2. Link the databases in `config_DB`

The bundled database-path file is `Mods/config_DBs.txt`. A site or user config
may override the same keys. All of these paths are resolved through
`getProgPaths()`, so keep the established key names even where they contain an
older tool-version suffix.

### Taxonomic profilers

```text
# RiboFind read extraction: SortMeRNA v4.3 reference databases and their index directories
SSUdbFAsrt   [DBDir]/MarkerG/sortmerna_database/v4.3_sens_clean/ssu/smr_v4.3_sens_clean_db_ssu.fasta
LSUdbFAsrt   [DBDir]/MarkerG/sortmerna_database/v4.3/lsu/smr_v4.3_default_db_lsu.fasta
SSUidx       [DBDir]/MarkerG/sortmerna_database/v4.3_sens_clean/ssu/idx
LSUidx       [DBDir]/MarkerG/sortmerna_database/v4.3/lsu/idx

# RiboFind taxonomic assignment: reference FASTA and matching LCA taxonomy file
LSUdbFA      [DBDir]/MarkerG/SILVA/138.1/SLV_138.1_LSU.fasta
LSUtax       [DBDir]/MarkerG/SILVA/138.1/SLV_138.1_LSU.tax
SSUdbFA      [DBDir]/MarkerG/KSGP/v4.0/KSGPv4.0.fasta
SSUtax       [DBDir]/MarkerG/KSGP/v4.0/KSGP_plus2.tax

# MetaPhlAn: full database prefix, without .pkl or Bowtie2 suffixes
metPhl2_db   [DBDir]/MP4/mpa_vJan26_CHOCOPhlAnSGB_202611

# mOTUs: parent directory which contains db_mOTU/
motus2_DB    [DBDir]/mOTUs/db_v4.1

# sylph: the database file, and the taxonomy file of its genomes for sylph-tax
sylph_DB     [DBDir]/sylph/gtdb-r232/gtdb-r232-c200-dbv2.syl2db
sylph_taxDB  [DBDir]/sylph/gtdb-r232/gtdb_r232_metadata.tsv.gz

# Protal: database directory, or leave empty and export PROTAL_DB_PATH
protal_db    /path/to/protal_database
```

RiboFind needs both groups. The extraction job (`catchLSUSSU.pl`) runs
SortMeRNA against `SSUdbFAsrt` and `LSUdbFAsrt` and fails if either reference
is missing. `SSUidx` and `LSUidx` are optional. When set, the directory must
exist and hold the index built from that reference, because the jobs run
SortMeRNA with `--index 0`, which does not build one. When empty, every job
indexes the reference in its own work directory. To build an index directory
once (MF4 installs SortMeRNA 7.0.0; directories built with 4.3 also work):

```bash
sortmerna --ref "$SSU_SORTMERNA_FASTA" --idx-dir "$SSU_IDX_DIR" \
  --workdir "$(mktemp -d)" --index 1 --task 5
```

SortMeRNA only checks that its four index files exist and are not empty, so
rebuild an interrupted index into an empty directory.

The assignment job (`lotus_LCA_blast3.pl`)
needs `LSUdbFA`, `LSUtax`, `SSUdbFA` and `SSUtax`. Setting `PR2dbFA` and
`PR2tax` adds PR2 as a second SSU reference.

If a LAMBDA nucleotide index is missing, MATAFILER builds it beside the
configured FASTA before copying it to `DB/LCADB/` in the output directory;
the reference directory therefore needs to be writable for a first run.

`metPhl2_db` is a compatibility key name. For MetaPhlAn 4.2 it must point to
the index prefix. MATAFILER splits that value into `--db_dir` and `--index`.
Likewise, `motus2_DB` is retained for compatibility but now points to the mOTUs
4 parent directory rather than the `db_mOTU` child itself.

`sylph_DB` and `sylph_taxDB` are two files in a folder named by GTDB release.
The default database holds the 199,923 species representatives of **GTDB R232**
in sylph's two-stage format (`.syl2db`, `-c 200`, 20 GB, needs sylph 1.0 or
later), which sylph profiles with about 5 GB of memory. sylph profiles therefore
use the R232 taxonomy, while GTDB-Tk (`GTDBtk_DB`) classifies MAGs with R226:
names can differ between a sylph profile and the MAG taxonomy of the same run.
Any other sylph database works as well, e.g. the smaller
`gtdb-r232-c1000-dbv1.syldb` (4.9 GB, less sensitive for species at low
coverage) or one sketched from your own genomes: set `sylph_DB` to it and
`sylph_taxDB` to a matching two-column file (genome file name or accession,
then the `d__...;s__...` lineage; see
[custom taxonomies](https://sylph-docs.github.io/sylph-tax-custom-taxonomies/)
in the sylph documentation). The
installer downloads the R232 files of the sylph documentation by name and
leaves any other file to you. A `.syldb` is loaded into memory whole, so its job
asks for more memory than one with a `.syl2db`. MATAFILER stops at startup when
`-profileSylph 1` is set and one of the two files is missing.

If `protal_db` is empty, export the database path in both the controller and
compute-job environment:

```bash
export PROTAL_DB_PATH=/path/to/protal_database
```

### Functional databases

Select one to six aliases with `-DiaDBs`. Each alias resolves to the following
`config_DB` directory key and required protein FASTA:

| `-DiaDBs` alias | `config_DB` key | Required reference file in that directory |
|---|---|---|
| `NOG` | `eggNOG40_path_DB` | `eggnog4.proteins.all.fa` |
| `MOH` | `Moh_path_DB` | `Extra_functions.faa` |
| `MOH2` | `Moh_path_DB` | `Nitrogen_cycl_genes.faa` |
| `CZy` | `CAZy_path_DB` | `CAZyDB.fa` (dbCAN) |
| `ABR` | `ABRfors_path_DB` | `ardb_and_reforghits.fa` |
| `ABRc` | `ABRcard_path_DB` | `card.parsed.f11.faa` |
| `KGE` | `KEGG_path_DB` | `genus_eukaryotes.pep` |
| `KGB` | `KEGG_path_DB` | `species_prokaryotes.pep` |
| `KGM` | `KEGG_path_DB` | `euk_pro.pep` |
| `ACL` | `ACL_path_DB` | `mobileOG-db.faa` (mobileOG-db) |
| `TCDB` | `TCDB_path_DB` | `tcdb.faa` |
| `PTV` | `PATRIC_VIR_path_DB` | `PATRIC_VF.faa` |
| `PAB` | `ABprod_path_DB` | `dedup_best_prod_predictions.faa` |
| `VDB` | `VirDB_path_DB` | `VFDB_setB_pro.fas` |
| `URE` | `URE_path_DB` | `ualpha_gtdb_proteins.faa` |
| `URacc` | `URE_path_DB` | `urease_accessory_gtdb_proteins.faa` |
| `AMI` | `URE_path_DB` | `amidohydrolase_gtdb_proteins.faa` |

`helpers/install/installer.sh` installs `CZy` (CAZy as redistributed by dbCAN), `ABRc`
(CARD), `ACL` (mobileOG-db, which replaced ACLAME), `TCDB` and `VDB`/`VFA`/`VFB` (VFDB), with
their sidecar files and DIAMOND indexes, into the folders the default keys name (see
[Functional annotation databases](install.md#functional-annotation-databases)). `ACL` counts
hits per mobileOG ID; the gene catalogue (`geneCat.pl -functDB ACL`) adds the mobileOG major
category as a second level (integration/excision, replication/recombination/repair, transfer,
stability/transfer/defense, phage). `CZy` reports the CAZy families and their dbCAN
substrates. KEGG, eggNOG and the other databases are set up by hand.

For the commonly used `KGM,NOG,CZy` set, a minimal path block is:

```text
KEGG_path_DB       [DBDir]/Funct/KEGG/
eggNOG40_path_DB   [DBDir]/Funct/eggNOG10/
CAZy_path_DB       [DBDir]/Funct/CAZy/dbCAN_08052026/
```

Some parsers also require annotation sidecars in the same directory:

- `NOG`: `all_species_data.txt`, `NOG.members.tsv`, and `NOG.annotations.tsv`.
- `CZy`: `cazy_substrate_info.txt` (substrates per family, from dbCAN) and `MohCzy.tax`.
- `KGE`, `KGB`, or `KGM`: `genes_ko.list` and `kegg.tax.list`.
- `ABRc`: `card.parsed.f11.tab.map`.
- `PTV`: `PATRIC_VF2.tab`.
- `VDB`, `VFA` or `VFB`: `VF.tab` (built from the VFDB FASTA headers when missing or outdated).
- `TCDB`: `TCDBhir.txt`.
- `PAB` with its taxonomy check enabled: `all_species_data.txt` from the
  configured `NOG` directory.

MATAFILER creates the DIAMOND `*.db.dmnd` and `*.length` files beside the
reference when absent, then copies the needed files to scratch. The database
directory must therefore be writable for initial index creation and must have
enough free space for the FASTA plus its index.

## 3. Start with a dry run

The following checks one sample without submitting jobs:

```bash
MAP=/path/to/cohort.map

perl "$MF4DIR/MATAF4.pl" \
  -map "$MAP" \
  -assembleMG 0 \
  -requireInput 1 \
  -profileRibosome 1 \
  -profileFunct 1 -DiaDBs KGM,NOG,CZy -DiaCores 8 \
  -profileMetaphlan 1 \
  -profileMOTU2 1 \
  -profileSylph 1 \
  -profileProtal 1 \
  -submit 0 \
  -from 0 -to 1
```

Inspect the printed database paths, program versions, generated commands, and
sample read discovery. Then submit the same range with `-submit 1`.

## 4. Run individual functions

### RiboFind

```bash
perl "$MF4DIR/MATAF4.pl" -map "$MAP" -assembleMG 0 \
  -profileRibosome 1 -submit 1
```

Use `-reProfileRibosome 1` to redo extraction and assignment, or
`-reRibosomeLCA 1` to retain extraction and redo only the LCA assignment.

### Functional profiling

```bash
perl "$MF4DIR/MATAF4.pl" -map "$MAP" -assembleMG 0 \
  -profileFunct 1 -DiaDBs KGM,NOG,CZy -DiaCores 8 -submit 1
```

`-reProfileFunct 1` repeats the read-to-database search. `-reParseFunct 1`
reparses retained search results where available.

### MetaPhlAn 4

```bash
perl "$MF4DIR/MATAF4.pl" -map "$MAP" -assembleMG 0 \
  -profileMetaphlan 1 -submit 1
```

The current interface maps cleaned reads with Bowtie2 and passes the resulting
SAM to MetaPhlAn 4.2 using `--input_type sam`, `--nreads`, `--db_dir`, and
`--index`. Unclassified-abundance estimation is already the MetaPhlAn 4.2
default. The removed `--add_viruses` and `--unclassified_estimation` options are
not sent to 4.2. MATAFILER retains its older branch for MetaPhlAn 3 and 4.0/4.1,
but the installer and this tutorial target 4.3.

The 4.3 database (`mpa_vJan26_CHOCOPhlAnSGB_202611`) has 71,511 prokaryotic
SGBs (vJan25: 58,331) and reports eukaryotes as eukaryotic genome bins
(`t__EGB<id>`; 5,348 fungal and 687 protist bins) instead of the earlier
eukaryote markers. Profiles made with vJan25 and vJan26 are not comparable:
profile all samples of a study with one database. A sample that already has
its `<sample>.MP2.sto` marker keeps its vJan25 profile, so remove those markers
and profiles to redo a study with the new database.

### mOTUs 4

```bash
perl "$MF4DIR/MATAF4.pl" -map "$MAP" -assembleMG 0 \
  -profileMOTU2 1 -submit 1
```

MATAFILER passes multiple read files as separate arguments to mOTUs 4 and uses
its required `-o` output option. The temporary BAM, MGC, inserts, and relative-
abundance files remain in job scratch; only the compressed count profile is
published. Paired files must still contain corresponding reads in the same
order, as required by mOTUs.

### sylph

```bash
perl "$MF4DIR/MATAF4.pl" -map "$MAP" -assembleMG 0 \
  -profileSylph 1 -submit 1
```

[sylph](https://sylph-docs.github.io/) compares a subsample of the reads' k-mers
with the genomes of its database and reports the species it detects, with
abundances and the ANI between the reads and each genome. The job of a sample
runs three commands:

```bash
sylph sketch -1 <R1> -2 <R2> -S <sample> -d <tmp> -t <cores>    # single-end or long reads: -r <reads>
sylph profile <sylph_DB> <tmp>/<sample>.paired.sylsp -t <cores> -o <sample>.sylph.tsv
sylph-tax --no-config taxprof <sample>.sylph.tsv -t <sylph_taxDB> -o <tmp>/tax/
```

- sylph can profile reads without sketching them first, but then names the
  sample after its read file. The sketch step gives the profile the sample's
  name (`-S`).
- A sample is profiled from its read pairs. A sample without pairs is profiled
  from its single-end or long reads; sylph needs no option for Nanopore or
  PacBio reads. sylph takes one kind of reads per sample, so the singleton
  reads of a paired library are left out. Several libraries of a sample are
  joined into one before sketching.
- `<sample>.sylph.tsv` lists the detected genomes (sylph's own output, see its
  [output format](https://sylph-docs.github.io/Output-format/)).
  `<sample>.sylphmpa` is the taxonomic profile sylph-tax derives from it: one
  row per clade of every rank down to the genome, with the taxonomic abundance
  (share of the detected genomes' coverage, as MetaPhlAn reports) and the
  sequence abundance (share of the reads, as Kraken reports). Both sum to 100
  over the detected species: reads of species absent from the database are not
  counted.
- A sample in which sylph detects no genome is complete. Its `.sylphmpa` holds
  the header alone, and its column in the merged tables is zero.
- The job uses `-mappingCores` cores. Its memory request follows the database
  file: 16 GB for the default `.syl2db`.

Once all samples are profiled, the next `MATAF4.pl` pass merges them with
`sylph-tax merge` into one table per abundance type.

### Protal profiles

```bash
perl "$MF4DIR/MATAF4.pl" -map "$MAP" -assembleMG 0 \
  -profileProtal 1 -ProtalCores 4 -ProtalMem 100 -submit 1
```

Each sample's profile is kept below `<sample>/Tax/Protal/profiles/`; its SAM is
deleted after profiling. Downloaded samples are aligned by a job of their own once
their download is ready (also in assembly groups), so their reads can be deleted with
the sample's scratch; local samples are aligned together in a batch map job at the end
of each pass (`-protalBatchSize` splits it).
`-protalIgnoreErrors 1` is the default: every primary library of one kind of reads
(paired-end, else single-end, else PacBio or ONT) is profiled, other reads are left
out with a warning, and samples without usable reads are skipped. Set it to `0` to
stop instead.

### Protal profiles and strain MSAs

```bash
perl "$MF4DIR/MATAF4.pl" -map "$MAP" -assembleMG 0 \
  -profileProtal 2 -ProtalCores 4 -ProtalMem 100 -submit 1
```

Mode 2 aligns and profiles as mode 1 but also keeps each sample's SAM
(`<sample>/Tax/Protal/<sample>.sam.zst`), then builds the cohort's strain MSAs from
the SAMs: Protal profiles them again without loading its index and writes an MSA per
species found in two or more samples. The MSAs belong to the whole cohort, so they are
built only in a run without `-from` and `-to`. Samples profiled in mode 1 have no SAM,
so switching to mode 2 aligns them again.

## 5. Complete the run and merge profiles

Wait for the submitted jobs, then rerun the identical controller command.
MATAFILER reuses completion markers and submits or runs the run-level mergers
only when the required sample profiles are complete. This rerun is important;
do not treat the end of the first controller invocation as the end of all batch
work.

Typical durable outputs are:

| Function | Per-sample or source output | Run-level output |
|---|---|---|
| RiboFind | `<sample>/ribos/` | `pseudoGC/Phylo/RiboFind/SSU.miTag.<rank>.txt.gz` and `LSU.miTag.<rank>.txt.gz`, beside the first map sample's output |
| Functional | `<sample>/diamond/` | `pseudoGC/FUNCT/<DB_alias>/` |
| MetaPhlAn | `pseudoGC/Phylo/MP2/<sample>.MP2.txt` | `pseudoGC/Phylo/MePh.all.<rank>.mat` |
| mOTUs | `pseudoGC/Phylo/mOTU2/<sample>.motu2.tab.gz` | `pseudoGC/Phylo/m2.motu.txt` and `m2.<rank>.txt` |
| sylph | `pseudoGC/Phylo/sylph/<sample>.sylph.tsv` (genomes) and `<sample>.sylphmpa` (taxonomic profile) | `pseudoGC/Phylo/sylph.taxonomic_abundance.tsv` and `sylph.sequence_abundance.tsv`: clades of all ranks in rows, samples in columns |
| Protal | `<sample>/Tax/Protal/profiles/<sample>.profile`; mode 2 also `<sample>/Tax/Protal/<sample>.sam.zst` | `pseudoGC/protal/Protal.abundance.tsv`; mode 2 also `pseudoGC/protal/strains/` MSAs |

The SSU/LSU tables hold exactly the samples of the map (all files given to
`-map`), wherever each sample's `#OutPath` is, and also when `-from`/`-to`
selects only part of the map. They are merged once every map sample is
profiled; samples without usable reads, skipped samples and `-ignoreSmpl`
samples are left out. `<marker>.miTag.samples.tsv` lists the merged
hierarchies. A new merge runs whenever the map or a sample's hierarchy
changes. `-reRibosomeLCA 1` repeats only the assignment: it does not stage or
clean the reads again.

## Troubleshooting checks

- If MetaPhlAn reports an unknown option, confirm version 4.2 or later and inspect the
  generated `LOGandSUB/metaPhl4.sh` for `--db_dir`, not `--bowtie2db`.
- If mOTUs reports that `-o` is required, an older generated job script is being
  reused; regenerate/resubmit the profiling job with the current `MATAF4.pl`.
- If mOTUs cannot load its database, `motus2_DB` must be the directory directly
  above `db_mOTU/`, and that child should contain `mOTUsv4.1.versions`.
- If sylph reports that it cannot read its database, check that the installed
  sylph is 1.0 or later (`.syl2db` files) and that `sylph_DB` is a complete
  download (20,044,737,329 bytes for `gtdb-r232-c200-dbv2.syl2db`).
- If a sylph taxonomic profile lists `NO_TAXONOMY` clades, `sylph_taxDB` does
  not belong to the genomes of `sylph_DB`.
- If RiboFind tries to build an index and fails, check write access beside the
  configured SSU/LSU FASTA files.
- If functional profiling stops in `getSpecificDBpaths()`, check both the
  directory key for the selected alias and the exact reference filename in the
  table above.
- If Protal is skipped unexpectedly, inspect the per-sample `.Protal.skip` file
  and rerun with `-protalIgnoreErrors 0` to obtain strict validation details.
