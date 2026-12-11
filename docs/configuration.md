<!-- Documentation navigation -->
[Home](../README.md) | [Quick start](quickstart.md) | [Installation](install.md) | [Configuration](configuration.md) | [Mapping files](mapping_files.md) | [Workflows](common_workflows.md) | [Examples](examples.md) | [Profiling tutorial](profiling_tutorial.md) | [Strain-within guide](strainwithin.md) | [Outputs](outputs.md) | [Flag reference](flag_reference.md) | [FAQ](FAQ.md) | [Glossary](glossary.md)

---

# Configuration

MATAFILER4 stores most site-specific settings in `config.txt`. The pipeline can also override some paths from the mapping file via `#GlobalTmpDir` and `#NodeTmpDir`.

## Required path settings

| Setting | Meaning | Notes |
|---|---|---|
| `MFLRDir` | MATAFILER4 installation directory | Should point to the directory containing `MATAF4.pl`. |
| `DBDir` | Main database directory | Used by several profiling, annotation and classification steps. |
| `globalTmpDir` | Shared scratch visible from all compute nodes | Critical for exchanging intermediate files between jobs. |
| `nodeTmpDir` | Node-local temporary directory | Used for fast local I/O where supported by the cluster. |

## Temporary directory strategy

MATAFILER4 creates many large temporary files. A stable configuration should use:

- a globally visible scratch area for files shared between jobs;
- a node-local temporary directory for high-I/O steps;
- enough local disk space for assembly, mapping, binning and Diamond jobs;
- automatic scratch cleanup enabled unless debugging.

Relevant flags include `-globalTmpDir`, `-nodeTmpDir`, `-nodeHDDspace`, `-reduceScratchUse`, `-rm_tmpdir_reads` and `-rm_tmpInput`.

When a submitted job requests node-local scratch and `nodeTmpDir` is configured,
the submission wrapper creates a job-specific directory below `nodeTmpDir`,
exports it as `TMPDIR`, and runs the job from that directory. Generated submission
scripts and scheduler logs remain in their persistent `LOGandSUB` locations.

For Slurm, every job first starts in the persistent directory containing its generated
`LOGandSUB` script and receives `TMPDIR=/tmp`. This prevents dependent jobs from
inheriting a vanished parent-job node-scratch path. When node-local scratch is
requested, the wrapper then creates and enters `nodeTmpDir/matafiler4.$SLURM_JOB_ID`
before running the payload.

With `-reduceScratchUse 1`, cleanup is released only after final assembly
publication, ContigStats, configured binning, and configured ConsSNP/variant
work are either already complete or represented by successful terminal scheduler
dependencies. The cleanup worker verifies their published outputs again before
removing sample-owned BAM/CRAM indexes, stale SNP BED files, or the sample
scratch directory. Mapper and FASTA indexes adjacent to a generated assembly
are retained until every member of that assembly group is complete. Indexes
adjacent to external references are never removed.

For assembly-independent runs (`-assembleMG 0`), assembly and ContigStats
barriers are not required. Cleanup waits for the configured profiling and
reference-mapping jobs, then removes only sample-owned temporary files and
indexes. Binning, assembly consensus SNP, and structural-variant options require
an enabled assembly mode and are rejected during option validation.

## Scheduler settings

MATAFILER4 can autodetect supported schedulers, but this can be overridden with:

```bash
-submSystem slurm
```

Supported systems in the documentation and source are Slurm, SGE/qsub and LSF/bsub. For large runs, use:

```bash
-maxConcurrentJobs 600
-schedulerCapacityCheckJobs 10
-killDepNever 1
```

`-maxConcurrentJobs` counts all of the user's running and pending Slurm jobs,
not only dependency-pending work. MATAFILER4 adds each accepted submission to
the cached count and refreshes the exact scheduler count after
`-schedulerCapacityCheckJobs` submissions (default 10), or sooner when the
conservative count reaches the cap. In `-loopTillComplete` mode, a full
queue defers only new submissions; sample completion and cleanup inspection
continues, followed by a bounded scheduler polling delay and a retry of the same
range. `-killDepNever 1` can remove Slurm jobs
stuck in dependency states, but use it only when this matches your local scheduler policy.

ENA, SRA and GSA acquisition jobs use the dedicated `downloadQueue` Slurm partition.
Its default is set in the local `Mods/MATAFILERcfg.txt`, which the installer
creates from `Mods/config.old`; the supplied value is `nbi-download`. To
override it, edit the selected site `config.txt`:

```text
downloadQueue	my-network-partition
```

An explicitly empty `downloadQueue` value falls back to `mediumQueue`. This
lets installations without a separate network partition retain the ordinary
default. The queue choice is one-shot and applies only to the archive acquisition
job; dependent filtering, assembly, and mapping jobs use their normal queues.

`netQueue` remains available for other code paths that explicitly request a
general network-enabled queue. It likewise falls back to `mediumQueue` when
empty and uses the configured `longTime` wall time.

`maxMF4mem` sets the maximum GiB requested by automatic OOM retries in the
strain workflows. The supplied default is `512`; `-treeOOMMaxMemGB` remains an
explicit per-run override for tree construction.

The same ceiling applies when MATAFILER resubmits a Slurm job that was killed
for memory. If the `.etxt` log of a job script reports an out-of-memory kill,
the next submission of that script requests 1.5 times the memory of the killed
job, or the normally calculated request if that is larger. Each further
out-of-memory kill raises the request by another factor of 1.5.

## Database setup

GTDB and GTDB-Tk databases are used for MAG and MGS-related classification. The installer provides:

```bash
helpers/install/get_gtdb.pl
```

Example:

```bash
helpers/install/get_gtdb.pl all -v 226 -t /path/to/download/to -d /path/to/extract/to --tk split
```

`helpers/install/get_gtdb.pl configure -d /path/to/extract/to` points `GTDBPath`, `GTDB_GTDB`, `GTDB_lnks` and `GTDBtk_DB` in `Mods/config_DBs.txt` (of the checkout named by `MF4DIR`) at the extracted database, using `[DBDir]`-relative paths when it lies inside `DBDir`.

Delete the download directory only after confirming that the extracted database paths are configured correctly.

### GTDB marker HMMs

Every assembly gets its GTDB bac120/ar53 marker genes (ContigStats `G`,
`ContigStats/GTDBmg/marker_genes_meta.tsv`), which `geneCat.pl -MGset GTDB` and the MGS
steps read. `secScripts/assemblies/gtdbMarkers.pl` finds them with the 168 marker HMMs of
the installed GTDB release:

1. the `markers/` folder of the GTDB-Tk data (`GTDBtk_DB`), when it holds all 168 models;
2. otherwise MATAFILER4's own copy (`GTDBmarkerHMMs`, default `[DBDir]/MarkerG/GTDBmarkerHMMs/`),
   which `helpers/install/gtdbMarkerHMMs.pl` cuts out of the Pfam 33.1 and TIGRFAMs 15.0
   libraries, the releases of GTDB's marker models.

The extractor works as GTDB-Tk's marker step does. It searches each marker model with
GTDB's cutoffs (Pfam `--cut_ga`, TIGRFAM `--cut_nc`). The proteins found then compete
against the families outside the marker sets:

- A protein keeps a TIGRFAM marker only if that marker is its best hit among all TIGRFAMs.
- A Pfam marker whose family belongs to a Pfam clan is kept only if one of its domains
  survives PfamScan's clan resolution. Overlapping domains of the same clan are resolved by
  domain e-value, and nested families do not compete.

This removes, for example, hslV or holB proteins that the ClpX or DnaX models also match
(see the [benchmark](audits/2026-12-08/gtdb_marker_benchmark.md)). The libraries for this
step always come from the `competition/` folder of `GTDBmarkerHMMs`, which
`gtdbMarkerHMMs.pl` writes (about 700 MB):

- `tigrfam.HMM`, all 4,488 TIGRFAMs;
- `pfam_clans.hmm` and `pfam_clans.tsv`, the Pfam families of the clans that hold a Pfam
  marker, with their clans and nested families from `Pfam-A.hmm.dat`;
- `MANIFEST`.

The installer runs `gtdbMarkerHMMs.pl`. It does nothing when the marker models and the
competition libraries are already complete. Otherwise it takes the Pfam and TIGRFAM libraries
of the installed GTDB-Tk data (`markers/pfam/Pfam-A.hmm`, `markers/tigrfam/tigrfam.hmm`), or
downloads Pfam 33.1 and TIGRFAMs 15.0. `MATAF4.pl` stops at start when an assembly run
(`-assembleMG`) finds no complete set, and `-checkInstall` reports which folders are used.

Each marker table has a stone, `marker_genes.sto`. It records the extractor version, the GTDB
release, and a fingerprint of the models and the competition libraries. The fingerprint uses
name, accession, length, checksum and score cutoffs, so the same models in either folder count
as the same. The stone also records how many proteins competed (`competition_proteins`) and
how many marker assignments the competition removed (`competition_removed`). A table is
extracted again on the next run if it has no stone (it was made by the former
`extract_gtdb_mg.py`), another extractor version or other models. The sample is reopened for
that, and only its ContigStats `G` step runs again. Extractor version 2 (MATAF4 4.2.25) added
the competition, so tables from earlier versions are extracted again once.

The exact `config_DB` keys required for RiboFind, functional profiling,
MetaPhlAn 4, mOTUs 4, sylph, and Protal are listed in the
[read-based profiling tutorial](profiling_tutorial.md#2-link-the-databases-in-config_db).

### Protal database

MATAFILER needs Protal 0.7.8 or later (`.sam.zst` alignments, single-end and long
reads, the `READ_TYPE` map column) and refuses an older `protal` at start. The
base `MF4` environment still installs the Protal 0.6.0a package from bioconda, so
until a newer package is released point the `protal` and `protalProfileUtils` keys
in your config at a source build (`protal` and `scripts/protal_profile_utils` of the
[protal repository](https://github.com/hildebra/protalFastHit)); `qcmsa`, which
`-profileProtal 2` runs for the strain MSAs, has to be next to `protal` or on `PATH`.
Download a compatible Protal database as described in the
[official Protal documentation](https://protal.earlham.ac.uk/main.php?site=documentation#download-the-database),
then use either of these configurations:

```text
protal_db	/path/to/protal_database
```

or export the database path into the controller and compute-job environment:

```bash
export PROTAL_DB_PATH=/path/to/protal_database
```

The bundled `protal_db` setting is intentionally empty, so Protal falls back to
`PROTAL_DB_PATH` unless the selected site/user config overrides it. A missing value
is checked again inside each submitted job. `-ProtalMem` defaults to 100 GB and can
be adjusted for the selected full or mini database (a run on the full GTDB r226
database peaks at about 37 GB); `-ProtalCores` defaults to 4. These resources apply
to every Protal job: a downloaded sample's own job, a batch map of local samples
and the strain-MSA job. Give the batch jobs more cores when many local samples are
aligned together, or split them with `-protalBatchSize`.
`-protalIgnoreErrors` defaults to `1`: reads Protal cannot take with the chosen kind
of reads (other kinds, BAM input) are left out with a warning, and a sample without
usable reads is skipped. Set it to `0` to stop instead. It does not suppress Protal
execution failures.

Protal reads the samples' source files (yours, or the downloaded ones) directly, so
it needs no staging job and no node-local scratch. Its SAMs (zstd-compressed,
marker-gene alignments only) are written to the run scratch and deleted, unless
`-profileProtal 2` asks for strain MSAs: then each sample keeps its SAM
(`<sample>/Tax/Protal/<sample>.sam.zst`); plan for that space next to the profiles.
A batch of local samples holds all its SAMs in the run scratch until it finishes.

## Versioning

Record the following with every analysis:

```text
MATAFILER4 version or git commit
config.txt used
mapping file used
GTDB / GTDB-Tk version
functional database versions
scheduler and cluster partition used
```

This is especially important because MATAFILER4 is under active development and some option names are retained as legacy aliases.
