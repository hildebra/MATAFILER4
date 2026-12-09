<!-- Documentation navigation -->
[Home](../README.md) | [Quick start](quickstart.md) | [Installation](install.md) | [Configuration](configuration.md) | [Mapping files](mapping_files.md) | [Workflows](common_workflows.md) | [Examples](examples.md) | [Profiling tutorial](profiling_tutorial.md) | [Strain-within guide](strainwithin.md) | [Outputs](outputs.md) | [Flag reference](flag_reference.md) | [FAQ](FAQ.md) | [Glossary](glossary.md)

---

# Installing MATAFILER4

## Overview

MATAFILER4 is installed with the bundled installer script:

```bash
bash helpers/install/installer.sh
```

The installer uses `micromamba` to create and update the conda environments required by MATAFILER4. It can be rerun after MATAFILER4 updates: existing environments are updated in place from their definitions (`micromamba install -f`), new ones are created.

## Requirements

Before running the installer, make sure you have:

- a Linux/HPC environment
- `git`
- `bash`
- `micromamba` available in your `PATH`
- internet access during installation, unless environments and databases are managed manually by your local system administrators

The installer will abort if `micromamba` cannot be found.

## Basic installation

Clone the repository:

```bash
git clone https://github.com/hildebra/MATAFILER4.git
cd MATAFILER4
```

Run the installer:

```bash
bash helpers/install/installer.sh
```

The first run creates `config.txt` (a link to `Mods/MATAFILERcfg.txt`) and stops unless its
`DBDir` is the absolute path of an existing directory: all databases go below it (about 200 GB,
GTDB-Tk data alone about 110 GB). Choose a directory with enough space, for example project
storage or a database directory shared with other users' installations (see
[Database versions and a shared database directory](#database-versions-and-a-shared-database-directory)),
set `DBDir` to it in `config.txt`, and run the installer again:

```text
DBDir	/path/to/shared/MF4_DBs/
```

The installer warns when `DBDir` is not writable for you (databases already there are used,
missing ones cannot be downloaded) or lies in your home or MATAFILER4 directory.
`MATAF4.pl -checkInstall` also warns about a `DBDir` that is not an existing directory.

The first installation can take a long time because several environments and databases are created or downloaded.

The environments need about 12 GB, plus the package cache while they are built (see [Disk space](#disk-space)). The GPU binner GenomeFace (`-Binner 4`) needs another 9 GB and is installed only on request:

```bash
bash helpers/install/installer.sh --with-genomeface
```

### Disk space

micromamba keeps the environments and its package cache in your home directory by default (`~/micromamba/`), which is often small on HPC systems.

- **Package cache:** after each environment, the installer removes the downloaded tarballs, the packages no environment uses any more, and `*.mamba_trash` files (`micromamba clean --packages --tarballs --trash`). The index cache stays, so the next environment needs no new channel index download. Packages are hard-linked from the cache into the environments, so the cache costs little beyond that.
- **CPU builds:** `MF4semibin`, `MF4checkm2` and `MF4scgbinner` use CPU builds of PyTorch and TensorFlow, as MATAFILER runs SemiBin2, CheckM2 and SCGBinner on CPU nodes. Without these pins, an installation on a node with a GPU driver would get the CUDA builds (about 7 GB more for SemiBin2 and CheckM2, and 6 GB more for SCGBinner's PyTorch wheel).
- **GenomeFace:** `MF4genomeface` (about 9 GB: the GenomeFace package itself, CUDA 11.7, cuDNN, TensorFlow and RAPIDS) is installed and updated only with `--with-genomeface`. An existing `MF4genomeface` is otherwise left as it is; remove it with `micromamba env remove -n MF4genomeface` if you do not use `-Binner 4`.
- **Elsewhere:** if your home directory is too small, put micromamba's root prefix on a larger file system before installing (`MAMBA_ROOT_PREFIX`, or the `root_prefix` and `pkgs_dirs` settings in `~/.mambarc`). Keep the package cache on the same file system as the environments, otherwise packages are copied instead of hard-linked.
- **Measuring:** `du -sh ~/micromamba/envs/*` counts a hard-linked file only for the first environment it visits, so later environments look smaller than they are. `du -sh ~/micromamba/envs ~/micromamba/pkgs` gives the real total.

### Clean installation

To start from fresh environments, for example when updating an older installation:

```bash
bash helpers/install/installer.sh --clean
```

`--clean`:

1. Removes the obsolete environments of earlier installers (as `--remove-legacy-envs`, below).
2. Removes all MATAFILER4 environments (the `name:` of each `helpers/install/*.yml`) and creates them again. `MF4genomeface` is removed and created again only with `--with-genomeface`.
3. When all environments are built, runs `micromamba clean --all --trash`. This removes, from micromamba's package cache, the packages no environment uses (also those of the removed environments), the downloaded tarballs and the index cache. It also removes the `*.mamba_trash` files that updates leave inside environments. (Without `--clean`, the installer does the same after each environment, but keeps the index cache.)

Databases (`DBDir`), `config.txt` and `~/.bashrc` are not touched; add `--refresh-databases` to download the databases again.

- **Other projects:** the package cache is shared with your other micromamba environments. Their packages stay, but a later installation of a package that was removed from the cache downloads it again.
- **Your own additions:** packages you added to a MATAFILER4 environment by hand are not kept.
- **No environments until it finishes:** the MATAFILER4 environments are missing until the installer has created them again. Run `--clean` when no MATAFILER4 jobs are queued or running.

### Obsolete environments

Without `--clean`, obsolete environments are reported but left untouched:

- the `MGTK*` environments of MG-TK, and `MFF` of MATAFILER3;
- `MF4binners`, `MF4motus` and `MF4_R`, whose tools are in `MF4` and `MF4checkm2` since MATAFILER4 4.2.0.

To remove only these, without rebuilding the MATAFILER4 environments:

```bash
bash helpers/install/installer.sh --remove-legacy-envs
```

Old MG-TK installers also used the generic names `checkm2`, `motus`, `Rbase`, `comeBin`
and `metaMDBG`. The installer reports such environments but never removes them, as they may
belong to something else. Remove them yourself if MG-TK created them, e.g.
`micromamba env remove -n Rbase`.

To force a fresh download of the CheckM2, MetaPhlAn, sylph and functional databases:

```bash
bash helpers/install/installer.sh --refresh-databases
```

After the installer finishes, reload your shell configuration or start a new shell:

```bash
source ~/.bashrc
```

Activate the main MATAFILER4 environment:

```bash
micromamba activate MF4
```

Check the installation:

```bash
./MATAF4.pl -checkInstall
```

A missing required tool stops the check. GenomeFace (`MF4genomeface`) is optional: without it the check prints a warning and goes on, and only `-Binner 4` needs it.

## What the installer does

The installer performs the following main actions:

1. Checks that `micromamba` is available.
2. Creates `config.txt` if it does not already exist, based on the bundled MATAFILER configuration template.
3. Adds the following entries to `~/.bashrc`, unless they are already present:

```bash
export MF4DIR=/path/to/MATAFILER4/
export PERL5LIB="$PERL5LIB:/path/to/MATAFILER4/"
```

4. Reports obsolete environments (see [Obsolete environments](#obsolete-environments)).
   They are removed only with `--clean` or `--remove-legacy-envs`. With `--clean`, it also
   removes the MATAFILER4 environments, so that step 5 creates them all from scratch.
5. Creates or updates the MATAFILER4 conda environments:

| Environment | Main purpose |
|---|---|
| `MF4` | Main MATAFILER4 environment: read processing, mapping, assembly, gene prediction, gene catalogue, eggNOG-mapper and yoke, Kraken2, Protal, mOTUs, sylph, MetaBAT2, canopy, delly, Sniffles2, ENA/SRA download tools |
| `MF4phylo` | Phylogenetic tools for `buildTree5.pl` and the strain scripts; also the tools of `buildTree5.pl` options that `MF4` has as well (Clustal Omega, vsearch, DIAMOND, pprodigal, HMMER), since `buildTree5.pl` runs in `MF4phylo` |
| `MF4checkm2` | CheckM2, MetaPhlAn, and R with the packages of MATAFILER's R scripts |
| `MF4gtdbtk` | GTDB-Tk 2.6 (R226 reference data) |
| `MF4semibin` | SemiBin2 (CPU build of PyTorch) |
| `MF4clair3` | Clair3 for `-SNPcaller CL3`, with its bundled models (CPU build of PyTorch, about 3 GB). If it cannot be installed, the installer warns and continues |
| `MF4scgbinner` | SCGBinner (pinned to Python 3.9 / numpy 1.19, with the CPU wheel of PyTorch 2.0.0) |
| `MF4genomeface` | Optional, only with `--with-genomeface`: GenomeFace (GPU); uses an external NERSC package channel |

An existing environment is updated in place with `micromamba install -f <definition>`, also
when its `.yml` changed (since MATAF4 4.2.14; earlier installers removed and recreated it, which
downloaded and solved the whole environment again). Packages the `.yml` adds or whose pins it
changes are installed; packages you added by hand are kept. An in-place update never removes
packages a definition dropped: `--clean` recreates all environments from scratch. The
`.mf4-definition.sha256` files that earlier installers left in the environments are no longer
used.

After updating `MF4` from `helpers/install/MF4.yml`, the installer verifies
`wget`, `pigz`, `prefetch`, `fasterq-dump`, `vdb-validate`, `bgzip` (from
`htslib`, which compresses all pipeline output as BGZF; it is also checked in
`MF4phylo`), `protal`, `motus`, `vsearch`, `sylph` and `sylph-tax`. A missing
command stops installation immediately, preventing archive-backed samples from
failing later inside a workflow. In `MF4checkm2` it checks that the R packages
`ggtree`, `phytools`, `cowplot` and `rmarkdown` load.

`MF4` installs eggNOG-mapper v3 (3.0.0-beta6) with pip from its GitHub release,
because it is not on Bioconda yet. The build uses the environment's Cython and
compilers. The pip line in `MF4.yml` sets the version; the installer reads it from there.

- **Before updating `MF4`:** the installer removes the Bioconda
  eggnog-mapper 2.x package of an earlier `MF4`. Its package record would
  otherwise keep Python below 3.12 and let a later update reinstall or delete
  v3's files.
- **After updating:** it checks that the pinned version imports, including
  its compiled modules, and reinstalls it if not. It also creates
  eggNOG-mapper's built-in data folder (`site-packages/data`), which pip does
  not create. Without it, 3.0.0-beta6's `download_eggnog_data.py` fails even
  with `--data_dir`, and `emapper.py` without `--data_dir` crashes
  ([eggnogdb/eggnog-mapper#612](https://github.com/eggnogdb/eggnog-mapper/issues/612)).
  If you built `MF4` from `MF4.yml` without the installer, create it yourself:
  `mkdir -p "$(micromamba run -n MF4 python -c 'import site; print(site.getsitepackages()[0])')/data"`.
- **Newer release:** it prints a note when a newer eggNOG-mapper release
  exists on GitHub. To switch, update the pip line in `MF4.yml`.

v3 needs the eggNOG 7 data (about 45 GB), which the installer does not
download. Fetch it into `eggNOGm_path_DB` before the first gene catalogue:

```bash
mkdir -p <DBDir>/Funct/eggNOGmapper/v3.0/
download_eggnog_data.py -y --data_dir <DBDir>/Funct/eggNOGmapper/v3.0/
```

`MF4` also holds [yoke](https://github.com/falklab/yoke), which makes the
per-MAG function tables of each MGS (`MGS.pl -funcTables`). `MF4.yml` installs
its dependencies from conda-forge. The installer then adds yoke itself with
`pip install --no-deps`, at the version set by `YOKE_VERSION` in
`helpers/install/installer.sh`, so pip never replaces conda's numpy or pandas.
yoke is not part of `MF4.yml`: if it cannot be installed, the installer warns
and `MF4` is still usable. Without yoke, run `geneCat.pl`/`MGS.pl` with
`-funcTables 0`. To install it by hand:

```bash
micromamba run -n MF4 python -m pip install --no-deps "yoke @ git+https://github.com/falklab/yoke.git@v<version>"
micromamba run -n MF4 yoke --version
```

yoke's module scores run `rtk module`; `MGS.pl` points that at MATAFILER's own
`bin/rtk2`, so no separate rtk is needed.

MEGAHIT in `MF4` is built from source (since MATAF4 4.2.21). Bioconda has only
MEGAHIT 1.2.9; the upstream release `r20261126` has no conda package and no
binary. It fixes, among other things, single-end reads being mapped once per
thread in local assembly
([voutcn/megahit#387](https://github.com/voutcn/megahit/pull/387)). `MF4.yml`
still installs the Bioconda package, plus a C++ compiler, `cmake` and `make`.
The installer then:

- downloads the release source and checks its SHA-256 checksum
  (`MEGAHIT_TAG` and `MEGAHIT_SHA256` in `helpers/install/installer.sh`);
- builds it in a temporary directory with the compilers of `MF4` (about
  5 minutes on up to 8 cores) and runs MEGAHIT's own test (`megahit --test`);
- only then replaces `megahit`, `megahit_core*` and `megahit_toolkit` in
  `MF4`, and writes `share/mf4-megahit-build` in the environment (release
  and checksum of the installed `megahit_core`).

`megahit --version` still prints `v1.2.9` for this build, so check the marker
to see which one is installed:
`cat "$(micromamba run -n MF4 sh -c 'echo $CONDA_PREFIX')/share/mf4-megahit-build"`.
If a later package update overwrites the build, the next installer run sees
the changed checksum and builds it again. If the build fails (no internet, a
changed checksum, a compile error), the installer warns, keeps the log in
`.install_megahit.log`, and `MF4` keeps the MEGAHIT it has.

`MF4genomeface` is installed or updated only with `--with-genomeface`. It is
best-effort because its package metadata is hosted outside conda-forge and
Bioconda. If that external channel is unavailable, the installer prints a
warning and continues; rerun it later to install or update GenomeFace.

6. Installs the 168 GTDB marker HMMs for the marker genes of every assembly with
   `helpers/install/gtdbMarkerHMMs.pl`, together with the TIGRFAM and Pfam libraries that the
   markers compete against, as in GTDB-Tk. They go into `GTDBmarkerHMMs`
   (`[DBDir]/MarkerG/GTDBmarkerHMMs/`, about 700 MB). The script takes them from the Pfam and
   TIGRFAM libraries of installed GTDB-Tk data (`GTDBtk_DB`). Without GTDB-Tk data, it
   downloads Pfam 33.1 and TIGRFAMs 15.0 (about 370 MB, deleted afterwards). See
   [Configuration](configuration.md#gtdb-marker-hmms). The former `gits/XGTDB/` checkout of
   `extract_gtdb_mg` is no longer used. When it is present and there is no GTDB-Tk data, its
   HMM libraries are used instead of downloading them; it can be deleted afterwards.
7. Downloads selected databases where possible, to the locations `config.txt` gives
   for them (the same config keys the pipeline reads, by default under `DBDir`):

| Database | Config key (default) | Downloaded with |
|---|---|---|
| `hostile` human reference index `human-t2t-hla`, if `hostile` is available | `hostileDB` (`[DBDir]/hostile/`) | `HOSTILE_CACHE_DIR=<hostileDB> hostile index fetch` |
| CheckM2 | `checkm2DB` (`[DBDir]/CM2/db_v3/CheckM2_database/uniref100.KO.1.dmnd`) | `checkm2 database --download --path <directory holding CheckM2_database/>` |
| MetaPhlAn | `metPhl2_db` (`[DBDir]/MP4/mpa_vJan26_CHOCOPhlAnSGB_202611`) | `metaphlan --install --db_dir <directory> --index <last path element>` |
| mOTUs marker genes | `motus2_DB` (`[DBDir]/mOTUs/db_v4.1`, the directory holding `db_mOTU/`) | `motus downloadMGDB -db <motus2_DB>` |
| sylph: GTDB R232 species representatives (20 GB) and the GTDB R232 taxonomy of these genomes (5 MB) | `sylph_DB` (`[DBDir]/sylph/gtdb-r232/gtdb-r232-c200-dbv2.syl2db`) and `sylph_taxDB` (`[DBDir]/sylph/gtdb-r232/gtdb_r232_metadata.tsv.gz`) | `wget -c` from the sylph authors' host and from Zenodo (the files of the sylph documentation's [pre-built databases](https://sylph-docs.github.io/pre-built-databases/)) |

   The installer never lets MetaPhlAn or mOTUs install a database into their environment,
   and `MATAF4.pl` always passes the configured database to them (`--db_dir`/`--index`,
   `-db`), so a profile never falls back to, or downloads into, an environment. To keep
   the databases elsewhere, for example on shared project storage, set `DBDir` or the
   individual keys in `config.txt` before running the installer. A key set to nothing
   skips that download (with a warning); `MATAF4.pl` then stops when that profiler is
   requested. The installer reads the paths with `helpers/install/configPath.pl`
   before it builds any environment and stops if `config.txt` cannot be read.

The installer can download CheckM2 only to a `checkm2DB` inside a `CheckM2_database/`
directory, which is where `checkm2 database --download` puts it. GTDB-Tk data (`GTDBtk_DB`,
about 110 GB) is installed with `get_gtdb.pl` (see [below](#gtdb-and-gtdb-tk-databases));
the installer only checks it.

The sylph files are downloaded by name: a prebuilt GTDB R232 database
(`gtdb-r232-c<N>-dbv<N>.syl2db` or `.syldb`) and `gtdb_r232_metadata.tsv.gz`. Any other
file in `sylph_DB` or `sylph_taxDB` (another release, your own genomes) is used when it
exists and is otherwise left to you, with a warning. An interrupted download stays as
`<file>.part` and is resumed by the next installer run. sylph profiles use the GTDB R232
taxonomy, whereas GTDB-Tk 2.6 classifies MAGs with R226 (see the
[profiling tutorial](profiling_tutorial.md#2-link-the-databases-in-config_db)).

### Functional annotation databases

The installer then installs the seven functional databases of the gene catalogue
(`geneCat.pl -functDB`, `-mode KOfam`, `-mode AMRFinder`) and of read-based profiling
(`MATAF4.pl -DiaDBs`) with `helpers/install/funcDBs.pl`. Each goes into a folder named after
its version, below `[DBDir]/Funct/`, which is where `Mods/config_DBs.txt` points the config key:

| Database | Config key | Default folder below `[DBDir]/Funct/` | Size | Licence |
|---|---|---|---|---|
| KOfam 2026-10-01 | `FOAMhmm_DB` (the file `kofam.hmm`) | `KOfam/2026-10-01/` | 1.5 GB download, about 7 GB installed | KEGG licence terms apply to the KO definitions (commercial use needs a licence) |
| AMRFinderPlus HMMs 2026-10-29.1 | `ABresHMM_DB` (the file `AMR.LIB`) | `AMRFinderPlus/2026-10-29.1/` | 110 MB | public domain (NCBI) |
| mobileOG-db beatrix-1.6 | `ACL_path_DB` | `mobileOG/beatrix-1.6/` | 440 MB download, 0.8 GB installed | GPL-3.0 |
| CARD 4.0.2 | `ABRcard_path_DB` | `CARD/4.0.2/` | 5 MB download, 10 MB installed | free for academic use; commercial use needs a licence from McMaster University |
| VFDB (current release) | `VirDB_path_DB` | `VIRDB/` | 10 MB download, 40 MB installed | free to use, cite VFDB |
| TCDB (current release) | `TCDB_path_DB` | `TCDB/` | 14 MB download, 40 MB installed | CC BY-SA 3.0 |
| CAZy, as redistributed by dbCAN (08 May 2026) | `CAZy_path_DB` | `CAZy/dbCAN_08052026/` | 2.5 GB download, about 5.5 GB installed | cite CAZy and dbCAN |

The installer prints each database's licence note as it installs it. `funcDBs.pl` writes
exactly the files the pipeline reads (KOfam's `kofam.hmm` and `ko_list`, AMRFinderPlus'
`AMR.LIB` and `AMR.LIB.anno.tsv`, `mobileOG-db.faa`, `card.parsed.f11.faa` and its `.tab.map`,
`VFDB_setA_pro.fas`/`VFDB_setB_pro.fas` and `VF.tab`, `tcdb.faa` and `TCDBhir.txt`, `CAZyDB.fa`
and `cazy_substrate_info.txt`) and builds the DIAMOND index and length table of each protein
FASTA, so `DBDir` need not be writable for the users of a shared installation. A database whose
files are complete is not downloaded again. A database whose key is set to nothing in
`config.txt` is skipped, and so is one whose key names a file of another database (for example
the former FOAM library `FOAM-hmm_rel1.hmm` in `FOAMhmm_DB`), with a warning: the installer
never writes into the folder of an older database. To use the new databases, remove such a
key from `config.txt` (the default then applies) and run the installer again. A failed
download only warns; the other databases are still installed.

The VFDB server sometimes answers scripts with a browser check instead of the file. Then
download `VFDB_setA_pro.fas.gz` and `VFDB_setB_pro.fas.gz` from the
[VFDB download page](https://www.mgc.ac.cn/VFs/download.htm) with a browser, put them into
the VFDB folder and run the installer again: a source file that is already there under its
download name is used. The same works for every other source file of the table above.

The commands behind the installer step:

```bash
perl helpers/install/funcDBs.pl table                          # id, name, key, version, folder, size, licence
perl helpers/install/funcDBs.pl install cazy /path/to/DBs/Funct/CAZy/dbCAN_08052026 --threads 16
perl helpers/install/funcDBs.pl complete cazy /path/to/DBs/Funct/CAZy/dbCAN_08052026 && echo complete
```

KEGG (`KEGG_path_DB`, `-functDB KGM`) is licensed and is not downloaded.

### Database versions and a shared database directory

mOTUs, CheckM2 and GTDB-Tk each need a database that matches their version, and the tool
version alone does not tell which: mOTUs 4.0.x uses database 4.0, 4.1.0 downloads 4.1 and still
reads 4.0; CheckM2 1.0.x needs DIAMOND database version 2, 1.1.0 and later version 3 (not
usable by 1.0.x); GTDB-Tk 2.4.1-2.6.1 use GTDB release R226 (or R220), 2.7 and later R232.
`helpers/install/dbVersions.pl` holds this table:

```bash
perl helpers/install/dbVersions.pl table                     # tool, database, first and last tool version
perl helpers/install/dbVersions.pl folder gtdbtk 2.6.1       # r226
perl helpers/install/dbVersions.pl check checkm2 1.1.0 /path/to/uniref100.KO.1.dmnd
```

Each database sits in a folder named after the database version only, so one copy serves every
tool version that can use it:

| Database | Used by | Default location |
|---|---|---|
| mOTUs database 4.1 | mOTUs ≥ 4.1.0 | `[DBDir]/mOTUs/db_v4.1/db_mOTU/` |
| mOTUs database 4.0 | mOTUs ≥ 4.0.0 | `[DBDir]/mOTUs/db_v4.0/db_mOTU/` |
| CheckM2 DIAMOND database v3 | CheckM2 ≥ 1.1.0 | `[DBDir]/CM2/db_v3/CheckM2_database/uniref100.KO.1.dmnd` |
| CheckM2 DIAMOND database v2 | CheckM2 1.0.x | `[DBDir]/CM2/db_v2/CheckM2_database/uniref100.KO.1.dmnd` |
| GTDB R226 | GTDB-Tk 2.4.1-2.6.1 | `[DBDir]/MarkerG/GTDB_r226_MGTK/gtdb/r226/` |
| GTDB R232 | GTDB-Tk ≥ 2.7.0 | `[DBDir]/MarkerG/GTDB_r232_MGTK/gtdb/r232/` |

So several MATAFILER4 installations can point their `DBDir` (in each `config.txt`) at one
database directory, for example the installations of all users of an HPC file system: the
first installer run downloads a database, later runs find it and use it, and only a tool update
that needs another database version adds a folder next to it.

- The installer and `get_gtdb.pl` make what they download readable for all users
  (`chmod -R a+rX`). The downloading user needs write access to the shared directory.
- A database already present is used as it is (MetaPhlAn index, mOTUs, Hostile, CheckM2, sylph,
  the functional databases), also when its version marker belongs to another user and cannot
  be updated.
- The installer checks that `motus2_DB`, `checkm2DB` and `GTDBtk_DB` fit the installed mOTUs,
  CheckM2 and GTDB-Tk, and never downloads a database into a folder named for another version;
  `get_gtdb.pl configure` checks the GTDB-Tk in `MF4gtdbtk`, and `MATAF4.pl -checkInstall`
  reports all three.
- A database of an earlier installation in the old, unversioned place (`[DBDir]/mOTUs/db_mOTU/`,
  `[DBDir]/CM2/CheckM2_database/`, `gtdb/release226/`) is linked under its versioned name when
  it is the right version. It is never moved, since other installations may still use the old
  path.
- `--refresh-databases` downloads again into the shared folders, which affects every
  installation using them.

Do not let the tools download databases themselves: `checkm2 database --download` without
`--path` writes to `~/databases`, and GTDB-Tk's `download-db.sh` without `-d` to the GTDB-Tk
environment, both usually in your home directory.

Successful CheckM2, MetaPhlAn, mOTUs and sylph downloads receive version marker files.
Missing or mismatched markers cause the installer to try the database setup again;
`--refresh-databases` forces a fresh download. Database downloads are best-effort:
network or permission failures produce warnings but do not abort installation of the
software environments. If a database directory belongs to the current user but is
missing its owner write/search bits, the installer repairs those bits before retrying.

## Configuration after installation

After installation, check `config.txt` in the MATAFILER4 directory. At minimum, confirm these paths:

```text
MFLRDir      /path/to/MATAFILER4/
DBDir        /path/to/MATAFILER4/data/DBs/
globalTmpDir /path/to/global/scratch/
nodeTmpDir   /path/to/node/local/tmp/
```

For HPC use, `globalTmpDir` should be visible from all compute nodes, while `nodeTmpDir` should point to node-local temporary storage if available. Correct temporary-directory configuration is important for performance and for avoiding excessive I/O on shared storage.

## GTDB and GTDB-Tk databases

GTDB and GTDB-Tk databases are required for MAG classification and GTDB marker-gene workflows. The installer prints the recommended download command at the end of installation.

Example:

```bash
helpers/install/get_gtdb.pl all -v 226 -t /path/to/download -d <DBDir>/MarkerG/GTDB_r226_MGTK --tk split
```

The GTDB-Tk data goes to `gtdb/<folder>` of the `-d` directory, the versioned folder of the
release (`gtdb/r226` for R226, see [Database versions](#database-versions-and-a-shared-database-directory)),
and `configure` points `GTDBtk_DB` there. Data extracted by an earlier version of the script
(`gtdb/release226`) is linked under that name. `configure` also warns when the GTDB-Tk in
`MF4gtdbtk` cannot use the release.

GTDB-Tk 2.5 and later compare genomes with skani against sketches of the reference genomes.
MATAFILER4 keeps these sketches in `GTDBtk_skani` (`[DBDir]/GTDBtk/Skani/`), one folder per
GTDB-Tk version and `GTDBtk_DB` path, named like `GTDB_2.6_r226_1a2b3c4d/`; the file
`GTDB_2.6_r226_1a2b3c4d.datapath` beside it holds the data path. The first GTDB-Tk run with a
new version or data path sketches the references again. Sketches contain the reference paths
they were made from, and GTDB-Tk stops with `'NoneType' object has no attribute 'startswith'`
when they differ from the current data path (also when one path is a link to the other).
Folders of paths no longer used can be removed, e.g. the `GTDB_2.6/` of MGS 0.56 and earlier,
unless another installation that shares the `DBDir` still uses them.

The temporary download directory passed with `-t` can be removed after the database has been extracted and configured. See:

```bash
helpers/install/get_gtdb.pl -h
```

for additional options, including workflows where download and extraction need to be run separately (`download` on a machine with internet access, `extract` where the database should live, then `configure`). `configure` (and `all` when run interactively) updates the GTDB keys in `Mods/config_DBs.txt` of the MATAFILER4 checkout named by `MF4DIR`, keeping a numbered backup (`Mods/config_DBs.bupN`). Keys set in your `config.txt` take precedence over `Mods/config_DBs.txt`, so remove or update GTDB entries there. The script needs GNU tar and wget (or curl for `--tk full`); it uses pigz when available.

## Updating MATAFILER4

To update MATAFILER4 itself:

```bash
cd /path/to/MATAFILER4
git pull
```

Then rerun the installer to update environments if dependency definitions changed:

```bash
bash helpers/install/installer.sh
```

This is expected usage. Existing environments are updated in place, so only new or changed packages are downloaded.

If `git pull` stops with `Your local changes to the following files would be overwritten by merge` and lists programs in `bin/` (`bin/sdm`, `bin/LCA`, ...), these were made executable by hand. Before 2026-12-09, git stored them without the executable bit, and the update changes it. Reset them and pull again:

```bash
git checkout -- bin
git pull
```

When updating from MATAFILER4 4.1 or earlier, run the installer once with `--clean` instead (see [Clean installation](#clean-installation)). It removes `MF4binners`, `MF4motus`, `MF4_R` and any MG-TK environments, rebuilds the remaining environments, and clears the package cache of what they no longer use:

```bash
bash helpers/install/installer.sh --clean
```

## Running the unit tests

The Perl unit tests in `t/` check the pipeline code without submitting jobs or needing databases. Run them after installing or updating MATAFILER4, and before changing pipeline code:

```bash
cd /path/to/MATAFILER4
perl helpers/runTests.pl            # all tests, 4 in parallel
perl helpers/runTests.pl strain     # only test files whose name matches "strain"
perl helpers/runTests.pl -jobs 1 -v sdm_cleaner   # one file, full output
```

The runner works from any directory and needs only Perl and the core module `TAP::Harness`. It prints a summary and exits with a non-zero status if any test fails. Tests that need a compiled helper from `bin/` (for example `MSAfix`) skip themselves when it is missing; the summary lists these. Tests marked `TODO` document known issues: they are reported but do not fail the run.

New tests are plain Perl files named `t/<topic>.t` using `Test::More`. They should exercise behaviour (run a function or script on a small fixture and check the result) rather than match the source code text.

## Troubleshooting installation

### `micromamba could not be found`

Install micromamba and ensure it is available in your `PATH`, then rerun the installer.

### Old pre-MATAFILER4 entries in `.bashrc`

The installer checks for obsolete shell configuration blocks from earlier MATAFILER releases. If it finds them, remove the lines after the legacy marker:

```text
##------------> MG-TK ADDED
```

Then rerun the installer.

### Conda dependency conflicts

The installer already uses flexible channel priority for micromamba environment creation. If conflicts persist, update micromamba and rerun the installer. If an environment was updated in place many times, `bash helpers/install/installer.sh --clean` rebuilds all of them from scratch. On managed HPC systems, it may be preferable to ask local support to inspect the failing environment YAML file in `helpers/install/`.

### CheckM2, MetaPhlAn, mOTUs or sylph database download fails

The database downloads are optional during software installation. A failure leaves
the corresponding version marker absent and the installer continues, so rerunning it
will try again. For a MetaPhlAn permission warning, inspect both Unix mode bits and
any HPC filesystem ACL:

```bash
ls -ld /path/to/DBDir/MP4
getfacl /path/to/DBDir/MP4  # if getfacl is available
```

If you own the directory, `chmod u+rwx /path/to/DBDir/MP4` is normally
sufficient. Otherwise use a database location you own (set it in `config.txt`) or ask
the directory owner or cluster administrator to grant access.

Activate the relevant environment and retry manually, with the locations of your
`config.txt` (here the defaults under `DBDir`). Always give the database directory:
without `--db_dir` or `-db`, MetaPhlAn and mOTUs install their database inside the
environment, usually in your home directory.

```bash
micromamba activate MF4checkm2
checkm2 database --download --path /path/to/DBDir/CM2/db_v3/
metaphlan --install --db_dir /path/to/DBDir/MP4/ \
  --index mpa_vJan26_CHOCOPhlAnSGB_202611

micromamba activate MF4
motus downloadMGDB -db /path/to/DBDir/mOTUs/db_v4.1/

# sylph: -c resumes an interrupted download of the 20 GB database
mkdir -p /path/to/DBDir/sylph/gtdb-r232
wget -c -P /path/to/DBDir/sylph/gtdb-r232 \
  https://faust.compbio.cs.cmu.edu/sylph-stuff/gtdb-r232-c200-dbv2.syl2db \
  https://zenodo.org/records/19646381/files/gtdb_r232_metadata.tsv.gz
```

See the [profiling tutorial](profiling_tutorial.md) for the matching `config_DB` entries.

### Installation was interrupted

Rerun:

```bash
bash helpers/install/installer.sh
```

The installer is designed to create missing environments and update existing ones.

## After installation

A minimal sanity check is:

```bash
source ~/.bashrc
micromamba activate MF4
./MATAF4.pl -checkInstall
```

Then continue with the [quick start](quickstart.md) or the [common workflows](common_workflows.md).
