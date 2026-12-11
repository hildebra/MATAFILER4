<!-- Documentation navigation -->
[Home](../README.md) | [Quick start](quickstart.md) | [Installation](install.md) | [Configuration](configuration.md) | [Mapping files](mapping_files.md) | [Workflows](common_workflows.md) | [Examples](examples.md) | [Profiling tutorial](profiling_tutorial.md) | [Strain-within guide](strainwithin.md) | [Outputs](outputs.md) | [Flag reference](flag_reference.md) | [FAQ](FAQ.md) | [Glossary](glossary.md)

---

# Mapping files

The MATAFILER4 mapping file is the central description of samples, input paths, grouping structure, and run-level output locations. It is parsed by `readMap()` in `Mods/GenoMetaAss.pm` and should be treated as a strict, tab-delimited control file.

Use Linux line endings where possible. The parser removes general newline characters, but many external tools can silently damage the map structure if they reorder rows, drop lines beginning with `#`, or convert tabs to spaces.

## Minimal valid map

The first row must be the header and must contain `#SmplID`. For local inputs,
the second column must be either `Path` or `SmplPrefix`. Accession-only maps
can use `ENAdownload`, `SRAdownload` or `GSAdownload` without either
local-location column.

```text
#SmplID	Path	AssmblGrps	SeqTech
#OutPath	/path/to/output_base
#RunID	my_run
#DirPath	/path/to/raw_reads
Sample01	Sample01_dir	Subject01	hiSeq
Sample02	Sample02_dir	Subject01	hiSeq
```

The run-level output directory is built as:

```text
#OutPath/#RunID/
```

By default, each sample-level output directory is named after `#SmplID`:

```text
#OutPath/#RunID/<SmplID>/
```

Older MATAFILER folder layouts can still be inferred or forced by legacy options, but new analyses should use the sample-ID based folder layout.

## Header rules

`readMap()` applies several hard checks to the header:

| Rule | Consequence |
|---|---|
| The first data row is interpreted as the header. | Do not put comments or metadata above the header. |
| The header must contain `#SmplID`. | The parser stops if it cannot find this column. |
| The header must contain at least one of `Path`, `SmplPrefix`, `ENAdownload`, `SRAdownload`, or `GSAdownload`. | The parser stops if no primary-input column is present. |
| If `Path` or `SmplPrefix` is present, one of them must be the second column. | Accession-only headers do not need a local-location column. |
| Other recognised columns can be elsewhere. | Their position is detected by column name. |

Recommended header patterns are therefore:

```text
#SmplID	Path	AssmblGrps	SeqTech
```

or:

```text
#SmplID	SmplPrefix	AssmblGrps	SeqTech
```

Do not set both `Path` and `SmplPrefix` for the same sample row. If both fields are non-empty, MATAFILER4 treats this as unsafe because it may use the same reads twice.

## Required run-level tags

The following tags are parsed from lines beginning with `#` after the header. They must appear before sample rows that depend on them.

| Tag | Required | Meaning |
|---|---:|---|
| `#OutPath` | yes | Base output directory. MATAFILER4 appends `#RunID` unless it is already present. |
| `#RunID` | yes | Run identifier and output subdirectory name below `#OutPath`. |
| `#DirPath` | local inputs only | Base input directory for following local sample rows. It may be omitted by accession-only maps. |

Example with two input locations:

```text
#SmplID	Path	AssmblGrps
#OutPath	/path/to/results
#RunID	study_A
#DirPath	/data/run_001
Sample01	Sample01_dir	Subject01
Sample02	Sample02_dir	Subject01
#DirPath	/data/run_002
Sample03	Sample03_dir	Subject02
Sample04	Sample04_dir	Subject02
```

## Optional run-level tags parsed by `readMap()`

| Tag | Value | Meaning |
|---|---|---|
| `#NodeTmpDir` | path | Overrides the node-local temporary directory from `config.txt`. |
| `#GlobalTmpDir` | path | Overrides the globally visible temporary directory from `config.txt`. |
| `#mocatFiltPath` | path | Path to pre-filtered MOCAT reads when raw reads cannot be used. Prefer raw reads unless there is a specific reason. |
| `#illuminaClip` | path | Per-map Illumina adapter/clip file path used by trimming-related routines. |
| `#RelaxSMPLID` | `TRUE` | Relaxes some sample-ID checks. Use only for legacy maps; new maps should not require this. |
| `#WARNING` | `OFF` | Disables selected map safety warnings, including duplicate read-location checks and numeric assembly-group warnings. Use only after manual review. |
| `#inputFQregex1` | regular expression | Selects the read-1 files of the sample rows after this line, instead of `-inputFQregex1`. See [Read-file patterns in the map](#read-file-patterns-in-the-map). |
| `#inputFQregex2` | regular expression | Selects the read-2 files of the sample rows after this line, instead of `-inputFQregex2`. |
| `#inputFQregexSingle` | regular expression | Selects the single-read files of the sample rows after this line, instead of `-inputFQregexSingle`. |

`#RelaxSMPLID TRUE` does not make arbitrary sample IDs safe. It only relaxes selected checks; downstream file names, FASTA headers, and matrices are still easier to handle when sample IDs are simple.

## Recognised sample columns

| Column | Required | Meaning | Notes |
|---|---:|---|---|
| `#SmplID` | yes | Unique sample identifier used throughout output directories, sequence headers, and matrices. | Must not be empty or duplicated. |
| `Path` | conditional | Relative sample directory under the current `#DirPath`. | Required for local directory inputs; omit for accession-only maps. |
| `SmplPrefix` | conditional | File prefix under the current `#DirPath`. | Required for local prefix inputs; omit for accession-only maps. |
| `SeqTech` | no | Sequencing technology for primary reads. | Recognised values: `ONT`, `PB`, `ill`, `hiSeq`, `454`, `SLR`, `proto`, `miSeq`, `AVITI`, `GAII`, `GAII_solexa`, or empty. `AVITI` selects the AVITI-specific SDM filtering configuration. |
| `SeqTechSingl` | no | Sequencing technology for single-read input. | Same recognised values as `SeqTech`. |
| `ReadLength` | no | Expected read length. | Usually autodetected; set only if required. |
| `AssmblGrps` | no | Samples with the same value are assembled together. | Use descriptive non-numeric group IDs such as `Subject01`. |
| `MapGrps` | no | Samples with the same value are combined for reference/secondary mapping logic. | Internally prefixed with `M_`. Use sparingly. |
| `FamilyGrps` | no | Family/group label for family-aware downstream routines. | Used by some MAG/MGS-related post-processing. |
| `SupportReads` | no | Additional support reads for hybrid assemblies or special workflows. | Use typed entries such as `PB:/path/to/file.bam`, `ONT:/path/to/file.fastq.gz`, or `mate:/path/to/dir/`. |
| `ExcludeAssembly` | no | `1` excludes the sample from assembly/gene-catalog gene collection. | Defaults to `0`. |
| `EstCoverage` | no | Legacy coverage-estimation switch. | Deprecated; defaults to `0`. |
| `cut5PR1` | no | Number of bases to trim from the 5′ end of read 1. | Defaults to `0`. |
| `cut5PR2` | no | Number of bases to trim from the 5′ end of read 2. | Defaults to `0`. |
| `firstXreadsRd` | no | Read only the first X reads for this sample. | Defaults to `0`, meaning no per-sample limit. |
| `firstXreadsWr` | no | Write only the first X reads for this sample after processing. | Defaults to `0`, meaning no per-sample limit. |
| `ENAdownload` | conditional | ENA run, sample, study, or project accession. | Downloads archive FASTQs from EBI and validates ENA byte counts, MD5 checksums, gzip streams, and FASTQ records. |
| `SRAdownload` | conditional | SRA run, sample, study, or project accession. | Downloads through NCBI SRA Toolkit, validates the SRA object, converts to gzip FASTQ, and validates FASTQ records. |
| `GSAdownload` | conditional | GSA project, run, experiment, sample or BioProject accession (`CRA…`, `CRR…`, `CRX…`, `SAMC…`, `PRJCA…`), or a run with its project (`CRA…/CRR…`). | Downloads FASTQs from the CNCB-NGDC Genome Sequence Archive and validates GSA's byte counts, MD5 checksums, gzip streams, and FASTQ records. |

## Downloading ENA, SRA and GSA samples from a mapping file

`ENAdownload`, `SRAdownload` and `GSAdownload` let MATAFILER4 acquire public reads when an
unfinished sample is reached. The download is performed by
`secScripts/fileManage/ENASRAdl.pl` in the sample's shared scratch directory; the
archive FASTQs are not copied into the permanent input directory.

### Minimal archive-only maps

An ENA-only map needs a sample ID and an ENA accession, but no `Path`,
`SmplPrefix`, or `#DirPath`:

```text
#SmplID	ENAdownload	SeqTech	AssmblGrps
#OutPath	/path/to/results
#RunID	public_ena
PublicGut1	ERR1234567		PublicGut1
```

The equivalent NCBI SRA map is:

```text
#SmplID	SRAdownload	SeqTech	AssmblGrps
#OutPath	/path/to/results
#RunID	public_sra
PublicSoil1	SRR12345678		PublicSoil1
```

The empty `SeqTech` cells are intentional. Technology is inferred from archive
metadata after the download has been validated.

A map for the CNCB-NGDC Genome Sequence Archive (GSA,
<https://ngdc.cncb.ac.cn/gsa/>) names projects (`CRA…`), runs (`CRR…`),
experiments (`CRX…`), samples (`SAMC…`) or BioProjects (`PRJCA…`), or runs
together with their project (`CRA…/CRR…`):

```text
#SmplID	GSAdownload	SeqTech	AssmblGrps
#OutPath	/path/to/results
#RunID	public_gsa
PublicTea1	CRR151603		PublicTea1
PublicONT1	SAMC430391		PublicONT1
PublicONT2	CRA004499/CRR301002	ONT	PublicONT2
```

The runs, their file sizes, platform and library strategy come from GSA's run
table on `ngdc.cncb.ac.cn`, so an empty `SeqTech` is inferred as for ENA
(`PublicONT1` becomes `ONT`). The table is not a documented GSA interface. When
it does not answer for a project (`CRA…` or `CRA…/CRR…`), the project is
downloaded from its `md5sum.txt` alone, without platform or sizes: an empty
`SeqTech` then means Illumina, which is why `PublicONT2` sets it. The other
accession types need the table. Only public, released GSA data can be
downloaded. Controlled-access human data (GSA-Human, `HRA…`) needs an approved
access request at <https://ngdc.cncb.ac.cn/gsa-human/>; download it yourself and
give the files with `Path` or `SmplPrefix`.

### Mixing local, ENA, SRA, and GSA inputs

A single map may contain all source types. Because this header contains a
local `SmplPrefix` column, it remains the second column. Leave `SmplPrefix` blank
on archive rows, and leave both archive columns blank on local rows:

```text
#SmplID	SmplPrefix	ENAdownload	SRAdownload	SeqTech	AssmblGrps
#OutPath	/path/to/results
#RunID	mixed_inputs
#DirPath	/path/to/local_fastq
LocalGut1	LocalGut1			hiSeq	LocalGut1
PublicGut1		ERR1234567			PublicGut1
PublicSoil1			SRR12345678		PublicSoil1
```

Each row must select exactly one primary-input mechanism:

- a non-empty `Path` or `SmplPrefix` for local input;
- a non-empty `ENAdownload` for retrieval from EBI;
- a non-empty `SRAdownload` for retrieval with the NCBI SRA Toolkit; or
- a non-empty `GSAdownload` for retrieval from CNCB-NGDC GSA.

Do not combine a local source with an archive accession on the same row, and do
not set more than one archive column. Archive-backed samples still require a unique
`#SmplID`, but must not receive a `Path` or `SmplPrefix` value. An unused local
column can remain in a mixed map as long as its archive-row cells are empty.

### Accession and technology rules

`ENAdownload` and `SRAdownload` accept run, sample, study, or project accessions
that the selected provider can resolve to public read runs; `GSAdownload` accepts
the GSA accessions listed above. Comma-, semicolon-, or
whitespace-separated accessions in one cell are treated as multiple libraries of
the same MATAFILER sample. Duplicate accessions in that cell are ignored.

When `SeqTech` is empty or absent, the archive platform is mapped to `ONT`, `PB`,
`454`, or `ill`. Illumina platforms and unavailable or unknown platform metadata
use `ill`. An explicitly supplied `SeqTech` takes precedence over inference. A
set of accessions that resolves to incompatible technologies is rejected rather
than silently combining unlike reads.

### Download, validation, retry, and cleanup

For an unfinished archive-backed sample, the MATAF4 controller submits a
dedicated acquisition job and defers all of that sample's processing. The job
runs on `downloadQueue`, which is `nbi-download` in the shipped internal
configuration. A site can override it in its selected `config.txt`; an explicitly
empty value falls back to `mediumQueue`. The selected partition's compute node,
not the controller host, needs outbound HTTPS access.

The download job is recorded in the normal sample lock, preventing a second
controller pass from racing it. After the job finishes, rerun MATAF4; a
`-loopTillComplete` run handles this later pass automatically. With `-submit 0`,
MATAF4 writes `LOGandSUB/accession_download.sh` but neither submits it nor accesses
the archive. Local `-submSystem bash` execution is synchronous and can continue
in the same pass.

Provider-specific validation is as follows:

- ENA metadata and FASTQ locations are obtained from the ENA Portal API. Files
  are accepted only from EBI HTTPS locations and must match ENA's byte counts and
  MD5 checksums.
- SRA runs are fetched with `prefetch`, validated with `vdb-validate`, converted
  with `fasterq-dump --split-3`, and compressed with `pigz` or `gzip`.
- GSA runs, file locations, byte counts, platform, layout and library strategy
  come from GSA's run table (`ngdc.cncb.ac.cn/gsa/search/getRunInfoByCra` for
  projects, `getRunInfo` for experiments, samples and BioProjects; a bare run's
  project from GSA's search page). That host refuses wget's own user agent, so
  these requests name themselves `MATAFILER4`. The MD5 checksums come from the
  project's `md5sum.txt` on `https://download.cncb.ac.cn/`, in the storage area
  the table names (`gsa`, `gsa2`, …; without the table they are tried in turn).
  Files are fetched over HTTPS from that host and must match GSA's byte counts
  (when the table gave them) and MD5 checksums. `--exclude-strategy` and
  `--library-strategy` select runs as for ENA. Read mates are told apart by
  GSA's names (`CRR…_f1.fq.gz`, `CRR…_r2.fq.gz`). Runs with only BAM, SRA or
  archive files are skipped with a warning. The download host refuses or resets
  a share of connections, which are retried.
- For all providers, every gzip stream and every FASTQ record is read and
  checked. Paired SRA outputs must contain the same number of records.

A validated download is reused on a subsequent MATAF4 pass. If acquisition or
validation fails, the scheduler job exits nonzero and retains the sample scratch
area for diagnosis or retry. Inspect `accession_download.sh.etxt`, correct the
network, accession, tool, or scratch-space problem, and rerun the same MATAF4
command.

The permanent sample output contains `input_accession.json`, recording the
provider, requested and resolved accessions, platform, inferred technology,
download time, and validated files. The FASTQs themselves remain temporary. They
are removed only after the configured terminal outputs pass the finished-sample
cleanup barrier; accession downloads are removed at that point even when general
scratch retention is enabled with `-reduceScratchUse 0`.

SRA conversion temporarily needs space for both the SRA object and uncompressed
FASTQs, so size the shared scratch location accordingly. A standard installation
puts `wget`, `pigz`, `prefetch`, `fasterq-dump`, and `vdb-validate` in the base
`MF4` Conda environment. `ENASRAdl.pl` resolves these commands through
`getProgPaths()` using the `wget`, `pigz`, `gzip`, `prefetch`, `fasterq-dump`,
and `vdb-validate` configuration keys; the active MATAFILER `-config` file is
passed to the download job. Activate the MF4 environment before launching MATAF4.

See [Example 3](examples.md#example-3-mixed-local-ena-and-sra-inputs) for a
runnable mixed-source map using small public WGS metagenomes.

## Sample-ID rules

By default, `#SmplID` is deliberately strict because it is reused in output paths, sequence headers, and abundance matrices.

Avoid:

- empty sample IDs
- duplicate sample IDs
- reserved names: `opt`, `altNms`
- `$`
- `_`
- `,`
- `-` unless `#RelaxSMPLID TRUE` is set
- starting with a number unless `#RelaxSMPLID TRUE` is set
- characters outside `a-z`, `A-Z`, `0-9`, and `.` unless `#RelaxSMPLID TRUE` is set

Recommended examples:

```text
P001.T0
P001.T1
Mouse11T0
SoilA01
```

Not recommended:

```text
001_sample-A
sample_01
sample,01
patient 01
```

## Input-location rules

### Using `Path`

Use `Path` when each sample has its own directory below `#DirPath`:

```text
#SmplID	Path	AssmblGrps
#OutPath	/path/to/results
#RunID	path_example
#DirPath	/data/fastq
Sample01	Sample01	Subject01
Sample02	Sample02	Subject01
```

This points MATAFILER4 to:

```text
/data/fastq/Sample01/
/data/fastq/Sample02/
```

### Using `SmplPrefix`

Use `SmplPrefix` when files for several samples are in the same directory and can be distinguished by prefix:

```text
#SmplID	SmplPrefix	AssmblGrps
#OutPath	/path/to/results
#RunID	prefix_example
#DirPath	/data/fastq
Sample01	Sample01_	Subject01
Sample02	Sample02_	Subject01
```

The exact R1/R2/single-read files are then selected by the regular expressions of the command-line options `-inputFQregex1`, `-inputFQregex2`, and `-inputFQregexSingle`, or of the map lines `#inputFQregex1`, `#inputFQregex2` and `#inputFQregexSingle` above the sample's row (next section). Primary BAM input is selected with `-inputBAMregex`, as described below; it has no map line.

### Read-file patterns in the map

A map can carry the patterns that find each sample's read files, so the same map works without the `-inputFQregex*` options:

```text
#SmplID	SmplPrefix	AssmblGrps
#OutPath	/path/to/results
#RunID	pattern_example
#DirPath	/data/fastq
Sample01	Sample01_	Subject01
#inputFQregex1	(.*_R1_001\.fastq\.gz)|(.*[_\.]1\.f[^\.]*q\.gz)$
#inputFQregex2	(.*_R2_001\.fastq\.gz)|(.*[_\.]2\.f[^\.]*q\.gz)$
#inputFQregexSingle	.*\.single\.fastq\.gz$
Sample02	Sample02_	Subject01
Sample03	Sample03_	Subject02
```

- A line is the tag, a tab and a regular expression. The value runs to the next tab, without the spaces around it, so a note can follow after another tab.
- It applies to the sample rows after it, until the next line of the same tag, as `#DirPath` does. Rows before any such line (`Sample01` above) use `-inputFQregex1`, `-inputFQregex2` and `-inputFQregexSingle`, or their defaults. A map line beats the command line for its rows. Each map of a comma-separated `-map a.map,b.map` set starts again from the command line.
- An empty value or an invalid regular expression stops the map reading, naming the line.
- The patterns select files as the options do: after the `SmplPrefix` filter, with `-inputFQregexTrustSingle` deciding files that match a pair and the single pattern. Read pairs are not searched with `-pairedReadInput 0`, whatever the map says.
- protal 2.6.66 and later reads the same lines (`protal --map study.map -o out`), so both tools pick the same files from one map. protal compiles the patterns with C++ `std::regex` (ECMAScript), so write them in the part of the syntax both understand: no lookbehind (`(?<=...)`, `(?<!...)`), no `\Q...\E`, no named groups, no inline modifiers such as `(?i)`. Character classes, alternation, groups, `\.`, `^` and `$` work in both.

### Using BAM files as primary input

The map does not have a separate BAM column. Put the BAM files in the location selected by `#DirPath` plus either `Path` or `SmplPrefix`, just as for FASTQ input, and enable BAM discovery on the command line:

```text
#SmplID	Path	SeqTech
#OutPath	/path/to/results
#RunID	pacbio_bam_run
#DirPath	/data/pacbio
Sample01	Sample01	PB
Sample02	Sample02	PB
```

```bash
perl "$MF4DIR/MATAF4.pl" \
  -map mapping_file.map \
  -inputBAMregex '.*\.bam$' \
  -submit 0
```

For the example above, MATAFILER4 searches `/data/pacbio/Sample01/` and `/data/pacbio/Sample02/` for matching BAM files. With `SmplPrefix`, it searches the shared `#DirPath` directory and requires the file name to match both the sample prefix and `-inputBAMregex`.

The same `-inputBAMregex` option accepts plain SAM and CRAM files. For all three formats, use `-inputBAMregex '.*\.(bam|sam|cram)$'`. Primary alignment discovery remains disabled when this option is empty. Support alignments can be listed in `SupportReads` or discovered in its directory alongside FASTQ/FASTA inputs.

Alignment inputs can hold **singleton** reads (normally `SeqTech` `PB` or `ONT`) or **paired** reads, for example unaligned Illumina BAMs. MATAFILER4 detects the layout from the first primary record (FLAG `0x1`) and the sort order from the `@HD SO:` header field. One file holds one layout: SDM rejects files that mix paired and singleton records or contain orphan mates. SDM requires sequence and quality values in the retained primary records; secondary and supplementary alignments are skipped, and reverse-strand reads are restored to their original orientation.

Processing now selects input independently for each library:

- **SDM filtering:** the bundled HTS-enabled SDM reads the original alignment directly. A paired file is read as true pairs (`-paired 2`) and produces the usual `filtered.1`/`filtered.2`/`filtered.singl` files, so assembly, mapping and profiling use it like paired FASTQ. SDM needs query-name order with adjacent mates; a paired file whose header does not declare `SO:queryname` is first name-sorted (`samtools sort -n`) into the cleaning directory, and the copy is removed afterwards. Filtered FASTQ names and filtering checkpoints stay unchanged.
- **Paired files on raw-read paths:** the single-pass raw mapping and the raw FASTQ cache below write every mate of a paired file to one stream (names get `/1` and `/2`), so those mappers treat the mates as unpaired reads. Upload preparation (`-uploadRawRds`) stops for paired alignment input; convert it to paired FASTQ first.
- **Single-pass raw mapping:** the mapping helper pipes `samtools fastq` into Bowtie2, BWA MEM, minimap2, Strobealign, or minibwa. These commands remap the original reads to the requested reference.
- **Repeated raw mapping or upload preparation:** staging retains a compressed raw FASTQ cache. Workflows that bypass SDM but require read files also retain extraction.
- **Minimap2 fallback:** stdin is used only for a plain reference FASTA at most 1 GB in size, with an explicit 1G index batch. Larger or binary references get a node-local FASTQ cache because minimap2 may reopen the query for multiple index parts. Reference checks run in the mapping job, after any assembly or reference preparation.

Raw caches preserve the existing `.unbam.fq.gz` name; SAM and CRAM use `.unsam.fq.gz` and `.uncram.fq.gz`. A sidecar records the source/reference file metadata and completed output metadata. Missing or changed caches are rebuilt, and legacy caches without this sidecar are rebuilt once. Removing other staged files does not force re-extraction of a valid cache. Validation uses file metadata, not a full input content hash.

For CRAM requiring an external reference, pass `-inputCramReference /path/to/original-reference.fa` and supply its `.fai` index. `-inputCramReferenceSuppl` overrides the reference for support reads and otherwise inherits the primary setting. This is the reference used to **decode the input CRAM**; it can differ from the new mapping target. Without an explicit setting, decoding uses HTSlib's normal reference resolution.

Use `SupportReads` when alignment reads supplement primary short-read data for a hybrid assembly.

### Duplicate read-location checks

With warnings enabled, MATAFILER4 stops if the same `Path` or `SmplPrefix` appears more than once, because this is likely to process the same reads twice. You can disable this check with `#WARNING OFF`, but this should be reserved for unusual, manually verified maps.

## Grouping rules

### `AssmblGrps`

Samples sharing an `AssmblGrps` value are assembled together. This is useful for longitudinal samples from the same individual or related samples where co-assembly is intended.

```text
#SmplID	Path	AssmblGrps
P001.T0	P001_T0	P001
P001.T1	P001_T1	P001
P002.T0	P002_T0	P002
```

Important details:

- If `AssmblGrps` is empty or absent, MATAFILER4 creates one assembly group per sample.
- Explicit assembly-group IDs should not be purely numeric when warnings are enabled.
- When combining several map files through `readMapS()`, explicit assembly-group IDs must be unique across the maps.
- Keep samples from the same assembly group adjacent where possible. The parser can track distributed groups, but adjacent rows make job submission and troubleshooting easier.
- Empty members (input below `-skipSmallSmplsMB`, or no reads left after cleaning) are skipped and add no reads. When the group's last member is empty, it starts the co-assembly once the other members' reads are cleaned (with `-loopTillComplete`, on a later pass), and later the group's binning (`-Binner`) once the other members are mapped; it closes after the binning job. If every member is empty, the group gets no assembly.

### `MapGrps`

Samples sharing a `MapGrps` value are treated as a mapping group for workflows that combine reads for reference/secondary mapping. Internally, MATAFILER4 prefixes these group IDs with `M_` to distinguish them from assembly groups.

Use this only when you explicitly want technical samples to contribute to a combined mapping unit. For most biological samples, keep `MapGrps` empty.

### `FamilyGrps`

`FamilyGrps` is parsed as an additional grouping label and is mainly useful for downstream routines that need a family or cohort grouping, for example extracting bins or summaries per family.

## Support reads and hybrid inputs

`SupportReads` stores additional read sources, usually for hybrid assemblies. The preferred format is:

```text
<tag>:/absolute/or/resolvable/path
```

Common tags are:

```text
PB:/path/to/pacbio.bam
ONT:/path/to/nanopore.fastq.gz
mate:/path/to/matepair_reads/
```

For several support-read files of the same technology, put the technology tag once and separate paths with commas:

```text
PB:/path/to/pb1.bam,/path/to/pb2.bam
```

Do not repeat the technology tag for every file. A `SupportReads` value represents one support-read technology; mixing `PB:`, `ONT:`, and other tags in one cell is not supported reliably.

MATAFILER4 resolves environment variables in paths such as `$PROJECT` and normalises repeated slashes.

For hybrid workflows, primary reads should normally be second-generation reads, with third-generation reads supplied through `SupportReads`.

## Complete example: longitudinal co-assembly

```text
#SmplID	Path	AssmblGrps	SeqTech	ReadLength
#OutPath	/path/to/results
#RunID	longitudinal_run
#DirPath	/data/study_A/fastq
P001.T0	P001_T0	P001	hiSeq	150
P001.T1	P001_T1	P001	hiSeq	150
P002.T0	P002_T0	P002	hiSeq	150
P002.T1	P002_T1	P002	hiSeq	150
```

## Complete example: hybrid Illumina plus PacBio

```text
#SmplID	Path	AssmblGrps	SeqTech	SupportReads
#OutPath	/path/to/results
#RunID	hybrid_run
#DirPath	/data/illumina_fastq
SampleA	SampleA_illumina	SampleA	hiSeq	PB:/data/pacbio/SampleA.bam
SampleB	SampleB_illumina	SampleB	hiSeq	PB:/data/pacbio/SampleB.bam
```

## Complete example: shared directory with prefixes

```text
#SmplID	SmplPrefix	AssmblGrps	SeqTech
#OutPath	/path/to/results
#RunID	prefix_run
#DirPath	/data/all_fastqs
Mouse11T0	Mouse11T0_	Mouse11	hiSeq
Mouse11T1	Mouse11T1_	Mouse11	hiSeq
Mouse12T0	Mouse12T0_	Mouse12	hiSeq
```

## Practical validation checklist

Before launching a full run, check that:

1. The file is tab-delimited, not comma-delimited or space-delimited.
2. The first row is the header and contains `#SmplID`.
3. The second column is either `Path` or `SmplPrefix`.
4. `#OutPath`, `#RunID`, and `#DirPath` are present before sample rows.
5. Each sample row has exactly one primary read locator: either `Path` or `SmplPrefix`.
6. Sample IDs are simple and unique.
7. Explicit `AssmblGrps` are descriptive and non-numeric.
8. Repeated `#DirPath` lines appear before the sample rows they apply to.
9. `SeqTech` values are one of the values recognised by `readMap()`.
10. BAM primary input has a non-empty `-inputBAMregex`; without it, BAM files are not discovered.
11. Multiple `SupportReads` files use one technology tag followed by comma-separated paths.
12. New analyses use `-requireInput 1` so missing directories or unmatched input patterns stop rather than silently skipping a sample.
13. The map passes a dry run, for example:

```bash
perl $MF4DIR/MATAF4.pl -map mapping_file.map -requireInput 1 -submit 0 -from 0 -to 1
```

## Common problems detected by `readMap()`

| Error/problem | Likely cause | Fix |
|---|---|---|
| `Could not find "#SmplID" in input map` | Header missing or not first row. | Move the header to the first row and include `#SmplID`. |
| `Expected to find at least "SmplPrefix" or "Path"` | No input-location column in header. | Add `Path` or `SmplPrefix`. |
| `Either "SmplPrefix" or "Path" has to be second column` | Input-location column is present but not second. | Reorder the header. |
| `Provide tag "#OutPath" in map` | Missing run-level output base. | Add `#OutPath`. |
| `Provide tag "#RunID" in map` | Missing run ID. | Add `#RunID`. |
| `Provide tag "#DirPath" in map` | Missing input base directory. | Add `#DirPath` before sample rows. |
| `Double sample ID` | Duplicate `#SmplID`. | Rename one sample. |
| `Found the sample path ... more than once` | Duplicate `Path` or `SmplPrefix`. | Check for unintended duplicated read use. |
| `AssmblGrps are not allowed to be purely numeric` | Assembly group is e.g. `1` or `23`. | Use a descriptive value such as `AG1`, `Subject23`, or `Mouse23`. |

## Notes on editing maps

A mapping file is order-dependent because `#DirPath`, `#OutPath`, and `#RunID` affect subsequent sample rows. Avoid editing workflows that may reorder rows or discard lines beginning with `#`. If using a spreadsheet, copy/paste into a plain-text editor and save as tab-delimited text.
