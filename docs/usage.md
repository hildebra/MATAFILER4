<!-- Documentation navigation -->
[Home](../README.md) | [Quick start](quickstart.md) | [Installation](install.md) | [Configuration](configuration.md) | [Mapping files](mapping_files.md) | [Workflows](common_workflows.md) | [Examples](examples.md) | [Profiling tutorial](profiling_tutorial.md) | [Strain-within guide](strainwithin.md) | [Outputs](outputs.md) | [Flag reference](flag_reference.md) | [FAQ](FAQ.md) | [Glossary](glossary.md)

---

# Running MATAFILER4


## Optional state inspection workflow

For a normal run, no extra planning command or manual approval cycle is needed:

```bash
perl MATAF4.pl -map project.map [normal workflow flags] -submit 1
```

Normal runs now enter the ordinary pipeline logic directly. This avoids a
full-workflow metadata scan before the per-sample completion checks. To opt in
to the state planner and automatic safe repairs, add `-autoStatePlan 1`.

Raw-read directories are also discovered lazily, when an unfinished sample
reaches input staging. Completed samples therefore do not cause raw-input IO at
startup. Use `-precheckInputDirs 1` to restore the all-sample startup scan when
an eager validation/cache warm-up is wanted; add `-requireInput 1` if a missing
or invalid input should abort that precheck.

When enabled, the preflight:

1. Inspect files, completion markers, samples, and assembly groups.
2. Build a dependency-aware repair/submission plan.
3. Automatically invalidate narrowly scoped partial mapping, coverage, and
   hybrid preassembly-package outputs.
4. Reinspect the repaired state, then let the existing submission engine pick
   up unfinished work.

Users can still rerun the same command and MATAFILER4 resumes incomplete
samples from its ordinary completion markers. With `-autoStatePlan 1`,
`-submit 0` previews safe repairs without deleting their targets, and
`-autoRepairState 0` keeps inspection and planning but disables repairs.

Each preflight writes an audit snapshot beneath
`#OutPath/#RunID/LOGandSUB/workflow/`. Files are numbered by iteration, for
example `state.iteration-000.json` and `plan.iteration-000.json`.

When both `-loopTillComplete` and `-autoStatePlan 1` are enabled, the first
preflight runs before submission. Normally, at each loop boundary MATAFILER4
waits for the jobs submitted by the current pass, reinspects completed hybrid
packages and assembly-group outputs, applies safe repairs, and only then starts
the next pass. Producer work is submitted in readiness waves: input staging,
quality filtering, host filtering, assembly, annotation/mapping, and contig
statistics must publish their outputs before later consumers are submitted.
This prevents one failed upstream job from leaving an entire assembly group in
`DependencyNeverSatisfied`.
A sparse pass is handled differently: when it submits between
one and `floor(window-size/4)` jobs (with a minimum threshold of one), the next
sample block is added before the wait. The next block is also always added on
the final allowed pass of the current block, even when that pass is busy. Only
one block can be added per pass. This overlaps long-running tail work with new
work while retaining bounded admission. The expanded range gets a fresh pass
budget.
Completed members of a hybrid assembly group are retained while missing members
are resubmitted; final group assembly remains dependent on all required
preassembly packages.
Before binning and SNP calling use a sample's mapping, each pass checks that the
mapping belongs to the current assembly. A mapping whose BAM/CRAM header lists
other contigs than the assembly (a preassembly, or an assembly that was rebuilt
since) is deleted and redone, together with its coverage, SNP and SV outputs
(see `mapping/` in `docs/outputs.md`).
As fully complete samples have their temporary data removed, the range start
advances across that continuous prefix and later samples replenish the rolling
range. After all requested output checks (or a terminal empty, empty-after-cleaning,
or too-small classification) and final cleanup pass, MATAFILER4
atomically writes `<SmplID>/MF4.sentinel.<SmplID>.json`. A later visit with
the same sample definition and requested workflow reads this one file, reports
`Sample already complete; no jobs submitted`, and skips the deeper output and
log checks. A changed request, an explicit redo option, or an invalid sentinel
removes it before normal sample processing continues. ContigStats, SNP, and
binner work also invalidate the affected sentinel before changing outputs.

When rolling processing reaches its normal end, MATAFILER4 makes one final
full-range verification pass. Statistics are published only after a full-range
pass finds neither newly submitted work nor active sample locks, and the summary
stage reads each closed sample metagStats record directly from its sentinel.
`metagStats.txt` is written only when every sample of the map is closed (finished,
or skipped as empty or too small). The final message says whether it was
written; if not, it names the samples that are not closed (at most 10) and why,
e.g. `no completion record`. `-forceWriteStats 1` writes the table for the
closed samples anyway. The
first full-range pass starts immediately. If it finds active locks or submits
more work, MATAFILER4 waits until every pending or running job submitted by this
invocation has left the scheduler before making another full-range pass.

A job that the final verification submits again under the same name has
therefore ended without completing its step. When every job of a verification
pass has been submitted `-loopTillCompleteMaxAttempts` times (default 3) during
the final verification, more passes would only repeat the same failures:
MATAFILER4 waits for these last attempts, lists the jobs with their submission
counts and log files, and stops the loop. The samples of these jobs stay
incomplete; check the logs, fix the cause and rerun. `0` turns this off.

With the default `-rmSmplLocks 0`, a pass may submit nothing because active
samples are still locked. MATAFILER4 checks the scheduler in that case and
reruns the current expanded range when at least one job remains active and the
count is either below 3 or strictly below 1% of the range's sample count. These
rescans consume the configured pass allowance; one additional final rescan is
permitted, after which normal overlap or window advancement resumes. This guard
does not run for dry runs or when no scheduler jobs remain.

`-rmSmplLocks 1` (also set automatically when you have no jobs in the queue at
start) removes only locks from before this run, left by crashed or cancelled
jobs: on the first visit of each sample, and only if the lock file is older
than the run. Locks written by this run list its own queued or running jobs;
a later loop pass skips such a sample until they have finished, as with
`-rmSmplLocks 0`, so the same jobs are not submitted twice.

At the beginning of each loop pass, sample lock job IDs are collected first.
MATAFILER4 uses one `squeue` snapshot and bounded, multi-job `sacct` calls for
tracked IDs no longer present in `squeue`; all samples and dependency checks in
that pass reuse the result. `-maxConcurrentJobs` counts both running and pending
jobs. Each submission is admitted from a conservative cached count, so the
submission path does not normally query Slurm for every job. The exact count is
refreshed after every `-schedulerCapacityCheckJobs` accepted submissions (default
10), or earlier when the cached count plus intervening submissions reaches the
cap. During `-loopTillComplete`, reaching the cap defers submissions rather
than blocking inside one sample: output and cleanup checks continue for the
remaining samples,
then the same rolling range is retried after `-schedulerPollSeconds`. Outside
loop mode, the cap retains its blocking behaviour.

Group-wide invalidation is intentionally not classified as an automatic safe
repair. An exact assembly-group membership change remains blocked unless the
existing `-OKtoRWassGrps 1` authorization is supplied.

### Optional expert diagnostics

The stabilization model still separates three concerns for debugging:

1. **Inspect:** read files and completion markers and report their current state.
2. **Plan:** convert that snapshot into reviewable repair and submission actions
   with explicit dependencies.
3. **Execute:** safely repair selected state internally, then use MATAFILER4's
   established submission functions.

The explicit inspect and plan commands are optional expert tools. They never
initialize the scheduler, submit jobs, create scratch directories, or repair
outputs. Plan documents are diagnostic rather than executable shell scripts;
`execution_supported` therefore remains `0` in plan JSON.

### Inspect state

Inspect existing sample, mapping, assembly, coverage, and assembly-group state
without creating scratch directories, deleting outputs, repairing files, or
submitting jobs:

```bash
perl MATAF4.pl -map project.map -inspectState 1
```

The report is JSON on standard output. To write it to a selected file instead:

```bash
perl MATAF4.pl -map project.map -inspectState 1 -stateReport state.json
```

Incomplete combinations, such as a completion stone without its expected
artifact or an assembly-group membership mismatch, are reported as issues. The
inspection command never applies repairs.

### Build a repair/submission plan

Generate an explicit dependency-ordered repair and submission plan from the same
inspection snapshot:

```bash
perl MATAF4.pl -map project.map -planState 1
```

Pass the same workflow flags that would be used for execution, such as
`-assembleMG 5` for hybrid mode. The plan only proposes stages that were
requested by those flags.

The plan is JSON on standard output. It embeds the source inspection report and
lists repairs, confirmation gates, submissions, expected outputs, and
`depends_on` action IDs. Hybrid mode (`-assembleMG 5`) is represented as
per-sample preassembly packages followed by the final assembly-group job;
downstream mappings and contig statistics depend on that final job.

To persist both documents explicitly:

```bash
perl MATAF4.pl -map project.map -planState 1 \
  -stateReport state.json -planReport plan.json
```

Plan generation remains read-only. It does not interpret the plan as shell
commands, delete any target, initialize the scheduler, or submit jobs.
Group-wide invalidation actions retain the `OKtoRWassGrps` authorization gate.

Each action has a stable `id`, `kind`, `operation`, `scope`, `reason_codes`, and
`depends_on` list. Repair actions additionally identify their targets,
`automatic_targets`, automatic policy, and required authorization; submission
actions list their expected outputs. The action graph is validated for missing
dependencies and cycles before it is emitted.


This page describes running behaviour and core concepts. New users should usually read [Quick start](quickstart.md), [Mapping files](mapping_files.md) and [Common workflows](common_workflows.md) before using the full [Flag reference](flag_reference.md).

## Running MATAFILER4

MATAFILER4 is designed for Linux HPC environments and for processing thousands of metagenomes. It therefore relies on job schedulers (slurm, SGE and LSF are supported) and multiple safeguards to resume failed jobs. Please see examples below for specific runs.

### Temporary and output files

The output path for non-temporary files, such as assemblies, bins, gene predictions and abundance tables, is defined in each mapping file separately, composed of the arguments "#OutPath" and "#RunID". Final run-level output is stored in "#OutPath/#RunID/", here each sample will have its own folder, and within this folder assemblies, gene predictions (assembly dir), mapping reads to the assemblies (mapping dir) and a detailed log of the steps run (LOGandSUB dir), will be stored.

Because the pipeline is expected to run on a compute cluster, temporary directories are critical for performance and for file exchange between compute nodes that are usually physically separated clusters.
The pipeline expects a path to storage that is globally available on all nodes and a temporary directory that is locally available on each node. These are configured with `globalTmpDir` and `nodeTmpDir` in `config.txt`. For a file-by-file description of final outputs, see [MATAFILER4 outputs](outputs.md). 

### Mapping file for MATAFILER4


The most important input is a mapping file that describes your samples and raw-read locations. See 'examples' dir for some map examples (also explaining how to do compound assemblies, compound mapping). These column names (headers) are reserved key words in the mapping file (other columns can be eg. metadata per sample etc):
- **#SmplID** [STRING] MATAFILER4 maps always need to have the first column names *#SmplID*. The string in this column will be used in all subsequent analyses, intermediate files, sequence heads etc to uniquely identify samples, therefore choose with extreme care! Good practice would be to include some basic information about the sample in the SMPLID, but should be as short and descriptive as possible. *DO NOT USE SPECIAL CHARACTERS IN THE SMPLID, keep it basic*!  
- **Path** [STRING] - is the relative path to primary read files for each sample (see #DirPath, this needs to be set to the absolute path). FASTQ files are selected with the `-inputFQregex*` options. Unpaired primary SAM/BAM/CRAM reads, such as PacBio reads, can instead be selected with `-inputBAMregex '.*\.(bam|sam|cram)$'` and are read directly by SDM; see [Mapping files](mapping_files.md#using-bam-files-as-primary-input). 1 or 2 in paired FASTQ file names indicates the first or second read. E.g. al0-0_12s005629-2-1_lane3.2.fq.gz is the second read, here the pipeline expects to have al0-0_12s005629-2-1_lane3.1.fq.gz in the same dir.
Further, you can add the following specifics for each single sample:   
- **AssmblGrps** [STRING] - set this to a number or string. all samples with the same tag will be assembled together (e.g. samples from the same patient at different time points).  
- **MapGrps** [STRING] - set a tag here as in AssmblGrps. All reads from these samples will be thrown together, when mapping against target sequences (only works with option "map2tar" and "map2DB").
- **SeqTech** ['ONT', 'PB', 'ill', 'miSeq', 'hiSeq', 'GAII', 'GAII_solexa', 'proto', '454', 'AVITI', 'SLR'] - Sequencing technology used in sample: 3rd gen: Oxford Nanopore (`ONT`) and PacBio (`PB`); 2nd gen: Illumina short reads (`ill` and its subtechnologies `miSeq`, `hiSeq`, `GAII`, `GAII_solexa`), Ion Proton (`proto`), 454 (`454`), Elements AVITI (`AVITI`), or synthetic long reads (`SLR`). `AVITI` selects the AVITI-specific SDM filtering configuration.
- **ReadLength** - Expected read length in sample. Is usually automatically determined, use with caution!
- **EstCoverage** [0/1] - (Deprecated!!) Used to indicate if the avg coverage of genomes should be estimated in sample.
- **SupportReads** [tag:path] - Additional reads created with a different sequencing technology. E.g. miSeq (`miSeq:/path/to/file`), mate-pair (`mate:/path/to/file`) or PacBio (`PB:/path/to/file.bam`). For several files of the same technology, use one tag and comma-separated paths: `PB:/path/to/pb1.bam,/path/to/pb2.bam`.
- **ExcludeAssembly** [0/1] - Exclude sample from assemblies?
- **cut5PR1** [INT] - remove the first nts (from 5') on read 1
- **cut5PR2** [INT] - remove the first nts (from 5') on read 2
- **firstXreadsRd** [INT] - only read the first X reads (paired reads count as 2) for that sample.
- **firstXreadsWr** [INT] - only write the first X reads (paired reads count as 2) for that sample.
 
 The following tags can be added to a new line (ie row) in the map. Tag is followed by tab delimiter and specific input.

#### Required map tags
- **#OutPath**	[Path] Where to write the output (can be massive, make sure you have enough space)
- **#RunID**	[string] The directory below OutPath, where results are stored. Also serves as global identifier for this run
- **#DirPath**	[Path] Base directory where subdir with the fastqs can be found. You can insert this on several lines, if the base path changes for all samples afterwards.

#### Optional map tags

- **#NodeTmpDir**	[Path] temporary dir only accessible within each compute cluster node, overrides **nodeTmpDir** definition in config file
- **#GlobalTmpDir**	[Path] temporary dir (scratch) accessible from all compute nodes, overrides **globalTmpDir** definition in config file
- **#mocatFiltPath**	If for some reason you are forced to use mocat filtered fastqs and not the original, unfiltered files (strongly recommended), than you can indicate in which subdir these mocat files can be found
- **#RelaxSMPLID**	[TRUE/FALSE] 	Use FALSE to deactivate basic checks if the #SmplID adheres to MATAFILER4 formats. Caution: use on your own risk!
- **#WARNING**	[OFF/ON]	If **OFF** MATAFILER4 won't stop when an error is encountered in the map. Caution: use on your own risk!

After this follow the sample IDs and the relative path, where to find the input fastqs.  
See _examples/example_map_assemblies.map_ for a very complicated mapping file with several source dirs.

#### Example mapping file

```{sh}
#SmplID	Path	SmplPrefix	AssmblGrps
#OutPath	/hpc-home/path/to/your/results/folder
#RunID	NAMEofresultsFOLDER (#MATAFILER4 will make this folder with this name by itself)
#DESCRIPTION (#not important, but you can mark what is the run is about)
#DirPath	/path/to/folder/with/raw/reads
Mouse11t0		PID_C11T0_	M11
Mouse11t1		PID_C11T1_	M11
Mouse12t0		PID_C12T0_	M12
Mouse12t1		PID_C12T1_	M12
Mouse14t0		PID_C14T0_	M14
Mouse14t1		PID_C14T1_	M14
Mouse15t0		PID_PD11T0_	M15
#DirPath	/path/to/another/folder/with/more/raw/reads
Mouse15t1	SubDir1		M15
Mouse16t0	SubDir2		M16
Mouse16t1	SubDir3		M16
```		

#### Tips and recommendations for creating mapping files

- It is recommended to create the mapping file in **Excel** and copy-paste it in a **.map** text file afterwards (will be tab-delimited by default, the expected MATAFILER4 format). You can use functions like "=VLOOKUP()" to match sample IDs across different tables. 

- The **#SmplID** column determines the name of a sample all the way throughout the pipeline! Be very careful what ID you choose, as this will impact the sample names you'll have to deal with later, choose something a) short and b) descriptive. Avoid c) special characters (_|$%~\`\*& etc) in the SmplID!

- **AssmblGrps**: Assembly groups are useful for assembling samples from e.g. a time series together, giving a better assembly usually. Choose the name of an assembly group a) unique b) short and descriptive and c) avoid special chars (\[\]{}_|$%~\`\*& etc)!

- If using **assembly groups**, try to keep samples from the same assembly group as a block. MATAFILER4 can also deal with these assembly groups distributed across the map, but in terms of job submission strategy it's best to have these samples next to each other in the map (and also for you organizing your experiment).

- <ins>**Loading and saving a mapping file into R will likely lead to problems!**</ins> This is because the #DirPath tag sets the path for all samples underneath. Loading this into R will often skip the #DirPath line or reorder the samples, so saving this again will lead to wrong paths being set!







## Additional usage scenarios


MATAFILER4 can be used for a bulk of tasks not directly related to initial assembly, profiling or MAGs, but often related to postprocessing these. Two usage scenarios (map2tar and building phylogenies) are listed below.


### Variants on the assembly: wrong bases and new alleles

`-getAssemblConsSNP 1` calls variants of each sample's reads against its assembly
(`-getAssemblConsSNPsuppRds 1`: of the support reads), in `<SmplID>/SNP/`.
`allSNP.<caller>.vcf.gz` holds the variants (with `-SNPsaveVCF 1`). Two kinds of record
matter most:

- **The assembly has the wrong base:** the alternative allele carries most of the
  reads (allele frequency above 0.5). The consensus FASTA (`-SNPsaveConsFasta 1`)
  corrects these bases.
- **A different allele is present, or arises in a time series:** the alternative
  allele carries a minority of the reads. Map all samples of a time series onto the
  same assembly (one `AssmblGrps` group), then compare the allele frequency
  (`FORMAT/AF`, or `FORMAT/AD`) of a site between the samples.

**Which reads the consensus uses.** The mapping filter (`-mapperFilterIll`) discards
reads with more than 5% edits. Where a sample's strain differs from the assembly by
more than that over a read length, it removes all of the strain's reads, and the
consensus is N there; with a second strain that matches the assembly, the consensus
even takes that strain's bases. The consensus SNP calls therefore take back the
discarded alignments that pass `-SNPreadmitFilter` (default `"0.10 0.75 20 3"`: up to
10% edits). This needs the CRAM to keep discarded alignments (`-retainAllCRAM 1`, the
default) and applies to short reads; mapping, coverage and abundance outputs keep the
mapping filter. The read depth of these calls is written beside the VCF
(`SNP/allSNP.<caller>.depth.gz`), and the consensus (here and in `strain_within.pl`)
uses it. bcftools (`MPI`) counts reads with MAPQ ≥ 20 and bases ≥ Q13, as the mapping
filter and vcf2fna do, and also reads whose mate the mapping filter removed (before
4.2.27: MAPQ 30, Q30 and no such reads; positions covered only by them had no call and
kept the assembly base). For short reads it runs without BAQ (`-B`, since 4.2.28), as
bcftools' own profiles for long reads do: BAQ lowered the base qualities of reads with
many mismatches below Q13, so in stretches where the strain differs from the assembly
a true SNP got no call and the consensus kept the assembly base. A position with fewer
reads than `-SNPconsMinDepth` (default 1) is N; `strain_within.pl` rebuilds the
consensus genes with `-minSNPDepth 2`, and an ALT allele needs at least two reads
(vcf2fna `-minAltReads 2`, since strain_within 1.73). The calls record the SNP caller
version they were made with (since 4.2.29); MATAFILER calls a sample again whose calls
have an older version or none, as with `-redoAssmblConsSNP 1`. `-SNPredoOutdated 0`
keeps such calls.

Since 4.2.34 (SNP caller version 2), bcftools calls short reads with its multi-allelic
caller (`call -m -A`): every allele the reads show reaches vcf2fna, which writes a
minor allele, or a site where no allele holds a read majority, as N. Before, the
consensus caller (`call -c --variants-only`) reported only sites where the majority
differed from the assembly, and vcf2fna wrote the assembly base at the others. On
simulated *S. epidermidis* strains mapped to one reference strain (vcf2fna 0.45),
consensus errors per 100 kb fell from 4.90 to 3.42 for pure strains at 2-5x, from 4.49
to 3.65 at 10-40x, and from 34.0 to 19.4 in two-strain mixtures at 20x; in mixtures
0.15-0.35 percentage points fewer bases are called, because minor-strain alleles
become N. The VCF holds
every site with an ALT, minor alleles included (about 7x more records and 10x the size
of a `-c` VCF; records without any ALT are removed), so the `SNP_Num` and `SNPsPerMbp`
statistics now count minor alleles too; `SNP_Passed` still counts passing majority SNPs.
Long reads (`SeqTech` ONT or PB) keep the consensus caller.

The three callers (`-SNPcaller`) differ in what they report:

| Caller | Reads | Reports |
|---|---|---|
| `MPI` (default; bcftools, haploid) | all | short reads (multi-allelic caller, `call -m -A`, since 4.2.34): every site with an ALT allele in the reads, major and minor; vcf2fna masks minor alleles as N. Long reads (consensus caller, `call -c`): sites where the majority allele differs from the assembly; a minority allele is not reported until it is the majority. With ONT reads (preset `-X ont`) no indels |
| `FB` (FreeBayes, pooled-continuous mode) | all | alleles in at least 10 % of the reads (`-F 0.1`), major and minor (not part of the test below) |
| `CL3` (Clair3 2.0.6, environment `MF4clair3`) | best for ONT and PacBio HiFi | major and minor alleles (down to about 8 % of the reads), SNPs and indels, with `AD` and `AF` |

On a synthetic test (two strains at 70 % and 30 %, 40x PacBio HiFi-like reads on
60-kb contigs), Clair3 reported all 45 majority SNPs, 28 of 30 minority SNPs at
their true frequency (mean AF 0.32), and all 30 one-base homopolymer indels.
bcftools reported 38 of the majority SNPs, 29 of the indels and none of the
minority SNPs; with the ONT preset it reported 44 SNPs and no indels.

Clair3 runs with `--haploid_sensitive --include_all_ctgs --no_phasing_for_fa`,
once over the whole mapping on `-SNPcores` threads. Its model follows the read
technology of the map file: config keys `clair3ModelONT` (default
`r1041_e82_400bps_sup_v520`, ONT R10.4.1 SUP), `clair3ModelPB` (`hifi_revio`) and
`clair3ModelIll` (`ilmn`). The value is a folder name among the models the Clair3
package bundles, or the path of a model folder. A model that does not match the
chemistry and basecaller of the reads costs accuracy, so set it in your site config
for older ONT data (converted Rerio models:
<https://www.bio8.cs.hku.hk/clair3/clair3_models_rerio_pytorch/>). Clair3 was
trained on single genomes, not on metagenomes. Its QUAL is on another scale, so
`-SNPminCallQual` defaults to 2 with CL3 (20 otherwise).

`-SVcaller` adds structural variants (`<SmplID>/SV/allSV.<caller>.bcf`). `1` is
delly (`delly lr` for long reads). `2` is Sniffles2 for long reads, with delly for
short reads. Sniffles2 runs with `--all-contigs` (without it, it skips every contig
shorter than 1 Mb) and `--mosaic --mosaic-include-germline`, so SVs carried by a
minority of the reads are reported too (`VAF` in `INFO`). It also keeps
`allSV.SN.snf`. For a time series, call the SVs of several samples together:

```bash
sniffles --input sampleA/SV/allSV.SN.snf sampleB/SV/allSV.SN.snf --vcf timeseries.SV.vcf
```

### map2tar mode

- This mode maps the reads to `reference` genomes, e.g. from a mock community. This allows a fast profiling for specific purposes. The mode switches off assembly-based processes.

1. create mapping file `path/to/mapping_file.map`

```{sh}
#SmplID	SmplPrefix	AssmblGrps
#OutPath	/path/to/results/profilingMF
#RunID	name_of_the_run_dir
#DESCRIPTION
#DirPath	/path/to/raw/reads
BERG100	BERG100	BERG100
BERG100w	BERG100w	BERG100w
BERG10	BERG10	BERG10
BERG10w	BERG10w	BERG10w
BERGmock	BERGmock	BERGmock
```

2. make script with first command `run_profiling.sh`

```{sh}
MAP="/path/to/mapping_file.map"
perl $MF4DIR/MATAF4.pl map2tar \
	-map $MAP  -ref '/path/to/reference/mock_community/*.fasta' -filterHostRds 0 -mappingCores 12 -mapperFilterIll '0.02 0.75 0 0'  -redo2ndmap 0 -mappingMem 15 -submit 1 -competitive2ndmap -1 -decoyMapping 0
```

- Explanation: ref are the .fasta formatted reference genomes you want to map your metagenomic reads to, metagenomic reads are defined in the map, as in other runs. -mapperFilterIll defines how the mapped reads will be quality filtered. -competitive2ndmap defines if reads will be mapped against all references at once (competitive) or separately against each single reference. -decoyMapping determines if an already created read assembly will be used to "decoy" map reads against (useful if you suspect that most reads aligning to your reference would be false positive hits).

- run with `bash run_profiling.sh`

- output files will contain coverage per window, contig, etc. which can be used for plotting.

### Building phylogenetic trees with MATAFILER4

1. create a file `phyloScript.pl`

```{sh}
#!/usr/bin/perl
use strict; use warnings;

my $bts = "/path/to/MATAFILER4/secScripts/phylo/buildTree5.pl";
my $inD = "/path/to/input/dir/phylo/";
my $outD = $inD."/bts/";
my $tempD = "/path/to/scratch/dir/treetest/";
my $numCore = 8;

my $cmd = "$bts -genoInD $inD -outD  $outD -tmpD $tempD -runIQtree 1 -iqFast 1 -AAtree 1 -cores $numCore -wildcardflag '/*.f*a' -continue 1 \n";

print $cmd;
system $cmd;
```

Explanation: $inD is an input dir with complete genomes, the script will extract FGMs and build tree between genomes. `-AAtree 1` tells the script to use AA MSAs to build the phylogeny via iqTree. `-wildcardflag '/*.f*a'` tells the script how to look for reference genomes in $inD. 

Between-species/broad phylogeny is the default. For a within-species or strain phylogeny, add `-withinSpecies 1`; this enables the stricter overlap and divergence filters. Broad mode still performs structural and occupancy checks on each locus.


2. run the script `phyloScript.pl`

- Run with `perl /path/to/phyloScript.pl` together with submission script on cluster.

3. you can do many additional phylogeny / popgen related analysis with the `buildTree5.pl` script ([see `buildTree5.pl` flags](flag_reference.md#buildtree5pl))
