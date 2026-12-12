# Changelog

## 2026-12-12 — geneCat 0.75, MG_LCA 0.12: marker-gene taxonomy with vsearch and per-marker LCA cutoffs

- **Problem:** a hold-out benchmark of `MG_LCA.pl` on GTDB r226 (300 bacterial and 200 archaeal genomes, all 168 GTDB markers; [report](../docs/audits/2026-12-12/marker_lca_holdout.md)) found:
  - genes of a species missing from GTDB got a wrong species in 9.3% (Bacteria) and 9.4% (Archaea) of cases, because one species cutoff (96 for most markers) does not fit markers that evolve at different rates;
  - lambda3's local hits often covered too little of a gene for `-cover`, and it missed the closest references of genes from a new genus or family: on the 56 markers searched both ways, 31% of the genes of a genus missing from GTDB got no call (8% with vsearch);
  - genes of a family missing from GTDB got a wrong order in 17% of cases: at 60 the order cutoff passed hits from other orders, which are often as close (71 to 76%) as hits from the gene's own order.
- **Fix:**
  - `Mods/MarkerGenes.pm` (`marker_lca_search_cmd`): vsearch global alignments (`--usearch_global --id 0.6 --query_cov 0.8 --strand plus --maxaccepts 300 --maxrejects 300 --maxhits 30`) to the marker's genes of every GTDB genome replace lambda3 (`--num-matches 30`). The hit table is written only when vsearch succeeds. The benchmark took the 30 most identical of all hits of at least 60%; this search, run on 3 markers, gave the same calls for 99.6 to 99.8% of the genes of a known genome, 97 to 99.8% of those of a missing species and 87 to 99% of those of a missing genus (mostly a rank shallower), and scored within about a point of the benchmark per rank. A floor of 50% doubled the wrong phylum calls for genes of a missing genus on TIGR00064 (2.4 against 1.2%; benchmark 0.5%); `--maxaccepts 1000 --maxrejects 1000` brings them to 0.5% at 2.3 times the search time. vsearch reads the FASTA directly: no index is built (lambda3 built one per marker the first time). `Mods/FuncTools.pm`: `lambdaBl`, used only by `MG_LCA.pl`, is removed; lambda3 stays for the rRNA profile.
  - `bin/LCA` flags `-LCAfrac 0.9 -cover 0.8 -minAlignLen 70` (were `-LCAfrac 0.8 -cover 0.9`).
  - New `data/GTDB_LCAcutoffs.txt` (config key `GTDB_LCAcutoff`, `read_marker_lca_cutoffs`, `marker_lca_id`): per-marker species, genus, family and order cutoffs for the 168 GTDB markers, each 0.01 above the 95th percentile of the identity of a gene's best hit outside its taxon at that rank with the taxon held out (order at least 60); class 50, phylum 30. Species 95.8 to 99.8 (median 97.7), genus 71 to 94, family 65 to 90, order 60 to 88. A malformed table (wrong header, missing or non-numeric cutoffs, a cutoff above that of the rank below it, a marker twice) stops `MG_LCA.pl` at start. FMG markers keep their species cutoff, then genus 88, family 78 (were 90, 80), order 60, class 50, phylum 30.
  - `MG_LCA.pl` jobs ask for 10 GB (were 50; vsearch needs about 1.5 GB for a marker of 670,000 reference genes).
- **Results** (Bacteria | Archaea, % of genes; the taxon below the rank held out; 0.74 → 0.75 flags and cutoffs, both on the benchmark's vsearch hits):
  - species right (genome held out) 92.4 | 95.5 → 89.3 | 93.1; wrong (species held out) 9.3 | 9.4 → 4.0 | 3.5
  - genus right 38.8 | 38.6 → 51.7 | 51.4; wrong 1.5 | 0.9 → 2.5 | 1.5
  - family right 20.3 | 17.2 → 22.1 | 13.5; wrong 4.7 | 2.3 → 3.2 | 1.4
  - order right (family held out) 54.3 | 63.6 → 17.7 | 30.1; wrong 16.8 | 9.7 → 2.8 | 0.8
  - class and phylum wrong 4.6 | 5.1 and 3.5 | 2.7 → 4.4 | 4.1 and 3.4 | 2.4
  - MGS named to species by `markersPerMGS.pl`'s rule: known species 252 → 242 of 300 (Bacteria), 182 → 171 of 200 (Archaea); a species missing from GTDB named wrongly 1 → 1 of 300, 5 → 1 of 200.
  - the cutoffs taken from half of the genomes score the other half within 0.6 points.
- **Existing catalogues:** `MG_LCA.pl` keeps a marker's existing `.LCA` file; delete `GTDBmg/*.LCA` (or `FMG/*.LCA`) and rerun `geneCat.pl` to get the new calls. The lambda3 indexes (`*.lba.gz` beside the GTDB marker FASTAs) are no longer read and can be deleted. `bin/LCA` 0.37 writes `<taxonomy>.idx` beside `GTDBmg.tax` on first use (8 LCA runs started at once on a new taxonomy all succeeded with the same calls).
- **Not benchmarked:** the FMG marker set.
- Docs: `docs/outputs.md` (marker-gene taxonomy), `docs/audits/2026-12-12/marker_lca_holdout.md`, `docs/flag_reference.md` (version).
- Tests: `t/gtdb_markers.t`: the shipped cutoff table (a row for each GTDB marker, species 95 to 99.9, order at least 60, class 50, phylum 30), malformed tables refused, `marker_lca_id` for GTDB and FMG markers; a stand-in vsearch (command line, no hit table when the search fails); the real vsearch and `bin/LCA` on a small reference (species and genus calls; a reference fragment covering 17% of a gene is not kept). The real-tool subtest skips itself without vsearch (set `MF4_VSEARCH`). `t/audit_2026_10_08_mappers.t` drops its check of `lambdaBl`'s index threads.

## 2026-12-11 — MATAF4 4.2.34, strain_within 1.73, vcf2fna 0.45: short-read consensus SNPs from bcftools' multi-allelic caller

- **Problem:** short-read consensus SNPs (`-SNPcaller MPI`) were called with `bcftools call -c --variants-only`, which writes a record only where the reads' majority differs from the assembly. vcf2fna never saw a minor allele or a tie and wrote the assembly base there, also where most reads came from another strain.
- **Fix:**
  - `Mods/SNP.pm` (`pileupcall`): short reads are called with `bcftools call -m -A` (every ALT the reads show), and records without any ALT are removed with `bcftools view -e 'ALT="."'`. `--variants-only` is not used with `-m`: it keeps only sites whose genotype is ALT, which drops the minor alleles (in a test sample, `-m -A -v` wrote the same 5,767 records as `-c -v`; with `view -e`, 42,381 remain, 36,614 of them minor alleles with genotype REF). Long reads (`SeqTech` ONT or PB) keep `call -c --variants-only`: `-m` was not tested with their error rates. FreeBayes (`FB`), Clair3 (`CL3`), `bcftools concat -a` and `norm -f` are unchanged; the second-mapping consensus uses the same `pileupcall` and changes too.
  - `bin/vcf2fna` 0.45 (was 0.44; static build): masks minor alleles and sites without a read majority as N, and skips ALT `.` records (see vcf2fna's changelog).
  - `$SNP_CALLER_VERSION` 2 (was 1).
  - `strain_within.pl` 1.73 (`createConsFastas`): consensus genes are rebuilt with vcf2fna `-minAltReads 2`. When a sample's strain is the reference (the usual case for a sample mapped to its own assembly), vcf2fna's ALT-quality baseline is a file mean set by error alleles, so single-read errors passed as minor alleles: about 30,000 bases of a 2.5 Mb benchmark sample became N (called 89.03 % instead of 89.25 %). With the option, called bases are at the `-c` level again. At `-minSNPDepth 2` one ALT read cannot be the majority, so it acts on minor alleles only. `Mods/SNP.pm`'s own vcf2fna run (statistics, `-minCallDepth 1`) is unchanged.
- **Results** (vcf2fna precision benchmark: reads simulated from *S. epidermidis* strains, mapped to one reference strain, strain_within.pl's vcf2fna options, vcf2fna 0.45), consensus errors per 100 kb `-c` → `-m -A` (called %):
  - sample strain = reference: 0 → 0 (89.26 → 89.25)
  - pure strains 1x: 6.60 → 3.18; 2-5x: 4.90 → 3.42; 10-40x: 4.49 → 3.65 (false SNPs 101 → 157, true SNPs written as the reference base 496 → 326)
  - two-strain mixtures 20x: 34.01 → 19.39 (98.52 → 98.17 % called); 80/20: 21.50 → 10.89 (96.38 → 96.23 %): minor-strain alleles become N
  - SNP recall unchanged or higher (mixtures 80/20: 0.777 → 0.801)
  - with vcf2fna 0.44 the gain is smaller (pure 2-5x: 4.76; mixtures 80/20: 15.39)
- **Cost** (one sample, 2.5 Mb, 20x): `bcftools call` 0.8 s → 4.7 s (mpileup 15.4 s unchanged); chunk VCF 5,767 → 42,381 records, 0.12 → 1.13 MB.
- **Statistics:** `SNP_Num` and `SNPsPerMbp` count every SNP record vcf2fna reads, now minor alleles included (in the test sample 42,381 instead of 5,767). `SNP_Passed` still counts passing majority SNPs. For MG-STK users: gene F=/CSP now see minor alleles (mixtures at 20x: genes with CSP > 0.01 from 0.5 % to 10.5 %, none above 0.1).
- **Existing runs:** with `-SNPredoOutdated 1` (the default) the next MATAF4 run calls the consensus SNPs of every sample again (SNP directory and consensus genes removed, so strain_within.pl rebuilds them from the new VCF); the completion signature changes, so finished samples reopen once. Long-read samples are called again too and get the same calls. `-SNPredoOutdated 0` keeps the old calls, but strain_within.pl would then mix `-c` and `-m` calls in one tree.
- **Not benchmarked:** long reads (kept on `-c`); indels (strain_within.pl runs with `-skipINDELs`).
- Docs: `docs/usage.md` (consensus SNP paragraph, `MPI` row of the caller table), `docs/flag_reference.md` and `README.md` (versions).
- Tests: `t/module_stability.t` (short reads: `call -m -A`, no `--variants-only`, `view -e 'ALT="."'`; ONT: `-c --variants-only`, no filter); `t/strain_controller_audit.t` (`-minAltReads 2` in both consensus command paths); new `t/snp_multiallelic_call.t` runs the generated chunk command with a real bcftools on a small BAM (a 2-of-10 minor allele is kept with genotype 0, REF-only sites are removed, no record without an ALT; the ONT command reports no minor allele) and the shipped vcf2fna on its VCF (minor allele and tie N, major SNP ALT, a single-read ALT stays REF with `-minAltReads 2`); it skips itself without samtools and bcftools (set `MF4_MAPPER_BIN`).

## 2026-12-11 — MATAF4 4.2.33: GSAdownload reads GSA's run table

- **Problem:** in 4.2.32, GSA rows had no sequencing platform (an empty `SeqTech` meant Illumina, also for nanopore data), no library strategy (`--exclude-strategy AMPLICON` did not apply), no archive file sizes, and only `CRA…` and `CRA…/CRR…` accessions, because GSA's run table on `ngdc.cncb.ac.cn` refuses wget's own user agent (HTTP 445). A test showed the host answers a client that names itself.
- **Fix:** `secScripts/fileManage/ENASRAdl.pl`:
  - The GSA requests to `ngdc.cncb.ac.cn` send the user agent `MATAFILER4` (`fetch_url` takes `user_agent` and `post_data`). Projects come from `search/getRunInfoByCra`; experiments, samples and BioProjects (`CRX…`, `SAMC…`, `PRJC*…`) from `search/getRunInfo`; a bare run's project (`CRR…`) from GSA's search page.
  - From the table: the runs, their file locations (storage area), byte counts (checked after download), platform (SeqTech, as for ENA; runs of different technologies in one sample are refused) and library strategy (`--exclude-strategy`/`--library-strategy`, now shared by ENA and GSA in `strategy_selected`/`report_strategies`). The MD5s still come from the project's `md5sum.txt` in the area the table names. The CSV parser handles quoted fields with commas and quotes.
  - When the table fails or has no runs for a `CRA…` or `CRA…/CRR…` request, the project is downloaded from `md5sum.txt` alone as in 4.2.32, with a warning (no platform, sizes or strategy). The other accession types need the table and stop with its error. A table with 9999 runs (GSA's limit) is refused rather than taken as complete.
- **Existing downloads:** a validated download is reused as before; its manifest keeps the platform it was made with.
- Docs: `docs/mapping_files.md` (accessions, example map, run table, fallback).
- Tests: `t/ena_sra_download.t` (the fake metadata host refuses requests without a non-wget user agent; run table with paired, AMPLICON and BAM-only runs; strategy exclusion; sizes and platform from the table; single run from its project's table; bare run through the search page; sample through `getRunInfo`; nanopore maps to ONT; Illumina and nanopore in one sample refused; size mismatch refused; the 4.2.32 tests now cover the fallback). Live: `CRR300975`, `SAMC430391` and `CRA004499/CRR301002` were downloaded through the run table, detected as ONT, with sizes and MD5s matching GSA's.

## 2026-12-11 — MATAF4 4.2.32: map column GSAdownload downloads public reads from CNCB-NGDC GSA

- **Problem:** MATAFILER4 could download public reads only from ENA and NCBI SRA (`ENAdownload`, `SRAdownload`), not from the Genome Sequence Archive of the China National Center for Bioinformation (CNCB-NGDC GSA), where many Chinese metagenome studies are deposited.
- **Fix:**
  - `Mods/GenoMetaAss.pm` (`readMap`): new map column `GSAdownload`. A row sets at most one archive column; a map may consist of `GSAdownload` rows only.
  - `MATAF4.pl`: `sampleAccessionSource` returns the provider `gsa`; the download job, manifest (`input_accession.json`) and input discovery are those of ENA and SRA. `GSA_download` enters the sample completion signature only when it is set, so samples closed before 4.2.32 stay closed.
  - `secScripts/fileManage/ENASRAdl.pl`: `--provider gsa` takes a project (`CRA…`) or runs named with their project (`CRA…/CRR…`). The file list and MD5 checksums come from the project's `md5sum.txt` on `https://download.cncb.ac.cn/` (storage areas `gsa`, `gsa2` … `gsa6`, `gsa1` are tried; only a 404 moves on to the next). Files are fetched over HTTPS, checked against GSA's MD5 and validated as FASTQ. Read mates come from GSA's names (`_f1`/`_r2`); runs with only BAM, SRA or archive files are skipped with a warning. GSA-Human (`HRA…`, controlled access) is refused with a note on how to get it. The ENA download loop moved into `obtain_record`, which both use.
  - `fetch_url` passes `--retry-connrefused` and `--waitretry 10` to wget: GSA's host refused or reset about one connection in three in tests, and wget does not retry a refused connection by default.
- **Limits:** GSA's run metadata (platform, library strategy, accessions other than `CRA`/`CRR`) is served by `ngdc.cncb.ac.cn`, which refuses wget (HTTP 445); MATAFILER4 does not use it. An empty `SeqTech` therefore means Illumina for GSA rows: set it for long reads. `--exclude-strategy`/`--library-strategy` do not apply to GSA.
- Docs: `docs/mapping_files.md` (column, example map, validation), `docs/configuration.md`, `docs/common_workflows.md`, `docs/flag_reference.md`.
- Tests: `t/ena_sra_download.t` (fake GSA host: project in the second storage area, paired, single and BAM-only runs, `.sra` left out, single-run selection, unknown run, `CRR`/`HRA` without a project refused, MD5 mismatch refused and removed, validated download reused offline); `t/input_files.t` (`GSAdownload`-only map, GSA combined with ENA refused). A live download of two small public runs (`CRA004499/CRR300975`, `CRA004499/CRR301002`) matched GSA's MD5s.

## 2026-12-10 — MATAF4 4.2.31: consensus SNP job makes the SNP directory before the depth file

- **Problem:** with discarded alignments taken back (`-SNPreadmitFilter`, since 4.2.27), the consensus SNP job writes the depth of the called reads beside the VCF (`<sample>/SNP/allSNP.<caller>.depth.gz`), but made `<sample>/SNP/` only later, before the VCF chunks were joined. A sample's first consensus call (or one after `-redoAssmblConsSNP 1` or an outdated SNP caller version had removed the SNP directory) stopped with `allSNP.MPI.depth.gz.tmp: No such file or directory`.
- **Fix:** `Mods/SNP.pm` (`SNPconsensus_vcf`): `mkdir -p` of the depth file's directory right before `samtools depth` writes into it.
- **Existing runs:** rerun MATAF4; the failed samples have no stone and are called again.
- Tests: `t/snp_consensus_readmit.t` (the directory is made before the depth file is written); `t/snp_readmit_pipe.t` now starts without a SNP directory and runs the commands through the depth file (fails on 4.2.30, passes now).

## 2026-12-10 — strain_within 1.72, strain_within_2.2 0.51: Mantel tests of distance matrices against the strain phylogeny

- **Problem:** MG-STK's `strainStats.R` can test external distance matrices (for example geography or diet between individuals) against each strain phylogeny with Mantel tests (`--distanceTests`), and takes the permutation counts of its tests (`--permanovaPerms`, `--mantelPerms`). The strain wrappers passed none of these, so the tests could not be run from MATAFILER4.
- **Fix:**
  - `strain_within.pl` and `strain_within_2.2.pl`: new options `-DistanceTests` (comma-separated matrix files), `-permanovaPerms` and `-mantelPerms`. `strain_within.pl` hands them to `strain_within_2.2.pl`, which adds them to the `strainStats.R` command. Each option is passed on only when set, so runs without them give the same command as before and still work with an MG-STK older than these options (the options need MG-STK `1bec70a`, 2026-08-14, or later).
  - `Mods/StrainParts.pm`: `resolve_distance_matrices` checks the files when the wrappers start (missing or empty files stop the run at launch, not in the R jobs) and returns them as absolute paths, since the R jobs run elsewhere. It refuses two files that MG-STK would give the same matrix name (file name without extension, `.` → `_`), because one result would replace the other.
- **Existing runs:** MGS with a `strainStats.output.Rds` are not analysed again; add matrices to a finished run with `strain_within_2.2.pl -redoStrainStats 1 -DistanceTests ...`.
- Docs: `docs/flag_reference.md` (both scripts), `docs/strainwithin.md` (new step 6: file format, individual IDs, outputs, permutations).
- Tests: `t/strain_parts.t` (paths made absolute, blank and repeated entries dropped, order kept; missing and empty files and clashing matrix names refused).

## 2026-12-09 — MATAF4 4.2.30: faster take-back of discarded alignments for the consensus SNP calls

- **Problem:** to take back discarded alignments (`-SNPreadmitFilter`), the consensus SNP job sent every record of the CRAM as SAM text through `bamFilter.pl --readmit`, a single Perl process, although only the discarded (0x200) ones are tested; the retained ones were split into fields, checked and printed unchanged. Perl set the pace of the step (on a cluster: one core at ~90% for each job, the two samtools beside it at 15–45%, and 18+ minutes of Perl CPU time per sample).
- **Fix:** `Mods/SNP.pm` (`SNPconsensus_vcf`): only the discarded alignments without duplicates (`-f 0x200 -F 0x400`) go through `bamFilter.pl --readmit`, into a temporary BAM in the job's scratch folder; the retained ones (`-F 0x600`) stay binary and `samtools merge -c -p` merges both by position into the CRAM the calls read (`-c -p` keeps the read group and `@PG` IDs: without them merge renames the read groups of the second input). The CRAM decoding and encoding use the job's threads.
- **Results:** 4.1 M records (10 benchmark mappings, 250 k discarded): 18.0 s → 8.2 s with 2 threads, 18.0 s → 11.8 s with 1 (a copy of the retained alignments alone: 6.4 s and 10.1 s). The same records as before; only alignments that start at the same position can come in another order, which `bcftools mpileup` (`-d 12000`) does not see. The calls do not change, so the SNP caller version stays 1 and nothing is called again.
- **Log:** the `BamFilter --readmit` block in the SNP log now counts only the discarded alignments as input records (`Unflagged records passed through: 0`).
- Tests: `t/snp_consensus_readmit.t` checks the new commands; new `t/snp_readmit_pipe.t` runs them with a real samtools on a small CRAM (retained, taken-back and dropped alignments, duplicates, two alignments at the same position; read groups kept; temporary files removed); it skips itself without samtools (set `MF4_MAPPER_BIN`).

## 2026-12-09 — MATAF4 4.2.29: SNP caller version; outdated consensus SNP calls are made again

- **Problem:** 4.2.27 and 4.2.28 changed which reads the consensus SNP calls use and how bcftools counts them, but existing calls stayed as they were unless `-redoAssmblConsSNP 1` was given, and nothing recorded which settings a sample's calls were made with.
- **Fix:**
  - `Mods/SNP.pm`: `$SNP_CALLER_VERSION` (now 1: the calls of 4.2.28), to be raised with every change after which existing calls should be made again. The consensus SNP job writes it into its completion stone (`SNP/contig.SNPc.<caller>.fna.SNP.cons.norm.stone`, a line `SNPcallerVersion<TAB>1`; until now an empty file). A job that reuses an existing VCF (consensus FASTAs added later, normalization of old calls) keeps the version that VCF's stone recorded (0 if none) instead of stamping it current.
  - `MATAF4.pl`: before the SNP step of a sample, `snpCallsOutdated` checks the primary and support stones. Calls whose stone records an older version or none (all calls before 4.2.29), and saved VCFs without a stone (their version is not known), are made again as with `-redoAssmblConsSNP 1` (SNP directory and consensus outputs removed); the controller prints why. New option `-SNPredoOutdated` (default 1; 0 keeps existing calls). The caller version is part of the sample completion signature when consensus SNPs are requested, so finished samples are reopened once to check their calls; runs without consensus SNPs keep their signature.
- **Existing runs:** the next MATAF4 run calls the consensus SNPs of every sample again (calls before 4.2.29 record no version). If a sample's mapping was removed, it is mapped again first, as with `-redoAssmblConsSNP 1`. Use `-SNPredoOutdated 0` to keep the existing calls.
- Docs: `docs/flag_reference.md` (`-SNPredoOutdated`), `docs/usage.md` (*Which reads the consensus uses*), `README.md`.
- Tests: new `t/snp_caller_version.t` (version read from a stone; current and newer versions kept; older or missing versions outdated, also in a stone from before normalization or the support scope; a saved VCF without a stone is outdated; nothing called yet is not); `t/snp_consensus_readmit.t` (new calls write the current version into the stone; a reused VCF keeps the version of its stone, 0 if it had none).

## 2026-12-09 — MATAF4 4.2.28, strain_within 1.71: consensus SNP calls without BAQ; `-minSNPDepth 2` again

- **Problem:** in 4.2.27, taking back discarded alignments for the consensus raised SNP recall but doubled the consensus errors (simulated strains at 10-40x: 6.0 → 11.3 per 100 kb), mostly true SNPs in the taken-back stretches written as the assembly base. These positions had reads with the other base but no VCF record: bcftools mpileup's BAQ (per-base alignment quality, on in the `illumina` profile) lowered the base qualities of reads with many mismatches (11-15 per 150 bp in these stretches) below `--min-BQ 13`, so their bases were not counted.
- **Fix:**
  - `Mods/SNP.pm`: mpileup runs with `-B` (no BAQ) for short reads, as bcftools' own profiles for ONT, PacBio CCS and BGI reads already do. ONT and PacBio calls are unchanged.
  - `strain_within.pl` 1.71: `-minSNPDepth 2` by default again (1.70: 3, which called a quarter fewer positions at 2-5x).
- **Benchmark** (the 48 simulated samples of 4.2.27; taken-back alignments, consensus at `-minSNPDepth 2`; 4.2.27 → 4.2.28 calls):

  | Samples | Errors per 100 kb | SNP recall |
  |---|---|---|
  | pure, 2-5x (6) | 14.0 → 5.5 | 0.669 → 0.672 |
  | pure, 10-40x (6) | 11.3 → 4.5 | 0.943 → 0.945 |
  | 2-strain mixtures, 20x (8) | 34.9 → 34.1 | 0.824 → 0.826 |
  | tree set, pure, 10x (8) | 7.2 → 4.7 | 0.926 → 0.928 |
  | tree set, 80/20 mixtures, 10x (11) | 44.7 → 41.0 | 0.848 → 0.850 |

  False SNPs do not change (pure 10-40x: 99 → 100; alleles of the minor strain in mixtures: 1,465 → 1,488). Distances between consensus strains: 95.8% → 96.0% (pure tree set) and 83.7% → 84.0% (80/20 set) of the true ones; Robinson-Foulds distances unchanged (0 and 2 of 16). Taking back alignments now costs 1.5 errors per 100 kb at 10-40x (3.0 → 4.5; with BAQ: 6.0 → 11.3), for recall 0.80 → 0.94. Compared with 4.2.26 (MAPQ 30, Q30, BAQ, no reads taken back): pure 10-40x 23.6 → 4.5 errors per 100 kb, recall 0.75 → 0.94; pure 2-5x 43.2 → 5.5, recall 0.44 → 0.67. Most errors left in pure samples are true SNPs next to an indel that the reads align differently, and positions in collapsed repeats.
- **Existing runs:** VCFs are not called again; `-redoAssmblConsSNP 1` calls them with the new settings. `strain_within.pl` uses depth 2 on its next rebuild of the consensus genes.
- Docs: `docs/usage.md` (*Which reads the consensus uses*), `docs/flag_reference.md` (`-SNPreadmitFilter`, `-minSNPDepth`), `README.md`.
- Tests: `t/snp_consensus_readmit.t` (short reads are called with `-X illumina -B`; ONT reads with the `ont` profile and neither of these).

## 2026-12-09 — the programs in `bin/` are executable in git

- **Problem:** git stored all files in `bin/` with mode 644, since they were added. A Linux clone could not run the bundled programs (`sdm`, `LCA`, `rtk2`, `rdCover`, `MSAfix`, `vcf2fna`, `clusterMAGs`, `cc.bin`, `fna2faa`, fetchMG and its `hmmsearch`, `cdbfasta`, `cdbyank`) until someone ran `chmod +x` by hand, and the unit tests that need them were skipped. The installer does not set the bit.
- **Fix:** the 12 Linux binaries and 3 Perl scripts (`distv9.pl`, `fetchMG.pl`, `fetchMG2.pl`) in `bin/` are stored with mode 755; a `git pull` makes them executable. No code changed.
- **Existing clones:** where `bin/` was made executable by hand, `git pull` stops with "Your local changes ... would be overwritten by merge"; `git checkout -- bin` first, then pull (`docs/install.md`, *Updating MATAFILER4*).
- Tests: new `t/bin_modes.t` (every ELF binary or `#!` script in `bin/` has mode 100755 in git; skipped outside a git checkout).

## 2026-12-09 — MATAF4 4.2.27, strain_within 1.70: consensus SNP calls take back discarded alignments; uncovered positions are N

- **Problem:** a benchmark of the consensus genotypes (48 simulated *S. epidermidis* samples: 11 strains 0.3-2.6% from the assembly at 1-40x read depth, pure, in 2-strain mixtures and in two 11-strain tree sets; scored against the true genomes, with the consensus genes as `strain_within.pl` rebuilds them and FastTree trees) found four causes of error:
  1. The mapping filter (`-mapperFilterIll`, `bamFilter.pl`, at most 5% edits) discards all reads of a strain where it differs from the assembly by more than that over a read length. The consensus is N there (SNP recall 0.75 at 10-40x), or, if a second strain in the sample matches the assembly, takes that strain's bases. Distances between consensus strains were 76% of the true distances for pure strains and 61% for 80/20 mixtures.
  2. bcftools mpileup counted only reads with MAPQ ≥ 30 and bases ≥ Q30, and skipped reads whose mate the mapping filter had removed, while the depth file vcf2fna masks with counts every retained read. Positions covered only by such reads had depth but no call, so they kept the assembly base; at 2-5x, this caused most of the 43 consensus errors per 100 kb.
  3. `strain_within.pl -minSNPDepth 2` called positions supported by 2 reads.
  4. `-SNPconsMinDepth 0`, the default, turns off vcf2fna's coverage masking: positions without any read were written as the assembly base instead of N.
- **Fix:**
  - `Mods/SNP.pm`: when the CRAM keeps the discarded alignments (`-retainAllCRAM 1`, the default) and the reads are short reads, the scratch copy for the calls is `samtools view -F 0x400 <cram> | bamFilter.pl --readmit <filter>`. Retained alignments pass; discarded (QCFAIL, 0x200) alignments that pass the new option `-SNPreadmitFilter` (default `"0.10 0.75 20 3"`: up to 10% edits) lose the flag; duplicates stay out. The depth of these reads (`samtools depth -aa`) is written beside the VCF as `SNP/allSNP.<caller>.depth.gz` and is the depth file vcf2fna masks with; a VCF called without readmission removes an older one. Mapping, coverage and abundance outputs keep the mapping filter. `-SNPreadmitFilter 0`, BAM mappings and ONT/PacBio reads call from the retained alignments, as before.
  - `secScripts/assemblies/bamFilter.pl --readmit`: tests the QCFAIL-flagged records of a mapping again with the thresholds given, writes those that pass without the flag and drops the others; records without the flag pass unchanged. It prints its counts and the failure reasons of the dropped records.
  - mpileup (`-SNPcaller MPI`): `--min-MQ 20 --min-BQ 13 --count-orphans` (was `--min-MQ 30 --min-BQ 30`), as the mapping filter and vcf2fna (`-minMQ 20`) keep reads.
  - vcf2fna gets `-minCallDepth` 1 or more, so positions without reads are N; `-SNPconsMinDepth` defaults to 1 and 0 is read as 1.
  - `strain_within.pl` 1.70: `-minSNPDepth 3` by default; consensus genes are rebuilt with the VCF's own depth file when it exists (new `consensusDepthFile`), else with the mapping's coverage, as before.
- **Benchmark** (sums over the samples of each group; before: 4.2.26 calls and `-minSNPDepth 2`; after: 4.2.27 calls and `-minSNPDepth 3`):

  | Samples | Errors per 100 kb | SNP recall | Positions called |
  |---|---|---|---|
  | pure, 2-5x (6) | 43.2 → 10.9 | 0.44 → 0.53 | 0.73 → 0.58 |
  | pure, 10-40x (6) | 23.6 → 10.5 | 0.75 → 0.94 | 0.963 → 0.982 |
  | 2-strain mixtures, 20x (8) | 41.4 → 34.2 | 0.72 → 0.82 | 0.984 → 0.985 |
  | tree set, pure, 10x (8) | 8.4 → 6.8 | 0.78 → 0.93 | 0.981 → 0.982 |
  | tree set, 80/20 mixtures, 10x (11) | 100.9 → 40.3 | 0.64 → 0.85 | 0.980 → 0.981 |

  Distances between consensus strains rose from 76% to 96% of the true distances (pure tree set; Robinson-Foulds distance to the true tree 2 → 0 of 16) and from 61% to 85% (80/20 set; Pearson r 0.982 → 0.999; RF 2 → 2). Each change on its own: the mpileup settings alone give the fewest errors (pure 10-40x: 5.0 per 100 kb, recall 0.80); taking back discarded alignments raises recall to 0.94 and the distances from 84% to 96% of the true ones, with 5 more errors per 100 kb, mostly true SNPs in taken-back stretches that are still shown as the assembly base. `--count-orphans` alone cut errors at 2-5x from 41 to 6 per 100 kb. `-minSNPDepth 3` instead of 2 (with the new calls): 2-5x errors 14 → 11 per 100 kb, positions called 0.76 → 0.58, distances slightly closer to the true ones. SNP precision stays ≥ 0.999 in pure samples; in mixtures, more alleles of the minor strain are called (0.962 → 0.958).
- **Existing runs:** VCFs and consensus files are not called again; `-redoAssmblConsSNP 1` calls them with the new settings. `strain_within.pl` uses the new default depth on its next rebuild of the consensus genes, and the mapping's coverage for VCFs without their own depth file.
- Docs: `docs/usage.md` (*Which reads the consensus uses*), `docs/flag_reference.md` (`-SNPconsMinDepth`, new `-SNPreadmitFilter`, `-minSNPDepth`), `README.md`.
- Tests: `t/bam_filter.t` (`--readmit`: an unflagged record passes unchanged, a flagged one within the looser edit rate comes back without the flag, flagged ones failing edit rate or MAPQ are dropped and counted; `--readmit` with `--discarded` stops); new `t/snp_consensus_readmit.t` writes the SNP job with `SNPconsensus_vcf` (readmission pipe, own depth file and its use by vcf2fna, mpileup thresholds, `-minCallDepth 1` for 0; no readmission without a filter, for ONT or with filter 0, where an older depth file is removed; an existing VCF keeps the depth file it was called with; a malformed filter stops); `t/strain_controller_audit.t` (a VCF's own depth file replaces the mapping coverage, the support VCF keeps its coverage).

## 2026-12-09 — MATAF4 versions 4.3.0 to 4.8.1 renumbered as 4.2.12 to 4.2.26

None of these releases was a major version change, so they continue the 4.2 series. The entries below and the version history in `MATAF4.pl` use the new numbers; commit subjects and older notes still name the old ones:

| Old | New | Old | New | Old | New |
|---|---|---|---|---|---|
| 4.3.0 | 4.2.12 | 4.3.5 | 4.2.17 | 4.5.0 | 4.2.22 |
| 4.3.1 | 4.2.13 | 4.3.6 | 4.2.18 | 4.6.0 | 4.2.23 |
| 4.3.2 | 4.2.14 | 4.3.7 | 4.2.19 | 4.7.0 | 4.2.24 |
| 4.3.3 | 4.2.15 | 4.3.8 | 4.2.20 | 4.8.0 | 4.2.25 |
| 4.3.4 | 4.2.16 | 4.4.0 | 4.2.21 | 4.8.1 | 4.2.26 |

The series continues with 4.2.27 (entry above). Its numbers are lower than 4.8.1; the code compares no versions, so nothing else changes.

## 2026-12-09 — MATAF4 4.2.26: bowtie2 mappings are filtered at MAPQ 10

- **Problem:** the Illumina alignment filter (`-mapperFilterIll`, `bamFilter.pl`) required MAPQ 20 with every mapper. bowtie2 gives unique alignments with a few mismatches a MAPQ below 20, so with `-mapper 1` the filter discarded many correctly placed reads. A local benchmark of `bamFilter.pl` (simulated reads of two communities of 32 genomes with close relatives, every genome in the reference) measured 92.5% of the correctly placed bowtie2 alignments kept at MAPQ 20, 97.1% at MAPQ 10, and 0.02 vs 0.04 alignments on a wrong genome per 10,000 kept (unfiltered: 34). minibwa, the default mapper, keeps 97.9% at MAPQ 20.
- **Fix:** `-mapperFilterIll` is unset by default; `alignPostTreat` then uses `"0.05 0.75 10 3"` for bowtie2 and `"0.05 0.75 20 3"` for the other short-read mappers. A given `-mapperFilterIll` applies to every mapper, as before. `-mapperFilterHybridIll`, `-mapperFilterPB` and `-mapperFilterONT` are unchanged (hybrid-preassembly coverage also passes `-hybridMinMapQ 40` to `samtools depth`).
- **Existing runs:** finished mappings are not redone; new bowtie2 mappings use MAPQ 10.
- Docs: `docs/flag_reference.md` (`-mapperFilterIll` default and description; bowtie2 notes for `-mapperFilterHybridIll`, the read-identity note for `-mapperFilterONT`), `README.md`.
- Tests: new `t/bamfilter_mapper_default.t` takes the defaults from `setDefaultMFconfig`, writes the filter step with `alignPostTreat` and runs `bamFilter.pl` with its arguments: bowtie2 gets MAPQ 10 and keeps a MAPQ 15 alignment, minibwa, bwa and strobealign MAPQ 20 (minibwa drops it), a given `-mapperFilterIll` applies to bowtie2 and minibwa, and hybrid coverage, ONT and PacBio keep their own sets. `t/real_mappers.t` maps with the default (unset) filter.

## 2026-12-08 — MATAF4 4.2.25: GTDB marker genes compete as in GTDB-Tk (extractor version 2)

- **Problem:** `secScripts/assemblies/gtdbMarkers.pl` searched only the 168 bac120/ar53 marker HMMs, so a protein was assigned to a marker whenever it passed the marker's cutoff, also when another family describes it better. A hold-out benchmark against GTDB r226's own marker calls (`docs/audits/2026-12-08/gtdb_marker_benchmark.md`, 550 genomes of all 204 phyla) found recall 0.9999 but 462 false positives on whole genomes (precision 0.9912). Almost all were paralogs just above the cutoff: HslU called ClpX, HolB called DnaX, Mpl called MurC, ParE called GyrB, RsmB called NusB. GTDB-Tk removes these, because its marker step lets every protein compete against all TIGRFAM families and resolves Pfam clan overlaps.
- **Fix:** a second pass, as in GTDB-Tk. The proteins with a marker hit are searched against `competition/tigrfam.HMM` (all TIGRFAMs, `--cut_nc`), and a protein keeps a TIGRFAM marker only if the marker is its top hit (bitscore, then e-value, then the smaller accession, as GTDB-Tk's `tophit`). Proteins with a hit to a Pfam marker that has a clan are searched against `competition/pfam_clans.hmm` (the Pfam families of the marker clans, `--cut_ga -Z 1 --domZ 1`). Their domains are resolved as PfamScan does: by rising domain e-value, a domain whose alignment overlaps a kept domain of the same clan is dropped, unless the two families nest (`Pfam-A.hmm.dat` `NE`). A Pfam marker is kept if one of its domains survives; markers without a clan do not compete. Pass 1 reads Pfam markers from `--domtblout`, so a protein counts only with a domain above GA, as in PfamScan. The domain e-values are computed with a fixed search size, so they are comparable between families (GTDB-Tk compares e-values that depend on how many proteins each family hits). Competition only removes hits, so searching only the pass-1 proteins gives GTDB-Tk's result. The TIGRFAM pass runs in chunks of at least 400 proteins, up to `-threads` at once; reading the library costs about 25 s per chunk.
- **Installer:** `helpers/install/gtdbMarkerHMMs.pl` also writes `GTDBmarkerHMMs/competition/`: `tigrfam.HMM` (4,488 models), `pfam_clans.hmm` and `pfam_clans.tsv` (families, clans and nesting from `Pfam-A.hmm.dat`), and `MANIFEST` (model counts and identities; its checksum is part of the HMM fingerprint, so rebuilding the same libraries changes nothing). It takes the libraries from installed GTDB-Tk data (`GTDBtk_DB/markers/pfam/Pfam-A.hmm(.dat)`, `markers/tigrfam/tigrfam.hmm`), else from a former `gits/XGTDB/` checkout, else downloads Pfam 33.1 (with `Pfam-A.hmm.dat.gz`) and TIGRFAMs 15.0. New option `--pfamdat`; a `Pfam-A.hmm.dat` next to `--pfam` is used by default. The folder takes about 700 MB.
- **`Mods::MarkerGenes`:** `$GTDB_MARKER_EXTRACTOR_VERSION` is 2. `resolve_gtdb_marker_hmms` also finds the competition libraries (in the marker folder's `competition/`, else in `GTDBmarkerHMMs/competition/`) and reports a set without them as incomplete. New exports `hmm_header_identity`, `read_pfam_clans` and `%GTDB_COMPETITION_FILES`. `-checkInstall` names the competition folder.
- **Stone:** `marker_genes.sto` adds `competition` (the libraries), `competition_proteins` and `competition_removed` (marker assignments removed).
- **Existing installations:** rerun `helpers/install/installer.sh` or `perl $MF4DIR/helpers/install/gtdbMarkerHMMs.pl`. `MATAF4.pl` stops at start for assembly runs until `GTDBmarkerHMMs/competition/` exists, also when GTDB-Tk data holds the marker models; with GTDB-Tk data installed, nothing is downloaded. **Existing runs:** every GTDB marker table was made by extractor version 1, so the next run reopens each sample and runs only its ContigStats `G` step again.
- **Benchmark (extractor version 2):** on the same 550 genomes, whole genomes reach recall 0.9999, precision 0.9993 (was 0.9912) and F1 0.9996 (was 0.9955); assembly-like fragments reach 0.9781 / 0.9963 (was 0.9893) / 0.9871 (was 0.9837). The competition removes 424 of 462 false positives on whole genomes and 366 of 558 on fragments, at the cost of 2 and 3 true genes. The tables equal those of the benchmark's separately written competition variant on all 550 genomes. The extractor takes about 20 s per genome on one core (was about 5 s), mostly to read the TIGRFAM library.
- Docs: `docs/configuration.md` (GTDB marker HMMs), `docs/install.md`, `docs/outputs.md`, `docs/FAQ.md`, `README.md`, `docs/flag_reference.md`; the benchmark report and its harness (`docs/audits/2026-12-08/`, new `rerun_extractor.pl`).
- Tests: `t/gtdb_markers.t`. The stand-in hmmsearch now reads the models of an HMM file (a marker or a library), writes `--tblout` and `--domtblout` with alignment ranges, and logs the cutoff, `-Z` and the table kind. New checks: competition libraries found next to the markers or in the own folder, missing ones reported, a changed MANIFEST changes the fingerprint; one search per marker plus one per library; a new competition subtest (a TIGRFAM outscores the marker; a tie goes to the smaller accession; clan rival overlapping, adjacent, or overlapping by one residue; a nested family; the marker with the lower e-value; a marker without clan; a second marker domain surviving), with the stone counts; a failing competition search fails the extractor; the installer builds `competition/` from fixture libraries and a `Pfam-A.hmm.dat` (TIGRFAMs, clan families, clan table with nesting both ways, MANIFEST), the built folder gives the extractor the same result as the fixture, `--force` keeps the fingerprint, and with GTDB-Tk data the installer builds from its libraries and a second run does nothing. `t/contig_stats_markers.t`: competition fixture and stand-in.

## 2026-12-08 — MATAF4 4.2.24: map lines #inputFQregex1, #inputFQregex2 and #inputFQregexSingle

- **Problem:** the patterns that find a sample's read files existed only as command-line options (`-inputFQregex1`, `-inputFQregex2`, `-inputFQregexSingle`), so a map did not say on its own which files it means, and one run could not mix folders with different file naming. protal 2.6.66 reads these patterns from MATAFILER4 maps (`protal --map study.map`); MATAF4 ignored the lines, so the two tools could pick different files from one map.
- **Fix:** `readMap()` (`Mods/GenoMetaAss.pm`) reads `#inputFQregex1`, `#inputFQregex2` and `#inputFQregexSingle` lines with protal's meaning: the tag, a tab and a regular expression, the value running to the next tab without the spaces around it. A line applies to the sample rows after it, until the next line of the same tag (as `#DirPath`), and is kept with each row (`inputFQregex1`, ... in the row's map entry); rows before any such line, and each map of a `-map a,b` set, start from the command-line options. An empty value or an invalid regular expression stops `readMap()`, naming the line. `discoverSampleInputs` (`MATAF4.pl`) uses a sample's map patterns, else the options; `-pairedReadInput 0` still turns pair discovery off. The patterns are part of the per-sample discovery cache key, so the cache never returns files found with other patterns. The "Can't find files" message names the sample and each pattern with where it came from. SupportReads discovery is unchanged.
- **Existing runs:** maps without these lines behave as before.
- Docs: `docs/mapping_files.md` (run-level tag table, new section *Read-file patterns in the map*, with the syntax that works in both Perl and protal's ECMAScript regexes), `docs/flag_reference.md` (`-inputFQregex*` rows), `README.md`.
- Tests: `t/input_files.t` reads a map that sets the lines between rows and runs `discoverSampleInputs` on it: rows before the lines keep the command-line patterns, rows after get the map's, a later line replaces an earlier one, the cache is not reused after a pattern change, `-pairedReadInput 0` wins, an empty value, a value of spaces and an invalid regex stop `readMap()` naming the line, and `readMapS()` starts the next map from the command line.

## 2026-12-08 — MATAF4 4.2.23, geneCat 0.74: the installer installs the functional databases; KOfam, AMRFinderPlus, mobileOG-db and dbCAN replace FOAM, Resfams, ACLAME and Cazys_2019

- **Problem:** the functional databases of the gene catalogue and of read-based profiling had to be found, downloaded and prepared by hand, and several were outdated or no longer available: FOAM (2015) and Resfams (2015) for `geneCat.pl -mode FOAM`/`ABR`, ACLAME 0.4 (2010) for `ACL`, a 2019 CAZy FASTA for `CZy`. VFDB, CARD and TCDB needed their sidecar tables built by hand, and each DIAMOND index was built on first use, which needs a writable `DBDir`.
- **Installer:** `helpers/install/installer.sh` installs seven databases with `helpers/install/funcDBs.pl` (new step `install_functional_databases`, after the sylph database): KOfam 2026-10-01 (`FOAMhmm_DB`), AMRFinderPlus HMMs 2026-10-29.1 (`ABresHMM_DB`), mobileOG-db beatrix-1.6 (`ACL_path_DB`), CARD 4.0.2 (`ABRcard_path_DB`), VFDB (`VirDB_path_DB`), TCDB (`TCDB_path_DB`) and CAZy as redistributed by dbCAN 08052026 (`CAZy_path_DB`). The defaults in `Mods/config_DBs.txt` are versioned folders below `[DBDir]/Funct/`. Each database gets the files its consumer reads and its DIAMOND index; a complete one is not downloaded again (`--refresh-databases` does), a key set to nothing or naming another database's file (e.g. the old FOAM library) is skipped with a warning, and a failed download only warns. The installer prints each licence note (KOfam: KEGG terms; CARD: commercial use needs a licence). `funcDBs.pl` accepted no HTML download page, so mobileOG-db could not be installed; fixed.
- **geneCat `-mode KOfam`** (alias `FOAM`): hmmsearch with KOfam's profiles; `secScripts/functions/hmmBestHit.pl -k ko_list` keeps a hit when its full-sequence or domain score (per KO, as KofamScan) reaches the KO's threshold, and takes the best hit relative to the threshold. Output `KOfam.assign.txt`, `KOfam.matL0.txt` (was `FOAM.*`).
- **geneCat `-mode AMRFinder`** (alias `ABR`): hmmsearch with the AMRFinderPlus HMMs and their trusted cutoffs (`--cut_tc`); each gene gets `family;subclass;class;subtype` of its best model from `AMR.LIB.anno.tsv`; genes of models AMRFinderPlus does not report stay unannotated. Output `AMRFinder.models.txt`, `AMRFinder.assign.txt`, `AMRFinder.matL0-3.txt` (was `ABR.*`). Point mutations need AMRFinderPlus itself.
- **`ACL`** (`MATAF4.pl -DiaDBs`, `geneCat.pl -functDB`) reads `mobileOG-db.faa`: hits are counted per mobileOG ID; the gene catalogue adds the major category as level 1. ACLAME headers are still read.
- **`CZy`** reads dbCAN's `CAZyDB.fa` (headers `family;family|accession`) and the substrate table `cazy_substrate_info.txt` that `funcDBs.pl` builds from dbCAN's `fam-substrate-mapping.tsv` (`family<TAB>substrate,substrate`); the old substrate table with YES/NO columns is still read.
- **Existing installations:** rerun `helpers/install/installer.sh`. A site `config.txt` that sets `FOAMhmm_DB`, `ABresHMM_DB`, `ACL_path_DB` or `CAZy_path_DB` to the old databases keeps them out of the installer (warning) and leaves the pipeline on files it can no longer read: remove those lines to use the defaults. The FOAM, Resfams, ACLAME and Cazys_2019 files are no longer read. **Existing catalogues** keep their `CZy`/`ACL` annotation: rerun `geneCat.pl` with `-redoFunc 1` to annotate them with the new databases.
- Docs: `docs/install.md` (new section *Functional annotation databases*), `docs/profiling_tutorial.md`, `docs/outputs.md` (KOfam/AMRFinderPlus outputs, `ACL`/`CZy` levels, VFDB setup), `docs/flag_reference.md`, `README.md`.
- Tests: new `t/functional_databases.t` installs all seven databases from fixtures with stand-in `wget`, `diamond` and `micromamba` (folders of the config defaults, prepared files, no second download, `--refresh 1`, a browser-check page instead of the VFDB file), parses hits against the installed `ACL`, `CZy`, `ABRc` and `TCDB` databases with `parseBlastFunct2.pl`, and runs the installer step (seven installs and licence notes, a second run downloads nothing, `--refresh-databases`, an old FOAM path, an empty key and a failed download only warn); new `t/hmm_function_annotation.t` checks `hmmBestHit.pl -k` (score type, thresholds, KOs without a threshold) and runs the KOfam and AMRFinder job scripts of `geneCat.pl` with a stand-in hmmsearch and rtk.

## 2026-12-08 — MATAF4 4.2.22, buildTree5 5.95, geneCat 0.73: tools update (fastplong, sylph, Clair3, Sniffles2, RAxML-NG; Kraken 1, RAxML 8, MSAProbs and Porechop removed)

Merges the `tools-update` work. MGS 0.60 and strain_within 1.69 (entry below, released in the same push) also accept `-SNPcaller CL3`.

- **Long-read adapter trimming:** `-useFastplong 1` (former name `-usePorechop`, kept as an alias) trims the adapters of `ONT`/`PB` samples with fastplong 0.7.1 in the staging job (`UNZP.sh`); Porechop 0.2.4 (unmaintained since 2018) is gone from `MF4`. Before, the trimming job was not submitted in a fresh run, since the reads were expected in `rawRds/` without any job writing them; reads to trim are now always staged. The marker `adapterTrimmed.stone` is written after the last file; `poreChopped.stone` of earlier runs still counts. The completion signature keeps the key `usePorechop`, so closed samples stay closed.
- **sylph profiling:** `-profileSylph 1` profiles each sample's cleaned reads with sylph 1.1.0 against the GTDB R232 species representatives (`sylph_DB`), adds the GTDB lineages with sylph-tax 1.9.2 (`sylph_taxDB`) and merges `pseudoGC/Phylo/sylph.taxonomic_abundance.tsv` and `sylph.sequence_abundance.tsv` once every sample has a profile. `installer.sh` downloads the database (about 20 GB) and its taxonomy. Runs without the option keep their completion records.
- **Variant callers:** `-SNPcaller CL3` runs Clair3 once over the whole mapping (environment `MF4clair3`, optional in the installer; models per read technology in `clair3ModelONT`, `clair3ModelPB`, `clair3ModelIll`); `-SNPminCallQual`/`-minSNPCallQual` default to 2 with CL3 (Clair3's QUAL scale), 20 otherwise. `-SVcaller 2` (was the unimplemented GRIDSS) runs Sniffles2 2.8.1 for long reads and delly for short reads. `geneCat.pl`, `MGS.pl` and `strain_within.pl` accept `CL3`.
- **Phylogenies:** RAxML 8 and MSAProbs are removed. `buildTree5.pl -runRAxML` is a deprecated alias of `-runRaxMLng` (output `RXng*.nwk`); `-runRaxMLng` honours `-bootstrap N`. `-MSAprogram 0`/`-MSAprog 0` stop with the list of the remaining aligners. The (inactive) ortholog placement of `MATAF4.pl` uses EPA-ng. `MF4phylo`: raxml-ng 2.0.3. The continuation policy keeps its `raxml:0` slot, so completed runs are not rebuilt.
- **Kraken 1 is removed:** `-filterHostRds` accepts 0, 1 (Kraken2) and 3 (hostile); 2 and any other value stop the run at startup. `-predictEukGenes` stops the run too: its contig split (`sortCtgKingdom.pl`) ran on Kraken 1. The Kraken database is read only from `Kraken2_path_DB`; the legacy key `Kraken_path_DB` is no longer read, so a site config that sets only that key must rename it.
- **Tool versions:** MetaPhlAn 4.3 (`MF4checkm2`, database `mpa_vJan26_CHOCOPhlAnSGB_202611`), SemiBin2 2.6.2, and MEGAHIT r20261126, which `installer.sh` builds from source into `MF4` (Bioconda stops at 1.2.9). DIAMOND stays 2.2.8.
- **Work in progress:** `helpers/install/funcDBs.pl` downloads and prepares the functional databases (KOfam, AMRFinderPlus, mobileOG-db, CARD, VFDB, TCDB, CAZy). `installer.sh` does not call it yet (it does from 4.2.23, entry above).
- **Existing installations:** rerun `helpers/install/installer.sh`. It updates `MF4`, `MF4phylo`, `MF4checkm2` and `MF4semibin`, builds MEGAHIT, adds the optional `MF4clair3` (a failure there only warns), and downloads the MetaPhlAn 4.3 and sylph databases.
- Docs: `docs/flag_reference.md`, `docs/MATAF4_flag_inventory.tsv`, `docs/MATAFILER_flag_inventory.tsv`, `docs/install.md`, `docs/usage.md` (variant calling), `docs/profiling_tutorial.md` (sylph, MetaPhlAn 4.3), `docs/outputs.md`, `docs/configuration.md`, `docs/common_workflows.md`, `docs/manual_legacy.md`, `README.md`.
- Tests: new `t/fastplong_trim.t`, `t/sylph_profile.t`, `t/variant_callers.t`, `t/raxmlng_only.t`, `t/kraken1_removed.t`, `t/installer_megahit.t`; updated `t/installer_database_paths.t`, `t/buildtree_audit.t`, `t/audit_2026_09_25.t`.

## 2026-12-08 — MGS 0.60, strain_within 1.69: a first strain run no longer stops on its own within_phylo

- **Problem:** the strain launcher job of an MGS run (`LOGandSUB/strainMGS.sh`) stopped right after the Mosaic prerequisite with `Refusing to remove unowned custom output directory .../Bin_SC/within_phylo; expected .../within_phylo/.matafiler-strain-workdir`. The launcher creates `within_phylo` with `mkdir -p` before it starts `strain_within.pl`. `MGS.pl` passes `-onlySubmit 0` until Phase I has finished (`within_phylo/LOGandSUB/strainSampleStats.summary.tsv`), and with `-onlySubmit 0` `strain_within.pl` clears its output directory for a complete rebuild. It clears a custom `-outD` only when it holds the ownership marker, which it writes later in the same step, after this check. So every first strain run stopped there, and every rerun stopped the same way.
- **Fix:** the launcher writes the marker `within_phylo/.matafiler-strain-workdir` right after creating the folder (new `_strain_launcher_command` in `MGS.pl`). `within_phylo` belongs to the strain workflow: a clustering redo already removes it. `strain_within.pl` also clears an empty custom `-outD`, since it holds nothing to lose; a directory with content and no marker, and a protected path, are still refused.
- **Checkpoints of MGS 0.54-0.59 stay valid in 0.60.** `$MGSpipelineVersion` is now a quoted string, so checkpoints and output record `0.60`, not `0.6`, and a later release can name it in its compatible releases.
- **Existing runs:** rerun `MGS.pl` to write the new `strainMGS.sh`, or create the marker by hand (`touch <Bin dir>/within_phylo/.matafiler-strain-workdir`) and resubmit `strainMGS.sh`. Check first that `within_phylo` holds nothing to keep: the first run deletes it. A Mosaic catalogue that finished before the stop is reused.
- Docs: `docs/strainwithin.md` (which output directories a rebuild deletes), `docs/flag_reference.md` (MGS and strain_within versions).
- Tests: new `t/strain_output_ownership.t` runs `assertSafeWorkflowRemoval` on real directories (an empty custom directory may be cleared; content without the marker is refused and left alone; with the marker or as the default directory it may be cleared; an empty protected path is still refused) and the launcher lines of `strainMGS.sh` in `sh` with a stand-in strain script (the folder and its marker exist when the script starts, arguments with a space and a quote arrive unchanged, and an unmarked folder from an earlier attempt can be cleared after the launcher ran).

## 2026-12-08 — MGS 0.59: the between-MGS tree PDF fills its page

- **Problem:** in `between_phylo/phylo/IQtree_allsites.pdf` of a 439-MGS run the trees were small and centred, and the labels too big: they overlapped into a black ring. `MGSTree_visual.R` drew on R's default 7 × 7 in page with fixed font sizes, a four-column legend below the tree took a quarter of the height, and `xlim` added 55-110% empty radius. The single archaeal MGS (MGS.163) sat on a branch twice as deep as any bacterium, so the 438 bacteria were squeezed into the inner third of the circle. Page 3's clade names overlapped where small phyla were neighbours, and on page 1 the branches of mixed clades formed an "NA" legend entry.
- **Fix:** the page grows with the number of MGS (square side 0.62 × √n in, 8-40 in; 13 in for 440 MGS) with the legend at the right. Tip labels sit on one ring just outside the tips, with light dotted guides, at the font that fills the arc each MGS gets (about 4.5 pt for 440 MGS), and the tree radius leaves room for the longest label, measured with the PDF device's font metrics. Each page-3 phylum name is at most as tall as the space up to its neighbouring name; names that would need less than 3 pt are left out, smallest clades first. Branches reaching beyond 1.3 × the 95% quantile of tip depths are shortened to that depth and drawn dashed; the caption says how many and how the tree was rooted. Internal branches whose tips all belong to one phylum take its colour, others are grey. Titles say "Phylogeny of the MGS" (R's PDF device prints a hyphen as a long minus sign).
- **Checkpoints of MGS 0.54-0.58 stay valid in 0.59.**
- **Existing runs:** delete `between_phylo/phylo/IQtree_allsites.pdf` and rerun `MGS.pl` to redraw it, or run `Rscript secScripts/R_scripts/MGSTree_visual.R Annotation/Abundance/MGS.matL7.txt between_phylo/phylo/IQtree_allsites.treefile out.pdf` in `MF4checkm2`.
- Docs: `docs/outputs.md` (`IQtree_allsites.pdf`), `docs/flag_reference.md` (MGS version).
- Tests: new `t/mgs_tree_visual.t` draws a 30-MGS tree with one long archaeal branch (three pages, smallest page size) and checks the layout helpers: only the archaeal branch is shortened, and its tip then ends among the others; the other depths are kept; a tree without long branches is unchanged; tip labels fit the page, start inside the scale and do not overlap for 12, 439 and 3000 MGS; neighbouring clade names never overlap. It needs an Rscript with ggtree (`MF4_TEST_RSCRIPT`) and skips otherwise. Checked by hand on the 439-MGS tree of the run above and on random trees of 12, 60 and 2000 MGS.

## 2026-12-08 — MATAF4 4.2.21: native GTDB marker genes; ContigStats and gene prediction fixes (audit 2026-12-08)

Fixes findings 1-5 of `docs/audits/2026-12-08/report.md`.

- **Problem 1:** the GTDB marker genes of an assembly (ContigStats `G`, `GTDBmg/marker_genes_meta.tsv`) came from the external Python script `extract_gtdb_mg.py` (`gits/XGTDB/`). Its Pfam step parsed hmmsearch's text output recursively and stopped with `RecursionError` once a family had more than about 2000 hits, which is common in large co-assemblies; ContigStats and binning then failed on every pass. The FAQ's workaround, editing the script, made the installer refuse the modified checkout.
- **Fix 1:** new `secScripts/assemblies/gtdbMarkers.pl` (Perl, config key `GTDBmg_scr`). It searches only the 168 GTDB bac120/ar53 marker HMMs, one `hmmsearch --tblout` per model with GTDB-Tk's cutoffs (Pfam `--cut_ga`, TIGRFAM `--cut_nc`), `-threads` of them at a time, and keeps each protein's best Pfam and best TIGRFAM marker (bitscore, then e-value). The table keeps its former format. Unlike GTDB-Tk, the search does not compete against the families outside the marker sets. The models come from the installed GTDB release: the `markers/` folder of the GTDB-Tk data (`GTDBtk_DB`), else MATAFILER4's own copy (`GTDBmarkerHMMs`, `[DBDir]/MarkerG/GTDBmarkerHMMs/`), which the new `helpers/install/gtdbMarkerHMMs.pl` cuts out of the Pfam 33.1 and TIGRFAMs 15.0 libraries. The installer runs it instead of cloning `extract_gtdb_mg`; it does nothing when either folder is complete. New `Mods/MarkerGenes.pm` holds the marker sets, finds the models and judges the tables. Each table gets a stone, `GTDBmg/marker_genes.sto`, with the extractor version, GTDB release and a fingerprint of the models (name, accession, length, checksum, cutoffs). A table without this stone, or with another extractor version or other models, is extracted again: the fingerprint is part of the sample completion request, and the completion evidence asks for the stone, so finished samples are reopened and only their ContigStats `G` step runs again. `MATAF4.pl -assembleMG` stops at start, with install instructions, when no complete set of models is found; `-checkInstall` reports the folder used.
- **Problem 2:** an assembly without fetchMG or GTDB marker genes left an empty `FMGids.txt` or `marker_genes_meta.tsv`. The worker took the empty file as done, the controller as missing, so ContigStats was resubmitted on every pass and the sample never closed.
- **Fix 2:** an empty marker table is a result. `separateContigs.pl` writes `FMG/FMG.sto` after fetchMG (an empty table when the assembly has no proteins), and the controller (`contigStatsOutputsComplete`, completion evidence, cleanup requirements) checks the stones. A non-empty `FMGids.txt` from before is adopted with a stone.
- **Problem 3:** `separateContigs.pl` required `mapping/done.sto` for every ContigStats job, so with `-mapReadsOntoAssembly 0` no assembly got its marker genes and every ContigStats job failed.
- **Fix 3:** `mapping/done.sto` is required only for coverage (`a`).
- **Problem 4:** the gene prediction job failed under `set -eo pipefail` when prodigal found no gene (`grep -v '#'` exits 1 on an empty selection), on every pass.
- **Fix 4:** `{ grep -v '#' || true; }`; the empty, BGZF-compressed gene files are published and count as done.
- **Problem 5:** on reruns, several members of an assembly group could run ContigStats at the same time and write the group's shared `ContigStats/` together (`mreps` into one `microsat.txt`; with `-getAssemblConsSNP 1` also fetchMG, whose clean-up deleted files another job still used, the GTDB markers and GC).
- **Fix 5:** `separateContigs.pl` takes an exclusive lock (`ContigStats/assemblyParts.lock`) around the assembly-level parts; each part checks again under the lock whether it is done. `mreps` writes through a temporary file.
- **Existing runs:** rerun the installer (it installs the marker HMMs unless the GTDB-Tk data has them), then rerun the same MATAF4 command. Every assembly whose GTDB marker table came from `extract_gtdb_mg.py` gets a ContigStats job that extracts it again; nothing else is redone. `gits/XGTDB/` is no longer used and can be deleted once the marker HMMs are installed.
- Docs: `docs/configuration.md` (GTDB marker HMMs), `docs/install.md` (installer step 6), `docs/outputs.md` (`FMG/`, `GTDBmg/` and their stones), `docs/FAQ.md` (recursion error; missing marker HMMs), `docs/audits/2026-12-08/report.md` (fixed).
- Tests: new `t/gtdb_markers.t` (marker sets against `data/GTDBcutoffs.txt`; models in the GTDB-Tk and the own layout give the same fingerprint, fallback and errors; stale and current tables; fetchMG stones and adoption; `gtdbMarkers.pl` with a stand-in hmmsearch: best hits, one search per model with its cutoff, stone, empty input, a failed or truncated search leaves no stone, missing models; `gtdbMarkerHMMs.pl` from stand-in libraries, an incomplete library, and nothing to do with GTDB-Tk data). New `t/contig_stats_markers.t` runs `separateContigs.pl` (an old table is extracted again without read mapping, and again for other models; `a` still needs the mapping; empty tables with stones; adoption of an old fetchMG table; a second job waits for the lock), the controller's `contigStatsOutputsComplete`, and the gene prediction job with no gene.

## 2026-12-08 — MGS 0.58: the between-MGS tree job draws its own PDF

- **Problem:** the PDF of the between-MGS tree (`between_phylo/phylo/IQtree_allsites.pdf`) was not drawn by the tree job `between_phylo/btwFMGtree.sh`. `MGS.pl` started that job with `-visualize 0`, because the drawing (`MGSTree_visual.R`) labels the tree with the MGS taxonomy from `Annotation/Abundance/MGS.matL7.txt`, which only exists after GTDB-Tk and the abundance jobs. At its very end, `MGS.pl` then submitted a separate job, `LOGandSUB/interMGSphyloViz.sh`, which could not be found beside the tree job. Also, a PDF drawn from an older abundance table was kept when the table was made again.
- **Fix:** `phylo_MGS_between.pl` has `-visualize 2`, which `MGS.pl` now uses: after the tree, `btwFMGtree.sh` draws the PDF if the abundance table and its checkpoint (`-vizReady`) exist. A failed drawing removes the partial PDF and prints a warning, but does not fail the tree job, which the strain jobs wait for. If the tree finished before the table was ready, or was made by an earlier run, `MGS.pl` submits `between_phylo/btwFMGtreeViz.sh` beside the tree job (after the tree job; it skips a PDF the tree job drew). While the tree job is still running, nothing else is submitted. Remaking the abundance table removes its old checkpoint and the PDF drawn from it. Standalone use of `phylo_MGS_between.pl` (`-visualize 1`, the default) is unchanged. The drawing stays out of `buildTree5.pl`, which also builds the within-MGS strain trees and knows nothing of MGS taxonomy; it runs in the same job, right after `buildTree5.pl`.
- **Checkpoints of MGS 0.54-0.57 stay valid in 0.58.**
- **Existing runs:** nothing to do. A tree whose PDF is missing gets it from `btwFMGtreeViz.sh` on the next `MGS.pl` run.
- Docs: `docs/outputs.md` (`IQtree_allsites.pdf`), `docs/flag_reference.md` (MGS version).
- Tests: new `t/between_tree_drawing.t` runs the drawing lines of the tree job and of `btwFMGtreeViz.sh` under the job header's `set -eo pipefail` with a stand-in drawing tool (table not ready, table without checkpoint, drawn, failed drawing does not fail the tree job and leaves no partial PDF, standalone failure fails the job), and `MGS.pl`'s `_submit_between_tree_drawing` (nothing while the tree job runs; a job beside `btwFMGtree.sh` that waits for the tree job and skips a drawn PDF; no dependency for an earlier tree; stops without the table; dry run).

## 2026-12-08 — MGS 0.57: GTDB-Tk gets one skani sketch folder per data path

- **Problem:** the GTDB-Tk job of an MGS run (`GTDB.sh`, GTDB-Tk 2.6.1, R226) stopped after the skani search with `AttributeError: 'NoneType' object has no attribute 'startswith'` in `canonical_gid`. `taxPerMGS_gtdb.pl` passed `--skani_sketch_dir [DBDir]/GTDBtk/Skani/GTDB_2.6/`, a folder named only after the GTDB-Tk version. Its sketches had been made while `GTDBtk_DB` was `gtdb/release226`; since MATAF4 4.2.4/4.2.5 it is `gtdb/r226`. Sketches keep the reference paths they were made from, and GTDB-Tk maps skani's hits back to genomes by exact path text, built from the current `GTDBTK_DATA_PATH`, so every hit became `None`. GTDB-Tk reuses a sketch folder when it holds the three skani files and checks nothing else. Also, `GTDBTK_DATA_PATH` was exported inside the `env:` prologue's activation branch, so a job started in an active `MF4gtdbtk` ran with the environment's own data path instead of `GTDBtk_DB`.
- **Fix:** the sketch folder is named by GTDB-Tk version, GTDB release and a digest of the `GTDBtk_DB` path (`GTDB_2.6_r226_<8 hex>/`), with the path noted beside it in `<folder>.datapath` (GTDB-Tk refuses other files inside the folder). A changed data path gets new sketches on its first run. `GTDBTK_DATA_PATH` is exported after the environment setup, for the version probe and the run.
- **Checkpoints of MGS 0.54-0.56 stay valid in 0.57.**
- **Existing runs:** rerun the same command. The first GTDB-Tk job sketches the references again (once per GTDB-Tk version and data path). The old `[DBDir]/GTDBtk/Skani/GTDB_2.6/` can be removed unless another installation sharing the `DBDir` still uses `gtdb/release226`.
- Docs: `docs/install.md` (GTDB-Tk skani sketches), `docs/flag_reference.md` (MGS version).
- Tests: new `t/gtdb_skani_sketch.t` runs `taxPerMGS_gtdb.pl` with a stand-in `gtdbtk` (configured data path in an active `MF4gtdbtk`; folder name; path note beside the folder; a moved data path gets its own folder; the same path reuses it).

## 2026-12-07 — MATAF4 4.2.20: -rmSmplLocks keeps the locks of this run's own jobs

- **Problem:** after 4.2.19, the 355-sample run submitted the binning of group 23BR142 seven times within a minute (job `Bin276`, all with the script `mMUCO54s9/LOGandSUB/BinnerSC.sh`). With `-loopTillComplete`, the next pass starts once at most `-loopTillCompleteActiveJobs` (3) of the previous pass's jobs are executing; a pass that submitted only the binning job was followed at once by the next. The sample lock, which records that job, should make the next pass skip the sample. But `-rmSmplLocks 1` removed every lock on every pass, including those this run had just written, so each pass submitted the binning again. This applies to any job of a loop run with `-rmSmplLocks 1`, which MATAF4 also sets by itself when the user has no jobs in the queue at start.
- **Fix:** `-rmSmplLocks` removes a sample's lock only on the first visit of that sample in the run, and only if the lock file is older than the run (new `startup_lock_removable` in `Mods/WorkflowControl.pm`). Any other lock is handled as with `-rmSmplLocks 0`: the sample is skipped while its jobs are queued or running and the lock is released when they have finished. The rescan of a pass that skipped locked samples now also runs with `-rmSmplLocks 1` when such locks were seen.
- **Existing runs:** cancel the extra copies of a job that was submitted several times, keeping one.
- Docs: `docs/usage.md`, `docs/flag_reference.md` and `docs/MATAF4_flag_inventory.tsv` (`-rmSmplLocks`).
- Tests: `t/workflow_control.t` (`startup_lock_removable`: a lock from before the run is removed on its first visit only; a lock written since the run started is kept, even on its first visit; nothing is removed without the option).

## 2026-12-07 — MATAF4 4.2.19: an empty last member of an assembly group submits the group's binning

- **Problem:** in the 355-sample run (`-Binner 5`), 17 samples never closed and no job was submitted for them. They were the members of three assembly groups (22BR420, 23BR142, 21BR347) whose last member in the map was empty or too small (mMUCO30s9, mMUCO54NC, mMUCO15NC). The group's binning is submitted only by its last member, and every member needs that binning to close. An empty last member started the co-assembly (since 4.2.11) but was then closed as too small before it reached the binning step, so the binning never ran. The other members waited for it on every pass without any job, and the loop ended with "Final full-range verification completed".
- **Fix:** an empty last member whose group assembly exists and whose group binning is incomplete now submits the binning, with the same call and dependencies as a last member with reads. In a `-loopTillComplete` pass it first waits for the members' pending mapping and ContigStats jobs. It closes on a later pass, after the binning job. A last member already closed as empty is reopened while the group's binning is incomplete (new `terminal_member_reopen_reason` in `Mods/WorkflowControl.pm`, which also holds the existing reopen for an unreleased shared assembly).
- **Existing runs:** rerun the same command. The empty last member of each affected group is reopened ("assembly-group binning has not been completed") and submits the binning; the members close after it.
- Docs: `docs/mapping_files.md` (`AssmblGrps`).
- Tests: new `t/empty_last_member_binning.t` runs the new branch of `MATAF4.pl` with recording stand-ins (binning submitted with the group assembly, the binning path the members check and the last member's ID; deferred behind pending member jobs in a loop pass; behind them as dependencies outside a loop; untouched when binning is finished or the assembly is missing); `t/workflow_control.t` (`terminal_member_reopen_reason`).

## 2026-12-07 — MATAF4 4.2.18: the final message says whether metagStats.txt was written

- **Problem:** the 355-sample hybrid run ended its `-loopTillComplete` loop ("Final full-range verification completed; sample statistics may now be collected") but wrote no `metagStats.txt`, and its final message did not say so. The table is written only when every sample of the map has a valid completion record; here 17 did not (the members of three assembly groups, see 4.2.19). The only hint was a warning on STDERR ("Retaining any existing ... only N of 355 mapped samples have terminal records"), which did not name the samples and, with output redirected, ended up far from the final message. An empty sample whose cleanup was incomplete stayed open without any message.
- **Fix:** new `collect_cohort_completion` and `cohort_stats_report` (`Mods/SampleCompletion.pm`). The final message now ends with `metagStats.txt written for N of N samples: <path>`, or with `metagStats.txt NOT written: K of N samples are not closed:` and up to 10 of these samples with the reason (`no completion record`, a rejected sentinel's reason, or not visited in this run). `-forceWriteStats 1` now also writes the table when samples are open, with the closed samples only, as its help text said. An empty sample that is not closed because its cleanup failed or its scratch directory remained now says so.
- Docs: `docs/usage.md`, `docs/outputs.md`, `docs/flag_reference.md` (`-forceWriteStats`), `docs/MATAF4_flag_inventory.tsv`.
- Tests: `t/sample_completion.t` (closed, too-small, missing, other-request and unvisited samples; the not-written, written, forced-partial and long-list messages).

## 2026-12-06 — MATAF4 4.2.17: mappings made against another assembly are remapped

- **Problem:** in a 355-sample hybrid run (`-assembleMG 5`), group 22BR806 got a rebuilt co-assembly with the same contig prefix (`sMUCO44s2M12__C1_L=560=` in the old one, `sMUCO44s2M12__C1_L=608=` in the new one). The CRAMs of 9 of its 12 members still targeted the old assembly. The controller never remapped them. It relied on the `<SmplID>-smd.reference.stat` stamp (size and mtime of the assembly), and only in hybrid runs. A stamp does not prove which assembly a CRAM targets: the mapping job writes it when it publishes, from whatever file is at the assembly path at that moment. Every pass then resubmitted the group's SCGBinner job, which `validate_mapping_references.pl` stopped, its cleanup job (which never started because it depends on the binner), and 9 consensus-SNP jobs, which failed in `samtools mpileup` ("sequence ... not found"), until the final verification gave up.
- **Fix:** new `Mods/MappingReference.pm`. For every assembler, before a pass uses a finished mapping, the controller compares the contig names and lengths in the BAM/CRAM header (`samtools view -H`) with the assembly (its `.fai` when current, else the FASTA, which is read without writing anything). A mapping that differs is deleted with its coverage, SNP and SV results and redone. A matching mapping gets a second `verified` line in its stamp, so later passes only compare size and mtime. If the header cannot be read, the old rule applies: only hybrid runs need a current stamp. `validate_mapping_references.pl` uses the same comparison. Its message said "missing 'X'" for a contig that is in the CRAM but not in the assembly; it now says which side lacks the contig.
- **Existing runs:** rerun the same command. The first pass reads the header of each reopened sample's mapping once and remaps those made against another assembly; binning and SNP calling then wait for the new mappings.
- Docs: `docs/outputs.md` (`mapping/`), `docs/usage.md`.
- Tests: `t/mapping_reference.t` (the 22BR806 case: a CRAM of the old assembly with a stamp naming the new assembly file is rejected, which the size/mtime check accepted; a matching CRAM is verified once and then decided by its stamp; a touched assembly is checked again and accepted, a replaced one rejected; rules without a readable CRAM or when samtools fails); `t/assembly_script_regressions.t` (validator wording).

## 2026-12-05 — MATAF4 4.2.16: too-small samples are no longer reopened on every pass

- **Problem:** a sample closed as too small (or empty) is reopened when its input size changed since. The completion sentinel stores the sizes in MB (bytes / 2^20) as JSON, which keeps 15 significant digits, and the check compared them with the freshly computed sizes exactly. For about 93% of byte counts the stored value differs in its last digits, so these samples were reopened on every loop pass ("primary or supplementary input size changed after the sample was skipped"), set up again and closed again: 12 samples per pass in the 355-sample run.
- **Fix:** new `input_size_changed` in `Mods/WorkflowControl.pm` counts sizes as changed only when they differ by at least half a byte.
- Tests: `t/sample_completion.t` (a too-small sentinel with sizes from odd byte counts, written and read back: the stored size differs, yet counts as unchanged; one more byte or an emptied input counts as changed).

## 2026-12-05 — MATAF4 4.2.15: final verification stops on jobs that keep failing; metaMDBG length template; SCGBinner without seeds

- **Problem:** with `-loopTillComplete`, the final verification starts another full-range pass whenever a pass submitted anything. A job that fails every time was resubmitted forever: a 355-sample run resubmitted the same 19 jobs (17 hybrid metaMDBG assemblies, a SCGBinner job and its cleanup) in 42 passes until it was cancelled.
- **Fix:** the final verification counts how often each job name is submitted in it. Each pass waits until all its jobs have left the scheduler, so a name seen again means the step failed again. When every job of a pass has been submitted `-loopTillCompleteMaxAttempts` times (new option, default 3; `0` turns it off), MATAF4 waits for these last attempts, lists the jobs with their submission counts and logs, and stops the loop. One new job in a pass keeps it going. Job records now keep their script path for this list.
- **Problem:** `split_fasta4metaMDBG.pl` reads at most `--length-sample-size` (100,000) reads of the long-read length template. On a gzipped template it then closes the decompression pipe early, `pigz` ends on SIGPIPE, and the script died with "Cannot close length template" (empty error). This failed every hybrid final assembly (`-assembleMG 5`) with more long reads than that.
- **Fix:** close() is checked only when the template was read to its end.
- **Problem:** SCGBinner (`-Binner 5`) seeds its bins with contigs that carry single-copy marker genes. On a small assembly (3,482 contigs, 512 of them >=1 kb) it found none ("Single copy number: 0"), crashed in `get_final_result` with an IndexError, exited with status 0 and wrote no result. The binning job failed and was resubmitted on every pass.
- **Fix:** the job keeps a copy of SCGBinner's log. When there is no result and the log reports no single-copy contigs, an empty bin assignment is published (as for undersized assemblies), whatever SCGBinner's exit status. Any other missing result or failure stays an error.
- Docs: `docs/usage.md`, `docs/flag_reference.md` (`-loopTillCompleteMaxAttempts`, `-Binner`), `docs/MATAF4_flag_inventory.tsv`.
- Tests: `t/workflow_control.t` (`final_verification_repeat_guard`: the passes of the looping run, a name counted once per pass, new or unnamed jobs keep the loop going, limit 0, invalid limit); `t/secscript_stability.t` (a gzipped length template larger than the sample size; fails with the production error before the fix); `t/binning_path.t` (SCGBinner stand-ins: no seeds with exit status 0 or 1 gives an empty assignment and the following commands run; a missing result with seeds still fails).

## 2026-12-03 — MATAF4 4.2.14: the installer updates environments in place

- **Problem:** `helpers/install/installer.sh` removed and recreated every environment whose `.yml` had changed since it was built (checksum in `.mf4-definition.sha256`). Adding one package to `MF4.yml` meant downloading and solving all of `MF4` again, and the environment was missing while it was rebuilt.
- **Fix:** an existing environment is always updated in place with `micromamba install -f <definition>`; only a missing one is created. Packages added by hand are kept. An in-place update does not remove packages a definition dropped: `--clean` still recreates all environments from scratch. The checksum is no longer written or read.
- Docs: `docs/install.md`.
- Tests: `t/installer_environments.t` (a changed definition runs `micromamba install -f` on the existing environment and removes nothing; a changed optional environment is updated in place).

## 2026-12-03 — MATAF4 4.2.13: `-mapper -2` maps short reads with minibwa; strobealign 0.17.0

- **Changed:** `-mapper -2` now selects minibwa for short reads, like `-1` (in 4.2.12 and before, `-2` selected strobealign). Long reads stay with minimap2. strobealign remains available as `-mapper 5`.
- **Existing projects:** runs that set `-mapper -2` need a minibwa index (`<FASTA>.l2b`/`.mbw`) for assemblies that still need mapping; it is built on the next pass. Finished BAMs/CRAMs are kept. Set `-mapper 5` to keep mapping with strobealign.
- **strobealign back to 0.17.0:** strobealign 0.20.0 was slow on the HPC. Versions 0.18 and later are a Rust port, which by its changelog cannot use more than about 30-35 cores. `MF4` now pins 0.17.0, the last C++ release; it takes the same options (`-t`, `--no-progress`, `--rg-id=`, `--rg=`). Rerun `helpers/install/installer.sh` to rebuild `MF4` with it.
- **All mappers checked with the real tools** (bowtie2 2.5.4, bwa 0.7.19, minimap2 2.31, strobealign 0.17.0 and 0.20.0, minibwa 0.7, samtools 1.24): the mapping job as `mapReadsToRef` writes it, with `bamFilter.pl`, on paired plus single-end Illumina libraries, an unaligned SAM streamed through `samtools fastq`, and a gzipped reference with its index; HiFi reads for minimap2 and minibwa. All simulated reads mapped, random reads stayed unmapped, every record had its read group, and `getMapStats` read each mapper's log. No errors were found.
- Docs: `docs/flag_reference.md`, `docs/MATAF4_flag_inventory.tsv`, `docs/manual_legacy.md`.
- Tests: new `t/real_mappers.t` runs the mapping step above with the real tools when they are on `PATH` (e.g. `MF4` active) or in `MF4_MAPPER_BIN`, and skips mappers that are not installed. `t/minibwa_mapper.t` (`-2` selects minibwa for short reads, minimap2 for long reads; `5` still strobealign), `t/module_stability.t` (a bowtie2 index does not satisfy `-2`), `t/program_and_file_checks.t` (strobealign index check with `-mapper 5`).

## 2026-12-03 — MATAF4 4.2.12: minibwa is the default short-read mapper

- **New:** `-mapper 6` maps with [minibwa](https://github.com/lh3/minibwa) (0.7, Heng Li and Nils Homer; BWA-MEM seeding with minimap2 chaining, reported over three times as fast as bwa-mem). Short reads use `minibwa map -x sr`, PacBio HiFi `-x lr`. minibwa does not support noisy long reads: an explicit `-mapper 6` maps ONT reads with `-x lr` and a warning to use minimap2. Read groups are passed with `-R` as for bwa.
- **Default changed:** `-mapper -1` now maps short reads with minibwa (was bowtie2), onto assemblies and onto `-ref` genomes; long reads stay with minimap2. `-2` (strobealign short) is unchanged. The example scripts use `-mapper 6` instead of `-mapper 5` (strobealign). For the previous behaviour, use `-mapper 1`.
- **Index:** minibwa needs an index, built like bowtie2's and bwa's: in the assembly job, by `buildAssemblyMapIdx` for existing assemblies, for `-ref` genomes and the competitive DB, and by `deployMapDB.pl` for decoy databases. It is `<FASTA>.l2b` and `<FASTA>.mbw`. minibwa writes both in place, so the index is built under a temporary prefix and `.mbw` is moved in last; an index counts as complete when both files are non-empty. minibwa's default builder needs 18 bytes per base, so FASTAs above 800 MB (gzipped: 200 MB) are indexed with its low-memory builder (`-l`, slower). Finished-sample cleanup removes the index with the other assembly indexes. A gzipped reference is staged with its index, as for bwa.
- **Statistics:** the mapping report sums minibwa's `mapped … bp in N sequences` lines like minimap2's.
- **Existing projects:** existing BAMs/CRAMs and coverage are kept. Assemblies that still need mapping get a minibwa index job on the next pass, unless the run sets `-mapper 1`.
- **Install:** `minibwa=0.7` in `MF4` (rerun `helpers/install/installer.sh`); config key `minibwa`; `-checkInstall` checks it.
- Docs: `docs/flag_reference.md` (`-mapper`, `-mappingMem`), `docs/examples.md`, `docs/mapping_files.md`, examples.
- Tests: `t/minibwa_mapper.t` (mapper selection, index command, temporary prefix and low-memory switch run with a stand-in minibwa, completeness, command pieces; with a real minibwa on `PATH` or in `MINIBWA`, it also indexes and maps a simulated assembly and passes the SAM through `bamFilter.pl`); `t/finished_cleanup.t` (the index is removed with the other assembly indexes); `t/alignment_input.t` runs the minibwa mapping command (streamed alignment input, several references, single-end reads, gzipped reference with its index); `t/local_algorithm_regressions.t` (minibwa log); updated `t/module_stability.t`, `t/audit_2026_10_08_mappers.t`.
- Checked with minibwa 0.7-r421 (bioconda): MATAFILER's index commands (default and `-l`, through bash and `/bin/sh`; the `-l` index is identical), a gzipped FASTA, paired and stdin single-end short reads, HiFi reads with `-x lr`, and mapping against a staged copy of a gzipped reference. minibwa writes the `@RG` header from `-R`, `RG` and `NM` tags on every record, unmapped reads and no secondary alignments, so `bamFilter.pl` takes its SAM unchanged. Not yet run in a full pipeline pass on the cluster.

## 2026-12-02 — MATAF4 4.2.11: empty last member of an assembly group

- **Problem:** with `-loopTillComplete`, the members of an assembly group submit their read cleaning and put their reads off to a later pass. When the group's last member was empty (e.g. 0.0 MB input), it released the co-assembly in the same pass anyway, before any member had registered reads: `metagAssemblyRun` died with "No read inputs supplied to MEGAHIT" and stopped MATAFILER. A group whose members were all empty died the same way.
- **Fix:** new `sharedAssemblyReleaseState` decides what the empty last member does: wait for the group's pending cleaning jobs (`SeqClnDeps`) like a non-empty last member does; close without an assembly when every member has `SMPL.empty`; stay open for a later pass when no member registered reads (e.g. their jobs still run); otherwise start the assembly.
- Docs: `docs/mapping_files.md` (`AssmblGrps`).
- Tests: `t/shared_assembly_release.t` (pending cleaning jobs defer in loop mode, registered reads release, no reads wait, all-empty closes, no deferral without loop mode); `t/main_submission_graph.t` runs the real release branch (`docs/audits/2026-09-11/submission-release-probe.pl`) also for a loop pass with pending cleaning jobs: no assembly, it waits for them.

## 2026-12-02 — MATAF4 4.2.10: faster database check in -checkInstall

- **Problem:** the database check of `-checkInstall` (also run on the first pipeline start) started `motus`, `checkm2` and `gtdbtk` with `--version` to learn their versions; `checkm2 --version` loads TensorFlow and took minutes.
- **Fix:** `condaPkgVersion` (`Mods/TamocFunc.pm`) reads the version from the package's `conda-meta/<package>-<version>-<build>.json` in the environment the tool's config entry activates (under `$MAMBA_ROOT_PREFIX/envs/` or next to the active environment), or in the active environment. `--version` is only run when no record is found.
- Tests: `t/check_install.t` (version from the named environment, the active environment, without `MAMBA_ROOT_PREFIX`; a similarly named package is not taken; undef without a record).

## 2026-12-02 — MATAF4 4.2.9: a missing GenomeFace environment no longer stops MATAFILER

- **Problem:** the installer creates `MF4genomeface` only with `--with-genomeface` (since 4.2.2), but `-checkInstall`, which also runs on the first pipeline start, still treated GenomeFace as essential. Without that environment, MATAFILER printed micromamba's "Cannot activate, prefix does not exist" and `which` errors and exited with "Fatal: Could not excectute: genomeface", whatever binner the run used.
- **Fix:** `checkProg` (`Mods/TamocFunc.pm`) takes an optional install hint. A tool with a hint that is not installed gets a warning (`not installed. Optional, needed only for -Binner 4: install with helpers/install/installer.sh --with-genomeface`) and the check goes on; its activation and `which` errors are not printed. GenomeFace is the only such tool; every other tool is still required.
- Docs: `docs/install.md` (Check the installation).
- Tests: `t/check_install.t` (present and missing required tools, a missing optional tool in a missing environment warns without stopping or writing to stderr, a present optional tool passes).

## 2026-12-02 — MATAF4 4.2.8: write access tested by writing; symlinked DBDir

- **Problem:** on an HPC project directory (reached through a symlink) where the user can create files, the installer reported "DBDir ... is not writable for you". Bash's `[[ -w ]]` (glibc `eaccess`) judges from the mode bits alone when the real and effective group differ, ignoring the ACLs that grant project write access. `ensure_writable_directory` used the same test, so database downloads into such a directory would have been refused as well. A symlinked `DBDir` was also judged by its link path for the home-directory warning, and `chmod -R` does not descend into a symlinked directory named on its command line.
- **Fix:** new `directory_writable` creates and removes a probe file; `check_database_dir` and `ensure_writable_directory` use it. The home/MATAFILER4 warning compares the resolved target (`realpath`), which is also printed (`DBDir <link> (-> <target>)`). `share_database` and `get_gtdb.pl` use `chmod -RH`. `configPath.pl` collapses the `//` a `DBDir` ending in `/` produced in the printed paths.
- Tests: `t/installer_database_paths.t` (probe for writable and read-only directories, no probe file left; symlinked `DBDir` accepted and judged by its target; no `//`).

## 2026-12-02 — MATAF4 4.2.7: config entries checked against the merged environments

- **Audit** of every config entry after the 4.2.0 environment merge (dry-run solves of all definitions):
  - Every `env:` names an environment the installer defines (`MF4`, `MF4phylo`, `MF4checkm2`, `MF4gtdbtk`, `MF4semibin`, `MF4scgbinner`, `MF4genomeface`), apart from `env:MGSTK` (MG-STK's own environment and scripts under `MGSTKDir`, used by `strain_within_2.2.pl` and `buildTree5.pl -doTheta`; the MATAFILER4 installer does not create it). No entry names a merged environment (`MF4_R`, `MF4motus`, `MF4binners`).
  - Each tool is in the environment its entry activates; entries without `env:` are in `MF4`. MATAFILER's R scripts in `MF4checkm2` need only ape, dplyr, ggplot2, ggtree, phytools and rmarkdown, all installed.
  - **Problem found:** `buildTree5.pl` runs in `MF4phylo`, but some of its options call tools through entries without `env:`, which only `MF4` had: `-MSAprogram 1` (Clustal Omega), `-calcDistMat 1` (vsearch, DIAMOND), `-genoInD` (pprodigal, hmmsearch); `-MSAprogram 0` (MSAprobs) was installed nowhere. The defaults (`-MSAprogram 2`/`4`, no distance matrix) were not affected.
  - Not installed by design (optional or retired features, entries kept for sites that install them): TreeShrink, HyPhy, MACSE, ZORRO, GUIDANCE2, Gubbins, ClonalFrameML, CheckM 1, MetaDecoder, whokaryote, MUMmer, BLAT, Kaiju, Kraken 1, Ray, SEECER, BESST, TaxaTarget.
- **Fix:** `phylo.yml` adds clustalo, msaprobs, vsearch, diamond, pprodigal and hmmer (dry-run solve: 189 packages, 0.38 GB download instead of 0.36 GB). `MF4phylo` is rebuilt on the next installer run.
- Docs: `docs/install.md` (MF4phylo).
- Tests: `t/config_integrity.t` checks that every `env:` in the configuration names an environment of `helpers/install/*.yml` (or MG-STK's).

## 2026-12-02 — MATAF4 4.2.6: the installer needs a proper DBDir

- **Problem:** the installer ran whatever `DBDir` said. The template's `$MF4DIR/data/DBs/` puts about 200 GB of databases into the MATAFILER4 directory, usually in a small home directory, and a missing, relative or misspelt `DBDir` only showed up when a download or a run failed.
- **Installer:** before anything is built, `DBDir` from `config.txt` (read like the pipeline does, `$VAR`s expanded) must be set, absolute and an existing directory; otherwise the installer stops and says how to fix it (for a missing directory: set `DBDir` or `mkdir -p` it). It warns when `DBDir` is not writable for the user (databases already there are used, missing ones cannot be downloaded) and when it lies in the home or MATAFILER4 directory. A newly created `config.txt` points the user to `DBDir` first.
- `MATAF4.pl -checkInstall` warns about a `DBDir` that is not an existing directory.
- Docs: `docs/install.md` (Basic installation: choosing `DBDir`).
- Tests: `t/installer_database_paths.t` (unset, relative, missing and unset-variable `DBDir` stop the installer; an existing one is accepted; a warning for one in the MATAFILER4 directory).

## 2026-12-01 — MATAF4 4.2.5: database folders named by database version; mOTUs versioned

- **Problem:** 4.2.4 named the CheckM2 and GTDB-Tk folders after the tool version line as well (`CM2/v1.1_db3`, `gtdb/v2.4_r226`). The mOTUs database stayed unversioned (`[DBDir]/mOTUs/db_mOTU`), although mOTUs 4.0 and 4.1 use different databases.
- **Folders are named by database version only**, one copy for every tool version that can use it: `CM2/db_v3/`, `CM2/db_v2/`, `gtdb/r226/`, `gtdb/r232/`, `mOTUs/db_v4.1/`, `mOTUs/db_v4.0/`. The 4.2.4 names were not used by a released installer run and are not adopted.
- **mOTUs in `dbVersions.pl`:** 4.1.0 downloads database 4.1 and still reads 4.0; 4.0.x uses 4.0 (mOTUs releases and the 4.1 source: `downloadMGDB -db DIR` writes `DIR/db_mOTU/`, the version is in `db_mOTU/mOTUsv<version>.db`). mOTUs 3.x is not in the table, as its database versions are not documented.
- **Defaults:** `motus2_DB` `[DBDir]/mOTUs/db_v4.1`, `checkm2DB` `[DBDir]/CM2/db_v3/CheckM2_database/uniref100.KO.1.dmnd`, `GTDBtk_DB` `[DBDir]/MarkerG/GTDB_r226_MGTK/gtdb/r226`.
- **Installer (mOTUs):** the database version follows the installed mOTUs; a complete database is recognised by `db_mOTU.downloaded` (or an older version file); an earlier `[DBDir]/mOTUs/db_mOTU` of the right version is linked as `db_v4.1/db_mOTU`; no download into a folder of another version, and no `downloadMGDB -f` over a linked database (it would delete the shared original). `-checkInstall` reports mOTUs too.
- Docs: `docs/install.md`, `docs/profiling_tutorial.md`, config comments.
- Tests: `t/db_versions.t` (mOTUs table, version file, adoption, default), `t/installer_database_paths.t`, `t/get_gtdb.t`, `t/decisions_2026_09_25.t`.

## 2026-12-01 — MATAF4 4.2.4: versioned CheckM2/GTDB-Tk database folders, shareable DBDir

- **Problem:** CheckM2 and GTDB-Tk need a database that matches their version, which the major version does not tell: CheckM2 1.0.x uses DIAMOND database v2, 1.1.0 and later v3 (not usable by 1.0.x); GTDB-Tk 2.4.1-2.6.1 use GTDB R226 (or R220), 2.7 and later R232. Both databases sat in unversioned places (`[DBDir]/CM2/CheckM2_database/`, `gtdb/release226/`), so a tool update replaced or silently mismatched the database, and installations of different versions could not share one `DBDir`. The GTDB-Tk table lived only in `get_gtdb.pl`; nothing compared the installed tools with their databases.
- **Where the tools keep their databases** (checked): CheckM2 downloads to `~/databases` unless given `--path` and records the location in its install directory (`diamond_path.json`); MATAFILER passes `checkm2DB` as `CHECKM2DB`/`--database_path`. GTDB-Tk reads `GTDBTK_DATA_PATH` (its `download-db.sh` fills `$CONDA_PREFIX/share/gtdbtk-<version>/db` unless given `-d`); MATAFILER exports `GTDBtk_DB` as `GTDBTK_DATA_PATH`. The release of GTDB-Tk data is in `metadata/metadata.txt` (`VERSION_DATA=r226`).
- **New `helpers/install/dbVersions.pl`:** the table of tool versions and databases (sources in the file), and the folder of each database, `v<major.minor of the first tool version>_<database>`: `CM2/v1.1_db3/`, `CM2/v1.0_db2/`, `gtdb/v2.4_r226/`, `gtdb/v2.7_r232/`. Commands `table`, `folder`, `check` (exit 0 fits, 1 for other versions, 2 undetermined) and `adopt`. `get_gtdb.pl` and `-checkInstall` load it.
- **Defaults:** `checkm2DB` is `[DBDir]/CM2/v1.1_db3/CheckM2_database/uniref100.KO.1.dmnd`, `GTDBtk_DB` `[DBDir]/MarkerG/GTDB_r226_MGTK/gtdb/v2.4_r226`. `t/db_versions.t` checks that they are the folders of the versions `checkm2.yml` and `GTDBTK.yml` pin.
- **Shared DBDir** (several installations, e.g. of all users on an HPC file system, with `DBDir` in each `config.txt` pointing at one directory):
  - Databases already present are used (MetaPhlAn index, mOTUs, Hostile, CheckM2), also when their version marker belongs to another user; a marker that cannot be written no longer stops the installer.
  - What the installer and `get_gtdb.pl` download is made readable for everyone (`chmod -R a+rX`).
  - A database of an earlier installation in the unversioned place is linked under its versioned name when it is the right version, never moved, as other installations may still use the old path.
- **Checks:** the installer compares `checkm2DB` and `GTDBtk_DB` with the installed CheckM2 and GTDB-Tk and does not download a CheckM2 database into a folder named for another version; it names the GTDB release and folder for `get_gtdb.pl`. `get_gtdb.pl` extracts GTDB-Tk data into the versioned folder and `configure` warns when the GTDB-Tk in `MF4gtdbtk` cannot use the release. `MATAF4.pl -checkInstall` reports both databases.
- Docs: `docs/install.md` (database versions and a shared database directory; GTDB-Tk folder), config comments.
- Tests: new `t/db_versions.t` (table, version detection, checks and exit codes, adoption by link, config defaults); `t/installer_database_paths.t` (GTDB-Tk location, version checks, markers in folders of other users, adoption); `t/get_gtdb.t` (versioned GTDB-Tk folder); `t/decisions_2026_09_25.t`.

## 2026-12-01 — MATAF4 4.2.3: databases go to the config.txt locations

- **Problem:** `installer.sh` downloaded the Hostile, CheckM2, MetaPhlAn and mOTUs databases to `$MF4DIR/data/DBs` (and created that directory) whatever `config.txt` said: a site that moved `DBDir` or a single database key to larger storage still got the databases in the MATAFILER4 directory, often in a small home directory, and the pipeline then looked elsewhere. The MetaPhlAn index name was repeated in the installer. `MATAF4.pl` ran mOTUs without `-db` when `motus2_DB` was empty, so mOTUs used, or installed, a database inside its environment.
- **Installer:**
  - Reads the locations from `config.txt` through the new `helpers/install/configPath.pl` (`getProgPaths`, so the site config wins over `Mods/config_DBs.txt` and `[DBDir]`/`$MF4DIR` are expanded as in the pipeline): `hostileDB`, `checkm2DB` (downloaded to the directory that holds `CheckM2_database/`), `metPhl2_db` (MetaPhlAn `--db_dir` and `--index`), `motus2_DB`. It prints them, and stops before building any environment if `config.txt` cannot be read.
  - A key set to nothing skips that download with a warning. A `checkm2DB` outside a `CheckM2_database/` directory is used if present, but not downloaded; a CheckM2 download that does not produce the configured file is reported.
  - The CheckM2 version marker sits next to the configured `.dmnd` (unchanged for the default layout).
- **MATAF4.pl:** MetaPhlAn and mOTUs always get the configured database; an unset `metPhl2_db` or `motus2_DB` stops the run with a message instead of falling back to the environment.
- Docs: `docs/install.md` (table of database keys and download commands; manual commands with explicit database directories), `docs/profiling_tutorial.md`, config comments.
- Tests: new `t/installer_database_paths.t` (config values follow `DBDir` and site overrides, `$MF4DIR` before `~/.bashrc` is read, empty keys, MetaPhlAn/CheckM2 download directories, unreadable config); `t/decisions_2026_09_25.t` no longer matches the installer's source text for the CheckM2 directory.

## 2026-12-01 — MATAF4 4.2.2: smaller installation (CPU builds, GenomeFace on request, cache trimmed per environment)

- **Problem:** the 4.2.0 environments filled a home directory with 65 GB available. On a node with a GPU driver, micromamba picks the CUDA builds of PyTorch (`MF4semibin`, 4.1 GB download) and TensorFlow (`MF4checkm2`, 3.7 GB), with cuDNN, cuBLAS, NCCL and the other CUDA 12 libraries. `MF4scgbinner` pip-installed the CUDA 11.8 wheels of PyTorch, torchvision and torchaudio (7.2 GB installed). `MF4genomeface` (8.8 GB: the GenomeFace package itself is 2.8 GB, plus CUDA 11.7, cuDNN, TensorFlow and RAPIDS) was always installed. The package cache kept every tarball and the packages of rebuilt environments until the end of `--clean`, which a full disk never reached. Only GenomeFace runs on a GPU (`runBinners.pl`); MATAFILER runs SemiBin2, CheckM2 and SCGBinner on CPU nodes.
- **Environments:**
  - `SemiBin.yml` pins `pytorch=*=cpu*`, `checkm2.yml` pins `tensorflow-base=*=cpu*`. Dry-run solves with a GPU present (`CONDA_OVERRIDE_CUDA=12`): `MF4semibin` 4.13 → 0.46 GB download, `MF4checkm2` 3.66 → 1.31 GB.
  - `SCGBinner.yml` installs only `torch==2.0.0` from the CPU wheel index. SCGBinner imports no torchvision or torchaudio. Built in WSL: 1.5 GB instead of 7.2 GB, `torch 2.0.0+cpu`.
  - Existing environments are rebuilt on the next installer run, as their definitions changed.
- **Installer:**
  - New option `--with-genomeface`: `MF4genomeface` is installed or updated only with it. Without it, an existing `MF4genomeface` is left as it is (the installer prints how to remove it), and `--clean` keeps it.
  - After each environment (also after a failed one), `micromamba clean --packages --tarballs --trash` removes downloaded tarballs, unused packages and `*.mamba_trash` files; the index cache is kept. `--clean` still runs `micromamba clean --all --trash` at the end.
  - Checks that PyTorch is installed in `MF4scgbinner`.
- `MATAF4.pl -Binner 4` names `installer.sh --with-genomeface`.
- Docs: `docs/install.md` has a new section on disk space (package cache, CPU builds, GenomeFace, moving micromamba's root prefix, measuring with `du`); `docs/flag_reference.md` (`-Binner`, version).
- Tests: `t/installer_environments.t` checks that the cache is trimmed after each created, updated, rebuilt or failed environment without clearing the index cache, that GenomeFace is created only with `--with-genomeface` and an existing one is left alone, and that `--clean` keeps `MF4genomeface` unless `--with-genomeface` is given.

## 2026-11-29 — MATAF4 4.2.1: `installer.sh --clean`

- **Problem:** environments updated in place over many installer runs keep what later definitions dropped, plus `*.mamba_trash` files. micromamba's package cache keeps every package version ever downloaded. Environments of earlier installers stayed unless removed by hand: MG-TK's `MGTK*`, MATAFILER3's `MFF`, and `MF4binners`, `MF4motus` and `MF4_R`, merged in 4.2.0. `--remove-legacy-envs` did not know `MFF`, `MGTKmetaMDBG` or `MF4whokar`/`MF4metaMDBG`.
- **New option `--clean`:**
  - Removes the obsolete environments, as `--remove-legacy-envs` does.
  - Removes every environment the current definitions name (`name:` of `helpers/install/*.yml`) and creates them again.
  - When all are built, runs `micromamba clean --all --trash`: unused packages, tarballs, index cache and lock files from the package cache, and `*.mamba_trash` files from environments.
  - Databases, `config.txt` and `~/.bashrc` are kept. Leftover installer logs (`.install_*.log`) are removed.
- **Obsolete environments:**
  - Known names: `MGTK`, `MGTK_R`, `MGTKbinners`, `MGTKcheckm2`, `MGTKgtdbtk`, `MGTKmetaMDBG`, `MGTKphylo`, `MGTKsemibin`, `MGTKwhokar`, `MFF`, `MF4binners`, `MF4motus`, `MF4_R`, `MF4whokar`, `MF4metaMDBG`.
  - Old MG-TK installers also used generic names (`checkm2`, `motus`, `Rbase`, `comeBin`, `metaMDBG`). These are reported with a removal command, never removed.
  - Without `--clean` or `--remove-legacy-envs`, obsolete environments are still only reported.
- **Installer:** environments are listed once per check instead of once per name.
- Docs: `docs/install.md` has new sections on clean installation and obsolete environments, and recommends `--clean` for the first update from 4.1 or earlier. It also notes that rebuilt environments are missing while they are built, so the installer should run when no jobs are queued.
- Tests: `t/installer_environments.t` (stand-in `t/stubs/micromamba`) covers:
  - Obsolete environments are reported, or removed. Generic, unrelated and current environments are kept.
  - `--clean` removes exactly the defined environments and runs `micromamba clean --all --trash --yes`.
  - Every step stops when micromamba cannot list environments.
  - No current environment is on an obsolete list.
  - Checked in WSL: `micromamba env remove` deletes the whole prefix (pip-installed and stray files), also while the environment is active in another shell; the `clean` flags were run on an empty root.

## 2026-11-29 — MATAF4 4.2.0: fewer, leaner and updated micromamba environments

- **Problem:** the environments in `helpers/install/` had collected packages nothing calls, pins that forced old builds, and environments for single tools.
  - `MF4` installed GRIDSS, which `-SVcaller 2` never reaches ("not implemented"). It brought Java, R 4.6 with tidyverse and Bioconductor, RepeatMasker and X11 libraries, and pinned HTSlib, samtools and bcftools to 1.23. trimmomatic (Java; the pipeline uses sdm), CMake, make, vim and git were unused too.
  - `MF4binners` held only MetaBAT2 in practice: pilea is not called, and canopy runs from `bin/cc.bin`. `MF4motus` held only mOTUs. Each was a separate Python and library stack.
  - `MF4_R` was a second R installation next to the R that MetaPhlAn already installs in `MF4checkm2`. It also lacked `rmarkdown` and `tidyr`, which the `-writeStats` HTML report needs.
  - `MF4checkm2` held CheckM2 1.0.2 with Python 3.8, numpy 1.19 and TensorFlow 2.5; it took over 10 minutes to solve.
  - `GTDBTK.yml` pinned `gsl=2.6`, which forces fastANI 1.32 (zlib <1.3): a fresh `MF4gtdbtk` no longer solved.
  - `Rbase.yml`, `whokaryote.yml` and `reqPackages.R` were not used by the installer. The config pointed whokaryote and MetaDecoder at environments that never had them; their keys now name the bare command.
- **Merged environments:**
  - MetaBAT2 (`jgiDepth`, `metabat2`), canopy and mOTUs (`motus2`) are now in `MF4`, so their config keys have no `env:` prefix.
  - The R scripts (`filterMB2core`, `neighborTree`, `vizBtwPhylo_R`, `qcMakeHTMLReport`) run in `MF4checkm2`, which now also has `phytools`, `cowplot`, `ggtree` and `rmarkdown`.
  - `MF4phylo` stays separate: it does not solve together with `MF4`. `MF4scgbinner` stays separate: SCGBinner pins Python 3.9 and numpy 1.19.
  - Seven environments remain instead of ten. A dry-run solve of all definitions gives 1,406 packages (3.7 GB download) instead of 1,964 (4.9 GB, without the old GTDB-Tk definition, which no longer solves; GenomeFace not counted); `MF4` alone goes from 576 packages to 343, with mOTUs and MetaBAT2 included.
- **Updates:** Python 3.12 in every environment except SCGBinner's. Kraken2 2.17.2, strobealign 0.20.0, MMseqs2 20, flye 2.9.7, vsearch 2.32.0, delly 2.8.2 and SortMeRNA 8.0.2 in `MF4`. HTSlib, samtools and bcftools 1.24, which delly 2.8 and MetaBAT2 2.18 are built against. CheckM2 1.1.0 (new database), SemiBin 2.6.1, IQ-TREE 3.1.4, PhyML 3.3.20260528. SCGBinner 1.0.5 comes from its Bioconda package instead of a git pip install.
  - SortMeRNA 8 was run with MATAFILER's two command lines (`catchLSUSSU.pl`, `lotus_LCA_blast3.pl`), on its own index and on one built by 7.0.0: output identical to 7.0.0.
- **Kept on purpose:**
  - GTDB-Tk 2.6: 2.7 and later need the R232 reference package, and `get_gtdb.pl` installs R226.
  - MetaPhlAn 4.2.6: 4.3 (released 26 Nov 2026) needs the new `mpa_vJan26` database and changes the eukaryote output.
  - `sdm`, `lca`, `rtk2` and canopy from Bioconda stay in `MF4` (`rtk2` re-enabled), although the pipeline runs the copies in `bin/`.
  - Version limits: sdm 3.67, raxml-ng 2.0.4 and DIAMOND 2.2.9 need HTSlib 1.25 or a newer SQLite than delly, freebayes and Python 3.12 builds allow.
- **Installer:**
  - Reports `MF4binners`, `MF4motus` and `MF4_R` as obsolete, and removes them with `--remove-legacy-envs`.
  - Checks `motus`/`vsearch` in `MF4` and the R packages in `MF4checkm2`.
  - Rebuilds an environment when its `.yml` changed since it was built (checksum in `.mf4-definition.sha256` in the environment), instead of updating it in place: an in-place update never removes packages a definition dropped, so existing `MF4` installs would have kept GRIDSS, R and Java. Environments from older installers have no checksum and are rebuilt once; packages added to them by hand are not kept. The optional `MF4genomeface` (external channel) is still updated in place.
  - Reads the CheckM2, MetaPhlAn and mOTUs versions for its database markers from the `.yml` pins (`yml_pin`).
  - The old CheckM2 database fails CheckM2 1.1's checksum, so the installer downloads the new one to the same path.
- Tests: `t/installer_environments.t` runs the installer's environment functions against a micromamba stand-in (`t/stubs/micromamba`): create, update in place, rebuild after a definition change or without a checksum, in-place update of an optional environment, failed create, and `yml_pin`. All definitions solve with micromamba 2.9 (`--dry-run`). `MF4`, `MF4checkm2`, `MF4phylo`, `MF4gtdbtk` and `MF4semibin` were installed in WSL, and their tools were checked:
  - In `MF4`, eggNOG-mapper v3 and its compiled modules import, and yoke installs and runs.
  - In `MF4checkm2`, `neighborTree.R` and `MGSTree_visual.R` (ggtree 4.0.5) ran on test trees.

## 2026-11-24 — MATAF4 4.1.0: semantic versioning; BGZF compression throughout the pipeline (geneCat 0.72, buildTree5 5.94)

- **Versioning:** `MATAF4.pl` versions are now `MAJOR.MINOR.PATCH`, held as a string. 4.1.0 follows 4.49. The version is only printed (start banner, `-help`); no output, checkpoint or completion record stores or compares it.
- **Change:** every `.gz` the pipeline compresses itself is now BGZF, written by `bgzip` from htslib, instead of plain gzip from `gzip`/`pigz`/`IO::Compress::Gzip`.
  - BGZF is multi-member gzip, so every existing reader (`zcat`, `pigz -dc`, `gzipopen`, zlib-based tools) reads it unchanged.
  - It can be indexed (`bgzip -r`, `samtools faidx` on `.fa.gz`) for random access.
- **One way to compress**, in `Mods/IO_Tamoc_progs.pm`, all built on the `bgzip` config key:
  - `bgzfCmd`/`bgzfArgs`: `bgzip -@ <threads>` for streams and single files.
  - `bgzfFilesCmd`: several files or wildcards in place, replacing `pigz -f a b c`. Wildcards skip existing `.gz` files and non-files, as gzip/pigz do.
  - `bgzfTreeCmd`: replaces `pigz -r`.
  - `gzipwrite` now writes through `bgzip`.
  - A bare `bgzip` name is resolved to its absolute path when the command is generated, so jobs that activate another micromamba environment still find it.
- **Environments:** `htslib` (bgzip) is listed in `MF4` (1.23), `MF4phylo` (1.24, as bcftools) and `MF4gtdbtk`. The installer verifies `bgzip` in `MF4` and `MF4phylo`, and `-checkInstall` reports it. Rerun `helpers/install/installer.sh` to update existing environments.
- **Readers:** `IO::Uncompress::Gunzip` readers that lacked `MultiStream => 1` now set it (`Mods/WorkflowControl.pm` and tests), since without it they read only the first 64 KB block of a BGZF file.
- **Not converted:** files compressed by external tools themselves (`sdm` filtered reads, DIAMOND `--compress`, SortMeRNA, `rtk2`, R scripts) stay plain gzip.
- Tests: `t/bgzf_compression.t` runs the generated commands with a BGZF-writing test `bgzip` (`t/bin/bgzip`) and reads multi-block output back through every Perl reader path; `t/pigz_io.t`, `t/ena_sra_download.t` and the buildTree5/strain/miTag tests check BGZF output.
## 2026-11-23 — Per-MAG function tables for every MGS with yoke (MGS 0.56, geneCat 0.71)

- **Problem:** functional annotations existed only for the whole gene catalogue (`Anno/Func/`), not for the MAGs of an MGS. [yoke](https://github.com/falklab/yoke) makes such tables from `MAGvsGC.txt.gz`, but MATAFILER files break its input assumptions:
  - yoke reads MAGvsGC as a stream and starts a new MGS whenever the MGS column changes. The Perl `clusterMAGs` path writes MAGs in sample order, so the rows of an MGS are spread out, and each part would overwrite the table of the previous one.
  - yoke treats `?` (MAGs without MGS) as an MGS, and needs the column `other_Genes` (Perl path: `other_genes`).
  - An MGS whose MAGs all fail yoke's quality filter (completeness 0 or contamination 100) crashes yoke.
  - `*.geneAss` files hold all functions of a gene in one field (`K00001,K00002`); yoke took that as one function ID.
- **New stage in `MGS.pl`** (`-funcTables`, default all schemes; `-funcTablesModules`, default `BSB,GBM`): one job, `LOGandSUB/funcTablesMGS.sh`, runs `secScripts/MGS/funcTablesMGS.pl`. It prepares yoke's inputs (`Mods/FuncTables.pm`) and runs `yoke function_counts`, `module_score` (KEGG ortholog schemes) and `function_summarise` (when MAGvsGC has taxonomy). Outputs are in `Bin_<binner>/Annotation/FunctionTables/` (see outputs.md).
  - Schemes: diamond `KEGG` (KGM), `CZy`, `TCDB`, `ABRc`, `VFA`, `VFB`; eggNOG-mapper `emKO`, `emNOG`. A scheme runs once its annotation stage has finished (`checkpoints/10.func.stone` or `10.emap.stone`) and its database was annotated.
  - The stage starts after the strain kickoff, so waiting for the annotations never delays strains. geneCat passes both checkpoints (`-wait4funcStone` is new). When eggNOG-mapper does not finish within `-wait4stoneTimeout`, only its schemes are skipped.
  - The job is not waited for. Its checkpoint (`funcTables.stone`) records the schemes, the MAG report and the annotation checkpoints, so a re-annotation, a new MAG report or a newly finished stage rebuilds the tables. `-redo cluster` deletes them.
  - yoke's `module_score` calls `rtk module`; the job points that at `bin/rtk2`.
- **Checkpoints of MGS 0.54 and 0.55 stay valid in 0.56.** The rule that let 0.55 reuse 0.54 checkpoints is now a list of compatible releases, so this release does not rerun the MGS stages.
- **Installation:** `MF4.yml` adds yoke's dependencies from conda-forge. `installer.sh` pip-installs yoke (`YOKE_VERSION`) with `--no-deps`, outside `MF4.yml`, and only warns if that fails.
- Tests: `t/func_tables_mgs.t` (input preparation on both MAGvsGC layouts; driver end to end against a yoke stand-in, `t/bin/yoke`, that fails on the inputs yoke cannot read) and `t/mgs_function_tables_controller.t` (schemes, waiting, checkpoint reuse and invalidation of the MGS.pl stage).

## 2026-10-09 — eggNOG-mapper: reserved node-local space for eggnog.db (geneCat 0.69)

- **Problem:** in the rerun, all 21 chunks failed at once while copying `eggnog.db` (22.9 GB) to node-local scratch, with `No space left on device`. Each chunk job requests `--localscratch=ssd:500`.
  - The request evidently does not keep other jobs off the disk: 12-core jobs share nodes (e.g. a 512-core node), and their copies, about 480 GB for 21 jobs, filled it.
  - Shared node disks may also explain earlier KEGG DIAMOND jobs running out of space despite their 500 GB request.
- **The copy now reserves its space first** (`fallocate` with the database's size), then writes into it (`dd conv=notrunc`) and sets the original modification time (`touch -r`, for eggNOG-mapper's field-presence cache).
  - Jobs on one node cannot overcommit the disk between them.
  - A job that cannot reserve the space annotates from the shared data dir and logs `df` of its scratch. A worker timeout there is retried (0.68).
- Test in `t/genecat_recovery.t`: annotation from the shared data dir when `fallocate` fails.

## 2026-10-09 — eggNOG-mapper annotation from a node-local eggnog.db (geneCat 0.68)

- **Problem:** 21 of 24 eggNOG-mapper chunk jobs failed after their DIAMOND search, with `RuntimeError: Annotation worker timed out after 250s on a 125-seed sub-batch`.
  - eggNOG-mapper v3 annotates in a pool of worker processes. Each worker reads `eggnog.db` (SQLite, about 22 GB) at random.
  - eggNOG-mapper aborts the whole run when a worker takes longer than a fixed deadline, `max(120, 2 × --annot_batch_size)` seconds, for a sub-batch.
  - With the database on the shared network filesystem and 24 chunks × 12 workers reading it at once, sub-batches exceeded that deadline.
  - The supervisor did not retry these jobs. A retry would also have repeated the roughly 10-hour search.
- **Chunks now run eggNOG-mapper in two steps** (the upstream two-step workflow; same annotations, checked on the eggNOG-mapper selftest data):
  1. DIAMOND search (`--no_annot`). On success its seed orthologs are kept as `<chunk>.seeds`. A resubmitted chunk with this file skips the search.
  2. Annotation (`-m no_search --annotate_hits_table <chunk>.seeds`) from a node-local data dir. It holds a copy of `eggnog.db` and links to the other data files. This needs about 22 GB more of the 500 GB node-local scratch the job requests.
     - The copy keeps the database's modification time, and `EGGNOG_GO_OBO` names the shared `go-basic.obo`. eggNOG-mapper keys a field-presence cache it built itself on both, so the copy uses the shared data dir's cache instead of rebuilding it in every chunk (about 50 min on eggNOG 7).
- **Annotation worker timeouts are retried** with the same memory (`runJobGraph`/`jobGraphOutcome` option `transient`), up to `GENECAT_FUNC_ATTEMPTS` attempts.
- **Chunks that failed in the annotation keep their search.** When rerun, geneCat reuses the complete, sorted seed file that eggNOG-mapper wrote before annotating (`<chunk>.part.emapper.seed_orthologs.sorted`). Only the annotation of these chunks runs again.
- Tests in `t/genecat_recovery.t` (both steps, node-local copy, retry without search, reuse of seed files) and `t/job_graph.t` (transient errors).

## 2026-10-08 — Mapper audit: lower-priority fixes (MATAF4 4.49, geneCat 0.67)

- **Mapping statistics sum every bowtie2 run.** A paired library and its singletons are two runs; before, only the first summary was read. `ReadsPaired` counts pairs + single reads, and the overall rate is aligned mates over all mates.
- **`-DiaSearchTool mmseqs`** (new; default `diamond`): a working MMseqs2 read search.
  - Percent identity like DIAMOND's (`pident`; the old branch used the 0–1 `fident`).
  - The same search e-value as DIAMOND.
  - Mates interleaved on `stdin`; hit tables gzipped for the parser.
  - `-DiaSensitiveMode` gives `-s 5.7` instead of `-s 4`.
- **`-DiaPercID` accepts decimals**, like the parser and geneCat.
- **Read groups:** `PL:ELEMENT` for AVITI and `PL:LS454` for 454 (were `ILLUMINA`).
- **No thread oversubscription in mapping jobs.** samtools in the mapper's pipe (`view`, and `sort` in decoy/competitive mode) gets a quarter of the cores; steps after mapping keep all. The same applies to geneCat `-ntMatchGC`.
- **geneCat CD-HIT** (`-mmseqC 0`): `-M` is 90 % of the job's memory (was the job memory + 30 GB).
- **`-profileTaxaTarget` is deactivated:** a nonzero value stops MATAF4 at startup. TaxaTarget has been unmaintained since 2022, and its database (`obj.umiacs.umd.edu/taxatarget/data.zip`) returns 403. The job code, with the 4.48 fixes, stays in place.
- Tests in `t/audit_2026_10_08_decisions.t`.

## 2026-10-08 — Mapper audit: decisions (MATAF4 4.48, geneCat 0.66)

- Details: "Decided and implemented" in [`docs/audits/2026-10-08/mappers.md`](../docs/audits/2026-10-08/mappers.md).
- **`-profileKraken` runs Kraken2.** It was still calling Kraken 1, and every job failed on a standard install.
  - Each library is classified once at confidence 0. The new `krak2_count_tax.pl` recomputes the 0.01–0.3 threshold series exactly as kraken2 would, from the k-mer hits and the database's `taxo.k2d`. The count tables keep their format.
  - Memory: `hash.k2d` + 4 GB.
  - No raw per-read files in scratch.
  - Cohort matrices come from the new `mrgKrakTax.pl`.
- **Long reads in `-profileFunct`** are searched with DIAMOND `--long-reads` (range culling) and assigned per query range, so every gene on a read counts. Before, a 10 kb read counted only its best hit.
- **TaxaTarget.**
  - Read names are passed without `/1` and `/2`. kaiju and TaxaTarget's extractor disagreed on them, so samples ended in "No reads mapped".
  - Singletons get their own single-end run, instead of stopping the controller.
  - A sample without protist reads is a valid empty result, and a run without `Taxonomic_report.txt` fails.
  - The install is checked at startup.
  - Memory 6G.
- **Memory requests.** DIAMOND read jobs 16G (`-DiaMem`, was 7); mOTUs the index size + 6 GB, at least 16G (was 3G); geneCat KGM/NOG chunks 32G (was 160G).
- **geneCat FuncAssign runs DIAMOND `--mid-sensitive`.** The mode is recorded per database. Existing alignments are kept and recorded as `default-kept`; a changed mode realigns.
- **Mosaic loci:** minimap2 `-s 40` after `-x asm20`. Genes under ~400 bp and outgroups below 85 % identity could not align before (`prepare_mosaic_loci.pl` 0.18).
- **Mate hits in the parser** are ranked by combined bit score.
- Tests: `t/audit_2026_10_08_decisions.t`.

## 2026-10-08 — Mapper and search-tool options audit

- `MATAF4.pl` 4.47, `geneCat.pl` 0.65. Full report: [`docs/audits/2026-10-08/mappers.md`](../docs/audits/2026-10-08/mappers.md).
- **Secondary mapping with bwa, minimap2 or strobealign works.** These mappers got the comma-joined list of all references, so map2tar failed with several references and in competitive modes, including every long-read sample under the default `-mapper -1`. They now map each reference, the combined DB, or the decoy DB. Decoy mapping no longer silently skips these mappers.
- **bwa maps single-end reads.** Before, `-mapper 2` stopped the controller for any sample with singletons.
- **kma removed.** Its SAM output lacked the NM tags `bamFilter.pl` needs, so every alignment was dropped. `-mapper 4` stops MATAF4 at startup.
- **PacBio reads use minimap2 `-x map-hifi`** (was the CLR preset `map-pb`).
- **bowtie2 indexes** are accepted as `.bt2` or `.bt2l`. A large reference no longer exits 23 on every pass.
- **Read-based DIAMOND searches both mates of a pair in one run.**
  - DIAMOND has no paired mode, so the new `interleaveMates.pl` interleaves R1/R2 on stdin as `<read>/1`, `<read>/2`.
  - Pairs now count twice whatever the read names look like. SRA/ENA downloads used to count once. The hits of a pair keep DIAMOND's ranking, without a sort.
  - The search e-value follows `-DiaParseEvals` when above 1e-4, and frameshift mode drops `--min-orf`.
  - Existing searches are kept; rerun with `-reProfileFunct 1` to recount.
- **MetaPhlAn.**
  - Mates are mapped unpaired, so `--nreads` counts reads, not pairs. Paired samples had inflated abundances and too little UNCLASSIFIED.
  - The read total comes from bowtie2's own log (the `.etxt` is missing in bash mode).
  - The job requests the index size + 6 GB (was 3 GB).
- **Smaller fixes:**
  - geneCat marker-gene mmseqs clustering is sized to its own job.
  - `-ntMatchGC` keeps its `asm20` seeding (no prebuilt `.mmi`).
  - Scaffolding builds the bowtie2 index it uses.
  - lambda3 `mkindexn` gets at least 2 threads.
  - MetaPhlAn/GTDB-Tk version probes run in bash.
  - ABR mate detection only matches `/2`.
- `t/audit_2026_10_08_mappers.t` (44 tests); new mapping cases in `t/alignment_input.t`.

## 2026-10-08 — RiboFind audit

- `catchLSUSSU.pl` 0.7. Full report: [`docs/audits/2026-10-08/report.md`](../docs/audits/2026-10-08/report.md).
- **No more endless RiboFinder resubmission.** Pair-only samples extracted before 0.6 lacked the singleton read file that MATAF4 requires. `catchLSUSSU` called them complete, MATAF4 did not, and the SSU/LSU tables were never merged. `catchLSUSSU` now checks the same three files, and writes the empty container for a read role the input does not have, without a new SortMeRNA search.
- **The new extraction is assigned.** `lotus_LCA_blast3.pl` preferred plain `reads_*.fq` files, left by early versions that unpacked the reads in place, over the newly published `.gz`. A rerun marker also removes those plain files. Assignment now requires the extraction checkpoint, instead of checkpointing missing reads as an empty profile.
- **SSU/LSU tables hold exactly the samples of the map.** `riboSummary` checks every sample of all `-map` files, independent of `-from`/`-to`, wherever its `#OutPath` is. Samples that are ignored, empty or skipped are left out; all others must be profiled before anything is merged. `miTagTaxTable.pl` gets an explicit sample list (`<marker>.miTag.samples.tsv`) of the hierarchies in each sample's own folder, and the tables go beside the first map sample's output. A signature in `<marker>.miTag.sto` triggers a new merge whenever the map or a hierarchy changes. Before, the merge took whatever links were in the central folder of the last sample's output: tables were split across output folders, samples removed from the map stayed in, and lost links of closed samples dropped samples silently. The link folders are no longer written.
- **`-reRibosomeLCA` no longer stages and cleans the reads.** An assignment pending without extraction is submitted like Protal, right after the empty-sample check and without a read dependency. It reads only `<sample>/ribos/`.
- **LCA references.** A configured PR2 reference (`PR2dbFA`/`PR2tax`) is copied to `DB/LCADB/`; before, every LCA job died. The copy is checked by size (FASTA, LAMBDA index, taxonomy), so a truncated copy is redone, and tracked per output folder (a second `#OutPath` got no copy). A missing reference or taxonomy file stops MATAF4 at startup.
- **SortMeRNA 7.0.0** (the version MF4 installs, and the latest release): `catchLSUSSU`'s options, output names and paired handling were checked against the source and with real runs. Index directories built with 4.x still work, and the `smr_v4.3` databases are current. In `lotus_LCA_blast3.pl -simMode 3`, SortMeRNA's BLAST table is rewritten so that `LCA` reads the query length in column 11; with the e-value there, `-cover` accepted every hit.
- **`-riobsomalAssembly`** (no longer supported, but documented as stable) now stops MATAF4 at startup instead of failing every sample on every pass.
- `docs/profiling_tutorial.md`: the SortMeRNA keys `SSUdbFAsrt`/`LSUdbFAsrt` are required (the tutorial said they were unused); how to build a SortMeRNA index directory; what the merged tables contain.
- `t/audit_2026_10_08.t` (59 tests).

## 2026-10-08 — Supervised functional-annotation stages, OOM resubmission

- `geneCat.pl` 0.64.
- **Problem:** the `FuncAssign` and `FuncEMAP` controllers submitted all jobs with Slurm `afterok` dependencies and exited. Any chunk job that did not end `COMPLETED` (an OOM event, even after the job wrote its output) left the merge, matrix and stone jobs pending forever (`DependencyNeverSatisfied`). An eggNOG-mapper run then had all chunk annotations, but `CombineEMAP` never merged them.
- **Supervision:** the controllers (`func_GC.sh`, `emap_GC.sh`, now on the long queue) stay alive until every job of their stage has finished.
  - While the stage is built, `qsubSystem` records its jobs instead of submitting them (new `Mods/JobGraph.pm`, hook in `Mods/Subm.pm`). The controller then submits each job once its prerequisites have completed.
  - A job counts as done when it wrote its completion marker (`<script>.done`).
  - OOM-killed jobs (`OUT_OF_MEMORY`, signal 9) are resubmitted with 1.5× memory; jobs lost to node failures or preemption, with the same memory. At most `GENECAT_FUNC_ATTEMPTS` (3) attempts.
  - A job that fails for good stops only its dependents; the controller then exits with a report and removes the in-flight marker. The marker holds the controller's job ID while it runs.
- **Recovering a stage stuck from an earlier run:** rerun geneCat. The stale marker is removed, finished chunks are reused, and the stage continues from the merge. Cancel the stale pending jobs with `scancel`.
  - The in-flight check now follows a pending final job's dependencies (`squeue %E`) down the chain. Before, it only recognised a final job whose own reason was `DependencyNeverSatisfied`. Slurm gives that reason only to the direct dependents of a failed job; jobs further down show "Dependency". So a stuck eggNOG-mapper stage (`CleanEMAP` waiting on `EM.*`, waiting on `CombineEMAP`) looked alive, and geneCat never resubmitted it.
- **eggNOG-mapper chunk jobs use 12 cores** (was 6; also `emapper --cpu`). v3 annotates in parallel, unlike 2.x's single-core final step. The DIAMOND estimate (about 42 GB) fits the 55 GB jobs.
- **Functional matrices use 8 threads** (`rtk2 sumMat -t 8`, 8 cores per job; was 4). This applies to the diamond databases and the eggNOG-mapper tables. rtk2 uses the threads to read the gzipped gene matrix in parallel and to parse its rows. The separate KEGG-module job requests 1 core, since `rtk2 module` is single-threaded.
- `t/job_graph.t`: recording, prerequisite order, OOM retry with more memory, retry limit, blocking of dependents, outcome classification from `sacct`, and an end-to-end run through `qsubSystem` in local bash mode.

## 2026-10-07 — Smaller KEGG/eggNOG chunks for FuncAssign

- `geneCat.pl` 0.63.
- **New `-fastaSplitBigDB` (default 100M).** KEGG (`KGM`, `KGE`, `KGB`) and eggNOG (`NOG`) are aligned in 100M catalog chunks instead of 500M. These databases have their own split of the catalog; the other databases keep the shared `-fastaSplit` split, and the final FuncAssign job removes both.
- **Why:** the KGM DIAMOND jobs ran out of their 500 GB node-local scratch. DIAMOND's temporary files grow with the query chunk and the number of homologs per gene, and DIAMOND unlinks them after opening, so they are invisible in `du`. In a test with KEGG-like data, halving the chunk roughly halved the temporary space. Filters barely helped: `--id` saved nothing, `-k 5` saved about a third but can lose KO assignments, and `--min-score` overrides `-e`.
- An interrupted KGM run resumes on the new chunks: chunk outputs from the 500M split are older than the new chunks and are recomputed.
- `bigFuncDB` in `FuncTools.pm` defines these databases for both the chunk size and the 500 GB scratch request.

## 2026-10-07 — eggNOG-mapper v3 (eggNOG 7), DIAMOND 2.2.8, VFDB by default

- `geneCat.pl` 0.62.
- **eggNOG-mapper v3.0.0-beta6** replaces 2.1.12 in `MF4` (pip install from the GitHub release; not on Bioconda yet). It needs the **eggNOG 7 data** (~45 GB, `download_eggnog_data.py`); `eggNOGm_path_DB` now defaults to `[DBDir]/Funct/eggNOGmapper/v3.0/`.
  - Tested with Python 3.11 and DIAMOND 2.2.8: the v3 self-test data give the upstream reference annotations. The bundled reference files still use the pre-beta6 column layout; only `annotation_confidence` differs, as documented for beta6.
  - `FuncEMAP` drops `--dbmem` (removed in v3) and passes `--dmnd_block_size 4 --dmnd_index_chunks 2`. Without them, v3 sizes DIAMOND from the node's RAM (~76 GB peak on nodes with ≥ 96 GB), above the 55 GB jobs.
  - `eggNOG_split.sh` reads columns by header name and handles v3 and v2.1.x output. v3 values get the v2 table formats: EC without `ec:`, PFAM names without domain coordinates, pathways as `ko…`. **NOG** now holds the gene's COG from v3's `COG_category`; genes without one get their broadest eggNOG 7 OG (`name@taxid.cluster`). A merge of chunks from different versions is rejected.
  - `Anno/Func/emapper/.emapper.params` records the data directory. Changing `eggNOGm_path_DB` re-annotates the catalogue, and old chunk results are never mixed in. **Existing catalogues keep their eggNOG 5 annotations**; delete `checkpoints/10.emap.stone` and `Anno/Func/emapper/MF.emapper.annotations.gz` to re-annotate with v3.
  - `installer.sh` takes the eggNOG-mapper version from the `MF4.yml` pip line.
    - **Before the MF4 update:** it removes Bioconda's eggnog-mapper 2.x from an existing `MF4`. If pip has already replaced the files, micromamba logs that removal but keeps the record; the installer then drops the record itself.
    - **After the update:** it checks that the pinned version and its compiled modules import, and reinstalls otherwise. It creates the built-in data folder `site-packages/data`, which pip does not. Without it, 3.0.0-beta6's `download_eggnog_data.py` fails even with `--data_dir`, and a bare `emapper.py` crashes ([eggnogdb/eggnog-mapper#612](https://github.com/eggnogdb/eggnog-mapper/issues/612); upstream fix proposed in [#610](https://github.com/eggnogdb/eggnog-mapper/pull/610)).
    - It notes newer GitHub releases and prints how to download the eggNOG 7 data.
    - Tested with micromamba 2.9.0 on a fresh `MF4`, an `MF4` with 2.1.12, one updated outside the installer, and a re-run.
  - Why not 2.1.15: Bioconda pins 2.1.13–2.1.15 to DIAMOND < 2.1, because 2.1.x with newer DIAMOND was reported 10–20× slower with fewer hits ([bioconda-recipes#58351](https://github.com/bioconda/bioconda-recipes/issues/58351)). MF4 ran 2.1.12 with DIAMOND 2.2.4.
- **DIAMOND 2.2.8** (was 2.2.4). MATAFILER's DIAMOND commands give byte-identical results with both versions on synthetic data, including 2.2.8 reading databases built by 2.2.4: catalogue `blastp`, read `blastx` (default and `--sensitive`), phylo all-vs-all and `-f tab`.
- **VFDB by default.** `-functDB` defaults to `KGM,TCDB,CZy,ABRc,VFA,VFB`. Without the VFDB files the default skips `VFA`/`VFB` with a note; an explicit `-functDB` still requires every listed database. On existing catalogues the new default re-runs `FuncAssign`, but only VFA/VFB are aligned; the other databases' results are kept.

## 2026-10-07 — Protal 0.7.8: per-sample jobs, batches of local samples, strain MSAs from kept SAMs

- **Requires protal 0.7.8 or later** (`audit-fixes` build); the controller refuses an older `protal`. The MF4 environment still installs 0.6.0a from bioconda, so point the `protal` config key at a newer build until it is packaged.
- **Downloaded samples** (ENA/SRA) get a Protal job each, also in assembly groups, reading the downloaded files; the sample's scratch is removed after it, as for any other job. **Local samples** are aligned together in one batch map job per pass (new `-protalBatchSize` to split it), which loads protal's index once. A sample whose runs need joining or whose reads are bzip2/xz gets a job of its own (process substitution, no copy).
- Protal reads the source read files, not the staged copies: a sample waiting only for its Protal profile is no longer staged or SDM-cleaned again.
- All libraries of a sample are profiled (before: the first pair only, which dropped every further run of a downloaded sample), and single-end, PacBio and ONT reads are profiled with their read type (before: skipped). `-protalIgnoreErrors 0` now stops whenever primary reads would be left out.
- **SAMs are kept only with `-profileProtal 2`** (`<sample>/Tax/Protal/<sample>.sam.zst`); mode `1` keeps the profile and deletes the SAM. The profile logs are no longer kept.
- **`-profileProtal 2`** no longer runs one map over the cohort holding every sample's staged reads until it finished. It profiles per sample like mode `1`, keeps the SAMs, and then builds the strain MSAs from them: protal profiles them again without loading its index (`pseudoGC/protal/strains/<cohort_signature>/`, in a run over the complete cohort). Switching from mode `1` to `2` aligns the samples again for their SAMs.
- The merged table moved from `pseudoGC/protal_singular/` to `pseudoGC/protal/Protal.abundance.tsv`.
- A batch job keeps the samples protal finished when another of its samples fails, and fails so the rest are aligned again in a later pass.
- The sample signature records the new Protal contract, so existing samples are checked again once: in mode `2` they are aligned again to keep their SAM, and samples skipped for their read type are reconsidered.
- `t/protal_workflow.t` runs the generated per-sample, batch and strain jobs of both modes against a Perl stand-in for protal; `t/read_library.t` covers the new read selection (`protalReadInput`, replacing `singleShortReadPair`).

## 2026-09-29 — Gene-catalogue functional annotation and VFDB

- `geneCat.pl` 0.61.
- `eggNOG_split.sh` rewritten:
  - one tab-aware pass; reads `.gz` input; rejects truncated rows;
  - writes outputs atomically, leaving existing files untouched on failure;
  - KEGG pathway IDs are no longer merged (`ko00500ko01100`); NOG works for non-numeric gene IDs;
  - new `eggNOGmapper_KO` table.
- **Coverage rule.** A hit passes if ≥ `-FuncMinPercSbjCov` (0.5) of the reference protein **or** ≥ `-FuncMinPercQueryCov` (0.8, new) of the catalog protein is aligned. Diamond/foldseek catalog searches now output `qlen slen` (14 columns); read-based 12-column input is unchanged. Foldseek now gets the e-value cutoff. **Recompute existing annotations with `-mode FuncAssign -redoFunc 1`** to apply the rule.
- **KEGG.** eggNOG-mapper KOs now give `Anno/Func/emapper/EM.KOL0.txt` and KEGG modules (`Anno/Func/emapper/modules/`), next to the diamond KGM tables and modules.
- **Checkpoint.** `10.func.stone` records `functDB`, `functAligner` and the cutoffs, so changing them triggers a re-run. `FuncAssign` checks every database before submitting anything.
- **Robustness:**
  - catalogue-specific temp/split directories; one split shared by all databases and removed by the final job;
  - eggNOG-mapper merges an explicit chunk list; compressed annotations from an earlier run are reused;
  - atomic writes and `.<db>.matrix.done` markers;
  - node-local diamond/foldseek scratch;
  - submission options copied per job;
  - catalog splitting skipped when nothing runs;
  - duplicate `-eggNOGmap` argument removed.
- **VFDB.** New `-functDB` options `VFA` (set A) and `VFB` (set B); `VDB` stays as an alias for set B.
  - `secScripts/functions/prepVFDB.pl` builds `VF.tab`.
  - Outputs are `VF{A,B}L0-2.txt` (gene_VFID / virulence factor / VF category).
  - Stricter per-database cutoffs (`%funcDBcutoffs`).

## 2026-09-25 — Audit follow-up decisions

- **Paired unaligned BAM/SAM/CRAM input.** The layout of each alignment input is detected; sdm cleans paired files as true pairs (`-paired 2`, name-sorting first when the header is not `SO:queryname`), giving the usual `filtered.1/.2/.singl` files. Raw-read mapping and the raw FASTQ cache now keep every mate (mapped as unpaired reads) instead of none; `-uploadRawRds` stops for paired alignment input. See [mapping files](../docs/mapping_files.md#using-bam-files-as-primary-input).
- **Shared assemblies are never built from a subset of members.** A group rewrite reopens every member, and a group assembly waits one pass when members were closed as complete in the same pass.
- **Database defaults follow the installer:** `checkm2DB` is `[DBDir]/CM2/…`; `hostileDB` and `PtostT5_Weights` are under `[DBDir]`. Sites with their own settings are unaffected.
- **No more Python helpers in the workflow:** `get_ranks.py` (ete3) is replaced by `secScripts/phylo/taxid2ranks.pl`, which reads the lineages from the Kraken2 database that assigned the IDs; `helpers/install/get_gtdb.py` is replaced by `helpers/install/get_gtdb.pl`.
- MGS abundance checkpoints no longer rerun both jobs after a resume; `extrAllE100GC.pl` waits for its matrix jobs before geneCat's marker stone; `kmerPerGene.pl` skips cleanly without MATAF4 k-mers; `-perlClusterMAGs` uses `sample__bin` MAG ids.
- Removed five broken `refs/codex/…` checkpoint references (paths too long for Windows) that broke `git fetch` and automatic repacking.
- Details: [second-pass report, "Decisions applied"](../docs/audits/2026-09-25/report.md#decisions-applied-follow-up-25-september).

## 2026-09-25 — Pipeline audit, second pass

- Reviewed the 24 September fixes against their callers (no regression found) and re-audited the whole pipeline in eleven slices; see [the second-pass report](../docs/audits/2026-09-25/report.md) for every fix and the findings left open.
- Secondary reference mapping (map2tar/map2DB) works again end to end: gene prediction on the reference no longer wipes the `GlbMap/<name>/` output directory, the intermediate BAMs are named per reference so the sort/coverage step finds them, and `-mapRefSNP` finds the reference under `<name>.fa`.
- Read cleaning: singleton recovery no longer swallows the other libraries' or the support scope's singleton files (duplicated reads on a requeued job); porechop only runs for long-read samples.
- `-autoStatePlan`: the preflight no longer deletes finished mapping outputs when the CRAM was removed on purpose (`-mapSaveCRAM 0` with a binner), and it inspects hybrid preassembly packages where MATAF4 actually stores them.
- `splitFastas` only reuses a split that finished (stone with input and chunk sizes); the functional-annotation `.length` table is produced also for foldseek and pre-built DIAMOND databases; the between-MGS tree launcher keeps buildTree5's finished per-locus alignments across relaunches; GTDB taxonomy padding, `-FuncMinPerID` floats, the `-requireAllAssemblies 0` contract in `extrAllE100GC.pl`, profiler failure counters and the `/bin/sh` postprocess calls are fixed.
- The RiboFind SSU/LSU cohort merges are no longer resubmitted on every pass (the skip check now sees the gzipped tables); a binner assignment file is only reused together with `Binning.stone`; `strain_within.pl -submit 0` no longer deletes finished trees or the output directory under `-redo tree`/`-redo all`.
- New tests: `t/audit_2026_09_25.t` (23 checks); `t/workflow_plan.t` and `t/workflow_runner.t` updated for the package location.

## 2026-09-24 — Pipeline audit fixes

- Fixed about 50 defects found in a whole-pipeline audit; see [the audit report](../docs/audits/2026-09-24/report.md) for each one and for the findings left open.
- Notable: the shipped `config.old` template now matches the installer (`$MF4DIR`, env `MF4`); decoy/competitive secondary mapping no longer crashes (`alignPostTreat`, `deployMapDB.pl`); eggNOG-mapper category tables keep their annotations; geneCat no longer drops the last sample for some cohort sizes; `-reProfileFunct` re-aligns again; cohort merges count already-closed samples and are no longer blocked by counts from earlier `-loopTillComplete` passes; interrupted buildTree5 runs keep their finished per-locus alignments.
- `-loopTillComplete` now also rejects `-rewriteGenePred`, `-redoContigStats`, `-redo2ndmap`, `-reParseFunct`, `-redoKraken` and `-redoFails`, which delete outputs on every pass.
- New tests: `t/audit_2026_09_24.t`, and two checks in `t/workflow_control.t`.
- Actually removed the scripts retired on 2026-09-23 (they were still tracked and caused all `config_integrity.t`/`script_compile.t` failures), plus the other scripts whose configuration keys were dropped then. The full test suite now passes.

## 2026-09-23 — Gene-catalogue clustering requires shorter-gene coverage

- Updated `geneCat.pl` to 0.60. The default mmseqs2 clustering previously ran with `-c 0 --cov-mode 0`, so any two genes sharing a ≥100 nt block at ≥95% identity could be merged and their abundances summed. It now uses `--cov-mode 1 -c 0.9`: the shorter gene (the cluster member) must be ≥90% covered by its alignment to the representative. Fragments from fragmented assemblies still join the complete gene they belong to; genes that share only a local block (domains, IS-element flanks, fusion genes) stay separate. This matches the IGC-style criterion (95% identity, 90% coverage of the shorter gene) and the implicit behaviour of the CD-HIT back-end (`-G 1`).
- New option `-clusterCov FLOAT` (default `0.9`); `-clusterCov 0` restores the previous behaviour. The value is printed in the geneCat run header.
- Marker-gene clustering (`easy-cluster`, species-level cut-offs) now actually applies its intended 90% shorter-gene coverage; previously `min(aS, aL)` silently reduced it to 0.
- `--split-memory-limit` is never written as `0G` for very small `-mem` values.
- Existing catalogues are not rebuilt automatically; rerun the clustering step (`-continue 0`) to apply the new criterion.
- `t/genecat_cluster_coverage.t` checks the generated commands and, when mmseqs2 is installed, runs them on a synthetic fixture (fragment joins its gene, 97% variant joins, block-sharing gene stays separate).

## 2026-09-23 — Test-suite and repository clean-up

- Added `helpers/runTests.pl`, a Perl runner for the unit tests with filtering, parallel jobs, a summary of skipped/failed files and an optional per-file report. See [installation](../docs/install.md#running-the-unit-tests).
- Removed about 700 test assertions that only matched the source code text, and the test file that consisted solely of them (`t/protal_workflow.t`). Behavioural tests are unchanged.
- New behavioural tests: `math_utils.t`, `sequence_utils.t`, `table_readers.t`, `phylo_locus_helpers.t`, `config_integrity.t` (every configured repository path exists and every `getProgPaths` key resolves), `script_compile.t` (every Perl script and module compiles) and `sdm_option_files.t` (shipped sdm option files keep full-length reads; the AVITI and MiSeq files are marked as a known issue for 150 bp reads).
- Test shims are Perl only: the Python fake `samtools`/mapper in `t/alignment_input.t` were rewritten in Perl, and the Python audit demonstrator `docs/audits/2026-09-11/reproduce.py` was retired (its cases are covered by `t/local_algorithm_regressions.t`).
- MSAfix-dependent tests (`post_alignment_locus_qc.t`, `build_tree5_taxon_aware_smoke.t`) now skip cleanly when `bin/MSAfix` is unavailable.
- Retired unreferenced, broken or legacy scripts (e.g. `buildTree4.pl`, `strain_within_3.pl`, the old SNP/vcf2cons chain, `annotateMGwSpecIs.pl`/`2.pl`, `parseBlastFunct.pl`, `secScripts/unused/`, `helpers/deprecated/`, `helpers/documentation_old/`), leftover `.rej` patch files and two unused bundled modules, together with their configuration keys.
- Small fixes found by the new tests: `reverse_complement_IUPAC` now complements K/M; `convertNT2AA` no longer warns on ambiguous codons; `writeFasta` writes records in sorted order (reproducible output) and honours its record limit exactly; `read_matrix` keeps the header when a gene subset is requested; `fixHDs4Phylo` now detects reserved characters (the check was an empty regex), also replaces parentheses and renames paired inputs identically; `read_paf_stream` returns hits per query in sorted target order.

## 2026-09-04 — Publish strain postprocessing results consistently

- Updated `strain_within_2.2.pl` to 0.50. Its aggregate-path checks now follow MG-STK's `<FMGdir>/Results/` contract, preventing a successful `combineResults.R` run from being misreported as missing `strainStats.tsv`.
- Network, treeWAS, and significant-phylogeny plot outputs now also live under `<FMGdir>/Results/`; per-MGS trees and durable statistic stores remain in their existing MGS directories.

## 2026-09-04 — Restore conservative strain-locus defaults

- Updated `buildTree5.pl` to 5.88 and `strain_within.pl` to 1.60. `-GeneLengthMin`/`-NTfiltPerGene` now default to `0.4`, and `-GeneLengthIncludeMin` inherits that value unless it is explicitly overridden.
- Taxon-aware locus selection now defaults off in both entry points. The ordinary path again applies the hard locus-prevalence filter, now at `-fracMaxGenes90pct 0.3` of the category-size Q90. Taxon-aware selection remains available with `-taxonAwareLocusSelection 1`.
- Heterogeneity-dependent information rewards and excess-variation penalties are restored by default inside the optional taxon-aware selector; `-taxonAwareHeterogeneityScoring 0` explicitly disables them.
- The default ambiguous/multigene-locus fraction allowed per sample is reduced from `0.25` to `0.10`; the independent three-bad-locus minimum is unchanged.
- The strain workflow retains its 5,000-informative-nucleotide absolute per-sample floor and now checks all coverage thresholds again on the final overlap-filtered concatenation, after locus QC. `phylo/final_alignment_sample_qc.tsv` records the exact locus and position counts and each disposition. Backbone placement and its separate 10 kb overlap requirement remain opt-in.
- MSAfix 2.16 now removes isolated, strongly divergent sequence records within a locus during the existing native post-alignment QC pass. This is on by default only for within-species trees and can be disabled with `-postAlignmentSequenceOutlierMask 0`; configured outgroup records are exempt. The conservative absolute-divergence, modified-Z, comparable-site, minimum-cohort, and 10%-maximum safeguards avoid treating supported subgroups as isolated errors. Decisions are recorded in `phylo/post_alignment_sequence_outliers.tsv`.


## 2026-09-02 — Strain-tree filter-bias corrections

- Added the buildTree5.pl 5.84 filter-correction set (retained in later versions). Ordinary taxon-aware concatenation no longer applies placementMinOverlap or another minimum-NT cutoff; placement-only options remain inactive unless backbone placement is enabled, and only an all-missing concatenated sequence is removed at that stage.
- Outgroups no longer contribute to ingroup Q90 baselines for per-locus length QC, whole-sample gene/NT coverage, taxon-aware target projection, final coverage eligibility, or strict-backbone coverage deferral. A sole-sample fallback preserves defined behavior when no ingroup exists.
- selection_attrition.tsv now derives final_samples from the concatenated alignment, reports concatenation_excluded_samples, and derives backbone_samples from the actual inference alignment/split.
- Added -taxonAwareHeterogeneityScoring 0|1, default 0. With the default, variable/parsimony-information credit and excess-variation penalties are both absent from locus ranking; 1 restores the historical heterogeneity-dependent terms while leaving their diagnostics available in either mode.
- Recovered-only lower-confidence observations remain present in the final alignment but no longer contribute to selector prevalence, occupancy, variable-site, or parsimony-informative-site metrics.

## 2026-08-23 — Unified Phase II job sizing and priority

- Updated `strain_within.pl` to 1.40. Phase II continues to use `ceil(sqrt(samples))`, with the existing four-core floor and `-maxCores` cap, for each ordinary BuildTree core request.
- The sample and usable-gene counts returned by the required per-MGS input-finalization call are reused directly; no additional sizing scan is introduced. Their product is an approximate workload signal for submission ordering and memory planning.
- Ordinary jobs are retained until preparation completes, then submitted by descending core request and descending sample-by-gene workload. EPA-only recovery retains its existing priority tier.
- Memory planning takes the larger of the existing measured-input estimate and `samples * usable_genes / 1024` MB before applying the existing inference-engine multiplier, `-phyloMemMulti`, and memory bounds.

## 2026-08-23 — Predetermined strain outgroups

- Updated `strain_within.pl` to 1.39. The Mosaic-aware R lookup now returns one authoritative outgroup per MGS, and the controller no longer falls through across tree neighbours when that selection lacks locus coverage.
- Outgroup demand viability is decided before candidate gene-map or reference-FASTA loading. A run in which every target is below `-outgroupCoreMinLoci` now exits reference preparation without opening those catalogues.
- Candidate gene mappings are restricted to approved COGs for viable selected outgroups before the per-MGS cap is applied. Alternative homolog copies remain confined to the predetermined outgroup.
- `buildTree5.pl` continues to receive the finalized outgroup overlay and performs no outgroup preselection.

## 2026-08-22 — OOM-aware and sample-guided strain resources

- Updated `strain_within.pl` to 1.38. Fresh and resumed Phase-I worker repair now use one retry routine backed by the shared Slurm accounting planner in `Mods/SlurmAccounting.pm`.
- An accounting-confirmed Phase-I OOM doubles only the affected worker's memory request on its next bounded retry, capped by `-treeOOMMaxMemGB`; unclassified and non-OOM failures retain their previous request.
- Strain-submitted BuildTree jobs now request node-local scratch at five times compressed input size with a 20 GiB floor, increased from four times with a 15 GiB floor.
- Full BuildTree core requests now reuse the exact submitted-sample count collected during input preparation: `ceil(sqrt(samples))`, retaining the four-core floor and `-maxCores` cap. EPA-only recovery remains single-threaded.

## 2026-08-19 — Post-QC recovery of partial strain loci

- Updated `buildTree5.pl` to 5.77 and `strain_within.pl` to 1.25. `-GeneLengthMin` remains the high-confidence per-sample locus gate used for candidate selection and backbone/placement eligibility; the new `-GeneLengthIncludeMin` (default `0.03`) recovers lower-coverage observations only after that QC gate.
- Recovered observations enter both the complete/backbone MSA and, when strict placement is explicitly enabled, the placement-query MSA. Final taxon-aware sample coverage metrics ignore recovered-only observations, while MSAfix masking and post-alignment occupancy/divergence QC evaluate the expanded alignments.
- Added per-MGS `phylo/gene_length_filter.samples.tsv`, run-wide `LOGandSUB/strainGeneLengthFilter.samples.tsv`, and separate selection-attrition totals for observations dropped by either threshold or recovered into MSA input.
- Backbone EPA placement remains disabled by default in both scripts and is enabled only with `-placeOnBackbone 1` (the historical `-strictBackbone` spelling is now a deprecated compatibility alias).

## 2026-08-06 — Legacy strain inference and placement eligibility

- Updated `buildTree5.pl` to 5.36 and `strain_within.pl` to 0.80. The historical IQ-TREE command is again the strain default; `-legacyMGTK 0` selects the standard modern command, while `-iqPathogen 1` selects pathogen mode and disables the default automatically.
- The relaxed 35%-of-Q90 backbone continues to maximise samples used for initial inference. A sample deferred for low coverage is now grafted only if it passes the existing `GenesPerSpecies` and relative-NT thresholds calculated from the final selected alignment, the configured NT/overlap floors, and an absolute minimum of two loci. This prevents single-locus re-additions.
- Added `phylo/taxon_aware_placement_eligibility.tsv`; `strict_backbone.samples.tsv` now records samples excluded from placement and their reason. The continuation fingerprint records the legacy-IQ-TREE choice.

## 2026-08-06 — Site-driven strain partition merging

- Updated `buildTree5.pl` to 5.35 and `strain_within.pl` to 0.79. Initial deterministic rate/GC partition count is now driven by effective called sites rather than retained locus count: `ceil(total effective sites / 30000)`, capped at eight bins by default.
- The splitter repeatedly refines the largest current bin at an effective-site-balanced boundary using the more heterogeneous local signal of post-alignment P90 divergence or GC fraction. Existing 20-locus and 20,000-effective-site minimums still merge weak bins into their nearest rate/GC neighbour.
- Added `-rateMergeTargetSites INT` (default `30000`) to both `buildTree5.pl` and `strain_within.pl`; it is recorded in the continuation-policy fingerprint.

## 2026-08-05 — Deterministic strain partition merging

- Updated `buildTree5.pl` to 5.34 and `strain_within.pl` to 0.78. Strain trees now deterministically pool final nucleotide loci into bounded rate/GC partitions while retaining fixed `GTR+F+G2`; direct `buildTree5.pl` calls can opt in with `-rateMergePartitions 1`.
- Initial partition capacity scales to 4, 6, or 8 bins for up to 100, 250, or more loci. Bins below 20 loci or 20,000 effective called sites merge into their nearest normalized divergence/GC neighbour; taxon-rescue loci join the nearest robust bin.
- The rate proxy reuses post-alignment P90 consensus divergence, with taxon-aware variable-site fraction as a fallback. `phylo/rate_merged_partitions.tsv` audits all metrics, coordinates, and assignments, and the continuation fingerprint includes every merge setting.

## 2026-08-05 — Fast fixed strain-tree model

- Updated `buildTree5.pl` to 5.33. The strain preset again uses fixed `GTR+F+G2` by default because full `MFP+MERGE` model and partition selection is too expensive for hundreds of loci. `-AutoModel 1` remains available for an explicit diagnostic run.

## 2026-08-05 — Strain locus outlier QC and partition merging

- Updated `buildTree5.pl` to 5.32. Within-species MSAfix locus QC now uses a modified-Z cutoff of 5.0 (previously 8.0) for consensus-divergence outliers, rejecting anomalous loci while leaving sample retention unchanged.
- The strain preset now defaults to IQ-TREE AutoModel. Partitioned nucleotide trees use `MFP+MERGE`, allowing IQ-TREE to merge compatible locus partitions instead of estimating an unstable independent rate for every short locus. `-AutoModel 0` remains an explicit fixed-model opt-out.
- The continuation policy records the AutoModel choice, so a cached result inferred under a different tree-model policy is rebuilt rather than reused.

## 2026-08-05 — Taxon-aware strain locus selection

- Updated `buildTree5.pl` to 5.31 and kept the selector localized in the tree workflow rather than splitting MSA orchestration into another script.
- Keep IQ-TREE inference unrooted: `-outgroup` remains available for locus anchoring and downstream backbone/placed-tree rooting, but is no longer passed as IQ-TREE's cosmetic `-o` flag.
- Added taxon-aware locus selection and subsequently made `-taxonAwareLocusSelection 1` the default. Direct calls align a bounded 400-core/100-rescue set, carry 150 extra loci as QC backfill, and choose the final 500 loci after MSAfix from observed occupancy and parsimony-informative sites.
- Replaced relative species rejection in the taxon-aware path with an anchor rule: well-covered samples are backbone candidates, sparse samples remain placement candidates, and only samples lacking usable placement overlap are removed.
- Added candidate/final locus and sample TSV audits under the tree output directory, and fingerprinted selector settings in continuation policy state.
- Updated `strain_within.pl` to 0.77. Taxon-aware selection is enabled by default and its 80% core, 20% rescue, and 30% additional backfill hierarchy scales to the effective `maxGenes`/`presortGenes` budget. The other defaults remain gene-length fraction 0.3, per-species gene fraction 0.05, and relative informative-NT fraction 0.02.

## 2026-08-04 — MATAFILER4 4.38 orchestration consolidation

- Route normal, SDM-warning, and empty/too-small completion through one sentinel-publication path with shared metagStats and input-size data.
- Reuse one parsed scheduler queue snapshot for live counts, sample locks, and immediate dependency waits; share bounded Slurm accounting batches between dependency reconciliation and failure summaries.
- Generate primary and supplementary SNP products from one scope model covering validation, region planning, pileup, concatenation, normalization, vcf2fna inputs, and completion stones.
- Centralize BuildTree alignment recovery and per-engine checkpoint state so completion tests and execution decisions cannot diverge.
- Remove the obsolete pending-only scheduler counter and unused SNP locals, and regenerate structural regression assertions for the consolidated paths.
- Limit SortMeRNA reference, optional-index, and downstream ribosomal-database preflight validation to path existence, leaving access validation to the tools on the allocated node.
- Build RiboFinder SortMeRNA commands with per-invocation work directories and place Boolean flags before value-bearing options, avoiding ambiguous trailing-flag parsing and shared default work state.

## 2026-08-04 — MATAFILER4 4.37 empty-state recovery

- Revalidate a cached `SMPL.empty` marker against the current map-resolved primary and supplementary input sizes before it can suppress requested work.
- Reopen a stored empty/too-small completion sentinel when its current input size no longer qualifies for that terminal outcome, even when the sentinel recorded the same nonempty size.
- Reject internally contradictory empty-sample classification instead of silently closing a valid sample.
- Accept `-profileMetaphlan3` as a compatibility alias for `-profileMetaphlan`.

## 2026-08-04 — IQ-TREE completion and strain-tip recovery

- Updated `buildTree5.pl` from 5.25 to 5.27.
- Retained IQ-TREE's standard identical-sequence handling without `-keep-ident`, while requiring exact alignment/tree taxon parity before accepting the inferred backbone as complete.
- Rejected partial tree files whose logs lack the IQ-TREE completion marker or end in an error. Numerical-underflow failures now restart once with the safe likelihood kernel; large strain alignments use that kernel pre-emptively.
- Removed completed-run IQ-TREE transients, including `.uniqueseq.phy`, checkpoints, distance matrices, and variable-site intermediates.
- Relaxed strict-backbone filtering from 70% to 35% of Q90 called-site coverage. A locus-QC placement flag alone no longer removes a well-covered sample after the affected loci have already been masked.
- Published the approximate nearest-backbone grafted tree as the default `IQtree_allsites.treefile` and retained the ML inference as `IQtree_allsites.backbone.treefile`; the grafts do not alter or improve the ML backbone topology.

## 2026-07-22 — MGS and strain workflow hardening

This release hardens the Perl orchestration around species clustering, taxonomic abundance estimation, and between- and within-species phylogeny construction. The `clusterMAGs` C++ clustering algorithm itself was not reviewed in this pass.

### Version updates

- `secScripts/MGS.pl`: 0.34 → 0.35
- `secScripts/MGS/clusterMAGs.pl`: 0.21 → 0.22
- `secScripts/MGS/strain_within.pl`: 0.38 → 0.39
- `secScripts/MGS/strain_within_2.2.pl`: 0.31 → 0.32
- Earlier changes in this review already raised `buildTree5.pl` to 5.08, `annotateMGwSpecIs2.pl` to 0.14, and `resortMGSgenes4importance.pl` to 0.15.

Scripts without an established runtime version variable retain that convention and now carry a dated source comment describing their changes.

### Changed and fixed

- Restored GTDB markers as the documented default and consistently propagated marker choice, core count, quality-checker mode, and catalog identity.
- Added checkpoint manifests with workflow parameters and input size/mtime fingerprints. Changed inputs now invalidate stale clustering and phylogeny products.
- Hardened empty, singleton, and sparse MGS outcomes, weighted resumes, representative-bin extraction, resource requests, and downstream output validation.
- Made the `clusterMAGs.pl` wrapper validate inputs, honour its fallback mapping input, create log paths safely, and clean temporary outputs using checked operations.
- Deduplicated marker-to-MGS links and excluded markers shared by multiple MGS from abundance and taxonomy correction, avoiding input-order-dependent assignment.
- Made taxonomy parsing reject malformed or duplicate records, retain zero-marker MGS in statistics, normalize empty ranks, merge bacterial and archaeal GTDB-Tk summaries under one header, and isolate each GTDB-Tk attempt.
- Made between-MGS phylogeny construction deterministic, skip sets with fewer than three marker-bearing taxa, and exclude ambiguous paralog cells instead of selecting an arbitrary first copy.
- Made within-MGS split jobs generation-aware, require exact worker-part completion, merge parts atomically, isolate logs, validate paired nucleotide/amino-acid consensus files, and protect output paths from unsafe deletion.
- Added safe in-place handling for compressed outgroup FASTA files, rejected ambiguous sidecars, validated tree outputs, and allowed the biologically valid three-tip minimum.
- Made downstream strain summaries header-safe and dry runs non-destructive, with dependency and output checks for network and treeWAS analyses.
- Restored partition-aware tree inference, activated per-locus overlap filtering with synchronized partitions, and required non-empty resume artifacts in `buildTree5.pl`.
- Fixed final-record subset FASTA parsing, representative-family EOF handling, deterministic gene ranking, and marker identifier trimming.

### Biological interpretation and follow-up

- Within-species trees represent one dominant haploid consensus per sample and do not resolve multiple coexisting strains in one sample.
- Recombination masking is not yet a default stage, so branches may reflect recombination as well as vertical ancestry.
- A between-MGS pseudo-tip can combine markers from different MAGs assigned to the same MGS; representative-genome or explicit locus-support policies should be evaluated.
- Arithmetic mean marker abundance remains sensitive to marker dropout and outliers. Median or trimmed estimators plus marker-support reporting would improve interpretation across uneven coverage.
- Fully side-effect-free MGS dry runs, workflow locking, and complete shell-argument quoting remain follow-up engineering work.

### Validation

- Focused regressions cover checkpoint invalidation, taxonomy merging, shared-marker exclusion, sparse phylogenies, split-generation recovery, compressed FASTA handling, and tree partition/overlap behaviour.
- At the end of the implementation pass, 349 focused assertions and syntax checks for 16 Perl scripts/modules passed.
