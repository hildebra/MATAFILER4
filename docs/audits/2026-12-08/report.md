# Gene prediction and ContigStats audit — 8 December 2026

## Scope and method

This audit covered the steps between assembly and binning, which earlier audits only touched in passing:

1. gene prediction: `genePredictions` in `MATAF4.pl` (pprodigal job, completion check `boolGenePredOK`, `-rewriteGenePred`, secondary-reference gene prediction);
2. contig statistics: `runContigStats` and `contigStatsOutputsComplete` in `MATAF4.pl`, the worker `secScripts/assemblies/separateContigs.pl`, and its helpers `FMG_rwk.pl`, `calcGC.pl`, `calc.kmerfreq.pl`, `kmer_Ngenes.pl`;
3. the external GTDB marker extractor `extract_gtdb_mg.py` (pinned revision `0e944a7` in `gits/XGTDB/`), read from its public source.

Before this audit the gene prediction code had one test, which only matches source text (`t/audit_2026_09_25.t`). None of the findings below appear in the earlier reports.

Findings 2, 3, 4 and 7 were reproduced with `probe.pl` (in this folder). It runs the real `separateContigs.pl` and the real `genePredictions` and `contigStatsOutputsComplete` subs, with stand-in tools, under WSL (perl 5.38). Findings 1 and 5 come from reading the code. Neither prodigal, fetchMG, hmmsearch nor mreps was run, and the pipeline was not run on a cluster. **Nothing was changed.**

## Status

Findings 1-5 are fixed in MATAF4 4.2.21 (`doc/changelog.md`); 6 and 7 are open.

1. `extract_gtdb_mg.py` is replaced by `secScripts/assemblies/gtdbMarkers.pl` (Perl, one `hmmsearch --tblout` per marker HMM of the installed GTDB release). Tables made by the old script are extracted again on the next run.
2. Marker tables have stones (`FMG/FMG.sto`, `GTDBmg/marker_genes.sto`); an empty table with its stone is complete for worker and controller.
3. `separateContigs.pl` requires `mapping/done.sto` only for `a`.
4. `{ grep -v '#' || true; }` in the gene prediction job.
5. The assembly-level parts of `separateContigs.pl` run under an exclusive lock, `ContigStats/assemblyParts.lock` (the flock alternative above), so jobs of group members take turns and skip what is done.

`probe.pl` shows the behaviour before 4.2.21; `t/gtdb_markers.t` and `t/contig_stats_markers.t` test the fixes.

## Findings

| # | Severity | Where | Problem |
|---|---|---|---|
| 1 | high | `extract_gtdb_mg.py` (GTDB markers, ContigStats `G`) | Crashes on large assemblies; the documented workaround breaks the installer |
| 2 | high | `separateContigs.pl` vs `contigStatsOutputsComplete` | An assembly with no marker genes is resubmitted on every pass |
| 3 | medium | `separateContigs.pl:111` | `-mapReadsOntoAssembly 0` makes every ContigStats job fail |
| 4 | medium | `genePredictions` | An assembly in which prodigal finds no gene fails on every pass |
| 5 | medium | `runContigStats` callers | On reruns, several samples of an assembly group write the shared `ContigStats/` at once |
| 6 | low | `defaultContigSubs` | The microsatellite search runs by default, and nothing reads its output |
| 7 | low | `-predictEukGenes` | Documented as stable, but the controller dies with a bare `die` |

### 1. GTDB marker extraction crashes on large assemblies

The last sample of every assembly runs ContigStats with `G` (`MATAF4.pl:2348`), and ContigStats is incomplete until `ContigStats/GTDBmg/marker_genes_meta.tsv` is non-empty (`MATAF4.pl:6079`).

`extract_gtdb_mg.py` runs `hmmsearch` on each Pfam model and parses the text output with `HMMResultsIO._readUnitData`. That function calls itself once for each target protein with a hit. The script caps recursion with `sys.setrecursionlimit(2000)` at module level, so any Pfam family with more than about 2000 hits stops the script with `RecursionError`. For a large co-assembly that is the expected case, not a corner case. `docs/FAQ.md` ("Recursion error while running contig stats") confirms users hit it.

When it happens, the ContigStats job fails, binning (which waits on ContigStats) is cancelled, and the next pass repeats the failure.

The FAQ's advice is to edit `extract_gtdb_mg.py` and raise the limit. But the installer refuses a modified checkout: `helpers/install/installer.sh:662` dies with "contains local changes". So a user who follows the FAQ can no longer run the installer.

Fix options:

- (a) Have the installer apply a fixed patch after checkout, and accept exactly that patch in its clean-tree check.
- (b) Pin a fork whose parser is iterative.
- (c) Replace the Pfam step with `hmmsearch --tblout` parsing, which the TIGRFAM step of the same script already uses and which does not recurse.

Raising the limit alone is fragile, because very deep recursion can overflow the C stack.

### 2. An assembly without marker genes is resubmitted on every pass

If fetchMG finds none of its markers, `FMG_rwk.pl` writes an empty `FMGids.txt`. If `extract_gtdb_mg.py -l -m` finds no hit, it writes an empty `marker_genes_meta.tsv`: its header line is commented out.

- The worker skips both steps when the file exists (`separateContigs.pl:160` and `:180` use `-e`).
- The controller requires both files to be non-empty (`contigStatsOutputsComplete`, `MATAF4.pl:6078-6079`, via `fileGZs`). So does the cleanup check (`nonempty_any`, `MATAF4.pl:2878-2881`).

The probe shows the two disagreeing: the worker exits 0 with "already exists" for both files, while `contigStatsOutputsComplete(FG)` returns 0. As a result, ContigStats is resubmitted on every pass, does nothing, and exits successfully. The sample never completes and `-loopTillComplete` does not converge. The 4.2.15 guard against jobs that keep failing does not catch this, because the job does not fail.

Samples affected: blanks, negative controls, and host-dominated or low-biomass samples with small assemblies.

Fix: decide that an empty table is a valid result. Have the worker write a stone (e.g. `FMG/FMG.sto`, `GTDBmg/GTDBmg.sto`) after a successful run, and check the stone in the worker, `contigStatsOutputsComplete` and the cleanup requirements. For existing projects, a non-empty table without a stone should still count as complete.

### 3. `-mapReadsOntoAssembly 0` makes every ContigStats job fail

`separateContigs.pl:111` dies with "Mapping is not done yet" when `mapping/done.sto` is missing, whatever the `-subparts`. Without mapping, the controller still submits ContigStats with `asgFG` for the last sample of each assembly (`MATAF4.pl:2346-2357`). `contigStatsOutputsComplete` explicitly expects coverage only when mapping is on (`MATAF4.pl:6073`).

The probe runs the worker with `sgFG` and no `done.sto`: it exits 2 before the marker steps. So the fetchMG and GTDB markers that geneCat and MGS read are never produced, and the job fails on every pass.

Fix: require `done.sto` only when `-subparts` contains `a`.

### 4. Gene prediction fails when prodigal finds no gene

The job builds `genes.per.ctg` with `cut -f1 genes.gff | sort | uniq -c | grep -v '#' | awk …` (`MATAF4.pl:11934`). Job scripts run under `set -eo pipefail` (`Mods/Subm.pm:1042`). A GFF holding only prodigal's comment lines makes `grep -v` exit 1, so the job fails before anything is published, and the next pass submits it again.

The probe shows exit 1 with only `tmpCalls/` left, against exit 0 and four published files when there is one gene.

The code's empty-input branch (`MATAF4.pl:11927-11928`) shows that "no genes" was meant to be handled, but it does not cover this case:

- it fires only for a 0-byte assembly, which the assembly job never publishes (`test -s scaffolds.fasta.filt`, `MATAF4.pl:11158`);
- the 0-byte files it touches would fail `fileGZe` anyway.

Scaffolds shorter than 500 bp are dropped (`scaffoldMinSize`), so this needs a very small assembly. Low likelihood, but nothing recovers from it.

Fix:

- write `{ grep -v '#' || true; }`;
- end the job with a stone (e.g. `genePred/genePred.sto`), and have `boolGenePredOK` accept empty gene files when the stone exists.

### 5. Shared assembly-level ContigStats written by several jobs at once

Assembly-level outputs (`<assembly>/ContigStats/`: microsatellites, GC, FMG, GTDB markers) are computed inside per-sample ContigStats jobs. Each part is skipped at run time if its file already exists.

- **First pass:** safe. The other members' ContigStats commands are deferred behind the last member's job (`postSubmQsub(..., $contRun)`, `MATAF4.pl:2363`).
- **Later passes** (after the last member's job failed, for example from finding 1, or after `-redoContigStats` / `-rewriteGenePred`): each member's mapping is already done, so its job is submitted at once with only its own dependencies (`$submitContigNow`, `MATAF4.pl:2382`).
  - With the default subparts `as`, every member then runs `mreps` on the co-assembly into the same `microsat.txt`, using shell `>` redirection.
  - With `-getAssemblConsSNP 1` (needed for strains), every member asks for the full `asgFG` (`MATAF4.pl:2383`) and runs fetchMG, the GTDB extractor and the GC step in the same directories. fetchMG's clean-up, `rm -rf FMG/COG0* FMG/temp FMG/hmmResults genePred/*.cidx` (`separateContigs.pl:190`), deletes files that another member's fetchMG is still using.

Fix: compute the assembly-level parts (`gFGks`) only in the last member's job, and let the other members request only `a`. Alternatively, take a `flock` on `<assembly>/ContigStats/` around those parts.

### 6. The microsatellite search runs by default and nothing reads it

`defaultContigSubs` is `as` (`MATAF4.pl:12261`), so `s` runs `mreps` over the whole (co-)assembly for every sample whose `microsat.txt` is missing or empty. No script, R file, test or doc page reads `microsat.txt`, and `docs/outputs.md` does not list it. It is also not part of any completion check.

It costs CPU on every assembly and is where the race in finding 5 happens in a default run.

Fix: default `defaultContigSubs` to `a`, and keep `s` available on request.

### 7. `-predictEukGenes 1` crashes the controller

`docs/flag_reference.md:175` lists `-predictEukGenes` as stable. With the flag set:

- `boolGenePredOK` looks for `proteins.bac.shrtHD.faa` (`MATAF4.pl:1346`), so every sample's gene predictions look missing;
- the first `genePredictions` call reaches a bare `die;` (`MATAF4.pl:11903`). The probe shows "Died at … line 53" with no explanation.

Fix: reject a nonzero value at startup with a clear message, as was done for `-riobsomalAssembly`, and mark the flag deprecated in the flag reference.

## Minor points (not reproduced)

- Secondary-reference gene predictions are batched into `GenesPredBIG.sh` with 1 CPU and 1 GB (`MATAF4.pl:5769`), but the generated pprodigal command uses `-T 8`. They also use `-p meta`, although prodigal's single-genome mode suits a reference genome better.
- `genePredictions` has the prototype `($ $ $ $ $)` but takes seven arguments. This is harmless only because all calls come before the definition.
- `-redoContigStats` deletes the shared `<assembly>/ContigStats/` once for every member processed in the pass, including after earlier members' jobs were already submitted.

## Not covered

Pseudo-assembly (`createPsAssLongReads`), the k-mer options (`-kmerPerGene`, `kmerAssembly`) beyond reading their scripts, the internals of `bin/rdCover`, and whether `GeneStats.txt.gz` from support-read coverage (which overwrites the primary one) differs in content.
