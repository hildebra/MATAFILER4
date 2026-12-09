<!-- Documentation navigation -->
[Home](../README.md) | [Quick start](quickstart.md) | [Installation](install.md) | [Configuration](configuration.md) | [Mapping files](mapping_files.md) | [Workflows](common_workflows.md) | [Examples](examples.md) | [Profiling tutorial](profiling_tutorial.md) | [Strain-within guide](strainwithin.md) | [Outputs](outputs.md) | [Flag reference](flag_reference.md) | [FAQ](FAQ.md) | [Glossary](glossary.md)

---

# FAQ


## Troubleshooting decision tree

### The run did not submit

1. Check the `.mfc` stdout and stderr files.
2. Check `config.txt`, especially `MFLRDir`, `DBDir`, `globalTmpDir` and `nodeTmpDir`.
3. Run the exact command with `-submit 0`.
4. Check that the mapping file is tab-delimited and uses Linux line endings.

### Jobs submitted but failed

1. Inspect the relevant sample-level `LOGandSUB/` directory.
2. Read both `.otxt` and `.etxt` files.
3. Check whether failure is node-specific, memory-specific or path-specific.
4. If the local node temporary directory is not writable, exclude the affected node with `-excludeNodes` and inform the local cluster administrator.

### Jobs are stuck in dependency states

1. Inspect dependencies with `scontrol show job <jobid>` or the equivalent for your scheduler.
2. Remove jobs that can never run, if this matches local scheduler policy.
3. Rerun the same MATAFILER4 command after the queue is clean.
4. On Slurm, `-killDepNever 1` can be used to remove jobs in dependency-never-met states.

### Expected outputs are missing

1. Wait until all submitted jobs have finished or failed.
2. Rerun the same command; MATAFILER4 should continue missing steps.
3. Inspect `.sto` marker files only as debugging aids; do not create them manually.
4. Check [Outputs](outputs.md) for the expected file locations.

### A sample was skipped because no input reads were found

`-requireInput` defaults to `0`, allowing MATAFILER4 to continue when original reads have intentionally been removed after successful processing. For a new analysis, use `-requireInput 1` so a missing sample directory or a read-selection regular expression that matches no files aborts the run. Check the map's `#DirPath`, `Path`/`SmplPrefix`, and the relevant `-inputFQregex*` or `-inputBAMregex` option.

## FAQ

<details>
  <summary>Expand frequently asked questions section</summary>

This section lists a number of typically occurring problems that are usually not addressable by programming/bug fixing. Please look here first if an error you encountered is already listed.

#### .mfc files

- **Q**: What is a \*.mfc file?
**A**: mfc stands for 'MATAFILER4 control file', reflecting the pipeline's name. .mfc files are used to store the call to MATAFILER4, but could as well be named \*.sh or \*.something

#### Assembly too large??

- **Q**: I have an enormous assembly (e.g. several soils together) and suddenly all kind of things break.
**A**: Once your assembly has too many bp or entries, mappers and the sam format can reach it limits (usually defined by INT32). The first thing to try is to use bowtie2 (-mapper 1) as mapper and set the large mem flag (-mapperLargeRef 1). You can still run into trouble with the sam format not supporting that many different fasta entries. Here, you can try to reduce the number of actual entries in the fasta file, by increasing -assemblyScaffMinSize from the default 500, to e.g. 1000. That means that all contigs <1000bp would not be used in the mapping, gene catalog, binning etc.

#### Setting environmental variables

**Problem:** If you have issue to source or define variables from/inside of MFF micromamba environment.

**Solution:** Adding 2 files into your MFF micromamba environment will help you resolve the issue (contact your local MATAFILER4 administrator).

#### sbatch error: Batch job submission failed: Job dependency problem

**Problem:** Usually some jobs run but some jobs are hanging out in queue and never finish. In that case we can use `scontrol show job [ID]` to see which are the jobs and dependencies. 

**Solution:** If the dependencies are never fulfilled then we can delete all those jobs using `scancel`, after that rerun MATAFILER4. What MATAFILER4 does, is to pick up where it left off - the pipeline is designed in a way that it creates `stone` files for finished processes so the pipeline knows where to continue. Sometimes files are also still in scratch dir and not copied to final dir. You just need to re-run command.

You can also delete **all** jobs where the dependency failed, saving you a lot of time (command: `squeue -u $USER | grep 'dencyNev' | cut -f11 -d' ' | xargs  -t -i scancel {}`) or ask MATAFILER4 to do this in case the max number of jobs is reached via the flag `-killDepNever 1`.

#### local tempdir on node not writable

**Problem:** Sometimes you will encounter an error where a job starts for ~1 sec on a node and immediately aborts, the error log (.etxt) showing something about not being able to create/write to a local dir (e.g. `/node-local/tmp/12312421/MF4`). This is usually the local SSD space not being available (for various reasons not related to MATAFILER4). Such nodes act as kind of 'honeypots', accepting a lot of jobs and killing them immediately. This can seriously harm your performance in getting jobs done.

**Solution:**  Therefore it is important to a) let your local sysadmin know that the SSD is no longer available on said node (node name is always printed as first line in the MATAFILER4 .otxt logs for a job) and b) you can exclude this node from MATAFILER4 using the `-excludeNodes [nodename1,nodename2]` flag.

#### Recursion error while running contig stats

**Problem:** Before MATAFILER4 4.2.21, ContigStats of large assemblies failed with `RecursionError: maximum recursion depth exceeded in comparison`, raised by `extract_gtdb_mg.py`.

**Solution:** Update MATAFILER4 and rerun the installer. Since 4.2.21, `secScripts/assemblies/gtdbMarkers.pl` (Perl, part of MATAFILER4) extracts the GTDB marker genes instead, and the next run extracts them again for every assembly whose table was made by `extract_gtdb_mg.py`. A `gits/XGTDB/` checkout edited as this FAQ once advised no longer stops the installer; it can be deleted.

#### "GTDB marker genes (ContigStats G) need the GTDB marker HMMs"

**Problem:** `MATAF4.pl` stops at start with this message.

**Solution:** Run `perl $MF4DIR/helpers/install/gtdbMarkerHMMs.pl`. It writes the folder of config key `GTDBmarkerHMMs`: the marker models and the TIGRFAM/Pfam libraries they compete against. Since 4.2.25 this folder is needed even when the GTDB-Tk data (`GTDBtk_DB`) holds the marker models, because the competition libraries always come from it. When GTDB-Tk data is installed, the script builds the folder from the GTDB-Tk libraries without downloading. See [Configuration](configuration.md#gtdb-marker-hmms).

#### Unusually high quality values

**Problem:** Some samples show unusually high quality of over 80

**Solution:** Some sequencing systems omit detailed quality values over a certain threshold. In this case, the quality values given are among the highest possible (>80) and do not represent the actual quality of sequences. To solve this quality values have to be calculated manually.

#### GeneCat stops without producing MGS and no error messages appear

**Problem:** GeneCat.pl stops without error messages but no MGS are produced. Close examination shows missing genes among some bins, but these genes are present in the assembly.

**Solution:** This error can occur when previous GeneCat runs stop unexpectedly or fail due to previous issues with the assembly. In this case, files could be created but not completed. The MGS's are then not able to finish due to the expectation of some genes being present but the previous run had stopped before these could be written. It is best to make sure all assemblies are completed and then start a fresh GeneCat run.

#### Automatic installation with the installer script does not finish due to several dependency issues

**Problem:** Parts of the installer using micromamba do not finish due to dependency issues

**Solution:** This can be resolved stepwise. First, make sure the environment where the problem occurs is created with the right name in micromamba. Then install packages (or dependencies) that have issues manually with micromamba. Try conda_forge first, then bioconda for the -c parameter. Restart the installer and note down any further issues. When a problem occurs with a package that is already installed, it can help to remove it and then reinstall it manually. If manual installation does not resolve conflicts, remove version numbers from the yml file of problematic packages and start this process again. It is important to note this somehow, in order to troubleshoot later on if any incompatible version of a package was installed this way.

#### I want to get MAGs of a specific MGS?

**Problem:** I want to extract all MAGs from a MATAFILER4 output that are of a particular MGS (metagenomic species). 

**Solution:** We have an associated repository named [MAGRec-TK](https://github.com/huminfo8/magrec-tk/tree/main) which you can install and run on the MATAFILER4 output. 

#### Unrecognised CONDcmd (or other similar error during installation)

**Problem:** On startup there are errors, originating in the MATAFILER4 config file (for example, CONDcmd not recognised). 

**Solution:** MATAFILER4 map and config files are very strictly tab delimited. The whitespace delimiting fields (in the mapping file, or the MATAFILER4 config file) must be a tab, any other kind of whitespace character will cause an error. In vim you can view whitespace using the command `:set list`, and tab appears as "^I".

</details>
