# Troubleshooting

Most problems have a simple cause. Find your symptom below. If it is not
listed, see [Getting help](#getting-help) at the end.

!!! tip "First, read the message"
    When something fails, the last lines in the terminal (or the log window,
    or the step's file in `logs/`) usually say what went wrong, for example
    a file that was not found. Start there.

## Installation and starting

`command not found: plantomicsgwas`
:   The environment is not switched on. Run `conda activate plantomicsgwas`
    and try again. You need to do this in every new terminal.

`pip: command not found`
:   Use the [installer script](installation.md#option-b-installer-script), which does not need pip.

A tool is reported as missing (e.g. `bcftools`, `plink2`, `vg`)
:   The external tools are not installed in the active environment. Run
    `plantomicsgwas-setup-env`, or check that you activated the right
    environment.

A warning about `plink` being "a different program"
:   Another program called `plink` (often PuTTY's, an SSH tool) is found before
    the real PLINK. Activate the `plantomicsgwas` environment, which puts the
    right PLINK first, or remove the other program from your `PATH`.

The graphical interface does not open
:   It needs a computer with a desktop. On a cluster or a remote server, use a
    [configuration file](guide/hpc.md) instead. On Windows, use WSL2 on
    Windows 11. See [Graphical interface](guide/gui.md).

## Input files

"No samples in common", or far fewer samples than expected
:   The sample names in the phenotype table do not match those in the genotype
    files. They must be **identical**: same spelling, same capital letters, no
    extra spaces. Compare the `IID` column of your table with the second column
    of the `.fam` file (or the sample names in the VCF header).

Results look strange, or a trait seems to have extreme values
:   Open `phenotype_used.tsv` in the output folder: it is the table the analysis
    actually used, with every missing value shown as `nan`. Missing values may be
    written as an empty cell, `NA` or `-9` ([details](guide/gwas.md#the-phenotype-table)).
    Also check for typing errors (a comma instead of a decimal point, units mixed up).

"Phenotype column not found" / "Trait not found"
:   The trait name in your command or configuration file must match the column
    header in the phenotype table exactly.

No genes listed for my loci
:   The chromosome names in the annotation do not match those in the genotypes,
    or the annotation is for another genome version. See
    [Loci and candidate genes](guide/loci-genes.md#common-questions).

A VCF from another pipeline is rejected
:   Check that it is compressed with `bgzip` (`.vcf.gz`, not `.zip` or plain
    `gzip`) and indexed. `plantomicsgwas vcf-prep` compresses, sorts and indexes
    a VCF for you.

## Running

The computer becomes very slow or a run stops with a memory error
:   Use fewer cores at the same time (`--threads`, or `compute: threads`), and
    for GWAS set `--gb-goal` to read the genotypes in smaller blocks. On a
    cluster, ask for more `memory`. Thinning markers (`--maf 0.05`, LD pruning)
    also reduces memory.

"No space left on device"
:   BAM files are large. Free space, or put the `output` folder on a larger
    disk (on clusters, the scratch space).

A configuration-file run stopped halfway
:   Fix the cause shown in `logs/`, set `resume: true` under `compute`, and run
    the same command again. Finished steps are skipped.

A cluster job ends at once
:   Usually the environment is not found inside the job: check `conda_env`, or
    use a `container`. Look at the scheduler's output file (for SLURM,
    `slurm-<jobid>.out`). See [HPC and Compute Engine](guide/hpc.md#common-questions).

A cluster job is stopped after the time limit
:   Increase `time` in the `hpc` section and submit again with `resume: true`.

## Results

λGC is far above 1, or thousands of markers are significant
:   Population structure is not corrected. Use `FaST-LMM` rather than a GLM,
    consider `--pcs 3`, and check the phenotype for outliers. See
    [Reading the results](guide/gwas.md#reading-the-results).

Nothing is significant
:   This is common with small panels or highly polygenic traits. Check the QQ
    plot and the number of samples used. See [GWAS](guide/gwas.md#common-questions).

Peaks disappear when a few accessions are removed
:   The signal was probably driven by a divergent group rather than the trait.
    See the grapevine example in the [Benchmark](benchmark.md#4-pangenome-case-study-grapevine).

Machine-learning GWAS gives no p-values, loci or QQ plot
:   This is expected: `RandomForest`, `XGBoost` and `Ridge` rank markers by
    importance and do not compute p-values.

Prediction accuracy is low
:   See [Genomic prediction](guide/prediction.md#common-questions).

## Getting help

If your problem is not listed:

1. Run the command again with `--debug`. This shows the full error details.
2. Note the PlantOmicsGWAS version (`pip show plantomicsgwas`) and the command
   or configuration file you used.
3. Open an issue on
   [GitHub](https://github.com/plantomicsgwas1-boop/PlantOmicsGwas_V1/issues)
   with this information and the last lines of the error. Please do not attach
   unpublished data; a few lines of each input file are usually enough.