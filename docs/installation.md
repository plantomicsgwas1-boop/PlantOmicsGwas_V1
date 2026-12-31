# Installation

!!! tip "Read this first"
    There are **four ways** to install PlantOmicsGWAS. They are **alternatives,
    not steps**: choose **one** and skip the others. All four give you the same
    tool with the same results.

## Which one should I choose?

Answer the questions in order and stop at the first "yes".

| Question | If yes, use |
|---|---|
| Is this your first time, on your own computer or a lab server? | **[Option A: Standard install](#option-a-standard-install-recommended)** (recommended) |
| Are you on a university cluster (HPC) and want everything installed with one command? | **[Option B: Installer script](#option-b-installer-script)** |
| Does your cluster ask you to run software in containers (Apptainer/Singularity), or do you need to repeat an analysis exactly years later? | **[Option D: Container](#option-d-container)** |
| Do you already use conda and prefer to manage environments yourself? | **[Option C: Conda environment file](#option-c-conda-environment-file)** |

If you are not sure, use **Option A**.

!!! info "Which computers are supported?"
    PlantOmicsGWAS runs on **Linux**: a Linux computer, a lab server or a
    university cluster. On a Windows computer, install
    [WSL2](https://learn.microsoft.com/windows/wsl/install) first (it gives you
    Linux inside Windows), then follow Option A inside it. macOS is not
    supported.

## A few words you will meet

You do not need to be a programmer to install the tool, but these terms appear below.

Terminal
:   The window where you type commands. Every command on this page is typed
    there and run by pressing Enter.

conda / mamba
:   A free program that installs scientific software and keeps it in one
    place. You do not need to install it yourself: Options A and B do it for you.

Environment
:   A separate folder where conda keeps PlantOmicsGWAS and its tools, so they
    do not clash with other software on the computer. You "switch it on" with
    `conda activate plantomicsgwas` each time you open a new terminal.

External tools
:   Well-known programs that PlantOmicsGWAS runs for you, such as samtools,
    bcftools, PLINK and vg (full list [below](#what-gets-installed)). Every
    option installs them for you.

Container
:   A single file that holds the tool and everything it needs, ready to run.
    Nothing is installed on the computer itself.

HPC / cluster
:   A shared university computer that runs large jobs through a queue
    (SLURM, PBS or LSF). You usually have no administrator rights there, and
    none of the options below need them.

---

## Option A: Standard install (recommended)

**For:** most users, on a Linux computer, lab server or WSL2.
**Time:** about 10–20 minutes, mostly downloading.

Type these two commands:

```bash
pip install plantomicsgwas
plantomicsgwas-setup-env
```

What they do:

1. The first command downloads PlantOmicsGWAS.
2. The second command sets everything else up for you: it installs conda if
   you do not have it, creates the `plantomicsgwas` environment, installs all
   external tools into it, and checks that each tool works.

When it finishes, switch the environment on:

```bash
conda activate plantomicsgwas
```

Do this last command **every time you open a new terminal** before using the tool.

!!! note "`pip` not found?"
    If the terminal says `pip: command not found`, use
    [Option B](#option-b-installer-script) instead; it does not need pip.

## Option B: Installer script

**For:** university clusters (HPC), or when Option A cannot run because
`pip` is missing. Does the same as Option A in a single script.
**Needs:** the file `install_plantomicsgwas.sh` from the
[repository](https://github.com/plantomicsgwas1-boop/PlantOmicsGwas_V1/blob/master/plantvarfilter/install_plantomicsgwas.sh)
(folder `plantvarfilter/`).

```bash
bash install_plantomicsgwas.sh
```

That is all most users need. Optional choices, only if you need them:

| You want to… | Command |
|---|---|
| give the environment another name (e.g. a second copy) | `bash install_plantomicsgwas.sh myname` |
| run the install inside a batch job, with no interactive window at the end | `bash install_plantomicsgwas.sh --no-shell` |
| install one exact version, e.g. the version used in a paper | `PLANTOMICSGWAS_SPEC="plantomicsgwas[pangenome]==1.3.0" bash install_plantomicsgwas.sh` |

Then, in every new terminal: `conda activate plantomicsgwas` (or your chosen name).

## Option C: Conda environment file

**For:** users who already use conda and want to control the environment
themselves. Skip this if you are new to conda.

```bash
git clone https://github.com/plantomicsgwas1-boop/PlantOmicsGwas_V1.git
cd PlantOmicsGwas_V1
mamba env create -f environment.yml
conda activate plantomicsgwas
```

`environment.yml` lists every tool and its version. Developers who want to
change the code use `environment-dev.yml` instead.

## Option D: Container

**For:** clusters that run software in containers, or when you need to
repeat an analysis exactly as it was run (same tool versions, years later).
Nothing is installed; you download one image and run commands through it.

Which one? On a **cluster**, use Apptainer (also called Singularity). On
your **own computer**, use Docker if it is already installed.

=== "Apptainer (clusters)"

    Download the image once (it becomes one file, `plantomicsgwas.sif`):

    ```bash
    apptainer build plantomicsgwas.sif \
        docker://ghcr.io/plantomicsgwas1-boop/plantomicsgwas:1.3.0
    ```

    Then put `apptainer exec plantomicsgwas.sif` in front of any command:

    ```bash
    apptainer exec --bind /scratch plantomicsgwas.sif plantomicsgwas --help
    ```

    `--bind /scratch` lets the container see your data folder; replace
    `/scratch` with the folder where your data are.

=== "Docker (own computer)"

    ```bash
    docker pull ghcr.io/plantomicsgwas1-boop/plantomicsgwas:1.3.0
    docker run --rm -v "$PWD":/data -w /data \
        ghcr.io/plantomicsgwas1-boop/plantomicsgwas:1.3.0 plantomicsgwas --help
    ```

    `-v "$PWD":/data` lets the container see the folder you are in.

The number at the end (`1.3.0`) is the version. Keep the same number to get
exactly the same results later. To run whole workflows on a cluster with the
container, see [HPC and Compute Engine](guide/hpc.md).

---

## Check that it works

Whichever option you chose, type:

```bash
plantomicsgwas --help
```

You should see a list of commands (`align`, `call`, `gwas`, `predict`, …).
If you see `command not found`, you probably forgot
`conda activate plantomicsgwas`. Other problems:
[Troubleshooting](troubleshooting.md).

## What gets installed

You do not need to install these yourself; every option above does it.

| Tool | What PlantOmicsGWAS uses it for |
|---|---|
| samtools, bcftools, htslib | Handling read alignments and variant files; variant calling |
| bowtie2, minimap2 | Aligning reads to the reference genome |
| FastQC | Checking read quality |
| PLINK 1.9, PLINK 2 | Genotype files, association tests, linkage disequilibrium |
| vg, minigraph | Building and genotyping pangenome graphs |
| cyvcf2 (Python) | Reading graph-derived VCFs in the pangenome module |

The installers check each tool by its version. If another program with the
same name is found first (for example PuTTY's `plink`), they warn you.

## Next step

Run the [Quick start](quickstart.md): a small simulated study that finishes in
a few minutes and shows every step working.