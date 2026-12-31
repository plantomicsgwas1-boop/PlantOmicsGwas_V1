# HPC and the Compute Engine

The **Compute Engine** runs a whole study from one text file, the
configuration file (`config.yaml`). It is the easiest way to analyse many
samples, and the way to use a university cluster (HPC): you describe the study
once, and PlantOmicsGWAS writes and submits the cluster job for you.

!!! tip "Never used a cluster?"
    A cluster is a shared computer that runs big jobs through a **queue**. You
    log in, prepare your files, and **submit** a job; the scheduler (usually
    SLURM, sometimes PBS or LSF) starts it when computers are free. You do not
    need to write job scripts yourself; this page shows how PlantOmicsGWAS does
    it. Your cluster's help pages tell you the name of your **partition**
    (queue) and **account**, which you need below.

## The configuration file

A configuration file has a few sections. Every section is explained in the
guide pages; only `steps`, `compute` and `hpc` are specific to this page.

```yaml
project:
  name: wheat_panel_2026          # any name

input:                            # where your files are
  reference_fasta: genome/reference.fa
  fastq_dir: reads
  phenotype_file: pheno.txt
  gff_file: genes.gff3

output:
  dir: results                    # everything is written here

compute:                          # resources for the analysis itself
  threads: 16
  memory: 64G
  resume: true                    # skip steps that already finished

steps:                            # true = run this step
  reference_indexing: true
  fastq_qc: true
  alignment: true
  bam_processing: true
  variant_calling: true
  bcftools_processing: true
  vcf_to_plink: true
  gwas: true
  genomic_prediction: true
  annotation: true

gwas:
  method: FaST-LMM
```

**The `steps` section decides what runs.** To start from your own VCF, for
example, switch the read steps off and give the VCF under `input`. The steps
always run in the right order, and each one uses the outputs of the previous.

To see every available step:

```bash
plantomicsgwas-compute list-steps
```

A complete working example is in the [Quick start](../quickstart.md); all keys
are listed in the [configuration reference](../reference/config.md).

## Running on your own computer or a lab server

```bash
plantomicsgwas-compute run --config config.yaml
```

To check the file and see which steps would run, without running anything:

```bash
plantomicsgwas-compute run --config config.yaml --dry-run
```

## Running on a cluster

### 1. Install once on the cluster

Use the [installer script](../installation.md#option-b-installer-script)
(no administrator rights needed) or a
[container](../installation.md#option-d-container).

### 2. Add an `hpc` section

```yaml
hpc:
  scheduler: slurm          # slurm, pbs or lsf
  job_name: wheat_gwas
  partition: compute        # your cluster's queue name
  account: my_project       # your project/account, if your cluster uses one
  nodes: 1
  tasks_per_node: 1
  cpus_per_task: 16         # should match compute.threads
  memory: 64G               # should match compute.memory
  time: "24:00:00"          # maximum run time (hours:minutes:seconds)

  conda_env: plantomicsgwas # the environment made by the installer
  # container: /path/to/plantomicsgwas.sif   # or a container instead

  email: you@university.edu # optional: e-mail when the job ends or fails
  mail_type: END,FAIL
```

| Setting | Meaning |
|---|---|
| `scheduler` | The queue system of your cluster: `slurm`, `pbs` or `lsf`. Ask your HPC support if unsure. |
| `partition`, `account` | Names given by your cluster. Leave `account` empty if your cluster does not use it. |
| `cpus_per_task`, `memory` | What you ask the cluster for. Keep them equal to `threads` and `memory` in `compute`. |
| `time` | The job is stopped after this time. Ask for enough, with some margin. |
| `conda_env` | The environment to switch on inside the job |
| `container` | Path to an Apptainer/Singularity image. When set, it is used instead of `conda_env`. Use `container_bind: [/scratch]` to let it see other folders. |

### 3. Submit

```bash
plantomicsgwas-compute submit --config config.yaml
```

This writes a job script for your scheduler and submits it. To only write the
script (to look at it, or submit it yourself):

```bash
plantomicsgwas-compute write-job --config config.yaml
```

### 4. Follow and manage the job

| You want to… | Command |
|---|---|
| see the state of your job | `plantomicsgwas-compute status --config config.yaml` |
| cancel a job | `plantomicsgwas-compute cancel --config config.yaml --job-id 123456` |
| check which scheduler was detected | `plantomicsgwas-compute cluster-info --config config.yaml` |

Your scheduler's own commands (`squeue`, `scancel` for SLURM) also work.

## If a job stops before the end

With `resume: true` under `compute`, simply submit again. Steps that already
finished successfully are recognised and skipped, and the run continues where
it stopped. This is useful when a job runs out of time.

## Many traits or chromosomes in parallel (array jobs)

For many traits, the cluster can run one small job per trait at the same time
instead of one long job:

```yaml
hpc:
  array: true
  array_mode: traits        # one task per trait
  chunk_size: 1             # traits per task
```

Other modes: `chromosomes` (with a list under `chromosomes`) and `samples`
(with a list under `samples`). Each task writes its own results.

## Practical tips

- **Test small first.** Run the [Quick start](../quickstart.md) example on the
  cluster with a short `time` to check that the installation and the `hpc`
  section work, before submitting the full study.
- **Use the scratch space.** Clusters usually have a fast "scratch" disk for
  large temporary files. Put the `output` folder there, and copy the final
  results to your home or project folder.
- **How much to ask for.** Alignment and variant calling benefit from many
  cores; GWAS and prediction mostly need memory. If a job is stopped for lack
  of memory, increase `memory` in both `compute` and `hpc`.
- **Keep the configuration file.** It records every setting of the analysis.
  Keep it with your results and cite the version of PlantOmicsGWAS you used.

## Common questions

The job fails at once with "command not found".
:   The environment is not found inside the job. Check that `conda_env` has the
    right name, or use a `container`.

The job was stopped after the time limit.
:   Increase `time` and submit again with `resume: true`; finished steps are skipped.

Can I use the graphical interface on the cluster?
:   Usually not, since clusters have no desktop. Use the configuration file;
    you can still prepare and test settings in the interface on your own computer.