# PlantOmicsGWAS

**From raw reads to association loci, candidate genes and genomic prediction for plant populations, on Linux workstations and HPC clusters.**

PlantOmicsGWAS runs a complete plant GWAS study with one tool. Every step writes ordinary intermediate files (BAM, VCF, PLINK, CSV, JSON and plots), so a study can start at any step, and any step can be replaced by an external tool.

```mermaid
flowchart LR
    R[FASTQ reads] --> B
    R --> V
    subgraph A ["A · Linear-reference route"]
        REF[Reference genome] --> B[QC and alignment]
        B --> C[Joint variant calling]
        C --> D[VCF filtering]
        D --> E[SNP genotypes,<br>PCs and kinship]
    end
    subgraph P ["B · Pangenome route"]
        AS[Genome assemblies] --> GR[Pangenome graph<br>minigraph]
        GR --> V[Graph genotyping<br>vg]
        V --> GV[Graph-derived VCF<br>SNPs · indels · SVs]
        GV --> AL[Allele-level coding]
        OG[OrthoFinder<br>orthogroups] --> PAV[Gene presence/absence]
    end
    E --> F[GWAS]
    E --> G[Genomic prediction]
    E -- kinship and PCs --> J
    AL --> J[Joint model<br>SNP + indel + SV + PAV]
    PAV --> J
    F --> H[Loci and candidate genes]
    J --> H
```

**Why a pangenome route?** A single reference genome misses the structural variants (insertions, deletions, presence/absence of genes) that differ between accessions, and SNP pipelines split multi-allelic loci into unrelated biallelic records. The pangenome route keeps every allele of a site as its own marker, tests all alleles of a site together, and analyses SNPs, indels, SVs and gene presence/absence in one mixed model with the same samples, covariates and kinship. Graph construction and genotyping are done by minigraph and vg, which PlantOmicsGWAS runs for you; the analysis can also start from a graph-derived VCF made elsewhere. Details: [Pangenome association](guide/pangenome.md).

## What it does

| Stage | Methods | Guide |
|---|---|---|
| Reads to VCF | reference indexing, FastQC, Bowtie 2 or minimap2, samtools, joint calling with bcftools | [Reads to VCF](guide/reads-to-vcf.md) |
| VCF quality control | site and genotype-level filters, quality score, conversion to PLINK | [VCF quality control](guide/vcf-qc.md) |
| Association | linear regression, FaST-LMM (VanRaden or LOCO kinship), FarmCPU, PLINK 2 GLM, SAIGE, Firth regression | [Association](guide/gwas.md) |
| Loci and genes | LD clumping, candidate genes from GTF/GFF, Manhattan and QQ plots | [Loci and candidate genes](guide/loci-genes.md) |
| Genomic prediction | GBLUP with REML, ridge regression, Random Forest, XGBoost; cross-validation | [Genomic prediction](guide/prediction.md) |
| Pangenome | allele-level coding, joint site tests, gene PAV, joint SNP + indel + SV + PAV model | [Pangenome association](guide/pangenome.md) |

## Three ways to run it

All three use the same analysis engine and give the same results.

| Entry point | Command | Best for |
|---|---|---|
| Command line | `plantomicsgwas <subcommand>` | single steps, scripts, existing PLINK or VCF data |
| Graphical interface | `plantomicsgwas-gui` | interactive work on a Linux workstation |
| Compute Engine | `plantomicsgwas-compute run` / `submit` | complete workflows from one YAML file, locally or on SLURM, PBS and LSF |

## Platform

PlantOmicsGWAS targets **Linux workstations and HPC clusters** (Python 3.10–3.12). External programs (samtools, bcftools, Bowtie 2, minimap2, FastQC, PLINK 1.9 and 2, vg, minigraph) are installed in one conda environment; Docker and Apptainer images are also provided. Windows and macOS are not supported.

## Where to start

- New user: [Installation](installation.md), then the [Quick start](quickstart.md).
- You already have a VCF or PLINK files: [VCF quality control](guide/vcf-qc.md) or [Association](guide/gwas.md).
- You work on a cluster: [HPC and the Compute Engine](guide/hpc.md).
- You want to compare with other tools: [Benchmark](benchmark.md).