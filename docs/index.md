---
hide:
  - navigation
  - toc
---

<div class="pog-hero">
  <canvas class="pog-manhattan" aria-hidden="true"></canvas>
  <div class="pog-hero__inner">
    <div class="pog-hero__text">
      <span class="pog-badge">Open source · Linux &amp; HPC · v1.3</span>
      <h1>PlantOmicsGWAS</h1>
      <p class="pog-tagline">From raw reads to associated loci, candidate genes and genomic prediction for plant populations, in one reproducible tool.</p>
      <div class="pog-actions">
        <a class="md-button md-button--primary" href="installation/">Get started →</a>
        <a class="md-button" href="quickstart/">Quick start</a>
        <a class="md-button" href="https://github.com/plantomicsgwas1-boop/PlantOmicsGwas_V1">GitHub</a>
      </div>
      <div class="pog-install">
        <code>pip install plantomicsgwas</code>
        <button class="pog-copy" data-copy="pip install plantomicsgwas" title="Copy">Copy</button>
      </div>
    </div>
    <div class="pog-terminal" aria-label="Example run">
      <div class="pog-terminal__bar"><span></span><span></span><span></span><em>Example · Arabidopsis flowering time</em></div>
      <pre class="pog-terminal__body"></pre>
    </div>
  </div>
</div>

<div class="pog-stats">
  <div class="pog-stat"><b data-count="1.5" data-decimals="1">0</b><span>min</span><p>mixed-model GWAS of 1,003 accessions × 359,607 SNPs on a laptop</p></div>
  <div class="pog-stat"><b data-count="0.99999" data-decimals="5" data-prefix="r = ">0</b><p>agreement with GEMMA, TASSEL and rMVP p-values</p></div>
  <div class="pog-stat"><b data-count="0.81" data-decimals="2" data-prefix="r = ">0</b><p>genomic prediction accuracy (GBLUP, flowering time)</p></div>
  <div class="pog-stat"><b data-count="6" data-decimals="0">0</b><p>tools compared in the open <a href="benchmark/">benchmark</a></p></div>
</div>

## Explore the workflow

<p class="pog-lead">Click a step to see what it does and how to run it.</p>

<div class="pog-explorer">
  <div class="pog-steps" role="tablist"></div>
  <div class="pog-panel" role="tabpanel"></div>
</div>

## Where do you start?

<p class="pog-lead">Choose what you have. Your path appears below.</p>

<div class="pog-start">
  <div class="pog-start__choices"></div>
  <div class="pog-start__path"></div>
</div>

## What you can do

<div class="grid cards" markdown>

-   :material-dna:{ .lg .middle } **Reads to VCF**

    ---

    Align reads, call variants in all samples together and get one clean VCF.

    [:octicons-arrow-right-24: Reads to VCF](guide/reads-to-vcf.md)

-   :material-filter-check:{ .lg .middle } **Quality control**

    ---

    See how good your VCF is, filter weak sites and genotypes, convert to PLINK.

    [:octicons-arrow-right-24: VCF quality control](guide/vcf-qc.md)

-   :material-chart-scatter-plot:{ .lg .middle } **GWAS**

    ---

    Mixed models (FaST-LMM, VanRaden kinship), FarmCPU and GLM, with Manhattan and QQ plots.

    [:octicons-arrow-right-24: Association](guide/gwas.md)

-   :material-map-marker-radius:{ .lg .middle } **Loci and genes**

    ---

    Group significant markers into loci and list the candidate genes in each.

    [:octicons-arrow-right-24: Loci and candidate genes](guide/loci-genes.md)

-   :material-sprout:{ .lg .middle } **Genomic prediction**

    ---

    Predict breeding values with GBLUP and machine learning, with cross-validated accuracy.

    [:octicons-arrow-right-24: Genomic prediction](guide/prediction.md)

-   :material-graph:{ .lg .middle } **Pangenome association**

    ---

    Test SNPs, indels, structural variants and gene presence/absence in one model.

    [:octicons-arrow-right-24: Pangenome association](guide/pangenome.md)

</div>

## Three ways to run it

<div class="grid cards" markdown>

-   :material-console:{ .lg .middle } **Command line**

    ---

    One command per step. For single analyses and existing VCF or PLINK data.

    [:octicons-arrow-right-24: Command reference](reference/cli.md)

-   :material-mouse:{ .lg .middle } **Graphical interface**

    ---

    Forms and buttons instead of commands, on a Linux desktop.

    [:octicons-arrow-right-24: Graphical interface](guide/gui.md)

-   :material-server-network:{ .lg .middle } **Whole study from one file**

    ---

    Describe the study once; run it locally or on a cluster (SLURM, PBS, LSF).

    [:octicons-arrow-right-24: HPC and Compute Engine](guide/hpc.md)

</div>

All three give the same results. PlantOmicsGWAS runs on **Linux** workstations,
servers and clusters (on Windows, inside WSL2).