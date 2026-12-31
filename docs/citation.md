# Citation

If PlantOmicsGWAS helped your research, please cite the paper below. Citations
are how the authors can keep the software maintained.

## PlantOmicsGWAS

> Khan, F. S., A. Yassin, S. ur Rehman, T. Sun, X. Wang, H. Sun, N. Abe-Kanoh, et al. 2026.
> PlantOmicsGWAS: an end-to-end, reproducible framework for plant genome-wide
> association and genomic prediction using linear and pan-genome references.
> *bioRxiv* <https://doi.org/10.64898/2026.08.16.745120> [preprint].

```bibtex
@article{khan2026plantomicsgwas,
  title   = {PlantOmicsGWAS: an end-to-end, reproducible framework for plant
             genome-wide association and genomic prediction using linear and
             pan-genome references},
  author  = {Khan, Falak Sher and Yassin, Ahmed and ur Rehman, Shams and
             Sun, Tiepeng and Wang, Xiangfeng and Sun, Haisheng and
             Abe-Kanoh, Naomi and Su, Ying Hua and Guo, Li and Ye, Wenxiu},
  journal = {bioRxiv},
  year    = {2026},
  doi     = {10.64898/2026.08.16.745120},
  note    = {Preprint}
}
```

Please also state the **version** you used (for example "PlantOmicsGWAS
1.3.0"); `pip show plantomicsgwas` prints it.

## Archived software and data

| | DOI |
|---|---|
| PlantOmicsGWAS software, all releases | <https://doi.org/10.5281/zenodo.25842067> |
| Benchmark data and results (version 1.3.0) | <https://doi.org/10.5281/zenodo.25842808> |
| Grape (*Vitis*) dataset used in the pangenome case study | <https://doi.org/10.6084/m9.figshare.32599641> |

## Tools that PlantOmicsGWAS runs for you

PlantOmicsGWAS builds on the work of other developers. Please also cite the
methods and tools behind the steps you used:

| Step you used | Please cite |
|---|---|
| Read alignment | Bowtie2: Langmead, B., and S. L. Salzberg. 2012. *Nature Methods* 9: 357–359. Minimap2: Li, H. 2018. *Bioinformatics* 34: 3094–3100. |
| BAM processing, variant calling, VCF cleaning | SAMtools and BCFtools: Danecek, P., et al. 2021. *GigaScience* 10: giab008. |
| Read quality | FastQC: Andrews, S. 2010. FastQC: a quality control tool for high throughput sequence data. Babraham Bioinformatics. |
| PLINK conversion, GLM, LD | PLINK 2: Chang, C. C., et al. 2015. *GigaScience* 4: 7. |
| Mixed-model GWAS | FaST-LMM: Lippert, C., et al. 2011. *Nature Methods* 8: 833–835. |
| VanRaden kinship, GBLUP | VanRaden, P. M. 2008. *Journal of Dairy Science* 91: 4414–4423. |
| FarmCPU | Liu, X., M. Huang, B. Fan, E. S. Buckler, and Z. Zhang. 2016. *PLoS Genetics* 12: e1005767. |
| SAIGE | Zhou, W., et al. 2018. *Nature Genetics* 50: 1335–1341. |
| Pangenome graph | minigraph: Li, H., X. Feng, and C. Chu. 2020. *Genome Biology* 21: 265. |
| Graph genotyping | vg: Garrison, E., et al. 2018. *Nature Biotechnology* 36: 875–879. |
| Gene presence/absence | OrthoFinder: Emms, D. M., and S. Kelly. 2019. *Genome Biology* 20: 238. |

## Authors and contact

PlantOmicsGWAS is developed by **Ahmed Yassin** and **Falak Sher Khan**, in
collaboration with Ye-Lab (PKU-IAAS).

- Ahmed Yassin: <ahmedyassin300@outlook.com>
- Falak Sher Khan: <falakmahmand@gmail.com>

Bug reports and questions: [GitHub issues](https://github.com/plantomicsgwas1-boop/PlantOmicsGwas_V1/issues).

## Licence

PlantOmicsGWAS is free software under the
[GNU General Public License v3.0 or later](https://github.com/plantomicsgwas1-boop/PlantOmicsGwas_V1/blob/master/LICENSE).