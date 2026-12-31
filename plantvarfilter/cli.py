"""
plantvarfilter CLI
==================
Headless command-line interface for PlantOmicsGWAS / plantvarfilter.

Wraps the existing analytical engine (gwas_pipeline, vcf_quality, samtools_utils,
bcftools_utils, etc.) so the full GUI workflow runs on Linux servers via SSH
without a display.

Entry point (registered in pyproject.toml as 'plantvarfilter'):
    plantvarfilter <subcommand> [options]
"""

from __future__ import annotations

import argparse
import glob
import json
import logging
import os
import sys
import traceback
from dataclasses import asdict, is_dataclass
from pathlib import Path
from typing import List, Optional


# ============================================================================
# Logging
# ============================================================================

class CLILogger:
    """Drop-in replacement for the GUI's add_log callback.

    The engine modules call `add_log(msg, error=True/False, warn=True/False)`.
    This logger forwards everything to stdout/stderr so it shows up in the
    user's terminal (or Slurm/nohup logfile).
    """

    def __init__(self, verbose: bool = True):
        self.verbose = verbose

    def __call__(self, msg: str, *, error: bool = False, warn: bool = False, **_):
        if error:
            tag, stream = "[ERROR]", sys.stderr
        elif warn:
            tag, stream = "[WARN]",  sys.stderr
        else:
            tag, stream = "[INFO]",  sys.stdout
            if not self.verbose:
                return
        print(f"{tag} {msg}", file=stream, flush=True)


def make_logger(args: argparse.Namespace) -> CLILogger:
    return CLILogger(verbose=not getattr(args, "quiet", False))


# ============================================================================
# Common helpers
# ============================================================================

def _abspath(p: Optional[str]) -> Optional[str]:
    return str(Path(p).expanduser().resolve()) if p else None


def _ensure_dir(p: Optional[str]) -> Optional[str]:
    if not p:
        return None
    Path(p).mkdir(parents=True, exist_ok=True)
    return _abspath(p)


def _bed_prefix(p: str) -> str:
    """Accept either a PLINK prefix or any of .bed/.bim/.fam; return the prefix."""
    s = str(p)
    for ext in (".bed", ".bim", ".fam"):
        if s.endswith(ext):
            return s[: -len(ext)]
    return s


def _add_common_args(p: argparse.ArgumentParser) -> None:
    p.add_argument("--quiet", action="store_true", help="Suppress INFO logs.")
    p.add_argument("--debug", action="store_true",
                   help="Print full Python traceback on error.")


def _dump_json(obj) -> None:
    """Pretty-print a dataclass / dict / mixed object as JSON."""
    if is_dataclass(obj):
        obj = asdict(obj)
    print(json.dumps(obj, default=str, indent=2))


def _exit_ok(msg: str = "Done.") -> int:
    print(f"[OK] {msg}", flush=True)
    return 0


def _exit_err(exc: BaseException, debug: bool = False) -> int:
    sys.stderr.write(f"[FAIL] {type(exc).__name__}: {exc}\n")
    if debug:
        traceback.print_exc()
    return 2


def _build_chrom_mapping(bed_prefix: str):
    """Use the engine's HELPERS to map non-numeric chromosome labels to integers."""
    from plantvarfilter.helpers import HELPERS
    return HELPERS().replace_with_integers(f"{bed_prefix}.bim")


def _clean_pheno(pheno_path: str, out_dir: str) -> str:
    """Clean copy of the phenotype table in the output folder (phenotype_used.tsv).

    Empty cells, NA, nan and -9 become missing for every method.
    """
    from plantvarfilter.gwas_pipeline import clean_phenotype_file
    return clean_phenotype_file(
        _abspath(pheno_path), os.path.join(out_dir or os.getcwd(), "phenotype_used.tsv"))


def _load_bed_pheno(bed_prefix: str, pheno_path: str):
    """Open BED + Pheno via pysnptools, apply filter_out_missing.

    Returns (gwas_obj, bed, bed_fixed, pheno, chrom_mapping).
    """
    from pysnptools.snpreader import Bed, Pheno
    from plantvarfilter.gwas_pipeline import GWAS

    chrom_mapping = _build_chrom_mapping(bed_prefix)
    bed = Bed(bed_prefix, count_A1=False, chrom_map=chrom_mapping)
    pheno = Pheno(pheno_path)
    gwas = GWAS()
    bed_fixed = gwas.filter_out_missing(bed)
    return gwas, bed, bed_fixed, pheno, chrom_mapping


def _resolve_vcf_inputs(vcf_args: List[str]) -> List[str]:
    """
    Accepts whatever argparse collected for a `--vcf` option declared with
    nargs="+" and returns a list of absolute VCF file paths.

    - If the user passed multiple explicit files, they are used as-is
      (in the order given).
    - If the user passed a single argument that is a directory, every
      *.vcf / *.vcf.gz file inside it is collected and sorted by filename
      (this covers the common pangenome layout of one VCF per chromosome,
      e.g. chr1.vcf.gz, chr2.vcf.gz, ...).
    """
    if len(vcf_args) == 1 and os.path.isdir(vcf_args[0]):
        directory = _abspath(vcf_args[0])
        found = sorted(
            glob.glob(os.path.join(directory, "*.vcf"))
            + glob.glob(os.path.join(directory, "*.vcf.gz"))
        )
        if not found:
            raise FileNotFoundError(
                f"No .vcf/.vcf.gz files found in directory: {directory}"
            )
        return found

    return [_abspath(p) for p in vcf_args]


# ============================================================================
# Subcommand: ref-index
# ============================================================================

def cmd_ref_index(args: argparse.Namespace) -> int:
    from plantvarfilter.preanalysis.reference_manager import ReferenceManager

    log = make_logger(args)
    rm = ReferenceManager(logger=log, workspace=_ensure_dir(args.out) or os.getcwd())
    status = rm.build_indices(
        fasta=_abspath(args.fasta),
        out_dir=_abspath(args.out),
        build_mmi=not args.no_mmi,
        build_bt2=not args.no_bt2,
        build_dict=not args.no_dict,
    )
    _dump_json(status)
    return _exit_ok("Reference indexes ready.")


def _parser_ref_index(sp: argparse._SubParsersAction) -> None:
    p = sp.add_parser("ref-index", help="Build samtools/bowtie2/minimap2 indexes.")
    p.add_argument("--fasta", required=True, help="Reference FASTA.")
    p.add_argument("--out", default=None, help="Output directory.")
    p.add_argument("--no-mmi",  action="store_true", help="Skip minimap2 index.")
    p.add_argument("--no-bt2",  action="store_true", help="Skip bowtie2 index.")
    p.add_argument("--no-dict", action="store_true", help="Skip sequence dictionary.")
    _add_common_args(p)
    p.set_defaults(func=cmd_ref_index)


# ============================================================================
# Subcommand: fastq-qc
# ============================================================================

def cmd_fastq_qc(args: argparse.Namespace) -> int:
    from plantvarfilter.preanalysis.fastq_qc import run_fastq_qc

    log = make_logger(args)
    reads1 = _abspath(args.reads[0])
    reads2 = _abspath(args.reads[1]) if len(args.reads) > 1 else None

    report = run_fastq_qc(
        reads1=reads1,
        reads2=reads2,
        platform=args.platform,
        out_dir=_abspath(args.out),
        sample_max=args.sample_max,
        use_fastqc_if_available=not args.no_fastqc,
        logger=log,
    )
    _dump_json(report)
    return _exit_ok("FASTQ QC complete.")


def _parser_fastq_qc(sp: argparse._SubParsersAction) -> None:
    p = sp.add_parser("fastq-qc", help="FASTQ quality report (length, GC, PHRED).")
    p.add_argument("--reads", nargs="+", required=True,
                   help="One (single-end) or two (paired-end) FASTQ files.")
    p.add_argument("--platform", default="illumina",
                   choices=["illumina", "ont", "nanopore", "pb", "pacbio", "hifi"],
                   help="Sequencing platform (default: illumina).")
    p.add_argument("--out", default=None, help="Output directory for QC artifacts.")
    p.add_argument("--sample-max", type=int, default=1_000_000,
                   help="Cap reads sampled for stats (default: 1,000,000).")
    p.add_argument("--no-fastqc", action="store_true",
                   help="Skip running FastQC even if available on PATH.")
    _add_common_args(p)
    p.set_defaults(func=cmd_fastq_qc)


# ============================================================================
# Subcommand: align
# ============================================================================

def cmd_align(args: argparse.Namespace) -> int:
    from plantvarfilter.preanalysis.aligner import Aligner

    log = make_logger(args)
    aln = Aligner(logger=log, workspace=_ensure_dir(args.out) or os.getcwd())

    rg = None
    if args.read_group:
        # Format: KEY=VAL,KEY=VAL,...
        rg = dict(item.split("=", 1) for item in args.read_group.split(",") if "=" in item)

    reads1 = _abspath(args.reads[0])
    reads2 = _abspath(args.reads[1]) if len(args.reads) > 1 else None

    result = aln.align(
        platform=args.platform,
        reference=_abspath(args.ref),
        reads1=reads1,
        reads2=reads2,
        threads=args.threads,
        read_group=rg,
        save_sam=args.keep_sam,
        out_dir=_abspath(args.out),
        out_prefix=args.prefix,
    )
    _dump_json(result)
    return _exit_ok("Alignment complete.")


def _parser_align(sp: argparse._SubParsersAction) -> None:
    p = sp.add_parser("align", help="Align reads (Bowtie2 short / Minimap2 long).")
    p.add_argument("--ref", required=True, help="Reference FASTA or Minimap2 .mmi.")
    p.add_argument("--reads", nargs="+", required=True,
                   help="Single-end (R1) or paired-end (R1 R2).")
    p.add_argument("--platform", default="illumina",
                   choices=["illumina", "short", "ont", "nanopore", "pb", "pacbio",
                            "hifi", "long"],
                   help="Read type. 'illumina'/'short' -> Bowtie2; others -> Minimap2.")
    p.add_argument("--threads", type=int, default=8)
    p.add_argument("--read-group", default=None,
                   help="Comma-separated key=value pairs, e.g. ID=S1,SM=S1,PL=ILLUMINA")
    p.add_argument("--keep-sam", action="store_true", help="Keep intermediate SAM file.")
    p.add_argument("--out", default=None, help="Output directory.")
    p.add_argument("--prefix", default=None, help="Output filename prefix.")
    _add_common_args(p)
    p.set_defaults(func=cmd_align)


# ============================================================================
# Subcommand: preprocess-bam
# ============================================================================

def cmd_preprocess_bam(args: argparse.Namespace) -> int:
    from plantvarfilter.samtools_utils import Samtools

    log = make_logger(args)
    st = Samtools()
    out = st.preprocess(
        input_path=_abspath(args.bam),
        out_prefix=args.prefix,
        threads=args.threads,
        remove_dups=args.remove_dups,
        compute_stats=not args.no_stats,
        log=log,
        keep_temps=args.keep_temps,
    )
    _dump_json(out)
    return _exit_ok("BAM preprocessing complete.")


def _parser_preprocess_bam(sp: argparse._SubParsersAction) -> None:
    p = sp.add_parser("preprocess-bam",
                      help="samtools sort/fixmate/markdup/index pipeline.")
    p.add_argument("--bam", required=True, help="Input BAM/SAM/CRAM.")
    p.add_argument("--prefix", default=None, help="Output prefix (default: <bam>.sm).")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--remove-dups", action="store_true",
                   help="Remove duplicates instead of marking them.")
    p.add_argument("--no-stats", action="store_true",
                   help="Skip flagstat/stats/idxstats/depth.")
    p.add_argument("--keep-temps", action="store_true")
    _add_common_args(p)
    p.set_defaults(func=cmd_preprocess_bam)


# ============================================================================
# Subcommand: call
# ============================================================================

def cmd_call(args: argparse.Namespace) -> int:
    from plantvarfilter.variant_caller_utils import VariantCaller

    log = make_logger(args)
    vc = VariantCaller()
    vcf_gz, stats = vc.call_bcftools(
        bams=[_abspath(b) for b in args.bams],
        ref_fasta=_abspath(args.ref),
        out_prefix=_abspath(args.out),
        regions_bed=_abspath(args.regions),
        threads=args.threads,
        min_baseq=args.min_baseq,
        min_mapq=args.min_mapq,
        ploidy=args.ploidy,
        log=log,
        split_after_calling=args.split,
    )
    _dump_json({"vcf_gz": vcf_gz, "stats": stats})
    return _exit_ok("Variant calling complete.")


def _parser_call(sp: argparse._SubParsersAction) -> None:
    p = sp.add_parser("call", help="Variant calling with bcftools mpileup | call.")
    p.add_argument("--ref", required=True, help="Reference FASTA (must be indexed).")
    p.add_argument("--bams", nargs="+", required=True, help="One or more sorted BAMs.")
    p.add_argument("--out", default=None,
                   help="Output prefix (default: <bam_dir>/calls).")
    p.add_argument("--regions", default=None, help="BED of regions to restrict calling.")
    p.add_argument("--threads", type=int, default=8)
    p.add_argument("--min-baseq", type=int, default=13)
    p.add_argument("--min-mapq", type=int, default=20)
    p.add_argument("--ploidy", type=int, default=2)
    p.add_argument("--split", action="store_true",
                   help="Split multi-sample VCF after calling.")
    _add_common_args(p)
    p.set_defaults(func=cmd_call)


# ============================================================================
# Subcommand: vcf-prep
# ============================================================================

def cmd_vcf_prep(args: argparse.Namespace) -> int:
    from plantvarfilter.bcftools_utils import BCFtools

    log = make_logger(args)
    bt = BCFtools()

    # Site-level QUAL threshold, combined with any custom expression.
    site_exprs = []
    if args.min_qual is not None:
        site_exprs.append(f"QUAL>={args.min_qual}")
    if args.filter_expr:
        site_exprs.append(args.filter_expr)
    site_include_expr = " && ".join(f"({e})" for e in site_exprs) or None

    final_vcf, stats = bt.preprocess(
        input_vcf=_abspath(args.vcf),
        out_prefix=_abspath(args.out),
        log=log,
        ref_fasta=_abspath(args.ref),
        regions_bed=_abspath(args.regions),
        split_multiallelic=not args.no_split_multi,
        left_align=not args.no_left_align,
        do_sort=not args.no_sort,
        set_id_from_fields=not args.no_set_id,
        site_include_expr=site_include_expr,
        min_genotype_dp=args.min_gt_dp,
        min_genotype_gq=args.min_gt_gq,
        remove_filtered=args.remove_filtered,
        compress_output=True,
        index_output=not args.no_index,
        keep_temps=args.keep_temps,
        fill_tags=args.fill_tags,
    )
    _dump_json({"final_vcf": final_vcf, "stats": stats})
    return _exit_ok("VCF preprocessing complete.")


def _parser_vcf_prep(sp: argparse._SubParsersAction) -> None:
    p = sp.add_parser("vcf-prep",
                      help="bcftools-based normalization, sort, ID, filter.")
    p.add_argument("--vcf", required=True, help="Input VCF/VCF.gz.")
    p.add_argument("--out", default=None, help="Output prefix.")
    p.add_argument("--ref", default=None, help="Reference FASTA (for left-align).")
    p.add_argument("--regions", default=None)
    p.add_argument("--no-split-multi", action="store_true")
    p.add_argument("--no-left-align",  action="store_true")
    p.add_argument("--no-sort",        action="store_true")
    p.add_argument("--no-set-id",      action="store_true")
    p.add_argument("--no-index",       action="store_true")
    p.add_argument("--min-qual", type=float, default=None,
                   help="Keep sites with QUAL >= this value (e.g. 30).")
    p.add_argument("--min-gt-dp", type=int, default=None,
                   help="Set genotypes with FORMAT/DP below this to missing (e.g. 5).")
    p.add_argument("--min-gt-gq", type=int, default=None,
                   help="Set genotypes with FORMAT/GQ below this to missing (e.g. 20).")
    p.add_argument("--filter-expr", default=None,
                   help="Extra bcftools site expression to keep, e.g. 'INFO/DP>=10'. "
                        "Combined with --min-qual using AND.")
    p.add_argument("--remove-filtered", action="store_true")
    p.add_argument("--keep-temps",      action="store_true")
    p.add_argument("--fill-tags",       action="store_true")
    _add_common_args(p)
    p.set_defaults(func=cmd_vcf_prep)


# ============================================================================
# Subcommand: vcf-qc
# ============================================================================

def cmd_vcf_qc(args: argparse.Namespace) -> int:
    from plantvarfilter.vcf_quality import VCFQualityChecker

    log = make_logger(args)
    qc = VCFQualityChecker(
        max_sites_scan=args.max_sites,
        min_sites_required=args.min_sites,
    )
    report = qc.evaluate(_abspath(args.vcf), log_fn=log)

    text = qc.to_text(report, vcf_path=_abspath(args.vcf))
    print(text)

    if args.out_text:
        Path(_abspath(args.out_text)).write_text(text, encoding="utf-8")
    if args.out_json:
        Path(_abspath(args.out_json)).write_text(
            json.dumps(asdict(report), default=str, indent=2),
            encoding="utf-8",
        )
    print(f"\n[VCF-QAScore] {report.score:.1f}  Verdict: {report.verdict}")
    return _exit_ok("VCF QC complete.")


def _parser_vcf_qc(sp: argparse._SubParsersAction) -> None:
    p = sp.add_parser("vcf-qc", help="VCF-QAScore quality assessment (0-100).")
    p.add_argument("--vcf", required=True)
    p.add_argument("--out-text", default=None, help="Write human-readable report.")
    p.add_argument("--out-json", default=None, help="Write JSON report.")
    p.add_argument("--max-sites", type=int, default=200_000,
                   help="Maximum sites to scan.")
    p.add_argument("--min-sites", type=int, default=5_000,
                   help="Minimum sites required for full score.")
    _add_common_args(p)
    p.set_defaults(func=cmd_vcf_qc)


# ============================================================================
# Subcommand: vcf2bed
# ============================================================================

def cmd_vcf2bed(args: argparse.Namespace) -> int:
    from plantvarfilter.gwas_pipeline import GWAS

    log = make_logger(args)
    vcf_paths = _resolve_vcf_inputs(args.vcf)

    out_prefix = _abspath(args.out)
    _ensure_dir(os.path.dirname(out_prefix))

    if len(vcf_paths) > 1:
        from plantvarfilter.bcftools_utils import BCFtools
        log(f"Multiple VCFs detected ({len(vcf_paths)}); concatenating with bcftools...")
        bcf = BCFtools()
        bcf.ensure_bins(log)
        merged_vcf = out_prefix + ".merged.vcf.gz"
        vcf_to_use = bcf.concat_vcfs(vcf_paths, merged_vcf, log=log)
    else:
        vcf_to_use = vcf_paths[0]

    gwas = GWAS()
    msg = gwas.vcf_to_bed(
        vcf_file=vcf_to_use,
        id_file=_abspath(args.keep),
        file_out=out_prefix,
        maf=args.maf,
        geno=args.geno,
    )
    print(msg)
    return _exit_ok(f"PLINK BED prefix: {out_prefix}")


def _parser_vcf2bed(sp: argparse._SubParsersAction) -> None:
    p = sp.add_parser("vcf2bed",
                      help="Convert VCF to PLINK BED with MAF/geno filtering.")
    p.add_argument("--vcf", required=True, nargs="+",
                   help="One or more VCF/VCF.gz files, or a single directory "
                        "containing chromosome-level VCFs (common in pangenome "
                        "workflows). Multiple inputs are concatenated via "
                        "bcftools before conversion.")
    p.add_argument("--out", required=True, help="Output PLINK prefix.")
    p.add_argument("--maf",  type=float, default=0.05)
    p.add_argument("--geno", type=float, default=0.10)
    p.add_argument("--keep", default=None, help="--keep ID file (FID IID).")
    _add_common_args(p)
    p.set_defaults(func=cmd_vcf2bed)


# ============================================================================
# Subcommand: gwas
# ============================================================================

GWAS_ALGORITHMS = ["FaST-LMM", "Linear regression", "FarmCPU", "RandomForest",
                   "XGBoost", "Ridge", "GLM-PLINK2", "SAIGE"]

# Models without a kinship term: corrected with genotype PCs by default.
_PC_DEFAULT_ALGORITHMS = ("Linear regression", "GLM-PLINK2", "SAIGE", "FarmCPU")


def _prepare_pc_covariates(algo, n_pcs, bed_prefix, user_cov, out_dir, log):
    """Add LD-pruned genotype PCs to the covariates when requested.

    n_pcs=None means the default: 3 PCs for models without a kinship term,
    none for FaST-LMM and the ML methods. Returns (covariate_path, pca_info).
    """
    if n_pcs is None:
        n_pcs = 3 if algo in _PC_DEFAULT_ALGORITHMS else 0
    if n_pcs <= 0:
        return _abspath(user_cov), None

    from plantvarfilter.population_structure import (
        compute_pca_covariates, merge_covariates)

    pc_file = os.path.join(out_dir, "pca_covariates.txt")
    pca = compute_pca_covariates(
        bed_prefix, pc_file, n_pcs=n_pcs,
        chrom_mapping=_build_chrom_mapping(bed_prefix), log=log)
    cov_path = merge_covariates(
        pc_file, _abspath(user_cov), os.path.join(out_dir, "covariates_with_pcs.txt"))
    return cov_path, {
        "n_pcs": len(pca.variance_explained),
        "variance_explained": [round(float(v), 4) for v in pca.variance_explained],
        "markers_used": pca.n_markers_used,
        "covariate_file": cov_path,
    }


def cmd_gwas(args: argparse.Namespace) -> int:
    log = make_logger(args)
    bed_prefix = _bed_prefix(_abspath(args.bed))
    bed_path   = f"{bed_prefix}.bed"
    out_dir    = _ensure_dir(args.out) or os.getcwd()
    out_csv    = os.path.join(out_dir, "gwas_results.csv")
    manh_png   = os.path.join(out_dir, "manhatten_plot.png")
    qq_png     = os.path.join(out_dir, "qq_plot.png")
    args.pheno = _clean_pheno(args.pheno, out_dir)

    algo = args.algo
    df_result = None
    df_plot   = None
    farmcpu_info = None

    args.cov, pca_info = _prepare_pc_covariates(
        algo, args.pcs, bed_prefix, args.cov, out_dir, log)

    # VanRaden GRM for FaST-LMM, unless a pre-computed matrix was given.
    if algo == "FaST-LMM" and args.kinship_method == "vanraden" and not args.kinship:
        from plantvarfilter.population_structure import vanraden_grm
        args.kinship = os.path.join(out_dir, "kinship_vanraden.npy")
        vanraden_grm(bed_prefix, args.kinship,
                     chrom_mapping=_build_chrom_mapping(bed_prefix), log=log)

    # GLM-PLINK2 and SAIGE bypass pysnptools/fastlmm and operate on file paths.
    if algo in ("GLM-PLINK2", "SAIGE"):
        from plantvarfilter.gwas_pipeline import GWAS
        gwas = GWAS()
        chrom_mapping = _build_chrom_mapping(bed_prefix)

        if algo == "GLM-PLINK2":
            df_result, df_plot = gwas.run_gwas_glm_plink2(
                bed_file=bed_path,
                pheno_file=_abspath(args.pheno),
                cov_file=_abspath(args.cov),
                out_csv=out_csv,
                chrom_mapping=chrom_mapping,
                add_log=log,
            )
        else:
            df_result, df_plot = gwas.run_gwas_saige(
                bed_file=bed_path,
                pheno_file=_abspath(args.pheno),
                out_csv=out_csv,
                chrom_mapping=chrom_mapping,
                add_log=log,
                cov_file=_abspath(args.cov),
                threads=args.jobs if args.jobs > 0 else 4,
            )

    else:
        # All other algorithms share the pysnptools-based loading path.
        gwas, bed, bed_fixed, pheno, chrom_mapping = _load_bed_pheno(
            bed_prefix, _abspath(args.pheno))

    if algo in ("FaST-LMM", "Linear regression"):
        df_result, df_plot = gwas.run_gwas_lmm(
            bed_fixed=bed_fixed,
            pheno=pheno,
            chrom_mapping=chrom_mapping,
            add_log=log,
            gwas_result_name=out_csv,
            algorithm=algo,
            bed_file=bed_path,
            cov_file=_abspath(args.cov),
            gb_goal=args.gb_goal,
            kinship_path=_abspath(args.kinship),
            kinship_method=args.kinship_method,
        )

    elif algo == "FarmCPU":
        from plantvarfilter.farmcpu import run_farmcpu_bed
        df_result, df_plot = run_farmcpu_bed(
            bed_fixed, pheno, cov_file=_abspath(args.cov), out_csv=out_csv,
            chrom_mapping=chrom_mapping, log=log,
            max_iterations=args.farmcpu_max_iter,
        )
        farmcpu_info = df_result.attrs.get("farmcpu")

    elif algo == "XGBoost":
        df_result, df_plot = gwas.run_gwas_xg(
            bed_fixed=bed_fixed, pheno=pheno, bed_file=bed_path,
            test_size=args.test_size, estimators=args.estimators,
            gwas_result_name=out_csv, chrom_mapping=chrom_mapping,
            add_log=log, model_nr=args.models,
            max_dep_set=args.max_depth, nr_jobs=args.jobs,
            method=args.aggregation,
        )

    elif algo == "RandomForest":
        df_result, df_plot = gwas.run_gwas_rf(
            bed_fixed=bed_fixed, pheno=pheno, bed_file=bed_path,
            test_size=args.test_size, estimators=args.estimators,
            gwas_result_name=out_csv, chrom_mapping=chrom_mapping,
            add_log=log, model_nr=args.models, nr_jobs=args.jobs,
            method=args.aggregation,
        )

    elif algo == "Ridge":
        df_result, df_plot = gwas.run_gwas_ridge(
            bed_fixed=bed_fixed, pheno=pheno, bed_file=bed_path,
            test_size=args.test_size, alpha=args.alpha,
            gwas_result_name=out_csv, chrom_mapping=chrom_mapping,
            add_log=log, model_nr=args.models,
            method=args.aggregation,
        )

    elif algo not in ("GLM-PLINK2", "SAIGE"):
        raise ValueError(f"Unknown algorithm: {algo}")

    # Plot Manhattan + QQ.
    # plot_gwas() recognises PLINK2 results under the label "PLINK2 GLM".
    plot_algo = "PLINK2 GLM" if algo == "GLM-PLINK2" else algo
    if not args.no_plots and df_plot is not None:
        gwas.plot_gwas(
            df=df_plot,
            limit=int(args.plot_top_n),
            algorithm=plot_algo,
            manhatten_plot_name=manh_png,
            qq_plot_name=qq_png,
            chrom_mapping=chrom_mapping,
            region=args.region,
            region_only_csv=os.path.join(out_dir, "gwas_region.csv") if args.region else None,
            title_suffix=args.title_suffix,
        )

    lambda_gc = None
    if df_result is not None and "PValue" in df_result.columns:
        from plantvarfilter.gwas_pipeline import genomic_inflation_lambda
        lambda_gc = genomic_inflation_lambda(df_result["PValue"])

    peaks_info = None
    if (args.peaks or args.gtf) and df_result is not None:
        if "PValue" not in df_result.columns:
            log(f"[PEAKS] Skipped: {algo} reports marker scores, not p-values.")
        else:
            from plantvarfilter.peaks import find_peaks
            peaks_info = find_peaks(
                df_result, os.path.join(out_dir, "gwas"), bed_prefix=bed_prefix,
                gtf=_abspath(args.gtf), p1=args.clump_p1, p2=args.clump_p2,
                r2=args.clump_r2, window_kb=args.clump_kb, flank_kb=args.flank_kb, log=log)

    _dump_json({
        "results_csv": out_csv,
        "manhattan":   manh_png if not args.no_plots else None,
        "qq":          qq_png   if not args.no_plots else None,
        "rows":        int(len(df_result)) if df_result is not None else 0,
        "lambda_gc":   round(lambda_gc, 4) if lambda_gc is not None else None,
        "pca":         pca_info,
        "farmcpu":     farmcpu_info,
        "peaks":       peaks_info,
    })
    return _exit_ok(f"GWAS ({algo}) complete.")


def _add_kinship_method_arg(p):
    p.add_argument("--kinship-method", choices=["vanraden", "loco", "fastlmm"], default="vanraden",
                   help="FaST-LMM kinship when --kinship is not given. 'vanraden' "
                        "(default): VanRaden (2008) method 1, one genome-wide matrix "
                        "(kinship_vanraden.npy is written next to the results). "
                        "'loco': FaST-LMM standardised-genotype kinship with "
                        "leave-one-chromosome-out ('fastlmm' is the same).")


def _add_peak_args(p: argparse.ArgumentParser) -> None:
    g = p.add_argument_group("loci and candidate genes")
    g.add_argument("--clump-p1", type=float, default=None,
                   help="Lead-marker threshold (default: Bonferroni 0.05 / markers tested).")
    g.add_argument("--clump-p2", type=float, default=0.01,
                   help="Threshold for markers joining a locus (default 0.01).")
    g.add_argument("--clump-r2", type=float, default=0.2,
                   help="Minimum r2 with the lead marker (default 0.2).")
    g.add_argument("--clump-kb", type=float, default=250.0,
                   help="Maximum distance from the lead marker in kb (default 250).")
    g.add_argument("--flank-kb", type=float, default=10.0,
                   help="Flank added to each locus when listing genes (default 10 kb).")


def _parser_gwas(sp: argparse._SubParsersAction) -> None:
    p = sp.add_parser("gwas", help="Single-trait GWAS.")
    p.add_argument("--bed", required=True, help="PLINK prefix or .bed/.bim/.fam path.")
    p.add_argument("--pheno", required=True, help="Phenotype file (FID IID Value).")
    p.add_argument("--algo", required=True, choices=GWAS_ALGORITHMS,
                   help="Statistical model to use.")
    p.add_argument("--out", required=True, help="Output directory for results & plots.")
    p.add_argument("--cov", default=None, help="Covariates file (optional).")
    p.add_argument("--pcs", type=int, default=None,
                   help="Number of genotype principal components (LD-pruned) added "
                        "as covariates. Default: 3 for Linear regression, GLM-PLINK2 "
                        "and SAIGE; 0 for FaST-LMM (kinship) and ML methods. "
                        "Use 0 to disable.")

    # FaST-LMM / linear options
    p.add_argument("--kinship", default=None,
                   help="Pre-computed kinship .npy with a companion .iid.tsv "
                        "(see the 'kinship' command). FaST-LMM only.")
    p.add_argument("--farmcpu-max-iter", type=int, default=10,
                   help="FarmCPU: maximum number of FEM/REM iterations (default 10).")
    p.add_argument("--peaks", action="store_true",
                   help="Clump significant markers into loci (gwas_loci.csv).")
    p.add_argument("--gtf", default=None,
                   help="GTF/GFF3 (gz ok): clump into loci and list candidate genes "
                        "(gwas_loci.csv, gwas_locus_genes.csv). Implies --peaks.")
    _add_peak_args(p)
    _add_kinship_method_arg(p)
    p.add_argument("--gb-goal", type=float, default=0,
                   help="RAM target in GB for reading genotypes in blocks "
                        "(FaST-LMM, linear regression). 0 = default: FaST-LMM "
                        "chooses itself, linear regression uses 0.1.")

    # ML options (RF/XGBoost/Ridge)
    p.add_argument("--test-size",   type=float, default=0.3)
    p.add_argument("--estimators",  type=int,   default=200)
    p.add_argument("--models",      type=int,   default=1, dest="models",
                   help="Number of repeated cross-validation runs "
                        "(fold count is derived from --test-size).")
    p.add_argument("--max-depth",   type=int,   default=3)
    p.add_argument("--alpha",       type=float, default=1.0, help="Ridge alpha.")
    p.add_argument("--jobs",        type=int,   default=-1, help="Parallel jobs (-1 = all).")
    p.add_argument("--aggregation", default="sum",
                   choices=["sum", "mean", "median", "max", "min"],
                   help="How to aggregate per-iteration scores.")

    # Plotting options
    p.add_argument("--no-plots",   action="store_true")
    p.add_argument("--plot-top-n", "--plot-limit", dest="plot_top_n",
                   type=float, default=0,
                   help="Plot only the first N result rows (0 = all markers). "
                        "Significance lines are always Bonferroni-based "
                        "(0.05/M and 1/M). --plot-limit is a deprecated alias.")
    p.add_argument("--region", default=None,
                   help="Plot region only, e.g. '1:1000000-2000000' or 'chr5'.")
    p.add_argument("--title-suffix", default=None)
    _add_common_args(p)
    p.set_defaults(func=cmd_gwas)


# ============================================================================
# Subcommand: batch-gwas
# ============================================================================

def cmd_batch_gwas(args: argparse.Namespace) -> int:
    from plantvarfilter.batch_gwas import run_batch_gwas_for_all_traits
    from plantvarfilter.gwas_pipeline import GWAS
    from plantvarfilter.helpers import HELPERS

    log = make_logger(args)
    bed_prefix = _bed_prefix(_abspath(args.bed))
    out_dir = _ensure_dir(args.out)
    args.pheno = _clean_pheno(args.pheno, out_dir)

    cov_path, _ = _prepare_pc_covariates(
        args.algo, args.pcs, bed_prefix, args.cov, out_dir, log)

    summary = run_batch_gwas_for_all_traits(
        gwas=GWAS(),
        helper=HELPERS(),
        bed_path=f"{bed_prefix}.bed",
        pheno_path=_abspath(args.pheno),
        cov_path=cov_path,
        algorithm=args.algo,
        out_dir=out_dir,
        log_fn=log,
        nr_jobs=args.jobs,
        gb_goal=args.gb_goal,
        train_size=1.0 - args.test_size,
        estimators=args.estimators,
        model_nr=args.models,
        max_depth=args.max_depth,
        aggregation_method=args.aggregation,
        snp_limit=args.snp_limit,
        alpha=args.alpha,
        kinship_path=_abspath(args.kinship),
        kinship_method=args.kinship_method,
    )
    _dump_json(summary)
    return _exit_ok("Batch GWAS complete.")


def _parser_batch_gwas(sp: argparse._SubParsersAction) -> None:
    p = sp.add_parser("batch-gwas", help="GWAS over every trait column.")
    p.add_argument("--bed",   required=True)
    p.add_argument("--pheno", required=True,
                   help="Multi-trait phenotype file: FID,IID,Trait1,Trait2,...")
    p.add_argument("--algo",  required=True, choices=GWAS_ALGORITHMS)
    p.add_argument("--out",   required=True)
    p.add_argument("--cov",   default=None)
    p.add_argument("--pcs", type=int, default=None,
                   help="Genotype PCs added as covariates (computed once for all "
                        "traits). Default: 3 for Linear regression, GLM-PLINK2 and "
                        "SAIGE; 0 otherwise. Use 0 to disable.")
    p.add_argument("--jobs",  type=int, default=-1)
    p.add_argument("--gb-goal", type=int, default=0)
    p.add_argument("--test-size",  type=float, default=0.3)
    p.add_argument("--estimators", type=int,   default=200)
    p.add_argument("--models",     type=int,   default=1,
                   help="Number of repeated cross-validation runs (ML methods).")
    p.add_argument("--max-depth",  type=int,   default=3)
    p.add_argument("--alpha",      type=float, default=1.0, help="Ridge alpha.")
    p.add_argument("--kinship",    default=None,
                   help="Pre-computed kinship matrix (FaST-LMM only).")
    _add_kinship_method_arg(p)
    p.add_argument("--aggregation", default="sum",
                   choices=["sum", "mean", "median", "max", "min"])
    p.add_argument("--snp-limit", type=int, default=None,
                   help="Plot only the first N result rows per trait "
                        "(all markers are always tested).")
    _add_common_args(p)
    p.set_defaults(func=cmd_batch_gwas)


# ============================================================================
# Subcommand: kinship
# ============================================================================

def cmd_kinship(args: argparse.Namespace) -> int:
    from plantvarfilter.population_structure import vanraden_grm

    log = make_logger(args)
    bed_prefix = _bed_prefix(_abspath(args.bed))
    out = _abspath(args.out)
    if not out.endswith(".npy"):
        out += ".npy"
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    grm = vanraden_grm(bed_prefix, out, min_maf=args.maf,
                       chrom_mapping=_build_chrom_mapping(bed_prefix), log=log)
    _dump_json({"kinship": out, "iid": out[:-4] + ".iid.tsv",
                "n_samples": int(grm.shape[0]),
                "mean_diagonal": round(float(grm.diagonal().mean()), 4)})
    return _exit_ok("Kinship matrix written.")


def _parser_kinship(sp: argparse._SubParsersAction) -> None:
    p = sp.add_parser("kinship",
                      help="VanRaden (2008) genomic relationship matrix for gwas --kinship.")
    p.add_argument("--bed", required=True, help="PLINK prefix or .bed file.")
    p.add_argument("--out", required=True, help="Output .npy (an .iid.tsv is written beside it).")
    p.add_argument("--maf", type=float, default=0.01, help="Minimum MAF of markers used.")
    _add_common_args(p)
    p.set_defaults(func=cmd_kinship)


# ============================================================================
# Subcommand: gwas-plot
# ============================================================================

def cmd_gwas_plot(args: argparse.Namespace) -> int:
    import pandas as pd
    from plantvarfilter.gwas_pipeline import GWAS

    log = make_logger(args)
    df = pd.read_csv(_abspath(args.gwas_csv))
    out_dir  = _ensure_dir(args.out) or os.getcwd()
    manh_png = os.path.join(out_dir, "manhatten_plot.png")
    qq_png   = os.path.join(out_dir, "qq_plot.png")

    gwas = GWAS()
    gwas.plot_gwas(
        df=df,
        limit=int(args.top_n),
        algorithm="PLINK2 GLM" if args.algo == "GLM-PLINK2" else args.algo,
        manhatten_plot_name=manh_png,
        qq_plot_name=qq_png,
        chrom_mapping={},
        region=args.region,
        region_only_csv=os.path.join(out_dir, "gwas_region.csv") if args.region else None,
        title_suffix=args.title_suffix,
    )
    _dump_json({"manhattan": manh_png, "qq": qq_png})
    return _exit_ok("Plots written.")


def _parser_gwas_plot(sp: argparse._SubParsersAction) -> None:
    p = sp.add_parser("gwas-plot", help="Manhattan + QQ from a GWAS results CSV.")
    p.add_argument("--gwas-csv", required=True)
    p.add_argument("--out",      required=True, help="Output directory.")
    p.add_argument("--algo",     default="FaST-LMM",
                   help="Algorithm label (used for axis/title).")
    p.add_argument("--top-n", "--limit", dest="top_n", type=float, default=0,
                   help="Plot only the first N rows of the CSV (0 = all markers). "
                        "--limit is a deprecated alias.")
    p.add_argument("--region", default=None)
    p.add_argument("--title-suffix", default=None)
    _add_common_args(p)
    p.set_defaults(func=cmd_gwas_plot)


# ============================================================================
# Subcommand: peaks
# ============================================================================

def cmd_peaks(args: argparse.Namespace) -> int:
    import pandas as pd
    from plantvarfilter.peaks import find_peaks

    log = make_logger(args)
    df = pd.read_csv(_abspath(args.gwas_csv))
    rename = {args.snp_col: "SNP", args.chr_col: "Chr", args.pos_col: "ChrPos", args.p_col: "PValue"}
    missing = [c for c in rename if c not in df.columns]
    if missing:
        raise ValueError(f"Columns not found in {args.gwas_csv}: {', '.join(missing)}")
    df = df.rename(columns=rename)
    out_prefix = _abspath(args.out) or os.path.splitext(_abspath(args.gwas_csv))[0]
    os.makedirs(os.path.dirname(out_prefix) or ".", exist_ok=True)
    bed = _bed_prefix(_abspath(args.bed)) if args.bed else None
    info = find_peaks(df, out_prefix, bed_prefix=bed, gtf=_abspath(args.gtf),
                      p1=args.clump_p1, p2=args.clump_p2, r2=args.clump_r2,
                      window_kb=args.clump_kb, flank_kb=args.flank_kb, log=log)
    _dump_json(info)
    return _exit_ok(f"{info['n_loci']} loci written.")


def _parser_peaks(sp: argparse._SubParsersAction) -> None:
    p = sp.add_parser("peaks", help="Clump GWAS hits into loci and list candidate genes.")
    p.add_argument("--gwas-csv", required=True, help="Association results (CSV).")
    p.add_argument("--bed", default=None,
                   help="PLINK prefix for LD (r2); without it loci are formed by distance only.")
    p.add_argument("--gtf", default=None, help="GTF/GFF3 (gz ok) for candidate genes.")
    p.add_argument("--out", default=None, help="Output prefix (default: next to --gwas-csv).")
    p.add_argument("--snp-col", default="SNP")
    p.add_argument("--chr-col", default="Chr")
    p.add_argument("--pos-col", default="ChrPos")
    p.add_argument("--p-col", default="PValue")
    _add_peak_args(p)
    _add_common_args(p)
    p.set_defaults(func=cmd_peaks)


# ============================================================================
# Subcommand: annotate
# ============================================================================

def cmd_annotate(args: argparse.Namespace) -> int:
    import pandas as pd
    from plantvarfilter.annotation_utils import Annotator

    df = pd.read_csv(_abspath(args.gwas_csv))

    ann = Annotator()
    ann.load_gtf_or_gff(_abspath(args.gtf))
    ann.build_index()

    out_csv = _abspath(args.out) or os.path.splitext(_abspath(args.gwas_csv))[0] + "_annotated.csv"
    written = ann.annotate_and_save(
        gwas_df=df,
        out_csv=out_csv,
        window_kb=args.window_kb,
        chr_col=args.chr_col,
        pos_col=args.pos_col,
    )
    _dump_json({"annotated_csv": written})
    return _exit_ok("Annotation written.")


def _parser_annotate(sp: argparse._SubParsersAction) -> None:
    p = sp.add_parser("annotate", help="Annotate GWAS CSV against a GTF/GFF.")
    p.add_argument("--gwas-csv", required=True)
    p.add_argument("--gtf",      required=True, help="GTF or GFF (gz ok).")
    p.add_argument("--out",      default=None,  help="Output CSV path.")
    p.add_argument("--window-kb", type=int, default=50)
    p.add_argument("--chr-col",  default="Chr")
    p.add_argument("--pos-col",  default="ChrPos")
    _add_common_args(p)
    p.set_defaults(func=cmd_annotate)


# ============================================================================
# Subcommand: predict
# ============================================================================

PREDICT_MODELS = ["LMM", "GBLUP", "RandomForest", "XGBoost", "Ridge"]


def cmd_predict(args: argparse.Namespace) -> int:
    from plantvarfilter.genomic_prediction_pipeline import GenomicPrediction

    log = make_logger(args)
    bed_prefix = _bed_prefix(_abspath(args.bed))
    bed_path   = f"{bed_prefix}.bed"
    out_dir    = _ensure_dir(args.out) or os.getcwd()
    out_csv    = os.path.join(out_dir, args.out_name or "gp_predictions.csv")
    args.pheno = _clean_pheno(args.pheno, out_dir)

    _, _, bed_fixed, pheno, chrom_mapping = _load_bed_pheno(
        bed_prefix, _abspath(args.pheno))

    gp = GenomicPrediction()

    if args.model == "LMM":
        df = gp.run_lmm_gp(
            bed_fixed=bed_fixed, pheno=pheno,
            genomic_predict_name=out_csv,
            model_nr=args.models, add_log=log,
            bed_file=bed_path, chrom_mapping=chrom_mapping,
        )
    elif args.model == "GBLUP":
        df = gp.run_gp_gblup(
            bed_fixed=bed_fixed, pheno=pheno, bed_file=bed_path,
            test_size=args.test_size, genomic_predict_name=out_csv,
            chrom_mapping=chrom_mapping, add_log=log, model_nr=args.models,
        )
    elif args.model == "RandomForest":
        df = gp.run_gp_rf(
            bed_fixed=bed_fixed, pheno=pheno, bed_file=bed_path,
            test_size=args.test_size, estimators=args.estimators,
            genomic_predict_name=out_csv, chrom_mapping=chrom_mapping,
            add_log=log, model_nr=args.models, nr_jobs=args.jobs,
        )
    elif args.model == "XGBoost":
        df = gp.run_gp_xg(
            bed_fixed=bed_fixed, pheno=pheno, bed_file=bed_path,
            test_size=args.test_size, estimators=args.estimators,
            genomic_predict_name=out_csv, chrom_mapping=chrom_mapping,
            add_log=log, model_nr=args.models,
            max_dep_set=args.max_depth, nr_jobs=args.jobs,
        )
    elif args.model == "Ridge":
        df = gp.run_gp_ridge(
            bed_fixed=bed_fixed, pheno=pheno, bed_file=bed_path,
            test_size=args.test_size, alpha=args.alpha,
            genomic_predict_name=out_csv, chrom_mapping=chrom_mapping,
            add_log=log, model_nr=args.models,
        )
    else:
        raise ValueError(f"Unknown model: {args.model}")

    # Optional plots
    if not args.no_plots:
        ba_png = os.path.join(out_dir, "Bland_Altman_plot.png")
        sc_png = os.path.join(out_dir, "GP_scatter_plot.png")
        try:
            gp.plot_gp(df, ba_png, args.model)
            gp.plot_gp_scatter(df, sc_png, args.model)
        except Exception as e:
            log(f"Plotting skipped: {e}", warn=True)

    result = {
        "predictions_csv": out_csv,
        "rows":           int(len(df)) if df is not None else 0,
    }
    if args.model == "GBLUP":
        import pandas as pd
        vc_path = gp._companion_path(out_csv, "_variance_components")
        result["variance_components"] = pd.read_csv(vc_path).iloc[0].to_dict()
        result["marker_effects_csv"] = gp._companion_path(out_csv, "_marker_effects")
    _dump_json(result)
    return _exit_ok(f"Genomic prediction ({args.model}) complete.")


def _parser_predict(sp: argparse._SubParsersAction) -> None:
    p = sp.add_parser("predict", help="Genomic prediction (GEBVs).")
    p.add_argument("--bed",   required=True)
    p.add_argument("--pheno", required=True)
    p.add_argument("--model", required=True, choices=PREDICT_MODELS)
    p.add_argument("--out",   required=True, help="Output directory.")
    p.add_argument("--out-name", default=None,
                   help="Output CSV filename (default: gp_predictions.csv).")
    p.add_argument("--test-size",  type=float, default=0.3)
    p.add_argument("--estimators", type=int,   default=200)
    p.add_argument("--models",     type=int,   default=5,
                   help="Number of repeated cross-validation runs "
                        "(fold count is derived from --test-size).")
    p.add_argument("--max-depth",  type=int,   default=3,
                   help="XGBoost maximum tree depth.")
    p.add_argument("--alpha",      type=float, default=1.0,
                   help="Fixed Ridge penalty. For a penalty estimated by REML "
                        "(lambda = s2_e/s2_u) use --model GBLUP.")
    p.add_argument("--jobs",       type=int,   default=-1)
    p.add_argument("--no-plots",   action="store_true")
    _add_common_args(p)
    p.set_defaults(func=cmd_predict)


# ============================================================================
# Subcommand: ld-decay
# ============================================================================

def cmd_ld_decay(args: argparse.Namespace) -> int:
    from plantvarfilter.ld_utils import LDAnalyzer

    out_prefix = _abspath(args.out)
    _ensure_dir(os.path.dirname(out_prefix))

    ana = LDAnalyzer()
    res = ana.ld_decay(
        out_prefix=out_prefix,
        bfile_prefix=_bed_prefix(_abspath(args.bed)) if args.bed else None,
        vcf_path=_abspath(args.vcf),
        window_kb=args.window_kb,
        window_snps=args.window_snps,
        max_dist_kb=args.max_dist_kb,
        min_r2=args.min_r2,
        region=args.region,
        keep_samples=_abspath(args.keep_samples),
    )
    _dump_json(res)
    return _exit_ok("LD decay computed.")


def _parser_ld_decay(sp: argparse._SubParsersAction) -> None:
    p = sp.add_parser("ld-decay", help="LD decay (mean r^2 vs distance).")
    src = p.add_mutually_exclusive_group(required=True)
    src.add_argument("--bed", help="PLINK prefix.")
    src.add_argument("--vcf", help="VCF as input (PLINK will read it directly).")
    p.add_argument("--out", required=True, help="Output prefix.")
    p.add_argument("--window-kb",   type=int,   default=500)
    p.add_argument("--window-snps", type=int,   default=5000)
    p.add_argument("--max-dist-kb", type=int,   default=1000)
    p.add_argument("--min-r2",      type=float, default=0.1)
    p.add_argument("--region", default=None)
    p.add_argument("--keep-samples", default=None)
    _add_common_args(p)
    p.set_defaults(func=cmd_ld_decay)


# ============================================================================
# Subcommand: ld-heatmap
# ============================================================================

def cmd_ld_heatmap(args: argparse.Namespace) -> int:
    from plantvarfilter.ld_utils import LDAnalyzer

    out_prefix = _abspath(args.out)
    _ensure_dir(os.path.dirname(out_prefix))

    ana = LDAnalyzer()
    res = ana.ld_heatmap(
        out_prefix=out_prefix,
        bfile_prefix=_bed_prefix(_abspath(args.bed)) if args.bed else None,
        vcf_path=_abspath(args.vcf),
        region=args.region,
        window_snps=args.window_snps,
        min_r2=args.min_r2,
        keep_samples=_abspath(args.keep_samples),
        max_snps_for_plot=args.max_snps,
    )
    _dump_json(res)
    return _exit_ok("LD heatmap written.")


def _parser_ld_heatmap(sp: argparse._SubParsersAction) -> None:
    p = sp.add_parser("ld-heatmap", help="LD heatmap (square r^2 matrix).")
    src = p.add_mutually_exclusive_group(required=True)
    src.add_argument("--bed", help="PLINK prefix.")
    src.add_argument("--vcf", help="VCF input.")
    p.add_argument("--out", required=True, help="Output prefix.")
    p.add_argument("--region", default=None,
                   help="Region to plot, e.g. '1:1000000-2000000'.")
    p.add_argument("--window-snps", type=int,   default=1000)
    p.add_argument("--min-r2",      type=float, default=0.0)
    p.add_argument("--max-snps",    type=int,   default=500,
                   help="Down-sample to this many SNPs for plotting.")
    p.add_argument("--keep-samples", default=None)
    _add_common_args(p)
    p.set_defaults(func=cmd_ld_heatmap)


# ============================================================================
# Subcommand: pangenome
# ============================================================================

def cmd_pangenome(args: argparse.Namespace) -> int:
    from plantvarfilter.pangenome_builder import build_pangenome_graph

    log = make_logger(args)
    res = build_pangenome_graph(
        assemblies_input=_abspath(args.assemblies),
        output_dir=_ensure_dir(args.out),
        mode=args.mode,
        subset_n=args.subset_n,
        threads=args.threads,
        minigraph_preset=args.preset,
        backbone_strategy=args.backbone_strategy,
        backbone=_abspath(args.backbone) if args.backbone else None,
        logger=log,
        vg_gzip_only=args.vg_gzip_only,
    )
    _dump_json(res)
    return _exit_ok("Pangenome graph built.")


def _parser_pangenome(sp: argparse._SubParsersAction) -> None:
    p = sp.add_parser(
        "pangenome",
        help="Build a graph-based pangenome from multiple genome assemblies.",
    )
    p.add_argument(
        "--assemblies",
        required=True,
        help="Directory containing assembly FASTAs or another assembly input accepted by the builder.",
    )
    p.add_argument("--out", required=True, help="Output directory.")
    p.add_argument("--mode", choices=["full", "fast"], default="full")
    p.add_argument(
        "--subset-n",
        type=int,
        default=25,
        help="Maximum number of selected assemblies in fast mode (default: 25).",
    )
    p.add_argument("--threads", type=int, default=8)
    p.add_argument("--preset", default="ggs", help="Minigraph preset passed through the graph builder.")
    p.add_argument(
        "--backbone-strategy",
        choices=["largest", "first"],
        default="largest",
        help="Automatic backbone selection strategy when --backbone is not supplied.",
    )
    p.add_argument(
        "--backbone",
        default=None,
        help="Explicit backbone assembly FASTA. Overrides automatic backbone selection.",
    )
    p.add_argument(
        "--vg-gzip-only",
        action="store_true",
        help="Keep only the gzip-compressed VG output when supported by the builder.",
    )
    _add_common_args(p)
    p.set_defaults(func=cmd_pangenome)


# ============================================================================
# Subcommand: graph-genotype
# ============================================================================

def cmd_graph_genotype(args: argparse.Namespace) -> int:
    from plantvarfilter.pangenome_module.graph_genotyping import (
        genotype_pangenome_graph,
        load_sample_manifest,
    )

    log = make_logger(args)
    samples = load_sample_manifest(_abspath(args.samples))

    res = genotype_pangenome_graph(
        graph_path=_abspath(args.graph),
        samples=samples,
        output_dir=_ensure_dir(args.out),
        reference_paths=args.reference_paths,
        threads=args.threads,
        min_mapq=args.min_mapq,
        min_base_quality=args.min_base_quality,
        ploidy=args.ploidy,
        keep_raw_gam=not args.no_keep_raw_gam,
        keep_raw_vcf=args.keep_raw_vcf,
        logger=log,
    )

    _dump_json(res)
    return _exit_ok(f"Graph genotyping complete: {res.cohort_vcf_gz}")


def _parser_graph_genotype(sp: argparse._SubParsersAction) -> None:
    p = sp.add_parser(
        "graph-genotype",
        help="Map short reads to a pangenome graph and produce a cohort VCF.",
    )
    p.add_argument(
        "--graph",
        required=True,
        help="Input pangenome graph in GFA, VG, or GBZ form supported by the graph-genotyping module.",
    )
    p.add_argument(
        "--samples",
        required=True,
        help="Tab-delimited sample manifest with sample_id, read1, and optional read2 columns.",
    )
    p.add_argument(
        "--reference-paths",
        nargs="+",
        required=True,
        help="Explicit graph reference/backbone path names defining VCF coordinates.",
    )
    p.add_argument("--out", required=True, help="Output directory.")
    p.add_argument("--threads", type=int, default=8)
    p.add_argument("--min-mapq", type=int, default=0)
    p.add_argument("--min-base-quality", type=int, default=0)
    p.add_argument("--ploidy", type=int, choices=[1, 2], default=2)
    p.add_argument(
        "--no-keep-raw-gam",
        action="store_true",
        help="Delete raw/intermediate GAM files after successful sample genotyping.",
    )
    p.add_argument(
        "--keep-raw-vcf",
        action="store_true",
        help="Keep uncompressed raw per-sample and graph-site VCF intermediates.",
    )
    _add_common_args(p)
    p.set_defaults(func=cmd_graph_genotype)


# ============================================================================
# Top-level dispatcher
# ============================================================================

def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="plantomicsgwas",
        description="Headless CLI for the PlantOmicsGWAS / plantvarfilter pipeline.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=(
            "Examples:\n"
            "  plantomicsgwas ref-index --fasta ref.fa --out ref/\n"
            "  plantomicsgwas vcf-qc    --vcf calls.vcf.gz --out-json qc.json\n"
            "  plantomicsgwas vcf2bed   --vcf calls.vcf.gz --out data --maf 0.05\n"
            "  plantomicsgwas gwas      --bed data --pheno pheno.txt "
            "--algo FaST-LMM --out results/\n"
            "  plantomicsgwas pangenome --assemblies assemblies/ --out pan/\n"
            "  plantomicsgwas graph-genotype --graph pan/pangenome.gfa "
            "--samples samples.tsv --reference-paths chr1 chr2 --out graph_calls/\n"
        ),
    )
    parser.add_argument("--version", action="store_true",
                        help="Print package version and exit.")

    sp = parser.add_subparsers(dest="subcommand", metavar="<subcommand>")

    _parser_ref_index(sp)
    _parser_fastq_qc(sp)
    _parser_align(sp)
    _parser_preprocess_bam(sp)
    _parser_call(sp)
    _parser_vcf_prep(sp)
    _parser_vcf_qc(sp)
    _parser_vcf2bed(sp)
    _parser_gwas(sp)
    _parser_batch_gwas(sp)
    _parser_kinship(sp)
    _parser_gwas_plot(sp)
    _parser_annotate(sp)
    _parser_peaks(sp)
    _parser_predict(sp)
    _parser_ld_decay(sp)
    _parser_ld_heatmap(sp)
    _parser_pangenome(sp)
    _parser_graph_genotype(sp)

    return parser

def main(argv: Optional[List[str]] = None) -> int:
    # Make the engine's logging.info() messages visible by default.
    logging.basicConfig(
        level=logging.INFO,
        format="[%(levelname)s] %(message)s",
        stream=sys.stdout,
    )

    parser = _build_parser()
    args = parser.parse_args(argv)

    if getattr(args, "version", False):
        try:
            from plantvarfilter import __version__
            print(__version__)
        except Exception:
            print("unknown")
        return 0

    if not getattr(args, "subcommand", None):
        parser.print_help(sys.stderr)
        return 1

    try:
        return args.func(args)
    except KeyboardInterrupt:
        sys.stderr.write("\n[ABORT] Interrupted by user.\n")
        return 130
    except Exception as e:
        return _exit_err(e, debug=getattr(args, "debug", False))


if __name__ == "__main__":
    sys.exit(main())