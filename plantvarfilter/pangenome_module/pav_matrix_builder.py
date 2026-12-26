import os
import warnings
from typing import Dict, List, Mapping, Optional, Set, Tuple

import numpy as np
import pandas as pd


# ----------------------------------------------------------------------
# Orthogroup-based gene PAV (recommended)
# ----------------------------------------------------------------------

class OrthogroupPAVBuilder:
    """
    Gene presence/absence and copy number from OrthoFinder orthogroups.

    Gene IDs are assigned independently by each genome annotation, so the
    same gene has different IDs in different accessions and identical IDs
    do not mean the same gene. Orthogroups group the genes of all
    accessions that descend from one ancestral gene, which makes presence
    and absence comparable across genomes.

    Accepted inputs (from an OrthoFinder ``Orthogroups/`` directory):

    - ``Orthogroups.GeneCount.tsv``: copy number per accession;
    - ``Orthogroups.tsv``: comma-separated gene lists per accession;
    - optionally ``Orthogroups_UnassignedGenes.tsv``: genes in no
      orthogroup, each kept as a single-accession group.

    Columns are accessions (OrthoFinder uses the proteome file names); a
    ``sample_map`` renames them to the sample IDs of the phenotype file.

    :meth:`build` returns a samples x orthogroups 0/1 PAV matrix,
    :attr:`copy_number_` holds the copy-number matrix, and
    :attr:`annotation_` classifies each orthogroup as core (all samples),
    soft-core (>= ``soft_core_fraction``), shell or private (one sample).
    """

    def __init__(
        self,
        orthogroups_path: str,
        unassigned_path: Optional[str] = None,
        sample_map: Optional[Mapping[str, str]] = None,
        samples: Optional[List[str]] = None,
        soft_core_fraction: float = 0.95,
    ):
        self.orthogroups_path = orthogroups_path
        self.unassigned_path = unassigned_path
        self.sample_map = dict(sample_map or {})
        self.samples = list(samples) if samples else None
        if not 0.0 < float(soft_core_fraction) <= 1.0:
            raise ValueError("soft_core_fraction must be in (0, 1].")
        self.soft_core_fraction = float(soft_core_fraction)
        self.copy_number_: Optional[pd.DataFrame] = None
        self.annotation_: Optional[pd.DataFrame] = None

    @staticmethod
    def _count_genes(cell) -> int:
        if cell is None or (isinstance(cell, float) and np.isnan(cell)):
            return 0
        text = str(cell).strip()
        if not text:
            return 0
        return len([g for g in text.split(",") if g.strip()])

    def _read_table(self, path: str) -> pd.DataFrame:
        if not os.path.isfile(path):
            raise FileNotFoundError(f"Orthogroup table not found: {path}")
        df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
        if df.shape[1] < 2 or df.columns[0] != "Orthogroup":
            raise ValueError(
                f"{path} is not an OrthoFinder orthogroup table "
                "(first column must be 'Orthogroup')."
            )
        df = df.set_index("Orthogroup")
        df.index = df.index.astype(str)
        if df.index.duplicated().any():
            raise ValueError(f"Duplicate orthogroup IDs in {path}.")
        return df.drop(columns=[c for c in ("Total",) if c in df.columns])

    def _counts(self, df: pd.DataFrame) -> pd.DataFrame:
        """Copy-number table (orthogroups x accessions) from either format."""
        numeric = df.apply(pd.to_numeric, errors="coerce")
        if not numeric.isna().any().any():
            return numeric.astype(int)
        return df.apply(lambda col: col.map(self._count_genes)).astype(int)

    def build(self) -> pd.DataFrame:
        counts = self._counts(self._read_table(self.orthogroups_path))

        if self.unassigned_path:
            un = self._read_table(self.unassigned_path)
            un = un.reindex(columns=counts.columns, fill_value="")
            counts = pd.concat([counts, self._counts(un)])
            counts = counts[~counts.index.duplicated(keep="first")]

        counts = counts.rename(columns=self.sample_map)
        if counts.columns.duplicated().any():
            raise ValueError("Duplicate sample names after applying sample_map.")

        if self.samples is not None:
            missing = [s for s in self.samples if s not in counts.columns]
            if missing:
                raise ValueError("Samples not found in the orthogroup table: "
                                 + ", ".join(missing))
            counts = counts[self.samples]

        cn = counts.T.astype(np.int32)
        cn.index.name = "Sample"
        cn = cn.loc[:, cn.sum(axis=0) > 0]

        pav = (cn > 0).astype(np.int8)
        n = pav.shape[0]
        present = pav.sum(axis=0)
        category = np.where(
            present == n, "core",
            np.where(present >= np.ceil(self.soft_core_fraction * n), "soft_core",
                     np.where(present == 1, "private", "shell")))
        self.annotation_ = pd.DataFrame({
            "marker": pav.columns,
            "n_present": present.to_numpy(),
            "n_absent": (n - present).to_numpy(),
            "max_copies": cn.max(axis=0).to_numpy(),
            "variable_copy_number": (cn.where(cn > 0).nunique(axis=0) > 1).to_numpy(),
            "category": category,
            "variant_class": "PAV",
        })
        self.copy_number_ = cn
        return pav

    def build_matrix(self) -> pd.DataFrame:
        return self.build()

    def save(self, pav_path: str, copy_number_path: Optional[str] = None,
             annotation_path: Optional[str] = None) -> str:
        pav = self.build()
        pav.to_csv(pav_path)
        if copy_number_path:
            self.copy_number_.to_csv(copy_number_path)
        if annotation_path:
            self.annotation_.to_csv(annotation_path, sep="\t", index=False)
        return pav_path


# ----------------------------------------------------------------------
# Gene-ID based PAV (release 1.0.3, kept for compatibility)
# ----------------------------------------------------------------------

class GenePresenceAbsenceBuilder:
    """
    Gene PAV from per-sample GFF/GTF files, matched by gene ID.

    This is only meaningful when all annotations share one gene-ID space
    (for example, genes lifted over from a common reference). Independently
    annotated genomes use different IDs for the same gene; for them use
    :class:`OrthogroupPAVBuilder`. A warning is issued when the IDs look
    assembly-specific (most genes found in only one sample).
    """

    def __init__(
        self,
        gff_dir: str,
        sample_list: Optional[str] = None,
        gene_id_field: str = "ID",
        max_genes: Optional[int] = None,
        sort_genes: bool = True,
        private_warning_fraction: float = 0.5,
    ):
        self.gff_dir = gff_dir
        self.sample_list = sample_list
        self.gene_id_field = gene_id_field
        self.max_genes = max_genes
        self.sort_genes = sort_genes
        self.private_warning_fraction = private_warning_fraction

        self.samples = self._load_samples()

    def _load_samples(self) -> List[str]:
        if self.sample_list:
            with open(self.sample_list, "r", encoding="utf-8") as f:
                return [line.strip() for line in f if line.strip()]

        samples = []
        for fname in sorted(os.listdir(self.gff_dir)):
            if fname.endswith(".gff"):
                samples.append(fname[:-4])
            elif fname.endswith(".gff3"):
                samples.append(fname[:-5])
            elif fname.endswith(".gtf"):
                samples.append(fname[:-4])
        return samples

    def _find_gff(self, sample: str) -> str:
        for ext in (".gff", ".gff3", ".gtf"):
            path = os.path.join(self.gff_dir, sample + ext)
            if os.path.exists(path):
                return path
        raise FileNotFoundError(f"No GFF/GTF found for sample: {sample}")

    def _extract_gene_id(self, attributes: str) -> Optional[str]:
        key = self.gene_id_field + "="
        gtf_key = self.gene_id_field + " "
        for field in attributes.split(";"):
            field = field.strip()
            if field.startswith(key):
                val = field.split("=", 1)[1].strip()
                return val if val else None
            if field.startswith(gtf_key):
                val = field.split(" ", 1)[1].strip().strip('"')
                return val if val else None
        return None

    def _parse_gff(self, gff_path: str) -> Set[str]:
        genes: Set[str] = set()
        with open(gff_path, "r", encoding="utf-8", errors="replace") as f:
            for line in f:
                if not line or line.startswith("#"):
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 9:
                    continue
                if parts[2] != "gene":
                    continue

                gid = self._extract_gene_id(parts[8])
                if gid:
                    genes.add(gid)
                    if self.max_genes is not None and len(genes) >= self.max_genes:
                        break
        return genes

    def build_matrix(self) -> pd.DataFrame:
        records: List[Tuple[str, str]] = []
        gene_seen: Set[str] = set()

        for sample in self.samples:
            gff_path = self._find_gff(sample)
            genes = self._parse_gff(gff_path)

            for gene in genes:
                records.append((sample, gene))
                gene_seen.add(gene)

            if self.max_genes is not None and len(gene_seen) >= self.max_genes:
                break

        if not records:
            out = pd.DataFrame(index=pd.Index(self.samples, name="Sample"))
            return out

        df = pd.DataFrame(records, columns=["Sample", "Gene"])
        df["PAV"] = 1

        pav = (
            df.pivot_table(
                index="Sample",
                columns="Gene",
                values="PAV",
                aggfunc="max",
                fill_value=0,
            )
            .reindex(self.samples, fill_value=0)
            .astype(np.int8)
        )

        pav.index.name = "Sample"
        if self.sort_genes:
            pav = pav.sort_index(axis=1)

        if pav.shape[0] > 1 and pav.shape[1] > 0:
            private = float((pav.sum(axis=0) == 1).mean())
            if private > self.private_warning_fraction:
                warnings.warn(
                    f"{private:.0%} of gene IDs occur in only one sample. Gene IDs "
                    "appear to be assembly-specific, so this PAV matrix does not "
                    "compare the same genes across samples. Use orthogroups "
                    "(OrthogroupPAVBuilder) for independently annotated genomes.",
                    UserWarning,
                    stacklevel=2,
                )

        return pav

    def save_matrix(self, out_path: str) -> str:
        df = self.build_matrix()
        df.to_csv(out_path)
        return out_path