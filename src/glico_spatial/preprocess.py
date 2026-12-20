"""Loading and normalising a Visium (Space Ranger) sample."""

from __future__ import annotations

import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
from anndata import AnnData
from scipy import sparse

R_DIR = Path(__file__).resolve().parents[2] / "R"


def load_visium(outs_dir: Path, mt_prefix: str = "MT-") -> AnnData:
    """Read a Space Ranger ``outs`` folder and add QC metrics."""
    adata = sc.read_visium(outs_dir)
    adata.var_names_make_unique()
    adata.var["mt"] = adata.var_names.str.startswith(mt_prefix)
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], inplace=True)
    adata.obsm["spatial"] = adata.obsm["spatial"].astype(float)
    return adata


def normalize_log(adata: AnnData, n_top_genes: int = 2000) -> AnnData:
    """Library-size normalisation, log1p and scaling; all genes are kept."""
    adata.layers["counts"] = adata.X.copy()
    sc.pp.normalize_total(adata)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, flavor="seurat", n_top_genes=n_top_genes)
    sc.pp.scale(adata)
    return adata


def normalize_pearson(adata: AnnData, n_top_genes: int = 3000) -> AnnData:
    """Analytic Pearson residuals on the top variable genes (Lause et al. 2021).

    Only the selected genes are kept, so genes outside the variable set are not
    available to later steps.
    """
    sc.experimental.pp.highly_variable_genes(adata, flavor="pearson_residuals",
                                             n_top_genes=n_top_genes)
    adata = adata[:, adata.var["highly_variable"]].copy()
    adata.layers["counts"] = adata.X.copy()
    adata.layers["sqrt_norm"] = np.sqrt(sc.pp.normalize_total(adata, inplace=False)["X"])
    sc.experimental.pp.normalize_pearson_residuals(adata)
    sc.pp.filter_genes(adata, min_cells=1)
    return adata


def normalize_sctransform(adata: AnnData, rscript: str, workdir: Path) -> AnnData:
    """SCTransform through R/sctransform.R; keeps the genes Seurat returns in scale.data."""
    workdir.mkdir(parents=True, exist_ok=True)
    counts = adata.X.toarray() if sparse.issparse(adata.X) else np.asarray(adata.X)
    counts_csv, meta_csv, out_csv = (workdir / n for n in ("counts.csv", "meta.csv", "scale_data.csv"))
    pd.DataFrame(counts.T, index=adata.var_names, columns=adata.obs_names).to_csv(counts_csv)
    adata.obs[["total_counts", "n_genes_by_counts"]].to_csv(meta_csv)
    run_r(rscript, R_DIR / "sctransform.R", counts_csv, meta_csv, out_csv)
    scaled = pd.read_csv(out_csv, index_col=0)
    adata = adata[:, adata.var_names.isin(scaled.index)].copy()
    adata.layers["counts"] = adata.X.copy()
    adata.X = scaled.loc[adata.var_names, adata.obs_names].to_numpy().T
    return adata


def embed_and_cluster(adata: AnnData, resolution: float = 1.0, random_state: int = 0,
                      tsne: bool = False) -> AnnData:
    """PCA, kNN graph, UMAP (optionally t-SNE) and Leiden clusters in ``obs['clusters']``."""
    sc.pp.pca(adata, random_state=random_state)
    sc.pp.neighbors(adata, random_state=random_state)
    sc.tl.umap(adata, random_state=random_state)
    if tsne:
        sc.tl.tsne(adata, random_state=random_state)
    sc.tl.leiden(adata, key_added="clusters", resolution=resolution, random_state=random_state)
    return adata


def run_r(rscript: str, script: Path, *args) -> subprocess.CompletedProcess:
    """Run an R script and raise with its stderr if it fails."""
    cmd = [rscript, str(script), *map(str, args)]
    try:
        result = subprocess.run(cmd, capture_output=True, text=True)
    except FileNotFoundError as exc:
        raise RuntimeError(
            f"Rscript not found ({rscript!r}). Install R or set 'rscript' in the config."
        ) from exc
    if result.returncode != 0:
        raise RuntimeError(f"{script.name} failed ({result.returncode}):\n{result.stderr}")
    return result
