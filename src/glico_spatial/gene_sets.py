"""Gene-set scoring per spot and spatial LOESS smoothing of the scores."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
from anndata import AnnData
from scipy import sparse

from .preprocess import R_DIR, run_r


def read_gmt(path: Path) -> dict[str, list[str]]:
    """Read a GMT file: set name, description, then one gene per tab-separated field."""
    gene_sets: dict[str, list[str]] = {}
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            parts = line.rstrip("\n\r").split("\t")
            if len(parts) < 3 or not parts[0]:
                continue
            gene_sets[parts[0]] = [g for g in parts[2:] if g]
    return gene_sets


def geseca_scores(adata: AnnData, gene_sets: dict[str, list[str]]) -> pd.DataFrame:
    """Per-spot GESECA-style scores.

    The score of a set is the sum of the (normalised, scaled) expression of its genes
    divided by sqrt(n_genes), then centred on the median and divided by the SD.
    Genes absent from ``adata`` are ignored; sets with no genes left are skipped.
    """
    present = set(adata.var_names)
    scores = {}
    for name, genes in gene_sets.items():
        genes = [g for g in genes if g in present]
        if not genes:
            continue
        X = adata[:, genes].X
        total = np.asarray(X.sum(axis=1)).ravel() if sparse.issparse(X) else X.sum(axis=1)
        score = np.asarray(total, dtype=float) / np.sqrt(len(genes))
        sd = score.std()
        scores[name] = (score - np.median(score)) / sd if sd > 0 else score * 0.0
    return pd.DataFrame(scores, index=adata.obs_names)


def loess_smooth(coords: np.ndarray, values: pd.DataFrame, span: float, rscript: str,
                 workdir: Path, normalize: bool = True) -> pd.DataFrame:
    """2-D LOESS smoothing of every column of ``values`` over the spot coordinates.

    Runs R/smooth_scores.R (``loess(score ~ x * y, span = span)``). With ``normalize``
    the smoothed values are rescaled to [0, 1].
    """
    workdir.mkdir(parents=True, exist_ok=True)
    column = "normalized_score" if normalize else "smoothed_score"
    out = {}
    for name in values.columns:
        safe = "".join(c if c.isalnum() or c in "._-" else "_" for c in name)
        inp, res = workdir / f"{safe}_input.csv", workdir / f"{safe}_smoothed.csv"
        pd.DataFrame({"x": coords[:, 0], "y": coords[:, 1],
                      "score": values[name].to_numpy()}).to_csv(inp, index=False)
        run_r(rscript, R_DIR / "smooth_scores.R", inp, res, span)
        out[name] = pd.read_csv(res)[column].to_numpy()
    return pd.DataFrame(out, index=values.index)


def module_scores(adata: AnnData, gene_sets: dict[str, list[str]], ctrl_size: int = 100,
                  n_bins: int = 24, random_state: int = 1) -> pd.DataFrame:
    """Seurat-style module scores (mean of the set minus expression-matched controls)."""
    present = set(adata.var_names)
    out = {}
    for name, genes in gene_sets.items():
        genes = [g for g in genes if g in present]
        if not genes:
            continue
        sc.tl.score_genes(adata, genes, ctrl_size=ctrl_size, n_bins=n_bins,
                          random_state=random_state, score_name="_module_tmp")
        out[name] = adata.obs.pop("_module_tmp").to_numpy()
    return pd.DataFrame(out, index=adata.obs_names)
