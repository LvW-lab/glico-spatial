"""Differential expression between spot groups, preranked GSEA and sample integration."""

from __future__ import annotations

from pathlib import Path
from typing import Mapping, Optional, Sequence

import anndata as ad
import pandas as pd
import scanpy as sc
from anndata import AnnData


def rank_genes(adata: AnnData, groupby: str, group: str, reference: str,
               method: str = "t-test") -> pd.DataFrame:
    """Genes ranked between two values of ``obs[groupby]`` (``group`` vs ``reference``)."""
    labels = adata.obs[groupby].astype(str)
    for g in (group, reference):
        if not (labels == g).any():
            raise ValueError(f"no spots with {groupby} == {g!r}")
    sub = adata[labels.isin([group, reference]).to_numpy()].copy()
    sub.obs[groupby] = sub.obs[groupby].astype(str).astype("category")
    sc.tl.rank_genes_groups(sub, groupby=groupby, groups=[group], reference=reference, method=method)
    return sc.get.rank_genes_groups_df(sub, group=group)


def prerank_gsea(ranked: pd.DataFrame, gene_sets: Path, outdir: Path, permutations: int = 1000,
                 min_size: int = 15, max_size: int = 500, seed: int = 6, threads: int = 4) -> pd.DataFrame:
    """Preranked GSEA (gseapy) on the ``scores`` of a ``rank_genes`` table."""
    import gseapy as gp

    rnk = ranked[["names", "scores"]].dropna().drop_duplicates("names")
    res = gp.prerank(rnk=rnk, gene_sets=str(gene_sets), outdir=str(outdir), permutation_num=permutations,
                     min_size=min_size, max_size=max_size, seed=seed, threads=threads,
                     no_plot=True, verbose=False)
    return res.res2d


def integrate(adatas: Mapping[str, AnnData], resolution: float = 1.0, random_state: int = 0) -> AnnData:
    """Scanorama batch correction of several samples, then a joint UMAP and Leiden clusters.

    Samples are restricted to their shared genes. ``obs['library_id']`` holds the key of
    each sample and the per-sample spatial images are kept in ``uns['spatial']``.
    """
    import scanorama

    keys = list(adatas)
    shared = sorted(set.intersection(*(set(a.var_names) for a in adatas.values())))
    if not shared:
        raise ValueError("the samples share no genes")
    parts = []
    for key in keys:
        a = adatas[key][:, shared].copy()
        a.obs_names = [f"{n}-{key}" for n in a.obs_names]
        parts.append(a)
    corrected = scanorama.correct_scanpy(parts, return_dimred=True)
    for orig, corr in zip(parts, corrected):
        corr.obs = orig.obs.copy()
        corr.obsm["spatial"] = orig.obsm["spatial"].astype(float)
        corr.uns["spatial"] = orig.uns.get("spatial", {})
    merged = ad.concat(corrected, label="library_id", keys=keys, uns_merge="unique")
    merged.uns["spatial"] = {}
    for key, part in zip(keys, corrected):
        lib = next(iter((part.uns.get("spatial") or {}).values()), None)
        if lib is not None:
            merged.uns["spatial"][key] = lib
    sc.pp.neighbors(merged, use_rep="X_scanorama", random_state=random_state)
    sc.tl.umap(merged, random_state=random_state)
    sc.tl.leiden(merged, key_added="clusters", resolution=resolution, random_state=random_state)
    return merged


def relabel(series: pd.Series, mapping: Optional[Mapping[str, str]] = None,
            collapse_prefix: Optional[str] = None) -> pd.Series:
    """Map labels with ``mapping``; then any label still starting with
    ``<collapse_prefix>_`` becomes ``collapse_prefix`` (e.g. Tumor_glico_1 -> Tumor)."""
    s = series.astype(str)
    if mapping:
        s = s.replace(dict(mapping))
    if collapse_prefix:
        s = s.where(~s.str.startswith(collapse_prefix + "_"), collapse_prefix)
    return s.astype("category")
