"""Layer gradients, spatially weighted correlation and geographically weighted regression."""

from __future__ import annotations

from typing import Iterable, Sequence

import numpy as np
import pandas as pd
from anndata import AnnData
from scipy import sparse
from scipy.cluster.hierarchy import dendrogram, linkage
from scipy.stats import pearsonr
from statsmodels.stats.multitest import multipletests


# ------------------------------------------------------------------ expression
def expression_frame(adata: AnnData, genes: Iterable[str]) -> tuple[pd.DataFrame, list[str]]:
    """Spots x genes expression from ``adata.X``; returns the frame and the missing genes."""
    genes = list(dict.fromkeys(genes))
    present = [g for g in genes if g in adata.var_names]
    missing = [g for g in genes if g not in adata.var_names]
    X = adata[:, present].X
    X = X.toarray() if sparse.issparse(X) else np.asarray(X)
    return pd.DataFrame(X, index=adata.obs_names, columns=present), missing


def feature_frame(adata: AnnData, features: Iterable[str]) -> tuple[pd.DataFrame, list[str]]:
    """Spots x features from ``obs`` columns, falling back to gene expression."""
    features = list(dict.fromkeys(features))
    obs_cols = [f for f in features if f in adata.obs.columns]
    genes = [f for f in features if f not in adata.obs.columns]
    expr, missing = expression_frame(adata, genes)
    df = pd.concat([adata.obs[obs_cols].astype(float), expr], axis=1)
    return df[[f for f in features if f in df.columns]], missing


# -------------------------------------------------------------- layer gradient
def layer_gradient(adata: AnnData, layer_key: str, order: Sequence[str]) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Correlate mean expression per layer with layer position, for every gene.

    ``order`` lists the layer labels from the tumour core outwards; spots in other
    layers are ignored. Returns (per-gene Pearson r / p / BH-adjusted p, layer means).
    """
    mask = adata.obs[layer_key].astype(str).isin(order).to_numpy()
    sub = adata[mask]
    X = sub.X.toarray() if sparse.issparse(sub.X) else np.asarray(sub.X)
    df = pd.DataFrame(X, columns=sub.var_names)
    df["_layer"] = sub.obs[layer_key].astype(str).to_numpy()
    means = df.groupby("_layer").mean().T.reindex(columns=list(order))

    position = np.arange(1, len(order) + 1, dtype=float)
    rows = {}
    for gene, y in means.iterrows():
        y = y.to_numpy(dtype=float)
        if np.ptp(y) == 0 or np.isnan(y).any():
            rows[gene] = (np.nan, np.nan)
            continue
        r, p = pearsonr(position, y)
        rows[gene] = (r, p)
    res = pd.DataFrame.from_dict(rows, orient="index", columns=["pearson_r", "p_value"])
    ok = res["p_value"].notna()
    res["p_adj"] = np.nan
    res.loc[ok, "p_adj"] = multipletests(res.loc[ok, "p_value"], method="fdr_bh")[1]
    return res.sort_values("p_value"), means


# ---------------------------------------------- spatially weighted correlation
def knn_column_weights(coords: np.ndarray, k: int = 10) -> np.ndarray:
    """Total row-standardised kNN weight each spot receives as a neighbour (libpysal KNN)."""
    from libpysal.weights import KNN

    w = KNN.from_array(coords, k=k)
    w.transform = "r"
    col = np.zeros(len(coords))
    for i in range(len(coords)):
        np.add.at(col, np.asarray(w.neighbors[i], dtype=int), np.asarray(w.weights[i], dtype=float))
    return col


def spatially_weighted_correlation(data: pd.DataFrame, coords: np.ndarray, k: int = 10) -> pd.DataFrame:
    """Spatially weighted correlation between every pair of columns of ``data``.

    swc(a, b) = sum_i sum_{j in kNN(i)} w_ij (a_j - mean a)(b_j - mean b) / ((n - 1) sd_a sd_b)
    with row-standardised kNN weights w_ij.
    """
    values = data.to_numpy(dtype=float)
    n = values.shape[0]
    sd = values.std(axis=0)
    sd[sd == 0] = np.nan
    z = (values - values.mean(axis=0)) / sd
    col = knn_column_weights(coords, k)
    corr = (z * col[:, None]).T @ z / (n - 1)
    return pd.DataFrame(corr, index=data.columns, columns=data.columns)


def cluster_order(corr: pd.DataFrame) -> list[str]:
    """Leaf order of Ward clustering on 1 - correlation."""
    if len(corr) < 3:
        return list(corr.index)
    Z = linkage((1 - corr.fillna(0)).to_numpy(), "ward")
    return [corr.index[i] for i in dendrogram(Z, no_plot=True)["leaves"]]


# -------------------------------------------- geographically weighted regression
def permutation_correlation(a: np.ndarray, b: np.ndarray, n_permutations: int = 299,
                            seed: int = 0) -> dict:
    """Pearson r with a two-sided permutation p-value (spot labels shuffled)."""
    rng = np.random.default_rng(seed)
    r = pearsonr(a, b)[0]
    null = np.array([pearsonr(a, rng.permutation(b))[0] for _ in range(n_permutations)])
    p = (1 + np.sum(np.abs(null) >= abs(r))) / (n_permutations + 1)
    return {"pearson_r": r, "permutation_p": p, "n_permutations": n_permutations}


def gwr_fit(coords: np.ndarray, y: np.ndarray, x: np.ndarray, kernel: str = "gaussian") -> dict:
    """GWR of ``y`` on ``x`` (plus intercept), adaptive kernel with an AICc-selected bandwidth (mgwr).

    The bandwidth is the number of nearest neighbours in each local regression.
    """
    from mgwr.gwr import GWR
    from mgwr.sel_bw import Sel_BW

    y = np.asarray(y, dtype=float).reshape(-1, 1)
    X = np.asarray(x, dtype=float).reshape(-1, 1)
    bw = Sel_BW(coords, y, X, kernel=kernel).search()
    res = GWR(coords, y, X, bw, kernel=kernel).fit()
    return {"bandwidth": bw, "gwr_R2": res.R2, "gwr_adj_R2": res.adj_R2,
            "gwr_aicc": res.aicc, "adj_alpha_95": res.adj_alpha[1]}
