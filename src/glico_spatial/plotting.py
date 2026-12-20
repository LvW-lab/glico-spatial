"""Figures: spatial maps, layer gradients, correlation dot matrices, scatter and volcano plots."""

from __future__ import annotations

from pathlib import Path
from typing import Iterable, Mapping, Optional, Sequence

import matplotlib

matplotlib.use("Agg")

import matplotlib.colors as mcolors  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scanpy as sc  # noqa: E402
import seaborn as sns  # noqa: E402
from anndata import AnnData  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
from scipy.interpolate import make_interp_spline  # noqa: E402

sc.settings.autoshow = False

CORR_CMAP = mcolors.LinearSegmentedColormap.from_list("swc", ["#3f7f93", "#ffffff", "#c3553a"])


class Saver:
    """Saves figures in every configured format and closes them."""

    def __init__(self, formats: Sequence[str] = ("pdf", "png"), dpi: int = 300):
        self.formats = list(formats)
        self.dpi = dpi

    def __call__(self, fig: plt.Figure, outdir: Path, name: str) -> None:
        outdir.mkdir(parents=True, exist_ok=True)
        safe = "".join(c if c.isalnum() or c in "._-" else "_" for c in name)
        for fmt in self.formats:
            fig.savefig(outdir / f"{safe}.{fmt}", dpi=self.dpi, bbox_inches="tight")
        plt.close(fig)


def saver_for(cfg) -> Saver:
    return Saver(cfg.get("figure_formats", ["pdf", "png"]), cfg.get("figure_dpi", 300))


def grey_floor_cmap(name: str = "Purples", floor: str = "lightgrey") -> mcolors.ListedColormap:
    """A sequential colormap whose lowest colour is replaced by ``floor``."""
    base = plt.get_cmap(name, 256)
    return mcolors.ListedColormap([floor] + [base(i) for i in range(1, 256)])


def _existing(adata: AnnData, keys: Iterable[str]) -> tuple[list[str], list[str]]:
    keys = list(keys)
    ok = [k for k in keys if k in adata.obs.columns or k in adata.var_names]
    return ok, [k for k in keys if k not in ok]


def spatial(adata: AnnData, color: Sequence[str], panel_size: float = 4.0,
            library_id: Optional[str] = None, **kwargs) -> tuple[Optional[plt.Figure], list[str]]:
    """``sc.pl.spatial`` for the keys that exist; returns (figure, missing keys)."""
    keys, missing = _existing(adata, color)
    if not keys:
        return None, missing
    ncols = min(4, len(keys))
    nrows = int(np.ceil(len(keys) / ncols))
    kwargs.setdefault("wspace", 0.5)
    if library_id is not None:
        kwargs["library_id"] = library_id
    with plt.rc_context({"figure.figsize": (panel_size, panel_size)}):
        axes = sc.pl.spatial(adata, img_key="hires", color=keys, ncols=ncols, show=False, **kwargs)
    ax = axes[0] if isinstance(axes, (list, np.ndarray)) else axes
    fig = ax.figure
    fig.set_size_inches(panel_size * ncols * 1.25, panel_size * nrows)
    return fig, missing


def umap(adata: AnnData, color: Sequence[str], panel_size: float = 4.0,
         **kwargs) -> tuple[Optional[plt.Figure], list[str]]:
    keys, missing = _existing(adata, color)
    if not keys:
        return None, missing
    with plt.rc_context({"figure.figsize": (panel_size, panel_size)}):
        sc.pl.umap(adata, color=keys, show=False, **kwargs)
    return plt.gcf(), missing


def layer_palette(labels: Iterable[str], core_label: str, cmap: str = "inferno",
                  core_color: str = "darkgreen") -> dict:
    layers = sorted({l for l in labels if l.startswith("layer_")}, key=lambda s: int(s.split("_")[1]))
    colors = plt.get_cmap(cmap)
    palette = {l: colors(i / max(len(layers), 1)) for i, l in enumerate(layers)}
    palette[core_label] = core_color
    palette["Rest"] = "lightgrey"
    return palette


def layer_gradient_curves(means: pd.DataFrame, stats: pd.DataFrame, genes: Sequence[str],
                          color: str = "red") -> Optional[plt.Figure]:
    """Min-max normalised mean expression per layer for selected genes (spline-smoothed)."""
    genes = [g for g in genes if g in means.index]
    if not genes:
        return None
    fig, axes = plt.subplots(1, len(genes), figsize=(4.5 * len(genes), 3.5), squeeze=False)
    x = np.arange(1, means.shape[1] + 1, dtype=float)
    for ax, gene in zip(axes[0], genes):
        y = means.loc[gene].to_numpy(dtype=float)
        rng = np.ptp(y)
        y = (y - y.min()) / rng if rng > 0 else y * 0
        k = min(3, len(x) - 1)
        xs = np.linspace(x.min(), x.max(), 300)
        ys = make_interp_spline(x, y, k=k)(xs) if k >= 1 else np.full_like(xs, y[0])
        r, p = stats.loc[gene, ["pearson_r", "p_value"]]
        ax.plot(xs, ys, color=color, linewidth=3, label=f"r = {r:.2f}, p = {p:.2e}")
        ax.scatter(x, y, color=color, s=15, zorder=3)
        ax.set_xticks(x)
        ax.set_xticklabels(means.columns, rotation=45, ha="right")
        ax.set_ylabel("normalised mean expression")
        ax.set_title(gene)
        ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    return fig


def gradient_volcano(stats: pd.DataFrame, highlight: Sequence[str] = (), alpha: float = 0.05,
                     use_adjusted: bool = False) -> plt.Figure:
    """Pearson r against -log10 p for every gene; significant genes in red."""
    pcol = "p_adj" if use_adjusted else "p_value"
    df = stats.dropna(subset=[pcol])
    y = -np.log10(df[pcol].clip(lower=np.finfo(float).tiny))
    sig = df[pcol] < alpha
    fig, ax = plt.subplots(figsize=(4, 6))
    ax.scatter(df["pearson_r"], y, c=np.where(sig, "red", "black"), alpha=0.5, s=10, linewidths=0)
    ax.axhline(-np.log10(alpha), color="grey", linestyle="--", linewidth=1)
    texts = [ax.text(df.loc[g, "pearson_r"], y[g], g, fontsize=8) for g in highlight if g in df.index]
    _adjust(texts, ax)
    ax.set_xlabel("Pearson's r (expression vs. distance from core)")
    ax.set_ylabel(f"-log10({'adj. ' if use_adjusted else ''}p)")
    return fig


def correlation_dots(corr: pd.DataFrame, title: str = "", figsize=(12, 10),
                     mirror: bool = False) -> plt.Figure:
    """Lower-triangle dot matrix: dot colour = correlation, dot size = |correlation|."""
    if mirror:
        corr = corr.iloc[:, ::-1]
    n = len(corr)
    vmax = np.nanmax(np.abs(corr.to_numpy())) or 1.0
    fig, ax = plt.subplots(figsize=figsize)
    for i in range(n):
        for j in range(i + 1):
            v = corr.iloc[i, j]
            if np.isnan(v):
                continue
            ax.scatter(j, n - 1 - i, s=25 + abs(v) / vmax * 950, color=CORR_CMAP((v + 1) / 2), alpha=0.9)
            ax.add_patch(Rectangle((j - 0.5, n - i - 1.5), 1, 1, fill=False, edgecolor="black", lw=1))
    ax.set_xticks(np.arange(n))
    ax.set_xticklabels(corr.columns, rotation=45, ha="right")
    ax.set_yticks([])
    ax.set_xlim(-0.5, n - 0.5)
    ax.set_ylim(-0.5, n - 0.5)
    ax.set_aspect("equal", "box")
    for spine in ax.spines.values():
        spine.set_visible(False)
    sm = plt.cm.ScalarMappable(cmap=CORR_CMAP, norm=plt.Normalize(vmin=-1, vmax=1))
    sm.set_array([])
    fig.colorbar(sm, ax=ax, fraction=0.046, pad=0.04).set_label("spatially weighted correlation")
    ax.set_title(title)
    return fig


def regression_scatter(df: pd.DataFrame, x: str, y: str, annotation: str = "",
                       figsize=(4, 4)) -> plt.Figure:
    fig, ax = plt.subplots(figsize=figsize)
    ax.scatter(df[x], df[y], color="red", s=60, alpha=0.4, linewidths=0)
    sns.regplot(x=x, y=y, data=df, scatter=False, color="black", ax=ax)
    if annotation:
        ax.annotate(annotation, xy=(0.95, 0.05), xycoords="axes fraction", ha="right", fontsize=10)
    ax.set_xlabel(x)
    ax.set_ylabel(y)
    return fig


def effect_volcano(df: pd.DataFrame, effect: str = "beta", padj: str = "pval_adj",
                   label: str = "gene_set", alpha: float = 0.05, highlight: Sequence[str] = (),
                   sig_color: str = "crimson", nonsig_color: str = "lightgray",
                   title: str = "", figsize=(7, 6)) -> plt.Figure:
    """Volcano plot of an effect size against -log10 adjusted p."""
    y = -np.log10(df[padj].astype(float))
    finite = np.isfinite(y)
    if not finite.all():
        y[~finite] = y[finite].max()
    sig = df[padj] < alpha
    fig, ax = plt.subplots(figsize=figsize)
    ax.scatter(df[effect], y, s=10, alpha=0.8, c=np.where(sig, sig_color, nonsig_color), linewidths=0)
    ax.axhline(-np.log10(alpha), color="black", linestyle="--", linewidth=1)
    sel = df[df[label].isin(highlight)]
    texts = [ax.text(r[effect], y[i], r[label], fontsize=7,
                     bbox=dict(facecolor="white", alpha=0.7, edgecolor="black", boxstyle="round,pad=0.3"))
             for i, r in sel.iterrows()]
    _adjust(texts, ax)
    ax.set_xlabel(f"{effect} (effect size)")
    ax.set_ylabel("-log10(adj. p)")
    ax.set_title(title)
    fig.tight_layout()
    return fig


def _adjust(texts, ax) -> None:
    if not texts:
        return
    try:
        from adjustText import adjust_text

        adjust_text(texts, ax=ax, arrowprops=dict(arrowstyle="-", color="black", lw=0.5))
    except ImportError:
        pass
