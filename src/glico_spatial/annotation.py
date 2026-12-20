"""Per-spot annotations: external tables, tumour regions and layers around a tumour core."""

from __future__ import annotations

from pathlib import Path
from typing import Iterable, Optional

import numpy as np
import pandas as pd
from anndata import AnnData
from scipy.spatial import cKDTree
from sklearn.neighbors import LocalOutlierFactor

REST = "Rest"


# --------------------------------------------------------------- external tables
def read_external_tables(folder: Path, barcode_column: str = "barcodes") -> list[tuple[str, pd.DataFrame]]:
    """Read every .csv/.txt/.tsv table in ``folder``, indexed by spot barcode."""
    tables = []
    for path in sorted(folder.iterdir()):
        sep = {".csv": ",", ".txt": "\t", ".tsv": "\t"}.get(path.suffix.lower())
        if sep is None:
            continue
        df = pd.read_csv(path, sep=sep)
        if barcode_column not in df.columns:
            raise ValueError(f"{path.name}: no '{barcode_column}' column")
        tables.append((path.name, df.set_index(barcode_column)))
    return tables


def merge_external(adata: AnnData, tables: Iterable[tuple[str, pd.DataFrame]]) -> list[str]:
    """Left-join the tables onto ``adata.obs``; existing columns are replaced."""
    added = []
    for _, df in tables:
        df = df.reindex(adata.obs_names)
        for col in df.columns:
            adata.obs[col] = df[col].to_numpy()
            added.append(col)
    return added


# ---------------------------------------------------------------- tumour regions
def annotate_tumor_regions(adata: AnnData, feature: str, cutoff: float, key: str,
                           region_column: Optional[str] = None,
                           tumor_prefix: str = "Tumor", organoid_label: str = "Organoid",
                           outlier_detection: bool = False, n_neighbors: int = 20) -> pd.Series:
    """Label spots as tumour where ``feature`` exceeds ``cutoff`` (e.g. smoothed chr7 gain).

    Tumour spots are labelled ``<tumor_prefix>_<region>`` when a region column is given,
    otherwise ``tumor_prefix``. With ``outlier_detection``, spots that are spatial
    outliers (Local Outlier Factor on the spot coordinates) become organoid.
    """
    tumor = adata.obs[feature].to_numpy() > cutoff
    if region_column:
        region = adata.obs[region_column].astype(str).where(adata.obs[region_column].notna())
        tumor_labels = np.where(region.isna(), tumor_prefix, tumor_prefix + "_" + region.fillna(""))
    else:
        tumor_labels = np.full(adata.n_obs, tumor_prefix, dtype=object)
    labels = pd.Series(np.where(tumor, tumor_labels, organoid_label), index=adata.obs_names)

    if outlier_detection:
        lof = LocalOutlierFactor(n_neighbors=n_neighbors)
        outlier = lof.fit_predict(adata.obsm["spatial"]) == -1
        labels[outlier] = organoid_label

    adata.obs[key] = labels.astype("category")
    return adata.obs[key]


def reassign(adata: AnnData, key: str, rules: Iterable[dict], default_label: str = "Organoid") -> int:
    """Move spots to another label: each rule is ``{label, column, value[, to]}``.

    Spots currently labelled ``label`` whose ``column`` equals ``value`` get ``to``
    (default ``default_label``). Returns the number of spots changed.
    """
    labels = adata.obs[key].astype(str)
    changed = 0
    for rule in rules or []:
        mask = (labels == rule["label"]) & (adata.obs[rule["column"]].astype(str) == str(rule["value"]))
        labels[mask] = rule.get("to", default_label)
        changed += int(mask.sum())
    adata.obs[key] = labels.astype("category")
    return changed


# ------------------------------------------------------------------------ layers
def layer_name(i: int) -> str:
    return f"layer_{i}"


def build_layers(coords: np.ndarray, is_core: np.ndarray, n_layers: int,
                 distance: float) -> np.ndarray:
    """Concentric layers of spots around a tumour core.

    Edge spots are core spots with a non-core spot within ``distance``. Layer 1 is
    every non-core spot within ``distance`` of an edge spot, layer k every unassigned
    spot within ``distance`` of layer k-1. Core spots get "core", the rest REST.
    """
    tree = cKDTree(coords)
    labels = np.full(len(coords), REST, dtype=object)

    core_idx = np.flatnonzero(is_core)
    neighbours = tree.query_ball_point(coords[core_idx], r=distance)
    frontier = np.array([i for i, nb in zip(core_idx, neighbours)
                         if any(not is_core[j] for j in nb if j != i)], dtype=int)

    assigned = is_core.copy()
    for k in range(1, n_layers + 1):
        if frontier.size == 0:
            break
        hits = tree.query_ball_point(coords[frontier], r=distance)
        new = np.unique([j for nb in hits for j in nb])
        new = new[~assigned[new]] if new.size else new
        labels[new] = layer_name(k)
        assigned[new] = True
        frontier = new

    labels[is_core] = "core"
    return labels


def annotate_layers(adata: AnnData, region_key: str, core_label: str, n_layers: int,
                    distance: float, key: str = "layers",
                    restrict_column: Optional[str] = None,
                    restrict_value: Optional[str] = None) -> pd.Series:
    """Write layers around ``core_label`` to ``obs[key]``; the core keeps its label.

    With ``restrict_column``/``restrict_value`` (e.g. region == glico_1), layer spots
    outside that region are set back to REST so neighbouring organoids are excluded.
    """
    is_core = (adata.obs[region_key].astype(str) == core_label).to_numpy()
    if not is_core.any():
        raise ValueError(f"no spots labelled {core_label!r} in obs[{region_key!r}]")
    labels = build_layers(adata.obsm["spatial"], is_core, n_layers, distance)
    labels[labels == "core"] = core_label
    if restrict_column:
        outside = adata.obs[restrict_column].astype(str).to_numpy() != str(restrict_value)
        labels[outside & pd.Series(labels).str.startswith("layer_").to_numpy()] = REST
    adata.obs[key] = pd.Categorical(labels)
    return adata.obs[key]


def split_layers(adata: AnnData, key: str, column: str, values: Iterable[str]) -> list[str]:
    """One copy of the layers per condition, e.g. ``layers_normoxia``/``layers_hypoxia``.

    In ``<key>_<value>`` the layer spots whose ``column`` is not ``value`` become REST.
    """
    base = adata.obs[key].astype(str)
    is_layer = base.str.startswith("layer_")
    written = []
    for value in values:
        new = base.copy()
        new[is_layer & (adata.obs[column].astype(str) != str(value))] = REST
        name = f"{key}_{value}"
        adata.obs[name] = new.astype("category")
        written.append(name)
    return written


def layer_order(labels: Iterable[str], core_label: str) -> list[str]:
    """Core first, then layer_1, layer_2, ... (numeric order); REST is dropped."""
    labels = set(labels)
    layers = sorted((l for l in labels if l.startswith("layer_")), key=lambda s: int(s.split("_")[1]))
    return ([core_label] if core_label in labels else []) + layers
