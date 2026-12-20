"""Step 10 - integrate the samples with Scanorama and compare them on a joint UMAP.

The final per-sample AnnData files are restricted to their shared genes,
batch-corrected with Scanorama and concatenated; a joint kNN graph on the
Scanorama embedding gives a UMAP and Leiden clusters. Tumour labels are
simplified (e.g. Tumor_<region> -> Tumor, Tumor_Spheres -> Spheres).
Writes results/processed/integrated.h5ad, UMAP panels and the joint clusters in space.
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import matplotlib.pyplot as plt  # noqa: E402
import scanpy as sc  # noqa: E402

from glico_spatial import differential, plotting  # noqa: E402
from glico_spatial.config import StepLog, cli_config  # noqa: E402

STEP = "10_integrate_samples"


def main() -> int:
    cfg = cli_config(__doc__, per_sample=False)
    log = StepLog(cfg, STEP)
    save = plotting.saver_for(cfg)
    icfg = cfg.get("integration") or {}
    samples = icfg.get("samples") or [sid for sid, _ in cfg.samples()]
    if len(samples) < 2:
        log("fewer than two samples: nothing to integrate")
        return 0

    adatas = {sid: cfg.latest_stage(sid) for sid in samples}
    for sid, a in adatas.items():
        log(f"{sid}: {a.n_obs} spots x {a.n_vars} genes")
    merged = differential.integrate(adatas, icfg.get("leiden_resolution", 1.0), icfg.get("random_state", 0))
    log(f"integrated: {merged.n_obs} spots x {merged.n_vars} shared genes, "
        f"{merged.obs['clusters'].nunique()} joint clusters")

    if "tumor_region" in merged.obs:
        rl = icfg.get("relabel") or {}
        merged.obs["tumor_region"] = differential.relabel(
            merged.obs["tumor_region"], rl.get("mapping"), rl.get("collapse_prefix"))
        log(merged.obs.groupby(["library_id", "tumor_region"], observed=True).size().to_string())
    merged.write_h5ad(cfg.results_dir / "processed" / "integrated.h5ad")

    figdir = cfg.figure_dir(STEP)
    cmap = plotting.grey_floor_cmap("Purples")
    for panel, keys in (icfg.get("umap_panels") or {}).items():
        fig, missing = plotting.umap(merged, keys, cmap=cmap, vmin=0.0)
        if missing:
            log(f"panel {panel}: not found: {', '.join(missing)}")
        if fig is not None:
            save(fig, figdir, f"umap_{panel}")

    fig, axes = plt.subplots(1, len(samples), figsize=(7 * len(samples), 7))
    for ax, sid in zip(axes, samples):
        sub = merged[merged.obs["library_id"] == sid].copy()
        sc.pl.spatial(sub, img_key="hires", library_id=sid, color="clusters", ax=ax, show=False,
                      legend_loc=None, title=sid)
    save(fig, figdir, "joint_clusters_spatial")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
