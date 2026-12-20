"""Step 1 - load each Visium sample, normalise, embed and cluster.

Reads the Space Ranger 'outs' folder of every sample, adds QC metrics, normalises
(Pearson residuals by default), and computes PCA, UMAP and Leiden clusters.
Writes results/processed/<sample>/01_preprocessed.h5ad and QC / cluster maps.
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from glico_spatial import plotting, preprocess  # noqa: E402
from glico_spatial.config import StepLog, cli_config  # noqa: E402

STEP = "01_preprocess"


def main() -> int:
    cfg = cli_config(__doc__)
    log = StepLog(cfg, STEP)
    save = plotting.saver_for(cfg)
    pp = cfg["preprocess"]

    for sid, scfg in cfg.samples():
        log.section(sid)
        adata = preprocess.load_visium(cfg.data_path(scfg["visium_dir"]), pp.get("mt_prefix", "MT-"))
        log(f"{adata.n_obs} spots x {adata.n_vars} genes, "
            f"median {adata.obs['total_counts'].median():.0f} UMIs/spot, "
            f"median {adata.obs['pct_counts_mt'].median():.1f}% mitochondrial")

        method = pp.get("normalization", "pearson_residuals")
        if method == "pearson_residuals":
            adata = preprocess.normalize_pearson(adata, pp.get("n_top_genes", 3000))
        elif method == "log_normalize":
            adata = preprocess.normalize_log(adata, pp.get("n_top_genes", 2000))
        elif method == "sctransform":
            adata = preprocess.normalize_sctransform(adata, cfg.rscript(), cfg.processed(sid, "sctransform"))
        else:
            raise ValueError(f"unknown preprocess.normalization: {method}")
        log(f"normalisation: {method}; {adata.n_vars} genes kept")

        adata = preprocess.embed_and_cluster(adata, pp.get("leiden_resolution", 1.0), pp.get("random_state", 0))
        log(f"{adata.obs['clusters'].nunique()} Leiden clusters")
        adata.uns["sample_id"] = sid
        log("wrote", cfg.write_stage(adata, sid, "01_preprocessed"))

        figdir = cfg.figure_dir(STEP, sid)
        fig, _ = plotting.spatial(adata, ["total_counts", "n_genes_by_counts", "pct_counts_mt", "clusters"])
        save(fig, figdir, "qc_and_clusters")
        fig, _ = plotting.umap(adata, ["clusters", "total_counts"])
        save(fig, figdir, "umap_clusters")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
