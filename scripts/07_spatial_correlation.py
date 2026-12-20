"""Step 7 - spatially weighted correlation between programmes and between genes.

For the configured features (obs columns, e.g. smoothed gene-set scores) and
genes, the spatially weighted correlation over a row-standardised kNN graph of
the spots is computed for every pair, ordered by Ward clustering, and drawn as a
lower-triangle dot matrix. Also exports the per-spot expression of the genes.
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from glico_spatial import plotting, spatial_stats  # noqa: E402
from glico_spatial.config import StepLog, cli_config  # noqa: E402

STEP = "07_spatial_correlation"


def main() -> int:
    cfg = cli_config(__doc__)
    log = StepLog(cfg, STEP)
    save = plotting.saver_for(cfg)
    k = cfg["spatial_correlation"].get("k_neighbors", 10)

    for sid, scfg in cfg.samples():
        log.section(sid)
        ccfg = scfg.get("spatial_correlation")
        if not ccfg:
            log("no 'spatial_correlation' block: skipped")
            continue
        adata = cfg.latest_stage(sid)
        label = scfg.get("label", sid)
        figdir = cfg.figure_dir(STEP, sid)
        figsize = tuple(ccfg.get("figsize", (12, 10)))

        for kind in ("features", "genes"):
            wanted = ccfg.get(kind) or []
            if not wanted:
                continue
            data, missing = spatial_stats.feature_frame(adata, wanted)
            if missing:
                log(f"{kind}: not found: {', '.join(missing)}")
            if data.shape[1] < 2:
                log(f"{kind}: fewer than two available, skipped")
                continue
            if kind == "genes":
                data.to_csv(cfg.table(sid, "gene_expression_per_spot.tsv"), sep="\t")
            corr = spatial_stats.spatially_weighted_correlation(data, adata.obsm["spatial"], k)
            order = spatial_stats.cluster_order(corr)
            corr = corr.loc[order, order]
            corr.to_csv(cfg.table(sid, f"spatial_correlation_{kind}.tsv"), sep="\t")
            log(f"{kind}: {data.shape[1]} x {data.shape[1]} spatially weighted correlations (k = {k})")
            save(plotting.correlation_dots(corr, label, figsize=figsize), figdir, f"spatial_correlation_{kind}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
