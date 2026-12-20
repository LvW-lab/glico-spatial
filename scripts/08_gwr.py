"""Step 8 - geographically weighted regression between pairs of programmes.

For each (y, x) pair: Pearson correlation with a spot-permutation p-value, and a
GWR of y on x with a Gaussian kernel and a cross-validated bandwidth (mgwr).
The adjusted R2 of the GWR quantifies how well x explains y locally. Writes a
table over all samples and a scatter plot per pair.
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import pandas as pd  # noqa: E402

from glico_spatial import plotting, spatial_stats  # noqa: E402
from glico_spatial.config import StepLog, cli_config  # noqa: E402

STEP = "08_gwr"


def main() -> int:
    cfg = cli_config(__doc__)
    log = StepLog(cfg, STEP)
    save = plotting.saver_for(cfg)
    g = cfg["gwr"]
    rows = []

    for sid, scfg in cfg.samples():
        log.section(sid)
        pairs = (scfg.get("gwr") or {}).get("pairs") or []
        if not pairs:
            log("no 'gwr' pairs: skipped")
            continue
        adata = cfg.latest_stage(sid)
        coords = adata.obsm["spatial"]
        for y, x in pairs:
            data, missing = spatial_stats.feature_frame(adata, [y, x])
            if missing:
                log(f"{y} ~ {x}: not found: {', '.join(missing)}")
                continue
            data = data.dropna()
            keep = adata.obs_names.get_indexer(data.index)
            res = {"sample": sid, "y": y, "x": x, "n_spots": len(data)}
            res.update(spatial_stats.permutation_correlation(
                data[y].to_numpy(), data[x].to_numpy(), g.get("n_permutations", 299), g.get("seed", 0)))
            res.update(spatial_stats.gwr_fit(coords[keep], data[y].to_numpy(), data[x].to_numpy(),
                                             g.get("kernel", "gaussian")))
            rows.append(res)
            log(f"{y} ~ {x}: r = {res['pearson_r']:.3f} (perm. p = {res['permutation_p']:.3g}), "
                f"GWR adj. R2 = {res['gwr_adj_R2']:.3f}, bandwidth = {res['bandwidth']:.0f} neighbours")
            fig = plotting.regression_scatter(data, x, y, f"GWR adj. R² = {res['gwr_adj_R2']:.3f}")
            save(fig, cfg.figure_dir(STEP, sid), f"{y}__{x}")

    if rows:
        pd.DataFrame(rows).to_csv(cfg.table("gwr_results.tsv"), sep="\t", index=False)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
