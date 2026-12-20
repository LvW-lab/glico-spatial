"""Step 6 - expression gradients from the tumour core outwards.

Mean expression of every gene is computed per layer (core, layer_1, ...,
layer_n) and correlated (Pearson) with layer position; p-values are
BH-adjusted. Writes a per-gene table, gradient curves for the selected genes,
and a volcano plot of r against -log10 p.
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from glico_spatial import annotation, plotting, spatial_stats  # noqa: E402
from glico_spatial.config import StepLog, cli_config  # noqa: E402

STEP = "06_layer_gradients"


def main() -> int:
    cfg = cli_config(__doc__)
    log = StepLog(cfg, STEP)
    save = plotting.saver_for(cfg)

    for sid, scfg in cfg.samples():
        log.section(sid)
        gcfg, lcfg = scfg.get("gradient"), scfg.get("layers")
        if not (gcfg and lcfg):
            log("no 'gradient'/'layers' block: skipped")
            continue
        adata = cfg.read_stage(sid, "05_layers")
        key = gcfg.get("layer_key", "layers")
        order = annotation.layer_order(adata.obs[key].astype(str).unique(), lcfg["core"])
        log(f"{key}: {' -> '.join(order)}")
        if len(order) < 3:
            log("fewer than three layers: skipped")
            continue

        stats, means = spatial_stats.layer_gradient(adata, key, order)
        stats.to_csv(cfg.table(sid, f"layer_gradient_{key}.tsv"), sep="\t")
        means.to_csv(cfg.table(sid, f"layer_means_{key}.tsv"), sep="\t")
        n_sig = int((stats["p_adj"] < 0.05).sum())
        log(f"{len(stats)} genes; {n_sig} with BH-adjusted p < 0.05 "
            f"({int((stats.loc[stats['p_adj'] < 0.05, 'pearson_r'] > 0).sum())} increasing outwards)")
        genes = gcfg.get("genes", [])
        missing = [g for g in genes if g not in stats.index]
        if missing:
            log(f"not in the data: {', '.join(missing)}")
        log(stats.reindex([g for g in genes if g in stats.index]).round(4).to_string())

        figdir = cfg.figure_dir(STEP, sid)
        fig = plotting.layer_gradient_curves(means, stats, genes)
        if fig is not None:
            save(fig, figdir, f"gradient_curves_{key}")
        save(plotting.gradient_volcano(stats, genes), figdir, f"gradient_volcano_{key}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
