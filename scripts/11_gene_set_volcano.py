"""Step 11 - volcano plots of gene-set effects between compartments.

Reads tables of per-gene-set effect sizes (gene_set, beta, pval_adj and
optionally comparison) - e.g. C2 gene-set scores of GSC vs. organoid spots - and
draws a volcano plot per table with the configured gene sets labelled.
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import pandas as pd  # noqa: E402

from glico_spatial import plotting  # noqa: E402
from glico_spatial.config import StepLog, cli_config  # noqa: E402

STEP = "11_gene_set_volcano"


def main() -> int:
    cfg = cli_config(__doc__, per_sample=False)
    log = StepLog(cfg, STEP)
    save = plotting.saver_for(cfg)
    vcfg = cfg.get("c2_volcano") or {}
    alpha = vcfg.get("alpha", 0.05)

    for entry in vcfg.get("tables") or []:
        path = cfg.data_path(entry["path"], required=False)
        if path is None:
            log(f"{entry['path']}: not found, skipped")
            continue
        df = pd.read_csv(path, sep="\t")
        comparison = entry.get("comparison")
        if comparison and "comparison" in df.columns:
            df = df[df["comparison"] == comparison]
        name = comparison or path.stem
        n_up = int(((df["pval_adj"] < alpha) & (df["beta"] > 0)).sum())
        n_down = int(((df["pval_adj"] < alpha) & (df["beta"] < 0)).sum())
        log(f"{name}: {len(df)} gene sets, {n_up} up / {n_down} down at adj. p < {alpha}")
        fig = plotting.effect_volcano(df, alpha=alpha, highlight=vcfg.get("highlight", []),
                                      title=f"C2 gene sets: {name}")
        save(fig, cfg.figure_dir(STEP), f"volcano_{name}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
