"""Step 9 - differential expression between two spot groups, then preranked GSEA.

For samples with a 'differential' block, genes are ranked between two values of
an obs column (e.g. tumour inside an organoid vs. tumour spheres) and the
ranking is tested against a GMT collection with preranked GSEA (gseapy).
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import gseapy as gp  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

from glico_spatial import differential, plotting  # noqa: E402
from glico_spatial.config import StepLog, cli_config  # noqa: E402

STEP = "09_differential_expression"


def main() -> int:
    cfg = cli_config(__doc__)
    log = StepLog(cfg, STEP)
    save = plotting.saver_for(cfg)
    d = cfg["differential"]

    for sid, scfg in cfg.samples():
        log.section(sid)
        dcfg = scfg.get("differential")
        if not dcfg:
            log("no 'differential' block: skipped")
            continue
        adata = cfg.latest_stage(sid)
        name = f"{dcfg['group']}_vs_{dcfg['reference']}"
        ranked = differential.rank_genes(adata, dcfg["groupby"], dcfg["group"], dcfg["reference"],
                                         d.get("method", "t-test"))
        ranked.to_csv(cfg.table(sid, f"DE_{name}.tsv"), sep="\t", index=False)
        log(f"{name}: {len(ranked)} genes, {(ranked['pvals_adj'] < 0.05).sum()} with adj. p < 0.05")

        if not dcfg.get("gene_sets"):
            continue
        gmt = cfg.data_path(dcfg["gene_sets"])
        res = differential.prerank_gsea(ranked, gmt, cfg.processed(sid, f"gsea_{name}"),
                                        d.get("gsea_permutations", 1000), d.get("gsea_min_size", 15),
                                        d.get("gsea_max_size", 500), d.get("seed", 6))
        res.to_csv(cfg.table(sid, f"GSEA_{name}.tsv"), sep="\t", index=False)
        log(f"GSEA on {gmt.name}: {len(res)} sets, {(res['FDR q-val'].astype(float) < 0.25).sum()} with FDR < 0.25")
        try:
            ax = gp.dotplot(res, column="FDR q-val", title=name, cmap=plt.cm.viridis, size=3,
                            figsize=(4, 6), cutoff=0.25, top_term=dcfg.get("top_terms", 20))
            save(ax.figure, cfg.figure_dir(STEP, sid), f"GSEA_{name}")
        except (ValueError, KeyError) as exc:
            log(f"no dot plot: {exc}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
