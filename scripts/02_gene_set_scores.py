"""Step 2 - score gene sets per spot and smooth the scores over the tissue.

For every sample with a 'gene_sets' GMT file: GESECA-style scores
(<set>_geseca) and, with scoring.smooth, a 2-D LOESS-smoothed version
(<set>_geseca_smoothed, computed in R). scoring.method 'module' or 'both' adds
Seurat-style module scores (<set>_module). Writes 02_scored.h5ad and a table of
the scores per spot.
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from glico_spatial import gene_sets, plotting  # noqa: E402
from glico_spatial.config import StepLog, cli_config  # noqa: E402

STEP = "02_gene_set_scores"


def main() -> int:
    cfg = cli_config(__doc__)
    log = StepLog(cfg, STEP)
    save = plotting.saver_for(cfg)
    sc_cfg = cfg["scoring"]
    method = sc_cfg.get("method", "geseca")

    for sid, scfg in cfg.samples():
        log.section(sid)
        adata = cfg.read_stage(sid, "01_preprocessed")
        gmt = cfg.data_path(scfg.get("gene_sets"), required=True) if scfg.get("gene_sets") else None
        if gmt is None:
            log("no gene_sets for this sample: scoring skipped")
            cfg.write_stage(adata, sid, "02_scored")
            continue

        sets = gene_sets.read_gmt(gmt)
        log(f"{gmt.name}: {len(sets)} gene sets")
        by_kind: dict[str, list[str]] = {}
        if method in ("geseca", "both"):
            scores = gene_sets.geseca_scores(adata, sets)
            log(f"GESECA scores for {scores.shape[1]} sets (others had no genes in the data)")
            for name in scores:
                adata.obs[f"{name}_geseca"] = scores[name]
                by_kind.setdefault("geseca", []).append(f"{name}_geseca")
            if sc_cfg.get("smooth", True):
                smoothed = gene_sets.loess_smooth(
                    adata.obsm["spatial"], scores, sc_cfg.get("span", 0.02), cfg.rscript(),
                    cfg.processed(sid, "smoothing"), sc_cfg.get("normalize", True))
                for name in smoothed:
                    adata.obs[f"{name}_geseca_smoothed"] = smoothed[name]
                    by_kind.setdefault("geseca_smoothed", []).append(f"{name}_geseca_smoothed")
                log(f"LOESS smoothing, span {sc_cfg.get('span', 0.02)}")
        if method in ("module", "both"):
            mod = gene_sets.module_scores(adata, sets)
            for name in mod:
                adata.obs[f"{name}_module"] = mod[name]
                by_kind.setdefault("module", []).append(f"{name}_module")
            log(f"module scores for {mod.shape[1]} sets")

        columns = [c for cols in by_kind.values() for c in cols]
        adata.obs[columns].to_csv(cfg.table(sid, "gene_set_scores.tsv"), sep="\t")
        log("wrote", cfg.write_stage(adata, sid, "02_scored"))

        figdir = cfg.figure_dir(STEP, sid)
        for kind, cols in by_kind.items():
            fig, _ = plotting.spatial(adata, cols, cmap="RdYlBu_r")
            save(fig, figdir, f"scores_{kind}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
