"""Step 3 - merge external per-spot tables and draw the configured spatial maps.

Every .csv/.txt/.tsv table in the sample's 'external_dir' (with a 'barcodes'
column) is joined onto the spots: inferred copy number (e.g. chr7_smooth),
manual region annotations (region, glico_sep), precomputed and smoothed
gene-set scores. Then each 'spatial_panels' entry is drawn as one figure.
Writes 03_external.h5ad.
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from glico_spatial import annotation, plotting  # noqa: E402
from glico_spatial.config import StepLog, cli_config  # noqa: E402

STEP = "03_external_annotations"


def main() -> int:
    cfg = cli_config(__doc__)
    log = StepLog(cfg, STEP)
    save = plotting.saver_for(cfg)

    for sid, scfg in cfg.samples():
        log.section(sid)
        adata = cfg.read_stage(sid, "02_scored")
        if scfg.get("external_dir"):
            tables = annotation.read_external_tables(cfg.data_path(scfg["external_dir"]))
            for name, df in tables:
                matched = df.index.isin(adata.obs_names).sum()
                log(f"{name}: {df.shape[1]} columns, {matched}/{adata.n_obs} spots matched")
                if matched == 0:
                    log("  WARNING: no barcodes match this sample")
            added = annotation.merge_external(adata, tables)
            log(f"{len(added)} columns added")
        else:
            log("no external_dir for this sample")
        log("wrote", cfg.write_stage(adata, sid, "03_external"))

        figdir = cfg.figure_dir(STEP, sid)
        for panel, keys in (scfg.get("spatial_panels") or {}).items():
            fig, missing = plotting.spatial(adata, keys, cmap="RdYlBu_r")
            if missing:
                log(f"panel {panel}: not found: {', '.join(missing)}")
            if fig is not None:
                save(fig, figdir, panel)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
