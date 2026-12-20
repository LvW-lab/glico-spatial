"""Step 5 - concentric layers of spots around a tumour core.

Edge spots of the core are those with a non-core neighbour within 'distance';
layer 1 is every spot within 'distance' of an edge spot, layer k every spot
within 'distance' of layer k-1, up to 'n_layers'. Layers can be restricted to the
organoid the core sits in, and split by a condition column (e.g. normoxic vs.
hypoxic side) into layers_<value>. Writes 05_layers.h5ad.
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import pandas as pd  # noqa: E402

from glico_spatial import annotation, plotting  # noqa: E402
from glico_spatial.config import StepLog, cli_config  # noqa: E402

STEP = "05_layers"


def main() -> int:
    cfg = cli_config(__doc__)
    log = StepLog(cfg, STEP)
    save = plotting.saver_for(cfg)

    for sid, scfg in cfg.samples():
        log.section(sid)
        adata = cfg.read_stage(sid, "04_regions")
        lcfg = scfg.get("layers")
        if not lcfg:
            log("no 'layers' block: skipped")
            cfg.write_stage(adata, sid, "05_layers")
            continue

        restrict = lcfg.get("restrict_to") or {}
        annotation.annotate_layers(
            adata, "tumor_region", lcfg["core"], lcfg.get("n_layers", 7), lcfg.get("distance", 300),
            key="layers", restrict_column=restrict.get("column"), restrict_value=restrict.get("value"))
        keys = ["layers"]
        if lcfg.get("split_by"):
            split = lcfg["split_by"]
            keys += annotation.split_layers(adata, "layers", split["column"], split["values"])
        for key in keys:
            counts = adata.obs[key].value_counts()
            log(f"{key}: " + ", ".join(f"{k}={v}" for k, v in counts.items()))
        log("wrote", cfg.write_stage(adata, sid, "05_layers"))

        figdir = cfg.figure_dir(STEP, sid)
        for key in keys:
            palette = plotting.layer_palette(adata.obs[key].astype(str).unique(), lcfg["core"])
            sub = adata[adata.obs[key].astype(str) != annotation.REST].copy()
            order = annotation.layer_order(sub.obs[key].astype(str).unique(), lcfg["core"])
            sub.obs[key] = sub.obs[key].astype(str).astype(
                pd.CategoricalDtype(order, ordered=True))
            sub.uns[f"{key}_colors"] = [plotting.mcolors.to_hex(palette[c]) for c in order]
            fig, _ = plotting.spatial(sub, [key], panel_size=6)
            save(fig, figdir, key)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
