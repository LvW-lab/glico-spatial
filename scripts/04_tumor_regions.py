"""Step 4 - call tumour spots and label them by organoid region.

Spots whose feature (default: smoothed chr7 copy number) exceeds the cutoff are
tumour; they are labelled Tumor_<region> from the region annotation, the rest
Organoid. Optional Local Outlier Factor removal of isolated spots, and
'reassign' rules for spots that should not count as tumour (e.g. tumour spots
of glico_1 outside the normoxic/hypoxic annotation). Result in obs['tumor_region'].
Writes 04_regions.h5ad and a spot count table.
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import pandas as pd  # noqa: E402

from glico_spatial import annotation, plotting  # noqa: E402
from glico_spatial.config import StepLog, cli_config  # noqa: E402

STEP = "04_tumor_regions"
KEY = "tumor_region"


def main() -> int:
    cfg = cli_config(__doc__)
    log = StepLog(cfg, STEP)
    save = plotting.saver_for(cfg)
    counts = {}

    for sid, scfg in cfg.samples():
        log.section(sid)
        adata = cfg.read_stage(sid, "03_external")
        rcfg = scfg.get("regions")
        if not rcfg:
            log("no 'regions' block: skipped")
            cfg.write_stage(adata, sid, "04_regions")
            continue
        if rcfg["feature"] not in adata.obs:
            raise KeyError(f"{sid}: obs column {rcfg['feature']!r} not found (merged in step 3?)")

        annotation.annotate_tumor_regions(
            adata, rcfg["feature"], rcfg["cutoff"], KEY,
            region_column=rcfg.get("region_column"),
            outlier_detection=rcfg.get("outlier_detection", False),
            n_neighbors=rcfg.get("lof_neighbors", 20))
        log(f"{rcfg['feature']} > {rcfg['cutoff']}: {(adata.obs[KEY] != 'Organoid').sum()} tumour spots")
        if rcfg.get("reassign"):
            n = annotation.reassign(adata, KEY, rcfg["reassign"])
            log(f"{n} spots reassigned by rules")
        counts[sid] = adata.obs[KEY].value_counts()
        log(counts[sid].to_string())
        log("wrote", cfg.write_stage(adata, sid, "04_regions"))

        fig, _ = plotting.spatial(adata, [KEY, rcfg["feature"]], panel_size=6)
        save(fig, cfg.figure_dir(STEP, sid), "tumor_regions")

    if counts:
        pd.DataFrame(counts).fillna(0).astype(int).to_csv(cfg.table("tumor_region_counts.tsv"), sep="\t")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
