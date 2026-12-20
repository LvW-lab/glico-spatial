"""Run the whole pipeline, or a range of steps.

  python scripts/run_all.py                      # every step, every sample
  python scripts/run_all.py --from-step 4        # resume at step 4
  python scripts/run_all.py --to-step 5 --sample U3054_A1
"""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
STEPS = [
    "01_preprocess.py",
    "02_gene_set_scores.py",
    "03_external_annotations.py",
    "04_tumor_regions.py",
    "05_layers.py",
    "06_layer_gradients.py",
    "07_spatial_correlation.py",
    "08_gwr.py",
    "09_differential_expression.py",
    "10_integrate_samples.py",
    "11_gene_set_volcano.py",
]
NOT_PER_SAMPLE = {"10_integrate_samples.py", "11_gene_set_volcano.py"}


def main(argv: list | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--config", default=None, help="YAML configuration file")
    parser.add_argument("--sample", default=None, help="run the per-sample steps for one sample only")
    parser.add_argument("--from-step", type=int, default=1, help=f"first step (1-{len(STEPS)})")
    parser.add_argument("--to-step", type=int, default=len(STEPS), help="last step")
    args = parser.parse_args(argv)

    # Each step runs in its own process, so worker pools or threads left behind by one
    # step (e.g. gseapy in step 9) cannot interfere with the next.
    for step in STEPS[args.from_step - 1: args.to_step]:
        print(f"\n{'=' * 70}\n{step}\n{'=' * 70}", flush=True)
        cmd = [sys.executable, str(HERE / step)]
        if args.config:
            cmd += ["--config", args.config]
        if args.sample and step not in NOT_PER_SAMPLE:
            cmd += ["--sample", args.sample]
        code = subprocess.call(cmd)
        if code:
            print(f"{step} failed with exit code {code}")
            return code
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
