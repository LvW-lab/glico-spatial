"""Configuration loading, per-sample paths and a small logger shared by the steps."""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterator, Optional

import anndata as ad
import yaml

REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_CONFIG = REPO_ROOT / "config" / "default.yaml"

# Intermediate AnnData files, one per per-sample step, in pipeline order.
STAGES = ["01_preprocessed", "02_scored", "03_external", "04_regions", "05_layers"]


def _resolve(path: str | Path, base: Path = REPO_ROOT) -> Path:
    p = Path(path)
    return p if p.is_absolute() else base / p


@dataclass
class Config:
    """Parsed configuration plus the resolved data and results directories."""

    raw: dict
    path: Path
    data_dir: Path
    results_dir: Path
    only_sample: Optional[str] = None

    def __getitem__(self, key: str) -> Any:
        return self.raw[key]

    def get(self, key: str, default: Any = None) -> Any:
        return self.raw.get(key, default)

    # ------------------------------------------------------------- samples
    def samples(self) -> Iterator[tuple[str, dict]]:
        """Yield (sample_id, sample_config), honouring --sample."""
        all_samples = self.raw.get("samples") or {}
        if self.only_sample and self.only_sample not in all_samples:
            raise KeyError(f"sample {self.only_sample!r} is not defined in {self.path}")
        for sid, scfg in all_samples.items():
            if self.only_sample and sid != self.only_sample:
                continue
            yield sid, scfg or {}

    def sample(self, sample_id: str) -> dict:
        return self.raw["samples"][sample_id] or {}

    # --------------------------------------------------------------- paths
    def data_path(self, name: str, required: bool = True) -> Optional[Path]:
        """Path of an input below data_dir (absolute paths are kept as they are)."""
        if not name:
            return None
        p = _resolve(name, self.data_dir)
        if not p.exists():
            if required:
                raise FileNotFoundError(
                    f"input not found: {p}\n"
                    "See data/README.md for the inputs the pipeline expects, or edit "
                    f"data_dir / the sample entries in {self.path}."
                )
            return None
        return p

    def processed(self, sample_id: str, *parts: str) -> Path:
        p = self.results_dir.joinpath("processed", sample_id, *parts)
        p.parent.mkdir(parents=True, exist_ok=True)
        return p

    def table(self, *parts: str) -> Path:
        p = self.results_dir.joinpath("tables", *parts)
        p.parent.mkdir(parents=True, exist_ok=True)
        return p

    def figure_dir(self, step: str, sample_id: Optional[str] = None) -> Path:
        p = self.results_dir / "figures" / step
        if sample_id:
            p = p / sample_id
        p.mkdir(parents=True, exist_ok=True)
        return p

    def rscript(self) -> str:
        return str(self.raw.get("rscript") or "Rscript")

    # --------------------------------------------------------------- AnnData
    def stage_path(self, sample_id: str, stage: str) -> Path:
        return self.processed(sample_id, f"{stage}.h5ad")

    def read_stage(self, sample_id: str, stage: str) -> ad.AnnData:
        p = self.stage_path(sample_id, stage)
        if not p.exists():
            raise FileNotFoundError(
                f"{p} not found: run the step that writes '{stage}' for {sample_id} first."
            )
        return ad.read_h5ad(p)

    def write_stage(self, adata: ad.AnnData, sample_id: str, stage: str) -> Path:
        p = self.stage_path(sample_id, stage)
        adata.write_h5ad(p)
        return p

    def latest_stage(self, sample_id: str) -> ad.AnnData:
        """The most advanced per-sample AnnData that exists."""
        for stage in reversed(STAGES):
            if self.stage_path(sample_id, stage).exists():
                return self.read_stage(sample_id, stage)
        raise FileNotFoundError(f"no processed AnnData for {sample_id}: run step 01 first.")


def load_config(path: Optional[str] = None, sample: Optional[str] = None) -> Config:
    cfg_path = _resolve(path) if path else DEFAULT_CONFIG
    with open(cfg_path, encoding="utf-8") as fh:
        raw = yaml.safe_load(fh)
    return Config(
        raw=raw,
        path=cfg_path,
        data_dir=_resolve(raw.get("data_dir", "data")),
        results_dir=_resolve(raw.get("results_dir", "results")),
        only_sample=sample,
    )


def cli_config(description: str, per_sample: bool = True) -> Config:
    parser = argparse.ArgumentParser(description=description,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--config", default=None, help="YAML configuration file")
    if per_sample:
        parser.add_argument("--sample", default=None,
                            help="run a single sample (default: every sample in the config)")
    args = parser.parse_args()
    return load_config(args.config, getattr(args, "sample", None))


class StepLog:
    """Prints messages and keeps a copy in results/logs/<step>.log."""

    def __init__(self, cfg: Config, step: str):
        self.file = cfg.results_dir / "logs" / f"{step}.log"
        self.file.parent.mkdir(parents=True, exist_ok=True)
        self.file.write_text("", encoding="utf-8")

    def __call__(self, *parts: Any) -> None:
        msg = " ".join(str(p) for p in parts)
        print(msg, flush=True)
        with open(self.file, "a", encoding="utf-8") as fh:
            fh.write(msg + "\n")

    def section(self, title: str) -> None:
        self(f"\n=== {title} " + "=" * max(0, 66 - len(title)))
