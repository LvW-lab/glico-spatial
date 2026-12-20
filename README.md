# GLICO spatial transcriptomics

Analysis pipeline for 10x Visium spatial transcriptomics of patient-derived
glioblastoma stem-like cells (U3054, U3235) grown inside human cerebral organoids
(the GLICO model). Tumour spots are identified from their chromosome 7 gain, and
the pipeline then asks how tumour programmes are organised in space: which
programmes co-localise, how expression changes from the tumour core into the
surrounding organoid, and how tumour cells inside an organoid differ from tumour
cells grown as spheres.

**The data are not in this repository**, only the pipeline. See
[`data/README.md`](data/README.md) for the inputs the scripts expect.

## What it does

| step | script | what it does |
| --- | --- | --- |
| 1 | `01_preprocess.py` | Reads the Space Ranger output, computes QC metrics, normalises with analytic Pearson residuals (or log-normalisation, or SCTransform through R), then PCA, UMAP and Leiden clusters. |
| 2 | `02_gene_set_scores.py` | Scores gene sets per spot (GESECA-style: summed scaled expression / √n, median-centred and scaled) and smooths each score over the tissue with a 2-D LOESS (`R/smooth_scores.R`). Seurat-style module scores are optional. |
| 3 | `03_external_annotations.py` | Merges per-spot tables (inferred chr7 copy number, manual region annotation, precomputed gene-set scores) and draws the configured spatial maps. |
| 4 | `04_tumor_regions.py` | Calls tumour spots where smoothed chr7 copy number exceeds a per-sample cutoff and labels them by organoid (`Tumor_<region>`); optional Local Outlier Factor removal of isolated spots and rule-based reassignment. |
| 5 | `05_layers.py` | Builds concentric layers of spots around a tumour core (layer *k* = spots within a distance of layer *k*−1), restricted to the organoid the core is in and optionally split by side (normoxic / hypoxic). |
| 6 | `06_layer_gradients.py` | Correlates mean expression per layer with distance from the core for every gene (Pearson, BH-adjusted), with gradient curves and a volcano plot. |
| 7 | `07_spatial_correlation.py` | Spatially weighted correlation (row-standardised 10-NN weights) between gene-set scores and between genes, Ward-clustered and drawn as a dot matrix. |
| 8 | `08_gwr.py` | Geographically weighted regression between pairs of programmes (mgwr, adaptive Gaussian kernel), with a spot-permutation test of the global correlation. |
| 9 | `09_differential_expression.py` | Differential expression between two spot groups (e.g. tumour inside an organoid vs. tumour spheres) followed by preranked GSEA (gseapy). |
| 10 | `10_integrate_samples.py` | Scanorama integration of the samples, joint UMAP and Leiden clusters, joint clusters mapped back onto the tissue. |
| 11 | `11_gene_set_volcano.py` | Volcano plots of gene-set effects between compartments from precomputed tables. |

Steps 1–5 each write an AnnData file per sample to `results/processed/<sample>/`,
which the next step reads. Steps 6–9 read the latest of these, so any of them can
be re-run on its own.

## Installation

Python ≥ 3.9 and, for the LOESS smoothing (step 2), R ≥ 4.0 with only base
packages. SCTransform normalisation additionally needs the R package `Seurat`.

```bash
git clone https://github.com/LvW-lab/glico-spatial.git
cd glico-spatial
python -m venv .venv
source .venv/bin/activate          # Windows: .venv\Scripts\activate
pip install -r requirements.txt    # or: pip install -e .
```

If `Rscript` is not on the `PATH`, set its full path under `rscript` in the config.

## Usage

1. Put the data in `data/` as described in [`data/README.md`](data/README.md), or
   copy `config/default.yaml` and point `data_dir` and the per-sample paths at
   your files.
2. Run the whole pipeline:

   ```bash
   python scripts/run_all.py --config config/default.yaml
   ```

   or a range of steps, or one sample:

   ```bash
   python scripts/run_all.py --from-step 4 --to-step 6
   python scripts/run_all.py --sample U3054_A1 --to-step 5
   python scripts/07_spatial_correlation.py --sample U3235_D1
   ```

### Configuration

Everything sample-specific lives in [`config/default.yaml`](config/default.yaml):

- **global settings**: normalisation, LOESS span, number of neighbours for the
  spatial weights, GWR and GSEA parameters;
- **one block per sample**: paths, the chr7 cutoff and region column for tumour
  calling, the core label and layer settings, the genes and programmes for each
  analysis, and the spatial map panels;
- **integration** and **c2_volcano** blocks for the cross-sample steps.

A step whose block is missing for a sample is skipped for that sample, so a new
sample can be added with just `visium_dir` and the blocks it needs.

## Output

```
results/
├── processed/<sample>/   AnnData per step (01_preprocessed ... 05_layers), LOESS and GSEA work files
├── processed/integrated.h5ad
├── tables/               gene-set scores, tumour-region counts, layer gradients,
│                         spatial correlation matrices, GWR results, DE and GSEA tables
├── figures/<step>/       PDF and PNG of every figure
└── logs/<step>.log       what each step did, with counts and warnings
```

## R scripts

| script | purpose |
| --- | --- |
| `R/smooth_scores.R` | 2-D LOESS (`score ~ x * y`) of a per-spot score; called by step 2. |
| `R/sctransform.R` | SCTransform normalisation with Seurat; called by step 1 when `normalization: sctransform`. |
| `R/proteomics/limma_glico_vs_controls.R` | Companion proteomics analysis: limma comparisons of GLICO vs. H9 organoids, spheres vs. H9, and GLICO vs. spheres restricted to the GLICO-up proteins, per cell line. Run separately: `Rscript R/proteomics/limma_glico_vs_controls.R <protein_table.txt> <output_dir> [3117,3054,3235]` (needs `limma`). |

## Methods notes

- **Pearson residuals** keep only the most variable genes (`n_top_genes`, 3000 by
  default). Genes outside that set are reported as missing in steps 6–8; use
  `log_normalize` to keep every gene.
- **Spatially weighted correlation** between features *a* and *b* is
  Σᵢ Σⱼ∈kNN(i) wᵢⱼ (aⱼ − ā)(bⱼ − b̄) / ((n − 1) sₐ s_b) with row-standardised kNN
  weights over the spot coordinates.
- **Layers** use the spot centre coordinates in full-resolution image pixels, so
  `distance` (how far each layer reaches beyond the previous one) is in pixels
  and depends on the image resolution.
- The LOESS `span` is the fraction of all spots used in each local fit, so the
  amount of smoothing scales with the size of the capture area.

## License

MIT, see [`LICENSE`](LICENSE).
