# Input data

The data are **not** part of this repository. Put them in this folder (or point
`data_dir` in `config/default.yaml` somewhere else) with the layout below. Every
path is set per sample in the config, so the names can differ.

```
data/
├── visium/
│   ├── U3054_A1/outs/                Space Ranger output of each capture area
│   └── U3235_D1/outs/
├── external/
│   ├── U3054_A1/                     per-spot tables merged in step 3
│   │   ├── chr7_smooth.txt
│   │   ├── region.txt
│   │   ├── glico_sep.txt
│   │   └── inv_prol_ssgsea_smooth.txt
│   └── U3235_D1/
│       └── ...
├── gene_sets/
│   ├── map4.txt                      GMT files scored in step 2
│   ├── neftel-states.txt
│   └── c2.all.v2023.2.Hs.symbols.gmt GMT used for the preranked GSEA in step 9
└── gene_set_effects/                 tables plotted in step 11 (optional)
    ├── DE_C2_U3054_GSC_vs_Org.tsv
    └── ...
```

## Visium (`visium_dir`)

The `outs` folder written by Space Ranger, read with `scanpy.read_visium`:

```
outs/
├── filtered_feature_bc_matrix.h5
└── spatial/
    ├── tissue_positions_list.csv  (or tissue_positions.csv)
    ├── scalefactors_json.json
    ├── tissue_hires_image.png
    └── tissue_lowres_image.png
```

## External per-spot tables (`external_dir`)

Every `.csv`, `.txt` or `.tsv` file in the folder (tab-separated for `.txt`/`.tsv`)
with a `barcodes` column matching the spot barcodes (e.g. `AACACTTGGCAAGGAA-1`).
All other columns are added to the spots; a column that already exists is replaced.
The pipeline uses:

| column | content | used in |
| --- | --- | --- |
| `chr7_smooth` | smoothed inferred copy number of chromosome 7 per spot (1 = diploid), from a CNV inference tool | tumour calling (step 4) |
| `region` | manual annotation of the organoid / sphere each spot belongs to (`glico_1`, `Glico_3`, `Spheres`, ...) | tumour labels, layer restriction |
| `glico_sep` | U3054 only: `normoxia`, `hypoxia` or `rest`, the side of the organoid relative to the hypoxic centre | layer split, reassignment |
| `<GENE_SET>` / `<GENE_SET>_smooth` | gene-set scores per spot, raw and spatially smoothed, computed outside this pipeline | figures, spatial correlation, GWR |

The feature lists in the config refer to these column names; features that are
absent are reported in the log and skipped.

## Gene sets

GMT format: one set per line, `name<TAB>description<TAB>gene1<TAB>gene2...`.
Collections from MSigDB (Hallmark, C2 curated) are available at
<https://www.gsea-msigdb.org/gsea/msigdb> under their own licence; the Neftel
cell-state signatures are from Neftel et al., *Cell* 2019.

## Gene-set effect tables (`c2_volcano.tables`, optional)

Tab-separated, one row per gene set, from a comparison of gene-set scores between
compartments (e.g. GSC vs. organoid spots):

| column | content |
| --- | --- |
| `gene_set` | gene-set name |
| `beta` | effect size |
| `pval_adj` | adjusted p-value |
| `comparison` | optional; rows are filtered to the comparison named in the config |

## Proteomics companion script (`R/proteomics`)

`limma_glico_vs_controls.R` takes a Perseus export (log2 intensities) with sample
columns named `<GLICO|Spheres|H9>_<line>_<replicate>` and `Gene names` /
`Protein names` columns. It is run separately; see the main README.
