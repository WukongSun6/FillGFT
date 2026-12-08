# FillGFT

**FillGFT: high-fidelity super-resolution filling and 3D reconstruction for spatial transcriptomics via graph Fourier transform.**

**Manuscript under review**

**Status:** This repository accompanies a manuscript currently under peer review.

The source code is not yet publicly available. It will be released upon acceptance.

FillGFT reconstructs expression at spatial locations that were never measured. It builds a
nearest-neighbour graph over the spot coordinates, diagonalises the graph Laplacian to obtain
the graph Fourier basis, extends that basis to the target coordinates, and reconstructs
expression with a low-pass filter in the spectral domain. The same machinery covers four
common settings:

| Setting | What FillGFT does | Typical gain |
| --- | --- | --- |
| **Visium** | fills the gaps between spots and/or cuts each spot into sub-spots | 3x (gap fill), 18x / 72x (sub-spots) |
| **Visium HD** | recovers the 16 um bins that were averaged into a coarser 32 um grid | 4x |
| **Slide-tags** | generates new single cells inside the tissue and imputes their expression | 2x - 4x |
| **3D stereo-seq** | fills within each section and creates intermediate z sections | 4x in xy, 2x in z |

The package has no deep-learning dependency and runs on CPU.

---

## Method

1. **Graph construction** (`get_lap_mtx_spot`): spatial coordinates are min-max normalised,
   a k-nearest-neighbour distance graph is built, and the (normalised) graph Laplacian is
   formed.
2. **Spectral decomposition** (`get_fourier_basis`): the Laplacian is diagonalised with
   `scipy.linalg.eigh`. Eigenvalues are graph frequencies; eigenvectors are the graph Fourier
   basis.
3. **Basis extension** (`fms_extend`): every Fourier mode is interpolated from the measured
   coordinates to the target coordinates with a kernel whose bandwidth depends on the mode,
   `sigma_j = alpha * exp(-beta * lambda_j)`. Low frequencies are extended smoothly, high
   frequencies keep a narrow kernel so that sharp structure is preserved. Available kernels:
   `gaussian`, `exponential`, `inverse`, `inverse_square`, `uniform`, or a user callable.
4. **GFT -> low-pass filter -> inverse GFT** (`fourier_filter`): expression is projected onto
   the extended basis, each mode is damped by `1 / (1 + c * lambda)`, and the result is
   transformed back to the spatial domain.
5. **Optional gene-network filtering**: with `is_gene_network=True` (and at most 5000 genes),
   the same filtering is applied along a gene co-expression graph.
6. **Value adjustment**: entries below `0.05 x` the gene's 95th percentile are set to zero when
   the gene's original 1st percentile is zero, which prevents invented expression.

For large tissues, the graph can be partitioned into overlapping tiles that are filled in
parallel and averaged in the overlap (`n_split`, `overlap`, `max_spot`).

---

## Installation

Python 3.10 is recommended.

```bash
# conda (recommended)
conda env create -f environment.yml
conda activate fillgft

# or pip
pip install -r requirements.txt
pip install -e .
```

Running from a source checkout also works without installation: the pipeline scripts add the
repository root to `sys.path` before `import fillgft`.

Core dependencies: `numpy`, `pandas`, `scipy`, `scikit-learn`, `scanpy`, `anndata`, `h5py`,
`matplotlib`, `kneed`, `tqdm`.

---

## Repository layout

```
FillGFT/
├── fillgft/                  core package
│   ├── utils.py              coordinate checks and array/pixel ratios
│   ├── gft.py                Laplacian, Fourier basis, basis extension, filtering
│   ├── fillgft.py            fill_spots_using_gft, SVG detection, tiling
│   └── fill.py               coordinate generation and platform entry points
├── pipelines/                four self-contained platform pipelines
│   ├── pipeline_visium.py
│   ├── pipeline_visiumHD.py
│   ├── pipeline_slidetags.py
│   └── pipeline_3Dstereoseq.py
├── scripts/                  case studies and benchmarks
│   ├── case1_visium_HumanBreastCancer/
│   ├── case2_visiumHD/
│   ├── case3_slidetags/
│   ├── case4_3D/
│   ├── benchmark/
│   ├── benchmark_sub/
│   └── benchmark_time/
├── bench/                    third-party methods for comparison (large; not tracked by git)
├── figures/                  generated figures (not tracked by git)
├── environment.yml
├── requirements.txt
├── pyproject.toml
└── README.md
```

---

## Quick start

### Visium

```python
import scanpy as sc
import fillgft

adata = sc.read_h5ad("CID4290.h5ad")          # obs[['array_col','array_row']], obsm['spatial']
adata.var_names_make_unique()
fillgft.check_adata(adata, norm_array=False)

# 1) fill the gaps between spots: each spot gains 2 new points (n -> 3n)
adata_fill = fillgft.fill_spot(adata, platform="Visium",
                               n_neighbors=6, c=1, is_gene_network=True)

# 2) sub-spots: 18 per spot for k=1, 72 per spot for k=2 (Visium)
adata_sub = fillgft.fill_subspot(adata, platform="Visium", k=1,
                                 n_neighbors=6, c=1, is_gene_network=True)
```

### Visium HD (recovering finer bins)

```python
import pandas as pd
import fillgft

children = pd.read_csv("Visium_HD_Human_Colon_Cancer_children.csv", index_col=0)
adata_fill = fillgft.fill_spots_using_gft(
    adata_32um,                                   # 2 x 2 aggregated 16 um bins
    fill_array_df=children[["array_col", "array_row"]],
    fill_spa_df=children[["spa_col", "spa_row"]],
    n_neighbors=8, c=0, alpha=0.5, beta=50, n_split=2,
    is_gene_network=False)
```

### Slide-tags

```python
adata_fill = fillgft.fill_slide(
    adata, celltype_key="cell_type", n_ratio=4,
    n_neighbors=15, c=0.001,
    spacing=0.9, spacing_global=0.35, support_factor=1.0)
```

### 3D stereo-seq

```python
# in-section interpolation (ST half-grid): 3 new points per spot
adata_xy = fillgft.fill_spot(adata_section, platform="ST",
                             n_neighbors=18, c=1, is_gene_network=False)

# or let the package interpolate whole intermediate sections between z slices
# (fill_3d always uses the default is_gene_network=True; the case-4 pipeline
#  implements the same z step with the flag exposed and tiling enabled)
adata_3d = fillgft.fill_3d(adata, spatial_key="spatial", n_neighbors=18, c=0.001)
```

The `pipelines/` scripts wrap these calls with the exact parameters used in the case studies
of this repository, including I/O, tiling, and saving.

---

## Platform pipelines

| Script | Case | Input | Key parameters (from the corresponding shell) |
| --- | --- | --- | --- |
| [`pipelines/pipeline_visium.py`](pipelines/pipeline_visium.py) | 1 - Visium breast cancer | Visium h5ad with array and pixel coordinates | `n_neighbors=6`, `c=1`, `alpha=1`, `beta=1`, `kernel=gaussian`, gene network ON (`scripts/case1_visium_HumanBreastCancer/shell_FillGFT.sh`) |
| [`pipelines/pipeline_visiumHD.py`](pipelines/pipeline_visiumHD.py) | 2 - Visium HD | `{sample}_sub.h5ad` + `{sample}_children.csv` | `n_neighbors=8`, `c=0`, `alpha=0.5`, `beta=50`, `kernel=gaussian`, gene network OFF, `n_split=2` (`scripts/benchmark_sub/shell_FillGFT.sh`) |
| [`pipelines/pipeline_slidetags.py`](pipelines/pipeline_slidetags.py) | 3 - Slide-tags | `*_spatial.csv` + `*_expression.csv.gz` | `n_ratio=4`, `n_neighbors=15`, `c=0.001`, `spacing=0.9`, `spacing_global=0.35`, `support_factor=1.0`, `max_dist_factor=2.0` (`scripts/case3_slidetags/run_all_samples.sh`) |
| [`pipelines/pipeline_3Dstereoseq.py`](pipelines/pipeline_3Dstereoseq.py) | 4 - FlySTA3D | stereo-seq h5ad with `new_x/new_y/new_z` | `n_neighbors=18`, `max_spot=5000`, `c=1` (xy) / `c=0.001` (z), `min_cells=30` (`scripts/case4_3D/shell_fill.sh`) |

Every script is self-documenting (`--help`) and writes results to a user-provided directory.
The case-2 pipeline consumes the aggregated Visium HD data produced by
`scripts/benchmark_sub/generate_simulation.py` (2 x 2 bins -> 32 um spots, children = the
16 um bins); the case-2 analysis notebooks read the `{sample}_FillGFT.csv` written by the
pipeline.

---

## API reference

### `fillgft.utils`

| Function | Description |
| --- | --- |
| `check_adata(adata, norm_array=False)` | Validate `obs[['array_col','array_row']]` and `obsm['spatial']`; optionally normalise the array coordinates; compute the array/pixel ratios. |
| `calculate_spa_ratio(adata)` | Estimate `uns['spa_col_ratio']` and `uns['spa_row_ratio']`. |
| `calculate_spatial_coord(adata)` | Recompute `obsm['spatial']` from array coordinates and the ratios. |

### `fillgft.gft`

| Function | Description |
| --- | --- |
| `get_lap_mtx_spot(adata, num_neighbors=12, normalization=False)` | kNN graph Laplacian of the spot coordinates. |
| `get_lap_mtx_gene(adata, cutoff=0.5, num_spots=5000)` | Gene co-expression graph Laplacian. |
| `get_fourier_basis(lap_mtx)` | Full eigendecomposition of the Laplacian. |
| `get_fourier_basis_partial(lap_mtx, num_low_frequency=1, num_high_frequency=0)` | Partial decomposition with `eigsh`. |
| `fourier_filter(exp_mtx, eigen_value, eigen_vector, c, inverse_eigen_vector=None)` | GFT, low-pass damping `1/(1+c*lambda)`, inverse GFT. |
| `fms_extend(fms, eigen_value, old_loc_df, new_loc_df, n_neighbors=36, alpha=1.0, beta=1.0, kernel='gaussian')` | Extend the Fourier basis to new coordinates. |
| `KERNELS` | Available interpolation kernels. |

### `fillgft.fillgft`

| Function | Description |
| --- | --- |
| `fill_spots_using_gft(adata, fill_array_df, fill_spa_df, n_neighbors=36, c=0.25, is_gene_network=True, alpha=1, beta=1, kernel='gaussian', n_split=None, overlap=0.1, max_spot=None)` | Core imputation. Returns original + generated points with `obs['fill']` 0/1. |
| `detect_svg(adata, ...)` | Spatially variable genes from low/high-frequency GFT scores. |
| `split_windows`, `fill_spots_tile`, `merge_tiles` | Manual tiling API. |

### `fillgft.fill`

| Function | Description |
| --- | --- |
| `generation_coord(adata, platform, ...)` | Coordinates of points between spots (`Visium`: 2 per spot, `ST`: 3 per spot, `slide`: per-cell-type sampling). |
| `subspot_coord(adata, platform, k=1)` | Sub-spot coordinates inside each spot. |
| `generate_intermediate(dataset_A, dataset_B)` | Midpoints between two point sets (used for 3D). |
| `fill_spot(adata, platform='Visium', n_neighbors=36, c=1, is_gene_network=True)` | Gap filling. |
| `fill_subspot(adata, platform, n_neighbors=36, c=1, is_gene_network=None, k=1)` | Sub-spot generation; returns the generated points only. |
| `fill_slide(adata, celltype_key='celltype', n_ratio=2.0, ...)` | Slide-tags cell generation + imputation. |
| `fill_3d(adata, spatial_key='spatial', n_neighbors=15, c=0.001, keep_original=False)` | Intermediate sections for 3D data. |

---

## Case studies and benchmarks

The `scripts/` tree contains the analysis code behind the paper:

* **Case 1 - Visium human breast cancer** (`scripts/case1_visium_HumanBreastCancer/`):
  gap filling and sub-spot generation on four samples; marker-gene, deconvolution and
  pathway-enrichment figures; STAGE comparison.
* **Case 2 - Visium HD** (`scripts/case2_visiumHD/`): 16 um bins recovered from 32 um
  aggregates; gene-level PCC, Leiden clustering, Jaccard and enrichment analyses. The input
  data are generated by `scripts/benchmark_sub/generate_simulation.py`.
* **Case 3 - Slide-tags** (`scripts/case3_slidetags/`): 2x / 3x / 4x generation of mouse and
  human tissues, held-out evaluation, neighbourhood enrichment, joint UMAP, Leiden Jaccard,
  and COMMOT cell-cell communication analysis.
* **Case 4 - FlySTA3D** (`scripts/case4_3D/`): xy and z resolution enhancement of five
  stereo-seq stacks; STAGE 3D comparison; black-background 3D visualisations.
* **Benchmarks** (`scripts/benchmark/`, `scripts/benchmark_sub/`, `scripts/benchmark_time/`):
  simulated fill / sub-spot benchmarks against STAGE, DIST, STRESS, BayesSpace and baseline
  interpolators, plus runtime/memory scaling with fixed 2000 genes and grids of
  20x20 to 1000x1000 spots.

Figures produced by these scripts are stored under `figures/` (not tracked by git).

> `bench/` is excluded from version control: it is large and each comparison method keeps
> its own license. Install those methods from their original repositories to rerun the
> benchmarks; the FillGFT package and pipelines do not depend on `bench/`.

---

## Tiling large tissues

A full spectral decomposition costs time and memory quadratic/cubic in the number of spots.
For large inputs, pass `max_spot` (automatic tiling) or `n_split`:

```python
adata_fill = fillgft.fill_spots_using_gft(
    adata, fill_array_df, fill_spa_df,
    max_spot=8000,          # roughly 8000 spots per tile
    overlap=0.1)            # 10% overlapping band, averaged
```

Tiles are processed in forked subprocesses, and each worker receives an even share of the
available CPUs as BLAS threads (4 tiles on 64 CPUs -> 4 processes x 16 threads). When
`fork` or `threadpoolctl` is unavailable, tiling falls back to sequential execution.

---

## Notes and limitations

* `fill_subspot(k=2)` multiplies the number of points by 4 with respect to `k=1`
  (Visium: 72 per spot), which can be memory intensive for large sections.
* Gene-network filtering is only applied when the input has at most 5000 genes.
* `fill_3d` does not expose `max_spot`; the case-4 pipeline implements the same z
  interpolation with tiling enabled.
* FillGFT interpolates whatever is stored in `X`; it does not model raw counts. The case-1
  Visium files contain raw counts (built with `sc.read_10x_mtx`, no normalisation), while
  the Visium HD, Slide-tags and stereo-seq cases use log-normalised expression. Apply the
  same preprocessing as the downstream analysis you want to reproduce, and keep it identical
  across methods that you compare.
* The Slide-tags sampler places cells with a Poisson-disk rule; `bandwidth` and `uniform_frac`
  are accepted for backward compatibility but are no longer used for positions.
