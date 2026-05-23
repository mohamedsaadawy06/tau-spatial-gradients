# Astrocyte spatial gradients around tau pathology in Alzheimer's disease

Within-donor spatial transcriptomics analysis showing that astrocytes, myelin, and neurons form coordinated spatial gradients around tau pathology in human cortex.

## Finding

In Alzheimer's brain tissue, spots closer to tau aggregates show:
- **Astrocyte depletion** — ~45% fewer astrocytes at tau hotspots (GFAP, S100B, AQP4, GLUL ↓)
- **Reactive astrocyte SLC1A2 upregulation** — surviving astrocytes upregulate glutamate transporter
- **Demyelination** — MBP, PLP1, MAG, CNP strongly down near tau
- **Neuronal stress** — GAP43, SNAP25, STMN2 up near tau (repair/growth response)
- **Tau-specific** — these gradients are NOT present around amyloid plaques (Abeta control)

## Data

- `data/Visium_SPG_AD_wholegenome.h5ad` (519 MB) — 38K spots × 27.9K genes from ITC, 3 AD + 1 control donor, per-spot pTau immunofluorescence
- `data/Visium_SPG_AD_gene_metadata.csv` — gene symbol mapping
- **Source**: libD Visium_SPG_AD (Spangler et al., freely available from Lieber Institute)

## Scripts

| Script | Purpose |
|--------|---------|
| `astrocyte_spatial_gradient.py` | Main analysis: tau-distance gradients + Abeta specificity |
| `final_analyses.py` | Permutation test + Abeta control + coordination figure |
| `figure_astrocyte_gradient.py` | Summary figure (3-panel) |
| `task1_visualize.py` | Spatial tissue maps of gene expression |
| `make_h5ad.py` | Build h5ad from raw MTX |
| `convert_mtx.R` | Export Visium R data to MTX |

## Results

| File | Contents |
|------|----------|
| `data/astrocyte_tau_distance_corr.csv` | Spearman correlations of 18 genes vs tau-distance |
| `data/permutation_test_results.csv` | Empirical p-values (1000 shuffles) |
| `data/abeta_specificity_results.csv` | Tau vs Abeta gradient comparison |
| `data/figures/astrocyte_gradient_summary.png` | 3-panel summary |
| `data/figures/coordination_triad.png` | Astrocyte-myelin-neuron coordination |
| `data/figures/triad_spatial_maps.png` | Spatial maps of triad spots |
| `data/figures/br3880_spatial_gene_pTau.png` | Gene expression spatial maps |

## Reproducibility

1. Download raw data from libD's Visium_SPG_AD repository
2. Run `convert_mtx.R` to export MTX
3. Run `make_h5ad.py` to build h5ad
4. Run `astrocyte_spatial_gradient.py` → main results

Or skip steps 1-3 if you have the pre-built h5ad.

## Note on large files

`data/Visium_SPG_AD_wholegenome.h5ad` (519 MB) exceeds GitHub's 100 MB limit. Use Git LFS or download separately.
