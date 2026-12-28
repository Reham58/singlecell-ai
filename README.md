# singlecell-ai

PBMC3k is the dataset everyone learns single-cell analysis on, which is the reason I used it: the cell types are published, so my annotation can be checked against someone else's answer rather than taken on trust. The standard workflow through annotation is built and tagged. scVI and the drug-target figure are not.

## The two questions

How does a deep generative model compare with the ordinary PCA workflow on the same cells, and which cell types express a given drug's target - including the ones the drug was never aimed at.

The second is where single-cell resolution earns its place. Bulk expression averages across every cell type in a sample, so a target sitting in one population and absent from the rest looks the same as one expressed moderately everywhere, and the difference matters for what the drug does to the patient.

## Data

PBMC3k, 2,700 peripheral blood mononuclear cells from 10x Genomics, loaded with `scanpy.datasets.pbmc3k()`.

## What quality control removed

`figures/violin_qc_before.png` shows the three metrics before any filtering, so the thresholds can be read against the distributions they cut rather than taken on assertion.

| Step | Cells | Genes |
| --- | --- | --- |
| Loaded | 2,700 | 32,738 |
| `min_genes=200`, `min_cells=3`, `pct_counts_mt < 5` | 2,643 | 13,714 |
| Doublet tail, `n_genes_by_counts < 2500` | **2,638** | 13,714 |

13 mitochondrial genes were found, and I report that because the filter depends on it: `MT-` prefix matching is a naming convention rather than a guarantee, and had it matched nothing, `pct_counts_mt < 5` would have kept every cell without raising anything.

A high mitochondrial fraction marks a dying cell - the membrane has ruptured, cytoplasmic mRNA has leaked out, and the mitochondria have their own membranes and stay behind as a disproportionate share of what is left. Five per cent is the usual threshold for PBMCs and it is tissue-dependent; cardiac and skeletal muscle are legitimately far higher.

2,638 is the figure the canonical PBMC3k walkthrough reaches.

## From counts to a matrix PCA can use

Four steps sit between the QC table and the PCA below, and they change what PCA is actually run on.

| Step | What it does | Shape after |
| --- | --- | --- |
| `normalize_total(target_sum=1e4)` | Each cell scaled to 10,000 counts | 2,643 x 13,714 |
| `log1p`, then `adata.raw = adata` | Natural log of (count + 1); the full matrix kept aside | 2,643 x 13,714 |
| `n_genes_by_counts < 2500` | The doublet tail | 2,638 x 13,714 |
| `highly_variable_genes(n_top_genes=2000)`, then subset | Keep the 2,000 most variable genes | **2,638 x 2,000** |
| `scale(max_value=10)` | Each gene to zero mean and unit variance, clipped at 10 | 2,638 x 2,000 |

The QC table above lists both cell filters together because it is tracking the cell count, but they are not adjacent in the notebook: normalisation and the log run between them, which is why the first two rows here are still at 2,643.

Normalising first is what makes cells comparable: a cell with 8,000 counts and one with 1,500 differ mostly in how deeply they were sequenced, not in what they are. The log is because expression spans orders of magnitude and a handful of very high counts would otherwise dominate every distance.

**PCA therefore runs on 2,000 genes, not 13,714.** Selecting them is a real choice rather than a formality - genes that do not vary cannot separate cell types, and keeping all 13,714 buries the signal in noise from genes that are the same everywhere.

The raw log-normalised matrix is kept as `adata.raw` before the subset, and `rank_genes_groups` uses it rather than the scaled 2,000. Marker detection should see every gene at its real expression level, not 2,000 genes forced to unit variance - which is why `results/cluster_markers.csv` has 123,426 rows: 9 clusters x 13,714 genes.

## Choosing the number of components

`figures/pca_variance_ratio_elbow.png`. The elbow is early. PCs 1-7 carry 6.7% of the variance and the next 23 add 4.1 points between them, about 0.18% each.

| PCs | Cumulative variance |
| --- | --- |
| 7 | 6.7% |
| 20 | 9.1% |
| 30 | 10.8% |
| 50 | 14.1% |

I used 30 for the neighbour graph rather than 7. The elbow marks where variance stops concentrating rather than where information stops: the later components carry small real distinctions between populations that resemble each other - CD4 against CD8 T cells, the two monocyte subsets - which never register as much variance because those groups are similar and not large. Cutting at the elbow would risk losing exactly the distinctions the annotation depends on.

10.8% is not a low number here. `sc.pp.scale` gives every gene unit variance, so the total equals the gene count and no component can dominate; this is what scaling produces rather than evidence that PCA failed.

## Choosing the resolution

`figures/umap_resolutions.png`. Leiden at three resolutions, side by side; `figures/umap_leiden.png` is the one I settled on, on its own and before any cell type was named.

| Resolution | Clusters |
| --- | --- |
| 0.5 | 7 |
| 1.0 | 9 |
| 1.5 | 14 |

I measured stability two ways, because the obvious measure misleads on its own. Adjusted Rand index gives 0.642 between 0.5 and 1.0 and 0.570 between 1.0 and 1.5, which reads as instability and is not: ARI penalises splitting as heavily as disagreement, so a clustering that cleanly subdivides another scores badly by construction.

The question is whether a finer resolution subdivides the coarser clusters or rearranges them, which is containment - for each fine cluster, the fraction of its cells lying in a single coarse one.

| Transition | Median containment | Clusters below 0.9 |
| --- | --- | --- |
| 0.5 to 1.0 | **0.998** | 1 of 9 |
| 1.0 to 1.5 | 0.953 | **6 of 14** |

Resolution 1.0 is the finest at which the structure is still nested. Going to 1.5 starts moving cells between populations rather than splitting them.

## Cell types

`figures/umap_celltypes.png` and `figures/dotplot__markers_check.png`. Markers from a Wilcoxon rank-sum test of each cluster against the rest (`results/cluster_markers.csv`), matched by hand against canonical PBMC markers. `figures/rank_genes_groups_leiden_markers.png` is the ranked panel I read them off, which is worth keeping beside the table because it shows how far ahead of the rest each deciding marker actually sat.

| Cluster | n | Cell type | Markers that decided it (mean expression) |
| --- | --- | --- | --- |
| 0 | 655 | CD4 T naive | CD3D 2.04, CCR7 0.87, S100A4 1.66 |
| 1 | 512 | CD4 T memory | CD3D 2.24, IL7R 1.65, S100A4 2.88 |
| 4 | 435 | CD14 Mono | CD14 1.55, LYZ 5.10, FCGR3A 0.16 |
| 2 | 342 | B | MS4A1 2.14, CD79A 2.80 |
| 6 | 285 | CD8 T | CD3D 2.36, CD8A 1.08, CD8B 0.87 |
| 3 | 204 | FCGR3A Mono | FCGR3A 2.48, MS4A7 1.56, CD14 0.43 |
| 5 | 156 | NK | GNLY 4.32, NKG7 4.70, CD3D 0.20 |
| 7 | 36 | DC | FCER1A 2.15, CST3 4.29 |
| 8 | 13 | Platelet | PPBP 5.92, PF4 5.00 |

Cluster 0 is the one that needed deciding. Its top genes are ribosomal proteins and nothing else, which fits naive lymphocytes - transcriptionally quiet, dominated by ribosomal transcripts - and fits poor-quality cells equally well. Rather than argue from what was missing I checked specific genes: CD3D at 2.04 makes it T, CD8A at 0.27 and CD8B at 0.50 against the CD8 T cluster's 1.08 and 0.87 make it CD4, and higher CCR7 and SELL with lower S100A4 than cluster 1 make it naive rather than memory. Those CD8 values are the second highest of the nine clusters rather than nothing at all, so the call rests on the CD3D, CCR7 and S100A4 pattern and on the dotplot showing CD8 detected in only a small minority of these cells - not on CD8 being absent.

One marker is rarely enough on its own. Cluster 5, the NK cells, shows FCGR3A at 2.16 - FCGR3A is CD16 and NK cells genuinely express it, so it does not identify the non-classical monocytes by itself. What separates cluster 3 is FCGR3A together with LYZ 3.48 and CST3 3.89, where cluster 5 has GNLY and NKG7 instead.

**Against the published annotation.** PBMC3k's published labelling has eight types: CD4 T, CD14 Mono, B, CD8 T, NK, FCGR3A Mono, DC, Platelet. Mine recovers all eight and splits one of them: merge naive and memory CD4 T and the two lists of type names match exactly, with none invented and none missing. That is a comparison of the type lists, not of individual cells - the published per-cell annotation is never loaded here, so nothing in this repository establishes that any particular cell carries the label the published annotation gives it.

**On reading the UMAPs.** Distance between clusters means nothing. UMAP optimises local neighbourhood structure and makes no attempt at global distance, so two clusters far apart are not more different than two drawn close, and the sizes on the plot reflect nothing real. These figures support "this is a distinct population" and not "these two are more related than those two". `random_state=0` is set on both Leiden and UMAP, so the layouts reproduce.

## Limitations

mRNA abundance is not protein abundance, is not surface availability, and is not drug binding. This is one healthy donor's peripheral blood, so a target absent here may be abundant in the diseased tissue a drug is aimed at; the target-expression figures, once built, will say where to look for off-target activity rather than establish it.

Dedicated doublet detection is not applied. Scrublet or DoubletFinder would be the proper treatment. What I did instead was filter the extreme tail of the count distribution at `n_genes_by_counts < 2500`, which removed 5 cells - a partial substitute rather than an equivalent one.

The annotation is manual and marker-based. It agrees with the published labelling, but both rest on the same canonical marker sets, so that agreement is a consistency check rather than independent validation.

## How to run it

```bash
conda env create -f environment.yml
conda activate singlecell-ai
jupyter lab notebooks/pbmc3k_workflow.ipynb
```

`scanpy.datasets.pbmc3k()` downloads the data on first call, so nothing needs fetching by hand.

**Versions.** The results above came from Python 3.13, scanpy 1.13.1, anndata 0.14.0 and pandas 3.1.2, run in Colab. This repository runs pandas 3 where drug-response-predictor pins pandas 2.2.3, and the two are deliberate rather than inconsistent: scanpy and anndata require pandas 2.3 or newer, so pandas 3 is a dependency here, where there the older version is pinned because it produced the reported figures. `environment.yml` pins Python 3.13, scanpy 1.13.1 and anndata 0.14.0 to match the run, and sets pandas to 2.3 or newer rather than to 3.1.2 exactly, because 2.3 is the floor scanpy and anndata actually require and the exact build that produced these figures is recorded in this paragraph rather than forced on anyone rebuilding the environment. I checked rather than assumed: on win-64 the file solves, every package resolves from conda-forge, and the floor lands on pandas 3.1.2 anyway - the build these figures came from. That checks the file rather than the platform: the run itself was in Colab, so linux-64 is what produced the figures and win-64 is what was solved.

The processed AnnData object is not committed. It is 76 MB, which is working data rather than source, and re-running the notebook rebuilds it in about ten minutes.

## Status

- [x] Repository and plan
- [x] QC, clustering, annotation - **v0.1**
- [ ] scVI and latent-space classifier
- [ ] Drug-target figure
- [ ] v1.0

## License

MIT
