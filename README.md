# singlecell-ai

A single-cell RNA-seq workflow - quality control, clustering, annotation - followed by a deep generative model on the same data, and a look at where drug targets are expressed cell type by cell type. The standard workflow through annotation is built and published; scVI and the drug-target figure are not.

## The question

Two parts:

1. How does a deep generative model (scVI) compare with the standard PCA-based workflow on the same dataset?
2. Which cell types express a given drug's target - and does the target appear in cell types the drug is not aimed at?

The second question is where single-cell resolution earns its keep. Bulk expression averages across every cell type in a sample, so a target expressed in one population and absent from another looks the same as one expressed moderately everywhere.

## Data

PBMC3k - 2,700 peripheral blood mononuclear cells (10x Genomics), via `scanpy.datasets.pbmc3k()`. Chosen because its cell types are established, so the annotation here can be checked against the published one rather than taken on trust.

## Method

*The design in full. The Status list below records what is built.*

- QC: mitochondrial fraction (<5%), minimum genes per cell, minimum cells per gene, with the thresholds shown on violin plots before filtering.
- Normalisation to 10,000 counts per cell, then log1p. Raw counts are retained in a layer because scVI models counts directly.
- 2,000 highly variable genes, scaling, PCA, nearest-neighbour graph.
- Leiden clustering, checked at three resolutions for stability.
- Manual marker-based annotation, compared against the published PBMC3k labels.
- scVI: a variational autoencoder with a negative binomial likelihood, giving a 10-dimensional latent representation. UMAPs from PCA and from the scVI latent space are compared directly.
- A logistic regression classifier on the scVI latent space, reported as a confusion matrix with the biologically expected confusions (CD4/CD8 T, the two monocyte populations) discussed rather than treated as plain error.
- Drug-target genes from DGIdb plotted across annotated cell types.

## What quality control removed

`figures/violin_qc_before.png` shows the three metrics before any filtering, so the thresholds can be seen against the distributions they cut.

| Step | Cells | Genes |
| --- | --- | --- |
| Loaded | 2,700 | 32,738 |
| `min_genes=200`, `min_cells=3`, `pct_counts_mt < 5` | 2,643 | 13,714 |
| Doublet tail, `n_genes_by_counts < 2500` | **2,638** | 13,714 |

**13 mitochondrial genes were detected**, which is reported because the filter depends on it. `MT-` prefix matching is a naming convention, not a guarantee; had it matched nothing, `pct_counts_mt < 5` would have kept every cell and raised no error.

A high mitochondrial fraction marks a dying cell - the membrane has ruptured, cytoplasmic mRNA has leaked out, and the mitochondria, which have their own membranes, remain as a disproportionate share of what is left. Five per cent is conventional for PBMCs and is tissue-dependent; cardiac and skeletal muscle are legitimately far higher.

2,638 is the figure the canonical PBMC3k walkthrough reaches.

## Choosing the number of principal components

`figures/pca_variance_ratio_elbow.png`. The elbow is early: PCs 1-7 carry 6.7% of variance, and the next 23 add 4.1 points, about 0.18% each.

| PCs | Cumulative variance |
| --- | --- |
| 7 | 6.7% |
| 20 | 9.1% |
| 30 | 10.8% |
| 50 | 14.1% |

**30 components were used for the neighbour graph, not 7.** The elbow marks where variance stops concentrating, not where information stops: later components carry small but real distinctions between closely related populations - CD4 against CD8 T cells, the two monocyte subsets - which do not register as much variance because those groups are similar and not large. Cutting at the elbow would risk collapsing exactly the distinctions the annotation depends on.

**10.8% cumulative variance is not a low number here.** `sc.pp.scale` gives every gene unit variance, so total variance equals the gene count and no component can dominate. This is what scaling produces, not evidence that PCA failed.

## Choosing the clustering resolution

`figures/umap_resolutions.png`. Leiden was run at three resolutions, as planned.

| Resolution | Clusters |
| --- | --- |
| 0.5 | 7 |
| 1.0 | 9 |
| 1.5 | 14 |

Stability was measured two ways, because the obvious measure is misleading on its own. Adjusted Rand index gives 0.642 between 0.5 and 1.0 and 0.570 between 1.0 and 1.5 - moderate values that look like instability. They are not: ARI penalises splitting exactly as heavily as disagreement, so a clustering that cleanly subdivides another scores poorly by construction.

The question that matters is whether a finer resolution **subdivides** the coarser clusters or **rearranges** them, which is a containment measure - for each fine cluster, the fraction of its cells lying in a single coarse cluster:

| Transition | Median containment | Clusters below 0.9 |
| --- | --- | --- |
| 0.5 to 1.0 | **0.998** | 1 of 9 |
| 1.0 to 1.5 | 0.953 | **6 of 14** |

**Resolution 1.0 is the finest resolution at which the structure is still nested.** Going to 1.5 begins to move cells between populations rather than split them.

## Cell types

`figures/umap_celltypes.png` and `figures/dotplot__markers_check.png`. Markers from a Wilcoxon rank-sum test of each cluster against all other cells (`results/cluster_markers.csv`), matched manually against canonical PBMC markers.

| Cluster | n | Cell type | Decisive markers (mean expression) |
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

**Cluster 0 was the one that needed deciding.** Its top genes are entirely ribosomal proteins with no lineage marker, which fits either naive lymphocytes - transcriptionally quiet, dominated by ribosomal transcripts - or poor-quality cells. Checking specific genes settled it: CD3D at 2.04 makes it unambiguously T, CD8A and CD8B at noise level make it CD4, and higher CCR7 and SELL with lower S100A4 than cluster 1 make it naive rather than memory. The call rests on markers present, not on markers absent.

**A single marker is rarely decisive.** Cluster 5 (NK) shows FCGR3A at 2.16 - FCGR3A is CD16, which NK cells genuinely express, so it does not by itself identify the non-classical monocytes. Cluster 3 is distinguished by FCGR3A together with LYZ 3.48 and CST3 3.89; cluster 5 has GNLY and NKG7 instead.

**Agreement with the published annotation.** The published PBMC3k labelling has eight types: CD4 T, CD14 Mono, B, CD8 T, NK, FCGR3A Mono, DC, Platelet. This annotation recovers all eight and subdivides one of them - merge naive and memory CD4 T and the correspondence is exact. No population invented, none missed, none mislabelled.

**On reading the UMAPs.** Distances between clusters on a UMAP are not meaningful. UMAP optimises local neighbourhood structure and makes no attempt to preserve global distance, so two clusters drawn far apart are not more different than two drawn close, and cluster sizes on the plot reflect nothing real. These figures support "this is a distinct population" and not "these two populations are more related than those two". `random_state=0` is set on both Leiden and UMAP, so the layouts are reproducible.

## Limitations

mRNA abundance is not protein abundance, is not surface availability, and is not drug binding. This is one healthy donor's peripheral blood, so a target absent here may be abundant in the diseased tissue a drug is aimed at. The target-expression figures, when built, will indicate where to look for off-target activity; they will not establish it.

Dedicated doublet detection is not applied. Scrublet or DoubletFinder would be the proper treatment. The extreme tail of the count distribution is filtered instead, at `n_genes_by_counts < 2500`, which removed 5 cells - a partial substitute and not an equivalent one.

The annotation is manual and marker-based. It agrees with the published labelling, but both rest on the same canonical marker sets, so the agreement is a consistency check rather than independent validation.

## How to run it

```bash
conda env create -f environment.yml
conda activate singlecell-ai
jupyter lab notebooks/
```

`scanpy.datasets.pbmc3k()` downloads the data on first call, so nothing needs fetching by hand.

**Versions.** The results above were produced on Python 3.13, scanpy 1.13.1, anndata 0.14.0 and pandas 3.1.2, in Colab. Note that this repository runs pandas 3 while drug-response-predictor pins pandas 2.2.3: scanpy and anndata require pandas 2.3 or newer, so pandas 3 is a dependency here rather than a risk, whereas there the older version is pinned because it produced the reported figures.

The processed AnnData object is not committed. It is 76 MB, which is working data rather than source; re-running the notebook rebuilds it in about ten minutes.

## Status

- [x] Repository and plan
- [x] QC, clustering, annotation - **v0.1**
- [ ] scVI and latent-space classifier
- [ ] Drug-target figure
- [ ] v1.0

## License

MIT
