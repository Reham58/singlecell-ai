# singlecell-ai

A single-cell RNA-seq workflow - quality control, clustering, annotation - followed by a deep generative model on the same data, and a look at where drug targets are expressed cell type by cell type. No code has been written yet; this repository currently holds the plan and the environment.

## The question

Two parts:

1. How does a deep generative model (scVI) compare with the standard PCA-based workflow on the same dataset?
2. Which cell types express a given drug's target - and does the target appear in cell types the drug is not aimed at?

The second question is where single-cell resolution earns its keep. Bulk expression averages across every cell type in a sample, so a target expressed in one population and absent from another looks the same as one expressed moderately everywhere.

## Data

PBMC3k - ~2,700 peripheral blood mononuclear cells (10x Genomics), via `scanpy.datasets.pbmc3k()`. Chosen because its cell types are established, so the annotation here can be checked against the published one rather than taken on trust.

## Method

*The design in full. Nothing below is built yet - see the Status list.*

- QC: mitochondrial fraction (<5%), minimum genes per cell, minimum cells per gene, with the thresholds shown on violin plots before filtering.
- Normalisation to 10,000 counts per cell, then log1p. Raw counts are retained in a layer because scVI models counts directly.
- 2,000 highly variable genes, scaling, PCA, nearest-neighbour graph.
- Leiden clustering, checked at three resolutions for stability.
- Manual marker-based annotation, compared against the published PBMC3k labels.
- scVI: a variational autoencoder with a negative binomial likelihood, giving a 10-dimensional latent representation. UMAPs from PCA and from the scVI latent space are compared directly.
- A logistic regression classifier on the scVI latent space, reported as a confusion matrix with the biologically expected confusions (CD4/CD8 T, the two monocyte populations) discussed rather than treated as plain error.
- Drug-target genes from DGIdb plotted across annotated cell types.

## Limitations

*Limitations of the design as planned; none of it has been run yet.*

mRNA abundance is not protein abundance, is not surface availability, and is not drug binding. This is one healthy donor's peripheral blood, so a target absent here may be abundant in the diseased tissue a drug is aimed at. The target-expression figures indicate where to look for off-target activity; they do not establish it.

Doublet detection is not applied. Scrublet or DoubletFinder would be the proper treatment and the extreme tail of the count distribution is filtered as a partial substitute.

## How to run it

```bash
conda env create -f environment.yml
conda activate singlecell-ai
```

The environment is specified, but there is no code in this repository
yet - no notebooks, no scripts. `scanpy.datasets.pbmc3k()` downloads the data on
first call, so nothing needs fetching by hand once the analysis is written.

## Status

- [x] Repository and plan
- [ ] QC, clustering, annotation
- [ ] scVI and latent-space classifier
- [ ] Drug-target figure
- [ ] v1.0

## License

MIT
