# Single-cell RNA-seq of human blood cells (PBMC 3k): clustering, cell-type annotation and a classification check

A short, end-to-end single-cell analysis in Python (Scanpy): quality control, dimensionality reduction, clustering, marker-based cell-type annotation, and a cross-validated classifier that tests whether the annotated cell types are supported by gene expression.

![Summary figure](figures/00_summary.png)

## Summary

- **Data:** 10x Genomics PBMC 3k (peripheral blood mononuclear cells), loaded with `scanpy.datasets.pbmc3k()`. 2,700 cells and 32,738 genes before filtering.
- **Quality control:** removed cells with fewer than 200 or at least 2,500 detected genes, or 5% or more mitochondrial reads, and genes seen in fewer than 3 cells. This left 2,638 cells and 13,714 genes.
- **Processing:** library-size normalisation (10,000 counts per cell), log transform, 1,838 highly variable genes, scaling, PCA, nearest-neighbour graph (10 neighbours, 40 PCs), UMAP and Leiden clustering (resolution 0.8), giving 8 clusters.
- **Annotation:** clusters were named from known marker genes (Wilcoxon rank-sum test and dot plots), giving 7 cell types: CD4 T (44.8%), NK / CD8 T (16.3%), CD14+ monocytes (15.8%), B (12.9%), FCGR3A+ monocytes (8.4%), dendritic (1.4%) and platelets (0.5%).
- **Classifier check:** a logistic regression (L2, C = 0.01) on the scaled highly variable genes predicted cell type with 5-fold stratified cross-validation. Accuracy was 0.967 (balanced accuracy 0.926), against 0.448 for always guessing the largest class. After removing the 8 marker genes that were among the highly variable genes, accuracy was 0.961 (balanced 0.908).
- **Where it struggles:** the weakest classes were dendritic cells (recall 0.78, mostly confused with CD14+ monocytes), FCGR3A+ monocytes (0.89) and NK / CD8 T (0.92). Dendritic cells and platelets are rare (about 37 and 13 cells), so their estimates are noisy.
- **Biological sense check:** the strongest classifier genes were recognisable immune genes, for example CD79A and MS4A1 for B cells, FCER1A and CLEC10A for dendritic cells, GZMA, GZMK and NKG7 for NK / CD8 T cells, and PF4 and PPBP for platelets.

## Workflow

1. Load data and inspect quality metrics (genes per cell, counts per cell, mitochondrial fraction).
2. Filter cells and genes, then normalise and log-transform.
3. Select highly variable genes, scale, run PCA.
4. Build the neighbour graph, compute UMAP, cluster with Leiden.
5. Find marker genes per cluster and annotate cell types.
6. Train and cross-validate a classifier, with and without the marker genes used for annotation, and inspect the confusion matrix and top genes.

## Limitations

- The cell-type labels came from clustering the same expression data, so the classifier accuracy is a consistency check and not independent validation. The clustering also used all cells before the cross-validation split, which can make the accuracy slightly optimistic.
- Removing 8 marker genes does not remove all the information they carried, because many genes are correlated.
- Cluster 5 was merged into CD4 T from marker-plot evidence, but its top genes are mainly ribosomal genes and MALAT1, so that label is tentative.
- NK cells and CD8 T cells were not separated at this clustering resolution and are reported as one group.
- Annotation was done manually from a small marker list, with no automated reference annotation, doublet detection or batch correction.
- This is one small public dataset from a single sample, so no conclusions about populations or disease are made.

## Tools

Python 3.13 on Google Colab, Scanpy, AnnData, pandas, NumPy, scikit-learn, matplotlib, python-igraph and leidenalg.

## Files

- `pbmc_scrna.ipynb`: the full notebook, run top to bottom, with its outputs
- `figures/`: all figures (QC, variable genes, PCA, UMAP, markers, composition, confusion matrices, summary)
- `requirements.txt`: packages used (versions not pinned)

## Reproducing

Open the notebook in Google Colab and run the cells in order. No GPU is needed. The first cell installs the packages and downloads the dataset.
