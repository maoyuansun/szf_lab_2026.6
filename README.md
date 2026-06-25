# scRNA-seq Analysis: P65f_fTcf21Cre vs P65f_f

Single-cell RNA sequencing analysis comparing immune cell populations between P65f_fTcf21Cre (KO) and P65f_f (NC) groups.

## Requirements

**R packages:**

```r
install.packages(c("tidyverse", "pheatmap", "ggrepel", "corrplot"))

# Bioconductor
BiocManager::install(c("Seurat", "harmony", "clusterProfiler",
                        "enrichplot", "org.Mm.eg.db"))

# GitHub
remotes::install_github("junjunlab/scRNAtoolVis")
install.packages("ggrastr")
```

## Input

Raw 10X Genomics matrix files organized as:

```
../01.data/matrix/
└── <sample_id>/
    └── filtered_feature_bc_matrix/
        ├── barcodes.tsv.gz
        ├── features.tsv.gz
        └── matrix.mtx.gz
```

Samples: CT21, CT25, CT26, CT28, CT30, CT31, CT33, CT35, CT37, CT40

## Usage

```bash
Rscript code.R
```

All outputs are written to `results/`.

## Pipeline

| Step | Description |
|------|-------------|
| QC | nFeature 400–6000, nCount 700–20000, mito < 7% |
| Integration | Harmony batch correction by sample |
| Clustering | Louvain resolution 2.0, tSNE visualization |
| Annotation | 10 cell types based on canonical markers |
| DEG | FindMarkers (Wilcoxon, min.pct=0.1, logfc=0.1) per cell type, KO vs NC |
| GO enrichment | CD8+ T cells only (clusterProfiler, ont=ALL) |

## Cell types

Macrophages, Microglia, Cd8_T, Cd4_T, Neutrophils, DCs, NK_Cells, B_Cells, Fibroblasts, Plasma_Cells

## Output structure

```
results/
├── ALL_data.rds                          # Processed Seurat object
├── tsne_celltype_cluster.pdf             # Annotation QC plot
├── number_sample.csv                     # Cell counts per sample
├── number_group.csv                      # Cell counts per group
├── figures/
│   ├── tsne_w8.pdf                       # tSNE colored by cell type
│   ├── celltype_tsne_label_w8.pdf        # tSNE with labels
│   ├── cell_pie_KO_w8.pdf               # Cell proportion (KO)
│   ├── cell_pie_NC_w8.pdf               # Cell proportion (NC)
│   ├── celltype_markers_heatmap.pdf      # Top marker gene heatmap
│   ├── Combined_Volcano.pdf             # Combined volcano across cell types
│   └── diff_<celltype>/
│       ├── 01_DEG_*.csv                 # DEG table
│       └── 02_volcano_*.pdf             # Per-celltype volcano plot
└── diff_enrich/Cd8_T/
    ├── 01_DEG_*.csv                     # CD8+ T cell DEG table
    ├── 03_GO_enrichment_*.csv           # GO enrichment results
    └── 03_GO_enrichment_*.pdf           # GO dotplot
```
