# Load required packages
library(Seurat)
library(tidyverse)
library(qs)
library(harmony)
library(clusterProfiler)
library(enrichplot)
library(org.Mm.eg.db)
library(CellChat)
library(pheatmap)
library(ggrepel)
library(ggrastr)
library(scRNAtoolVis)
library(corrplot)

# Set output directory
output_dir <- "results"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Color palette
my36colors <- c(
    "#E5D2DD", "#53A85F", "#F1BB72", "#F3B1A0", "#D6E7A3", "#57C3F3", "#476D87",
    "#E95C59", "#E59CC4", "#AB3282", "#23452F", "#BD956A", "#8C549C", "#585658",
    "#9FA3A8", "#E0D4CA", "#5F3D69", "#C5DEBA", "#58A4C3", "#E4C755", "#F7F398",
    "#AA9A59", "#E63863", "#E39A35", "#C1E6F3", "#6778AE", "#91D0BE", "#B53E2B",
    "#712820", "#DCC1DD", "#CCE0F5", "#CCC9E6", "#625D9E", "#68A180", "#3A6963",
    "#968175", "#6495ED", "#FFC1C1", "#f1ac9d", "#f06966", "#dee2d1", "#6abe83", "#39BAE8", "#B9EDF8", "#221a12",
    "#b8d00a", "#74828F", "#96C0CE", "#E95D22", "#017890"
)

# Function to read matrix data
read_matrix <- function(matrix_dir, sample_name) {
  data <- Read10X(data.dir = matrix_dir)
  seu_obj <- CreateSeuratObject(counts = data, assay = "RNA", min.cells = 3, min.features = 200)
  seu_obj$rawName <- sample_name
  return(seu_obj)
}

# Load 10X matrix data
matrix_dirs <- list.dirs("../01.data/matrix", recursive = FALSE)
seu_list <- list()

for (i in 1:length(matrix_dirs)) {
  dir_name <- basename(matrix_dirs[i])
  matrix_path <- file.path(matrix_dirs[i], "filtered_feature_bc_matrix")
  seu_obj <- read_matrix(matrix_path, dir_name)
  seu_list[[i]] <- seu_obj
}


# Merge Seurat objects
merged_seurat <- merge(
  x = seu_list[[1]],
  y = seu_list[2:length(seu_list)],
  merge.data = TRUE
)

merged_seurat$rawSample <- sub("^\\d+_", "", merged_seurat$rawName)

merged_seurat$Sample <- dplyr::recode(
    merged_seurat$rawSample,
    "CT25" = "KO1", "CT28" = "KO2", "CT33" = "KO3", "CT35" = "KO4", "CT31" = "KO5" ,
    "CT21" = "NC1", "CT30" = "NC2", "CT37" = "NC3", "CT40" = "NC4", "CT26" = "NC5"
)


# Assign groups
merged_seurat$Group <- dplyr::recode(
    merged_seurat$rawSample,
    "CT25" = "P65f_fTcf21Cre", "CT28" = "P65f_fTcf21Cre", "CT33" = "P65f_fTcf21Cre", "CT35" = "P65f_fTcf21Cre", "CT31" = "P65f_fTcf21Cre" ,
    "CT21" = "P65f_f", "CT30" = "P65f_f", "CT37" = "P65f_f", "CT40" = "P65f_f", "CT26" = "P65f_f"
)

merged_seurat$Sample <- factor(merged_seurat$Sample, levels = c("KO1", "KO2", "KO3", "KO4", "KO5", "NC1","NC2","NC3","NC4","NC5"))

merged_seurat$Group <- factor(merged_seurat$Group, levels = c("P65f_f", "P65f_fTcf21Cre"))

# Quality control filtering
merged_seurat[["percent.mito"]] <- PercentageFeatureSet(merged_seurat, pattern = "^mt-")
merged_seurat <- subset(
  merged_seurat,
  subset =
    nFeature_RNA > 400 &
      nFeature_RNA < 6000 &
      percent.mito < 7 &
      nCount_RNA > 700 &
      nCount_RNA < 20000
)

# Subclustering analysis
set.seed(42)

# Data normalization and processing
merged_seurat <- NormalizeData(merged_seurat)
merged_seurat <- FindVariableFeatures(merged_seurat, selection.method = "vst", nfeatures = 2000)
merged_seurat <- ScaleData(merged_seurat)
merged_seurat <- RunPCA(merged_seurat, npcs = 30)
merged_seurat <- RunHarmony(merged_seurat, group.by.vars = "Sample", reduction.use = "pca", dims.use = 1:30)
merged_seurat <- RunUMAP(merged_seurat, reduction = "harmony", dims = 1:30)
merged_seurat <- RunTSNE(merged_seurat, reduction = "harmony", dims = 1:30)
merged_seurat <- FindNeighbors(merged_seurat, reduction = "harmony", dims = 1:30)
merged_seurat <- FindClusters(merged_seurat, resolution = 2.0)


# Cell type markers
mouse_cell_type_markers_select <- list(
"Macrophages"=c("Cd68","Ccr2","Msr1","Ly6c2"),
"Microglia"=c("Tmem119","P2ry12","Hexb","Cx3cr1"),
"Cd8T"=c("Cd3e","Cd8a","Cd8b1", "Gzmb"),
"Neutrophils"=c("S100a8","S100a9","Csf3r","Cxcr2"),
"Cd4T"=c("Cd4", "Il7r", "Tcf7"),
"DCs"=c("Flt3","Zbtb46","Itgax","Clec9a"),
"NKs"=c("Nkg7","Gzma","Klrd1","Klrb1c"),
"B_Cells"=c("Cd79a","Cd79b","Ms4a1","Cd22"),
"Fibroblasts"=c("Col1a1","Col3a1","Serpinh1","Tm4sf1"),
"Plasmas"=c("Jchain","Irf4","Prdm1")
)



# Cell type annotation
merged_seurat$celltype <- dplyr::recode(
  merged_seurat$`RNA_snn_res.2`,
  "0"="Microglia", "1"="Microglia", "2"="Microglia", "3"="Macrophages", "4"="Macrophages",
  "5"="Macrophages", "6"="Macrophages", "7"="Neutrophils", "8"="Macrophages", "9"="Macrophages",
  "10"="Cd4_T", "11"="Cd8_T", "12"="Cd4_T", "13"="Cd8_T", "14"="Neutrophils",
  "15"="NKs", "16"="DCs", "17"="Macrophages", "18"="Cd8_T", "19"="Microglia",
  "20"="Microglia", "21"="DCs", "22"="NKs", "23"="Macrophages", "24"="Microglia",
  "25"="B_Cells", "26"="Microglia", "27"="Cd4_T", "28"="Microglia", "29"="Microglia",
  "30"="Macrophages", "31"="Macrophages", "32"="Fibroblasts", "33"="Plasmas", "34"="Neutrophils",
  "35"="Macrophages", "36"="DCs", "37"="Fibroblasts", "38"="Fibroblasts"
)

merged_seurat$celltype <- factor(merged_seurat$celltype, levels = names(sort(table(merged_seurat$celltype), decreasing = TRUE)))

# tsne visualization
p_celltype <- DimPlot(merged_seurat, reduction = "tsne", cols = my36colors, group.by = "celltype", label = TRUE)
p_cluster <- DimPlot(merged_seurat, reduction = "tsne", cols = my36colors, group.by = "RNA_snn_res.2", label = TRUE)
p_combined <- p_celltype | p_cluster
ggsave(file.path(output_dir, "tsne_celltype_cluster.pdf"), p_combined, width = 16, height = 8)

saveRDS(merged_seurat, file.path(output_dir, "ALL_data.rds"))

# Cell number statistics
cell_number <- table(merged_seurat$celltype, merged_seurat$Sample)
number <- cell_number %>% as.data.frame %>% pivot_wider(values_from = "Freq", names_from = "Var2")
write_csv(number, file.path(output_dir, "number_sample.csv"))

cell_number <- table(merged_seurat$celltype, merged_seurat$Group)
number <- cell_number %>% as.data.frame %>% pivot_wider(values_from = "Freq", names_from = "Var2")
write_csv(number, file.path(output_dir, "number_group.csv"))

# ── Figure outputs ─────────────────────────────────────────────────────────────

fig_dir <- file.path(output_dir, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

merged_seurat$Group <- factor(merged_seurat$Group, levels = c("P65f_fTcf21Cre", "P65f_f"))
merged_seurat$celltype <- factor(merged_seurat$celltype, levels = names(sort(table(merged_seurat$celltype), decreasing = TRUE)))

# tSNE without labels
p_tsne <- DimPlot(merged_seurat, reduction = "tsne", group.by = "celltype",
                  cols = my36colors, label = FALSE, raster = TRUE)
ggsave(file.path(fig_dir, "tsne_w8.pdf"), p_tsne, width = 8, height = 7)

# tSNE with labels
p_tsne_label <- DimPlot(merged_seurat, reduction = "tsne", group.by = "celltype",
                        cols = my36colors, label = TRUE, repel = TRUE, label.size = 3, raster = TRUE)
ggsave(file.path(fig_dir, "celltype_tsne_label_w8.pdf"), p_tsne_label, width = 8, height = 7)

# Group pie charts
cc <- merged_seurat@meta.data %>% group_by(celltype, Group) %>% summarise(n = n(), .groups = "drop")

p1 <- ggplot(filter(cc, Group == "P65f_fTcf21Cre"), aes(x = "", y = n, fill = celltype)) +
  geom_col() + coord_polar("y") + scale_fill_manual(values = my36colors) + theme_void() +
  labs(title = "KO") +
  theme(legend.position = "right", plot.title = element_text(hjust = 0.5))
ggsave(file.path(fig_dir, "cell_pie_KO_w8.pdf"), p1, width = 8, height = 7)

p2 <- ggplot(filter(cc, Group == "P65f_f"), aes(x = "", y = n, fill = celltype)) +
  geom_col() + coord_polar("y") + scale_fill_manual(values = my36colors) + theme_void() +
  labs(title = "NC") +
  theme(legend.position = "right", plot.title = element_text(hjust = 0.5))
ggsave(file.path(fig_dir, "cell_pie_NC_w8.pdf"), p2, width = 8, height = 7)

# Marker heatmap
Idents(merged_seurat) <- merged_seurat$celltype
all_markers <- FindAllMarkers(merged_seurat, only.pos = TRUE, min.pct = 0.3,
                               logfc.threshold = 0.5, max.cells.per.ident = 1000)

top10 <- all_markers %>% group_by(cluster) %>% top_n(10, wt = avg_log2FC)
dup   <- top10 %>% group_by(gene) %>% filter(n() > 1) %>% pull(gene) %>% unique()
fin   <- top10 %>% filter(!gene %in% dup) %>% group_by(cluster) %>% top_n(10, wt = avg_log2FC)

avg <- AverageExpression(merged_seurat, group.by = "celltype", slot = "data")$RNA
mat <- t(scale(t(avg[fin$gene, ])))
mat[mat > 3] <- 3; mat[mat < -2] <- -2

ann_row_df <- data.frame(Cluster = colnames(mat), row.names = colnames(mat))
ann_colors  <- list(Cluster = setNames(my36colors[1:ncol(mat)], colnames(mat)))
p_heatmap <- pheatmap(t(mat), color = colorRampPalette(c("navy", "white", "firebrick3"))(100),
  cluster_rows = FALSE, cluster_cols = FALSE,
  annotation_row = ann_row_df, annotation_colors = ann_colors,
  show_colnames = TRUE, show_rownames = TRUE, fontsize_row = 10, fontsize_col = 8,
  border_color = NA, annotation_names_row = FALSE, silent = TRUE)
ggsave(file.path(fig_dir, "celltype_markers_heatmap.pdf"), p_heatmap, width = 12, height = 4)

# Differential analysis for all cell types (volcano plots)
all_deg <- list()

for (ct in levels(merged_seurat$celltype)) {
  cdir <- file.path(fig_dir, paste0("diff_", gsub("[^[:alnum:]_]", "_", ct)))
  dir.create(cdir, showWarnings = FALSE)

  cells <- colnames(merged_seurat)[merged_seurat$celltype == ct]
  sub   <- subset(merged_seurat, cells = cells)
  DefaultAssay(sub) <- "RNA"
  Idents(sub) <- sub$Group
  deg <- FindMarkers(sub, ident.1 = "P65f_fTcf21Cre", ident.2 = "P65f_f",
                     min.pct = 0.1, logfc.threshold = 0.1, test.use = "wilcox", max.cells.per.ident = 2000)
  deg$gene <- rownames(deg)
  nm <- "P65f_fTcf21Cre_vs_P65f_f"
  write.csv(deg, file.path(cdir, paste0("01_DEG_", nm, ".csv")), row.names = FALSE)

  deg$dir <- "NS"
  deg$dir[deg$p_val_adj < 0.05 & deg$avg_log2FC >  0.25] <- "Up"
  deg$dir[deg$p_val_adj < 0.05 & deg$avg_log2FC < -0.25] <- "Down"
  deg$cluster <- ct
  all_deg[[ct]] <- deg

  pv <- ggplot(deg, aes(x = avg_log2FC, y = -log10(p_val), color = dir)) +
    ggrastr::geom_point_rast(size = 0.8, alpha = 0.6) +
    scale_color_manual(values = c(Up = "#E41A1C", Down = "#377EB8", NS = "#999999")) +
    theme_minimal() + labs(title = ct, x = "Log2FC", y = "-Log10(p)") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
    geom_vline(xintercept = c(-0.25, 0.25), linetype = "dashed")
  ggsave(file.path(cdir, paste0("02_volcano_", nm, ".pdf")), pv, width = 10, height = 8)
}

# Combined volcano
cdeg <- do.call(rbind, all_deg)

volcano_plot <- scRNAtoolVis::jjVolcano(
  diffData        = cdeg,
  log2FC.cutoff   = 0.1,
  pvalue.cutoff   = 0.05,
  tile.col        = corrplot::COL2('RdBu', 15)[4:22],
  size            = 5,
  back.col        = 'white',
  legend.position = c(0.5, 0.1),
  fontface        = 'italic'
) +
  scale_color_manual(
    values = c("sigDown" = "blue", "sigUp" = "red"),
    labels = c("sigDown" = "Up (P65f_f)", "sigUp" = "Up (P65f_fTcf21Cre)")
  ) +
  theme(
    legend.position = "right",
    legend.title    = element_blank(),
    axis.text.x     = element_text(size = 12, angle = 45, hjust = 1, vjust = 1),
    axis.text.y     = element_text(size = 12),
    axis.title      = element_text(size = 14),
    legend.text     = element_text(size = 12)
  )

num_clusters  <- length(unique(cdeg$cluster))
dynamic_width <- max(12, num_clusters * 1.5)
ggsave(file.path(fig_dir, "Combined_Volcano.pdf"),
       ggrastr::rasterise(volcano_plot, dpi = 300),
       width = dynamic_width, height = 8)

# Differential gene expression analysis
merged_seurat$Group <- factor(merged_seurat$Group, levels = c("P65f_fTcf21Cre", "P65f_f"))
cell_dir <- file.path(output_dir, "diff_enrich", "Cd8_T")
dir.create(cell_dir, recursive = TRUE, showWarnings = FALSE)

subset_obj <- subset(merged_seurat, celltype == "Cd8_T")
Idents(subset_obj) <- subset_obj$Group

deg_result <- FindMarkers(object = subset_obj, ident.1 = "P65f_fTcf21Cre", ident.2 = "P65f_f",
                         min.pct = 0.1, logfc.threshold = 0.1, test.use = "wilcox", max.cells.per.ident = 2000)

deg_result$gene <- rownames(deg_result)
comparison_name <- "P65f_fTcf21Cre_vs_P65f_f"
deg_file <- file.path(cell_dir, paste0("01_DEG_", comparison_name, ".csv"))
write.csv(deg_result, deg_file, row.names = FALSE)


# GO hypergeometric enrichment analysis
sig_genes <- deg_result$gene[deg_result$p_val_adj < 0.05]

go_result <- enrichGO(
  gene = sig_genes,
  OrgDb = org.Mm.eg.db,
  keyType = "SYMBOL",
  ont = "ALL",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.1,
  qvalueCutoff = 0.2,
  readable = TRUE
)

go_file <- file.path(cell_dir, paste0("03_GO_enrichment_", comparison_name, ".csv"))
write.csv(go_result@result, go_file, row.names = FALSE)

p_go <- dotplot(go_result, showCategory = 10) +
  ggtitle(paste0("GO Enrichment - CD8+ T cells (", comparison_name, ")"))
go_plot_file <- file.path(cell_dir, paste0("03_GO_enrichment_", comparison_name, ".pdf"))
ggsave(go_plot_file, p_go, width = 10, height = 8)
