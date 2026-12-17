# Bacterial single-cell transcriptomics of silkworm gut samples
# Downstream analysis from 10X count matrices and barcode-level annotations.

# ---- Input and output paths ----
input_dir <- "path/to/input"
output_dir <- "path/to/output"
sample_names <- c("DBM", "NBM")
matrix_dirs <- setNames(file.path(input_dir, "10x", sample_names), sample_names)
annotation_files <- setNames(file.path(input_dir, paste0(sample_names, "barcode_species.csv")), sample_names)
reference_dir <- file.path(input_dir, "reference")
gff_file <- file.path(reference_dir, "Enterococcus_mundtii.gff")
protein_file <- file.path(reference_dir, "protein.faa")
vfdb_fasta_file <- file.path(reference_dir, "VFDB_setB_pro.fas")
blast_file <- file.path(reference_dir, "em_vs_vfdb.txt")
show_score_letters <- TRUE  # Original exploratory cell-level comparison

# ---- Required packages ----
library(Seurat)
library(harmony)
library(tidyverse)
library(ComplexHeatmap)
library(circlize)
library(gggenes)
library(scales)
library(grid)

# ---- Input checks ----
require_columns <- function(x, columns, description) {
  missing <- setdiff(columns, names(x))
  if (length(missing)) stop(description, ": missing columns: ", paste(missing, collapse = ", "))
}
require_features <- function(object, features, description) {
  missing <- setdiff(features, rownames(object))
  if (length(missing)) stop(description, ": missing features: ", paste(missing, collapse = ", "),
                            ". Check feature IDs.")
}
require_finite_matrix <- function(x, description) {
  if (any(!is.finite(x))) stop(description, ": non-finite Z scores; check constant or missing genes.")
}

# ---- 1. Import expression matrices and attach cell annotations ----
if (identical(input_dir, "path/to/input") || identical(output_dir, "path/to/output")) {
  stop("Specify input_dir and output_dir before running.")
}
required_inputs <- unname(annotation_files)
missing_inputs <- required_inputs[!file.exists(required_inputs)]
if (length(missing_inputs) || any(!dir.exists(matrix_dirs))) {
  stop("Missing inputs: ", paste(c(missing_inputs, unname(matrix_dirs[!dir.exists(matrix_dirs)])), collapse = "; "))
}
if (!dir.exists(output_dir) && !dir.create(output_dir, recursive = TRUE)) stop("Cannot create output_dir.")
set.seed(1234)
scRNAlist <- vector("list", length(sample_names))
for (i in seq_along(sample_names)) {
  sample_name <- sample_names[i]
  counts <- Read10X(data.dir = matrix_dirs[[sample_name]])
  if (is.list(counts)) stop("Provide a single gene expression matrix for ", sample_name)
  scRNA <- CreateSeuratObject(counts, project = sample_name, min.cells = 3, min.features = 50)
  metadata <- read.csv(annotation_files[[sample_name]], stringsAsFactors = FALSE)
  require_columns(metadata, c("barcode", "species", "purity"), sample_name)
  metadata$barcode <- as.character(metadata$barcode)
  if (anyNA(metadata$barcode) || anyDuplicated(metadata$barcode)) stop("Missing/duplicate barcodes in ", sample_name)
  if (!all(colnames(scRNA) %in% metadata$barcode)) stop("Unmatched annotation barcodes in ", sample_name)
  metadata <- metadata[match(colnames(scRNA), metadata$barcode), , drop = FALSE]
  metadata$purity <- suppressWarnings(as.numeric(metadata$purity))
  if (anyNA(metadata$species) || anyNA(metadata$purity)) {
    stop("Missing species or non-numeric purity values in annotation file for ", sample_name)
  }
  scRNA$species <- metadata$species
  scRNA$purity <- metadata$purity
  scRNA_clean <- subset(scRNA, subset = purity >= 0.5)
  if (ncol(scRNA_clean) == 0) stop("No cells remain after the purity filter for ", sample_name)
  scRNAlist[[i]] <- scRNA_clean
}

# ---- 2. Cell quality control and feature filtering ----
for (i in seq_along(scRNAlist)) {
  scRNA_clean <- scRNAlist[[i]]
  nCount_threshold <- max(50, quantile(scRNA_clean$nCount_RNA, 0.02))
  nFeature_threshold <- max(20, quantile(scRNA_clean$nFeature_RNA, 0.02))
  scRNA_clean <- subset(scRNA_clean, subset = nCount_RNA > nCount_threshold &
                         nFeature_RNA > nFeature_threshold & nFeature_RNA < 600)
  # Remove features matching the rRNA naming pattern used in the original analysis.
  rRNA_genes <- grep("^16S|^23S|^5S|rrn", rownames(scRNA_clean), value = TRUE)
  scRNAlist[[i]] <- subset(scRNA_clean, features = setdiff(rownames(scRNA_clean), rRNA_genes))
}

# ---- 3. Merge, normalization, PCA and Harmony integration ----
scRNAlist_merge <- merge(x = scRNAlist[[1]], y = scRNAlist[-1], add.cell.ids = sample_names)
scRNAlist_merge$group <- sub("_.*$", "", colnames(scRNAlist_merge))
if (!all(scRNAlist_merge$group %in% sample_names) || !all(sample_names %in% scRNAlist_merge$group)) {
  stop("Unexpected sample prefixes after merging. Check add.cell.ids and barcode names.")
}
scRNAlist_merge <- NormalizeData(scRNAlist_merge, normalization.method = "LogNormalize", scale.factor = 1e3)
scRNAlist_merge <- FindVariableFeatures(scRNAlist_merge, selection.method = "vst", nfeatures = 2000,
                                       mean.cutoff = c(0.0125, 3), dispersion.cutoff = c(0.5, Inf))
scRNAlist_merge <- ScaleData(scRNAlist_merge)
scRNAlist_merge <- RunPCA(scRNAlist_merge, npcs = 50, features = VariableFeatures(scRNAlist_merge), verbose = FALSE)
scRNA_harmony <- IntegrateLayers(object = scRNAlist_merge, method = HarmonyIntegration,
                                 orig.reduction = "pca", new.reduction = "harmony", verbose = FALSE)
scRNA_harmony[["RNA"]] <- JoinLayers(scRNA_harmony[["RNA"]])

# ---- 4. Weissella cluster exclusion and global reintegration ----
# Reproduce the exclusion of the Weissella subcluster identified by its cross-species marker profile.
wei_cells_all <- WhichCells(scRNA_harmony, expression = species == "Weissella_paramesenteroides")
if (length(wei_cells_all) == 0) stop("No Weissella_paramesenteroides cells were found; check species annotations.")
wei_temp <- subset(scRNA_harmony, cells = wei_cells_all)
wei_temp <- NormalizeData(wei_temp) %>% FindVariableFeatures() %>% ScaleData() %>%
  RunPCA() %>% RunUMAP(dims = 1:10) %>% FindNeighbors(dims = 1:10) %>% FindClusters(resolution = 0.2)
if (!"4" %in% as.character(Idents(wei_temp))) stop("Expected Weissella cluster 4 is absent; confirm the exclusion.")
contamination_cells <- WhichCells(wei_temp, idents = "4")
clean_cells <- setdiff(colnames(scRNA_harmony), contamination_cells)
scRNA_harmony_clean <- subset(scRNA_harmony, cells = clean_cells)
scRNA_harmony_clean[["RNA"]] <- split(scRNA_harmony_clean[["RNA"]], f = scRNA_harmony_clean$orig.ident)
scRNA_harmony_clean <- NormalizeData(scRNA_harmony_clean)
scRNA_harmony_clean <- FindVariableFeatures(scRNA_harmony_clean)
scRNA_harmony_clean <- ScaleData(scRNA_harmony_clean)
scRNA_harmony_clean <- RunPCA(scRNA_harmony_clean, verbose = FALSE)
scRNA_harmony_clean <- IntegrateLayers(object = scRNA_harmony_clean, method = HarmonyIntegration,
                                       orig.reduction = "pca", new.reduction = "harmony", verbose = FALSE)
scRNA_harmony_clean[["RNA"]] <- JoinLayers(scRNA_harmony_clean[["RNA"]])
scRNA_harmony_clean <- FindNeighbors(scRNA_harmony_clean, reduction = "harmony", dims = 1:20)
scRNA_harmony_clean <- FindClusters(scRNA_harmony_clean, resolution = 0.5)
scRNA_harmony_clean <- RunUMAP(scRNA_harmony_clean, dims = 1:20, reduction = "harmony",
                               min.dist = 0.1, n.neighbors = 30, n.threads = 1)
# Reflect UMAP horizontally for display.
umap_coords <- scRNA_harmony_clean[["umap"]]@cell.embeddings
umap_coords[, 1] <- -1 * umap_coords[, 1]
scRNA_harmony_clean[["umap"]]@cell.embeddings <- umap_coords

# ---- 5. Global UMAP and species composition ----
scRNA_harmony_clean$group <- factor(scRNA_harmony_clean$group, levels = c("NBM", "DBM"))
global_umap_plot <- DimPlot(scRNA_harmony_clean,
                        reduction = "umap",
                        group.by = "group",
                        cols = c("#A7B75B", "#6BA4A7"),
                        pt.size = 0.5,
                        order = TRUE) +
  labs(title = "Global UMAP",
       x = "UMAP_1",
       y = "UMAP_2") +
  theme_bw(base_size = 14) +
  theme(
    aspect.ratio = 1,
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1.5),
    axis.title = element_text(size = 12, face = "bold", color = "black"),
    axis.text = element_text(size = 10, color = "black"),
    axis.ticks = element_line(color = "black"),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    legend.position = "right"
  )
ggsave(file.path(output_dir, "Global_UMAP.pdf"), global_umap_plot, width = 7, height = 6)
species_distribution_plot <- DimPlot(scRNA_harmony_clean,
                     group.by = "species",
                     pt.size = 1.2,
                     label = TRUE,
                     repel = TRUE) +
  theme_minimal() +
  theme(
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1.5),
    panel.grid = element_blank(),
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    aspect.ratio = 1
  ) +
  labs(title = "Species Distribution") +
  scale_color_manual(values = c(
    "Enterococcus_casseliflavus" = "#66C2A5",
    "Enterococcus_innesii" = "#8DA0CB",
    "Enterococcus_mundtii" = "#E78AC3",
    "Lactiplantibacillus_plantarum" = "#F8766D",
    "Weissella_paramesenteroides" = "#00BFC4"
  ))
ggsave(file.path(output_dir, "Species_Distribution.pdf"), species_distribution_plot, width = 7, height = 7)
df_group_species <- scRNA_harmony_clean@meta.data %>%
  group_by(group, species) %>%
  summarise(CellCount = n(), .groups = 'drop')
df_group_species$group <- factor(df_group_species$group, levels = c("NBM", "DBM"))
species_order <- df_group_species %>%
  group_by(species) %>%
  summarise(total = sum(CellCount)) %>%
  arrange(desc(total)) %>%
  pull(species)
df_group_species$species <- factor(df_group_species$species, levels = species_order)
df_percent <- df_group_species %>%
  group_by(group) %>%
  mutate(percent = CellCount / sum(CellCount) * 100)
species_composition_plot <- ggplot(df_percent, aes(x = group, y = percent, fill = species)) +
  geom_bar(stat = "identity", width = 0.7) +
  theme_minimal(base_size = 14) +
  labs(
    title = "Species Composition",
    x = "",
    y = "Percentage (%)",
    fill = "Species"
  ) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 1.5),
    axis.text.x = element_text(angle = 0, hjust = 0.5, face = "bold", color = "black"),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    aspect.ratio = 1
  ) +
  scale_fill_manual(
    values = c(
      "Enterococcus_casseliflavus" = "#66C2A5",
      "Enterococcus_innesii" = "#8DA0CB",
      "Enterococcus_mundtii" = "#E78AC3",
      "Lactiplantibacillus_plantarum" = "#F8766D",
      "Weissella_paramesenteroides" = "#00BFC4"
    )
  )
ggsave(file.path(output_dir, "Species_Composition.pdf"), species_composition_plot, width = 7, height = 7)

# ---- 6. E. mundtii subclustering in DBM ----
# E. mundtii cells were analyzed separately from the original integrated object.
em_cells <- WhichCells(scRNA_harmony, expression = species == "Enterococcus_mundtii")
em_obj <- subset(scRNA_harmony, cells = em_cells)
em_dbm <- subset(em_obj, subset = group == "DBM")
em_dbm <- NormalizeData(em_dbm)
em_dbm <- FindVariableFeatures(em_dbm)
em_dbm <- ScaleData(em_dbm)
em_dbm <- RunPCA(em_dbm)
em_dbm <- RunUMAP(em_dbm, dims = 1:6)
em_dbm <- FindNeighbors(em_dbm, dims = 1:6)
# Use the clustering at resolution 0.4.
em_dbm <- FindClusters(em_dbm, resolution = seq(0.1, 1.0, 0.1))
em_dbm$seurat_clusters <- em_dbm$RNA_snn_res.0.4
Idents(em_dbm) <- "seurat_clusters"
if (!setequal(as.character(Idents(em_dbm)), as.character(0:6))) {
  stop("Expected E. mundtii clusters 0-6 are absent.")
}
em_dbm$seurat_clusters <- factor(as.character(em_dbm$seurat_clusters), levels = as.character(0:6))
Idents(em_dbm) <- "seurat_clusters"
custom_colors2 <- c("#00777F", "#F7C34A", "#C6D282", "#76B177", "#7DBDB5", "#00334A",
                    "#E68445")
cluster_counts <- table(em_dbm$seurat_clusters)

# ---- Subcluster cell proportions ----
subcluster_proportion_df <- data.frame(
  Cluster = factor(names(cluster_counts), levels = as.character(0:6)),
  CellCount = as.integer(cluster_counts)
) %>%
  mutate(
    Proportion = CellCount / sum(CellCount) * 100,
    Label = sprintf("%.1f%%", Proportion)
  )
subcluster_proportion_plot <- ggplot(
  subcluster_proportion_df,
  aes(x = Cluster, y = Proportion, fill = Cluster)
) +
  geom_col(width = 0.72, color = "black", linewidth = 0.4) +
  geom_text(aes(label = Label), vjust = -0.35, size = 4, fontface = "bold") +
  scale_fill_manual(values = setNames(custom_colors2, as.character(0:6))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = "Cluster", y = "Cell proportion (%)") +
  theme_classic(base_size = 12) +
  theme(
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
    axis.line = element_blank(),
    axis.text = element_text(color = "black", face = "bold", size = 11),
    axis.title = element_text(color = "black", face = "bold", size = 12),
    legend.position = "none"
  )
ggsave(file.path(output_dir, "E_mundtii_DBM_Subcluster_Proportions.pdf"),
       subcluster_proportion_plot, width = 5.2, height = 4.0)

labels_df <- data.frame(
  cluster = names(cluster_counts),
  label = paste0("Cluster ", names(cluster_counts), "\n(n=", as.vector(cluster_counts), ")")
)
umap_data <- Embeddings(em_dbm, "umap") %>% as.data.frame()
colnames(umap_data)[1:2] <- c("umap_1", "umap_2")
umap_data$cluster <- as.character(em_dbm$seurat_clusters)
labels_df$cluster <- as.character(labels_df$cluster)
centroids <- umap_data %>%
  group_by(cluster) %>%
  summarize(umap_1 = median(umap_1), umap_2 = median(umap_2)) %>%
  left_join(labels_df, by = c("cluster"))
subcluster_umap_plot <- DimPlot(
  em_dbm,
  reduction = "umap",
  group.by = "seurat_clusters",
  label = FALSE,
  pt.size = 2.5
) +
  scale_color_manual(values = custom_colors2) +
  geom_text(
    data = centroids,
    aes(x = umap_1, y = umap_2, label = label),
    size = 4.5,
    fontface = "bold"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, size = 1),
    plot.title = element_text(hjust = 0.5),
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 10)
  ) +
  labs(title = "E. mundtii in DBM")
ggsave(file.path(output_dir, "E_mundtii_DBM_Subcluster_UMAP.pdf"), subcluster_umap_plot, width = 7, height = 6)

# ---- 7. Cell-level cluster marker analysis ----
markers_em_dbm <- FindAllMarkers(em_dbm, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
all_markers_em <- markers_em_dbm %>%
  filter(p_val_adj < 0.05) %>%
  arrange(cluster, desc(avg_log2FC))
write.csv(all_markers_em, file.path(output_dir, "E_mundtii_DBM_Positive_Markers.csv"), row.names = FALSE)
RunDEGAnalysis <- function(seurat_obj, clusters, min_pct = 0.1, logfc_thresh = 0.25) {
  all_markers <- list()
  for (cluster in clusters) {
    markers <- FindMarkers(
      object = seurat_obj,
      ident.1 = cluster,
      ident.2 = NULL,
      min.pct = min_pct,
      logfc.threshold = logfc_thresh,
      test.use = "wilcox",
      only.pos = FALSE,
      verbose = FALSE
    )
    markers$cluster <- cluster
    markers$gene <- rownames(markers)
    all_markers[[cluster]] <- markers
  }
  do.call(rbind, all_markers)
}
selected_clusters <- names(table(Idents(em_dbm)))
all_markers <- RunDEGAnalysis(em_dbm, selected_clusters)
sig_markers <- all_markers %>%
  filter(p_val_adj < 0.05 & abs(avg_log2FC) > 0.25) %>%
  arrange(cluster, desc(abs(avg_log2FC)))
write.csv(sig_markers, file.path(output_dir, "E_mundtii_DBM_Differential_Markers.csv"), row.names = FALSE)

# ---- 8. Distinct cluster-associated marker visualization ----
plot_distinct_cluster_markers <- function(em_dbm, output_dir) {
  get_exclusive_genes <- function(obj, cluster_id, used_genes, target_n = 5) {
    # Rank positive fold changes for visualization.
    m <- FindMarkers(obj, ident.1 = cluster_id, logfc.threshold = 0.01, min.pct = 0.01, only.pos = TRUE, verbose = FALSE)
    m$gene <- rownames(m)
    named <- m %>%
      filter(!grepl("^(CO646|Wp-gene|KTC40|LLW22|RS|id-)", gene)) %>%
      arrange(desc(avg_log2FC))
    ids <- m %>%
      filter(grepl("^(CO646|Wp-gene|KTC40|LLW22|RS|id-)", gene)) %>%
      arrange(desc(avg_log2FC))
    candidates <- c(named$gene, ids$gene)
    candidates_unique <- setdiff(candidates, used_genes)
    if(length(candidates_unique) < target_n) {
      warning("Fewer than five distinct markers for cluster ", cluster_id)
    }
    return(head(candidates_unique, target_n))
  }
  final_gene_list <- c()
  current_used <- c()
  for (i in 0:5) {
    new_genes <- get_exclusive_genes(em_dbm, i, current_used)
    final_gene_list <- c(final_gene_list, new_genes)
    current_used <- c(current_used, new_genes)
  }
  # Include selected Cluster 6 genes of biological interest.
  cluster6_fixed_genes <- c("liaX", "terS", "CO646-RS11150", "CO646-RS11045")
  c6_pool <- FindMarkers(em_dbm, ident.1 = 6, logfc.threshold = 0.01, only.pos = TRUE, verbose = FALSE)
  c6_pool$gene <- rownames(c6_pool)
  c6_candidates <- c6_pool %>% arrange(desc(avg_log2FC)) %>% pull(gene)
  c6_fillers <- setdiff(c6_candidates, c(current_used, cluster6_fixed_genes))
  c6_final <- unique(c(cluster6_fixed_genes, head(c6_fillers, 5)))
  c6_final <- head(c6_final, 5)
  final_gene_list <- c(final_gene_list, c6_final)
  require_features(em_dbm, final_gene_list, "Distinct cluster markers")
  if (anyDuplicated(final_gene_list)) {
    stop("Selected genes overlap between clusters; check the display gene list.")
  }
  dp <- DotPlot(em_dbm, features = final_gene_list, group.by = "seurat_clusters")
  plot_data <- dp$data
  plot_data$features.plot <- as.character(plot_data$features.plot)
  plot_data$features.plot[plot_data$features.plot == "CO646-RS11045"] <- "LYSIN"
  plot_data$features.plot[plot_data$features.plot == "CO646-RS11150"] <- "CAPSID"
  final_order <- final_gene_list
  final_order[final_order == "CO646-RS11045"] <- "LYSIN"
  final_order[final_order == "CO646-RS11150"] <- "CAPSID"
  plot_data$features.plot <- factor(plot_data$features.plot, levels = unique(final_order))
  p_dot_exclusive <- ggplot(plot_data, aes(x = features.plot, y = id, size = pct.exp, fill = avg.exp.scaled)) +
    geom_point(shape = 21, colour = "black", stroke = 0.2) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, name = "Expression") +
    scale_size(range = c(2, 8), name = "% Exp") +
    labs(title = "Selected cluster-associated genes", x = "", y = "Cluster") +
    theme_bw(base_size = 14) +
    theme(
      panel.grid = element_blank(),
      panel.border = element_rect(color = "black", linewidth = 1),
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 10, face = "italic", color = "black"),
      axis.text.y = element_text(size = 12, face = "bold", color = "black"),
      plot.title = element_text(hjust = 0.5, face = "bold")
    )
  print(p_dot_exclusive)
  ggsave(file.path(output_dir, "Cluster_Distinct_Marker_DotPlot.pdf"), p_dot_exclusive, width = 15, height = 6)
  invisible(p_dot_exclusive)
}

plot_distinct_cluster_markers(em_dbm, output_dir)

# ---- 9. Prophage and stress-associated gene expression ----
genes_config <- data.frame(
  gene = c("CO646-RS11150", "CO646-RS11110", "CO646-RS11155", "CO646-RS11075",
           "CO646-RS11680", "CO646-RS11090", "CO646-RS11675", "CO646-RS11685",
           "CO646-RS11025", "CO646-RS11160", "terS", "CO646-RS11670",
           "CO646-RS11045", "CO646-RS11650", "liaX", "recA.2", "CO646-RS09500", "nrdD.2"),
  label = c("CAPSID (RS11150)", "Tail Tube (RS11110)", "Portal Protein (RS11155)",
            "Baseplate (RS11075)", "Tail Spike (RS11680)", "Tape Measure (RS11090)",
            "Baseplate (Upper) (RS11675)", "Distal Tail (RS11685)", "Hypothetical Phage (RS11025)",
            "Terminase (L) (RS11160)", "Terminase (S) (RS11165)", "Phosphoesterase (RS11670)",
            "Endolysin (RS11045)", "Amidase (Helper) (RS11650)", "liaX (Wall Stress)",
            "recA (SOS Response)", "PspC (Stress) (RS09500)", "nrdD (DNA Rep)"),
  category = factor(rep(c("Structural", "Packaging & Lysis", "Stress & SOS"), c(9, 5, 4)),
                    levels = c("Structural", "Packaging & Lysis", "Stress & SOS"))
)
require_features(em_dbm, genes_config$gene, "Prophage and stress-associated heatmap")
avg_exp <- AverageExpression(em_dbm, features = genes_config$gene,
                             group.by = "seurat_clusters", assays = "RNA", layer = "data")$RNA
mat <- as.matrix(avg_exp)
colnames(mat) <- sub("^g", "", colnames(mat))
mat <- mat[genes_config$gene, as.character(0:6), drop = FALSE]
mat_scaled <- t(scale(t(mat)))  # Gene-wise Z scores across subclusters.
require_finite_matrix(mat_scaled, "Prophage and stress-associated heatmap")
col_fun <- colorRamp2(seq(-1.5, 2.5, length.out = 100),
                      colorRampPalette(c("#4575B4", "white", "#D73027"))(100))
label_colors <- c("#568F56", "#D98E73", "#568F56", "#D98E73", "black",
                  "#D98E73", "black", "black", "black", "#639FA6", "#639FA6",
                  "black", "#8874A3", "black", rep("black", 4))
selected_cluster_gene_heatmap <- Heatmap(
  t(mat_scaled), name = "Relative Intensity", col = col_fun,
  column_split = genes_config$category, column_title_gp = gpar(fontsize = 12, fontface = "bold"),
  column_gap = unit(2, "mm"), rect_gp = gpar(col = "white", lwd = 1.5),
  cluster_rows = FALSE, cluster_columns = FALSE,
  column_labels = genes_config$label, column_names_gp = gpar(col = label_colors, fontface = "bold", fontsize = 10),
  row_names_gp = gpar(fontsize = 13, fontface = "bold"), column_names_rot = 45,
  width = unit(15.5, "cm"), height = unit(5, "cm")
)
grDevices::pdf(file.path(output_dir, "Selected_Cluster_Gene_Expression_Heatmap.pdf"), width = 12, height = 5)
draw(selected_cluster_gene_heatmap, merge_legend = TRUE)
grDevices::dev.off()

# ---- 10. Prophage gene-cluster schematic ----
# Schematic of selected loci; arrows indicate layout, not strand.
build_prophage_gene_cluster <- function() {
  phage_data_real <- data.frame(
    molecule = "E. mundtii reference region",
    gene_id = c(
      "RS11045", "RS11075", "RS11090", "RS11100",
      "RS11110", "RS11150", "RS11155", "RS11160", "terS"
    ),
    short_label = c(
      "LYSIN", "Baseplate", "Tape\nMeasure", "Hypo",
      "Tail\nTube", "Capsid", "Portal", "Term\n(L)", "Term\n(S)"
    ),
    description = c(
      "N-acetylmuramoyl-L-alanine amidase",
      "Phage baseplate upper protein",
      "Tape measure protein",
      "Hypothetical protein",
      "Phage tail tube protein",
      "Phage capsid protein",
      "Phage portal protein",
      "Large terminase subunit",
      "Small terminase subunit"
    ),
    start = c(2322657, 2325920, 2329962, 2335581, 2336186, 2340194, 2341347, 2342900, 2344170),
    end   = c(2323643, 2328025, 2335010, 2336042, 2336662, 2341342, 2342885, 2344195, 2345045),
    direction = 1,
    Function_Class = c(
      "Lysis", "Tail Structure", "Tail Structure", "Tail Structure",
      "Tail Structure", "Head Structure", "Head Structure", "DNA Packaging", "DNA Packaging"
    )
  )
  phage_data_real <- phage_data_real %>%
    mutate(midpoint = (start + end) / 2)
  sci_colors <- c(
    "DNA Packaging"  = "#639FA6",
    "Head Structure" = "#568F56",
    "Tail Structure" = "#D98E73",
    "Lysis"   = "#8874A3"
  )
  p_real <- ggplot(phage_data_real, aes(xmin = start, xmax = end, y = 1, fill = Function_Class, forward = direction)) +
    geom_hline(yintercept = 1, color = "black", linewidth = 0.5) +
    geom_gene_arrow(
      arrowhead_height = unit(4, "mm"),
      arrowhead_width  = unit(3, "mm"),
      body_height      = unit(4, "mm"),
      color = "black", size = 0.3
    ) +
    geom_gene_label(
      aes(label = short_label),
      align = "centre", height = unit(4, "mm"),
      color = "white", fontface = "bold", size = 2.5
    ) +
    geom_text(
      aes(x = midpoint, label = gene_id),
      y = 1, vjust = -2,
      size = 3.5, fontface = "bold", color = "black"
    ) +
    geom_text(
      aes(x = midpoint, label = description),
      y = 1, vjust = 3, hjust = 1, angle = 30,
      size = 3, color = "black", fontface = "italic"
    ) +
    scale_x_continuous(
      name = "Genomic Position (bp)",
      labels = label_number(scale = 1/1000, suffix = "K", accuracy = 1),
      breaks = scales::pretty_breaks(n = 6),
      expand = expansion(mult = 0.1)
    ) +
    scale_fill_manual(values = sci_colors) +
    scale_y_continuous(limits = c(0.5, 1.5)) +
    theme_classic() +
    theme(
      axis.line.y = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.title.y = element_blank(),
      axis.line.x = element_line(color = "black"),
      axis.text.x = element_text(color = "black", size = 10, face = "bold"),
      axis.ticks.x = element_line(color = "black"),
      legend.position = "bottom",
      legend.title = element_blank(),
      plot.margin = margin(t = 20, r = 20, b = 20, l = 20)
    )
  p_real
}

# ---- Save prophage gene-cluster schematic ----
prophage_gene_cluster_plot <- build_prophage_gene_cluster()
ggsave(file.path(output_dir, "Prophage_Gene_Cluster.pdf"), prophage_gene_cluster_plot, width = 14, height = 5)

# ---- 11. VFDB annotation and protein-to-locus mapping ----
gff_attribute <- function(attributes, key) {
  stringr::str_match(attributes, paste0("(?:^|;)", key, "=([^;]+)"))[, 2]
}
read_vfdb_annotations <- function(blast_file, gff_file, vfdb_fasta_file) {
  blast_res <- read.table(blast_file, header = FALSE, sep = "\t", stringsAsFactors = FALSE)
  if (ncol(blast_res) != 12L) stop("BLASTP input must have the 12 standard outfmt 6 columns.")
  colnames(blast_res) <- c("Query", "Subject", "Identity", "AlignLen", "Mismatch", "Gap",
                          "QStart", "QEnd", "SStart", "SEnd", "Evalue", "BitScore")
  # Filter the supplied BLASTP hits.
  best_hits <- blast_res %>% filter(Evalue < 1e-10, Identity > 29) %>%
    arrange(Query, Evalue, desc(BitScore), desc(Identity)) %>% distinct(Query, .keep_all = TRUE)
  if (!nrow(best_hits)) stop("No BLASTP hits satisfy the retained VFDB thresholds.")
  gff_lines <- readLines(gff_file, warn = FALSE)
  cds_lines <- gff_lines[grepl("\tCDS\t", gff_lines)]
  if (!length(cds_lines)) stop("No CDS records in the supplied GFF.")
  attributes <- vapply(strsplit(cds_lines, "\t", fixed = TRUE), function(x) x[9], character(1))
  dictionary <- tibble(Query = gff_attribute(attributes, "protein_id"),
                       Locus_Tag = gff_attribute(attributes, "locus_tag"),
                       Product = gff_attribute(attributes, "product")) %>%
    filter(!is.na(Query)) %>% distinct() %>% filter(Query %in% best_hits$Query)
  if (anyDuplicated(dictionary$Query)) {
    stop("Ambiguous protein-to-locus mapping.")
  }
  if (length(setdiff(best_hits$Query, dictionary$Query)) ||
      any(is.na(dictionary$Locus_Tag) | is.na(dictionary$Product))) {
    stop("Incomplete GFF annotation for matched proteins. Supply the matching reference.")
  }
  headers <- readLines(vfdb_fasta_file, warn = FALSE)
  headers <- sub("^>", "", headers[startsWith(headers, ">")])
  annotation <- stringr::str_match(
    headers, "\\[([^\\[]+?) \\((VF[0-9]+)\\) - (.+?) \\((VFC[0-9]+)\\)\\]"
  )
  reference <- tibble(Subject = sub("[[:space:]].*$", "", headers),
                      VF_Name = annotation[, 2], VFID = annotation[, 3],
                      VFcategory = annotation[, 4], VFCID = annotation[, 5])
  if (anyDuplicated(reference$Subject)) stop("Duplicate VFDB subject IDs; confirm the database release.")
  if (length(setdiff(best_hits$Subject, reference$Subject))) stop("BLASTP subject IDs do not match the VFDB FASTA.")
  official <- left_join(best_hits, reference, by = "Subject")
  if (any(is.na(official$VFcategory) | is.na(official$VFCID))) {
    warning("Unclassified VFDB headers are excluded from the category plot.")
  }
  list(best_hits = best_hits, official = official, genes = left_join(best_hits, dictionary, by = "Query"))
}

# ---- 12. VFDB category summary ----
build_vfdb_category_plot <- function(vfdb_official) {
  vfcat_count <- vfdb_official %>%
    filter(!is.na(VFcategory), !is.na(VFCID)) %>%
    count(VFcategory, VFCID, name = "Number") %>%
    mutate(Percentage = Number / sum(Number) * 100,
           Category_label = paste0(VFcategory, " (", VFCID, ")"),
           Bar_label = sprintf("%d (%.1f%%)", Number, Percentage)) %>%
    arrange(desc(Number)) %>%
    mutate(Category_label = factor(Category_label, levels = Category_label))
  ggplot(vfcat_count, aes(x = Category_label, y = Number)) +
    geom_col(width = 0.70, fill = "#E7AAA4", color = "black", linewidth = 0.4) +
    geom_text(aes(label = Bar_label), vjust = -0.30, size = 3.2, color = "black") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.14))) +
    labs(x = NULL, y = "Number of VFDB matched proteins") +
    theme_classic(base_size = 12) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          axis.line = element_blank(), axis.text.x = element_text(angle = 55, hjust = 1, vjust = 1,
                                                                  size = 9, color = "black"),
          axis.text.y = element_text(size = 10, color = "black"),
          axis.title.y = element_text(size = 11, face = "bold"), panel.grid = element_blank(),
          plot.margin = margin(10, 10, 10, 10))
}

# ---- 13. VFDB protein-screening summary ----
build_vfdb_screening_donut <- function(total_proteins, matched_proteins) {
  df <- data.frame(Category = c("VFDB-matched", "Unmatched"),
                   Count = c(matched_proteins, total_proteins - matched_proteins))
  df$Percentage <- df$Count / total_proteins * 100
  df$end <- cumsum(df$Count) / total_proteins * 2 * pi
  df$start <- c(0, head(df$end, -1))
  ring_data <- bind_rows(lapply(seq_len(nrow(df)), function(i) {
    theta <- seq(df$start[i], df$end[i], length.out = 500)
    data.frame(x = c(sin(theta), rev(0.6 * sin(theta))),
               y = c(cos(theta), rev(0.6 * cos(theta))), Category = df$Category[i])
  }))
  colors <- c("VFDB-matched" = "#E7AA9C", "Unmatched" = "#D9D9D9")
  df$y <- c(0.525, -0.145)
  df$label <- sprintf("%s (%.1f%%)", format(df$Count, big.mark = ","), df$Percentage)
  ggplot() +
    geom_polygon(data = ring_data, aes(x, y, fill = Category, group = Category),
                 color = "#999999", linewidth = 0.30) +
    geom_rect(data = df, aes(xmin = 1.16, xmax = 1.29, ymin = y - 0.065, ymax = y + 0.065,
                             fill = Category), color = "#999999", linewidth = 0.3) +
    geom_text(data = df, aes(x = 1.38, y = y, label = Category), hjust = 0, size = 4.3, family = "Arial") +
    geom_text(data = df, aes(x = 1.38, y = y - 0.235, label = label),
              hjust = 0, size = 5.5, family = "Arial", fontface = "bold") +
    scale_fill_manual(values = colors) +
    annotate("text", x = 0, y = 0.15, label = format(total_proteins, big.mark = ","),
             size = 10, fontface = "bold", family = "Arial") +
    annotate("text", x = 0, y = -0.10, label = "Reference proteins", size = 3.8, family = "Arial") +
    annotate("text", x = 0, y = -0.28, label = "E. mundtii", size = 4, fontface = "italic", family = "Arial") +
    coord_fixed(xlim = c(-1.08, 2.95), ylim = c(-1.08, 1.08), expand = FALSE, clip = "off") +
    theme_void(base_family = "Arial") +
    theme(legend.position = "none", plot.background = element_rect(fill = "white", color = NA),
          plot.margin = margin(10, 15, 10, 10))
}

# ---- 14. Selected VFDB-associated gene expression heatmap ----
# Selected candidate genes and their display categories.
build_vfdb_gene_expression <- function(em_dbm) {
  gene_metadata <- data.frame(
    Gene = c(
      "CO646-RS12170",
      "CO646-RS04965",
      "CO646-RS12385",
      "CO646-RS07905",
      "CO646-RS09410",
      "CO646-RS10795",
      "CO646-RS06350",
      "CO646-RS12260",
      "CO646-RS13750"
    ),
    Label = c(
      "RS12170\n(pH Adaptation)",
      "RS04965\n(Sugar Transport)",
      "RS12385\n(Iron Capture)",
      "RS07905\n(Response Reg.)",
      "RS09410\n(ABC Transporter)",
      "RS10795\n(PduQ Metabolism)",
      "RS06350\n(LPMO)",
      "RS12260\n(PL8 Protein)",
      "RS13750\n(WXG100)"
    ),
    Category = c(
      "Nutritional/Metabolic factor",
      "Nutritional/Metabolic factor",
      "Nutritional/Metabolic factor",
      "Immune modulation",
      "Immune modulation",
      "Adherence",
      "Adherence",
      "Exoenzyme",
      "Effector delivery system"
    ),
    stringsAsFactors = FALSE
  )
  require_features(em_dbm, gene_metadata$Gene, "VFDB selected gene expression")
  avg_mat <- AverageExpression(
    em_dbm,
    features = gene_metadata$Gene,
    group.by = "seurat_clusters",
    assays = "RNA",
    layer = "data"
  )$RNA %>%
    as.matrix()
  colnames(avg_mat) <- sub("^g", "", colnames(avg_mat))
  expected_clusters <- as.character(0:6)
  missing_clusters <- setdiff(expected_clusters, colnames(avg_mat))
  if (length(missing_clusters)) {
    stop("VFDB gene-expression heatmap is missing clusters: ", paste(missing_clusters, collapse = ", "))
  }
  avg_mat <- avg_mat[, expected_clusters, drop = FALSE]
  scaled_mat <- t(
    apply(avg_mat, 1, function(x) as.numeric(scale(x)))
  )
  rownames(scaled_mat) <- rownames(avg_mat)
  colnames(scaled_mat) <- colnames(avg_mat)
  require_finite_matrix(scaled_mat, "VFDB selected gene expression")
  plot_data <- as.data.frame(scaled_mat) %>%
    rownames_to_column("Gene") %>%
    pivot_longer(
      cols = -Gene,
      names_to = "Cluster",
      values_to = "Zscore"
    ) %>%
    left_join(gene_metadata, by = "Gene") %>%
    mutate(
      Category = factor(
        Category,
        levels = c(
          "Nutritional/Metabolic factor",
          "Immune modulation",
          "Adherence",
          "Exoenzyme",
          "Effector delivery system"
        )
      ),
      Label = factor(Label, levels = gene_metadata$Label),
      Cluster = factor(Cluster, levels = rev(c("0", "1", "2", "3", "4", "5", "6")))
    )
  vfdb_expression_plot <- ggplot(plot_data, aes(x = Label, y = Cluster, fill = Zscore)) +
    geom_tile(color = "white", linewidth = 0.8) +
    scale_fill_gradient2(
      low = "#8BBDB3",
      mid = "#F7F7F7",
      high = "#B2182B",
      midpoint = 0,
      name = "Expression\nZ score"
    ) +
    facet_grid(. ~ Category, scales = "free_x", space = "free_x") +
    theme_bw() +
    theme(
      strip.background = element_rect(fill = "white", color = "black", linewidth = 1),
      strip.text = element_text(face = "bold", size = 10),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 1.2),
      panel.spacing = grid::unit(0, "lines"),
      axis.text.x = element_text(
        angle = 45,
        hjust = 1,
        vjust = 1,
        size = 9,
        face = "bold",
        color = "black"
      ),
      axis.text.y = element_text(size = 11, face = "bold", color = "black"),
      axis.title = element_blank(),
      panel.grid = element_blank(),
      legend.position = "right",
      legend.title = element_text(size = 11, face = "bold"),
      legend.text = element_text(size = 10)
    )
  vfdb_expression_plot
}

# ---- 15. VFDB screening and visualizations ----
vfdb_inputs <- c(blast_file, gff_file, vfdb_fasta_file, protein_file)
if (!all(file.exists(vfdb_inputs))) stop("Missing VFDB or reference input files.")
vfdb_annotations <- read_vfdb_annotations(blast_file, gff_file, vfdb_fasta_file)
vfdb_best_hits <- vfdb_annotations$best_hits
vfdb_official <- vfdb_annotations$official
vfdb_gene_annotations <- vfdb_annotations$genes
write.csv(vfdb_official, file.path(output_dir, "VFDB_Matched_Protein_Annotations.csv"), row.names = FALSE)
DefaultAssay(em_dbm) <- "RNA"
Idents(em_dbm) <- "seurat_clusters"
get_cluster_vfs <- function(cluster_id, seurat_obj, vfdb_list) {
  markers <- FindMarkers(
    seurat_obj,
    ident.1 = cluster_id,
    only.pos = TRUE,
    min.pct = 0,
    logfc.threshold = 0
  )
  res <- markers %>%
    rownames_to_column("Seurat_ID") %>%
    mutate(Match_ID = gsub("-", "_", Seurat_ID)) %>%
    inner_join(vfdb_list, by = c("Match_ID" = "Locus_Tag")) %>%
    mutate(Cluster = cluster_id) %>%
    select(
      Cluster,
      Seurat_ID,
      Product,
      avg_log2FC,
      pct.1,
      pct.2,
      p_val,
      p_val_adj,
      Identity,
      Subject
    ) %>%
    arrange(Cluster, desc(avg_log2FC))
  return(res)
}
all_clusters <- sort(unique(as.character(Idents(em_dbm))))
final_list_all <- list()
for (cid in all_clusters) {
  final_list_all[[cid]] <- get_cluster_vfs(cid, em_dbm, vfdb_gene_annotations)
}
vfdb_cluster_marker_inventory <- bind_rows(final_list_all) %>%
  arrange(as.numeric(Cluster), desc(avg_log2FC))
write.csv(vfdb_cluster_marker_inventory,
          file.path(output_dir, "VFDB_Cluster_Marker_Inventory.csv"),
          row.names = FALSE)

protein_lines <- readLines(protein_file, warn = FALSE)
protein_ids <- sub("^>", "", protein_lines[startsWith(protein_lines, ">")])
protein_ids <- sub("[[:space:]].*$", "", protein_ids)
if (!length(protein_ids) || anyDuplicated(protein_ids)) stop("Reference proteome requires unique protein IDs.")
if (length(setdiff(vfdb_best_hits$Query, protein_ids))) stop("BLASTP query IDs do not match the reference proteome.")
total_proteins <- length(protein_ids)
matched_proteins <- nrow(vfdb_best_hits)
vfdb_screening_plot <- build_vfdb_screening_donut(total_proteins, matched_proteins)
ggsave(file.path(output_dir, "VFDB_Protein_Screening.pdf"), vfdb_screening_plot, width = 7.2, height = 4.0)
vfdb_category_plot <- build_vfdb_category_plot(vfdb_official)
ggsave(file.path(output_dir, "VFDB_Official_Categories.pdf"), vfdb_category_plot, width = 8, height = 6)
vfdb_gene_expression_plot <- build_vfdb_gene_expression(em_dbm)
ggsave(file.path(output_dir, "VFDB_Selected_Gene_Expression.pdf"), vfdb_gene_expression_plot, width = 12, height = 6)

# ---- 16. Mean expression of VFDB-matched genes across subclusters ----
# Use the VFDB-to-locus-tag mapping generated above.
vfdb_locus_tags <- unique(gsub("_", "-", vfdb_gene_annotations$Locus_Tag))
vfdb_locus_tags <- vfdb_locus_tags[!is.na(vfdb_locus_tags) & nzchar(vfdb_locus_tags)]
seurat_features <- rownames(em_dbm)
seurat_feature_ids <- sub("\\..*$", "", seurat_features)
matched_vfdb_features <- seurat_features[seurat_feature_ids %in% vfdb_locus_tags]
matched_vfdb_features <- unique(matched_vfdb_features)
if (length(matched_vfdb_features) == 0) {
  stop("No VFDB-matched locus tags were found in the E. mundtii expression matrix. Check reference IDs.")
}

vfdb_expression_matrix <- GetAssayData(
  em_dbm,
  assay = "RNA",
  layer = "data"
)[matched_vfdb_features, , drop = FALSE]

# Per-cell mean expression across VFDB-matched features.
vfdb_expression_score <- Matrix::colMeans(vfdb_expression_matrix)
vfdb_score_df <- data.frame(
  Cell = names(vfdb_expression_score),
  Score = as.numeric(vfdb_expression_score),
  Cluster = as.character(em_dbm@meta.data[names(vfdb_expression_score), "seurat_clusters"]),
  stringsAsFactors = FALSE
) %>%
  mutate(Cluster = factor(Cluster, levels = as.character(0:6)))
if (anyNA(vfdb_score_df$Cluster) || any(!is.finite(vfdb_score_df$Score))) {
  stop("Invalid VFDB expression scores or cluster assignments; check the expression matrix and metadata.")
}

vfdb_expression_score_plot <- ggplot(
  vfdb_score_df,
  aes(x = Cluster, y = Score, fill = Cluster)
) +
  geom_violin(trim = TRUE, linewidth = 0.8, width = 0.8, adjust = 1.2) +
  geom_boxplot(width = 0.1, fill = "white", outlier.shape = NA,
               color = "black", linewidth = 0.6) +
  scale_fill_manual(values = setNames(custom_colors2, as.character(0:6))) +
  labs(
    title = "VFDB-associated gene expression across subclusters",
    x = "Subcluster identity",
    y = "Mean normalized expression of VFDB-matched genes"
  ) +
  theme_bw(base_size = 14) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
    axis.text = element_text(color = "black", face = "bold", size = 11),
    axis.title = element_text(color = "black", face = "bold", size = 12),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    legend.position = "none"
  )
# Optional original rank-based cell-level display (not a biological-replicate test).
if (show_score_letters) {
  stat_out <- agricolae::kruskal(vfdb_score_df$Score, vfdb_score_df$Cluster,
                                 p.adj = "BH", group = TRUE)
  letter_df <- data.frame(Cluster = rownames(stat_out$groups),
                          Letters = as.character(stat_out$groups$groups))
  y_pos_df <- vfdb_score_df %>% group_by(Cluster) %>%
    summarise(y_top = max(Score) * 1.1, .groups = "drop")
  letter_df <- left_join(letter_df, y_pos_df, by = "Cluster")
  vfdb_expression_score_plot <- vfdb_expression_score_plot +
    geom_text(data = letter_df, aes(x = Cluster, y = y_top, label = Letters),
              inherit.aes = FALSE, size = 5.5, fontface = "bold", color = "black")
}
ggsave(file.path(output_dir, "VFDB_Matched_Gene_Expression_Score.pdf"),
       vfdb_expression_score_plot, width = 7.5, height = 5.5)

