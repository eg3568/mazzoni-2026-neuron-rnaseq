# ============================================================
# Combined Script: Heatmaps, PCA, and Volcano Plots
# Using KOLF + iPSC Counts Matrix (21 samples)
# Neuron types: iPSC (control), AD (iIN), NGN2 (iN),
#               NIL8 (iBFCN), NIP (iOMN), NIL (iSMN)
# ============================================================

# ============================================================
# PART 0: PACKAGE INSTALLATION AND LOADING
# ============================================================
cran_packages <- c(
  "tidyverse", "dplyr", "readr", "circlize", "grid",
  "ggplot2", "ggrepel", "scales", "showtext", "extrafont"
)
cran_missing <- cran_packages[!sapply(cran_packages, requireNamespace, quietly = TRUE)]
if (length(cran_missing) > 0) {
  message("Installing missing CRAN packages: ", paste(cran_missing, collapse = ", "))
  install.packages(cran_missing, dependencies = TRUE)
} else {
  message("All CRAN packages are already installed.")
}
bioc_packages <- c("DESeq2", "ComplexHeatmap")
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
bioc_missing <- bioc_packages[!sapply(bioc_packages, requireNamespace, quietly = TRUE)]
if (length(bioc_missing) > 0) {
  message("Installing missing Bioconductor packages: ", paste(bioc_missing, collapse = ", "))
  BiocManager::install(bioc_missing, ask = FALSE, update = FALSE)
} else {
  message("All Bioconductor packages are already installed.")
}
all_packages <- c(cran_packages, bioc_packages)
invisible(lapply(all_packages, function(pkg) {
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
  message("Loaded: ", pkg)
}))

# ============================================================
# PART 0B: FONT SETUP
# ============================================================
library(showtext)
library(sysfonts)
font_add_google("Arimo", "Helvetica")
showtext_auto()
FONT_FAMILY <- "Helvetica"
message("Font family in use: ", FONT_FAMILY)
ht_opt(TITLE_PADDING = unit(4, "mm"), heatmap_border = FALSE)

# ============================================================
# PART 1: LOAD DATA AND RUN DESeq2
# ============================================================
setwd("")

# ---- OUTPUT DIRECTORY (timestamped, created once per run) ----
timestamp  <- format(Sys.time(), "%Y-%m-%d_%H-%M-%S")
OUTPUT_DIR <- file.path(getwd(), paste0("KOLF_allPlots_", timestamp))
if (!dir.exists(OUTPUT_DIR)) {
  dir.create(OUTPUT_DIR, recursive = TRUE)
  message("Created output directory: ", OUTPUT_DIR)
} else {
  message("Output directory already exists: ", OUTPUT_DIR)
}
out_path <- function(filename) file.path(OUTPUT_DIR, filename)

counts_data <- read.table(
  "KOLF_with_iPSC_counts_matrix.txt",
  header = TRUE, row.names = 1, sep = "\t",
  check.names = FALSE, comment.char = ""
)
counts_data <- counts_data[, -(1:5)]
rownames(counts_data) <- toupper(rownames(counts_data))
counts_data <- round(counts_data)
sample_names <- colnames(counts_data)
message("Number of sample columns: ", length(sample_names))
message("Sample names: ", paste(sample_names, collapse = ", "))

condition <- c(
  rep("iPSC", 6), rep("AD", 3), rep("NGN2", 3),
  rep("NIL", 3), rep("NIL8", 3), rep("NIP", 3)
)
coldata <- data.frame(row.names = sample_names, condition = factor(condition))
sample_info <- data.frame(
  sample_name = sample_names, condition = condition,
  stringsAsFactors = FALSE
)
display_names <- c(
  iPSC = "iPSC", AD = "iIN", NGN2 = "iN",
  NIL8 = "iBFCN", NIP = "iOMN", NIL = "iSMN"
)
neuron_colors <- c(
  "iPSC" = "red", "iIN" = "magenta", "iN" = "gray",
  "iBFCN" = "orange", "iOMN" = "purple", "iSMN" = "cyan"
)

dds <- DESeqDataSetFromMatrix(countData = counts_data, colData = coldata, design = ~ condition)
dds <- DESeq(dds)
vsd     <- vst(dds, blind = FALSE)
vsd_mat <- assay(vsd)
rownames(vsd_mat) <- toupper(rownames(vsd_mat))
message("DESeq2 complete. VST matrix ready.")

# ============================================================
# PART 2: HEATMAP SETTINGS AND Z-SCORE FUNCTION
# ============================================================
desired_order         <- c("iPSC", "AD", "NGN2", "NIL8", "NIP", "NIL")
desired_order_display <- display_names[desired_order]
zscore_colors <- colorRamp2(breaks = c(-2, 0, 2), colors = c("white", "gray", "black"))

generate_heatmap <- function(gene_sets, category_name, output_file = NULL,
                             pdf_width = 4.5, pdf_height = NULL) {
  if (!is.list(gene_sets)) {
    gene_sets <- list(gene_sets)
    names(gene_sets) <- category_name
  }
  gene_sets <- lapply(gene_sets, function(g) toupper(unique(g)))
  for (cat in names(gene_sets)) {
    missing <- setdiff(gene_sets[[cat]], rownames(vsd_mat))
    if (length(missing) > 0)
      warning(cat, ": genes NOT found and skipped:\n  ", paste(missing, collapse = ", "))
    gene_sets[[cat]] <- gene_sets[[cat]][gene_sets[[cat]] %in% rownames(vsd_mat)]
  }
  gene_sets <- gene_sets[sapply(gene_sets, length) > 0]
  if (length(gene_sets) == 0)
    stop("No genes from '", category_name, "' were found. Heatmap not generated.")
  
  genes_present <- unlist(gene_sets, use.names = FALSE)
  row_groups <- factor(rep(names(gene_sets), times = sapply(gene_sets, length)),
                       levels = names(gene_sets))
  message("\n", strrep("=", 50)); message("Heatmap: ", category_name)
  for (cat in names(gene_sets))
    message("  [", cat, "] ", paste(gene_sets[[cat]], collapse = ", "))
  message(strrep("=", 50))
  
  sub_mat <- vsd_mat[genes_present, , drop = FALSE]
  sample_info_ordered <- sample_info[order(match(sample_info$condition, desired_order)), ]
  ordered_samples <- sample_info_ordered$sample_name
  sub_mat <- sub_mat[, ordered_samples, drop = FALSE]
  
  expr_df <- as.data.frame(t(sub_mat))
  expr_df$condition <- sample_info$condition[match(rownames(expr_df), sample_info$sample_name)]
  cond_avg <- expr_df %>% group_by(condition) %>%
    summarize(across(all_of(genes_present), mean), .groups = "drop")
  cond_avg_mat <- as.matrix(cond_avg[, -1]); rownames(cond_avg_mat) <- cond_avg$condition
  conditions_present <- desired_order[desired_order %in% rownames(cond_avg_mat)]
  cond_avg_mat <- cond_avg_mat[conditions_present, , drop = FALSE]
  cond_avg_mat <- t(cond_avg_mat)
  cond_avg_mat <- cond_avg_mat[genes_present, , drop = FALSE]
  colnames(cond_avg_mat) <- display_names[colnames(cond_avg_mat)]
  
  z_mat <- t(scale(t(cond_avg_mat)))
  zero_var <- rownames(z_mat)[apply(z_mat, 1, function(r) all(is.nan(r)))]
  if (length(zero_var) > 0) {
    warning(category_name, ": zero-variance genes set to z = 0:\n  ",
            paste(zero_var, collapse = ", "))
    z_mat[zero_var, ] <- 0
  }
  
  n_genes <- nrow(z_mat); n_cats <- length(gene_sets)
  auto_height <- max(3.5, 1.5 + n_genes * 0.45 + n_cats * 0.3)
  if (is.null(pdf_height)) pdf_height <- auto_height
  
  gp_title    <- gpar(fontfamily = FONT_FAMILY, fontsize = 13, fontface = "bold")
  gp_colnames <- gpar(fontfamily = FONT_FAMILY, fontsize = 11, fontface = "bold")
  gp_rownames <- gpar(fontfamily = FONT_FAMILY, fontsize = 9)
  gp_legend_t <- gpar(fontfamily = FONT_FAMILY, fontsize = 9, fontface = "bold")
  gp_legend_l <- gpar(fontfamily = FONT_FAMILY, fontsize = 8)
  gp_row_title<- gpar(fontfamily = FONT_FAMILY, fontsize = 9, fontface = "bold.italic")
  
  ht <- Heatmap(
    z_mat, name = "Z-Score", col = zscore_colors,
    column_title = category_name, column_title_gp = gp_title,
    row_title_gp = gp_row_title, row_title_side = "left",
    column_names_side = "top", column_names_gp = gp_colnames,
    column_order = desired_order_display[desired_order_display %in% colnames(z_mat)],
    cluster_columns = FALSE, show_column_dend = FALSE,
    row_names_side = "right", row_names_gp = gp_rownames,
    row_order = genes_present, cluster_rows = FALSE, show_row_dend = FALSE,
    row_split = row_groups, cluster_row_slices = FALSE,
    rect_gp = gpar(col = "white", lwd = 0.8),
    heatmap_legend_param = list(
      title = "Z-Score", title_gp = gp_legend_t, labels_gp = gp_legend_l,
      color_bar = "continuous", legend_height = unit(3, "cm"),
      at = c(-2, -1, 0, 1, 2), labels = c("-2", "-1", "0", "1", "2"))
  )
  draw_ht <- function() draw(ht, heatmap_legend_side = "right",
                             padding = unit(c(6, 6, 6, 6), "mm"))
  draw_ht()
  if (!is.null(output_file)) {
    cairo_pdf(output_file, width = pdf_width, height = pdf_height)
    draw_ht(); dev.off(); message("Saved: ", output_file)
    csv_out <- sub("\\.pdf$", "_zscores.csv", output_file)
    write.csv(round(z_mat, 3), csv_out, row.names = TRUE)
    message("Saved z-score table: ", csv_out)
  }
  invisible(z_mat)
}

# ============================================================
# PART 2B: VST (ABSOLUTE-LEVEL) HEATMAP FUNCTION (top-level, separate)
# ============================================================
generate_heatmap_vst <- function(gene_sets, category_name, output_file = NULL,
                                 pdf_width = 4.5, pdf_height = NULL) {
  if (!is.list(gene_sets)) {
    gene_sets <- list(gene_sets)
    names(gene_sets) <- category_name
  }
  gene_sets <- lapply(gene_sets, function(g) toupper(unique(g)))
  for (cat in names(gene_sets)) {
    missing <- setdiff(gene_sets[[cat]], rownames(vsd_mat))
    if (length(missing) > 0)
      warning(cat, ": genes NOT found and skipped:\n  ", paste(missing, collapse = ", "))
    gene_sets[[cat]] <- gene_sets[[cat]][gene_sets[[cat]] %in% rownames(vsd_mat)]
  }
  gene_sets <- gene_sets[sapply(gene_sets, length) > 0]
  if (length(gene_sets) == 0)
    stop("No genes from '", category_name, "' were found. Heatmap not generated.")
  
  genes_present <- unlist(gene_sets, use.names = FALSE)
  row_groups <- factor(rep(names(gene_sets), times = sapply(gene_sets, length)),
                       levels = names(gene_sets))
  message("\n", strrep("=", 50)); message("VST Heatmap: ", category_name)
  for (cat in names(gene_sets))
    message("  [", cat, "] ", paste(gene_sets[[cat]], collapse = ", "))
  message(strrep("=", 50))
  
  sub_mat <- vsd_mat[genes_present, , drop = FALSE]
  expr_df <- as.data.frame(t(sub_mat))
  expr_df$condition <- sample_info$condition[match(rownames(expr_df), sample_info$sample_name)]
  cond_avg <- expr_df %>% group_by(condition) %>%
    summarize(across(all_of(genes_present), mean), .groups = "drop")
  cond_avg_mat <- as.matrix(cond_avg[, -1]); rownames(cond_avg_mat) <- cond_avg$condition
  conditions_present <- desired_order[desired_order %in% rownames(cond_avg_mat)]
  cond_avg_mat <- cond_avg_mat[conditions_present, , drop = FALSE]
  cond_avg_mat <- t(cond_avg_mat)
  cond_avg_mat <- cond_avg_mat[genes_present, , drop = FALSE]
  colnames(cond_avg_mat) <- display_names[colnames(cond_avg_mat)]
  
  # ---- NO z-scoring: absolute VST levels ----
  vst_mat <- cond_avg_mat
  vst_min <- floor(min(vst_mat, na.rm = TRUE))
  vst_max <- ceiling(max(vst_mat, na.rm = TRUE))
  vst_mid <- (vst_min + vst_max) / 2
  vst_colors <- colorRamp2(breaks = c(vst_min, vst_mid, vst_max),
                           colors = c("white", "gray", "black"))
  
  n_genes <- nrow(vst_mat); n_cats <- length(gene_sets)
  auto_height <- max(3.5, 1.5 + n_genes * 0.45 + n_cats * 0.3)
  if (is.null(pdf_height)) pdf_height <- auto_height
  
  gp_title    <- gpar(fontfamily = FONT_FAMILY, fontsize = 13, fontface = "bold")
  gp_colnames <- gpar(fontfamily = FONT_FAMILY, fontsize = 11, fontface = "bold")
  gp_rownames <- gpar(fontfamily = FONT_FAMILY, fontsize = 9)
  gp_legend_t <- gpar(fontfamily = FONT_FAMILY, fontsize = 9, fontface = "bold")
  gp_legend_l <- gpar(fontfamily = FONT_FAMILY, fontsize = 8)
  gp_row_title<- gpar(fontfamily = FONT_FAMILY, fontsize = 9, fontface = "bold.italic")
  
  ht <- Heatmap(
    vst_mat, name = "VST", col = vst_colors,
    column_title = paste0(category_name, " (VST)"), column_title_gp = gp_title,
    row_title_gp = gp_row_title, row_title_side = "left",
    column_names_side = "top", column_names_gp = gp_colnames,
    column_order = desired_order_display[desired_order_display %in% colnames(vst_mat)],
    cluster_columns = FALSE, show_column_dend = FALSE,
    row_names_side = "right", row_names_gp = gp_rownames,
    row_order = genes_present, cluster_rows = FALSE, show_row_dend = FALSE,
    row_split = row_groups, cluster_row_slices = FALSE,
    rect_gp = gpar(col = "white", lwd = 0.8),
    heatmap_legend_param = list(
      title = "VST", title_gp = gp_legend_t, labels_gp = gp_legend_l,
      color_bar = "continuous", legend_height = unit(3, "cm"))
  )
  draw_ht <- function() draw(ht, heatmap_legend_side = "right",
                             padding = unit(c(6, 6, 6, 6), "mm"))
  draw_ht()
  if (!is.null(output_file)) {
    cairo_pdf(output_file, width = pdf_width, height = pdf_height)
    draw_ht(); dev.off(); message("Saved: ", output_file)
    csv_out <- sub("\\.pdf$", "_VST.csv", output_file)
    write.csv(round(vst_mat, 3), csv_out, row.names = TRUE)
    message("Saved VST table: ", csv_out)
  }
  invisible(vst_mat)
}

# ============================================================
# PART 3: GENERATE HEATMAPS
# ============================================================
pluripotency <- c("POU5F1", "NANOG", "TDGF1")
pan_neuronal <- c("MAP2", "TUBB3", "NEFL", "RBFOX3")
neurotransmitter_markers <- list(
  "Glutamatergic"     = c("SLC17A6", "SLC17A7", "CUX1", "CUX2"),
  "GABAergic"         = c("GAD1", "GAD2", "SLC6A1"),
  "Catecholaminergic" = c("TH")
)
cholinergic_bfcn <- list(
  "Cholinergic"  = c("CHAT", "SLC18A3", "SLC5A7"),
  "BFCN Markers" = c("NGFR", "NTRK1")
)
motor_neuron_markers <- list(
  "Ocular Motor Neuron" = c("PHOX2B", "TBX20", "NKX6-1"),
  "Spinal Motor Neuron" = c("MEIS1", "MNX1")
)

# Z-score heatmaps
generate_heatmap(pluripotency, "Pluripotency Markers",
                 output_file = out_path("KOLF_heatmap_pluripotency.pdf"))
generate_heatmap(pan_neuronal, "Pan-Neuronal Markers",
                 output_file = out_path("KOLF_heatmap_pan_neuronal.pdf"))
generate_heatmap(neurotransmitter_markers, "Neurotransmitter Markers",
                 output_file = out_path("KOLF_heatmap_neurotransmitter_markers.pdf"))
generate_heatmap(cholinergic_bfcn, "Cholinergic & BFCN Markers",
                 output_file = out_path("KOLF_heatmap_cholinergic_bfcn.pdf"))
generate_heatmap(motor_neuron_markers, "Motor Neuron Markers",
                 output_file = out_path("KOLF_heatmap_motor_neuron_markers.pdf"))
message("\n=== All z-score heatmaps generated ===\n")

# VST (absolute-level) companion heatmaps
generate_heatmap_vst(pluripotency, "Pluripotency Markers",
                     output_file = out_path("KOLF_heatmap_pluripotency_VST.pdf"))
generate_heatmap_vst(pan_neuronal, "Pan-Neuronal Markers",
                     output_file = out_path("KOLF_heatmap_pan_neuronal_VST.pdf"))
generate_heatmap_vst(neurotransmitter_markers, "Neurotransmitter Markers",
                     output_file = out_path("KOLF_heatmap_neurotransmitter_markers_VST.pdf"))
generate_heatmap_vst(cholinergic_bfcn, "Cholinergic & BFCN Markers",
                     output_file = out_path("KOLF_heatmap_cholinergic_bfcn_VST.pdf"))
generate_heatmap_vst(motor_neuron_markers, "Motor Neuron Markers",
                     output_file = out_path("KOLF_heatmap_motor_neuron_markers_VST.pdf"))
message("\n=== All VST heatmaps generated ===\n")

# ============================================================
# PART 4: PCA PLOT — INDIVIDUAL SAMPLES (2D)
# ============================================================
pca_individual <- t(vsd_mat)
gene_vars <- apply(pca_individual, 2, var)
pca_individual_filtered <- pca_individual[, gene_vars > 0]
pca_res <- prcomp(pca_individual_filtered, center = TRUE, scale. = TRUE)

loadings_pc1 <- sort(abs(pca_res$rotation[, 1]), decreasing = TRUE)[1:10]
print("Top loadings PC1:"); print(loadings_pc1)
loadings_pc2 <- sort(abs(pca_res$rotation[, 2]), decreasing = TRUE)[1:10]
print("Top loadings PC2:"); print(loadings_pc2)

var_explained <- pca_res$sdev^2 / sum(pca_res$sdev^2) * 100
pc1_var <- round(var_explained[1], 1)
pc2_var <- round(var_explained[2], 1)

pca_df <- data.frame(
  PC1 = pca_res$x[, 1], PC2 = pca_res$x[, 2],
  sample = rownames(pca_res$x),
  condition = display_names[sample_info$condition[
    match(rownames(pca_res$x), sample_info$sample_name)]]
)
pca_colors <- c("iPSC" = "red", "iIN" = "magenta", "iN" = "gray",
                "iBFCN" = "orange", "iOMN" = "purple", "iSMN" = "cyan")

p_pca <- ggplot(pca_df, aes(x = PC1, y = PC2, color = condition)) +
  geom_point(size = 4, alpha = 0.8) +
  scale_color_manual(values = pca_colors) +
  labs(x = paste0("PC1 (", pc1_var, "% variance)"),
       y = paste0("PC2 (", pc2_var, "% variance)")) +
  theme_bw() +
  theme(text = element_text(family = FONT_FAMILY),
        axis.title = element_text(size = 12), axis.text = element_text(size = 10),
        legend.position = "right", legend.title = element_blank(),
        legend.text = element_text(size = 10), panel.grid = element_blank(),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
        axis.ticks = element_line(color = "black", linewidth = 0.5))
print(p_pca)
cairo_pdf(out_path("KOLF_pca_individual_samples_2D.pdf"), width = 6, height = 4)
print(p_pca); dev.off()
message("Saved: ", out_path("KOLF_pca_individual_samples_2D.pdf"))
message("\n=== PCA plot (individual samples) generated ===\n")

# ============================================================
# PART 5: VOLCANO PLOT SETTINGS
# ============================================================
FC_THRESHOLD   <- 1.0
PVAL_THRESHOLD <- 0.05
raw_counts <- counts_data
N_TOP_AUTO <- 8
AUTO_RANK_METRIC <- "pi"
AUTO_DISTINCT_STYLE <- TRUE

#highlight_genes <- list(
# "NGN2_vs_NIL8" = c("SLC17A6","SLC17A7","GRIN1","CHAT","NGFR","NTRK1"),
#  "NGN2_vs_NIP"  = c("SLC17A6","SLC17A7","GRIN1","PHOX2B","TBX20","NKX6-1"),
#  "NGN2_vs_NIL"  = c("SLC17A6","SLC17A7","GRIN1","MNX1","MEIS1","CHAT"),
#  "NIL8_vs_NIP"  = c("NGFR","NTRK1","CHAT","PHOX2B","TBX20","NKX6-1"),
#  "NIL8_vs_NIL"  = c("NGFR","NTRK1","SLC18A3","MNX1","MEIS1","SLC5A7"),
#  "NIP_vs_NIL"   = c("PHOX2B","TBX20","NKX6-1","MNX1","MEIS1","SLC5A7")
#)
highlight_genes <- list(
  # iIN vs iN
  "AD_vs_NGN2" = c(
    "GAD1", "GAD2", "SLC6A1",            # iIN — GABAergic
    "SLC17A6", "SLC17A7", "CUX2"          # iN — glutamatergic / cortical
  ),
  # iN vs iBFCN
  "NGN2_vs_NIL8" = c(
    "SLC17A6", "SLC17A7", "CUX2",         # iN — glutamatergic
    "CHAT", "SLC18A3", "NGFR", "NTRK1"    # iBFCN — intended cholinergic / BFCN
  ),
  # iN vs iOMN
  "NGN2_vs_NIP" = c(
    "SLC17A6", "SLC17A7", "CUX2",         # iN — glutamatergic
    "OTX1", "OTX2", "HMX1", "EYA2"        # iOMN — cranial / ocular
  ),
  # iN vs iSMN
  "NGN2_vs_NIL" = c(
    "SLC17A6", "SLC17A7", "CUX2",         # iN — glutamatergic
    "MNX1", "MEIS1"                       # iSMN — intended spinal MN
  ),
  # iBFCN vs iOMN
  "NIL8_vs_NIP" = c(
    "CHAT", "SLC18A3", "NGFR", "NTRK1",   # iBFCN — intended cholinergic / BFCN
    "OTX1", "HMX1", "HMX2", "HMX3"        # iOMN — cranial / ocular
  ),
  # iBFCN vs iSMN
  "NIL8_vs_NIL" = c(
    "CHAT", "SLC18A3", "NGFR", "NTRK1",   # iBFCN — intended cholinergic / BFCN
    "MNX1", "MEIS1"                       # iSMN — intended spinal MN
  ),
  # iOMN vs iSMN
  "NIP_vs_NIL" = c(
    "OTX1", "OTX2", "HMX1", "EYA2",       # iOMN — cranial / ocular
    "MNX1", "MEIS1", "SLC5A7"             # iSMN — intended spinal MN + cholinergic
  )
)
# ============================================================
# PART 6: VOLCANO PLOT FUNCTION
# ============================================================
check_environment <- function() {
  required_objects <- c(
    "raw_counts","sample_names","condition","coldata","sample_info",
    "display_names","highlight_genes","FC_THRESHOLD","PVAL_THRESHOLD",
    "FONT_FAMILY","neuron_colors","N_TOP_AUTO","AUTO_RANK_METRIC","AUTO_DISTINCT_STYLE"
  )
  missing_objects <- required_objects[!sapply(required_objects, exists, envir = .GlobalEnv)]
  if (length(missing_objects) > 0)
    stop("MISSING OBJECTS: ", paste(missing_objects, collapse = ", "),
         "\nRun the entire script from top to bottom.")
  message("Environment check passed.")
}

detect_top_degs <- function(res_df, n_top, metric) {
  ranked <- res_df %>% mutate(
    .auto_score = dplyr::case_when(
      metric == "pi"   ~ abs(log2FoldChange) * neg_log10_padj,
      metric == "fc"   ~ abs(log2FoldChange),
      metric == "pval" ~ neg_log10_padj,
      TRUE             ~ abs(log2FoldChange) * neg_log10_padj))
  top_up <- ranked %>% dplyr::filter(regulation == "Up") %>%
    dplyr::arrange(dplyr::desc(.auto_score)) %>% head(n_top) %>% dplyr::pull(gene)
  top_down <- ranked %>% dplyr::filter(regulation == "Down") %>%
    dplyr::arrange(dplyr::desc(.auto_score)) %>% head(n_top) %>% dplyr::pull(gene)
  list(up = top_up, down = top_down, all = c(top_up, top_down))
}

generate_volcano <- function(condition_A, condition_B, genes_highlight,
                             output_file = NULL, pdf_width = 7, pdf_height = 6,
                             n_top_auto = N_TOP_AUTO, rank_metric = AUTO_RANK_METRIC) {
  check_environment()
  label_A <- display_names[condition_A]   # RIGHT (positive log2FC)
  label_B <- display_names[condition_B]   # LEFT  (negative log2FC)
  color_A <- neuron_colors[label_A]; color_B <- neuron_colors[label_B]
  
  message("\n", strrep("=", 60))
  message("Volcano: ", label_B, " vs ", label_A,
          "  (left = ", label_B, ", right = ", label_A, ")")
  message(strrep("=", 60))
  
  samples_keep <- sample_info$sample_name[sample_info$condition %in% c(condition_A, condition_B)]
  counts_sub <- round(raw_counts[, samples_keep, drop = FALSE])
  coldata_sub <- data.frame(
    row.names = samples_keep,
    condition = factor(condition[match(samples_keep, sample_names)],
                       levels = c(condition_B, condition_A)))
  message("Samples included : ", paste(samples_keep, collapse = ", "))
  message("Reference        : ", label_B); message("Comparison       : ", label_A)
  
  keep_genes <- rowSums(counts_sub) > 0
  counts_sub <- counts_sub[keep_genes, , drop = FALSE]
  message("Running DESeq2...")
  dds_v <- DESeqDataSetFromMatrix(counts_sub, coldata_sub, design = ~ condition)
  keep <- rowSums(counts(dds_v) >= 10) >= 2
  dds_v <- dds_v[keep, ]
  message("Genes after count filtering: ", nrow(dds_v))
  dds_v <- estimateSizeFactors(dds_v, type = "poscounts")
  dds_v <- suppressMessages(DESeq(dds_v, sfType = "poscounts"))
  message("DESeq2 complete.")
  
  res <- results(dds_v, contrast = c("condition", condition_A, condition_B), alpha = PVAL_THRESHOLD)
  res_df <- as.data.frame(res) %>% rownames_to_column("gene") %>%
    filter(!is.na(padj), !is.na(log2FoldChange)) %>%
    mutate(neg_log10_padj = -log10(padj),
           regulation = case_when(
             padj < PVAL_THRESHOLD & log2FoldChange >  FC_THRESHOLD ~ "Up",
             padj < PVAL_THRESHOLD & log2FoldChange < -FC_THRESHOLD ~ "Down",
             TRUE ~ "NS"))
  
  n_up <- sum(res_df$regulation == "Up"); n_down <- sum(res_df$regulation == "Down")
  n_ns <- sum(res_df$regulation == "NS"); n_deg <- n_up + n_down
  message("Up in ", label_A, " (right): ", n_up, " | Up in ", label_B,
          " (left): ", n_down, " | NS: ", n_ns, " | Total DEGs: ", n_deg)
  
  # Manual highlight genes DISABLED
  genes_found <- character(0)
  
  auto <- detect_top_degs(res_df, n_top = n_top_auto, metric = rank_metric)
  auto_up <- setdiff(auto$up, genes_found); auto_down <- setdiff(auto$down, genes_found)
  auto_all <- c(auto_up, auto_down)
  message("Auto top DEGs (", rank_metric, " metric):")
  message("  Up in ", label_A, " (right): ", paste(auto_up, collapse = ", "))
  message("  Up in ", label_B, " (left) : ", paste(auto_down, collapse = ", "))
  
  res_df <- res_df %>% mutate(
    is_manual = gene %in% genes_found, is_auto = gene %in% auto_all,
    is_label = is_manual | is_auto, label = ifelse(is_label, gene, NA),
    label_kind = case_when(is_manual ~ "manual", is_auto ~ "auto", TRUE ~ "none"),
    point_type = case_when(
      is_label & regulation == "Up"   ~ "Up_highlight",
      is_label & regulation == "Down" ~ "Down_highlight",
      is_label                        ~ "NS_highlight",
      regulation == "Up"   ~ "Up", regulation == "Down" ~ "Down", TRUE ~ "NS"))
  
  max_fc <- max(abs(res_df$log2FoldChange), na.rm = TRUE)
  x_limit <- ceiling(max_fc) + 0.5
  max_y <- min(max(res_df$neg_log10_padj, na.rm = TRUE), 300)
  y_limit <- max_y * 1.15
  
  point_colors <- c("Up"="#B2182B","Down"="#2166AC","NS"="#CCCCCC",
                    "Up_highlight"="#B2182B","Down_highlight"="#2166AC","NS_highlight"="#666666")
  point_sizes  <- c("Up"=1.0,"Down"=1.0,"NS"=0.8,
                    "Up_highlight"=3.5,"Down_highlight"=3.5,"NS_highlight"=3.5)
  point_shapes <- c("Up"=16,"Down"=16,"NS"=16,
                    "Up_highlight"=21,"Down_highlight"=21,"NS_highlight"=21)
  
  p <- ggplot(res_df, aes(x = log2FoldChange, y = neg_log10_padj,
                          color = point_type, fill = point_type,
                          size = point_type, shape = point_type)) +
    geom_point(data = filter(res_df, point_type == "NS"), alpha = 0.35) +
    geom_point(data = filter(res_df, point_type %in% c("Up","Down")), alpha = 0.65) +
    geom_point(data = filter(res_df, is_label), stroke = 0.8, color = "black", alpha = 1.0) +
    geom_hline(yintercept = -log10(PVAL_THRESHOLD), linetype = "dashed",
               color = "black", linewidth = 0.4) +
    geom_vline(xintercept = c(-FC_THRESHOLD, FC_THRESHOLD), linetype = "dashed",
               color = "black", linewidth = 0.4)
  
  if (AUTO_DISTINCT_STYLE) {
    p <- p + geom_text_repel(
      data = filter(res_df, label_kind == "auto"),
      aes(label = label, color = point_type),
      size = 3.1, fontface = "bold.italic", family = FONT_FAMILY,
      box.padding = 0.45, point.padding = 0.3, segment.color = "gray50",
      segment.size = 0.3, min.segment.length = 0, max.overlaps = 40, show.legend = FALSE)
  } else {
    p <- p + geom_label_repel(
      data = filter(res_df, !is.na(label)),
      aes(label = label, color = point_type),
      size = 3.2, fontface = "bold.italic", family = FONT_FAMILY,
      box.padding = 0.5, point.padding = 0.4, segment.color = "gray50",
      segment.size = 0.35, min.segment.length = 0, max.overlaps = 40,
      show.legend = FALSE, fill = "white",
      label.padding = unit(0.15, "lines"), label.r = unit(0.10, "lines"))
  }
  
  p <- p +
    scale_color_manual(values = point_colors, guide = "none") +
    scale_fill_manual(values = point_colors, guide = "none") +
    scale_size_manual(values = point_sizes, guide = "none") +
    scale_shape_manual(values = point_shapes, guide = "none") +
    annotate("text", x = -x_limit * 0.88, y = y_limit * 0.93,
             label = paste0("\u2191 ", label_B), color = color_B,
             size = 3.5, fontface = "bold", family = FONT_FAMILY) +
    annotate("text", x = x_limit * 0.88, y = y_limit * 0.93,
             label = paste0("\u2191 ", label_A), color = color_A,
             size = 3.5, fontface = "bold", family = FONT_FAMILY) +
    annotate("point", x = -x_limit * 0.98, y = y_limit * 0.85,
             color = "#2166AC", size = 2.5, alpha = 0.8) +
    annotate("text", x = -x_limit * 0.88, y = y_limit * 0.85,
             label = paste0("Up in ", label_B, " (n=", n_down, ")"),
             hjust = 0, size = 3, family = FONT_FAMILY) +
    annotate("point", x = -x_limit * 0.98, y = y_limit * 0.78,
             color = "#B2182B", size = 2.5, alpha = 0.8) +
    annotate("text", x = -x_limit * 0.88, y = y_limit * 0.78,
             label = paste0("Up in ", label_A, " (n=", n_up, ")"),
             hjust = 0, size = 3, family = FONT_FAMILY) +
    annotate("point", x = -x_limit * 0.98, y = y_limit * 0.71,
             color = "#CCCCCC", size = 2.5, alpha = 0.8) +
    annotate("text", x = -x_limit * 0.88, y = y_limit * 0.71,
             label = paste0("NS (n=", n_ns, ")"),
             hjust = 0, size = 3, family = FONT_FAMILY) +
    labs(title = paste0(label_B, " vs ", label_A),
         subtitle = paste0("DEGs: ", n_deg, "  (", label_B, " \u2191 ", n_down,
                           "  |  ", label_A, " \u2191 ", n_up, ")",
                           "    |    Thresholds: |log\u2082FC| > ", FC_THRESHOLD,
                           ", FDR < ", PVAL_THRESHOLD),
         x = paste0("log\u2082 Fold Change\n(\u2190 higher in ", label_B,
                    "     higher in ", label_A, " \u2192)"),
         y = "-log\u2081\u2080 (adjusted p-value)") +
    xlim(-x_limit, x_limit) + ylim(0, y_limit) +
    theme_classic(base_family = FONT_FAMILY) +
    theme(plot.title = element_text(size = 14, face = "bold", family = FONT_FAMILY, hjust = 0.5),
          plot.subtitle = element_text(size = 8, color = "gray40", family = FONT_FAMILY, hjust = 0.5),
          axis.title = element_text(size = 11, family = FONT_FAMILY),
          axis.text = element_text(size = 9, family = FONT_FAMILY),
          legend.position = "none",
          panel.grid.major = element_line(color = "gray92", linewidth = 0.3),
          panel.grid.minor = element_blank(), plot.margin = margin(10, 15, 10, 15))
  
  print(p)
  if (!is.null(output_file)) {
    cairo_pdf(file = output_file, width = pdf_width, height = pdf_height)
    print(p); dev.off(); message("Saved: ", output_file)
  }
  message("Done: ", label_B, " vs ", label_A, "\n")
  invisible(list(results = res_df, auto_up = auto_up, auto_down = auto_down,
                 manual = genes_found, label_A = label_A, label_B = label_B))
}

# ============================================================
# PART 7: GENERATE ALL VOLCANO PLOTS
# ============================================================
volcano_results <- list()
volcano_results[["AD_vs_NGN2"]] <- generate_volcano("AD","NGN2",
                                                    highlight_genes[["AD_vs_NGN2"]], out_path("KOLF_volcano_iN_vs_iIN.pdf"))
volcano_results[["NGN2_vs_NIL8"]] <- generate_volcano("NGN2","NIL8",
                                                      highlight_genes[["NGN2_vs_NIL8"]], out_path("KOLF_volcano_iBFCN_vs_iN.pdf"))
volcano_results[["NGN2_vs_NIP"]] <- generate_volcano("NGN2","NIP",
                                                     highlight_genes[["NGN2_vs_NIP"]], out_path("KOLF_volcano_iOMN_vs_iN.pdf"))
volcano_results[["NGN2_vs_NIL"]] <- generate_volcano("NGN2","NIL",
                                                     highlight_genes[["NGN2_vs_NIL"]], out_path("KOLF_volcano_iSMN_vs_iN.pdf"))
volcano_results[["NIL8_vs_NIP"]] <- generate_volcano("NIL8","NIP",
                                                     highlight_genes[["NIL8_vs_NIP"]], out_path("KOLF_volcano_iOMN_vs_iBFCN.pdf"))
volcano_results[["NIL8_vs_NIL"]] <- generate_volcano("NIL8","NIL",
                                                     highlight_genes[["NIL8_vs_NIL"]], out_path("KOLF_volcano_iSMN_vs_iBFCN.pdf"))
volcano_results[["NIP_vs_NIL"]] <- generate_volcano("NIP","NIL",
                                                    highlight_genes[["NIP_vs_NIL"]], out_path("KOLF_volcano_iSMN_vs_iOMN.pdf"))

auto_summary <- do.call(rbind, lapply(names(volcano_results), function(cmp) {
  r <- volcano_results[[cmp]]
  rbind(
    if (length(r$auto_up) > 0)
      data.frame(comparison = cmp, direction = paste0("Up_in_", r$label_A, "_right"),
                 gene = r$auto_up, stringsAsFactors = FALSE),
    if (length(r$auto_down) > 0)
      data.frame(comparison = cmp, direction = paste0("Up_in_", r$label_B, "_left"),
                 gene = r$auto_down, stringsAsFactors = FALSE))
}))
write.csv(auto_summary, out_path("KOLF_volcano_auto_top_DEGs.csv"), row.names = FALSE)
message("Saved: ", out_path("KOLF_volcano_auto_top_DEGs.csv"))

# ============================================================
# PART 8: CONFIRM SAVED FILES
# ============================================================
message("\n", strrep("=", 60))
message("ALL DONE — KOLF + iPSC Combined Analysis Complete")
message(strrep("=", 60))
message("\nAll outputs saved to: ", OUTPUT_DIR)
message("\nFiles in this run:")
all_files <- list.files(OUTPUT_DIR, pattern = "^KOLF.*\\.(pdf|html|csv)$")
for (f in all_files) message("  ", f)

# ============================================================
# PART 9: 3D PCA PLOT — INDIVIDUAL SAMPLES
# ============================================================
if (!requireNamespace("plotly", quietly = TRUE)) install.packages("plotly")
if (!requireNamespace("htmlwidgets", quietly = TRUE)) install.packages("htmlwidgets")
library(plotly); library(htmlwidgets)

pca_individual <- t(vsd_mat)
gene_vars_ind <- apply(pca_individual, 2, var)
pca_individual_filtered <- pca_individual[, gene_vars_ind > 0]
pca_res_ind <- prcomp(pca_individual_filtered, center = TRUE, scale. = TRUE)
var_explained_ind <- pca_res_ind$sdev^2 / sum(pca_res_ind$sdev^2) * 100
pc1_var_ind <- round(var_explained_ind[1], 1)
pc2_var_ind <- round(var_explained_ind[2], 1)
pc3_var_ind <- round(var_explained_ind[3], 1)

pca_3d_ind <- data.frame(
  PC1 = pca_res_ind$x[, 1], PC2 = pca_res_ind$x[, 2], PC3 = pca_res_ind$x[, 3],
  sample = rownames(pca_res_ind$x),
  condition = display_names[sample_info$condition[
    match(rownames(pca_res_ind$x), sample_info$sample_name)]])

fig_ind <- plot_ly(
  pca_3d_ind, x = ~PC1, y = ~PC2, z = ~PC3, color = ~condition,
  colors = c("iPSC"="red","iIN"="magenta","iN"="gray",
             "iBFCN"="orange","iOMN"="purple","iSMN"="cyan"),
  type = "scatter3d", mode = "markers",
  marker = list(size = 6, opacity = 0.85),
  text = ~paste("Sample:", sample, "<br>Type:", condition), hoverinfo = "text") %>%
  layout(title = list(text = "3D PCA — All Individual Samples (KOLF)", font = list(size = 16)),
         scene = list(xaxis = list(title = paste0("PC1 (", pc1_var_ind, "%)")),
                      yaxis = list(title = paste0("PC2 (", pc2_var_ind, "%)")),
                      zaxis = list(title = paste0("PC3 (", pc3_var_ind, "%)"))))
fig_ind
htmlwidgets::saveWidget(fig_ind, out_path("KOLF_pca_3D_individual_samples.html"), selfcontained = TRUE)
message("Saved: ", out_path("KOLF_pca_3D_individual_samples.html"))

# ============================================================
# PART 10: GO ENRICHMENT FROM DEGs (per comparison + combined)
# ============================================================
enrich_pkgs <- c("clusterProfiler", "org.Hs.eg.db", "enrichplot")
for (pkg in enrich_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE))
    BiocManager::install(pkg, ask = FALSE, update = FALSE)
}
suppressPackageStartupMessages({
  library(clusterProfiler); library(org.Hs.eg.db); library(enrichplot)
})

GO_ONTOLOGY <- "BP"; GO_PADJ <- 0.05; GO_QVAL <- 0.10

get_deg_genes <- function(res_df, direction = c("up", "down", "both")) {
  direction <- match.arg(direction)
  sig <- res_df %>% dplyr::filter(padj < PVAL_THRESHOLD, abs(log2FoldChange) > FC_THRESHOLD)
  if (direction == "up")   sig <- dplyr::filter(sig, log2FoldChange > 0)
  if (direction == "down") sig <- dplyr::filter(sig, log2FoldChange < 0)
  unique(sig$gene)
}

gene_groups <- list()
for (cmp in names(volcano_results)) {
  r <- volcano_results[[cmp]]
  up_genes   <- get_deg_genes(r$results, "up")
  down_genes <- get_deg_genes(r$results, "down")
  if (length(up_genes) > 0)
    gene_groups[[paste0(cmp, "__", r$label_A, "_up")]] <- up_genes
  if (length(down_genes) > 0)
    gene_groups[[paste0(cmp, "__", r$label_B, "_up")]] <- down_genes
}

to_entrez <- function(symbols) {
  suppressWarnings(
    mapped <- clusterProfiler::bitr(symbols, fromType = "SYMBOL",
                                    toType = "ENTREZID", OrgDb = org.Hs.eg.db))
  unique(mapped$ENTREZID)
}
gene_groups_entrez <- lapply(gene_groups, to_entrez)
gene_groups_entrez <- gene_groups_entrez[sapply(gene_groups_entrez, length) > 0]

message("Running compareCluster GO enrichment (this can take a few minutes)...")
cc <- clusterProfiler::compareCluster(
  geneCluster = gene_groups_entrez, fun = "enrichGO", OrgDb = org.Hs.eg.db,
  ont = GO_ONTOLOGY, pAdjustMethod = "BH",
  pvalueCutoff = GO_PADJ, qvalueCutoff = GO_QVAL, readable = TRUE)

if (!is.null(cc) && nrow(as.data.frame(cc)) > 0) {
  p_cc <- enrichplot::dotplot(cc, showCategory = 5) +
    ggplot2::theme(text = ggplot2::element_text(family = FONT_FAMILY),
                   axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, size = 7),
                   axis.text.y = ggplot2::element_text(size = 7)) +
    ggplot2::labs(title = paste0("GO ", GO_ONTOLOGY, " enrichment per neuron-type DEG set"))
  print(p_cc)
  cairo_pdf(out_path(paste0("KOLF_GO_", GO_ONTOLOGY, "_compareCluster_dotplot.pdf")),
            width = 11, height = 9)
  print(p_cc); dev.off()
  message("Saved: ", out_path(paste0("KOLF_GO_", GO_ONTOLOGY, "_compareCluster_dotplot.pdf")))
  write.csv(as.data.frame(cc),
            out_path(paste0("KOLF_GO_", GO_ONTOLOGY, "_compareCluster_results.csv")),
            row.names = FALSE)
  message("Saved: ", out_path(paste0("KOLF_GO_", GO_ONTOLOGY, "_compareCluster_results.csv")))
} else {
  message("compareCluster returned no enriched terms at the chosen cutoffs.")
}

# ============================================================
# End of Script
# ============================================================
