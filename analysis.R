#!/usr/bin/env Rscript

# RNA-seq Tertiary Analysis: Normalization, PCA, and Differential Expression
# Using DESeq2 for normalization and differential expression analysis

library(DESeq2)
library(ggplot2)
library(pheatmap)
library(RColorBrewer)

# Parse command line arguments
library(optparse)

option_list <- list(
  make_option(c("--min_count"), type = "numeric", default = 10,
              help = "Minimum read count threshold for gene filtering"),
  make_option(c("--padj_cutoff"), type = "numeric", default = 0.05,
              help = "Adjusted p-value cutoff for significance"),
  make_option(c("--top_genes"), type = "integer", default = 50,
              help = "Number of top DE genes to show in heatmap"),
  make_option(c("--control_samples"), type = "character", default = NULL,
              help = "Comma-separated list of control sample IDs"),
  make_option(c("--treatment_samples"), type = "character", default = NULL,
              help = "Comma-separated list of treatment sample IDs"),
  make_option(c("--pca_features"), type = "integer", default = 500,
              help = "Number of top variable genes for PCA")
)

opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

# Create output directories
dir.create("/results/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("/results/visualizations", recursive = TRUE, showWarnings = FALSE)

message("Parameters:")
message("  Min count threshold: ", opt$min_count)
message("  Adjusted p-value cutoff: ", opt$padj_cutoff)
message("  Top genes for heatmap: ", opt$top_genes)
message("  PCA features: ", opt$pca_features)

# Read counts matrix
message("Reading counts matrix...")
counts_file <- "/data/counts/GSE154414_raw_counts_GRCh38.p13_NCBI.tsv.gz"
counts_data <- read.table(counts_file, header = TRUE, row.names = 1, sep = "\t")

message("Matrix dimensions: ", nrow(counts_data), " genes x ", ncol(counts_data), " samples")

# Create sample metadata
# Use user-specified sample groupings if provided, otherwise auto-split
n_samples <- ncol(counts_data)
sample_names <- colnames(counts_data)

if (!is.null(opt$control_samples) && !is.null(opt$treatment_samples)) {
  # Parse comma-separated sample lists
  control_list <- trimws(unlist(strsplit(opt$control_samples, ",")))
  treatment_list <- trimws(unlist(strsplit(opt$treatment_samples, ",")))
  
  message("Using user-specified sample groupings:")
  message("  Control samples: ", paste(control_list, collapse = ", "))
  message("  Treatment samples: ", paste(treatment_list, collapse = ", "))
  
  # Create condition vector matching sample names
  condition <- rep(NA, n_samples)
  for (i in seq_along(sample_names)) {
    if (sample_names[i] %in% control_list) {
      condition[i] <- "Control"
    } else if (sample_names[i] %in% treatment_list) {
      condition[i] <- "Treatment"
    }
  }
  
  # Check for unassigned samples
  if (any(is.na(condition))) {
    unassigned <- sample_names[is.na(condition)]
    stop("ERROR: Following samples not assigned to any group: ", paste(unassigned, collapse = ", "))
  }
  
  condition <- factor(condition, levels = c("Control", "Treatment"))
} else {
  # Auto-split samples in half (for demonstration)
  message("No sample groupings specified, auto-splitting samples in half")
  condition <- factor(c(rep("Control", floor(n_samples/2)), 
                       rep("Treatment", ceiling(n_samples/2))))
}

coldata <- data.frame(
  sample = sample_names,
  condition = condition,
  row.names = sample_names
)

message("Sample groups:")
print(table(coldata$condition))

# Create DESeq2 dataset
message("\nCreating DESeq2 dataset...")
dds <- DESeqDataSetFromMatrix(
  countData = counts_data,
  colData = coldata,
  design = ~ condition
)

# Filter low count genes (use user-specified threshold)
keep <- rowSums(counts(dds)) >= opt$min_count
dds <- dds[keep,]
message("Retained ", sum(keep), " genes after filtering (min count >= ", opt$min_count, ")")

# Normalization and transformation
message("\nPerforming normalization...")
dds <- DESeq(dds)

# Get normalized counts
normalized_counts <- counts(dds, normalized = TRUE)
write.csv(normalized_counts, "/results/tables/normalized_counts.csv")
message("Normalized counts saved to /results/tables/normalized_counts.csv")

# Variance stabilizing transformation for visualization
vsd <- vst(dds, blind = FALSE)

# PCA Plot (use user-specified number of features)
message("\nGenerating PCA plot...")
png("/results/visualizations/pca_plot.png", width = 800, height = 600, res = 120)
pcaData <- plotPCA(vsd, intgroup = "condition", returnData = TRUE, ntop = opt$pca_features)
percentVar <- round(100 * attr(pcaData, "percentVar"))

ggplot(pcaData, aes(PC1, PC2, color = condition)) +
  geom_point(size = 4, alpha = 0.8) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  ggtitle(paste0("PCA of RNA-seq Samples (top ", opt$pca_features, " features)")) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    legend.position = "right",
    panel.grid.major = element_line(color = "gray90"),
    panel.border = element_rect(color = "black", fill = NA)
  ) +
  scale_color_brewer(palette = "Set1")
dev.off()
message("PCA plot saved to /results/visualizations/pca_plot.png")

# Heatmap of sample distances
message("\nGenerating sample distance heatmap...")
sampleDists <- dist(t(assay(vsd)))
sampleDistMatrix <- as.matrix(sampleDists)
rownames(sampleDistMatrix) <- paste(vsd$condition, rownames(sampleDistMatrix), sep = " - ")
colnames(sampleDistMatrix) <- NULL

colors <- colorRampPalette(rev(brewer.pal(9, "Blues")))(255)
png("/results/visualizations/sample_distance_heatmap.png", width = 900, height = 800, res = 120)
pheatmap(sampleDistMatrix,
         clustering_distance_rows = sampleDists,
         clustering_distance_cols = sampleDists,
         col = colors,
         main = "Sample Distance Heatmap",
         fontsize = 10,
         fontsize_row = 8,
         fontsize_col = 8)
dev.off()
message("Sample distance heatmap saved to /results/visualizations/sample_distance_heatmap.png")

# Differential expression analysis
message("\nPerforming differential expression analysis...")
res <- results(dds, contrast = c("condition", "Treatment", "Control"))
res <- res[order(res$pvalue),]

# Summary
message("\nDifferential expression summary:")
print(summary(res))

# Save all results
res_df <- as.data.frame(res)
write.csv(res_df, "/results/tables/differential_expression_results.csv")
message("DE results saved to /results/tables/differential_expression_results.csv")

# Get significant genes (use user-specified p-value cutoff)
sig_genes <- res_df[!is.na(res_df$padj) & res_df$padj < opt$padj_cutoff,]
message("\nFound ", nrow(sig_genes), " significant genes (padj < ", opt$padj_cutoff, ")")

# Save significant genes
if (nrow(sig_genes) > 0) {
  write.csv(sig_genes, "/results/tables/significant_genes.csv")
  message("Significant genes saved to /results/tables/significant_genes.csv")
  
  # Heatmap of top significant genes (use user-specified number)
  message("\nGenerating heatmap of top ", opt$top_genes, " significant genes...")
  top_genes_list <- head(rownames(sig_genes), opt$top_genes)
  
  if (length(top_genes_list) > 0) {
    mat <- assay(vsd)[top_genes_list,]
    mat <- t(scale(t(mat)))  # Z-score normalization
    
    # Create annotation
    annotation_col <- data.frame(
      Condition = coldata$condition,
      row.names = colnames(mat)
    )
    
    png("/results/visualizations/top_genes_heatmap.png", width = 1000, height = 1200, res = 120)
    pheatmap(mat,
             annotation_col = annotation_col,
             color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
             scale = "none",
             show_rownames = TRUE,
             show_colnames = TRUE,
             cluster_rows = TRUE,
             cluster_cols = TRUE,
             main = paste0("Top ", opt$top_genes, " Differentially Expressed Genes"),
             fontsize = 8,
             fontsize_row = 6,
             fontsize_col = 8)
    dev.off()
    message("Top genes heatmap saved to /results/visualizations/top_genes_heatmap.png")
  }
}

# MA plot
message("\nGenerating MA plot...")
png("/results/visualizations/ma_plot.png", width = 800, height = 600, res = 120)
plotMA(res, main = "MA Plot: Treatment vs Control", ylim = c(-5, 5))
dev.off()
message("MA plot saved to /results/visualizations/ma_plot.png")

message("\n✓ Analysis complete! All results saved to /results/")
