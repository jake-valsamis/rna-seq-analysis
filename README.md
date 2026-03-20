# RNA-seq Tertiary Analysis

Demonstrates complete tertiary analysis workflow for bulk RNA-seq data using DESeq2.

## Analysis Steps

1. **Load & Filter**: Read raw counts matrix; remove low-count genes (configurable threshold)
2. **Normalize**: DESeq2 size-factor normalization
3. **QC & Visualization**: PCA plot, sample distance heatmap
4. **Differential Expression**: Treatment vs Control comparison using DESeq2
5. **Results**: Generate MA plot and heatmap of top significant genes

## App Panel Parameters

### Analysis Parameters
- **Min Read Count Threshold** (5-50, default 10): Filter genes below this read count
- **Adjusted P-value Cutoff** (0.001-0.1, default 0.05): Significance threshold for DE genes
- **Number of Top DE Genes** (10-100, default 50): How many genes to display in heatmap

### Sample Grouping
- **Control Sample IDs**: Comma-separated list (e.g., "Sample1,Sample2,Sample3,Sample4")
- **Treatment Sample IDs**: Comma-separated list (e.g., "Sample5,Sample6,Sample7,Sample8")

### Visualization Parameters
- **PCA Top Features** (100-1000, default 500): Number of most variable genes used for PCA

## Input

- Raw counts matrix (TSV/CSV format) from `/data/counts/`
- Assumes samples split evenly between Control and Treatment groups

## Output Files

### `/results/tables/`
| File | Description |
|------|-------------|
| `normalized_counts.csv` | DESeq2-normalized expression matrix |
| `differential_expression_results.csv` | Full DE statistics (log2FC, p-values, adjusted p-values) |
| `significant_genes.csv` | Filtered genes with padj < 0.05 |

### `/results/visualizations/`
| File | Description |
|------|-------------|
| `pca_plot.png` | Principal component analysis of samples |
| `sample_distance_heatmap.png` | Hierarchical clustering of sample distances |
| `top_genes_heatmap.png` | Z-score heatmap of top 50 DE genes |
| `ma_plot.png` | Log fold change vs mean expression |

## Dependencies

- R 4.4 (Bioconductor 3.20)
- DESeq2, ggplot2, pheatmap, RColorBrewer
