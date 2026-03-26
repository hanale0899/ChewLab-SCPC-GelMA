#This code is to calculate the number of target genes got downregulated in each cell type##Applicable for whole seurat object# #nolint
# Required libraries
library(Seurat)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)
library(RColorBrewer)

# Define the genes of interest
gene_list <- c("Sox6", "Pdgfra", "Foxj3", "Etv5",
               "Lingo1", "Nfia", "Pbx1", "Nfib", "Pard3")

# Step 1: Aggregate average expression by cluster and treatment
avg_exp <- AggregateExpression(
  seurat,
  group.by = c("annot_full", "Treatment"),
  features = gene_list,
  return.seurat = FALSE
)

# Step 2: Extract UMAP coordinates and cluster labels
umap_coords <- as.data.frame(Embeddings(seurat, "umap"))
umap_coords$cell_id <- rownames(umap_coords)
umap_coords$annot_full <- seurat$annot_full

# Step 3: Initialize results
results_df <- data.frame()
downregulated_list <- list()

# Step 4: Loop through each gene
for (gene in gene_list) {
  # Extract expression matrix for the gene
  gene_mat <- avg_exp$RNA[gene, , drop = FALSE]
  
  # Format and reshape to long format
  gene_df <- gene_mat %>%
    as.data.frame() %>%
    rownames_to_column("Cluster_Treatment") %>%
    rename(Expr = 2)
  
  gene_long <- gene_df %>%
    separate(Cluster_Treatment, into = c("annot_full", "Treatment"), sep = "_") %>%
    unite("celltype_treatment", annot_full, Treatment, sep = "_") %>%
    pivot_wider(names_from = celltype_treatment, values_from = Expr) %>%
    pivot_longer(cols = everything(), names_to = "celltype_treatment", values_to = "expression") %>%
    separate(celltype_treatment, into = c("annot_full", "Treatment"), sep = "_(?=[^_]+$)") %>%
    filter(!is.na(expression))
  
  # Calculate log2FC per cluster
  gene_fc <- gene_long %>%
    group_by(annot_full, Treatment) %>%
    summarise(mean_exp = mean(expression), .groups = "drop") %>%
    pivot_wider(names_from = Treatment, values_from = mean_exp) %>%
    mutate(log2FC = log2(`miR-219/miR-338` + 1) - log2(`Neg miR` + 1)) %>%
    select(annot_full, log2FC)
  
  # Identify downregulated clusters - set the threshold
  down_clusters <- gene_fc %>% filter(log2FC < -0.6)
  
  downregulated_list[[gene]] <- down_clusters$annot_full
  # Find cells belonging to downregulated clusters
  matching_cells <- umap_coords %>%
    filter(annot_full %in% down_clusters$annot_full) %>%
    mutate(Gene = gene)
  
  # Store results
  results_df <- bind_rows(results_df, matching_cells)
}

# Step 6: Count how many genes are downregulated per cluster
downreg_counts <- stack(downregulated_list) %>%
  rename(annot_full = values, gene = ind) %>%
  group_by(annot_full) %>%
  summarise(n_down_genes = n(), .groups = "drop")

# Step 7: Merge with UMAP coordinates
plot_df <- umap_coords %>%
  left_join(downreg_counts, by = "annot_full") %>%
  mutate(n_down_genes = replace_na(n_down_genes, 0))

# Step 8: Create label data (median location per cluster, only where count > 0)
label_df <- plot_df %>%
  filter(n_down_genes > 0) %>%
  group_by(annot_full) %>%
  summarise(
    UMAP_1 = median(UMAP_1),
    UMAP_2 = median(UMAP_2),
    n_down_genes = unique(n_down_genes),
    .groups = "drop"
  )

# Step 9: Plot using color scale for # of genes downregulated
library(viridis)  # for nicer color scale

p <- ggplot(plot_df, aes(x = UMAP_1, y = UMAP_2, color = n_down_genes))+
  geom_point(size = 0.6, alpha = 0.8) +
  scale_color_distiller(
  palette = "Blues",   # ColorBrewer’s heat palette
  direction = 1,
  name = "Number of Genes",   breaks = c(0, 3, 6, 9),
  labels = c("0", "3", "6", "9")) +
  theme_minimal() +
  labs(title = "UMAP: Downregulated Target Gene Count per Cluster") +
  theme(
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
    axis.title = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank(),
    legend.title = element_text(size = 14),
    legend.text = element_blank()
  )

ggsave("UMAP_downregulated_gene_count.png", plot = p, width = 8.5, height = 6, dpi = 600)
