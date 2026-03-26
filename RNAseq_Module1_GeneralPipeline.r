##PRE_STAGE: LOAD NECESSARY PACKAGES AND INPUT DATA FILES
library(Seurat)
library(SeuratObject)
library(tibble)
library(dplyr)
library(tidyr)
library(knitr)
library(kableExtra)
library(ggplot2)
library(ggrepel)
library(broom)
library(extrafont)
library(RColorBrewer)
library(ggpubr)
library(pheatmap)
#BiocManager::install('multtest')
library(multtest)
#install.packages('metap')
library(metap)
#install.packages("readxl")  # Run once
library(readxl)
#font_import()  # This will take a few minutes. Choose "Calibri" when prompted, or let it import all fonts.
loadfonts(device = "postscript")  # Use "pdf" or "postscript" for other devices #This is to import fonts such as Calibri etc
#font_import()

##Load seurat file and set up working directory - where you will export your files## 
Mouse <- readRDS("/Users/littlevanilla/Documents/PhD is fantastic/2024-2025/Tier2_scRNA/Data From Celelence 2/result2.rds")
setwd("/Users/littlevanilla/Documents/PhD is fantastic/2024-2025/Tier2_scRNA/Data From Celelence 2")

##Format the seurat object - setting up the label orders - Untreated > Neg miR > miR##
seurat <- Mouse
seurat$Treatment <- factor(seurat$Treatment, levels = c("Sham","Untreated","Neg miR","miR-219/miR-338"), labels = c("Sham","Untreated","Neg miR", "miR-219/miR-338"))

seurat$sample <- seurat$"Sample ID" #Check sample ID
##OPTIONAL: You can subset alll celltypes automatically like this - or manually by seperating step-by-step##
# Create a named list to store Seurat subsets
seurat_subsets <- list()
cell_types <- unique(seurat$annot_full)
# Loop through each cell type and create a subset
for (cell_type in cell_types) {
  # Make a valid R object name by replacing spaces/special characters with underscores
  obj_name <- gsub("[^[:alnum:]_]", "_", cell_type)
  obj_name <- make.names(obj_name)
  
  # Subset the Seurat object
  seurat_subsets[[obj_name]] <- subset(seurat, subset = annot_full == cell_type)
  
  # Optionally, assign to a variable with the same name in the global environment
  assign(obj_name, seurat_subsets[[obj_name]])
}
names(seurat_subsets)


##STAGE 2: SUBTYPING CELL TYPES##
######################## OLIGO ###########################
#For OLs cells we cannot rely on automatic subsetting cells#
Oligo <- subset(seurat, subset = annot_full %in% c("Oligodendrocytes","Oligodendrocyte precursor cells"))

# Remove old cluster information #Prepare for new clustering and new identity
Oligo@meta.data$seurat_clusters <- NULL
Oligo@meta.data$cluster <- NULL

# Perform sub-clustering
# Normalize the data
Oligo <- NormalizeData(Oligo)

# Find variable features
Oligo <- FindVariableFeatures(Oligo)

# Scale the data
Oligo <- ScaleData(Oligo)
Oligo <- RunPCA(Oligo)

## IDENTIFYING PARAMETERS FOR CLUSTERING ##
## Elbow analysis to obtain optimal pca value
pca_sd <- Oligo[["pca"]]@stdev
pca_var <- pca_sd^2
pca_var_exp <- pca_var / sum(pca_var)

# Create dataframe
scree_df <- data.frame(
  PC = 1:length(pca_var_exp),
  Variance_Explained = pca_var_exp,
  Cumulative = cumsum(pca_var_exp)
)
elbow_point <- which(scree_df$Cumulative > 0.80)[1]
# Plot
scree<-ggplot(scree_df, aes(x = PC, y = Cumulative)) +
  geom_line(color = "darkgreen") +
  geom_point(color = "darkgreen") +
  geom_vline(xintercept = elbow_point, linetype = "dashed", color = "red") +
  annotate("text", x = elbow_point + 1, y = 0.82,
           label = paste("Elbow at PC", elbow_point), color = "red", hjust = 0) +
  labs(x = "Principal Component", y = "Cumulative Variance Explained") +
  theme_minimal()

ggsave(scree, file="Oligo_screeplot.png", width = 6, height = 6, dpi=600)

# Run clustering using optimal pca value
Oligo <- FindNeighbors(Oligo, dims = 1:18)  # Use the first 20 PCs for clustering

# Perform clustering (Louvain method by default)
# Run clustree to identify optimal resolution
# BiocManager::install("clustree")
library("clustree")
library(cluster)
library(ggplot2)

Oligo <- FindClusters(Oligo, resolution = seq(0, 2, by = 0.1))  # You can adjust the resolution parameter
plot <- clustree(Oligo)
ggsave(plot, file="Oligo_clustree.png", width = 8, height = 16, dpi=600)
# Double-check optimal clustering resolution using Silhouette score
# Use PCA embeddings (you can also try UMAP)
embeddings <- Embeddings(Oligo, "pca")[, 1]
dist_matrix <- dist(embeddings)

resolutions <- seq(0, 2, by = 0.1)
silhouette_scores <- data.frame(resolution = resolutions, silhouette = NA)

for (r in resolutions) {
  cluster_col <- paste0("RNA_snn_res.", r)
  
  if (!(cluster_col %in% colnames(Oligo@meta.data))) next
  
  clusters <- Oligo@meta.data[[cluster_col]]
  
  # Skip if only 1 cluster
  if (length(unique(clusters)) < 2) {
    silhouette_scores[silhouette_scores$resolution == r, "silhouette"] <- NA
    next
  }
  
  # Compute silhouette
  sil <- silhouette(as.numeric(as.factor(clusters)), dist_matrix)
  sil <- as.data.frame(sil)   # ensure it's a data.frame
  
  silhouette_scores[silhouette_scores$resolution == r, "silhouette"] <- mean(sil$sil_width)
}

# Plot
sil <- ggplot(silhouette_scores, aes(x = resolution, y = silhouette)) +
  geom_line(color = "steelblue", size = 1.2) +
  geom_point(size = 2, color = "darkblue") +
  theme_minimal(base_size = 14) +
  labs(title = "Silhouette Score Across Resolutions",
       x = "Resolution", y = "Mean Silhouette Width")
ggsave(sil, file="Silhouette_Oligo.png", width =6, height=6, dpi=600)

# Optional: Plotting out the UMAP for each resolution as triple check
# Loop through each resolution and save the UMAP plot
for (res in resolutions) {
  cluster_col <- paste0("RNA_snn_res.", res)
  
  # Set the identities to the clustering result at this resolution
  Idents(Oligo) <- Oligo[[cluster_col]][, 1]
  
  # Create the UMAP plot
  p <- DimPlot(Oligo, reduction = "umap", label = TRUE) +
    ggtitle(paste("UMAP - Resolution", res)) +
    theme(plot.title = element_text(hjust = 0.5))
  
  # Save to PNG file
  ggsave(filename = paste0("Oligo_UMAP_res_", res, ".png"),
         plot = p, width = 6, height = 5, dpi = 300)
}

# Now that we know what are the optimal parameters, lets run again but only with the optimal values
# Building preprocessing function to make it faster
Preprocessing <- function(object, name, pca, res){
  # Remove old cluster information #Prepare for new clustering and new identity
  object@meta.data$seurat_clusters <- NULL
  object@meta.data$cluster <- NULL

  # Perform sub-clustering
  # Normalize the data
  object <- NormalizeData(object)

  # Find variable features
  object <- FindVariableFeatures(object)

  # Scale the data
  object <- ScaleData(object)
  object <- RunPCA(object)

  #Run UMAP
  object <- FindNeighbors(object, dims = 1:pca)
  object <- FindClusters(object, resolutions = res)
  object <- RunUMAP(object, dims = 1:pca)

  # Plotting
  a <- DimPlot(object, reduction = "umap", group.by = "seurat_clusters", label = TRUE, label.size = 8) + NoLegend() + ggtitle("") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, family = "Calibri", size = 14), axis.text.y = element_text(family = "Calibri", size = 14), axis.title = element_text(family = "Calibri"), legend.text = element_text(family = "Calibri"))
  ggsave(a, file = paste0(name, "_subcluster.png"), width = 6, height = 6, dpi = 600)
}

# Now lets apply the function for our seurat objects
Oligo <- Preprocessing(Oligo, name = "Oligo", pca = 18, res = 0.5)

# Check clustering results
head(Oligo@meta.data$seurat_clusters)

#This is for manual annotation later _ Ju Wei approach
#OPC <- subset(Oligo, subset = seurat_clusters %in% c("6","7"))
#OL <- subset(Oligo, subset = !seurat_clusters %in% c("6","7"))
#Immature <- subset(OL, subset = seurat_clusters %in% c("2","5"))
#MOL <- subset(OL, subset = !seurat_clusters %in% c("2","5"))
#table(OL$seurat_clusters)  # see which clusters exist


##OPTIONAL: Plot the UMAP with each treatment highlighted##
#highlight <- "Untreated"
# Create a new column for specific treatment conditions
#Oligo$treatment_highlight <- ifelse(Oligo$Treatment == highlight, highlight, "Other")

# Check the first few entries to make sure everything is correct
#head(Oligo$treatment_highlight)
#unique(Oligo$treatment_highlight)

# Plot UMAP with custom treatment condition highlighting
#b <- DimPlot(Oligo, reduction = "umap", group.by = "treatment_highlight") +
#  ggtitle(paste("UMAP - ", highlight)) +
#  scale_color_manual(values = c("gray","purple")) + # Custom colors
#  theme(axis.text.x = element_text(angle = 45, hjust = 1, family = "Calibri", size = 10), axis.text.y = element_text(family = "Calibri", size = 10), axis.title = element_text(family = "Calibri"), legend.text = element_text(family = "Calibri"))
#ggsave(b, file = paste0("Olig_",highlight,".png"), width = 6, height = 6)

#Identify markers of each seurat clusters
markers <- FindAllMarkers(Oligo, only.pos = TRUE, min.pct = 0.5, logfc.threshold = 0.5)

#This is for automatic annotation
#Define markers for each OL subtype #Based on Literature
COP <- c("Olig1","Olig2","Sox10","Cd9", "Trio","Bmp4", "Fabp7", "Tmem100")
NFOL1 <- c("Tcf7l2","Brca1","Dct","Panx1","Slc1a1","Mpzl1","Casr")
NFOL2 <- c("Itpr2","Sema4d","Tmem163","Ptprb","H2-ab1","Il23a","Rras2", "Cnksr3","Tmem2", "Sema6a")
MFOLs <- c("Mal","Mog", "Plp1","Ctps","Clic4","Opalin","Mcam","Bir2", "Serinc5", "Cldn11")
MOL1 <- c("Hspa1b","Arc","Fosb","Egr2","Hspa1b","Dnajb1", "Fos", "Egr1")
MOL2 <- c("Apod", "Gjb1","Pmp22","Spock3","Anxa5","S100b","Klk6","Hopx")
MOL3 <- c("Ccnd1","Grik1","Kcnj10","Ttr","Nid1", "Lpcat2", "Nkx2-9")
MOL4 <- c("Pmp22","Slc1a2","S100b")
MOL5 <- c("Cntn2","Csrp1","Tubb4a","Hcn2","Synpr", "Jph4")
MOL6 <- c("Car2","Cntn2","Il33","Apoe","Ptgds","Grm3","Kcna6")
#Create a merge vector include all markers for all subtypes to plot dot plot later on#
all_genes <- unique(c(COP, NFOL1, NFOL2, MFOLs, MOL1, MOL2, MOL3, MOL4, MOL5, MOL6))
write.csv(markers, file="OL_clustermarker.csv")
# Put into a data frame with padding for unequal lengths
max_len <- max(lengths(list(COP,NFOL1,NFOL2,MFOLs,MOL1,MOL2,MOL3,MOL4,MOL5,MOL6)))
gene_table <- data.frame(
  COP   = c(COP,   rep(NA, max_len - length(COP))),
  NFOL1 = c(NFOL1, rep(NA, max_len - length(NFOL1))),
  NFOL2 = c(NFOL2, rep(NA, max_len - length(NFOL2))),
  MFOLs = c(MFOLs, rep(NA, max_len - length(MFOLs))),
  MOL1  = c(MOL1,  rep(NA, max_len - length(MOL1))),
  MOL2  = c(MOL2,  rep(NA, max_len - length(MOL2))),
  MOL3  = c(MOL3,  rep(NA, max_len - length(MOL3))),
  MOL4  = c(MOL4,  rep(NA, max_len - length(MOL4))),
  MOL5  = c(MOL5,  rep(NA, max_len - length(MOL5))),
  MOL6  = c(MOL6,  rep(NA, max_len - length(MOL6)))
)

write.csv(gene_table, file="OL_markers.csv")

# Generate subtype-assigning function using % overlap
assign_oligo_subtype <- function(cluster_markers) {
  subtype_lists <- list(
    COP = COP,
    NFOL1 = NFOL1,
    NFOL2 = NFOL2,
    MOL1 = MOL1,
    MOL2 = MOL2,
    MOL3 = MOL3,
    MOL4 = MOL4,
    MOL5 = MOL5,
    MOL6 = MOL6,
    MFOLs = MFOLs
  )
  
  # Compute % overlap for each subtype
  percent_overlaps <- sapply(subtype_lists, function(subtype_markers) {
    length(intersect(cluster_markers, subtype_markers)) / length(subtype_markers)
  })
  
  # Return the subtype with the highest percentage match (or "Unknown")
  if (all(percent_overlaps == 0)) {
    return("Unknown")
  } else {
    return(names(which.max(percent_overlaps)))
  }
}

# Assign new annotations
Oligo$subtype <- sapply(Oligo$seurat_clusters, function(cluster) {
  cluster_genes <- markers %>% filter(cluster == !!cluster) %>% pull(gene)
  assign_oligo_subtype(cluster_genes)
})

#Marker sets for Oligo subtype# #This was done as we decided to merge the Oligo and OL into 1 UMAP#
Oligo1a <- c("Resp18","Ptprn", "Serpine2", "Lrp1", "Omg", "C1ql1", "Sox10", "Etv5", "Prex1","Bcan","S100a1","Fabp7","Clu","Car8","Smoc1","Rgcc")
Oligo1b <- c("Epas1", "Matn4", "Nr4a1", "Caskin2", "Fosb", "Sox8", "Cspg4", "Nrxn1", "Slc1a2","Fos","Cntn1","Jun","Mt1","Nrxn2","Kcnj10")
Oligocyc <- c("Cenpf", "Fbxo5", "Ccnb1", "Ube2c", "Ccna2", "Melk", 
            "Mki67", "Ckap2", "Nuf2", "Cdk1", "Fam64a", "Birc5", "Mis18bp1", "Cks2", "Pbk", "Nusap1", "Cdc20", "Cdca8", "Cenpa", "Ncapg", "Cdca3")

##Assigning score for OLs - which is later used to determine which cells best fit the Oligo subtype identity##
Oligo <- AddModuleScore(Oligo, features = list(Oligo1a), name = "Oligo1a_score")
Oligo <- AddModuleScore(Oligo, features = list(Oligo1b), name = "Oligo1b_score")
Oligo <- AddModuleScore(Oligo, features = list(Oligocyc), name = "Oligocyc_score")

#Subset scores
opc_scores <- Oligo@meta.data %>%
  select(Oligo1a_score1, Oligo1b_score1, Oligocyc_score1)

# Assign max-scoring subtype for Oligos only
Oligo$subtype <- as.character(Oligo$subtype)  # ensure modifiable
Oligo$subtype[Oligo$annot_full == "Oligodendrocyte precursor cells"] <- apply(
  opc_scores[Oligo$annot_full == "Oligodendrocyte precursor cells", ],
  1,
  function(x) c("Oligo1a", "Oligo1b", "Oligocyc")[which.max(x)]
)

#NOW LET'S CHECK ALL THE ASSIGNED IDENTITIES#
table(Oligo$subtype)


#Update metadata accordingly#
Oligo@meta.data$annotated_cluster <- Oligo$subtype
unique(Oligo$subtype)

##Plot the new annotations onto the UMAP##

#Set the factor levels for annotated_cluster in the expected oder of the cell maturation#
Oligo$annotated_cluster <- factor(Oligo$annotated_cluster, 
                                  levels = c("Oligocyc", "Oligo1a","Oligo1b", "COP", "MFOLs","MOL2","MOL5", "MOL6"))


Idents(Oligo) <- "clusters"

# Confirming the specificity of the used marker set
# Approach 1: UMAP showing the average expression of each marker gene - This will return a list of ggplot objects
plots <- FeaturePlot(Oligo, features = all_genes,
                     reduction = "umap", combine = FALSE)

# You can then arrange them nicely
library(patchwork)
k <- wrap_plots(plots, ncol = 8)  # adjust ncol as you like
ggsave(k, file ="markers_umap.png", width = 20, height = 20, dpi = 900)
# Create the DimPlot
x <- DimPlot(Oligo, group.by = "annotated_cluster", label = TRUE, label.size = 6, repel = TRUE) + NoLegend() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, family = "Calibri", size = 14), axis.text.y = element_text(family = "Calibri", size = 14), axis.title = element_text(family = "Calibri"), legend.text = element_text(family = "Calibri")) +
  ggtitle("")

ggsave(x, file = "Oligo_annotated_updated_font_res05.png", width = 6, height = 6, dpi=600)
# Approach 2: Dot plot showing the average expression and the relative distribution of each marker gene in each annotated cluster
OligoM <- DotPlot(Oligo, features = all_genes, group.by = "annotated_cluster") + scale_color_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
  theme(axis.text.x = element_text(family = "Calibri", size =10, angle = 45, hjust = 1), axis.text.y = element_text(family = "Calibri", size =10))
ggsave(OligoM, file = "Marker_expression_Oligo_subtype.png", width = 12, height=4, dpi = 600)

# Approach 3: Heatmap in case we dont like dotplot
library(pheatmap)
library(dplyr)

# Calculate average expression per annotated_cluster
avg_expr <- AverageExpression(Oligo, features = all_genes, group.by = "annotated_cluster", assays = "RNA", slot = "data")$RNA

# Scale (z-score) the expression across rows
scaled_expr <- t(scale(t(avg_expr)))

# Optional: cap extreme values for better color scaling
scaled_expr[scaled_expr > 2] <- 2
scaled_expr[scaled_expr < -2] <- -2

# Plot
x <- pheatmap(t(scaled_expr),
         color = colorRampPalette(c("blue", "white", "red"))(100),
         fontsize_row = 12,
         fontsize_col = 12,
         angle_col = 315,
         cluster_rows = FALSE,
         cluster_cols = TRUE,
         filename = "Marker_expression_Oligo_subtype_heatmap_res05.png",
         width = 15,
         height = 4, dpi = 600)

ggsave(x, file = "Marker_expression_Oligo_subtype_res07.png", width = 4, height=10, dpi = 600)

##OPTIONAL: STAGE 2.1: TRAJECTORY ANALYSIS - CAN BE REPLACED BY THE HYPERGEOMETRIC TESTING - WHICH IS IN ANOTHER DOCUMENT##
library(Seurat)
#BiocManager::install("batchelor")
#BiocManager::install("sf")
library(batchelor)
library(sf)
#devtools::install_github("cole-trapnell-lab/monocle3")
library(monocle3)
#devtools::install_github("satijalab/seurat-wrappers")
library(SeuratWrappers)
library(ggplot2)
# Install Bioconductor dependencies
#BiocManager::install("SingleCellExperiment", force = TRUE)
library(SingleCellExperiment)

# Make sure identity is set to 'subtype'
Oligo <- SetIdent(Oligo, value = "annotated_cluster")

# Convert to CellDataSet
cds <- as.cell_data_set(Oligo)

# Transfer UMAP embeddings
cds@int_colData$reducedDims$UMAP <- Oligo@reductions$umap@cell.embeddings
cds <- cluster_cells(cds)
cds <- learn_graph(cds, use_partition = TRUE)
# Use Oligocyc as starting point
root_cells <- colnames(Oligo)[Oligo$annotated_cluster == "Oligocyc"]
cds <- order_cells(cds, root_cells = root_cells)
plot_cells(
  cds,
  color_cells_by = "pseudotime",
  label_cell_groups = TRUE,
  show_trajectory_graph = TRUE,
  label_leaves = FALSE,
  label_branch_points = FALSE
) +
  ggtitle("Trajectory and Pseudotime of Oligodendrocyte Lineage")

ggsave("oligo_trajectory_pseudotime_umap.png", width = 6, height = 6, dpi = 600)




# Set the factor levels for annotated_cluster in the desired order
Oligo$Treatment <- factor(Oligo$Treatment, 
                                  levels = c("Untreated", "Neg miR", "miR-219/miR-338"))

# Extract metadata
metadata <- Oligo@meta.data

# Count the number of cells per subtype per condition
cell_counts <- metadata %>%
  count(seurat_clusters) %>%
  group_by(seurat_clusters) %>%
  mutate(percentage = n / sum(n) * 100)  # Convert to percentage

# Plot the bar chart
ggplot(cell_counts, aes(x = Treatment, y = percentage, fill = annotated_cluster)) +
  geom_bar(stat = "identity", position = "stack", width = 0.6, color = "black", linewidth = 0.25) +
  labs(x = "", y = "Percentage (%)", fill = "Subtype") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, family = "Calibri", size = 14), axis.text.y = element_text(family = "Calibri", size = 14), axis.title = element_text(family = "Calibri"), legend.text = element_text(family = "Calibri"))  # Rotate x-axis labels if needed

ggsave(file = "Oligo_composition_updated.png", plot=last_plot(), width = 8, height = 8, dpi =600)

########STANDARDIZED PIPELINE###########
#Applicable for global analysis and celltype analysis#
##STAGE 3:CALCULATE CELL COMPOSITION BY SAMPLE > RUN STATS > VISUALIZATION##
#Calculate and export summary data#
para <- Oligo #Change accordingly to your seurat object#
cell_composition_by_sample <- para@meta.data %>%
  group_by(sample, Treatment, annotated_cluster) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(sample, Treatment) %>%
  mutate(percentage = count / sum(count) * 100) %>%
  ungroup()

print(head(cell_composition_by_sample,5)) #Double check the dataframe at the top 5 rows
write.csv(cell_composition_by_sample, file = "Oligo_cell_composition_by_sample.csv", row.names = FALSE) #change file name accordingly#

##Optional: Filter out samples with few cells - Applicable for large sample size
# STEP 1: Filter out invalid groups (less than 2 samples per Condition + Cell Type)
#valid_data <- cell_composition_by_sample %>%
#  group_by(annotated_cluster, Treatment) %>%
#  filter(n() >= 2) %>%
#  ungroup()

# STEP 2: Remove cell types with <2 Condition groups after filtering
#valid_data <- valid_data %>%
#  group_by(annotated_cluster) %>%
#  filter(n_distinct(Treatment) >= 2) %>%
#  ungroup()

#OPTION 1: Plot Box-plot#
ggplot(cell_composition_by_sample, aes(x = Treatment, y = percentage, fill = Treatment)) +
  geom_boxplot(width = 0.6, outlier.shape = NA, alpha = 0.4) +
  stat_summary(fun = mean, geom = "point", shape = 18, size = 5, color = "blue") +
  stat_summary(fun.data = mean_sdl, fun.args = list(mult = 1),
               geom = "errorbar", width = 0.2, color = "black") +
  geom_jitter(width = 0.15, size = 3, alpha = 0.6) +
  # 💥 Here’s the pairwise comparison annotation
  facet_wrap(~annotated_cluster, scales = "free_y") +
  theme_minimal(base_family = "Calibri") +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.text = element_text(face = "bold", size = 10),
    axis.text = element_text(size = 14, face = "bold", family = "Calibri"),
    axis.title = element_text(size = 16, face = "bold", family = "Calibri"),
    legend.position = "none"
  ) +
  labs(y = "Cell Type % (per sample)", x = "")


ggsave(file = "CellType_Comparison.png", plot = last_plot(), width = 10, height = 10, dpi = 600)#change file name accordingly#

#OPTION 2: Plot Bar chart#
#Summarize mean and SD#
summary_df <- cell_composition_by_sample %>%
  group_by(annotated_cluster, Treatment) %>%
  summarise(
    mean_pct = mean(percentage),
    sd_pct = sd(percentage),
    .groups = "drop"
  )

t <- ggplot() +
  # Mean bar
  geom_col(
    data = summary_df,
    aes(x = Treatment, y = mean_pct, fill = Treatment),
    width = 0.6,
    alpha = 0.5,
    position = position_dodge(width = 0.6)
  ) + scale_fill_manual(values = c("Untreated" = "gray", "Neg miR" = "blue", "miR-219/miR-338" = "red")) +
  # Top-only error bars
  geom_errorbar(
    data = summary_df,
    aes(
      x = Treatment,
      ymin = mean_pct,
      ymax = mean_pct + sd_pct
    ),
    width = 0.2,
    position = position_dodge(width = 0.6),
    color = "black"
  ) +
  # Jittered raw values
  geom_jitter(
    data = cell_composition_by_sample,
    aes(x = Treatment, y = percentage, fill = "black"),
    width = 0.15,
    size = 2,
    alpha = 0.7
  ) +
  # Facet each cell type with border
  facet_wrap(~annotated_cluster, scales = "free_y", strip.position = "top", ncol = 3) +
  theme_minimal(base_family = "Calibri") +
  theme(
    strip.text = element_text(face = "bold", size = 16),
    axis.text = element_text(size = 12, face = "bold"),
    axis.text.x = element_blank(),
    axis.title = element_text(size = 14, face = "bold"),
    legend.position = "none"
  ) +
  labs(
    x = NULL,
    y = "Cell Type % (per sample)"
  )

ggsave(t, file = "trial_Oligo_barchart_individual.png", width = 8, height = 8, dpi = 600) #change file name accordingly#

#Count how many cells per condition per cell type > Build contigency table for Chi-squared test#
contingency_df <- cell_composition_by_sample %>%
  group_by(annotated_cluster, Treatment) %>%
  summarise(n = sum(count), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = Treatment, values_from = n, values_fill = 0)

#Chi-squared test across all 3 groups#
fisher_results <- contingency_df %>%
  rowwise() %>%
  mutate(
    p_value = chisq.test(c_across(where(is.numeric)))$p.value
  ) %>%
  ungroup() %>%
  mutate(
    adj_p = p.adjust(p_value, method = "BH")  # Benjamini-Hochberg adjustment
  ) %>%
  select(annotated_cluster, p_value, adj_p)

#View results#
print(fisher_results, n = 8)

#Save to CSV#
write.csv(fisher_results, file = "Stats_Oligo_cell_chisq.csv", row.names = FALSE) #change file name accordingly#

##OPTIONAL: WILCOXON TEST - DID NOT WORK

# Initialize an empty list to store results
#results_list <- list()

# Get unique cell types
#celltypes <- unique(cell_composition_by_sample$subtype)

# Loop over each cell type and run pairwise Wilcoxon tests
#for (ct in celltypes) {
#  df_sub <- cell_composition_by_sample %>% filter(subtype == ct)

  # Skip if there's only one treatment group present
  #if (length(unique(df_sub$Treatment)) < 2) next

  #test <- pairwise.wilcox.test(
  #  x = df_sub$percentage,
  #  g = df_sub$Treatment,
  #  p.adjust.method = "fdr"
  #)

  # Convert to tidy format
  #df_pval <- as.data.frame(as.table(test$p.value)) %>%
  #  rename(group1 = Var1, group2 = Var2, p.adj = Freq) %>%
  #  mutate(subtype = ct) %>%
  #  drop_na()

  #results_list[[ct]] <- df_pval
#}

# Combine all results
#pval_table <- bind_rows(results_list) %>%
  #select(subtype, group1, group2, p.adj)
#write.csv(pval_table, "Wilcoxon_pairwise_pvalues_by_subtype.csv", row.names = FALSE)
#Now let's work on the annotation of Oligo lineage subtypes


##STAGE 3: DIFFERENTIAL ANALYSIS##
#General DGE analysis
# miR-219/miR-339 vs Neg miR
DEG_miR219_vs_NegmiR <- FindMarkers(Oligo, ident.1 = "miR-219/miR-338", ident.2 = "Neg miR", group.by = "Treatment")
write.csv(DEG_miR219_vs_NegmiR, file = "OL_sheet1.csv")
create_volcano_plot(DEG_miR219_vs_NegmiR, "miR-219/miR-338 vs Neg miR")
ggsave(file = "Oligo_miRvsnegmiR_fontupdated.png",plot = last_plot(), width = 6, height = 6)
# miR-219/miR-339 vs Sham
DEG_miR219_vs_Untreated <- FindMarkers(Oligo, ident.1 = "miR-219/miR-338", ident.2 = "Untreated", group.by = "Treatment")
write.csv(DEG_miR219_vs_Untreated , file = "OL_sheet2.csv")
create_volcano_plot(DEG_miR219_vs_Untreated, "miR-219/miR-339 vs Untreated")
ggsave(file = "Oligo_miR219_vs_Untreated_fontupdated.png",plot = last_plot(), width = 6, height = 6)
# miR-219/miR-339 vs Control
#DEG_miR219_vs_Sham <- FindMarkers(Oligo, ident.1 = "miR-219/miR-338", ident.2 = "Sham", group.by = "Treatment")
#write.csv(DEG_miR219_vs_Sham , file = "Oligo_sheet3.csv")
#create_volcano_plot(DEG_miR219_vs_Sham, "miR-219/miR-339 vs Sham")
#ggsave(file = "miRvsSham_fontupdated.png",plot = last_plot(), width = 6, height = 6)
# Neg miR vs Sham
#DEG_NegmiR_vs_Sham <- FindMarkers(Oligo, ident.1 = "Neg miR", ident.2 = "Sham", group.by = "Treatment")
#write.csv(DEG_NegmiR_vs_Sham , file = "Oligo_sheet5.csv")
#create_volcano_plot(DEG_NegmiR_vs_Sham, "Neg miR vs Sham")
#ggsave(file = "Negvssham.png",plot = last_plot(), width = 6, height = 6)
# Neg miR vs Control
DEG_NegmiR_vs_Untreated <- FindMarkers(Oligodendrocyte_precursor_cells, ident.1 = "Neg miR", ident.2 = "Untreated", group.by = "Treatment")
write.csv(DEG_NegmiR_vs_Untreated , file = "Oligo_sheet4.csv")
create_volcano_plot(DEG_NegmiR_vs_Control, "Neg miR vs Control")
ggsave(file = "Oligo_Negvscontrol.png",plot = last_plot(), width = 6, height = 6)
# Sham vs Control
#DEG_Sham_vs_Control <- FindMarkers(Oligo, ident.1 = "Sham", ident.2 = "Untreated", group.by = "Treatment")
#write.csv(DEG_Sham_vs_Control , file = "Oligo_sheet6.csv")
#create_volcano_plot(DEG_Sham_vs_Control, "Sham vs Control")
#ggsave(file = "Shamvscontrol.png",plot = last_plot(), width = 6, height = 6)

top_markers <- markers %>% group_by(cluster) %>% top_n(n = 3, wt = avg_log2FC)
marker_genes <- unique(markers)
#Heatmap showing gene expression of each cell type depending on conditions
# Calculate average expression per cluster & condition
avg_expr <- AggregateExpression(Oligodendrocyte_precursor_cells, features = Top50_KO$X, group.by = "Treatment")$RNA

# Convert to matrix
expr_matrix <- as.matrix(avg_expr)
write.csv(expr_matrix, file = "CandidateKO_RawExpression.csv")
# Scale expression for visualization
expr_matrix <- t(scale(t(expr_matrix)))  # Scale across genes
# Extract conditions from metadata
metadata <- Oligo@meta.data
condition_df <- metadata %>%
  select(annotated_cluster, Treatment) %>%
  distinct()  # Ensure uniqueness

# Create annotation dataframe
annotation_col <- data.frame(Condition = condition_df$Treatment)

# Ensure annotation matches the heatmap column names
print(rownames(annotation_col))  # Should match colnames(expr_matrix)
print(colnames(expr_matrix))  # Check if they match

a<-pheatmap(expr_matrix, 
         cluster_rows = FALSE, cluster_cols = FALSE,
         scale = "none",
         show_rownames = TRUE, show_colnames = TRUE, angle_col = 315,cellheight =12, cellwidth= 36,
         color = colorRampPalette(c("blue", "white", "red"))(100))
ggsave(a, file = "HeatmapKO_candidate.png", width = 5, height = 10, dpi = 600)

# More specific expression analysis
Myelin_genes <- c("Omg","Id2", "Sox10","Tuba1b","Uchl1","Cox5a","Mbp","Mapt","Mag","Cnp","Mog", "Klk6", "Mal", "Mobp", "Myrf")
Target_genes <- c("Foxj3","Etv5","Lingo1","Nfia","Pbx1", "Nfib","Pard3","Sox6", "Pdgfra")
Oligo_maturation <- c("Myrf","Apod","Pmp22","Gsn","Plp1")
Migration <- c("Nova2","Cd9","Cxcr2","Ilk")
Apoptosis <- c("Kras","Aifm1","Casp3","Bax")

mechano_genes <- c(
  "Itgb1", "Itga5", "Itgav",          # Integrins
  "Vcl", "Tln1", "Pxn",         # Focal adhesion/cytoskeleton
  "Actb",                          # Cytoskeleton/nucleus
  "Yap1", "Wwtr1", "Lats1", "Lats2",           # YAP/TAZ-Hippo pathway                 # YAP/TAZ targets
  "Piezo1", "Piezo2", # Ion channels
  "Fn1", "Tnc", "Col1a1", "Col3a1", "Col4a1"    # ECM-related
)
Idents(Oligo)<-"Treatment"
DoHeatmap(
  object = Oligo,
  features = mechano_genes,
  group.by = "Treatment"
) +
  ggtitle("Mechanosensing & Mechanotransduction Genes by Treatment")


Oligodendrocyte_precursor_cells$Treatment_numeric <- factor(Oligodendrocyte_precursor_cells$Treatment, levels = c("Untreated", "Neg miR", "miR-219/miR-338"), labels=c("U","N","M"))
t <- VlnPlot(Oligodendrocyte_precursor_cells, features = Target_genes, group.by = "Treatment_numeric", cols = c("gray80", "blue", "red"), pt.size = 0, ncol = 4) & xlab(NULL)
ggsave("Oligo_TargetExpression.png", plot = t, width = 8, height = 4, dpi = 600)