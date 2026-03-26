# This module is only applicable for the whole seurat object/ yet tested on the subtypes# #nolint
# Install remotes (if not already)
install.packages("remotes")
library(remotes)
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install("ComplexHeatmap")
install.packages("CellChat")

# Install CellChat from GitHub
remotes::install_github("sqjin/CellChat")

install.packages("patchwork", repos = "https://cran.rstudio.com")
library(CellChat)
library(patchwork)
library(ggplot2)

Idents(seurat) <- "annotated_cluster"
w4 <- subset(seurat, seurat$Condition == "4 weeks")
w8 <- subset(seurat, seurat$Condition == "8 weeks")
# Make sure the default assay is correctly set
DefaultAssay(seurat) <- "RNA"

library(Seurat)
library(CellChat)

# 1) Make sure you're using a non-integrated assay
DefaultAssay(seurat) <- "RNA"   # or "SCT" if that's what you want

# 2) Extract the normalized expression (genes x cells) from the *layer*
data.input <- GetAssayData(seurat, assay = "RNA", layer = "data")

# (optional but often helpful) force sparse matrix
data.input <- as(data.input, "dgCMatrix")

# 3) Use Seurat metadata for grouping
meta <- seurat@meta.data

# 4) Create CellChat object
cellchat <- createCellChat(object = data.input, meta = meta, group.by = "annotated_cluster")


# Ensure normalized data exists (e.g., after NormalizeData step)
# Create CellChat object using the Seurat object 
cellchat <- createCellChat(seurat, group.by = "annotated_cluster")  # "data" is usually normalized

# Create a CellChat object from a Seurat object (assuming normalized data exists)
cellchat<- createCellChat(miR, group.by = "annot_full") # adjust your group name
#cellchat_neg <- createCellChat(object = miR, group.by = "annot_full") # adjust your group name
#cellchat_mir <- createCellChat(object = miR, group.by = "annot_full") # adjust your group name

# Assuming your Seurat object is named 'seurat_object'
# Extract the normalized data as a standard matrix
expression_matrix <- as.matrix(miR@assays$RNA@data)
gene_names <- attr(miR@assays$RNA@counts, "Dimnames")[[1]]
rownames(expression_matrix) <- gene_names

# Now, create the CellChat object
# Replace 'cell_group_information' with your actual cell group metadata
cellchat <- createCellChat(expression_matrix,
  meta = seurat@meta.data,
  group.by = "annot_full" # Or whatever column in meta.data defines your cell groups
)

# Set the database (human or mouse)
CellChatDB <- CellChatDB.human
cellchat@DB <- CellChatDB
cellchat <- subsetData(cellchat)                # subset signaling genes
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- computeCommunProb(cellchat)
cellchat <- filterCommunication(cellchat, min.cells = 10)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)

png("Untreated.png", width = 6, height = 6, units = "in", res = 600)
netVisual_circle(
  cellchat@net$count,
  vertex.weight = as.numeric(table(cellchat@idents)),
  weight.scale = TRUE,
  label.edge = FALSE,
  vertex.label.cex = 1.0
)
dev.off()

png("Compared_num_interactions_celltalk.png", width = 5, height = 5, units = "in", res = 600)
compareInteractions(cellchat, show.legend = FALSE, group = c(1, 2, 3))
dev.off()

rankNet(cellchat_merged, mode = "comparison", stacked = TRUE)
names(cellchat_list)

# Get group identities
group_levels <- levels(cellchat@idents)

# Count cells per group and coerce to numeric vector in correct order
vertex_weights <- sapply(group_levels, function(x) sum(cellchat@idents == x))

# Now plot
png("OL_neg.png", width = 6, height = 6, units = "in", res = 600)
netVisual_circle(
  cellchat@net$count,
  sources.use = c("Oligodendrocytes","Oligodendrocyte precursor cells"),
  targets.use = NULL,
  vertex.weight = as.numeric(table(cellchat@idents)),
  weight.scale = TRUE,
  label.edge = FALSE,
  vertex.label.cex = 1.0
)
dev.off()



group_sizes <- sapply(cellchat_list, function(x) nrow(subsetCommunication(x)))
strengths <- sapply(cellchat_list, function(x) sum(x@net$weight))

interaction_stats <- data.frame(
  Group = names(cellchat_list),
  NumInteractions = group_sizes,
  TotalStrength = strengths
)

write.csv(interaction_stats, "cellchat_group_stats.csv", row.names = FALSE)

df_comm <- subsetCommunication(cellchat)  # e.g., cellchat_ctrl, cellchat_merged, etc.
write.csv(df_comm, "cellchat_communications_neg.csv", row.names = FALSE)


BiocManager::install("fgsea")
library(fgsea)

prog <- subset(seurat, subset = annotated_cluster == "Progenitor")

Idents(prog) <- prog$Condition
unique(prog$Condition)

DefaultAssay(prog) <- "RNA"   # or "SCT" if that's what you want

# 2) Extract the normalized expression (genes x cells) from the *layer*
data.input <- GetAssayData(prog, assay = "RNA", layer = "data")
data.input <- as(data.input, "dgCMatrix") 

meta <- prog@meta.data

# 4) Create CellChat object
data.input@meta <- meta

de <- FindMarkers(data.input, ident.1 = "4 weeks", ident.2 = "8 weeks", logfc.threshold = 0)

ranks <- de$avg_log2FC
names(ranks) <- rownames(de)
ranks <- sort(ranks, decreasing = TRUE)

# pathways must be a list: pathway_name -> gene vector
fg <- fgsea(pathways = pathways, stats = ranks, nperm = 5000)
fg[order(fg$padj), c("pathway","NES","padj")]
