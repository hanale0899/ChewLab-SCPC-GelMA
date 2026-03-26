#Checking the marker expression across UMAP
#Remember to check the object name before run (Can use Ctrl+F for fast replacement)
genes <- list(
 OPC = c("Lhfpl3", "Ptprz1", "Cspg5", "Xylt1", "Tnr", "Vcan", "Serpine2", "Dscam", "Kcnip3", 
          "Adarb2", "Nxph1", "Mmp16", "Kcnd2", "Gm3764", "Nrxn1", "Slc35f1", "Csmd1", "Pdgfra", 
          "Ntm", "Sgcd"),
  
  COP = c("Frmd4a", "Tnr", "Fyn", "Opcml", "Tmem108", "Ust", "Ptprj", "9530059O14Rik", "Tcf7l2", 
          "4430402I18Rik", "Sox6", "Tns3", "Cdk14", "Tmem163", "Plcb1", "Dock4", "Gm13052", "Itpr2", 
          "Arhgap24", "Sema5a"),
  
  NFOL = c("Synpr", "Man1a", "Kirrel3", "Prom1", "Gm5087", "Plekha1", "Prickle1", "Fbn2", "Ablim2", 
           "Tmem163", "Tmem2", "Dgat2", "Pcdh7", "Opalin", "Nckap5", "Bmp1", "Chsy3", "Abr", "Auts2", "Kit"),
  
  MFOL = c("Ptgds", "Prr5l", "Rnf220", "Cd9", "Abca8a", "Plekgh3", "Sec14l5", "Apod", "Opalin", 
           "Adamts2", "Ptn", "Kirrel3", "Thsd1", "Dcd", "Onecut2", "Bcas1", "Cobll1", "Gas7", "Gng11", "Sema6a"),
  
  MOL1 = c("Klk6", "Ctnna2", "Apod", "St3gal4", "Gsn", "Hapln2", "Prr5l", "Slc24a2", "Cntn3", 
           "St6galnac3", "Dgki", "Agmo", "Enpp6", "Fmnl2", "Acaca", "Rnf220", "Sepp1", "Nkain2", 
           "Pcdh9", "Ctnna3"),
  
  MOL2 = c("Dlc1", "Art3", "Mob3b", "Aff3", "Cntn3", "Adgrb3", "Rab37", "Ctnna2", "Klk6", "Tspan9", 
           "C530008M17Rik", "Fntb", "Rapgef5", "Faah", "Hmcn1", "Tenm4", "Fmnl2", "Arntl2", "Golim4", "Cyp27a1"),

  Missing = c("Tcf7l2","Tmem100", "Casr", "Neu4", "Sox6", "Bmp4", "Gpr17", "Tns3", "Mal", "Mog", "Plp1", "Serinc5", "Ctps", "Trf", "Pmp22"),

  JW = c("Egr2", "Klk6", "Anxa5", "Hopx", "Ptgds", "Grm3", "Car2"),
  
  JW2 = c("Egr1", "Fos", "Fosb", "Msmol", "Sqle", "Idil", "B2m", "H2-D1", "Psap", "Anxa5", "Cd63", "Sparc"),
  
  genes1 = c("Neat1", "Qdpr", "Abca8a","Npsr1", "Car2","Grm3", "C030029H02Rik", "Apoe", "Ptgds", "Il33", "Pcolce2", "Ndrg1", "Gatm", "Sept4", "Tubb4a", "Csrp1"),

  genes2 = c("Cntn2","Glul","Hcn2", "Jph4","Apod","Aspa","Sez6l2","Hapln2","Gng11", "Anln","Sepp1", "Serpinb1a", "Slco3a1", "Ttr", "Trf", "Spock3"),

  genes3 = c("Pmp22", "Cd59a","S100b", "Klk6","Hopx", "Cdkn1c","Rab37","Mgst3","Anxa5","Nkx2-9","Lpcat2", "Nid1", "Arc", "Hspa1a","Zfp36","Tob1"),

  genes4 = c("Klf4","Egr2","Btg2", "Dnajb1","Dusp1","Fosb","Ier2", "Hspa1b")
)

#Approach 1: For manual annotation according to Ju Wei - Cell based plot
library(seurat)
library(ggplot2)
library(patchwork)

Idents(MOL) <- "seurat_clusters"

# Loop through each gene set
for (group in names(genes)) {
  
  # Get valid genes for this group
  gene_set <- genes[[group]]
  gene_set <- gene_set[gene_set %in% rownames(MOL)]
  
  if (length(gene_set) == 0) next
  
  # Make feature plots for each gene
  plots <- FeaturePlot(
    MOL, 
    features = gene_set, 
    reduction = "umap", 
    cols = c("gray80","orange", "red"), 
    combine = FALSE, label = TRUE
  )
  
  # Give each panel a title
  plots <- lapply(seq_along(plots), function(i) {
    plots[[i]] + ggtitle(gene_set[i])
  })
  
  # Arrange panels
  combined_plot <- wrap_plots(plots, ncol = 4) + 
    plot_annotation(title = paste0(group, " gene set"))
  
  # Save to file
  ggsave(
    filename = paste0(group, "_MOL_umap.png"), 
    plot = combined_plot, 
    width = 20, height =10, dpi = 600
  )
}

#Approach 2: For manual annotation according to Ju Wei - Cluster based plot

library(Seurat)
library(dplyr)
library(tidyr)
library(ggplot2)
library(viridis)
library(patchwork)  # for combining plots

# Set the identity of the clusters
Idents(MOL) <- "seurat_clusters"
gene_list <- genes$MOL2

# Extract umap coordinates
umap_coords <- as.data.frame(Embeddings(MOL, "umap"))
umap_coords$cell_id <- rownames(umap_coords)
umap_coords$seurat_clusters_clusters <- MOL$seurat_clusters

# Aggregate average expression by cluster
avg_exp <- AverageExpression(MOL, features = gene_list, group.by = "seurat_clusters")$RNA

# Create a list to store plots
plot_list <- list()

for (gene in gene_list) {
  # Map average expression to each cell based on cluster
  umap_coords$avg_expression <- avg_exp[gene, umap_coords$seurat_clusters]
  
  # Create the umap plot
  p <- ggplot(umap_coords, aes(x = umap_1, y = umap_2, color = avg_expression), label = TRUE) +
    geom_point(size = 0.6, alpha = 0.8) +
        scale_color_gradient(low = "gray80", high = "red",
                         name = paste0(gene, " Avg Expr"))+
    theme_minimal() +
    labs(title = gene) +
    theme(
      plot.title = element_text(size = 12, face = "bold", hjust = 0.5),
      axis.title = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      panel.grid = element_blank(),
      legend.position = "right"
    )
  
  plot_list[[gene]] <- p
}

# Combine all plots into a grid
combined_plot <- wrap_plots(plot_list, ncol = 4)  # 3 columns, adjust as needed

# Save the combined figure
ggsave(
  filename = "umap_avg_expression_MOL2_OL_genes_07.png",
  plot = combined_plot,
  width = 20,
  height = 10,
  dpi = 600
)


# After Ju Wei has decided the identity of each cluster, now run manually annotation
# Suppose after reclustering A, you got clusters 0,1,2...
# and you want to map them to subtypes:
OPC_annotation <- c(
  "0" = "OPC",
  "1" = "OPC",
  "2" = "COP"
)

# Assign these annotations
OPC$subtype <- plyr::mapvalues(
  x = as.character(Idents(OPC)),
  from = names(OPC_annotation),
  to   = OPC_annotation
)

# Same for B (example)
OL_annotation <- c(
  "0" = "MOL",
  "1" = "MOL",
  "3" = "MOL",
  "4" = "MOL",
  "6" = "MOL",
  "2" = "NFOL/MFOL",
  "5" = "NFOL/MFOL"
)

OL$subtype <- plyr::mapvalues(
  x = as.character(Idents(OL)),
  from = names(OL_annotation),
  to   = OL_annotation
)

Immature_annotation <- c(
  "0" = "MFOL",
  "1" = "NFOL",
  "2" = "NFOL",
  "3" = "NFOL",
  "4" = "MFOL"
)

# Assign these annotations
Immature$subtype <- plyr::mapvalues(
  x = as.character(Idents(Immature)),
  from = names(Immature_annotation),
  to   = Immature_annotation
)

MOL_annotation <- c(
  "0" = "MOL1",
  "1" = "MOL2",
  "2" = "MOL5",
  "3" = "MOL6",
  "4" = "MOL1"
)

# Assign these annotations
MOL$subtype <- plyr::mapvalues(
  x = as.character(Idents(MOL)),
  from = names(MOL_annotation),
  to   = MOL_annotation
)
# Now project back to original object based on the cell ID
subtype_vector <- rep(NA, ncol(Oligo))
names(subtype_vector) <- colnames(Oligo)

subtype_vector[colnames(OPC)] <- OPC$subtype
subtype_vector[colnames(OL)] <- OL$subtype
subtype_vector[colnames(Immature)] <- Immature$subtype
subtype_vector[colnames(MOL)] <- MOL$subtype
# Add to metadata
Oligo$refined_subtype <- subtype_vector

# Plot on original UMAP
DimPlot(Oligo, group.by = "refined_subtype", reduction = "umap", label = TRUE) +
  ggtitle("Subtype annotation projected on original UMAP")
ggsave(plot=last_plot(), filename ="Oligo_Subtype annotation projected on original UMAP.png", width = 7, height = 6, dpi = 600)
