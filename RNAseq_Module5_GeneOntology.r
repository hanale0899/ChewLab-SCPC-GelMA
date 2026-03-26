#This code was adjusted based on the template from Melbourne University: 
#Source:https://www.melbournebioinformatics.org.au/tutorials/tutorials/seurat-go/seurat-go/
#Last Modified by Hannah Le: 25-Mar-2025
#An intellectual property of Chew Lab

# install Packages
setRepositories(ind=1:3) # needed to automatically install Bioconductor dependencies

if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install("Rsamtools")
install.packages("Signac")
install.packages("cowplot")
install.packages("devtools")
#devtools::install_github('satijalab/seurat-data')#sampledata

BiocManager::install("EnsDb.Hsapiens.v86")
BiocManager::install("biovizBase")
BiocManager::install(c('BSgenome.Hsapiens.UCSC.hg38', 'EnsDb.Hsapiens.v86'), force = TRUE)
BiocManager::install("clusterProfiler")
BiocManager::install("org.Hs.eg.db")
BiocManager::install("enrichplot",force = TRUE)
BiocManager::install("UpSetR")

#Load libraries
# load libraries
library(Seurat)
library(Signac)
library(EnsDb.Mmusculus.v72)
library(ggplot2)
library(cowplot)
library(clusterProfiler)
library(org.Mm.eg.db)
library(enrichplot)
library(dplyr)
library(UpSetR)

Idents(Microglial_cells) <- "Treatment"
marker.genes.treatment <- FindAllMarkers(seurat, only.pos = TRUE, 
                                        min.pct = 0.5, logfc.threshold = 0.5) ##Can switch to Find Conserved Markers##
marker.genes.treatment$gene <- rownames(marker.genes.treatment)

# Convert each gene name to lowercase except for the first letter
# Vectorized conversion of all genes at once

# Ensure you have ENTREZID from previous step
marker.genes.treatment.entrez <- marker.genes.treatment %>%
  left_join(bitr(rownames(marker.genes.treatment),
                 fromType = "SYMBOL",
                 toType   = "ENTREZID",
                 OrgDb    = org.Mm.eg.db),
            by = c("gene" = "SYMBOL"))

# Split by cluster
gene_list_by_cluster <- split(marker.genes.treatment.entrez$ENTREZID, 
                              marker.genes.treatment.entrez$cluster)

go_results <- compareCluster(geneCluster = gene_list_by_cluster, 
                                fun         = "enrichGO", 
                                OrgDb       = org.Mm.eg.db,
                                ont         = "ALL", 
                                pAdjustMethod = "BH",
                                pvalueCutoff  = 0.05,
                                qvalueCutoff  = 0.05,
                                readable      = TRUE)



# Now plot!
dotplot(go_results, showCategory = 20) + 
  ggtitle("GO Enrichment by Cluster") +
  theme(axis.text.y = element_text(size = 16),
        axis.text.x = element_text(size = 16), legend.text = element_text(size = 14))
ggsave(file = "GO_Function.png", plot = last_plot(), width = 20, height = 5, dpi = 600)

# List out terms/functions we are interested in #
keywords <- c(
  "ECM-receptor interaction",

  # Substrate interaction & adhesion
  "cell-matrix adhesion",
  "cell-substrate adhesion",
  "substrate adhesion",
  "substrate-bound cell migration",
  "substrate-dependent cell growth",
  "response to substrate stiffness",
  "regulation of substrate adhesion-dependent cell spreading",

  # Mechanical response
  "mechanotransduction",
  "mechanosensation",
  "response to mechanical stimulus",
  "cellular response to mechanical stimulus",
  "response to shear stress",
  "response to stretch",
  "response to tension",
  "response to compression",
  "response to substrate rigidity",
  "regulation of response to mechanical stimulus",

  # Adhesion & tension sensing structures
  "focal adhesion",
  "integrin binding",
  "regulation of focal adhesion assembly",
  "cell adhesion mediated by integrin",

  # Cytoskeletal dynamics
  "actin cytoskeleton reorganization",
  "cytoskeleton-dependent intracellular transport",
  "stress fiber assembly",
  "Rho protein signal transduction",
  "regulation of cytoskeletal organization",

  # Related signaling
  "Hippo signaling",
  "YAP signaling",
  "PI3K-Akt signaling",
  "MAPK cascade in response to mechanical stimulus"
)

# Your keywords of interest
pattern <- paste(keywords, collapse = "|")

# Filter the result slot of enrichGO output
filtered_go <- go_results@result %>%
  filter(grepl(pattern, Description, ignore.case = TRUE)) %>%
  arrange(p.adjust)

# Replace result in the original enrichResult object
go_results_filtered2 <- go_results
go_results_filtered2@result <- filtered_go
go_results_filtered2@ontology <- go_results@ontology

# Plot as barplot
barplot(go_results_filtered2,
        showCategory = min(10, nrow(filtered_go)),  # Show top hits
        font.size = 16,
        title = "Filtered GO Biological Processes") 

library(ggplot2)
df <- fortify(go_results_filtered, showCategory = min(10, nrow(filtered_go)))

ggplot(df, aes(x = reorder(Description, Count), y = Count)) +
  geom_bar(stat = "identity", fill = "#9083f0") +
  coord_flip() +
  labs(title = "", x = "", y = "Gene Count") +
  theme_minimal(base_size = 16) +
  theme(axis.title.x = element_text(size=14), axis.title.y = element_text(size=14),axis.text.x = element_text(size=20),
   axis.text.y.left = element_text(size=14), panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(), plot.title = element_text(size = 14, face = "bold"))