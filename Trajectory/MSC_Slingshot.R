# MSC_Slingshot.R
#      
#     Input:
#       Annotated MSC subset seurat object
#     Output: 
#         Plots
#         Exported tables
#           slingshot_pseudotimescores.csv -- pseudotime scores from slingshot
#         Seurat Objects
#
#

### VERSION CONTROL
###
### DATE   INITIAL   VERSION   COMMENT
### ============================================================================
### 9/30   WL       v0     Initial script

library(slingshot)
library(Seurat)
library(ggplot2)

# Set Working Directory
dirOut <- '/mnt/isilon/cscb/Projects/HubMAP/MultiomePaper/Fig2_MesenchymalCells/Wayne_monocle/'
setwd(dirOut)
set.seed(2025)

# Load object and parameters
resolution_general <- 0.4
pal <- c(RColorBrewer::brewer.pal(9, "Set1"), RColorBrewer::brewer.pal(8, "Set2"))
MSC <- readRDS('/mnt/isilon/cscb/Projects/HubMAP/MultiomePaper/Fig2_MesenchymalCells/Version9/MSCs_Final.RDS')
DefaultAssay(MSC) <- "RNA"
Idents(MSC) <- "anno_cells"

# cluster MSC cells on RNA with Seurat
MSC <- FindVariableFeatures(MSC, assay = "RNA")
MSC <- FindNeighbors(MSC, dims = 1:30,
                     reduction = 'integratedRNA.rpca', 
                     graph.name = c("findNeighborsNN.MSC","findNeighborsSNN.MSC"))
MSC <- FindClusters(MSC, resolution = resolution_general, 
                    algorithm = 3,
                    graph.name = "findNeighborsSNN.MSC",
                    cluster.name = 'idents_RNA_msc')
MSC <- RunUMAP(MSC,reduction="integratedRNA.rpca",reduction.name="MSC_rnaUMAP", dims=1:30)
# plt <- DimPlot(MSC, reduction="MSC_rnaUMAP", group.by="anno_cells") + ggtitle("MSC RNA UMAP")
# ggsave(plot=plt,filename="Figures/Dimplot_MSCrnaUmap.pdf",device="pdf", width = 7, height = 4)

embeddings <- MSC@reductions$MSC_rnaUMAP@cell.embeddings
clustering <- MSC$idents_RNA_msc
counts <- MSC@assays$RNA$counts[!is.na(MSC@assays$RNA@meta.data$var.features), ]

# cluster with WNN
MSC <- FindMultiModalNeighbors(MSC,
                               reduction.list = list('integratedRNA.rpca','integrated_PEAKS'), 
                               dims.list = list(1:30,2:30),
                               k.nn = 20, 
                               verbose = TRUE,
                               knn.graph.name = 'wknn_msc',
                               snn.graph.name = 'wsnn_msc',
                               weighted.nn.name = 'weighted_msc.nn',
                               modality.weight.name = 'modalityWeightMSC')
MSC <- FindClusters(MSC, 
                    graph.name = "wknn_msc", 
                    resolution = resolution_general,
                    algorithm = 3, 
                    verbose = TRUE,
                    cluster.name = "idents_wnn_msc")

embeddings <- MSC@reductions$MSCwnn.umap@cell.embeddings
clustering <- MSC$idents_wnn_msc


# Slingshot lineage identification
lineages <- as.SlingshotDataSet(getLineages(data = embeddings, 
                                            clusterLabels = clustering,
                                            start.clus = "5",
                                            end.clus = c("3", "4")))

# plot lineages
par(mfrow = c(1, 2))
plot(embeddings[, 1:2], col = pal[clustering], cex = 0.5, pch = 16)
for (i in levels(clustering)) {
  text(mean(embeddings[clustering == i, 1]), mean(embeddings[clustering == i, 2]), labels = i, font = 2)
}
plot(embeddings[, 1:2], col = pal[clustering], cex = 0.5, pch = 16)
lines(lineages, lwd = 3, col = "black")

curves <- as.SlingshotDataSet(getCurves(lineages, approx_points = 300, thresh = 0.01, stretch = 0.1, allow.breaks = FALSE, shrink = 0.99))
plot.new()
par(mfrow = c(1, 1))
plot(embeddings, col = pal[clustering], asp = 1, pch = 16)
lines(curves, lwd = 3, col = "black")

# store pseudotime scores by lineage
pseudotime <- slingPseudotime(curves)
write.csv(pseudotime, file = "slingshot_pseudotimescores.csv", row.names = T)
pseudotime <- read.csv("slingshot_pseudotimescores.csv")
