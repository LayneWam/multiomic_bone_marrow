# MSC_Monocle3_v3_ATAC
#      
#     Input:
#       Annotated MSC subset seurat object
#     Output: 
#         Plots
#           Dimplot_MSC{rna/peaks/wnn}UMAP -- DimPlot of MSC{RNA/Peaks/Wnn}_UMAP
#           MSC_{rna/Peaks/Wnn}_clusters -- Monocle clusters on MSC{RNA/Peaks/Wnn}_UMAP
#           MSC_pseudotime_{rna/peaks/wnn} -- calculated Monocle trajectory on MSC{RNA/Peaks/Wnn}_UMAP
#           MSC_trajectory_wnn.pdf -- monocle calculated trajectory of WNN graph
#           modules_monocle_adipo_osteo.pdf -- modules of tDEGs of APOD+ point
#           modules_monocle_adipo1_adipo3.pdf -- modules of tDEGs of Adipo1-Adipo3 transitions
#         Tables
#           pseudotime_genes_adipo_osteo.csv -- tDEGs of APOD+ point
#           pseudotime_genes_adipo1_adipo3.csv -- tDEGs of Adipo 1-Adipo 3 transition
#         Objects
#           MSC_Final_v9_Monocle.RDS -- MSC Seurat object with Monocle pseudotime scores WNN graph
#           monocle_obj.RDS -- converted monocle object from Seurat
#           adipo_osteo_monocle_obj.RDS -- subsetted monocle object of APOD+, THY1+, and Osteo-MSC
# 
#
#

### VERSION CONTROL
###
### DATE   INITIAL   VERSION   COMMENT
### ============================================================================
### 6/27/25   MPD       v0     Initial script
### 7/14/25   MPD       v1     Updated based on Signac tutorial 
###                             https://stuartlab.org/signac/articles/monocle
### 9/21/25   WL        v3     Extended to integrated RNA and find tDEGs

library(Signac)
library(Seurat)
library(SeuratWrappers)
library(monocle3)
library(Matrix)
library(ggplot2)
library(patchwork)
library(dplyr)


# Set Working Directory
dirOut <- '/mnt/isilon/cscb/Projects/HubMAP/MultiomePaper/Fig2_MesenchymalCells/Wayne_monocle/'
setwd(dirOut)

# Load object and set parameters
MSC <- readRDS('/mnt/isilon/cscb/Projects/HubMAP/MultiomePaper/Fig2_MesenchymalCells/Version9/MSCs_Final.RDS')
DefaultAssay(MSC) <- "RNA"
Idents(MSC) <- "anno_cells"
# recalculate var features for MSC subset
MSC <- FindVariableFeatures(MSC)
resolution_general <- 0.4
 
print("======================================================")
print("             Cluster on Integrated RNA Data           ")
print("======================================================")
DefaultAssay(MSC) <- "RNA"
Idents(MSC) <- "anno_cells"

# cluster MSC cells on RNA with Seurat
MSC <- FindNeighbors(MSC, dims = 1:30,
                     reduction = 'integratedRNA.rpca', 
                     graph.name = c("findNeighborsNN.MSC","findNeighborsSNN.MSC"))
MSC <- FindClusters(MSC, resolution = resolution_general, 
                    algorithm = 3,
                    graph.name = "findNeighborsSNN.MSC",
                    cluster.name = 'idents_RNA_msc')
MSC <- RunUMAP(MSC,reduction="integratedRNA.rpca",reduction.name="MSC_rnaUMAP", dims=1:30)
plt <- DimPlot(MSC, reduction="MSC_rnaUMAP", group.by="anno_cells") + ggtitle("MSC RNA UMAP")
# DimPlot(MSC,reduction = "MSC_rnaUMAP", group.by = "idents_RNA_msc")
ggsave(plot=plt, filename="Figures/Dimplot_MSCrnaUmap.pdf", device="pdf", width = 7, height = 4)

msc.cds <- as.cell_data_set(MSC, reductions = "MSC_rnaUMAP")
# check clusters in cds
# clusters(msc.cds)
# check reductions in cds
# reducedDimNames(msc.cds)
# rename MSC_rnaUMAP reduction to UMAP for monocle
reducedDim(msc.cds, "UMAP") <- reducedDim(msc.cds, "MSC_RNAUMAP")
msc.cds <- cluster_cells(cds=msc.cds,reduction_method = "UMAP")
msc.cds@clusters$UMAP$clusters <- MSC$idents_RNA_msc
plt <- plot_cells(msc.cds, color_cells_by = "cluster")
ggsave(plot = plt, filename = "Figures/MSC_RNA_clusters.pdf", device="pdf", width = 7, height = 4)

# increasing ncenters increases complexity
# 2500 osteoblast, adipo 3, thy1+ most mature
# 3500 adipo 3 most mature
n <- 3000
msc.cds <- learn_graph(cds = msc.cds, 
                       use_partition = F, 
                       close_loop = F,
                       learn_graph_control = list(ncenter=n,
                                                  minimal_branch_len = 50,
                                                  prune_graph = T))

# Get cell ids for Fibro-MSCs
Idents(MSC) <- "anno_cells"
levels.Fibro <- as.character(Idents(MSC))
levels.Fibro <- levels.Fibro == "Fibro-MSC"
cell.names <- names(Idents(MSC))
cell.names <- cell.names[levels.Fibro]

# Order Cells
msc.cds <- order_cells(msc.cds,reduction_method = "UMAP", root_cells = cell.names)

# Plot trajectory
plt <- plot_cells(
  cds= msc.cds,
  color_cells_by = "pseudotime",
  show_trajectory_graph = TRUE
) + ggtitle(n)
ggsave(plot = plt,filename = "Figures/MSC_pseudotime_rna.pdf",device="pdf",width = 7, height = 4)

MSC <- AddMetaData(
  object=MSC,
  metadata=msc.cds@principal_graph_aux@listData$UMAP$pseudotime,
  col.name = "MonocleRNA"
)

# plt <- FeaturePlot(MSC, features=c('MonoclePeaks','CytoTRACE_score'),reduction = "MSCwnn.umap") +
#   CoordFixed()
# ggsave(plot=plt,filename="Figures/PseudotimeScores_WnnUmap.pdf",device="pdf")


print("========================================================")
print("             Cluster on Integrated Peaks Data           ")
print("========================================================")
DefaultAssay(MSC) <- "peaks"
Idents(MSC) <- "anno_cells"

# cluster cells on Peaks with Seurat
MSC <- FindNeighbors(object=MSC,reduction = "integrated_PEAKS",dims=2:30,
                     graph.name=c("graphNNATAC_msc","graphSNNATAC_msc"))
MSC <- FindClusters(object=MSC,verbose=TRUE,
                    algorithm = 3, #3 = SLM algorithm;
                    resolution = resolution_general,
                    graph.name= "graphSNNATAC_msc",
                    cluster.name = "idents_ATAC_msc")
MSC <- RunUMAP(MSC,reduction="integrated_PEAKS",reduction.name="MSC_PeaksUMAP", dims=2:30)
plt <- DimPlot(MSC,reduction="MSC_PeaksUMAP",group.by="anno_cells") + ggtitle("MSC Peaks UMAP")
ggsave(plot=plt,filename="Figures/Dimplot_MSCPeaksUmap.pdf",device="pdf", width = 7, height = 4)

msc.cds <- as.cell_data_set(MSC, reductions = "MSC_PeaksUMAP")
# check reductions in cds
reducedDimNames(msc.cds)
# rename MSC_PeaksUMAP reduction to UMAP for monocle
reducedDim(msc.cds, "UMAP") <- reducedDim(msc.cds, "MSC_PEAKSUMAP")
msc.cds <- cluster_cells(cds=msc.cds,reduction_method = "UMAP")
# replace monocle clusters with Seurat clusters
msc.cds@clusters$UMAP$clusters <- MSC$idents_ATAC_msc
plt <- plot_cells(msc.cds, color_cells_by = "cluster")
ggsave(plot = plt,filename = "Figures/MSC_Peaks_clusters.pdf",device="pdf", width = 7, height = 4)
msc.cds <- learn_graph(cds = msc.cds, use_partition = TRUE)

# Get cell ids for Fibro-MSCs
# Idents(MSC) <- "anno_cells"
# levels.Fibro <- as.character(Idents(MSC))
# levels.Fibro <- levels.Fibro == "Fibro-MSC"
# cell.names <- names(Idents(MSC))
# cell.names <- cell.names[levels.Fibro]

# Order Cells
msc.cds <- order_cells(msc.cds,reduction_method = "UMAP", root_cells = cell.names)

# Plot trajectory
plt <- plot_cells(
  cds= msc.cds,
  color_cells_by = "pseudotime",
  show_trajectory_graph = TRUE
)
ggsave(plot = plt,filename = "Figures/MSC_pseudotime_peaks.pdf",device="pdf", width = 7, height = 4)

MSC <- AddMetaData(
  object=MSC,
  metadata=msc.cds@principal_graph_aux@listData$UMAP$pseudotime,
  col.name = "MonoclePeaks"
)

# plt <- FeaturePlot(MSC, features=c('MonoclePeaks','CytoTRACE_score'),reduction = "MSCwnn.umap") +
#   CoordFixed()
# ggsave(plot=plt,filename="Figures/PseudotimeScores_WnnUmap.pdf",device="pdf")

print("======================================================")
print("             Cluster on Integrated WNN Data           ")
print("======================================================")

DefaultAssay(MSC) <- "RNA"
Idents(MSC) <- "anno_cell"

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
# plt <- DimPlot(MSC,reduction="MSCwnn.umap", group.by="anno_cells") + ggtitle("MSC WNN UMAP")
# ggsave(plot=plt,filename="Figures/Dimplot_MSCwnnUmap.pdf",device="pdf", width = 7, height = 4)

msc.cds <- as.cell_data_set(MSC)
# preprocess for later functions (add size factors, gene names, and PCA)
# msc.cds <- estimate_size_factors(msc.cds)
all_genes <- rownames(MSC[["RNA"]])
msc.cds@rowRanges@elementMetadata@listData[["gene_short_name"]] <- all_genes
### need to preprocess MSC, existing PCA was done on entire dataset, different variable genes and gene loadings
msc.cds <- preprocess_cds(msc.cds, 
                          method = "PCA", 
                          num_dim = 50,
                          use_genes = all_genes[!is.na(MSC@assays[["RNA"]]@meta.data[["var.features"]])],
                          scaling = T,
                          norm_method = "log")
### contains reduce_dim_aux PCA, int_colData PCA cell and gene loadings, no clusters
# msc.cds@clusters@listData[["PCA"]][["clusters"]] <- MSC$seurat_clusters
# msc.cds@clusters@listData[["PCA"]][["partitions"]] <- as.factor(setNames(c(rep(1, length(msc.cds@colData@rownames))), msc.cds@colData@rownames))
# msc.cds@int_colData@listData[["reducedDims"]]@listData[["PCA"]] <- MSC@reductions$pca@cell.embeddings


# check reductions in cds
# reducedDimNames(msc.cds)
# rename MSCwnn.umap reduction to UMAP for monocle
reducedDim(msc.cds, "UMAP") <- reducedDim(msc.cds, "MSCWNN.UMAP")
msc.cds <- cluster_cells(cds=msc.cds,reduction_method = "UMAP")
msc.cds@clusters$UMAP$clusters <- MSC$idents_wnn_msc
# plt <- plot_cells(msc.cds, color_cells_by = "cluster")
# ggsave(plot = plt,filename = "Figures/MSC_Wnn_clusters.pdf",device="pdf", width = 7, height = 4)

n <- 3000
msc.cds <- learn_graph(cds = msc.cds, 
                       use_partition = F, 
                       close_loop = T,
                       learn_graph_control = list(ncenter=n,
                                                  minimal_branch_len = 50,
                                                  prune_graph = T))

# Get cell ids for Fibro-MSCs
Idents(MSC) <- "anno_cells"
levels.Fibro <- as.character(Idents(MSC))
levels.Fibro <- levels.Fibro == "Fibro-MSC"
cell.names <- names(Idents(MSC))
cell.names <- cell.names[levels.Fibro]

# Order Cells
msc.cds <- order_cells(msc.cds,reduction_method = "UMAP",root_cells = cell.names)

# Plot trajectory
# plt <- plot_cells(
#   cds= msc.cds,
#   color_cells_by = "pseudotime",
#   show_trajectory_graph = T
# )
# ggsave(plot = plt,filename = "Figures/MSC_pseudotime_wnn.pdf",device="pdf", width = 7, height = 4)

MSC <- AddMetaData(
  object=MSC,
  metadata=msc.cds@principal_graph_aux@listData$UMAP$pseudotime,
  col.name = "MonocleWNN"
)
saveRDS(MSC,"MSC_Final_v9_Monocle.RDS")

saveRDS(msc.cds, file = "monocle_obj.RDS")
msc.cds <- readRDS("monocle_obj.RDS")

print("=============================================================")
print("             Find trajectory DEGs for split points           ")
print("=============================================================")
# subset monocle object to include only split point
cds_subset <- msc.cds[,colData(msc.cds)$anno_cell %in% c("APOD+ MSC", "THY1+-MSC", "Osteo-MSC")]
saveRDS(cds_subset, file = 'adipo_osteo_monocle_obj.RDS')
cds_subset <- readRDS('adipo_osteo_monocle_obj.RDS')

# calculate Moran's I, requires PCA
subset_pr_test_res <- graph_test(cds_subset, neighbor_graph="principal_graph", cores=1)
pr_deg_ids <- row.names(subset(subset_pr_test_res, q_value < 0.05))
# calculate gene modules, requires reduce_dim_aux PCA
gene_module_df <- find_gene_modules(cds_subset[pr_deg_ids,], resolution=0.001)

agg_mat <- aggregate_gene_expression(cds_subset, gene_module_df)
module_dendro <- hclust(dist(agg_mat))
gene_module_df$module <- factor(gene_module_df$module, 
                                levels = row.names(agg_mat)[module_dendro$order])

plt <- plot_cells(cds_subset,
           genes=gene_module_df,
           label_cell_groups=FALSE,
           show_trajectory_graph=FALSE,
           cell_size = 1)
ggsave(plot = plt,filename = "Figures/modules_monocle_adipo_osteo.pdf",device="pdf", width = 7, height = 4)

plot_genes_in_pseudotime(cds_subset["COL1A2",], 
                         color_cells_by = "anno_cells", 
                         vertical_jitter = T,
                         cell_size = 1)

sig_genes <- subset_pr_test_res[rownames(subset_pr_test_res) %in% pr_deg_ids, ] %>% arrange(q_value)
write.csv(sig_genes, file = "pseudotime_genes_adipo_osteo.csv")
sig_genes <- read.csv("pseudotime_genes_adipo_osteo.csv", row.names = "X")
