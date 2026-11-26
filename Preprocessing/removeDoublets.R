library(Signac)
library(Seurat)
library(data.table)
library(magrittr)
library(EnsDb.Hsapiens.v86)
library(BSgenome.Hsapiens.UCSC.hg38)
library(ggplot2)
library(patchwork)
library(harmony)
library(edgeR)
library(DoubletFinder)

## pool and remove doublets ####
dir0 = '/mnt/isilon/tan_lab/lamw2'

sample_names = c("H17", "H30", "H51_2", "H52_2", "H63", "H64", "H66", "H68", "H69", "H70", "H72", "H73", "H74")

for (i in 1:length(sample_names)){
  
  seu_file = paste0(dir0, '/SeuratObjects/', sample_names[i], '_filtered_wReductions.rds')
  seurat.obj = readRDS(seu_file)
  # DefaultAssay(seurat.obj) <- 'RNA'
  
  # seurat.obj <- NormalizeData(seurat.obj) %>% 
  #   FindVariableFeatures() %>%
  #   ScaleData() %>% 
  #   RunPCA(npcs = 30, verbose = F) %>% 
  #   RunUMAP(dims = 1:30, verbose = F)
  # seurat.obj <- FindNeighbors(seurat.obj, dims = 1:30)
  # seurat.obj <- FindClusters(seurat.obj, resolution = 0.5)
  
  expt.rate = 0.025 ## expect rate of doublets, you can change this
  
  
  ## remove doublets
  ## pK Identification (no ground-truth) ##
  sweep.res <- paramSweep(seurat.obj, PCs = 1:10, sct = FALSE)
  sweep.stats <- summarizeSweep(sweep.res, GT = FALSE)
  bcmvn <- find.pK(sweep.stats)
  
  ## Homotypic Doublet Proportion Estimate ##
  annotations = seurat.obj$seurat_clusters
  homotypic.prop <- modelHomotypic(annotations)           ## ex: annotations <- seu_kidney@meta.data$ClusteringResults
  nExp_poi <- round(expt.rate*nrow(seurat.obj@meta.data))  ## Assuming 2.5% doublet formation rate - since we had filtered out many cells already
  nExp_poi.adj <- round(nExp_poi*(1-homotypic.prop))
  
  ## Run DoubletFinder with varying classification stringencies ##
  seurat.obj <- doubletFinder(seurat.obj, PCs = 1:10, pN = 0.25, pK = 0.09, 
                              nExp = nExp_poi, reuse.pANN = FALSE, sct = FALSE)
  seurat.obj <- doubletFinder(seurat.obj, PCs = 1:10, pN = 0.25, pK = 0.09, 
                              nExp = nExp_poi.adj, reuse.pANN = paste0("pANN_0.25_0.09_", nExp_poi), 
                              sct = FALSE)
  doublet_var = paste0('DF.classifications_0.25_0.09_', nExp_poi.adj)
  seurat.obj[['Doublet_Singlet']] = seurat.obj[[doublet_var]]
  
  p1 <- DimPlot(seurat.obj, group.by = 'Doublet_Singlet')
  
  image_name <- paste0("Figures/", sample_names[i], "_DoubletFinder.pdf")
  pdf(image_name, width=8, height = 6)
  print(p1)
  dev.off()
  
  seurat.obj = subset(seurat.obj, Doublet_Singlet == 'Singlet')
  
  saveRDS(seurat.obj, file = paste0('SeuratObjects/', sample_names[i],
                                    '_doubletsRemoved.rds'))
}