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

setwd("/mnt/isilon/tan_lab/lamw2/")
## read remove doublets ####
dir0 = '/mnt/isilon/tan_lab/lamw2/output/'
samples = dir(dir0)
seurat_list = list()
#to subset 50 cells from total, not 50 cells per cluster, which is the current ident
#Idents(seu0) <- seu0$sample 

for(sample0 in samples) {
  seu_file = paste0('SeuratObjects/', sample0, '_doubletsRemoved.rds')
  seu0 = readRDS(seu_file)
  seu0$patient = sample0
  seurat_list[[sample0]] = seu0
}

seurat.rna = merge(seurat_list[[1]],  seurat_list[-1],
                   add.cell.ids = samples)
DefaultAssay(seurat.rna) <- "RNA"
seurat.rna <- JoinLayers(seurat.rna)

seurat.rna$hbb = seurat.rna[['RNA']]$counts['HBB', ]

seurat.rna <- subset(seurat.rna, Doublet_Singlet == 'Singlet' & hbb <= 3) ## remove HBB high cells 

seurat.rna <- NormalizeData(seurat.rna) 
seurat.rna$patient = stringr::str_split_i(seurat.rna$sample, '_', 1)

## gene expr freq by sample
mtx = seurat.rna[['RNA']]$counts

## identify patient specific expressed genes
freq_pt = sapply(unique(seurat.rna$patient), function(x){
  return(rowSums(mtx[, seurat.rna$patient == x]))
})
freq_pt = edgeR::cpm(freq_pt, log = F, prior.count = 1)
gini_pt = apply(freq_pt, 1, gini)
plot(density(gini_pt[!is.na(gini_pt)]))
pt_specific_genes = names(which(gini_pt > 0.8))

seurat.rna <- FindVariableFeatures(seurat.rna, nfeatures = 2000)

sele.features <- VariableFeatures(seurat.rna)

## remove genes that are expressed in very limited number of patients from variable gene list
sele.features = setdiff(sele.features, pt_specific_genes)

VariableFeatures(seurat.rna) = sele.features

## pool together
seurat.rna <- seurat.rna %>% ScaleData() %>% 
  RunPCA(verbose = F) %>% RunUMAP(verbose = F, dims = 1:30)


#DimPlot(seurat.rna, group.by = 'patient', reduction = 'umap')


## try harmony integration ####
seurat.rna <- RunHarmony(seurat.rna, group.by.vars = 'patient', dims = 1:20) %>%
  RunUMAP(reduction = 'harmony', dims = 1:20)

#DimPlot(seurat.rna, group.by = 'patient')

saveRDS(seurat.rna, file = 'SeuratObjects/seurat_rna_harmony_integrated.rds')

## try rpca integration ####
seurat.list <- SplitObject(seurat.rna, split.by = "patient")
rm(seurat.rna)
seurat.list <- lapply(X = seurat.list, FUN = function(x) {
  x <- NormalizeData(x)
  x <- FindVariableFeatures(x, nfeatures = 2000)
})

sele.features <- SelectIntegrationFeatures(object.list = seurat.list, nfeatures = 2000)
rare_genes1 = names(which(rowMeans(mtx > 0) < 0.002))

rare_genes = union(rare_genes1, pt_specific_genes)
sele.features = setdiff(sele.features, rare_genes)

seurat.list <- lapply(X = seurat.list, FUN = function(x) {
  x <- ScaleData(x, verbose = FALSE, features = sele.features)
  x <- RunPCA(x, verbose = FALSE, npcs = 50, features = sele.features)
})

seurat.anchors <- FindIntegrationAnchors(object.list = seurat.list, 
                                         anchor.features = sele.features, 
                                         reduction = "rpca", k.anchor = 10, dims = 1:50)
seurat.rna <- IntegrateData(anchorset = seurat.anchors)
DefaultAssay(seurat.rna) <- "integrated"

# Run the standard workflow for visualization and clustering
seurat.rna <- ScaleData(seurat.rna, verbose = FALSE)
seurat.rna <- RunPCA(seurat.rna, npcs = 50, verbose = FALSE)
seurat.rna <- RunUMAP(seurat.rna, reduction = "pca", dims = 1:50, 
                      min.dist = 0.2, n.neighbors = 50)
seurat.rna <- FindNeighbors(seurat.rna, reduction = "pca", dims = 1:50)
seurat.rna <- FindClusters(seurat.rna, resolution = 0.2)

p1 <- DimPlot(seurat.rna, group.by = 'patient', raster = T) + NoLegend()
p2 <- DimPlot(seurat.rna, label = T)
image_name <- paste0("Figures/Integrated.pdf")
pdf(image_name, width=8, height = 6)
print(p1)
print(p2)
dev.off()

DefaultAssay(seurat.rna) = 'RNA'

saveRDS(seurat.rna, file = 'SeuratObjects/seurat_rna_rpca_integrated.rds')

