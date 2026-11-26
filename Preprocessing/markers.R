library(Seurat)
library(Signac)
library(data.table)
library(tidyverse)

setwd('/mnt/isilon/tan_lab/lamw2/')
seurat.obj <- readRDS("SeuratObjects/rpca_annotated.rds")
Idents(seurat.obj) <- seurat.obj$predicted.MSC_refmap
seurat.obj <- JoinLayers(seurat.obj)
gene_markers <- FindAllMarkers(seurat.obj, assay = "RNA", min.pct = 0.25)
peak_markers <- FindAllMarkers(seurat.obj, assay = "ATAC", min.pct = 0.25)

write_csv(gene_markers, file = "gene_markers.csv")
write_csv(peak_markers, file = "peak_markers.csv")
