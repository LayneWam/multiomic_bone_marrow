library(Seurat)
library(tidyverse)
library(data.table)

setwd('/mnt/isilon/tan_lab/lamw2/')

sample_names = c("H17", "H30", "H51_2", "H52_2", "H63", "H64", "H66", "H68", "H69", "H70", "H72", "H73", "H74")

#generate stats (unfiltered)----

cell_stats <- data.table(sample=character(), num_cells = numeric(), median_genes=numeric(), median_umi=numeric(), median_frags=numeric())

for (i in 1:length(sample_names)){
  
  seurat.obj <- readRDS(paste0("SeuratObjects/", sample_names[i], "_unfiltered.rds"))
  
  n_cells <- length(seurat.obj$sample)
  med_genes <- median(seurat.obj$nFeature_RNA)
  med_umi <- median(seurat.obj$nCount_RNA)
  med_frag <- median(seurat.obj$total.unique.frags)
  
  cell_stats <- cell_stats %>% add_row(sample=sample_names[i], num_cells=n_cells, median_genes=med_genes, median_umi=med_umi, median_frags=med_frag)
}  

write_csv(cell_stats, "cell_stats_unfiltered.csv")

#generate cell stats (filtered)

cell_stats <- data.table(sample=character(), num_cells = numeric(), median_genes=numeric(), median_umi=numeric(), median_frags=numeric())

for (i in 1:length(sample_names)){

  seurat.obj <- readRDS(paste0("SeuratObjects/", sample_names[i], "_filtered_wReductions.rds"))

  n_cells <- length(seurat.obj$sample)
  med_genes <- median(seurat.obj$nFeature_RNA)
  med_umi <- median(seurat.obj$nCount_RNA)
  med_frag <- median(seurat.obj$total.unique.frags)

  cell_stats <- cell_stats %>% add_row(sample=sample_names[i], num_cells=n_cells, median_genes=med_genes, median_umi=med_umi, median_frags=med_frag)
}

write_csv(cell_stats, "cell_stats_filtered.csv")

