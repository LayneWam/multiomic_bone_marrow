library(Signac)
library(Seurat)
library(data.table)
library(magrittr)
library(EnsDb.Hsapiens.v86)
library(BSgenome.Hsapiens.UCSC.hg38)
library(ggplot2)
library(patchwork)
library(tidyverse)
library(forcats)

set.seed(2024)
setwd('/mnt/isilon/tan_lab/lamw2/')

sample_names = c("H17", "H30", "H51", "H52", "H63", "H64", "H66", "H68", "H69", "H70", "H72", "H73", "H74")
length(sample_names)

annotations <- GetGRangesFromEnsDb(ensdb = EnsDb.Hsapiens.v86)
seqlevels(annotations) <- paste0('chr', seqlevels(annotations))
genome(annotations) <- 'hg38'

#combine cellranger and scatacpro outputs----

for (i in 1:length(sample_names)){
  
  dir0 = paste0('/mnt/isilon/tan_lab/lamw2/output/', sample_names[i]) ## for scatac-pro output
  dir1 = paste0('/mnt/isilon/cscb/Projects/HubMAP/code/multiome/02-CellRanger/', sample_names[i], '/outs') ## cellranger output
  
  ## read cellranger count matrices
  ffile = paste0(dir1, '/filtered_feature_bc_matrix.h5')
  mtx = Read10X_h5(ffile)
  mtx_rna = mtx$`Gene Expression`
  mtx_atac = mtx$Peaks
  
  #add atac data output from scATAC-pro
  mfile = paste0(dir0, '/filtered_matrix/MACS2/FILTER/matrix.rds')
  mtx_atacpro = readRDS(mfile)
  
  # add qc metric from scatac-pro
  qc_stat_file = paste0(dir0,  '/summary/', sample_names[i], '.MACS2.qc_per_barcode.txt')
  
  if(file.exists(qc_stat_file)){
    qc_singlecell = fread(qc_stat_file)
    qc_singlecell = qc_singlecell[bc %in% colnames(mtx_atacpro)]
    qc_singlecell = data.frame(qc_singlecell)
    rownames(qc_singlecell) = qc_singlecell$bc
    qc_singlecell$bc = NULL
    names(qc_singlecell) =  c("total.unique.frags", "frac.mito",  "frac.peak",
                              "frac.promoter", "frac.tss", "frac.enhancer", "tss_enrich_score")
  }

  shared_bcs = intersect(colnames(mtx_atac), colnames(mtx_atacpro))
  
  grange.counts <- StringToGRanges(rownames(mtx_atacpro), sep = c("-", "-"))
  grange.use <- seqnames(grange.counts) %in% standardChromosomes(grange.counts)
  atac_counts <- mtx_atacpro[as.vector(grange.use), shared_bcs]
  
  frag.file <- paste0(dir0, "/summary/", sample_names[i], ".fragments.tsv.gz")
  chrom_assay <- CreateChromatinAssay(
    counts = atac_counts,
    fragments = frag.file,
    min.cells = 10,
    annotation = annotations
  )
  
  seurat.obj <- CreateSeuratObject(counts = mtx_rna[, shared_bcs])
  seurat.obj[["percent.mt"]] <- PercentageFeatureSet(seurat.obj, pattern = "^MT-")
  seurat.obj[["ATAC"]] <- chrom_assay
  seurat.obj <- AddMetaData(seurat.obj, metadata = qc_singlecell)
  seurat.obj$sample = sample_names[i]
  
  dir.create('SeuratObjects', showWarnings = F)
  saveRDS(seurat.obj, file = paste0('SeuratObjects/', sample_names[i], '_unfiltered.rds'))

}

#normalize and reductions (unfiltered) ----
for (i in 1:length(sample_names)){
  
  seurat.obj <- readRDS(paste0("SeuratObjects/", sample_names[i], "_unfiltered.rds"))
  DefaultAssay(seurat.obj) = 'RNA'
  seurat.obj <- NormalizeData(seurat.obj) %>% FindVariableFeatures() %>% 
    ScaleData() %>% RunPCA() %>% 
    RunUMAP(dims = 1:30, reduction.name = 'umap.rna', reduction.key = 'rnaUMAP_')
  
  DefaultAssay(seurat.obj) <- "ATAC"
  seurat.obj <- RunTFIDF(seurat.obj)
  seurat.obj <- FindTopFeatures(seurat.obj, min.cutoff = 'q0')
  seurat.obj <- RunSVD(seurat.obj)
  seurat.obj <- RunUMAP(seurat.obj, reduction = 'lsi', dims = 2:50, 
                               reduction.name = "umap.atac", reduction.key = "atacUMAP_")
 
  seurat.obj <- FindMultiModalNeighbors(seurat.obj, reduction.list = list("pca", "lsi"), 
                                               dims.list = list(1:30, 2:50))
  seurat.obj <- RunUMAP(seurat.obj, nn.name = "weighted.nn", reduction.name = "wnn.umap", 
                               reduction.key = "wnnUMAP_")
  seurat.obj <- FindClusters(seurat.obj, graph.name = "wsnn", algorithm = 3, 
                                    verbose = FALSE, resolution = 0.5)
  
  saveRDS(seurat.obj, paste0("SeuratObjects/", sample_names[i], "_unfiltered_wReductions.rds"))
}

#visualize normalized unfiltered data
for (i in 1:length(sample_names)){
  seurat.obj <- readRDS(paste0("SeuratObjects/", sample_names[i], "_unfiltered_wReductions.rds"))
  
  Idents(seurat.obj) <- "orig.ident"
  p1 <- VlnPlot(seurat.obj, features = c("nCount_ATAC", "nCount_RNA", 
                                         "nFeature_RNA", "percent.mt"), ncol = 4,
                log = TRUE, pt.size = 0) + NoLegend()
  Idents(seurat.obj) <- "seurat_clusters"
  p2 <- DimPlot(seurat.obj, reduction = "umap.rna", group.by = "seurat_clusters", label = TRUE, 
                label.size = 2.5, repel = TRUE) + ggtitle("RNA")
  p3 <- DimPlot(seurat.obj, reduction = "umap.atac", group.by = "seurat_clusters", label = TRUE, 
                label.size = 2.5, repel = TRUE) + ggtitle("ATAC")
  p4 <- DimPlot(seurat.obj, reduction = "wnn.umap", group.by = "seurat_clusters", label = TRUE, 
                label.size = 2.5, repel = TRUE) + ggtitle("WNN")
  image_name <- paste0("Figures/", sample_names[i], "_Unfiltered_Images_QC.pdf")
  pdf(image_name, width=8, height = 6)
  print(p1)
  print(p2)
  print(p3)
  print(p4)
  dev.off()
}

#add cell cycle genes
s.genes <- cc.genes$s.genes
g2m.genes <- cc.genes$g2m.genes

#filter and normalize
for (i in 1:length(sample_names)){
  
  seurat.obj <- readRDS(paste0("SeuratObjects/", sample_names[i], "_unfiltered_wReductions.rds"))
  
  seurat.obj.subset <- subset(
    x = seurat.obj,
    subset = nCount_RNA < 40000 &
      nCount_RNA > 1000 &
      percent.mt < 15 & 
      frac.peak > 0.25 & total.unique.frags > 2000 ## filter by FRiP and total fragments
  )
  
  DefaultAssay(seurat.obj.subset) = 'RNA'
  seurat.obj.subset <- NormalizeData(seurat.obj.subset) %>% FindVariableFeatures() %>% 
    ScaleData() %>% RunPCA(npcs = 50) %>% 
    RunUMAP(dims = 1:50, reduction.name = 'umap.rna', reduction.key = 'rnaUMAP_')
  
  #add cell cycle scores, but don't want to regress out
  seurat.obj.subset <- CellCycleScoring(object = seurat.obj.subset, s.features = s.genes,
                                        g2m.features = g2m.genes, set.ident = TRUE)
  
  DefaultAssay(seurat.obj.subset) <- "ATAC"
  seurat.obj.subset <- RunTFIDF(seurat.obj.subset)
  seurat.obj.subset <- FindTopFeatures(seurat.obj.subset, min.cutoff = 'q0')
  seurat.obj.subset <- RunSVD(seurat.obj.subset)
  seurat.obj.subset <- RunUMAP(seurat.obj.subset, reduction = 'lsi', dims = 2:50, 
                               reduction.name = "umap.atac", reduction.key = "atacUMAP_")
  
  seurat.obj.subset <- FindMultiModalNeighbors(seurat.obj.subset, reduction.list = list("pca", "lsi"), 
                                               dims.list = list(1:50, 2:50))
  seurat.obj.subset <- RunUMAP(seurat.obj.subset, nn.name = "weighted.nn", reduction.name = "wnn.umap", 
                               reduction.key = "wnnUMAP_")
  seurat.obj.subset <- FindClusters(seurat.obj.subset, graph.name = "wsnn", algorithm = 3, 
                                    verbose = FALSE, resolution = 0.5)
  
  saveRDS(seurat.obj.subset, paste0("SeuratObjects/", sample_names[i], "_filtered_wReductions.rds"))
}

#run removeDoublets.R

#visualize filtered and normalized
for (i in 1:length(sample_names)){
  
  seurat.obj <- readRDS(paste0("SeuratObjects/", sample_names[i], "_doubletsRemoved.rds"))
    
  Idents(seurat.obj) <- "orig.ident"
  p1 <- VlnPlot(seurat.obj, features = c("nCount_ATAC", "nCount_RNA", 
                                         "nFeature_RNA", "percent.mt"), ncol = 4,
                log = TRUE, pt.size = 0) + NoLegend()
  Idents(seurat.obj) <- "seurat_clusters"
  p2 <- DimPlot(seurat.obj, reduction = "umap.rna", group.by = "seurat_clusters", label = TRUE, 
                label.size = 2.5, repel = TRUE) + ggtitle("RNA")
  p3 <- DimPlot(seurat.obj, reduction = "umap.atac", group.by = "seurat_clusters", label = TRUE, 
                label.size = 2.5, repel = TRUE) + ggtitle("ATAC")
  p4 <- DimPlot(seurat.obj, reduction = "wnn.umap", group.by = "seurat_clusters", label = TRUE, 
                label.size = 2.5, repel = TRUE) + ggtitle("WNN")
  image_name <- paste0("Figures/", sample_names[i], "_Filtered_Images_QC.pdf")
  pdf(image_name, width=8, height = 6)
  print(p1)
  print(p2)
  print(p3)
  print(p4)
  dev.off()
}

#add annotations per sample
ref <- readRDS("GSE253355_Normal_Bone_Marrow_Atlas_Seurat_SB_v2.rds")
ref <- subset(ref, subset = cluster_anno_l2 != "RNAlo MSC" & cluster_anno_l2 != "NKT Cell")
ref <- RunUMAP(ref, dims = 1:30, reduction = "pca", reduction.name = "UMAP_dim30", return.model = TRUE) # rerun find umap to return the umap model

for (i in 1:length(sample_names)){
  seurat.obj <- readRDS(paste0("SeuratObjects/", sample_names[i], "_doubletsRemoved.rds"))
  DefaultAssay(seurat.obj) <- "RNA"
  
  anchors <- FindTransferAnchors(
    reference = ref,
    query = seurat.obj,
    normalization.method = "LogNormalize",
    reference.reduction = "pca",
    dims = 1:50
  )
  
  seurat.obj <- MapQuery(
    anchorset = anchors,
    query = seurat.obj,
    reference = ref,
    refdata = list(
      MSC_refmap = "cluster_anno_l2"
    ),
    reference.reduction = "pca", 
    reduction.model = "UMAP_dim30"
  )
  
  p1 = DimPlot(seurat.obj, reduction = "ref.umap", group.by = "predicted.MSC_refmap", label = TRUE, label.size = 3, repel = TRUE) + NoLegend()
  ggsave(p1, filename = paste0('Figures/', sample_names[i], '_predicted.pdf'),
         width = 15, height = 6, device = 'pdf')
}

#run integrated_rna.R using integrate_multiome script on hpc

#add annotations to integrated
seurat.obj <- readRDS("SeuratObjects/seurat_rna_rpca_integrated.rds")
DefaultAssay(seurat.obj) <- "RNA"

anchors <- FindTransferAnchors(
  reference = ref,
  query = seurat.obj,
  normalization.method = "LogNormalize",
  reference.reduction = "pca",
  dims = 1:50
)

seurat.obj <- MapQuery(
  anchorset = anchors,
  query = seurat.obj,
  reference = ref,
  refdata = list(
    MSC_refmap = "cluster_anno_l2"
  ),
  reference.reduction = "pca", 
  reduction.model = "UMAP_dim30"
)

saveRDS(seurat.obj, file = "SeuratObjects/rpca_annotated.rds")

p1 = DimPlot(seurat.obj, reduction = "umap", group.by = "predicted.MSC_refmap", label = TRUE, label.size = 3, repel = TRUE)
ggsave(p1, filename = paste0('Figures/rpca_umap_predicted.pdf'),
       width = 15, height = 6, device = 'pdf')

#generate_cell_stats.R, markers.R, and figures.R
