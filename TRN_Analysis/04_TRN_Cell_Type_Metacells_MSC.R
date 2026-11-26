# FOR MSCs ONLY
# 04_TRN_Cell_Type_Metacells_MSC.R -- call metacell on coembedded obj
#      
#     Input:
#       Annotated seurat object
#     Output: 
#         Tables
#           TRN_step1_atac_by_cell_type_{sampleName}.csv -- peak counts of metacells of {sampleName}
#           TRN_step1_rna_by_cell_type_{sampleName}.csv -- rna counts of metacells of {sampleName}
#           cells_merged_atac_by_cell_type_{sampleName}.csv -- cells in atac metacells of {sampleName}
#           cells_merged_rna_by_cell_type_{sampleName}.csv -- cells in rna metacells of {sampleName}
# 
#library(gridExtra)
#library(patchwork)
#`%notin%` = Negate(`%in%`)

# library(BiocManager)
# BiocManager::install('WGCNA')
# BiocManager::install('flashClust')

## call metacell on coembedded obj ####
# co-expression network analysis packages:
library(Seurat)
library(Signac)
library(WGCNA)
library(hdWGCNA)
library(tidyverse)

# Parameters
gene_freq <- 0.0025 # Include genes with a frequency above.
nn_to_aggregate <- 10 # Number nearest neighborhoods to aggregate, Default is 25
min_cells_perMetacell <- 15 # Min number of cells in particular grouping to construct metacells
max_cells_shared <- 2 # Max number cells shared across two metacells
fraction_cells_RNA <- 0.02 # Fraction cells gene needs to be expressed in for WGCNA

dirOut <- "/mnt/isilon/cscb/Projects/HubMAP/MultiomePaper/TRN_Analysis/04_MetacellsOut_MSC/"

coembed <- readRDS("/mnt/isilon/cscb/Projects/HubMAP/MultiomePaper/MesenchymalCells/Version10/MSC_DEGs_v10.rds")
seurat.atac<-coembed

sampleNames<-unique(seurat.atac$orig.ident)
for (sampleName in sampleNames){
  print("===== Starting processing for sample: ")
  print(sampleName)
  print("======================================")
  coembed<-seurat.atac%>%subset(subset=orig.ident==sampleName)
  #coembed <- subset(coembed, idents_wnn != "Mature B")
  #coembed$idents_wnn<-as.factor(coembed$idents_wnn)
  #dim(coembed)
  DefaultAssay(coembed) <- "RNA"
  vegs = VariableFeatures(coembed)
  gfreq = rowMeans(coembed[['RNA']]$counts > 0)
  rgenes = names(which(gfreq < gene_freq))
  vegs = setdiff(vegs, rgenes) # variable genes with freq above gene_freq
  VariableFeatures(coembed) <- vegs
  genes4anchors=vegs
  
  # Create slot in seurat to store hdWGCNA data
  seurat_obj_TAMS<-SetupForWGCNA( 
    coembed,
    gene_select="fraction",
    fraction= fraction_cells_RNA, #Fraction of cells a gene must be expressed in to be included (count>0)
    wgcna_name="HubMap_Bone_Marrow",
    features=genes4anchors
  )
  
  ##ATAC
  DefaultAssay(seurat_obj_TAMS)<- 'peaks'
  seurat_obj_sub_TAMs <- MetacellsByGroups(
    seurat_obj=seurat_obj_TAMS,
    min_cells = min_cells_perMetacell, #min number of cells in particular grouping to construct metacells
    group.by='anno_cells' ,#subgroup that want to analyze, TRNs by cell type/cluster
    reduction='MSCwnn.umap', #wnn_multi.umap #should be the reduction for the clustering
    k=nn_to_aggregate, #Number of nearest neighbors to aggregate, default = 20
    max_shared=max_cells_shared, #Max number of cells shared across two metacells
    ident.group='anno_cells',
    layer = "counts" #subgroup
  )
  #table(seurat_obj_TAMS$idents_wnn)
  #seurat_obj_TAMS <- subset(seurat_obj_TAMS, idents_wnn != "Mature B")
  #seurat_obj_TAMS$idents_wnn<-as.character(seurat_obj_TAMS$idents_wnn)
  metacell.atac0<-GetMetacellObject(seurat_obj_sub_TAMs)
  length(colnames(metacell.atac0@assays$peaks))
  
  ##RNA
  DefaultAssay(seurat_obj_TAMS)<- 'RNA'
  seurat_obj_sub_TAMs <- MetacellsByGroups(
    seurat_obj=seurat_obj_TAMS,
    min_cells = min_cells_perMetacell,
    group.by='anno_cells',
    reduction='MSCwnn.umap', #wnn_multi.umap
    k=nn_to_aggregate, #Number of nearest neighbors to aggregate, default = 20
    max_shared=max_cells_shared,
    ident.group='anno_cells',
    layer = "counts"
  )
  metacell.rna0<-GetMetacellObject(seurat_obj_sub_TAMs)
  length(colnames(metacell.rna0@assays$RNA))
  
  
  #normalize metacell accessibility matrix:
  metacell.atac0<- RunTFIDF(metacell.atac0)
  
  #normalize metacell expression matrix:
  metacell.rna0 <- NormalizeData(metacell.rna0)
  
  smooth.rna <- as.matrix(metacell.rna0@assays$RNA@layers$data)
  rownames(smooth.rna) <- rownames(metacell.rna0)
  colnames(smooth.rna) <- colnames(metacell.rna0)
  
  smooth.atac <- as.matrix(metacell.atac0@assays$peaks@layers$data)
  rownames(smooth.atac) <- rownames(metacell.atac0)
  colnames(smooth.atac) <- colnames(metacell.atac0)
  all(colnames(smooth.rna)==colnames(smooth.atac))
  
  cells_merged_rna<-metacell.rna0@meta.data
  cells_merged_atac<-metacell.atac0@meta.data
  
  #saved metacell data
  write.csv(cells_merged_rna, paste0(dirOut,"cells_merged/cells_merged_rna_by_cell_type_",sampleName,".csv"), row.names = TRUE)
  write.csv(cells_merged_atac, paste0(dirOut,"cells_merged/cells_merged_atac_by_cell_type_",sampleName,".csv"), row.names = TRUE)
  write.csv(smooth.rna, paste0(dirOut,"metacells/TRN_step1_rna_by_cell_type_",sampleName,".csv"), row.names = TRUE)
  write.csv(smooth.atac,paste0(dirOut,"metacells/TRN_step1_atac_by_cell_type_",sampleName,".csv"), row.names = TRUE)
  
}

