# 06_chromVAR_diffTF_Analysis.R -- generates daps, degs, and enriched motifs 
# using wilcox test
#      
#     Input:
#       Annotated seurat object
#     Output: 
#         Objects
#           da_peaks_by_cell_type.RDS -- daps by cell type
#           degs_by_cell_type.RDS -- degs by cell type
#           enriched_motifs_by_cell_type.RDS -- enriched motifs
#

library(Signac)
library(Seurat)
library(TFBSTools)
library(BSgenome.Hsapiens.UCSC.hg38)
library(patchwork)
library(chromVARmotifs)
library(presto)
library(dplyr)

dirOut <- "/mnt/isilon/cscb/Projects/HubMAP/MultiomePaper/TRN_Analysis/06_TFDiff/"
setwd(dirOut)

# parameters for FindMarkers
min.pct_param <- 0.05
logfc_param <- 0.1

# # add motif information to seu obj
# do once and load in coembed motifs in future
if(F){ # F if already done
  coembed<-readRDS("/mnt/isilon/cscb/Projects/HubMAP/MultiomePaper/DataPreprocessing/01_Annotations/v10/SeuratObjects/SEU_Final_v10_2.rds")
  DefaultAssay(coembed)<-"peaks"
  
  coembed <- AddMotifs(
    object = coembed,
    genome = BSgenome.Hsapiens.UCSC.hg38,
    pfm = human_pwms_v2 # ENSEMBL based names
  )
  saveRDS(coembed, "coembed_motif.RDS")
}

# coembed <- readRDS("coembed_motif.RDS") # AddMotifs already computed in Annotation script.
coembed<-readRDS("/mnt/isilon/cscb/Projects/HubMAP/MultiomePaper/DataPreprocessing/01_Annotations/v10/SeuratObjects/SEU_Final_v10_2.rds")
DefaultAssay(coembed)<-"peaks"
Idents(coembed)<-"anno_cells"

da_peaks <- wilcoxauc(X = coembed, group_by = "anno_cells", assay = "data", seurat_assay = "peaks")
da_peaks <- da_peaks %>% dplyr::rename(peak_name = feature,
                        lineage = group,
                        pct.1 = pct_in,
                        pct.2 = pct_out)
da_peaks <- subset(da_peaks, pct.1 >= min.pct_param & pct.2 >= min.pct_param & abs(logFC) >= logfc_param)
saveRDS(da_peaks, "da_peaks_by_cell_type.RDS")

# degs by cell type -----
DefaultAssay(coembed)<-"RNA"

degs <- wilcoxauc(X = coembed, group_by = "anno_cells", assay = "data", seurat_assay = "RNA")
degs <- degs %>% dplyr::rename(gene = feature,
                               lineage = group,
                               pct.1 = pct_in,
                               pct.2 = pct_out)
degs <- subset(degs, pct.1 >= min.pct_param & pct.2 >= min.pct_param & abs(logFC) >= logfc_param)
saveRDS(degs, "degs_by_cell_type.RDS")


#--- motif enrichment -----
# parameters for filtering daps for enriched motifs
min_peaks_required <- 20 # min da_peaks in a cell type to proceed successfully
pval_param <- 0.1 # pval cutoff for da_peaks
pct.1_param <- 0.2 # min percent expressed in cells of ingroup for da_peaks
background_param <- 50000  # n peaks used as background for FindMotifs, if < number of test features, no pvals

# degs <- readRDS("degs_by_cell_type.RDS")
DefaultAssay(coembed) <- "peaks"
coembed <- RegionStats(coembed, genome = BSgenome.Hsapiens.UCSC.hg38)
cell_type <- unique(da_peaks$lineage)
motif_enrichment_by_cell_type <- list()

for (type in cell_type) {
  message("Processing cell type: ", type)
  daps_subset <- subset(da_peaks, lineage == type & padj < pval_param & pct.1 > pct.1_param)
  top_da_peaks <- daps_subset$peak_name
  
  if (length(top_da_peaks) >= min_peaks_required) {
    motifs <- FindMotifs(object = coembed, features = top_da_peaks, assay = "peaks", background = background_param)
    motif_enrichment_by_cell_type[[type]] <- motifs
  } else {
    message("Skipping ", type, ": only ", length(top_da_peaks), " peaks")
    motif_enrichment_by_cell_type[[type]] <- NULL
  }
}

# Combine and tag each data frame with its cell type
combined_motifs <- do.call(rbind, lapply(names(motif_enrichment_by_cell_type), function(ct) {
  df <- motif_enrichment_by_cell_type[[ct]]
  if (!is.null(df) && nrow(df) > 0) {
    df$cell_type <- ct
    return(df)
  }
  return(NULL)
}))

# Check result
# head(combined_motifs)
saveRDS(combined_motifs, "enriched_motifs_by_cell_type.RDS")

print("=====================================================")
print("=====    06 chromVAR diffTF Analysis Complete   =====")
print("=====================================================")
