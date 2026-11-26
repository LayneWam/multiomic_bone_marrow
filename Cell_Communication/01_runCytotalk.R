# Version Log
# v1 - adipo with lrp
# v2 - adipo 1, 2, 3 with lrp
# v3 - omni_cellinker
# v4 - omni_cellinker_lrp
# v5 - omni_lrp
# omni - omni only, filter for all lrps in pcg_human
# cellinker - cellinker only, filter for all lrps in pcg_human
# v6 - lrp default, include progenitors, beta_max = 100

library(CytoTalk)
library(liana)
library(Seurat)
library(Signac)
library(data.table)
library(tidyverse)

version <- 'v6'
set.seed(2025)
setwd("/mnt/isilon/cscb/Projects/HubMAP/MultiomePaper/Fig3_CellChat/cytotalk/")
dir_in <- paste0('/mnt/isilon/cscb/Projects/HubMAP/MultiomePaper/Fig3_CellChat/cytotalk/matrix_', version)
dir.create(dir_in, showWarnings = F, recursive = T)

seu.obj <- readRDS("/mnt/isilon/cscb/Projects/HubMAP/MultiomePaper/DataPreprocessing/01_Annotations/v6/SeuratObjects/SEU_Annotations_v6.rds")
DefaultAssay(seu.obj) <- "RNA"
Idents(seu.obj) <- 'anno_cells'

dir.create(paste0('matrix_', version, '/'), showWarnings = F, recursive = T)
mtx <- seu.obj@assays$RNA$data
rownames(mtx) = rownames(seu.obj@assays$RNA@features)
colnames(mtx) = rownames(seu.obj@assays$RNA@cells)
mtx.meta <- seu.obj$anno_cells
matrix_list = c('THY1+-MSC','Osteoblast', 'Osteo-MSC', 'Fibro-MSC', 'APOD+ MSC', 'Adipo-MSC-1', 'Adipo-MSC-2', 'Adipo-MSC-3', 'HSC', 'CLP', 'MEP', 'MPP', 'GMP')
for(type in matrix_list){
 tmp.mtx <- mtx[, seu.obj$anno_cells == type]
 write.csv(tmp.mtx, file = paste0("matrix_", version, "/scRNAseq_", gsub("/", "", type), ".csv"), row.names = T)
}

# make omni_lrp for cytotalk
# pcg_human <- CytoTalk::pcg_human
# omni <- select_resource("OmniPath")[[1]]
# omni <- omni %>% subset(source_genesymbol %in% pcg_human & target_genesymbol %in% pcg_human)
# omni <- omni %>% dplyr::select(source_genesymbol,target_genesymbol) %>%
#   rename("ligand" = "source_genesymbol", "receptor" = "target_genesymbol") %>% unique() %>% as.data.frame()
# lrp_human <- CytoTalk::lrp_human
# lrp_human <- lrp_human %>% subset(ligand %in% pcg_human & receptor %in% pcg_human)
# human_lrp <- full_join(omni, lrp_human) %>% unique() %>% as.data.frame()

# make cellinker_lrp for cytotalk
# cellinker <- select_resource("Cellinker")[[1]]
# cellinker <- cellinker %>% 
#   decomplexify() %>%
#   dplyr::select("source_genesymbol","target_genesymbol") %>%
#   rename("ligand" = "source_genesymbol", "receptor" = "target_genesymbol") %>% unique()
# lrp_human <- CytoTalk::lrp_human
# human_lrp <- full_join(cellinker, lrp_human) %>% unique() %>% as.data.frame()
# save(human_lrp, file = "cellinker_lrphuman.rda")

# set types to compare
type1_list = c('THY1+-MSC','Osteoblast', 'Osteo-MSC', 'Fibro-MSC', 'APOD+ MSC', 'Adipo-MSC-1', 'Adipo-MSC-2', 'Adipo-MSC-3')
type2_list = c('HSC', 'CLP', 'MEP', 'MPP', 'GMP')
# choose 0.1 or 0.2
expr_cutoff = 0.1 
lst_scrna <- CytoTalk::read_matrix_folder(dir_in)

# run CytoTalk process
for(type1 in type1_list){
  for(type2 in type2_list){
    try({
      dir_res = paste0('exprCutoff', expr_cutoff, '_', version, '/result_', type1, '_', type2)
      dir.create(dir_res, showWarnings = F, recursive = T)
      message(paste0("Running ", type1, "_", type2))
      results <- CytoTalk::run_cytotalk(lst_scrna, type1, type2,
                                        cutoff_a = expr_cutoff, cutoff_b = expr_cutoff, 
                                        beta_max = 100,
                                        depth = 5,
                                        dir_out = dir_res)
      
      saveRDS(results, 
              file = paste0(dir_res, '/resultObj_', type1, '_', type2, '.rds'))
      
      message(paste0(type1, '_', type2, 'pair Done!'))
    })
  }
}

