library(tidyverse)
library(Seurat)

set.seed(2025)
setwd("/mnt/isilon/cscb/Projects/HubMAP/MultiomePaper/Fig3_CellChat/cytotalk/")
version <- "v6"
seu.obj <- readRDS("/mnt/isilon/cscb/Projects/HubMAP/MultiomePaper/DataPreprocessing/01_Annotations/v8/SeuratObjects/SEU_Final_v8.rds")
degs <- seu.obj@misc$markersRNAPositive
fc_cutoff <- 1.5
degs <- degs[degs$avg_log2FC >= fc_cutoff,]

type1_list = c('THY1+-MSC', 'Osteoblast', 'Osteo-MSC', 'Fibro-MSC', 'APOD+ MSC', 'Adipo-MSC-1', 'Adipo-MSC-2', 'Adipo-MSC-3')
type2_list = c('HSC', 'CLP', 'MEP', 'MPP', 'GMP')

# intersect cytotalk pathways with GEX DEGs
df <- NULL
for(type1 in type1_list){
  for(type2 in type2_list){
    message(paste0(type1, "_", type2))
      if(file.exists(paste0("exprCutoff0.1_", version, "/result_", type1, "_", type2, "/FinalNetwork.txt"))){
        message("Running")
        pathways <- list.files(paste0("exprCutoff0.1_", version, "/result_", type1, "_", type2, "/pathways/"))
        for(pathway in pathways){
          tmp_table <- read.table(paste0("exprCutoff0.1_", version, "/result_", type1, "_", type2, "/pathways/", pathway), header = T, sep = '\t')
          tmp_vec <- c(tmp_table$node1[toupper(gsub('_', '', tmp_table$node1[tmp_table$node1_type==type1])) %in% degs$gene[degs$cluster == type1]],
                       tmp_table$node2[toupper(gsub('_', '', tmp_table$node2[tmp_table$node2_type==type1])) %in% degs$gene[degs$cluster == type1]],
                       tmp_table$node1[toupper(gsub('_', '', tmp_table$node1[tmp_table$node1_type==type2])) %in% degs$gene[degs$cluster == type2]],
                       tmp_table$node2[toupper(gsub('_', '', tmp_table$node1[tmp_table$node2_type==type2])) %in% degs$gene[degs$cluster == type2]])
          if(length(tmp_vec) > 0){
            new_rows <- data.frame(
              file = paste0(type1, "_", type2),
              cell_type = type1,
              pathway = pathway, 
              degs = toupper(gsub('_', '', tmp_vec))
          )
          df <- rbind(df, new_rows)
          }
        }
      }
  }
}
df <- unique(df)
write.csv(df, file = paste0("CytoxDEGs_cutoff", fc_cutoff, ".csv"), row.names = F)
df <- read.csv(paste0("CytoxDEGs_cutoff", fc_cutoff, ".csv"))

# compare with CytoTrace
load("/mnt/isilon/cscb/Projects/HubMAP/MultiomePaper/Fig2_MesenchymalCells/Version9/CytoTRACE_Genes/Cytotrace_Results.Rdata")
# nodes that are DEGs that are also in top 50 known genes correlated with differentiation 
count <- df[df$degs %in% names(cytoGenes_top50),] %>% group_by(file, cell_type, pathway) %>% summarize(count = n()) %>% arrange(desc(count))

