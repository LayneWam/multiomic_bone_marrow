# cellchat.R
#     Input:
#            Annotated Seurat Object
#     Output: 
#            cellchat.rds -- cellchat object
#
### VERSION CONTROL
###
### DATE   INITIAL   VERSION   COMMENT
### ============================================================================
### 1/27   WL        v1
### 5/8    WL        v2        run on anno_cells idents
### 7/17   MD        v3        updated for latest annotations v8

 

version <- 'v3'
setwd("/mnt/isilon/cscb/Projects/HubMAP/MultiomePaper/Fig3_CellChat/cellchat/v3/")
seu.obj <- readRDS("/mnt/isilon/cscb/Projects/HubMAP/MultiomePaper/DataPreprocessing/01_Annotations/v8/SeuratObjects/SEU_Final_v8.rds")
DefaultAssay(seu.obj) <- "RNA"
Idents(seu.obj) <- 'anno_cells'
labels <- data.frame(anno_cells = seu.obj$anno_cells, 
                     cell_lineage = seu.obj$anno_lineage, 
                     samples = seu.obj$sample, 
                     row.names = colnames(seu.obj))

cellchat <- createCellChat(seu.obj[["RNA"]]$data, meta = labels, group.by = "anno_cells")

CellChatDB <- CellChatDB.human # use CellChatDB.mouse if running on mouse data
CellChatDB.use <- CellChatDB # simply use the default CellChatDB
cellchat@DB <- CellChatDB.use
cellchat <- subsetData(cellchat)
future::plan("multisession", workers = 4) # run in parallel on 4 cores
options(future.globals.maxSize= 3000 * 1024^2, future.seed = TRUE)

cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)

## Compute Interaction Network
cellchat <- computeCommunProb(cellchat)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)

## convert cellchat to DF 
df.cellchat <- subsetCommunication(cellchat)

## LR table ----
write.csv(df.cellchat, paste0("cellchat_LRpairs_", version, ".csv"))
df.cellchat <- read.csv(paste0("cellchat_LRpairs_", version, ".csv"))

cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP") # the slot 'netP' means the inferred intercellular communication network of signaling pathways
# save cellchat obj ----
saveRDS(cellchat, paste0("cellchat_", version, ".rds"))
cellchat <- readRDS(paste0("cellchat_", version, ".rds"))

# define sources and targets
msc <- c("THY1-MSC","Adipo-MSC-2","Adipo-MSC-1","Osteo-MSC","Osteoblast","Adipo-MSC-3",
         "Fibro-MSC","APOD+ MSC")
hspc <- c("HSC","MPP","CLP","GMP","MEP")
myeloid <- c("Erythroblast","Monocyte","APC-Monocyte","Ba/Eo/Ma","pDC","Cycling DC")
lymphoid <- c("Pre-Pro B","Pro-B","Pre-B","Mature B","Plasma Cell","CD8+ T-Cell",
              "CD4+ T-Cell")
vsmc <- c("VSMC-1","VSMC-2")
endo <- c("SEC-1","SEC-2","SEC-3","AEC")
all_types <- c(msc, hspc, myeloid, lymphoid, vsmc, endo)

df.cellchat_msctohspc <- df.cellchat %>% filter(source %in% msc & target %in% hspc)
write.csv(df.cellchat_msctohspc, paste0("cellchat_LRpairs_msctohspc_", version, ".csv"), row.names = F)
df.cellchat_msctohspc <- read.csv(paste0("cellchat_LRpairs_msctohspc_", version, ".csv"))

sig_pathways <- unique(df.cellchat_msctohspc$pathway_name)

# generate signaling_summary ----
signaling_summary <- df.cellchat_msctohspc %>%
  group_by(annotation) %>%
  summarise(ligand_count = n_distinct(ligand), pathway_count = n_distinct(pathway_name)) %>%
  ungroup()
p1 <- ggplot(signaling_summary) +
  aes(x="", y=ligand_count, fill=annotation) +
  geom_bar(stat = "identity") +
  coord_polar(theta = "y") +
  labs(x = "", y= "", fill = "Signaling Type", title = "Significant MSC to HSPC Interactions (Ligands)") +
  geom_text(aes(label = ligand_count), position = position_stack(vjust = 0.5)) +
  theme_void()
p2 <- ggplot(signaling_summary) +
  aes(x="", y=pathway_count, fill=annotation) +
  geom_bar(stat = "identity") +
  coord_polar(theta = "y") +
  labs(x = "", y= "", fill = "Signaling Type", title = "Significant MSC to HSPC Interactions (Pathways)") +
  geom_text(aes(label = pathway_count), position = position_stack(vjust = 0.5)) +
  theme_void()
pdf("Figures/signaling_summary.pdf", width = 6, height = 4)
print(p1)
print(p2)
dev.off()

# pairLR.CXCL <- extractEnrichedLR(cellchat, signaling = "CXCL", geneLR.return = FALSE)
# pathways.show <- "CXCL"
# LR.show <- pairLR.CXCL[4,] # show one ligand-receptor pair
hspc_support_factors <- c("TGFB1", "TNFRSF11B", "CDH2", "SPP1", "DLL1", "DLL4", "JAG1",
                          "JAG2", "SELE", "SELP", "SELPLG", "FLT3LG", "CSF1", "CXCL12",
                          "KITLG", "VCAM1", "TNFSF11", "IL6", "IL7", "PTN", "FGF1", "FGF2",
                          "NGF", "ANGPT1", "ANGPT2", "IGF1")
all(hspc_support_factors %in% Features(seu.obj))

# generate hema_supportfactor_exp ----
dp_hema <- DotPlot(seu.obj, features = hspc_support_factors, idents = msc, scale = F, cols = c("blue", "yellow")) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90))
ggsave(filename="./Figures/dotplot_HematSupport.jpeg",
       plot = dp_hema,device = "jpeg")

# generate cellchat_signalingRole_scatter ----
natSRC <- netAnalysis_signalingRole_scatter(cellchat, font.size = 14, do.label = TRUE)
ggsave(filename="./Figures/netAnalysisSignalRole_scatter.jpeg",
       plot = natSRC,device = "jpeg")

#pairLR <- extractEnrichedLR(cellchat, signaling = "FN1", geneLR.return = F)
# generate msctohspc_sigpathways_chord ----
secreted_sigpathways <- unique(df.cellchat_msctohspc %>% filter(annotation == "Secreted Signaling") %>% pull(pathway_name))
par(mfrow = c(1,1), xpd = T)
par(cex = 0.5)
pdf("Figures/msctohspc_sigpathways_chord.pdf", width = 8, height = 6)
for (i in 1:length(sig_pathways)){
  secreted <- ""
  if (sig_pathways[i] %in% secreted_sigpathways){
    secreted <- "*"
  }
  p1 <- netVisual_chord_gene(cellchat, signaling = sig_pathways[i], sources.use = msc, targets.use = hspc, lab.cex = 1, title.name = paste0(secreted, sig_pathways[i]))
  print(p1)
}
dev.off()

# generate msctohspc_sigpathways_bubble ----
ntVB <- netVisual_bubble(cellchat, sources.use = msc, targets.use = hspc, remove.isolate = T)
ggsave(filename="./Figures/netVisualBubbleV3.jpeg",
       plot = ntVB,device = "jpeg")

# Identify global outgoing communication patterns of secreting cells
selectK(cellchat, pattern = "outgoing")
nPatterns <- 2
cellchat <- identifyCommunicationPatterns(cellchat, pattern = "outgoing", k = nPatterns)
naRiver_out <- netAnalysis_river(cellchat, pattern = "outgoing")
ggsave(filename="./Figures/netAnalysisOutgoing_river.jpeg",
       plot = naRiver_out,device = "jpeg")
naDot_out <- netAnalysis_dot(cellchat, pattern = "outgoing")
ggsave(filename="./Figures/netAnalysisOutgoing_dot.jpeg",
       plot = naDot_out,device = "jpeg")

# Identify global incoming communication patterns of target cells
selectK(cellchat, pattern = "incoming")
nPatterns <- 3
cellchat <- identifyCommunicationPatterns(cellchat, pattern = "incoming", k = nPatterns, width = 5, height = 9)
na_River <- netAnalysis_river(cellchat, pattern = "incoming")
ggsave(filename="./Figures/netAnalysisIncoming_river.jpeg",
       plot = na_River,device = "jpeg")
na_Dot <- netAnalysis_dot(cellchat, pattern = "incoming")
ggsave(filename="./Figures/netAnalysisIncoming_dot.jpeg",
       plot = na_Dot,device = "jpeg")

# ## Analysis with ATAC data ----
# cytotrace <- readRDS("/mnt/isilon/cscb/Projects/HubMAP/MultiomePaper/Fig2_MesenchymalCells/Version7b/MSCs_CytoTRACE_computed.RDS")
# DefaultAssay(cytotrace) <- "ATAC"
# Idents(cytotrace) <- "cell_anno"
# # investigate chromatin accessibility
# CoveragePlot(cytotrace, region = "TGFB2", extend.upstream = 40000, extend.downstream = 20000, links = T, features = "TGFB2")
# # investigate linked regulatory elements (NULL)
# LinkPlot(cytotrace, region = "TGFB2", extend.upstream = 40000, extend.downstream = 20000)
# VlnPlot(cytotrace, features = c("SMAD2", "SMAD3"), assay = "RNA", group.by = "cell_anno")
# 
DefaultAssay(MSC) <- "chromvar"
CoveragePlot(MSC, region = "KITLG", extend.upstream = 40000, extend.downstream = 20000, links = T, features = "KITLG")

