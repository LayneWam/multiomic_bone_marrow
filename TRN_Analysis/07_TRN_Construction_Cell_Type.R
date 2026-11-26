# 07_TRN_Construction_Cell_type.R -- predict tf regulon per cell state
#      
#     Input:
#       Annotated seurat object
#       degs
#       daps
#       enriched motifs
#       gene peak links
#       motif scan (motif peak link)
#     Output: 
#         Objects
#           expr_frac_state.rds - proportion of cells expressing [gene x cell state]
#           median_expr_state.rds - median expression of [genes x cell state]
#           avg_expr_state.rds - avg expression of [genes x cell state]
#           tfs_deg_state.rds - upregulated TFs matrix
#           pdata.comb.rds - all enriched TFs w/ ntargets and zscores matrix (for plotting)
#         Plots
#           ConnectRank_TF_Regulons_{cellstate}_{parameters}.pdf - enriched TF and ntargets in cell state
#         Tables
#           edges_{cellstate}_{parameters}.tsv - edges in TF regulon for cell state
#           nodes_{cellstate}_{parameters}.tsv - nodes in TF regulon for cell state
#           TRN_edges_{parameters}.xlsx - edges in all TRNs separated by cell state
#           TRN_nodes_{parameters}.xlsx - nodes in all TRNs separated by cell state
#           TRN_edges_combined.xlsx - edges in all TRNs 
#           TRN_nodes_combined.xlsx - nodes in all TRNs 
#

library(data.table)
library(Seurat)
library(magrittr)
library(Signac)
library(ggplot2)
library(matrixStats)
library(viridis)
#library(openxlsx)
library(stringr)
library(dplyr)
library(enrichR)
`%notin%` = Negate(`%in%`)

dirOut <- "/mnt/isilon/cscb/Projects/HubMAP/MultiomePaper/TRN_Analysis/07_TRN_Construction/"
setwd(dirOut)

## prepare data ####
## diff tfs
enriched_motifs <- readRDS("/mnt/isilon/cscb/Projects/HubMAP/MultiomePaper/TRN_Analysis/06_TFDiff/enriched_motifs_by_cell_type.RDS")
enriched_motifs$pct.df <- enriched_motifs$percent.observed - enriched_motifs$percent.background

## diff degs
#degs = read.csv(file = '/mnt/isilon/cscb/Projects/HubMAP/MultiomePaper/DataPreprocessing/01_Annotations/v6/Table_RNAMarkerGenes_All_v6.csv')
degs = readRDS('/mnt/isilon/cscb/Projects/HubMAP/MultiomePaper/TRN_Analysis/06_TFDiff/degs_by_cell_type.RDS')
setDT(degs)
degs[, 'pct.diff' := pct.1 - pct.2]
degs_down = degs[logFC < -0.25 & padj < 0.1] 
degs_up = degs[logFC > 0.25 & padj < 0.1 & pct.diff > 0]

## daps
daps =readRDS("/mnt/isilon/cscb/Projects/HubMAP/MultiomePaper/TRN_Analysis/06_TFDiff/da_peaks_by_cell_type.RDS")
# find weak peaks. Run once, F if run already.
if(T){
  seurat.obj <- readRDS("/mnt/isilon/cscb/Projects/HubMAP/MultiomePaper/DataPreprocessing/01_Annotations/v10/SeuratObjects/SEU_Final_v10_2.rds")
  mtx = seurat.obj@assays$peaks@counts
  # calculate proportion of cells with peak open for each cell type
  open.frac.pks = sapply(unique(seurat.obj$anno_cells), function(x) {
    return(rowMeans(mtx[, seurat.obj$anno_cells==x] > 0))
  })
  colnames(open.frac.pks) <- unique(seurat.obj$anno_cells)
  # find max proportion for each [peak x cell types]
  pm = rowMaxs(open.frac.pks)
  # find peaks with max proportions < 0.025
  weak.pks = rownames(mtx)[pm < 0.025]
  open.frac.pks <- as.data.frame(open.frac.pks)
  saveRDS(weak.pks, file = 'weak_peaks.rds')
  saveRDS(open.frac.pks, file = 'peak_openFrac_byState.rds')
}

# peaks with max proportions < 0.025 
weak.pks = readRDS('weak_peaks.rds')
# proportion of cells with peak open for each cell type
open.frac.pks = readRDS('peak_openFrac_byState.rds')

## filter/add TF by gene expression. Run once, F if run already.
if(T){
  mtx = seurat.obj[['RNA']]$data
  # calculate proportion of cells expressing gene for each cell type
  expr.frac.state = sapply(unique(seurat.obj$anno_cells), function(x){
    return(rowMeans(mtx[, seurat.obj$anno_cells == x] > 0))
  })
  colnames(expr.frac.state) = unique(seurat.obj$anno_cells)
  saveRDS(expr.frac.state, file = 'expr_frac_state.rds')
  
  # calculate avg expression of genes for each cell type
  expr.avg.state = sapply(unique(seurat.obj$anno_cells), function(x){
    return(rowMeans(mtx[, seurat.obj$anno_cells == x]))
  })
  colnames(expr.avg.state) = unique(seurat.obj$anno_cells)
  saveRDS(expr.avg.state, file = 'avg_expr_state.rds')
  
  # calculate median expression of genes for each cell type
  expr.median.state = sapply(unique(seurat.obj$anno_cells), function(x){
    return(sparseMatrixStats::rowMedians(mtx[, seurat.obj$anno_cells== x]))
  })
  colnames(expr.median.state) = unique(seurat.obj$anno_cells)
  rownames(expr.median.state) = rownames(mtx)
  saveRDS(expr.median.state, file = 'median_expr_state.rds')
  
  ## diff expressed TFs
  # Load TF gene name list from chromVARmotifs human_pwms_v2
  tfs = readRDS('/mnt/isilon/tan_lab/yuw1/R_work_dir/NB/MetaData/snATAC/TF/motif_id_motif_name.rds')
  names(tfs) = NULL
  # filter degs_up for TFs
  tfs.up_deg = degs_up[gene %in% tfs]
  saveRDS(tfs.up_deg, file = 'tfs_up_deg_state.rds')
}

# proportion of cells expressing [gene x cell state]
expr.frac.state = readRDS('expr_frac_state.rds')
# median expression of [genes x cell state]
expr.median.state = readRDS('median_expr_state.rds')
# avg expression of [genes x cell state]
expr.avg.state = readRDS('avg_expr_state.rds')
# upregulated TFs
tfs.up_deg = readRDS('tfs_up_deg_state.rds')

# [peak x motif] match (sparse) 
motif_pk_match = readRDS('/mnt/isilon/cscb/Projects/HubMAP/MultiomePaper/TRN_Analysis/05a_MotifScan/peak_motif_match_pv_human_pwms.rds')
motif_pk_match = as.matrix(motif_pk_match)

## controlling parameters
filtered_links = NULL
filterWeakPeak = TRUE
useDAP = TRUE ## filter peaks by daps/foldChange or by peak open fraction
useAllDEGs = TRUE ## use all DEGs or filter
useEnhancerPeakOnly = FALSE ##use promoter enhancer interaction only or include PPIs
peakFracCutoff <- 0.1 # not used when useDAP is T, filter for minimum peaks per cell state (default 0.1)
tfexprfracCutoff <- 0.1 # filter for proportion of cells in state expressing TF
enriched_motifs_pval_param <- 0.1 # pval filter for differentially expressed motifs

predicted_links = fread('/mnt/isilon/cscb/Projects/HubMAP/MultiomePaper/TRN_Analysis/05_GenePeakLink/new_regrRes4_gene_peak_links_metacell.tsv')

if(useEnhancerPeakOnly){
  predicted_links = fread('/mnt/isilon/cscb/Projects/HubMAP/MultiomePaper/TRN_Analysis/05_GenePeakLink/new_regrRes4_gene_peak_links_metacell.tsv')
}
if(filterWeakPeak) predicted_links = predicted_links[peak_name %notin% weak.pks]

## construct TRN per state ####
## provide or read your interested gene and tf lists
edges_list = nodes_list = list()
pdata_list<-list()
for(cell_state0 in colnames(open.frac.pks)){
  
  degs0 = degs_up[lineage == cell_state0]
  degs_down0 = degs_down[lineage == cell_state0]
  open.frac.pks0 = open.frac.pks[, cell_state0]
  
  # upregulated genes
  interested_genes = unique(c(degs0$gene, degs_down0$gene))
  
  ## as TF strength
  setDT(enriched_motifs)
  avg.zscore.state = subset(enriched_motifs, select = c('motif.name', 'fold.enrichment', 'cell_type'))
  avg.zscore.state0 = avg.zscore.state[cell_type == cell_state0]
  setkey(avg.zscore.state0, motif.name)
  
  interested_tfs = union(enriched_motifs[cell_type == cell_state0 & p.adjust < enriched_motifs_pval_param]$motif.name, 
                         tfs.up_deg[lineage == cell_state0]$gene)
  interested_tfs = interested_tfs[interested_tfs %notin% degs_down0$gene]  
  
  
  ## filtering peaks
  setDT(daps)
  filtered.peaks = daps[lineage == cell_state0]$peak_name
  #if(!useDAP) filtered.peaks = names(which(open.frac.pks0 > peakFracCutoff)) # NOT USED
  
  ## further filtering TF by expression
  expr.frac.state0 <- expr.frac.state[, cell_state0]
  expr.median.state0 <- expr.median.state[, cell_state0] # NOT USED
  expr.avg.state0 <- expr.avg.state[, cell_state0]
  
  # filter interested TFs for tfexprfracCutoff
  tf.expr.frac = expr.frac.state0[interested_tfs]
  tf.expr.frac = tf.expr.frac[!is.na(tf.expr.frac)]
  interested_tfs = names(which(tf.expr.frac > tfexprfracCutoff))
  
  if(length(interested_tfs) <= 5) {
    interested_tfs = intersect(names(sort(tf.expr.frac, decreasing = T))[1:10],
                               names(which(tf.expr.frac > 0.05)))
  }
  available_tfs <- intersect(interested_tfs, colnames(motif_pk_match))
  sele.tf.mat <- motif_pk_match[, available_tfs, drop = FALSE]
  sele.peaks = names(which(rowSums(sele.tf.mat > 0) > 0))
  sele.peaks = intersect(sele.peaks, filtered.peaks)
  predicted_links0 = predicted_links[peak_name %in% sele.peaks]
  predicted_links0 = predicted_links0[gene_name %in% interested_genes] 
  
  # filter links based on estimate and fdr
  predicted_links0 = predicted_links0[Estimate > 0.2 & fdr < 0.2]
  predicted_links0$cell_state = cell_state0
  filtered_links = rbind(filtered_links, predicted_links0)
  
  ## split links by tf
  tf_regulons = list()
  open.frac.pks0 = open.frac.pks[, cell_state0]
  names(open.frac.pks0) <- rownames(open.frac.pks)
  # regulon construction with TFs in available_tfs and gene peak links 
  for(TF0 in available_tfs){
    # peaks that TF binds to (thousands)
    peaks0 = names(which(sele.tf.mat[, TF0] > 0))
    # intersection with gene peak links (singles)
    ep0 = predicted_links0[peak_name %in% peaks0]
    ep0 = subset(ep0, select = c('gene_name', 'Estimate',  'fdr', 'peak_name'))
    ep0$peak_strength = open.frac.pks0[ep0$peak_name]
    #ep0 = ep0[peak_strength > 0.05]
    ep0[, 'score' := -log10(fdr)]
    ep0$TF = TF0
    ep0[, 'edge_strength' := sum(Estimate * peak_strength), by = gene_name]
    ep0[, 'Estimate' := sum(Estimate), by = gene_name]
    ep0[, 'score' := mean(score), by = gene_name]
    ep0[, 'peaks' := paste0(peak_name, collapse = ','), by = gene_name]
    ep0[, 'peak_strengths' := paste0(peak_strength, collapse = ','), by = gene_name]
    ep0[, 'npeaks' := .N, by = gene_name]
    ep0 = subset(ep0, select = c('TF', 'gene_name', 'edge_strength', 'peak_strengths',
                                 'Estimate', 'score', 'peaks', 'npeaks'))
    ## node inf
    ep0$TF_strength = avg.zscore.state0[ep0$TF]$fold.enrichment
    ep0$gene_strength = expr.avg.state0[ep0$gene_name]
    
    tf_regulons[[TF0]] = ep0[!duplicated(ep0)]
  }
  
  
  tf_regulons.comb = do.call('rbind', tf_regulons)
  
  tf_regulons.comb = tf_regulons.comb[order(-edge_strength)]
  message(paste0(cell_state0, ': ', nrow(tf_regulons.comb), ' regulons'))
  
  nodes1 = subset(tf_regulons.comb, select = c('TF', 'TF_strength'))
  nodes2 = subset(tf_regulons.comb, select = c('gene_name', 'gene_strength'))
  names(nodes1) = names(nodes2) = c('gene', 'node_strength')
  nodes1$node_strength = nodes1$node_strength/max(nodes1$node_strength)
  nodes2$node_strength = nodes2$node_strength/max(nodes2$node_strength)
  nodes1$node_type = 'TF'
  nodes2$node_type = 'gene'
  nodes2 = nodes2[gene %notin% nodes1$gene]
  nodes = rbind(nodes1, nodes2) %>% unique()
  
  #add deg information btw timepoint
  #degs_time0 = degs_time[cell_state == cell_state0] ## include up and down information
  #setkey(degs_time0, gene)
  #nodes[, 'avg_log2FC_time' := degs_time0[nodes$gene]$avg_log2FC]
  #nodes[is.na(avg_log2FC_time)]$avg_log2FC_time = 0
  
  if(useDAP) {
    tf_regulon_fname = paste0('MetaData/edges_', gsub("/","-",cell_state0), '_useDAPs.tsv')
    nodes_fname = paste0('MetaData/nodes_', gsub("/","-",cell_state0), '_useDAPs.tsv')
    tf_rank_fname = paste0('MetaData/ConnectRank_TF_regulons_', gsub("/","-",cell_state0), '_useDAPs.pdf')
  }else{
    tf_regulon_fname = paste0('MetaData/edges_', gsub("/","-",cell_state0), '_peakFracCutoff', peakFracCutoff,  '.tsv')
    nodes_fname = paste0('MetaData/nodes_', gsub("/","-",cell_state0), '_peakFracCutoff', peakFracCutoff, '.tsv')
    tf_rank_fname = paste0('MetaData/ConnectRank_TF_regulons_', gsub("/","-",cell_state0), '_peakFracCutoff', peakFracCutoff, '.pdf')
    
  }
  
  if(!useEnhancerPeakOnly){
    tf_regulon_fname = gsub('.tsv', '_IncludePPI.tsv', tf_regulon_fname)
    nodes_fname = gsub('.tsv', '_IncludePPI.tsv', nodes_fname)
    tf_rank_fname = gsub('.pdf', '_IncludePPI.pdf', tf_rank_fname)
  }
  if(useAllDEGs)  {
    tf_regulon_fname = gsub('.tsv', '_useAllDEGs.tsv', tf_regulon_fname)
    nodes_fname = gsub('.tsv', '_useAllDEGs.tsv', nodes_fname)
    tf_rank_fname = gsub('.pdf', '_useAllDEGs.pdf', tf_rank_fname)
  }
  tf_regulons.comb$cell_state = cell_state0
  nodes$cell_state = cell_state0
  write.table(tf_regulons.comb, file = tf_regulon_fname,
              sep = '\t', row.names = F, quote = F)
  write.table(nodes, file = nodes_fname,
              sep = '\t', row.names = F, quote = F)
  edges_list[[cell_state0]] = tf_regulons.comb
  nodes_list[[cell_state0]] = nodes
  #plot tf ranking
  pdata = data.table('TF' = names(sort(table(tf_regulons.comb$TF))),
                     'nTargets' = as.numeric(sort(table(tf_regulons.comb$TF))))
  pdata$TF = factor(pdata$TF, levels = names(sort(table(tf_regulons.comb$TF))))
  pdata_list[[cell_state0]]<-pdata
  p1 <- ggplot(data = pdata, aes(x = TF, y = nTargets, fill = nTargets)) + geom_bar(stat = 'identity') + coord_flip() +
    theme_classic() + scale_fill_viridis_c(option = "magma") + ggtitle(cell_state0) + xlab('')
  
  ggsave(p1, filename = tf_rank_fname, device = 'pdf', width = 5, height = 2 * ceiling(nrow(pdata)/20))
}

top5_combined <- rbindlist(
  lapply(pdata_list, function(dt) dt[order(-nTargets)][1:5]),
  use.names = TRUE,
  fill = TRUE,
  idcol = "source_table"
)

saveRDS(top5_combined, 'MetaData/top5_combined.RDS')

if(useDAP) {
  filtered_ep_file = 'MetaData/filtered_regrRes4_gene_peak_links_metacell_useDAPs_ep.tsv'
}else{
  filtered_ep_file = paste0('MetaData/filtered_regrRes4_gene_peak_links_metacell_peakFracCutoff',
                            peakFracCutoff, '_ep.tsv')
}
if(!useEnhancerPeakOnly) {
  filtered_ep_file = gsub('ep.tsv', 'IncludePPI.tsv', filtered_ep_file, fixed = T)
}
if(useAllDEGs)  filtered_ep_file = gsub('.tsv', '_useAllDEGs.tsv', filtered_ep_file)

fwrite(filtered_links, file = filtered_ep_file, sep = '\t')

edge_file = 'MetaData/TRN_edges.RDS'
node_file = 'MetaData/TRN_nodes.RDS'
if(useDAP){
  edge_file = 'MetaData/TRN_edges_useDAPs.RDS'
  node_file = 'MetaData/TRN_nodes_useDAPs.RDS'
}
names(edges_list) <- gsub("Ba/Eo/Ma", "Ba-Eo-Ma", names(edges_list))
names(nodes_list) <- gsub("Ba/Eo/Ma", "Ba-Eo-Ma", names(nodes_list))
saveRDS(edges_list, file = edge_file)
saveRDS(nodes_list, file = node_file)

edges_combined = do.call('rbind', edges_list)
nodes_combined = do.call('rbind', nodes_list)

write.csv(edges_combined, file = 'MetaData/TRN_edges_combined.csv')
write.csv(nodes_combined, file = 'MetaData/TRN_nodes_combined.csv')
# edges_combined <- read.csv('MetaData/TRN_edges_combined.csv', header = T, row.names = "X")
# nodes_combined <- read.csv('MetaData/TRN_nodes_combined.csv', header = T, row.names = "X")

#code below is not necessary to generation of TRNs, just some plots to look at
## dot plot of all top tfs based on #targets ####
pdata.comb = NULL
sele.tfs = NULL
for(cell_state1 in colnames(expr.frac.state)){
  
  tf_regulon_file = paste0('MetaData/edges_',
                           cell_state1, '_useDAPs_IncludePPI_useAllDEGs', '.tsv')
  if(cell_state1 == 'Ba/Eo/Ma') tf_regulon_file = paste0("MetaData/edges_Ba-Eo-Ma_useDAPs_IncludePPI_useAllDEGs.tsv")
  if(!file.exists(tf_regulon_file)) next
  tf_regulons = fread(tf_regulon_file)
  
  pdata = subset(tf_regulons, select = c(TF, gene_name, TF_strength)) %>% unique()
  names(pdata)[3] = 'zscore_avg_diff'
  pdata[, 'nTarget' := .N, by = TF]
  pdata$N = length(unique(pdata$gene_name))
  pdata[, 'frac_target' := nTarget/N]
  pdata = subset(pdata, select = c(TF, frac_target, zscore_avg_diff, N)) %>% unique()
  pdata = pdata[zscore_avg_diff > 0]
  pdata = pdata[order(-frac_target)]
  pdata$state = cell_state1
  pdata.comb = rbind(pdata.comb, pdata)
  
  #pdata = pdata[1:min(15, nrow(pdata))]
  pdata = pdata[frac_target > 0.2]
  sele.tfs = union(sele.tfs, pdata$TF)
  
}
pdata.comb = pdata.comb[TF %in% sele.tfs]
pdata.comb[zscore_avg_diff > 4]$zscore_avg_diff = 4

pdata.comb = pdata.comb[order(state)]

pdata.comb$state = factor(pdata.comb$state)

pdata.comb$TF = factor(pdata.comb$TF, levels = rev(unique(pdata.comb$TF)))

ph <- ggplot(data = pdata.comb, aes(x = state, y = TF, color = zscore_avg_diff)) +
  geom_point(aes(size = frac_target)) +
  scale_color_viridis_c(option = "C") + theme_bw() +
  ggtitle('') + theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = '', y = '') +
  guides(color=guide_legend(title="diff.chromvar.zscore"),
         size=guide_legend(title="targets.coverage"))
ph
ggsave(ph, filename = 'MetaData/dotplot_TFs_allStates.pdf',
       device = 'pdf', width = 4, height = 10)

saveRDS(pdata.comb, "MetaData/pdata.comb.RDS")


# states <- unique(pdata.comb$state)
# state_groups <- split(states, rep(1:5, c(6, 6, 6, 7, 7)))
# group1_states <- state_groups[[1]]
# pdata.sub <- pdata.comb[pdata.comb$state %in% group1_states, ]
# pdata.sub$state <- factor(pdata.sub$state, levels = group1_states)
# pdata.sub$TF <- factor(pdata.sub$TF, levels = rev(unique(pdata.sub$TF)))
# 
# ph1 <- ggplot(data = pdata.sub, aes(x = TF, y = state, color = zscore_avg_diff)) +
#   geom_point(aes(size = frac_target)) +
#   scale_color_viridis_c(option = "C") +
#   scale_size(range = c(0.5, 4)) +  # Reduce max point size
#   theme_bw() +
#   theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
#   labs(x = '', y = '') +
#   guides(color = guide_legend(title = "diff.chromvar.zscore"),
#          size = guide_legend(title = "targets.coverage")) +
#   ggtitle("TF Regulon Dotplot (Group 1)")
# ph1
# 
# df<-enriched_motifs
# df$pct.diff<-df$percent.observed-df$percent.background
# ggplot(data = df, aes(x = cell_type, y = motif.name, color = fold.enrichment)) +
#   geom_point(aes(size = pct.diff)) +
#   scale_color_viridis_c(option = "C") +
#   scale_size(range = c(0.5, 4)) +  # Reduce max point size
#   theme_bw() +
#   theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
#   labs(x = '', y = '') +
#   guides(color = guide_legend(title = "Fold Enrichment"),
#          size = guide_legend(title = "Differential Expression")) +
#   ggtitle("TF Dotplot")

print("=====================================================")
print("====    07 TRN Construction Cell Type Complete   ====")
print("=====================================================")
