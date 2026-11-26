# FOR MSCs ONLY
# 05_TRN_Analysis_GenePeakLink_MSC.R -- Uses metacells to create genes and peak links. 
# Identifies candidate peaks for each gene based on genomic distance 
# (distal dist) between gene and peak midpoint. Performs linear regressions 
# predicting gene expression from candidate peaks accessibility. 
# Filter for significant links using fdr and effect size. The effect size is 
# a measure of the effect a peak has on its linked gene. This script returns 
# a tsv with all the predicted links.
# Parameters - distal dist, fdr, effect size
#      
#     Input:
#       Annotated seurat object
#       Metacells from 04_TRN_Cell_Type_Metacells
#     Output: 
#         Tables
#           new_regrRes4_gene_peak_links_metacell.tsv -- tsv with all predicted links
#

print("=========================================================")
print("=======    05 TRN Gene Peak Link MSC start      =========")
print("=========================================================")
`%notin%` = Negate(`%in%`)
library(readr)
library(parallel)
library(patchwork)
library(Signac)
library(Seurat)
library(data.table)
library(magrittr)
library(Matrix)
library(matrixStats)
library(EnsDb.Hsapiens.v86)
library(BSgenome.Hsapiens.UCSC.hg38)
library(tidyverse)
library(biomaRt)

dirOut <- "/mnt/isilon/cscb/Projects/HubMAP/MultiomePaper/TRN_Analysis/05_GenePeakLink_MSC/"
setwd(dirOut)
dirMetaCells <- "/mnt/isilon/cscb/Projects/HubMAP/MultiomePaper/TRN_Analysis/04_MetacellsOut_MSC/metacells/"

# params
getMap_distal_dist = 5e5 # distal dist in get_gene2peak_map
rfreq_peak <- 0.02 # Min required average peak frequency in any cluster
rfreq_activity <- 0.02 # Min required freq of an activity score for each gene in any cluster
rfreq_gene <- 0.02 # Min required average gene expression frequency in any cluster

# inputs
coembed <- readRDS("/mnt/isilon/cscb/Projects/HubMAP/MultiomePaper/MesenchymalCells/Version10/MSCs_CytoTRACE_computed.RDS")
annotations <- GetGRangesFromEnsDb(ensdb = EnsDb.Hsapiens.v86)
seqlevelsStyle(annotations) <- "UCSC" # Match genome style
genome(annotations) <- "hg38" # Set the genome version


# get genes from coembed and combine with biomaRt coords
genes <- rownames(coembed[["RNA"]])
mart <- useMart("ensembl", dataset="hsapiens_gene_ensembl")
geneMart <- getBM(
    attributes = c("hgnc_symbol","chromosome_name","start_position","end_position","strand"),
    filters = "hgnc_symbol",
    values = genes,
    mart=mart
)
geneMart <- geneMart[!duplicated(geneMart$hgnc_symbol),]

# Explore lost genes from getting coordinates
lostGenes <- genes[genes %notin% geneMart$hgnc_symbol] # Genes in RNA without coordinates

# Format Gene Coordinates
gene.dt <- data.table(gene_name = geneMart$hgnc_symbol,
                       chr = geneMart$chromosome_name,
                       start = geneMart$start_position,
                       end = geneMart$end_position,
                       strand = geneMart$strand)
setkey(gene.dt,gene_name)

# Get peaks names and coordinates from coembed
peaks.dt <- data.table(peak_name = rownames(coembed[["peaks"]]), 
                       chr = as.character(seqnames(granges(coembed[["peaks"]]))), 
                       start = start(granges(coembed[["peaks"]])), 
                       end = end(granges(coembed[["peaks"]])))
peaks.dt[,chr := gsub("chr","",chr)]
setkey(peaks.dt, peak_name)

## construct binary matrix indicating peaks within distance of gene
#  @param gene.dt - data.table including cols gene_name, chr, start, end
#  @param peaks.dt - data.table including cols peak_names, chr, start, end
#  @param distal_dist - distance to link peaks and genes (default 2e5)
#  @return gene2peak.map - binary matrix [gene x peak] indicating peak is within dist of gene  
get_gene2peak_map <- function(gene.dt, peaks.dt, distal_dist=getMap_distal_dist){
  
  ## for each gene, get the corresponding peaks
  gene2peaks = lapply(gene.dt$gene_name, function(x){
    
    # Gene coordinates
    chr0 = gene.dt[x]$chr 
    start0 = gene.dt[x]$start
    end0 = gene.dt[x]$end
    
    # Peaks on gene chromosome
    peaks0 = peaks.dt[chr == chr0,] 
    
    # Peaks within "distal_dist" of gene calculated as distance between gene and peak midpoints
    peaks0 = peaks0[abs(start/2 + end/2 - start0/2 - end0/2) <= distal_dist,]
   
    return(peaks0$peak_name)
    })
  # Assign gene_name to each list of peaks within distance
  names(gene2peaks) <- gene.dt$gene_name
  
  # Calculate number of peaks related to each gene
  lens <- sapply(gene2peaks,length)

  # Get gene names with at least 1 connected peak
  genes.f <- names(which(lens > 0))
  lens = lens[lens > 0]
  
  # construct overlap matrix
  gene2peaks.dt <- data.table('gene' = rep(genes.f, lens),  #Replicate each gene for eack peak connected to it
                              'peak' = do.call('c', lapply(genes.f, 
                                                           function(x) gene2peaks[[x]])))  # get corresponding peaks and combine for gene
  upeaks = sort(unique(gene2peaks.dt$peak))
  gene2peaks.dt[, 'id1' := which(genes.f == gene), by = gene]
  gene2peaks.dt[, 'id2' := which(upeaks == peak), by = peak]
  gene2peak.map <- sparseMatrix(i = gene2peaks.dt$id1,
                                j = gene2peaks.dt$id2,
                                dimnames = list(genes.f, upeaks))
  gene2peak.map = gene2peak.map * 1
  
  return(gene2peak.map)
}
# gene2peak.map <- get_gene2peak_map(gene.dt,peaks.dt,distal_dist=2e5) #For testing

## preparing inputs just need to do one time
# if F, already done
if(T){
  message("Filtering start")
  sampleNames = unique(coembed$orig.ident)
  doCombine = T # just run this once
  metacell.rna.mtx = metacell.atac.mtx <- list()
  if(doCombine){
    for(sampleName in sampleNames){
      file1 = paste0(dirMetaCells,'TRN_step1_rna_by_cell_type_',
                     sampleName, '.csv')
      if(!file.exists(file1)) next
      tmp1 <- read.csv(file1, row.names=1)
      tmp2 <- read.csv(paste0(dirMetaCells,'TRN_step1_atac_by_cell_type_',
                              sampleName, '.csv'),row.names=1)
      colnames(tmp1) <- sub("^X", "", colnames(tmp1))
      colnames(tmp2) <- sub("^X", "", colnames(tmp2))
      metacell.rna.mtx[[sampleName]] = tmp1
      metacell.atac.mtx[[sampleName]] = tmp2
    }
  }
  
  metacell.rna.mtx = do.call('cbind', metacell.rna.mtx)
  metacell.atac.mtx = do.call('cbind', metacell.atac.mtx)
  dim(metacell.rna.mtx)
  dim(metacell.atac.mtx)
  
  ## filter the features of metacells ####
  # filter out peaks that accessible in max 2% of any cell state
  # percent of cells with peaks > 0 in each cell state
  peaks.mean.ctype <- sapply(unique(coembed$anno_cells), function(x){
    rowMeans(coembed@assays$peaks@counts[, coembed$anno_cells == x] > 0)
  })
  rmax = apply(peaks.mean.ctype, 1,  max)
  summary(rmax)
  filtered.peaks = names(which(rmax > rfreq_peak))
  # check that all filtered peaks are in metacell atac
  all(filtered.peaks %in% rownames(metacell.atac.mtx))
  metacell.atac.mtx = metacell.atac.mtx[rownames(metacell.atac.mtx) %in% filtered.peaks, ]
  
  ## Create sele.genes list as filtered intersection of Activity and GEX
  ##focus on sele.genes
  activity.matrix=coembed[["Activity"]]                                         
  sele.genes = intersect(rownames(metacell.rna.mtx), rownames(activity.matrix)) 
  
  ## filter genes by gene activity 
  # filter out genes with activity in max 2% of any cell state
  # percent of cells with activity > 0 in each cell state
  activity.mean.ctype <- sapply(unique(coembed$anno_cells), function(x){
    rowMeans(coembed@assays$Activity@counts[, coembed$anno_cells == x] > 0)
  })
  rmax = apply(activity.mean.ctype, 1,  max)
  summary(rmax)
  filtered.genes = names(which(rmax > rfreq_activity))
  sele.genes = intersect(sele.genes, filtered.genes)
  
  # filter genes by expression
  mtx = coembed[['RNA']]$counts
  # percent of cells with gex > 0 in each cell state
  mtx.ctype = sapply(unique(coembed$anno_cells), function(x) rowMeans(mtx[, coembed$anno_cells == x] > 0) )
  mfreq_gene = rowMaxs(mtx.ctype)
  sele.genes = intersect(sele.genes, rownames(mtx)[mfreq_gene > rfreq_gene])
  
  # check all selected genes are in gene.dt
  all(sele.genes %in% gene.dt$gene_name)
  sele.genes[sele.genes %notin% gene.dt$gene_name]
  # check all filtered peaks are in peaks.dt
  all(filtered.peaks %in% peaks.dt$peak_name)
  filtered.peaks[filtered.peaks %notin% peaks.dt$peak_name]
  
  # Prep genes                                                                
  gene2peak.map <- get_gene2peak_map(gene.dt = gene.dt[gene_name %in% sele.genes],
                                     peaks.dt = peaks.dt[peak_name %in% filtered.peaks], 
                                     distal_dist = getMap_distal_dist)
  
  peaks.used = colnames(gene2peak.map)
  genes.used = rownames(gene2peak.map)
  
  metacell.rna.mtx = metacell.rna.mtx[genes.used, ]
  metacell.atac.mtx = metacell.atac.mtx[peaks.used, ]
  
  save(metacell.rna.mtx, metacell.atac.mtx, gene2peak.map,
       file = paste0(dirOut,'rna_atac_metacell_matrices.RData'))
  message("Filtering done")
}

### do regression gene by gene ####
load(paste0(dirOut,'rna_atac_metacell_matrices.RData'))
genes.used = rownames(metacell.rna.mtx)
peaks.used = rownames(metacell.atac.mtx)

metacells.mtx = rbind(metacell.rna.mtx, metacell.atac.mtx)
metacells.df = data.frame(t(metacells.mtx))
pnames = names(metacells.df)[-c(1:length(genes.used))]
pnames = gsub('.', '-', pnames, fixed = T)
names(metacells.df)[c(1:length(genes.used))] = genes.used
names(metacells.df)[-c(1:length(genes.used))] = pnames

## do it in parallel
runParallel = FALSE 
stime = Sys.time()
if(runParallel){
  regress_function <- function(gene0) {
    peaks = names(which(gene2peak.map[gene0, ] == 1))
    data <- subset(metacells.df, select = c(gene0, peaks))
    names(data)[1] = 'y'
    model <- lm(y ~ -1 + ., data=data)
    return(coef(summary(model)))
  }
  # Use the mclapply function to perform the regressions in parallel
  ncores = detectCores() - 1
  regr_list <- mclapply(genes.used,  FUN = regress_function, 
                        mc.cores = ncores)
  message(paste('#cores:', ncores))
  names(regr_list) = genes.used
  
}else{ 
  curate_dataList = list()
  for(gene0 in genes.used){
    peaks = names(which(gene2peak.map[gene0, ] == 1))
    data <- subset(metacells.df, select = c(gene0, peaks))                    
    #data <- subset(metacells.df,select=gene0)
    names(data)[1] = 'y'
    curate_dataList[[gene0]] = data
  }
  
  regr_list = list()
  for(x in sort(genes.used)){
    rdata <- curate_dataList[[x]]
    regr_list[[x]] <- coef(summary(lm(y ~ . -1, data = rdata)))
  }
}
etime = Sys.time()
etime-stime
saveRDS(regr_list,paste0(dirOut,"regrRes4ep_prediction_metacell.rds"))

## summarize and filter links ####
# params
estimate_param <- 0.05
fdr_param <- 0.2

regr_list = readRDS(paste0(dirOut,"regrRes4ep_prediction_metacell.rds"))
regr.sum <- lapply(names(regr_list), function(t){
  x = regr_list[[t]]
  x = x[, c(1, 4), drop = F]
  x = data.frame(x)
  x = data.table(x, keep.rownames = T)
  x$gene_name = t
  return(x)
})

regr.sum = do.call('rbind', regr.sum)
names(regr.sum)[c(1, 3)] = c('peak_name', 'P_value')
regr.sum[, 'p_val_bonf' := pmin(1, P_value*nrow(regr.sum))]
regr.sum$fdr = p.adjust(regr.sum$P_value, method = 'fdr')

regr.sum$peak_name = sapply(regr.sum$peak_name, function(x) gsub('`', '', x, fixed = T)  )
#predicted_links = regr.sum[P_value < 0.01 & abs(Estimate) > 0.05 & grepl(peak_name, pattern = '^chr')]
predicted_links = regr.sum[fdr < fdr_param & abs(Estimate) > estimate_param & grepl(peak_name, pattern = '^chr')]


fwrite(predicted_links, file = paste0(dirOut,'new_regrRes4_gene_peak_links_metacell.tsv'),
       sep = '\t')
#predicted_links <- read.table("new_regrRes4_gene_peak_links_metacell.tsv", header = T)

print("=========================================================")
print("=======    05 TRN Gene Peak Link MSC Complete   =========")
print("=========================================================")
