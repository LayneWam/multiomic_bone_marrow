# 05a_TRN_Motif_Scan.R
# Takes the metacells from 04_TRN_Cell_Type_Metacells and performs a motif match 
# against the humans pwms v2 database using motifmatchr. The main parameter is
# the pval threshold of the returned matches.
#      
#     Input:
#       Metacells from 04_TRN_Cell_Type_Metacells
#     Output: 
#         Objects
#           peak_motif_match_pv_human_pwms_{version}.rds
#

library(chromVARmotifs)
library(motifmatchr)
library(BSgenome.Hsapiens.UCSC.hg38)
library(data.table)
library(GenomicRanges)

dirOut <- "/mnt/isilon/cscb/Projects/HubMAP/MultiomePaper/TRN_Analysis/05a_MotifScan_MSC/"
setwd(dirOut)
metacellPath <- "/mnt/isilon/cscb/Projects/HubMAP/MultiomePaper/TRN_Analysis/04_MetacellsOut_MSC/metacells/"

## ----
## PARAMETERS
pv.cutoff <- 5e-05 #pval threshold

atac_files <- list.files(path = metacellPath, pattern = "atac", recursive = TRUE, full.names = TRUE)
all_rownames <- c()

# Read in pre-calculated metacells
for (file in atac_files) {
  message("Reading: ", file)
  
  # Try to read as CSV or tab-delimited = df is
  df <- tryCatch({
    read.csv(file, row.names = 1)
  }, 
  error = function(e_csv) {
    tryCatch({
      read.table(file, header = TRUE, row.names = 1)
    }, 
    error = function(e_table) {
      message("Failed to read file: ", file)
      return(NULL)
    })
  })
  
  # Add entries to all_rownames
  if (!is.null(df)) {
    all_rownames <- c(all_rownames, row.names(df))
  }
}

peaks <- unique(all_rownames) # Get only unique peaks, remove repeated peaks in metacells
print(length(peaks))

# Get peak start and end points
pks = data.table(tidyr::separate(data = data.table('peak_name' = peaks),
                                 col = 'peak_name', into = c('chr', 'start', 'end'),
                                 remove = F))
pks$start = as.integer(pks$start)
pks$end = as.integer(pks$end)
setkey(pks, chr, start)

# Make a set of peaks
peaks <- GenomicRanges::GRanges(seqnames = pks$chr,
                                ranges = IRanges::IRanges(start = pks$start,
                                                          end = pks$end))
# Make a set of motifs
motif_ix <- matchMotifs(human_pwms_v2, peaks, 
                        genome = BSgenome.Hsapiens.UCSC.hg38,
                        p.cutoff = pv.cutoff)
motif_name = motif_ix@colData$name
pk_inf = motif_ix@rowRanges
motif_pk_match <- motif_ix@assays@data$motifMatches
rownames(motif_pk_match) = paste0(pk_inf@seqnames, '-', pk_inf@ranges)
names(motif_name) = NULL
colnames(motif_pk_match) = motif_name     

saveRDS(motif_pk_match, file = paste0("peak_motif_match_pv_human_pwms.rds"))
motif_pk_match <- readRDS("peak_motif_match_pv_human_pwms.rds")


print("=====================================================")
print("=========    05a TRN Motif Scan Complete   ==========")
print("=====================================================")