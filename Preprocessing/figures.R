library(tidyverse)
library(Seurat)
library(Signac)

setwd("/mnt/isilon/tan_lab/lamw2")

gene_markers <- read.csv("gene_markers.csv")

seurat.obj <- readRDS("SeuratObjects/rpca_annotated.rds")
Idents(seurat.obj) <- "predicted.MSC_refmap"

#cell type list
lymphoid <- c("CD4+ T-Cell", "CD8+ T-Cell", "Pre-B", "Pro-B", "Pre-Pro B", "Mature B", "Plasma Cell", "NK cells", "CLP")
endothelial <- c("AEC", "SEC")
myeloid <- c("Ba/Eo/Ma", "Monocyte", "Early Myeloid Progenitor", "Late Myeloid", "Neutrophil","Macrophages", "GMP", "Cycling DCs","pDC")
megE <- c("MEP", "Erythroblast", "Late Erythroid", "RBC", "Megakaryocyte")
msc <- c("Fibro-MSC", "APOD+ MSC", "Osteoblast", "THY1+ MSC", "Adipo-MSC", "Osteo-MSC")
hspc <- c("HSC", "MPP", "Cycling HSPC")

assign_tissue <- function(cell_type){
  case_when(
    cell_type %in% lymphoid ~ "Lymphoid",
    cell_type %in% endothelial ~ "Endothelial",
    cell_type %in% myeloid ~ "Myeloid",
    cell_type %in% megE ~ "Meg/E",
    cell_type %in% msc ~ "MSC",
    cell_type %in% hspc ~ "HSPC",
    cell_type == "VSMC" ~ "VSMC", 
    TRUE ~ NA,
  )
}

df <- as.data.frame(table(seurat.obj$sample, seurat.obj$predicted.MSC_refmap))
colnames(df) <- c("sample", "cell_type", "freq")
df <- df %>%
  mutate(tissue = sapply(cell_type, assign_tissue)) %>%
  group_by(tissue) %>%
  mutate(tissue_freq = sum(freq)) %>%
  ungroup()


p1 <- ggplot(df, aes(fill=tissue, y=freq, x=sample)) + 
  geom_bar(position="fill", stat="identity") +
  theme_minimal() + 
  theme(axis.title.x=element_blank(), axis.title.y = element_blank()) + 
  theme(axis.text.x = element_text(angle = 45, vjust = 0.7, hjust = 0.5)) + 
  NoLegend()
p2 <- ggplot(df, aes(x=reorder(tissue, -tissue_freq), y=freq, fill=tissue)) +
  geom_bar(stat="identity") +
  theme_minimal() + 
  theme(axis.title.x=element_blank(), axis.title.y = element_blank()) + 
  theme(axis.text.x = element_text(angle = 45, vjust = 0.7, hjust = 0.5))
p1 + p2 & theme(text = element_text(size = 18))


#find top 5 genes for each cell type
top <- gene_markers %>% 
  group_by(cluster) %>%
  arrange(desc(avg_log2FC)) %>%
  slice_head(n=5) %>%
  ungroup()

#dotplot of marker genes in all cell types
lymph_markers <- top %>% 
  filter(cluster %in% lymphoid) %>%
  pull(gene) %>%
  unique()
msc_markers <- top %>% 
  filter(cluster %in% msc) %>%
  pull(gene) %>%
  unique()
hspc_markers <- top %>%
  filter(cluster %in% hspc) %>%
  pull(gene) %>%
  unique()
endo_markers <- top %>%
  filter(cluster %in% endothelial) %>%
  pull(gene) %>%
  unique()
vsmc_markers <- top %>%
  filter(cluster == "VSMC") %>%
  pull(gene) %>%
  unique()
myel_markers <- top %>%
  filter(cluster %in% myeloid) %>%
  pull(gene) %>%
  unique()
megE_markers <- top %>%
  filter(cluster %in% megE) %>%
  pull(gene) %>%
  unique()

p9 <- DotPlot(seurat.obj, features = lymph_markers, idents = lymphoid) + 
  coord_flip() + 
  theme_minimal() + 
  theme(axis.text.x = element_text(angle = 45, vjust = 0.5, hjust = 0.5)) + 
  ggtitle("Lymphoid")
p3 <- DotPlot(seurat.obj, features = msc_markers, idents = msc) + 
  coord_flip() + 
  theme_minimal() + 
  theme(axis.text.x = element_text(angle = 45, vjust = 0.5, hjust = 0.5)) + 
  ggtitle("MSC")
p4 <- DotPlot(seurat.obj, features = hspc_markers, idents = hspc) + 
  coord_flip() + 
  theme_minimal() + 
  ggtitle("HSPC")
  theme(axis.text.x = element_text(angle = 45, vjust = 0.5, hjust = 0.5))
p5 <- DotPlot(seurat.obj, features = endo_markers, idents = endothelial) + 
  coord_flip() + 
  theme_minimal() + 
  theme(axis.text.x = element_text(angle = 45, vjust = 0.5, hjust = 0.5)) + 
  ggtitle("Endothelial")
p6 <- DotPlot(seurat.obj, features = vsmc_markers, idents = "VSMC") + 
  coord_flip() + 
  theme_minimal() + 
  theme(axis.text.x = element_text(angle = 45, vjust = 0.5, hjust = 0.5))
p7 <- DotPlot(seurat.obj, features = myel_markers, idents = myeloid) + 
  coord_flip() + 
  theme_minimal() + 
  ggtitle("Myeloid") + 
  theme(axis.text.x = element_text(angle = 45, vjust = 0.5, hjust = 0.5))
p8 <- DotPlot(seurat.obj, features = megE_markers, idents = megE) + 
  coord_flip() + 
  theme_minimal() + 
  ggtitle("Megakaryocyte/Erythroid") + 
  theme(axis.text.x = element_text(angle = 45, vjust = 0.5, hjust = 0.5))
image_name <- paste0("Figures/markers.pdf")
pdf(image_name, width=8, height = 6)
print(p1 + p2)
print(p9)
print(p3)
print(p4)
print(p5)
print(p6)
print(p7)
print(p8)
dev.off()

