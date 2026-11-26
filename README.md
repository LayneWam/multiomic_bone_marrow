# Bone Marrow Single-Cell Multiome (scRNA + scATAC) Analysis

Analysis code for 10x Genomics Multiome (joint gene expression + chromatin accessibility) data from human bone marrow samples (HuBMAP). The repository is organized as a tree. A shared **preprocessing and annotation** stage produces the annotated Seurat object, which then feeds three independent downstream analyses:

1. **Preprocessing and annotation:** MACS2 peak re-calling with [scATAC-pro](https://github.com/tanlabcode/scATAC-pro), QC, doublet removal, integration, reference mapping to the GSE253355 Normal Bone Marrow Atlas, and manual fine-grained annotation
2. **Cell–cell communication:** MSC → HSPC signaling with CellChat and CytoTalk
3. **Trajectory analysis:** MSC differentiation trajectories with Monocle 3 and Slingshot
4. **Transcriptional regulatory networks (TRNs):** cell-type-specific TF → target gene networks built from gene–peak links and TF motifs, and key TF ranking

Analyses 2–4 depend only on the outputs of stage 1, not on each other, and can be run in any order.

## Pipeline overview

```
Cell Ranger ARC outputs
│
▼
1. PREPROCESSING AND ANNOTATION
   job_scatacpro             MACS2 peak re-calling
   process.R (part 1)        QC, filtering, WNN
   removeDoublets.R          DoubletFinder
   process.R (part 2)        QC plots, per-sample reference mapping
   integrate_rna.R           RPCA integration
   process.R (part 3)        reference mapping of integrated object
   ├── markers.R, generate_cell_stats.R, figures.R
   └── manual fine-grained annotation
│
▼
SEU_Final (annotated object)
├── 2. CELL–CELL COMMUNICATION
│      ├── CellChat           cellchat_v3.R
│      └── CytoTalk           01_runCytotalk.R → 02_plotCytotalk.R, 03_analyze_Cyto.R
│
├── 4. TRN ANALYSIS (whole dataset)
│      04 → 05 / 05a / 06 → 07
│
└── MSCs_Final (MSC subset)
       ├── 3. TRAJECTORY ANALYSIS
       │      ├── Monocle 3   MSC_Monocle3_v3.R
       │      └── Slingshot   MSC_Slingshot.R
       │
       └── 4. TRN ANALYSIS (MSC only)
              04 → 05 / 05a / 06 → 07 → 08 key TF ranking
```

| Analysis | Folder | Scripts | Input object |
|---|---|---|---|
| 1. Preprocessing and annotation | `preprocessing/` | `job_scatacpro`, `process.R`, `removeDoublets.R`, `integrate_rna.R`, `markers.R`, `generate_cell_stats.R`, `figures.R` | Cell Ranger ARC outputs |
| 2. Cell–cell communication | `cell_communication/` | `cellchat_v3.R`; `01_runCytotalk.R`, `02_plotCytotalk.R`, `03_analyze_Cyto.R` | `SEU_Final` |
| 3. Trajectory analysis | `trajectory/` | `MSC_Monocle3_v3.R`, `MSC_Slingshot.R` | `MSCs_Final` |
| 4. TRN analysis | `trn/` | `04_`–`07_` scripts (whole-dataset and `_MSC` versions), `08_key_TFs_combined_and_visualization.R` | `SEU_Final` and `MSCs_Final` |

## Requirements

### Software
- SLURM scheduler and Singularity
- [scATAC-pro](https://github.com/tanlabcode/scATAC-pro) v1.5.1 Singularity image (`scatac-pro_1.5.1.sif`)
- R (≥ 4.3 recommended; Seurat v5 is required for `JoinLayers` and layer access)

### R packages

| Analysis | CRAN | Bioconductor | GitHub |
|---|---|---|---|
| All | Seurat (v5), Signac, data.table, magrittr, ggplot2, patchwork, tidyverse, dplyr, Matrix | EnsDb.Hsapiens.v86, BSgenome.Hsapiens.UCSC.hg38 | |
| 1. Preprocessing | forcats, harmony | edgeR | [DoubletFinder](https://github.com/chris-mcginnis-ucsf/DoubletFinder) |
| 2. Cell–cell communication | DiagrammeR, future | | [CellChat](https://github.com/jinworks/CellChat), [CytoTalk](https://github.com/tanlabcode/CytoTalk), [liana](https://github.com/saezlab/liana) |
| 3. Trajectory | RColorBrewer | slingshot | [monocle3](https://github.com/cole-trapnell-lab/monocle3), [SeuratWrappers](https://github.com/satijalab/seurat-wrappers) |
| 4. TRN | WGCNA, hdWGCNA, matrixStats, viridis, igraph, enrichR, readr | biomaRt, GenomicRanges, motifmatchr, TFBSTools, sparseMatrixStats | [chromVARmotifs](https://github.com/GreenleafLab/chromVARmotifs), [presto](https://github.com/immunogenomics/presto) |

```r
install.packages(c("Seurat", "Signac", "data.table", "magrittr", "ggplot2", "patchwork",
                   "tidyverse", "Matrix", "forcats", "harmony", "DiagrammeR", "future",
                   "RColorBrewer", "WGCNA", "hdWGCNA", "matrixStats", "viridis",
                   "igraph", "enrichR", "readr"))
BiocManager::install(c("EnsDb.Hsapiens.v86", "BSgenome.Hsapiens.UCSC.hg38", "edgeR",
                       "biomaRt", "slingshot", "GenomicRanges", "motifmatchr",
                       "TFBSTools", "sparseMatrixStats"))
remotes::install_github(c("chris-mcginnis-ucsf/DoubletFinder", "jinworks/CellChat",
                          "tanlabcode/CytoTalk", "saezlab/liana",
                          "cole-trapnell-lab/monocle3", "satijalab/seurat-wrappers",
                          "GreenleafLab/chromVARmotifs", "immunogenomics/presto"))
```

### Input data
- **Cell Ranger ARC** output per sample (`outs/`), containing `filtered_feature_bc_matrix.h5`, `atac_possorted_bam.bam` and `atac_fragments.tsv.gz`
- **scATAC-pro config**: `Config/configure_user.txt`
- **Reference atlas**: `GSE253355_Normal_Bone_Marrow_Atlas_Seurat_SB_v2.rds` ([GEO: GSE253355](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE253355))
- **TF name list**: `motif_id_motif_name.rds`, the TF names of the chromVARmotifs `human_pwms_v2` motifs (used by the TRN scripts)

## Directory structure

```
.
├── preprocessing/
│   ├── Config/configure_user.txt     # scATAC-pro template config
│   ├── job_scatacpro
│   ├── process.R
│   ├── removeDoublets.R
│   ├── integrate_rna.R
│   ├── markers.R
│   ├── generate_cell_stats.R
│   └── figures.R
├── cell_communication/
│   ├── cellchat/
│   │   └── cellchat_v3.R
│   └── cytotalk/
│       ├── 01_runCytotalk.R
│       ├── 02_plotCytotalk.R
│       └── 03_analyze_Cyto.R
├── trajectory/
│   ├── MSC_Monocle3_v3.R
│   └── MSC_Slingshot.R
└── trn/
    ├── 04_TRN_Cell_Type_Metacells.R          (+ _MSC)
    ├── 05_TRN_Analysis_GenePeakLink.R        (+ _MSC)
    ├── 05a_TRN_Motif_Scan.R                  (+ _MSC)
    ├── 06_chromVAR_diffTF_Analysis.R         (+ _MSC)
    ├── 07_TRN_Construction_Cell_Type.R       (+ _MSC, _MSC_noDAP)
    └── 08_key_TFs_combined_and_visualization.R
```

All scripts use hard-coded absolute paths (`setwd()`, `dir0`, `dirOut` and input file paths). Update them to match your environment before running, and create the `Figures/` (and other output) folders the scripts write to.

---

## 1. Preprocessing and annotation

> **Run order:** `process.R` is not run top to bottom in one go. It contains three sections separated by calls to `removeDoublets.R` and `integrate_rna.R` (marked with comments in the script). The order is: `job_scatacpro` → `process.R` (part 1) → `removeDoublets.R` → `process.R` (part 2) → `integrate_rna.R` → `process.R` (part 3) → `markers.R`, `generate_cell_stats.R` → `figures.R`.

### 1.1 Peak re-calling with MACS2 (`job_scatacpro`)

Set `sampleName` in the script and submit one job per sample:

```bash
sbatch job_scatacpro
```

The script copies `Config/configure_user.txt` to a sample-specific config, replacing the placeholder `Control` with the sample name, then runs scATAC-pro's `reprocess_cellranger_output` module on the Cell Ranger ARC BAM and fragment file. Resources requested: 3 CPUs, 80 GB/CPU, up to 4 days 10 hours.

Outputs used downstream:
- `output/<sample>/filtered_matrix/MACS2/FILTER/matrix.rds` — peak × cell matrix
- `output/<sample>/summary/<sample>.MACS2.qc_per_barcode.txt` — per-cell ATAC QC
- `output/<sample>/summary/<sample>.fragments.tsv.gz` — fragment file

### 1.2 Object creation, QC and filtering (`process.R`, part 1)

For each sample:

1. Reads the RNA counts from Cell Ranger and the MACS2 peak matrix from scATAC-pro, keeping barcodes present in both and peaks on standard chromosomes.
2. Builds a Signac `ChromatinAssay` (peaks in ≥ 10 cells, EnsDb v86 hg38 gene annotations) and adds scATAC-pro per-cell QC metrics (`total.unique.frags`, `frac.mito`, `frac.peak`, `frac.promoter`, `frac.tss`, `frac.enhancer`, `tss_enrich_score`) and `percent.mt`.
3. Runs RNA (log-normalize → PCA → UMAP) and ATAC (TF-IDF → SVD/LSI → UMAP) reductions, a weighted nearest neighbor (WNN) graph, and clustering on the unfiltered data; writes unfiltered QC plots.
4. Filters cells with:

   | Metric | Threshold |
   |---|---|
   | `nCount_RNA` | 1,000 – 40,000 |
   | `percent.mt` | < 15% |
   | `frac.peak` (FRiP) | > 0.25 |
   | `total.unique.frags` | > 2,000 |

5. Re-runs normalization, reductions (RNA PCs 1–50, LSI 2–50), WNN UMAP and clustering (SLM, resolution 0.5) on the filtered cells. Cell-cycle scores are added but not regressed out.

### 1.3 Doublet removal (`removeDoublets.R`)

Runs DoubletFinder on each filtered object (PCs 1–10, pN = 0.25, pK = 0.09) with an expected doublet rate of 2.5%, adjusted for homotypic doublets using the WNN clusters. Cells classified as `Singlet` are kept; doublet UMAPs are saved to `Figures/<sample>_DoubletFinder.pdf`.

### 1.4 Post-filter QC and per-sample annotation (`process.R`, part 2)

Plots QC violins and RNA / ATAC / WNN UMAPs for the doublet-removed objects. Cell types are then transferred from the GSE253355 bone marrow atlas (`cluster_anno_l2`, excluding `RNAlo MSC` and `NKT Cell`) with `FindTransferAnchors` + `MapQuery`, and projected onto the reference UMAP.

### 1.5 Cross-sample RNA integration (`integrate_rna.R`)

1. Merges all doublet-removed samples and removes cells with HBB counts > 3 (red blood cell contamination).
2. Identifies patient-specific genes (Gini index > 0.8 on per-patient CPM) and removes them, along with rare genes (detected in < 0.2% of cells), from the integration features.
3. Integrates by patient using two approaches:
   - **Harmony** (dims 1–20) → `SeuratObjects/seurat_rna_harmony_integrated.rds`
   - **Seurat RPCA** (2,000 features, `k.anchor = 10`, dims 1–50), followed by UMAP and clustering at resolution 0.2 → `SeuratObjects/seurat_rna_rpca_integrated.rds`

The RPCA-integrated object is used downstream.

### 1.6 Annotation of the integrated object (`process.R`, part 3)

Maps reference cell types onto the RPCA-integrated object as in 1.4 and saves `SeuratObjects/rpca_annotated.rds` and `Figures/rpca_umap_predicted.pdf`.

### 1.7 Marker genes and peaks (`markers.R`)

Runs `FindAllMarkers` on both the RNA and ATAC assays, grouped by predicted cell type (`min.pct = 0.25`). Writes `gene_markers.csv` and `peak_markers.csv`.

### 1.8 Cell statistics (`generate_cell_stats.R`)

For each sample, before and after filtering, reports number of cells and median genes, UMIs and unique ATAC fragments per cell. Writes `cell_stats_unfiltered.csv` and `cell_stats_filtered.csv`.

### 1.9 Figures (`figures.R`)

Groups predicted cell types into lineages:

| Lineage | Cell types |
|---|---|
| HSPC | HSC, MPP, Cycling HSPC |
| Lymphoid | CD4+ T-Cell, CD8+ T-Cell, Pre-B, Pro-B, Pre-Pro B, Mature B, Plasma Cell, NK cells, CLP |
| Myeloid | Ba/Eo/Ma, Monocyte, Early Myeloid Progenitor, Late Myeloid, Neutrophil, Macrophages, GMP, Cycling DCs, pDC |
| Meg/E | MEP, Erythroblast, Late Erythroid, RBC, Megakaryocyte |
| MSC | Fibro-MSC, APOD+ MSC, Osteoblast, THY1+ MSC, Adipo-MSC, Osteo-MSC |
| Endothelial | AEC, SEC |
| VSMC | VSMC |

Generates per-sample lineage composition bar plots, total cell counts per lineage, and dot plots of the top 5 marker genes (by avg log2FC) per cell type for each lineage, all saved to `Figures/markers.pdf`.

### 1.10 Fine-grained manual annotation and MSC subset

The reference-mapped labels from 1.6 (`predicted.MSC_refmap`) were refined by manual annotation into finer cell types and subtypes, based on the expression of known marker genes for each population. This step was done interactively and has no script in this repository. It produces the two objects used by all downstream analyses:

- **`SEU_Final`** — the full integrated, manually annotated object
- **`MSCs_Final`** — the MSC subset of `SEU_Final`, with MSC-specific reductions

Downstream scripts use the following components:

| Component | Object | Used by |
|---|---|---|
| `RNA` assay (`counts` and `data` layers) | both | all |
| `peaks` assay (counts) | both | Trajectory, TRN |
| `Activity` assay (gene activity scores) | both | TRN (gene–peak links) |
| Motif annotations in the `peaks` assay (`AddMotifs` with `human_pwms_v2`) | both | TRN (motif enrichment) |
| `meta.data$anno_cells` | both | all |
| `meta.data$anno_lineage`, `meta.data$sample` | `SEU_Final` | Cell–cell communication |
| `meta.data$orig.ident` (sample) | both | TRN (metacells per sample) |
| `@misc$markersRNAPositive` (positive RNA markers per cell type) | `SEU_Final` | CytoTalk |
| `wnn_multi.umap` reduction | `SEU_Final` | TRN (metacells) |
| `integratedRNA.rpca`, `integrated_PEAKS`, `MSCwnn.umap` reductions | `MSCs_Final` | Trajectory, TRN (metacells) |

Final cell types (`anno_cells`):

| Group | Cell types |
|---|---|
| MSC | THY1+ MSC, Osteoblast, Osteo-MSC, Fibro-MSC, APOD+ MSC, Adipo-MSC-1, Adipo-MSC-2, Adipo-MSC-3 |
| HSPC | HSC, MPP, CLP, GMP, MEP |
| Myeloid / erythroid | Erythroblast, Monocyte, APC-Monocyte, Ba/Eo/Ma, pDC, Cycling DC |
| Lymphoid | Pre-Pro B, Pro-B, Pre-B, Mature B, Plasma Cell, CD8+ T-Cell, CD4+ T-Cell |
| VSMC | VSMC-1, VSMC-2 |
| Endothelial | SEC-1, SEC-2, SEC-3, AEC |

Compared with the reference-mapped labels, the manual annotation splits adipogenic MSCs, sinusoidal endothelial cells and VSMCs into subtypes and adds APC-Monocyte.

#### Annotation versions

The annotation was refined over several versions, and the downstream scripts read different versions. Later versions also changed some MSC labels (for example, THY1+ MSC was split into THY1-MSC-1 and THY1-MSC-2 by v10).

| Analysis | Script(s) | File read |
|---|---|---|
| Cell–cell communication | `01_runCytotalk.R` | `SEU_Annotations_v6.rds` |
| Cell–cell communication | `cellchat_v3.R`, `03_analyze_Cyto.R` | `SEU_Final_v8.rds` |
| Trajectory | `MSC_Monocle3_v3.R`, `MSC_Slingshot.R` | `MSCs_Final.RDS` (v9) |
| TRN, whole dataset | `04_TRN_Cell_Type_Metacells.R` | `SEU_Final_v10.rds` |
| TRN, whole dataset | `05_`, `06_`, `07_` scripts | `SEU_Final_v10_2.rds` |
| TRN, MSC | `04_`, `06_`, `07_` `_MSC` scripts | `MSC_DEGs_v10.rds` |
| TRN, MSC | `05_TRN_Analysis_GenePeakLink_MSC.R` | `MSCs_CytoTRACE_computed.RDS` (v10) |

---

## 2. Cell–cell communication

**Input:** `SEU_Final`

Signaling from mesenchymal stromal cells (MSCs) to hematopoietic stem and progenitor cells (HSPCs) is inferred with two complementary tools. **CellChat** scores ligand–receptor pairs across all cell types using a curated database. **CytoTalk** builds a de novo signaling network for each MSC → HSPC pair, linking ligand–receptor pairs to downstream intracellular genes.

| Group | Cell types |
|---|---|
| Senders (MSC) | THY1+ MSC, Osteoblast, Osteo-MSC, Fibro-MSC, APOD+ MSC, Adipo-MSC-1, Adipo-MSC-2, Adipo-MSC-3 |
| Receivers (HSPC) | HSC, MPP, CLP, GMP, MEP |

CellChat also includes myeloid, lymphoid, VSMC and endothelial populations in the genome-wide analysis.

### 2.1 CellChat (`cellchat_v3.R`)

1. Builds a CellChat object from log-normalized RNA data grouped by `anno_cells`, using the full human CellChatDB.
2. Identifies over-expressed genes and interactions, computes communication probabilities at the ligand–receptor and pathway level, aggregates the network and computes network centrality. Runs in parallel with `future` (4 workers).
3. Exports all significant interactions, then the MSC → HSPC subset.
4. Generates:
   - Pie charts of MSC → HSPC ligands and pathways by signaling type (secreted, ECM–receptor, cell–cell contact)
   - Dot plot of 26 known HSPC niche-support factors (e.g. CXCL12, KITLG, ANGPT1, JAG1, VCAM1, IGF1) across MSC subtypes
   - Signaling role scatter (outgoing vs incoming strength per cell type)
   - Chord diagrams for each MSC → HSPC pathway (secreted pathways marked with `*`)
   - Bubble plot of MSC → HSPC ligand–receptor pairs
   - Global outgoing (k = 2) and incoming (k = 3) communication patterns as river and dot plots. The number of patterns was chosen with `selectK()`; re-check it if you change the input.

| Output | Description |
|---|---|
| `cellchat_v3.rds` | CellChat object |
| `cellchat_LRpairs_v3.csv` | All significant ligand–receptor interactions |
| `cellchat_LRpairs_msctohspc_v3.csv` | MSC → HSPC interactions |
| `Figures/signaling_summary.pdf` | Ligand/pathway counts by signaling type |
| `Figures/dotplot_HematSupport.jpeg` | Niche-support factor expression in MSCs |
| `Figures/netAnalysisSignalRole_scatter.jpeg` | Signaling roles |
| `Figures/msctohspc_sigpathways_chord.pdf` | Chord diagrams per pathway |
| `Figures/netVisualBubbleV3.jpeg` | MSC → HSPC bubble plot |
| `Figures/netAnalysis{Outgoing,Incoming}_{river,dot}.jpeg` | Communication patterns |

### 2.2 CytoTalk

#### Network inference (`01_runCytotalk.R`)

1. Writes one expression matrix per cell type (log-normalized RNA) to `matrix_v6/`.
2. Runs `CytoTalk::run_cytotalk()` for each of the 8 × 5 MSC–HSPC pairs with the default CytoTalk human ligand–receptor database:

   | Parameter | Value |
   |---|---|
   | Expression cutoff (`cutoff_a`, `cutoff_b`) | 0.1 |
   | `beta_max` | 100 |
   | `depth` | 5 |

Each pair's results go to `exprCutoff0.1_v6/result_<MSC>_<HSPC>/`, including the result object (`resultObj_*.rds`), the final network (`FinalNetwork.txt`) and per-pathway files (`pathways/`). Pairs that fail are skipped without stopping the loop. Commented-out code shows how to build alternative ligand–receptor resources from OmniPath or Cellinker via liana.

#### Summarize and plot (`02_plotCytotalk.R`)

Collects ligand–receptor results from every pair, keeps cross-talk edges from each final network, and computes:
- **Cross-talk score** = 1 − edge cost in the final network
- **Interaction specificity** = −log10(potential p-value)

Writes the combined table to `cci_summarized_v6.csv` and plots cross-talk scores for MSC → HSC interactions (`Figures/dotplot_cci_msctohsc_exprCutoff0.1.pdf`).

#### Overlap with DEGs and differentiation genes (`03_analyze_Cyto.R`)

For each CytoTalk pathway, finds network genes that are also marker genes (avg log2FC ≥ 1.5) of the sending or receiving cell type, using `@misc$markersRNAPositive`. Results are saved to `CytoxDEGs_cutoff1.5.csv`. These genes are then compared with the top 50 CytoTRACE genes associated with MSC differentiation state (`Cytotrace_Results.Rdata`, containing `cytoGenes_top50`) and ranked by pathway.

---

## 3. Trajectory analysis

**Input:** `MSCs_Final`

Differentiation trajectories of MSC subtypes are reconstructed with two methods: **Monocle 3**, which learns a principal graph and orders cells from a chosen root, and **Slingshot**, which fits smooth lineage curves between clusters.

All clustering in this section uses the SLM algorithm at resolution 0.4. RNA uses dims 1–30 of `integratedRNA.rpca` and ATAC uses dims 2–30 of `integrated_PEAKS`.

### 3.1 Monocle 3 (`MSC_Monocle3_v3.R`)

Pseudotime is computed three times, on embeddings from each modality, with Fibro-MSCs as the root:

| Embedding | Clustering | `learn_graph` settings | Pseudotime column |
|---|---|---|---|
| RNA UMAP (`MSC_rnaUMAP`) | SNN on `integratedRNA.rpca` | `ncenter = 3000`, `minimal_branch_len = 50`, no partitions, no loops | `MonocleRNA` |
| ATAC UMAP (`MSC_PeaksUMAP`) | SNN on `integrated_PEAKS` | defaults, with partitions | `MonoclePeaks` |
| WNN UMAP (`MSCwnn.umap`) | WNN graph (k = 20) | `ncenter = 3000`, `minimal_branch_len = 50`, no partitions, loops allowed | `MonocleWNN` |

For each, the Seurat object is converted to a Monocle `cell_data_set` with SeuratWrappers, the Seurat clusters replace Monocle's clusters, and the pseudotime is added back to the Seurat object. Higher `ncenter` values give a more complex graph; values from 2,500 to 3,500 were tested. For the WNN run, the MSC data is re-processed in Monocle (PCA, 50 dims, on MSC variable genes), because the PCA stored in the object was computed on the full dataset.

**Trajectory-variable genes at the adipo/osteo branch point.** The WNN trajectory is subset to APOD+ MSC, THY1+ MSC and Osteo-MSC cells. Genes that vary along the trajectory are found with `graph_test()` (Moran's I on the principal graph, q < 0.05), grouped into co-expression modules with `find_gene_modules()` (resolution 0.001) and ordered by hierarchical clustering.

| Output | Description |
|---|---|
| `MSC_Final_v9_Monocle.RDS` | MSC Seurat object with `MonocleRNA`, `MonoclePeaks` and `MonocleWNN` pseudotime |
| `monocle_obj.RDS` | Monocle object for the WNN trajectory |
| `adipo_osteo_monocle_obj.RDS` | Monocle object subset to the branch point |
| `pseudotime_genes_adipo_osteo.csv` | Trajectory-variable genes (q < 0.05) at the branch point |
| `Figures/Dimplot_MSC{rna,Peaks}Umap.pdf` | MSC subtypes on the RNA and ATAC UMAPs |
| `Figures/MSC_{RNA,Peaks}_clusters.pdf` | Clusters used for graph learning |
| `Figures/MSC_pseudotime_{rna,peaks}.pdf` | Pseudotime and trajectory graphs |
| `Figures/modules_monocle_adipo_osteo.pdf` | Gene module scores along the branch point |

### 3.2 Slingshot (`MSC_Slingshot.R`)

1. Clusters the MSCs on the WNN graph (k = 20) as in the Monocle WNN run.
2. Identifies lineages on the `MSCwnn.umap` embedding with `getLineages()`, starting from WNN cluster 5 and ending at clusters 3 and 4.
3. Fits smooth principal curves with `getCurves()` (`approx_points = 300`, `thresh = 0.01`, `stretch = 0.1`, `shrink = 0.99`) and extracts pseudotime for each lineage.

The start and end clusters are WNN cluster numbers chosen by inspecting the clustering. They may need to be re-chosen if the clustering changes.

| Output | Description |
|---|---|
| `slingshot_pseudotimescores.csv` | Pseudotime per cell for each lineage |

Lineage and curve plots are drawn to the active graphics device and are not saved to file.

---

## 4. Transcriptional regulatory network (TRN) analysis

**Input:** `SEU_Final` (whole dataset) and `MSCs_Final` (MSC only)

Cell-type-specific TRNs link transcription factors (TFs) to target genes through regulatory peaks. A TF → gene edge requires a peak that (a) contains the TF's motif, (b) is differentially accessible in the cell type, and (c) is statistically linked to the gene's expression across metacells.

Steps 4.1–4.5 are run twice: once on the whole dataset (scripts without a suffix) and once on MSCs only (`_MSC` scripts). The MSC versions are identical apart from their input object, output folders and the parameters noted below. Each step writes to its own folder (`04_MetacellsOut/`, `05_GenePeakLink/`, …; `_MSC` suffix for the MSC run).

```
04 Metacells
├── 05  Gene–peak links ──┐
└── 05a Motif scan ───────┤
06 DEGs, DAPs, motif ─────┤
   enrichment             │
                          ▼
                 07 TRN construction
                          │
                          ▼
                 08 Key TF ranking (MSC only)
```

### 4.1 Metacells (`04_TRN_Cell_Type_Metacells.R`)

For each sample (`orig.ident`), aggregates similar cells of the same type into metacells with hdWGCNA's `MetacellsByGroups()`, separately for RNA and ATAC counts. This reduces sparsity for the gene–peak regressions.

| Parameter | Whole dataset | MSC |
|---|---|---|
| Grouping | `anno_cells` | `anno_cells` |
| Reduction | `wnn_multi.umap` | `MSCwnn.umap` |
| Neighbors aggregated (`k`) | 10 | 10 |
| Max cells shared between metacells | 2 | 2 |
| Min cells per group | 25 | 15 |
| Genes | Variable genes detected in ≥ 0.25% of cells | same |

Metacell RNA is log-normalized and ATAC is TF-IDF normalized.

| Output | Description |
|---|---|
| `metacells/TRN_step1_{rna,atac}_by_cell_type_<sample>.csv` | Normalized metacell expression and accessibility |
| `cells_merged/cells_merged_{rna,atac}_by_cell_type_<sample>.csv` | Cells in each metacell |

### 4.2 Gene–peak links (`05_TRN_Analysis_GenePeakLink.R`)

1. Gets gene coordinates from Ensembl (biomaRt) and selects, for each gene, all peaks whose midpoint is within 500 kb of the gene midpoint.
2. Keeps peaks open in > 2% of cells, and genes with gene activity and expression in > 2% of cells, in at least one cell type.
3. For each gene, fits a linear regression (no intercept) of metacell expression on the accessibility of all its candidate peaks.
4. Keeps links with FDR < 0.2 (Benjamini–Hochberg across all tests) and |coefficient| > 0.05.

| Output | Description |
|---|---|
| `rna_atac_metacell_matrices.RData` | Filtered metacell matrices and gene × peak candidate map |
| `regrRes4ep_prediction_metacell.rds` | Regression coefficients for every gene |
| `new_regrRes4_gene_peak_links_metacell.tsv` | Significant gene–peak links |

### 4.3 Motif scan (`05a_TRN_Motif_Scan.R`)

Scans all peaks in the metacell ATAC matrices for TF motifs from chromVARmotifs `human_pwms_v2` with motifmatchr (p < 5 × 10⁻⁵). Output: `peak_motif_match_pv_human_pwms.rds`, a binary peak × motif matrix.

### 4.4 Differential features and motif enrichment (`06_chromVAR_diffTF_Analysis.R`)

1. Finds differentially accessible peaks (DAPs) and differentially expressed genes (DEGs) for each cell type versus all others with a Wilcoxon test (presto). Features must be detected in ≥ 5% of cells in both groups, with |logFC| ≥ 0.1.
2. For each cell type with ≥ 20 DAPs (adjusted p < 0.1, open in > 20% of the cell type), tests for motif enrichment with Signac's `FindMotifs()` against 50,000 GC-matched background peaks.

The input object must already contain motif annotations (`AddMotifs()` with `human_pwms_v2`); the block that adds them is disabled in the script.

| Output | Description |
|---|---|
| `da_peaks_by_cell_type.RDS` | DAPs per cell type |
| `degs_by_cell_type.RDS` | DEGs per cell type |
| `enriched_motifs_by_cell_type.RDS` | Enriched motifs per cell type |

### 4.5 TRN construction (`07_TRN_Construction_Cell_Type.R`)

For each cell type:

1. **Target genes:** up-regulated DEGs (logFC > 0.25, adjusted p < 0.1, higher detection in the cell type) and down-regulated DEGs (logFC < −0.25, adjusted p < 0.1).
2. **Candidate TFs:** TFs with enriched motifs (adjusted p < 0.1) plus TFs that are up-regulated DEGs, excluding down-regulated TFs, and expressed in > 10% of the cell type. If 5 or fewer TFs pass, the 10 most widely expressed TFs (> 5%) are used instead.
3. **Peaks:** DAPs of the cell type that contain a candidate TF motif, excluding weak peaks (open in < 2.5% of cells in every cell type).
4. **Links:** gene–peak links from 4.2 for these peaks and target genes, with coefficient > 0.2 and FDR < 0.2.
5. **Edges:** a TF → gene edge for each target gene linked to a peak with the TF's motif. Edge strength = Σ (link coefficient × fraction of the cell type with the peak open). TF strength = motif fold enrichment; gene strength = average expression.

`07_TRN_Construction_Cell_Type_MSC_noDAP.R` is a variant of the MSC script with `useDAP = FALSE`, intended to select peaks by open fraction instead of DAPs. It writes to `07_TRN_MSC_NoDAP/`.

Outputs (in `MetaData/`, file names include the settings, e.g. `_useDAPs_IncludePPI_useAllDEGs`):

| Output | Description |
|---|---|
| `edges_<cell type>_*.tsv`, `nodes_<cell type>_*.tsv` | TRN edges and nodes per cell type |
| `TRN_edges_combined.csv`, `TRN_nodes_combined.csv` | All cell types combined |
| `TRN_edges_useDAPs.RDS`, `TRN_nodes_useDAPs.RDS` | Per-cell-type lists |
| `filtered_regrRes4_gene_peak_links_metacell_*.tsv` | Gene–peak links used in the TRNs |
| `ConnectRank_TF_regulons_<cell type>_*.pdf` | Number of targets per TF |
| `top5_combined.RDS` | Top 5 TFs by number of targets per cell type |
| `dotplot_TFs_allStates.pdf`, `pdata.comb.RDS` | TFs covering > 20% of targets in any cell type |

Intermediate tables (`expr_frac_state.rds`, `avg_expr_state.rds`, `median_expr_state.rds`, `tfs_up_deg_state.rds`, `weak_peaks.rds`, `peak_openFrac_byState.rds`) are cached in the output folder.

### 4.6 Key TF ranking and network visualization (`08_key_TFs_combined_and_visualization.R`)

Run on the MSC TRNs. For each MSC subtype:

1. **Key TF ranking.** Keeps TRN edges from up-regulated TFs to DEGs. Each edge is weighted by the significance of the TF and the target gene: weight = 1 − (log10 p_TF + log10 p_gene) / (2 log10 p_min). A TF's score is its median weighted shortest-path distance to its target genes. Significance is assessed against 500 degree-preserving network rewirings (two-sided normal test, FDR < 0.05). Lower distance means a more central regulator.
2. **Multilayer networks.** Builds a network from the top 5 significant TFs, intermediate TFs (DE TFs activated by the top TFs, adjusted p < 0.1), and the top 50 up- and 50 down-regulated target genes. Edges are labeled activator or repressor by the direction of the target gene's change. Edge and vertex tables are exported for Cytoscape.
3. **Dot plot** of the top 10 TFs per subtype, colored by scaled distance and sized by −log10 adjusted p.

Cell types with fewer than 10 DEGs, 3 DE TFs or 10 edges are skipped.

| Output | Description |
|---|---|
| `Key_TFs/results/TF_rankings_<cell type>.tsv`, `all_TF_rankings.rds` | TF rankings |
| `Key_TFs/summary/network_statistics.csv` | Network size and activator/repressor counts |
| `Key_TFs/summary/summary_statistics.csv`, `top10_TFs_all_states.csv` | Summary of significant TFs |
| `Key_TFs/multilayer_network/{edges,vertices}_<cell type>_multilayer.tsv` | Cytoscape tables |
| `Key_TFs/multilayer_network/network_<cell type>_multilayer.pdf` | Network plots |
| `Key_TFs/figures/dotplot_top10_TFs_TAMs.pdf` | Top TF dot plot |

---

## Key intermediate objects

| File | Description |
|---|---|
| `SeuratObjects/<sample>_unfiltered.rds` | Raw combined RNA + ATAC object |
| `SeuratObjects/<sample>_filtered_wReductions.rds` | QC-filtered object with reductions and clusters |
| `SeuratObjects/<sample>_doubletsRemoved.rds` | Singlets only |
| `SeuratObjects/seurat_rna_rpca_integrated.rds` | RPCA-integrated object |
| `SeuratObjects/rpca_annotated.rds` | Integrated object with reference-mapped labels |
| `SEU_Final` | Integrated object with manual fine-grained annotations |
| `MSCs_Final` | MSC subset of `SEU_Final` |

## References

**Preprocessing**
- Yu W, Uzun Y, Zhu Q, Chen C, Tan K. scATAC-pro: a comprehensive workbench for single-cell chromatin accessibility sequencing data. *Genome Biology* (2020).
- Zhang Y, et al. Model-based Analysis of ChIP-Seq (MACS). *Genome Biology* (2008).
- Hao Y, et al. Dictionary learning for integrative, multimodal and scalable single-cell analysis (Seurat v5). *Nature Biotechnology* (2024).
- Stuart T, et al. Single-cell chromatin state analysis with Signac. *Nature Methods* (2021).
- McGinnis CS, et al. DoubletFinder: doublet detection in single-cell RNA sequencing data using artificial nearest neighbors. *Cell Systems* (2019).
- Korsunsky I, et al. Fast, sensitive and accurate integration of single-cell data with Harmony. *Nature Methods* (2019).
- Normal bone marrow reference atlas: GEO accession [GSE253355](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE253355).

**Cell–cell communication**
- Jin S, et al. Inference and analysis of cell-cell communication using CellChat. *Nature Communications* (2021).
- Hu Y, Peng T, Gao L, Tan K. CytoTalk: De novo construction of signal transduction networks using single-cell transcriptomic data. *Science Advances* (2021).
- Gulati GS, et al. Single-cell transcriptional diversity is a hallmark of developmental potential (CytoTRACE). *Science* (2020).

**Trajectory analysis**
- Cao J, et al. The single-cell transcriptional landscape of mammalian organogenesis (Monocle 3). *Nature* (2019).
- Street K, et al. Slingshot: cell lineage and pseudotime inference for single-cell transcriptomics. *BMC Genomics* (2018).

**TRN analysis**
- Morabito S, et al. hdWGCNA identifies co-expression networks in high-dimensional transcriptomics data. *Cell Reports Methods* (2023).
- Schep AN, et al. chromVAR: inferring transcription-factor-associated accessibility from single-cell epigenomic data. *Nature Methods* (2017).
- Korsunsky I, et al. Presto scales Wilcoxon and auROC analyses to millions of observations. *bioRxiv* (2019).
