setwd('/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/Peritoneal_scRNAseq/Combined_Analysis/NEW/Preprocessing/NIAv3')
options(stringsAsFactors = F)

# General use packages
library('Seurat')
library(bitops)
library(sctransform)
library(dplyr)
library('ggplot2')

###################################
# packages for doublet calling
library(DoubletFinder)

# removal of ambient RNA
# https://github.com/constantAmateur/SoupX
library('SoupX')
###################################

# 2026-06-26
# Will do a harmonized preprocessing and analysis to help address Reviewer #2 
# issues with annotation and clustering


########################################################################################################################################################
#### 0. Assumed doublet information/to calculate %age for prediction
# Targeted Cell Recovery  # of Cells Loaded	Barcodes Detected	Singlets Multiplets	Multiplet Rate
#  3,000	           4,950           ~3,000        ~2,900	   ~80	    ~2.4%
#  4,000	           6,600           ~3,900	       ~3,800	   ~140     ~3.2%
#  5,000	           8,250           ~4,800        ~4,600	   ~210     ~4.0%
#  6,000            9,900           ~5,700	       ~5,400	   ~300	    ~4.8%
#  7,000            11,550	         ~6,600	       ~6,200	   ~400	    ~5.6%
#  8,000            13,200	         ~7,500	       ~7,000	   ~510	    ~6.4%
#  9,000            14,850	         ~8,400	       ~7,700	   ~640	    ~7.2%
# 10,000            16,500	         ~9,200	       ~8,400	   ~780	    ~8.0%
# 12,000            19,800	         ~10,900	     ~9,800	   ~1,100   ~9.6%
# 14,000            23,100	         ~12,500	     ~11,000	 ~1,500   ~11.2%
# 16,000            26,400	         ~14,000	     ~12,100	 ~1,900   ~12.8%
# 18,000            29,700	         ~15,500	     ~13,100	 ~2,300   ~14.4%
# 20,000            33,000	         ~16,900	     ~14,100	 ~2,800   ~16.0%

pred.10x.dblt <- data.frame( "cell_number" = c(3000,4000,5000,6000,7000,8000,9000, 10000, 12000, 14000, 16000, 18000, 20000),
                             "dblt_rate"   = c(2.4 ,3.2 ,4.0 ,4.8 ,5.6 ,6.4 ,7.2 , 8.0  , 9.6, 11.2, 12.8, 14.4, 16.0))

pred_dblt_lm <- lm(dblt_rate ~ cell_number, data = pred.10x.dblt)

pdf(paste0(Sys.Date(), "_10x_cell_number_vs_doublet_rate.pdf"))
plot(dblt_rate ~ cell_number, data = pred.10x.dblt)
abline(pred_dblt_lm, col = "red", lty = "dashed")
dev.off()
########################################################################################################################################################


########################################################################################################################################################
######## 1. Read data from CellRanger, perform background removal

# Calculate and clean the contribution of ambient RNA with SoupX

# read 10x libraries cell ranger gene barcode matrices for SoupX
cellRanger.NIA_PL.1  <- load10X("/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/Peritoneal_scRNAseq/v3_NIA/Cell_Ranger/NIA_perit_p1/outs/")

# estimate RNA soup from bottom 10% droplets
cellRanger.NIA_PL.1 <- autoEstCont(cellRanger.NIA_PL.1) # Estimated global rho of 0.03

# adjust counts based on RNA soup (and round)
out.NIA_PL.1 <- adjustCounts(cellRanger.NIA_PL.1, roundToInt=TRUE)

# get seurat objects
seurat.NIA_PL.1 <- CreateSeuratObject( out.NIA_PL.1 )

# Rename cells for merge cleaned seurat objects
NIAv3.perit <- RenameCells(seurat.NIA_PL.1, add.cell.id = "NIA_pool1")
NIAv3.perit
# An object of class Seurat 
# 32285 features across 16024 samples within 1 assay 
# Active assay: RNA (32285 features, 0 variable features)

# create batch label
Batch <- rep("NA", length(colnames(NIAv3.perit@assays$RNA)))
Batch[ grep("NIA_pool1"  , colnames(NIAv3.perit@assays$RNA)) ]   <- "NIA_v3"
Batch <- data.frame(Batch)
rownames(Batch) <- colnames(NIAv3.perit@assays$RNA)


# create chemistry label
Chemistry <- rep("10xv3", length(colnames(NIAv3.perit@assays$RNA)))
Chemistry <- data.frame(Chemistry)
rownames(Chemistry) <- colnames(NIAv3.perit@assays$RNA)

# update Seurat with metadata
NIAv3.perit <- AddMetaData(object = NIAv3.perit, metadata = as.vector(Batch)        , col.name = "Batch"       )
NIAv3.perit <- AddMetaData(object = NIAv3.perit, metadata = as.vector(Chemistry)    , col.name = "Chemistry"   )
################################################################################################################################################################

################################################################################################################################################################
#### 2. QC on mitochondrial reads and depth
# The number of genes and UMIs (nGene and nUMI) are automatically calculated for every object by Seurat.  
# The % of UMI mapping to MT-genes is a common scRNA-seq QC metric.
### QC on mitochondrial reads
NIAv3.perit[["percent.mito"]] <- PercentageFeatureSet(NIAv3.perit, pattern = "^mt-")

pdf(paste(Sys.Date(),"Peritoneal_cells_aging_violinPlots_QC_gene_UMI_mito.pdf", sep = "_"), height = 5, width = 10)
VlnPlot(object = NIAv3.perit, features = c("nFeature_RNA", "nCount_RNA", "percent.mito"), ncol = 3, group.by = "Batch")
dev.off()

# FeatureScatter is typically used to visualize feature-feature relationships, but can be used
# for anything calculated by the object, i.e. columns in object metadata, PC scores etc.

plot1 <- FeatureScatter(NIAv3.perit, feature1 = "nCount_RNA", feature2 = "percent.mito")
plot2 <- FeatureScatter(NIAv3.perit, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")

pdf(paste(Sys.Date(),"Peritoneal_cells_aging_QC_scatter.pdf", sep = "_"), height = 5, width = 10)
plot1 + plot2
dev.off()

# We filter out cells that have unique gene counts or less than 300  
NIAv3.perit <- subset(NIAv3.perit, subset = nFeature_RNA > 300 & percent.mito < 25 & nFeature_RNA < 6000)
NIAv3.perit
# An object of class Seurat 
# 32285 features across 15447 samples within 1 assay 
# Active assay: RNA (32285 features, 0 variable features)

plot1 <- FeatureScatter(NIAv3.perit, feature1 = "nCount_RNA", feature2 = "percent.mito")
plot2 <- FeatureScatter(NIAv3.perit, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")

pdf(paste(Sys.Date(),"Peritoneal_cells_aging_QC_scatter_post_filter.pdf", sep = "_"), height = 5, width = 10)
plot1 + plot2
dev.off()
################################################################################################################################################################

################################################################################################################################################################
#### 3. Normalizing the data
# global-scaling normalization method ???LogNormalize??? that normalizes the gene expression measurements for each cell by the total expression, 
# multiplies this by a scale factor (10,000 by default), and log-transforms the result.
NIAv3.perit <- NormalizeData(object = NIAv3.perit, normalization.method = "LogNormalize",  scale.factor = 10000)
################################################################################################################################################################

################################################################################################################################################################
#### 4. Cell cycle regression
# Read in a list of cell cycle markers, from Tirosh et al, 2015
cc.genes <- readLines(con = "../regev_lab_cell_cycle_genes.txt")

# make into mouse gene names
firstup <- function(x) {
  substr(x, 1, 1) <- toupper(substr(x, 1, 1))
  x
}

cc.genes.mouse <- firstup(tolower(cc.genes))


# We can segregate this list into markers of G2/M phase and markers of S
# phase
s.genes <- cc.genes.mouse[1:43]
g2m.genes <- cc.genes.mouse[44:97]

# Assign Cell-Cycle Scores
NIAv3.perit <- CellCycleScoring(object = NIAv3.perit, s.features = s.genes, g2m.features = g2m.genes, set.ident = TRUE)

# view cell cycle scores and phase assignments
head(x = NIAv3.perit@meta.data)
#                               orig.ident nCount_RNA nFeature_RNA  Batch Chemistry percent.mito      S.Score   G2M.Score Phase
# NIA_pool1_AAACCCAAGAAGCCTG-1 SeuratProject       4664         1356 NIA_v3     10xv3     3.473413  0.062891600  0.02929304     S
# NIA_pool1_AAACCCAAGTGCCGAA-1 SeuratProject       8788         2598 NIA_v3     10xv3     3.334092  0.005229943 -0.08331954     S
# NIA_pool1_AAACCCAAGTTCCGTA-1 SeuratProject      20980         3772 NIA_v3     10xv3     2.635844 -0.061092881 -0.06434714    G1
# NIA_pool1_AAACCCACACAACCGC-1 SeuratProject      22863         3969 NIA_v3     10xv3     1.312164 -0.027881024 -0.09151544    G1
# NIA_pool1_AAACCCACACGATAGG-1 SeuratProject       2276         1040 NIA_v3     10xv3     3.119508 -0.037055675 -0.06483164    G1
# NIA_pool1_AAACCCACATACACCA-1 SeuratProject       3442         1300 NIA_v3     10xv3     1.830331  0.090222126 -0.02185794     S
################################################################################################################################################################

#########################################################################################################################
##### 5. Run normalization, dimensionality reduction, UMAP and clustering

# Normalize data for further processing
NIAv3.perit <- SCTransform(object = NIAv3.perit, vars.to.regress = c("nFeature_RNA", "percent.mito"))
NIAv3.perit <- RunPCA(NIAv3.perit)

# Determine the ‘dimensionality’ of the dataset
pdf(paste0(Sys.Date(), "_Peritoneal_Lavage_NIAv3_elbowplot.pdf"))
ElbowPlot(NIAv3.perit, ndims = 50)
dev.off()

################################################################################
# https://hbctraining.github.io/scRNA-seq/lessons/elbow_plot_metric.html
# To give us an idea of the number of PCs needed to be included:
# We can calculate where the principal components start to elbow by taking the larger value of:
#    - The point where the principal components only contribute 5% of standard deviation
#    - The principal components cumulatively contribute 90% of the standard deviation.
#    - The point where the percent change in variation between the consecutive PCs is less than 0.1%.

# Determine percent of variation associated with each PC
pct <- NIAv3.perit[["pca"]]@stdev / sum(NIAv3.perit[["pca"]]@stdev) * 100

# Calculate cumulative percents for each PC
cumu <- cumsum(pct)

# Determine which PC exhibits cumulative percent greater than 90% and % variation associated with the PC as less than 5
co1 <- which(cumu > 90 & pct < 5)[1]
co1 # 41

# Determine the difference between variation of PC and subsequent PC
co2 <- sort(which((pct[1:length(pct) - 1] - pct[2:length(pct)]) > 0.1), decreasing = T)[1] + 1

# last point where change of % of variation is more than 0.1%.
co2 # 21

# Minimum of the two calculation
pcs <- min(co1, co2)
pcs # 21

# Based on these metrics, first 16 PCs to generate the clusters.
# We can plot the elbow plot again and overlay the information determined using our metrics:

# Create a dataframe with values
plot_df <- data.frame(pct  = pct,
                      cumu = cumu,
                      rank = 1:length(pct))

# Elbow plot to visualize
pdf(paste0(Sys.Date(), "_Peritoneal_Lavage_NIAv3_elbowplot_threshold_analysis.pdf"), height = 5, width= 6)
ggplot(plot_df, aes(cumu, pct, label = rank, color = rank > pcs)) +
  geom_text() +
  geom_vline(xintercept = 90, color = "grey") +
  geom_hline(yintercept = min(pct[pct > 5]), color = "grey") +
  theme_bw()
dev.off()
###############################################################################


### run UMAP and clustering analysis
NIAv3.perit <- RunUMAP(NIAv3.perit, dims = 1:pcs)
NIAv3.perit <- FindNeighbors(NIAv3.perit, dims = 1:pcs)
NIAv3.perit <- FindClusters(object = NIAv3.perit)
#########################################################################################################################


#########################################################################################################################
##### 6. Find and remove doublets

#############################################################################################################
###############################  A. Doublet Finder [based on gene expression]  ############################## 
#############################################################################################################

#### need to split by original 10x sample to make sure to identify real doublets when running doublet finding

## Assume doublet rate based on 10x information (+ 20% cells to be safe)
pred.dblt.rate <- predict(pred_dblt_lm, data.frame("cell_number" = 1.2 * ncol(NIAv3.perit)))/100
pred.dblt.rate
# 1 
# 0.1482912 

## pK Identification (no ground-truth)
sweep.res.list_perit <- paramSweep_v3(NIAv3.perit, PCs = 1:pcs, sct = TRUE, num.cores	 = 4)
sweep.stats_perit    <- summarizeSweep(sweep.res.list_perit , GT = FALSE)
bcmvn_perit          <- find.pK(sweep.stats_perit)

# need some R gymnastics since the Pk is stored as a factor for some reason
# to get the pK number, need to first convert to character and THEN to numeric
# numeric first yeild row number
pk.perit <- as.numeric(as.character(bcmvn_perit[as.numeric(bcmvn_perit$pK[bcmvn_perit$BCmetric == max(bcmvn_perit$BCmetric)]),"pK"]))

## Homotypic Doublet Proportion Estimate
homotypic.prop <- modelHomotypic(NIAv3.perit@meta.data$seurat_clusters)     ## ex: annotations <- seu_kidney@meta.data$ClusteringResults
nExp_poi       <- round(pred.dblt.rate*nrow(NIAv3.perit@meta.data))        ## Assuming doublet formation rate based on 10x manual

## Run DoubletFinder with varying classification stringencies
NIAv3.perit <- doubletFinder_v3(NIAv3.perit, PCs = 1:30, pN = 0.25, pK = pk.perit, nExp = nExp_poi,     reuse.pANN = FALSE, sct = T)

# rename column to enable subsetting
colnames(NIAv3.perit@meta.data)[grep("DF.classifications_0.25",colnames(NIAv3.perit@meta.data))] <- "DoubletFinder"


# plot UMAP plots 
# get classification name
pdf(paste(Sys.Date(),"NIAv3_Peritoneal_NIAv3Doublet_Finder_UMAP.pdf", sep = "_"), height = 5, width = 5)
print(DimPlot(NIAv3.perit, reduction = "umap", group.by = "DoubletFinder"))
dev.off()


table(NIAv3.perit@meta.data$DoubletFinder)
# Doublet Singlet 
#   2291   13156 

save(NIAv3.perit, file = paste0(Sys.Date(),"_NIAv3_Peritoneal_cells_aging_Seurat_object_DoubletFinderList.RData"))


#############################################################################################################
##############################  B. HTO analysis [based on TotalSeq antibodies]  ############################# 
#############################################################################################################

#################################################################
############### a. read in cite-seq tools results ###############
#################################################################

################################ read HTO libraries 1
HTO_p1 <- Read10X('/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/Peritoneal_scRNAseq/v3_NIA/HTO_processing/NIA_perit_p1_HTO_parsed/umi_count', gene.column=1)
HTO_p1 <- HTO_p1[1:10,] # remove unmapped

# need to clean up cells with no HTOs
my.zero <- which(colSums(as.matrix(HTO_p1)) < 100)
HTO_p1 <- HTO_p1[,-my.zero] # remove cells with no hashtag
dim(HTO_p1) #  10 20390


################################################################
###############  b. Filter and demultiplex data  ###############
################################################################

# extract barcode information
NIAv3.perit <- AddMetaData(object = NIAv3.perit, metadata = as.vector(unlist(lapply(strsplit(rownames(NIAv3.perit@meta.data),"_|-"),'[[',3))), col.name = "barcode")

################################ process Pool #1 ################################
# Select cell barcodes detected by both RNA and HTO
joint.bcs.1 <- intersect(colnames(HTO_p1), NIAv3.perit@meta.data$barcode) # 15270

# Subset RNA Suerat object by joint cell barcodes
NIA.p1.umis <- NIAv3.perit[, NIAv3.perit@meta.data$barcode  %in% joint.bcs.1]

# Subset HTO counts by joint cell barcodes (correct order from subsetted seurat above)
NIA.p1.htos <- as.matrix(HTO_p1[, NIA.p1.umis@meta.data$barcode])

# make names that will correspond to Seurat cell names
colnames(NIA.p1.htos) <- rownames(NIA.p1.umis@meta.data)

# Confirm that the HTO have the correct names
rownames(NIA.p1.htos) 
# [1] "HTO_01_F_4m_800-ACCCACCAGTAAGACC"  "HTO_02_M_4m_810-GGTCGAGAGCATTCAA"  "HTO_03_F_20m_805-CTTGCCGCATGTCATT" "HTO_04_M_20m_815-AAAGCATTCTTCACGG" "HTO_05_M_20m_816-CTTTGTCTTTGTGAGG"
# [6] "HTO_06_F_20m_806-TATGCTGCCACGGTAA" "HTO_07_M_4m_811-GAGTCTGCCAGTATCC"  "HTO_08_F_4m_801-TATAGAACGCCAGGCC"  "HTO_09_F_4m_802-TGCCTATGAAACAAGG"  "HTO_10_M_4m_812-CCGATTGTAACAGACC" 

# create a Seurat object copy
NIA.p1.hashtag <- NIA.p1.umis

# Normalize RNA data with log normalization
NIA.p1.hashtag <- NormalizeData(NIA.p1.hashtag, normalization.method = "LogNormalize",  scale.factor = 10000)

# Find and scale variable features
NIA.p1.hashtag <- FindVariableFeatures(NIA.p1.hashtag, selection.method = "mean.var.plot")
NIA.p1.hashtag <- ScaleData(NIA.p1.hashtag, features = VariableFeatures(NIA.p1.hashtag))

# Add HTO data as a new assay independent from RNA
NIA.p1.hashtag[["HTO"]] <- CreateAssayObject(counts = NIA.p1.htos)

# Normalize HTO data, here we use centered log-ratio (CLR) transformation
NIA.p1.hashtag <- NormalizeData(NIA.p1.hashtag, assay = "HTO", normalization.method = "CLR")

# Demultiplex cells based on HTO enrichment
NIA.p1.hashtag <- MULTIseqDemux(NIA.p1.hashtag, assay = "HTO") # https://github.com/satijalab/seurat/issues/2549

# Global classification results
table(NIA.p1.hashtag$MULTI_ID)
# Doublet  HTO-01-F-4m-800-ACCCACCAGTAAGACC  HTO-02-M-4m-810-GGTCGAGAGCATTCAA HTO-03-F-20m-805-CTTGCCGCATGTCATT HTO-04-M-20m-815-AAAGCATTCTTCACGG 
#    2471                               794                              1841                               696                              1170 
# HTO-05-M-20m-816-CTTTGTCTTTGTGAGG HTO-06-F-20m-806-TATGCTGCCACGGTAA  HTO-07-M-4m-811-GAGTCTGCCAGTATCC  HTO-08-F-4m-801-TATAGAACGCCAGGCC  HTO-09-F-4m-802-TGCCTATGAAACAAGG 
#                              1530                              1393                              1159                              1913                              1165 
# HTO-10-M-4m-812-CCGATTGTAACAGACC                          Negative 
#                              809                               329 
# 

# Visualize enrichment for selected HTOs with ridge plots, and group cells based on the max HTO signal
Idents(NIA.p1.hashtag) <- "MULTI_ID"

pdf(paste0(Sys.Date(),"_NIAv3_Pool1_HTO_id_ridge_plot.pdf"), height = 10, width = 15)
RidgePlot(NIA.p1.hashtag, assay = "HTO", features = rownames(NIA.p1.hashtag[["HTO"]]), ncol = 2)
dev.off()

pdf(paste0(Sys.Date(),"_NIAv3_Pool1_HTO1_3_feature_Scatter_plot.pdf"), height = 5, width = 10)
FeatureScatter(NIA.p1.hashtag, feature1 = "HTO-01-F-4m-800-ACCCACCAGTAAGACC", feature2 = "HTO-03-F-20m-805-CTTGCCGCATGTCATT")
dev.off()

# Compare number of UMIs for singlets, doublets and negative cells
pdf(paste0(Sys.Date(),"_NIAv3_Pool1_nCount_RNA_violin_based_on_HTO_Demux.pdf"), height = 10, width = 15)
VlnPlot(NIA.p1.hashtag, features = "nCount_RNA", pt.size = 0.1, log = TRUE)
dev.off()

# Generate a two dimensional UMAP embedding for HTOs (grouping cells by singlets and doublets for simplicity)
# First, we will remove HTO-negative cells from the object (since they can't be attributed anyway)
NIA.p1.hashtag.subset <- subset(NIA.p1.hashtag, idents = "Negative", invert = TRUE)

# Calculate a UMAP embedding of the HTO data
DefaultAssay(NIA.p1.hashtag.subset) <- "HTO"
NIA.p1.hashtag.subset <- ScaleData(NIA.p1.hashtag.subset, features = rownames(NIA.p1.hashtag.subset), verbose = FALSE)
NIA.p1.hashtag.subset <- RunPCA(NIA.p1.hashtag.subset, features = rownames(NIA.p1.hashtag.subset), approx = FALSE)
NIA.p1.hashtag.subset <- RunUMAP(NIA.p1.hashtag.subset, dims = 1:10, perplexity = 100, check_duplicates = FALSE)

pdf(paste0(Sys.Date(),"_NIAv3_Pool1_UMAP_hashtag.pdf"), height = 6, width = 10)
DimPlot(NIA.p1.hashtag.subset)
dev.off()

# create metadata column to plot HTO heatmap
NIA.p1.hashtag@meta.data$HTO.global <- rep("Singlet",dim(NIA.p1.hashtag@meta.data)[1])
NIA.p1.hashtag@meta.data$HTO.global[NIA.p1.hashtag@meta.data$MULTI_ID %in% "Doublet"] <- "Doublet"
NIA.p1.hashtag@meta.data$HTO.global[NIA.p1.hashtag@meta.data$MULTI_ID %in% "Negative"] <- "Negative"

# Create an HTO heatmap, based on Figure 1C in the Cell Hashing paper.
pdf(paste0(Sys.Date(),"_NIAv3_Pool1_HTO_heatmap.pdf"), height = 5, width = 9)
HTOHeatmap(NIA.p1.hashtag, assay = "HTO",
           classification = "MULTI_ID",
           global.classification = "HTO.global")
dev.off()

save(NIA.p1.hashtag, file = paste0(Sys.Date(),"_NIAv3_Pool1_post_HTO_Demux.RData"))


#############################################################################
###############            c. Compare doublets              ###############
#############################################################################

# combined the 3 objects
NIA.combined.calls <- NIA.p1.hashtag
NIA.combined.calls
# An object of class Seurat 
# 48930 features across 15270 samples within 3 assays 
# Active assay: SCT (16635 features, 565 variable features)
#  2 other assays present: RNA, HTO
#  2 dimensional reductions calculated: pca, umap

# Compare HTO and scds calls
table(NIA.combined.calls@meta.data$DoubletFinder,NIA.combined.calls@meta.data$HTO.global)
#           Doublet Negative Singlet
#   Doublet     858       64    1294
#   Singlet    1613      265   11176

# Keep cells marked as singlets from both methods
perit.NIAv3.singlets <- NIA.combined.calls[, bitAnd(NIA.combined.calls@meta.data$DoubletFinder == "Singlet", NIA.combined.calls@meta.data$HTO.global == "Singlet")>0]
perit.NIAv3.singlets
# An object of class Seurat 
# 48930 features across 11176 samples within 3 assays 
# Active assay: SCT (16635 features, 565 variable features)
#  2 other assays present: RNA, HTO
#  2 dimensional reductions calculated: pca, umap

################################################################################################################################################################


################################################################################################################################################################
##### 7. Update metadata information based on HTO and output information on cell cycling

# drop doublet levels
perit.NIAv3.singlets$MULTI_classification <- droplevels(perit.NIAv3.singlets$MULTI_classification)

# table(perit.NIAv3.singlets$MULTI_classification)
# HTO-01-F-4m-800-ACCCACCAGTAAGACC  HTO-02-M-4m-810-GGTCGAGAGCATTCAA HTO-03-F-20m-805-CTTGCCGCATGTCATT HTO-04-M-20m-815-AAAGCATTCTTCACGG HTO-05-M-20m-816-CTTTGTCTTTGTGAGG 
# 690                              1647                               641                              1070                              1378 
# HTO-06-F-20m-806-TATGCTGCCACGGTAA  HTO-07-M-4m-811-GAGTCTGCCAGTATCC  HTO-08-F-4m-801-TATAGAACGCCAGGCC  HTO-09-F-4m-802-TGCCTATGAAACAAGG  HTO-10-M-4m-812-CCGATTGTAACAGACC 
# 1331                              1021                              1680                              1036                               682 

#######################
# create condition label
my.YF <- grep("F-4m" , perit.NIAv3.singlets$MULTI_classification)
my.OF <- grep("F-20m", perit.NIAv3.singlets$MULTI_classification)
my.YM <- grep("M-4m" , perit.NIAv3.singlets$MULTI_classification)
my.OM <- grep("M-20m", perit.NIAv3.singlets$MULTI_classification)

Condition <- rep("NA", length(colnames(perit.NIAv3.singlets@assays$RNA)))
Condition[ my.YF  ]   <- "YF"
Condition[ my.OF  ]   <- "OF"
Condition[ my.YM  ]   <- "YM"
Condition[ my.OM  ]   <- "OM"

Condition <- data.frame(Condition)
rownames(Condition) <- colnames(perit.NIAv3.singlets@assays$RNA)

perit.NIAv3.singlets <- AddMetaData(object = perit.NIAv3.singlets, metadata = as.vector(Condition), col.name = "Condition")


#######################
# create sample label
my.YF1 <- grep("F-4m-800" , perit.NIAv3.singlets$MULTI_classification)
my.YF2 <- grep("F-4m-801" , perit.NIAv3.singlets$MULTI_classification)
my.YF3 <- grep("F-4m-802" , perit.NIAv3.singlets$MULTI_classification)
my.OF1 <- grep("F-20m-805", perit.NIAv3.singlets$MULTI_classification)
my.OF2 <- grep("F-20m-806", perit.NIAv3.singlets$MULTI_classification)
my.YM1 <- grep("M-4m-810" , perit.NIAv3.singlets$MULTI_classification)
my.YM2 <- grep("M-4m-811" , perit.NIAv3.singlets$MULTI_classification)
my.YM3 <- grep("M-4m-812" , perit.NIAv3.singlets$MULTI_classification)
my.OM1 <- grep("M-20m-815", perit.NIAv3.singlets$MULTI_classification)
my.OM2 <- grep("M-20m-816", perit.NIAv3.singlets$MULTI_classification)

Sample_ID <- rep("NA", length(colnames(perit.NIAv3.singlets@assays$RNA)))
Sample_ID[ my.YF1  ]   <- "NIA_YF1"
Sample_ID[ my.YF2  ]   <- "NIA_YF2"
Sample_ID[ my.YF3  ]   <- "NIA_YF3"
Sample_ID[ my.OF1  ]   <- "NIA_OF1"
Sample_ID[ my.OF2  ]   <- "NIA_OF2"
Sample_ID[ my.YM1  ]   <- "NIA_YM1"
Sample_ID[ my.YM2  ]   <- "NIA_YM2"
Sample_ID[ my.YM3  ]   <- "NIA_YM3"
Sample_ID[ my.OM1  ]   <- "NIA_OM1"
Sample_ID[ my.OM2  ]   <- "NIA_OM2"

Sample_ID <- data.frame(Sample_ID)
rownames(Sample_ID) <- colnames(perit.NIAv3.singlets@assays$RNA)

perit.NIAv3.singlets <- AddMetaData(object = perit.NIAv3.singlets, metadata = as.vector(Sample_ID), col.name = "Sample_ID")

#### check
head(perit.NIAv3.singlets@meta.data)


#### Parse Cell Cyle information

# write predictions to file
write.table(perit.NIAv3.singlets@meta.data, file = paste(Sys.Date(),"Peritoneal_cells_aging_v3NIA_CellCycle_predictions.txt", sep = "_"), sep = "\t", quote = F)

save(perit.NIAv3.singlets, file = paste0(Sys.Date(),"_NIAv3_Combined_Singlets_ONLY_Seurat_object.RData"))
################################################################################################################################################################


################################################################################################################################################################
##### 8. Visualization of potential marker gene expression

pdf(paste(Sys.Date(),"NIAv3_Peritoneal_cells_aging_Feature_plot_Singlets.pdf", sep = "_"), width = 15, height = 15)
FeaturePlot(object = perit.NIAv3.singlets, features = c("Cd79a","Cd19")  )
FeaturePlot(object = perit.NIAv3.singlets, features = c("Adgre1","Itgam","Bhlhe40","Cd14")  )
FeaturePlot(object = perit.NIAv3.singlets, features = c("Cd3e", "Cd4","Cd8a")  )
FeaturePlot(object = perit.NIAv3.singlets, features = c("Ly6g")  )
dev.off()

pdf(paste(Sys.Date(),"NIAv3_Peritoneal_cells_aging_XYgenes_ridge_plot_Singlets.pdf", sep = "_"))
RidgePlot(object = perit.NIAv3.singlets, features = c("Ddx3y","Xist"), ncol = 1, group.by = "Condition")
dev.off()
############################################################################################################


#######################
sink(file = paste0(Sys.Date(),"_NIAv3_Perit_Seurat_preprocessing_session_Info.txt"))
sessionInfo()
sink()
