setwd('/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/Peritoneal_scRNAseq/Combined_Analysis/NEW/Preprocessing/JAXv3')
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
cellRanger.JAX_PL.1  <- load10X("/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/Peritoneal_scRNAseq/v3_set/Cell_Ranger/JAX_perit_pool1/outs/")
cellRanger.JAX_PL.2  <- load10X("/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/Peritoneal_scRNAseq/v3_set/Cell_Ranger/JAX_perit_pool2/outs/")
cellRanger.JAX_PL.3  <- load10X("/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/Peritoneal_scRNAseq/v3_set/Cell_Ranger/JAX_perit_pool3/outs/")

# estimate RNA soup from bottom 10% droplets
cellRanger.JAX_PL.1 <- autoEstCont(cellRanger.JAX_PL.1) # Estimated global rho of 0.02
cellRanger.JAX_PL.2 <- autoEstCont(cellRanger.JAX_PL.2) # Estimated global rho of 0.02
cellRanger.JAX_PL.3 <- autoEstCont(cellRanger.JAX_PL.3) # Estimated global rho of 0.01

# adjust counts based on RNA soup (and round)
out.JAX_PL.1 <- adjustCounts(cellRanger.JAX_PL.1, roundToInt=TRUE)
out.JAX_PL.2 <- adjustCounts(cellRanger.JAX_PL.2, roundToInt=TRUE)
out.JAX_PL.3 <- adjustCounts(cellRanger.JAX_PL.3, roundToInt=TRUE)

# get seurat objects
seurat.JAX_PL.1 <- CreateSeuratObject( out.JAX_PL.1 )
seurat.JAX_PL.2 <- CreateSeuratObject( out.JAX_PL.2 )
seurat.JAX_PL.3 <- CreateSeuratObject( out.JAX_PL.3 )

# Merge cleaned seurat objects
perit.JAXv3 <- merge(seurat.JAX_PL.1, 
                        y =  c(seurat.JAX_PL.2,
                               seurat.JAX_PL.3), 
                        add.cell.ids = c("PL_pool1",
                                         "PL_pool2",
                                         "PL_pool3"), 
                        project = "10x_JAXv3_peritoneal")
perit.JAXv3
# An object of class Seurat 
# 32285 features across 18618 samples within 1 assay 
# Active assay: RNA (32285 features, 0 variable features)

# create batch label
Batch <- rep("NA", length(colnames(perit.JAXv3@assays$RNA)))
Batch[ grep("PL_pool1"  , colnames(perit.JAXv3@assays$RNA)) ]   <- "JAXPool_1"
Batch[ grep("PL_pool2"  , colnames(perit.JAXv3@assays$RNA)) ]   <- "JAXPool_2"
Batch[ grep("PL_pool3"  , colnames(perit.JAXv3@assays$RNA)) ]   <- "JAXPool_3"
Batch <- data.frame(Batch)
rownames(Batch) <- colnames(perit.JAXv3@assays$RNA)


# create chemistry label
Chemistry <- rep("10xv3", length(colnames(perit.JAXv3@assays$RNA)))
Chemistry <- data.frame(Chemistry)
rownames(Chemistry) <- colnames(perit.JAXv3@assays$RNA)


# update Seurat with metadata
perit.JAXv3 <- AddMetaData(object = perit.JAXv3, metadata = as.vector(Batch)        , col.name = "Batch"           )
perit.JAXv3 <- AddMetaData(object = perit.JAXv3, metadata = as.vector(Chemistry)    , col.name = "Chemistry"       )
################################################################################################################################################################



################################################################################################################################################################
#### 2. QC on mitochondrial reads and depth
# The number of genes and UMIs (nGene and nUMI) are automatically calculated for every object by Seurat.  
# The % of UMI mapping to MT-genes is a common scRNA-seq QC metric.

# set identity for analyses/processing
perit.JAXv3 <- SetIdent(perit.JAXv3, value = "Batch")

### QC on mitochondrial reads
perit.JAXv3[["percent.mito"]] <- PercentageFeatureSet(perit.JAXv3, pattern = "^mt-")

pdf(paste(Sys.Date(),"JAXv3_Peritoneal_cells_aging_violinPlots_QC_gene_UMI_mito.pdf", sep = "_"), height = 5, width = 10)
VlnPlot(object = perit.JAXv3, features = c("nFeature_RNA", "nCount_RNA", "percent.mito"), ncol = 3, pt.size = 0.1)
dev.off()

# FeatureScatter is typically used to visualize feature-feature relationships, but can be used
# for anything calculated by the object, i.e. columns in object metadata, PC scores etc.

plot1 <- FeatureScatter(perit.JAXv3, feature1 = "nCount_RNA", feature2 = "percent.mito")
plot2 <- FeatureScatter(perit.JAXv3, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")

pdf(paste(Sys.Date(),"JAXv3_Peritoneal_cells_aging_QC_scatter.pdf", sep = "_"), height = 5, width = 10)
plot1 + plot2
dev.off()

# We filter out cells that have unique gene counts or less than 300  
perit.JAXv3 <- subset(perit.JAXv3, subset = nFeature_RNA > 300 & percent.mito < 25 & nFeature_RNA < 6000)
perit.JAXv3
# An object of class Seurat 
# 32285 features across 17212 samples within 1 assay 
# Active assay: RNA (32285 features, 0 variable features)

plot1 <- FeatureScatter(perit.JAXv3, feature1 = "nCount_RNA", feature2 = "percent.mito")
plot2 <- FeatureScatter(perit.JAXv3, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")

pdf(paste(Sys.Date(),"JAXv3_Peritoneal_cells_aging_QC_scatter_post_filter.pdf", sep = "_"), height = 5, width = 10)
plot1 + plot2
dev.off()
################################################################################################################################################################


################################################################################################################################################################
#### 3. Normalizing the data
# global-scaling normalization method ???LogNormalize??? that normalizes the gene expression measurements for each cell by the total expression, 
# multiplies this by a scale factor (10,000 by default), and log-transforms the result.
perit.JAXv3 <- NormalizeData(object = perit.JAXv3, normalization.method = "LogNormalize",  scale.factor = 10000)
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
perit.JAXv3 <- CellCycleScoring(object = perit.JAXv3, s.features = s.genes, g2m.features = g2m.genes, set.ident = TRUE)

# view cell cycle scores and phase assignments
head(x = perit.JAXv3@meta.data)
#                               orig.ident nCount_RNA nFeature_RNA     Batch Chemistry percent.mito      S.Score   G2M.Score Phase old.ident
# PL_pool1_AAACCCAAGCCTCTTC-1 SeuratProject      18809         3765 JAXPool_1     10xv3     2.769951 -0.051257049 -0.05155978    G1 JAXPool_1
# PL_pool1_AAACCCAAGTTGGCGA-1 SeuratProject       7839         2105 JAXPool_1     10xv3     4.158694 -0.034831835 -0.00839402    G1 JAXPool_1
# PL_pool1_AAACCCACAAGTGGAC-1 SeuratProject       4301         1669 JAXPool_1     10xv3     4.138572 -0.008096221  0.09506637   G2M JAXPool_1
# PL_pool1_AAACCCACAGCTCCTT-1 SeuratProject       8548         2626 JAXPool_1     10xv3     1.497426 -0.048822405 -0.02937206    G1 JAXPool_1
# PL_pool1_AAACCCAGTATGCTTG-1 SeuratProject       5625         1930 JAXPool_1     10xv3     3.271111 -0.004985113  0.06034176   G2M JAXPool_1
# PL_pool1_AAACCCAGTTAACAGA-1 SeuratProject       2423         1095 JAXPool_1     10xv3     2.228642  0.014407574 -0.11117831     S JAXPool_1
################################################################################################################################################################


#########################################################################################################################
##### 5. Run normalization, dimensionality reduction, UMAP and clustering

# Normalize data for further processing
perit.JAXv3 <- SCTransform(object = perit.JAXv3, vars.to.regress = c("nFeature_RNA", "percent.mito"))
perit.JAXv3 <- RunPCA(perit.JAXv3)

# Determine the ‘dimensionality’ of the dataset
pdf(paste0(Sys.Date(), "_Peritoneal_Lavage_JAXv3_elbowplot.pdf"))
ElbowPlot(perit.JAXv3, ndims = 50)
dev.off()

################################################################################
# https://hbctraining.github.io/scRNA-seq/lessons/elbow_plot_metric.html
# To give us an idea of the number of PCs needed to be included:
# We can calculate where the principal components start to elbow by taking the larger value of:
#    - The point where the principal components only contribute 5% of standard deviation
#    - The principal components cumulatively contribute 90% of the standard deviation.
#    - The point where the percent change in variation between the consecutive PCs is less than 0.1%.

# Determine percent of variation associated with each PC
pct <- perit.JAXv3[["pca"]]@stdev / sum(perit.JAXv3[["pca"]]@stdev) * 100

# Calculate cumulative percents for each PC
cumu <- cumsum(pct)

# Determine which PC exhibits cumulative percent greater than 90% and % variation associated with the PC as less than 5
co1 <- which(cumu > 90 & pct < 5)[1]
co1 # 41

# Determine the difference between variation of PC and subsequent PC
co2 <- sort(which((pct[1:length(pct) - 1] - pct[2:length(pct)]) > 0.1), decreasing = T)[1] + 1

# last point where change of % of variation is more than 0.1%.
co2 # 16

# Minimum of the two calculation
pcs <- min(co1, co2)
pcs # 16

# Based on these metrics, first 16 PCs to generate the clusters.
# We can plot the elbow plot again and overlay the information determined using our metrics:

# Create a dataframe with values
plot_df <- data.frame(pct  = pct,
                      cumu = cumu,
                      rank = 1:length(pct))

# Elbow plot to visualize
pdf(paste0(Sys.Date(), "_Peritoneal_Lavage_JAXv3_elbowplot_threshold_analysis.pdf"), height = 5, width= 6)
ggplot(plot_df, aes(cumu, pct, label = rank, color = rank > pcs)) +
  geom_text() +
  geom_vline(xintercept = 90, color = "grey") +
  geom_hline(yintercept = min(pct[pct > 5]), color = "grey") +
  theme_bw()
dev.off()
###############################################################################

### run UMAP and clustering analysis
perit.JAXv3 <- RunUMAP(perit.JAXv3, dims = 1:pcs)
perit.JAXv3 <- FindNeighbors(perit.JAXv3, dims = 1:pcs)
perit.JAXv3 <- FindClusters(object = perit.JAXv3)
#########################################################################################################################



#########################################################################################################################
##### 6. Find and remove doublets


#############################################################################################################
##############################   A. Doublet Finder [based on gene expression]  ############################## 
#############################################################################################################

#### need to split by original 10x sample to make sure to identify real doublets when running doublet finding

# Setup the Seurat objects as a list
perit.list <- SplitObject(perit.JAXv3, split.by = "Batch")

## Assume doublet rate based on 10x information (+ 20% cells to be safe)
pred.dblt.rate <- predict(pred_dblt_lm, data.frame("cell_number" = 1.2 * unlist(lapply(perit.list, ncol))))/100
pred.dblt.rate
#    Pool_1    Pool_2    Pool_3 
# 0.0501408 0.0562656 0.0588000 

# loop over sample
for (i in 1:length(perit.list)) {
  
  ## pK Identification (no ground-truth)
  sweep.res.list_perit <- paramSweep_v3(perit.list[[i]], PCs = 1:pcs, sct = TRUE, num.cores	 = 4)
  sweep.stats_perit    <- summarizeSweep(sweep.res.list_perit , GT = FALSE)
  bcmvn_perit          <- find.pK(sweep.stats_perit)
  
  # need some R gymnastics since the Pk is stored as a factor for some reason
  # to get the pK number, need to first convert to character and THEN to numeric
  # numeric first yeild row number
  pk.perit <- as.numeric(as.character(bcmvn_perit[as.numeric(bcmvn_perit$pK[bcmvn_perit$BCmetric == max(bcmvn_perit$BCmetric)]),"pK"]))
  
  ## Homotypic Doublet Proportion Estimate
  homotypic.prop <- modelHomotypic(perit.list[[i]]@meta.data$seurat_clusters)     ## ex: annotations <- seu_kidney@meta.data$ClusteringResults
  nExp_poi       <- round(pred.dblt.rate[i]*nrow(perit.list[[i]]@meta.data))        ## Assuming doublet formation rate based on 10x manual
  
  ## Run DoubletFinder with varying classification stringencies
  perit.list[[i]] <- doubletFinder_v3(perit.list[[i]], PCs = 1:30, pN = 0.25, pK = pk.perit, nExp = nExp_poi,     reuse.pANN = FALSE, sct = T)
  
  # rename column to enable subsetting
  colnames(perit.list[[i]]@meta.data)[grep("DF.classifications_0.25",colnames(perit.list[[i]]@meta.data))] <- "DoubletFinder"
  
}

# plot UMAP plots for each pool
for (i in 1:length(perit.list)) {
  
  # get classification name
  pdf(paste(Sys.Date(),"JAX_Peritoneal",names(perit.list)[i],"Doublet_Finder_UMAP.pdf", sep = "_"), height = 5, width = 5)
  print(DimPlot(perit.list[[i]], reduction = "umap", group.by = "DoubletFinder"))
  dev.off()
}


save(perit.list, file = paste0(Sys.Date(),"_JAXv3_Peritoneal_cells_aging_Seurat_object_DoubletFinderList.RData"))


#############################################################################################################
##############################  B. HTO analysis [based on TotalSeq antibodies]  ############################# 
#############################################################################################################

#################################################################
############### a. read in cite-seq tools results ###############
#################################################################

################################ read HTO libraries 1
HTO_p1 <- Read10X('/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/Peritoneal_scRNAseq/v3_set/HTO_analysis/perit_p_HTO_1_HTO_parsed/umi_count', gene.column=1)
HTO_p1 <- HTO_p1[1:4,] # remove unmapped

# need to clean up cells with no HTOs
my.zero <- which(colSums(as.matrix(HTO_p1)) < 100)
HTO_p1 <- HTO_p1[,-my.zero] # remove cells with no hashtag
dim(HTO_p1) # 4 6369

################################ read HTO libraries 2
HTO_p2 <- Read10X('/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/Peritoneal_scRNAseq/v3_set/HTO_analysis/perit_p_HTO_2_HTO_parsed/umi_count', gene.column=1)
HTO_p2 <- HTO_p2[1:4,] # remove unmapped

# need to clean up cells with no HTOs
my.zero <- which(colSums(as.matrix(HTO_p2)) < 100)
HTO_p2 <- HTO_p2[,-my.zero] # remove cells with no hashtag
dim(HTO_p2) #  4 7076

################################ read HTO libraries 3
HTO_p3 <- Read10X('/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/Peritoneal_scRNAseq/v3_set/HTO_analysis/perit_p_HTO_3_HTO_parsed/umi_count', gene.column=1)
HTO_p3 <- HTO_p3[1:4,] # remove unmapped

# need to clean up cells with no HTOs
my.zero <- which(colSums(as.matrix(HTO_p3)) < 100)
HTO_p3 <- HTO_p3[,-my.zero] # remove cells with no hashtag
dim(HTO_p3) # 4 7322


################################################################
###############  b. Filter and demultiplex data  ###############
################################################################

# extract barcode information
perit.list[[1]] <- AddMetaData(object = perit.list[[1]], metadata = as.vector(unlist(lapply(strsplit(rownames(perit.list[[1]]@meta.data),"_|-"),'[[',3))), col.name = "barcode")
perit.list[[2]] <- AddMetaData(object = perit.list[[2]], metadata = as.vector(unlist(lapply(strsplit(rownames(perit.list[[2]]@meta.data),"_|-"),'[[',3))), col.name = "barcode")
perit.list[[3]] <- AddMetaData(object = perit.list[[3]], metadata = as.vector(unlist(lapply(strsplit(rownames(perit.list[[3]]@meta.data),"_|-"),'[[',3))), col.name = "barcode")


################################ process Pool #1 ################################
# Select cell barcodes detected by both RNA and HTO
joint.bcs.1 <- intersect(colnames(HTO_p1), perit.list[[1]]@meta.data$barcode) # 5090

# Subset RNA Suerat object by joint cell barcodes
JAX.p1.umis <- perit.list[[1]][, perit.list[[1]]@meta.data$barcode  %in% joint.bcs.1]

# Subset HTO counts by joint cell barcodes (correct order from subsetted seurat above)
JAX.p1.htos <- as.matrix(HTO_p1[, JAX.p1.umis@meta.data$barcode])

# make names that will correspond to Seurat cell names
colnames(JAX.p1.htos) <- rownames(JAX.p1.umis@meta.data)

# Confirm that the HTO have the correct names
rownames(JAX.p1.htos) # "HTO1_F_4m_1-ACCCACCAGTAAGAC"  "HTO2_M_4m_1-GGTCGAGAGCATTCA"  "HTO3_F_20m_1-CTTGCCGCATGTCAT" "HTO4_M_20m_1-AAAGCATTCTTCACG"

# create a Seurat object copy
JAX.p1.hashtag <- JAX.p1.umis

# Normalize RNA data with log normalization
JAX.p1.hashtag <- NormalizeData(JAX.p1.hashtag, normalization.method = "LogNormalize",  scale.factor = 10000)

# Find and scale variable features
JAX.p1.hashtag <- FindVariableFeatures(JAX.p1.hashtag, selection.method = "mean.var.plot")
JAX.p1.hashtag <- ScaleData(JAX.p1.hashtag, features = VariableFeatures(JAX.p1.hashtag))

# Add HTO data as a new assay independent from RNA
JAX.p1.hashtag[["HTO"]] <- CreateAssayObject(counts = JAX.p1.htos)

# Normalize HTO data, here we use centered log-ratio (CLR) transformation
JAX.p1.hashtag <- NormalizeData(JAX.p1.hashtag, assay = "HTO", normalization.method = "CLR")

# Demultiplex cells based on HTO enrichment
JAX.p1.hashtag <- MULTIseqDemux(JAX.p1.hashtag, assay = "HTO") # https://github.com/satijalab/seurat/issues/2549

# Global classification results
table(JAX.p1.hashtag$MULTI_ID)
# Doublet  HTO1-F-4m-1-ACCCACCAGTAAGAC  HTO2-M-4m-1-GGTCGAGAGCATTCA HTO3-F-20m-1-CTTGCCGCATGTCAT HTO4-M-20m-1-AAAGCATTCTTCACG                     Negative 
#     211                         1128                         1096                         1292                         1245                          118 

# Visualize enrichment for selected HTOs with ridge plots, and group cells based on the max HTO signal
Idents(JAX.p1.hashtag) <- "MULTI_ID"

pdf(paste0(Sys.Date(),"_JAXv3_Pool1_HTO_id_ridge_plot.pdf"), height = 10, width = 15)
RidgePlot(JAX.p1.hashtag, assay = "HTO", features = rownames(JAX.p1.hashtag[["HTO"]]), ncol = 2)
dev.off()

pdf(paste0(Sys.Date(),"_JAXv3_Pool1_HTO1_2_feature_Scatter_plot.pdf"), height = 5, width = 10)
FeatureScatter(JAX.p1.hashtag, feature1 = "HTO3-F-20m-1-CTTGCCGCATGTCAT", feature2 = "HTO4-M-20m-1-AAAGCATTCTTCACG")
dev.off()

# Compare number of UMIs for singlets, doublets and negative cells
pdf(paste0(Sys.Date(),"_JAXv3_Pool1_nCount_RNA_violin_based_on_HTO_Demux.pdf"), height = 10, width = 15)
VlnPlot(JAX.p1.hashtag, features = "nCount_RNA", pt.size = 0.1, log = TRUE)
dev.off()

# Generate a two dimensional UMAP embedding for HTOs (grouping cells by singlets and doublets for simplicity)
# First, we will remove HTO-negative cells from the object (since they can't be attributed anyway)
JAX.p1.hashtag.subset <- subset(JAX.p1.hashtag, idents = "Negative", invert = TRUE)

# Calculate a UMAP embedding of the HTO data
DefaultAssay(JAX.p1.hashtag.subset) <- "HTO"
JAX.p1.hashtag.subset <- ScaleData(JAX.p1.hashtag.subset, features = rownames(JAX.p1.hashtag.subset), verbose = FALSE)
JAX.p1.hashtag.subset <- RunPCA(JAX.p1.hashtag.subset, features = rownames(JAX.p1.hashtag.subset), approx = FALSE)
JAX.p1.hashtag.subset <- RunUMAP(JAX.p1.hashtag.subset, dims = 1:4, perplexity = 100, check_duplicates = FALSE)

pdf(paste0(Sys.Date(),"_JAXv3_Pool1_UMAP_hashtag.pdf"), height = 6, width = 10)
DimPlot(JAX.p1.hashtag.subset)
dev.off()

# create metadata column to plot HTO heatmap
JAX.p1.hashtag@meta.data$HTO.global <- rep("Singlet",dim(JAX.p1.hashtag@meta.data)[1])
JAX.p1.hashtag@meta.data$HTO.global[JAX.p1.hashtag@meta.data$MULTI_ID %in% "Doublet"] <- "Doublet"
JAX.p1.hashtag@meta.data$HTO.global[JAX.p1.hashtag@meta.data$MULTI_ID %in% "Negative"] <- "Negative"

# Create an HTO heatmap, based on Figure 1C in the Cell Hashing paper.
pdf(paste0(Sys.Date(),"_JAXv3_Pool1_HTO_heatmap.pdf"), height = 5, width = 9)
HTOHeatmap(JAX.p1.hashtag, assay = "HTO",
           classification = "MULTI_ID",
           global.classification = "HTO.global")
dev.off()

save(JAX.p1.hashtag, file = paste0(Sys.Date(),"_JAXv3_Pool1_post_HTO_Demux.RData"))

################################ process Pool #2 ################################
# Select cell barcodes detected by both RNA and HTO
joint.bcs.2 <- intersect(colnames(HTO_p2), perit.list[[2]]@meta.data$barcode) # 5744

# Subset RNA Suerat object by joint cell barcodes
JAX.p2.umis <- perit.list[[2]][, perit.list[[2]]@meta.data$barcode  %in% joint.bcs.2]

# Subset HTO counts by joint cell barcodes (correct order from subsetted seurat above)
JAX.p2.htos <- as.matrix(HTO_p2[, JAX.p2.umis@meta.data$barcode])

# make names that will correspond to Seurat cell names
colnames(JAX.p2.htos) <- rownames(JAX.p2.umis@meta.data)

# Confirm that the HTO have the correct names
rownames(JAX.p2.htos) # "HTO6_F_20m_2-TATGCTGCCACGGTA"  "HTO7_M_4m_2-GAGTCTGCCAGTATC"   "HTO8_F_4m_2-TATAGAACGCCAGGC"   "HTO10_M_20m_3-CCGATTGTAACAGAC"

# create a Seurat object copy
JAX.p2.hashtag <- JAX.p2.umis

# Normalize RNA data with log normalization
JAX.p2.hashtag <- NormalizeData(JAX.p2.hashtag, normalization.method = "LogNormalize",  scale.factor = 10000)

# Find and scale variable features
JAX.p2.hashtag <- FindVariableFeatures(JAX.p2.hashtag, selection.method = "mean.var.plot")
JAX.p2.hashtag <- ScaleData(JAX.p2.hashtag, features = VariableFeatures(JAX.p2.hashtag))

# Add HTO data as a new assay independent from RNA
JAX.p2.hashtag[["HTO"]] <- CreateAssayObject(counts = JAX.p2.htos)

# Normalize HTO data, here we use centered log-ratio (CLR) transformation
JAX.p2.hashtag <- NormalizeData(JAX.p2.hashtag, assay = "HTO", normalization.method = "CLR")

# Demultiplex cells based on HTO enrichment
JAX.p2.hashtag <- MULTIseqDemux(JAX.p2.hashtag, assay = "HTO") # https://github.com/satijalab/seurat/issues/2549

# Global classification results
table(JAX.p2.hashtag$MULTI_ID)
# Doublet HTO10-M-20m-3-CCGATTGTAACAGAC  HTO6-F-20m-2-TATGCTGCCACGGTA   HTO7-M-4m-2-GAGTCTGCCAGTATC   HTO8-F-4m-2-TATAGAACGCCAGGC                      Negative 
#     236                          1300                          1150                          1479                          1485                            94 

# Visualize enrichment for selected HTOs with ridge plots, and group cells based on the max HTO signal
Idents(JAX.p2.hashtag) <- "MULTI_ID"

pdf(paste0(Sys.Date(),"_JAXv3_Pool2_HTO_id_ridge_plot.pdf"), height = 10, width = 15)
RidgePlot(JAX.p2.hashtag, assay = "HTO", features = rownames(JAX.p2.hashtag[["HTO"]]), ncol = 2)
dev.off()

pdf(paste0(Sys.Date(),"_JAXv3_Pool2_HTO10_6_feature_Scatter_plot.pdf"), height = 5, width = 10)
FeatureScatter(JAX.p2.hashtag, feature1 = "HTO10-M-20m-3-CCGATTGTAACAGAC", feature2 = "HTO6-F-20m-2-TATGCTGCCACGGTA")
dev.off()

# Compare number of UMIs for singlets, doublets and negative cells
pdf(paste0(Sys.Date(),"_JAXv3_Pool2_nCount_RNA_violin_based_on_HTO_Demux.pdf"), height = 10, width = 15)
VlnPlot(JAX.p2.hashtag, features = "nCount_RNA", pt.size = 0.1, log = TRUE)
dev.off()

# Generate a two dimensional UMAP embedding for HTOs (grouping cells by singlets and doublets for simplicity)
# First, we will remove HTO-negative cells from the object (since they can't be attributed anyway)
JAX.p2.hashtag.subset <- subset(JAX.p2.hashtag, idents = "Negative", invert = TRUE)

# Calculate a UMAP embedding of the HTO data
DefaultAssay(JAX.p2.hashtag.subset) <- "HTO"
JAX.p2.hashtag.subset <- ScaleData(JAX.p2.hashtag.subset, features = rownames(JAX.p2.hashtag.subset), verbose = FALSE)
JAX.p2.hashtag.subset <- RunPCA(JAX.p2.hashtag.subset, features = rownames(JAX.p2.hashtag.subset), approx = FALSE)
JAX.p2.hashtag.subset <- RunUMAP(JAX.p2.hashtag.subset, dims = 1:4, perplexity = 100, check_duplicates = FALSE)

pdf(paste0(Sys.Date(),"_JAXv3_Pool2_UMAP_hashtag.pdf"), height = 6, width = 10)
DimPlot(JAX.p2.hashtag.subset)
dev.off()

# create metadata column to plot HTO heatmap
JAX.p2.hashtag@meta.data$HTO.global <- rep("Singlet",dim(JAX.p2.hashtag@meta.data)[1])
JAX.p2.hashtag@meta.data$HTO.global[JAX.p2.hashtag@meta.data$MULTI_ID %in% "Doublet"] <- "Doublet"
JAX.p2.hashtag@meta.data$HTO.global[JAX.p2.hashtag@meta.data$MULTI_ID %in% "Negative"] <- "Negative"

# Create an HTO heatmap, based on Figure 1C in the Cell Hashing paper.
pdf(paste0(Sys.Date(),"_JAXv3_Pool2_HTO_heatmap.pdf"), height = 5, width = 9)
HTOHeatmap(JAX.p2.hashtag, assay = "HTO",
           classification = "MULTI_ID",
           global.classification = "HTO.global")
dev.off()

save(JAX.p2.hashtag, file = paste0(Sys.Date(),"_JAXv3_Pool2_post_HTO_Demux.RData"))


################################ process Pool #3 ################################
# Select cell barcodes detected by both RNA and HTO
joint.bcs.3 <- intersect(colnames(HTO_p3), perit.list[[3]]@meta.data$barcode) # 5893

# Subset RNA Suerat object by joint cell barcodes
JAX.p3.umis <- perit.list[[3]][, perit.list[[3]]@meta.data$barcode  %in% joint.bcs.3] 

# Subset HTO counts by joint cell barcodes (correct order from subsetted seurat above)
JAX.p3.htos <- as.matrix(HTO_p3[, JAX.p3.umis@meta.data$barcode])

# make names that will correspond to Seurat cell names
colnames(JAX.p3.htos) <- rownames(JAX.p3.umis@meta.data)

# Confirm that the HTO have the correct names
rownames(JAX.p3.htos) # "HTO5_M_20m_2-CTTTGTCTTTGTGAG" "HTO9_F_4m_3-TGCCTATGAAACAAG"  "HTO10_M_4m_3-CCGATTGTAACAGAC" "HTO7_F_20m_3-GAGTCTGCCAGTATC"

# create a Seurat object copy
JAX.p3.hashtag <- JAX.p3.umis

# Normalize RNA data with log normalization
JAX.p3.hashtag <- NormalizeData(JAX.p3.hashtag, normalization.method = "LogNormalize",  scale.factor = 10000)

# Find and scale variable features
JAX.p3.hashtag <- FindVariableFeatures(JAX.p3.hashtag, selection.method = "mean.var.plot")
JAX.p3.hashtag <- ScaleData(JAX.p3.hashtag, features = VariableFeatures(JAX.p3.hashtag))

# Add HTO data as a new assay independent from RNA
JAX.p3.hashtag[["HTO"]] <- CreateAssayObject(counts = JAX.p3.htos)

# Normalize HTO data, here we use centered log-ratio (CLR) transformation
JAX.p3.hashtag <- NormalizeData(JAX.p3.hashtag, assay = "HTO", normalization.method = "CLR")

# Demultiplex cells based on HTO enrichment
JAX.p3.hashtag <- MULTIseqDemux(JAX.p3.hashtag, assay = "HTO") # https://github.com/satijalab/seurat/issues/2549

# Global classification results
table(JAX.p3.hashtag$MULTI_ID)
# Doublet HTO10-M-4m-3-CCGATTGTAACAGAC HTO5-M-20m-2-CTTTGTCTTTGTGAG HTO7-F-20m-3-GAGTCTGCCAGTATC  HTO9-F-4m-3-TGCCTATGAAACAAG                     Negative 
# 345                         1429                         1228                         1380                         1426                           85 

# Visualize enrichment for selected HTOs with ridge plots, and group cells based on the max HTO signal
Idents(JAX.p3.hashtag) <- "MULTI_ID"

pdf(paste0(Sys.Date(),"_JAXv3_Pool3_HTO_id_ridge_plot.pdf"), height = 10, width = 15)
RidgePlot(JAX.p3.hashtag, assay = "HTO", features = rownames(JAX.p3.hashtag[["HTO"]]), ncol = 2)
dev.off()

pdf(paste0(Sys.Date(),"_JAXv3_Pool3_HTO10_5_feature_Scatter_plot.pdf"), height = 5, width = 10)
FeatureScatter(JAX.p3.hashtag, feature1 = "HTO10-M-4m-3-CCGATTGTAACAGAC", feature2 = "HTO5-M-20m-2-CTTTGTCTTTGTGAG")
dev.off()

# Compare number of UMIs for singlets, doublets and negative cells
pdf(paste0(Sys.Date(),"_JAXv3_Pool3_nCount_RNA_violin_based_on_HTO_Demux.pdf"), height = 10, width = 15)
VlnPlot(JAX.p3.hashtag, features = "nCount_RNA", pt.size = 0.1, log = TRUE)
dev.off()

# Generate a two dimensional UMAP embedding for HTOs (grouping cells by singlets and doublets for simplicity)
# First, we will remove HTO-negative cells from the object (since they can't be attributed anyway)
JAX.p3.hashtag.subset <- subset(JAX.p3.hashtag, idents = "Negative", invert = TRUE)

# Calculate a UMAP embedding of the HTO data
DefaultAssay(JAX.p3.hashtag.subset) <- "HTO"
JAX.p3.hashtag.subset <- ScaleData(JAX.p3.hashtag.subset, features = rownames(JAX.p3.hashtag.subset), verbose = FALSE)
JAX.p3.hashtag.subset <- RunPCA(JAX.p3.hashtag.subset, features = rownames(JAX.p3.hashtag.subset), approx = FALSE)
JAX.p3.hashtag.subset <- RunUMAP(JAX.p3.hashtag.subset, dims = 1:4, perplexity = 100, check_duplicates = FALSE)

pdf(paste0(Sys.Date(),"_JAXv3_Pool3_UMAP_hashtag.pdf"), height = 6, width = 10)
DimPlot(JAX.p3.hashtag.subset)
dev.off()

# create metadata column to plot HTO heatmap
JAX.p3.hashtag@meta.data$HTO.global <- rep("Singlet",dim(JAX.p3.hashtag@meta.data)[1])
JAX.p3.hashtag@meta.data$HTO.global[JAX.p3.hashtag@meta.data$MULTI_ID %in% "Doublet"] <- "Doublet"
JAX.p3.hashtag@meta.data$HTO.global[JAX.p3.hashtag@meta.data$MULTI_ID %in% "Negative"] <- "Negative"

# Create an HTO heatmap, based on Figure 1C in the Cell Hashing paper.
pdf(paste0(Sys.Date(),"_JAXv3_Pool3_HTO_heatmap.pdf"), height = 5, width = 9)
HTOHeatmap(JAX.p3.hashtag, assay = "HTO",
           classification = "MULTI_ID",
           global.classification = "HTO.global")
dev.off()

save(JAX.p3.hashtag, file = paste0(Sys.Date(),"_JAXv3_Pool3_post_HTO_Demux.RData"))


#############################################################################
###############  c. Merge split objects and compare doublets  ###############
#############################################################################

# combined the 3 objects
JAX.combined.calls <- merge(JAX.p1.hashtag,
                            y = c(JAX.p2.hashtag,
                                  JAX.p3.hashtag),
                            project = "10x_JAXv3_Peritoneal_cells")
JAX.combined.calls
# An object of class Seurat 
# 49305 features across 16727 samples within 3 assays 
# Active assay: SCT (17008 features, 0 variable features)
# 2 other assays present: RNA, HTO

# Compare HTO and scds calls
table(JAX.combined.calls@meta.data$DoubletFinder,JAX.combined.calls@meta.data$HTO.global)
#         Doublet Negative Singlet
# Doublet     213       28     592
# Singlet     579      269   15046

# Keep cells marked as singlets from both methods
perit.JAXv3.singlets <- JAX.combined.calls[, bitAnd(JAX.combined.calls@meta.data$DoubletFinder == "Singlet", JAX.combined.calls@meta.data$HTO.global == "Singlet")>0]
perit.JAXv3.singlets
# An object of class Seurat 
# 49305 features across 15046 samples within 3 assays 
# Active assay: SCT (17008 features, 0 variable features)
# 2 other assays present: RNA, HTO

################################################################################################################################################################


################################################################################################################################################################
##### 7. Update metadata information based on HTO and output information on cell cycling

table(perit.JAXv3.singlets$MULTI_classification)
# HTO1-F-4m-1-ACCCACCAGTAAGAC HTO10-M-20m-3-CCGATTGTAACAGAC  HTO10-M-4m-3-CCGATTGTAACAGAC   HTO2-M-4m-1-GGTCGAGAGCATTCA  HTO3-F-20m-1-CTTGCCGCATGTCAT  HTO4-M-20m-1-AAAGCATTCTTCACG 
#                        1084                          1265                          1374                          1049                          1254                          1199 
# HTO5-M-20m-2-CTTTGTCTTTGTGAG  HTO6-F-20m-2-TATGCTGCCACGGTA  HTO7-F-20m-3-GAGTCTGCCAGTATC   HTO7-M-4m-2-GAGTCTGCCAGTATC   HTO8-F-4m-2-TATAGAACGCCAGGC   HTO9-F-4m-3-TGCCTATGAAACAAG 
#                         1203                          1110                          1356                          1392                          1415                          1345 


#######################
# create condition label
my.YF <- grep("F-4m" , perit.JAXv3.singlets$MULTI_classification)
my.OF <- grep("F-20m", perit.JAXv3.singlets$MULTI_classification)
my.YM <- grep("M-4m" , perit.JAXv3.singlets$MULTI_classification)
my.OM <- grep("M-20m", perit.JAXv3.singlets$MULTI_classification)

Condition <- rep("NA", length(colnames(perit.JAXv3.singlets@assays$RNA)))
Condition[ my.YF  ]   <- "YF"
Condition[ my.OF  ]   <- "OF"
Condition[ my.YM  ]   <- "YM"
Condition[ my.OM  ]   <- "OM"

Condition <- data.frame(Condition)
rownames(Condition) <- colnames(perit.JAXv3.singlets@assays$RNA)

perit.JAXv3.singlets <- AddMetaData(object = perit.JAXv3.singlets, metadata = as.vector(Condition), col.name = "Condition")


#######################
# create sample label
my.YF1 <- grep("F-4m-1" , perit.JAXv3.singlets$MULTI_classification)
my.YF2 <- grep("F-4m-2" , perit.JAXv3.singlets$MULTI_classification)
my.YF3 <- grep("F-4m-3" , perit.JAXv3.singlets$MULTI_classification)
my.OF1 <- grep("F-20m-1", perit.JAXv3.singlets$MULTI_classification)
my.OF2 <- grep("F-20m-2", perit.JAXv3.singlets$MULTI_classification)
my.OF3 <- grep("F-20m-3", perit.JAXv3.singlets$MULTI_classification)
my.YM1 <- grep("M-4m-1" , perit.JAXv3.singlets$MULTI_classification)
my.YM2 <- grep("M-4m-2" , perit.JAXv3.singlets$MULTI_classification)
my.YM3 <- grep("M-4m-3" , perit.JAXv3.singlets$MULTI_classification)
my.OM1 <- grep("M-20m-1", perit.JAXv3.singlets$MULTI_classification)
my.OM2 <- grep("M-20m-2", perit.JAXv3.singlets$MULTI_classification)
my.OM3 <- grep("M-20m-3", perit.JAXv3.singlets$MULTI_classification)

Sample <- rep("NA", length(colnames(perit.JAXv3.singlets@assays$RNA)))
Sample[ my.YF1  ]   <- "JAX_YF1"
Sample[ my.YF2  ]   <- "JAX_YF2"
Sample[ my.YF3  ]   <- "JAX_YF3"
Sample[ my.OF1  ]   <- "JAX_OF1"
Sample[ my.OF2  ]   <- "JAX_OF2"
Sample[ my.OF3  ]   <- "JAX_OF3"
Sample[ my.YM1  ]   <- "JAX_YM1"
Sample[ my.YM2  ]   <- "JAX_YM2"
Sample[ my.YM3  ]   <- "JAX_YM3"
Sample[ my.OM1  ]   <- "JAX_OM1"
Sample[ my.OM2  ]   <- "JAX_OM2"
Sample[ my.OM3  ]   <- "JAX_OM3"

Sample <- data.frame(Sample)
rownames(Sample) <- colnames(perit.JAXv3.singlets@assays$RNA)

perit.JAXv3.singlets <- AddMetaData(object = perit.JAXv3.singlets, metadata = as.vector(Sample), col.name = "Sample_ID")

#### check
head(perit.JAXv3.singlets@meta.data)

#### Parse Cell Cyle information
# write predictions to file
write.table(perit.JAXv3.singlets@meta.data, file = paste(Sys.Date(),"JAXv3_Peritoneal_cells_aging_CellCycle_predictions.txt", sep = "_"), sep = "\t", quote = F)

# rerun UMAP
perit.JAXv3.singlets <- SCTransform(object = perit.JAXv3.singlets, vars.to.regress = c("nFeature_RNA", "percent.mito", "Batch"))
perit.JAXv3.singlets <- RunPCA(perit.JAXv3.singlets)
perit.JAXv3.singlets <- RunUMAP(perit.JAXv3.singlets, dims = 1:pcs)

# save annotated singlet object
save(perit.JAXv3.singlets, file = paste0(Sys.Date(),"_JAXv3_Combined_Singlets_ONLY_Seurat_object.RData"))
################################################################################################################################################################


################################################################################################################################################################
##### 8. Visualization of potential marker gene expression

pdf(paste(Sys.Date(),"JAXv3_Peritoneal_cells_aging_Feature_plot_Singlets.pdf", sep = "_"), width = 15, height = 15)
FeaturePlot(object = perit.JAXv3.singlets, features = c("Cd79a","Cd19")  )
FeaturePlot(object = perit.JAXv3.singlets, features = c("Adgre1","Itgam","Bhlhe40","Cd14")  )
FeaturePlot(object = perit.JAXv3.singlets, features = c("Cd3e", "Cd4","Cd8a")  )
FeaturePlot(object = perit.JAXv3.singlets, features = c("Ly6g")  )
dev.off()

pdf(paste(Sys.Date(),"JAXv3_Peritoneal_cells_aging_XYgenes_ridge_plot_Singlets.pdf", sep = "_"))
RidgePlot(object = perit.JAXv3.singlets, features = c("Ddx3y","Xist"), ncol = 1, group.by = "Condition")
dev.off()
############################################################################################################



#######################
sink(file = paste0(Sys.Date(),"_JAXv3_Perit_Seurat_preprocessing_session_Info.txt"))
sessionInfo()
sink()


