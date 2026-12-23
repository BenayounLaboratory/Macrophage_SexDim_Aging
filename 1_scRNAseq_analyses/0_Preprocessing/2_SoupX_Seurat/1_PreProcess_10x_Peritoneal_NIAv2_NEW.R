setwd('/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/Peritoneal_scRNAseq/Combined_Analysis/NEW/Preprocessing/NIAv2')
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

#########################################################################################################################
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
#########################################################################################################################


#########################################################################################################################
######## 1. Read data from CellRanger, perform background removal

########### A. Calculate and clean the contribution of ambient RNA with SoupX

# read 10x libraries cell ranger gene barcode matrices for SoupX
cellRanger.perit_YM1  <- load10X("/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/Peritoneal_scRNAseq/v2_set/Cell_Ranger/4m_Male_perit_pool_1/outs/"    )
cellRanger.perit_YF1  <- load10X("/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/Peritoneal_scRNAseq/v2_set/Cell_Ranger/4m_Female_perit_pool_1/outs/"  )
cellRanger.perit_OM1  <- load10X("/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/Peritoneal_scRNAseq/v2_set/Cell_Ranger/20m_Male_perit_pool_1/outs/"   )
cellRanger.perit_OF1  <- load10X("/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/Peritoneal_scRNAseq/v2_set/Cell_Ranger/20m_Female_perit_pool_1/outs/" )
cellRanger.perit_YM2  <- load10X("/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/Peritoneal_scRNAseq/v2_set/Cell_Ranger/4m_Male_perit_pool_2/outs/"    )
cellRanger.perit_YF2  <- load10X("/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/Peritoneal_scRNAseq/v2_set/Cell_Ranger/4m_Female_perit_pool_2/outs/"  )
cellRanger.perit_OM2  <- load10X("/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/Peritoneal_scRNAseq/v2_set/Cell_Ranger/20m_Male_perit_pool_2/outs/"   )
cellRanger.perit_OF2  <- load10X("/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/Peritoneal_scRNAseq/v2_set/Cell_Ranger/20m_Female_perit_pool_2/outs/" )

# estimate RNA soup from bottom 10% droplets
cellRanger.perit_YM1  <- autoEstCont(cellRanger.perit_YM1 ) # Estimated global rho of 0.03
cellRanger.perit_YF1  <- autoEstCont(cellRanger.perit_YF1 ) # Estimated global rho of 0.03
cellRanger.perit_OM1  <- autoEstCont(cellRanger.perit_OM1 ) # Estimated global rho of 0.02
cellRanger.perit_OF1  <- autoEstCont(cellRanger.perit_OF1 ) # Estimated global rho of 0.01
cellRanger.perit_YM2  <- autoEstCont(cellRanger.perit_YM2 ) # Estimated global rho of 0.04
cellRanger.perit_YF2  <- autoEstCont(cellRanger.perit_YF2 ) # Estimated global rho of 0.02
cellRanger.perit_OM2  <- autoEstCont(cellRanger.perit_OM2 ) # Estimated global rho of 0.04
cellRanger.perit_OF2  <- autoEstCont(cellRanger.perit_OF2 ) # Estimated global rho of 0.02

# adjust counts based on RNA soup (and round)
out.perit_YM1 <- adjustCounts(cellRanger.perit_YM1, roundToInt=TRUE)
out.perit_YF1 <- adjustCounts(cellRanger.perit_YF1, roundToInt=TRUE)
out.perit_OM1 <- adjustCounts(cellRanger.perit_OM1, roundToInt=TRUE)
out.perit_OF1 <- adjustCounts(cellRanger.perit_OF1, roundToInt=TRUE)
out.perit_YM2 <- adjustCounts(cellRanger.perit_YM2, roundToInt=TRUE)
out.perit_YF2 <- adjustCounts(cellRanger.perit_YF2, roundToInt=TRUE)
out.perit_OM2 <- adjustCounts(cellRanger.perit_OM2, roundToInt=TRUE)
out.perit_OF2 <- adjustCounts(cellRanger.perit_OF2, roundToInt=TRUE)

# get seurat objects
seurat.perit_YM1 <- CreateSeuratObject( out.perit_YM1 )
seurat.perit_YF1 <- CreateSeuratObject( out.perit_YF1 )
seurat.perit_OM1 <- CreateSeuratObject( out.perit_OM1 )
seurat.perit_OF1 <- CreateSeuratObject( out.perit_OF1 )
seurat.perit_YM2 <- CreateSeuratObject( out.perit_YM2 )
seurat.perit_YF2 <- CreateSeuratObject( out.perit_YF2 )
seurat.perit_OM2 <- CreateSeuratObject( out.perit_OM2 )
seurat.perit_OF2 <- CreateSeuratObject( out.perit_OF2 )


# Merge cleaned seurat objects
perit.NIAv2 <- merge(seurat.perit_YM1, 
                     y =  c(seurat.perit_YF1,
                            seurat.perit_OM1,
                            seurat.perit_OF1,
                            seurat.perit_YM2,
                            seurat.perit_YF2,
                            seurat.perit_OM2,
                            seurat.perit_OF2), 
                     add.cell.ids = c("perit_YM1",
                                      "perit_YF1",
                                      "perit_OM1",
                                      "perit_OF1",
                                      "perit_YM2",
                                      "perit_YF2",
                                      "perit_OM2",
                                      "perit_OF2"), 
                     project = "10x_NIAv2")
perit.NIAv2
# An object of class Seurat 
# 32285 features across 20750 samples within 1 assay 
# Active assay: RNA (32285 features, 0 variable features)


########### B. Add metadata
# create library label
Sample_ID <- rep("NA", length(colnames(perit.NIAv2@assays$RNA)))
Sample_ID[ grep("perit_YM1"  , colnames(perit.NIAv2@assays$RNA)) ]   <- "NIAv2_YM1"
Sample_ID[ grep("perit_YF1"  , colnames(perit.NIAv2@assays$RNA)) ]   <- "NIAv2_YF1"
Sample_ID[ grep("perit_OM1"  , colnames(perit.NIAv2@assays$RNA)) ]   <- "NIAv2_OM1"
Sample_ID[ grep("perit_OF1"  , colnames(perit.NIAv2@assays$RNA)) ]   <- "NIAv2_OF1"
Sample_ID[ grep("perit_YM2"  , colnames(perit.NIAv2@assays$RNA)) ]   <- "NIAv2_YM2"
Sample_ID[ grep("perit_YF2"  , colnames(perit.NIAv2@assays$RNA)) ]   <- "NIAv2_YF2"
Sample_ID[ grep("perit_OM2"  , colnames(perit.NIAv2@assays$RNA)) ]   <- "NIAv2_OM2"
Sample_ID[ grep("perit_OF2"  , colnames(perit.NIAv2@assays$RNA)) ]   <- "NIAv2_OF2"
Sample_ID <- data.frame(Sample_ID)
rownames(Sample_ID) <- colnames(perit.NIAv2@assays$RNA)

# create batch label
Batch <- rep("NA", length(colnames(perit.NIAv2@assays$RNA)))
Batch[ grep("1_"  , colnames(perit.NIAv2@assays$RNA)) ]   <- "NIAv2_Set1"
Batch[ grep("2_"  , colnames(perit.NIAv2@assays$RNA)) ]   <- "NIAv2_Set2"
Batch <- data.frame(Batch)
rownames(Batch) <- colnames(perit.NIAv2@assays$RNA)

# create condition label
Condition <- rep("NA", length(colnames(perit.NIAv2@assays$RNA)))
Condition[ grep("perit_YM"  , colnames(perit.NIAv2@assays$RNA)) ]   <- "YM"
Condition[ grep("perit_YF"  , colnames(perit.NIAv2@assays$RNA)) ]   <- "YF"
Condition[ grep("perit_OM"  , colnames(perit.NIAv2@assays$RNA)) ]   <- "OM"
Condition[ grep("perit_OF"  , colnames(perit.NIAv2@assays$RNA)) ]   <- "OF"
Condition <- data.frame(Condition)
rownames(Condition) <- colnames(perit.NIAv2@assays$RNA)

# create chemistry label
Chemistry <- rep("10xv2", length(colnames(perit.NIAv2@assays$RNA)))
Chemistry <- data.frame(Chemistry)
rownames(Chemistry) <- colnames(perit.NIAv2@assays$RNA)


# update Seurat with metadata
perit.NIAv2 <- AddMetaData(object = perit.NIAv2, metadata = as.vector(Sample_ID)    , col.name = "Sample_ID"       )
perit.NIAv2 <- AddMetaData(object = perit.NIAv2, metadata = as.vector(Batch)        , col.name = "Batch"           )
perit.NIAv2 <- AddMetaData(object = perit.NIAv2, metadata = as.vector(Condition)    , col.name = "Condition"       )
perit.NIAv2 <- AddMetaData(object = perit.NIAv2, metadata = as.vector(Chemistry)    , col.name = "Chemistry"       )

###############
head(perit.NIAv2@meta.data)
#                                 orig.ident nCount_RNA nFeature_RNA Sample_ID      Batch Condition Chemistry
# perit_YM1_AAACCTGCAGCCTATA-1 SeuratProject       1897          717 NIAv2_YM1 NIAv2_Set1        YM     10xv2
# perit_YM1_AAACGGGAGGCATTGG-1 SeuratProject       5999         1549 NIAv2_YM1 NIAv2_Set1        YM     10xv2
# perit_YM1_AAACGGGAGTGTCCAT-1 SeuratProject       6023         1878 NIAv2_YM1 NIAv2_Set1        YM     10xv2
# perit_YM1_AAACGGGTCTGAGGGA-1 SeuratProject       4223         1097 NIAv2_YM1 NIAv2_Set1        YM     10xv2
# perit_YM1_AAAGATGAGAATGTGT-1 SeuratProject       5131         1600 NIAv2_YM1 NIAv2_Set1        YM     10xv2
# perit_YM1_AAAGATGAGATCCGAG-1 SeuratProject       9264         1600 NIAv2_YM1 NIAv2_Set1        YM     10xv2

# set identity for analyses/processing
perit.NIAv2 <- SetIdent(perit.NIAv2, value = "Sample_ID")
#########################################################################################################################

#########################################################################################################################
#### 2. QC on mitochondrial reads and depth
# The number of genes and UMIs (nGene and nUMI) are automatically calculated for every object by Seurat.  
# The % of UMI mapping to MT-genes is a common scRNA-seq QC metric.
### QC on mitochondrial reads
perit.NIAv2[["percent.mito"]] <- PercentageFeatureSet(perit.NIAv2, pattern = "^mt-")

pdf(paste(Sys.Date(),"NIAv2_Peritoneal_cells_aging_violinPlots_QC_gene_UMI_mito.pdf", sep = "_"), height = 5, width = 10)
VlnPlot(object = perit.NIAv2, features = c("nFeature_RNA", "nCount_RNA", "percent.mito"), ncol = 3, pt.size = 0.1)
dev.off()

# FeatureScatter is typically used to visualize feature-feature relationships, but can be used
# for anything calculated by the object, i.e. columns in object metadata, PC scores etc.
plot1 <- FeatureScatter(perit.NIAv2, feature1 = "nCount_RNA", feature2 = "percent.mito")
plot2 <- FeatureScatter(perit.NIAv2, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")

pdf(paste(Sys.Date(),"NIAv2_Peritoneal_cells_aging_QC_scatter.pdf", sep = "_"), height = 5, width = 10)
plot1 + plot2
dev.off()

# We filter out cells that have unique gene counts or less than 300  
perit.NIAv2 <- subset(perit.NIAv2, subset = nFeature_RNA > 300 & percent.mito < 25 & nFeature_RNA < 3500)
perit.NIAv2
# An object of class Seurat 
# 32285 features across 19843 samples within 1 assay 
# Active assay: RNA (32285 features, 0 variable features)

plot1 <- FeatureScatter(perit.NIAv2, feature1 = "nCount_RNA", feature2 = "percent.mito")
plot2 <- FeatureScatter(perit.NIAv2, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")

pdf(paste(Sys.Date(),"NIAv2_Peritoneal_cells_aging_QC_scatter_post_filter.pdf", sep = "_"), height = 5, width = 10)
plot1 + plot2
dev.off()
#########################################################################################################################

#########################################################################################################################
#### 3. Normalizing the data
# global-scaling normalization method ???LogNormalize??? that normalizes the gene expression measurements for each cell by the total expression, 
# multiplies this by a scale factor (10,000 by default), and log-transforms the result.
perit.NIAv2 <- NormalizeData(object = perit.NIAv2, normalization.method = "LogNormalize",  scale.factor = 10000)
#########################################################################################################################

#########################################################################################################################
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
perit.NIAv2 <- CellCycleScoring(object = perit.NIAv2, s.features = s.genes, g2m.features = g2m.genes, set.ident = TRUE)

# view cell cycle scores and phase assignments
head(x = perit.NIAv2@meta.data)

# write predictions to file
write.table(perit.NIAv2@meta.data, file = paste(Sys.Date(),"NIAv2_Peritoneal_cells_aging_CellCycle_predictions.txt", sep = "_"), sep = "\t", quote = F)
#########################################################################################################################


#########################################################################################################################
##### 5. Run normalization, dimensionality reduction, UMAP and clustering
# https://github.com/chris-mcginnis-ucsf/DoubletFinder
perit.NIAv2 <- SCTransform(object = perit.NIAv2, vars.to.regress = c("nFeature_RNA", "percent.mito", "Batch"))
perit.NIAv2 <- RunPCA(perit.NIAv2)

# Determine the ‘dimensionality’ of the dataset
pdf(paste0(Sys.Date(), "_NIAv2_Peritoneal_cells_aging_elbowplot.pdf"))
ElbowPlot(perit.NIAv2, ndims = 50)
dev.off()

################################################################################
# https://hbctraining.github.io/scRNA-seq/lessons/elbow_plot_metric.html
# To give us an idea of the number of PCs needed to be included:
# We can calculate where the principal components start to elbow by taking the larger value of:
#    - The point where the principal components only contribute 5% of standard deviation
#    - The principal components cumulatively contribute 90% of the standard deviation.
#    - The point where the percent change in variation between the consecutive PCs is less than 0.1%.

# Determine percent of variation associated with each PC
pct <- perit.NIAv2[["pca"]]@stdev / sum(perit.NIAv2[["pca"]]@stdev) * 100

# Calculate cumulative percents for each PC
cumu <- cumsum(pct)

# Determine which PC exhibits cumulative percent greater than 90% and % variation associated with the PC as less than 5
co1 <- which(cumu > 90 & pct < 5)[1]
co1 # 42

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
pdf(paste0(Sys.Date(), "_NIAv2_Peritoneal_cells_aging_elbowplot_threshold_analysis.pdf"), height = 5, width= 6)
ggplot(plot_df, aes(cumu, pct, label = rank, color = rank > pcs)) +
  geom_text() +
  geom_vline(xintercept = 90, color = "grey") +
  geom_hline(yintercept = min(pct[pct > 5]), color = "grey") +
  theme_bw()
dev.off()
###############################################################################

### run UMAP and clustering analysis
perit.NIAv2 <- RunUMAP(perit.NIAv2, dims = 1:pcs)
perit.NIAv2 <- FindNeighbors(perit.NIAv2, dims = 1:pcs)
perit.NIAv2 <- FindClusters(object = perit.NIAv2)
#########################################################################################################################


#########################################################################################################################
##### 6. Find and remove doublets

# https://github.com/chris-mcginnis-ucsf/DoubletFinder
####################################################################################
#### need to split by original 10x sample to make sure to identify real doublets when running doublet finding

# Setup the Seurat objects as a list
perit.list <- SplitObject(perit.NIAv2, split.by = "Sample_ID")

## Assume doublet rate based on 10x information (+ 20% cells to be safe / aggressive removal)
pred.dblt.rate <- predict(pred_dblt_lm, data.frame("cell_number" = 1.2 * unlist(lapply(perit.list, ncol))))/100
pred.dblt.rate
# perit_YM1 perit_YF1 perit_OM1 perit_OF1 perit_YM2 perit_YF2 perit_OM2 perit_OF2 
# 0.0106464 0.0394272 0.0362976 0.0337440 0.0145440 0.0178464 0.0168288 0.0211584 

# loop over sample
for (i in 1:length(perit.list)) {
  
  ## pK Identification (no ground-truth)
  sweep.res.list <- paramSweep_v3(perit.list[[i]], PCs = 1:pcs, sct = TRUE, num.cores	 = 2)
  sweep.stats    <- summarizeSweep(sweep.res.list , GT = FALSE)
  bcmvn          <- find.pK(sweep.stats)
  
  # need some R gymnastics since the Pk is stored as a factor for some reason
  # to get the pK number, need to first convert to character and THEN to numeric
  # numeric first yeild row number
  pk.perit <- as.numeric(as.character(bcmvn[as.numeric(bcmvn$pK[bcmvn$BCmetric == max(bcmvn$BCmetric)]),"pK"]))
  
  ## Homotypic Doublet Proportion Estimate
  homotypic.prop <- modelHomotypic(perit.list[[i]]@meta.data$seurat_clusters)     ## ex: annotations <- seu_kidney@meta.data$ClusteringResults
  nExp_poi       <- round((pred.dblt.rate[i])*length(perit.list[[i]]@meta.data$orig.ident))        ## Assuming doublet formation rate based on 10x manual
  
  ## Run DoubletFinder with varying classification stringencies
  perit.list[[i]] <- doubletFinder_v3(perit.list[[i]], PCs = 1:30, pN = 0.25, pK = pk.perit, nExp = nExp_poi,     reuse.pANN = FALSE, sct = T)
  
  # rename column to enable subsetting
  colnames(perit.list[[i]]@meta.data)[grep("DF.classifications_0.25",colnames(perit.list[[i]]@meta.data))] <- "DoubletFinder"
  
}


# plot UMAP plots for each pool/10x reaction
for (i in 1:length(perit.list)) {
  
  # get classification name
  pdf(paste(Sys.Date(),"Library",names(perit.list)[i],"Doublet_Finder_UMAP.pdf", sep = "_"), height = 5, width = 5)
  print(DimPlot(perit.list[[i]], reduction = "umap", group.by = "DoubletFinder"))
  dev.off()
}

# save doublet calls
save(perit.list, file = paste0(Sys.Date(),"_NIA_Peritoneal_Lavage_Seurat_object_DoubletFinder_List.RData"))

## parse doublet annotation back to original Seurat object
perit.NIAv2@meta.data$DoubletFinder <- NA # initialize

for (i in 1:length(perit.list)) {
  # for each object compare and move doublet annotations over
  perit.NIAv2@meta.data[colnames(perit.list[[i]]), ]$DoubletFinder <- perit.list[[i]]@meta.data$DoubletFinder
}


##### Inspect doublets
table(perit.NIAv2@meta.data$DoubletFinder, perit.NIAv2@meta.data$Sample_ID)
#          NIAv2_OF1 NIAv2_OF2 NIAv2_OM1 NIAv2_OM2 NIAv2_YF1 NIAv2_YF2 NIAv2_YM1  NIAv2_YM2
#  Doublet       119        47       137        29       162        33        12       22
#  Singlet      3396      2156      3646      1719      3944      1826      1097     1493
         

# save singlets object
perit.NIAv2.singlets    <- subset(perit.NIAv2, subset = DoubletFinder %in% "Singlet") 
perit.NIAv2.singlets
# An object of class Seurat
# 48278 features across 19277 samples within 2 assays
# Active assay: SCT (15993 features, 3000 variable features)
#  1 other assay present: RNA
#  2 dimensional reductions calculated: pca, umap

pdf(paste(Sys.Date(),"NIAv2_Peritoneal_cells_aging_Singlets_UMAP_by_Group.pdf", sep = "_"), height = 5, width = 5)
DimPlot(perit.NIAv2.singlets, reduction = "umap", group.by = "Batch", shuffle = T)
DimPlot(perit.NIAv2.singlets, reduction = "umap", group.by = "Condition", shuffle = T)
dev.off()

save(perit.NIAv2.singlets, file = paste(Sys.Date(),"NIAv2_Peritoneal_10X_Singlets.Seurat.object.RData",sep = "_"))
#########################################################################################################################


################################################################################################################################################################
##### 7. Visualization of potential marker gene expression

pdf(paste(Sys.Date(),"NIAv2_Peritoneal_cells_aging_Feature_plot_Singlets.pdf", sep = "_"), width = 15, height = 15)
FeaturePlot(object = perit.NIAv2.singlets, features = c("Cd79a","Cd19")  )
FeaturePlot(object = perit.NIAv2.singlets, features = c("Adgre1","Itgam","Bhlhe40","Cd14")  )
FeaturePlot(object = perit.NIAv2.singlets, features = c("Cd3e", "Cd4","Cd8a")  )
FeaturePlot(object = perit.NIAv2.singlets, features = c("Ly6g")  )
dev.off()

pdf(paste(Sys.Date(),"NIAv2_Peritoneal_cells_aging_XYgenes_ridge_plot_Singlets.pdf", sep = "_"))
RidgePlot(object = perit.NIAv2.singlets, features = c("Ddx3y","Xist"), ncol = 1, group.by = "Condition")
dev.off()

############################################################################################################

#######################
sink(file = paste(Sys.Date(),"_NIAv2_scRNAseq_preprocessing_session_Info.txt", sep =""))
sessionInfo()
sink()
