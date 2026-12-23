setwd('/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/Peritoneal_scRNAseq/Combined_Analysis/NEW/Annotation')
options(stringsAsFactors = F)

# General use packages
library('Seurat')
library(bitops)
library(sctransform)
library(scales)      # 
library(ggplot2)      # 
library(dplyr)      # 

###################################
# integration package
library('harmony')

# cell type annotation
library(SingleR)  # SingleR_1.0.1
###################################

# 2026-06-26
# Will do a harmonized preprocessing and analysis to help address Reviewer #2 
# issues with annotation and clustering

#####################################################################################################################
#### 1. Load Cleaned up Seurat Objects and merge data

# load up cleaned up singlets
load("../Preprocessing/NIAv2/2026-06-26_NIAv2_Peritoneal_10X_Singlets.Seurat.object.RData")
load("../Preprocessing/JAXv3/2026-06-26_JAXv3_Combined_Singlets_ONLY_Seurat_object.RData")
load("../Preprocessing/NIAv3/2026-06-26_NIAv3_Combined_Singlets_ONLY_Seurat_object.RData")

# add dataset meta data before merging
perit.NIAv2.singlets$Dataset <- "NIAv2"
perit.JAXv3.singlets$Dataset <- "JAXv3"
perit.NIAv3.singlets$Dataset <- "NIAv3"

# Merge Seurat objects
perit.combined <- merge(perit.NIAv2.singlets,
                        y =  c(perit.JAXv3.singlets,
                               perit.NIAv3.singlets),
                        project = "10x_mouse_peritoneal")
perit.combined
# An object of class Seurat 
# 49893 features across 45499 samples within 3 assays 
# Active assay: SCT (17586 features, 0 variable features)
# 2 other assays present: RNA, HTO


# bring RNA as main assay again
DefaultAssay(perit.combined) <- "RNA"

table(perit.combined@meta.data$Dataset)
# JAXv3 NIAv2 NIAv3 
# 15046 19277 11176 

table(perit.combined@meta.data$Condition)
#    OF    OM    YF    YM 
# 11244 11480 13020  9755 

table(perit.combined@meta.data$Sample_ID)
# JAX_OF1   JAX_OF2   JAX_OF3   JAX_OM1   JAX_OM2   JAX_OM3   JAX_YF1   JAX_YF2   JAX_YF3   JAX_YM1   JAX_YM2   JAX_YM3   NIA_OF1   NIA_OF2   NIA_OM1   NIA_OM2   NIA_YF1   NIA_YF2 
# 1254      1110      1356      1199      1203      1265      1084      1415      1345      1049      1392      1374       641      1331      1070      1378       690      1680 
# NIA_YF3   NIA_YM1   NIA_YM2   NIA_YM3 NIAv2_OF1 NIAv2_OF2 NIAv2_OM1 NIAv2_OM2 NIAv2_YF1 NIAv2_YF2 NIAv2_YM1 NIAv2_YM2 
# 1036      1647      1021       682      3396      2156      3646      1719      3944      1826      1097      1493 

# will need to clean up and rerun SCT on merged data
# https://github.com/satijalab/seurat/issues/2662
perit.combined[['SCT']] <- NULL
perit.combined
# An object of class Seurat 
# 32307 features across 45499 samples within 2 assays 
# Active assay: RNA (32285 features, 0 variable features)
# 1 other assay present: HTO

# clean up for memory
rm(perit.NIAv2.singlets, perit.JAXv3.singlets, perit.NIAv3.singlets)

#### Filter genes with expression that is too sparse across all batches
# https://ucdavis-bioinformatics-training.github.io/2017_2018-single-cell-RNA-sequencing-Workshop-UCD_UCB_UCSF/day2/scRNA_Workshop-PART2.html
min.value = 0
min.cells = 250
genes.use <- rownames(perit.combined@assays$RNA)
num.cells <- Matrix::rowSums(perit.combined@assays$RNA@counts > min.value)
genes.use <- names(num.cells[which(num.cells >= min.cells)])

# remove low/null genes
perit.combined <- subset(perit.combined, features = genes.use)
perit.combined
# An object of class Seurat 
# 12068 features across 45499 samples within 1 assay 
# Active assay: RNA (12068 features, 0 variable features)

# remove irrelevant columns (previous SCT on unmerged objects, DoubletFinder column and old clustering info)
sct.cols <- grep("SCT",colnames(perit.combined@meta.data))
rm.cols  <- c(grep("seurat_clusters",colnames(perit.combined@meta.data))  ,
              grep("DoubletFinder"  ,colnames(perit.combined@meta.data))  ,
              grep("MULTI_"         ,colnames(perit.combined@meta.data))  ,
              grep("HTO"            ,colnames(perit.combined@meta.data))  ,
              grep("barcode"        ,colnames(perit.combined@meta.data))   ,
              grep("pANN_0.25"      ,colnames(perit.combined@meta.data))   )

perit.combined@meta.data <- perit.combined@meta.data[,-c(sct.cols,rm.cols)]

save(perit.combined, file = paste0(Sys.Date(),"_Peritoneal_Lavage_Aging_All_Cohorts_Seurat_object_Merge_preNorm.RData"))
################################################################################################################################################################


################################################################################################################################################################
#### 2. Scaling the data and removing unwanted sources of variation

# Run SCT normalization
perit.combined <- SCTransform(object = perit.combined, vars.to.regress = c("nFeature_RNA", "percent.mito", "Batch", "Chemistry"))
perit.combined
# An object of class Seurat 
# 24136 features across 45499 samples within 2 assays 
# Active assay: SCT (12068 features, 3000 variable features)
# 1 other assay present: RNA

# # Identify the 10 most highly variable genes
perit.var.top20 <- head(VariableFeatures(perit.combined), 20)

# plot variable features with and without labels
plot1 <- VariableFeaturePlot(perit.combined)
plot2 <- LabelPoints(plot = plot1, points = perit.var.top20, repel = TRUE)

pdf(paste0(Sys.Date(),"_Peritoneal_Lavage_Aging_All_Cohorts_top20_variable_genes_QC_plot.pdf"), width = 12, height = 5)
plot1 + plot2
dev.off()


table(perit.combined@meta.data$Condition, perit.combined@meta.data$Batch)
#     JAXPool_1 JAXPool_2 JAXPool_3 NIA_v3 NIAv2_Set1 NIAv2_Set2
# OF      1254      1110      1356   1972       3396       2156
# OM      1199      1265      1203   2448       3646       1719
# YF      1084      1415      1345   3406       3944       1826
# YM      1049      1392      1374   3350       1097       1493

table(perit.combined@meta.data$Condition)
# OF    OM    YF    YM 
# 11244 11480 13020  9755 

save(perit.combined, file = paste0(Sys.Date(),"_Peritoneal_Lavage_Aging_AllCohorts_Seurat_object_SCT.RData"))
###############################################################################################################################################################


###############################################################################################################################################################
##### 3. Run dimensionality reduction

# Run dimensionality reduction PCA
perit.combined <- RunPCA(perit.combined, npcs = 40)

# Determine the ‘dimensionality’ of the dataset
# Approximate techniques such as those implemented in ElbowPlot() can be used to reduce computation time
pdf(paste0(Sys.Date(), "_Peritoneal_Lavage_Aging_AllCohorts_elbowplot.pdf"), height = 5, width= 6)
ElbowPlot(perit.combined, ndims = 40)
dev.off()

################################################################################
# https://hbctraining.github.io/scRNA-seq/lessons/elbow_plot_metric.html
# To give us an idea of the number of PCs needed to be included:
# We can calculate where the principal components start to elbow by taking the larger value of:
#    - The point where the principal components only contribute 5% of standard deviation
#    - The principal components cumulatively contribute 90% of the standard deviation.
#    - The point where the percent change in variation between the consecutive PCs is less than 0.1%.

# Determine percent of variation associated with each PC
pct <- perit.combined[["pca"]]@stdev / sum(perit.combined[["pca"]]@stdev) * 100

# Calculate cumulative percents for each PC
cumu <- cumsum(pct)

# Determine which PC exhibits cumulative percent greater than 90% and % variation associated with the PC as less than 5
co1 <- which(cumu > 90 & pct < 5)[1]
co1 # 33

# Determine the difference between variation of PC and subsequent PC
co2 <- sort(which((pct[1:length(pct) - 1] - pct[2:length(pct)]) > 0.1), decreasing = T)[1] + 1

# last point where change of % of variation is more than 0.1%.
co2 # 18

# Minimum of the two calculation
pcs <- min(co1, co2)
pcs # 18

# Based on these metrics, first 14 PCs to generate the clusters.
# We can plot the elbow plot again and overlay the information determined using our metrics:

# Create a dataframe with values
plot_df <- data.frame(pct  = pct,
                      cumu = cumu,
                      rank = 1:length(pct))

# Elbow plot to visualize
pdf(paste0(Sys.Date(), "_Peritoneal_Lavage_Aging_AllCohorts_elbowplot_threshold_analysis.pdf"), height = 5, width= 6)
ggplot(plot_df, aes(cumu, pct, label = rank, color = rank > pcs)) +
  geom_text() +
  geom_vline(xintercept = 90, color = "grey") +
  geom_hline(yintercept = min(pct[pct > 5]), color = "grey") +
  theme_bw()
dev.off()
###############################################################################


# Calculate UMAP
perit.combined <- RunUMAP(perit.combined, dims = 1:pcs)
perit.combined
# An object of class Seurat 
# 24136 features across 45499 samples within 2 assays 
# Active assay: SCT (12068 features, 3000 variable features)
# 1 other assay present: RNA
# 2 dimensional reductions calculated: pca, umap

save(perit.combined, file = paste0(Sys.Date(),"_Peritoneal_Lavage_Aging_AllCohorts_Seurat_object_logNorm_with_UMAP.RData"))

################  Plot summary UMAPs  ################

# QC UMAPs
pdf(paste(Sys.Date(),"Peritoneal_Lavage_Aging_AllCohorts_Singlets_UMAP_color_by_Condition.pdf", sep = "_"), height = 5, width = 6.5)
DimPlot(perit.combined, reduction = "umap", group.by = "Condition", pt.size	= 0.5, shuffle = T,
        cols = c(alpha("deeppink4", alpha = 0.5 ), alpha("deepskyblue4", alpha = 0.5 ), alpha("deeppink", alpha = 0.5 ), alpha("deepskyblue", alpha = 0.5 ) ) )
dev.off()

png(paste(Sys.Date(),"Peritoneal_Lavage_Aging_AllCohorts_Singlets_UMAP_color_by_Condition.png", sep = "_"), height = 10, width = 12, units = "cm", res = 300)
DimPlot(perit.combined, reduction = "umap", group.by = "Condition", pt.size	= 0.25, shuffle = T,
        cols = c(alpha("deeppink4", alpha = 0.5 ), alpha("deepskyblue4", alpha = 0.5 ), alpha("deeppink", alpha = 0.5 ), alpha("deepskyblue", alpha = 0.5 ) ) )
dev.off()

pdf(paste(Sys.Date(),"Peritoneal_Lavage_Aging_AllCohorts_Singlets_UMAP_color_by_Chemistry.pdf", sep = "_"), height = 5, width = 6.5)
DimPlot(perit.combined, reduction = "umap", group.by = "Chemistry", pt.size	= 2, shuffle = T )
dev.off()

png(paste(Sys.Date(),"Peritoneal_Lavage_Aging_AllCohorts_Singlets_UMAP_color_by_Chemistry.png", sep = "_"), height = 10, width = 12, units = "cm", res = 300)
DimPlot(perit.combined, reduction = "umap", group.by = "Chemistry", pt.size	= 0.25, shuffle = T)
dev.off()

pdf(paste(Sys.Date(),"Peritoneal_Lavage_Aging_AllCohorts_Singlets_UMAP_color_by_Batch.pdf", sep = "_"), height = 5, width = 6.5)
DimPlot(perit.combined, reduction = "umap", group.by = "Batch", pt.size	= 2, shuffle = T )
dev.off()

png(paste(Sys.Date(),"Peritoneal_Lavage_Aging_AllCohorts_Singlets_UMAP_color_by_Batch.png", sep = "_"), height = 10, width = 12, units = "cm", res = 300)
DimPlot(perit.combined, reduction = "umap", group.by = "Batch", pt.size	= 0.25, shuffle = T)
dev.off()

#### Plot key markers
pdf(paste(Sys.Date(),"Peritoneal_Lavage_Aging_Markers_AllCohorts_Singlets_UMAP.pdf", sep = "_"), height = 5, width = 6.5)
FeaturePlot(object = perit.combined, features = c("Cd79a","Cd19")  )
FeaturePlot(object = perit.combined, features = c("Adgre1","Itgam","Bhlhe40","Cd14")  )
FeaturePlot(object = perit.combined, features = c("Cd3e", "Cd4","Cd8a")  )
# FeaturePlot(object = perit.combined, features = c("Ly6g")  )
dev.off()
###############################################################################################################################################################


###############################################################################################################################################################
##### 4. Harmony integration to lessen impact of batch effects
# https://portals.broadinstitute.org/harmony/SeuratV3.html
# https://hbctraining.github.io/scRNA-seq_online/lessons/06a_integration_harmony.html

p1 <- DimPlot(object = perit.combined, reduction = "pca", pt.size = 0.25, group.by = "Batch")
p2 <- VlnPlot(object = perit.combined, features = "PC_1", group.by = "Batch",  pt.size = 0)

pdf(paste(Sys.Date(),"Peritoneal_Lavage_Aging_AllCohorts_Pre_HarmonyIntegration_QC_Plots.pdf", sep = "_"), height = 5, width = 8)
p1+p2
dev.off()

# add C57BL6 strain meta data
perit.combined$Strain <- NA
perit.combined$Strain[perit.combined$Dataset %in% "NIAv2" ] <- "NIA"
perit.combined$Strain[perit.combined$Dataset %in% "JAXv3" ] <- "JAX"
perit.combined$Strain[perit.combined$Dataset %in% "NIAv3" ] <- "NIA"

# Run Harmony
# Use RNA not SCT, since SCT cannot run on an object of this size
# https://github.com/immunogenomics/harmony/issues/24
perit.combined <- RunHarmony(perit.combined,
                             group.by.vars    = c("Batch","Chemistry", "Strain"),
                             reduction        = "pca",
                             reduction.save   = "harmony",
                             theta            = c(3,3,3),
                             max.iter.harmony = 20,
                             assay.use        = "SCT")
# Harmony converged after 6 iterations

perit.combined
# An object of class Seurat 
# 24136 features across 45499 samples within 2 assays 
# Active assay: SCT (12068 features, 3000 variable features)
# 1 other assay present: RNA
# 3 dimensional reductions calculated: pca, umap, harmony


###################################
# Check batches are integrated in the first 2 dimensions after Harmony.
p1 <- DimPlot(object = perit.combined, reduction = "harmony", pt.size = 0.25, group.by = "Batch")
p2 <- VlnPlot(object = perit.combined, features = "harmony_1", group.by = "Batch",  pt.size = 0)

pdf(paste(Sys.Date(),"Peritoneal_Lavage_Aging_AllCohorts_POST_HarmonyIntegration_QC_Plots.pdf", sep = "_"), height = 5, width = 8)
p1+p2
dev.off()


####################################################################################
# Generate a UMAP/clustering derived from harmony embeddings instead of PCs:
perit.combined <- RunUMAP(perit.combined, reduction = "harmony", assay = "SCT", dims = 1:pcs)
perit.combined <- FindNeighbors(object = perit.combined, reduction = "harmony")
perit.combined <- FindClusters(perit.combined, resolution = c(0.4, 0.6, 0.8, 1, 1.2))
# Number of communities: 15
# Number of communities: 17
# Number of communities: 21
# Number of communities: 25
# Number of communities: 27

perit.combined
# An object of class Seurat 
# 24136 features across 45499 samples within 2 assays 
# Active assay: SCT (12068 features, 3000 variable features)
# 1 other assay present: RNA
# 3 dimensional reductions calculated: pca, umap, harmony


################  Plot summary UMAPs post harmony ################

# QC UMAPs
pdf(paste(Sys.Date(),"Peritoneal_Lavage_Aging_AllCohorts_Singlets_UMAP_color_by_Condition_postHarmony.pdf", sep = "_"), height = 5, width = 6.5)
DimPlot(perit.combined, reduction = "umap", group.by = "Condition", pt.size	= 0.5, shuffle = T,
        cols = c(alpha("deeppink4", alpha = 0.5 ), alpha("deepskyblue4", alpha = 0.5 ), alpha("deeppink", alpha = 0.5 ), alpha("deepskyblue", alpha = 0.5 ) ) )
dev.off()

png(paste(Sys.Date(),"Peritoneal_Lavage_Aging_AllCohorts_Singlets_UMAP_color_by_Condition_postHarmony.png", sep = "_"), height = 10, width = 12, units = "cm", res = 300)
DimPlot(perit.combined, reduction = "umap", group.by = "Condition", pt.size	= 0.25, shuffle = T,
        cols = c(alpha("deeppink4", alpha = 0.5 ), alpha("deepskyblue4", alpha = 0.5 ), alpha("deeppink", alpha = 0.5 ), alpha("deepskyblue", alpha = 0.5 ) ) )
dev.off()

pdf(paste(Sys.Date(),"Peritoneal_Lavage_Aging_AllCohorts_Singlets_UMAP_color_by_Chemistry_postHarmony.pdf", sep = "_"), height = 5, width = 6.5)
DimPlot(perit.combined, reduction = "umap", group.by = "Chemistry", pt.size	= 2, shuffle = T )
dev.off()

png(paste(Sys.Date(),"Peritoneal_Lavage_Aging_AllCohorts_Singlets_UMAP_color_by_Chemistry_postHarmony.png", sep = "_"), height = 10, width = 12, units = "cm", res = 300)
DimPlot(perit.combined, reduction = "umap", group.by = "Chemistry", pt.size	= 0.25, shuffle = T)
dev.off()

pdf(paste(Sys.Date(),"Peritoneal_Lavage_Aging_AllCohorts_Singlets_UMAP_color_by_Batch_postHarmony.pdf", sep = "_"), height = 5, width = 6.5)
DimPlot(perit.combined, reduction = "umap", group.by = "Batch", pt.size	= 2, shuffle = T )
dev.off()

png(paste(Sys.Date(),"Peritoneal_Lavage_Aging_AllCohorts_Singlets_UMAP_color_by_Batch_postHarmony.png", sep = "_"), height = 10, width = 12, units = "cm", res = 300)
DimPlot(perit.combined, reduction = "umap", group.by = "Batch", pt.size	= 0.25, shuffle = T)
dev.off()

# clustering
png(paste(Sys.Date(),"Peritoneal_Lavage_Aging_AllCohorts_Singlets_UMAP_color_by_SCT_snn_res.0.4_postHarmony.png", sep = "_"), height = 10, width = 12, units = "cm", res = 300)
DimPlot(perit.combined, reduction = "umap", group.by = "SCT_snn_res.0.4", pt.size	= 0.25, shuffle = T)
dev.off()
png(paste(Sys.Date(),"Peritoneal_Lavage_Aging_AllCohorts_Singlets_UMAP_color_by_SCT_snn_res.0.6_postHarmony.png", sep = "_"), height = 10, width = 12, units = "cm", res = 300)
DimPlot(perit.combined, reduction = "umap", group.by = "SCT_snn_res.0.6", pt.size	= 0.25, shuffle = T)
dev.off()
png(paste(Sys.Date(),"Peritoneal_Lavage_Aging_AllCohorts_Singlets_UMAP_color_by_SCT_snn_res.0.8_postHarmony.png", sep = "_"), height = 10, width = 12, units = "cm", res = 300)
DimPlot(perit.combined, reduction = "umap", group.by = "SCT_snn_res.0.8", pt.size	= 0.25, shuffle = T)
dev.off()

png(paste(Sys.Date(),"Peritoneal_Lavage_Aging_AllCohorts_Singlets_UMAP_color_by_SCT_snn_res.1_postHarmony.png", sep = "_"), height = 10, width = 12, units = "cm", res = 300)
DimPlot(perit.combined, reduction = "umap", group.by = "SCT_snn_res.1", pt.size	= 0.25, shuffle = T)
dev.off()
png(paste(Sys.Date(),"Peritoneal_Lavage_Aging_AllCohorts_Singlets_UMAP_color_by_SCT_snn_res.1.2_postHarmony.png", sep = "_"), height = 10, width = 12, units = "cm", res = 300)
DimPlot(perit.combined, reduction = "umap", group.by = "SCT_snn_res.1.2", pt.size	= 0.25, shuffle = T)
dev.off()

#### Plot markers
pdf(paste(Sys.Date(),"Peritoneal_Lavage_Aging_Markers_AllCohorts_Singlets_UMAP_postHarmony.pdf", sep = "_"), height = 5, width = 6.5)
FeaturePlot(object = perit.combined, features = c("Cd79a","Cd19")  )
FeaturePlot(object = perit.combined, features = c("Adgre1","Itgam","Bhlhe40","Cd14")  )
FeaturePlot(object = perit.combined, features = c("Cd3e", "Cd4","Cd8a")  )
# FeaturePlot(object = perit.combined, features = c("Ly6g")  )
dev.off()

# save
save(perit.combined, file = paste0(Sys.Date(),"_Peritoneal_Lavage_Aging_AllCohorts_Seurat_object_logNorm_with_UMAP_Post_Harmony.RData"))
###############################################################################################################################################################


###############################################################################################################################################################
##### 5. SingleR cell annotation

################ run singleR and save object
my.singler <- CreateSinglerObject(counts       = perit.combined@assays$SCT@counts,
                                  annot        = perit.combined@meta.data$Sample_ID,
                                  min.genes    = 250,
                                  technology   = "10X",
                                  species      = "Mouse", 
                                  project.name = "10X_Peritoneal",
                                  clusters     = perit.combined@meta.data$SCT_snn_res.0.8)

my.singler$seurat               <- perit.combined # (optional)
my.singler$meta.data$orig.ident <- perit.combined@meta.data$orig.ident # the original identities, if not supplied in 'annot'

## if using Seurat v3.0 and over use:
my.singler$meta.data$xy        <-   perit.combined@reductions$umap@cell.embeddings # the Umap coordinates
my.singler$meta.data$clusters  <-   perit.combined@active.ident                    # the Seurat clusters (if 'clusters' not provided)
my.singler$meta.data$Sample    <-   perit.combined@meta.data$Sample                # the Seurat clusters (if 'clusters' not provided)

save(my.singler, file = paste(Sys.Date(),"All_Peritoneal_10X_SingleR_object_SCT.RData",sep = "_"))

#######################
### Main cell types
pdf(paste(Sys.Date(),"All_Peritoneal_10X_SingleR_object.main.cell.types.IMMGEN.pdf",sep = "_"), height = 5, width = 7)
SingleR.DrawHeatmap(my.singler$singler[[1]]$SingleR.single.main, top.n = 50, clusters = my.singler$meta.data$Sample)
dev.off()

### All cell types
pdf(paste(Sys.Date(),"All_Peritoneal_10X_SingleR_object.all.cell.types.IMMGEN.pdf",sep = "_"), height = 5, width = 7)
SingleR.DrawHeatmap(my.singler$singler[[1]]$SingleR.single, top.n = 50, clusters = my.singler$meta.data$Sample)
dev.off()

### Main cell types
pdf(paste(Sys.Date(),"All_Peritoneal_10X_SingleR_object.main.cell.types_MouseRNAseq.pdf",sep = "_"), height = 5, width = 7)
SingleR.DrawHeatmap(my.singler$singler[[2]]$SingleR.single.main, top.n = Inf,clusters = my.singler$meta.data$Sample)
dev.off()

### All cell types
pdf(paste(Sys.Date(),"All_Peritoneal_10X_SingleR_object.all.cell.types_MouseRNAseq.pdf",sep = "_"), height = 5, width = 7)
SingleR.DrawHeatmap(my.singler$singler[[2]]$SingleR.single, top.n = 50, clusters = my.singler$meta.data$Sample)
dev.off()

#Next, we can use the fine-tuned labels to color the t-SNE plot:
out = SingleR.PlotTsne(my.singler$singler[[1]]$SingleR.single.main,
                       my.singler$meta.data$xy,
                       do.label=FALSE,
                       do.letters = F,
                       labels = my.singler$singler[[1]]$SingleR.single.main$labels,
                       label.size = 4, dot.size = 1,
                       colors = c("blue3",
                                  "dodgerblue",
                                  "cyan3",
                                  "chartreuse3",
                                  "deeppink2",
                                  "darkgoldenrod1",
                                  "coral1",
                                  "aquamarine2",
                                  "firebrick1",
                                  "darkviolet",
                                  "darkorchid1",
                                  "deepskyblue",
                                  "darkgreen",
                                  "yellow",
                                  "darkgoldenrod",
                                  "firebrick4",
                                  "dodgerblue4"
                       ))

pdf(paste(Sys.Date(),"All_Peritoneal_10X_SingleR_UMAP_annotated_IMMGEN.pdf",sep = "_"), height = 10, width = 12)
out$p
dev.off()


out = SingleR.PlotTsne(my.singler$singler[[1]]$SingleR.single.main,
                       my.singler$meta.data$xy,
                       do.label=FALSE,
                       do.letters = F,
                       labels = my.singler$singler[[2]]$SingleR.single.main$labels,
                       label.size = 4, dot.size = 1,
                       colors = c("blue3",
                                  "dodgerblue",
                                  "cyan3",
                                  "chartreuse3",
                                  "deeppink2",
                                  "darkgoldenrod1",
                                  "coral1",
                                  "aquamarine2",
                                  "firebrick1",
                                  "darkviolet",
                                  "darkorchid1",
                                  "deepskyblue",
                                  "darkgreen",
                                  "yellow",
                                  "darkgoldenrod",
                                  "firebrick4",
                                  "dodgerblue4"
                       ))

pdf(paste(Sys.Date(),"All_Peritoneal_10X_SingleR_UMAP_annotated_MouseRNAseq.pdf",sep = "_"), height = 10, width = 12)
out$p
dev.off()


out = SingleR.PlotTsne(my.singler$singler[[1]]$SingleR.single,
                       my.singler$meta.data$xy,
                       do.label=FALSE,
                       do.letters = F,
                       labels = my.singler$singler[[1]]$SingleR.single$labels,
                       label.size = 4, dot.size = 1)

pdf(paste(Sys.Date(),"All_Peritoneal_10X_SingleR_UMAP_annotated_IMMGEN_ALL.pdf",sep = "_"), height = 10, width = 12)
out$p
dev.off()

write.table(my.singler$singler[[1]]$SingleR.single.main$labels,
            file = paste(Sys.Date(),"All_Peritoneal_10X_SingleR_annotated_cells_Immgen_Main.txt",sep = "_"), sep = "\t", quote = F)
write.table(my.singler$singler[[1]]$SingleR.single$labels,
            file = paste(Sys.Date(),"All_Peritoneal_10X_SingleR_annotated_cells_Immgen_All.txt",sep = "_"), sep = "\t", quote = F)


write.table(my.singler$singler[[2]]$SingleR.single.main$labels,
            file = paste(Sys.Date(),"All_Peritoneal_10X_SingleR_annotated_cells_MouseRNAseq_Main.txt",sep = "_"), sep = "\t", quote = F)
write.table(my.singler$singler[[2]]$SingleR.single$labels,
            file = paste(Sys.Date(),"All_Peritoneal_10X_SingleR_annotated_cells_MouseRNAseq_All.txt",sep = "_"), sep = "\t", quote = F)

# Transfer SingleR annotations to Seurat object
sum(rownames(perit.combined@meta.data) == rownames(my.singler$singler[[1]]$SingleR.single$labels)) # 45499
dim(perit.combined@meta.data) #  45499    22

perit.combined@meta.data$SingleR_ImmGen          <- my.singler$singler[[1]]$SingleR.single.main$labels
perit.combined@meta.data$SingleR_ImmGen_detailed <- my.singler$singler[[1]]$SingleR.single$labels
perit.combined@meta.data$SingleR_RNAseq          <- my.singler$singler[[2]]$SingleR.single.main$labels
perit.combined@meta.data$SingleR_RNAseq_detailed <- my.singler$singler[[2]]$SingleR.single$labels

save(perit.combined, file = paste(Sys.Date(),"All_Peritoneal_10X_Singlets.Seurat_SingleR_annotated.object.RData",sep = "_"))

# How does cluster membership vary by replicate?
table(perit.combined@meta.data$SingleR_ImmGen, perit.combined@meta.data$Sample)
#              JAX_OF1 JAX_OF2 JAX_OF3 JAX_OM1 JAX_OM2 JAX_OM3 JAX_YF1 JAX_YF2 JAX_YF3 JAX_YM1 JAX_YM2 JAX_YM3 NIA_OF1 NIA_OF2 NIA_OM1 NIA_OM2 NIA_YF1 NIA_YF2 NIA_YF3
# B cells         946     758    1100     805     758     752     508     749     732     466     473     642     486     992     468     792     296     701     455
# Basophils         0       0       1       0       0       0       0       0       0       0       0       0       0       0       0       0       1       0       0
# DC                5      10       6       8      15       5      12      11      12      11      15      18       4       3       9      12       4      20       8
# ILC               2       1       0       1       2       0       3       2       1       2       2       0       0       1       5       7       2       5       2
# Macrophages     212     285     173     229     281     287     488     528     519     491     818     573     113     246     325     427     355     871     492
# Mast cells        1       0       0       0       0       0       1       2       4       1       0       3       0       5       0      16       2       7       6
# Monocytes        14       6       7      12       7       8      13      19      20      23      17      21       2       4       5       9       7      23      13
# Neutrophils       0       2       4       0       0       0       0       0       0       0       0       0       0       0       0       1       0       0       0
# NK cells          6       3       3       3       3       3       4      10       5       7       2      15       6       2       4       2       6      10       2
# NKT               0       0       2       4       1       0       3       6       4       2       5       1       1       2       1       1       1       4       0
# Stem cells        0       0       0       0       0       0       0       0       0       0       2       0       0       0       0       0       0       0       0
# T cells          64      45      59     129     128     198      47      84      45      44      55      94      29      66     243     104      14      39      58
# Tgd               4       0       1       8       8      12       5       4       3       2       3       7       0      10      10       7       2       0       0
# 
#             NIA_YM1 NIA_YM2 NIA_YM3 NIAv2_OF1 NIAv2_OF2 NIAv2_OM1 NIAv2_OM2 NIAv2_YF1 NIAv2_YF2 NIAv2_YM1 NIAv2_YM2
# B cells         392     420     254      2691      1624      2308      1036      2015      1011       584       643
# Basophils         0       0       0         0         0         0         0         0         1         0         0
# DC                5       7       2        15        14        28        16        13        10         9        15
# ILC               4       3       1        28         7        38        16         6        12         4        10
# Macrophages    1180     472     366       350       288       782       391      1792       603       432       751
# Mast cells        9       3      11         0         0         0         0         0         0         0         0
# Monocytes        17      14       8        33        10        44        26        28        45        13        24
# Neutrophils       0       0       0         1         1         0         0         0         0         0         0
# NK cells          7       8       6        26         7        34         6        12        15         5         8
# NKT               3       1       0         0         1         1         0         3         2         0         2
# Stem cells        0       0       0         0         0         0         0         0         0         0         0
# T cells          24      90      32       216       185       367       203        71       116        44        37
# Tgd               6       3       2        36        19        44        25         4        11         6         3

View(table(perit.combined@meta.data$SingleR_ImmGen_detailed, perit.combined@meta.data$Sample))
###############################################################################################################################################################


###############################################################################################################################################################
##### 6. Clean up annotation

# R crashed, reload object
# load('2026-06-29_All_Peritoneal_10X_Singlets.Seurat_SingleR_annotated.object.RData')


## %%%%%%%%% A.  retain only cells with consistent labeling across libraries %%%%%%%%%

# check and filter how many cells show consistent annotation with the 2 SingleR libraries
sum(perit.combined@meta.data$SingleR_RNAseq == perit.combined@meta.data$SingleR_ImmGen) # 43237 (out of 45499)

# keep only cells with consistent labeling
perit.combined.flt1       <- subset(perit.combined, subset = SingleR_RNAseq == SingleR_ImmGen )   # 43237
perit.combined.flt1
# An object of class Seurat 
# 24136 features across 43237 samples within 2 assays 
# Active assay: SCT (12068 features, 3000 variable features)
# 1 other assay present: RNA
# 3 dimensional reductions calculated: pca, umap, harmony

save(perit.combined.flt1 , file = paste(Sys.Date(),"Seurat_All_10x_peritoneal_Singlets_SingleR_Main_ConsistentID_SingleR.RData",sep = "_"))

## %%%%%%%%% B.  remove cells with B cell and macrophage marker %%%%%%%%%
## although these could be real macrophage efferocytosing B cells, they may also be undetected doublets
## Mogilenko immunity 2021 
## "Cells identified as doublets or mutliplets based on gene expression signatures, when more than one cell
##       population-specific marker gene was highly expressed in one cell, were filtered out."
## Since these may be misleading, will be filtering them out

dp1 <- WhichCells(perit.combined.flt1, expression = Cd79a  > 0 & Adgre1 > 0) # 4466 Mph/B
dp2 <- WhichCells(perit.combined.flt1, expression = Cd19   > 0 & Adgre1 > 0) # 1106 Mph/B
dp3 <- WhichCells(perit.combined.flt1, expression = Cd3d  > 0  & Adgre1 > 0) # 135  Mph/T
dp4 <- WhichCells(perit.combined.flt1, expression = Cd79a  > 0 & Cd3d   > 0) # 1106 B/T
dp.cells <- unique(c(dp1,dp2,dp3,dp4)) # 6184

perit.combined.flt       <- subset(perit.combined.flt1, cells = dp.cells, invert = T )   # 38694
perit.combined.flt
# An object of class Seurat 
# 24136 features across 37053 samples within 2 assays 
# Active assay: SCT (12068 features, 3000 variable features)
# 1 other assay present: RNA
# 3 dimensional reductions calculated: pca, umap, harmony

## %%%%%%%%% C.  rerun clustering %%%%%%%%%

# clean up columns before reclustering
sct.cols <- grep("SCT_",colnames(perit.combined.flt@meta.data))
perit.combined.flt@meta.data <- perit.combined.flt@meta.data[,-c(sct.cols)]

# rerun UMAP and clustering
perit.combined.flt <- RunUMAP(perit.combined.flt, reduction = "harmony", assay = "SCT", dims = 1:18) ### 18 PCs
perit.combined.flt <- FindNeighbors(object = perit.combined.flt, reduction = "harmony")
perit.combined.flt <- FindClusters(perit.combined.flt, resolution = c(0.8, 1, 1.2))
# Number of communities: 19
# Number of communities: 21
# Number of communities: 25

# QC UMAPs
png(paste(Sys.Date(),"Peritoneal_Lavage_Aging_AllCohorts_Singlets_UMAP_color_by_Condition_postHarmony_postFilter.png", sep = "_"), height = 10, width = 12, units = "cm", res = 300)
DimPlot(perit.combined.flt, reduction = "umap", group.by = "Condition", pt.size	= 0.25, shuffle = T,
        cols = c(alpha("deeppink4", alpha = 0.5 ), alpha("deepskyblue4", alpha = 0.5 ), alpha("deeppink", alpha = 0.5 ), alpha("deepskyblue", alpha = 0.5 ) ) )
dev.off()

png(paste(Sys.Date(),"Peritoneal_Lavage_Aging_AllCohorts_Singlets_UMAP_color_by_Chemistry_postHarmony_postFilter.png", sep = "_"), height = 10, width = 12.5, units = "cm", res = 300)
DimPlot(perit.combined.flt, reduction = "umap", group.by = "Chemistry", pt.size	= 0.25, shuffle = T)
dev.off()

png(paste(Sys.Date(),"Peritoneal_Lavage_Aging_AllCohorts_Singlets_UMAP_color_by_Batch_postHarmony_postFilter.png", sep = "_"), height = 10, width = 13, units = "cm", res = 300)
DimPlot(perit.combined.flt, reduction = "umap", group.by = "Batch", pt.size	= 0.25, shuffle = T)
dev.off()

# clustering
png(paste(Sys.Date(),"Peritoneal_Lavage_Aging_AllCohorts_Singlets_UMAP_color_by_SCT_snn_res.0.8_postHarmony_postFilter.png", sep = "_"), height = 10, width = 12, units = "cm", res = 300)
DimPlot(perit.combined.flt, reduction = "umap", group.by = "SCT_snn_res.0.8", pt.size	= 0.25, shuffle = T)
dev.off()

png(paste(Sys.Date(),"Peritoneal_Lavage_Aging_AllCohorts_Singlets_UMAP_color_by_SCT_snn_res.1_postHarmony_postFilter.png", sep = "_"), height = 10, width = 12, units = "cm", res = 300)
DimPlot(perit.combined.flt, reduction = "umap", group.by = "SCT_snn_res.1", pt.size	= 0.25, shuffle = T)
dev.off()

png(paste(Sys.Date(),"Peritoneal_Lavage_Aging_AllCohorts_Singlets_UMAP_color_by_SCT_snn_res.1.2_postHarmony_postFilter.png", sep = "_"), height = 10, width = 12, units = "cm", res = 300)
DimPlot(perit.combined.flt, reduction = "umap", group.by = "SCT_snn_res.1.2", pt.size	= 0.25, shuffle = T)
dev.off()

# save filtered object
save(perit.combined.flt, file = paste0(Sys.Date(),"_Seurat_All_10x_peritoneal_Singlets_postSingleR_FILTER.RData"))
############################################################################################################################

################################################################################################################################################################
##### 7. Calculate cluster markers and plot potential marker gene expression

### use most granular clustering (SNN res 1) to calculate markers, to be used to disambiguate SingleR annotations if needed
############### SCT SNN 1
# find markers for every cluster compared to all remaining cells, report only the positive ones
perit.combined    <- SetIdent(object = perit.combined.flt, value = 'SCT_snn_res.1.2')

# calculate top markers
perit.markers_1.2 <- FindAllMarkers(perit.combined.flt, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.5)

# get top 5 and top 10
perit.markers_1.2 %>% group_by(cluster) %>% top_n(n = 10, wt = avg_logFC) -> top10_1.2
perit.markers_1.2 %>% group_by(cluster) %>% top_n(n = 5, wt = avg_logFC) -> top5_1.2

# Dotplot of top10 findmarkers markers by cluster
pdf(paste(Sys.Date(),"perit_Dotplot_TOP5_markers_by_SCT_snn_res.1.2_CLEAN.pdf", sep = "_"), height = 12, width = 18)
DotPlot(perit.combined.flt,
        features = unique(top5_1.2$gene),
        group.by = "SCT_snn_res.1.2") + RotatedAxis()
dev.off()

# write markers to file
write.table(data.frame(top10_1.2), file = paste(Sys.Date(),"Seurat_top10_markers_SCT_snn_res.1.2_Clustering.txt", sep = "_"), sep = "\t", quote = F, col.names = T, row.names = F)
write.table(perit.markers_1.2[perit.markers_1.2$p_val_adj < 0.05,], file = paste(Sys.Date(),"Seurat_ALL_FDR5_markers_SCT_snn_res.1.2_Clustering.txt", sep = "_"), sep = "\t", quote = F, col.names = T, row.names = F)
save(perit.markers_1.2, file = paste(Sys.Date(),"Seurat_markers_SCT_snn_res.1.2.RData", sep = "_"))
###############################################################################################################################################################


################################################################################################################################################################
##### 7. Parse cell type predictions to assign an identity to each cell cluster

# A. Parse results from each prediction by SNN cluster group
#    (to apply majority and decrease noise)
#    we are using the 1.2 clustering resolution to maximize assignment granularity

my.cluster.annot                 <- data.frame(matrix(0, length(unique(perit.combined.flt@meta.data$SCT_snn_res.1.2)), 10) )
rownames(my.cluster.annot)       <- paste0("Cluster_",0:(length(unique(perit.combined.flt@meta.data$SCT_snn_res.1.2))-1))
colnames(my.cluster.annot)       <- c("SCT_snn_res.1.2",
                                      "Top_SingleR_Immgen_Main"       , "Top_SingleR_Immgen_Main_Perc"       ,
                                      "Second_SingleR_Immgen_Main"    , "Second_SingleR_Immgen_Main_Perc"    ,
                                      "Top_SingleR_Immgen_All"        , "Top_SingleR_Immgen_All_Perc"        ,
                                      "Second_SingleR_Immgen_All"     , "Second_SingleR_Immgen_All_Perc"     ,
                                      "Top5_markers")

my.cluster.annot$SCT_snn_res.1.2 <- 0:(length(unique(perit.combined.flt@meta.data$SCT_snn_res.1.2))-1) # initialize


# function to parse predictions
get_top2_preds <- function (clust.preds, my.colname){
  
  # tabulate by cell type called by algorithm
  tab.res <- table(meta.snn.sub[,my.colname])
  
  # Sort to get top 2
  tab.res.sort <- sort(tab.res, decreasing = T)
  
  # parse information of top 2 most frequent predictions in the cluster
  a  <- names(tab.res.sort)[1]
  b  <- 100*round(tab.res.sort[1]/sum(tab.res.sort), digits = 4)
  
  c  <- names(tab.res.sort)[2]
  d  <- 100*round(tab.res.sort[2]/sum(tab.res.sort), digits = 4)
  
  return(c(a,b,c,d))
}

####
for (i in 1:nrow(my.cluster.annot)) {
  
  my.snn.clust <- my.cluster.annot$SCT_snn_res.1.2[i]
  
  # subset cluster from metadata dataframe to extract info
  meta.snn.sub <- perit.combined.flt@meta.data[perit.combined.flt@meta.data$SCT_snn_res.1.2 == my.snn.clust,]
  
  # parse information for SingleR_ImmGen
  SingleR_Immgen.parse <- get_top2_preds(meta.snn.sub, "SingleR_ImmGen")
  my.cluster.annot[i,]$Top_SingleR_Immgen_Main              <- SingleR_Immgen.parse[1]
  my.cluster.annot[i,]$Top_SingleR_Immgen_Main_Perc         <- SingleR_Immgen.parse[2]
  my.cluster.annot[i,]$Second_SingleR_Immgen_Main           <- SingleR_Immgen.parse[3]
  my.cluster.annot[i,]$Second_SingleR_Immgen_Main_Perc      <- SingleR_Immgen.parse[4]
  
  # parse information for SingleR_ImmGen_detailed
  Immgen.parse <- get_top2_preds(meta.snn.sub, "SingleR_ImmGen_detailed")
  my.cluster.annot[i,]$Top_SingleR_Immgen_All              <- Immgen.parse[1]
  my.cluster.annot[i,]$Top_SingleR_Immgen_All_Perc         <- Immgen.parse[2]
  my.cluster.annot[i,]$Second_SingleR_Immgen_All           <- Immgen.parse[3]
  my.cluster.annot[i,]$Second_SingleR_Immgen_All_Perc      <- Immgen.parse[4]
  
  # parse top marker information
  my.cluster.annot[i,]$Top5_markers <- paste0(as.character(top5_1.2[top5_1.2$cluster == my.snn.clust,]$gene), collapse = ", ")
}

write.table(my.cluster.annot, file = paste(Sys.Date(),"Parsed_Cell_Annotation_Results_by_SCT_snn_res.1.2_Clusters.txt", sep = "_"), sep = "\t", quote = F, col.names = T, row.names = T)
## Manually resolve annotations based on SingleR and/or key marker gene expression

pdf(paste(Sys.Date(),"perit_Dotplot_CANONICAL_markers_by_SCT_snn_res.1.2_CLEAN.pdf", sep = "_"), height = 8, width = 15)
DotPlot(perit.combined.flt, features = c("Cd3d", "Cd3e", "Cd3g","Cd4","Cd8a","Cd8b1","Gzmk", # T-cells and subsets
                                         "Cd79a", "Cd19","Cd5","Fcer2a",                     # B-cells and subsets
                                         "Nkg7","Ccl5",                                      # NK markers
                                         "Ccr2","Ly6c1",                                     # Monocytes
                                         "Adgre1","Itgam", "Cd14", "Cd226","Icam2","Gata6","Timd4"), # Macrophages and subsets; Cd226: SPM; Gata6: LPM
        group.by = "SCT_snn_res.1.2")
dev.off()

# DotPlot(perit.combined.flt, features = c("Adgre1","Itgam", "Timd4"), group.by = "SCT_snn_res.1")

# B. Assign granular identity based on SingleR and/or markers
perit.combined.flt$Manual_Annot <- NA ### initialize
perit.combined.flt$Manual_Annot[perit.combined.flt$SCT_snn_res.1.2 ==  0] <- "LPM"         # Icam2+/Gata6+ high
perit.combined.flt$Manual_Annot[perit.combined.flt$SCT_snn_res.1.2 ==  1] <- "B2"          # Fcer2a+ [Cd23]
perit.combined.flt$Manual_Annot[perit.combined.flt$SCT_snn_res.1.2 ==  2] <- "LPM"         # Icam2+/Gata6+ high
perit.combined.flt$Manual_Annot[perit.combined.flt$SCT_snn_res.1.2 ==  3] <- "LPM"         # Icam2+/Gata6+ high
perit.combined.flt$Manual_Annot[perit.combined.flt$SCT_snn_res.1.2 ==  4] <- "B1a"         # SingleR majority
perit.combined.flt$Manual_Annot[perit.combined.flt$SCT_snn_res.1.2 ==  5] <- "B1b"         # SingleR majority
perit.combined.flt$Manual_Annot[perit.combined.flt$SCT_snn_res.1.2 ==  6] <- "B1a"         # SingleR majority
perit.combined.flt$Manual_Annot[perit.combined.flt$SCT_snn_res.1.2 ==  7] <- "B1a"         # SingleR majority
perit.combined.flt$Manual_Annot[perit.combined.flt$SCT_snn_res.1.2 ==  8] <- "B1a"         # SingleR majority
perit.combined.flt$Manual_Annot[perit.combined.flt$SCT_snn_res.1.2 ==  9] <- "B2"          # Fcer2a+ [Cd23]
perit.combined.flt$Manual_Annot[perit.combined.flt$SCT_snn_res.1.2 == 10] <- "LPM"         # Icam2+/Gata6+ high
perit.combined.flt$Manual_Annot[perit.combined.flt$SCT_snn_res.1.2 == 11] <- "LPM"         # Icam2+/Gata6+ high
perit.combined.flt$Manual_Annot[perit.combined.flt$SCT_snn_res.1.2 == 12] <- "B2"          # Fcer2a+ [Cd23]
perit.combined.flt$Manual_Annot[perit.combined.flt$SCT_snn_res.1.2 == 13] <- "B1b"         # SingleR majority
perit.combined.flt$Manual_Annot[perit.combined.flt$SCT_snn_res.1.2 == 14] <- "B1a"         # SingleR majority
perit.combined.flt$Manual_Annot[perit.combined.flt$SCT_snn_res.1.2 == 15] <- "B1a"         # SingleR majority
perit.combined.flt$Manual_Annot[perit.combined.flt$SCT_snn_res.1.2 == 16] <- "SPM"         # F4/80 low, Gata6 low
perit.combined.flt$Manual_Annot[perit.combined.flt$SCT_snn_res.1.2 == 17] <- "B1b"         # SingleR majority
perit.combined.flt$Manual_Annot[perit.combined.flt$SCT_snn_res.1.2 == 18] <- "CD4T"        # Cd3+/Cd4+
perit.combined.flt$Manual_Annot[perit.combined.flt$SCT_snn_res.1.2 == 19] <- "B1a"         # SingleR majority
perit.combined.flt$Manual_Annot[perit.combined.flt$SCT_snn_res.1.2 == 20] <- "CD8T"        # Cd3+,Cd8+,Gzmk+ [Mogilenko paper]
perit.combined.flt$Manual_Annot[perit.combined.flt$SCT_snn_res.1.2 == 21] <- "Monocytes"   # Ccr2 high, SingleR majority
perit.combined.flt$Manual_Annot[perit.combined.flt$SCT_snn_res.1.2 == 22] <- "SPM"         # F4/80 low, Gata6 low 
perit.combined.flt$Manual_Annot[perit.combined.flt$SCT_snn_res.1.2 == 23] <- "NK"          # No Cd3, NK markers Ngk7 and Ccl5
perit.combined.flt$Manual_Annot[perit.combined.flt$SCT_snn_res.1.2 == 24] <- "SPM"         # F4/80 low, Gata6 low 

# make factor, set legend order
perit.combined.flt$Manual_Annot <- factor(perit.combined.flt$Manual_Annot, levels = c("B1a","B1b","B2","CD4T","CD8T","NK","LPM","SPM","Monocytes"))

# Annotation UMAPs
png(paste(Sys.Date(),"Peritoneal_Lavage_Aging_AllCohorts_Singlets_UMAP_color_by_Manual_Annot.png", sep = "_"), height = 10, width = 12.5, units = "cm", res = 300)
DimPlot(perit.combined.flt, reduction = "umap", group.by = "Manual_Annot", pt.size	= 0.25, shuffle = T,
        cols = c(alpha("dodgerblue" , alpha = 0.5 ) , alpha("cyan3", alpha = 0.5 ) , alpha("blue4", alpha = 0.5 ), 
                 alpha("chartreuse2", alpha = 0.5 ) , alpha("forestgreen", alpha = 0.5 ) ,
                 alpha("burlywood3" , alpha = 0.5 ) , 
                 alpha("coral", alpha = 0.5 ) , alpha("plum", alpha = 0.5 ) ,alpha("firebrick", alpha = 0.5 ) 
        )
)
dev.off()

#### recalculate markers based on final annotation
perit.combined.flt    <- SetIdent(object = perit.combined.flt, value = 'Manual_Annot')

# calculate top markers [see what comes for B cell clusters]
perit.markers_annot <- FindAllMarkers(perit.combined.flt, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.5)

LPMSPM.markers_annot <- FindMarkers(perit.combined.flt, ident.1 = "LPM",ident.2 = "SPM", min.pct = 0.25, logfc.threshold = 0.25)
B1aB1b.markers_annot <- FindMarkers(perit.combined.flt, ident.1 = "B1a",ident.2 = "B1b", min.pct = 0.25, logfc.threshold = 0.25)

# markers/features
my.feats <- c("Cd3d", "Cd4","Cd8b1",                               # T-cells and subsets
              "Cd79a", "Cd19","Cd5","Ccr6","Fcer2a",               # B-cells and subsets; Ccr6 B1B: https://pmc.ncbi.nlm.nih.gov/articles/PMC9353528/
              "Nkg7", "Klrk1",                                     # NK markers
              "Ccr2","Csf1r",                                      # Monocytes
              "Adgre1","Itgam","Gata6","Icam2","H2-Aa","H2-Eb1")   # Macrophages




png(paste(Sys.Date(),"Peritoneal_Lavage_Aging_AllCohorts_Singlets_Heatmap_marker_expression_by_Manual_Annot.png", sep = "_"), height = 11, width = 16, units = "cm", res = 300)
DoHeatmap(perit.combined.flt, features = my.feats, group.by = "Manual_Annot", 
          group.colors  = c("dodgerblue","cyan3","blue4","chartreuse2","forestgreen","burlywood3","coral","plum","firebrick"),
          size = 2,raster=T) + theme(axis.text.y = element_text(size = 5))
dev.off()


# #### for heatmap, may need more balance: subset 200 cells per cell type to plot (otherwise, readability is terrible)
# # https://satijalab.org/seurat/v3.0/multimodal_vignette.html
# table(perit.combined.flt@meta.data$Manual_Annot)
# #   B1a       B1b        B2      CD4T      CD8T        NK       LPM       SPM Monocytes 
# # 11630      4502      5915       955       672        91     11196      1581       511 
# 
# set.seed(123456)
# perit.small.plot <- subset(perit.combined.flt, downsample = 100)

png(paste(Sys.Date(),"Peritoneal_Lavage_Aging_AllCohorts_Singlets_Heatmap_marker_expression_by_Manual_Annot_DS100.png", sep = "_"), height = 11, width = 12, units = "cm", res = 300)
DoHeatmap(perit.small.plot, features = my.feats, group.by = "Manual_Annot", 
          group.colors  = c("dodgerblue","cyan3","blue4","chartreuse2","forestgreen","burlywood3","coral","plum","firebrick"),
          size = 2,raster=T) + theme(axis.text.y = element_text(size = 5))
dev.off()


pdf(paste(Sys.Date(),"perit_Violinplot_cannonical_markers_by_Manual_Annot.pdf", sep = "_"), height = 8, width = 10)
VlnPlot(perit.combined.flt,
        features  = my.feats,
        group.by  = "Manual_Annot",
        pt.size   = 0, 
        assay     = 'SCT', stack = T, flip = T)
dev.off()


pdf(paste(Sys.Date(),"perit_Dotplot_cannonical_markers_by_Manual_Annot.pdf", sep = "_"), height = 6, width = 8)
DotPlot(perit.combined.flt, 
        features = my.feats,
        group.by = "Manual_Annot",
        cols = c("seashell", "darkred")) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
dev.off()


# Save objects for downstream analyses
save(perit.combined.flt, file = paste0(Sys.Date(),"_Seurat_All_10x_peritoneal_Singlets_postSingleR_FINAL_ANNOTATION.RData"))

mph.clean       <- subset(perit.combined.flt, subset = Manual_Annot == "LPM" )   # 43237
mph.clean
# An object of class Seurat 
# 24136 features across 11196 samples within 2 assays 
# Active assay: SCT (12068 features, 3000 variable features)
# 1 other assay present: RNA
# 3 dimensional reductions calculated: pca, umap, harmony

table(mph.clean$Sample_ID)
# JAX_OF1   JAX_OF2   JAX_OF3   JAX_OM1   JAX_OM2   JAX_OM3   JAX_YF1   JAX_YF2   JAX_YF3   JAX_YM1   JAX_YM2   JAX_YM3   NIA_OF1   NIA_OF2   NIA_OM1 
# 160       213       131       150       232       229       405       465       428       417       683       478        96       200       296 
# NIA_OM2   NIA_YF1   NIA_YF2   NIA_YF3   NIA_YM1   NIA_YM2   NIA_YM3 NIAv2_OF1 NIAv2_OF2 NIAv2_OM1 NIAv2_OM2 NIAv2_YF1 NIAv2_YF2 NIAv2_YM1 NIAv2_YM2 
# 381       281       717       448       932       401       316       206       212       520       275       654       418       260       592 

save(mph.clean, file = paste0(Sys.Date(),"_Seurat_Clean_LPM_only.RData"))
###############################################################################################################################################################


#######################
sink(file = paste0(Sys.Date(),"_AllData_Perit_cleanup_annotation_Seurat_session_Info.txt"))
sessionInfo()
sink()
