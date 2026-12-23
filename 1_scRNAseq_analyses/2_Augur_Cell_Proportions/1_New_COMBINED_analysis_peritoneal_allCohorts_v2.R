setwd('/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/Peritoneal_scRNAseq/Combined_Analysis/NEW/Downstream_Analyses/AUGUR_CellProp')
options(stringsAsFactors = F)

# load libraries for analysis
library('Seurat')
library(bitops)
library('ggplot2')
library('dplyr')

library(Augur)
library(viridis)

library(scProportionTest)
library(ggplot2)
library(RColorBrewer)     

library(ComplexHeatmap)   #
library(circlize)         #

library(datawizard)       # rank transformation


# 2026-06-29
# Analyze re-annotated data with cell subsets

################################################################################################################
### 1. load annotated datasets from NIA (v2/v3) and JAX (v3)

# Load integrated/cleaned/annotated combined Seurat Objects
load('../../Annotation/2026-06-29_Seurat_All_10x_peritoneal_Singlets_postSingleR_FINAL_ANNOTATION.RData')

perit.combined.flt
# An object of class Seurat 
# 24136 features across 37053 samples within 2 assays 
# Active assay: SCT (12068 features, 3000 variable features)
# 1 other assay present: RNA
# 3 dimensional reductions calculated: pca, umap, harmony

pdf(paste0(Sys.Date(),"_Cell_abundances_Pie_chart.pdf"), width = 6, height = 6)
pie(table(perit.combined.flt$Manual_Annot),col = c("dodgerblue","cyan3","blue4","chartreuse2","forestgreen","burlywood3","coral","plum","firebrick"))
dev.off()


table(perit.combined.flt$Manual_Annot)
#   B1a       B1b        B2      CD4T      CD8T        NK       LPM       SPM Monocytes 
# 11630      4502      5915       955       672        91     11196      1581       511 

# frequency of SPMs vs. LPMs
1581/(11196+1581) # ~ 0.123738
11196/(11196+1581)# ~ 0.876262

pdf(paste0(Sys.Date(),"_Cell_abundances_Barplot.pdf"), width = 4, height = 6)
barplot(rev(table(perit.combined.flt$Manual_Annot)), horiz = T, las = 1, 
        col = rev(c("dodgerblue","cyan3","blue4","chartreuse2","forestgreen","burlywood3","coral","plum","firebrick")),
        xlim = c(0,12000), main = paste0("Combined ",nrow(perit.combined.flt@meta.data)),
        xlab = "Annotated QC cells")
box()
dev.off()


######## split by dataset
perit.list        <- SplitObject(perit.combined.flt, split.by = "Dataset")

# plot by dataset
for (i in 1:length(perit.list)) {

  pdf(paste0(Sys.Date(),"_Cell_abundances_SPLIT_",names(perit.list)[i],"_Barplot.pdf"), width = 4, height = 6)
  barplot(rev(table(perit.list[[i]]$Manual_Annot)), horiz = T, las = 1, 
          col = rev(c("dodgerblue","cyan3","blue4","chartreuse2","forestgreen","burlywood3","coral","plum","firebrick")),
          xlim = c(0,6000), main = paste0(names(perit.list)[i], " ",nrow(perit.list[[i]]@meta.data)),
          xlab = "Annotated QC cells")
  box()
  dev.off()
  
}
################################################################################################################


################################################################################################################
### 2.  Augur

## %%%%%%% A. combined object [MAIN]
augur.perit <-  calculate_auc(perit.combined.flt          ,
                              perit.combined.flt@meta.data,
                              cell_type_col = "Manual_Annot",
                              label_col     = "Condition",
                              n_threads     = 1)
augur.perit
# # A tibble: 8 x 2
# cell_type   auc
# <fct>     <dbl>
#   1 SPM       0.569
# 2 Monocytes 0.550
# 3 CD8T      0.541
# 4 LPM       0.528
# 5 CD4T      0.524
# 6 B1a       0.523
# 7 B1b       0.520
# 8 B2        0.518

pdf(paste0(Sys.Date(),"_Augur_CLEAN_NEW_peritoneal_cells_UMAP_Red_Blue.pdf"), width = 3, height = 3)
plot_umap(augur.perit, perit.combined.flt, cell_type_col = "Manual_Annot", palette = colorRampPalette(rev(c("#CC3333","#FF9999","#FFCCCC","white","#CCCCFF","#9999FF","#333399")))(50))
dev.off()

pdf(paste0(Sys.Date(),"_Augur_CLEAN_NEW_peritoneal_cells_Lollipop.pdf"), width = 3, height = 3)
plot_lollipop(augur.perit)
dev.off()


## %%%%%%% B. In each of the cohorts separately
augur.list        <- vector(mode = "list", length = 3)
names(augur.list) <- names(perit.list)

for (i in 1:length(perit.list)) {
  augur.list[[i]] <-  calculate_auc(perit.list[[i]]          ,
                                    perit.list[[i]]@meta.data,
                                    cell_type_col = "Manual_Annot",
                                    label_col     = "Condition",
                                    n_threads     = 1)
  
  pdf(paste0(Sys.Date(),"_Augur_CLEAN_NEW_SPLIT_", names(perit.list)[i],"_peritoneal_cells_UMAP_Red_Blue.pdf"), width = 3, height = 3)
  plot_umap(augur.list[[i]], perit.list[[i]], cell_type_col = "Manual_Annot", palette = colorRampPalette(rev(c("#CC3333","#FF9999","#FFCCCC","white","#CCCCFF","#9999FF","#333399")))(50))
  dev.off()
  
  pdf(paste0(Sys.Date(),"_Augur_CLEAN_NEW_SPLIT_",names(perit.list)[i],"_peritoneal_cells_Lollipop.pdf"), width = 3, height = 3)
  plot_lollipop(augur.list[[i]])
  dev.off()
  
}

save(augur.perit, augur.list, file = paste0(Sys.Date(),"_Augur_NEW_Combined_and_byCohort_peritoneal_cells_object.RData"))

####### since NIA v2 has a lot of more cells, it skews everything back to it!
# plot per dataset
### to plot from the original seurat object, gate back AUC as meta data
perit.combined.flt$Augur_AUC <- NA # initialized (less than random)

for (i in length(perit.list)) { # for each dataset
  for (type in as.character(unique(perit.combined.flt$Manual_Annot))) { # for each cell type
    if ( sum(augur.list[[i]]$AUC$cell_type %in% type) > 0) {# take into account cell types not scored in a specific dataset
      # put datase-wide AUC
      my.cells <- rownames(perit.list[[i]]@meta.data)[perit.list[[i]]$Manual_Annot %in% type]
      perit.combined.flt@meta.data[my.cells,]$Augur_AUC <- data.frame(augur.list[[i]]$AUC)[augur.list[[i]]$AUC$cell_type %in% type,"auc"]
    }
  }
}

pdf(paste0(Sys.Date(),"_Augur_CLEAN_Combined_AUC_per_dataset_peritoneal_cells_UMAP_Red_Blue.pdf"), width = 5, height = 4)
FeaturePlot(perit.combined.flt, features = "Augur_AUC", min.cutoff = 0.45, max.cutoff = 0.65) + scale_colour_gradientn(colours = rev(c("#CC3333","#FF9999","#FFCCCC","azure","#CCCCFF","#9999FF","#333399")), na.value = "gainsboro")
dev.off()


## %%%%%%% C. Summary AUC heatmap

## stepwise merge
my.auc.tmp.1 <- merge(augur.list[[1]]$AUC , augur.list[[2]]$AUC, by = "cell_type", suffixes = c(".NIAv2"  ,".JAXv3"), all = T)
my.auc.merge <- merge(my.auc.tmp.1, augur.list[[3]]$AUC, by = "cell_type", all = T)
colnames(my.auc.merge)[4] <- paste0(colnames(my.auc.merge)[4],".NIAv3")
rownames(my.auc.merge) <- my.auc.merge$cell_type
my.auc.merge
#           cell_type auc.NIAv2 auc.JAXv3 auc.NIAv3
# B1a             B1a 0.5350460 0.5262201 0.5344618
# B1b             B1b 0.5176946 0.5200367 0.5344737
# B2               B2 0.5280299 0.5196747 0.5298627
# CD4T           CD4T 0.5453751 0.5114114 0.5081759
# CD8T           CD8T        NA 0.5182979        NA
# LPM             LPM 0.5631826 0.5560088 0.5519240
# SPM             SPM 0.5780071 0.5538566        NA
# Monocytes Monocytes 0.5681159 0.5227631        NA

my.auc.merge.tmp <- my.auc.merge
my.auc.merge.tmp[is.na(my.auc.merge.tmp)] <- 0.45 # less than random prob

auc.ranks     <- apply(my.auc.merge.tmp[,-1], 2, ranktransform)
auc.ranks.srt <- auc.ranks[sort(apply(auc.ranks,1,prod), decreasing = T, index.return = T)$ix,]

pdf(paste0(Sys.Date(),"_AUGUR_AUC_Ranks_scRNAseq_by_dataset.pdf"), width = 10, height = 5)
Heatmap(as.matrix(auc.ranks.srt), 
        col = colorRamp2(c(0, 4,  8), c("darkgreen", "white", "darkorchid"), transparency = 0, space = "LAB"),
        heatmap_legend_param = list(title = "Rank", at = c(0, 4, 8), labels = c("Low", "middle", "High")),
        border = T, rect_gp = gpar(col = "grey", lwd = 0.5) ,
        cluster_rows = F,
        cluster_columns = F,
        column_title = "AUGUR AUCs ranks",
        width  = 3*unit(9, "mm"),
        height = nrow(my.auc.merge)*unit(9, "mm") )
dev.off()

################################################################################################################


################################################################################################################
### 3. scProportionTest (global/integrated)

## %%%%%%% A. combined object [MAIN]

# create prop test object
perit.comb.prop_test <- sc_utils(perit.combined.flt)

# Once the object is created, the permutation testing and bootstrapping can be run.
perit.comb.prop_test.F <- permutation_test(perit.comb.prop_test, 
                                           cluster_identity = "Manual_Annot",
                                           sample_1 = "YF", 
                                           sample_2 = "OF",
                                           sample_identity = "Condition")

perit.comb.prop_test.M <- permutation_test(perit.comb.prop_test, 
                                           cluster_identity = "Manual_Annot",
                                           sample_1 = "YM", 
                                           sample_2 = "OM",
                                           sample_identity = "Condition")

## Modify function
permutation_plot_mod <- function (sc_utils_obj, FDR_threshold = 0.05, cols_vals = c("deeppink", "deeppink4","grey"), my.title) {
  plot_data <- sc_utils_obj@results$permutation
  
  # fix order alphabetically
  plot_data$clusters <- factor(plot_data$clusters, levels = rev(plot_data$clusters))
  
  # get significance and color scale
  plot_data$significance <- "n.s."
  plot_data$significance[plot_data$FDR < FDR_threshold & plot_data$boot_mean_log2FD > 0] <- paste("FDR <", FDR_threshold, "(Increased)")
  plot_data$significance[plot_data$FDR < FDR_threshold & plot_data$boot_mean_log2FD < 0] <- paste("FDR <", FDR_threshold, "(Decreased)")
  plot_data$significance <- factor(plot_data$significance, levels = c(paste("FDR <", FDR_threshold, "(Decreased)"), paste("FDR <", FDR_threshold, "(Increased)"),  "n.s."))
  
  # fix range for symmetry
  max_range <- max(abs(plot_data[,7:8]))
  
  # plot
  p <- ggplot(plot_data, aes(x = clusters, y = obs_log2FD)) +   theme_bw() +
    geom_pointrange(aes(ymin = boot_CI_2.5, ymax = boot_CI_97.5, color = significance)) +
    geom_hline(yintercept = 0) + scale_color_manual(values = cols_vals) + ylim(c(-max_range,max_range)) + 
    coord_flip() + ggtitle(my.title)
  # p
  return(p)
}

# A point-range plot of the results can then be created.
perm.f <- permutation_plot_mod(perit.comb.prop_test.F, cols_vals = c("deeppink"   , "deeppink4"   ,"grey"), my.title = "Female Aging (All cohorts)")
perm.m <- permutation_plot_mod(perit.comb.prop_test.M, cols_vals = c("deepskyblue", "deepskyblue4","grey"), my.title = "Male Aging (All cohorts)")

pdf(paste(Sys.Date(),"scProportionTest_Combined_NEW_ANNOT.pdf",sep = "_"), height = 4, width = 10)
perm.f + perm.m
dev.off()

##############

## %%%%%%% B. In each of the cohorts separately
perit.prop_test.list        <- vector(mode = "list", length = 3)
names(perit.prop_test.list) <- names(perit.list)

for (i in 1:length(perit.list)) {

  # create prop test object
  perit.prop_test.list[[i]] <- sc_utils(perit.list[[i]])
  
  # Once the object is created, the permutation testing and bootstrapping can be run.
  perit.prop_test.F <- permutation_test(perit.prop_test.list[[i]], 
                                             cluster_identity = "Manual_Annot",
                                             sample_1 = "YF", 
                                             sample_2 = "OF",
                                             sample_identity = "Condition")
  
  perit.prop_test.M <- permutation_test(perit.prop_test.list[[i]], 
                                             cluster_identity = "Manual_Annot",
                                             sample_1 = "YM", 
                                             sample_2 = "OM",
                                             sample_identity = "Condition")
  
  # A point-range plot of the results can then be created.
  perm.f <- permutation_plot_mod(perit.prop_test.F, cols_vals = c("deeppink"   , "deeppink4"   ,"grey"), my.title = paste("Female Aging ",names(perit.list)[i]))
  perm.m <- permutation_plot_mod(perit.prop_test.M, cols_vals = c("deepskyblue", "deepskyblue4","grey"), my.title = paste("Male Aging ",names(perit.list)[i]))
  
  pdf(paste0(Sys.Date(),"_scProportionTest_Combined_NEW_ANNOT_SPLIT_",names(perit.list)[i],".pdf"), height = 4, width = 10)
  print(perm.f + perm.m)
  dev.off()
}

################################################################################################################


#######################
sink(file = paste(Sys.Date(),"_scRNAseq_peritoneal_COMBINED_AUGUR_Props_analysis_session_Info.txt", sep =""))
sessionInfo()
sink()

