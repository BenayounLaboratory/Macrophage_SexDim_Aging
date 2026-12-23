setwd('/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/Peritoneal_scRNAseq/Combined_Analysis/NEW/Downstream_Analyses/Macrophage_Analysis/')
options(stringsAsFactors=FALSE)

library(Seurat)
library(beeswarm)
library(ggplot2)
library(ggpubr)

# 2026-07-10
# plot from LPMs only
# use data from all 3  datasets combined and use FindMarkers FDR

########################################################
# 0. Load macrophages from all experiments 

# Load all 3 cohort-wise LPMs
load("/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/Peritoneal_scRNAseq/Combined_Analysis/NEW/Annotation/2026-06-29_Seurat_Clean_LPM_only.RData")
mph.clean
# An object of class Seurat 
# 24136 features across 11196 samples within 2 assays 
# Active assay: SCT (12068 features, 3000 variable features)
# 1 other assay present: RNA
# 3 dimensional reductions calculated: pca, umap, harmony

# clean factor for ordering on plot
mph.clean$Condition <- factor(mph.clean$Condition, levels = c("YF", "OF", "YM", "OM"))

################

##### Irf2
p.irf.all  <- VlnPlot(mph.clean, features = "Irf2", group.by = "Condition", col = c("deeppink","deeppink4","deepskyblue","deepskyblue4"), pt.size = 0.25)
p.irf.all

pdf(paste0(Sys.Date(),"_Irf2_Exp_violin_COMBINED.pdf"), height = 3.5, width = 3.25)
plot(p.irf.all)
dev.off()


##### Xist
p.Xist.all  <- VlnPlot(mph.clean, features = "Xist", group.by = "Condition", col = c("deeppink","deeppink4","deepskyblue","deepskyblue4"), pt.size = 0.25)
p.Xist.all

pdf(paste0(Sys.Date(),"_Xist_Exp_violin_COMBINED.pdf"), height = 3.5, width = 3.25)
plot(p.Xist.all)
dev.off()

################################################
# get tests on violins
#### combined
Idents(mph.clean) <- "Condition"

F.all  <- FindMarkers(mph.clean, ident.1 = "YF", ident.2 = "OF", features = "Xist", logfc.threshold = 0, min.pct = 0)
#           p_val  avg_logFC pct.1 pct.2    p_val_adj
# Xist 1.75514e-11 -0.1724849 0.713 0.782 2.118103e-07
M.all  <- FindMarkers(mph.clean, ident.1 = "YM", ident.2 = "OM", features = "Xist", logfc.threshold = 0, min.pct = 0)
#           p_val     avg_logFC pct.1 pct.2 p_val_adj
# Xist 0.4001427 -0.0009063227 0.002 0.003         1


F.all  <- FindMarkers(mph.clean, ident.1 = "YF", ident.2 = "OF", features = "Irf2", logfc.threshold = 0, min.pct = 0)
#           p_val  avg_logFC pct.1 pct.2    p_val_adj
# Irf2 1.23717e-10 0.1119357 0.836 0.805 1.493016e-06
M.all  <- FindMarkers(mph.clean, ident.1 = "YM", ident.2 = "OM", features = "Irf2", logfc.threshold = 0, min.pct = 0)
#           p_val     avg_logFC pct.1 pct.2 p_val_adj
# Irf2 6.960604e-09 0.06976141 0.815  0.76 8.400057e-05
############################################################################################################



#######################
sink(file = paste(Sys.Date(),"_scRNAseq_macrophage_v3Cohorts_COMBINED_TopGene_Analysis.txt", sep =""))
sessionInfo()
sink()

