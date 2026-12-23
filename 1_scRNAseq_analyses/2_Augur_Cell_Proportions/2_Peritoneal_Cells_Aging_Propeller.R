setwd('/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/Peritoneal_scRNAseq/Combined_Analysis/NEW/Downstream_Analyses/Propeller')
options(stringsAsFactors = F)

library(Seurat)
library(SingleCellExperiment)

# devtools::install_github("Oshlack/speckle")
library(speckle)

library(beeswarm)


library(ggplot2)
library(ComplexHeatmap)
library(scales)           # 
library(circlize)         #


# 2026-07-17
# Test differential cell proportions across biological replicates using propeller
# needs R 4.x

######################################################################
# 0. load annotated and split Seurat Objects

# Load integrated/cleaned/annotated combined Seurat Objects
load('../../Annotation/2026-06-29_Seurat_All_10x_peritoneal_Singlets_postSingleR_FINAL_ANNOTATION.RData')

perit.combined.flt
# An object of class Seurat 
# 24136 features across 37053 samples within 2 assays 
# Active assay: SCT (12068 features, 3000 variable features)
# 1 other assay present: RNA
# 3 dimensional reductions calculated: pca, umap, harmony

# convert to SCE for propeller
perit.combined.sce <- as.SingleCellExperiment(perit.combined.flt)

prop.res.all <- propeller(clusters = perit.combined.sce$Manual_Annot,
                          sample   = perit.combined.sce$Sample_ID     ,
                          group    = perit.combined.sce$Condition        )
prop.res.all
#           BaselineProp PropMean.OF  PropMean.OM PropMean.YF PropMean.YM Fstatistic      P.Value          FDR
# B2         0.159636197 0.239806785 0.2432261461 0.079729504 0.083865798 26.0237714 1.176824e-08 6.557659e-08
# LPM        0.302161768 0.151376761 0.2355742895 0.394707072 0.461718597 25.5251106 1.457258e-08 6.557659e-08
# CD8T       0.018136183 0.017256771 0.0486938174 0.005767874 0.008871513 17.0916468 9.110367e-07 2.733110e-06
# Monocytes  0.013791056 0.006293178 0.0107897487 0.017840240 0.018955781 10.9260156 4.468096e-05 1.005321e-04
# SPM        0.042668610 0.023036465 0.0247816429 0.041979526 0.074710140 10.0586706 8.406111e-05 1.513100e-04
# B1a        0.313874720 0.428405848 0.2675744067 0.305660993 0.197165757  8.3342354 3.193074e-04 4.789611e-04
# NK         0.002455941 0.001568290 0.0008190162 0.003916373 0.004870535  5.6940467 3.115617e-03 4.005793e-03
# CD4T       0.025773891 0.017413025 0.0478067936 0.023962416 0.028084488  2.6814482 6.367604e-02 7.163554e-02
# B1b        0.121501633 0.114842878 0.1207341390 0.126436003 0.121757390  0.2428075 8.657966e-01 8.657966e-01

props <- getTransformedProps(clusters  = perit.combined.sce$Manual_Annot,
                             sample    = perit.combined.sce$Sample_ID   ,
                             transform ="logit")

all.props       <- data.frame(t(as.data.frame.matrix(props$Proportions)))
all.props$Group <- NA
all.props$Group[grepl("YF",rownames(all.props))] <- "YF"
all.props$Group[grepl("OF",rownames(all.props))] <- "OF"
all.props$Group[grepl("YM",rownames(all.props))] <- "YM"
all.props$Group[grepl("OM",rownames(all.props))] <- "OM"
all.props$Group <- factor(all.props$Group, levels = c("YF","OF","YM","OM"))

all.props$Strain <- ifelse(grepl("JAX",rownames(all.props)),"JAX","NIA")


# boxplot(LPM ~ Group,  data = all.props, outline = F, col = c("deeppink","deeppink4","deepskyblue","deepskyblue4"), yalb = "Cell fraction", main = "LPM", las = 1, ylim = c(0,1))
# beeswarm(LPM ~ Group,  data = all.props, pwpch = ifelse(grepl("JAX",rownames(all.props)),17,16), add = T)


#####################################################################################
perit.combined.F <- subset(perit.combined.flt, subset = Condition %in% c("YF","OF"))
perit.combined.M <- subset(perit.combined.flt, subset = Condition %in% c("YM","OM"))

# convert to SCE for propeller
perit.combined.F.sce <- as.SingleCellExperiment(perit.combined.F)
perit.combined.M.sce <- as.SingleCellExperiment(perit.combined.M)


prop.res.F <- propeller(clusters = perit.combined.F.sce$Manual_Annot,
                        sample   = perit.combined.F.sce$Sample_ID     ,
                        group    = perit.combined.F.sce$Condition        )
prop.res.F
#           BaselineProp.clusters BaselineProp.Freq PropMean.OF PropMean.YF PropRatio Tstatistic      P.Value          FDR
# LPM                         LPM       0.262570415 0.151376761 0.394707072 0.3835167 -6.5034304 4.083497e-06 2.667205e-05
# B2                           B2       0.159399124 0.239806785 0.079729504 3.0077546  6.3165935 5.927122e-06 2.667205e-05
# Monocytes             Monocytes       0.012674734 0.006293178 0.017840240 0.3527519 -4.1686283 5.768969e-04 1.730691e-03
# CD8T                       CD8T       0.010692677 0.017256771 0.005767874 2.9918771  3.6368140 1.885773e-03 4.242989e-03
# SPM                         SPM       0.032234509 0.023036465 0.041979526 0.5487548 -2.8851858 9.854397e-03 1.773791e-02
# B1a                         B1a       0.379094513 0.428405848 0.305660993 1.4015719  2.6015635 1.803837e-02 2.705755e-02
# NK                           NK       0.002399332 0.001568290 0.003916373 0.4004445 -2.5214610 2.133179e-02 2.742658e-02
# B1b                         B1b       0.122209472 0.114842878 0.126436003 0.9083084 -0.8591747 4.015400e-01 4.404921e-01
# CD4T                       CD4T       0.018725224 0.017413025 0.023962416 0.7266807 -0.7888025 4.404921e-01 4.404921e-01

prop.res.M <- propeller(clusters = perit.combined.M.sce$Manual_Annot,
                        sample   = perit.combined.M.sce$Sample_ID     ,
                        group    = perit.combined.M.sce$Condition        )
prop.res.M
#           BaselineProp.clusters BaselineProp.Freq  PropMean.OM PropMean.YM PropRatio  Tstatistic      P.Value          FDR
# CD8T                       CD8T       0.026117108 0.0486938174 0.008871513 5.4887838  6.07231877 7.300525e-06 4.888951e-05
# B2                           B2       0.159890386 0.2432261461 0.083865798 2.9001828  5.88679057 1.086434e-05 4.888951e-05
# LPM                         LPM       0.344611599 0.2355742895 0.461718597 0.5102118 -4.80358692 1.195071e-04 3.585212e-04
# SPM                         SPM       0.053856048 0.0247816429 0.074710140 0.3317039 -4.18675872 4.885781e-04 1.099301e-03
# NK                           NK       0.002516638 0.0008190162 0.004870535 0.1681573 -3.50704465 2.322385e-03 4.180293e-03
# Monocytes             Monocytes       0.014987976 0.0107897487 0.018955781 0.5692062 -3.03461150 6.749529e-03 1.012429e-02
# CD4T                       CD4T       0.033331469 0.0478067936 0.028084488 1.7022491  1.64146576 1.169468e-01 1.503601e-01
# B1a                         B1a       0.243946088 0.2675744067 0.197165757 1.3571038  1.46120715 1.600992e-01 1.801116e-01
# B1b                         B1b       0.120742688 0.1207341390 0.121757390 0.9915960  0.09630379 9.242754e-01 9.242754e-01


###############

pdf(paste0(Sys.Date(),"_Propeller_beeswarms_cell_proportions.pdf"), height = 8.5, width = 6.5)
par(mfrow = c(3,3))

my.cell.types <- c("B1a", "B1b", "B2", "CD4T","CD8T","NK", "LPM","SPM",  "Monocytes")

for(i in 1:length(my.cell.types)) {
  
  # get current cell type
  cell.type <- my.cell.types[i]
  
  # get propeller FDR
  fdr.F <- prop.res.F$FDR[rownames(prop.res.F) %in% cell.type]
  fdr.M <- prop.res.M$FDR[rownames(prop.res.M) %in% cell.type]
  
  # extract data
  cur.props <- all.props[,c(cell.type,"Group")]
  colnames(cur.props)[1] <- "CellType"
  
  boxplot(CellType  ~ Group ,  
          data      = cur.props,
          outline   = F, 
          col       = c("deeppink","deeppink4","deepskyblue","deepskyblue4"),
          ylab      = "Cell proportion (Fraction)",
          main      = cell.type, 
          las       = 1, 
          ylim      = c(0,1))
  beeswarm(CellType ~ Group,  
           data     = cur.props, 
           pwpch    = ifelse(grepl("JAX",rownames(all.props)),15,16), 
           pwcol    = ifelse(grepl("NIAv2",rownames(all.props)),"grey50","black"), 
           add      = T,
           method   = "compactswarm",
           corral   = "wrap" )
  text(1.5, 0.9, signif(fdr.F,2))
  text(3.5, 0.9, signif(fdr.M,2))
  
}
par(mfrow = c(1,1))
dev.off()
#####################################################################

#######################
sink(file = paste(Sys.Date(),"_Propeller_scRNAseq_Peritoneal_session_Info.txt", sep =""))
sessionInfo()
sink()


