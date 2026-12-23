setwd('/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/0_Mph_Niches/Mouse/scRNAseq/Datasets/Zhang2025')
options(stringsAsFactors = FALSE)

# load libraries for analysis
library(DESeq2)
library('sva')
library('limma')

library('bitops')

library(pheatmap)
library(RColorBrewer)
library(fields)

library(ggplot2)
library(scales) 
theme_set(theme_bw())

library(ComplexHeatmap)   #
library(circlize)         #

# 2026-07-01
# Analyze PB macrophage data from Zhang 2025

################################################################################################################
###### 1. Read in PB count matrices

# load PB muscat counts
load('2026-07-03_Zhang_MPH_ROBUST_PB_matrices.RData')
# Zhang.mph.mats

names(Zhang.mph.mats)
# [1] "BAT_Cfd+_Scd1+_macrophages"          "BAT_Gpc6+_Hspg2+_macrophages"        "Colon_Colq+_Gpm6b+_macrophages"      "Colon_Intestinal_macrophages"       
# [5] "Colon_Lyve1+_Colec12+_macrophages"   "Duodenum_Intestinal_macrophages"     "gWAT_Cfd+_Scd1+_macrophages"         "gWAT_Lyve1+_Colec12+_macrophages"   
# [9] "gWAT_Retnla+_Cd226+_macrophages"     "Heart_Gpc6+_Hspg2+_macrophages"      "Heart_Lyve1+_Colec12+_macrophages"   "Heart_Proliferating_macrophages"    
# [13] "Ileum_Colq+_Gpm6b+_macrophages"      "Ileum_Intestinal_macrophages"        "Jejunum_Intestinal_macrophages"      "Kidney_Col14a1+_Itga8+_macrophages" 
# [17] "Liver_Kupffer_cells"                 "Lung_Chil3+_alveolar_macrophages"    "Lung_Lyve1+_Colec12+_macrophages"    "Lung_Proliferating_macrophages"     
# [21] "Muscle_Muscle-resident_macrophages"  "Stomach_Lyve1+_Colec12+_macrophages"

# clean names / remove "+" as it would interfere with file name creation
names(Zhang.mph.mats) <- gsub("+","" ,names(Zhang.mph.mats), fixed = T)
names(Zhang.mph.mats) <- gsub("-","_",names(Zhang.mph.mats), fixed = T)

names(Zhang.mph.mats)
# [1] "BAT_Cfd_Scd1_macrophages"           "BAT_Gpc6_Hspg2_macrophages"         "Colon_Colq_Gpm6b_macrophages"       "Colon_Intestinal_macrophages"      
# [5] "Colon_Lyve1_Colec12_macrophages"    "Duodenum_Intestinal_macrophages"    "gWAT_Cfd_Scd1_macrophages"          "gWAT_Lyve1_Colec12_macrophages"    
# [9] "gWAT_Retnla_Cd226_macrophages"      "Heart_Gpc6_Hspg2_macrophages"       "Heart_Lyve1_Colec12_macrophages"    "Heart_Proliferating_macrophages"   
# [13] "Ileum_Colq_Gpm6b_macrophages"       "Ileum_Intestinal_macrophages"       "Jejunum_Intestinal_macrophages"     "Kidney_Col14a1_Itga8_macrophages"  
# [17] "Liver_Kupffer_cells"                "Lung_Chil3_alveolar_macrophages"    "Lung_Lyve1_Colec12_macrophages"     "Lung_Proliferating_macrophages"    
# [21] "Muscle_Muscle_resident_macrophages" "Stomach_Lyve1_Colec12_macrophages" 

#################################################
# Function for computing Jaccard Similarity
jaccard_similarity <- function(my.list) {
  intersection = length(intersect(my.list[[1]], my.list[[2]]))
  union = length(my.list[[1]]) + length( my.list[[2]]) - intersection
  return (intersection/union)
}
#################################################

# create output structures for SVA/DEseq2
mph.mats.sva   <- vector(mode = "list", length = length(Zhang.mph.mats))
mph.mats.vst   <- vector(mode = "list", length = length(Zhang.mph.mats))
mph.mats.deseq <- vector(mode = "list", length = length(Zhang.mph.mats))
names(mph.mats.sva  ) <- names(Zhang.mph.mats)
names(mph.mats.vst  ) <- names(Zhang.mph.mats)
names(mph.mats.deseq) <- names(Zhang.mph.mats)

# comparison analysis data
comp.sex           <- data.frame(matrix(0,length(Zhang.mph.mats), 5))
rownames(comp.sex) <- names(Zhang.mph.mats)
colnames(comp.sex) <- c("Rho","Pval","F_only_N","M_only_N", "Jaccard")

F.spe.genes        <- vector(mode = "list", length = length(Zhang.mph.mats))
names(F.spe.genes) <- names(Zhang.mph.mats)
M.spe.genes        <- vector(mode = "list", length = length(Zhang.mph.mats))
names(M.spe.genes) <- names(Zhang.mph.mats)

# loop over analysis
# for (i in 1:length(Zhang.mph.mats)) {
for (i in 13:length(Zhang.mph.mats)) {
  
  ##############################################################
  ## %%%%%%%%     i. preprocessing / preparation     %%%%%%%%%%%
  
  # get mph type
  my.mph.type <- names(Zhang.mph.mats)[i]
  
  # create output prefix
  my.outprefix <- paste0(Sys.Date(),"_",my.mph.type,"_DESeq2_model_with_AGE_SEX")
  
  # get count matrix
  tmp.mat <- Zhang.mph.mats[[i]]
  
  # parse meta data from sample name
  meta.data <- data.frame(row.names = colnames(tmp.mat),
                          age       = as.numeric(unlist(lapply(strsplit(colnames(tmp.mat),"_"), "[[",2))),
                          sex       = unlist(lapply(strsplit(colnames(tmp.mat),"_"), "[[",1))          )
  meta.data$group <- paste0(meta.data$sex, meta.data$age)
  
  meta.data.srt <- meta.data[order(meta.data$sex,meta.data$age),]
  
  # sort data for heatmaps
  tmp.mat.srt <- tmp.mat[,rownames(meta.data.srt)]
  
  # # clean up tmp objects
  # rm(tmp.mat, meta.data)
  
  # see deseq2 vignette, remove genes without consistent expression
  my.keep <- apply(tmp.mat.srt[,-1]> 0, 1, sum) >= ncol(tmp.mat.srt)/2
  
  # Now pull out the null/low expressed genes
  my.filtered.matrix           <- tmp.mat.srt[my.keep,] # for i = 1; [1] 9061   36
  ##############################################################
  
  ##############################################################
  ## %%%%%%%%  ii. SVA to remove spurious variation  %%%%%%%%%%%
  
  # since we do not know if there were confound, test for them
  
  # build design matrix
  dataDesign = data.frame( row.names = colnames( my.filtered.matrix ), 
                           gp        = meta.data.srt$group          ) # use "group" to avoid assuming linearity of relationship
  
  # Set null and alternative models
  mod1    = model.matrix(~ gp , data = dataDesign)
  n.sv.be = num.sv(my.filtered.matrix,mod1,method="be") # for i = 1;  1
  
  # apply SVAseq algortihm
  my.svseq = svaseq(as.matrix(my.filtered.matrix), mod1, n.sv=n.sv.be, constant = 0.1)
  
  # remove RIN and SV, preserve age and sex
  my.clean <- removeBatchEffect(log2(my.filtered.matrix + 0.1), 
                                batch      = NULL, 
                                covariates = cbind(my.svseq$sv),
                                design     = mod1)
  
  # delog and round data for DEseq2 processing
  mph.mats.sva[[i]] <- round(2^my.clean-0.1)
  ##############################################################
  
  
  ##############################################################
  ## %%%%%%%%   iii. age/sex linear model, global    %%%%%%%%%%%
  
  # build design matrix
  dataDesign.tg = data.frame(row.names = colnames( mph.mats.sva[[i]] ), 
                             age       = meta.data.srt$age            , # age in months
                             sex       = meta.data.srt$sex            )
  
  # get matrix using age as a modeling covariate
  dds <- DESeqDataSetFromMatrix(countData = mph.mats.sva[[i]],
                                colData   = dataDesign.tg,
                                design    = ~ age + sex)
  
  # run DESeq normalizations and export results
  dds.deseq <- DESeq(dds)
  
  # plot dispersion
  pdf(paste0("./dispersion/",my.outprefix,"_dispersion_plot.pdf"))
  plotDispEsts(dds.deseq)
  dev.off()
  
  # get DESeq2 normalized expression value
  mph.mats.vst[[i]] <- getVarianceStabilizedData(dds.deseq)
  
  # color-code 
  my.colors <- rep("deeppink",nrow(meta.data.srt))
  my.colors[meta.data.srt$sex %in% "Male" ] <- "deepskyblue"
  
  # expression range
  pdf(paste0("./ExpRange/",my.outprefix,"_Normalized_counts_boxplot.pdf"))
  boxplot(mph.mats.vst[[i]],col=my.colors,cex=0.5,ylab="Log2 DESeq2 Normalized counts", las = 2)  
  dev.off()
  
  if (sum(rownames(mph.mats.vst[[i]]) %in% "Xist") > 0) {
    # plot Xist expression
    pdf(paste0("./Xist_QC/",my.outprefix,"_Normalized_counts_Xist_expression_barplot.pdf"))
    barplot(mph.mats.vst[[i]]["Xist" ,], ylab = "Normalized log2(counts) expression", las = 2, col = my.colors, main = "Xist" )
    dev.off()
  }
  
  # MDS analysis
  mds.result <- cmdscale(1-cor(mph.mats.vst[[i]],method="spearman"), k = 2, eig = FALSE, add = FALSE, x.ret = FALSE)
  x <- mds.result[, 1]
  y <- mds.result[, 2]
  
  pdf(paste0("./MDS/",my.outprefix,"_MDS_plot.pdf"))
  plot(x, y, 
       xlab = "MDS dimension 1", ylab = "MDS dimension 2",
       main="Multi-dimensional Scaling", 
       cex=3, col= my.colors, pch= 16,
       cex.lab = 1.5,
       cex.axis = 1.5)
  text(x,y, colnames(mph.mats.vst[[i]]), cex = 0.5)
  dev.off()
  
  
  # export results
  res.age   <- results(dds.deseq, name= "age")
  res.age   <- res.age[!is.na(res.age$padj),]
  
  ### get aging changes at FDR5
  genes.age  <- rownames(res.age)[res.age$padj < 0.05]
  my.num.age <- length(genes.age)
  
  if (my.num.age > 2) {
    # heatmap drawing - only if there is at least 2 gene
    pdf( paste0("./Heatmaps/",my.outprefix,"_AGING_Heatmap_FDR5_GENES.pdf"), onefile = F, height = 10, width = 10)
    my.heatmap.title <- paste0(names(mph.mats.vst)[i], " aging significant (FDR<5%), ", my.num.age, " genes")
    pheatmap::pheatmap(mph.mats.vst[[i]][genes.age,],
                       cluster_cols = F,
                       cluster_rows = T,
                       colorRampPalette(rev(c("#CC3333","#FF9999","#FFCCCC","white","#CCCCFF","#9999FF","#333399")))(50),
                       show_rownames = F, scale="row",
                       main = my.heatmap.title,
                       cellwidth = 10,
                       border    = NA,
                       cellheight = 1 )
    dev.off()
  }
  ##############################################################
  
  ##############################################################
  ## %%%%%%%%      iv. sex stratified analysis      %%%%%%%%%%%
  
  # get matrix using age as a modeling covariate in FEMALES
  dds.F <- DESeqDataSetFromMatrix(countData = mph.mats.sva[[i]][,meta.data.srt$sex %in% 'Female'],
                                  colData   = dataDesign.tg[meta.data.srt$sex %in% 'Female',],
                                  design    = ~ age)
  
  # run DESeq normalizations and export results
  dds.deseq.F <- DESeq(dds.F)
  res.age.F   <- results(dds.deseq.F, name= "age")
  colnames(res.age.F) <- paste(colnames(res.age.F),"F",sep = "_")
  
  # get matrix using age as a modeling covariate in MALES
  dds.M <- DESeqDataSetFromMatrix(countData = mph.mats.sva[[i]][,meta.data.srt$sex %in% 'Male'],
                                  colData   = dataDesign.tg[meta.data.srt$sex %in% 'Male',],
                                  design    = ~ age)
  
  # run DESeq normalizations and export results
  dds.deseq.M <- DESeq(dds.M)
  res.age.M   <- results(dds.deseq.M, name= "age")
  colnames(res.age.M) <- paste(colnames(res.age.M),"M",sep = "_")
  
  
  #%%% save sex-stratified results
  mph.mats.deseq[[i]]  <-  cbind(res.age.F,res.age.M)
  mph.mats.deseq[[i]]  <-  mph.mats.deseq[[i]] [!is.na( mph.mats.deseq[[i]] $padj_F),]
  mph.mats.deseq[[i]]  <-  mph.mats.deseq[[i]] [!is.na( mph.mats.deseq[[i]] $padj_M),]
  
  # test correlation
  my.spear.cor <- cor.test( mph.mats.deseq[[i]] $log2FoldChange_F, mph.mats.deseq[[i]] $log2FoldChange_M, method = 'spearman')
  
  #### divergently regulated genes
  my.F_notM <- bitAnd( mph.mats.deseq[[i]] $padj_F < 0.05,  mph.mats.deseq[[i]] $padj_M > 0.1) > 0
  my.M_notF <- bitAnd( mph.mats.deseq[[i]] $padj_M < 0.05,  mph.mats.deseq[[i]] $padj_F > 0.1) > 0
  
  pdf(paste0("./scatters/",my.outprefix,"_aging_male_vs_female_FC_scatterplot_divergent_FDR5.pdf"))
  smoothScatter( mph.mats.deseq[[i]] $log2FoldChange_F, mph.mats.deseq[[i]] $log2FoldChange_M,
                 xlim = c(-0.25,0.25), ylim = c(-0.25,0.25),
                 xlab = "log2(FC per m) in Females with aging",
                 ylab = "log2(FC per m) in Males with aging",
                 main = my.mph.type)
  abline(0,1, col = "grey", lty = "dashed")
  abline(h = 0, col = "red", lty = "dashed")
  abline(v = 0, col = "red", lty = "dashed")
  text(-0.26, 0.23, paste("Rho = ", signif(my.spear.cor$estimate,3)), pos = 4)
  text(-0.26, 0.21, paste("p = ",signif(my.spear.cor$p.value,2)), pos = 4)
  points( mph.mats.deseq[[i]] $log2FoldChange_F[my.F_notM], mph.mats.deseq[[i]] $log2FoldChange_M[my.F_notM], cex = 0.5, pch = 16, col = "orchid")
  points( mph.mats.deseq[[i]] $log2FoldChange_F[my.M_notF], mph.mats.deseq[[i]] $log2FoldChange_M[my.M_notF], cex = 0.5, pch = 16, col = "royalblue")
  legend("bottomleft",
         c(paste("M not F,", sum(my.M_notF)),paste("F not M,", sum(my.F_notM))),
         col = c("royalblue","orchid"), pch = 16, pt.cex = 0.5,bty = 'n')
  dev.off()
  
  # save sex-specific results
  F.spe.genes[[i]]         <-  mph.mats.deseq[[i]] [my.F_notM,]
  M.spe.genes[[i]]         <-  mph.mats.deseq[[i]] [my.M_notF,]
  
  # save comparison data
  comp.sex[i,]$Rho       <- my.spear.cor$estimate
  comp.sex[i,]$Pval      <- my.spear.cor$p.value
  comp.sex[i,]$F_only_N  <- sum(my.F_notM)
  comp.sex[i,]$M_only_N  <- sum(my.M_notF)
  comp.sex[i,]$Jaccard   <- jaccard_similarity(list("F" = rownames(mph.mats.deseq[[i]])[mph.mats.deseq[[i]] $padj_F < 0.05],
                                                    "M" = rownames(mph.mats.deseq[[i]])[mph.mats.deseq[[i]] $padj_M < 0.05]))
  
}

# save output
save(F.spe.genes   , 
     M.spe.genes   ,
     mph.mats.sva  ,
     mph.mats.vst  ,
     mph.mats.deseq,
     file = paste0(Sys.Date(),"_Zhang_MPH_DEG_results.RData"))

save(comp.sex,
     file = paste0(Sys.Date(),"_Zhang_MPH_SexCompAging_results.RData"))

mph.mats.deseq <- lapply(mph.mats.deseq,as.data.frame)
################################################################################################


################################################################################################
# 2. compare across niches

head(comp.sex)
#                                         Rho          Pval F_only_N M_only_N    Jaccard
# BAT_Cfd_Scd1_macrophages        -0.08003968  4.168683e-11       15        0 0.00000000
# BAT_Gpc6_Hspg2_macrophages      -0.01091351  3.555653e-01        5        1 0.00000000
# Colon_Colq_Gpm6b_macrophages     0.03141434  1.406293e-02        0        0        NaN
# Colon_Intestinal_macrophages     0.09574723  1.824027e-11        1        9 0.16666667
# Colon_Lyve1_Colec12_macrophages  0.06992156  6.981429e-07        0        3 0.00000000
# Duodenum_Intestinal_macrophages  0.28724922 6.075406e-111       10      121 0.03597122


#######
rho.data <- data.frame(row.names = rownames(comp.sex),
                       "Rho"     = comp.sex[,"Rho"])

p.heat <- Heatmap(t(rho.data), 
                  col = colorRamp2(c(-1,0, 1), c("darkblue", "white", "#CC3333"), transparency = 0, space = "LAB"),
                  border = T, rect_gp = gpar(col = "grey", lwd = 0.5) ,
                  cluster_rows = F,
                  cluster_columns = F,
                  # column_title = rownames(comp.sex),
                  width  = nrow(comp.sex)*unit(7, "mm"),
                  height = 1*unit(7, "mm") )

pdf(paste0(Sys.Date(),"_Rho_FvsM_aging_Mph.pdf"), width = 10, height = 5)
print(p.heat )
dev.off()

jac.data <- data.frame(row.names = rownames(comp.sex),
                       "Jaccard"     = comp.sex[,"Jaccard"])
p.heat.2 <- Heatmap(t(jac.data), 
                    col = colorRamp2(c(-1,0, 1), c("darkblue", "white", "#CC3333"), transparency = 0, space = "LAB"),
                    border = T, rect_gp = gpar(col = "grey", lwd = 0.5) ,
                    cluster_rows = F,
                    cluster_columns = F,
                    # column_title = rownames(comp.sex),
                    width  = nrow(comp.sex)*unit(7, "mm"),
                    height = 1*unit(7, "mm") )

pdf(paste0(Sys.Date(),"_Jaccard_FvsM_aging_Mph.pdf"), width = 10, height = 5)
print(p.heat.2 )
dev.off()



# get Hk3/Irf2
comp.gene           <- data.frame(matrix(0,length(mph.mats.deseq), 8))
rownames(comp.gene) <- names(mph.mats.deseq)
colnames(comp.gene) <- c("Irf2_log2FC_F","Irf2_FDR_F",
                         "Irf2_log2FC_M","Irf2_FDR_M",
                         "Hk3_log2FC_F" ,"Hk3_FDR_F",
                         "Hk3_log2FC_M" ,"Hk3_FDR_M")

for (i in 1: length(mph.mats.deseq)) {
  
  tmp.mat <- mph.mats.deseq[[i]]
  comp.gene$Irf2_log2FC_F [i] <- tmp.mat["Irf2", "log2FoldChange_F"  ]
  comp.gene$Irf2_FDR_F    [i] <- tmp.mat["Irf2", "padj_F"            ]
  comp.gene$Irf2_log2FC_M [i] <- tmp.mat["Irf2", "log2FoldChange_M"  ]
  comp.gene$Irf2_FDR_M    [i] <- tmp.mat["Irf2", "padj_M"            ]
  comp.gene$Hk3_log2FC_F  [i] <- tmp.mat["Hk3" , "log2FoldChange_F"  ]
  comp.gene$Hk3_FDR_F     [i] <- tmp.mat["Hk3" , "padj_F"            ]
  comp.gene$Hk3_log2FC_M  [i] <- tmp.mat["Hk3" , "log2FoldChange_M"  ]
  comp.gene$Hk3_FDR_M     [i] <- tmp.mat["Hk3" , "padj_M"            ]
  
}

write.table(comp.gene, file = paste0(Sys.Date(),"_Irf2_Hk3_data_across_mph.txt"), sep = "\t", quote = F)
################################################################################################

################################################################################################
# 3. compare with peritoneal macrophages

# get gene names
F.spe.genes.names <- lapply(F.spe.genes, rownames)

# read female specific aging genes in macrophage populations
perimac.F_aging.spe <- read.table("/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/RNAseq/DEseq2_analysis/DESeq2/2023-10-24_Peritoneal_Macrophages_AGING_Female.NOT.Male_FDR5_genes_statistics.txt")

# add to list
F.spe.genes.names$Peritoneal_Macrophages <- rownames(perimac.F_aging.spe)

# jaccard_similarity <- function(my.list) {
#   intersection = length(intersect(my.list[[1]], my.list[[2]]))
#   union = length(my.list[[1]]) + length( my.list[[2]]) - intersection
#   return (intersection/union)
# }


jaccard.mat <- matrix(0, nrow = length(F.spe.genes.names), ncol =  length(F.spe.genes.names))
rownames(jaccard.mat) <- names(F.spe.genes.names)
colnames(jaccard.mat) <- names(F.spe.genes.names)

for (i in 1:length(F.spe.genes.names)) {
  
  for (j in 1:length(F.spe.genes.names)) {
    
    jaccard.mat[i,j] <- jaccard_similarity(list(F.spe.genes.names[[i]],F.spe.genes.names[[j]]))
    
  }
  
}

jaccard.mat.2 <- jaccard.mat
jaccard.mat.2[jaccard.mat.2 == 1] <- NA

pdf(paste0(Sys.Date(),"_Jaccard_F_specific_Aging_across_Niches.pdf"), width = 10, height = 10)
Heatmap(jaccard.mat.2, 
        col = colorRamp2(c(0, 0.15), c("white", "darkred"), transparency = 0, space = "LAB"),
        border = T, rect_gp = gpar(col = "grey", lwd = 0.5) ,
        cluster_rows = F,
        cluster_columns = F,
        width  = nrow(jaccard.mat.2)*unit(5, "mm"),
        height = nrow(jaccard.mat.2)*unit(5, "mm") ) + ggtitle("Jaccard - Female specific aging")
dev.off()

################################################################################################

################################################################################################
# 4. save files 
load('2026-07-03_Zhang_MPH_DEG_results.RData')
mph.mats.deseq

options(java.parameters = "-Xmx16g" )
require(openxlsx)

write.xlsx(mph.mats.deseq, rowNames = T, file = paste0(Sys.Date(),"_PanSci_Tissue_Macrophages_Sex_Aging_Results.xlsx"))
################################################################################################

#######################
sink(file = paste(Sys.Date(),"Macrophage_niches_aging_sex_RNAseq_analysis_session_Info.txt", sep =""))
sessionInfo()
sink()

