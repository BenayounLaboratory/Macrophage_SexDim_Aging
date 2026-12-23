setwd('/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/Peritoneal_scRNAseq/Combined_Analysis/NEW/Downstream_Analyses/Muscat_DEseq2')
options(stringsAsFactors=FALSE)

library(ggplot2)          # 
library(scales)           # 
library(ComplexHeatmap)   #
library(circlize)         #
library(bitops)           #

library(metaRNASeq)       #
library(ggvenn)

theme_set(theme_bw())   

# 2025-08-27
# combine cohorts/datasets to analyze with muscat for main cell types
###############################################################################################
# 0. Load DESeq2 results

load("/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/Peritoneal_scRNAseq/Combined_Analysis/NEW/Downstream_Analyses/Muscat_DEseq2/2026-06-30_NIAv2_pseudobulk_AllData_MergedFM_DEseq2_objects.RData")
NIAv2.FM <- deseq.res.list.perit.FM; rm(deseq.res.list.perit.FM);

load("/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/Peritoneal_scRNAseq/Combined_Analysis/NEW/Downstream_Analyses/Muscat_DEseq2/2026-06-30_NIAv3_pseudobulk_AllData_MergedFM_DEseq2_objects.RData")
NIAv3.FM <- deseq.res.list.perit.FM; rm(deseq.res.list.perit.FM);

load("/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/Peritoneal_scRNAseq/Combined_Analysis/NEW/Downstream_Analyses/Muscat_DEseq2/2026-06-30_JAXv3_pseudobulk_AllData_MergedFM_DEseq2_objects.RData")
JAXv3.FM <- deseq.res.list.perit.FM; rm(deseq.res.list.perit.FM);
###############################################################################################


###############################################################################################
# 1. Prepare meta analysis

### get rownames
for (i in 1:length(NIAv2.FM)) {
  rownames(NIAv2.FM[[i]]    ) <- NIAv2.FM[[i]]$Row.names
  rownames(NIAv3.FM[[i]]    ) <- NIAv3.FM[[i]]$Row.names
  rownames(JAXv3.FM[[i]]    ) <- JAXv3.FM[[i]]$Row.names
}

# get genes expressed robustly across datasets/chemistry
my.common.genes        <- vector(mode = "list", length = length(NIAv2.FM))
names(my.common.genes) <- names(NIAv2.FM)

for (i in 1:length(NIAv2.FM)) {
  my.common.genes[[i]] <- intersect(intersect(NIAv2.FM[[i]]$Row.names,NIAv3.FM[[i]]$Row.names),JAXv3.FM[[i]]$Row.names)
}

lapply(my.common.genes,length)
# $B1a
# [1] 9426
# 
# $B1b
# [1] 4739
# 
# $B2
# [1] 915
# 
# $CD4T
# [1] 323
# 
# $LPM
# [1] 10540

# restrict results to genes robustly expressed/detected across datasets
for (i in 1:length(NIAv2.FM)) {
  NIAv2.FM[[i]]  <- NIAv2.FM[[i]][my.common.genes[[i]],]
  NIAv3.FM[[i]]  <- NIAv3.FM[[i]][my.common.genes[[i]],]
  JAXv3.FM[[i]]  <- JAXv3.FM[[i]][my.common.genes[[i]],]
}

my.studies      <- c("NIAv2", "NIAv3", "JAXv3")
###############################################################################################


###############################################################################################
# 2. Perform meta analysis

# prepare structures to receive meta-analysis results
F.metaRNA.res        <- vector(mode = "list", length = length(NIAv2.FM))
M.metaRNA.res        <- vector(mode = "list", length = length(NIAv2.FM))
names(F.metaRNA.res) <- names(NIAv2.FM)
names(M.metaRNA.res) <- names(NIAv2.FM)

for (i in 1:length(NIAv2.FM)) {
  
  ################ a. Females
  # We recommend to store both p-value and Fold Change results in lists in order to perform
  # meta-analysis and keep track of the potential conflicts (see section 5)
  F.rawpval <- list("pval.NIAv2" = NIAv2.FM[[i]]$pvalue_F        , "pval.NIAv3" = NIAv3.FM[[i]]$pvalue_F        , "pval.JAXv3" = JAXv3.FM[[i]]$pvalue_F)
  F.FC      <- list("FC.NIAv2"   = NIAv2.FM[[i]]$log2FoldChange_F, "FC.NIAv3"   = NIAv3.FM[[i]]$log2FoldChange_F, "FC.JAXv3"   = JAXv3.FM[[i]]$log2FoldChange_F)
  
  # Differentially expressed genes in each individual study can also be marked in a matrix DE:
  F.padj    <- list("padj.NIAv2" = NIAv2.FM[[i]]$padj_F        , "padj.NIAv3" = NIAv3.FM[[i]]$padj_F        , "padj.JAXv3" = JAXv3.FM[[i]]$padj_F)
  
  F.DE               <- data.frame(mapply(F.padj, FUN=function(x) ifelse(x <= 0.05, 1, 0)))
  colnames(F.DE)     <- paste("DE", my.studies, sep=".")
  rownames(F.DE)     <- rownames(NIAv2.FM[[i]])
  
  # plot p val distributions
  pdf(paste0(Sys.Date(), "_rawp_histogram_",names(NIAv2.FM)[i],"_F.pdf"), height = 5, width = 10)
  par(mfrow = c(1,3))
  hist(F.rawpval[[1]], breaks=100, col="grey", main= paste0(names(NIAv2.FM)[i], " - F- NIAv2"), xlab="Raw p-value")
  hist(F.rawpval[[2]], breaks=100, col="grey", main= paste0(names(NIAv2.FM)[i], " - F- NIAv3"), xlab="Raw p-value")
  hist(F.rawpval[[3]], breaks=100, col="grey", main= paste0(names(NIAv2.FM)[i], " - F- JAXv3"), xlab="Raw p-value")
  par(mfrow = c(1,1))
  dev.off()
  
  # perform p val combination
  F.invnormcomb <- invnorm(F.rawpval, nrep=c(4,10,12), BHth = 0.05)
  
  pdf(paste0(Sys.Date(), "_META_pvalue_histogram_",names(NIAv2.FM)[i],"_Faging.pdf"), height = 5, width = 5)
  hist(F.invnormcomb$rawpval, breaks=100, col="grey", main=paste0(names(NIAv2.FM)[i], " F - Inverse normal method"), xlab = "Raw p-values (meta-analysis)")
  dev.off()
  
  # We build a matrix signsFC gathering all signs of fold changes from individual studies.
  F.signsFC      <- mapply(F.FC, FUN=function(x) sign(x))
  F.sumsigns     <- apply(F.signsFC,1,sum)
  F.commonsgnFC  <- ifelse(abs(F.sumsigns)==dim(F.signsFC)[2], sign(F.sumsigns),0)
  
  F.metaRNA.res[[i]] <- cbind( F.DE,
                               "meta_sign"   = F.commonsgnFC,
                               "InvNorm_FDR" = F.invnormcomb$adjpval)
  
  
  ################ b. Males
  # We recommand to store both p-value and Fold Change results in lists in order to perform
  # meta-analysis and keep track of the potential conflicts (see section 5)
  M.rawpval <- list("pval.NIAv2" = NIAv2.FM[[i]]$pvalue_M        , "pval.NIAv3" = NIAv3.FM[[i]]$pvalue_M        , "pval.JAXv3" = JAXv3.FM[[i]]$pvalue_M)
  M.FC      <- list("FC.NIAv2"   = NIAv2.FM[[i]]$log2FoldChange_M, "FC.NIAv3"   = NIAv3.FM[[i]]$log2FoldChange_M, "FC.JAXv3"   = JAXv3.FM[[i]]$log2FoldChange_M)
  
  # Differentially expressed genes in each individual study can also be marked in a matrix DE:
  M.padj <- list("padj.NIAv2" = NIAv2.FM[[i]]$padj_M        , "padj.NIAv3" = NIAv3.FM[[i]]$padj_M        , "padj.JAXv3" = JAXv3.FM[[i]]$padj_M)
  
  M.DE           <- data.frame(mapply(M.padj, FUN=function(x) ifelse(x <= 0.05, 1, 0)))
  colnames(M.DE) <- paste("DE", my.studies, sep=".")
  rownames(M.DE) <- rownames(NIAv2.FM[[i]])
  
  
  pdf(paste0(Sys.Date(), "_rawp_histogram_",names(NIAv2.FM)[i],"_M.pdf"), height = 5, width = 10)
  par(mfrow = c(1,3))
  hist(M.rawpval[[1]], breaks=100, col="grey", main= paste0(names(NIAv2.FM)[i], " - M - NIAv2"), xlab="Raw p-value")
  hist(M.rawpval[[2]], breaks=100, col="grey", main= paste0(names(NIAv2.FM)[i], " - M - NIAv3"), xlab="Raw p-value")
  hist(M.rawpval[[3]], breaks=100, col="grey", main= paste0(names(NIAv2.FM)[i], " - M - JAXv3"), xlab="Raw p-value")
  par(mfrow = c(1,1))
  dev.off()
  
  M.invnormcomb <- invnorm(M.rawpval, nrep=c(4,10,12), BHth = 0.05)
  
  pdf(paste0(Sys.Date(), "_META_pvalue_histogram_",names(NIAv2.FM)[i],"_Maging.pdf"), height = 5, width = 5)
  hist(M.invnormcomb$rawpval, breaks=100, col="grey", main=paste0(names(NIAv2.FM)[i], " M - Inverse normal method"), xlab = "Raw p-values (meta-analysis)")
  dev.off()
  
  # We build a matrix signsFC gathering all signs of fold changes from individual studies.
  M.signsFC      <- mapply(M.FC, FUN=function(x) sign(x))
  M.sumsigns     <- apply(M.signsFC,1,sum)
  M.commonsgnFC  <- ifelse(abs(M.sumsigns)==dim(M.signsFC)[2], sign(M.sumsigns),0)
  
  M.metaRNA.res[[i]] <- cbind( M.DE,
                               "meta_sign"   = M.commonsgnFC,
                               "InvNorm_FDR" = M.invnormcomb$adjpval)
}

###############################################################################################


###############################################################################################
# 3. Filter meta analysis based on sign

# prepare structures to receive filtered meta-analysis results
F.metaRNA.res.flt        <- vector(mode = "list", length = length(F.metaRNA.res))
M.metaRNA.res.flt        <- vector(mode = "list", length = length(M.metaRNA.res))
names(F.metaRNA.res.flt) <- names(F.metaRNA.res)
names(M.metaRNA.res.flt) <- names(M.metaRNA.res)

# filter genes with significant FDR AND consistent directionality
for(i in 1:length(F.metaRNA.res)) {
  F.metaRNA.res.flt[[i]]  <- F.metaRNA.res[[i]] [ bitAnd(F.metaRNA.res[[i]]$meta_sign !=0, F.metaRNA.res[[i]]$InvNorm_FDR < 0.05)>0,   ] # for i = 1: 325
  M.metaRNA.res.flt[[i]]  <- M.metaRNA.res[[i]] [ bitAnd(M.metaRNA.res[[i]]$meta_sign !=0, M.metaRNA.res[[i]]$InvNorm_FDR < 0.05)>0,   ] # for i = 1: 266
}

lapply(F.metaRNA.res.flt,nrow)
# $B1a
# [1] 325
# 
# $B1b
# [1] 45
# 
# $B2
# [1] 27
# 
# $CD4T
# [1] 1
# 
# $LPM
# [1] 98

lapply(M.metaRNA.res.flt,nrow)
# $B1a
# [1] 266
# 
# $B1b
# [1] 23
# 
# $B2
# [1] 8
# 
# $CD4T
# [1] 0
# 
# $LPM
# [1] 154

### export to excel
options(java.parameters = "-Xmx16g" )
require(openxlsx)

F.metaRNA.res.flt.tmp  <- F.metaRNA.res.flt  
M.metaRNA.res.flt.tmp  <- M.metaRNA.res.flt  

names(F.metaRNA.res.flt.tmp) <- paste0("F_",names(F.metaRNA.res.flt) )
names(M.metaRNA.res.flt.tmp) <- paste0("M_",names(M.metaRNA.res.flt) )

write.xlsx(c(F.metaRNA.res.flt.tmp,M.metaRNA.res.flt.tmp), rowNames = TRUE, file = paste0(Sys.Date(),"_Peritoneal_Cells_PB_Aging_by_Sex_DESeq2_Results_METARNASEQ.xlsx"))
##############################################################################################

##############################################################################################
# 4. Analyze male/female aging overlap by Venn

#################################################
# function to extract DE gene list
get_sig_de <- function(my.meta.res) {
  # get significant with direction
  my.sig <-  list("up" = rownames(my.meta.res)[my.meta.res$meta_sign > 0],
                  "dn" = rownames(my.meta.res)[my.meta.res$meta_sign < 0])
  return(my.sig)
}
#################################################

#################################################
# Function for computing Jaccard Similarity
jaccard_similarity <- function(my.list) {
  intersection = length(intersect(my.list[[1]], my.list[[2]]))
  union = length(my.list[[1]]) + length( my.list[[2]]) - intersection
  return (intersection/union)
}
#################################################

####
my.res.table.j           <- data.frame(matrix(0,length(names(F.metaRNA.res.flt)),3))
colnames(my.res.table.j) <- c("Upregulated","Downregulated", "Overall")
rownames(my.res.table.j) <- names(F.metaRNA.res.flt)

# perform overlap analyses
for (celltype in names(F.metaRNA.res.flt)) {
  
  # get sig genes
  my.sig.up  <- list("F_up" = rownames(F.metaRNA.res.flt[[celltype]])[F.metaRNA.res.flt[[celltype]]$meta_sign > 0] , "M_up" = rownames(M.metaRNA.res.flt[[celltype]])[M.metaRNA.res.flt[[celltype]]$meta_sign > 0])
  my.sig.dn  <- list("F_dwn"= rownames(F.metaRNA.res.flt[[celltype]])[F.metaRNA.res.flt[[celltype]]$meta_sign < 0] , "M_dwn"= rownames(M.metaRNA.res.flt[[celltype]])[M.metaRNA.res.flt[[celltype]]$meta_sign < 0] )
  my.sig.all <- list("F"    = rownames(F.metaRNA.res.flt[[celltype]])                                              , "M"    = rownames(M.metaRNA.res.flt[[celltype]]) )
  
  # plot Venns by age
  pdf(paste0(Sys.Date(),"_",celltype,"_Aging_by_sex_Venn.pdf"))
  print(ggvenn(my.sig.up, 
               fill_color = c("deeppink", "deepskyblue"),
               # stroke_size = 0.1, 
               set_name_size = 8,
               text_size = 8,
               auto_scale = T, show_stats = "c")  + ggtitle (celltype))
  
  print(ggvenn(my.sig.dn, 
               fill_color = c("deeppink", "deepskyblue"),
               # stroke_size = 0.1, 
               set_name_size = 8,
               text_size = 8,
               auto_scale = T, show_stats = "c")  + ggtitle (celltype))
  dev.off()
  
  # extract jaccard
  my.res.table.j[celltype    ,"Upregulated"    ] <- jaccard_similarity(my.sig.up)
  my.res.table.j[celltype    ,"Downregulated"  ] <- jaccard_similarity(my.sig.dn)
  my.res.table.j[celltype    ,"Overall"        ] <- jaccard_similarity(my.sig.all) 
  
}

my.res.table.j
#      Upregulated Downregulated   Overall
# B1a    0.3062500     0.2183099 0.2819957
# B1b    0.5500000     0.1935484 0.3333333
# B2     0.1333333     0.1250000 0.1290323
# CD4T         NaN     0.0000000 0.0000000
# LPM    0.2142857     0.2037037 0.2115385

# remove CD4, since we do not have significant genes in males
my.res.table.j <- my.res.table.j[rownames(my.res.table.j) != "CD4T",]

pdf(paste0(Sys.Date(),"_","_Aging_by_sex_Jaccard.pdf"))
barplot(as.matrix(t(my.res.table.j[4:1,])), beside = T, horiz = T,
        col = c("firebrick2", "dodgerblue4","grey30"),
        xlab = "Jaccard Index for DEGs", las = 1,
        main = "Shared Aging DEGs between sexes",
        xlim = c(0,0.6))
abline(v = 0, col = "grey", lty = "dashed")
box()
dev.off()
################################################################################################

#######################
sink(file = paste(Sys.Date(),"_scRNAseq_peritoneal_MetaRNAseq_session_Info.txt", sep =""))
sessionInfo()
sink()


