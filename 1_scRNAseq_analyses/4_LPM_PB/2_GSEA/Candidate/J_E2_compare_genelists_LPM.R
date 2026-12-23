setwd('/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/Peritoneal_scRNAseq/Combined_Analysis/NEW/Downstream_Analyses/Macrophage_Analysis/GSEA/Validation/E2')
options(stringsAsFactors = F)

library(DESeq2)
library(phenoTest)

# 2026-07-17
# analyze LPM pseudobulk
# Compare E2 J774.1 and female aging

################################################################################
# 0. Load E2 responsive genes
e2.sig <- read.table('/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/Intervention_Data/J774_E2/DESeq2/2025-11-24_J774A.1_E2_treatment_DESeq2_MM10_E2_FDR5_genes_statistics.txt')
e2.up  <- rownames(e2.sig)[e2.sig$log2FoldChange > 0]
e2.dwn <- rownames(e2.sig)[e2.sig$log2FoldChange < 0]

################################################################################

################################################################################
# 1. Run Gene Set enrichment analysis

######################## A. Load cohort median sorted GeneLists ######################## 
# load DEseq2 results
load('../../2026-07-17_LPM_aging_geneLists_for_GSEA.RData')

ls()
# [1] "LPM.F.geneList"  "LPM.M.geneList"  "run_enrich"      "Sym.ENS.GO.ALL"  "Sym.m2.reactome" "Sym.m3.gtrd"     "Sym.mh.all"      "Sym.TFlink" 


######################## B. Prep gene Sets ########################
# load gene lists
my.E2.gs <- list("E2_up"       = e2.up,
                 "E2_dwn"      = e2.dwn)

######################## C. Gene Set Enrichment Analysis ########################
# set seed to stabilize output
set.seed(123456789)

# run phenotest GSEA
gsea.res.sex <- gsea( x         =  LPM.F.geneList ,
                      gsets     =  my.E2.gs,
                      mc.cores  =  1                 ,
                      logScale  =  FALSE             ,
                      B         =  10000              ,
                      minGenes  =  5                 ,
                      maxGenes  =  5000               )
my.summary <- data.frame(summary(gsea.res.sex))
gsea.res.sex$significance$summary
#         n        es      nes      pval.es     pval.nes          fdr
# E2_up  14 0.4678922 1.045682 0.4208302614 0.4134356069 0.4134356069
# E2_dwn 18 0.7869419 1.983368 0.0008424304 0.0004416285 0.0008832569
################################################################################

################################################################################
# 2. Make bubble chart summary
library(ggplot2) 
library(scales) 
theme_set(theme_bw())

############## Plot E2
gsea.summary <- data.frame(gsea.res.sex$significance$summary)
my.e2 <- cbind(rownames(gsea.summary),gsea.summary)
colnames(my.e2)[1] <- "GeneSet"

# get merged datafame for ggplot
my.e2$minusLog10FDR <- -log10(my.e2$fdr + 1e-30)
my.e2$condition <- rep("F_aging",nrow(my.e2))

my.max <- 2.5
my.min <- -2
my.values <- c(my.min,0.75*my.min,0.5*my.min,0.25*my.min,0,0.25*my.max,0.5*my.max,0.75*my.max,my.max)
my.scaled <- rescale(my.values, to = c(0, 1))
my.color.vector <- c("darkblue","dodgerblue4","dodgerblue3","dodgerblue1","white","lightcoral","brown1","firebrick2","firebrick4")

# to preserve the wanted order
my.e2$condition <- factor(my.e2$condition, levels = unique(my.e2$condition))
my.e2$GeneSet   <- factor(my.e2$GeneSet, levels = rev(unique(my.e2$GeneSet)))

pdf(paste0(Sys.Date(),"F_Aging_GSEA_E2sup_GeneSets_LPMs.pdf"),height = 3.5, width=4.5)
my.plot <- ggplot(my.e2,aes(x=condition,y=GeneSet,colour=nes,size=minusLog10FDR))+ theme_bw()+ geom_point(shape = 16)
my.plot <- ggplot(my.e2,aes(x=condition,y=GeneSet,colour=nes,size=minusLog10FDR))+ theme(text = element_text(size=16))+ geom_point(shape = 16)
my.plot <- my.plot + ggtitle("GSEA") + labs(x = "F aging", y = "E2 responsive GeneSet")
my.plot <- my.plot + scale_colour_gradientn(colours = my.color.vector,space = "Lab", na.value = "grey50", guide = "colourbar", values = my.scaled, limits = c(my.min,my.max))
my.plot <- my.plot + scale_size_area(limits = c(0,30)) + scale_x_discrete(guide = guide_axis(angle = 45)) + scale_size(range = c(2,8))
print(my.plot)
dev.off()
############################################################################################

#######################
sink(file = paste(Sys.Date(),"_F_aging_LPM_E2_supp_session_Info.txt", sep =""))
sessionInfo()
sink()


