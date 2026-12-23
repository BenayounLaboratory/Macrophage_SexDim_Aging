setwd('/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/Peritoneal_scRNAseq/Combined_Analysis/NEW/Downstream_Analyses/Macrophage_Analysis/GSEA/Validation/Xchr')
options(stringsAsFactors = F)

library(DESeq2)
library(phenoTest)

# 2026-07-17
# analyze LPM pseudobulk

######################## A. Load cohort median sorted GeneLists ######################## 
# load DEseq2 results
load('../../2026-07-17_LPM_aging_geneLists_for_GSEA.RData')

ls()
# [1] "LPM.F.geneList"  "LPM.M.geneList"  "run_enrich"      "Sym.ENS.GO.ALL"  "Sym.m2.reactome" "Sym.m3.gtrd"     "Sym.mh.all"      "Sym.TFlink" 


######################## B. Prep X/y-link gene Sets ######################## 
# load gene lists
my.XCI.escape      <- read.table('/Volumes/BB_HQ_1/PATHWAY_ANNOT/X_inactivation_escape/2023-11-01_updated_known_mouse_XCI_genes.txt', sep = "\t", header = F)
my.mm10.genes      <- read.csv('/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/RNAseq/OmicsCircos/2019-06-12_HOMER_annotated_TSS_mm10.xls', sep = "\t", header = T)
my.x.genes         <- unique(my.mm10.genes$Gene.Name[my.mm10.genes$Chr == "chrX"])

my.mph.curated.gs <- list("XCI_escapees"     = unique(my.XCI.escape$V1),
                          "X_linked_genes"   = my.x.genes)

######################## C. Gene Set Enrichment Analysis ######################## 

# set seed to stabilize output
set.seed(123456789)

# run phenotest GSEA
######################################
gsea.data.F <- gsea( x         =  LPM.F.geneList , 
                     gsets     =  my.mph.curated.gs, 
                     mc.cores  =  2                 , 
                     logScale  =  FALSE             , 
                     B         =  10000              , 
                     minGenes  =  5                 , 
                     maxGenes  =  5000               )

my.summary.F <- data.frame(summary(gsea.data.F))
my.summary.F
#                   n         es      nes     pval.es   pval.nes        fdr
# XCI_escapees    250 -0.2858791 -1.37444 0.017301702 0.01187964 0.02375929
# X_linked_genes 1069 -0.2634749 -1.34844 0.007294519 0.01543352 0.01543352

# write results to file
my.outfile <- paste(Sys.Date(), "LPM_Xlinked_genelists_Female_GSEA_Analysis_table.txt", sep = "_")
write.table(my.summary.F, file = my.outfile, quote = F, sep = "\t")
############################################################################################


############################################################################################
# Make bubble chart summary
library(ggplot2) 
library(scales) 
theme_set(theme_bw())

############## Plot OVX
my.xlist <- cbind(rownames(my.summary.F),my.summary.F)
colnames(my.xlist)[1] <- "GeneSet"


# get merged datafame for ggplot
my.xlist$minusLog10FDR <- -log10(my.xlist$fdr)
my.xlist$condition <- rep("F_aging",nrow(my.xlist))

my.max <- 2.5
my.min <- -2
my.values <- c(my.min,0.75*my.min,0.5*my.min,0.25*my.min,0,0.25*my.max,0.5*my.max,0.75*my.max,my.max)
my.scaled <- rescale(my.values, to = c(0, 1))
my.color.vector <- c("darkblue","dodgerblue4","dodgerblue3","dodgerblue1","white","lightcoral","brown1","firebrick2","firebrick4")

# to preserve the wanted order
my.xlist$condition <- factor(my.xlist$condition, levels = unique(my.xlist$condition))
my.xlist$GeneSet   <- factor(my.xlist$GeneSet, levels = rev(unique(my.xlist$GeneSet)))

pdf(paste0(Sys.Date(),"F_Aging_LPMs_PB_GSEA_X_related_GeneSets.pdf"),height = 4, width=5)
my.plot <- ggplot(my.xlist,aes(x=condition,y=GeneSet,colour=nes,size=minusLog10FDR))+ theme_bw()+ geom_point(shape = 16)
my.plot <- ggplot(my.xlist,aes(x=condition,y=GeneSet,colour=nes,size=minusLog10FDR))+ theme(text = element_text(size=16))+ geom_point(shape = 16)
my.plot <- my.plot + ggtitle("GSEA") + labs(x = "F LPM aging", y = "X related GeneSet")
my.plot <- my.plot + scale_colour_gradientn(colours = my.color.vector,space = "Lab", na.value = "grey50", guide = "colourbar", values = my.scaled, limits = c(my.min,my.max))
my.plot <- my.plot + scale_size_area(limits = c(1,4))
print(my.plot)
dev.off()


############################################################################################


#######################
sink(file = paste(Sys.Date(),"_session_Info.txt", sep =""))
sessionInfo()
sink()



