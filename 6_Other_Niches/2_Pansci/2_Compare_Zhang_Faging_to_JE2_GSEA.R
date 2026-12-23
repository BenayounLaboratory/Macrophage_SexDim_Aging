setwd('/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/0_Mph_Niches/Mouse/scRNAseq/Datasets/Zhang2025')
options(stringsAsFactors = F)

# load libraries for analysis
library(DESeq2)
library(phenoTest)
library(scales)

# 2026-07-17
# Compare E2 J774.1 and female aging across macrophage niches

####################################################################################
# 0. Load E2 responsive genes in J7 cells
e2.sig <- read.table('/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/Intervention_Data/J774_E2/DESeq2/2025-11-24_J774A.1_E2_treatment_DESeq2_MM10_E2_FDR5_genes_statistics.txt')
e2.up  <- rownames(e2.sig)[e2.sig$log2FoldChange > 0]
e2.dwn <- rownames(e2.sig)[e2.sig$log2FoldChange < 0]
####################################################################################


################################################################################
# 1.  Run GSEA for each niche

######################## A. Load female all aging  ########################

load('2026-07-03_Zhang_MPH_DEG_results.RData')
mph.mats.deseq

# make gene lists
gene.lists.F <- vector(mode = "list", length = length(mph.mats.deseq))
names(gene.lists.F) <- names(mph.mats.deseq)

for (i in 1:length(mph.mats.deseq)) {
  tmp <- data.frame(mph.mats.deseq[[i]])
  gene.lists.F[[i]]         <- tmp$stat_F
  names(gene.lists.F[[i]])  <- rownames(tmp)
  gene.lists.F[[i]]         <- sort(gene.lists.F[[i]] , decreasing = TRUE)
  
}

######################## B. Prep gene Sets ########################
# load gene lists of E2 responsive genes
my.E2.gs <- list("E2_up"       = e2.up,
                 "E2_dwn"      = e2.dwn)

######################## D. Gene Set Enrichment Analysis ########################
# set seed to stabilize output
set.seed(123456789)

gsea.res.F <- vector(mode = "list", length = length(mph.mats.deseq))
names(gsea.res.F) <- names(mph.mats.deseq)


# run phenotest GSEA
for (i in 1:length(mph.mats.deseq)) {
  gsea.res.tmp          <- gsea( x =  gene.lists.F[[i]]  , gsets     =  my.E2.gs, mc.cores  =  1 , logScale  =  FALSE , B =  10000 , minGenes  =  5 , maxGenes  =  5000 )
  gsea.res.F[[i]]       <- data.frame(gsea.res.tmp$significance$summary)
  gsea.res.F[[i]]$Niche <- names(mph.mats.deseq)[i]
  
}


################################################################################



################################################################################
# 2.  Make bubble chart summary

theme_set(theme_bw())

############## Plot results
my.merged.mph <- do.call("rbind", gsea.res.F)
my.merged.mph$GeneSet <- unlist(lapply(strsplit(row.names(my.merged.mph),".", fixed = T),"[[",2))

# get merged datafame for ggplot
my.merged.mph$minusLog10FDR <- -log10(my.merged.mph$fdr + 1e-20)

my.max <-  2.5
my.min <- -2.5
my.values <- c(my.min,0.75*my.min,0.5*my.min,0.25*my.min,0,0.25*my.max,0.5*my.max,0.75*my.max,my.max)
my.scaled <- rescale(my.values, to = c(0, 1))
my.color.vector <- c("darkblue","dodgerblue4","dodgerblue3","dodgerblue1","white","lightcoral","brown1","firebrick2","firebrick4")


pdf(paste0(Sys.Date(),"_F_Aging_GSEA_acrossNiches_Zhang_J7_E2_GeneSets_CLEAN.pdf"),height = 4.5, width=9)
my.plot <- ggplot(my.merged.mph,aes(x=Niche,y=GeneSet,colour=nes,size=minusLog10FDR))+ theme(text = element_text(size=16))+ geom_point(shape = 16)
my.plot <- my.plot + ggtitle("GSEA (Female aging)") + labs(x = "F aging", y = "E2 GeneSet")
my.plot <- my.plot + scale_colour_gradientn(colours = my.color.vector,space = "Lab", na.value = "grey50", guide = "colourbar", values = my.scaled, limits = c(my.min,my.max))
my.plot <- my.plot + scale_size_area(limits = c(0,5)) + scale_x_discrete(guide = guide_axis(angle = 45)) 
print(my.plot)
dev.off() 
#######################

#######################
sink(file = paste(Sys.Date(),"_F_aging_GSEA_Tissue_Mph_E2_session_Info.txt", sep =""))
sessionInfo()
sink()


