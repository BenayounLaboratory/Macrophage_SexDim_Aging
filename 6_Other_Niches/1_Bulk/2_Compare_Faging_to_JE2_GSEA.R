setwd('/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/0_Mph_Niches/Mouse/Bulk/DESeq2')
options(stringsAsFactors = F)

# load libraries for analysis
library(DESeq2)
library(phenoTest)
library(scales)

# 2026-07-10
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
perimac.Faging <- read.table('/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/RNAseq/DEseq2_analysis/DESeq2/2022-03-30_Peritoneal_Macrophages_AGING_Female_ALL_genes_statistics.txt')

load('2026-07-10_Aging_sex_difference_macrophages_DEseq2_results.RData')
bmdm.Faging   <- data.frame(bmdm.res$Female_Aging)
mglia.Faging  <- data.frame(mglia.res$Female_Aging)
alvmph.Faging <- data.frame(alvmph.res$Female_Aging)

# get gene name
perimac.Faging$GeneName  <- rownames(perimac.Faging)
bmdm.Faging   $GeneName  <- rownames(bmdm.Faging   )
mglia.Faging  $GeneName  <- rownames(mglia.Faging  )
alvmph.Faging $GeneName  <- rownames(alvmph.Faging )


######################## B. Prepare GeneLists using DEseq2 t-statistic to rank genes ########################
perimac.geneList         <- perimac.Faging$stat
names(perimac.geneList)  <- perimac.Faging$GeneName
perimac.geneList         <- sort(perimac.geneList , decreasing = TRUE)

bmdm.geneList         <- bmdm.Faging$stat
names(bmdm.geneList)  <- bmdm.Faging$GeneName
bmdm.geneList         <- sort(bmdm.geneList , decreasing = TRUE)

mglia.geneList         <- mglia.Faging$stat
names(mglia.geneList)  <- mglia.Faging$GeneName
mglia.geneList         <- sort(mglia.geneList , decreasing = TRUE)

alvmph.geneList         <- alvmph.Faging$stat
names(alvmph.geneList)  <- alvmph.Faging$GeneName
alvmph.geneList         <- sort(alvmph.geneList , decreasing = TRUE)


######################## C. Prep gene Sets ########################
# load gene lists of E2 responsive genes
my.E2.gs <- list("E2_up"       = e2.up,
                 "E2_dwn"      = e2.dwn)


######################## D. Gene Set Enrichment Analysis ########################
# set seed to stabilize output
set.seed(123456789)

# run phenotest GSEA
gsea.res.perimac    <- gsea( x =  perimac.geneList  , gsets     =  my.E2.gs, mc.cores  =  1 , logScale  =  FALSE , B =  10000 , minGenes  =  5 , maxGenes  =  5000 )
gsea.res.bmdm       <- gsea( x =  bmdm.geneList     , gsets     =  my.E2.gs, mc.cores  =  1 , logScale  =  FALSE , B =  10000 , minGenes  =  5 , maxGenes  =  5000 )
gsea.res.mglia      <- gsea( x =  mglia.geneList    , gsets     =  my.E2.gs, mc.cores  =  1 , logScale  =  FALSE , B =  10000 , minGenes  =  5 , maxGenes  =  5000 )
gsea.res.alvmph     <- gsea( x =  alvmph.geneList   , gsets     =  my.E2.gs, mc.cores  =  1 , logScale  =  FALSE , B =  10000 , minGenes  =  5 , maxGenes  =  5000 )

my.summary.perimac <- data.frame(gsea.res.perimac$significance$summary)
my.summary.bmdm    <- data.frame(gsea.res.bmdm   $significance$summary)
my.summary.mglia   <- data.frame(gsea.res.mglia  $significance$summary)
my.summary.alvmph  <- data.frame(gsea.res.alvmph $significance$summary)

#         n        es       nes      pval.es  pval.nes       fdr
# E2_up  14 0.3312302 0.8445467 6.656988e-01 0.6647735 0.6647735
# E2_dwn 18 0.8406461 2.3651162 2.220446e-16 0.0000000 0.0000000
#         n         es       nes    pval.es   pval.nes        fdr
# E2_up  14  0.5711162  1.472136 0.06809523 0.06412025 0.06412025
# E2_dwn 18 -0.5743899 -1.740858 0.01003556 0.01081602 0.01081602
#         n         es        nes      pval.es     pval.nes          fdr
# E2_up  14 -0.3850468 -0.9882235 4.869756e-01 4.835211e-01 4.835211e-01
# E2_dwn 18  0.8159663  2.2057066 9.811552e-11 7.814999e-05 7.814999e-05
#         n        es       nes     pval.es     pval.nes         fdr
# E2_up  14 0.3335103 0.8176017 0.712684676 0.7158590418 0.715859042
# E2_dwn 18 0.6967477 1.8385094 0.001107325 0.0006422092 0.001284418
################################################################################



################################################################################
# 2.  Make bubble chart summary

theme_set(theme_bw())

############## Plot results
my.summary.perimac $Niche <- "Peritoneal"
my.summary.bmdm    $Niche <- "BMDM"
my.summary.mglia   $Niche <- "Microglia"
my.summary.alvmph  $Niche <- "Alveolar"

my.summary.perimac $GeneSet <- c("E2_up","E2_dwn")
my.summary.bmdm    $GeneSet <- c("E2_up","E2_dwn")
my.summary.mglia   $GeneSet <- c("E2_up","E2_dwn")
my.summary.alvmph  $GeneSet <- c("E2_up","E2_dwn")

# get merged datafame for ggplot
my.merged.mph <- rbind(my.summary.perimac ,
                       my.summary.bmdm    ,
                       my.summary.mglia   ,
                       my.summary.alvmph  )

# get merged datafame for ggplot
my.merged.mph$minusLog10FDR <- -log10(my.merged.mph$fdr + 1e-20)

my.max <-  2.5
my.min <- -2.5
my.values <- c(my.min,0.75*my.min,0.5*my.min,0.25*my.min,0,0.25*my.max,0.5*my.max,0.75*my.max,my.max)
my.scaled <- rescale(my.values, to = c(0, 1))
my.color.vector <- c("darkblue","dodgerblue4","dodgerblue3","dodgerblue1","white","lightcoral","brown1","firebrick2","firebrick4")

# to preserve the wanted order
my.merged.mph$Niche     <- factor(my.merged.mph$Niche , levels = c("Peritoneal","BMDM","Microglia","Alveolar"))
my.merged.mph$GeneSet   <- factor(my.merged.mph$GeneSet, levels = rev(unique(my.merged.mph$GeneSet)))

pdf(paste0(Sys.Date(),"_F_Aging_GSEA_acrossNiches_J7_E2_GeneSets_CLEAN.pdf"),height = 3, width=7)
my.plot <- ggplot(my.merged.mph,aes(x=Niche,y=GeneSet,colour=nes,size=minusLog10FDR))+ theme(text = element_text(size=16))+ geom_point(shape = 16)
my.plot <- my.plot + ggtitle("GSEA (Female aging)") + labs(x = "F aging", y = "E2 GeneSet")
my.plot <- my.plot + scale_colour_gradientn(colours = my.color.vector,space = "Lab", na.value = "grey50", guide = "colourbar", values = my.scaled, limits = c(my.min,my.max))
my.plot <- my.plot + scale_size_area(limits = c(0,20)) + scale_x_discrete(guide = guide_axis(angle = 45)) + scale_size(range = c(2,8))
print(my.plot)
dev.off()
#######################

#######################
sink(file = paste(Sys.Date(),"_F_aging_GSEA_Tissue_Mph_E2_session_Info.txt", sep =""))
sessionInfo()
sink()


