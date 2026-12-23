setwd('/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/Peritoneal_scRNAseq/Combined_Analysis/NEW/Downstream_Analyses/Macrophage_Analysis/Bulk_PB_comp')
options(stringsAsFactors = F)

library("readxl")
library("ggvenn")

library(phenoTest)
library(ggplot2)
library(scales)
theme_set(theme_bw())

# 2026-07-10
# compare PM bulk and LPM pseudobulk

#########################################################################################################
#### 0. Load DESeq2 analyses

##### A. bulk perimac
bulk.cts       <- read.table('/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/RNAseq/DEseq2_analysis/DEseq2/2022-03-30_Peritoneal_Macrophages_DESeq2_model_with_AGE_SEX_log2_counts_matrix.txt', sep = "\t", header = T)
bulk.fem.aging <- read.table('/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/RNAseq/DEseq2_analysis/DESeq2/2022-03-30_Peritoneal_Macrophages_AGING_Female_ALL_genes_statistics.txt')
bulk.fm.de     <- read.table('/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/RNAseq/DEseq2_analysis/DEseq2/2023-10-24_Peritoneal_Macrophages_AGING_Separated_Sex_Merged_Table_ALL_genes_statistics.txt', sep = "\t", header = T)
bulk.fem.spe   <- read.table('/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/RNAseq/DEseq2_analysis/DEseq2/2022-03-30_Peritoneal_Macrophages_AGING_Female.NOT.Male_FDR5_genes_statistics.txt', sep = "\t", header = T)
bulk.mal.spe   <- read.table('/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/RNAseq/DEseq2_analysis/DEseq2/2022-03-30_Peritoneal_Macrophages_AGING_Male.NOT.Female_FDR5_genes_statistics.txt', sep = "\t", header = T)

# clean up reading into R
colnames(bulk.fem.spe) <- c("Gene",colnames(bulk.fem.spe)[-12])
colnames(bulk.mal.spe) <- c("Gene",colnames(bulk.mal.spe)[-12])
rownames(bulk.fem.spe) <- bulk.fem.spe$Gene
rownames(bulk.mal.spe) <- bulk.mal.spe$Gene

bulk.fem.spe.up  <- rownames(bulk.fem.spe)[bulk.fem.spe$log2FoldChange_F > 0]
bulk.fem.spe.dwn <- rownames(bulk.fem.spe)[bulk.fem.spe$log2FoldChange_F < 0]
bulk.mal.spe.up  <- rownames(bulk.mal.spe)[bulk.mal.spe$log2FoldChange_M > 0]
bulk.mal.spe.dwn <- rownames(bulk.mal.spe)[bulk.mal.spe$log2FoldChange_M < 0]


##### B. pseudobulk LPM
lpm.meta.F <- read_xlsx("/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/Peritoneal_scRNAseq/Combined_Analysis/NEW/Downstream_Analyses/Muscat_DEseq2/2026-06-30_Peritoneal_Cells_PB_Aging_by_Sex_DESeq2_Results_METARNASEQ.xlsx", sheet = "F_LPM")
lpm.meta.M <- read_xlsx("/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/Peritoneal_scRNAseq/Combined_Analysis/NEW/Downstream_Analyses/Muscat_DEseq2/2026-06-30_Peritoneal_Cells_PB_Aging_by_Sex_DESeq2_Results_METARNASEQ.xlsx", sheet = "M_LPM")

pb.fem.spe  <- lpm.meta.F[lpm.meta.F$...1 %in% setdiff(lpm.meta.F$...1, lpm.meta.M$...1),] # 54
pb.mal.spe  <- lpm.meta.M[lpm.meta.M$...1 %in% setdiff(lpm.meta.M$...1, lpm.meta.F$...1),] # 110

pb.fem.spe.up  <- pb.fem.spe$...1[pb.fem.spe$meta_sign > 0]
pb.fem.spe.dwn <- pb.fem.spe$...1[pb.fem.spe$meta_sign < 0]
pb.mal.spe.up  <- pb.mal.spe$...1[pb.mal.spe$meta_sign > 0]
pb.mal.spe.dwn <- pb.mal.spe$...1[pb.mal.spe$meta_sign < 0]
#########################################################################################################


#########################################################################################################
#### 1. overlap analysis

# load results to get LPM background list for fisher
load("/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/Peritoneal_scRNAseq/Combined_Analysis/NEW/Downstream_Analyses/Muscat_DEseq2/2026-06-30_NIAv3_pseudobulk_AllData_MergedFM_DEseq2_objects.RData")
NIAv3.res <- deseq.res.list.perit.FM$LPM; rm(deseq.res.list.perit.FM)
load("/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/Peritoneal_scRNAseq/Combined_Analysis/NEW/Downstream_Analyses/Muscat_DEseq2/2026-06-30_NIAv2_pseudobulk_AllData_MergedFM_DEseq2_objects.RData")
NIAv2.res <- deseq.res.list.perit.FM$LPM; rm(deseq.res.list.perit.FM)
load("/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/Peritoneal_scRNAseq/Combined_Analysis/NEW/Downstream_Analyses/Muscat_DEseq2/2026-06-30_JAXv3_pseudobulk_AllData_MergedFM_DEseq2_objects.RData")
JAXv3.res <- deseq.res.list.perit.FM$LPM; rm(deseq.res.list.perit.FM)

# only genes with DEseq2 results across all 3 datasets could be significant and should be in background
my.lpm.bkgd <- intersect(intersect(NIAv3.res$Row.names,NIAv2.res$Row.names),JAXv3.res$Row.names) # 10540

# get comparison lists for female specific genes
f.spe.up <- list("PM_F_up" = bulk.fem.spe.up, "LPM_F_up" = pb.fem.spe.up)
intersect(f.spe.up$PM_F_up, f.spe.up$LPM_F_up)
# [1] "F7"     "Gng11"  "Gngt2"  "Hpse"   "Lgals3" "Lipn"   "Rfx2"   "Tfec"   "Vsig4"

test.up <- fisher.test(matrix(c(9,140,31,length(intersect(rownames(bulk.cts),my.lpm.bkgd)) -9 -140 -31),2,2))
test.up
# p-value = 6.312e-09

f.spe.dn <- list("PM_F_down" = bulk.fem.spe.dwn, "LPM_F_down" = pb.fem.spe.dwn)
intersect(f.spe.dn$PM_F_down, f.spe.dn$LPM_F_down)
# "1700017B05Rik" "Erc2"          "Trf"           "Xlr"    

test.dn <- fisher.test(matrix(c(4,81,10,length(intersect(rownames(bulk.cts),my.lpm.bkgd)) -4 -81 -10),2,2))
test.dn
# p-value = 4.966e-06

## plot Venn
pdf(paste0(Sys.Date(),"_Female_specific_Aging_Venn_PM_LPM.pdf"))
ggvenn(f.spe.up, 
       fill_color = c("deeppink4", "magenta4"),
       # stroke_size = 0.1, 
       set_name_size = 8,
       text_size = 8,
       auto_scale = T, show_stats = "c") 

ggvenn(f.spe.dn, 
       fill_color = c("deeppink", "magenta"),
       # stroke_size = 0.1, 
       set_name_size = 8,
       text_size = 8,
       auto_scale = T, show_stats = "c") 
dev.off()
#########################################################################################################

########################################################################################################
### 2. GSEA analysis

######################## A. Prepare GeneLists using DEseq2 t-statistic to rank genes ########################
res.fem           <- data.frame(bulk.fem.aging)
res.fem$GeneName  <- rownames(bulk.fem.aging )

res.fem.geneList         <- res.fem$stat
names(res.fem.geneList)  <- res.fem$GeneName
res.fem.geneList         <- sort(res.fem.geneList , decreasing = TRUE)

######################## B. Prep gene Sets ########################
# load gene lists
my.LPM.gs <- list("LPM_Fspe_up"       = pb.fem.spe.up,
                  "LPM_Fspe_down"     = pb.fem.spe.dwn)

######################## C. Gene Set Enrichment Analysis ########################
# set seed to stabilize output
set.seed(1234567890)

# run phenotest GSEA
gsea.res.sex <- gsea( x         =  res.fem.geneList ,
                      gsets     =  my.LPM.gs,
                      mc.cores  =  1                 ,
                      logScale  =  FALSE             ,
                      B         =  10000              ,
                      minGenes  =  5                 ,
                      maxGenes  =  5000               )
my.summary <- data.frame(summary(gsea.res.sex))
gsea.res.sex$significance$summary
#                n         es       nes      pval.es     pval.nes          fdr
# LPM_Fspe_up   40  0.8068284  2.711533 0.000000e+00 0.000000e+00 0.000000e+00
# LPM_Fspe_down 14 -0.8810951 -2.298541 1.190592e-08 5.496381e-11 5.496381e-11


######################## D.  Make bubble chart summary

gsea.summary <- data.frame(gsea.res.sex$significance$summary)
my.lpm <- cbind(rownames(gsea.summary),gsea.summary)
colnames(my.lpm)[1] <- "GeneSet"


# get merged datafame for ggplot
my.lpm$minusLog10FDR <- -log10(my.lpm$fdr + 1e-30)
my.lpm$condition <- rep("F_aging",nrow(my.lpm))

my.max <- 3
my.min <- -3
my.values <- c(my.min,0.75*my.min,0.5*my.min,0.25*my.min,0,0.25*my.max,0.5*my.max,0.75*my.max,my.max)
my.scaled <- rescale(my.values, to = c(0, 1))
my.color.vector <- c("darkblue","dodgerblue4","dodgerblue3","dodgerblue1","white","lightcoral","brown1","firebrick2","firebrick4")

# to preserve the wanted order
my.lpm$condition <- factor(my.lpm$condition, levels = unique(my.lpm$condition))
my.lpm$GeneSet   <- factor(my.lpm$GeneSet, levels = rev(unique(my.lpm$GeneSet)))

pdf(paste0(Sys.Date(),"F_Aging_GSEA_LPM_FEMALE_GeneSets.pdf"),height = 2.5, width=4.5)
my.plot <- ggplot(my.lpm,aes(x=condition,y=GeneSet,colour=nes,size=minusLog10FDR))+ theme_bw()+ geom_point(shape = 16)
my.plot <- ggplot(my.lpm,aes(x=condition,y=GeneSet,colour=nes,size=minusLog10FDR))+ theme(text = element_text(size=16))+ geom_point(shape = 16)
my.plot <- my.plot + ggtitle("GSEA") + labs(x = "F aging", y = "LPM GeneSet")
my.plot <- my.plot + scale_colour_gradientn(colours = my.color.vector,space = "Lab", na.value = "grey50", guide = "colourbar", values = my.scaled, limits = c(my.min,my.max))
my.plot <- my.plot + scale_size_area(limits = c(1,30))
print(my.plot)
dev.off()
#########################################################################################################

#######################
sink(file = paste0(Sys.Date(),"_Compare_PM_Bulk_LPM_PB.txt"))
sessionInfo()
sink()


