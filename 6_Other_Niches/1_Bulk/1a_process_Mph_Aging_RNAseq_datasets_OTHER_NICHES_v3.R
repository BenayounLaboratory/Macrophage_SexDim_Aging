setwd('/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/0_Mph_Niches/Mouse/Bulk/DESeq2')
options(stringsAsFactors = FALSE)

# load libraries for analysis
library(DESeq2)
library(pheatmap)
library('bitops')
library('limma')
library(RColorBrewer)
library(fields)

options(java.parameters = "-Xmx16g" )
require(openxlsx)

library(ggvenn)

source('1b_process_mph_function_v2.R')

# 2026-06-23
# Analyze published macrophage data from other niches with aging in F and M
# run in R 3.6.3 for consistency with main manuscript

# 2026-06-26
# get the genes in the intersection for a figure

# 2026-07-10
# use bulk alveolar macrophage dataset identified as having female and male aging in Ella's paper

################################################################################################################
###### A. Read in and clean count matrices

#@@@@@@@@@@@@@@@@@@@@@@@    1. BMDM      @@@@@@@@@@@@@@@@@@@@
# read featurecounts table
my.bmdm.1 <- read.table('../Datasets/BMDM_Benayoun/2024-03-28_BMDM_NIA_aging_CLEAN_counts.txt', sep = "\t", header = T, skip = 1)
my.bmdm   <- my.bmdm.1[,-c(2:6)]

# clean up sample names
colnames(my.bmdm) <- gsub("_RNAseq_STAR_Aligned.sortedByCoord.out.bam", "", colnames(my.bmdm))
colnames(my.bmdm) <- gsub("NIA_", "", colnames(my.bmdm))

# check depth
colSums(my.bmdm[,-1])
# BMDM_YF01 BMDM_YF02 BMDM_YF03 BMDM_YF04 BMDM_YF05 BMDM_OF06 BMDM_OF07 BMDM_OF08 BMDM_OF09 BMDM_OF10 BMDM_YM01 BMDM_YM02 BMDM_YM03 BMDM_YM04 
# 5962258   5214052   4947325   3305777   4942171   3791622   2829915   1793474   3795457   5157390   6359821    829481      4098   1560681 
# BMDM_YM05 BMDM_OM06 BMDM_OM07 BMDM_OM08 BMDM_OM09 BMDM_OM10 
# 3987888   6045936   2591555         0   4927928  12120210 

colSums(my.bmdm[,-1]) <1e6
# BMDM_YF01 BMDM_YF02 BMDM_YF03 BMDM_YF04 BMDM_YF05 BMDM_OF06 BMDM_OF07 BMDM_OF08 BMDM_OF09 BMDM_OF10 BMDM_YM01 BMDM_YM02 BMDM_YM03 BMDM_YM04 BMDM_YM05 BMDM_OM06 BMDM_OM07 BMDM_OM08 
# FALSE     FALSE     FALSE     FALSE     FALSE     FALSE     FALSE     FALSE     FALSE     FALSE     FALSE      TRUE      TRUE     FALSE     FALSE     FALSE     FALSE      TRUE 
# BMDM_OM09 BMDM_OM10 
# FALSE     FALSE 

# remove samples with <1e6 attributed reads per sample
my.bmdm   <- my.bmdm[, !(colnames(my.bmdm) %in% c("BMDM_YM02","BMDM_YM03","BMDM_OM08")) ]

# remove genes without consistent expression
my.keep <- apply(my.bmdm[,-1]> 0, 1, sum) >= 7 # 7 male samples remaining after QC filter

# Now pull out the null/low expressed genes
bmdm.flt.mtx           <- my.bmdm[my.keep,-1] # 13422
rownames(bmdm.flt.mtx) <- my.bmdm[my.keep,1]

# run differential analysis
bmdm.res <- process_mph_aging(bmdm.flt.mtx  , 
                              my.age       =  c(rep(4,5),rep(20,5),rep(4,3),rep(20,4)), 
                              my.sex       =  c(rep("F",10),rep("M",7)),
                              my.niche     =  "BMDM")



#@@@@@@@@@@@@@@@@@@@@@@@    2. Microglia      @@@@@@@@@@@@@@@@@@@@
# read featurecounts table
my.mglia.1 <- read.table('../Datasets/Kang_Goodridge//2021-07-27_Microglia_Goodridge_counts.txt', sep = "\t", header = T, skip = 1)
my.mglia   <- my.mglia.1[,-c(2:6)]

# clean up sample names
colnames(my.mglia) <- gsub("_STAR_Aligned.sortedByCoord.out.bam", "", colnames(my.mglia))
colnames(my.mglia) <- gsub("Young_", "Y", colnames(my.mglia))
colnames(my.mglia) <- gsub("Old_", "O", colnames(my.mglia))
colnames(my.mglia) <- gsub("emale_", "", colnames(my.mglia))
colnames(my.mglia) <- gsub("ale_"  , "", colnames(my.mglia))

# check depth
colSums(my.mglia[,-1])
# Microglia_YF1 Microglia_YF2 Microglia_YF3 Microglia_YF4 Microglia_YF5 Microglia_YM1 Microglia_YM2 Microglia_YM3 Microglia_YM4 Microglia_YM5 
#      18729905      21120786      19251383      16505697      18896899      16145393      16280476      18184034      16578902      16885202 
# Microglia_OF1 Microglia_OF2 Microglia_OF3 Microglia_OF4 Microglia_OF5 Microglia_OM1 Microglia_OM2 Microglia_OM3 Microglia_OM4 Microglia_OM5 
#      16620861      16996685      15893055      15570063      15857885      15990839      18433573      16540646      19338010      19353540 

my.mglia <- my.mglia[,c("Geneid",
                        "Microglia_YF1", "Microglia_YF2", "Microglia_YF3","Microglia_YF4" ,"Microglia_YF5",
                        "Microglia_OF1", "Microglia_OF2", "Microglia_OF3","Microglia_OF4" ,"Microglia_OF5",
                        "Microglia_YM1", "Microglia_YM2", "Microglia_YM3", "Microglia_YM4", "Microglia_YM5",
                        "Microglia_OM1", "Microglia_OM2", "Microglia_OM3","Microglia_OM4" ,"Microglia_OM5")]

# remove genes without consistent expression
my.keep <- apply(my.mglia[,-1]> 0, 1, sum) >= 10

# Now pull out the null/low expressed genes
mglia.flt.mtx           <- my.mglia[my.keep,-1] # 16345
rownames(mglia.flt.mtx) <- my.mglia[my.keep,1]


# run differential analysis
mglia.res <- process_mph_aging(mglia.flt.mtx  , 
                               my.age       =  c(rep(4,5),rep(25,5),rep(4,5),rep(25,5)), 
                               my.sex       =  c(rep("F",10),rep("M",10)),
                               my.niche     =  "Microglia")


#@@@@@@@@@@@@@@@@@@@@@@@    3. Alveolar macrophages      @@@@@@@@@@@@@@@@@@@@
### not perfect due to likely bacthing (the males are metformin controls)
#### but same lab and chemistry, so best dataset for AM
# read featurecounts table
my.alvmph.1 <- read.table('../Datasets/GSE134397_AM/STAR/2026-07-08_GSE134397_Mouse_AM_aging_counts.txt', sep = "\t", header = T)
my.alvmph   <- my.alvmph.1[,-c(2:6)]

# clean up sample names
colnames(my.alvmph) <- gsub("_STAR.bam", "", colnames(my.alvmph))
colnames(my.alvmph) <- gsub("fixlabel_", "", colnames(my.alvmph))
colnames(my.alvmph) <- gsub("control_" , "", colnames(my.alvmph))
colnames(my.alvmph) <- gsub("AM_04m_Females" , "Alveolar_Mph_YF", colnames(my.alvmph))
colnames(my.alvmph) <- gsub("AM_18m_Females" , "Alveolar_Mph_OF", colnames(my.alvmph))
colnames(my.alvmph) <- gsub("AM_04m_Males"   , "Alveolar_Mph_YM", colnames(my.alvmph))
colnames(my.alvmph) <- gsub("AM_18m_Males"   , "Alveolar_Mph_OM", colnames(my.alvmph))

# check depth
colSums(my.alvmph[,-1])
# GSM3945726_Alveolar_Mph_YF GSM3945727_Alveolar_Mph_YF GSM3945728_Alveolar_Mph_YF GSM3945734_Alveolar_Mph_OF GSM3945735_Alveolar_Mph_OF GSM3945736_Alveolar_Mph_OF 
# 6660251                    7304928                    7155079                    7793824                    5228886                    5561682 
# GSM3945737_Alveolar_Mph_OF GSM3945738_Alveolar_Mph_OF GSM3945865_Alveolar_Mph_YM GSM3945867_Alveolar_Mph_YM GSM3945869_Alveolar_Mph_YM GSM3945871_Alveolar_Mph_YM 
# 12840967                    5996799                    8011881                   12747472                    6722038                    6610626 
# GSM3945883_Alveolar_Mph_OM GSM3945885_Alveolar_Mph_OM GSM3945887_Alveolar_Mph_OM GSM3945889_Alveolar_Mph_OM 
# 9477698                    8996121                   11435621                    7669503 


# remove genes without consistent expression
my.keep <- apply(my.alvmph[,-1]> 0, 1, sum) >= 8 # 8 males and 8 females

# Now pull out the null/low expressed genes
alvmph.flt.mtx           <- my.alvmph[my.keep,-1] # 13729
rownames(alvmph.flt.mtx) <- my.alvmph[my.keep,1]

# run differential analysis
alvmph.res <- process_mph_aging(alvmph.flt.mtx  , 
                                my.age       =  c(rep(4,3),rep(18,5),rep(4,4),rep(18,4)), 
                                my.sex       =  c(rep("F",8),rep("M",8)),
                                my.niche     =  "Alveolar_Macrophages")


#@@@@@@@@@@@@@@@@@@@@@@@    5. save files      @@@@@@@@@@@@@@@@@@@@
save(bmdm.res, mglia.res, alvmph.res, file = paste0(Sys.Date(),"_Aging_sex_difference_macrophages_DEseq2_results.RData"))

DE_sex_aging.res <- list("BMDMs"                 = data.frame(bmdm.res$FemaleMaleAging  )  ,
                         "Microglia"             = data.frame(mglia.res$FemaleMaleAging )  ,
                         "Alveolar_Macrophages"  = data.frame(alvmph.res$FemaleMaleAging)  )

write.xlsx(DE_sex_aging.res, rowNames = T, file = paste0(Sys.Date(),"_Tissue_Macrophages_Sex_Aging_Results.xlsx"))
################################################################################################


################################################################################################
# 2. compare with peritoneal macrophages

########################
# read female specific aging genes in macrophage populations
perimac.F_aging.spe <- read.table("/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/RNAseq/DEseq2_analysis/DESeq2/2023-10-24_Peritoneal_Macrophages_AGING_Female.NOT.Male_FDR5_genes_statistics.txt")
bmdm.F_aging.spe    <- read.table("2026-07-10_BMDM_AGING_Female.NOT.Male_FDR5_genes_statistics.txt")
mglia.F_aging.spe   <- read.table("2026-07-10_Microglia_AGING_Female.NOT.Male_FDR5_genes_statistics.txt")
alvmph.F_aging.spe  <- read.table("2026-07-10_Alveolar_Macrophages_AGING_Female.NOT.Male_FDR5_genes_statistics.txt")


### correlations
load("/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/RNAseq/DEseq2_analysis/DESeq2/2023-10-24_Peritoneal_Macrophages_RNA_seq_results.RData")

perimac.cor <- cor.test(my.mph1.RNAseq.process$FemaleMaleAging$log2FoldChange_F  , my.mph1.RNAseq.process$FemaleMaleAging$log2FoldChange_M  , method = "spearman")
bmdm.cor   <- cor.test(bmdm.res$FemaleMaleAging$log2FoldChange_F  , bmdm.res$FemaleMaleAging$log2FoldChange_M  , method = "spearman")
mglia.cor  <- cor.test(mglia.res$FemaleMaleAging$log2FoldChange_F , mglia.res$FemaleMaleAging$log2FoldChange_M , method = "spearman")
alvmph.cor <- cor.test(alvmph.res$FemaleMaleAging$log2FoldChange_F, alvmph.res$FemaleMaleAging$log2FoldChange_M, method = "spearman")

cor.data  <- data.frame( row.names = c("Peritoneal_Macrophages","BMDMs","Microglia","Alveolar_Macrophages"),
                         "SpearmanRho" = c(perimac.cor$estimate, bmdm.cor$estimate, mglia.cor$estimate, alvmph.cor$estimate),
                         "pvalue" = c(perimac.cor$p.value, bmdm.cor$p.value, mglia.cor$p.value, alvmph.cor$p.value))
cor.data
#                        SpearmanRho        pvalue
# Peritoneal_Macrophages   0.2876531 8.927018e-239
# BMDMs                    0.7081384  0.000000e+00
# Microglia                0.6079032  0.000000e+00
# Alveolar_Macrophages     0.2898584 5.031803e-212

pdf(paste0(Sys.Date(),"_barplot_spearman_FvsM_aging.pdf"), width = 5, height = 3.5)
par(oma=c(0.2,7,0.2,0.2))
barplot(rev(cor.data$SpearmanRho), names = rev(rownames(cor.data)), horiz = T, las = 1, xlim = c(0,1), xlab = "Spearman Rho F vs. M aging", col = "black")
box()
dev.off()


########################################################################################################################
# make Venn Diagrams

#$$$$$ 1. all female specific
fisher.test(matrix(c(6,228, 312,length(intersect(rownames(my.mph1.RNAseq.process$FemaleMaleAging),rownames(bmdm.res$FemaleMaleAging)))),2,2))
# p-value = 3.642e-06

fisher.test(matrix(c(62,172, 2196,length(intersect(rownames(my.mph1.RNAseq.process$FemaleMaleAging),rownames(mglia.res$FemaleMaleAging)))),2,2))
# p-value = 4.504e-05

fisher.test(matrix(c(3,231,236,length(intersect(rownames(my.mph1.RNAseq.process$FemaleMaleAging),rownames(alvmph.res$FemaleMaleAging)))),2,2))
# p-value = 0.4958


pdf(paste0(Sys.Date(),"_Macrophage_F_aging_specific_overlaps_with_Perimac.pdf"))
ggvenn(list("Perimac"      = rownames(perimac.F_aging.spe)  ,
            "BMDM"         = rownames(bmdm.F_aging.spe) ), 
       fill_color = c("deeppink4", "tomato"),
       stroke_size = 0.1, set_name_size = 4,
       auto_scale = T, show_stats = "c") 

ggvenn(list("Perimac"      = rownames(perimac.F_aging.spe)  ,
            "Microglia"    = rownames(mglia.F_aging.spe) ), 
       fill_color = c("deeppink4", "tomato"),
       stroke_size = 0.1, set_name_size = 4,
       auto_scale = T, show_stats = "c") 

ggvenn(list("Perimac"      = rownames(perimac.F_aging.spe)  ,
            "Alveolar"     = rownames(alvmph.F_aging.spe) ), 
       fill_color = c("deeppink4", "tomato"),
       stroke_size = 0.1, set_name_size = 4,
       auto_scale = T, show_stats = "c") 
dev.off()


#$$$$$ 2. female specific and consistent directionality


#### BMDM
fisher.test(matrix(c(2,147, 210,length(intersect(rownames(my.mph1.RNAseq.process$FemaleMaleAging),rownames(bmdm.res$FemaleMaleAging)))),2,2))
# p-value = 0.001142

fisher.test(matrix(c(1,84, 105,length(intersect(rownames(my.mph1.RNAseq.process$FemaleMaleAging),rownames(bmdm.res$FemaleMaleAging)))),2,2))
# p-value = 0.2587

### Microglia
fisher.test(matrix(c(14,135, 872,length(intersect(rownames(my.mph1.RNAseq.process$FemaleMaleAging),rownames(bmdm.res$FemaleMaleAging)))),2,2))
# p-value = 1.003e-06

fisher.test(matrix(c(6,79, 1366,length(intersect(rownames(my.mph1.RNAseq.process$FemaleMaleAging),rownames(mglia.res$FemaleMaleAging)))),2,2))
# p-value = 0.3756

### Alveolar
fisher.test(matrix(c(3,146, 152,length(intersect(rownames(my.mph1.RNAseq.process$FemaleMaleAging),rownames(bmdm.res$FemaleMaleAging)))),2,2))
# p-value = 0.06299

# no overlap



pdf(paste0(Sys.Date(),"_Macrophage_F_aging_specific_overlaps_with_Perimac_directional.pdf"))
ggvenn(list("Perimac"      = rownames(perimac.F_aging.spe[perimac.F_aging.spe$log2FoldChange_F>0,])  ,
            "BMDM"         = rownames(bmdm.F_aging.spe[bmdm.F_aging.spe$log2FoldChange_F>0,]) ), 
       fill_color = c("deeppink4", "tomato4"),
       stroke_size = 0.1, set_name_size = 4,
       auto_scale = T, show_stats = "c") 
ggvenn(list("Perimac"      = rownames(perimac.F_aging.spe[perimac.F_aging.spe$log2FoldChange_F<0,])  ,
            "BMDM"         = rownames(bmdm.F_aging.spe[bmdm.F_aging.spe$log2FoldChange_F<0,]) ), 
       fill_color = c("deeppink", "tomato"),
       stroke_size = 0.1, set_name_size = 4,
       auto_scale = T, show_stats = "c") 

ggvenn(list("Perimac"      = rownames(perimac.F_aging.spe[perimac.F_aging.spe$log2FoldChange_F>0,])  ,
            "Microglia"    = rownames(mglia.F_aging.spe[mglia.F_aging.spe$log2FoldChange_F>0,]) ), 
       fill_color = c("deeppink4", "tomato4"),
       stroke_size = 0.1, set_name_size = 4,
       auto_scale = T, show_stats = "c") 
ggvenn(list("Perimac"      = rownames(perimac.F_aging.spe[perimac.F_aging.spe$log2FoldChange_F<0,])  ,
            "Microglia"    = rownames(mglia.F_aging.spe[mglia.F_aging.spe$log2FoldChange_F<0,]) ), 
       fill_color = c("deeppink", "tomato"),
       stroke_size = 0.1, set_name_size = 4,
       auto_scale = T, show_stats = "c") 

ggvenn(list("Perimac"      = rownames(perimac.F_aging.spe[perimac.F_aging.spe$log2FoldChange_F>0,])  ,
            "Alveolar"     = rownames(alvmph.F_aging.spe[alvmph.F_aging.spe$log2FoldChange_F>0,]) ), 
       fill_color = c("deeppink4", "tomato4"),
       stroke_size = 0.1, set_name_size = 4,
       auto_scale = T, show_stats = "c") 
ggvenn(list("Perimac"      = rownames(perimac.F_aging.spe[perimac.F_aging.spe$log2FoldChange_F<0,])  ,
            "Alveolar"     = rownames(alvmph.F_aging.spe[alvmph.F_aging.spe$log2FoldChange_F<0,]) ), 
       fill_color = c("deeppink", "tomato"),
       stroke_size = 0.1, set_name_size = 4,
       auto_scale = T, show_stats = "c") 
dev.off()


# # get genes in intersection
perimac_bmdm <- sort(intersect(rownames(perimac.F_aging.spe),rownames(bmdm.F_aging.spe) ))


perimac_bmdm.int <- data.frame(row.names = perimac_bmdm,
                               "Perimac" = perimac.F_aging.spe[perimac_bmdm,"log2FoldChange_F"],
                               "BMDM"    = bmdm.F_aging.spe[perimac_bmdm,"log2FoldChange_F"])

perimac_bmdm.int[sign(perimac_bmdm.int$Perimac) * sign(perimac_bmdm.int$BMDM)>0,]
#            Perimac        BMDM
# Lgals3  0.02989743  0.01335574
# Syne1   0.05319011  0.02146231
# Trf    -0.01878470 -0.02895531


# ###
perimac_mglia <- sort(intersect(rownames(perimac.F_aging.spe),rownames(mglia.F_aging.spe) ))

perimac_mglia.int <- data.frame(row.names = perimac_mglia,
                               "Perimac"  = perimac.F_aging.spe[perimac_mglia,"log2FoldChange_F"],
                               "Microglia"= mglia.F_aging.spe[perimac_mglia,"log2FoldChange_F"])
perimac_mglia.int <- perimac_mglia.int[order(perimac_mglia.int$Perimac),]
perimac_mglia.int[sign(perimac_mglia.int$Perimac) * sign(perimac_mglia.int$Microglia)>0,]
#                   Perimac   Microglia
# Erc2          -0.14848074 -0.08672157
# Emb           -0.11000713 -0.10383113
# Ica1          -0.07034595 -0.08532651
# Dpy19l3       -0.04003761 -0.03306901
# Arhgap12      -0.02201404 -0.01151764
# Phactr2       -0.01181829 -0.02274572
# Scn1b          0.02181002  0.02158472
# Hpse           0.02456235  0.15081687
# Pml            0.02481424  0.03264775
# 6530402F18Rik  0.02627727  0.03406314
# Ntng2          0.03111143  0.06931147
# Gngt2          0.03127087  0.01648799
# Casp4          0.03532764  0.04476684
# Rasa4          0.04607577  0.01325915
# Mx2            0.05014605  0.04579833
# Dnaaf3         0.05621547  0.03454796
# Siglec1        0.07252212  0.05193830
# Il21r          0.08677892  0.01429166
# Pydc3          0.11352889  0.04048458
# Ifit3          0.11735974  0.10192060


# ###
perimac_alvmph <- sort(intersect(rownames(perimac.F_aging.spe),rownames(alvmph.F_aging.spe) ))

perimac_alvmph.int <- data.frame(row.names = perimac_alvmph,
                                "Perimac"  = perimac.F_aging.spe[perimac_alvmph,"log2FoldChange_F"],
                                "Alveolar"= alvmph.F_aging.spe[perimac_alvmph,"log2FoldChange_F"])
perimac_alvmph.int <- perimac_alvmph.int[order(perimac_alvmph.int$Perimac),]
perimac_alvmph.int[sign(perimac_alvmph.int$Perimac) * sign(perimac_alvmph.int$Alveolar)>0,]
#           Perimac   Alveolar
# Rras   0.02332097 0.05072159
# Il7    0.05723306 0.26113237
# Zfp697 0.08565963 0.17158570
################################################################################################

################################################################################################
# 3. compare with peritoneal macrophages

###### read results
perimac.cts    <- read.table('/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/RNAseq/DEseq2_analysis/DESeq2/2022-03-30_Peritoneal_Macrophages_DESeq2_model_with_AGE_SEX_log2_counts_matrix.txt')
perimac.stats  <- read.table('/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/RNAseq/DEseq2_analysis/DESeq2/2022-03-30_Peritoneal_Macrophages_AGING_Separated_Sex_Merged_Table_ALL_genes_statistics.txt')

bmdm.cts       <- read.table('2026-07-10_BMDM_DESeq2_model_with_AGE_SEX_log2_counts_matrix.txt')
mglia.cts      <- read.table('2026-07-10_Microglia_DESeq2_model_with_AGE_SEX_log2_counts_matrix.txt')
alvmph.cts     <- read.table('2026-07-10_Alveolar_Macrophages_DESeq2_model_with_AGE_SEX_log2_counts_matrix.txt')


get_sex_age_bplots <- function(my.gene, my.cts, my.sig.res, my.ylim = c(0,20), y.pval = 19, my.yf, my.of, my.ym, my.om, my.niche) {
  # extract data frame of expression
  my.gene.exp <- list("YF" = as.numeric(my.cts[my.gene,my.yf]  ) ,
                      "OF" = as.numeric(my.cts[my.gene,my.of]  ) ,
                      "YM" = as.numeric(my.cts[my.gene,my.ym] ) ,
                      "OM" = as.numeric(my.cts[my.gene,my.om]) )
  
  pdfname <- paste0(Sys.Date(),my.niche,"_",my.gene,"_Gene_Expression_boxplot_DEseq2.pdf")
  pdf(pdfname, height = 5, width = 3)
  boxplot(my.gene.exp,
          col = c("deeppink", "deeppink4","deepskyblue", "deepskyblue4"),
          ylab = "DESeq2 VST-normalized log2 counts",
          ylim = my.ylim, outline = F, main = my.gene,
          las = 1)
  beeswarm::beeswarm(my.gene.exp, add = T, pch = 16, cex = 0.75)
  text(1.5, y.pval, signif(my.sig.res[my.gene,]$padj_F,2))
  text(3.5, y.pval, signif(my.sig.res[my.gene,]$padj_M,2))
  dev.off()
  
}


# ### hexokinase 
get_sex_age_bplots("Hk3", perimac.cts, perimac.stats,  c(9, 12), 12 , 1:5, 6:10, 11:15, 16:20, "PeriMac")
get_sex_age_bplots("Hk3", bmdm.cts   , bmdm.res$FemaleMaleAging,  c(9, 11), 11 , 1:5, 6:10, 11:13, 14:16, "BMDM")
get_sex_age_bplots("Hk3", mglia.cts  , mglia.res$FemaleMaleAging,  c(10, 13), 13 , 1:5, 6:10, 11:15, 16:20, "Microglia")
get_sex_age_bplots("Hk3", alvmph.cts , alvmph.res$FemaleMaleAging,  c(7, 10), 10 , 1:3, 4:8, 9:12, 13:16, "Alveolar")

get_sex_age_bplots("Irf2", perimac.cts, perimac.stats,  c(10, 16), 15, 1:5, 6:10, 11:15, 16:20, "PeriMac")
get_sex_age_bplots("Irf2", bmdm.cts   , bmdm.res$FemaleMaleAging,  c(8, 10), 10 , 1:5, 6:10, 11:13, 14:16, "BMDM")
get_sex_age_bplots("Irf2", mglia.cts  , mglia.res$FemaleMaleAging,  c(10, 13), 13 , 1:5, 6:10, 11:15, 16:20, "Microglia")
get_sex_age_bplots("Irf2", alvmph.cts , alvmph.res$FemaleMaleAging,  c(8, 11), 11 , 1:3, 4:8, 9:12, 13:16, "Alveolar")
################################################################################################

################################################################################################
# 4. 4 way analysis
# library(ComplexHeatmap)

up.genes = list("Perimac"      = rownames(perimac.F_aging.spe[perimac.F_aging.spe$log2FoldChange_F>0,]),
                "BMDM"         = rownames(bmdm.F_aging.spe[bmdm.F_aging.spe$log2FoldChange_F>0,])      , 
                "Microglia"    = rownames(mglia.F_aging.spe[mglia.F_aging.spe$log2FoldChange_F>0,])    ,
                "Alveolar"     = rownames(alvmph.F_aging.spe[alvmph.F_aging.spe$log2FoldChange_F>0,])  )

dn.genes = list("Perimac"      = rownames(perimac.F_aging.spe[perimac.F_aging.spe$log2FoldChange_F<0,]),
                "BMDM"         = rownames(bmdm.F_aging.spe[bmdm.F_aging.spe$log2FoldChange_F<0,])      , 
                "Microglia"    = rownames(mglia.F_aging.spe[mglia.F_aging.spe$log2FoldChange_F<0,])    ,
                "Alveolar"     = rownames(alvmph.F_aging.spe[alvmph.F_aging.spe$log2FoldChange_F<0,])  )

pdf(paste0(Sys.Date(),"_Macrophage_F_aging_specific_4wayVenn_directional.pdf"))
ggvenn(up.genes,
       fill_color = c("deeppink4", "tomato4","darkred","magenta4"),
       set_name_size = 4,
       show_stats = "c") 

ggvenn(dn.genes,
       fill_color = c("deeppink", "tomato","red","magenta"),
       set_name_size = 4,
       show_stats = "c") 
dev.off()
################################################################################################


#######################
sink(file = paste(Sys.Date(),"Macrophage_niches_aging_sex_RNAseq_analysis_session_Info.txt", sep =""))
sessionInfo()
sink()

