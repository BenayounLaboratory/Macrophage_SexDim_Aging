setwd('/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/0_Mph_Niches/Mouse/Counts/Zhang2025')
options(stringsAsFactors = F)

library('Seurat')
library(zellkonverter)
library(SingleCellExperiment)

library('muscat')

# 2026-07-01
# Parse/annotate Zhang 2025 Pansci myeloid cell data for tissue macrophages with male/female aging data
# must be done in R 4.x to use zellconverter
# will move back to R 3.6 for the DEseq2 part to match the rest of the paper

# 2026-07-03
# need both a filter on total cells and per non zero sample cells

################################################################################################################################################################
#### 1. read data and metadata, create new Seurat object
#### https://github.com/mojaveazure/seurat-disk/issues/109

# read into SCE object
myel.sce   <- readH5AD("GSE247719_PanSci_Myeloid_cell_adata.h5ad", X_name = 'counts')
myel.sce
# class: SingleCellExperiment 
# dim: 55416 1375734 
# metadata(0):
#   assays(2): counts raw_counts
# rownames(55416): ENSMUSG00000102693.2 ENSMUSG00000064842.3 ... ENSMUSG00000095019.2 ENSMUSG00000095041.8
# rowData names(3): gene_id gene_type gene_name
# colnames(1375734): 20230714_EXP121_001_AACTTAATAC_Plate_1_AGAGAAGGTT_GCTCAGCCGG 20230714_EXP121_001_AACTTAATAC_Plate_1_CATTCGACGG_TTCAATATAA ...
# 20230626_EXP119_384_TTGGAATTCC_Plate_4_GGTAACCATC_GTTGGTTGCA 20230626_EXP119_384_TTGGTTCTCA_Plate_3_ACGACTGGAC_TTGCAGGTTA
# colData names(16): Genotype Age_group ... Sex sample
# reducedDimNames(0):
#   mainExpName: NULL
# altExpNames(0):
rownames(myel.sce) <- rowData(myel.sce)$gene_name

Zhang.myel <- CreateSeuratObject(counts = counts(myel.sce), meta.data = colData(myel.sce))
Zhang.myel <- AddMetaData(object = Zhang.myel, metadata = as.data.frame(colData(myel.sce)))
Zhang.myel
# An object of class Seurat 
# 55416 features across 1375734 samples within 1 assay 
# Active assay: RNA (55416 features, 0 variable features)
# 2 layers present: counts, data

# Keep only WT mice
Zhang.myel <- subset(Zhang.myel, subset = Genotype %in% "WT")
Zhang.myel
# An object of class Seurat 
# 55416 features across 980470 samples within 1 assay 
# Active assay: RNA (55416 features, 0 variable features)
# 2 layers present: counts, data

table(Zhang.myel$Immune_subtype)
# Basophils              Cfd+ Scd1+ macrophages         Chil3+ alveolar macrophages         Col14a1+ Itga8+ macrophages 
# 4375                               21205                              132772                               24922 
# Colq+ Gpm6b+ macrophages                       Erythroblasts           Fcgr4+ Itgad+ macrophages            Gpc6+ Hspg2+ macrophages 
# 12663                                1226                                1763                               17644 
# Inflammatory monocytes              Intestinal macrophages                       Kupffer cells         Lyve1+ Colec12+ macrophages 
# 42352                              150468                               60235                              200874 
# Mast cells                      Megakaryocytes           Migratory dendritic cells           Mmp12+ Mmp19+ macrophages 
# 5343                                1448                               23201                                9431 
# Muscle-resident macrophages                         Neutrophils                Patrolling monocytes           Proliferating macrophages 
# 12275                               29771                              102626                                9823 
# Retnla+ Cd226+ macrophages Type-1 conventional dendritic cells Type-2 conventional dendritic cells 
# 30391                               40107                               45555 

my.cell.types <- as.character(unique(Zhang.myel$Immune_subtype))
my.mph.types <- c("Kupffer cells",my.cell.types[grep("macrophage",my.cell.types)])


# Keep macrophages only
Zhang.mph <- subset(Zhang.myel, subset = Immune_subtype %in% my.mph.types  )
Zhang.mph
# An object of class Seurat 
# 55416 features across 684466 samples within 1 assay 
# Active assay: RNA (55416 features, 0 variable features)
# 2 layers present: counts, data

save(Zhang.mph, file = paste0(Sys.Date(),"_Zhang_MPH_Seurat.RData"))


# Parse/Add metadata
Zhang.mph$Age_m           <- as.numeric(unlist(lapply(strsplit(as.character(Zhang.mph$Age_group),"_"),"[[",1)))
Zhang.mph$AnimalID        <- paste0(Zhang.mph$Sex,"_", Zhang.mph$Age_m,"_",Zhang.mph$ID)
Zhang.mph$Library         <- paste0(Zhang.mph$AnimalID,"_",Zhang.mph$Organ_name)
Zhang.mph$Organ_MphType   <- gsub("+","",paste0(Zhang.mph$Organ_name,"_",gsub(" ","_",Zhang.mph$Immune_subtype)))
Zhang.mph$Group           <- paste0(Zhang.mph$Sex,"_", Zhang.mph$Age_m)
### check distribution
# View(Zhang.mph@meta.data)
table(Zhang.mph$AnimalID,Zhang.mph$Organ_name)
table(Zhang.mph$Organ_MphType,Zhang.mph$AnimalID)
table(Zhang.mph$Organ_MphType,Zhang.mph$Group)
#                                      Female_12 Female_16 Female_23 Female_3 Female_6 Male_12 Male_16 Male_23 Male_3 Male_6
# BAT_Cfd+_Scd1+_macrophages                 999       574       535      366      790    1500     810     684    233    759
# BAT_Chil3+_alveolar_macrophages              1         0         0        2        1       1       0       8      0      2
# BAT_Col14a1+_Itga8+_macrophages             35        20        56        9       59      52      20     214      3     96
# BAT_Colq+_Gpm6b+_macrophages                 9        48         4        0        2       1       0      23      0      0
# BAT_Fcgr4+_Itgad+_macrophages                5        33         2        0        0       0       0       2      0      1
# BAT_Gpc6+_Hspg2+_macrophages               560       483       345      186      477     554     153     957    105    761

table(Zhang.mph$Organ_MphType)
##### not all animals contributed to all libraries => will have to filter
### Table S1A suggests extreme batching to take into account (sex and age dissected on different days)

# get the per group distribution of mphs in the dataset to determine which are reliably detected across age/sex
mph.per.gp <- as.data.frame.matrix(table(Zhang.mph$Organ_MphType,Zhang.mph$Group))
# dim(mph.per.gp)[1] 169  10 (10 groups to analyse)

# get the one with at least 100 cells per group (guarantees they are well represented across replicates)
mph.per.gp.flt <- mph.per.gp[rowSums(mph.per.gp>100) == 10,]
# dim(mph.per.gp.flt)[1] 22 10

# Keep macrophages/tissues with enough examples 

Zhang.mph.flt <- subset(Zhang.mph, subset = Organ_MphType %in% rownames(mph.per.gp.flt)  )
Zhang.mph.flt
# An object of class Seurat 
# 55416 features across 598291 samples within 1 assay 
# Active assay: RNA (55416 features, 0 variable features)
#  2 layers present: counts, data

table(Zhang.mph.flt$Organ_MphType)
# BAT_Cfd+_Scd1+_macrophages        BAT_Gpc6+_Hspg2+_macrophages      Colon_Colq+_Gpm6b+_macrophages        Colon_Intestinal_macrophages 
# 7250                                4581                                1739                               18763 
# Colon_Lyve1+_Colec12+_macrophages     Duodenum_Intestinal_macrophages         gWAT_Cfd+_Scd1+_macrophages    gWAT_Lyve1+_Colec12+_macrophages 
# 3312                               33446                               11574                               47248 
# gWAT_Retnla+_Cd226+_macrophages      Heart_Gpc6+_Hspg2+_macrophages   Heart_Lyve1+_Colec12+_macrophages     Heart_Proliferating_macrophages 
# 18818                                5738                              111541                                2483 
# Ileum_Colq+_Gpm6b+_macrophages        Ileum_Intestinal_macrophages      Jejunum_Intestinal_macrophages  Kidney_Col14a1+_Itga8+_macrophages 
# 3165                               42635                               54709                               13904 
# Liver_Kupffer_cells    Lung_Chil3+_alveolar_macrophages    Lung_Lyve1+_Colec12+_macrophages      Lung_Proliferating_macrophages 
# 58843                              132450                                6075                                5424 
# Muscle_Muscle-resident_macrophages Stomach_Lyve1+_Colec12+_macrophages 
# 11148                                3445 

save(Zhang.mph.flt, file = paste0(Sys.Date(),"_Zhang_MPH_ROBUST_Subsetted_Seurat.RData"))
################################################################################################################################################################

################################################################################################################################################################
#### 2. Run muscat for pseudobulking and extraction of samples

######################################################
#######           Data preparation            #######
######################################################
Zhang.sce    <- as.SingleCellExperiment(Zhang.mph.flt)

Zhang.mph.cl <- prepSCE(Zhang.sce,
                        kid  = "Organ_MphType"      ,  # population assignments
                        gid  = "Group"              ,  # group IDs (ctrl/stim)
                        sid  = "AnimalID"           ,  # sample IDs (ctrl/stim.1234)
                        drop = TRUE                 )   # drop all other colData columns


# nb. of cells per cluster-sample
t(table(Zhang.mph.cl$sample_id, Zhang.mph.cl$cluster_id))

# Aggregation of single-cell to pseudobulk data
pb.Zhang <- aggregateData(Zhang.mph.cl, assay = "counts", fun = "sum", by = c("cluster_id", "sample_id"))

pdf(paste0(Sys.Date(),"_pbMDS.pdf"))
pbMDS(pb.Zhang)
dev.off()

# extract pseudobulk information for mph/organ
Zhang.mph.mats    <- pb.Zhang@assays@data

for (i in 1:length(Zhang.mph.mats)){
  Zhang.mph.mats[[i]] <- Zhang.mph.mats[[i]][rowSums(Zhang.mph.mats[[i]])>0,colSums(Zhang.mph.mats[[i]]) > 0]
}

save(Zhang.mph.mats, file = paste0(Sys.Date(),"_Zhang_MPH_ROBUST_PB_matrices.RData"))
###############################################################################################################################################################

#######################################
sink(file = paste(Sys.Date(),"_Zhang_macrophage_pseudobulking.txt", sep =""))
sessionInfo()
sink()
