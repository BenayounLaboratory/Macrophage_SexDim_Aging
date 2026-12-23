setwd('/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/Peritoneal_scRNAseq/Combined_Analysis/NEW/Downstream_Analyses/Macrophage_Analysis/GSEA/GO_GSEA/Summarize')
options(stringsAsFactors = F)

# 2026-07-10
# Analysis to compare male and female aging in PB LPMs
# Summarize common and specific pathways
# Use GSEA report for all, even NS to compare sexes

# 2026-07-17
# use mean stat based object

source('function_sexAging_GSEA_summary_v5.R')

##############################################################################################################################
## 1. Run merging analyses
my.m.GO    <- read.csv("../2026-07-17_LPM_Aging_Males_EMSEMBL_GO_FDR_5_Phenotest_GSEA_Analysis_table_672_significant_OUTPUT_ALL.txt", header = T, sep = "\t")
my.f.GO    <- read.csv("../2026-07-17_LPM_Aging_Females_EMSEMBL_GO_FDR_5_Phenotest_GSEA_Analysis_table_607_significant_OUTPUT_ALL.txt"  , header = T, sep = "\t")
summarize_SexAge( my.m.GO, my.f.GO, "GO_ALL_LPM_PB")

my.m.react <- read.csv("../2026-07-17_LPM_Aging_Males_MSigDB_Reactome_FDR_5_Phenotest_GSEA_Analysis_table_87_significant_OUTPUT_ALL.txt", header = T, sep = "\t")
my.f.react <- read.csv("../2026-07-17_LPM_Aging_Females_MSigDB_Reactome_FDR_5_Phenotest_GSEA_Analysis_table_197_significant_OUTPUT_ALL.txt"  , header = T, sep = "\t")
summarize_SexAge( my.m.react, my.f.react, "REACTOME_LPM_PB")
##############################################################################################################################

##############################################################################################################################
## 2. compare to bulk analyses

#########################################################
# read pseudobulk analyses
go.pb    <- read.table('2026-07-17_GSEA_enrichment_GO_ALL_LPM_PB_GSEA_enrichment_PeriMac_Sex_Aging_FDR5_Summary.txt'  , sep = "\t", header = T)
react.pb <- read.table('2026-07-17_GSEA_enrichment_REACTOME_LPM_PB_GSEA_enrichment_PeriMac_Sex_Aging_FDR5_Summary.txt', sep = "\t", header = T)

# read bulk analyses
go.bulk    <- read.table('/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/RNAseq/Functional_enrichment/GSEA_v2/Summarize/2024-07-11_GSEA_enrichment_GO_ALL_GSEA_enrichment_PeriMac_Sex_Aging_FDR5_Summary.txt'  , sep = "\t", header = T)
react.bulk <- read.table('/Volumes/BB_HQ_1/Macrophages/Clean_Macrophage_Data/RNAseq/Functional_enrichment/GSEA_v2/Summarize/2024-07-11_GSEA_enrichment_REACTOME_GSEA_enrichment_PeriMac_Sex_Aging_FDR5_Summary.txt', sep = "\t", header = T)


#########################################################
###################        GO         ###################

#### Top divergent pathways
go.disagree           <- go.bulk[go.bulk$AGREEMENT == "DIVERGENT"   ,]
go.disagree$nes.F.abs <- abs(go.disagree$nes.F) # needed for sorting
go.disagree$nes.M.abs <- abs(go.disagree$nes.M) # needed for sorting

# sort on lowest p in one sex and highest in other, then on NES up or down
top.div.m <- go.disagree[with(go.disagree, order(go.disagree$fdr.M, go.disagree$nes.M.abs, go.disagree$fdr.F,  decreasing = c(F,T,T))),] # inc pvalM, dec abs NES M, dec pval F
top.div.f <- go.disagree[with(go.disagree, order(go.disagree$fdr.F, go.disagree$nes.F.abs, go.disagree$fdr.M,  decreasing = c(F,T,T))),] # inc pvalF, dec abs NES F, dec pval M

# top 5 strongest enrichment/FDR up and down in F/M that disagree
go.top.disagree  <- rbind(top.div.m[1:min(nrow(top.div.m),5), ] , # 5 or as many satisfying criteria
                          top.div.f[1:min(nrow(top.div.f),5), ] ) # 5 or as many satisfying criteria

go.top.pb <- go.pb[go.pb$Pathways %in% go.top.disagree$Pathways,]

# merge
pm.lpm.merge <- merge(go.top.disagree, go.top.pb, by = "Pathways", suffixes = c(".B",".PB"))

# filter for the female/female and male/male




tmp.f.b  <- pm.lpm.merge[,1:6]
tmp.m.b  <- pm.lpm.merge[,c(1,7:11)]
tmp.f.pb <- pm.lpm.merge[,c(1,15:19)]
tmp.m.pb <- pm.lpm.merge[,c(1,20:24)]
colnames(tmp.f.b ) <- c("Pathways","n","es","nes","pval.nes","fdr")
colnames(tmp.m.b ) <- c("Pathways","n","es","nes","pval.nes","fdr")
colnames(tmp.f.pb) <- c("Pathways","n","es","nes","pval.nes","fdr")
colnames(tmp.m.pb) <- c("Pathways","n","es","nes","pval.nes","fdr")

# resort here so up and down are not mixed within each sex
tmp.f.b <- tmp.f.b[with(tmp.f.b, order(tmp.f.b$fdr, tmp.f.b$nes, decreasing = T)),]
tmp.m.b <- tmp.m.b[with(tmp.m.b, order(tmp.m.b$fdr, tmp.m.b$nes, decreasing = T)),]

DIS.gsea.tab <- rbind(tmp.f.b, tmp.m.b, tmp.f.pb, tmp.m.pb)

# create condition variable
DIS.gsea.tab$Condition <- c(rep("F_aging_B",nrow(tmp.f.b)),rep("M_aging_B",nrow(tmp.m.b)),rep("F_aging_PB",nrow(tmp.f.pb)),rep("M_aging_PB",nrow(tmp.m.pb)))
DIS.gsea.tab$Condition <- factor(DIS.gsea.tab$Condition, levels = c("F_aging_B", "M_aging_B","F_aging_PB","M_aging_PB"))

# create -log10 FDR for plotting
DIS.gsea.tab$minlog10fdr  <- -log10(DIS.gsea.tab$fdr + 1e-30)

# create and preserve wanted display order
DIS.gsea.tab$Pathways <- factor(DIS.gsea.tab$Pathways, levels = unique(DIS.gsea.tab$Pathways))

# Color scale
my.max <- 2.5
my.min <- -2.5

my.values <- c(my.min,0.75*my.min,0.5*my.min,0.25*my.min,0,0.25*my.max,0.5*my.max,0.75*my.max,my.max)
my.scaled <- rescale(my.values, to = c(0, 1))
my.color.vector.age <- c("darkblue","dodgerblue4","dodgerblue3","dodgerblue1","white","lightcoral","brown1","firebrick2","firebrick4")

my.plot <- ggplot(DIS.gsea.tab,aes(x=Condition,y=Pathways,colour=nes,size=minlog10fdr))+ theme_bw()+ geom_point(shape = 16)
my.plot <- my.plot + ggtitle("PeriMac Aging") + labs(x = "-log10(pvalue)", y = "Sex DIVERGENT")
my.plot <- my.plot + scale_colour_gradientn(colours = my.color.vector.age, na.value = "grey50", guide = "colourbar", values = my.scaled, limits = c(-2.5, 2.5))
my.plot <- my.plot + scale_size_area(limits = c(0,30)) + scale_y_discrete(labels = wrap_format(40))
my.plot

pdf( paste(Sys.Date(),"GSEA_aging_BALLOON_plot_GO_top_ConsistentlyDivergent_PeriMac_LPM.pdf", sep="_"), onefile=T, height = 4, width=5.5)
print(my.plot)
dev.off()



#########################################################
###################        REACTOME         ###################

#### Top divergent pathways
react.disagree           <- react.bulk[react.bulk$AGREEMENT == "DIVERGENT"   ,]
react.disagree$nes.F.abs <- abs(react.disagree$nes.F) # needed for sorting
react.disagree$nes.M.abs <- abs(react.disagree$nes.M) # needed for sorting

# sort on lowest p in one sex and highest in other, then on NES up or down
top.div.m <- react.disagree[with(react.disagree, order(react.disagree$fdr.M, react.disagree$nes.M.abs, react.disagree$fdr.F,  decreasing = c(F,T,T))),] # inc pvalM, dec abs NES M, dec pval F
top.div.f <- react.disagree[with(react.disagree, order(react.disagree$fdr.F, react.disagree$nes.F.abs, react.disagree$fdr.M,  decreasing = c(F,T,T))),] # inc pvalF, dec abs NES F, dec pval M

# top 5 strongest enrichment/FDR up and down in F/M that disagree
react.top.disagree  <- rbind(top.div.m[1:min(nrow(top.div.m),5), ] , # 5 or as many satisfying criteria
                          top.div.f[1:min(nrow(top.div.f),5), ] ) # 5 or as many satisfying criteria

react.top.pb <- react.pb[react.pb$Pathways %in% react.top.disagree$Pathways,]

# merge
pm.lpm.merge <- merge(react.top.disagree, react.top.pb, by = "Pathways", suffixes = c(".B",".PB"))

tmp.f.b  <- pm.lpm.merge[,1:6]
tmp.m.b  <- pm.lpm.merge[,c(1,7:11)]
tmp.f.pb <- pm.lpm.merge[,c(1,15:19)]
tmp.m.pb <- pm.lpm.merge[,c(1,20:24)]
colnames(tmp.f.b ) <- c("Pathways","n","es","nes","pval.nes","fdr")
colnames(tmp.m.b ) <- c("Pathways","n","es","nes","pval.nes","fdr")
colnames(tmp.f.pb) <- c("Pathways","n","es","nes","pval.nes","fdr")
colnames(tmp.m.pb) <- c("Pathways","n","es","nes","pval.nes","fdr")

# resort here so up and down are not mixed within each sex
tmp.f.b <- tmp.f.b[with(tmp.f.b, order(tmp.f.b$fdr, tmp.f.b$nes, decreasing = T)),]
tmp.m.b <- tmp.m.b[with(tmp.m.b, order(tmp.m.b$fdr, tmp.m.b$nes, decreasing = T)),]

DIS.gsea.tab <- rbind(tmp.f.b, tmp.m.b, tmp.f.pb, tmp.m.pb)

# create condition variable
DIS.gsea.tab$Condition <- c(rep("F_aging_B",nrow(tmp.f.b)),rep("M_aging_B",nrow(tmp.m.b)),rep("F_aging_PB",nrow(tmp.f.pb)),rep("M_aging_PB",nrow(tmp.m.pb)))
DIS.gsea.tab$Condition <- factor(DIS.gsea.tab$Condition, levels = c("F_aging_B", "M_aging_B","F_aging_PB","M_aging_PB"))

# create -log10 FDR for plotting
DIS.gsea.tab$minlog10fdr  <- -log10(DIS.gsea.tab$fdr + 1e-30)

# createse and preserve wanted display order
DIS.gsea.tab$Pathways <- factor(DIS.gsea.tab$Pathways, levels = unique(DIS.gsea.tab$Pathways))

# Color scale
my.max <- 2.5
my.min <- -2.5

my.values <- c(my.min,0.75*my.min,0.5*my.min,0.25*my.min,0,0.25*my.max,0.5*my.max,0.75*my.max,my.max)
my.scaled <- rescale(my.values, to = c(0, 1))
my.color.vector.age <- c("darkblue","dodgerblue4","dodgerblue3","dodgerblue1","white","lightcoral","brown1","firebrick2","firebrick4")

my.plot <- ggplot(DIS.gsea.tab,aes(x=Condition,y=Pathways,colour=nes,size=minlog10fdr))+ theme_bw()+ geom_point(shape = 16)
my.plot <- my.plot + ggtitle("PeriMac Aging") + labs(x = "-log10(pvalue)", y = "Sex DIVERGENT")
my.plot <- my.plot + scale_colour_gradientn(colours = my.color.vector.age, na.value = "grey50", guide = "colourbar", values = my.scaled, limits = c(-2.5, 2.5))
my.plot <- my.plot + scale_size_area(limits = c(0,30)) + scale_y_discrete(labels = wrap_format(40))
my.plot

pdf( paste(Sys.Date(),"GSEA_aging_BALLOON_plot_REACTOME_top_ConsistentlyDivergent_PeriMac_LPM.pdf", sep="_"), onefile=T, height = 2.5, width=5.5)
print(my.plot)
dev.off()
##############################################################################################################################

#######################
sink(file = paste(Sys.Date(),"_GSEA_AgingSex_session_Info_LPM_PB.txt", sep =""))
sessionInfo()
sink()


