
# my.filtered.matrix <- bmdm.flt.mtx
# my.age             <- c(rep(4,5),rep(20,5),rep(4,4),rep(20,4))
# my.sex             <- c(rep("F",10),rep("M",8))
# my.niche           <- "BMDM"

process_mph_aging <- function(my.filtered.matrix, my.age, my.sex, my.niche) {
  
  ############################################################
  ############# A. model age and sex together ################
  ############################################################
  
  # get output file prefixes
  my.outprefix.age_sex <- paste0(Sys.Date(),"_",my.niche,"_DESeq2_model_with_AGE_SEX")
  
  # build design matrix
  dataDesign.tg = data.frame(row.names = colnames( my.filtered.matrix ), 
                             age       = my.age                        , # age in months
                             sex       = my.sex                        )
  
  # get matrix using age as a modeling covariate
  dds <- DESeqDataSetFromMatrix(countData = my.filtered.matrix,
                                colData   = dataDesign.tg,
                                design    = ~ age + sex)
  
  # run DESeq normalizations and export results
  dds.deseq <- DESeq(dds)
  
  # plot dispersion
  my.disp.out <- paste0(my.outprefix.age_sex,"_dispersion_plot.pdf")
  
  pdf(my.disp.out)
  plotDispEsts(dds.deseq)
  dev.off()
  
  # get DESeq2 normalized expression value
  tissue.cts <- getVarianceStabilizedData(dds.deseq)
  
  # color-code 
  my.colors <- rep("deeppink",dim(my.filtered.matrix)[2])
  my.colors[bitAnd(my.age >17 , my.sex %in% "F") > 0] <- "deeppink4"
  my.colors[bitAnd(my.age < 6 , my.sex %in% "M") > 0] <- "deepskyblue"
  my.colors[bitAnd(my.age >17 , my.sex %in% "M") > 0] <- "deepskyblue4"
  
  # expression range
  pdf(paste0(my.outprefix.age_sex,"_Normalized_counts_boxplot.pdf"))
  boxplot(tissue.cts,col=my.colors,cex=0.5,ylab="Log2 DESeq2 Normalized counts", las = 2)  
  dev.off()
  
  # plot Xist expression
  pdf(paste0(my.outprefix.age_sex,"_Normalized_counts_Xist_expression_barplot.pdf"))
  barplot(tissue.cts["Xist",], ylab = "Normalized log2(counts) Xist expression", las = 2, col = my.colors)
  dev.off()
  
  pdf(paste0(my.outprefix.age_sex,"_Normalized_counts_Ddx3y_expression_barplot.pdf"))
  barplot(tissue.cts["Ddx3y",], ylab = "Normalized log2(counts) Uty expression", las = 2, col = my.colors)
  dev.off()
  
  # MDS analysis
  mds.result <- cmdscale(1-cor(tissue.cts,method="spearman"), k = 2, eig = FALSE, add = FALSE, x.ret = FALSE)
  x <- mds.result[, 1]
  y <- mds.result[, 2]
  
  pdf(paste0(my.outprefix.age_sex,"_MDS_plot.pdf"))
  plot(x, y, 
       xlab = "MDS dimension 1", ylab = "MDS dimension 2",
       main="Multi-dimensional Scaling", 
       cex=3, col= my.colors, pch= 16,
       cex.lab = 1.5,
       cex.axis = 1.5)
  dev.off()
  
  
  # output result tables of combined analysis to text files
  my.out.ct.mat <- paste0(my.outprefix.age_sex,"_log2_counts_matrix.txt")
  write.table(tissue.cts, file = my.out.ct.mat , sep = "\t" , row.names = T, quote=F)

  ################################################################################################
  
  
  ################################################################################################
  # get output file prefixes
  my.outprefix.age_M <- paste(Sys.Date(),my.niche,"DESeq2_model_with_AGING_Males",sep="_")
  my.outprefix.age_F <- paste(Sys.Date(),my.niche,"DESeq2_model_with_AGING_Females",sep="_")
  
  ###################################################################
  ############# B. model age in each sex separately  ################
  ###################################################################
  
  # get matrix using age as a modeling covariate in FEMALES
  dds.F <- DESeqDataSetFromMatrix(countData = my.filtered.matrix[,my.sex %in% 'F'],
                                  colData = dataDesign.tg[my.sex %in% 'F',],
                                  design = ~ age)
  
  # run DESeq normalizations and export results
  dds.deseq.F <- DESeq(dds.F)
  res.age.F <- results(dds.deseq.F, name= "age")
  
  # get matrix using age as a modeling covariate in MALES
  dds.M <- DESeqDataSetFromMatrix(countData = my.filtered.matrix[,my.sex %in% 'M'],
                                  colData = dataDesign.tg[my.sex %in% 'M',],
                                  design = ~ age)
  
  # run DESeq normalizations and export results
  dds.deseq.M <- DESeq(dds.M)
  res.age.M <- results(dds.deseq.M, name= "age")
  
  
  #%%%%%%%%%%%%%% 
  colnames(res.age.F) <- paste(colnames(res.age.F),"F",sep = "_")
  colnames(res.age.M) <- paste(colnames(res.age.M),"M",sep = "_")
  my.merged.FM <- cbind(res.age.F,res.age.M)
  my.merged.FM <- my.merged.FM[!is.na(my.merged.FM$padj_F),]
  my.merged.FM <- my.merged.FM[!is.na(my.merged.FM$padj_M),]
  
  my.spear.cor <- cor.test(my.merged.FM$log2FoldChange_F,my.merged.FM$log2FoldChange_M, method = 'spearman')
  my.rho       <- signif(my.spear.cor$estimate,3)
  
  #### commonly regulated genes
  my.F_M.5 <- bitAnd(my.merged.FM$padj_F < 0.05, my.merged.FM$padj_M < 0.05) > 0
  my.F_M.10 <- bitAnd(my.merged.FM$padj_F < 0.1, my.merged.FM$padj_M < 0.1) > 0
  
  pdf(paste(Sys.Date(), my.niche,"aging_male_vs_female_FC_scatterplot_FDR5.pdf", sep = "_"))
  smoothScatter(my.merged.FM$log2FoldChange_F,my.merged.FM$log2FoldChange_M, 
                xlim = c(-0.25,0.25), ylim = c(-0.25,0.25),
                xlab = "log2(FC per m) in Females with aging",
                ylab = "log2(FC per m) in Males with aging",
                main = my.niche)
  abline(0,1, col = "grey", lty = "dashed")
  abline(h = 0, col = "red", lty = "dashed")
  abline(v = 0, col = "red", lty = "dashed")
  text(-0.26, 0.23, paste("Rho = ",my.rho), pos = 4)
  text(-0.26, 0.21, paste("p = ",signif(my.spear.cor$p.value,2)), pos = 4)
  points(my.merged.FM$log2FoldChange_F[my.F_M.5],my.merged.FM$log2FoldChange_M[my.F_M.5], cex = 0.5, pch = 16, col = "gold1")
  legend("bottomleft",
         c(paste("FDR5%,", sum(my.F_M.5))),
         col = "gold1", pch = 16, pt.cex = 0.5,bty = 'n')
  dev.off()

  
  #### divergently regulated genes
  my.F_notM <- bitAnd(my.merged.FM$padj_F < 0.05, my.merged.FM$padj_M > 0.1) > 0
  my.M_notF <- bitAnd(my.merged.FM$padj_M < 0.05, my.merged.FM$padj_F > 0.1) > 0
  
  pdf(paste(Sys.Date(),my.niche,"aging_male_vs_female_FC_scatterplot_divergent_FDR5.pdf", sep = "_"))
  smoothScatter(my.merged.FM$log2FoldChange_F,my.merged.FM$log2FoldChange_M, 
                xlim = c(-0.3,0.3), ylim = c(-0.3,0.3),
                xlab = "log2(FC per m) in Females with aging",
                ylab = "log2(FC per m) in Males with aging",
                main = my.niche)
  abline(0,1, col = "grey", lty = "dashed")
  abline(h = 0, col = "red", lty = "dashed")
  abline(v = 0, col = "red", lty = "dashed")
  text(-0.3, 0.3, paste("Rho = ",my.rho), pos = 4)
  text(-0.3, 0.25, paste("p = ",signif(my.spear.cor$p.value,2)), pos = 4)
  points(my.merged.FM$log2FoldChange_F[my.F_notM],my.merged.FM$log2FoldChange_M[my.F_notM], cex = 0.5, pch = 16, col = "orchid")
  points(my.merged.FM$log2FoldChange_F[my.M_notF],my.merged.FM$log2FoldChange_M[my.M_notF], cex = 0.5, pch = 16, col = "royalblue")
  legend("bottomleft",
         c(paste("M not F,", sum(my.M_notF)),paste("F not M,", sum(my.F_notM))),
         col = c("royalblue","orchid"), pch = 16, pt.cex = 0.5,bty = 'n')
  dev.off()
  
  write.table(my.merged.FM[my.M_notF,], file = paste(Sys.Date(),my.niche,"AGING_Male.NOT.Female_FDR5_genes_statistics.txt", sep ="_"), sep = "\t" , row.names = T, quote=F)
  write.table(my.merged.FM[my.F_notM,], file = paste(Sys.Date(),my.niche,"AGING_Female.NOT.Male_FDR5_genes_statistics.txt", sep ="_"), sep = "\t" , row.names = T, quote=F)
  
  write.table(my.merged.FM, file = paste(Sys.Date(),my.niche,"AGING_Separated_Sex_Merged_Table_ALL_genes_statistics.txt", sep ="_"), sep = "\t" , row.names = T, quote=F)
  write.table(res.age.F   , file = paste(Sys.Date(),my.niche,"AGING_Female_ALL_genes_statistics.txt", sep ="_"), sep = "\t" , row.names = T, quote=F)
  write.table(res.age.M   , file = paste(Sys.Date(),my.niche,"AGING_Male_ALL_genes_statistics.txt", sep ="_"), sep = "\t" , row.names = T, quote=F)
  
  ################################################################################################
  ################################################################################################
  
  my.RNAseq.res <- list("Female_Aging"    = res.age.F,
                        "Male_Aging"      = res.age.M,
                        "FemaleMaleAging" = my.merged.FM)
  return(my.RNAseq.res)
}