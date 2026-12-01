# based on <https://www.sc-best-practices.org/conditions/differential_gene_expression.html#id325>
# Load Libraries
library(Signac)
library(Seurat)
library(GenomicRanges)
library(future)
library(EnsDb.Mmusculus.v79)
library(BSgenome.Mmusculus.UCSC.mm10)
library(scCustomize)
library(ggplot2) 
library(dplyr)
library(ggplot2)
library(DESeq2)
library(ggrepel)
#remotes::install_github('chris-mcginnis-ucsf/DoubletFinder')
library(DoubletFinder)
library(MAST)
library(Matrix)

# Set Options
plan("multicore", workers = 4)
options(future.globals.maxSize = 150000 * 1024^2) # for 150 Gb RAM

# Set Working Directory
setwd("/nfs/turbo/umms-efeldman/mnoureld/Multiome_signac")
combined3 <- readRDS("combined3.rds")

combined3$batch <- NA
combined3$batch[combined3$mouse == "sd1"] <- "batch_1"
combined3$batch[combined3$mouse == "hfd1"] <- "batch_1"
combined3$batch[combined3$mouse == "sd2"] <- "batch_2"
combined3$batch[combined3$mouse == "hfd2"] <- "batch_2"
combined3$batch[combined3$mouse == "sd3"] <- "batch_3"
combined3$batch[combined3$mouse == "hfd3"] <- "batch_4"
table(combined3$batch)

combined3$celltype.condition <- paste(combined3$annotations, combined3$condition, sep = "_")
table(combined3$celltype.condition)

combined3$mol <- "Not MOL"
combined3$mol[combined3$annotations == "MOL1"] <- "MOL" 
combined3$mol[combined3$annotations == "MOL2"] <- "MOL"
combined3$mol[combined3$annotations == "MOL3"] <- "MOL"
combined3$mol[combined3$annotations == "MOL4"] <- "MOL"
combined3$mol[combined3$annotations == "MOL5"] <- "MOL"
DefaultAssay(combined3) <- "RNA"
combined3<-NormalizeData(combined3) 

combined3$mol.condition <- paste(combined3$mol, combined3$condition, sep = "_")
table(combined3$mol.condition)
combined3$celltype.condition <- paste(combined3$annotations, combined3$condition, sep = "_")
table(combined3$celltype.condition)


Idents(combined3) <-"mol.condition"
combined4 <-subset(combined3, idents=c("MOL_sd", "MOL_hfd"))
DefaultAssay(combined4) <- "RNA"
sce <- GetAssayData(object = combined4, assay = "RNA")


sca = FromMatrix(
  exprsArray =  list(logCounts = Matrix(sce, sparse = TRUE)),
  cData = combined4@meta.data, )
class(assay(sca))
dim(sca)
sca1 <- sca

sca <- sca[freq(sca)>0.01,]
dim(sca)

# add a column to the data which contains scaled number of genes that are expressed in each cell
cdr2 <- colSums(assay(sca)>0)
colData(sca)$ngeneson <- scale(cdr2)
# store the columns that we are interested in as factors
label <- factor(colData(sca)$condition)
# set the reference level
label <- relevel(label,"sd")
colData(sca)$label <- label
celltype <- factor(colData(sca)$mol)
colData(sca)$celltype <- celltype
colData(sca)$celltype <- gsub(" ","_",colData(sca)$celltype)
batch <- factor(colData(sca)$batch)
colData(sca)$batch <- batch
# same for donors (which we need to model random effects)
replicate <- factor(colData(sca)$mouse)
colData(sca)$replicate <- replicate
# create a group per condition-celltype combination
colData(sca)$group <- paste0(colData(sca)$label, ".", colData(sca)$celltype)
colData(sca)$group <- factor(colData(sca)$group)
# define and fit the model
zlmCond <- zlm(formula = ~ngeneson + group + batch + (1 | replicate), 
               sca=sca, 
               method='glmer', 
               ebayes=F, 
               strictConvergence=F,
               fitArgsD=list(nAGQ = 0)) # to speed up calculations

# perform likelihood-ratio test for the condition that we are interested in    
summaryCond <- summary(zlmCond, doLRT='groupsd.MOL')
# get the table with log-fold changes and p-values
summaryDt <- summaryCond$datatable
result <- merge(summaryDt[contrast=='groupsd.MOL' & component=='H',.(primerid, `Pr(>Chisq)`)], # p-values
                summaryDt[contrast=='groupsd.MOL' & component=='logFC', .(primerid, coef)],
                by='primerid') # logFC coefficients
# MAST uses natural logarithm so we convert the coefficients to log2 base to be comparable to edgeR
result[,coef:=result[,coef]/log(2)]
# do multiple testing correction
result[,FDR:=p.adjust(`Pr(>Chisq)`, 'fdr')]

result <- stats::na.omit(as.data.frame(result))
write.csv(result, "MAST_batch.csv")
saveRDS(combined3, "combined3.rds")

result <- read.csv("MAST_batch.csv")
pdf("volcano_plots.pdf", height = 7, width=7)
  # generate a color column
  de_results <- result
  de_results$Color <- "NS or FC < 0.2"
  de_results$Color[de_results$FDR < 0.05 & de_results$coef >0.2] <- "UP P < 0.05"
  de_results$Color[de_results$FDR < 0.05 & de_results$coef < -0.2] <- "DOWN P < 0.05"
  de_results$Color[abs(de_results$coef) < 0.2 | de_results$FDR > 0.05] <- "NS or FC < 0.2"
  de_results$Color <- factor(de_results$Color,levels = c("NS or FC < 0.2", "UP P < 0.05", "DOWN P < 0.05"))
  # pick top genes for either side of volcano to label
  # order genes for convenience:
  de_results$invert_P <- (-log10(de_results$FDR)) * sign(de_results$coef)
  top_g <- c()
  top_g <- c(top_g,
             de_results[, 'primerid'][order(de_results[, 'invert_P'], decreasing = TRUE)[1:150]],
             de_results[, 'primerid'][order(de_results[, 'invert_P'], decreasing = FALSE)[1:150]])
  
  top_g <- gsub(",.*","",top_g)
  # Graph de_results
  print(ggplot(de_results,
               aes(x = coef, y = -log10(FDR),
                   color = Color, label = primerid)) +
          geom_vline(xintercept = c(0.2, -0.2), lty = "dashed") +
          geom_hline(yintercept = -log10(0.05), lty = "dashed") +
          geom_point(aes(alpha = as.factor(Color))) +
          labs(x = "log2(FC)",
               y = "Significance, -log10(FDR)",
               color = "Significance") +
          scale_color_manual(values = c(`DOWN P < 0.05` = "#9f1c20",
                                        `UP P < 0.05` = "#282a73",
                                        `NS or FC < 0.2` = "grey20",
                                        guide = guide_legend(override.aes = list(size = 3)))) +
          scale_alpha_manual(values=c(0.1,1,1), guide=F)+
          scale_y_continuous(expand = expansion(mult = c(0,0.05))) +
          geom_text_repel(data = subset(de_results, primerid %in% top_g & Color %in% c('UP P < 0.05', "DOWN P < 0.05")),
                          size = 4, point.padding = 0.15, color = "black",
                          min.segment.length = .1, box.padding = .2, lwd = 2,
                          max.overlaps = 50) +
          theme_bw(base_size = 16) +
          theme(legend.position = "bottom")+
          ggtitle(" HFD versus SD"))

dev.off()

library("biomaRt")
library("dplyr")
library(curl)
library(httr)
# Create a connection to the Ensembl database
## If it gives it a time-out error, just try it again and again
ensembl <- useMart(biomart = "ensembl", dataset="mmusculus_gene_ensembl")
# Define attributes to map (Ensembl ID to gene symbol)
attributes <- c("external_gene_name", "description")
# Get the mapping table
mapping <- getBM(attributes, mart = ensembl)

result$primerid <- as.character(result$primerid)
result$primerid <- sub("[.][0-9]*","",result$primerid)
result$Description <- mapping$description[match(result$primerid, mapping$external_gene_name)]
result$Description <- gsub("[[].*","",result$Description)
names(result) <- c("X","Gene","p_val","log2FC","FDR","Description")
result <-result[,c("Gene","p_val","log2FC","FDR","Description")]
result <-result[result$p_val<0.05,]
write.csv(result, "bulk_MOL_DEGs_MAST_NoBatch.csv")

result <- read.csv("bulk_MOL_DEGs_MAST_NoBatch.csv")

library(curl)

df_list <- list()
df_list_d <- list()

library(richR)
mmugo <- buildAnnot(species="mouse",keytype="SYMBOL",anntype = "GO", builtin=FALSE)
mmuko <- buildAnnot(species = "mouse",keytype="SYMBOL", anntype = "KEGG", builtin=FALSE)

de_results <- result
de_results <- de_results[de_results$FDR<0.05,]
gene <- de_results$Gene[de_results$log2FC>0]
resko<-richKEGG(gene,mmuko,pvalue=0.05, builtin = FALSE)
print(ggbar(resko,top = 20,usePadj = F)+ theme_classic()+ scale_fill_gradient(low="mistyrose", high = "#cd2990")+
          ggtitle("Bulk MOL Upregulated KEGG Enrichment")+
          theme(axis.text.x= element_text(color="black"))+ theme(axis.text.y= element_text(color="black")))
write.csv(resko@result, paste0("bulk_MOL_Upregulated_KEGG_Enrichment.csv"))
  #df_list[[i]]<-resko@result[,c(2,5)]
  #colnames(df_list[[i]])<-c("pathway", paste0(x[i],"_Upregulated"))
gene <- de_results$Gene[de_results$log2FC<0]
resko<-richKEGG(gene,mmuko,pvalue=0.05, builtin = FALSE)
print(ggbar(resko,top = 20,usePadj = F)+ theme_classic()+ scale_fill_gradient(low="cadetblue1", high = "mediumpurple4")+
          ggtitle("Bulk MOL Downregulated KEGG Enrichment")+
          theme(axis.text.x= element_text(color="black"))+ theme(axis.text.y= element_text(color="black")))
write.csv(resko@result, paste0("bulk_MOL_Downregulated_KEGG_Enrichment.csv"))
  df_list_d[[i]]<-resko@result[,c(2,5)]
  colnames(df_list_d[[i]])<-c("pathway", paste0(x[i],"_Downregulated"))

dev.off()

library(pheatmap)
df_list <-c(df_list, df_list_d)
df1 <-Reduce(function(x, y) merge(x, y, all=TRUE), df_list)
df1[is.na(df1)]<-1
rownames(df1)<-df1[,1]
df1<-df1[,-1]
df1<- -log10(df1)
df1<-df1[order(-rowSums(df1)),]
cols <- colorRampPalette(c("white", "blue"))(50) 
pheatmap(df1[1:30,], color= cols)
write.csv(df1, "Figure2_all_KEGG_pathways.csv")


df_list <- list()
df_list_d <- list()
pdf("Figure2_GO_enrichment_plots.pdf", height = 7, width=7)
for(i in 1:9){
  de_results <- topTable(efit, coef = i, sort.by = "P", n = Inf)[,c(4,7:14)]
  de_results <- de_results[de_results$P.Value<0.05,]
  gene <- de_results$SystematicName[de_results$logFC>0]
  resgo<-richGO(gene,hsago,pvalue=0.05)
  print(ggbar(resgo,top = 20,usePadj = F)+ theme_classic()+ scale_fill_gradient(low="orchid1", high = "darkorchid4")+
          ggtitle(paste0(gsub("_", " ",strsplit(x[i], " ")[[1]][3])," versus \n",
                         gsub("_", " ",strsplit(x[i], " ")[[1]][5]),"\n Upregulated GO Enrichment"))+
          theme(axis.text.x= element_text(color="black"))+ theme(axis.text.y= element_text(color="black")))
  write.csv(resgo@result, paste0(x[i],"_Upregulated_GO_Enrichment.csv"))
  df_list[[i]]<-resgo@result[,c(2,5)]
  colnames(df_list[[i]])<-c("pathway", paste0(x[i],"_Upregulated"))
  gene <- de_results$SystematicName[de_results$logFC<0]
  resgo<-richGO(gene,hsago,pvalue=0.05)
  print(ggbar(resgo,top = 20,usePadj = F)+ theme_classic()+ scale_fill_gradient(low="palegreen", high = "green4")+
          ggtitle(paste0(gsub("_", " ",strsplit(x[i], " ")[[1]][3])," versus \n",
                         gsub("_", " ",strsplit(x[i], " ")[[1]][5]),"\n Downregulated GO Enrichment"))+
          theme(axis.text.x= element_text(color="black"))+ theme(axis.text.y= element_text(color="black")))
  write.csv(resgo@result, paste0(x[i],"_Downregulated_GO_Enrichment.csv"))
  df_list_d[[i]]<-resgo@result[,c(2,5)]
  colnames(df_list_d[[i]])<-c("pathway", paste0(x[i],"_Downregulated"))
}
dev.off()

df_list <-c(df_list, df_list_d)
df1 <-Reduce(function(x, y) merge(x, y, all=TRUE), df_list)
df1[is.na(df1)]<-1
rownames(df1)<-df1[,1]
df1<-df1[,-1]
df1<- -log10(df1)
df1<-df1[order(-rowSums(df1)),]
cols <- colorRampPalette(c("white", "tomato4"))(50) 
pheatmap(df1[1:30,], color= cols)
write.csv(df1, "Figure2_all_GO_pathways.csv")

Idents(combined3) <-"celltype.condition"

result_list <-list()
for(i in 1:5){
  a <- paste0("MOL",i,"_sd")
  b <- paste0("MOL",i,"_hfd")
  combined4 <-subset(combined3, idents=c(a, b))
  DefaultAssay(combined4) <- "RNA"
  sce <- GetAssayData(object = combined4, assay = "RNA")
  sca = FromMatrix(
    exprsArray =  list(logCounts = Matrix(sce, sparse = TRUE)),
    cData = combined4@meta.data, )
  sca <- sca[freq(sca)>0.01,]
  dim(sca)
  # add a column to the data which contains scaled number of genes that are expressed in each cell
  cdr2 <- colSums(assay(sca)>0)
  colData(sca)$ngeneson <- scale(cdr2)
  # store the columns that we are interested in as factors
  label <- factor(colData(sca)$condition)
  # set the reference level
  label <- relevel(label,"sd")
  colData(sca)$label <- label
  celltype <- factor(colData(sca)$annotations)
  colData(sca)$celltype <- celltype
  colData(sca)$celltype <- gsub(" ","_",colData(sca)$celltype)
  batch <- factor(colData(sca)$batch)
  colData(sca)$batch <- batch
  # same for donors (which we need to model random effects)
  replicate <- factor(colData(sca)$mouse)
  colData(sca)$replicate <- replicate
  # create a group per condition-celltype combination
  colData(sca)$group <- paste0(colData(sca)$label, ".", colData(sca)$celltype)
  colData(sca)$group <- factor(colData(sca)$group)
  # define and fit the model
  zlmCond <- zlm(formula = ~ngeneson + group + batch + (1 | replicate), 
                 sca=sca, 
                 method='glmer', 
                 ebayes=F, 
                 strictConvergence=F,
                 fitArgsD=list(nAGQ = 0)) # to speed up calculations
  
  # perform likelihood-ratio test for the condition that we are interested in    
  summaryCond <- summary(zlmCond, doLRT=paste0('groupsd.MOL',i))
  # get the table with log-fold changes and p-values
  summaryDt <- summaryCond$datatable
  result <- merge(summaryDt[contrast==paste0('groupsd.MOL',i) & component=='H',.(primerid, `Pr(>Chisq)`)], # p-values
                  summaryDt[contrast==paste0('groupsd.MOL',i) & component=='logFC', .(primerid, coef)],
                  by='primerid') # logFC coefficients
  # MAST uses natural logarithm so we convert the coefficients to log2 base to be comparable to edgeR
  result[,coef:=result[,coef]/log(2)]
  # do multiple testing correction
  result[,FDR:=p.adjust(`Pr(>Chisq)`, 'fdr')]
  result <- stats::na.omit(as.data.frame(result))
  result_list[[i]]<-result
}

saveRDS(result_list, "MOL_sub_DEG_list.rds")

result_list <- readRDS("MOL_sub_DEG_list.rds")
result <- result[,-1]
colnames(result)[2] <-"Pr(>Chisq)"

result_list[[6]]<-result
names(result_list)<-c("MOL1","MOL2","MOL3","MOL4","MOL5","MOL_all")

for(i in 1:6){
  result_list[[i]]$primerid <- as.character(result_list[[i]]$primerid)
  result_list[[i]]$primerid <- sub("[.][0-9]*","",result_list[[i]]$primerid)
  result_list[[i]]$Description <- mapping$description[match(result_list[[i]]$primerid, mapping$external_gene_name)]
  result_list[[i]]$Description <- gsub("[[].*","",result_list[[i]]$Description)
  names(result_list[[i]]) <- c("Gene","p_val","log2FC","FDR","Description")
  result_list[[i]] <-result_list[[i]][,c("Gene","Description", "log2FC", "p_val","FDR")]
  result_list[[i]] <-result_list[[i]][result_list[[i]]$p_val<0.05,]
  write.csv(result_list[[i]], paste0(names(result_list)[i],"_DEGs_MAST_NoBatch.csv"))
}

library(curl)
df_list <- list()
df_list_d <- list()

library(richR)
mmugo <- buildAnnot(species="mouse",keytype="SYMBOL",anntype = "GO", builtin=FALSE)
mmuko <- buildAnnot(species = "mouse",keytype="SYMBOL", anntype = "KEGG", builtin=FALSE)

pdf("MOL_KEGG_Enrichment.pdf",width=8, height=11)
for(i in 1:6){
  de_results <- result_list[[i]]
  de_results <- de_results[de_results$p_val<0.05,]
  gene <- de_results$Gene[de_results$log2FC>0]
  resko<-richKEGG(gene,mmuko,pvalue=0.05, builtin = FALSE)
  print(ggbar(resko,top = 20,usePadj = F)+ theme_classic()+ scale_fill_gradient(low="mistyrose", high = "#cd2990")+
          ggtitle(paste0(names(result_list)[i],"_Upregulated"))+
          theme(axis.text.x= element_text(color="black"))+ theme(axis.text.y= element_text(color="black")))
  write.csv(resko@result, paste0(names(result_list)[i],"_Upregulated_KEGG_Enrichment.csv"))
  df_list[[i]]<-resko@result[,c(2,5)]
  colnames(df_list[[i]])<-c("pathway", paste0(names(result_list)[i],"_Upregulated"))
  gene <- de_results$Gene[de_results$log2FC<0]
  resko<-richKEGG(gene,mmuko,pvalue=0.05, builtin = FALSE)
  print(ggbar(resko,top = 20,usePadj = F)+ theme_classic()+ scale_fill_gradient(low="cadetblue1", high = "mediumpurple4")+
          ggtitle(paste0(names(result_list)[i],"_Downregulated"))+
          theme(axis.text.x= element_text(color="black"))+ theme(axis.text.y= element_text(color="black")))
  write.csv(resko@result, paste0(names(result_list)[i],"_Downregulated_KEGG_Enrichment.csv"))
  df_list_d[[i]]<-resko@result[,c(2,5)]
  colnames(df_list_d[[i]])<-c("pathway", paste0(names(result_list)[i],"_Downregulated"))
}
dev.off()



write.csv(result, "MAST_batch.csv")
saveRDS(combined3, "combined3.rds")

result <- read.csv("MAST_batch.csv")

library(pheatmap)
df_list_up <- df_list[1:6]
df1 <-Reduce(function(x, y) merge(x, y, all=TRUE), df_list_up)
df1[is.na(df1)]<-1
rownames(df1)<-df1[,1]
df1<-df1[,-1]
df1<- -log10(df1)
df1<-df1[order(-rowSums(df1)),]
cols <- colorRampPalette(c("white", "blue"))(50) 
pheatmap(df1[1:30,], color= cols)
write.csv(df1, "Upregulated_all_KEGG_pathways.csv")

df1 <-Reduce(function(x, y) merge(x, y, all=TRUE), df_list_d)
df1[is.na(df1)]<-1
rownames(df1)<-df1[,1]
df1<-df1[,-1]
df1<- -log10(df1)
df1<-df1[order(-rowSums(df1)),]
cols <- colorRampPalette(c("white", "blue"))(50) 
pheatmap(df1[1:30,], color= cols)
write.csv(df1, "downregulated_all_KEGG_pathways.csv")



Idents(combined3) <-"mol.condition"
combined4 <-subset(combined3, idents=c("MOL_sd", "MOL_hfd"))
DefaultAssay(combined4) <- "RNA"
sce <- GetAssayData(object = combined4, assay = "RNA")


sca = FromMatrix(
  exprsArray =  list(logCounts = Matrix(sce, sparse = TRUE)),
  cData = combined4@meta.data, )
class(assay(sca))
dim(sca)
sca1 <- sca

sca <- sca[freq(sca)>0.01,]
dim(sca)

# add a column to the data which contains scaled number of genes that are expressed in each cell
cdr2 <- colSums(assay(sca)>0)
colData(sca)$ngeneson <- scale(cdr2)
# store the columns that we are interested in as factors
label <- factor(colData(sca)$condition)
# set the reference level
label <- relevel(label,"sd")
colData(sca)$label <- label
celltype <- factor(colData(sca)$mol)
colData(sca)$celltype <- celltype
colData(sca)$celltype <- gsub(" ","_",colData(sca)$celltype)
batch <- factor(colData(sca)$batch)
colData(sca)$batch <- batch
# same for donors (which we need to model random effects)
replicate <- factor(colData(sca)$mouse)
colData(sca)$replicate <- replicate
# create a group per condition-celltype combination
colData(sca)$group <- paste0(colData(sca)$label, ".", colData(sca)$celltype)
colData(sca)$group <- factor(colData(sca)$group)
# define and fit the model
zlmCond <- zlm(formula = ~ngeneson + group + batch + (1 | replicate), 
               sca=sca, 
               method='glmer', 
               ebayes=F, 
               strictConvergence=F,
               fitArgsD=list(nAGQ = 0)) # to speed up calculations

# perform likelihood-ratio test for the condition that we are interested in    
summaryCond <- summary(zlmCond, doLRT='groupsd.MOL')
# get the table with log-fold changes and p-values
summaryDt <- summaryCond$datatable
result <- merge(summaryDt[contrast=='groupsd.MOL' & component=='H',.(primerid, `Pr(>Chisq)`)], # p-values
                summaryDt[contrast=='groupsd.MOL' & component=='logFC', .(primerid, coef)],
                by='primerid') # logFC coefficients
# MAST uses natural logarithm so we convert the coefficients to log2 base to be comparable to edgeR
result[,coef:=result[,coef]/log(2)]
# do multiple testing correction
result[,FDR:=p.adjust(`Pr(>Chisq)`, 'fdr')]

result <- stats::na.omit(as.data.frame(result))
write.csv(result, "MAST_batch.csv")




DefaultAssay(combined4) <- "ATAC"


sca = FromMatrix(
  exprsArray =  list(logCounts = Matrix(combined4@assays$ATAC$data, sparse = TRUE)),
  cData = combined4@meta.data, )
class(assay(sca))
dim(sca)

sca <- sca[freq(sca)>0.01,]
dim(sca)

# add a column to the data which contains scaled number of genes that are expressed in each cell
cdr2 <- colSums(assay(sca)>0)
colData(sca)$ngeneson <- scale(cdr2)
# store the columns that we are interested in as factors
label <- factor(colData(sca)$condition)
# set the reference level
label <- relevel(label,"sd")
colData(sca)$label <- label
celltype <- factor(colData(sca)$mol)
colData(sca)$celltype <- celltype
colData(sca)$celltype <- gsub(" ","_",colData(sca)$celltype)
batch <- factor(colData(sca)$batch)
colData(sca)$batch <- batch
# same for donors (which we need to model random effects)
replicate <- factor(colData(sca)$mouse)
colData(sca)$replicate <- replicate
# create a group per condition-celltype combination
colData(sca)$group <- paste0(colData(sca)$label, ".", colData(sca)$celltype)
colData(sca)$group <- factor(colData(sca)$group)
# define and fit the model
zlmCond <- zlm(formula = ~ngeneson + group + batch + (1 | replicate), 
               sca=sca, 
               method='glmer', 
               ebayes=F, 
               strictConvergence=F,
               fitArgsD=list(nAGQ = 0)) # to speed up calculations
saveRDS(zlmCond, "zlmCond.rds")
zlmCond <- readRDS("zlmCond.rds")

# perform likelihood-ratio test for the condition that we are interested in    
summaryCond <- summary(zlmCond, doLRT='groupsd.MOL')
# get the table with log-fold changes and p-values
summaryDt <- summaryCond$datatable
result <- merge(summaryDt[contrast=='groupsd.MOL' & component=='H',.(primerid, `Pr(>Chisq)`)], # p-values
                summaryDt[contrast=='groupsd.MOL' & component=='logFC', .(primerid, coef)],
                by='primerid') # logFC coefficients
# MAST uses natural logarithm so we convert the coefficients to log2 base to be comparable to edgeR
result[,coef:=result[,coef]/log(2)]
# do multiple testing correction
result[,FDR:=p.adjust(`Pr(>Chisq)`, 'fdr')]

result <- stats::na.omit(as.data.frame(result))



write.csv(result, "MAST_batch_ATAC.csv")
saveRDS(combined3, "combined3.rds")