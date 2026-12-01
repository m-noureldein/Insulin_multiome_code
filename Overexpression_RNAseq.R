
setwd('/nfs/turbo/umms-efeldman/mnoureld/Overexpression_RNAseq')
new_data <- read.table('counts.annot.tsv', header=TRUE, sep='\t')
# Access a column in the data
new_data$external_gene_name
# Assign gene symbols to a vector object
gene_symbols<-new_data$external_gene_name
# Create a new table with the genes metadata
gene_metadata <- new_data[,1:5]
# Remove gene metadata columns from the original table except the gene symbol column
no_keep <- c(1,2,4,5)
new_data<-new_data[,-no_keep]
# Make gene symbols as rownames
new_data$external_gene_name <- make.unique(new_data$external_gene_name)
rownames(new_data)<-new_data[,1]
# Load package
library('dplyr')
library('ggplot2')
# Merge dataframes
merged_data <- full_join(new_data, gene_metadata, by='external_gene_name')
# Clean up the count matrix
new_data<-new_data[,-1]
names(new_data) <- gsub("^[^.]*\\.", "", names(new_data))
names(new_data) <- gsub("\\.", "-", names(new_data))
new_data <- new_data[1:26095,]

# Create an annotation table
annotations <- read.csv("metadata.csv")
annotations <- annotations[,2:3]
annotations$Sample_ID <- gsub("^.*?-", "", annotations$Sample_ID)
names(annotations)<-c("Sample_ID", "Condition")
rownames(annotations)<-annotations[,1]
annotations$Condition  <- sub(" .*$", "", annotations$Condition)

# Sample Correlation Heatmap
countdata <- new_data
scaling_factor <- apply(countdata, 2, sum)/1000000
myRPM <- mapply('/', countdata, scaling_factor)
myRPM <- as.data.frame(myRPM)
rownames(myRPM) <- rownames(countdata)
table(rowSums(myRPM > 0.5))
summary(rowSums(myRPM > 0.5) >= 2)
myRPM.keep <- myRPM[rowSums(myRPM > 0.5) >= 2,]
dim(myRPM.keep)
myRPM.keep <- as.matrix(myRPM.keep)
boxplot(myRPM.keep, xlab="", ylab="counts per million")
title("Boxplots of myRPM.keep")
logcounts <- as.matrix(log2(myRPM.keep+0.5))
boxplot(logcounts, xlab="", ylab="Log2 counts per million",las=2)
title("Boxplots of log2counts")
var_genes <- apply(logcounts, 1, var)
head(var_genes)
select_var <- names(sort(var_genes, decreasing=TRUE))[1:500]
head(select_var)
highly_variable_lRpm <- logcounts[select_var,]
dim(highly_variable_lRpm)
library(gplots)
heatmap.2(highly_variable_lRpm,trace="none", main="Top variable genes ",scale="row",cexCol=.8,cexRow=.8)
library(NMF)
aheatmap(highly_variable_lRpm,color = "-RdYlBu:200", main="Top 500 most variable genes across samples", annCol=annotations, scale="row", labCol=annotations$Condition)
corr <- cor(myRPM.keep)
aheatmap(corr,main = "Correlation beween samples",annCol=annotations,annRow =annotations,labCol=annotations$Sample_ID,labRow=annotations$Sample_ID, width = 0.5, height = 0.5)

# Heatmap
library("pheatmap")
new_data1<-new_data[1:100,] # subset the original table to save RAMs
pheatmap(new_data1) # What do you observe? 
new_data2<-log(new_data1) # Take log
pheatmap(new_data2) # Errors due to log(0)=-inf
new_data3<-log(new_data1+1) # Take log of pseudocounts
pheatmap(new_data3) # New HeatMap with Clustering, S3 from clusters may appear as an outlier from healthy

pheatmap(new_data3, annotation_col = annotations)
pheatmap(new_data3, annotation_col = annotations, scale = "row")
keep <- rowSums(new_data3)==0
new_data4 <- new_data3[!keep,]
pheatmap(new_data4, annotation_col = annotations, scale = "row",fontsize_row = 4)


# DESeq2
#BiocManager::install("DESeq2")
library(DESeq2)

countdata <- new_data[1:26095,]
countdata <- round(countdata)
dds <- DESeqDataSetFromMatrix(countData = countdata,
                                     colData = annotations,
                                     design = ~ Condition)
nrow(dds)

keep <- rowSums(counts(dds)) > 1
dds <- dds[keep,]
nrow(dds)

# at least 3 samples with a count of 10 or higher
keep <- rowSums(counts(dds) >= 10) >= 2
dds <- dds[keep,]
nrow(dds)

#BiocManager::install("vsn")
library("vsn")

vsd <- varianceStabilizingTransformation(dds)
head(assay(vsd), 3)

plotPCA(vsd, intgroup = "Condition")+ theme_bw() +geom_point(size=1)
plotPCA(vsd, intgroup = "Condition")+ theme_bw() +geom_point(size=3)+stat_ellipse()
plotPCA(vsd, intgroup = "Condition")+ theme_bw() +geom_point(size=5)+stat_ellipse()+ 
  geom_text(aes(label = colnames(vsd)))
plotPCA(vsd, intgroup = "Condition")+ theme_bw() +geom_point(size=5)+stat_ellipse()+ 
  geom_text(aes(label = colnames(vsd)), nudge_y=4)

library(ggforce)
plotPCA(vsd, intgroup = "Condition")+ theme_bw() +geom_point(size=3)+ggforce::geom_mark_ellipse(aes(color = Condition))

dds<- DESeq(dds)
res.NEF <-as.data.frame(results(dds, contrast=c("Condition", "NEF","mCherry")))
res.KLF <-as.data.frame(results(dds, contrast=c("Condition", "KLF","mCherry")))
res.TDF <-as.data.frame(results(dds, contrast=c("Condition", "TDF", "mCherry")))

myDEGs <-list(res.NEF, res.KLF,res.TDF)
names(myDEGs)<-c("NEF", "KLF", "TDF")

library(ggrepel)

pdf("new_volcano_plots.pdf", height = 8, width=11)
for(i in 1:length(myDEGs)){
  de_results <- myDEGs[[i]]
  de_results$primerid<-rownames(de_results)
  de_results$Color <- "NS or FC < 0.1"
  de_results$Color[de_results$padj < 0.05 & de_results$log2FoldChange >0.1] <- "UP P < 0.05"
  de_results$Color[de_results$padj < 0.05 & de_results$log2FoldChange < -0.1] <- "DOWN P < 0.05"
  de_results$Color[abs(de_results$log2FoldChange) < 0.1 | de_results$padj > 0.05] <- "NS or FC < 0.1"
  de_results$Color <- factor(de_results$Color,levels = c("NS or FC < 0.1", "UP P < 0.05", "DOWN P < 0.05"))
  # pick top genes for either side of volcano to label
  # order genes for convenience:
  de_results$invert_P <- (-log10(de_results$padj)) * sign(de_results$log2FoldChange)
  top_g <- c()
  top_g <- c(top_g,
             de_results[, 'primerid'][order(de_results[, 'invert_P'], decreasing = TRUE)[1:10]],
             de_results[, 'primerid'][order(de_results[, 'invert_P'], decreasing = FALSE)[1:10]])
  
  top_g <- gsub(",.*","",top_g)
  # Graph de_results
  print(ggplot(de_results,
               aes(x = log2FoldChange, y = -log10(padj),
                   color = Color, label = primerid)) +
          geom_point()+
          geom_vline(xintercept = c(0.1, -0.1), lty = "dashed") +
          geom_hline(yintercept = -log10(0.05), lty = "dashed") +
          labs(x = "log2(FC)",
               y = "Significance, -log10(padj)",
               color = "Significance") +
          scale_color_manual(values = c(`DOWN P < 0.05` = "#6e9e34",
                                        `UP P < 0.05` = "#0000ff",
                                        `NS or FC < 0.1` = "grey20")) +
          geom_text_repel(data = subset(de_results, primerid %in% top_g & Color %in% c('UP P < 0.05', "DOWN P < 0.05")),
                          size = 5, point.padding = 0.15, color = "black",
                          min.segment.length = .1, box.padding = .2, lwd = 2,
                          max.overlaps = 50) +
          theme(legend.position = "bottom")+
          theme_bw()+
          ggtitle(paste0(names(myDEGs)[i]," versus Control")))
}
dev.off()

library(biomaRt)
library(dplyr)
#install.packages("curl")
library(curl)
library(httr)
# Create a connection to the Ensembl database
## If it gives it a time-out error, just try it again and again
ensembl <- useMart(biomart = "ensembl", dataset="hsapiens_gene_ensembl")
# Define attributes to map (Ensembl ID to gene symbol)
attributes <- c("external_gene_name", "description")
# Get the mapping table
mapping <- getBM(attributes, mart = ensembl)

myDEGs <-list(res.NEF, res.KLF,res.TDF)
names(myDEGs)<-c("NEF", "KLF", "TDF")
myDEGs2 <- list()
for(i in 1:length(myDEGs)){
  result <- myDEGs[[i]]
  result$primerid <- as.character(rownames(result))
  result$primerid <- sub("[.][0-9]*","",result$primerid)
  result$Description <- mapping$description[match(result$primerid, mapping$external_gene_name)]
  result$Description <- gsub("[[].*","",result$Description)
  rownames(result) <- NULL
  result <- result[,c(7,5,2,6,8)]
  names(result) <- c("Gene","p_val","log2FC","FDR","Description")
  result <-result[,c("Gene","p_val","log2FC","FDR","Description")]
  result <-result[result$p_val<0.05,]
  write.csv(result, paste0(names(myDEGs)[i],"_DEGs.csv"))

}

library(richR)
hsako <- buildAnnot(species = "human",keytype="SYMBOL", anntype = "KEGG", builtin=FALSE)


pdf("new_enrichment_plots.pdf", height = 8, width=11)
for(i in 1:length(myDEGs)){
  de_results <- myDEGs[[i]]
  de_results$primerid<-rownames(de_results)
  de_results <- de_results[de_results$pvalue<0.05,]
  gene <- de_results$primerid[de_results$log2FoldChange>0]
  resko<-richKEGG(gene,hsako,pvalue=0.05, builtin = FALSE)
  print(ggbar(resko,top = 20,usePadj = F)+ theme_classic()+ scale_fill_gradient(low="#d3d2ff", high = "#1507ff")+
          ggtitle(paste0(names(myDEGs)[i]," Upregulated KEGG Enrichment"))+
          theme(plot.title = element_text(size = 16, face = "bold"))+
          theme(axis.text.x= element_text(color="black", size = 16))+ theme(axis.text.y= element_text(color="black", size = 16)))
  write.csv(resko@result, paste0(names(myDEGs)[i],"_Upregulated_KEGG_Enrichment.csv"))
  gene <- de_results$primerid[de_results$log2FoldChange<0]
  resko<-richKEGG(gene,hsako,pvalue=0.05, builtin = FALSE)
  print(ggbar(resko,top = 20,usePadj = F)+ theme_classic()+ scale_fill_gradient(low="#edf5e3", high = "#6e9e34")+
          ggtitle(paste0(names(myDEGs)[i]," downregulated KEGG Enrichment"))+
          theme(plot.title = element_text(size = 16, face = "bold"))+
          theme(axis.text.x= element_text(color="black", size = 16))+ theme(axis.text.y= element_text(color="black", size = 16)))
  write.csv(resko@result, paste0(names(myDEGs)[i],"_downregulated_KEGG_Enrichment.csv"))
}
dev.off()
