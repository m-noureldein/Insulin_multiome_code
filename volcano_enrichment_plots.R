# Import all DEG tables in a folder into a list
setwd("/nfs/turbo/umms-efeldman/mnoureld/Multiome_signac/DEG_tables")
temp = list.files(pattern="\\.csv$")
myDEGs = lapply(temp, read.csv)
names(myDEGs) <- temp
names(myDEGs) <- gsub("_MAST_batch.csv", "", names(myDEGs))
setwd("/nfs/turbo/umms-efeldman/mnoureld/Multiome_signac/")

library(ggplot2)
library(ggrepel)
pdf("volcano_plots.pdf", height = 7, width=7)
for(i in 1:length(myDEGs)){
  de_results <- myDEGs[[i]]
  de_results$Color <- "NS or FC < 0.1"
  de_results$Color[de_results$FDR < 0.05 & de_results$coef >0.1] <- "UP P < 0.05"
  de_results$Color[de_results$FDR < 0.05 & de_results$coef < -0.1] <- "DOWN P < 0.05"
  de_results$Color[abs(de_results$coef) < 0.1 | de_results$FDR > 0.05] <- "NS or FC < 0.1"
  de_results$Color <- factor(de_results$Color,levels = c("NS or FC < 0.1", "UP P < 0.05", "DOWN P < 0.05"))
  de_results$Size <- 1
  de_results$Size[de_results$FDR < 0.05 & abs(de_results$coef) >0.1] <- 1.2
  de_results$Size[abs(de_results$coef) < 0.1 | de_results$FDR > 0.05] <- 1
  de_results$Size[which.max(de_results$Pr..Chisq.)] <- 5
  # pick top genes for either side of volcano to label
  # order genes for convenience:
  de_results$invert_P <- (-log10(de_results$FDR)) * sign(de_results$coef)
  top_g <- c()
  top_g <- c(top_g,
             de_results[, 'primerid'][order(de_results[, 'invert_P'], decreasing = TRUE)[1:10]],
             de_results[, 'primerid'][order(de_results[, 'invert_P'], decreasing = FALSE)[1:10]])
  
  top_g <- gsub(",.*","",top_g)
  # Graph de_results
  print(ggplot(de_results,
               aes(x = coef, y = -log10(FDR),
                   color = Color, label = primerid)) +
          geom_vline(xintercept = c(0.1, -0.1), lty = "dashed") +
          geom_hline(yintercept = -log10(0.05), lty = "dashed") +
          geom_point(aes(alpha = as.factor(Color), size = Size)) +
          labs(x = "log2(FC)",
               y = "Significance, -log10(FDR)",
               color = "Significance") +
          scale_color_manual(values = c(`DOWN P < 0.05` = "#6e9e34",
                                        `UP P < 0.05` = "#0000ff",
                                        `NS or FC < 0.1` = "grey20",
                                        guide = guide_legend(override.aes = list(size = 3)))) +
          scale_alpha_manual(values=c(0.1,1,1), guide=F)+
          scale_y_continuous(expand = expansion(mult = c(0,0.05))) +
          geom_text_repel(data = subset(de_results, primerid %in% top_g & Color %in% c('UP P < 0.05', "DOWN P < 0.05")),
                          size = 5, point.padding = 0.15, color = "black",
                          min.segment.length = .1, box.padding = .2, lwd = 2,
                          max.overlaps = 50) +
          theme_bw(base_size = 16) +
          theme(legend.position = "bottom")+
          theme(legend.position="bottom", legend.box="vertical", legend.margin=margin())+
          ggtitle(paste0(names(myDEGs)[i]," HFD versus SD")))
}
dev.off()



library(biomaRt)
library(dplyr)
library(curl)
library(httr)
# Create a connection to the Ensembl database
## If it gives it a time-out error, just try it again and again
ensembl <- useMart(biomart = "ensembl", dataset="mmusculus_gene_ensembl")
# Define attributes to map (Ensembl ID to gene symbol)
attributes <- c("external_gene_name", "description")
# Get the mapping table
mapping <- getBM(attributes, mart = ensembl)

myDEGs2 <- list()
for(i in 1:length(myDEGs)){
  result <- myDEGs[[i]]
  result$primerid <- as.character(result$primerid)
  result$primerid <- sub("[.][0-9]*","",result$primerid)
  result$Description <- mapping$description[match(result$primerid, mapping$external_gene_name)]
  result$Description <- gsub("[[].*","",result$Description)
  result <- result[,-1]
  names(result) <- c("Gene","p_val","log2FC","FDR","Description")
  result <-result[,c("Gene","p_val","log2FC","FDR","Description")]
  result <-result[result$p_val<0.05,]
  write.csv(result, paste0(names(myDEGs)[i],"_batch_DEGs_MAST_NoBatch.csv"))
  myDEGs2[[i]] <- result
  names(myDEGs2)[i]<-names(myDEGs)[i]
}

library(richR)
mmuko <- buildAnnot(species = "mouse",keytype="SYMBOL", anntype = "KEGG", builtin=FALSE)
mmuko <- readRDS("mmuko24.rds")

df_list <- list()
df_list_d <- list()
pdf("enrichment_plots2.pdf", height = 8, width=11)
for(i in 1:length(myDEGs2)){
  de_results <- myDEGs2[[i]]
  de_results <- de_results[de_results$p_val<0.05,]
  gene <- de_results$Gene[de_results$log2FC>0]
  resko<-richKEGG(gene,mmuko,pvalue=0.05, builtin = FALSE)
  print(ggbar(resko,top = 20,usePadj = F)+ theme_classic()+ scale_fill_gradient(low="#d3d2ff", high = "#1507ff")+
          ggtitle(paste0(names(myDEGs)[i]," Upregulated KEGG Enrichment"))+
          theme(plot.title = element_text(size = 16, face = "bold"))+
          theme(axis.text.x= element_text(color="black", size = 16))+ theme(axis.text.y= element_text(color="black", size = 16)))
  write.csv(resko@result, paste0(names(myDEGs2)[i],"_Upregulated_KEGG_Enrichment.csv"))
  df_list[[i]]<-resko@result[,c(2,5)]
  colnames(df_list[[i]])<-c("pathway", paste0(names(myDEGs)[i],"_Upregulated"))
  gene <- de_results$Gene[de_results$log2FC<0]
  resko<-richKEGG(gene,mmuko,pvalue=0.05, builtin = FALSE)
  print(ggbar(resko,top = 20,usePadj = F)+ theme_classic()+ scale_fill_gradient(low="#edf5e3", high = "#6e9e34")+
          ggtitle(paste0(names(myDEGs)[i]," downregulated KEGG Enrichment"))+
          theme(plot.title = element_text(size = 16, face = "bold"))+
          theme(axis.text.x= element_text(color="black", size = 16))+ theme(axis.text.y= element_text(color="black", size = 16)))
  write.csv(resko@result, paste0(names(myDEGs)[i],"_downregulated_KEGG_Enrichment.csv"))
  df_list_d[[i]]<-resko@result[,c(2,5)]
  colnames(df_list_d[[i]])<-c("pathway", paste0(names(myDEGs2)[i],"_Downregulated"))
}
dev.off()

library(pheatmap)
df1 <-Reduce(function(x, y) merge(x, y, all=TRUE), df_list)
df1[is.na(df1)]<-1
rownames(df1)<-df1[,1]
df1<-df1[,-1]
df1<- -log10(df1)
df1<-df1[order(-rowSums(df1)),]
cols <- colorRampPalette(c("white", "#1507ff"))(50) 
pheatmap(df1[1:50,], color= cols)
write.csv(df1, "Heatmap_Up_KEGG_pathways.csv")

df1 <-Reduce(function(x, y) merge(x, y, all=TRUE), df_list_d)
df1[is.na(df1)]<-1
rownames(df1)<-df1[,1]
df1<-df1[,-1]
df1<- -log10(df1)
df1<-df1[order(-rowSums(df1)),]
cols <- colorRampPalette(c("white", "#6e9e34"))(50) 
pheatmap(df1[1:50,], color= cols)
write.csv(df1, "Heatmap_Down_KEGG_pathways.csv")


library(reshape2)
library(igraph)
library(cowplot)
library(ggplot2)
library(ggrepel)

pdf("all_new_network_plots2.pdf", width=11, height=11)
for(k in 1:length(myDEGs2)){
  de_results <- myDEGs2[[k]]
  de_results <- de_results[de_results$p_val<0.05,]
  gene <- de_results$Gene[de_results$log2FC>0]
  resko<-richKEGG(gene,mmuko,pvalue=0.05, builtin = FALSE)
  object <- resko
  if(nrow(object) <= 56) {
    object <- object[,]
    tt<-nrow(object)
  } else {
    object <- object[1:56, ]
    tt<-56
  }
  gene_p <- rep(1, length(gene))
  names(gene_p) <- gene
  pvalue<- -log10(object$Padj)
  names(pvalue) <- rownames(object)
  go2gen <- strsplit(x = as.vector(object$GeneID), split = ',')
  names(go2gen) <- rownames(object)
  gen2go <- reverseList(go2gen)
  golen <- object$Significant
  names(golen) <- rownames(object)
  gen2golen <- lapply(gen2go, function(x) golen[x])
  gen2gosum <- lapply(gen2golen, function(x) sum(x)/x)
  gen2res <- lapply(gen2gosum, function(x) x/sum(x))
  id <- rownames(object)
  n = nrow(object)
  w <- matrix(NA, nrow = n, ncol = n)
  colnames(w) <- rownames(w) <- rownames(object)
  for (i in 1:n) {
    ni <- id[i]
    for (j in i:n) {
      nj <- id[j]
      genein = intersect(go2gen[[ni]], go2gen[[nj]])
      geneup <- sum(gene_p[genein] * unlist(lapply(lapply(gen2res[genein],
                                                          "[", c(ni, nj)), sum)))
      genei <- setdiff(go2gen[[ni]], go2gen[[nj]])
      genej <- setdiff(go2gen[[nj]], go2gen[[ni]])
      geneid <- sum(gene_p[genei] * unlist(lapply(lapply(gen2res[genei],
                                                         "[", ni), sum)))
      genejd <- sum(gene_p[genej] * unlist(lapply(lapply(gen2res[genej],
                                                         "[", nj), sum)))
      gened <- geneup + geneid + genejd
      w[i, j] <- geneup/gened
    }
  }
  colnames(w) <- rownames(w) <- object$Term
  names(pvalue) = object$Term
  rownames(object)<-object$Term
  wn <- melt(w, as.is = TRUE)
  wn <- wn[wn[, 1] != wn[, 2], ]
  wn <- wn[!is.na(wn[, 3]), ]
  wn <- wn[wn[, 3] > 0, ]
  g <- graph.data.frame(wn[, -3], directed = F)
  E(g)$width = sqrt(wn[, 3] * 5)
  pvalue = pvalue[V(g)$name]
  idx <- unlist(sapply(V(g)$name, function(x) which(x == object$Term)))
  .color_scale <- function(c1="pink", c2="red") { #modified from DOSE
    pal <- colorRampPalette(c(c1, c2))
    colors <- pal(200)
    return(colors)
  }
  cols <- .color_scale("#d3d2ff", "#1507ff")
  .getIdx <- function(v, MIN, MAX) { #modified from DOSE
    intervals <- seq(MIN, MAX, length.out=200)
    max(which(intervals <= v))
  }
  V(g)$color <- cols[sapply(pvalue, .getIdx, min(pvalue), max(pvalue))]
  if(sum(wn[,3]>0.01)>=1){
    g <- igraph::delete.edges(g, E(g)[wn[, 3] < 0.01])
  }
  gs <- object$Significant
  names(gs) <- object$Term
  V(g)$size <- gs[V(g)$name]/10
  node.shape <- NULL
  shape=rep(20,length(V(g)$name))
  names(shape)<-V(g)$name
  shape[names(node.shape)]<-"s"
  node.shape <- shape
  node.alpha=1
  
  p1 <-GGally::ggnet2(g, color = V(g)$color, size = V(g)$size,mode="fruchtermanreingold",
                      edge.size = E(g)$width/20,node.shape=node.shape,node.alpha=node.alpha)+
    geom_text_repel(label = V(g)$name,size=4,segment.size=0.2,color="black")+
    theme(legend.position = "None")+ ggtitle(paste0("Network Plot of KEGG Enriched Pathways of Upregulated DEGs of ", names(myDEGs2)[k]))+
    theme(plot.title = element_text(size = 16, face = "bold"))
  legend <- cowplot::get_legend(ggbar(resko,top = tt,usePadj = T, low="#d3d2ff", high="#1507ff"))
  print(plot_grid(p1, legend, ncol = 2, rel_widths = c(3/4, 1/4)))
  de_results <- myDEGs2[[k]]
  de_results <- de_results[de_results$p_val<0.05,]
  gene <- de_results$Gene[de_results$log2FC<0]
  resko<-richKEGG(gene,mmuko,pvalue=0.05, builtin = FALSE)
  object <- resko
  if(nrow(object) <= 56) {
    object <- object[,]
    tt<-nrow(object)
  } else {
    object <- object[1:56, ]
    tt<-56
  }
  gene_p <- rep(1, length(gene))
  names(gene_p) <- gene
  pvalue<- -log10(object$Padj)
  names(pvalue) <- rownames(object)
  go2gen <- strsplit(x = as.vector(object$GeneID), split = ',')
  names(go2gen) <- rownames(object)
  gen2go <- reverseList(go2gen)
  golen <- object$Significant
  names(golen) <- rownames(object)
  gen2golen <- lapply(gen2go, function(x) golen[x])
  gen2gosum <- lapply(gen2golen, function(x) sum(x)/x)
  gen2res <- lapply(gen2gosum, function(x) x/sum(x))
  id <- rownames(object)
  n = nrow(object)
  w <- matrix(NA, nrow = n, ncol = n)
  colnames(w) <- rownames(w) <- rownames(object)
  for (i in 1:n) {
    ni <- id[i]
    for (j in i:n) {
      nj <- id[j]
      genein = intersect(go2gen[[ni]], go2gen[[nj]])
      geneup <- sum(gene_p[genein] * unlist(lapply(lapply(gen2res[genein],
                                                          "[", c(ni, nj)), sum)))
      genei <- setdiff(go2gen[[ni]], go2gen[[nj]])
      genej <- setdiff(go2gen[[nj]], go2gen[[ni]])
      geneid <- sum(gene_p[genei] * unlist(lapply(lapply(gen2res[genei],
                                                         "[", ni), sum)))
      genejd <- sum(gene_p[genej] * unlist(lapply(lapply(gen2res[genej],
                                                         "[", nj), sum)))
      gened <- geneup + geneid + genejd
      w[i, j] <- geneup/gened
    }
  }
  colnames(w) <- rownames(w) <- object$Term
  names(pvalue) = object$Term
  rownames(object)<-object$Term
  wn <- melt(w, as.is = TRUE)
  wn <- wn[wn[, 1] != wn[, 2], ]
  wn <- wn[!is.na(wn[, 3]), ]
  wn <- wn[wn[, 3] > 0, ]
  g <- graph.data.frame(wn[, -3], directed = F)
  E(g)$width = sqrt(wn[, 3] * 5)
  pvalue = pvalue[V(g)$name]
  idx <- unlist(sapply(V(g)$name, function(x) which(x == object$Term)))
  .color_scale <- function(c1="pink", c2="red") { #modified from DOSE
    pal <- colorRampPalette(c(c1, c2))
    colors <- pal(200)
    return(colors)
  }
  cols <- .color_scale("#edf5e3", "#6e9e34")
  .getIdx <- function(v, MIN, MAX) { #modified from DOSE
    intervals <- seq(MIN, MAX, length.out=200)
    max(which(intervals <= v))
  }
  V(g)$color <- cols[sapply(pvalue, .getIdx, min(pvalue), max(pvalue))]
  if(sum(wn[,3]>0.01)>=1){
    g <- igraph::delete.edges(g, E(g)[wn[, 3] < 0.01])
  }
  gs <- object$Significant
  names(gs) <- object$Term
  V(g)$size <- gs[V(g)$name]/10
  node.shape <- NULL
  shape=rep(20,length(V(g)$name))
  names(shape)<-V(g)$name
  shape[names(node.shape)]<-"s"
  node.shape <- shape
  node.alpha=1
  
  p1 <-GGally::ggnet2(g, color = V(g)$color, size = V(g)$size,mode="fruchtermanreingold",
                      edge.size = E(g)$width/20,node.shape=node.shape,node.alpha=node.alpha)+
    geom_text_repel(label = V(g)$name,size=4,segment.size=0.2,color="black")+
    theme(legend.position = "None")+ ggtitle(paste0("Network Plot of KEGG Enriched Pathways of Downregulated DEGs of ", names(myDEGs2)[k]))+
    theme(plot.title = element_text(size = 16, face = "bold"))
  legend <- cowplot::get_legend(ggbar(resko,top = tt,usePadj = T, low="#edf5e3", high = "#6e9e34"))
  print(plot_grid(p1, legend, ncol = 2, rel_widths = c(3/4, 1/4)))
}
dev.off()
