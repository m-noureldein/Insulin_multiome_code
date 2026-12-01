
DefaultAssay(combined3) <- "ATAC"
InsRes <- c("Crk","Crkl","Eif4e","Foxo1","Inpp5a","Insr","Irs1","Irs2",
            "Mapk8","Phka2","Pik3cb","Ppp1cc","Prkacb","Prkag1","Rapgef1","Rhoq","Sh2b2","Shc4")  
# link peaks to genes
combined3 <- LinkPeaks(
  object = combined3,
  peak.assay = "ATAC",
  expression.assay = "SCT",
  genes.use = InsRes
) # Oligos, Microglia, Astrocytes, OPC, monocytes, pericytes, Exc, IN

"Crkl","Foxo1","Inpp5a","Insr","Irs1","Mapk8","Pik3cb","Ppp1cc","Prkacb","Rapgef1","Rhoq","Shc4"

p1 <- CoveragePlot(
  object = combined3,
  region = InsRes[1:9],
  idents = c("MOL_sd", "MOL_hfd"),
  expression.assay = "SCT",
  extend.upstream = 500,
  extend.downstream = 5000,
)
p1

p2 <- CoveragePlot(
  object = combined3,
  region = InsRes[10:18],
  idents = c("MOL_sd", "MOL_hfd"),
  expression.assay = "SCT",
  extend.upstream = 500,
  extend.downstream = 5000,
)
p2


DefaultAssay(combined3) <- "RNA"
Idents(combined3) <- "mol.condition"
pdf("Vln_Insulin.pdf", width=4,height=4)
for(i in InsRes){
  print(VlnPlot(combined3, features=i, idents = c("MOL_sd", "MOL_hfd"),pt.size=1, cols=c("#9f1c20","#282a73"))+ scale_y_continuous(limits = c(0.1,4)))
}
dev.off()
print(VlnPlot(combined3, features=InsRes, idents = c("MOL_sd", "MOL_hfd"),pt.size=1, cols=c("#9f1c20","#282a73")))
VlnPlot(combined3, features=InsRes, idents = c("MOL_sd", "MOL_hfd"),pt.size=1)+ scale_y_continuous(limits = c(0.1,4))
print(VlnPlot(combined3, features=c("Insr"), cols=c("#9f1c20","#282a73"), pt.size=0)+ scale_y_continuous(limits = c(0.1,4)))
p <-VlnPlot(combined4, features=c("Slc16a1"), cols=c("#9f1c20","#282a73"), pt.size=0)+ scale_y_continuous(limits = c(0.1,4))
x <- p[[1]]$data
x <- x[x$Slc16a1>0.1,]
summary(x$Slc16a1[x$ident=="MOL_sd"])
summary(x$Slc16a1[x$ident=="MOL_hfd"])
print(VlnPlot(combined4, features=c("Slc16a7"), cols=c("#9f1c20","#282a73"), pt.size=0)+ scale_y_continuous(limits = c(0.1,4)))
print(p1)
print(p2)
dev.off()
