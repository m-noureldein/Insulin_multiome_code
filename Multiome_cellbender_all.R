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
#remotes::install_github('chris-mcginnis-ucsf/DoubletFinder')
library(DoubletFinder)
   
# Set Options
plan("multicore", workers = 4)
options(future.globals.maxSize = 150000 * 1024^2) # for 150 Gb RAM
  
# Set Working Directory
setwd("/nfs/turbo/umms-efeldman/mnoureld/Multiome_signac")
  
# Annotation of Peaks
## We use this step for integrating ATAC data from multiple samples.
### Get gene annotations for mm10
annotation <- GetGRangesFromEnsDb(ensdb = EnsDb.Mmusculus.v79)
seqlevels(annotation) <- paste0('chr', seqlevels(annotation))
### Read in peak sets
peaks.sd1 <- read.table(
  file = "/nfs/turbo/umms-efeldman/globus/AGC/11028-MN/10x_analysis_11028-MN/Sample_11028-MN-1/atac_peaks.bed",
  col.names = c("chr", "start", "end"))
peaks.hfd1 <- read.table(
  file = "/nfs/turbo/umms-efeldman/globus/AGC/11028-MN/10x_analysis_11028-MN/Sample_11028-MN-2/atac_peaks.bed",
  col.names = c("chr", "start", "end"))
peaks.sd2 <- read.table(
  file = "/nfs/turbo/umms-efeldman/globus/AGC/11045-MN/10x_analysis_11045-MN/Sample_11045-MN-1/atac_peaks.bed",
  col.names = c("chr", "start", "end"))
peaks.hfd2 <- read.table(
  file = "/nfs/turbo/umms-efeldman/globus/AGC/11045-MN/10x_analysis_11045-MN/Sample_11045-MN-2/atac_peaks.bed",
  col.names = c("chr", "start", "end"))
peaks.sd3 <- read.table(
  file = "/nfs/turbo/umms-efeldman/globus/AGC/10442-MN/10x_analysis_10442-MN/Sample_10442-MN-1/atac_peaks.bed",
  col.names = c("chr", "start", "end"))
peaks.hfd3 <- read.table(
  file = "/nfs/turbo/umms-efeldman/globus/AGC/11161-MN/10x_analysis_11161-MN/Sample_11161-MN-1/atac_peaks.bed",
  col.names = c("chr", "start", "end"))
  
### Convert to genomic ranges
gr.sd1 <- makeGRangesFromDataFrame(peaks.sd1)
gr.hfd1 <- makeGRangesFromDataFrame(peaks.hfd1)
gr.sd2 <- makeGRangesFromDataFrame(peaks.sd2)
gr.hfd2 <- makeGRangesFromDataFrame(peaks.hfd2)
gr.sd3 <- makeGRangesFromDataFrame(peaks.sd3)
gr.hfd3 <- makeGRangesFromDataFrame(peaks.hfd3)
  
### Create a unified set of peaks to quantify in each dataset
combined.peaks <- reduce(x = c(gr.sd1, gr.hfd1, gr.sd2, gr.hfd2,gr.sd3, gr.hfd3))
  
### Filter out bad peaks based on length
peakwidths <- width(combined.peaks)
combined.peaks <- combined.peaks[peakwidths  < 10000 & peakwidths > 20]
  
### load metadata
md.sd1 <- read.table(
  file = "/nfs/turbo/umms-efeldman/globus/AGC/11028-MN/10x_analysis_11028-MN/Sample_11028-MN-1/per_barcode_metrics.csv",
  stringsAsFactors = FALSE,
  sep = ",",
  header = TRUE,
  row.names = 1
)[-1, ] # remove the first row

md.hfd1 <- read.table(
  file = "/nfs/turbo/umms-efeldman/globus/AGC/11028-MN/10x_analysis_11028-MN/Sample_11028-MN-2/per_barcode_metrics.csv",
  stringsAsFactors = FALSE,
  sep = ",",
  header = TRUE,
  row.names = 1
)[-1, ]

md.sd2 <- read.table(
  file = "/nfs/turbo/umms-efeldman/globus/AGC/11045-MN/10x_analysis_11045-MN/Sample_11045-MN-1/per_barcode_metrics.csv",
  stringsAsFactors = FALSE,
  sep = ",",
  header = TRUE,
  row.names = 1
)[-1, ] # remove the first row

md.hfd2 <- read.table(
  file = "/nfs/turbo/umms-efeldman/globus/AGC/11045-MN/10x_analysis_11045-MN/Sample_11045-MN-2/per_barcode_metrics.csv",
  stringsAsFactors = FALSE,
  sep = ",",
  header = TRUE,
  row.names = 1
)[-1, ]

md.sd3 <- read.table(
  file = "/nfs/turbo/umms-efeldman/globus/AGC/10442-MN/10x_analysis_10442-MN/Sample_10442-MN-1/per_barcode_metrics.csv",
  stringsAsFactors = FALSE,
  sep = ",",
  header = TRUE,
  row.names = 1
)[-1, ] # remove the first row

md.hfd3 <- read.table(
  file = "/nfs/turbo/umms-efeldman/globus/AGC/11161-MN/10x_analysis_11161-MN/Sample_11161-MN-1/per_barcode_metrics.csv",
  stringsAsFactors = FALSE,
  sep = ",",
  header = TRUE,
  row.names = 1
)[-1, ]
  
### Perform an initial filtering of low count cells
md.sd1 <- md.sd1[md.sd1$is_cell ==1, ]
md.hfd1 <- md.hfd1[md.hfd1$is_cell ==1, ]
md.sd2 <- md.sd2[md.sd2$is_cell ==1, ]
md.hfd2 <- md.hfd2[md.hfd2$is_cell ==1, ]
md.sd3 <- md.sd3[md.sd3$is_cell ==1, ]
md.hfd3 <- md.hfd3[md.hfd3$is_cell ==1, ]
  
### Create fragment objects
frags.sd1 <- CreateFragmentObject(
  path = "/nfs/turbo/umms-efeldman/globus/AGC/11028-MN/10x_analysis_11028-MN/Sample_11028-MN-1/atac_fragments.tsv.gz",
  cells = rownames(md.sd1)
)
frags.hfd1 <- CreateFragmentObject(
  path = "/nfs/turbo/umms-efeldman/globus/AGC/11028-MN/10x_analysis_11028-MN/Sample_11028-MN-2/atac_fragments.tsv.gz",
  cells = rownames(md.hfd1)
)
frags.sd2 <- CreateFragmentObject(
  path = "/nfs/turbo/umms-efeldman/globus/AGC/11045-MN/10x_analysis_11045-MN/Sample_11045-MN-1/atac_fragments.tsv.gz",
  cells = rownames(md.sd2)
)
frags.hfd2 <- CreateFragmentObject(
  path = "/nfs/turbo/umms-efeldman/globus/AGC/11045-MN/10x_analysis_11045-MN/Sample_11045-MN-2/atac_fragments.tsv.gz",
  cells = rownames(md.hfd2)
)
frags.sd3 <- CreateFragmentObject(
  path = "/nfs/turbo/umms-efeldman/globus/AGC/10442-MN/10x_analysis_10442-MN/Sample_10442-MN-1/atac_fragments.tsv.gz",
  cells = rownames(md.sd3)
)
frags.hfd3 <- CreateFragmentObject(
  path = "/nfs/turbo/umms-efeldman/globus/AGC/11161-MN/10x_analysis_11161-MN/Sample_11161-MN-1/atac_fragments.tsv.gz",
  cells = rownames(md.hfd3)
)

sd1.counts <- FeatureMatrix(
  fragments = frags.sd1,
  features = combined.peaks,
  cells = rownames(md.sd1)
)
hfd1.counts <- FeatureMatrix(
  fragments = frags.hfd1,
  features = combined.peaks,
  cells = rownames(md.hfd1)
)
sd2.counts <- FeatureMatrix(
  fragments = frags.sd2,
  features = combined.peaks,
  cells = rownames(md.sd2)
)
hfd2.counts <- FeatureMatrix(
  fragments = frags.hfd2,
  features = combined.peaks,
  cells = rownames(md.hfd2)
)
sd3.counts <- FeatureMatrix(
  fragments = frags.sd3,
  features = combined.peaks,
  cells = rownames(md.sd3)
)
hfd3.counts <- FeatureMatrix(
  fragments = frags.hfd3,
  features = combined.peaks,
  cells = rownames(md.hfd3)
)

## Import RNA counts
# create a Seurat object containing the RNA adata
## Import RNA counts
# create a Seurat object containing the RNA adata
counts1 <- Read_CellBender_h5_Mat("/nfs/turbo/umms-efeldman/mnoureld/11028-MN/snRNA/RNA-results/cellbender/11028-MN-1_GEX-mm10.cellbender_FPR_0.05.h5")
colnames(counts1)<-paste0(colnames(counts1),"-1")
sd1 <- CreateSeuratObject(
  counts = counts1,
  assay = "RNA",
  meta.data = md.sd1
)
sd1$condition <- "sd"
sd1$mouse <- "sd1"

counts2 <- Read_CellBender_h5_Mat("/nfs/turbo/umms-efeldman/mnoureld/11028-MN/snRNA/RNA-results/cellbender/11028-MN-2_GEX-mm10.cellbender_FPR_0.05.h5")
colnames(counts2)<-paste0(colnames(counts2),"-1")
hfd1 <- CreateSeuratObject(
  counts = counts2,
  assay = "RNA",
  meta.data = md.hfd1
)
hfd1$condition <- "hfd"
hfd1$mouse <- "hfd1"

counts3 <- Read_CellBender_h5_Mat("/nfs/turbo/umms-efeldman/mnoureld/10442-MN-final/snRNA/RNA-results/cellbender/10442-MN_GEX-mm10.cellbender_FPR_0.05.h5")
colnames(counts3)<-paste0(colnames(counts3),"-1")
sd3 <- CreateSeuratObject(
  counts = counts3,
  assay = "RNA",
  meta.data = md.sd3
)
sd3$condition <- "sd"
sd3$mouse <- "sd3"

counts4 <- Read_CellBender_h5_Mat("/nfs/turbo/umms-efeldman/mnoureld/11161-MN/snRNA/RNA-results/cellbender/11161-MN_GEX-mm10.cellbender_FPR_0.05.h5")
colnames(counts4)<-paste0(colnames(counts4),"-1")
hfd3 <- CreateSeuratObject(
  counts = counts4,
  assay = "RNA",
  meta.data = md.hfd3
)
hfd3$condition <- "hfd"
hfd3$mouse <- "hfd3"

counts5 <- Read_CellBender_h5_Mat("/nfs/turbo/umms-efeldman/mnoureld/11045-MN/snRNA/RNA-results/cellbender/11045-MN-1_GEX-mm10.cellbender_FPR_0.05.h5")
colnames(counts5)<-paste0(colnames(counts5),"-1")
sd2 <- CreateSeuratObject(
  counts = counts5,
  assay = "RNA",
  meta.data = md.sd2
)
sd2$condition <- "sd"
sd2$mouse <- "sd2"

counts6 <-  Read_CellBender_h5_Mat("/nfs/turbo/umms-efeldman/mnoureld/11045-MN/snRNA/RNA-results/cellbender/11045-MN-2_GEX-mm10.cellbender_FPR_0.05.h5")
colnames(counts6)<-paste0(colnames(counts6),"-1")
hfd2 <- CreateSeuratObject(
  counts = counts6,
  assay = "RNA",
  meta.data = md.hfd2
)
hfd2$condition <- "hfd"
hfd2$mouse <- "hfd2"

sd1$truecells <-rownames(sd1@meta.data) %in% md.sd1$gex_barcode
sd1 <- subset(sd1, truecells==TRUE)
sd2$truecells <-rownames(sd2@meta.data) %in% md.sd2$gex_barcode
sd2 <- subset(sd2, truecells==TRUE)
sd3$truecells <-rownames(sd3@meta.data) %in% md.sd3$gex_barcode
sd3 <- subset(sd3, truecells==TRUE)
hfd1$truecells <-rownames(hfd1@meta.data) %in% md.hfd1$gex_barcode
hfd1 <- subset(hfd1, truecells==TRUE)
hfd2$truecells <-rownames(hfd2@meta.data) %in% md.hfd2$gex_barcode
hfd2 <- subset(hfd2, truecells==TRUE)
hfd3$truecells <-rownames(hfd3@meta.data) %in% md.hfd3$gex_barcode
hfd3 <- subset(hfd3, truecells==TRUE)


sd1[["ATAC"]] <- CreateChromatinAssay(sd1.counts, fragments = frags.sd1,annotation= annotation)
hfd1[["ATAC"]] <- CreateChromatinAssay(hfd1.counts, fragments = frags.hfd1,annotation= annotation)
sd2[["ATAC"]] <- CreateChromatinAssay(sd2.counts, fragments = frags.sd2,annotation= annotation)
hfd2[["ATAC"]] <- CreateChromatinAssay(hfd2.counts, fragments = frags.hfd2,annotation= annotation)
sd3[["ATAC"]] <- CreateChromatinAssay(sd3.counts, fragments = frags.sd3,annotation= annotation)
hfd3[["ATAC"]] <- CreateChromatinAssay(hfd3.counts, fragments = frags.hfd3,annotation= annotation)

combined2 <- merge(
  x = sd1,
  y = list(hfd1, sd2, hfd2, sd3, hfd3),
  add.cell.ids = c("sd1", "hfd1", "sd2", "hfd2", "sd3", "hfd3")
)
combined2

DefaultAssay(combined2) <- "ATAC"
## Calculations of Nucleosome Signal and TSS enrichment
combined2 <- NucleosomeSignal(combined2)
combined2 <- TSSEnrichment(combined2)

saveRDS(combined2, "combined_cellbender.rds")
combined2 <- readRDS("combined_cellbender.rds")

DefaultAssay(combined2)<-"RNA"
combined2[["percent.mt"]] <- PercentageFeatureSet(combined2, pattern = "^mt-")

DefaultAssay(combined2)<-"ATAC"
DensityScatter(combined2, x = 'nCount_ATAC', y = 'TSS.enrichment', log_x = TRUE, quantiles = TRUE)
VlnPlot(
  object = combined2,
  features = c("nCount_RNA", "nCount_ATAC", "TSS.enrichment", "nucleosome_signal"),
  ncol = 4,
  pt.size = 0
)
DefaultAssay(combined2)<-"RNA"
VlnPlot(combined2,features = "percent.mt",pt.size = 0.1)

# filter out low quality cells
combined2 <- subset(
  x = combined2,
  subset = nCount_ATAC < 100000 &
    nCount_RNA < 25000 &
    nCount_ATAC > 515 &
    nCount_RNA > 300 &
    percent.mt < 5 &
    nucleosome_signal < 2 &
    TSS.enrichment > 1
)
combined2

DefaultAssay(combined2) <- "RNA"
combined2 <- SCTransform(combined2)
combined2 <- RunPCA(combined2)

DefaultAssay(combined2) <- "ATAC"
combined2 <- FindTopFeatures(combined2, min.cutoff = 5)
combined2 <- RunTFIDF(combined2)
combined2 <- RunSVD(combined2)

saveRDS(combined2, "processed.combined.rds")
# build a joint neighbor graph using both assays
combined2 <- FindMultiModalNeighbors(
  object = combined2,
  reduction.list = list("pca", "lsi"), 
  dims.list = list(1:50, 2:40),
  modality.weight.name = "RNA.weight",
  verbose = TRUE
)

# build a joint UMAP visualization
combined2 <- RunUMAP(
  object = combined2,
  nn.name = "weighted.nn",
  assay = "RNA",
  verbose = TRUE
)

DimPlot(combined2, label = TRUE, repel = TRUE, reduction = "umap") + NoLegend()

DefaultAssay(combined2) <- "ATAC"
combined2<- FindNeighbors(object = combined2, reduction = 'lsi', dims = 2:50)
future.seed=TRUE
combined2 <- FindClusters(object = combined2, algorithm = 3,resolution = 1.2, verbose = FALSE)

# first compute the GC content for each peak
combined2 <- RegionStats(combined2, genome = BSgenome.Mmusculus.UCSC.mm10)

DimPlot(combined2, group.by="seurat_clusters",label = TRUE, repel = TRUE, reduction = "umap") + NoLegend()
DimPlot(combined2, group.by="seurat_clusters",split.by="mouse",label = TRUE, repel = TRUE, reduction = "umap") + NoLegend()


Idents(combined2) <- "seurat_clusters"
DefaultAssay(combined2) <- "SCT"
combined2 <- PrepSCTFindMarkers(combined2, assay="SCT", verbose=TRUE)
all.markers <- FindAllMarkers(combined2)
all.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  slice_head(n = 10) %>%
  ungroup() -> top10

all.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  slice_head(n = 2) %>%
  ungroup() -> top2

genes<-unique(top2$gene)
DotPlot(combined2, features = genes)+ theme(axis.text.x = element_text(size=5, angle = 45, vjust = 1, hjust=1))

Idents(combined2)<-"seurat_clusters"
VlnPlot(combined2, features=c("percent.mt", "nFeature_RNA"))

saveRDS(combined2, "combined_cellbender_filtered_UMAP.rds")
combined2 <- readRDS("combined_cellbender_filtered_UMAP.rds")

combined2 <- subset(
  x = combined2,
  subset = seurat_clusters == 3,
  invert=TRUE
)

combined2 <- subset(
  x = combined2,
  subset = seurat_clusters == 52,
  invert=TRUE
)

combined2 <- RunPCA(combined2)
combined2 <- FindMultiModalNeighbors(
  object = combined2,
  reduction.list = list("pca", "lsi"), 
  dims.list = list(1:50, 2:40),
  modality.weight.name = "RNA.weight",
  verbose = TRUE
)
combined2 <- RunUMAP(
  object = combined2,
  nn.name = "weighted.nn",
  assay = "RNA",
  verbose = TRUE
)
DefaultAssay(combined2) <- "ATAC"
combined2<- FindNeighbors(object = combined2, reduction = 'lsi', dims = 2:50)
future.seed=TRUE
combined2 <- FindClusters(object = combined2, algorithm = 3,resolution = 1.2, verbose = FALSE)


# Doublet Detection
## pK Identification (no ground-truth) 
DefaultAssay(combined2)<-"SCT"
sweep.res.list_hippo <- paramSweep(combined2, PCs = 1:50, sct = TRUE)
sweep.stats_hippo <- summarizeSweep(sweep.res.list_hippo, GT = FALSE)
bcmvn_hippo <- find.pK(sweep.stats_hippo)

## Homotypic Doublet Proportion Estimate 
homotypic.prop <- modelHomotypic(combined2$seurat_clusters)           
nExp_poi <- round(0.075*nrow(combined2@meta.data))  ## Assuming 7.5% doublet formation rate - tailor for your dataset
nExp_poi.adj <- round(nExp_poi*(1-homotypic.prop))

## Run DoubletFinder with varying classification stringencies 
combined3 <- doubletFinder(combined2, PCs = 1:50, pN = 0.25, pK = 0.22, 
                           nExp = nExp_poi, reuse.pANN = FALSE, sct = TRUE)
names(combined3@meta.data)

p1 <-DimPlot(combined3, group.by="seurat_clusters",label = TRUE, split.by= "DF.classifications_0.25_0.22_3917", repel = TRUE, reduction = "umap") + NoLegend()
p2 <-DimPlot(combined3, group.by="DF.classifications_0.25_0.22_3917",label = TRUE, repel = TRUE, reduction = "umap") + NoLegend()
p1+p2
FeaturePlot(combined3, reduction= "umap",features="nFeature_RNA", split.by = "DF.classifications_0.25_0.22_3917")

Idents(combined3) <- "seurat_clusters"
DefaultAssay(combined3) <- "SCT"
combined3 <- PrepSCTFindMarkers(combined3, assay="SCT", verbose=TRUE)
all.markers <- FindAllMarkers(combined3)
all.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  slice_head(n = 10) %>%
  ungroup() -> top10

all.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  slice_head(n = 3) %>%
  ungroup() -> top3

DefaultAssay(combined3)<-"SCT"
genes<-unique(top3$gene)
DotPlot(combined2, features = genes)+ theme(axis.text.x = element_text(size=5, angle = 45, vjust = 1, hjust=1))

combined3 <- subset(
  x = combined3,
  subset = seurat_clusters == 34,
  invert=TRUE
)

combined3 <- RunPCA(combined3)
combined3 <- FindMultiModalNeighbors(
  object = combined3,
  reduction.list = list("pca", "lsi"), 
  dims.list = list(1:50, 2:40),
  modality.weight.name = "RNA.weight",
  verbose = TRUE
)
combined3 <- RunUMAP(
  object = combined3,
  nn.name = "weighted.nn",
  assay = "RNA",
  verbose = TRUE
)
DefaultAssay(combined3) <- "ATAC"
combined3<- FindNeighbors(object = combined3, reduction = 'lsi', dims = 2:50)
future.seed=TRUE
combined3 <- FindClusters(object = combined3, algorithm = 3,resolution = 0.8, verbose = FALSE)

saveRDS(combined3, "combined_nodoublet_filtered.rds")
combined3<-readRDS("combined_nodoublet_filtered.rds")

devtools::install_github('immunogenomics/presto', force=TRUE)
Idents(combined3) <- "annotations"
DefaultAssay(combined3) <- "SCT"
combined3 <- PrepSCTFindMarkers(combined3, assay="SCT", verbose=TRUE)
all.markers <- FindAllMarkers(combined3)
all.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  slice_head(n = 20) %>%
  ungroup() -> top10

all.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  slice_head(n = 3) %>%
  ungroup() -> top3

genes<-unique(top3$gene)

combined3$annotations <- NA
combined3$annotations[combined3$seurat_clusters == 0] <- "DG Neu1" # Adarb2, Sema5a, Stxbp6, Glis3, Dgkh, Prox1, #https://singlecell.broadinstitute.org/single_cell/study/SCP1/-single-nucleus-rna-seq-of-cell-diversity-in-the-adult-mouse-hippocampus-snuc-seq?genes=Gm10754%2CNell1%2CCntnap5c%2CMan1a%2CNdst3&heatmapFit=both#study-visualize
combined3$annotations[combined3$seurat_clusters == 1] <- "DG Neu2" # Adarb2, Sema5a, Stxbp6, Glis3, Dgkh, Prox1, #https://singlecell.broadinstitute.org/single_cell/study/SCP1/-single-nucleus-rna-seq-of-cell-diversity-in-the-adult-mouse-hippocampus-snuc-seq?genes=Gm10754%2CNell1%2CCntnap5c%2CMan1a%2CNdst3&heatmapFit=both#study-visualize
combined3$annotations[combined3$seurat_clusters == 2] <- "DG Neu3" # Adarb2, Sema5a, Stxbp6, Glis3, Dgkh, Prox1, #https://singlecell.broadinstitute.org/single_cell/study/SCP1/-single-nucleus-rna-seq-of-cell-diversity-in-the-adult-mouse-hippocampus-snuc-seq?genes=Gm10754%2CNell1%2CCntnap5c%2CMan1a%2CNdst3&heatmapFit=both#study-visualize
combined3$annotations[combined3$seurat_clusters == 3] <- "CA1 Neu1" # Nell1, Gm10754, Cntnap5c (low), Man1a #https://singlecell.broadinstitute.org/single_cell/study/SCP1/-single-nucleus-rna-seq-of-cell-diversity-in-the-adult-mouse-hippocampus-snuc-seq?genes=Gm10754%2CNell1%2CCntnap5c%2CMan1a%2CNdst3&heatmapFit=both#study-visualize
combined3$annotations[combined3$seurat_clusters == 4] <- "MOL1" # Myrf, Plp1, Mbp, Enp22, Neat1, Mobp, Trf, Nkx2-2 (to differentiate MOL clusters)
combined3$annotations[combined3$seurat_clusters == 5] <- "MOL2" 
combined3$annotations[combined3$seurat_clusters == 6] <- "CA1 Neu2" # Nell1, Gm10754, Cntnap5c (low), Man1a #https://singlecell.broadinstitute.org/single_cell/study/SCP1/-single-nucleus-rna-seq-of-cell-diversity-in-the-adult-mouse-hippocampus-snuc-seq?genes=Gm10754%2CNell1%2CCntnap5c%2CMan1a%2CNdst3&heatmapFit=both#study-visualize
combined3$annotations[combined3$seurat_clusters == 7] <- "Ast" # Gja1, Slc1a3, Atp1a2
combined3$annotations[combined3$seurat_clusters == 8] <- "DG Neu4" # Adarb2, Sema5a, Stxbp6, Glis3, Dgkh, Prox1, #https://singlecell.broadinstitute.org/single_cell/study/SCP1/-single-nucleus-rna-seq-of-cell-diversity-in-the-adult-mouse-hippocampus-snuc-seq?genes=Gm10754%2CNell1%2CCntnap5c%2CMan1a%2CNdst3&heatmapFit=both#study-visualize
combined3$annotations[combined3$seurat_clusters == 9] <- "MOL3" # Plp1, Mbp, Enp22, Neat1, Mobp, Trf, Nkx2-2 (to differentiate MOL clusters)
combined3$annotations[combined3$seurat_clusters == 10] <- "MOL4" # Plp1, Mbp, Enp22, Neat1, Mobp, Trf, Nkx2-2 (to differentiate MOL clusters)
combined3$annotations[combined3$seurat_clusters == 11] <- "MOL5" # Plp1, Mbp, Enp22, Neat1, Mobp, Trf, Nkx2-2 (to differentiate MOL clusters)
combined3$annotations[combined3$seurat_clusters == 12] <- "CA3 Neu1" # Nectin3, Slit2
combined3$annotations[combined3$seurat_clusters == 13] <- "Ex Neu1" #Vwc2l
combined3$annotations[combined3$seurat_clusters == 14] <- "Mic1" #Cx3cr1, P2ry12, Hebb, Tgfbr1 
combined3$annotations[combined3$seurat_clusters == 15] <- "OPC" # Vcan, Sox6, Lhfpl3, Nxph1, Gpr17, Pdgfra, Cspg4
combined3$annotations[combined3$seurat_clusters == 16] <- "Cortical Neu" #Satb2
combined3$annotations[combined3$seurat_clusters == 17] <- "Dlc1 Neu" #Dlc1
combined3$annotations[combined3$seurat_clusters == 18] <- "Etv1 Neu" #Etv1
combined3$annotations[combined3$seurat_clusters == 19] <- "Inh1" #Gad1, Gad2
combined3$annotations[combined3$seurat_clusters == 20] <- "Tshz2 Neu" #Tshz2, Tox
combined3$annotations[combined3$seurat_clusters == 21] <- "Ex Neu2" #Vwc2l
combined3$annotations[combined3$seurat_clusters == 22] <- "IN Pvalb" #Pvalb
combined3$annotations[combined3$seurat_clusters == 23] <- "Mic2" #Cx3cr1, P2ry12, Hebb, Tgfbr1
combined3$annotations[combined3$seurat_clusters == 24] <- "IN Sst" #Sst
combined3$annotations[combined3$seurat_clusters == 25] <- "IN Cntnap4" #Cntnap4, Dlc1
combined3$annotations[combined3$seurat_clusters == 26] <- "Glutamatergic Neu" #Sv2b
combined3$annotations[combined3$seurat_clusters == 27] <- "IN Vip" #Vip
combined3$annotations[combined3$seurat_clusters == 28] <- "Inh2" #Gad1, Gad2
combined3$annotations[combined3$seurat_clusters == 29] <- "Ex Neu3" #Vwc2l
combined3$annotations[combined3$seurat_clusters == 30] <- "Monocytes" #Cd44
combined3$annotations[combined3$seurat_clusters == 31] <- "SPN" #Striatonigral projection neurons # Rarb, Ebf1, Tac1, Rgs9, Chat, Ppp1r1b
combined3$annotations[combined3$seurat_clusters == 32] <- "Pericytes" # Ttr, Pdgfrb, Phldb2, Cped1, Slc6a20a
combined3$annotations[combined3$seurat_clusters == 33] <- "Fibroblasts" # Dcn, C1qtnf7
combined3$annotations[combined3$seurat_clusters == 34] <- "mt_Rnr Neu" #mt_Rnr1, mt-Rnr2
combined3$annotations[combined3$seurat_clusters == 35] <- "Mic3" #Cx3cr1, P2ry12, Hebb, Tgfbr1
combined3$annotations[combined3$seurat_clusters == 36] <- "CG Neu" #Cerebellar Granule, Gabra6
combined3$annotations[combined3$seurat_clusters == 37] <- "CR cells" #Cajal Retzius cells # Calb, Reln, Trp73, Ebf3, Eps8
combined3$annotations[combined3$seurat_clusters == 38] <- "Npsr1 Neu" # Npsr1, Angpt1, Lipm
combined3$annotations[combined3$seurat_clusters == 39] <-"DG Neu5" # Adarb2, Sema5a, Stxbp6, Glis3, Dgkh, Prox1, #https://singlecell.broadinstitute.org/single_cell/study/SCP1/-single-nucleus-rna-seq-of-cell-diversity-in-the-adult-mouse-hippocampus-snuc-seq?genes=Gm10754%2CNell1%2CCntnap5c%2CMan1a%2CNdst3&heatmapFit=both#study-visualize
combined3$annotations[combined3$seurat_clusters == 40] <-"CA3 Neu2" # Mndal,Csf2rb2

Idents(combined3)<- "annotations"
combined3@active.ident <- factor(combined3@active.ident, 
                                 levels=c( "MOL1", "MOL2","MOL3","MOL4","MOL5",
                                           "Mic1","Mic2", "Mic3",
                                           "Ast",
                                           "OPC",
                                           "Monocytes",
                                           "Pericytes",
                                           "Fibroblasts",
                                           "Npsr1 Neu", "Etv1 Neu", 
                                           "DG Neu1","DG Neu2","DG Neu3","DG Neu4", "DG Neu5", 
                                           "Inh1","Inh2",
                                           "IN Pvalb","IN Sst", "IN Vip","IN Cntnap4",
                                           "CG Neu","SPN","CA1 Neu1","CA1 Neu2", 
                                           "CR cells",
                                           "Ex Neu1", "Ex Neu2", "Ex Neu3", 
                                           "CA3 Neu1","CA3 Neu2",
                                            "Glutamatergic Neu", "Cortical Neu",
                                           "Dlc1 Neu", "Tshz2 Neu","mt_Rnr Neu"
                                           ))

genes2 <- c("Mog","Plp1","Mbp","Prr5l","Trf",
           "Hexb","Tgfbr1","Inpp5d",
           "Gja1","Atp1a2","Plpp3",
           "Vcan", "Cspg4","Pdgfra",
           "Cd44",
           "Phldb2", "Cped1",
           "Dcn",
           "Cdh7","Npsr1","Lipm",
           "Etv1", 
           "Glis3","C1ql3",
           "Gad1","Gad2",
           "Pvalb", "Sst",  "Vip", "Cntnap4","Gabra6",
           "Rarb", "Ebf1", "Tac1", "Rgs9", "Ppp1r1b",
           "Gm10754",
          "Ebf3", "Trp73","Vwc2l","Sntb1", "Slit2",
           "Mndal","Csf2rb2", "Sv2b", "Satb2", "Dlc1", "Tshz2", "mt-Rnr1", "mt-Rnr2"
           )

DefaultAssay(combined3)<-"SCT"
DotPlot(combined3, features = genes2)+ theme(axis.text.x = element_text(size=8, angle = 45, vjust = 1, hjust=1))

combined3$category <- NA
combined3$category[combined3$seurat_clusters == 0] <- "DG Neu" # Adarb2, Sema5a, Stxbp6, Glis3, Dgkh, Prox1, #https://singlecell.broadinstitute.org/single_cell/study/SCP1/-single-nucleus-rna-seq-of-cell-diversity-in-the-adult-mouse-hippocampus-snuc-seq?genes=Gm10754%2CNell1%2CCntnap5c%2CMan1a%2CNdst3&heatmapFit=both#study-visualize
combined3$category[combined3$seurat_clusters == 1] <- "DG Neu" # Adarb2, Sema5a, Stxbp6, Glis3, Dgkh, Prox1, #https://singlecell.broadinstitute.org/single_cell/study/SCP1/-single-nucleus-rna-seq-of-cell-diversity-in-the-adult-mouse-hippocampus-snuc-seq?genes=Gm10754%2CNell1%2CCntnap5c%2CMan1a%2CNdst3&heatmapFit=both#study-visualize
combined3$category[combined3$seurat_clusters == 2] <- "DG Neu" # Adarb2, Sema5a, Stxbp6, Glis3, Dgkh, Prox1, #https://singlecell.broadinstitute.org/single_cell/study/SCP1/-single-nucleus-rna-seq-of-cell-diversity-in-the-adult-mouse-hippocampus-snuc-seq?genes=Gm10754%2CNell1%2CCntnap5c%2CMan1a%2CNdst3&heatmapFit=both#study-visualize
combined3$category[combined3$seurat_clusters == 3] <- "CA1 Neu" # Nell1, Gm10754, Cntnap5c (low), Man1a #https://singlecell.broadinstitute.org/single_cell/study/SCP1/-single-nucleus-rna-seq-of-cell-diversity-in-the-adult-mouse-hippocampus-snuc-seq?genes=Gm10754%2CNell1%2CCntnap5c%2CMan1a%2CNdst3&heatmapFit=both#study-visualize
combined3$category[combined3$seurat_clusters == 4] <- "MOL" # Myrf, Plp1, Mbp, Enp22, Neat1, Mobp, Trf, Nkx2-2 (to differentiate MOL clusters)
combined3$category[combined3$seurat_clusters == 5] <- "MOL" 
combined3$category[combined3$seurat_clusters == 6] <- "CA1 Neu" # Nell1, Gm10754, Cntnap5c (low), Man1a #https://singlecell.broadinstitute.org/single_cell/study/SCP1/-single-nucleus-rna-seq-of-cell-diversity-in-the-adult-mouse-hippocampus-snuc-seq?genes=Gm10754%2CNell1%2CCntnap5c%2CMan1a%2CNdst3&heatmapFit=both#study-visualize
combined3$category[combined3$seurat_clusters == 7] <- "Ast" # Gja1, Slc1a3, Atp1a2
combined3$category[combined3$seurat_clusters == 8] <- "DG Neu" # Adarb2, Sema5a, Stxbp6, Glis3, Dgkh, Prox1, #https://singlecell.broadinstitute.org/single_cell/study/SCP1/-single-nucleus-rna-seq-of-cell-diversity-in-the-adult-mouse-hippocampus-snuc-seq?genes=Gm10754%2CNell1%2CCntnap5c%2CMan1a%2CNdst3&heatmapFit=both#study-visualize
combined3$category[combined3$seurat_clusters == 9] <- "MOL" # Plp1, Mbp, Enp22, Neat1, Mobp, Trf, Nkx2-2 (to differentiate MOL clusters)
combined3$category[combined3$seurat_clusters == 10] <- "MOL" # Plp1, Mbp, Enp22, Neat1, Mobp, Trf, Nkx2-2 (to differentiate MOL clusters)
combined3$category[combined3$seurat_clusters == 11] <- "MOL" # Plp1, Mbp, Enp22, Neat1, Mobp, Trf, Nkx2-2 (to differentiate MOL clusters)
combined3$category[combined3$seurat_clusters == 12] <- "CA3 Neu" # Nectin3, Slit2
combined3$category[combined3$seurat_clusters == 13] <- "Ex Neu" #Vwc2l
combined3$category[combined3$seurat_clusters == 14] <- "Mic" #Cx3cr1, P2ry12, Hebb, Tgfbr1 
combined3$category[combined3$seurat_clusters == 15] <- "OPC" # Vcan, Sox6, Lhfpl3, Nxph1, Gpr17, Pdgfra, Cspg4
combined3$category[combined3$seurat_clusters == 16] <- "Ex Neu" #Satb2
combined3$category[combined3$seurat_clusters == 17] <- "Ex Neu" #Dlc1
combined3$category[combined3$seurat_clusters == 18] <- "Ex Neu" #Etv1
combined3$category[combined3$seurat_clusters == 19] <- "Inh" #Gad1, Gad2
combined3$category[combined3$seurat_clusters == 20] <- "Ex Neu" #Tshz2, Tox
combined3$category[combined3$seurat_clusters == 21] <- "Ex Neu" #Vwc2l
combined3$category[combined3$seurat_clusters == 22] <- "Inh" #Pvalb
combined3$category[combined3$seurat_clusters == 23] <- "Mic" #Cx3cr1, P2ry12, Hebb, Tgfbr1
combined3$category[combined3$seurat_clusters == 24] <- "Inh" #Sst
combined3$category[combined3$seurat_clusters == 25] <- "Inh" #Cntnap4, Dlc1
combined3$category[combined3$seurat_clusters == 26] <- "Ex Neu" #Sv2b
combined3$category[combined3$seurat_clusters == 27] <- "Inh" #Vip
combined3$category[combined3$seurat_clusters == 28] <- "Inh" #Gad1, Gad2
combined3$category[combined3$seurat_clusters == 29] <- "Ex Neu" #Vwc2l
combined3$category[combined3$seurat_clusters == 30] <- "Monocytes" #Cd44
combined3$category[combined3$seurat_clusters == 31] <- "Ex Neu" #Striatonigral projection neurons # Rarb, Ebf1, Tac1, Rgs9, Chat, Ppp1r1b
combined3$category[combined3$seurat_clusters == 32] <- "Pericytes" # Ttr, Pdgfrb, Phldb2, Cped1, Slc6a20a
combined3$category[combined3$seurat_clusters == 33] <- "Fibroblasts" # Dcn, C1qtnf7
combined3$category[combined3$seurat_clusters == 34] <- "Ex Neu" #mt_Rnr1, mt-Rnr2
combined3$category[combined3$seurat_clusters == 35] <- "Mic" #Cx3cr1, P2ry12, Hebb, Tgfbr1
combined3$category[combined3$seurat_clusters == 36] <- "Ex Neu" #Cerebellar Granule, Gabra6
combined3$category[combined3$seurat_clusters == 37] <- "Ex Neu" #Cajal Retzius cells # Calb, Reln, Trp73, Ebf3, Eps8
combined3$category[combined3$seurat_clusters == 38] <- "Ex Neu" # Npsr1, Angpt1, Lipm
combined3$category[combined3$seurat_clusters == 39] <-"DG Neu" # Adarb2, Sema5a, Stxbp6, Glis3, Dgkh, Prox1, #https://singlecell.broadinstitute.org/single_cell/study/SCP1/-single-nucleus-rna-seq-of-cell-diversity-in-the-adult-mouse-hippocampus-snuc-seq?genes=Gm10754%2CNell1%2CCntnap5c%2CMan1a%2CNdst3&heatmapFit=both#study-visualize
combined3$category[combined3$seurat_clusters == 40] <-"CA3 Neu" # Mndal,Csf2rb2


DotPlot(combined3, features = genes2)+ 
  scale_color_viridis_c(name = 'log2 (count + 1)')+ 
  theme(axis.text.x = element_text(size=5, angle = 45, vjust = 1, hjust=1))+
  theme(axis.text.y= element_text(size=10))

Idents(combined3) <- "annotations"
DefaultAssay(combined3) <- "SCT"
all.markers <- FindAllMarkers(combined3)
all.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  slice_head(n = 10) %>%
  ungroup() -> top10

all.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  slice_head(n = 3) %>%
  ungroup() -> top3

write.csv(all.markers, "all.markers.csv")
DimPlot(combined3, group.by="annotations",label = TRUE, repel = TRUE, reduction = "umap") + NoLegend()

saveRDS(combined3, "combined_nodoublet_filtered.rds")
combined3<-readRDS("combined_nodoublet_filtered.rds")

DimPlot(combined3, group.by="annotations",label = TRUE, repel = TRUE, reduction = "umap") + NoLegend()+ggtitle("")
p <- DimPlot(combined3, group.by="annotations",label = FALSE, repel = TRUE, reduction = "umap") + NoLegend()+ggtitle("")
LabelClusters(p, id = "annotations",  fontface = "bold")
DimPlot(combined3, group.by="annotations",label = FALSE, split.by = "mouse", repel = TRUE, reduction = "umap") + NoLegend()
DimPlot(combined3, group.by="annotations",label = FALSE, repel = TRUE, reduction = "umap") + NoLegend()

combined3$condition1 <- NA
combined3$condition1[is.na(combined3$condition)] <- "SD"
combined3$condition1[combined3$condition=="hfd"] <- "HFD"
  
combined3$condition1 <- factor(combined3$condition1, levels=c("SD","HFD"))
DimPlot(combined3, group.by="annotations",label = FALSE, split.by = "condition1", repel = TRUE, reduction = "umap") + 
  NoLegend()+ggtitle("")

pdf("fig.pdf", width=11, height=8)
DimPlot(combined3, group.by="annotations",label = TRUE, repel = TRUE, reduction = "umap")
dev.off()

FeaturePlot(combined3, features =  c("Plp1", "Slc16a1"),ncol = 2, reduction = "umap", pt.size = 0.1, min.cutoff = "q10", max.cutoff = "q90")
FeaturePlot(combined3, features =  "Slc16a7", reduction = "umap", pt.size = 0.1, min.cutoff = "q10", max.cutoff = "q90")


library(miloR)
library(SingleCellExperiment)
library(scater)
library(scran)
library(dplyr)
library(patchwork)
#BiocManager::install(c("miloR", "scater", "scran"))

# miloR
DefaultAssay(combined3) <- "SCT"
combined_sce <- as.SingleCellExperiment(combined3)
reducedDim(combined_sce, "PCA", withDimnames=TRUE) <- combined3[['pca']]@cell.embeddings
reducedDim(combined_sce, "UMAP", withDimnames=TRUE) <- combined3[['umap']]@cell.embeddings

combined_milo <- Milo(combined_sce)

combined_milo <- buildGraph(combined_milo, k = 30, d = 50)
combined_milo <- makeNhoods(combined_milo, prop = 0.2, k = 30, d=50, refined = TRUE)
plotNhoodSizeHist(combined_milo)

combined_milo <- countCells(combined_milo, meta.data = data.frame(colData(combined_milo)), 
                            samples="mouse")
combined_design <- data.frame(colData(combined_milo))[,c("mouse", "condition")]
combined_design <- distinct(combined_design)
rownames(combined_design) <- combined_design$mouse
## Reorder rownames to match columns of nhoodCounts(milo)
combined_design <- combined_design[colnames(nhoodCounts(combined_milo)), , drop=FALSE]

combined_design
combined_milo <- calcNhoodDistance(combined_milo, d=50)
rownames(combined_design) <- combined_design$mouse
da_results <- testNhoods(combined_milo, design = ~ condition, design.df = combined_design)
da_results %>% arrange(- SpatialFDR) %>% head()
ggplot(da_results, aes(PValue)) + geom_histogram(bins=50)

saveRDS(combined_milo, "combined_milo.rds")
combined_milo <- readRDS("combined_milo.rds")

combined_milo <- buildNhoodGraph(combined_milo)
plotUMAP(combined_milo)+plotNhoodGraphDA(combined_milo, da_results, alpha=0.05)+
plot_layout(guides="collect")

pt <- table(Idents(combined3), combined3$condition1)
pt <- as.data.frame(pt)
pt$Var1 <- as.character(pt$Var1)
pt <-pt[order(pt$Var1),]
pt$Var3[pt$Var2=="sd"] <- "SD"
pt$Var3[pt$Var2=="hfd"] <- "HFD"

pt$Var3 <- factor(pt$Var3, levels=c("SD","HFD"))

library(RColorBrewer)
install.packages("microViz", repos = c(davidbarnett = "https://david-barnett.r-universe.dev", getOption("repos")))
library(microViz)
ggplot(pt, aes(x = Var2, y = Freq, fill = Var1)) +
  theme_bw(base_size = 15) +
  geom_col(position = "fill", width = 0.5) +
  xlab("Sample") +
  ylab("Proportion") +
  scale_fill_manual(values = distinct_palette(n = NA, pal = "brewerPlus", add = "lightgrey")) +
  theme(legend.title = element_blank())

ggplot(pt, aes(x = Var2, y = Freq, fill = Var1)) +
  theme_bw(base_size = 15) +
  geom_col(position = "fill", width = 0.5, color="black") +
  xlab("Sample") +
  ylab("Proportion") +
  scale_fill_manual(values = cols) +
  xlab("")+
  theme(legend.title = element_blank()) +
  theme(
    axis.text.x = element_text(color="black"),
    axis.text.y = element_text(color="black"),
    axis.ticks = element_line(color = "black"))

BiocManager::install("speckle")

library(speckle)
library(limma)
library(ggplot2)



# Run propeller testing for cell type proportion differences between the two 
# groups
x <-propeller(clusters = combined3$annotations, sample = combined3$mouse, 
          group = combined3$condition)

# Plot cell type proportions
plotCellTypeProps(clusters = combined3$annotations, sample = combined3$condition)

# link peaks to genes
Idents(combined3)<-"annotations"
combined3 <- LinkPeaks(
  object = combined3,
  peak.assay = "ATAC",
  expression.assay = "SCT",
  genes.use = c("Olig2", "Slc16a1")
)

#combined2 <- SortIdents(combined2)
DefaultAssay(combined3)<-"ATAC"
Idents(combined3)<-"condition"
p1 <- CoveragePlot(
  object = combined3,
  region = "Slc16a1",
  features = "Slc16a1",
  expression.assay = "SCT",
  extend.upstream = 500,
  extend.downstream = 10000
)
p1
DefaultAssay(combined3)<-"ATAC"
combined3 <- LinkPeaks(
  object = combined3,
  peak.assay = "ATAC",
  expression.assay = "SCT",
  genes.use = c("Sgk1")
)
Idents(combined3)<-"condition"
p1 <- CoveragePlot(
  object = combined3,
  region = "Sgk1",
  features = "Sgk1",
  expression.assay = "SCT",
  extend.upstream = 500,
  extend.downstream = 500
)
DimPlot(combined3, group.by = "category")+NoLegend()+p1
p1+theme(text = element_text(size = 20))+theme(axis.title.x = element_text(size = 20)) 

Idents(combined3)<-"annotations"
p2 <- CoveragePlot(
  object = combined3,
  region = "Olig2",
  features = "Olig2",
  expression.assay = "SCT",
  extend.upstream = 8000,
  extend.downstream = 5000
)
p2

MOL <- subset(combined3, idents = c("MOL1", "MOL2", "MOL3", "MOL4", "MOL5"))
MOL <- RunPCA(MOL)
MOL <- FindMultiModalNeighbors(
  object = MOL,
  reduction.list = list("pca", "lsi"), 
  dims.list = list(1:50, 2:40),
  modality.weight.name = "RNA.weight",
  verbose = TRUE
)
MOL <- RunUMAP(
  object = MOL,
  nn.name = "weighted.nn",
  assay = "RNA",
  verbose = TRUE
)
DefaultAssay(MOL) <- "ATAC"
MOL<- FindNeighbors(object = MOL, reduction = 'lsi', dims = 2:50)
future.seed=TRUE
MOL <- FindClusters(object = MOL, algorithm = 3,resolution = 0.3, verbose = FALSE)

DimPlot(MOL, reduction = "umap")
Idents(MOL) <- "annotations"
DefaultAssay(MOL) <- "SCT"
MOL <- PrepSCTFindMarkers(MOL, assay="SCT", verbose=TRUE)

all.markers <- FindAllMarkers(MOL, recorrect_umi=FALSE)

all.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  slice_head(n = 10) %>%
  ungroup() -> top10

DimPlot(MOL, group.by=c("seurat_clusters","annotations"),split.by = "condition", label = FALSE, repel = TRUE, reduction = "umap")+ggtitle("")

DimPlot(MOL, group.by=c("seurat_clusters"),split.by = "mouse", label = FALSE, repel = TRUE, reduction = "umap")+ggtitle("")


p <- DimPlot(MOL, group.by="annotations",label = FALSE, repel = TRUE, reduction = "umap") + NoLegend()+ggtitle("")
LabelClusters(p, id = "annotations",  fontface = "bold")

DotPlot(MOL, features = c("Tmeff2", "Ptprd", "Pde4b", "Magi2", "Slc24a2",
                          "Lrp1b", "Nkain2", "Ank2", "Pcdh9"))

DefaultAssay(MOL)<-"RNA"
MOL<-NormalizeData(MOL)

Idents(MOL) <- "condition"
bulk.MOL.de <- FindMarkers(object = MOL, 
                            ident.1 = "hfd", 
                            ident.2 = "sd",
                            test.use = "MAST")


all.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  slice_head(n = 2) %>%
  ungroup() -> top2


Idents(combined3)<-"condition"
p3 <- CoveragePlot(
  object = combined3,
  region = "Glp1r",
  features = "Glp1r",
  expression.assay = "SCT",
  extend.upstream = 8000,
  extend.downstream = 5000
)
p3
patchwork::wrap_plots(p1, p2, ncol = 1)

#List
##DEG analysis with batch correction
BiocManager::install("MAST")
library(MAST)
DefaultAssay(combined3)<-"RNA"
combined3<-NormalizeData(combined3)

combined3$celltype.condition <- paste(combined3$annotations, combined3$condition, sep = "_")
table(combined3$celltype.condition)
Idents(combined3) <- "celltype.condition"
bulk.MOL1.de <- FindMarkers(object = combined3, 
                            ident.1 = "MOL1_hfd", 
                            ident.2 = "MOL1_sd",
                            test.use = "MAST")
bulk.MOL2.de <- FindMarkers(object = combined3, 
                            ident.1 = "MOL2_hfd", 
                            ident.2 = "MOL2_sd",
                            test.use = "MAST")
bulk.MOL3.de <- FindMarkers(object = combined3, 
                            ident.1 = "MOL3_hfd", 
                            ident.2 = "MOL3_sd",
                            test.use = "MAST")
bulk.MOL4.de <- FindMarkers(object = combined3, 
                            ident.1 = "MOL4_hfd", 
                            ident.2 = "MOL4_sd",
                            test.use = "MAST")
bulk.MOL5.de <- FindMarkers(object = combined3, 
                            ident.1 = "MOL5_hfd", 
                            ident.2 = "MOL5_sd",
                            test.use = "MAST")

combined3$mol <- "Not MOL"
combined3$mol[combined3$annotations == "MOL1"] <- "MOL" 
combined3$mol[combined3$annotations == "MOL2"] <- "MOL"
combined3$mol[combined3$annotations == "MOL3"] <- "MOL"
combined3$mol[combined3$annotations == "MOL4"] <- "MOL"
combined3$mol[combined3$annotations == "MOL5"] <- "MOL"

combined3$mol.condition <- paste(combined3$mol, combined3$condition, sep = "_")
table(combined3$mol.condition)
Idents(combined3) <- "mol.condition"
bulk.MOL.bulk <- FindMarkers(object = combined3, 
                             ident.1 = "MOL_hfd", 
                             ident.2 = "MOL_sd",
                             test.use = "MAST")

bulk.MOL1.de$Gene <- rownames(bulk.MOL1.de)
bulk.MOL2.de$Gene <- rownames(bulk.MOL2.de)
bulk.MOL3.de$Gene <- rownames(bulk.MOL3.de)
bulk.MOL4.de$Gene <- rownames(bulk.MOL4.de)
bulk.MOL5.de$Gene <- rownames(bulk.MOL5.de)
bulk.MOL.bulk$Gene <- rownames(bulk.MOL.bulk)

DEGs<-list(bulk.MOL.bulk, bulk.MOL1.de, bulk.MOL2.de, bulk.MOL3.de, bulk.MOL4.de, bulk.MOL5.de)
names(DEGs)<-c("MOL_all","MOL1", "MOL2", "MOL3", "MOL4", "MOL5")

# Volcano Plots
library(ggrepel)
# Graph results
pdf("volcano_plots_MOLs.pdf", height = 8, width=11)
for(i in 1:length(DEGs)){
  DEGs[[i]]$Color <- "NS or FC < 0.5"
  DEGs[[i]]$Color[DEGs[[i]]$p_val < 0.05] <- "P < 0.05"
  DEGs[[i]]$Color[DEGs[[i]]$p_val_adj < 0.05] <- "FDR < 0.05"
  DEGs[[i]]$Color[DEGs[[i]]$p_val_adj < 0.001] <- "FDR < 0.001"
  DEGs[[i]]$Color[abs(DEGs[[i]]$avg_log2FC) < 0.5] <- "NS or FC < 0.5"
  DEGs[[i]]$Color <- factor(DEGs[[i]]$Color,
                            levels = c("NS or FC < 0.5", "P < 0.05",
                                       "FDR < 0.05", "FDR < 0.001"))
  DEGs[[i]]$invert_P <- (-log10(DEGs[[i]]$p_val)) * sign(DEGs[[i]]$avg_log2FC)
  top_g <-c(DEGs[[i]]$Gene[order(DEGs[[i]]$invert_P, decreasing = TRUE)][1:15],
            DEGs[[i]]$Gene[order(DEGs[[i]]$invert_P, decreasing = FALSE)][1:15],
            "Slc16a1", "Slc16a7")
  top_g <- unique(top_g)
  DEGs[[i]] <- DEGs[[i]][, -1*ncol(DEGs[[i]])] # remove invert_P from matrix
  print(ggplot(DEGs[[i]],
         aes(x = avg_log2FC, y = -log10(`p_val`),
             color = Color, label = Gene)) +
    geom_vline(xintercept = c(0.5, -0.5), lty = "dashed") +
    geom_hline(yintercept = -log10(0.05), lty = "dashed") +
    geom_point() +
    labs(x = "Enriched in SD <- log2(FC) -> Enriched in HFD",
         y = "Significance, -log10(P)",
         color = "Significance") +
    scale_color_manual(values = c(`FDR < 0.001` = "dodgerblue",
                                  `FDR < 0.05` = "lightblue",
                                  `P < 0.05` = "orange2",
                                  `NS or FC < 0.5` = "gray"),
                       guide = guide_legend(override.aes = list(size = 4))) +
    scale_y_continuous(expand = expansion(mult = c(0,0.05))) +
    geom_text_repel(data = subset(DEGs[[i]], Gene %in% top_g & Color %in% c('P < 0.05', "FDR < 0.05", "FDR < 0.001")),
                    size = 4, point.padding = 0.15, color = "black",
                    min.segment.length = .1, box.padding = .2, lwd = 2,
                    max.overlaps = 50)+ ylim(c(0,50))+
    theme_bw(base_size = 16) +
    theme(legend.position = "bottom"))
}
dev.off()

library("biomaRt")
library("dplyr")
library(curl)
library(httr)
# Create a connection to the Ensembl database
## If it gives it a time-out error, just try it again and again
ensembl <- useMart(biomart = "ENSEMBL_MART_ENSEMBL",dataset="mmusculus_gene_ensembl")
# Define attributes to map (Ensembl ID to gene symbol)
attributes <- c("external_gene_name", "description")
# Get the mapping table
mapping <- getBM(attributes, mart = ensembl)

for(i in 1:length(DEGs)){
  DEGs[[i]]$Gene <- as.character(DEGs[[i]]$Gene)
  DEGs[[i]]$Gene <- sub("[.][0-9]*","",DEGs[[i]]$Gene)
  DEGs[[i]]$Description <- mapping$description[match(DEGs[[i]]$Gene, mapping$external_gene_name)]
  DEGs[[i]]$Description <- gsub("[[].*","",DEGs[[i]]$Description) 
}

for(i in 1:length(DEGs)){
  x<-DEGs[[i]][,c("Gene","Description","p_val","avg_log2FC","pct.1","pct.2","p_val_adj")]
  rownames(x)<-NULL
  x<-x[x$p_val<0.05,]
  write.csv(x, file=paste0(names(DEGs)[i],"_DEGs.csv"))
}

all.markers$gene <- as.character(all.markers$gene)
all.markers$gene <- sub("[.][0-9]*","",all.markers$gene)
all.markers$Description <- mapping$description[match(all.markers$gene, mapping$external_gene_name)]
all.markers$Description <- gsub("[[].*","",all.markers$Description) 
rownames(all.markers)<-NULL
x<-all.markers[,c("cluster","gene","Description","p_val","avg_log2FC","pct.1","pct.2","p_val_adj")]
x<-x[x$p_val<0.05,]

x$cluster <- factor(x$cluster, levels=c( "MOL1", "MOL2","MOL3","MOL4","MOL5",
                                           "Mic1","Mic2", "Mic3",
                                           "Ast",
                                           "OPC",
                                           "Monocytes",
                                           "Pericytes",
                                           "Fibroblasts",
                                           "Npsr1 Neu", "Etv1 Neu", 
                                           "DG Neu1","DG Neu2","DG Neu3","DG Neu4", "DG Neu5", 
                                           "Inh1","Inh2",
                                           "Pvalb IN","Sst IN", "Vip IN","Cntnap4 IN",
                                           "CG Neu","SPN","CA1 Neu1","CA1 Neu2", 
                                           "CR cells",
                                           "Ex Neu1", "Ex Neu2", "Ex Neu3", 
                                           "CA3 Neu1","CA3 Neu2",
                                           "Glutamatergic Neu", "Cortical Neu",
                                           "Dlc1 Neu", "Tshz2 Neu","mt_Rnr Neu"
                                 ))
x<-x[order(x$cluster),]
write.csv(x, "all_cluster_markers.csv")

mmuko24 <- readRDS("mmuko24.rds")
library(curl)
library(pheatmap)
df_list <- list()
for(i in 1:length(DEGs)){
  gene <- DEGs[[i]]$Gene[DEGs[[i]]$p_val<0.05]
  resko<-richKEGG(gene,mmuko24,pvalue=0.05, builtin = FALSE)
  df_list[[i]]<-resko@result[,c(2,5)]
  colnames(df_list[[i]])<-c("pathway", names(DEGs)[[i]])
}
df1 <-Reduce(function(x, y) merge(x, y, all=TRUE), df_list)
df1[is.na(df1)]<-1
rownames(df1)<-df1[,1]
df1<-df1[,-1]
df1<- -log10(df1)
df1<-df1[order(-rowSums(df1)),]
cols <- colorRampPalette(c("white", "blue"))(50) 
pheatmap(df1[1:30,], color= cols)
write.csv(df1, "MOL_all_pathways.csv")

#install.packages("circlize")
library(circlize)
res_chord <- as.data.frame(resko@detail)
mat <- res_chord[res_chord$Annot %in% unique(res_chord$Annot)[1:10],2:3]
circos.clear()
circos.par(circle.margin = 1)
par(cex = 0.85, mar = c(0, 0, 0, 0))
chordDiagram(mat, annotationTrack = "grid", preAllocateTracks = 1)
circos.trackPlotRegion(track.index = 1, panel.fun = function(x, y) {
  xlim = get.cell.meta.data("xlim")
  ylim = get.cell.meta.data("ylim")
  sector.name = get.cell.meta.data("sector.index")
  circos.text(mean(xlim), ylim[1] + .1, sector.name, facing = "clockwise", niceFacing = TRUE, adj = c(0, 0.5))
  circos.axis(h = "top", labels.cex = 0.01, major.tick.percentage = 0.2, sector.index = sector.name, track.index = 2)
}, bg.border = NA)

#install.packages('gsl')
#BiocManager::install("DirichletMultinomial")
#BiocManager::install("TFBSTools")
library(TFBSTools)
#BiocManager::install("JASPAR2020")
library(JASPAR2020)

# Get a list of motif position frequency matrices from the JASPAR database
pfm <- getMatrixSet(
  x = JASPAR2020,
  opts = list(collection = "CORE", tax_group = 'vertebrates', all_versions = FALSE))

# add motif information
DefaultAssay(combined4)<-"ATAC"
combined4 <- AddMotifs(
  object = combined4,
  genome = BSgenome.Mmusculus.UCSC.mm10,
  pfm = pfm)

Idents(combined3)<-"mol.condition"
da_peaks <- FindMarkers(
  object = combined3,
  ident.1 = 'MOL_hfd',
  ident.2 = 'MOL_sd',
  only.pos = TRUE,
  test.use = 'LR',
  min.pct = 0.05,
  latent.vars = 'nFeature_ATAC'
)

result <- read.csv("MAST_batch_ATAC.csv")
# get top differentially accessible peaks
top.da.peak <- result$primerid[result$Pr..Chisq.<0.05]
top.da.peak1 <-top.da.peak[grepl("GL", top.da.peak)==FALSE]
top.da.peak1 <-top.da.peak1[grepl("JH", top.da.peak1)==FALSE]

top.da.peak.up <- result$primerid[result$Pr..Chisq.<0.05 & result$coef>0]
top.da.peak.up <-top.da.peak.up[grepl("GL", top.da.peak.up)==FALSE]
top.da.peak.up <-top.da.peak.up[grepl("JH", top.da.peak.up)==FALSE]

# test enrichment
enriched.motifs <- FindMotifs(
  object = combined4,
  features = top.da.peak.up
)

library(ggseqlogo)
MotifPlot(
  object = combined4,
  motifs = rownames(enriched.motifs)[1:6]
)

write.csv(da_peaks, "ATAC_DE_bulk_MOL.csv")

p2 <- FeaturePlot(
  object = combined4,
  features = "MA0506.1",
  min.cutoff = 'q10',
  max.cutoff = 'q90',
  pt.size = 0.1
)
p1 + p2

# gather the footprinting information for sets of motifs
combined3 <- Footprint(
  object = combined3,
  motif.name = c("KLF13"),
  genome = BSgenome.Mmusculus.UCSC.mm10
)

# plot the footprint data for each group of cells
p2 <- PlotFootprint(bone, features = "KLF13")
p2


DefaultAssay(combined3) <- "ATAC"

# first compute the GC content for each peak
combined3 <- RegionStats(combined3, genome = BSgenome.Mmusculus.UCSC.mm10)

# link peaks to genes
combined3 <- LinkPeaks(
  object = combined3,
  peak.assay = "ATAC",
  expression.assay = "SCT",
  genes.use = c("Plp1", "Pdgfra","Aif1", "Gja1", "Slc17a7", "Gad2")
) # Oligos, Microglia, Astrocytes, OPC, monocytes, pericytes, Exc, IN

Idents(combined3)<-"category"
combined3@active.ident <- factor(combined3@active.ident, 
                                 levels=c("MOL", "OPC", "Mic", "Ast","Ex Neu", "Inh"))

genes<-c("Plp1", "Pdgfra","Aif1", "Gja1", "Slc17a7", "Gad2")
p1 <- CoveragePlot(
  object = combined3,
  region = genes[1:3],
  idents = c("MOL", "OPC", "Mic", "Ast","Ex Neu", "Inh"),
  expression.assay = "SCT",
  extend.upstream = 500,
  extend.downstream = 5000,
)
p2 <- CoveragePlot(
  object = combined3,
  region = genes[4:6],
  idents = c("MOL", "Mic", "Ast", "OPC","Ex Neu", "Inh"),
  expression.assay = "SCT",
  extend.upstream = 500,
  extend.downstream = 5000,
)
p1
p2


p1 <- CoveragePlot(
  object = combined3,
  region = genes[1:3],
  idents = c("MOL", "OPC", "Mic", "Ast","Ex Neu", "Inh"),
  expression.assay = "SCT",
  extend.upstream = 500,
  extend.downstream = 5000,
)
p1

p1 <- CoveragePlot(
  object = combined3,
  region = rownames(da_peaks)[28:36],
  idents = c("MOL_sd", "MOL_hfd"),
  expression.assay = "SCT",
  extend.upstream = 500,
  extend.downstream = 5000,
)
p1

write.csv(da_peaks, "da_peaks_bulk_MOL.csv")

combined3 <- readRDS("combined3.rds")
Idents(combined3) <-"mol.condition"
combined4 <-subset(combined3, idents=c("MOL_sd", "MOL_hfd"))

DefaultAssay(combined4) <- "ATAC"
combined4 <- LinkPeaks(
  object = combined4,
  peak.assay = "ATAC",
  expression.assay = "RNA",
  genes.use = c("Slc16a1", "Slc16a7")
) 

result <- result[order(result$coef),]
DefaultAssay(combined4) <- "ATAC"
p1 <- CoveragePlot(
  object = combined4,
  region = result$primerid[1:20],
  peak.assay = "ATAC",
  extend.upstream = 500,
  extend.downstream = 5000,
)
p1

BiocManager::install("Mus.musculus")
library(Mus.musculus)
genes(TxDb.Mmusculus.UCSC.mm10.knownGene)
library(dplyr)
top <-paste(shQuote(top.da.peak1), collapse=", ")

mycoords.gr = lapply(top.da.peak1, function (x) {res=strsplit(x, '-')})%>%
  unlist %>%
  as.data.frame

mycoords.gr = as.data.frame(matrix(mycoords.gr$., ncol = 3, byrow = TRUE)) %>%
  mutate(chrom=V1, start=V2, end=V3) %>%
  makeGRangesFromDataFrame

x <-subsetByOverlaps(genes(TxDb.Mmusculus.UCSC.mm10.knownGene), mycoords.gr)

library("biomaRt")
library("dplyr")
library(curl)
library(httr)
# Create a connection to the Ensembl database
mouse <- useMart("ensembl", dataset = "mmusculus_gene_ensembl")
symbol <- getBM(attributes = c("entrezgene_id", "mgi_symbol", "description"), 
                      filters = "entrezgene_id", 
                      values =y$gene_id, 
                      mart = mouse)
y <- as.data.frame(x)
names(symbol)[1]<-"gene_id"
z <- merge(y, symbol, by="gene_id")

r3 <- result[result$Pr..Chisq.<0.05,]
names(r3)<-c("X","Peak Coordinates","p_val", "log2FC", "FDR")
write.csv(r3,"DA_peaks_bulk_MOL.csv")
r2 <- read.csv("bulk_MOL_DEGs_MAST_NoBatch.csv")

write.csv(z, paste0("S4_DAP_genes_span.csv"))

table(r2$Gene %in% z$mgi_symbol)
a <-r2$Gene[r2$Gene %in% z$mgi_symbol]
write.csv(a,"DA_DEG_overlap.csv")

write.csv(enriched.motifs,"s7_motifs.csv")

a <- read.csv("S5_DA_DEG_overlap.csv")
gene <- a$x
resko<-richKEGG(gene,mmuko,pvalue=0.05, builtin = FALSE)
print(ggbar(resko,top = 20,usePadj = F)+ theme_classic()+ scale_fill_gradient(low="#fbf0fe", high = "#ce1efe")+
        ggtitle("Bulk MOL Overlap KEGG Enrichment")+http://127.0.0.1:11419/graphics/plot_zoom_png?width=1189&height=558
        theme(axis.text.x= element_text(color="black"))+ theme(axis.text.y= element_text(color="black")))
write.csv(resko@result, paste0("bulk_MOL_overlap_KEGG_Enrichment.csv"))

result <- read.csv("MAST_batch_ATAC.csv")
DefaultAssay(combined4)<- "ATAC"
p1 <- CoveragePlot(
  object = combined4,
  region = result$primerid[order(result$coef,decreasing =F)][1],
  expression.assay = "SCT",
  extend.upstream = 5000,
  extend.downstream = 5000,
)
p2 <- CoveragePlot(
  object = combined4,
  region = result$primerid[order(result$coef,decreasing =F)][2],
  expression.assay = "SCT",
  extend.upstream = 5000,
  extend.downstream = 5000,
)
p3 <- CoveragePlot(
  object = combined4,
  region = result$primerid[order(result$coef,decreasing =F)][3],
  expression.assay = "SCT",
  extend.upstream = 5000,
  extend.downstream = 5000,
)
p4 <- CoveragePlot(
  object = combined4,
  region = result$primerid[order(result$coef,decreasing =F)][4],
  expression.assay = "SCT",
  extend.upstream = 5000,
  extend.downstream = 5000,
)
p5 <- CoveragePlot(
  object = combined4,
  region = result$primerid[order(result$coef,decreasing =F)][5],
  expression.assay = "SCT",
  extend.upstream = 5000,
  extend.downstream = 5000,
)
p6 <- CoveragePlot(
  object = combined4,
  region = result$primerid[order(result$coef,decreasing =T)][1],
  expression.assay = "SCT",
  extend.upstream = 5000,
  extend.downstream = 5000,
)
p7 <- CoveragePlot(
  object = combined4,
  region = result$primerid[order(result$coef,decreasing =T)][2],
  expression.assay = "SCT",
  extend.upstream = 5000,
  extend.downstream = 5000,
)
p8 <- CoveragePlot(
  object = combined4,
  region = result$primerid[order(result$coef,decreasing =T)][3],
  expression.assay = "SCT",
  extend.upstream = 5000,
  extend.downstream = 5000,
)
p9 <- CoveragePlot(
  object = combined4,
  region = result$primerid[order(result$coef,decreasing =T)][4],
  expression.assay = "SCT",
  extend.upstream = 5000,
  extend.downstream = 5000,
)
p10 <- CoveragePlot(
  object = combined4,
  region = result$primerid[order(result$coef,decreasing =T)][5],
  expression.assay = "SCT",
  extend.upstream = 5000,
  extend.downstream = 5000,
)

ls <- list(p6,p7,p8,p9,p10,p1,p2,p3,p4,p5)
library(patchwork)
pdf("DAP.pdf",width=11, height=5)
wrap_plots(ls, ncol=5)
dev.off()

                                               p1 <- CoveragePlot(
  object = combined4,
  region = c("Slc16a1"),
  expression.assay = "SCT",
  extend.upstream = 500,
  extend.downstream = 5000,
)

p2 <- CoveragePlot(
  object = combined4,
  region = c("Slc16a7"),
  expression.assay = "SCT",
  extend.upstream = 500,
  extend.downstream = 5000,
)

DefaultAssay(combined4) <- "RNA"
pdf("Vln_Mct1_Mct2.pdf", width=4,height=4)
print(VlnPlot(combined4, features=c("Slc16a1"), cols=c("#9f1c20","#282a73"), pt.size=0)+ scale_y_continuous(limits = c(0.1,4)))
p <-VlnPlot(combined4, features=c("Slc16a1"), cols=c("#9f1c20","#282a73"), pt.size=0)+ scale_y_continuous(limits = c(0.1,4))
x <- p[[1]]$data
x <- x[x$Slc16a1>0.1,]
summary(x$Slc16a1[x$ident=="MOL_sd"])
summary(x$Slc16a1[x$ident=="MOL_hfd"])
print(VlnPlot(combined4, features=c("Slc16a7"), cols=c("#9f1c20","#282a73"), pt.size=0)+ scale_y_continuous(limits = c(0.1,4)))
print(p1)
print(p2)
dev.off()


Idents(combined4)<-"annotations"

DotPlot(combined4, features = c(
                                "Hhip", "Fam214a", "Birc2",
                                "Klk6", "Ifit2", "Birc3", "Camk2d",
                                "Itpr2", "Cemip2",
                                "Bmp4", "Vcan", "Fyn", 
                                "Cnksr3", "Rap2a", "Tmem163", "Sema4d"))
DimPlot(combined4)

















