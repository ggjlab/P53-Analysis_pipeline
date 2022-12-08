#### perform Lineage Analysis using ArchR package(T cell in this script) ####
setwd('/media/ggj/WHY/why_p53/NewP53/Subcluster/Tcell')
library(ArchR)
addArchRThreads(threads = 1)
addArchRGenome("mm10")

#---------- 1 Create ArrowFiles and project -----------
inputFiles <- list.files(path = '/media/ggj/WHY/why_p53/NewP53/BedFile_bak',pattern = '.sort.bed.gz$',full.names = T,recursive = T)
names(inputFiles) <- gsub(".sort.bed.gz","",basename(inputFiles))
ArrowFiles <- createArrowFiles(
  inputFiles = inputFiles,
  sampleNames = names(inputFiles),
  filterTSS = 5, 
  filterFrags = 1000,
  addTileMat = TRUE,
  addGeneScoreMat = TRUE,
  TileMatParams = list(tileSize = 5000),  # bin size
  # GeneScoreMatParams = list(tileSize = 2000),  # gene body upstream/downstream 2k
  threads = 1 # must be set to 1
)

## 2. Inferring Doublets -> ArrowFiles
# ArrowFiles <- list.files(path = '/media/ggj/WHY/why_p53/NewP53/Subcluster/Tcell/Arrow_Bin5000_Tcell',pattern = 'arrow$',full.names = T,recursive = T) # reload ArrowFiles

# doubScore <- addDoubletScores(
#   input = ArrowFiles,
#   k = 10, #Refers to how many cells near a "pseudo-doublet" to count.
#   knnMethod = "UMAP", #Refers to the embedding to use for nearest neighbor search with doublet projection.
#   LSIMethod = 1
# )

## 3. Create an ArchRproject
projTcell <- ArchRProject(
  ArrowFiles = ArrowFiles,
  outputDirectory = "Tcell_Output",
  copyArrows = FALSE, #This is recommened so that if you modify the Arrow files you have an original copy for later usage.
)
projTcell
## 4. Add metadata for ArchRproject
library(reshape2)
df <- colsplit(projTcell$Sample,pattern = '\\_',names = c('tissue','mouse','number'))
df$mouse <- as.character(df$mouse)
df$mouse <- gsub("^515$","0515",df$mouse)
df$mouse <- gsub("^514$","0514",df$mouse)
df$mouse <- gsub("^101$","0101",df$mouse)

df$group <- 'P53'
df$group[which(df$mouse %in% c('0101','1611','1602'))] <- 'WT'
head(df)

projTcell$tissue <- df$tissue
projTcell$mouse <- df$mouse
projTcell$group <- df$group
saveRDS(projTcell,file = '/media/ggj/WHY/why_p53/NewP53/Subcluster/Tcell/Tcell_Proj/projTcell.rds')

#---------- 2 Filter doublets -----------
projTcell <- filterDoublets(projTcell)
# projTcelltmp <- filterDoublets(ArchRProj = projTcell, filterRatio = 1.5) # higher filterRatio


#---------- 3 Clustering and Annotating ----------- 
## 1. Dimensionality Reduction and Clustering
projTcell <- addIterativeLSI(
  ArchRProj = projTcell,
  useMatrix = 'TileMatrix',
  name = 'IterativeLSI',
  iterations = 2,
  clusterParams = list(
    resolution = c(2),
    sampleCells = 10000,
    n.start = 10
  ),
  varFeatures = 50000, #25000
  dimsToUse = 1:50,
  force = TRUE
)

projTcell <- addClusters(
  input = projTcell,
  reducedDims = 'IterativeLSI',
  method = 'Seurat',
  name = 'Clusters',
  resolution = 0.8,
  maxClusters = NULL,   ## set max clusters
  force = TRUE
)

projTcell <- addUMAP(
  ArchRProj = projTcell,
  reducedDims = 'IterativeLSI',
  name = 'UMAP',
  nNeighbors = 40,
  minDist = 0.5,
  metric = 'cosine',
  force = TRUE
)

p1 <- plotEmbedding(ArchRProj = projTcell, colorBy = 'cellColData', name = 'group', embedding = 'UMAP')
p2 <- plotEmbedding(ArchRProj = projTcell, colorBy = 'cellColData', name = 'mouse', embedding = 'UMAP')
p3 <- plotEmbedding(ArchRProj = projTcell, colorBy = 'cellColData', name = 'Clusters', embedding = 'UMAP')
p4 <- plotEmbedding(ArchRProj = projTcell, colorBy = 'cellColData', name = 'tissue',embedding = 'UMAP')
ggAlignPlots(p3, p4, type = "h")
plotPDF(p1,p2,p3,p4,
        name = "Plot-UMAP-Sample-Clusters_var50000_dim50_res0.8.pdf", ArchRProj = projTcell, addDOC = FALSE, width = 10, height = 10)

## 2. Plot featureplot and heatmap of marker genes
markersGS <- getMarkerFeatures(
  ArchRProj = projTcell,
  useMatrix = 'GeneScoreMatrix',
  groupBy = 'Clusters',
  bias = c('TSSEnrichment','log10(nFrags)'),
  testMethod = 'wilcoxon'
)
markersGS # return a SummarizedExperiment object
markerList <- getMarkers(markersGS, cutOff = 'FDR <= 0.01 & Log2FC >= 1')
# markers <- markers[order(markers$cluster, -markers$avg_log2FC, markers$p_val),] # order
write.csv(markerList, file = './BigFig_markerList.csv',quote = F)


markerGenes <- c(
  'Ptprc','Cd3d','Cd3g','Cd3e','Cd3g',
  'Cd4','Cd8a','Cd8b1',
  'Ccr7','Lef1','Sell','Tcf7','Cd27','Cd28','S1pr1',
  'Klrg1','Cx3cr1','Nkg7','Gzmb','Gzma','Ifng',
  'Cd69','Il7r','Nr4a1','Klrb1','Myadm','Itgae',
  'Bcl6','Btla','Icos','Pdcd1','Cd200','Tox',
  'Foxp3','Il2ra','Ctla4','Batf','Layn',
  'Myc','Slit3','Top2a','Mki67','Cdk1','Notch1','Pvt1','Cntnap2',
  'Hes1','Notch1','Id1','Id3','Mia2','Pkm',
  'Gzma','Hspe1','Tmsb4x','Cdkn2a','Swi5','Ddit4','Snrpf',
  'Gzma','Cpox','Cldnd1','Runx3','Myc','Pvt1'
)

heatmapGS <- plotMarkerHeatmap(
  seMarker = markersGS,
  cutOff = 'FDR <= 0.01 & Log2FC >= 1.25',
  labelMarkers = markerGenes,
  transpose = TRUE,
  returnMatrix = FALSE # return a heatmapGS(Z-Scores)
)

pdf(file = './Tcell_Output/Plots/heatmap_markergenes_Tcell_reorder.pdf',
    width = 10,height = 7)
reorder_row <- c(4,6,1,5,2,3,13,12,14,15,7,8,9,10,11)
ComplexHeatmap::draw(heatmapGS, 
                     heatmap_legend_side = 'bot', annotation_legend_side = 'bot',
                     row_order = reorder_row)
dev.off()
# plotPDF(heatmapGS, name = 'GeneScores-Marker-Heatmap', width = 8, height = 6, ArchRProj = projTcell, addDOC = FALSE)

## 3. Imputation by MAGIC
projTcell <- addImputeWeights(projTcell)
p <- plotEmbedding(
  ArchRProj = projTcell,
  colorBy = 'GeneScoreMatrix',
  name = markerGenes,
  embedding = 'UMAP',
  imputeWeights = getImputeWeights(projTcell)
)
plotPDF(plotList = p,
        name = 'featureplot_Tcell.pdf',
        ArchRProj = projTcell,
        addDOC = FALSE, width = 8, height = 8)

## 4. assign cell type annotation
annoDF <- data.frame(
  Clusters=paste0('C',seq(26)),
  anno=c('NKT_Myc','NKT_Myc','Cd8+ naive T','Proliferating T_Slit3','Proliferating T', 
         'T cell_DP','Plasma cell','B cell','B cell','Erythroid',
         'Neutrophil','Macrophage','Alveolar macrophage','Hepatocyte','Pancreatic acinar cell',
         'Proximal convoluted tubule','Adipocyte','Cardiomyocyte','Neural cell','Stromal cell',
         'Endothelial cell','Enterocyte','Urothelial cell','Myoepithelial cell','Epithelial cell',
         'Epithelial cell'))
annoDF
projTcell3$anno <- annoDF$anno[match(projTcell3$Clusters,annoDF$Clusters)]

## 5. Plot tracks using ArchRBrowser
ArchRBrowser(projTcell)

# # extract gene matrix
# GeneScoreMat <- getMatrixFromProject(projTcell,useMatrix = 'GeneScoreMatrix')
# genemat <- GeneScoreMat@assays@data@listData$GeneScoreMatrix
# rownames(genemat) <- as.character(GeneScoreMat@elementMetadata@listData[["name"]])


#---------- 4 Adding Peakset ----------- 
## 1.Pseudo-bulk Replicates
addArchRGenome("mm10")
library(BSgenome.Mmusculus.UCSC.mm10)
projTcell <- addGroupCoverages(ArchRProj = projTcell, groupBy = 'Clusters', minCells = 100, maxCells = 1000)

## 2.Call peaks
# pathToMacs2 <- findMacs2() # can also be indicated manually
projTcell <- addReproduciblePeakSet(
  ArchRProj = projTcell,
  groupBy = "Clusters",
  pathToMacs2 = '/home/ggj/anaconda3/bin/macs2',
  force = T
)
getPeakSet(projTcell)

## 3.Add Peak Matrix
projTcell <- addPeakMatrix(projTcell)
saveRDS(projTcell5,file = './Tcell_Proj/projTcell5.rds')
getAvailableMatrices(projTcell) # check the available matrices stored in the ArchR project

## 4.Identify marker peaks
markersPeaks <- getMarkerFeatures(
  ArchRProj = projTcell2,
  useMatrix = "PeakMatrix",
  groupBy = "Clusters",
  bias = c("TSSEnrichment", "log10(nFrags)"), 
  testMethod = "wilcoxon"
)
markerList <- getMarkers(markersPeaks, cutOff = "FDR <= 0.01 & Log2FC >= 1", returnGR = TRUE) # return=FALSE -> generate a data frame
markerList


## 5.Plot heatmap of marker peaks
options(bitmapType='cairo')
heatmapPeaks <- plotMarkerHeatmap(
  seMarker = markersPeaks,
  cutOff = "Pval <= 0.05 & Log2FC >= 1", 
  transpose = TRUE
) 

reorder_name <- c(12,13,14,15,4,6,1,5,2,3,7,8,10,9,11) # re-order
pdf('./Tcell_Output/Plots/heatmap_markerpeaks_Tcell_reorder3_logFC1.pdf',width = 8,height = 6)
draw(heatmapPeaks,
     heatmap_legend_side = "bot", annotation_legend_side = "bot",
     row_order = reorder_name,
     cluster_rows = F)
dev.off()


#---------- 5 Motif Enrichment ----------- 
library(BSgenome.Mmusculus.UCSC.mm10)
projTcell <- addMotifAnnotations(ArchRProj = projTcell, motifSet = "cisbp", name = "Motif")
enrichMotifs <- peakAnnoEnrichment(
  seMarker = markersPeaks,
  ArchRProj = projTcell,
  peakAnnotation = "Motif",
  cutOff = "Pval <= 0.05 & Log2FC >= 0.25"
)
enrichMotifs
heatmapEM <- plotEnrichHeatmap(enrichMotifs, n = 10, transpose = TRUE)
ComplexHeatmap::draw(heatmapEM, heatmap_legend_side = "bot", annotation_legend_side = "bot")
plotPDF(heatmapEM, name = "Motifs-Enriched-Marker-Heatmap", width = 12, height = 8, ArchRProj = projTcell, addDOC = FALSE)


#---------- 6 RNA transfer ----------- 
library(Seurat)
library(dplyr)
library(data.table)
seRNA <- readRDS('/media/ggj/WHY/why_p53/NewP53/Subcluster/Tcell/Tcell_RNA/Result_Tcell_total_clustering_new.RDS') # load RNA data
table(seRNA$seurat_clusters)
# anno <- fread('/media/ggj/WHY/why_p53/P53_code/Annotation/P53-RNA/Result_P53KO_leiden_0509_ann_new.txt') # load RNA annotation
# anno <- as.data.frame(anno)
# rownames(anno) <- anno$V2
# colnames(anno) <- c('seq','barcode','cluster','group','tissue','celltype','lineage')

# seRNA$celltype <- anno$celltype[match(colnames(seRNA),rownames(anno))]
# table(seRNA$celltype)

projTcell <- addGeneIntegrationMatrix(
  ArchRProj = projTcell,
  useMatrix = 'GeneScoreMatrix',
  matrixName = 'GeneIntegrationMatrix',
  reducedDims = 'IterativeLSI',
  seRNA = seRNA,
  addToArrow = FALSE,   
  force = TRUE,
  # groupList = groupList,
  groupRNA = 'seurat_clusters',
  nameCell = 'predictedCell',
  nameGroup = 'predictedGroup',
  nameScore = 'predictedScore'
)
saveRDS(projTcell,file = './Tcell_Proj/projTcell.rds')


#---------- 7 footprinting analysis ----------- 
library(BSgenome.Mmusculus.UCSC.mm10)
projTcell <- addMotifAnnotations(ArchRProj = projTcell, motifSet = "cisbp", name = "Motif")
motifPositions <- getPositions(projTcell)
motifPositions
save(motifPositions,file = '/media/ggj/WHY/why_p53/NewP53/Subcluster/Tcell/Tcell_Proj/motifPositions.RData')
motifs <-  c("Trp53", "Myc", "Tbx20", "Hic1", "Elk3", "Olig2", "Gfi1b","Ikzf1","Hnf1a","Cdx1","Nanog")
markerMotifs <- unlist(lapply(motifs, function(x) grep(x, names(motifPositions), value = TRUE)))
# markerMotifs <- markerMotifs[markerMotifs %ni% "SREBF1_22"] # e.g.SREBF1_22
markerMotifs

projTcell <- addGroupCoverages(ArchRProj = projTcell, groupBy = "Clusters")
seFoot <- getFootprints(
  ArchRProj = projTcell, 
  positions = motifPositions[markerMotifs], 
  groupBy = "MajorTcell"
)

## Substracting the Tn5 Bias
plotFootprints(
  seFoot = seFoot,
  ArchRProj = projTcell, 
  normMethod = "Subtract",
  plotName = "Footprints-Subtract-Bias-20221109-7MajorTcell",
  addDOC = FALSE,
  smoothWindow = 5
)


#---------- 8 peak2gene linkage ----------- 
## identify peak-to-gene links
## 1.Add links
projTcell <- addPeak2GeneLinks(
  ArchRProj = projTcell,
  reducedDims = "IterativeLSI"
)

## 2. Get links
p2g <- getPeak2GeneLinks(
  ArchRProj = projTcell,
  corCutOff = 0.45,
  resolution = 1, # set the resolution to 1000,10000
  returnLoops = TRUE # returns a GRanges
)

markerGenes  <- c(
  'Gzma','Nkg7','Cpox',
  'Top2a','Cdk1','Mki47','Pkm',
  'Notch1','Foxp3',
  'Pdcd1','Runx3','Itgae','Icos','S1pr1',
  'Ccr7','Lef1','Sell'
)

## 3. Plot a BrowserTrack with peak-to-gene links
p <- plotBrowserTrack(
  ArchRProj = projTcell,
  groupBy = "Clusters",
  geneSymbol = markerGenes,
  upstream = 50000,
  downstream = 50000,
  loops = getPeak2GeneLinks(projTcell,
                            corCutOff = 0.45,
                            resolution = 1,
                            returnLoops = TRUE)
)
grid::grid.newpage()
grid::grid.draw(p$Trp53)
plotPDF(plotList = p,
        name = "Plot-Tracks-Marker-Genes-with-Peak2GeneLinks_Tcell.pdf",
        ArchRProj = projTcell,
        addDOC = FALSE, width = 10, height = 10)

## 4.Plot a heatmap of peak-to-gene links
p <- plotPeak2GeneHeatmap(ArchRProj = projTcell6, groupBy = "Clusters")
pdf('./Tcell_Proj/projTcell_adjusted/peak2gene_heatmap.pdf',
    width = 16,height = 12)
print(p)
dev.off()


#---------- 9 Motif deviations (chromVAR) ----------- 
if("Motif" %ni% names(projTcell@peakAnnotation)){
  projTcell <- addMotifAnnotations(ArchRProj = projTcell, motifSet = "cisbp", name = "Motif")
}
projTcell <- addBgdPeaks(projTcell)
projTcell <- addDeviationsMatrix(
  ArchRProj = projTcell, 
  peakAnnotation = "Motif", # can also be "EncodeTFBS"
  force = TRUE
)

plotVarDev <- getVarDeviations(projTcell, name = "MotifMatrix", plot = TRUE,n = 25)
plotVarDev
dim(plotVarDev$data); plotVarDev$data[1:20,]
plotPDF(plotVarDev, name = "Variable-Motif-Deviation-Scores", width = 10, height = 10, ArchRProj = projTcell, addDOC = FALSE)


motifs <- c("Id3", "Id4", "Tcf3", "Mesp2", "Mesp1", "Tcf4","Tcf12","Snai2","Nfix","Zeb1")
motifs <- c("Ctcf",'E2f2',"Ets2","Klf13","Klf3","Mza","Jun")
markerMotifs <- getFeatures(projTcell, select = paste(motifs, collapse="|"), useMatrix = "MotifMatrix")
markerMotifs <- grep("z:", markerMotifs, value = TRUE)
markerMotifs <- markerMotifs[markerMotifs %ni% "z:SREBF1_22"]
markerMotifs

# p <- plotGroups(ArchRProj = projTcell, 
#                 groupBy = "Clusters", 
#                 colorBy = "MotifMatrix", 
#                 name = markerMotifs,
#                 imputeWeights = getImputeWeights(projTcell)
# )
# 
# p2 <- lapply(seq_along(p), function(x){
#   if(x != 1){
#     p[[x]] + guides(color = FALSE, fill = FALSE) + 
#       theme_ArchR(baseSize = 6) +
#       theme(plot.margin = unit(c(0.1, 0.1, 0.1, 0.1), "cm")) +
#       theme(
#         axis.text.y=element_blank(), 
#         axis.ticks.y=element_blank(),
#         axis.title.y=element_blank()
#       ) + ylab("")
#   }else{
#     p[[x]] + guides(color = FALSE, fill = FALSE) + 
#       theme_ArchR(baseSize = 6) +
#       theme(plot.margin = unit(c(0.1, 0.1, 0.1, 0.1), "cm")) +
#       theme(
#         axis.ticks.y=element_blank(),
#         axis.title.y=element_blank()
#       ) + ylab("")
#   }
# })
# do.call(cowplot::plot_grid, c(list(nrow = 1, rel_widths = c(2, rep(1, length(p2) - 1))),p2))
# plotPDF(p, name = "Plot-Groups-Deviations-w-Imputation", width = 5, height = 5, ArchRProj = projTcell, addDOC = FALSE)

# Motif Matrix
p <- plotEmbedding(
  ArchRProj = projTcell, 
  colorBy = "MotifMatrix", 
  name = sort(markerMotifs), 
  embedding = "UMAP",
  imputeWeights = getImputeWeights(projTcell)
)

p2 <- lapply(p, function(x){
  x + guides(color = FALSE, fill = FALSE) + 
    theme_ArchR(baseSize = 6.5) +
    theme(plot.margin = unit(c(0, 0, 0, 0), "cm")) +
    theme(
      axis.text.x=element_blank(), 
      axis.ticks.x=element_blank(), 
      axis.text.y=element_blank(), 
      axis.ticks.y=element_blank()
    )
})
do.call(cowplot::plot_grid, c(list(ncol = 3),p2))


# correspond GeneScoreMatrix
markerRNA <- getFeatures(projTcell, select = paste(motifs, collapse="|"), useMatrix = "GeneScoreMatrix")
markerRNA <- markerRNA[markerRNA %ni% c("SREBF1","CEBPA-DT")]
markerRNA

p <- plotEmbedding(
  ArchRProj = projTcell, 
  colorBy = "GeneScoreMatrix", 
  name = sort(markerRNA), 
  embedding = "UMAP",
  imputeWeights = getImputeWeights(projTcell)
)
p2 <- lapply(p, function(x){
  x + guides(color = FALSE, fill = FALSE) + 
    theme_ArchR(baseSize = 6.5) +
    theme(plot.margin = unit(c(0, 0, 0, 0), "cm")) +
    theme(
      axis.text.x=element_blank(), 
      axis.ticks.x=element_blank(), 
      axis.text.y=element_blank(), 
      axis.ticks.y=element_blank()
    )
})
do.call(cowplot::plot_grid, c(list(ncol = 3),p2))

# correspond GeneIntegrationMatrix
markerRNA <- getFeatures(projTcell, select = paste(motifs, collapse="|"), useMatrix = "GeneIntegrationMatrix")
markerRNA <- markerRNA[markerRNA %ni% c("SREBF1","CEBPA-DT")]
markerRNA

p <- plotEmbedding(
  ArchRProj = projTcell, 
  colorBy = "GeneIntegrationMatrix", 
  name = sort(markerRNA), 
  embedding = "UMAP",
  continuousSet = "blueYellow",
  imputeWeights = getImputeWeights(projTcell)
)

p2 <- lapply(p, function(x){
  x + guides(color = FALSE, fill = FALSE) + 
    theme_ArchR(baseSize = 6.5) +
    theme(plot.margin = unit(c(0, 0, 0, 0), "cm")) +
    theme(
      axis.text.x=element_blank(), 
      axis.ticks.x=element_blank(), 
      axis.text.y=element_blank(), 
      axis.ticks.y=element_blank()
    )
})
do.call(cowplot::plot_grid, c(list(ncol = 3),p2))




