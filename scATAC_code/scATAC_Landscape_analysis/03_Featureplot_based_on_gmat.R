##### 03 Featureplot based on Gene-matrix #####
library(leiden)
library(parallel)
library(SnapATAC)
library(GenomicRanges)
source('/media/ggj/WHY/why_p53/P53_code/for_upload_p53/sourceDir/findCentrod.R')

## run after clustering and load the snap object in 02.script
inputDir = '' # directory of snap files 
outputDir = ''
x.sp = readRDS(file = paste0(inputDir,'/BigFig_clustered.rds'))

#------------ 3.1 Generate the reference and choose genes to plot ------------
genes = read.table("/media/ggj/WHY/why_p53/P53_code/for_upload_p53/mm10.gene.bed")
genes <- genes[genes$V1 %in% c(1:19, "X", "Y"),]
genes.gr = GRanges(genes[,1], 
                   IRanges(genes[,2], genes[,3]), name=genes[,4]
)

# curated marker genes for immune compartment
marker.genes1 = c('C1qa','C1qb','C1qc','Apoe','Lyz2');# Macrophage
marker.genes2 = c('Cd14','Fn1');# Monocyte
marker.genes3 = c('Cd74','Cst3','Naaa','Irf8', # cDC1
                  'Cd209a', # cDC2
                  'Siglech' # pDC
) # DC
marker.genes4 = c('Cd79a','Cd19','Ighm','Bach2','Pax5','Cd74','Jchain') # B cell

marker.genes5 = c('Cd3e','Cd3d','Trac','Cd4','Cd8a','Cd8b1');# T cell
marker.genes6 = c('Cd7','Nkg7');# NKT/NK
marker.genes7 = c('Retnlg','S100a8','S100a9');# Neutrophil
marker.genes8 = c('Prss34','Mcpt8','Cpa3') # Basophil
# marker.genes = c(marker.genes1,marker.genes2,marker.genes3,
#                  marker.genes4,marker.genes5,marker.genes6,
#                  marker.genes7,marker.genes8
# )
genes.sel.gr <- genes.gr[which(genes.gr$name %in% marker.genes)]

# re-add the cell-by-bin matrix to the snap object
# x.sp@file[1:5]
# x.sp@file=gsub('/share/home/guoguoji/RAWDATA/WHY/Snap_for_singleOrgan/',
#                '/media/ggj/WHY/Snap_for_singleOrgan/',x.sp@file)
# x.sp = addBmatToSnap(x.sp)


#------------ 3.2 Generate Gene-matrix from Peak-matrix ------------
source('/media/ggj/WHY/why_p53/P53_code/for_upload_p53/sourceDir/snapATAC-createGmatFromMat.R')
x.sp@peak@seqnames <- gsub("b'","",x.sp@peak@seqnames)
x.sp@peak@seqnames <- gsub("'","",x.sp@peak@seqnames)


#----------- add pmat to .snap files first
# #!/bin/bash
# path=/media/ggj/WHY/Snap_file_noPM/$tissue
# cd ${path}
# snapfiles=$(find -name "*.snap")
# 
# for file in $snapfiles; 
# do
# snaptools snap-add-pmat \
# --snap-file $file \
# --peak-file /media/ggj/WHY/why_p53/Single/tissue_peaks_combined_bed/$tissue.peaks.combined.bed
# done
# #-----------
# # add pmat to snap object()
# x.sp = addPmatToSnap(x.sp)
# x.sp = makeBinary(x.sp, mat="pmat")
# pmat is already existed in the data uploaded, so just skip the 2 steps above.

# 1. create gmat from pmat
x.sp = createGmatFromMat(
  obj=x.sp, 
  input.mat="pmat", # bmat,pmat
  genes=genes.sel.gr,
  do.par=TRUE,
  num.cores=24
)


# 2.Normalize the cell-by-gene matrix
x.sp = scaleCountMatrix(
  obj=x.sp, 
  cov=x.sp@metaData$UQ + 1,
  mat="gmat",
  method = "RPM"
)


# 3.smooth the cell-by-gene matrix
source('/media/ggj/WHY/why_p53/P53_code/for_upload_p53/sourceDir/snapATAC-runMagic.R')
x.sp = runMagic(
  obj=x.sp,
  input.mat="gmat",
  step.size=5
)

# 4.Featureplot for marker genes curated
genes.to.plot = marker.genes1
pdf(file = paste0(outputDir,'/featureplot.pdf'), width = 9, height = 9)
par(mfrow = c(3,3))
for(i in 1:length(genes.to.plot)){
  plotFeatureSingle(
    obj=x.sp,
    feature.value=x.sp@gmat[, genes.to.plot[i]],
    method="umap", 
    main=genes.to.plot[i],
    point.size=0.2, 
    point.shape=19, 
    down.sample=10000, # don't exceed 1w
    quantiles=c(0, 1))
}
dev.off()

saveRDS(x.sp, file = paste0(outputDir,'/BigFig_gmat_added.rds'))
