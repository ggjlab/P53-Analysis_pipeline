#### 02 Dimensionality Reduction and Clustering ####
setwd('/media/ggj/WHY/why_p53/Total/0623-RAWpeak/Subcluster')
library(SnapATAC)
library(GenomicRanges)
library(reshape2)
library(RColorBrewer)
library(leiden)
source('/media/ggj/WHY/why_p53/P53_code/for_upload_p53/sourceDir/reducedim_landmark.R')
source('/media/ggj/WHY/why_p53/P53_code/for_upload_p53/sourceDir/reducedim_query.R')
source('/media/ggj/WHY/why_p53/P53_code/for_upload_p53/sourceDir/snapRbind_gmat_blind.R')
source('/media/ggj/WHY/why_p53/P53_code/for_upload_p53/sourceDir/rundiffusion_new.R')

# load snap object created in the 01.script
inputDir = '' # directory of snap object(x.sp)
outputDir = ''
x.sp = readRDS(file = paste0(inputDir,'/BigFig_bin_filtered.rds'))


#------------ 2.1 Dimensionality Reduction ------------
# SnapATAC(https://github.com/r3fang/SnapATAC) provides two options for dimensionality reduction. You're supposed to choose based on your data scale.
# 1. if the nuclei count < 10,000
x.sp = runDiffusionMaps(
  obj = x.sp,
  input.mat = 'pmat',
  num.eigs = 50
)

# Determine significant components 
plotDimReductPW(
  obj=x.sp,
  eigs.dims=1:50, #50
  point.size=0.3,
  point.color="grey",
  point.shape=19,
  point.alpha=0.6,
  down.sample=10000, ## change
  #pdf.file.name='dims.pdf',
  pdf.height=7,
  pdf.width=7
)


# 2. if the nuclei count >> 10,000
# It is recommended to sample 10,000 cells as landmarks and project the remaining query cells onto the diffusion maps embedding of landmarks
row.covs = log10(Matrix::rowSums(x.sp@pmat)+1)
row.covs.dens = density(
  x = row.covs,
  bw = 'nrd', adjust = 1
)

sampling_prob = 1 / (approx(x = row.covs.dens$x, y = row.covs.dens$y, xout = row.covs)$y + .Machine$double.eps)
idx.landmark.ds = sort(sample(x = seq(nrow(x.sp)), size = 10000, prob = sampling_prob))
x.landmark.sp = x.sp[idx.landmark.ds,]
x.query.sp = x.sp[-idx.landmark.ds,]
x.landmark.sp = runDiffusionMaps_correct(
  obj= x.landmark.sp,
  input.mat="pmat",
  num.eigs=50
)
x.query.sp = runDiffusionMapsExtension_correct(
  obj1=x.landmark.sp,
  obj2=x.query.sp,
  input.mat="pmat"
)
x.landmark.sp@metaData$landmark = 1
x.query.sp@metaData$landmark = 0
x.sp = snapRbind(x.landmark.sp, x.query.sp)
saveRDS(x.sp,file = paste0(outputDir,'/BigFig_dimensionality_reduction.rds'))


#------------ 2.2 Clustering ------------
x.sp = runKNN(
  obj=x.sp,
  eigs.dims=1:dim,
  k=15
)

x.sp=runCluster(
  obj=x.sp,
  resolution=res,
  tmp.folder=tempdir(),
  louvain.lib="leiden",  # leiden/R-igraph
  seed.use=seed
)
x.sp@metaData$cluster = x.sp@cluster

x.sp = runViz(
  obj=x.sp,
  tmp.folder=tempdir(),
  dims=2,
  eigs.dims=1:dim,
  method="umap",  #Rtsne, umap
  seed.use=666
)

main_title = paste0('BigFig_',dim,'_',res)

plotViz(
  obj=x.sp,
  method="umap",  #tsne, umap
  main=main_title,
  point.color=x.sp@cluster,
  point.size=0.2,
  point.shape=19,
  point.alpha=0.8,
  text.add=TRUE,
  text.size=1,
  text.color="black",
  text.halo.add=TRUE,
  text.halo.color="white",
  text.halo.width=0.1,
  down.sample=NULL,
  legend.add=FALSE
)
saveRDS(x.sp,file = paste0(outputDir,'/BigFig_clustered.rds'))

