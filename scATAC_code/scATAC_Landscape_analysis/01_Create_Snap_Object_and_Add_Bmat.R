##### 01 Create Snap Object and Add Bin-matrix #####
library(reshape2)
library(GenomicRanges)
library(SnapATAC)
library(leiden)
library(RColorBrewer)
library(parallel)
set.seed(666)
setwd('/media/ggj/WHY/why_p53/Test/Thymus_denovo/')
source('/media/ggj/WHY/why_p53/P53_code/02-Pics/plot/correct/findCentrod.R')
source('/media/ggj/WHY/why_p53/P53_code/02-Pics/plot/correct/new_snapRbind.R')
environment(snapRbind) = asNamespace('SnapATAC')
assignInNamespace("snapRbind", snapRbind, ns = "SnapATAC")


## set input/outputDir
inputDir = '' # directory of snap files 
outputDir = ''

#------------ 1.1 Create Snap object ------------
file.list = list.files(path = inputDir, pattern = "snap$", recursive = T, full.names = T)
sample.list = gsub(".snap", "", basename(file.list))
sample.list

x.sp.ls = lapply(seq(file.list), function(i){
  x.sp = createSnap(file=file.list[i], sample=sample.list[i]);
  print(x.sp)
})

names(x.sp.ls) = sample.list
x.sp.ls


#------------ 1.2 Add cell-by-bin matrix ------------
# lapply(seq(file.ls), function(i){
#   paste0(basename(file.ls[i]),' > ',showBinSizes(file.list[i]))
# })
x.sp.ls = lapply(seq(x.sp.ls), function(i){
  x.sp = addBmatToSnap(x.sp.ls[[i]], bin.size = 5000, num.cores = 24);
  x.sp
})
x.sp.ls


#------------ 1.3 Select barcode ------------
load("/media/ggj/WHY/why_p53/res/bc_use.RData")
x.sp.list = lapply(seq(x.sp.ls), function(i){
  x.sp = x.sp.ls[[i]];
  x.sp@barcode <- paste0(x.sp@sample, "#", x.sp@barcode)
  x.sp = x.sp[x.sp@barcode %in% bc.use,];
})
names(x.sp.list) = sample.list
x.sp.list


#------------ 1.4 Combine snap objects ------------
bin.shared = Reduce(intersect, lapply(x.sp.list, function(x.sp) x.sp@feature$name))
x.sp.list <- lapply(x.sp.list, function(x.sp){
  idy = match(bin.shared, x.sp@feature$name);
  x.sp[,idy, mat="bmat"];
})
x.sp = Reduce(snapRbind, x.sp.list);
x.sp@metaData["sample"] = x.sp@sample;
rm(x.sp.list,x.sp.ls); # free memory
gc();
table(x.sp@sample)
x.sp@barcode <- gsub(".*#", "", x.sp@barcode)


#------------ 1.5 Binarize matrix ------------
x.sp = makeBinary(x.sp, mat="bmat")

# add group info(KO/WT, mouse)
GroupAssign <- function(x.sp){
  ### assign P53/WT group
  df <- colsplit(x.sp@sample, pattern = '_', names = c('V1','V2','V3','V4'))
  wt <- c('0','16-2','16-11')
  idx <- which(df$V2 %in% wt)
  x.sp@metaData$group <- 'P53'
  x.sp@metaData$group[idx] <- 'WT'
  
  ### assign mice group
  df <- colsplit(x.sp@sample, pattern = '_', names = c('V1','V2','V3','V4'))
  table(df$V2)
  x.sp@metaData$mouse <- df$V2
  
  return(x.sp)
}
x.sp <- GroupAssign(x.sp)

saveRDS(x.sp,file = paste0(outputDir,'/BigFig.rds'))


#------------ 1.6 Bin filtering ------------
# 1. remove blacklist
black_list = read.table("/media/ggj/WHY/why_p53/res/mm10.blacklist.bed.gz")
black_list$V1 <- gsub("chr", "", black_list$V1)
black_list.gr = GRanges(
  black_list[,1], 
  IRanges(black_list[,2], black_list[,3])
);
idy = queryHits(findOverlaps(x.sp@feature, black_list.gr));
if(length(idy) > 0){x.sp = x.sp[,-idy, mat="bmat"]};
x.sp

# 2. remove unwanted chromosomes
chr.use <- c(as.character(c(1:19)), "X", "Y")
chr.exclude <- setdiff(seqlevels(x.sp@feature), chr.use)
chr.exclude
# chr.exclude = seqlevels(x.sp@feature)[grep("random|chrM", seqlevels(x.sp@feature))];
idy = grep(paste(chr.exclude, collapse="|"), x.sp@feature);
if (length(idy) > 0) {x.sp = x.sp[,-idy, mat="bmat"]};
x.sp


# 3. remove the top 5% bins that overlap with invariant features 
# such as promoters of the house keeping genes
bin.cov = log10(Matrix::colSums(x.sp@bmat)+1);
hist(
  bin.cov[bin.cov > 0],
  xlab="log10(bin cov)",
  main="log10(Bin Cov)",
  col="lightblue",
  xlim=c(0, 5)
);
bin.cutoff = quantile(bin.cov[bin.cov > 0], 0.95);
bin.cutoff
idy = which(bin.cov <= bin.cutoff & bin.cov > 0);
x.sp = x.sp[, idy, mat="bmat"];
x.sp

# 4. remove cells with < 500 bin coverage
bin.cov.cell <- Matrix::rowSums(x.sp@bmat)
hist(
  bin.cov.cell, 
  xlab="log10(bin cov)", 
  main="log10(Bin Cov)", 
  col="lightblue", 
  breaks = 500,
  xlim=c(0, 3000)
);

idx = which(Matrix::rowSums(x.sp@bmat) > 500);
x.sp = x.sp[idx,];
x.sp
saveRDS(x.sp, file = paste0(outputDir,'/BigFig_bin_filtered.rds'))




