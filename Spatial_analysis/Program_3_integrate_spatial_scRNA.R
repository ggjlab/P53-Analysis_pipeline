library(Seurat)
library(monocle3)
library(dplyr)
library(htmlwidgets)
library(plotly)
library(pheatmap)
library(networkD3)
library(reshape2)
library(FNN)

pbmc_use <- readRDS("Result_Tcell_total_clustering_new_ann.RDS")
KO_1 <- readRDS("Result_KOL4_heAuto_object_clustering_0111.RDS")
WT_1 <- readRDS("Result_WT_L4_heAuto_object_clustering_0111.RDS")
set.seed(123)
cell_use <- sample(1:dim(pbmc_use)[2],10000)
pbmc_use <- subset(pbmc_use,cells = colnames(pbmc_use)[cell_use])
cell_use <- sample(1:dim(KO_1)[2],10000)
KO_1 <- subset(KO_1,cells = colnames(KO_1)[cell_use])
cell_use <- sample(1:dim(WT_1)[2],10000)
WT_1 <- subset(WT_1,cells = colnames(WT_1)[cell_use])
WT_data <- GetAssayData(WT_1,slot = "data")
KO_data <- GetAssayData(KO_1,slot = "data")
WT_data <- as.matrix(WT_data)
KO_data <- as.matrix(KO_data)
colnames(WT_data) <- paste("WT_",colnames(WT_data),sep = "")
colnames(KO_data) <- paste("KO_",colnames(KO_data),sep = "")
WT_2 <- CreateSeuratObject(WT_data)
KO_2 <- CreateSeuratObject(KO_data)
RNA_data <- GetAssayData(pbmc_use,slot = "data")
RNA_data <- as.matrix(RNA_data)
RNA_2 <- CreateSeuratObject(RNA_data)
RNA_2@meta.data$group <- "RNA"
KO_2@meta.data$group <- "KO"
RNA_KO <- merge(RNA_2,KO_2)
#----merge--------
obj <- RNA_KO
obj.list <- SplitObject(object = obj, split.by = "group")
for (i in 1:length(x = obj.list)) {
  obj.list[[i]] <- NormalizeData(object = obj.list[[i]], verbose = FALSE)
  obj.list[[i]] <- FindVariableFeatures(object = obj.list[[i]], 
                                        selection.method = "vst", nfeatures = 2500, verbose = FALSE)
}
reference.list <- obj.list[names(table(obj$group))]
obj.anchors <- FindIntegrationAnchors(object.list = reference.list, dims = 1:30, k.filter = 200)
obj.integrated <- IntegrateData(anchorset = obj.anchors, dims = 1:30)
DefaultAssay(object = obj.integrated) <- "integrated"
obj <- obj.integrated 
obj <- ScaleData(object = obj, verbose = FALSE)
obj <- RunPCA(object = obj, npcs = 30, verbose = FALSE)
obj <- FindNeighbors(object = obj, dims = 1:30)
obj <- FindClusters(object = obj, resolution = 1)
obj <- RunUMAP(object = obj, reduction = "pca", dims = 1:30, min.dist = 0.75)
spatial_scrna_pbmc <- obj
#--------------------------------
DimPlot(spatial_scrna_pbmc, reduction = "umap", label = TRUE, pt.size = 1) + NoLegend()
DimPlot(spatial_scrna_pbmc, reduction = "umap", label = TRUE, pt.size = 1,group.by = "group") + NoLegend()
#--------------------
Ann_1 <- as.data.frame(colnames(KO_2))
Ann_2 <- as.data.frame(colnames(RNA_2))
Ann_1$Idents <- paste("KO",KO_1@meta.data$seurat_clusters,sep = "")
Ann_2$Idents <- paste("RNA",pbmc_use@meta.data$seurat_clusters,sep = "")
colnames(Ann_1) <- c("Cell","Celltype")
colnames(Ann_2) <- c("Cell","Celltype")
Ann_total <- rbind(Ann_2,Ann_1)
rownames(Ann_total) <- Ann_total$Cell
pd = data.frame(spatial_scrna_pbmc[[]], Embeddings(spatial_scrna_pbmc, reduction = "umap"))
pd$cellID <- rownames(pd)
Ann_total <- Ann_total[as.character(pd$cellID),]
pd$celltype <- Ann_total$Celltype
pd_spatial <- pd[pd$group == "KO",]
pd_scrna <- pd[pd$group == "RNA",]
irlba_pca_res_1 = as.matrix(pd_spatial[,c("UMAP_1", "UMAP_2")])
irlba_pca_res_2 = as.matrix(pd_scrna[,c("UMAP_1", "UMAP_2")])
pre_state_min = min(table(as.vector(pd_spatial$celltype)))

pd_sub1 = pd_spatial
pd_sub2 = pd_scrna
k_neigh = 5
neighbors <- get.knnx(irlba_pca_res_1, irlba_pca_res_2, k = k_neigh)$nn.index
tmp1 <- matrix(NA,nrow(neighbors),ncol(neighbors))
for(i in 1:k_neigh){
  tmp1[,i] <- as.vector(pd_sub1$celltype)[neighbors[,i]]
}

state1 <- names(table(as.vector(pd_sub1$celltype)))
state2 <- names(table(as.vector(pd_sub2$celltype)))

tmp2 <- matrix(NA,length(state2),length(state1))
for(i in 1:length(state2)){
  x <- c(tmp1[as.vector(pd_sub2$celltype)==state2[i],])
  for(j in 1:length(state1)){
    tmp2[i,j] <- sum(x==state1[j])
  }
}
tmp2 <- tmp2/apply(tmp2,1,sum)
tmp2 <- data.frame(tmp2)
row.names(tmp2) = state2
names(tmp2) = state1
pheatmap(tmp2)
