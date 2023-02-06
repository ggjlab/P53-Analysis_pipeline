suppressMessages({
  if(!require(Seurat))install.packages("Seurat")
  if(!require(tidyverse))install.packages("tidyverse")
  if(!require(ggplot2))install.packages("ggplot2")
  if(!require(patchwork))install.packages("patchwork")
  if(!require(reshape2))install.packages("reshape2")
  if(!require(ggdark))install.packages("ggdark")
  if(!require(cluster))install.packages("cluster")
  if(!require(png))install.packages("png")
  if(!require(ggpubr))install.packages("ggpubr")
})
FilePath ="./KO_data//L4_heAuto"
barcode_pos_file ="./KO_data/L4_heAuto/barcodes_pos.tsv.gz"
png_path ="./KO_data/he_roi_small.png"
expr <- Read10X(FilePath,cell.column = 1)
object <- CreateSeuratObject(counts = expr,
                             assay = "Spatial",
                             min.cells=10,
                             min.features=100)

object <- NormalizeData(object, normalization.method = "LogNormalize", scale.factor = 10000)
object <- FindVariableFeatures(object, selection.method = "vst", nfeatures = 2000)
object <- ScaleData(object)
object <- RunPCA(object=object)
object <- RunUMAP(object=object, reduction = "pca",dims = 1:30)
object <- FindNeighbors(object=object, reduction = "pca",dims = 1:30,verbose = F)
object <- FindClusters(object=object, verbose = F,resolution = 0.4)

#object <- FindClusters(object=object, verbose = F,resolution = 0.6)
DimPlot(object)

col =  c("#F56867","#FEB915","#C798EE","#59BE86","#7495D3","#6D1A9C","#15821E","#3A84E6","#997273","#787878","#DB4C6C","#9E7A7A","#554236","#AF5F3C","#93796C","#F9BD3F","#DAB370","#877F6C","#268785","#ed1299", "#09f9f5", "#246b93", "#cc8e12", "#d561dd", "#c93f00", "#ddd53e","#4aef7b", "#e86502", "#9ed84e", "#39ba30", "#6ad157", "#8249aa", "#99db27", "#e07233", "#ff523f","#ce2523", "#f7aa5d", "#cebb10", "#03827f", "#931635", "#373bbf", "#a1ce4c", "#ef3bb6", "#d66551","#1a918f", "#ff66fc", "#2927c4", "#7149af" ,"#57e559" ,"#8e3af4" ,"#f9a270" ,"#22547f", "#db5e92","#edd05e", "#6f25e8", "#0dbc21", "#280f7a", "#6373ed", "#5b910f" ,"#7b34c1" ,"#0cf29a" ,"#d80fc1")
col <- col[1:10]
plot1 <- DimPlot(object, reduction = "umap", label = TRUE,cols = col)
plot1

cal_zoom_rate <- function(width, height){
  std_width = 1000
  std_height = std_width / (46 * 31) * (46 * 36 * sqrt(3) / 2.0)
  if (std_width / std_height > width / height){
    scale = width / std_width
  }
  else{
    scale = height / std_height
  }
  return(scale)
}
png <- readPNG(png_path)
zoom_scale = cal_zoom_rate(dim(png)[2], dim(png)[1])

#barcode pos file
barcode_pos <- read.table(gzfile(barcode_pos_file),header = F) %>% 
  rename(Barcode = V1 , pos_w = V2, pos_h = V3) %>% 
  mutate(across(c(pos_w, pos_h), ~ .x*zoom_scale))

#viol function
viol <- function(Count_file, title){
  p <- ggplot(Count_file, aes(x = 'Identity', y = Count_file[,2]))+
    geom_violin(fill = '#ed0000')+
    geom_boxplot(width = 0.1)+
    geom_point(size = 0.5, position = position_jitter(width = 0.3), color = '#002240')+
    theme_classic()+
    labs(x = NULL, title = title, y = NULL)+
    theme(plot.title = element_text(hjust = 0.5))
  return(p)
}
#space_heatmap function
Space_heatmap <- function(Count_file, title = 'heatmap'){
  p <- ggplot(Count_file, aes(x = pos_w, y = (dim(png)[1] - pos_h)))+
    background_image(png)+
    geom_point(shape = 16, alpha = alpha, size = point_size, aes(color = Count_file[,2]))+
    coord_cartesian(xlim = c(0, dim(png)[2]), ylim = c(0, dim(png)[1]),expand = FALSE)+
    scale_color_gradientn(colours = color_gradientn)+
    #scale_color_gradientn(colours = c('#555fa9','#8ad0a1','#daeb97','#f9f5b2','#ef7e4b','#a4144c'))+
    theme(axis.title.x=element_blank(),axis.text.x=element_blank(),axis.ticks.x=element_blank(), axis.title.y=element_blank(),axis.text.y=element_blank(),axis.ticks.y=element_blank())+
    labs(colour = title)
  
  return(p)
}

#----
Cluster_df <- object@meta.data %>%
  dplyr::select(.,seurat_clusters) %>%
  rownames_to_column(.,var = "Barcode") %>%
  arrange(.,seurat_clusters)

barcode_pos_cluster <- left_join(Cluster_df, barcode_pos, by = 'Barcode') %>% 
  rename(cluster =seurat_clusters)
barcode_pos_cluster$cluster <- as.factor(barcode_pos_cluster$cluster)
point_size = 0.8
cluster_pic <- ggplot(barcode_pos_cluster, aes(x = pos_w, y = (dim(png)[1] - pos_h)))+
  background_image(png)+
  geom_point(shape = 16, alpha = 1, size = point_size, aes(color = cluster))+
  coord_cartesian(xlim = c(0, dim(png)[2]), ylim = c(0, dim(png)[1]),expand = FALSE)+
  scale_color_manual(values = col)+
  theme(axis.title.x=element_blank(),axis.text.x=element_blank(),axis.ticks.x=element_blank(), axis.title.y=element_blank(),axis.text.y=element_blank(),axis.ticks.y=element_blank())
cluster_pic
all.marker <- FindAllMarkers(object = object)
all.marker <- all.marker[all.marker$avg_log2FC > 0.5,]
