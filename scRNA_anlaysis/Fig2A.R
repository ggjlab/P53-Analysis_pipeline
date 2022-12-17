library(SCENT)

load("all-tissue.RData")

for (i in 1:length(tissue.all)) {
    tissue.use <- tissue.all[i]
    message("Start -> ", tissue.use)
    
    Rdata.dir <- list.files(path = ".",
                            pattern = paste0("^", tissue.use, ".*Rdata"),
                            full.names = T)
    load(Rdata.dir)

    dt<-pbmc@assays$RNA@counts
    
    cpm <- apply(dt, 2, function(x) (x/sum(x))*100000)
    # cpm <- log2(cpm+1.1);
    cpm0 <- log2(cpm+1);
    
    
    orth<-read.csv("mart_export.txt",stringsAsFactors = F)
    head(orth)
    humangene <- orth[orth$Mouse.gene.name%in%rownames(cpm),]
    humangene <- humangene[!duplicated(humangene$Gene.name),]
    humangene <- humangene[humangene$Gene.name != "",]
    
    cpm <- cpm[humangene$Mouse.gene.name,]
    rownames(cpm) <- humangene$Gene.name
    
    cpm0 <- cpm0[humangene$Mouse.gene.name,]
    rownames(cpm0) <- humangene$Gene.name
    
    
    library(AnnotationDbi)
    library(org.Hs.eg.db)
    library(clusterProfiler)
    
    gene <- mapIds(x=org.Hs.eg.db,keys =rownames(cpm0),
                   column='ENTREZID', keytype='SYMBOL', multiVals = "first" )
    z<-data.frame(unlist(gene))
    z<-na.omit(z)
    colnames(z)<-"id"
    cpm1<-cpm[rownames(z),]
    rownames(cpm1)<-z$id
    
    ccat.v <- CompCCAT(exp = cpm1, ppiA = net13Jun12.m);
    ccat.v <- data.frame(BC = colnames(cpm1), ccat = ccat.v)
    # ccat.v$anno <- data_pbmc$anno
    # ccat.v$group <- data_pbmc$orig.ident
    
    # save(ccat.v, file = paste0("p53_groin_18_ccat.RData"))
    save(ccat.v, file = paste0(tissue.use, "_ccat.RData"))
    
}

###################### Tissue level ###############################
load("all-tissue.RData")
dir.create("CCAT-RES")

tissue.all

total.ccat.res <- data.frame()
for (i in 1:length(tissue.all)) {
    tissue.use <- tissue.all[i]; message("Start -> ", tissue.use);
    
    ccat.file <- paste0(tissue.use, "_ccat.RData"); load(ccat.file);
    
    Rdata.dir <- list.files(path = ".",
                            pattern = paste0("^", tissue.use, ".*0427.Rdata"),
                            full.names = T)
    load(Rdata.dir)
    
    ccat.v$group <- stringr::str_split(ccat.v$BC, "_", simplify = T)[,1]
    ccat.v$tissue <- stringr::str_split(ccat.v$BC, "_", simplify = T)[,2]
    ccat.v$anno_tissue <- pbmc@meta.data[ccat.v$BC, "anno_tissue"]
    ccat.v$lineage <- pbmc@meta.data[ccat.v$BC, "lineage_tissue"]
    ccat.v$sublineage <- pbmc@meta.data[ccat.v$BC, "sublineage_tissue"]
    ccat.v$anno <- pbmc@meta.data[ccat.v$BC, "anno"]
    ccat.v$depth <- pbmc@meta.data[ccat.v$BC, "depth"]
    
    total.ccat.res <- rbind(total.ccat.res, ccat.v)
    
}

# library(Seurat)
# anno<-FetchData(pbmc,vars = c("nFeature_RNA","nCount_RNA","type","ident"))
# anno$caat<-ccat.v

library(dplyr)

rank.res <- total.ccat.res
rank.res.WT <- rank.res[rank.res$group == "WT",]
rank.res.P53 <- rank.res[rank.res$group == "P53",]

# rank by difference
group.WT <- rank.res.WT %>% group_by(tissue) %>% summarise(med = median(ccat))
group.P53 <- rank.res.P53 %>% group_by(tissue) %>% summarise(med = median(ccat))
group.P53$WT <- group.WT$med
group.P53$diff <- group.P53$med - group.P53$WT
group.P53 <- group.P53[order(-group.P53$diff),]


total.ccat.res$tissue <- factor(total.ccat.res$tissue, 
                                     levels = group.P53$tissue)


rank.res <- aggregate(rank.res, by = list(rank.res$tissue), FUN = median)

group.num <- rank.res %>% group_by()
rank.res <- rank.res[order(-rank.res$ccat),]
total.ccat.res$anno_tissue <- factor(total.ccat.res$anno_tissue, levels = rank.res$Group.1)

library(ggplot2)
library(ggpubr)

ggplot(total.ccat.res, aes(x = tissue, y = ccat, col = group)) +
    geom_boxplot(alpha=0.9) + 
    stat_compare_means(aes(label = ..p.signif..), method="wilcox.test") + 
    scale_fill_manual(values = c("#fda45e","#6596ef")) +
    scale_color_manual(values = c("#fda45e","#6596ef")) +
    xlab("Tissue") + 
    ylab("CCAT score") +
    theme_bw() +
    # labs(title = "Thymus") +
    theme(axis.text.x = element_text(size=10, angle = 40, hjust = 1), 
          axis.text.y = element_text(size=20),
          axis.title.x = element_text(size=20),
          axis.title.y = element_text(size=20)) +
    theme(panel.border = element_blank(),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          axis.line = element_line(colour = "black"))

ggsave("All-tissue-ccat-diff.pdf", width = 12, height = 6)

################### Cell type level ##################################
load("all-tissue.RData")
tissue.all
dir.create("CCAT-RES")

total.ccat.res <- data.frame()
for (i in 1:length(tissue.all)) {
    tissue.use <- tissue.all[i]; message("Start -> ", tissue.use);
    
    ccat.file <- paste0(tissue.use, "_ccat.RData"); load(ccat.file);
    
    Rdata.dir <- list.files(path = ".",
                            pattern = paste0("^", tissue.use, ".*Rdata"),
                            full.names = T)
    load(Rdata.dir)
    
    ccat.v$group <- stringr::str_split(ccat.v$BC, "_", simplify = T)[,1]
    ccat.v$tissue <- stringr::str_split(ccat.v$BC, "_", simplify = T)[,2]
    ccat.v$anno <- pbmc@meta.data[ccat.v$BC, "anno"]
    ccat.v$anno_tissue <- pbmc@meta.data[ccat.v$BC, "anno_tissue"]
    ccat.v$lineage <- pbmc@meta.data[ccat.v$BC, "lineage_tissue"]
    ccat.v$sublineage <- pbmc@meta.data[ccat.v$BC, "sublineage_tissue"]
    
    
    total.ccat.res <- rbind(total.ccat.res, ccat.v)
    
    rm(pbmc)
}

save(total.ccat.res, file = "CCAT-RES/total.ccat.res.RData")

total.ccat.res <- ccat.v

rank.res <- total.ccat.res
rank.res <- rank.res[rank.res$group == "WT",]
rank.res <- aggregate(rank.res$ccat, by = list(rank.res$anno_tissue),FUN = median)
rank.res <- rank.res[order(-rank.res$x),]
total.ccat.res$anno_tissue <- factor(total.ccat.res$anno_tissue, levels = rank.res$Group.1)

library(ggplot2)
library(ggpubr)

total.ccat.res <- total.ccat.res[total.ccat.res$tissue == "BM",]
total.ccat.res <- total.ccat.res[total.ccat.res$sublineage == "Myeloid",]
total.ccat.res$anno <- gsub("pre B", "Pre B", total.ccat.res$anno)


ggplot(total.ccat.res, aes(x = reorder(anno, -ccat), y = ccat, col = group)) +
    geom_boxplot(alpha=0.9) + 
    stat_compare_means(aes(label = ..p.signif..), method="wilcox.test") + 
    scale_fill_manual(values = c("#fda45e","#6596ef")) +
    scale_color_manual(values = c("#fda45e","#6596ef")) +
    xlab("Tissue") + 
    ylab("CCAT score") +
    theme_bw() +
    # facet_wrap( ~ tissue, ncol = 4, scales = "free_x") +
    # labs(title = "Thymus") +
    theme(axis.text.x = element_text(size=10, angle = 40, hjust = 1), 
          axis.text.y = element_text(size=20),
          axis.title.x = element_text(size=20),
          axis.title.y = element_text(size=20)) +
    theme(panel.border = element_blank(),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          axis.line = element_line(colour = "black"))

ggsave("HSC-ccat.pdf", width = 4, height = 4)
ggsave("CCAT-RES/TOTAL_sublineage.pdf", width = 23, height = 30)


ggplot(anno,aes(ident,nFeature_RNA,fill=type,col=type))+geom_boxplot(alpha=0.9)+
  stat_compare_means(aes(label = ..p.signif..),method="wilcox.test")+
  scale_fill_manual(values = c("#fda45e","#6596ef"))+scale_color_manual(values = c("#fda45e","#6596ef"))+
  theme(axis.text.x = element_text( size = 20))+
  theme(axis.text.x = element_text( size = 20),
        axis.text.y = element_text( size = 20),
        axis.title.x = element_text(size=20),
        axis.title.y = element_text(size=20) )+
  theme_bw() +
  theme(panel.border = element_blank(),panel.grid.major = element_blank(),panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"))

write.csv(anno,file = "./ccat_xbp1_embryo.csv",quote = F)


#---------------------------
library(Seurat)

total.ccat.res <- data.frame()
for (i in 1:length(tissue.all)) {
    tissue.use <- tissue.all[i]; message("Start -> ", tissue.use);
    
    Rdata.dir <- list.files(path = ".",
                            pattern = paste0("^", tissue.use, ".*Rdata"),
                            full.names = T)
    load(Rdata.dir)
    
    ccat.crt <- total.ccat.res[match(Cells(pbmc), total.ccat.res$BC),]
    pbmc$ccat <- ccat.crt$ccat
    
    min.ccat <- min(pbmc$ccat)
    max.ccat <- max(pbmc$ccat)
    pbmc$ccat <- (pbmc$ccat - min.ccat) / (max.ccat - min.ccat)
    
    p1 <- FeaturePlot(pbmc, features = 'ccat', raster = F, 
                      min.cutoff = 0.25, max.cutoff = 0.75,
                      split.by = 'mouse', ncol = 3) +
        scale_color_gradientn( colours = c("#2166AC", '#A6DBA0', "Yellow"),  
                               limits = c(0.25, 0.75)) # #B2182B
    p1
    
    Idents(pbmc) <- pbmc$anno_tissue
    col_flg <- colorRampPalette(brewer.pal(12, "Paired"))(length(levels(Idents(pbmc))))
    p1 <- DimPlot(pbmc, reduction = "umap", label = T, pt.size = 0.8,
                  label.size = 5, cols = col_flg, split.by = "orig.ident")
    p1
    
    pdf(paste0(tissue.use, "_ccat.pdf"), width = 4.5, height = 4)
    print(p1)
    dev.off()
    
    
}


