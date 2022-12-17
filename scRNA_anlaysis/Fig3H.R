library(Seurat)
library(clusterProfiler)
library(fgsea)
library(AUCell)


load("all-tissue.RData")

genes <- read.csv("sarcoma_gene_set.csv")
genes <- genes$gene_mouse
genes <- genes[!is.na(genes)]


for (i in 1:18) {
    tissue.use <- tissue.all[i]
    message("Start -> ", tissue.use)
    
    Rdata.dir <- list.files(path = ".",
                            pattern = paste0("^", tissue.use, ".*0427.Rdata"),
                            full.names = T)
    load(Rdata.dir)
    
    rankfile <- paste0(tissue.use, "-rank.RData")
    if (file.exists(rankfile)) {
        load(rankfile)
    } else {
        if (dim(pbmc)[2] > 100000) {
            source("asmatrix.r")
            exprMatrix <- as_matrix(pbmc@assays$RNA@counts)
            
        } else {
            exprMatrix <- as.matrix(pbmc@assays$RNA@counts)
        }
        cells_rankings <- AUCell_buildRankings(exprMatrix, nCores = 16, plotStats = T)
        save(cells_rankings, file = rankfile)
        rm(exprMatrix)
        gc()
    }
    
    geneSets <- list(sarcoma = genes)
    cells_AUC <- AUCell_calcAUC(geneSets, 
                                cells_rankings, 
                                # aucMaxRank = nrow(cells_rankings)*0.1, 
                                aucMaxRank = 200,
                                nCores = 16)
    
    res <- t(getAUC(cells_AUC))
    res <- res[Cells(pbmc), ]
    res <- as.data.frame(res)
    
    res$BC <- rownames(res)
    res$group <- stringr::str_split(res$BC, "_", simplify = T)[,1]
    res$tissue <- stringr::str_split(res$BC, "_", simplify = T)[,2]
    res$anno_tissue <- pbmc@meta.data[res$BC, "anno_tissue"]
    res$lineage <- pbmc@meta.data[res$BC, "lineage_tissue"]
    res$sublineage <- pbmc@meta.data[res$BC, "sublineage_tissue"]
    res$anno <- pbmc@meta.data[res$BC, "anno"]
    res$depth <- pbmc@meta.data[res$BC, "depth"]
    res$mouse <- pbmc@meta.data[res$BC, "mouse"]
    res$gene <- pbmc@meta.data[res$BC, "nFeature_RNA"]
    
    
    save(res, file = paste0("./sarcoma/", tissue.use, "_sarcoma.RData"))
    
}

file.list <- list.files(pattern = "sarcoma.RData")
total.cmyc.res <- data.frame()
for (i in seq(file.list)) {
    load(file.list[i])
    message(file.list[i])
    res <- res[c('res', "BC")]
    total.cmyc.res <- rbind(total.cmyc.res, res)
}

save(total.cmyc.res, file = "total.sarcoma.res.RData")

total.cmyc.res <- total.cmyc.res[total.cmyc.res$gene >= 200, ]
total.cmyc.res <- total.cmyc.res[total.cmyc.res$lineage != "Unknown",]

rank.res <- total.cmyc.res
rank.res <- rank.res[rank.res$group == "WT",]
rank.res <- aggregate(rank.res, by = list(rank.res$sublineage),FUN = median)
rank.res <- rank.res[order(-rank.res$cmyc),]

total.cmyc.res$tissue <- factor(total.cmyc.res$tissue, levels = rank.res$Group.1)
total.cmyc.res$lineage <- factor(total.cmyc.res$lineage, levels = rank.res$Group.1)
total.cmyc.res$sublineage <- factor(total.cmyc.res$sublineage, levels = rank.res$Group.1)

library(ggplot2)
library(ggpubr)

temp <- data.frame()
for (i in seq(tissue.all)) {
    tissue.use <- tissue.all[i]
    message("Start -> ", tissue.use)
    
    Rdata.dir <- list.files(path = "/media/ggj/myqFiles/wxr_p53/RData/1_Tissue_wide/",
                            pattern = paste0("^", tissue.use, ".*0427.Rdata"),
                            full.names = T)
    load(Rdata.dir)
    
    meta <- data.frame(BC = rownames(pbmc@meta.data),
                       cls = pbmc@meta.data$seurat_clusters)
    temp <- rbind(temp, meta)
    
}




for (i in seq(tissue.all)) {
    tissue.use <- tissue.all[i]
    cmyc.res <- total.cmyc.res[total.cmyc.res$tissue == tissue.use,]
    
    p1 <- ggplot(cmyc.res, aes(x = reorder(subanno, -cmyc), 
                               y = cmyc, col = group)) +
        geom_boxplot(alpha=0.9) + 
        stat_compare_means(aes(label = ..p.signif..), method="wilcox.test") + 
        scale_fill_manual(values = c("#fda45e","#6596ef")) +
        scale_color_manual(values = c("#fda45e","#6596ef")) +
        xlab("Tissue") + 
        ylab("AUC score") +
        theme_bw() +
        # facet_wrap(. ~ tissue) +
        # labs(title = "Thymus") +
        theme(axis.text.x = element_text(size=10, angle = 40, hjust = 1), 
              axis.text.y = element_text(size=20),
              axis.title.x = element_text(size=20),
              axis.title.y = element_text(size=20)) +
        theme(panel.border = element_blank(),
              panel.grid.major = element_blank(),
              panel.grid.minor = element_blank(),
              axis.line = element_line(colour = "black"))
    
    temp <- length(unique(cmyc.res$subanno))
    pdf(paste0(tissue.use, '-cmyc.pdf'), width = temp/2, height = 5)
    print(p1)
    dev.off()
}

ggplot(total.cmyc.res, aes(x = reorder(anno_tissue, -cmyc), 
                           y = cmyc, col = group)) +
    geom_boxplot(alpha=0.9) + 
    stat_compare_means(aes(label = ..p.signif..), method="wilcox.test") + 
    scale_fill_manual(values = c("#fda45e","#6596ef")) +
    scale_color_manual(values = c("#fda45e","#6596ef")) +
    xlab("Tissue") + 
    ylab("AUC score") +
    theme_bw() +
    facet_wrap(. ~ tissue) +
    # labs(title = "Thymus") +
    theme(axis.text.x = element_text(size=10, angle = 40, hjust = 1), 
          axis.text.y = element_text(size=20),
          axis.title.x = element_text(size=20),
          axis.title.y = element_text(size=20)) +
    theme(panel.border = element_blank(),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          axis.line = element_line(colour = "black"))

ggsave("cmyc-tissue-all-200gene-0512.pdf", width = 12, height = 7)
ggsave("cmyc-sublineage-200gene-0512.pdf", width = 12, height = 7)


