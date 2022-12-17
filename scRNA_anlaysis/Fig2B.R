library(Seurat)
library(clusterProfiler)
library(fgsea)
library(AUCell)


load("all-tissue.RData")

orth <- read.csv("mart_export.txt")

gmt.file <- "h.all.v7.5.1.symbols.gmt"
pathways <- gmtPathways(gmt.file)

data <- readxl::read_xlsx("model1.xlsx")
genes1 <- data$Core_Module
genes1 <- genes1[!is.na(genes1)]
genes2 <- data$PrC_Module
genes2 <- genes2[!is.na(genes2)]
genes3 <- data$Myc_Module
genes3 <- genes3[!is.na(genes3)]


orth <- orth[orth$Mouse.gene.name != "",]
orth <- orth[orth$Gene.name != "",]
orth <- orth[orth$Mouse.homology.type == "ortholog_one2one",]
orth <- orth[!duplicated(orth$Gene.name),]

rownames(orth) <- orth$Gene.name
cmyc1.mouse <- orth[cmyc1.human, "Mouse.gene.name"]
cmyc1.mouse <- cmyc1.mouse[!is.na(cmyc1.mouse)]
cmyc2.mouse <- orth[cmyc2.human, "Mouse.gene.name"]
cmyc2.mouse <- cmyc2.mouse[!is.na(cmyc2.mouse)]

cmyc.total <- c(cmyc1.mouse, cmyc2.mouse)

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
    
    geneSets <- list(list1 = genes1, list2 = genes2,
                     list3 = genes3)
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
    
    
    save(res, file = paste0(tissue.use, "_model.RData"))
    
}

file.list <- list.files(pattern = "model.RData")
total.cmyc.res <- data.frame()
for (i in seq(file.list)) {
    load(file.list[i])
    message(file.list[i])
    total.cmyc.res <- rbind(total.cmyc.res, res)
}

total.model.res <- total.cmyc.res
save(total.model.res, file = "total.model.res.RData")

total.cmyc.res <- total.cmyc.res[total.cmyc.res$gene >= 200, ]
total.cmyc.res <- total.cmyc.res[total.cmyc.res$lineage != "Unknown",]

rank.res <- total.cmyc.res
rank.res <- rank.res[rank.res$group == "WT",]
rank.res <- aggregate(rank.res, by = list(rank.res$tissue),FUN = median)
rank.res <- rank.res[order(-rank.res$list1),]

total.cmyc.res$tissue <- factor(total.cmyc.res$tissue, levels = rank.res$Group.1)
# total.cmyc.res$lineage <- factor(total.cmyc.res$lineage, levels = rank.res$Group.1)
# total.cmyc.res$sublineage <- factor(total.cmyc.res$sublineage, levels = rank.res$Group.1)

library(ggplot2)
library(ggpubr)

temp <- data.frame()
for (i in seq(tissue.all)) {
    tissue.use <- tissue.all[i]
    message("Start -> ", tissue.use)
    
    Rdata.dir <- list.files(path = ".",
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

ggplot(total.model.res, aes(x = reorder(tissue, -list1), 
                           y = list1, col = group)) +
    geom_boxplot(alpha=0.9) + 
    stat_compare_means(aes(label = ..p.signif..), method="wilcox.test") + 
    scale_fill_manual(values = c("#fda45e","#6596ef")) +
    scale_color_manual(values = c("#fda45e","#6596ef")) +
    xlab("Tissue") + 
    ylab("AUC score") +
    theme_bw() +
    # facet_wrap(. ~ tissue, scales = 'free') +
    # labs(title = "Thymus") +
    theme(axis.text.x = element_text(size=10, angle = 40, hjust = 1), 
          axis.text.y = element_text(size=20),
          axis.title.x = element_text(size=20),
          axis.title.y = element_text(size=20)) +
    theme(panel.border = element_blank(),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          axis.line = element_line(colour = "black"))

ggsave("model-Core-tissue-all-200gene-0727.pdf", width = 12, height = 7)
ggsave("cmyc-sublineage-200gene-0512.pdf", width = 12, height = 7)


