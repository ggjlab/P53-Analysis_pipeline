library(dplyr)
library(tibble)
library(ggplot2)
library(ggpubr)
dd <- read.table("./inferCNV_data/17_HMM_predHMMi6.hmm_mode-cells.pred_cnv_genes.dat",header = T)
dd[1:2,]
ko_clone.expr <- dd[,c(1,4,3)]
ko_clone.expr <- reshape2::dcast(ko_clone.expr,gene~cell_group_name)
rownames(ko_clone.expr) <- ko_clone.expr$gene
ko_clone.expr <- ko_clone.expr[,-1]
ko_clone.expr[1:2,1:2]
ko_clone.expr[is.na(ko_clone.expr)]=3
#---------cnv score------------------------------------
expr.scale <- scale(t(ko_clone.expr))
tmp1 <- sweep(expr.scale, 2, apply(expr.scale, 2, min),'-')
tmp2 <- apply(expr.scale, 2, max) - apply(expr.scale,2,min)
expr_1 <- t(2*sweep(tmp1, 2, tmp2, "/")-1)
cnv_score <- as.data.frame(colSums(expr_1 * expr_1))
colnames(cnv_score)="cnv_score"
cnv_score <- rownames_to_column(cnv_score, var='cell')
cnv_score_ko <- cnv_score[grep("P53",cnv_score$cell),]
cnv_score_ko$Type <- "KO"
cnv_score <- cnv_score_ko
cnv_score$cell <- gsub("P53_","",cnv_score$cell)
rownames(cnv_score) <- cnv_score$cell
#
cell_use <- read.csv("./inferCNV_data/barcode_clone-0120.csv",row.names = 1)
cell_use$bc <- gsub("P53_","",cell_use$bc)
cnv_score <- cnv_score[cell_use$bc,]
cnv_score$clone <- cell_use$clone
value <- cnv_score$cnv_score
thresthold <- median(value) - 1 * sd(value) 
thresthold
cnv_score %>% mutate(condition=if_else(.$cnv_score <= thresthold,'non-malignant','malignant')) -> cnv_score 
ggplot(cnv_score,aes(x=clone,y=cnv_score))+
  geom_boxplot() +
  theme_classic()

n_s_s <- table(cnv_score[,c("clone","condition")])
n_s_s <- as.data.frame(n_s_s)
n_s_s[1:2,]
ggplot(n_s_s,aes(x=clone,y=Freq,fill=condition))+
  geom_col(position = "fill") +
  theme_classic()


