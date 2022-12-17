library(Seurat)
library(reshape2)
library(ggplot2)
library(dplyr)
library(forcats)


dirs <- list.files(path = ".", pattern = "merge_only", recursive = T)
dirs <- dirs[dirs != "WT_0562/WT_0562_merge_only.RData"]

results <- data.frame()
for (i in 1:length(dirs)) {
    message(dirs[i])
    load(dirs[i])
    
    temp <- as.data.frame(table(pbmc$tissue))
    temp$origin <- paste(unique(pbmc$orig.ident), unique(pbmc$mouse), sep = "_")
    temp$group <- unique(pbmc$orig.ident)
    results <- rbind(results, temp)
    gc()
}

colnames(results) <- c("tissue", "num", "origin", "group")
tissue.sum <- results %>%
    group_by(tissue) %>%
    summarise(sum = sum(num)) %>% 
    mutate(tissue = fct_reorder(tissue, sum))

results$tissue <- factor(results$tissue, levels = levels(tissue.sum$tissue))

# results$num[results$group == "WT"] <- -results$num[results$group == "WT"]

# plot
# scale_fill_manual(values=c("Fair" = "red", "Good" = "blue", "Very Good" = "green" , Premium = "orange", Ideal = "yellow"))

col_flg <- read.csv("color_p53_ALL_tissue.csv")
results <- results %>% group_by(tissue, group) %>% summarise(sum = sum(num))
results$color <- col_flg$color[match(results$tissue, col_flg$tag)]

p <- ggplot(results, aes(x = tissue, y = sum)) +
    geom_bar(stat = "identity", position = "stack", 
             aes(color = tissue),
             fill = ifelse(results$group == "P53", results$color, 'white'),
             color = results$color,
             lwd = 0.8,
             width = 0.8) +
    # facet_grid(group~.) +
    coord_flip() +
    # scale_color_simpsons() +
    theme(axis.text = element_text(size= 11, colour = "black"),
          axis.title = element_text(size = 14, colour = "black", face = "bold"),
          panel.background = element_blank(),
          panel.grid = element_blank(),
          plot.margin = unit(rep(2, 4), 'lines')) +
    labs(y = "Cell count", x = "Tissue")
p

pdf("Num_all.pdf", height = 7, width = 5)
print(p)
dev.off()
