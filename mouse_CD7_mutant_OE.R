#CD7 KO P14 cells transduced with WT CD7 or signaling-mutant CD7 (Y192F/T202A/Y209F), or untransduced
#day 15 after LCMV clone 13; liver and spleen, plus naive CD7 KO P14 cells
#needs the seven per-sample h5 files the associated GEO submission
#and hyslop_2025_KO_vs_WT_liver_Tim3.txt, derived from Hyslop et al., Cell Reports 2025
#run from the folder this script is in; figures/ and tables/ are made there

library(Seurat)
library(ggplot2)
library(cowplot)
library(ggrepel)
library(org.Mm.eg.db)

theme_set(theme_cowplot())
grDevices::pdf.options(useDingbats = FALSE)

options(future.globals.maxSize = 64 * 1024^3)

#the folder with the seven h5 files from GEO
data_directory <- "" #put data directory here

dir.create("figures", showWarnings = FALSE)
dir.create("tables", showWarnings = FALSE)


######load data

naive_ko_spleen.data <- Read10X_h5(file.path(data_directory, "pool3_naive_ko_spleen_sample_filtered_feature_bc_matrix.h5"))
naive_ko_spleen <- CreateSeuratObject(counts = naive_ko_spleen.data$`Gene Expression`, assay = "RNA", project = "naive_ko_spleen")
naive_ko_spleen <- RenameCells(naive_ko_spleen, add.cell.id = "naive_ko_spleen")

untransduced_spleen.data <- Read10X_h5(file.path(data_directory, "pool3_untransduced_spleen_sample_filtered_feature_bc_matrix.h5"))
untransduced_spleen <- CreateSeuratObject(counts = untransduced_spleen.data$`Gene Expression`, assay = "RNA", project = "untransduced_spleen")
untransduced_spleen <- RenameCells(untransduced_spleen, add.cell.id = "untransduced_spleen")

untransduced_liver.data <- Read10X_h5(file.path(data_directory, "pool3_untransduced_liver_sample_filtered_feature_bc_matrix.h5"))
untransduced_liver <- CreateSeuratObject(counts = untransduced_liver.data$`Gene Expression`, assay = "RNA", project = "untransduced_liver")
untransduced_liver <- RenameCells(untransduced_liver, add.cell.id = "untransduced_liver")

WT_spleen.data <- Read10X_h5(file.path(data_directory, "pool1_WT_spleen_sample_filtered_feature_bc_matrix.h5"))
WT_spleen <- CreateSeuratObject(counts = WT_spleen.data$`Gene Expression`, assay = "RNA", project = "WT_spleen")
WT_spleen <- RenameCells(WT_spleen, add.cell.id = "WT_spleen")

WT_liver.data <- Read10X_h5(file.path(data_directory, "pool1_WT_liver_sample_filtered_feature_bc_matrix.h5"))
WT_liver <- CreateSeuratObject(counts = WT_liver.data$`Gene Expression`, assay = "RNA", project = "WT_liver")
WT_liver <- RenameCells(WT_liver, add.cell.id = "WT_liver")

Mut_spleen.data <- Read10X_h5(file.path(data_directory, "pool2_Mut_spleen_sample_filtered_feature_bc_matrix.h5"))
Mut_spleen <- CreateSeuratObject(counts = Mut_spleen.data$`Gene Expression`, assay = "RNA", project = "Mut_spleen")
Mut_spleen <- RenameCells(Mut_spleen, add.cell.id = "Mut_spleen")

Mut_liver.data <- Read10X_h5(file.path(data_directory, "pool2_Mut_liver_sample_filtered_feature_bc_matrix.h5"))
Mut_liver <- CreateSeuratObject(counts = Mut_liver.data$`Gene Expression`, assay = "RNA", project = "Mut_liver")
Mut_liver <- RenameCells(Mut_liver, add.cell.id = "Mut_liver")

alldata <- merge(naive_ko_spleen, c(untransduced_spleen, untransduced_liver,
                                    WT_spleen, WT_liver, Mut_spleen, Mut_liver))
alldata[["RNA"]] <- JoinLayers(alldata[["RNA"]]) #merge splits the counts into one layer per sample

rm(list = c("naive_ko_spleen.data", "untransduced_spleen.data", "untransduced_liver.data",
            "WT_spleen.data", "WT_liver.data", "Mut_spleen.data", "Mut_liver.data"))
rm(list = c("naive_ko_spleen", "untransduced_spleen", "untransduced_liver",
            "WT_spleen", "WT_liver", "Mut_spleen", "Mut_liver"))


alldata$sample <- factor(alldata$orig.ident,
                         levels = c("naive_ko_spleen", "untransduced_spleen", "untransduced_liver",
                                    "WT_spleen", "WT_liver", "Mut_spleen", "Mut_liver"))

alldata$tissue <- "spleen"
alldata$tissue[alldata$sample %in% c("untransduced_liver", "WT_liver", "Mut_liver")] <- "liver"

alldata$condition <- "untransduced"
alldata$condition[alldata$sample == "naive_ko_spleen"] <- "naive"
alldata$condition[alldata$sample %in% c("WT_spleen", "WT_liver")] <- "WT"
alldata$condition[alldata$sample %in% c("Mut_spleen", "Mut_liver")] <- "Mut"

Idents(alldata) <- "sample"

dim(alldata)[2] #59,776 cells before QC
table(alldata$sample)

sample_colors <- c("gray60", "salmon", "firebrick", "dodgerblue", "blue", "orange", "darkorange3")
names(sample_colors) <- c("naive_ko_spleen", "untransduced_spleen", "untransduced_liver",
                          "WT_spleen", "WT_liver", "Mut_spleen", "Mut_liver")

condition_colors <- c("untransduced" = "firebrick", "WT" = "blue", "Mut" = "darkorange3")


######QC

alldata[["percent.mt"]] <- PercentageFeatureSet(alldata, pattern = "^mt-") #mitochondrial
alldata[["percent.hb"]] <- PercentageFeatureSet(alldata, pattern = "^Hb[ab]-") #hemoglobin, mostly ambient RNA

VlnPlot(alldata, features = "percent.mt", pt.size = 0, cols = sample_colors) &
  scale_y_continuous(limits = c(0,20)) & geom_hline(yintercept = 5) #cut at 5

VlnPlot(alldata, features = "nCount_RNA", pt.size = 0, cols = sample_colors) &
  scale_y_log10() & geom_hline(yintercept = 2000) & geom_hline(yintercept = 50000) #cut at 2000 and 50000

VlnPlot(alldata, features = "nFeature_RNA", pt.size = 0, cols = sample_colors) &
  scale_y_log10() & geom_hline(yintercept = 1000) #cut at >1000

VlnPlot(alldata, features = "percent.hb", pt.size = 0, cols = sample_colors) & geom_hline(yintercept = 1) #cut at 1

alldata <- subset(alldata, subset = percent.mt < 5 &
                    nCount_RNA > 2000 &
                    nCount_RNA < 50000 &
                    nFeature_RNA > 1000 &
                    percent.hb < 1)

dim(alldata)[2] #51,059 cells after QC
table(alldata$sample)


######normalize and cluster

alldata <- NormalizeData(alldata)

alldata <- SCTransform(alldata, assay = "RNA")

VariableFeatures(alldata) <- setdiff(VariableFeatures(alldata), c("Cd7", "Thy1"))

alldata <- RunPCA(alldata)

dims.to.use <- 20
neighbors <- 100
min.distance <- 0.05

alldata <- FindNeighbors(alldata, dims = 1:dims.to.use, k.param = neighbors)

alldata <- FindClusters(alldata, resolution = 0.2, method = "igraph", algorithm = 2)
alldata <- BuildClusterTree(alldata, reorder.numeric = TRUE, reorder = TRUE, dims = 1:dims.to.use)

alldata <- RunUMAP(alldata, dims = 1:dims.to.use, n.neighbors = neighbors, min.dist = min.distance)


cluster_means <- AverageExpression(alldata, assays = "SCT", layer = "data", group.by = "tree.ident")$SCT
cluster_means <- as.matrix(cluster_means)
cluster_means <- log1p(cluster_means)
tree_genes <- intersect(VariableFeatures(alldata, assay = "SCT"), rownames(cluster_means))
cluster_means <- cluster_means[tree_genes,]

colnames(cluster_means) <- gsub("^g", "", colnames(cluster_means))

cluster_means <- cluster_means[,colnames(cluster_means) != "2"]

cluster_tree_euclidean <- hclust(dist(t(cluster_means)), method = "average")
euclidean_order <- cluster_tree_euclidean$labels[cluster_tree_euclidean$order]
euclidean_order #5 1 3 6 7 9 4 8

cluster_order <- c(euclidean_order, "2")

alldata$cluster_id <- factor(alldata$tree.ident, levels = cluster_order)
levels(alldata$cluster_id) <- 1:9

Idents(alldata) <- "cluster_id"

table(alldata$cluster_id)
#1 - naive. Ccr7, Sell, Lef1. 3,593 cells
#2 - dividing. Mki67, Top2a. 4,055 cells
#3 - dividing effectors, Cx3cr1 high. 1,778 cells
#4 - emerging Tpex. 4,476 cells
#5 - Tpex. Tcf7, Slamf6, Cxcr5. spleen enriched. 9,506 cells
#6 - CX3CR1- CD101-. Cxcr6, tissue resident. 6,575 cells
#7 - CX3CR1- CD101+, terminally exhausted. Gzma, Cd101, Havcr2. 1,408 cells
#8 - CX3CR1+ effectors. 19,050 cells
#9 - contaminants, not P14 cells. 618 cells

table(alldata$cluster_id, alldata$sample)

cluster_colors <- c("gray60",   #1 naive
                    "#7B4EA3",  #2 dividing
                    "#A98CC4",  #3 dividing effectors
                    "#82B3D9",  #4 emerging Tpex
                    "#1B75BA",  #5 Tpex
                    "#FDD67E",  #6 CX3CR1- CD101-
                    "#FBB414",  #7 CX3CR1- CD101+
                    "#028644",  #8 CX3CR1+ effectors
                    "black")    #9 contaminants
names(cluster_colors) <- c("1", "2", "3", "4", "5", "6", "7", "8", "9")


######UMAPs

umap_1 <- alldata@reductions$umap@cell.embeddings[,1]
umap_2 <- alldata@reductions$umap@cell.embeddings[,2]

axis_x <- min(umap_1) - 1
axis_y <- min(umap_2) - 1
axis_length <- 3

DimPlot(alldata, group.by = "sample", cols = sample_colors, shuffle = TRUE, pt.size = 0.1) +
  ggtitle(NULL) +
  theme_void() +
  annotate("segment", x = axis_x, y = axis_y, xend = axis_x + axis_length, yend = axis_y,
           arrow = arrow(length = unit(2, "mm"), type = "closed"), linewidth = 0.4) +
  annotate("segment", x = axis_x, y = axis_y, xend = axis_x, yend = axis_y + axis_length,
           arrow = arrow(length = unit(2, "mm"), type = "closed"), linewidth = 0.4) +
  annotate("text", x = axis_x + axis_length / 2, y = axis_y - 1, label = "UMAP-1", size = 2.5) +
  annotate("text", x = axis_x - 1, y = axis_y + axis_length / 2, label = "UMAP-2", size = 2.5, angle = 90)
ggsave("figures/umap_by_sample.pdf", height = 4, width = 6)

DimPlot(alldata, cols = cluster_colors, label = FALSE, pt.size = 0.1, shuffle = TRUE) +
  theme_void() +
  annotate("segment", x = axis_x, y = axis_y, xend = axis_x + axis_length, yend = axis_y,
           arrow = arrow(length = unit(2, "mm"), type = "closed"), linewidth = 0.4) +
  annotate("segment", x = axis_x, y = axis_y, xend = axis_x, yend = axis_y + axis_length,
           arrow = arrow(length = unit(2, "mm"), type = "closed"), linewidth = 0.4) +
  annotate("text", x = axis_x + axis_length / 2, y = axis_y - 1, label = "UMAP-1", size = 2.5) +
  annotate("text", x = axis_x - 1, y = axis_y + axis_length / 2, label = "UMAP-2", size = 2.5, angle = 90)
ggsave("figures/umap_by_cluster.pdf", height = 4, width = 5)


######heatmap of the lineage genes

heatmap_genes <- c("Ccr7", "Sell", "Lef1",
                   "Tcf7", "Slamf6", "Cxcr5",
                   "Cx3cr1", "Gzma", "Gzmb",
                   "Pdcd1", "Havcr2", "Cd101",
                   "Cd69", "Cxcr6",
                   "Mki67", "Top2a")

heatmap_means <- AverageExpression(alldata, assays = "SCT", layer = "data",
                                   features = heatmap_genes, group.by = "cluster_id")$SCT
heatmap_means <- as.matrix(heatmap_means)
heatmap_means <- log1p(heatmap_means)
colnames(heatmap_means) <- gsub("^g", "", colnames(heatmap_means))

heatmap_means <- heatmap_means[,colnames(heatmap_means) != "9"]

heatmap_z <- heatmap_means
for(i in 1:dim(heatmap_means)[1]){
  heatmap_z[i,] <- (heatmap_means[i,] - mean(heatmap_means[i,])) / sd(heatmap_means[i,])
}

round(heatmap_z, 1)

heatmap_long <- as.data.frame(as.table(heatmap_z))
colnames(heatmap_long) <- c("gene", "cluster", "z")

heatmap_long$block <- "other"
heatmap_long[heatmap_long$gene %in% c("Ccr7", "Sell", "Lef1"), "block"] <- "Naive"
heatmap_long[heatmap_long$gene %in% c("Tcf7", "Slamf6", "Cxcr5"), "block"] <- "Progenitor"
heatmap_long[heatmap_long$gene %in% c("Cx3cr1", "Gzma", "Gzmb"), "block"] <- "Effector"
heatmap_long[heatmap_long$gene %in% c("Pdcd1", "Havcr2", "Cd101"), "block"] <- "Exhaustion\nlineage"
heatmap_long[heatmap_long$gene %in% c("Cd69", "Cxcr6"), "block"] <- "Residency"
heatmap_long[heatmap_long$gene %in% c("Mki67", "Top2a"), "block"] <- "Division"

table(heatmap_long$block)

heatmap_long$gene <- factor(heatmap_long$gene, levels = rev(heatmap_genes))
heatmap_long$block <- factor(heatmap_long$block,
                             levels = c("Naive", "Progenitor", "Effector", "Exhaustion\nlineage", "Residency", "Division"))

heatmap_plot <- ggplot(heatmap_long, aes(x = cluster, y = gene, fill = z)) +
  geom_tile(color = "black", linewidth = 0.2) +
  scale_fill_gradient2(low = "#2166AC", mid = "grey97", high = "#B2182B", midpoint = 0, name = "z score") +
  facet_grid(block ~ ., scales = "free_y", space = "free_y") +
  theme(axis.title = element_blank(),
        axis.text.x = element_blank(),
        axis.text.y = element_text(size = 6, face = "italic", color = "black"),
        axis.ticks = element_blank(),
        strip.background = element_blank(),
        strip.text.y = element_text(size = 6, angle = 0, hjust = 0, color = "black"),
        panel.spacing = unit(1.5, "pt"),
        legend.position = "None",
        plot.margin = margin(2, 2, 0, 2))
heatmap_plot

cluster_bar <- data.frame(cluster = colnames(heatmap_z), row = "cluster")

cluster_bar_plot <- ggplot(cluster_bar, aes(x = cluster, y = row, fill = cluster)) +
  geom_tile(color = "black", linewidth = 0.2) +
  scale_fill_manual(values = cluster_colors) +
  facet_grid(row ~ .) +
  theme(legend.position = "None",
        axis.title = element_blank(),
        axis.text.x = element_text(size = 6, color = "black"),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        strip.background = element_blank(),
        strip.text.y = element_text(size = 6, angle = 0, hjust = 0, color = "white"),
        plot.margin = margin(0, 2, 2, 2))
cluster_bar_plot

heatmap_with_bar <- plot_grid(heatmap_plot, cluster_bar_plot, ncol = 1,
                              rel_heights = c(1, 0.09), align = "v", axis = "lr")
heatmap_with_bar
ggsave("figures/heatmap_lineage_genes.pdf", plot = heatmap_with_bar,
       height = 202/72, width = 163/72, units = "in")


######cluster composition of each sample

cells_per_cluster <- table(alldata$cluster_id, alldata$sample)
cells_per_cluster <- cells_per_cluster[rownames(cells_per_cluster) != "9",]

round(prop.table(cells_per_cluster, margin = 2), 3)


cluster_proportions <- as.data.frame(prop.table(cells_per_cluster, margin = 2))
colnames(cluster_proportions) <- c("cluster", "sample", "proportion")

cluster_proportions$tissue <- "Spleen"
cluster_proportions[cluster_proportions$sample %in% c("untransduced_liver", "WT_liver", "Mut_liver"), "tissue"] <- "Liver"
cluster_proportions$tissue <- factor(cluster_proportions$tissue, levels = c("Spleen", "Liver"))

cluster_proportions$condition <- "Untransduced"
cluster_proportions[cluster_proportions$sample == "naive_ko_spleen", "condition"] <- "naive"
cluster_proportions[cluster_proportions$sample %in% c("WT_spleen", "WT_liver"), "condition"] <- "WT OE"
cluster_proportions[cluster_proportions$sample %in% c("Mut_spleen", "Mut_liver"), "condition"] <- "Mut OE"

for_pies <- subset(cluster_proportions, condition != "naive")
for_pies$condition <- factor(for_pies$condition, levels = c("Untransduced", "WT OE", "Mut OE"))

table(for_pies$condition, for_pies$tissue)

ggplot(for_pies, aes(x = "", y = proportion, fill = cluster)) +
  geom_col(color = "black", linewidth = 0.2, width = 1) +
  coord_polar(theta = "y") +
  scale_fill_manual(values = cluster_colors) +
  facet_grid(condition ~ tissue, switch = "y") +
  theme_void() +
  theme(legend.position = "None", strip.background = element_blank(),
        strip.text.y.left = element_text(angle = 90))
ggsave("figures/cluster_pies.pdf", height = 5, width = 3.5)


######differential expression

alldata <- subset(alldata, subset = cluster_id != "9")
dim(alldata)[2] #50,441 cells left of 51,059

DefaultAssay(alldata) <- "RNA"
Idents(alldata) <- "sample"

#positive is higher in WT
WT_vs_untransduced_liver <- FindMarkers(alldata, ident.1 = "WT_liver", ident.2 = "untransduced_liver", logfc.threshold = 0, min.pct = 0.1)
WT_vs_untransduced_liver <- WT_vs_untransduced_liver[order(WT_vs_untransduced_liver$p_val_adj, decreasing = FALSE),]
write.table(WT_vs_untransduced_liver, file = "tables/WT_vs_untransduced_liver.txt", sep = "\t", col.names = NA)

#positive is higher in Mut
Mut_vs_untransduced_liver <- FindMarkers(alldata, ident.1 = "Mut_liver", ident.2 = "untransduced_liver", logfc.threshold = 0, min.pct = 0.1)
Mut_vs_untransduced_liver <- Mut_vs_untransduced_liver[order(Mut_vs_untransduced_liver$p_val_adj, decreasing = FALSE),]

#positive is higher in WT
WT_vs_Mut_liver <- FindMarkers(alldata, ident.1 = "WT_liver", ident.2 = "Mut_liver", logfc.threshold = 0, min.pct = 0.1)
WT_vs_Mut_liver <- WT_vs_Mut_liver[order(WT_vs_Mut_liver$p_val_adj, decreasing = FALSE),]


effectors <- subset(alldata, subset = cluster_id %in% c("3", "6", "7", "8"))
Idents(effectors) <- "sample"
table(effectors$sample)

#positive is higher in WT
WT_vs_untransduced_effector_liver <- FindMarkers(effectors, ident.1 = "WT_liver", ident.2 = "untransduced_liver", logfc.threshold = 0, min.pct = 0.1)
WT_vs_untransduced_effector_liver <- WT_vs_untransduced_effector_liver[order(WT_vs_untransduced_effector_liver$p_val_adj, decreasing = FALSE),]
write.table(WT_vs_untransduced_effector_liver, file = "tables/WT_vs_untransduced_effector_liver.txt", sep = "\t", col.names = NA)

#positive is higher in Mut
Mut_vs_untransduced_effector_liver <- FindMarkers(effectors, ident.1 = "Mut_liver", ident.2 = "untransduced_liver", logfc.threshold = 0, min.pct = 0.1)
Mut_vs_untransduced_effector_liver <- Mut_vs_untransduced_effector_liver[order(Mut_vs_untransduced_effector_liver$p_val_adj, decreasing = FALSE),]

#positive is higher in WT
WT_vs_Mut_effector_liver <- FindMarkers(effectors, ident.1 = "WT_liver", ident.2 = "Mut_liver", logfc.threshold = 0, min.pct = 0.1)
WT_vs_Mut_effector_liver <- WT_vs_Mut_effector_liver[order(WT_vs_Mut_effector_liver$p_val_adj, decreasing = FALSE),]
write.table(WT_vs_Mut_effector_liver, file = "tables/WT_vs_Mut_effector_liver.txt", sep = "\t", col.names = NA)

#positive is higher in WT
WT_vs_untransduced_effector_spleen <- FindMarkers(effectors, ident.1 = "WT_spleen", ident.2 = "untransduced_spleen", logfc.threshold = 0, min.pct = 0.1)
WT_vs_untransduced_effector_spleen <- WT_vs_untransduced_effector_spleen[order(WT_vs_untransduced_effector_spleen$p_val_adj, decreasing = FALSE),]
write.table(WT_vs_untransduced_effector_spleen, file = "tables/WT_vs_untransduced_effector_spleen.txt", sep = "\t", col.names = NA)

#positive is higher in Mut
Mut_vs_untransduced_effector_spleen <- FindMarkers(effectors, ident.1 = "Mut_spleen", ident.2 = "untransduced_spleen", logfc.threshold = 0, min.pct = 0.1)
Mut_vs_untransduced_effector_spleen <- Mut_vs_untransduced_effector_spleen[order(Mut_vs_untransduced_effector_spleen$p_val_adj, decreasing = FALSE),]


progenitors <- subset(alldata, subset = cluster_id == "5")
Idents(progenitors) <- "sample"
table(progenitors$sample)

#positive is higher in WT
WT_vs_untransduced_progenitor_spleen <- FindMarkers(progenitors, ident.1 = "WT_spleen", ident.2 = "untransduced_spleen", logfc.threshold = 0, min.pct = 0.1)
WT_vs_untransduced_progenitor_spleen <- WT_vs_untransduced_progenitor_spleen[order(WT_vs_untransduced_progenitor_spleen$p_val_adj, decreasing = FALSE),]
write.table(WT_vs_untransduced_progenitor_spleen, file = "tables/WT_vs_untransduced_progenitor_spleen.txt", sep = "\t", col.names = NA)


######volcano, WT OE vs untransduced, all liver cells

genes_to_label <- c("Cd7", "Rpl21", "Rpl24", "Gzma", "Gzmb", "Prf1", "Il18r1", "Tcf7", "Lef1", "Havcr2",
                    "Mmp16", "Klf2", "Cd8b1", "Lgals3", "S1pr1", "Cd247", "Cd226")

WT_vs_untransduced_liver$gene <- rownames(WT_vs_untransduced_liver)
WT_vs_untransduced_liver$padj_floored <- WT_vs_untransduced_liver$p_val_adj
WT_vs_untransduced_liver[WT_vs_untransduced_liver$padj_floored < 1e-300, "padj_floored"] <- 1e-300

dim(subset(WT_vs_untransduced_liver, p_val_adj < 0.05 & avg_log2FC > 0))[1] #758 higher in WT OE
dim(subset(WT_vs_untransduced_liver, p_val_adj < 0.05 & avg_log2FC < 0))[1] #1,146 higher in untransduced

ggplot(WT_vs_untransduced_liver, aes(x = avg_log2FC, y = -log10(padj_floored))) +
  geom_point(color = "gray80", size = 0.5) +
  geom_point(data = subset(WT_vs_untransduced_liver, gene %in% genes_to_label & avg_log2FC > 0),
             color = "blue", size = 1.2) +
  geom_point(data = subset(WT_vs_untransduced_liver, gene %in% genes_to_label & avg_log2FC < 0),
             color = "firebrick", size = 1.2) +
  geom_text_repel(data = subset(WT_vs_untransduced_liver, gene %in% genes_to_label & avg_log2FC > 0), aes(label = gene),
                  color = "blue", min.segment.length = 0, fontface = "italic", size = 3, max.overlaps = Inf) +
  geom_text_repel(data = subset(WT_vs_untransduced_liver, gene %in% genes_to_label & avg_log2FC < 0), aes(label = gene),
                  color = "firebrick", min.segment.length = 0, fontface = "italic", size = 3, max.overlaps = Inf) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  xlab("log2FC, WT OE vs untransduced (liver)") + ylab("-log10 padj") +
  theme(axis.title = element_text(size = 8),
        axis.text = element_text(size = 7),
        axis.line = element_line(linewidth = 0.3),
        axis.ticks = element_line(linewidth = 0.3))
ggsave("figures/volcano_WT_vs_untransduced_liver.pdf", height = 210/72, width = 180/72, units = "in")


######WT OE and Mut OE against the same untransduced cells, all liver cells

genes <- intersect(rownames(WT_vs_untransduced_liver), rownames(Mut_vs_untransduced_liver))

liver_fold_changes <- data.frame(row.names = genes,
                                 gene = genes,
                                 WT = WT_vs_untransduced_liver[genes, "avg_log2FC"],
                                 Mut = Mut_vs_untransduced_liver[genes, "avg_log2FC"])

cor.test(liver_fold_changes$WT, liver_fold_changes$Mut) #r = 0.32

ggplot(liver_fold_changes, aes(x = WT, y = Mut)) +
  geom_point(color = "gray80", size = 0.4) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  geom_hline(yintercept = 0) +
  geom_vline(xintercept = 0) +
  geom_point(data = subset(liver_fold_changes, gene %in% genes_to_label & WT > 0), color = "blue", size = 1.2) +
  geom_point(data = subset(liver_fold_changes, gene %in% genes_to_label & WT < 0), color = "firebrick", size = 1.2) +
  geom_text_repel(data = subset(liver_fold_changes, gene %in% genes_to_label & WT > 0), aes(label = gene),
                  color = "blue", min.segment.length = 0, fontface = "italic", size = 3, max.overlaps = Inf) +
  geom_text_repel(data = subset(liver_fold_changes, gene %in% genes_to_label & WT < 0), aes(label = gene),
                  color = "firebrick", min.segment.length = 0, fontface = "italic", size = 3, max.overlaps = Inf) +
  annotate("text", x = -Inf, y = Inf, hjust = -0.15, vjust = 1.3, size = 2.6, label = "r = 0.32") +
  xlab("log2FC, WT OE vs untransduced (liver)") + ylab("log2FC, Mut OE vs untransduced (liver)") +
  coord_fixed(ratio = 1, xlim = c(-1.8, 1.8), ylim = c(-1.8, 1.8)) +
  theme(axis.title = element_text(size = 8),
        axis.text = element_text(size = 7),
        axis.line = element_line(linewidth = 0.3),
        axis.ticks = element_line(linewidth = 0.3))
ggsave("figures/fold_changes_vs_untransduced_liver.pdf", height = 210/72, width = 180/72, units = "in")


######WT OE vs untransduced against WT OE vs Mut OE, all liver cells

genes <- intersect(rownames(WT_vs_untransduced_liver), rownames(WT_vs_Mut_liver))

liver_either_way <- data.frame(row.names = genes,
                               gene = genes,
                               vs_untransduced = WT_vs_untransduced_liver[genes, "avg_log2FC"],
                               vs_Mut = WT_vs_Mut_liver[genes, "avg_log2FC"])

cor.test(liver_either_way$vs_untransduced, liver_either_way$vs_Mut) #r = 0.80

ggplot(liver_either_way, aes(x = vs_untransduced, y = vs_Mut)) +
  geom_point(color = "gray80", size = 0.4) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  geom_hline(yintercept = 0) +
  geom_vline(xintercept = 0) +
  geom_point(data = subset(liver_either_way, gene %in% genes_to_label & vs_untransduced > 0), color = "blue", size = 1.2) +
  geom_point(data = subset(liver_either_way, gene %in% genes_to_label & vs_untransduced < 0), color = "firebrick", size = 1.2) +
  geom_text_repel(data = subset(liver_either_way, gene %in% genes_to_label & vs_untransduced > 0), aes(label = gene),
                  color = "blue", min.segment.length = 0, fontface = "italic", size = 3, max.overlaps = Inf) +
  geom_text_repel(data = subset(liver_either_way, gene %in% genes_to_label & vs_untransduced < 0), aes(label = gene),
                  color = "firebrick", min.segment.length = 0, fontface = "italic", size = 3, max.overlaps = Inf) +
  annotate("text", x = -Inf, y = Inf, hjust = -0.15, vjust = 1.3, size = 2.6, label = "r = 0.80") +
  xlab("log2FC, WT OE vs untransduced (liver)") + ylab("log2FC, WT OE vs Mut OE (liver)") +
  coord_fixed(ratio = 1, xlim = c(-1.8, 1.8), ylim = c(-1.8, 1.8)) +
  theme(axis.title = element_text(size = 8),
        axis.text = element_text(size = 7),
        axis.line = element_line(linewidth = 0.3),
        axis.ticks = element_line(linewidth = 0.3))
ggsave("figures/WT_vs_untransduced_against_WT_vs_Mut_liver.pdf", height = 210/72, width = 180/72, units = "in")


######fold changes against untransduced, liver effectors

fold_change_genes <- c("Cd7", "Thy1", "Rpl21", "Rpl24", "Gzma", "Gzmb", "Il18r1", "Tcf7", "Lef1", "Havcr2",
                       "Mmp16", "Klf2", "Cd8b1", "Lgals3", "S1pr1", "Cd247", "Cd226",
                       "Hexb", "Lgals1", "Cx3cr1", "Nkg7", "Prf1", "Il18rap", "Cd2")

fold_change_table <- data.frame(row.names = fold_change_genes,
                                gene = fold_change_genes,
                                WT = WT_vs_untransduced_effector_liver[fold_change_genes, "avg_log2FC"],
                                Mut = Mut_vs_untransduced_effector_liver[fold_change_genes, "avg_log2FC"],
                                WT_padj = WT_vs_untransduced_effector_liver[fold_change_genes, "p_val_adj"],
                                Mut_padj = Mut_vs_untransduced_effector_liver[fold_change_genes, "p_val_adj"])

fold_change_table <- fold_change_table[order(fold_change_table$WT, decreasing = TRUE),]
fold_change_table

for_fc_heatmap <- data.frame(gene = rep(fold_change_table$gene, 3),
                             comparison = rep(c("Untransduced", "WT OE", "Mut OE"), each = 24),
                             log2FC = c(rep(0, 24), fold_change_table$WT, fold_change_table$Mut))

for_fc_heatmap$gene <- factor(for_fc_heatmap$gene, levels = rev(fold_change_table$gene))
for_fc_heatmap$comparison <- factor(for_fc_heatmap$comparison, levels = c("Untransduced", "WT OE", "Mut OE"))

for_fc_heatmap$half <- "raised by WT OE"
for_fc_heatmap[for_fc_heatmap$gene %in% fold_change_table$gene[13:24], "half"] <- "lowered by WT OE"
for_fc_heatmap$half <- factor(for_fc_heatmap$half, levels = c("raised by WT OE", "lowered by WT OE"))

ggplot(for_fc_heatmap, aes(x = comparison, y = gene, fill = log2FC)) +
  geom_tile(color = "black", linewidth = 0.2) +
  scale_fill_gradient2(low = "#2166AC", mid = "grey97", high = "#B2182B", midpoint = 0,
                       limits = c(-1, 1), oob = scales::squish, name = "log2FC vs.\nuntransduced") +
  facet_wrap(~half, scales = "free_y") +
  theme(axis.title = element_blank(),
        axis.text.x = element_text(size = 7, color = "black", angle = 90, hjust = 1, vjust = 0.5),
        axis.text.y = element_text(size = 7, face = "italic", color = "black"),
        axis.ticks = element_blank(),
        strip.background = element_blank(),
        strip.text = element_blank(),
        legend.title = element_text(size = 7),
        legend.text = element_text(size = 7))
ggsave("figures/fold_change_heatmap_liver_effectors.pdf", height = 210/72, width = 260/72, units = "in")


######the published CD7 signature (Hyslop et al. 2025)

old_signature <- read.delim("hyslop_2025_KO_vs_WT_liver_Tim3.txt", row.names = 1)

#the published table is KO vs WT, flip it so positive is higher with CD7
old_signature$WT_vs_KO <- -old_signature$avg_log2FC

old_signature <- subset(old_signature, p_val_adj < 0.05)
dim(old_signature)[1] #284 genes

old_signature <- old_signature[rownames(old_signature) != "Cd7",]
old_signature <- old_signature[!grepl("^Tr[abgd][vjc]", rownames(old_signature)),]

refseq <- AnnotationDbi::select(org.Mm.eg.db, keys = rownames(old_signature),
                                keytype = "SYMBOL", columns = "REFSEQ")
coding_genes <- unique(refseq[grepl("^NM_", refseq$REFSEQ), "SYMBOL"])
old_signature <- old_signature[rownames(old_signature) %in% coding_genes,]
dim(old_signature)[1] #268 genes

old_signature <- old_signature[rownames(old_signature) %in% rownames(alldata),]
dim(old_signature)[1] #250 genes

cd7_up <- rownames(subset(old_signature, WT_vs_KO > 0))   #higher with CD7
cd7_down <- rownames(subset(old_signature, WT_vs_KO < 0)) #lower with CD7

length(cd7_up) #55
length(cd7_down) #195

CD7_KO_signature <- data.frame(gene = rownames(old_signature),
                               direction = rep("decreased by CD7", dim(old_signature)[1]),
                               log2FC_WT_vs_KO = old_signature$WT_vs_KO,
                               padj = old_signature$p_val_adj)
CD7_KO_signature[CD7_KO_signature$log2FC_WT_vs_KO > 0, "direction"] <- "increased by CD7"
CD7_KO_signature <- CD7_KO_signature[order(CD7_KO_signature$log2FC_WT_vs_KO, decreasing = TRUE),]
table(CD7_KO_signature$direction) #55 increased, 195 decreased
write.table(CD7_KO_signature, file = "tables/CD7_KO_signature.txt", sep = "\t", row.names = FALSE)

alldata <- AddModuleScore(alldata, features = list(cd7_up), name = "cd7_up_score", seed = 123)
alldata <- AddModuleScore(alldata, features = list(cd7_down), name = "cd7_down_score", seed = 123)

alldata$cd7_signature <- as.numeric(scale(alldata$cd7_up_score1)) - as.numeric(scale(alldata$cd7_down_score1))

effectors <- subset(alldata, subset = cluster_id %in% c("3", "6", "7", "8"))
Idents(effectors) <- "sample"

signature_scores <- FetchData(effectors, vars = c("cd7_signature", "condition", "tissue"))
signature_scores$condition <- factor(signature_scores$condition, levels = c("untransduced", "WT", "Mut"))
signature_scores$tissue <- factor(signature_scores$tissue, levels = c("spleen", "liver"))

table(signature_scores$tissue, signature_scores$condition)

tapply(signature_scores$cd7_signature, list(signature_scores$tissue, signature_scores$condition), mean)

ggplot(signature_scores, aes(x = condition, y = cd7_signature, fill = condition)) +
  geom_violin(scale = "width", linewidth = 0.3) +
  stat_summary(fun = mean, geom = "point", size = 1.2, color = "black") +
  scale_fill_manual(values = condition_colors) +
  facet_wrap(~tissue) +
  ylab("Liver CD7 KO signature score") +
  theme(axis.title.x = element_blank(),
        axis.title.y = element_text(size = 8),
        axis.text = element_text(size = 7),
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        strip.text = element_text(size = 7),
        strip.background = element_blank(),
        axis.line = element_line(linewidth = 0.3),
        axis.ticks = element_line(linewidth = 0.3),
        legend.position = "None")
ggsave("figures/signature_score.pdf", height = 210/72, width = 190/72, units = "in")


liver_WT <- subset(signature_scores, tissue == "liver" & condition == "WT")$cd7_signature
liver_Mut <- subset(signature_scores, tissue == "liver" & condition == "Mut")$cd7_signature
liver_untransduced <- subset(signature_scores, tissue == "liver" & condition == "untransduced")$cd7_signature

spleen_WT <- subset(signature_scores, tissue == "spleen" & condition == "WT")$cd7_signature
spleen_Mut <- subset(signature_scores, tissue == "spleen" & condition == "Mut")$cd7_signature
spleen_untransduced <- subset(signature_scores, tissue == "spleen" & condition == "untransduced")$cd7_signature

liver_WT_vs_untransduced <- wilcox.test(liver_WT, liver_untransduced)
liver_Mut_vs_untransduced <- wilcox.test(liver_Mut, liver_untransduced)
liver_WT_vs_Mut <- wilcox.test(liver_WT, liver_Mut)

spleen_WT_vs_untransduced <- wilcox.test(spleen_WT, spleen_untransduced)
spleen_Mut_vs_untransduced <- wilcox.test(spleen_Mut, spleen_untransduced)
spleen_WT_vs_Mut <- wilcox.test(spleen_WT, spleen_Mut)

signature_stats <- data.frame(tissue = c(rep("liver", 3), rep("spleen", 3)),
                              comparison = rep(c("WT vs untransduced", "Mut vs untransduced", "WT vs Mut"), 2),
                              cliffs_delta = c(2 * liver_WT_vs_untransduced$statistic / (length(liver_WT) * length(liver_untransduced)) - 1,
                                               2 * liver_Mut_vs_untransduced$statistic / (length(liver_Mut) * length(liver_untransduced)) - 1,
                                               2 * liver_WT_vs_Mut$statistic / (length(liver_WT) * length(liver_Mut)) - 1,
                                               2 * spleen_WT_vs_untransduced$statistic / (length(spleen_WT) * length(spleen_untransduced)) - 1,
                                               2 * spleen_Mut_vs_untransduced$statistic / (length(spleen_Mut) * length(spleen_untransduced)) - 1,
                                               2 * spleen_WT_vs_Mut$statistic / (length(spleen_WT) * length(spleen_Mut)) - 1),
                              p_value = c(liver_WT_vs_untransduced$p.value,
                                          liver_Mut_vs_untransduced$p.value,
                                          liver_WT_vs_Mut$p.value,
                                          spleen_WT_vs_untransduced$p.value,
                                          spleen_Mut_vs_untransduced$p.value,
                                          spleen_WT_vs_Mut$p.value))

signature_stats$p_adjusted <- p.adjust(signature_stats$p_value, method = "bonferroni")
signature_stats$cliffs_delta <- round(signature_stats$cliffs_delta, 3)
signature_stats


######Cd7 and Thy1 in liver effectors

effectors_liver <- subset(effectors, subset = tissue == "liver")
effectors_liver$condition <- factor(effectors_liver$condition, levels = c("untransduced", "WT", "Mut"))
table(effectors_liver$condition) #5,535 untransduced; 8,621 WT; 8,414 Mut

effector_liver_data <- FetchData(effectors_liver, vars = c("Cd7", "Thy1", "condition"))

for_violin <- data.frame(expression = c(effector_liver_data$Cd7, effector_liver_data$Thy1),
                         gene = rep(c("Cd7", "Thy1"), each = dim(effector_liver_data)[1]),
                         condition = rep(effector_liver_data$condition, 2))
for_violin$gene <- factor(for_violin$gene, levels = c("Cd7", "Thy1"))

ggplot(for_violin, aes(x = condition, y = expression, fill = condition)) +
  geom_violin(scale = "width", linewidth = 0.3) +
  stat_summary(fun = mean, geom = "point", size = 1.2, color = "black") +
  scale_fill_manual(values = condition_colors) +
  facet_wrap(~gene) +
  ylab("log-normalized expression") +
  theme(axis.title.x = element_blank(),
        axis.title.y = element_text(size = 8),
        axis.text = element_text(size = 7),
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        strip.text = element_text(size = 8, face = "italic"),
        strip.background = element_blank(),
        axis.line = element_line(linewidth = 0.3),
        axis.ticks = element_line(linewidth = 0.3),
        legend.position = "None")
ggsave("figures/Cd7_Thy1_violins.pdf", height = 210/72, width = 170/72, units = "in")

WT_vs_untransduced_effector_liver[c("Cd7", "Thy1"),] #Cd7 padj 3e-275; Thy1 padj 2e-23
WT_vs_Mut_effector_liver[c("Cd7", "Thy1"),]          #Cd7 log2FC 0.78, padj 5e-173; Thy1 log2FC 0.025, padj 1

cd7_counts <- expm1(effector_liver_data$Cd7)
thy1_counts <- expm1(effector_liver_data$Thy1)

cd7_untransduced <- cd7_counts[effector_liver_data$condition == "untransduced"]
cd7_WT <- cd7_counts[effector_liver_data$condition == "WT"]
cd7_Mut <- cd7_counts[effector_liver_data$condition == "Mut"]

thy1_untransduced <- thy1_counts[effector_liver_data$condition == "untransduced"]
thy1_WT <- thy1_counts[effector_liver_data$condition == "WT"]
thy1_Mut <- thy1_counts[effector_liver_data$condition == "Mut"]

construct_increment <- data.frame(gene = c("Cd7", "Cd7", "Thy1", "Thy1"),
                                  condition = c("WT", "Mut", "WT", "Mut"),
                                  increment = c(mean(cd7_WT) - mean(cd7_untransduced),
                                                mean(cd7_Mut) - mean(cd7_untransduced),
                                                mean(thy1_WT) - mean(thy1_untransduced),
                                                mean(thy1_Mut) - mean(thy1_untransduced)),
                                  se = c(sqrt(var(cd7_WT)/length(cd7_WT) + var(cd7_untransduced)/length(cd7_untransduced)),
                                         sqrt(var(cd7_Mut)/length(cd7_Mut) + var(cd7_untransduced)/length(cd7_untransduced)),
                                         sqrt(var(thy1_WT)/length(thy1_WT) + var(thy1_untransduced)/length(thy1_untransduced)),
                                         sqrt(var(thy1_Mut)/length(thy1_Mut) + var(thy1_untransduced)/length(thy1_untransduced))))
construct_increment$gene <- factor(construct_increment$gene, levels = c("Cd7", "Thy1"))
construct_increment$condition <- factor(construct_increment$condition, levels = c("WT", "Mut"))
construct_increment

ggplot(construct_increment, aes(x = condition, y = increment, fill = condition)) +
  geom_col(color = "black", linewidth = 0.3) +
  geom_errorbar(aes(ymin = increment - 1.96 * se, ymax = increment + 1.96 * se), width = 0.2, linewidth = 0.3) +
  scale_fill_manual(values = condition_colors) +
  facet_wrap(~gene, scales = "free_y") +
  ylab("counts/cell above untransduced") +
  theme(axis.title.x = element_blank(),
        axis.title.y = element_text(size = 8),
        axis.text = element_text(size = 7),
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        strip.text = element_text(size = 8, face = "italic"),
        strip.background = element_blank(),
        axis.line = element_line(linewidth = 0.3),
        axis.ticks = element_line(linewidth = 0.3),
        legend.position = "None")
ggsave("figures/counts_above_untransduced.pdf", height = 210/72, width = 140/72, units = "in")


######WT OE vs Mut OE after matching the cells for Cd7 transcript

effectors_liver_transduced <- subset(effectors_liver, subset = condition %in% c("WT", "Mut"))
effectors_liver_transduced$condition <- factor(effectors_liver_transduced$condition, levels = c("WT", "Mut"))

cd7_cells <- FetchData(effectors_liver_transduced, vars = c("Cd7", "condition"))
cd7_cells$cell <- rownames(cd7_cells)

tapply(cd7_cells$Cd7, cd7_cells$condition, mean)

cd7_nonzero <- cd7_cells$Cd7[cd7_cells$Cd7 > 0]
cd7_breaks <- quantile(cd7_nonzero, probs = c(0, 0.25, 0.5, 0.75, 1))
cd7_breaks

cd7_cells$bin <- "zero"
cd7_cells[cd7_cells$Cd7 > 0 & cd7_cells$Cd7 <= cd7_breaks[2], "bin"] <- "q1"
cd7_cells[cd7_cells$Cd7 > cd7_breaks[2] & cd7_cells$Cd7 <= cd7_breaks[3], "bin"] <- "q2"
cd7_cells[cd7_cells$Cd7 > cd7_breaks[3] & cd7_cells$Cd7 <= cd7_breaks[4], "bin"] <- "q3"
cd7_cells[cd7_cells$Cd7 > cd7_breaks[4], "bin"] <- "q4"
cd7_cells$bin <- factor(cd7_cells$bin, levels = c("zero", "q1", "q2", "q3", "q4"))

table(cd7_cells$bin, cd7_cells$condition)

set.seed(123)

matched_cells <- c()
for(b in levels(cd7_cells$bin)){
  WT_in_bin <- cd7_cells[cd7_cells$bin == b & cd7_cells$condition == "WT", "cell"]
  Mut_in_bin <- cd7_cells[cd7_cells$bin == b & cd7_cells$condition == "Mut", "cell"]
  take <- min(length(WT_in_bin), length(Mut_in_bin))
  matched_cells <- c(matched_cells, sample(WT_in_bin, take), sample(Mut_in_bin, take))
}

matched <- subset(effectors_liver_transduced, cells = matched_cells)
Idents(matched) <- "condition"
table(matched$condition) #6,934 of each

#positive is higher in WT
matched_WT_vs_Mut <- FindMarkers(matched, ident.1 = "WT", ident.2 = "Mut", logfc.threshold = 0, min.pct = 0.1)
matched_WT_vs_Mut <- matched_WT_vs_Mut[order(matched_WT_vs_Mut$p_val_adj, decreasing = FALSE),]

matched_WT_vs_Mut["Cd7",] #log2FC 0.09, padj 1

genes <- intersect(rownames(matched_WT_vs_Mut), rownames(WT_vs_Mut_effector_liver))

matched_vs_unmatched <- data.frame(row.names = genes,
                                   gene = genes,
                                   unmatched = WT_vs_Mut_effector_liver[genes, "avg_log2FC"],
                                   matched = matched_WT_vs_Mut[genes, "avg_log2FC"])

cor.test(matched_vs_unmatched$unmatched, matched_vs_unmatched$matched) #r = 0.97
lm(matched ~ unmatched, data = matched_vs_unmatched) #slope 0.92

ggplot(matched_vs_unmatched, aes(x = unmatched, y = matched)) +
  geom_point(size = 0.4, color = "gray70", alpha = 0.5) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  geom_hline(yintercept = 0) +
  geom_vline(xintercept = 0) +
  geom_point(data = subset(matched_vs_unmatched, gene == "Cd7"), color = "black", size = 1.8) +
  geom_text_repel(data = subset(matched_vs_unmatched, gene == "Cd7"), aes(label = gene),
                  min.segment.length = 0, fontface = "italic", size = 3.5) +
  annotate("text", x = -Inf, y = Inf, hjust = -0.15, vjust = 1.3, size = 3, label = "r = 0.97\np < 2e-16") +
  xlab("log2FC, WT OE vs Mut OE\n(liver; all cells)") +
  ylab("log2FC, WT OE vs Mut OE\n(liver; Cd7 matched)") +
  coord_fixed(ratio = 1, xlim = c(-1.5, 1.5), ylim = c(-1.5, 1.5)) +
  theme(axis.title = element_text(size = 8),
        axis.text = element_text(size = 7),
        axis.line = element_line(linewidth = 0.3),
        axis.ticks = element_line(linewidth = 0.3))
ggsave("figures/matched_vs_unmatched.pdf", height = 180/72, width = 180/72, units = "in")


######genes moved by WT OE in each subset

de_counts <- data.frame(group = c("spleen\nprogenitors", "spleen\neffectors", "liver\neffectors"),
                        up_in_WT = c(dim(subset(WT_vs_untransduced_progenitor_spleen, p_val_adj < 0.05 & avg_log2FC > 0))[1],
                                     dim(subset(WT_vs_untransduced_effector_spleen, p_val_adj < 0.05 & avg_log2FC > 0))[1],
                                     dim(subset(WT_vs_untransduced_effector_liver, p_val_adj < 0.05 & avg_log2FC > 0))[1]),
                        up_in_untransduced = c(dim(subset(WT_vs_untransduced_progenitor_spleen, p_val_adj < 0.05 & avg_log2FC < 0))[1],
                                               dim(subset(WT_vs_untransduced_effector_spleen, p_val_adj < 0.05 & avg_log2FC < 0))[1],
                                               dim(subset(WT_vs_untransduced_effector_liver, p_val_adj < 0.05 & avg_log2FC < 0))[1]))
de_counts

for_count_plot <- data.frame(group = rep(de_counts$group, 2),
                             direction = rep(c("up in WT", "up in untransduced"), each = 3),
                             genes = c(de_counts$up_in_WT, -de_counts$up_in_untransduced),
                             label = c(de_counts$up_in_WT, de_counts$up_in_untransduced))
for_count_plot$group <- factor(for_count_plot$group, levels = c("spleen\nprogenitors", "spleen\neffectors", "liver\neffectors"))

for_count_plot$label_y <- for_count_plot$genes + 50
for_count_plot[for_count_plot$direction == "up in untransduced", "label_y"] <-
  for_count_plot[for_count_plot$direction == "up in untransduced", "genes"] - 50

ggplot(for_count_plot, aes(x = group, y = genes, fill = direction)) +
  geom_col(width = 0.5, color = "black", linewidth = 0.2) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_text(aes(y = label_y, label = label), size = 2.8) +
  scale_fill_manual(values = c("up in WT" = "blue", "up in untransduced" = "firebrick")) +
  ylab("differentially expressed genes\n(higher in WT OE above the line)") +
  theme(axis.title.x = element_blank(),
        axis.title.y = element_text(size = 8),
        axis.text = element_text(size = 7),
        axis.text.x = element_text(size = 6),
        axis.line = element_line(linewidth = 0.3),
        axis.ticks = element_line(linewidth = 0.3),
        legend.position = "None")
ggsave("figures/de_counts_by_subset.pdf", height = 170/72, width = 150/72, units = "in")


######volcano, WT OE vs untransduced, spleen progenitors

progenitor_labels <- c("Cd7", "Rpl39", "Gzmb", "Ccl4", "Thy1", "Gzma", "Cxcr4", "Sell", "Tcf7", "Lef1")

WT_vs_untransduced_progenitor_spleen$gene <- rownames(WT_vs_untransduced_progenitor_spleen)
WT_vs_untransduced_progenitor_spleen$padj_floored <- WT_vs_untransduced_progenitor_spleen$p_val_adj
WT_vs_untransduced_progenitor_spleen[WT_vs_untransduced_progenitor_spleen$padj_floored < 1e-300, "padj_floored"] <- 1e-300

ggplot(WT_vs_untransduced_progenitor_spleen, aes(x = avg_log2FC, y = -log10(padj_floored))) +
  geom_point(color = "gray80", size = 0.5) +
  geom_point(data = subset(WT_vs_untransduced_progenitor_spleen, gene %in% progenitor_labels & avg_log2FC > 0),
             color = "dodgerblue", size = 1.4) +
  geom_point(data = subset(WT_vs_untransduced_progenitor_spleen, gene %in% progenitor_labels & avg_log2FC < 0),
             color = "salmon", size = 1.4) +
  geom_text_repel(data = subset(WT_vs_untransduced_progenitor_spleen, gene %in% progenitor_labels & avg_log2FC > 0), aes(label = gene),
                  color = "dodgerblue", min.segment.length = 0, fontface = "italic", size = 3, max.overlaps = Inf) +
  geom_text_repel(data = subset(WT_vs_untransduced_progenitor_spleen, gene %in% progenitor_labels & avg_log2FC < 0), aes(label = gene),
                  color = "salmon", min.segment.length = 0, fontface = "italic", size = 3, max.overlaps = Inf) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  xlab("log2FC, WT OE vs untransduced\n(spleen progenitors)") + ylab("-log10 padj") +
  theme(axis.title = element_text(size = 8),
        axis.text = element_text(size = 7),
        axis.line = element_line(linewidth = 0.3),
        axis.ticks = element_line(linewidth = 0.3))
ggsave("figures/volcano_WT_vs_untransduced_spleen_progenitors.pdf", height = 210/72, width = 180/72, units = "in")


######the published signature genes, gene by gene

signature_genes <- rownames(old_signature)
signature_genes <- signature_genes[signature_genes %in% rownames(WT_vs_untransduced_effector_liver)]
signature_genes <- signature_genes[signature_genes %in% rownames(Mut_vs_untransduced_effector_liver)]
signature_genes <- signature_genes[signature_genes %in% rownames(WT_vs_untransduced_effector_spleen)]
signature_genes <- signature_genes[signature_genes %in% rownames(Mut_vs_untransduced_effector_spleen)]
length(signature_genes) #237 genes tested in all four comparisons

signature_comparison <- data.frame(row.names = signature_genes,
                                   gene = signature_genes,
                                   old = old_signature[signature_genes, "WT_vs_KO"],
                                   WT_liver = WT_vs_untransduced_effector_liver[signature_genes, "avg_log2FC"],
                                   Mut_liver = Mut_vs_untransduced_effector_liver[signature_genes, "avg_log2FC"])

cor.test(signature_comparison$old, signature_comparison$WT_liver)  #r = 0.46, p = 7e-14
cor.test(signature_comparison$old, signature_comparison$Mut_liver) #r = -0.03, p = 0.63

signature_labels <- c("Gzmb", "Gzma", "Cd244a", "Cd200r1", "Tnfsf10", "Rpl18",
                      "Klrd1", "Icos", "Lgals3", "Itgb1", "Ifngr1")

ggplot(signature_comparison, aes(x = old, y = WT_liver)) +
  geom_point(size = 0.6, color = "gray80") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  geom_hline(yintercept = 0) + geom_vline(xintercept = 0) +
  geom_point(data = subset(signature_comparison, gene %in% signature_labels & old > 0), color = "blue", size = 1.4) +
  geom_point(data = subset(signature_comparison, gene %in% signature_labels & old < 0), color = "firebrick", size = 1.4) +
  geom_text_repel(data = subset(signature_comparison, gene %in% signature_labels & old > 0), aes(label = gene),
                  color = "blue", min.segment.length = 0, fontface = "italic", size = 3, max.overlaps = Inf) +
  geom_text_repel(data = subset(signature_comparison, gene %in% signature_labels & old < 0), aes(label = gene),
                  color = "firebrick", min.segment.length = 0, fontface = "italic", size = 3, max.overlaps = Inf) +
  annotate("text", x = -Inf, y = Inf, hjust = -0.15, vjust = 1.3, size = 3, label = "r = 0.46\np = 7e-14") +
  xlab("log2FC, WT vs KO (Hyslop et al., 2025)") + ylab("log2FC, WT OE vs untransduced (liver)") +
  coord_fixed(ratio = 1, xlim = c(-1.5, 1.5), ylim = c(-1.5, 1.5)) +
  theme(axis.title = element_text(size = 8),
        axis.text = element_text(size = 7),
        axis.line = element_line(linewidth = 0.3),
        axis.ticks = element_line(linewidth = 0.3))
ggsave("figures/published_signature_WT_OE.pdf", height = 210/72, width = 190/72, units = "in")

ggplot(signature_comparison, aes(x = old, y = Mut_liver)) +
  geom_point(size = 0.6, color = "gray80") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  geom_hline(yintercept = 0) + geom_vline(xintercept = 0) +
  geom_point(data = subset(signature_comparison, gene %in% signature_labels & old > 0), color = "blue", size = 1.4) +
  geom_point(data = subset(signature_comparison, gene %in% signature_labels & old < 0), color = "firebrick", size = 1.4) +
  geom_text_repel(data = subset(signature_comparison, gene %in% signature_labels & old > 0), aes(label = gene),
                  color = "blue", min.segment.length = 0, fontface = "italic", size = 3, max.overlaps = Inf) +
  geom_text_repel(data = subset(signature_comparison, gene %in% signature_labels & old < 0), aes(label = gene),
                  color = "firebrick", min.segment.length = 0, fontface = "italic", size = 3, max.overlaps = Inf) +
  annotate("text", x = -Inf, y = Inf, hjust = -0.15, vjust = 1.3, size = 3, label = "r = -0.03\np = 0.63") +
  xlab("log2FC, WT vs KO (Hyslop et al., 2025)") + ylab("log2FC, Mut OE vs untransduced (liver)") +
  coord_fixed(ratio = 1, xlim = c(-1.5, 1.5), ylim = c(-1.5, 1.5)) +
  theme(axis.title = element_text(size = 8),
        axis.text = element_text(size = 7),
        axis.line = element_line(linewidth = 0.3),
        axis.ticks = element_line(linewidth = 0.3))
ggsave("figures/published_signature_Mut_OE.pdf", height = 210/72, width = 190/72, units = "in")


######the CD7 signaling signature

#liver effectors. positive is higher in WT in both comparisons
shared_genes <- intersect(rownames(WT_vs_untransduced_effector_liver), rownames(WT_vs_Mut_effector_liver))
length(shared_genes) #7,952 genes tested in both

all_genes <- data.frame(row.names = shared_genes,
                        vs_untransduced = WT_vs_untransduced_effector_liver[shared_genes, "avg_log2FC"],
                        vs_untransduced_padj = WT_vs_untransduced_effector_liver[shared_genes, "p_val_adj"],
                        vs_Mut = WT_vs_Mut_effector_liver[shared_genes, "avg_log2FC"],
                        vs_Mut_padj = WT_vs_Mut_effector_liver[shared_genes, "p_val_adj"])

#the rule: padj < 0.05 in both comparisons, and log2FC past 0.25 the same way in both
signaling <- subset(all_genes, vs_untransduced_padj < 0.05 & vs_Mut_padj < 0.05)
dim(signaling)[1] #828 genes

#Cd7 and Thy1 come out, they are the construct and its reporter
signaling <- signaling[!rownames(signaling) %in% c("Cd7", "Thy1"),]
signaling <- signaling[!grepl("^Tr[abgd][vjc]", rownames(signaling)),]
dim(signaling)[1] #818 genes

refseq <- AnnotationDbi::select(org.Mm.eg.db, keys = rownames(signaling), keytype = "SYMBOL", columns = "REFSEQ")
coding_genes <- unique(refseq[grepl("^NM_", refseq$REFSEQ), "SYMBOL"])

#Fam172a and Spata5 are coding genes that org.Mm.eg.db has under their new names (Arb2a, Afg2a)
coding_genes <- c(coding_genes, "Fam172a", "Spata5")
signaling <- signaling[rownames(signaling) %in% coding_genes,]
dim(signaling)[1] #761 genes

cd7_signaling_up <- rownames(subset(signaling, vs_untransduced > 0.25 & vs_Mut > 0.25))
cd7_signaling_down <- rownames(subset(signaling, vs_untransduced < -0.25 & vs_Mut < -0.25))

length(cd7_signaling_up)   #181
length(cd7_signaling_down) #72

CD7_signaling_signature <- data.frame(gene = c(cd7_signaling_up, cd7_signaling_down),
                                      direction = c(rep("increased by CD7 signaling", length(cd7_signaling_up)),
                                                    rep("decreased by CD7 signaling", length(cd7_signaling_down))),
                                      log2FC_WT_vs_Mut = all_genes[c(cd7_signaling_up, cd7_signaling_down), "vs_Mut"],
                                      padj_WT_vs_Mut = all_genes[c(cd7_signaling_up, cd7_signaling_down), "vs_Mut_padj"],
                                      log2FC_WT_vs_untransduced = all_genes[c(cd7_signaling_up, cd7_signaling_down), "vs_untransduced"],
                                      padj_WT_vs_untransduced = all_genes[c(cd7_signaling_up, cd7_signaling_down), "vs_untransduced_padj"])
CD7_signaling_signature <- CD7_signaling_signature[order(CD7_signaling_signature$log2FC_WT_vs_Mut, decreasing = TRUE),]
write.table(CD7_signaling_signature, file = "tables/CD7_signaling_signature.txt", sep = "\t", row.names = FALSE)

all_genes$set <- rep("not selected", dim(all_genes)[1])
all_genes[cd7_signaling_up, "set"] <- "increased"
all_genes[cd7_signaling_down, "set"] <- "decreased"
table(all_genes$set) #181 increased, 72 decreased, 7,699 not selected

all_genes <- all_genes[!rownames(all_genes) %in% c("Cd7", "Thy1"),]

set_colors <- c("increased" = "firebrick", "decreased" = "dodgerblue3")

ggplot(all_genes, aes(x = vs_Mut, y = vs_untransduced)) +
  geom_point(data = subset(all_genes, set == "not selected"), size = 0.4, stroke = 0, shape = 16, color = "gray80") +
  geom_point(data = subset(all_genes, set != "not selected"), aes(color = set), size = 0.7, stroke = 0, shape = 16) +
  geom_hline(yintercept = c(-0.25, 0.25), linetype = "dashed", linewidth = 0.25) +
  geom_vline(xintercept = c(-0.25, 0.25), linetype = "dashed", linewidth = 0.25) +
  annotate("text", x = 0.3, y = 1.45, label = "increased by CD7\nsignaling (181 genes)", color = "firebrick", size = 6 / .pt, hjust = 0, lineheight = 0.9) +
  annotate("text", x = -1.5, y = -1.35, label = "decreased by CD7\nsignaling (72 genes)", color = "dodgerblue3", size = 6 / .pt, hjust = 0, lineheight = 0.9) +
  scale_color_manual(values = set_colors) +
  labs(x = expression(log[2]*"(FC) WT CD7 vs CD7mut"), y = expression(log[2]*"(FC) WT CD7 vs untransduced")) +
  theme_cowplot(font_size = 7, line_size = 0.25) +
  theme(legend.position = "none")
ggsave("figures/signaling_signature_genes_selected.pdf", width = 2.5, height = 2.5)

#deposited 2026-12-21 WH
