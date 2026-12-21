#a CD7 signaling signature from the mouse experiment, scored in CD8 T cells from human brain metastases
#run mouse_CD7_mutant_OE.R first, this reads the signature table it writes
#needs brain_mets_cells.txt.gz. run from the folder this script is in; figures/ is made there

library(Seurat)
library(ggplot2)
library(cowplot)

theme_set(theme_cowplot(font_size = 7, line_size = 0.25))
grDevices::pdf.options(useDingbats = FALSE)

dir.create("figures", showWarnings = FALSE)


######the signature

#the mouse CD7 signaling signature, written by mouse_CD7_mutant_OE.R
signaling_signature <- read.delim("tables/CD7_signaling_signature.txt")
cd7_signaling_up <- signaling_signature[signaling_signature$direction == "increased by CD7 signaling", "gene"]
cd7_signaling_down <- signaling_signature[signaling_signature$direction == "decreased by CD7 signaling", "gene"]

length(cd7_signaling_up)   #181
length(cd7_signaling_down) #72

up_orthologs <- babelgene::orthologs(genes = cd7_signaling_up, species = "mouse", human = FALSE)
down_orthologs <- babelgene::orthologs(genes = cd7_signaling_down, species = "mouse", human = FALSE)

cd7_signaling_up_human <- unique(up_orthologs$human_symbol)
cd7_signaling_down_human <- unique(down_orthologs$human_symbol)

length(cd7_signaling_up_human)   #178
length(cd7_signaling_down_human) #69


######the brain metastases

#PD-1+ CD8 T cells from five brain metastases, with naive CD8 T cells from blood hashed into each
#sample (Sudmeier et al. 2022, GSE179373). one row per cell: patient, tumor type, hashtag
#assignment, cluster, metacluster and UMAP position from that paper, then the raw counts of the
#10,001 genes kept in that analysis
all_cells <- read.delim("brain_mets_cells.txt.gz", row.names = 1, check.names = FALSE)
dim(all_cells) #22,828 cells; 10,008 columns

brain_cells <- all_cells[,1:7]

brain <- CreateSeuratObject(counts = as(t(as.matrix(all_cells[,8:10008])), "CsparseMatrix"), assay = "RNA")
brain <- NormalizeData(brain, normalization.method = "LogNormalize", scale.factor = 10000)
rm(all_cells)

brain_cells$group <- rep("None", dim(brain_cells)[1])
brain_cells[brain_cells$assignment == "Naive" & brain_cells$metacluster == "Naive", "group"] <- "Naive"
brain_cells[brain_cells$assignment == "TIL" & brain_cells$metacluster == "Cycling", "group"] <- "Cycling"
brain_cells[brain_cells$assignment == "TIL" & brain_cells$metacluster == "A", "group"] <- "A"
brain_cells[brain_cells$assignment == "TIL" & brain_cells$metacluster == "B", "group"] <- "B"
brain_cells[brain_cells$assignment == "TIL" & brain_cells$metacluster == "C", "group"] <- "C"

table(brain_cells$group) #366 Naive; 336 Cycling; 8,429 A; 6,102 B; 6,776 C; 819 left out

brain_cells <- subset(brain_cells, group != "None")
brain_cells$group <- factor(brain_cells$group, levels = c("Naive", "Cycling", "C", "B", "A"))
dim(brain_cells)[1] #22,009 cells

group_colors <- c("Naive" = "gray80", "Cycling" = "#ff9900", "A" = "#b30000", "B" = "#0066ff", "C" = "#006622")

cd7_up_genes <- cd7_signaling_up_human[cd7_signaling_up_human %in% rownames(brain)]
cd7_down_genes <- cd7_signaling_down_human[cd7_signaling_down_human %in% rownames(brain)]

length(cd7_up_genes)   #162 of 178
length(cd7_down_genes) #49 of 69

brain <- AddModuleScore(brain, features = list(cd7_up_genes), name = "cd7_signaling_up", seed = 123)
brain <- AddModuleScore(brain, features = list(cd7_down_genes), name = "cd7_signaling_down", seed = 123)

#the signed score: each half scaled across all cells, raised minus lowered
brain$cd7_signaling <- as.numeric(scale(brain$cd7_signaling_up1)) - as.numeric(scale(brain$cd7_signaling_down1))

brain_cells$cd7_signaling <- brain$cd7_signaling[rownames(brain_cells)]
brain_cells$cd7_signaling_up <- brain$cd7_signaling_up1[rownames(brain_cells)]
brain_cells$cd7_signaling_down <- brain$cd7_signaling_down1[rownames(brain_cells)]

brain_expression <- GetAssayData(brain, assay = "RNA", layer = "data")

brain_cells$CD7 <- brain_expression["CD7", rownames(brain_cells)]
brain_cells$PDCD1 <- brain_expression["PDCD1", rownames(brain_cells)]
brain_cells$ENTPD1 <- brain_expression["ENTPD1", rownames(brain_cells)]
brain_cells$SELL <- brain_expression["SELL", rownames(brain_cells)]

round(tapply(brain_cells$cd7_signaling, brain_cells$group, mean), 2)
round(tapply(brain_cells$CD7, brain_cells$group, mean), 2)


######the original UMAP, by metacluster

range(brain_cells$umap1)
range(brain_cells$umap2)

set.seed(1)
brain_cells_shuffled <- brain_cells[sample(rownames(brain_cells)),]

umap_metaclusters <- ggplot(brain_cells_shuffled, aes(x = umap1, y = umap2, color = group)) +
  geom_point(shape = 16, stroke = 0, size = 0.3) +
  scale_color_manual(values = group_colors) +
  annotate("text", x = 10.6, y = 3.6, label = "Naive", color = "gray50", size = 6 / .pt) +
  annotate("text", x = -6.6, y = -5.3, label = "Cycling", color = "#ff9900", size = 6 / .pt, hjust = 0) +
  annotate("text", x = -6.6, y = -0.5, label = "Metacluster\nA", color = "#b30000", size = 6 / .pt, hjust = 0, lineheight = 0.9) +
  annotate("text", x = 5.6, y = -1.6, label = "Metacluster B", color = "#0066ff", size = 6 / .pt, hjust = 0) +
  annotate("text", x = 2, y = 5.6, label = "Metacluster C", color = "#006622", size = 6 / .pt, hjust = 0) +
  scale_x_continuous(expand = expansion(mult = c(0.02, 0.05))) +
  labs(x = "UMAP-1", y = "UMAP-2", title = expression("PD-1+ tumor-infiltrating and matched naive CD8"^"+"*" T cells"),
       subtitle = expression("Sudmeier et al., "*italic("Cell Reports Medicine")*" 2022")) +
  coord_fixed(1) +
  theme(legend.position = "none", plot.title = element_text(size = 6, face = "plain"), plot.subtitle = element_text(size = 6), axis.text = element_blank(), axis.ticks = element_blank())
umap_metaclusters
ggsave("figures/human_umap_metaclusters.pdf", plot = umap_metaclusters, width = 2.5, height = 2.5)


######SELL, PDCD1, ENTPD1 and CD7 on the UMAP

feature_SELL <- ggplot(brain_cells[order(brain_cells$SELL),], aes(x = umap1, y = umap2, color = SELL)) +
  geom_point(shape = 16, stroke = 0, size = 0.2) +
  scale_color_gradient(low = "gray90", high = "firebrick3") +
  annotate("text", x = Inf, y = -Inf, label = 'italic("SELL")~"(CD62L)"', parse = TRUE, size = 6 / .pt, hjust = 1.05, vjust = -0.6) +
  coord_fixed(1) +
  theme(legend.position = "none", axis.text = element_blank(), axis.ticks = element_blank(), axis.title = element_blank())
feature_SELL

feature_PDCD1 <- ggplot(brain_cells[order(brain_cells$PDCD1),], aes(x = umap1, y = umap2, color = PDCD1)) +
  geom_point(shape = 16, stroke = 0, size = 0.2) +
  scale_color_gradient(low = "gray90", high = "firebrick3") +
  annotate("text", x = Inf, y = -Inf, label = 'italic("PDCD1")~"(PD-1)"', parse = TRUE, size = 6 / .pt, hjust = 1.05, vjust = -0.6) +
  coord_fixed(1) +
  theme(legend.position = "none", axis.text = element_blank(), axis.ticks = element_blank(), axis.title = element_blank())
feature_PDCD1

feature_ENTPD1 <- ggplot(brain_cells[order(brain_cells$ENTPD1),], aes(x = umap1, y = umap2, color = ENTPD1)) +
  geom_point(shape = 16, stroke = 0, size = 0.2) +
  scale_color_gradient(low = "gray90", high = "firebrick3") +
  annotate("text", x = Inf, y = -Inf, label = 'italic("ENTPD1")~"(CD39)"', parse = TRUE, size = 6 / .pt, hjust = 1.05, vjust = -0.6) +
  coord_fixed(1) +
  theme(legend.position = "none", axis.text = element_blank(), axis.ticks = element_blank(), axis.title = element_blank())
feature_ENTPD1

feature_CD7 <- ggplot(brain_cells[order(brain_cells$CD7),], aes(x = umap1, y = umap2, color = CD7)) +
  geom_point(shape = 16, stroke = 0, size = 0.2) +
  scale_color_gradient(low = "gray90", high = "firebrick3") +
  annotate("text", x = Inf, y = -Inf, label = 'italic("CD7")', parse = TRUE, size = 6 / .pt, hjust = 1.05, vjust = -0.6) +
  coord_fixed(1) +
  theme(legend.position = "none", axis.text = element_blank(), axis.ticks = element_blank(), axis.title = element_blank())
feature_CD7

feature_plots <- plot_grid(feature_SELL, feature_PDCD1, feature_ENTPD1, feature_CD7, ncol = 2)
feature_plots
ggsave("figures/human_feature_plots.pdf", plot = feature_plots, width = 2.8, height = 2.4)


######the score on the UMAP

umap_score <- ggplot(brain_cells_shuffled, aes(x = umap1, y = umap2, color = cd7_signaling)) +
  geom_point(shape = 16, stroke = 0, size = 0.3) +
  scale_color_gradientn(colours = c("#0000ff", "#9999ff", "gray85", "#ff4d4d", "#990000"), #gray in the middle, white cells vanish on the page
                        limits = c(-3.5, 3.5), oob = scales::squish, name = "CD7 signaling\nscore") +
  labs(x = "UMAP-1", y = "UMAP-2") +
  coord_fixed(1) +
  theme(axis.text = element_blank(), axis.ticks = element_blank(),
        legend.title = element_text(size = 6), legend.text = element_text(size = 6),
        legend.key.width = unit(2, "mm"), legend.key.height = unit(3, "mm"))
umap_score
ggsave("figures/human_umap_score.pdf", plot = umap_score, width = 3, height = 2.5)


######CD7 and the score by group

round(tapply(brain_cells$cd7_signaling_up, brain_cells$group, mean), 3)
round(tapply(brain_cells$cd7_signaling_down, brain_cells$group, mean), 3)

violin_CD7 <- ggplot(brain_cells, aes(x = group, y = CD7, fill = group)) +
  geom_violin(scale = "width", linewidth = 0.2) +
  geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white", linewidth = 0.2) +
  scale_fill_manual(values = group_colors) +
  labs(x = "", y = "", title = expression(italic("CD7")*" expression")) +
  theme_cowplot(font_size = 5, line_size = 0.25) +
  theme(legend.position = "none", plot.title = element_text(size = 6, face = "plain", hjust = 0.5),
        axis.text.x = element_blank(), axis.title = element_blank(), plot.margin = margin(2, 3, 1, 1))
violin_CD7

violin_signaling <- ggplot(brain_cells, aes(x = group, y = cd7_signaling, fill = group)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.2) +
  geom_violin(scale = "width", linewidth = 0.2) +
  geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white", linewidth = 0.2) +
  scale_fill_manual(values = group_colors) +
  labs(x = "", y = "", title = "CD7 signaling score") +
  theme_cowplot(font_size = 5, line_size = 0.25) +
  theme(legend.position = "none", plot.title = element_text(size = 6, face = "plain", hjust = 0.5),
        axis.text.x = element_blank(), axis.title = element_blank(), plot.margin = margin(2, 3, 1, 1))
violin_signaling

violin_up <- ggplot(brain_cells, aes(x = group, y = cd7_signaling_up, fill = group)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.2) +
  geom_violin(scale = "width", linewidth = 0.2) +
  geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white", linewidth = 0.2) +
  scale_fill_manual(values = group_colors) +
  labs(x = "", y = "", title = "increased by CD7 signaling") +
  theme_cowplot(font_size = 5, line_size = 0.25) +
  theme(legend.position = "none", plot.title = element_text(size = 6, face = "plain", hjust = 0.5),
        axis.title = element_blank(), plot.margin = margin(2, 3, 1, 1))
violin_up

violin_down <- ggplot(brain_cells, aes(x = group, y = cd7_signaling_down, fill = group)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.2) +
  geom_violin(scale = "width", linewidth = 0.2) +
  geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white", linewidth = 0.2) +
  scale_fill_manual(values = group_colors) +
  labs(x = "", y = "", title = "decreased by CD7 signaling") +
  theme_cowplot(font_size = 5, line_size = 0.25) +
  theme(legend.position = "none", plot.title = element_text(size = 6, face = "plain", hjust = 0.5),
        axis.title = element_blank(), plot.margin = margin(2, 3, 1, 1))
violin_down

violins <- plot_grid(violin_CD7, violin_signaling, violin_up, violin_down, ncol = 2, align = "v", rel_heights = c(1, 1.12))
violins
ggsave("figures/human_violins.pdf", plot = violins, width = 200 / 72, height = 125 / 72)

patient_means <- aggregate(cbind(CD7, cd7_signaling, cd7_signaling_up, cd7_signaling_down) ~ patient + group, data = brain_cells, FUN = mean)
patient_means$cells <- aggregate(cd7_signaling ~ patient + group, data = brain_cells, FUN = length)$cd7_signaling
patient_means

#pt17 has 1 cell in C, take that point out
patient_means <- subset(patient_means, cells >= 20)


######the same four measures, one line per patient

patient_colors <- c("pt05" = "#00601A", "pt14" = "#002DB8", "pt15" = "red", "pt16" = "gray70", "pt17" = "orange")

patient_CD7 <- ggplot(patient_means, aes(x = group, y = CD7, group = patient, color = patient)) +
  geom_line(linewidth = 0.3) +
  geom_point(size = 0.6) +
  scale_color_manual(values = patient_colors) +
  labs(x = "", y = "", title = expression(italic("CD7")*" expression")) +
  theme_cowplot(font_size = 5, line_size = 0.25) +
  theme(legend.position = "none", plot.title = element_text(size = 6, face = "plain", hjust = 0.5),
        axis.text.x = element_blank(), axis.title = element_blank(), plot.margin = margin(2, 3, 1, 1))
patient_CD7

patient_signaling <- ggplot(patient_means, aes(x = group, y = cd7_signaling, group = patient, color = patient)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.2) +
  geom_line(linewidth = 0.3) +
  geom_point(size = 0.6) +
  scale_color_manual(values = patient_colors) +
  labs(x = "", y = "", title = "CD7 signaling score") +
  theme_cowplot(font_size = 5, line_size = 0.25) +
  theme(legend.position = "none", plot.title = element_text(size = 6, face = "plain", hjust = 0.5),
        axis.text.x = element_blank(), axis.title = element_blank(), plot.margin = margin(2, 3, 1, 1))
patient_signaling

patient_up <- ggplot(patient_means, aes(x = group, y = cd7_signaling_up, group = patient, color = patient)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.2) +
  geom_line(linewidth = 0.3) +
  geom_point(size = 0.6) +
  scale_color_manual(values = patient_colors) +
  guides(color = guide_legend(ncol = 2)) +
  labs(x = "", y = "", title = "increased by CD7 signaling", color = "") +
  theme_cowplot(font_size = 5, line_size = 0.25) +
  theme(legend.position = c(0.02, 0.83), legend.key.size = unit(1.6, "mm"), legend.text = element_text(size = 4.5),
        legend.background = element_blank(), plot.title = element_text(size = 6, face = "plain", hjust = 0.5),
        axis.title = element_blank(), plot.margin = margin(2, 3, 1, 1))
patient_up

patient_down <- ggplot(patient_means, aes(x = group, y = cd7_signaling_down, group = patient, color = patient)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.2) +
  geom_line(linewidth = 0.3) +
  geom_point(size = 0.6) +
  scale_color_manual(values = patient_colors) +
  labs(x = "", y = "", title = "decreased by CD7 signaling") +
  theme_cowplot(font_size = 5, line_size = 0.25) +
  theme(legend.position = "none", plot.title = element_text(size = 6, face = "plain", hjust = 0.5),
        axis.title = element_blank(), plot.margin = margin(2, 3, 1, 1))
patient_down

by_patient <- plot_grid(patient_CD7, patient_signaling, patient_up, patient_down, ncol = 2, align = "v", rel_heights = c(1, 1.12))
by_patient
ggsave("figures/human_by_patient.pdf", plot = by_patient, width = 200 / 72, height = 125 / 72)

naive_by_patient <- subset(patient_means, group == "Naive")
A_by_patient <- subset(patient_means, group == "A")
B_by_patient <- subset(patient_means, group == "B")
C_by_patient <- subset(patient_means, group == "C")
rownames(naive_by_patient) <- naive_by_patient$patient
rownames(A_by_patient) <- A_by_patient$patient
rownames(B_by_patient) <- B_by_patient$patient
rownames(C_by_patient) <- C_by_patient$patient

patients <- c("pt05", "pt14", "pt15", "pt16", "pt17")
four_patients <- c("pt05", "pt14", "pt15", "pt16") #pt17 has no C to speak of

A_by_patient[patients, "cd7_signaling"] - naive_by_patient[patients, "cd7_signaling"]
t.test(A_by_patient[patients, "cd7_signaling"], naive_by_patient[patients, "cd7_signaling"], paired = TRUE)

A_by_patient[patients, "cd7_signaling"] - B_by_patient[patients, "cd7_signaling"]
t.test(A_by_patient[patients, "cd7_signaling"], B_by_patient[patients, "cd7_signaling"], paired = TRUE)

A_by_patient[four_patients, "cd7_signaling"] - C_by_patient[four_patients, "cd7_signaling"]
t.test(A_by_patient[four_patients, "cd7_signaling"], C_by_patient[four_patients, "cd7_signaling"], paired = TRUE)

#deposited 2026-12-21 WH
