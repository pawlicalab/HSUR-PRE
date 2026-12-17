#HVS-transformed marmoset T-cell RNA-seq: differential expression and target-set ECDFs
#makes Figs. 6B, 6C, 6D, S6B, S6C, S6D, S6E and S6F
rm(list = ls())
graphics.off()
setwd("~/Library/Mobile Documents/com~apple~CloudDocs/Documents_shared_iMac/MSSM/SCIENCE/pumilio/Pumilio_hsur/HVS_rescues/")


library(DESeq2)
library(dplyr)
library(ggplot2)
library(ggrepel)
library(writexl)


set.seed(123)
# read raw counts


y <- read.csv("~/Library/Mobile Documents/com~apple~CloudDocs/Documents_shared_iMac/MSSM/SCIENCE/pumilio/Pumilio_hsur/HVS_rescues/marmoset_counts.csv", sep = ",")

rownames(y) <- y$X
y <- y[, -1]                        
y <- as.matrix(y)
storage.mode(y) <- "numeric"
y <- round(y)
storage.mode(y) <- "integer"


#how y_names_with_human_ortholog_labels.csv was built, kept for the record:
#biomaRt getBM on the marmoset gene ids, then the gene name, the Ensembl name
#and the human ortholog name in that order of preference
#missing_ids <- y_names %>%
#  filter(is.na(gene_name) | gene_name == "") %>%
#  pull(gene_id) %>%
#  unique()

#all_annot <- getBM(
#  attributes = c(
#    "ensembl_gene_id",
#    "external_gene_name",
#    "hsapiens_homolog_associated_gene_name" ),
#  mart = mart)

#y_names_annotated <- y_names %>%
#  dplyr::left_join(
#    all_annot,
#    by = c("gene_id" = "ensembl_gene_id")
#  ) %>%
#  dplyr::mutate(
#    gene_label = dplyr::case_when(
#      !is.na(gene_name) & gene_name != "" ~ gene_name,
#      !is.na(external_gene_name) & external_gene_name != "" ~ external_gene_name,
#      !is.na(hsapiens_homolog_associated_gene_name) &
#        hsapiens_homolog_associated_gene_name != "" ~ hsapiens_homolog_associated_gene_name,
#      TRUE ~ gene_id   ),
#    gene_label_names = dplyr::case_when(
#      !is.na(gene_name) & gene_name != "" ~ gene_name,
#      !is.na(hsapiens_homolog_associated_gene_name) &
#        hsapiens_homolog_associated_gene_name != "" ~ hsapiens_homolog_associated_gene_name,
#      TRUE ~ ""   )  )


#write.csv(
#  all_annot,
#  "Callithrix_jacchus_Ensembl_human_ortholog_annotations.csv",
#  row.names = FALSE)

#write.csv(
#  y_names_annotated,
#  "y_names_with_human_ortholog_labels.csv",
#  row.names = FALSE)

y_names_annotated <- read.csv("y_names_with_human_ortholog_labels.csv", stringsAsFactors = FALSE) %>%
  distinct(gene_id, .keep_all = TRUE)


#condition from each column name: d2A_EV_1 -> EV
conditions <- factor(sub("_\\d+$", "", sub("^d2A_", "", colnames(y))))
colData_mms <- data.frame(conditions = conditions, row.names = colnames(y))
stopifnot(all(table(conditions) == 3))
dds_mms <- DESeqDataSetFromMatrix(countData = y, colData = colData_mms, design = ~conditions)


#fit model
dds <- DESeq(dds_mms)

#annotate each contrast with human ortholog labels and biotype
make_table <- function(res) {
  res$gene_id <- row.names(res)
  res <- left_join(res, y_names_annotated, by = "gene_id")
  res$log2BM <- log2(res$baseMean)
  res$pvalue <- ifelse(is.na(res$pvalue), 1 , res$pvalue)
  res}

shrunk <- function(a, b) as.data.frame(lfcShrink(dds, contrast = c("conditions", a, b), type = "normal"))

H1WTvsPm <- make_table(shrunk("H1WT", "H1pA"))
H1WTvsEV <- make_table(shrunk("H1WT", "EV"))
H1PmvsEV <- make_table(shrunk("H1pA", "EV"))


#PUM targets
PUM_targets <- read.delim("~/Library/Mobile Documents/com~apple~CloudDocs/Documents_shared_iMac/MSSM/SCIENCE/pumilio/PUM_targets.csv", sep=",")
PUM_targets <- PUM_targets %>%
  filter(!is.na(names)) %>%
  distinct(names, .keep_all = TRUE)


toplot <- H1WTvsPm  
over <- (toplot$log2FoldChange > 0.58 & toplot$pvalue < 0.05 & toplot$gene_biotype == "protein_coding")  
under <- (toplot$log2FoldChange < -0.58 & toplot$pvalue < 0.05 & toplot$gene_biotype == "protein_coding")
toplot$threshold <- as.factor(over - under) 
tolabel <- toplot[toplot$threshold != 0,] 


colvol <- c("blue","grey75", "red")
legend_names <- c( "downregulated","", "upregulated")


#MA plot: H1WT vs H1Pm (Fig. S6F)
toplot <- H1WTvsPm
over  <- (toplot$log2FoldChange >  0.58 & toplot$pvalue < 0.05 & toplot$gene_biotype == "protein_coding")
under <- (toplot$log2FoldChange < -0.58 & toplot$pvalue < 0.05 & toplot$gene_biotype == "protein_coding")
toplot$threshold <- as.factor(over - under)
tolabel <- toplot[toplot$threshold != 0, ]

#PRE-containing host mRNAs get a green label
label_col <- ifelse(tolabel$gene_label_names %in% PUM_targets$names, "darkgreen", "black")

colvol <- c("blue", "grey75", "red")
legend_names <- c("downregulated", "", "upregulated")

#MA plot: H1WT vs H1Pm (Fig. S6F)
g <- ggplot(data = toplot,
            aes(x = log2BM,
                y = log2FoldChange,
                colour = threshold))
g +
  geom_point(size=1,  stat = "unique") +
  scale_colour_manual(values = colvol, labels = legend_names) +
  labs(colour = "Legend") +
  ylab(expression(paste("log"[2],"(Fold Change)"))) +
  xlab(expression(paste("log"[2],"(Base Mean)"))) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black"),
        axis.ticks = element_line(colour = "black"),
        axis.text = element_text(color="black", size = 8),
        strip.background = element_blank(),
        legend.background = element_blank(),
        legend.key = element_blank(),
        legend.position = "inside", legend.position.inside = c(0.8, 0.8)) +
  coord_cartesian(xlim = c(1, 20), ylim = c(-1, 2)) +
  geom_text_repel(data = tolabel,  max.overlaps = Inf,
                  aes(x = log2BM, y = log2FoldChange,  label = gene_label_names),
                  segment.size = 0.2,
                  size = 3, colour = label_col) +
  ggtitle("H1WT vs H1Pm")
#ggsave(paste("H1WTvsH1Pm_MA.pdf"), height = 5, width = 6)  


#PUM targets (Figs. 6C, S6C); target_CLIP comes from the file, do not redefine



#PUM target ECDFs (Figs. 6C, S6C)
PUM_ecdf <- function(dat, col, key, contrast) {
  combined_PUM <- dplyr::select(dat, matches(c("gene_label_names", "log2Fold", "base", "pvalue", "bio"))) %>%
    filter(gene_biotype == "protein_coding") %>%
    left_join(PUM_targets, by = c("gene_label_names" = "names")) %>%
    filter(!is.na(log2FoldChange),
           !is.na(gene_label_names),
           gene_label_names != "",
           baseMean >= 5) %>%
    distinct(gene_label_names, .keep_all = TRUE)
  combined_PUM[[col]] <- ifelse(is.na(combined_PUM[[col]]), "no", combined_PUM[[col]])
  combined_PUM$FC <- 2^combined_PUM$log2FoldChange
  combined_PUM$group <- combined_PUM[[col]]
  
  m <- tapply(combined_PUM$FC, combined_PUM$group, mean)
  p <- wilcox.test(FC ~ group, data = combined_PUM)$p.value
  cat(key, contrast, "ratio =", m[["yes"]]/m[["no"]], "p =", p,
      "targets =", sum(combined_PUM$group == "yes"), "of", nrow(combined_PUM), "\n")
  
  ggplot(combined_PUM, aes(log2FoldChange, colour = group)) +
    labs(colour = key) +
    stat_ecdf(geom = "step") +
    ylab(expression(paste("cdf"))) +
    xlab(expression(paste("log"[2],"(fold change)"))) +
    annotate(geom = "text", x = -1, y = 0.95, hjust = 0, size = 3.2, color = "red",
             label = sprintf("%+.1f%%, p = %.2g", 100*(m[["yes"]]/m[["no"]] - 1), p)) +
    coord_cartesian(xlim = c(-1, 1)) +
    scale_color_manual(values = c("yes" = "red", "no" = "black")) +
    theme(panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          panel.background = element_blank(),
          axis.line = element_line(colour = "black"),
          axis.ticks = element_line(colour = "black"),
          axis.text = element_text(color = "black", size = 8),
          legend.position = "inside", legend.position.inside = c(0.8, 0.3),
          strip.background = element_blank()) +
    ggtitle(paste(key, contrast))
}

PUM_ecdf(H1WTvsEV, "target_CLIP", "PUM targets", "H1WT vs EV")
#ggsave("mm_CLIP_H1WTvsEV.pdf", height = 5, width = 4)
PUM_ecdf(H1PmvsEV, "target_CLIP", "PUM targets", "H1Pm vs EV")
#ggsave("mm_CLIP_H1PmvsEV.pdf", height = 5, width = 4)
PUM_ecdf(H1WTvsPm, "target_CLIP", "PUM targets", "H1WT vs H1Pm")
#ggsave("mm_CLIP_H1WTvsH1Pm.pdf", height = 5, width = 4)


#miR-27a targets from miRTarBase (Figs. 6B, S6B)
miRNAs <- read.delim("~/Library/Mobile Documents/com~apple~CloudDocs/Documents_shared_iMac/MSSM/SCIENCE/pumilio/Pumilio_hsur/RNA_seq_Jurkats/analyis/hsa_MTI_.csv", sep=",")
miRNAs <- miRNAs %>%
  filter(!grepl("Non", Support.Type), !grepl("Weak", Support.Type)) %>%
  dplyr::select(2, 4) %>%
  distinct()
colnames(miRNAs) <- c("miRNAs", "genenames")
miR27a3p <- miRNAs[miRNAs$miRNAs == "hsa-miR-27a-3p", ]

#miR-27a target ECDFs (Figs. 6B, S6B)
mir27_ecdf <- function(dat, contrast) {
  combined_miRNA <- dplyr::filter(dat, dat$gene_biotype == "protein_coding")
  combined_miRNA <- dplyr::select(combined_miRNA, matches(c("gene_label_names", "base", "padj","log2Fold")))
  combined_miRNA <- left_join(combined_miRNA, miR27a3p, by = c("gene_label_names" = "genenames"))
  combined_miRNA <- combined_miRNA %>%
    filter(!is.na(log2FoldChange),
           !is.na(gene_label_names),
           gene_label_names != "",
           baseMean >= 5) %>%
    distinct(gene_label_names, .keep_all = TRUE)
  combined_miRNA$miRNAs <- ifelse(is.na(combined_miRNA$miRNAs), "no", "yes")
  combined_miRNA$FC <- 2^combined_miRNA$log2FoldChange

  m <- tapply(combined_miRNA$FC, combined_miRNA$miRNAs, mean)
  p <- wilcox.test(FC ~ miRNAs, data = combined_miRNA)$p.value
  cat("miR-27a targets", contrast, "ratio =", m[["yes"]]/m[["no"]], "p =", p, "\n")

  ggplot(combined_miRNA, aes(log2FoldChange, colour = miRNAs)) +
    labs(colour = "miR-27a targets") +
    stat_ecdf(geom = "step") +
    ylab(expression(paste("cdf"))) +
    xlab(expression(paste("log"[2],"(fold change)"))) +
    annotate(geom = "text", x = -1, y = 0.95, hjust = 0, size = 3.2, color = "red",
             label = sprintf("%+.1f%%, p = %.2g", 100*(m[["yes"]]/m[["no"]] - 1), p)) +
    scale_color_manual(values = c("yes" = "red", "no" = "black")) +
    coord_cartesian(xlim = c(-1, 1)) +
    theme(panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          panel.background = element_blank(),
          axis.line = element_line(colour = "black"),
          axis.ticks = element_line(colour = "black"),
          axis.text = element_text(color = "black", size = 8),
          legend.position = "inside", legend.position.inside = c(0.8, 0.3),
          strip.background = element_blank()) +
    ggtitle(paste("miR-27a targets", contrast))}

mir27_ecdf(H1WTvsPm, "H1WT vs H1Pm")
#ggsave("miR-27a_targets_H1WTvsH1Pm.pdf", height = 5, width = 4)
mir27_ecdf(H1WTvsEV, "H1WT vs EV")
#ggsave("miR-27a_targets_H1WTvsEV.pdf", height = 5, width = 4)
mir27_ecdf(H1PmvsEV, "H1Pm vs EV")
#ggsave("miR-27a_targets_H1PmvsEV.pdf", height = 5, width = 4)


#HSUR1-bound transcripts, Gorbea 2026 iRICC (Figs. 6D, S6D)
H1bind <- read.csv("~/Library/Mobile Documents/com~apple~CloudDocs/Documents_shared_iMac/MSSM/SCIENCE/pumilio/Pumilio_hsur/HSUR1_binders_NAR2026.csv", sep = ",")

H1bind_u <- H1bind %>%
  group_by(gene_name) %>%
  summarise(peaks = max(peaks), .groups = "drop")


#HSUR1-bound transcript ECDFs (Figs. 6D, S6D)
h1bind_ecdf <- function(dat, contrast) {
  combined_H1bind <- dat %>%
    filter(!is.na(gene_label_names), gene_label_names != "") %>%
    arrange(gene_label_names, desc(baseMean)) %>%
    distinct(gene_label_names, .keep_all = TRUE) %>%
    left_join(H1bind_u, by = c("gene_label_names" = "gene_name")) %>%
    filter(gene_biotype == "protein_coding", baseMean >= 5)
  combined_H1bind$peaks[is.na(combined_H1bind$peaks)] <- 0
  combined_H1bind$threshold <- factor(ifelse(combined_H1bind$peaks > 0, 1, 0), levels = c(0,1))
  combined_H1bind$FC <- 2^combined_H1bind$log2FoldChange

  gm <- tapply(combined_H1bind$FC, combined_H1bind$threshold, mean)
  p <- wilcox.test(FC ~ threshold, data = combined_H1bind)$p.value
  cat("HSUR1-bound", contrast, "ratio =", gm[["1"]]/gm[["0"]], "p =", p, "\n")

  ggplot(combined_H1bind, aes(log2FoldChange, colour = threshold)) +
    labs(colour = "HSUR1-bound") +
    stat_ecdf(geom = "step") +
    ylab(expression(paste("cdf"))) +
    xlab(expression(paste("log"[2], "(fold change)"))) +
    annotate(geom = "text", x = -1, y = 0.95, hjust = 0, size = 3.2, color = "red",
             label = sprintf("%+.1f%%, p = %.2g", 100*(gm[["1"]]/gm[["0"]] - 1), p)) +
    scale_color_manual(values = c("0" = "black", "1" = "red"),
                       labels = c("0" = "not bound", "1" = "bound")) +
    coord_cartesian(xlim = c(-1, 1)) +
    theme(panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          panel.background = element_blank(),
          axis.line = element_line(colour = "black"),
          axis.ticks = element_line(colour = "black"),
          axis.text = element_text(color = "black", size = 8),
          legend.position = "inside", legend.position.inside = c(0.8, 0.3),
          strip.background = element_blank()) +
    ggtitle(paste("HSUR1-bound transcripts", contrast))
}

h1bind_ecdf(H1WTvsPm, "H1WT vs H1Pm")
#ggsave("HSUR1bound_H1WTvsH1Pm_cdf.pdf", height = 5, width = 4)
h1bind_ecdf(H1WTvsEV, "H1WT vs EV")
#ggsave("HSUR1bound_H1WTvsEV_cdf.pdf", height = 5, width = 4)
h1bind_ecdf(H1PmvsEV, "H1Pm vs EV")
#ggsave("HSUR1bound_H1PmvsEV_cdf.pdf", height = 5, width = 4)


# target-set overlap, marmoset (Fig. S6E)
sep_table <- function(dat, contrast) {
  d <- dplyr::select(dat, matches(c("gene_label_names", "log2Fold", "base", "pvalue", "bio"))) %>%
    filter(gene_biotype == "protein_coding") %>%
    left_join(PUM_targets, by = c("gene_label_names" = "names")) %>%
    filter(!is.na(log2FoldChange),
           !is.na(gene_label_names),
           gene_label_names != "",
           baseMean >= 5) %>%
    distinct(gene_label_names, .keep_all = TRUE)
  
  d$target_CLIP <- ifelse(is.na(d$target_CLIP), "no", d$target_CLIP)
  d$miR         <- ifelse(d$gene_label_names %in% miR27a3p$genenames, "yes", "no")
  d$HSUR1       <- ifelse(d$gene_label_names %in% H1bind_u$gene_name, "yes", "no")
  d$FC          <- 2^d$log2FoldChange
  
  one <- function(dd, col, excl_col, label, excl_label) {
    ov <- if (is.null(excl_col)) NA else sum(dd[[col]] == "yes" & dd[[excl_col]] == "yes")
    if (!is.null(excl_col)) dd <- dd[dd[[excl_col]] == "no", ]
    dd$grp <- dd[[col]]
    m <- tapply(dd$FC, dd$grp, mean)
    data.frame(
      contrast = contrast,
      tested   = label,
      excluded = excl_label,
      overlap  = ov,
      n        = sum(dd$grp == "yes"),
      universe = nrow(dd),
      change   = sprintf("%+.2f%%", 100 * (m[["yes"]] / m[["no"]] - 1)),
      p        = signif(wilcox.test(FC ~ grp, data = dd)$p.value, 3),
      stringsAsFactors = FALSE)
  }
  
  rbind(
    one(d, "target_CLIP", NULL,          "PUM targets",     "-"),
    one(d, "target_CLIP", "miR",         "PUM targets",     "miR-27a targets"),
    one(d, "target_CLIP", "HSUR1",       "PUM targets",     "HSUR1-bound"),
    one(d, "miR",         NULL,          "miR-27a targets", "-"),
    one(d, "miR",         "target_CLIP", "miR-27a targets", "PUM targets"),
    one(d, "miR",         "HSUR1",       "miR-27a targets", "HSUR1-bound"),
    one(d, "HSUR1",       NULL,          "HSUR1-bound",     "-"),
    one(d, "HSUR1",       "target_CLIP", "HSUR1-bound",     "PUM targets"),
    one(d, "HSUR1",       "miR",         "HSUR1-bound",     "miR-27a targets"))}

fig6_table <- rbind(
  sep_table(H1WTvsEV, "H1WT vs EV"),
  sep_table(H1PmvsEV, "H1Pm vs EV"),
  sep_table(H1WTvsPm, "H1WT vs H1Pm"))
fig6_table

#write_xlsx(fig6_table, "Fig6_target_set_separation_marmoset.xlsx")
