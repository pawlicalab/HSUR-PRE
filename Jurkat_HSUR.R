#Jurkat RNA-seq: differential expression, GSEA and target-set ECDFs
#makes Figs. 2A, 2B, 2C, 2D, S2A, S2B, S2C, S2F, 4A, S4A, S4C and Table S2
rm(list = ls())
graphics.off()
setwd("~/Library/Mobile Documents/com~apple~CloudDocs/Documents_shared_iMac/MSSM/SCIENCE/pumilio/Pumilio_hsur/RNA_seq_Jurkats/analysis4/")


library(DESeq2)
library(reshape2)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)
library(stringr)
library(fgsea)
library(msigdbr)
library(writexl)


set.seed(123)
# read raw counts

files <- list.files(path = "~/Library/Mobile Documents/com~apple~CloudDocs/Documents_shared_iMac/MSSM/SCIENCE/pumilio/Pumilio_hsur/RNA_seq_Jurkats/analysis4/", pattern = "*exon.txt$")
x <- sapply(files, read.delim, header =FALSE, row.names ="V1", colClasses=c(NA,"NULL","NULL","NULL", "NULL", "NULL", NA), simplify=FALSE) %>% bind_cols(.id=NULL)
Colnames <- as.vector(t(x[2,]))
Colnames <- as.character(Colnames)
Colnames <- sapply(strsplit(Colnames, split='Al', fixed=TRUE), function(x) (x[1]))
colnames(x) <- Colnames
x<-x[-1:-2,]

x <- as.matrix(x)
storage.mode(x) <- "integer"


annotEnsembl <- read.delim("~/Library/Mobile Documents/com~apple~CloudDocs/Documents_shared_iMac/MSSM/SCIENCE/pumilio/Pumilio_hsur/RNA_seq_Jurkats/analyis/annotEnsembl.csv", sep="," , colClasses=c("character","character"))
annotEnsembl <- annotEnsembl %>%
  distinct(ensembl_gene_id, .keep_all = TRUE)


#condition from each file name: EV-1 -> EV
conditions <- as.factor(sub("-.*", "", colnames(x)))
colData <- data.frame(conditions = conditions, row.names = colnames(x))
stopifnot(all(table(conditions) == 3))

dds <- DESeqDataSetFromMatrix(countData = x,
                              colData = colData,
                              design = ~conditions)


#fit model
dds <- DESeq(dds)

#annotate each contrast with gene symbol and biotype
make_table <- function(res) {
  res$ensembl_gene_id <- row.names(res)
  res <- left_join(res, annotEnsembl, by = "ensembl_gene_id")
  res$log2BM <- log2(res$baseMean)
  res$padj <- ifelse(is.na(res$padj), 1 , res$padj)
  res
}

shrunk <- function(a, b) as.data.frame(lfcShrink(dds, contrast = c("conditions", a, b), type = "normal"))

H1WTvsPm <- make_table(shrunk("H1WT", "H1pA"))
H2WTvsPm <- make_table(shrunk("H2WT", "H2pA"))
H1WTvsEV <- make_table(shrunk("H1WT", "EV"))
H2WTvsEV <- make_table(shrunk("H2WT", "EV"))
H1PmvsEV <- make_table(shrunk("H1pA", "EV"))
H2PmvsEV <- make_table(shrunk("H2pA", "EV"))

#the two WT-vs-Pm abundance tables Jurkat_bakR.R reads for Fig. 4C
write.csv(H1WTvsPm, "H1WTvspA_normal.csv", row.names = FALSE)
write.csv(H2WTvsPm, "H2WTvspA_normal.csv", row.names = FALSE)

fc_cols <- function(res, label) {
  out <- dplyr::select(res, ensembl_gene_id, log2FoldChange, padj)
  names(out) <- c("ensembl_gene_id", paste0(label, ".logFC"), paste0(label, ".PValue"))
  out}


#PUM targets; target_CLIP comes from the file, do not redefine
PUM_targets <- read.delim("~/Library/Mobile Documents/com~apple~CloudDocs/Documents_shared_iMac/MSSM/SCIENCE/pumilio/PUM_targets.csv", sep=",")
PUM_targets <- PUM_targets %>%
  filter(!is.na(names)) %>%
  distinct(names, .keep_all = TRUE)


toplot <- H1WTvsPm
over <- (toplot$log2FoldChange > 0.85 & toplot$padj < 0.05 & toplot$gene_biotype == "protein_coding")  #2-fold difference and at least 1 read /// 0.58 -> 1.5 vs 2/3
under <- (toplot$log2FoldChange < -0.85 & toplot$padj < 0.05 & toplot$gene_biotype == "protein_coding")
toplot$threshold <- as.factor(over - under) 
tolabel <- toplot[toplot$threshold != 0,] 

#PRE-containing host mRNAs get a green label
label_col <- ifelse(tolabel$hgnc_symbol %in% PUM_targets$names, "darkgreen", "black")

#also significant in the other HSUR comparison
overS <- ((H1WTvsPm$log2FoldChange > 0.85 & H1WTvsPm$padj < 0.05  & H2WTvsPm$log2FoldChange > 0.85 & H2WTvsPm$padj < 0.05 & H1WTvsPm$gene_biotype == "protein_coding")) # and
underS <- ((H1WTvsPm$log2FoldChange < -0.85 & H1WTvsPm$padj < 0.05  & H2WTvsPm$log2FoldChange < -0.85 & H2WTvsPm$padj < 0.05 & H1WTvsPm$gene_biotype == "protein_coding")) #and
toplot$common <- as.factor(overS - underS) 

toplot$combined_factor <- as.factor(as.numeric(as.character(toplot$threshold)) + as.numeric(as.character(toplot$common)))


colvol <- c("blue","grey75", "orange", "red")
legend_names <- c( "downregulated in H1WT vs Pm","", "upregulated in H1WT vs Pm", "upregulated also in H2WT vs Pm")

#MA plot: H1WT vs H1Pm, red = also up in H2WT vs H2Pm (Fig. 2B)
g <- ggplot(data = toplot, 
            aes(x = log2BM, 
                y = log2FoldChange, 
                colour = combined_factor))
g +
  geom_point(size=1,  stat = "unique") +
  geom_point(data = subset(toplot, combined_factor == "2"),  aes(x = log2BM, y = log2FoldChange),   color = "black",   size = 1,  shape = 1) +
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
  coord_cartesian(xlim = c(1, 20), ylim = c(-1.5, 3)) +
  geom_text_repel(data = tolabel,  max.overlaps = Inf, 
                  aes(x = log2BM, y = log2FoldChange,  label = hgnc_symbol),
                  segment.size = 0.2,
                  size=1, colour = label_col) +
  ggtitle("H1WTvspA")
#ggsave(paste("H1WTvspA_common_with_H2.pdf"), height = 5, width = 8)  


toplot <- H2WTvsPm
over <- (toplot$log2FoldChange > 0.85 & toplot$padj < 0.05 & toplot$gene_biotype == "protein_coding")  #2-fold difference and at least 1 read /// 0.58 -> 1.5 vs 2/3
under <- (toplot$log2FoldChange < -0.85 & toplot$padj < 0.05 & toplot$gene_biotype == "protein_coding")
toplot$threshold <- as.factor(over - under) 
tolabel <- toplot[toplot$threshold != 0,] 

#PRE-containing host mRNAs get a green label
label_col <- ifelse(tolabel$hgnc_symbol %in% PUM_targets$names, "darkgreen", "black")

#also significant in the other HSUR comparison
overS <- ((H2WTvsPm$log2FoldChange > 0.85 & H2WTvsPm$padj < 0.05  & H1WTvsPm$log2FoldChange > 0.85 & H1WTvsPm$padj < 0.05 & H2WTvsPm$gene_biotype == "protein_coding")) # and
underS <- ((H2WTvsPm$log2FoldChange < -0.85 & H2WTvsPm$padj < 0.05  & H1WTvsPm$log2FoldChange < -0.85 & H1WTvsPm$padj < 0.05 & H2WTvsPm$gene_biotype == "protein_coding")) #and
toplot$common <- as.factor(overS - underS) 

toplot$combined_factor <- as.factor(as.numeric(as.character(toplot$threshold)) + as.numeric(as.character(toplot$common)))


colvol <- c("blue","grey75", "orange", "red")
legend_names <- c( "downregulated in H2WT vs Pm","", "upregulated in H2WT vs Pm", "upregulated also in H1WT vs Pm")

#MA plot: H2WT vs H2Pm, red = also up in H1WT vs H1Pm (Fig. 2B)
g <- ggplot(data = toplot, 
            aes(x = log2BM, 
                y = log2FoldChange, 
                colour = combined_factor))
g +
  geom_point(size=1,  stat = "unique") +
  geom_point(data = subset(toplot, combined_factor == "2"),  aes(x = log2BM, y = log2FoldChange),   color = "black",   size = 1,  shape = 1) +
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
  coord_cartesian(xlim = c(1, 20), ylim = c(-1.5, 3)) +
  geom_text_repel(data = tolabel,  max.overlaps = Inf, 
                  aes(x = log2BM, y = log2FoldChange,  label = hgnc_symbol),
                  segment.size = 0.2,
                  size=1, colour = label_col) +
  ggtitle("H2WTvspA")
#ggsave(paste("H2WTvspA_common_with_H1.pdf"), height = 5, width = 8)  


toplot <- H2WTvsEV
over <- (toplot$log2FoldChange > 0.85 & toplot$padj < 0.05 & toplot$gene_biotype == "protein_coding")  #2-fold difference and at least 1 read
under <- (toplot$log2FoldChange < -0.85 & toplot$padj < 0.05 & toplot$gene_biotype == "protein_coding")
toplot$threshold <- as.factor(over - under) 
tolabel <- toplot[toplot$threshold != 0,] 

#PRE-containing host mRNAs get a green label
label_col <- ifelse(tolabel$hgnc_symbol %in% PUM_targets$names, "darkgreen", "black")

#also significant in the other HSUR comparison
overS <- ((H1WTvsEV$log2FoldChange > 0.85 & H1WTvsEV$padj < 0.05  & H2WTvsEV$log2FoldChange > 0.85 & H2WTvsEV$padj < 0.05 & H1WTvsEV$gene_biotype == "protein_coding")) # and
underS <- ((H1WTvsEV$log2FoldChange < -0.85 & H1WTvsEV$padj < 0.05  & H2WTvsEV$log2FoldChange < -0.85 & H2WTvsEV$padj < 0.05 & H1WTvsEV$gene_biotype == "protein_coding")) #and
toplot$common <- as.factor(overS - underS) 

toplot$combined_factor <- as.factor(as.numeric(as.character(toplot$threshold)) + as.numeric(as.character(toplot$common)))


colvol <- c("blue","seagreen3","grey75", "orange", "red")
legend_names <- c("downregulated also in H1WT","downregulated in H2WT", "", "upregulated in H2WT", "upregulated also in H1WT")

#MA plot: H2WT vs EV, red = also up in H1WT vs EV (Fig. S2A)
g <- ggplot(data = toplot, 
            aes(x = log2BM, 
                y = log2FoldChange, 
                colour = combined_factor))
g +
  geom_point(size=1, stat = "unique") +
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
  coord_cartesian(xlim = c(1, 20), ylim = c(-2, 2.5)) +
  geom_text_repel(data = tolabel,  max.overlaps = Inf, 
                  aes(x = log2BM, y = log2FoldChange,  label = hgnc_symbol),
                  segment.size = 0.2,
                  size=1, colour = label_col) +
  ggtitle("H2WTvsEV")
#ggsave(paste("H2WT_common_with_H1.pdf"), height = 5, width = 8)  


toplot <- H1WTvsEV
over <- (toplot$log2FoldChange > 0.85 & toplot$padj < 0.05 & toplot$gene_biotype == "protein_coding")  #2-fold difference and at least 1 read
under <- (toplot$log2FoldChange < -0.85 & toplot$padj < 0.05 & toplot$gene_biotype == "protein_coding")
toplot$threshold <- as.factor(over - under) 
tolabel <- toplot[toplot$threshold != 0,] 

#PRE-containing host mRNAs get a green label
label_col <- ifelse(tolabel$hgnc_symbol %in% PUM_targets$names, "darkgreen", "black")

#also significant in the other HSUR comparison
overS <- ((H2WTvsEV$log2FoldChange > 0.85 & H2WTvsEV$padj < 0.05  & H1WTvsEV$log2FoldChange > 0.85 & H1WTvsEV$padj < 0.05 & H2WTvsEV$gene_biotype == "protein_coding")) # and
underS <- ((H2WTvsEV$log2FoldChange < -0.85 & H2WTvsEV$padj < 0.05  & H1WTvsEV$log2FoldChange < -0.85 & H1WTvsEV$padj < 0.05 & H2WTvsEV$gene_biotype == "protein_coding")) #and
toplot$common <- as.factor(overS - underS) 

toplot$combined_factor <- as.factor(as.numeric(as.character(toplot$threshold)) + as.numeric(as.character(toplot$common)))


colvol <- c("blue","seagreen3","grey75", "orange", "red")
legend_names <- c("downregulated also in H2WT","downregulated in H1WT", "", "upregulated in H1WT", "upregulated also in H2WT")

#MA plot: H1WT vs EV, red = also up in H2WT vs EV (Fig. S2A)
g <- ggplot(data = toplot, 
            aes(x = log2BM, 
                y = log2FoldChange, 
                colour = combined_factor))
g +
  geom_point(size=1, stat = "unique") +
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
  coord_cartesian(xlim = c(1, 20), ylim = c(-2, 2.5)) +
  geom_text_repel(data = tolabel,  max.overlaps = Inf, 
                  aes(x = log2BM, y = log2FoldChange,  label = hgnc_symbol),
                  segment.size = 0.2,
                  size=1, colour = label_col) +
  ggtitle("H1WTvsEV")
#ggsave(paste("H1WT_common_with_H2.pdf"), height = 5, width = 8)  


#GSEA
set.seed(123)

#msigdbr renamed "category" to "collection" in v10
msig <- function(coll) {
  if ("collection" %in% names(formals(msigdbr))) {
    msigdbr(species = "Homo sapiens", collection = coll)
  } else {
    msigdbr(species = "Homo sapiens", category = coll)
  }
}

msigdb_GO <- msig("C5")      #GO terms
go_pathways <- msigdb_GO %>%
  split(x = .$gene_symbol, f = .$gs_name)
msigdb_immune <- msig("C7")  #immune cell signatures
immune_pathways <- msigdb_immune %>%
  split(x = .$gene_symbol, f = .$gs_name)
tcell_pathways <- immune_pathways[grep("TCELL", names(immune_pathways))]


#keep the gene sets with more than 5 of their genes measured in this dataset
trim_pathways <- function(pathways, genes) {
  pathways <- lapply(pathways, intersect, genes)
  pathways[lengths(pathways) > 5]
}


run_GSEA <- function(dat, pathways) {
  ranking <- dat %>% filter(hgnc_symbol != "") %>%  distinct(hgnc_symbol, .keep_all = TRUE)
  ranking_vector <- ranking$log2FoldChange
  names(ranking_vector) <- ranking$hgnc_symbol
  ranking_vector <- sort(ranking_vector, decreasing = TRUE)
  bg <- trim_pathways(pathways, ranking$hgnc_symbol)
  GSEA <- fgsea(pathways = bg,
                stats = ranking_vector,
                scoreType = 'std',
                minSize = 10,
                maxSize = 500,
                nPermSimple = 10000)
  GSEA <- filter(GSEA, GSEA$pval < 0.05)
  GSEA <- GSEA %>%
    mutate(across(where(is.list), ~ sapply(., toString)))
  return(GSEA)
}

#rank all genes by log2FC, run fgsea, keep p < 0.05
set.seed(123)
#GO biological process (Fig. 2C)
H1WTvspA_GSEA <- run_GSEA(H1WTvsPm, go_pathways)
H2WTvspA_GSEA <- run_GSEA(H2WTvsPm, go_pathways)

#T-cell signatures (Fig. S2F)
H1WTvspA_tcell <- run_GSEA(H1WTvsPm, tcell_pathways)
H2WTvspA_tcell <- run_GSEA(H2WTvsPm, tcell_pathways)


WTsvspAs_GSEA <- inner_join(H1WTvspA_GSEA, H2WTvspA_GSEA, by = "pathway") 

#add ranking
WTsvspAs_GSEA$rank.x <- rank(WTsvspAs_GSEA$pval.x, ties.method = "min")
WTsvspAs_GSEA$rank.y <- rank(WTsvspAs_GSEA$pval.y, ties.method = "min")
WTsvspAs_GSEA$rank.xy <- WTsvspAs_GSEA$rank.x + WTsvspAs_GSEA$rank.y 
WTsvspAs_GSEA$rank.x1 <- rank(WTsvspAs_GSEA$padj.x, ties.method = "min")
WTsvspAs_GSEA$rank.y1 <- rank(WTsvspAs_GSEA$padj.y, ties.method = "min")
WTsvspAs_GSEA$rank.xy1 <- WTsvspAs_GSEA$rank.x1 + WTsvspAs_GSEA$rank.y1 


WTsvspAs_GO_BP <- WTsvspAs_GSEA[grepl("BP", WTsvspAs_GSEA$pathway), ]
WTsvspAs_GO_BP$pathway <- gsub("^GOBP_", "", WTsvspAs_GO_BP$pathway)
WTsvspAs_GO_BP$pathway <- gsub("_", " ", WTsvspAs_GO_BP$pathway)
WTsvspAs_GO_BP_sub <- filter(WTsvspAs_GO_BP, WTsvspAs_GO_BP$NES.x > 0 & WTsvspAs_GO_BP$NES.y >0 )
WTsvspAs_GO_BP_sub <- WTsvspAs_GO_BP_sub[order(WTsvspAs_GO_BP_sub$rank.xy1, decreasing = FALSE), ][1:25, ]


toplot <- WTsvspAs_GO_BP_sub

toplot_long <- toplot %>%
  pivot_longer(
    cols = c(padj.x, padj.y),
    names_to = "Condition_raw",
    values_to = "padj")

toplot_long$Condition <- factor(
  toplot_long$Condition_raw,
  levels = c("padj.y", "padj.x"),
  labels = c("H2WT vs Pm", "H1WT vs Pm"))

toplot_long$log10padj <- -log10(toplot_long$padj)

toplot_long <- toplot_long %>%
  mutate(pathway_ordered = reorder(pathway, -rank.xy1))

#GO biological process, top 25 shared pathways (Fig. 2C)
plot_combined <- ggplot(
  toplot_long,
  aes(x = pathway_ordered,
      y = log10padj,
      fill = Condition)) +
  geom_bar(stat = "identity", position = "dodge") +
  coord_flip() +
  xlab(NULL) +
  ylab("-log10(padj)") +
  ggtitle("GSEA: Commonly Enriched Pathways") +
  theme_minimal() +
  theme(
    text = element_text(size = 8),
    axis.text = element_text(size = 6),
    axis.title = element_text(size = 7),
    legend.text = element_text(size = 6),
    legend.title = element_text(size = 7),
    plot.title = element_text(size = 9) ) +
  scale_fill_manual(
    values = c("H2WT vs Pm" = "firebrick", "H1WT vs Pm" = "steelblue"),
    name = "Condition",
    guide = guide_legend(reverse = TRUE))

ggsave( "WT_GO_norm.pdf",
  plot = plot_combined,
  width = 8,
  height = 4,
  dpi = 600 )


WTsvspAs_tcell <- inner_join(H1WTvspA_tcell, H2WTvspA_tcell, by = "pathway") 

WTsvspAs_tcell$rank.x <- rank(WTsvspAs_tcell$padj.x, ties.method = "min")
WTsvspAs_tcell$rank.y <- rank(WTsvspAs_tcell$padj.y, ties.method = "min")
WTsvspAs_tcell$rank.xy <- WTsvspAs_tcell$rank.x + WTsvspAs_tcell$rank.y 


#the naive-vs-memory sets shown in Fig. S2F
chosen <- c(
  "GSE11057_NAIVE_VS_EFF_MEMORY_CD4_TCELL_DN",
  "GSE11057_NAIVE_VS_CENT_MEMORY_CD4_TCELL_DN",
  "GSE26928_NAIVE_VS_EFF_MEMORY_CD4_TCELL_DN",
  "GOLDRATH_NAIVE_VS_MEMORY_CD8_TCELL_DN",
  "GSE9650_NAIVE_VS_MEMORY_CD8_TCELL_DN",
  "KAECH_NAIVE_VS_MEMORY_CD8_TCELL_DN"
)

sel <- WTsvspAs_tcell %>% filter(pathway %in% chosen)

#"GSE11057_NAIVE_VS_EFF_MEMORY_CD4_TCELL_DN" -> "Naive vs Eff Memory CD4 T cell (GSE11057)"
pretty_name <- function(p) {
  series <- sub("_.*$", "", p)
  body <- sub("_DN$", "", sub("^[^_]*_", "", p))   #all of these are _DN, i.e. memory-high
  body <- tools::toTitleCase(tolower(gsub("_", " ", body)))
  body <- gsub("Cd4", "CD4", body)
  body <- gsub("Cd8", "CD8", body)
  body <- gsub("Tcell", "T cell", body)
  paste0(body, " (", series, ")")
}
sel$label <- sapply(sel$pathway, pretty_name)

sel <- sel %>%
  mutate(rank.xy = rank(padj.x, ties.method="min") + rank(padj.y, ties.method="min"))

sel_long <- sel %>%
  pivot_longer(c(padj.x, padj.y), names_to = "cond", values_to = "padj") %>%
  mutate(
    Condition  = factor(cond, levels=c("padj.x","padj.y"),
                        labels=c("H1WT vs Pm","H2WT vs Pm")),
    log10padj  = -log10(padj),
    label      = factor(label, levels = unique(sel$label[order(sel$rank.xy, decreasing=TRUE)]))
  )

#naive vs memory T-cell signatures (Fig. S2F)
p <- ggplot(sel_long, aes(x = label, y = log10padj, fill = Condition)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.65) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.3) +
  coord_flip() +
  xlab(NULL) + ylab(expression(-log[10]~"(adjusted "*italic(p)*")")) +
  scale_fill_manual(values = c("H1WT vs Pm" = "steelblue",
                               "H2WT vs Pm" = "firebrick"),
                    guide = guide_legend(reverse = TRUE)) +
  theme_minimal() +
  theme(text = element_text(size = 8),
        axis.text = element_text(size = 6, color = "black"),
        axis.title = element_text(size = 7),
        legend.text = element_text(size = 6),
        legend.title = element_blank(),
        panel.grid.minor = element_blank())

#ggsave("S3A_naive_vs_memory.pdf", p, width = 6, height = 2.4, dpi = 600)


#Fig. 2A heatmap: one logFC column per HSUR variant

combined_EV <- H1WTvsEV %>%
  dplyr::select(gene = hgnc_symbol, baseMean, ensembl_gene_id, biotype = gene_biotype) %>%
  left_join(fc_cols(H1WTvsEV, "H1WT"), by = "ensembl_gene_id") %>%
  left_join(fc_cols(H1PmvsEV, "H1pA"), by = "ensembl_gene_id") %>%
  left_join(fc_cols(H2WTvsEV, "H2WT"), by = "ensembl_gene_id") %>%
  left_join(fc_cols(H2PmvsEV, "H2pA"), by = "ensembl_gene_id")


#get changing in any condition
combined_EV_sig <- combined_EV %>% 
  filter((abs(H1WT.logFC) >= 0.85 & H1WT.PValue < 0.05) | (abs(H1pA.logFC) >= 0.85 & H1pA.PValue < 0.05) | (abs(H2WT.logFC) >= 0.85 & H2WT.PValue < 0.05) | (abs(H2pA.logFC) >= 0.85 & H2pA.PValue < 0.05)) #select genes changing in any condition

combined_EV_sig_increasing <- combined_EV_sig %>%
  filter(((H1WT.logFC > H1pA.logFC) & (H2WT.logFC > H2pA.logFC)))%>%
  filter(((H1WT.logFC > 0) & (H2WT.logFC > 0))) 


# get protein coding genes
combined_EV_sig_protein <- dplyr::filter(combined_EV_sig, str_detect(combined_EV_sig$biotype, "protein" ))

#the 49.5% quoted for Fig. 2A and in the Discussion

100 * nrow(combined_EV_sig_increasing) / nrow(combined_EV_sig)
100 * nrow(dplyr::filter(combined_EV_sig_increasing, str_detect(biotype, "protein"))) / nrow(combined_EV_sig_protein)


heatmap_data <- combined_EV_sig_protein %>% dplyr::filter(gene != "")
FC <- dplyr::select(heatmap_data, gene,
                    H1WT = H1WT.logFC, H1pA = H1pA.logFC,
                    H2WT = H2WT.logFC, H2pA = H2pA.logFC)
abundance <- dplyr::select(heatmap_data, gene, baseMean)
abundance$baseMean <- log2(abundance$baseMean)


FC <- FC %>%
  mutate(Sum = H1WT + H2WT) %>%
  arrange(Sum) %>%
  dplyr::select(-Sum)
FC_melt <-reshape2::melt(FC, id.vars = "gene")
FC_melt$gene <- factor(FC_melt$gene, levels = unique(FC$gene))

#logFC heatmap (Fig. 2A)
ggplot(FC_melt, aes(variable, gene)) +
  geom_tile(aes(fill = value)) +
  theme(panel.background = element_blank(),
        panel.grid = element_blank(),
        axis.title.x = element_blank(), axis.title.y = element_blank(),
        axis.text.y = element_text(color = "black", size = 5),
        axis.text.x = element_text(color = "black", size = 7)) +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0, limits=c(-2,2.3), name = "logFC")
#ggsave(paste("heatmap_FC085.pdf"), height = 4, width = 4)  

abundance <- abundance %>%
  dplyr::semi_join(FC, by = "gene") %>%  # Keep only matching genes
  dplyr::arrange(match(gene, FC$gene))   # Reorder based on FC$gene

abundance_melt <- reshape2::melt(abundance, id.vars = "gene")
abundance_melt$gene <- factor(abundance_melt$gene, levels = unique(FC$gene))  # Ensure correct factor order


#matching baseMean column for the Fig. 2A heatmap
ggplot(abundance_melt, aes(variable, gene)) +
  geom_tile(aes(fill = value)) +
  theme_minimal() +  # Example of a minimal theme
  theme(panel.background = element_blank(), 
        panel.grid = element_blank(),
        axis.title.x = element_blank(), axis.title.y = element_blank(), axis.text.y = element_text(color="black", size = 5), axis.text.x = element_text(color="black", size = 8)) +
  scale_fill_gradient2(low = "yellow", high = "darkgreen", name="logBaseMean",
                       limits=c(0,13))
#ggsave(paste("basemean_heatmap_FC06.pdf"), height =4, width = 2)  
BM <- 5


#one ECDF per contrast; returns the numbers so they can be collected below
ecdf_plot <- function(d, contrast, key, prefix) {
  m     <- tapply(d$FC, d$group, mean)
  ratio <- m[["yes"]] / m[["no"]]
  p     <- wilcox.test(FC ~ group, data = d)$p.value
  cat(key, contrast, "ratio =", ratio, "p =", p,
      "targets =", sum(d$group == "yes"), "of", nrow(d), "\n")

  g <- ggplot(d, aes(log2FoldChange, colour = group)) +
    labs(colour = key) +
    stat_ecdf(geom = "step") +
    ylab("cdf") +
    xlab(expression(paste("log"[2], "(fold change)"))) +
    annotate("text", x = -0.2, y = 0.7, hjust = 0, color = "red",
             label = sprintf("%+.1f%%, p = %s", (ratio - 1) * 100,
                             formatC(p, format = "g", digits = 2))) +
    coord_cartesian(xlim = c(-1, 1)) +
    scale_color_manual(values = c("yes" = "red", "no" = "black")) +
    theme(panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          panel.background = element_blank(),
          axis.line  = element_line(colour = "black"),
          axis.ticks = element_line(colour = "black"),
          axis.text  = element_text(color = "black", size = 8),
          legend.position = "inside", legend.position.inside = c(0.8, 0.3),
          strip.background = element_blank()) +
    ggtitle(paste(key, contrast)) +
    labs(subtitle = sprintf("n = %d targets, %d non-targets",
                            sum(d$group == "yes"), sum(d$group == "no")))

  file <- sprintf("%s_%s.pdf", prefix, gsub(" ", "", contrast))
  ggsave(file, g, height = 5, width = 4)
  print(g)

  data.frame(contrast, set = key, n_tgt = sum(d$group == "yes"), ratio, p, file)
}

#the protein-coding, expressed transcripts each ECDF is drawn from
ecdf_data <- function(dat) {
  d <- dplyr::select(dat, matches(c("hgnc_symbol", "log2Fold", "padj", "base", "bio"))) %>%
    filter(gene_biotype == "protein_coding") %>%
    left_join(PUM_targets, by = c("hgnc_symbol" = "names")) %>%
    filter(!is.na(log2FoldChange), !is.na(hgnc_symbol),
           hgnc_symbol != "", baseMean >= BM) %>%
    distinct(hgnc_symbol, .keep_all = TRUE)
  d$target_CLIP <- ifelse(is.na(d$target_CLIP), "no", d$target_CLIP)
  d$FC <- 2^d$log2FoldChange
  d
}

#PUM targets (Figs. 4A, S4A)
PUM_ecdf <- function(dat, contrast) {
  d <- ecdf_data(dat)
  d$group <- d$target_CLIP
  ecdf_plot(d, contrast, "PUM targets", "CLIP")
}


pum1 <- PUM_ecdf(H1WTvsPm, "H1WT vs H1Pm")
pum2 <- PUM_ecdf(H2WTvsPm, "H2WT vs H2Pm")
pum3 <- PUM_ecdf(H1WTvsEV, "H1WT vs EV")
pum4 <- PUM_ecdf(H2WTvsEV, "H2WT vs EV")
pum5 <- PUM_ecdf(H1PmvsEV, "H1Pm vs EV")
pum6 <- PUM_ecdf(H2PmvsEV, "H2Pm vs EV")

pum_res <- rbind(pum1, pum2, pum3, pum4, pum5, pum6)
pum_res$p.adj <- p.adjust(pum_res$p, method = "BH")
print(pum_res, row.names = FALSE, digits = 4)
write.csv(pum_res, "PUM_target_effect_all_contrasts.csv", row.names = FALSE)


#miR-27a targets, miRTarBase 7/2024 (strong evidence only)
miRNAs <- read.delim("~/Library/Mobile Documents/com~apple~CloudDocs/Documents_shared_iMac/MSSM/SCIENCE/pumilio/Pumilio_hsur/RNA_seq_Jurkats/analyis/hsa_MTI_.csv", sep = ",")
miRNAs <- miRNAs %>%
  filter(!grepl("Non", Support.Type), !grepl("Weak", Support.Type)) %>%
  dplyr::select(2, 4) %>%
  distinct()
colnames(miRNAs) <- c("miRNAs", "genenames")
miR27a3p <- miRNAs[miRNAs$miRNAs == "hsa-miR-27a-3p", ]


#miR-27a targets (Fig. 2D, S2B)
mir27_ecdf <- function(dat, contrast) {
  combined_miRNA <- dat %>%
    filter(gene_biotype == "protein_coding") %>%
    dplyr::select(matches(c("hgnc_symbol", "base", "padj", "log2Fold"))) %>%
    left_join(miR27a3p, by = c("hgnc_symbol" = "genenames")) %>%
    filter(!is.na(hgnc_symbol), hgnc_symbol != "", !is.na(log2FoldChange), baseMean >= 5) %>%
    distinct(hgnc_symbol, .keep_all = TRUE) %>%
    mutate(miRNAs = ifelse(is.na(miRNAs), "no", "yes"),
           FC     = 2^log2FoldChange)

  m <- tapply(combined_miRNA$FC, combined_miRNA$miRNAs, mean)
  p <- wilcox.test(FC ~ miRNAs, data = combined_miRNA)$p.value
  cat("miR-27a targets", contrast, "ratio =", m[["yes"]]/m[["no"]], "p =", p, "\n")

  ggplot(combined_miRNA, aes(log2FoldChange, colour = miRNAs)) +
    labs(colour = "miR-27a targets") +
    stat_ecdf(geom = "step") +
    ylab("cdf") +
    xlab(expression(paste("log"[2], "(fold change)"))) +
    coord_cartesian(xlim = c(-1, 1)) +
    scale_color_manual(values = c("yes" = "red", "no" = "black")) +
    theme(panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          panel.background = element_blank(),
          axis.line   = element_line(colour = "black"),
          axis.ticks  = element_line(colour = "black"),
          axis.text   = element_text(color = "black", size = 8),
          legend.position = "inside", legend.position.inside = c(0.8, 0.3),
          strip.background = element_blank()) +
    ggtitle(paste("miR-27a targets", contrast))
}

mir27_ecdf(H1WTvsPm, "H1WT vs H1Pm")
#ggsave("miR-27a_targets_H1WTvsH1Pm.pdf", height = 5, width = 4)
mir27_ecdf(H1WTvsEV, "H1WT vs EV")
#ggsave("miR-27a_targets_H1WTvsEV.pdf", height = 5, width = 4)
mir27_ecdf(H1PmvsEV, "H1Pm vs EV")
#ggsave("miR-27a_targets_H1PmvsEV.pdf", height = 5, width = 4)


#HSUR1- and HSUR2-bound transcripts (Fig. S2C)
#HSUR1/2-bound transcripts, iRICC (used for Fig. S2C)
HSUR1_targets <- unique(read.csv("~/Library/Mobile Documents/com~apple~CloudDocs/Documents_shared_iMac/MSSM/SCIENCE/pumilio/Pumilio_hsur/HSUR1_iRICC_targets_NAR2026.csv")$gene_name)
HSUR2_targets <- unique(read.csv("~/Library/Mobile Documents/com~apple~CloudDocs/Documents_shared_iMac/MSSM/SCIENCE/pumilio/Pumilio_hsur/HSUR2_iRICC_targets_eLife2019.csv")$Gene.name)

HSUR_ecdf <- function(dat, contrast, targets, key) {
  d <- ecdf_data(dat)
  d$group <- ifelse(d$hgnc_symbol %in% targets, "yes", "no")
  ecdf_plot(d, contrast, key, sub(" .*", "", key))
}

h1 <- HSUR_ecdf(H1WTvsPm, "H1WT vs H1Pm", HSUR1_targets, "HSUR1 targets")
h2 <- HSUR_ecdf(H1WTvsEV, "H1WT vs EV",   HSUR1_targets, "HSUR1 targets")
h3 <- HSUR_ecdf(H1PmvsEV, "H1Pm vs EV",   HSUR1_targets, "HSUR1 targets")
h4 <- HSUR_ecdf(H2WTvsPm, "H2WT vs H2Pm", HSUR2_targets, "HSUR2 targets")
h5 <- HSUR_ecdf(H2WTvsEV, "H2WT vs EV",   HSUR2_targets, "HSUR2 targets")
h6 <- HSUR_ecdf(H2PmvsEV, "H2Pm vs EV",   HSUR2_targets, "HSUR2 targets")

print(rbind(h1, h2, h3, h4, h5, h6), row.names = FALSE, digits = 4)


#PUM vs miR-27a separability (Fig. S4C, Table S2)
sep_table <- function(dat, contrast) {
  d <- dplyr::select(dat, matches(c("hgnc_symbol","log2Fold","padj","base","bio"))) %>%
    filter(gene_biotype == "protein_coding") %>%
    left_join(PUM_targets, by = c("hgnc_symbol" = "names")) %>%
    filter(!is.na(log2FoldChange), !is.na(hgnc_symbol),
           hgnc_symbol != "", baseMean >= 5) %>%
    distinct(hgnc_symbol, .keep_all = TRUE)
  d$target_CLIP <- ifelse(is.na(d$target_CLIP), "no", d$target_CLIP)
  d$miR         <- ifelse(d$hgnc_symbol %in% miR27a3p$genenames, "yes", "no")
  d$FC          <- 2^d$log2FoldChange

  ov <- sum(d$target_CLIP == "yes" & d$miR == "yes") #genes in both sets

  one <- function(dd, col, excl_col, label, excl_label) {
    if (!is.null(excl_col)) dd <- dd[dd[[excl_col]] == "no", ]
    dd$grp <- dd[[col]]
    m <- tapply(dd$FC, dd$grp, mean)
    data.frame(contrast = contrast, tested = label, excluded = excl_label,
               overlap = ov, n = sum(dd$grp == "yes"),
               change = sprintf("%+.2f%%", 100 * (m[["yes"]] / m[["no"]] - 1)),
               p = signif(wilcox.test(FC ~ grp, data = dd)$p.value, 3))
  }

  rbind(one(d, "target_CLIP", NULL,          "PUM targets",     "-"),
        one(d, "target_CLIP", "miR",         "PUM targets",     "miR-27a targets"),
        one(d, "miR",         NULL,          "miR-27a targets", "-"),
        one(d, "miR",         "target_CLIP", "miR-27a targets", "PUM targets"))
}

sep_jurkat <- rbind(sep_table(H1WTvsPm, "H1WT vs H1Pm"),
                    sep_table(H2WTvsPm, "H2WT vs H2Pm"))
sep_jurkat

write_xlsx(sep_jurkat, "TableS2_Jurkat.xlsx")


