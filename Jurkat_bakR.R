#Jurkat decay rates from bakR/GRAND-SLAM kdeg tables
#makes Figs. 4B, 4C and S4B

setwd("~/Library/Mobile Documents/com~apple~CloudDocs/Documents_shared_iMac/MSSM/SCIENCE/pumilio/Pumilio_hsur/RNA_seq_Jurkats/bakR_isaac/")
library(tidyverse)


kdeg <- list(
  H1WT = read.csv("H1WT_normalized_L2FC_kdegs.csv"),
  H1pA = read.csv("H1pA_normalized_L2FC_kdegs.csv"),
  H2WT = read.csv("H2WT_normalized_L2FC_kdegs.csv"),
  H2pA = read.csv("H2pA_normalized_L2FC_kdegs.csv"))

H1WT <- kdeg$H1WT; H1pA <- kdeg$H1pA; H2WT <- kdeg$H2WT; H2pA <- kdeg$H2pA



# PUM targets
PUM <- read.csv("~/Library/Mobile Documents/com~apple~CloudDocs/Documents_shared_iMac/MSSM/SCIENCE/pumilio/PUM_targets.csv") |>
  filter(!is.na(names)) |> distinct(names, .keep_all = TRUE)

clip <- toupper(PUM$names[PUM$target_CLIP == "yes"])   #393 PUM targets


#flag PUM targets and put the log2 fold change on one column name
flag_PUM <- function(d, l2fc_col) {
  d$XF <- toupper(d$XF)
  d$target_CLIP <- ifelse(d$XF %in% clip, "yes", "no")
  d$L2FC <- d[[l2fc_col]]
  d
}


#each HSUR variant against EV
H1WT <- flag_PUM(H1WT, "difference")
H1pA <- flag_PUM(H1pA, "difference")
H2WT <- flag_PUM(H2WT, "difference")
H2pA <- flag_PUM(H2pA, "difference")

H1 <- merge(
  setNames(kdeg$H1WT[, c("XF","difference","uncertainty","avg_coverage")],
           c("XF","wt","se_wt","cov")),
  setNames(kdeg$H1pA[, c("XF","difference","uncertainty")],
           c("XF","pm","se_pm")),
  by = "XF")
H1$L2FC <- H1$wt - H1$pm

H2 <- merge(
  setNames(kdeg$H2WT[, c("XF","difference","uncertainty","avg_coverage")],
           c("XF","wt","se_wt","cov")),
  setNames(kdeg$H2pA[, c("XF","difference","uncertainty")],
           c("XF","pm","se_pm")),
  by = "XF")
H2$L2FC <- H2$wt - H2$pm

#WT against its own PRE mutant
H1 <- flag_PUM(H1, "L2FC")
H2 <- flag_PUM(H2, "L2FC")

#decay-rate ECDFs, one per contrast (Figs. 4B, S4B)
kdeg_ecdf <- function(d, contrast, col) {
  d$grp <- d[[col]]
  d$FC  <- 2^d$L2FC
  m     <- tapply(d$FC, d$grp, mean)
  ratio <- m[["yes"]] / m[["no"]]
  pval  <- wilcox.test(FC ~ grp, data = d)$p.value
  lab   <- sprintf("%+.1f%%, p = %s", (ratio - 1) * 100,
                   formatC(pval, format = "g", digits = 2))
  key   <- "PUM targets"
  
  
  g <- ggplot(d, aes(L2FC, colour = grp)) +
    stat_ecdf(geom = "step") +
    ylab("cdf") +
    xlab(expression(paste("log"[2], "(fold change in ", k[deg], ")"))) +
    annotate("text", x = -0.95, y = 0.7, hjust = 0, label = lab, color = "red") +
    coord_cartesian(xlim = c(-1, 1)) +
    scale_color_manual(values = c("no" = "black", "yes" = "red"),
                       labels = c("no" = "no", "yes" = key)) +
    theme(panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          panel.background = element_blank(),
          axis.line = element_line(colour = "black"),
          axis.ticks = element_line(colour = "black"),
          axis.text = element_text(color = "black", size = 8),
          legend.position = "inside", legend.position.inside = c(0.75, 0.3),
          legend.title = element_blank(),
          strip.background = element_blank()) +
    ggtitle(contrast)
  
  file <- sprintf("%s_kdeg_CLIP.pdf", gsub(" ", "", contrast))
  ggsave(file, g, height = 5, width = 4)
  
  data.frame(contrast, n_tgt = sum(d$grp == "yes"), ratio, p = pval, file)
}

contrasts <- list("H1WT vs H1Pm" = H1,   "H2WT vs H2Pm" = H2,
                  "H1WT vs EV"   = H1WT, "H2WT vs EV"   = H2WT,
                  "H1Pm vs EV"   = H1pA, "H2Pm vs EV"   = H2pA)

figs <- do.call(rbind, lapply(names(contrasts), function(nm)
  kdeg_ecdf(contrasts[[nm]], nm, "target_CLIP")))

print(figs, row.names = FALSE, digits = 4)
write.csv(figs, "kdeg_figure_stats_all_contrasts.csv", row.names = FALSE)


A4 <- "~/Library/Mobile Documents/com~apple~CloudDocs/Documents_shared_iMac/MSSM/SCIENCE/pumilio/Pumilio_hsur/RNA_seq_Jurkats/analysis4/"

ss1 <- read.csv(paste0(A4, "H1WTvspA.csv"))
ss1 <- ss1[!is.na(ss1$hgnc_symbol) & ss1$hgnc_symbol != "" & ss1$baseMean >= 5, ]
ss1$XF <- toupper(ss1$hgnc_symbol)
ss1 <- ss1[!duplicated(ss1$XF), c("XF", "log2FoldChange")]
names(ss1)[2] <- "ss"

ss2 <- read.csv(paste0(A4, "H2WTvspA.csv"))
ss2 <- ss2[!is.na(ss2$hgnc_symbol) & ss2$hgnc_symbol != "" & ss2$baseMean >= 5, ]
ss2$XF <- toupper(ss2$hgnc_symbol)
ss2 <- ss2[!duplicated(ss2$XF), c("XF", "log2FoldChange")]
names(ss2)[2] <- "ss"


#abundance vs decay for PUM targets (Fig. 4C)
H1c <- merge(H1[H1$target_CLIP == "yes", c("XF","L2FC")], ss1, by = "XF")
H2c <- merge(H2[H2$target_CLIP == "yes", c("XF","L2FC")], ss2, by = "XF")

ct1 <- cor.test(H1c$L2FC, H1c$ss, method = "spearman")
ct2 <- cor.test(H2c$L2FC, H2c$ss, method = "spearman")
cat(sprintf("Fig. 4C H1WT vs H1Pm: rho = %.3f, p = %.3g, n = %d\n", ct1$estimate, ct1$p.value, nrow(H1c)))
cat(sprintf("        H2WT vs H2Pm: rho = %.3f, p = %.3g, n = %d\n", ct2$estimate, ct2$p.value, nrow(H2c)))

ggplot(H1c, aes(L2FC, ss)) +
  geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "grey80", linewidth = 0.3) +
  geom_point(colour = "red", alpha = 0.25, size = 0.5) +
  geom_smooth(method = "lm", se = FALSE, colour = "black", linewidth = 0.6) +
  annotate("text", x = -0.48, y = -0.75, hjust = 0, size = 3,
           label = sprintf("rho = %.2f\np = %.2g\nn = %d",
                           ct1$estimate, ct1$p.value, nrow(H1c))) +
  ylab(expression(paste("log"[2], "(fold change in abundance)"))) +
  xlab(expression(paste("log"[2], "(fold change in ", k[deg], ")"))) +
  coord_cartesian(xlim = c(-0.5, 0.5), ylim = c(-0.9, 0.9)) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black"),
        axis.ticks = element_line(colour = "black"),
        axis.text = element_text(color = "black", size = 8),
        strip.background = element_blank()) +
  ggtitle("H1WT vs H1Pm")
#ggsave("H1WTvsPm_kdeg_vs_abundance_clip.pdf", height = 4, width = 4)

