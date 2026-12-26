# =============================================================================
# 14_figures.R - figures for v1.2.0 (all numbers from results/). Usage: FIGDIR=... Rscript R/14_figures.R
# =============================================================================
source("R/00_config.R"); suppressPackageStartupMessages({ library(patchwork); library(ggrepel); library(survival) })
FD <- Sys.getenv("FIGDIR", DIR_FIGS); rd <- function(f) read_csv(file.path(DIR_RESULTS, paste0(f, ".csv")), show_col_types = FALSE)
theme_set(theme_classic(base_size = 9) + theme(axis.text = element_text(size = 7.5, colour = "black"), legend.text = element_text(size = 8), legend.title = element_text(size = 8),
  plot.title = element_text(size = 9, face = "plain"), strip.background = element_blank(), strip.text = element_text(size = 9), plot.tag = element_text(size = 11, face = "bold"), legend.key.size = unit(4, "mm")))
sv <- function(p, f, w, h) ggsave(file.path(FD, f), p, width = w, height = h, dpi = 350, bg = "white")
BL <- "#0072B2"; OR <- "#D55E00"; GR <- "#009E73"; PK <- "#CC79A7"

# ---- Figure 3: volcano plots and A vs B ------------------------------------------
A <- rd("de_modelA"); B <- rd("de_modelB"); cmp <- rd("de_A_vs_B_genes")
vol <- function(r, ti) { r$p <- pmin(-log10(r$pvalue), 30); r$k <- factor(r$direction, c("up in late", "down in late", "ns"), c("Higher in late stage", "Lower in late stage", "Below threshold"))
  top <- r %>% filter(sig, !grepl("^A[CLP][0-9]", symbol)) %>% arrange(padj) %>% head(8)
  ggplot(r %>% arrange(sig), aes(log2FC, p, colour = k, shape = k)) + geom_vline(xintercept = c(-.5, .5), linetype = 2, linewidth = .3, colour = "grey50") + geom_point(size = .5, alpha = .7) +
    geom_text_repel(data = top, aes(label = symbol), size = 2.6, colour = "black", fontface = "italic", max.overlaps = Inf, min.segment.length = 0, segment.size = .25, seed = 4, force = 6, box.padding = .35, show.legend = FALSE) +
    scale_colour_manual(values = c(OR, BL, "grey75"), drop = FALSE) + scale_shape_manual(values = c(17, 15, 16), drop = FALSE) + scale_y_continuous(expand = expansion(c(.02, .08)), breaks = c(0, 10, 20, 30), labels = if (max(r$p) >= 30) c("0", "10", "20", ">=30") else waiver()) +
    labs(x = "log2 fold change (shrunken)", y = "-log10 P", colour = NULL, shape = NULL, title = ti) + guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1))) }
lv <- c("lost after adjustment", "significant in both", "only after adjustment", "not significant"); lb <- c("Lost after adjustment", "Kept", "Only after adjustment", "Not stage-associated")
raw <- inner_join(select(A, ensg, a = log2FC_raw), select(B, ensg, b = log2FC_raw), by = "ensg") %>% inner_join(select(cmp, ensg, category), by = "ensg") %>% mutate(k = factor(category, lv, lb))
n <- table(raw$k); levels(raw$k) <- sprintf("%s (n = %s)", lb, format(as.integer(n), big.mark = ",", trim = TRUE)); cat("points outside +/-4:", sum(abs(raw$a) > 4 | abs(raw$b) > 4), "\n")
pC <- ggplot(raw %>% arrange(k != levels(raw$k)[4]), aes(a, b, colour = k, shape = k)) + geom_hline(yintercept = 0, colour = "grey80", linewidth = .3) + geom_abline(linetype = 2, linewidth = .3, colour = "grey40") + geom_point(size = .6, alpha = .7) +
  coord_cartesian(xlim = c(-4, 4), ylim = c(-4, 4)) + scale_colour_manual(values = setNames(c(OR, GR, BL, "grey80"), levels(raw$k))) + scale_shape_manual(values = setNames(c(16, 17, 15, 16), levels(raw$k))) +
  labs(x = "log2 fold change, model A (minimally adjusted)", y = "log2 fold change,\nmodel B (adjusted)", colour = NULL, shape = NULL, title = "Unshrunken estimates; dashed line, no change") + guides(colour = guide_legend(nrow = 2, override.aes = list(size = 2, alpha = 1))) + theme(legend.position = "bottom")
p3 <- (wrap_elements(full = (vol(A, "Model A: site only") | vol(B, "Model B: + side, CMS, scores")) + plot_layout(guides = "collect") + plot_annotation(tag_levels = "A") & theme(legend.position = "bottom", plot.tag = element_text(size = 11, face = "bold")))) / wrap_elements(full = pC + labs(tag = "C") + theme(plot.tag = element_text(size = 11, face = "bold")))
sv(p3, "fig3_unadjusted_vs_adjusted.png", 7.2, 6.8)

# ---- Figure 4: Hallmark pathways in three cohorts ---------------------------------
g <- bind_rows(rd("gsea_hallmark") %>% transmute(cohort = "TCGA", model = substr(model, 1, 1), pathway, NES, padj), rd("validation_gsea") %>% select(cohort, model, pathway, NES, padj))
nm <- function(x) { x <- tolower(gsub("_", " ", sub("HALLMARK_", "", x))); x <- paste0(toupper(substr(x, 1, 1)), substring(x, 2))
  for (k in list(c("dna", "DNA"), c("E2f", "E2F"), c("G2m", "G2M"), c("Myc", "MYC"), c("Tnfa signaling via nfkb", "TNF-alpha signaling via NF-kB"), c("Il6 jak stat3", "IL6-JAK-STAT3"), c("Il2 stat5", "IL2-STAT5"), c("Kras", "KRAS"), c("Uv ", "UV "), c("Mtorc1", "mTORC1"), c("Pi3k akt mtor", "PI3K-AKT-mTOR"), c("Tgf", "TGF"), c("P53", "p53"), c(" dn$", " (down)"), c(" up$", " (up)"))) x <- sub(k[1], k[2], x); x }
kp <- g %>% filter(cohort == "TCGA") %>% group_by(pathway) %>% filter(any(padj < .05)) %>% pull(pathway) %>% unique(); o <- g %>% filter(cohort == "TCGA", model == "A", pathway %in% kp) %>% arrange(NES)
gd <- g %>% filter(pathway %in% kp) %>% mutate(p = factor(nm(pathway), nm(o$pathway)), cohort = factor(cohort, c("TCGA", GEO_COHORTS)), model = ifelse(model == "A", "Unadj.", "Adj."), model = factor(model, c("Unadj.", "Adj.")), s = padj < .05)
p4 <- ggplot(gd, aes(model, p, fill = NES, size = pmin(-log10(padj), 20), shape = s)) + geom_point(colour = "grey25", stroke = .3) + facet_wrap(~cohort) + scale_shape_manual(values = c(`TRUE` = 21, `FALSE` = 4), labels = c(`TRUE` = "FDR < 0.05", `FALSE` = "Not significant"), breaks = c(TRUE, FALSE)) +
  scale_fill_gradient2(low = BL, mid = "white", high = OR, midpoint = 0, breaks = c(-3, 0, 3)) + scale_size(range = c(1, 4.5), breaks = c(1.3, 5, 10, 20), labels = c("1.3", "5", "10", "20 or more")) + theme(panel.grid.major.y = element_line(colour = "grey92", linewidth = .3)) +
  labs(x = NULL, y = NULL, fill = "NES (positive =\nhigher in late)", size = "-log10 FDR", shape = NULL) + guides(shape = guide_legend(override.aes = list(size = 3, fill = "grey60")))
sv(p4, "fig4_hallmark_gsea.png", 7.2, 7)

# ---- Figure 5: what does the adjustment capture? ----------------------------------
ind <- rd("independent_composition"); jt <- rd("joint_independent")
labs5 <- c(absolute = "ABSOLUTE purity\n(DNA copy number)", lump = "LUMP leukocyte measure\n(DNA methylation)", ihc_purity = "Pathologist purity\n(histology)", path_stroma = "Pathologist stromal %\n(histology)", tsr = "Tumor-stroma ratio\n(deep learning, histology)")
d5 <- bind_rows(lapply(seq_along(labs5), function(i) tibble(m = labs5[[i]], n = ind$n[2 * i - 1], genes = ind$sig_unadj[2 * i - 1], Independent = ind$pct_lost[2 * i - 1], ESTIMATE = ind$pct_lost[2 * i])))
d5 <- bind_rows(d5, tibble(m = "ABSOLUTE + LUMP\ntogether", n = jt$n[3], genes = jt$sig_unadj[3], Independent = jt$pct[3], ESTIMATE = jt$pct[4])); print(as.data.frame(d5))
d5$lab <- factor(sprintf("%s\nn = %d; %d genes", d5$m, d5$n, d5$genes), rev(sprintf("%s\nn = %d; %d genes", d5$m, d5$n, d5$genes)))
l5 <- tidyr::pivot_longer(d5, c(Independent, ESTIMATE), names_to = "k", values_to = "v") %>% mutate(k = factor(k, c("Independent", "ESTIMATE"), c("Measure on the axis", "ESTIMATE scores, same tumors")))
p5a <- ggplot(l5, aes(v, lab)) + geom_line(aes(group = lab), colour = "grey75", linewidth = .4) + geom_point(aes(colour = k, shape = k), size = 2.4) + scale_colour_manual(values = c(BL, OR)) + scale_shape_manual(values = c(16, 17)) + scale_x_continuous(limits = c(-2, 100), breaks = seq(0, 100, 25)) +
  labs(x = "Stage genes lost after adjustment (%)", y = NULL, colour = NULL, shape = NULL) + theme(legend.position = "bottom", legend.direction = "vertical", panel.grid.major.x = element_line(colour = "grey92", linewidth = .3))
nd <- read_csv(file.path(DIR_RESULTS, "null_draws.csv"), show_col_types = FALSE) %>% filter(k == 6, null %in% c("Gaussian noise", "Random genes")); nb <- rd("null_benchmark"); obs <- nb$observed_lost[nb$k == 6][1]
nd$null <- factor(nd$null, c("Gaussian noise", "Random genes"), c("Six random-noise covariates", "Six randomly chosen genes"))
p5b <- ggplot(nd, aes(pct_lost)) + geom_histogram(binwidth = 2.5, boundary = 0, fill = "grey70", colour = "white", linewidth = .2) + geom_vline(xintercept = obs, colour = OR, linewidth = .7) + facet_wrap(~null, ncol = 1, scales = "free_y") +
  geom_text(data = tibble(null = factor("Six random-noise covariates", levels(nd$null)), x = obs - 2, y = Inf), aes(x, y, label = "CMS + scores"), hjust = 1, vjust = 1.6, size = 2.8, colour = "#A84300") + scale_x_continuous(limits = c(0, 100), breaks = seq(0, 100, 25)) + scale_y_continuous(expand = expansion(c(0, .1))) +
  labs(x = "Stage genes lost after adjustment (%)", y = "Draws (of 1,000)")
sc <- rd("single_cell_sets"); ty <- c("Epithelial cells", "Stromal cells", "Myeloids", "T cells", "B cells"); ss <- c("All tested genes", "lost, up in late", "lost, down in late", "Kept after adjustment")
ln <- c("All tested genes", "Lost, higher in late stage", "Lost, lower in late stage", "Kept after adjustment"); sc$set <- trimws(sc$set)
d6 <- sc %>% filter(set %in% ss) %>% mutate(l = sprintf("%s\n(%s genes)", ln[match(set, ss)], format(expressed, big.mark = ",", trim = TRUE))) ; d6$l <- factor(d6$l, rev(d6$l[match(ss, d6$set)]))
l6 <- tidyr::pivot_longer(d6[, c("l", paste("%", ty))], -l, names_to = "ct", values_to = "v") %>% mutate(ct = factor(sub("% ", "", ct), ty, c("Epithelial", "Stromal", "Myeloid", "T cell", "B cell")))
p5c <- ggplot(l6, aes(v, l, fill = ct)) + geom_col(width = .7, colour = "white", linewidth = .2, position = position_stack(reverse = TRUE)) + geom_text(aes(label = ifelse(ct %in% c("Epithelial", "Stromal") & v > 8, sprintf("%.0f%%", v), ""), colour = ct), position = position_stack(vjust = .5, reverse = TRUE), size = 2.8, show.legend = FALSE) +
  scale_fill_manual(values = c(BL, "#E69F00", "#7A7A7A", "#A9A9A9", "#D6D6D6")) + scale_colour_manual(values = c("white", "black", "white", "black", "black")) + scale_x_continuous(expand = expansion(c(0, .02))) + labs(x = "Genes by cell type of highest expression (%)", y = NULL, fill = NULL) + theme(legend.position = "bottom", axis.line.y = element_blank(), axis.ticks.y = element_blank())
p5 <- ((p5a | p5b) + plot_layout(widths = c(1.05, 1))) / p5c + plot_layout(heights = c(1.55, 1)) + plot_annotation(tag_levels = "A"); sv(p5, "fig5_what_is_captured.png", 7.2, 7)

# ---- Figure 6: forest plot, validation-only pooling --------------------------------
mv <- rd("meta_validation_only"); vp <- rd("validation_panel"); n39 <- rd("validation_attenuation")
top <- mv %>% slice_max(abs(pooled_d), n = 30) %>% arrange(pooled_d); sz <- list(TCGA = c(267, 230)); for (x in GEO_COHORTS) { cc <- readRDS(file.path(DIR_DATA, paste0(x, ".rds")))$clin; v <- if (x == "GSE39582") c("cms", "msi", "side") else "cms"; cc <- cc[complete.cases(cc[, v]), ]; sz[[x]] <- c(sum(cc$stage_group == "early"), sum(cc$stage_group == "late")) }; print(sz)
E0 <- bind_rows(rd("panel_genes") %>% transmute(symbol, cohort = "TCGA", t = stat), vp %>% transmute(symbol, cohort, t = t_B)) %>% filter(symbol %in% top$symbol) %>% rowwise() %>% mutate(s = sqrt(1 / sz[[cohort]][1] + 1 / sz[[cohort]][2]), d = t * s, se = sqrt(s^2 + d^2 / (2 * sum(sz[[cohort]])))) %>% ungroup() %>% transmute(symbol, cohort, d, lo = d - 1.96 * se, hi = d + 1.96 * se)
f6 <- bind_rows(E0, top %>% transmute(symbol, cohort = "Pooled validation", d = pooled_d, lo = ci_low, hi = ci_high)) %>% mutate(symbol = factor(symbol, top$symbol), cohort = factor(cohort, c("TCGA", GEO_COHORTS, "Pooled validation"), c("TCGA (discovery)", GEO_COHORTS, "Pooled, two validation cohorts")))
p6 <- ggplot(f6, aes(d, symbol, colour = cohort, shape = cohort)) + geom_vline(xintercept = 0, colour = "grey50", linewidth = .3) + geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(width = .72), size = .22, linewidth = .4) + scale_colour_manual(values = c(BL, "#E69F00", PK, "black")) + scale_shape_manual(values = c(16, 17, 15, 18)) +
  labs(x = "Standardized mean difference, late vs early (adjusted), with 95% CI", y = NULL, colour = NULL, shape = NULL) + theme(axis.text.y = element_text(face = "italic"), legend.position = "bottom", panel.grid.major.y = element_line(colour = "grey94", linewidth = .3)) + guides(colour = guide_legend(nrow = 2))
sv(p6, "fig6_forest_panel.png", 6.2, 8.4)

# ---- Figure 7: Kaplan-Meier ---------------------------------------------------------
cl <- readRDS(file.path(DIR_DATA, "GSE39582.rds"))$clin %>% left_join(rd("panel_scores") %>% select(sample_id, score), by = "sample_id")
km <- lapply(c("II", "III"), function(st) { d <- cl %>% filter(stage4 == st, !is.na(rfs_time), !is.na(rfs_event), !is.na(score)); d$g <- factor(ifelse(d$score > median(d$score), "High score", "Low score"), c("Low score", "High score"))
  f <- survfit(Surv(rfs_time, rfs_event) ~ g, d); S0 <- summary(f, censored = TRUE); z <- tibble(t = S0$time, s = S0$surv, c = S0$n.censor, g = sub("g=", "", S0$strata)); z <- bind_rows(tibble(t = 0, s = 1, c = 0, g = levels(d$g)), z) %>% mutate(g = factor(g, levels(d$g)))
  p <- 1 - pchisq(survdiff(Surv(rfs_time, rfs_event) ~ g, d)$chisq, 1); cat("stage", st, "n", nrow(d), "log-rank", p, "\n"); tt <- seq(0, 150, 25); nr <- summary(f, times = tt, extend = TRUE); r <- tibble(t = nr$time, n = nr$n.risk, g = factor(sub("g=", "", nr$strata), rev(levels(d$g))))
  a <- ggplot(z, aes(t, s, colour = g, linetype = g)) + geom_step(linewidth = .6) + geom_point(data = filter(z, c > 0), shape = 3, size = .8, show.legend = FALSE) + coord_cartesian(xlim = c(0, 150), ylim = c(0, 1)) + scale_x_continuous(breaks = tt) + scale_colour_manual(values = c(BL, OR)) + scale_linetype_manual(values = c(1, 1)) + annotate("text", 3, .08, label = sprintf("Log-rank P = %.2f", p), hjust = 0, size = 2.9) +
    labs(x = "Months", y = "Relapse-free survival", colour = NULL, linetype = NULL, title = paste("Stage", st))
  b <- ggplot(r, aes(t, g, label = n, colour = g)) + geom_text(size = 2.7, show.legend = FALSE) + scale_colour_manual(values = c("Low score" = BL, "High score" = OR)) + coord_cartesian(xlim = c(0, 150), clip = "off") + labs(x = NULL, y = NULL, title = "Number at risk") + theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.x = element_blank(), plot.title = element_text(size = 8))
  a / b + plot_layout(heights = c(5, 1)) })
sv(wrap_plots(km, ncol = 2) + plot_layout(guides = "collect") & theme(legend.position = "bottom"), "fig7_km_rfs.png", 7.2, 3.9)
if (normalizePath(FD) != normalizePath(DIR_FIGS)) file.copy(file.path(DIR_FIGS, "figS1_classifier_roc.png"), file.path(FD, "figS1_classifier_roc.png"), overwrite = TRUE)
