# =============================================================================
# 10b_joint_independent.R - stroma and leukocytes shift in opposite directions with stage, so total purity can miss the change.
# Joint model: ABSOLUTE purity (DNA copy number) + LUMP (DNA methylation, leukocyte content). Neither uses expression.
# Also: single genes as a stroma/immune contrast, and the panel of simple follow-up checks.
# =============================================================================
source("R/00_config.R"); suppressPackageStartupMessages({ library(limma); library(edgeR) })
tcga <- readRDS(file.path(DIR_DATA, "tcga.rds")); g <- tcga$genes; z <- function(x) as.numeric(scale(x))
clin <- left_join(tcga$clin, tcga$purity_published, by = "sample_id") %>% filter(complete.cases(stage_group, site, side, cms, stromal, immune)) %>%
  mutate(stage_group = factor(stage_group, levels = c("early", "late")))
fitv <- function(d, terms) { cn <- tcga$counts[g$gene_type %in% c("protein_coding", "lncRNA"), d$sample_id]; cn <- cn[rowSums(cn >= MIN_COUNT) >= ceiling(MIN_SAMPLE_FRAC * ncol(cn)), ]
  X <- model.matrix(reformulate(terms), d); f <- eBayes(lmFit(voom(calcNormFactors(DGEList(cn)), X), X)); tt <- topTable(f, coef = "stage_grouplate", number = Inf, sort.by = "none"); tt$ensg <- rownames(tt); tt }
sig <- function(t) t$adj.P.Val < FDR_CUTOFF & abs(t$logFC) >= LFC_CUTOFF
d <- filter(clin, !is.na(absolute), !is.na(lump)) %>% mutate(a = z(absolute), l = z(lump), s = z(stromal), i = z(immune)); R0 <- c("site", "side", "stage_group"); A <- fitv(d, R0); sA <- sig(A)
row <- function(lab, tr) { B <- fitv(d, c("site", "side", tr, "stage_group")); sB <- sig(B)
  tibble(model = lab, n = nrow(d), sig_unadj = sum(sA), lost = sum(sA & !sB), pct = 100 * mean(!sB[sA]), lost_fdr = sum(sA & B$adj.P.Val >= FDR_CUTOFF), new = sum(!sA & sB), slope = coef(lm(B$logFC[sA] ~ 0 + A$logFC[sA]))[[1]]) }
o <- bind_rows(row("ABSOLUTE", "a"), row("LUMP", "l"), row("ABSOLUTE + LUMP", c("a", "l")), row("Stromal + immune scores", c("s", "i")), row("All four", c("a", "l", "s", "i"))); save_table(o, "joint_independent"); print(as.data.frame(o))
cf <- function(y, x) { d$y <- z(d[[y]]); m <- summary(lm(reformulate(c(x, "stage_group"), "y"), d))$coefficients["stage_grouplate", ]; tibble(outcome = y, given = paste(x, collapse = "+"), effect_SD = m[1], p = m[4]) }
o2 <- bind_rows(cf("a", "site"), cf("a", c("site", "l")), cf("l", "site"), cf("l", c("site", "a"))); o2$r_abs_lump <- cor(d$a, d$l); o2$R2_stromal_by_both <- summary(lm(s ~ a + l, d))$r.squared; o2$R2_immune_by_both <- summary(lm(i ~ a + l, d))$r.squared
o2$R2_balance_by_both <- summary(lm(I(s - i) ~ a + l, d))$r.squared; save_table(o2, "joint_stage_effects"); print(as.data.frame(o2))
