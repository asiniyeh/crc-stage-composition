# =============================================================================
# 06_validation.R  -  test the panel in GSE39582 and GSE17536 (Aim 3, Figure 5)
# Same two models as TCGA, fitted with limma on the array data:
#   A: ~ stage_group                     B: ~ covariates available + stage_group
# GSE39582 has MSI and side; GSE17536 has neither, so its model B adjusts for
# stromal, immune and CMS only (state this in the Methods).
# Output: results/validation_all_genes_<GSE>.csv, results/validation_panel.csv,
#         results/meta_analysis_panel.csv, figures/fig5_forest_panel.pdf
# =============================================================================
source("R/00_config.R")
suppressPackageStartupMessages({
  library(limma)
  library(metafor)
})

panel <- read_csv(file.path(DIR_RESULTS, "panel_genes.csv"), show_col_types = FALSE)
B_tcga <- read_csv(file.path(DIR_RESULTS, "de_modelB.csv"), show_col_types = FALSE)
v_tcga <- readRDS(file.path(DIR_DATA, "tcga_vst.rds"))
n_tcga <- table(v_tcga$clin$stage_group)

fit_limma <- function(expr, clin, covars) {
  vars <- c("stage_group", covars)
  cc <- complete.cases(clin[, vars])
  cl <- clin[cc, ] %>% mutate(stage_group = factor(stage_group, levels = c("early", "late")))
  if ("cms" %in% covars) cl$cms <- droplevels(relevel(factor(cl$cms), ref = "CMS2"))
  if ("stromal" %in% covars) cl$stromal <- as.numeric(scale(cl$stromal))
  if ("immune" %in% covars) cl$immune <- as.numeric(scale(cl$immune))
  f <- reformulate(c(covars, "stage_group"))
  X <- model.matrix(f, data = cl)
  fit <- eBayes(lmFit(expr[, cl$sample_id], X))
  tt <- topTable(fit, coef = "stage_grouplate", number = Inf, sort.by = "none")
  list(tab = tibble(symbol = rownames(tt), logFC = tt$logFC, t = tt$t, p = tt$P.Value, fdr = tt$adj.P.Val),
       n_early = sum(cl$stage_group == "early"), n_late = sum(cl$stage_group == "late"))
}

covars_by_cohort <- list(
  GSE39582 = c("stromal", "immune", "cms", "msi", "side"),
  GSE17536 = c("stromal", "immune", "cms")
)

att_rows <- list(); val <- list(); sizes <- list(TCGA = c(early = n_tcga[["early"]], late = n_tcga[["late"]]))
for (gse in GEO_COHORTS) {
  message("\n== ", gse, " ==")
  g <- readRDS(file.path(DIR_DATA, paste0(gse, ".rds")))
  cc <- complete.cases(g$clin[, c("stage_group", covars_by_cohort[[gse]])])
  fa <- fit_limma(g$expr, g$clin[cc, ], character(0))      # v1.2.0: same tumours as the adjusted model
  fb <- fit_limma(g$expr, g$clin, covars_by_cohort[[gse]])
  sizes[[gse]] <- c(early = fb$n_early, late = fb$n_late)
  all <- full_join(fa$tab %>% rename_with(~ paste0(.x, "_A"), -symbol),
                   fb$tab %>% rename_with(~ paste0(.x, "_B"), -symbol), by = "symbol")
  save_table(all, paste0("validation_all_genes_", gse))
  # does the confounding replicate? share of model-A hits lost in model B
  a_sig <- all$fdr_A < FDR_CUTOFF & abs(all$logFC_A) >= LFC_CUTOFF
  message(sprintf("  %s: %d genes significant unadjusted; %d of them stay significant after adjustment",
                  gse, sum(a_sig, na.rm = TRUE), sum(a_sig & all$fdr_B < FDR_CUTOFF, na.rm = TRUE)))
  # global agreement with TCGA model B
  m <- inner_join(B_tcga %>% filter(!is.na(symbol)) %>% distinct(symbol, .keep_all = TRUE) %>% select(symbol, statB = stat),
                  all %>% select(symbol, t_B), by = "symbol")
  message(sprintf("  Spearman correlation of adjusted statistics with TCGA: %.2f", cor(m$statB, m$t_B, method = "spearman", use = "complete")))
  # v1.2.0: does the ATTENUATION replicate? unadjusted vs adjusted, in this cohort
  A_tcga <- read_csv(file.path(DIR_RESULTS, "de_modelA.csv"), show_col_types = FALSE)
  tg <- all$symbol %in% A_tcga$symbol[A_tcga$sig]; own <- which(a_sig); f05 <- which(all$fdr_A < FDR_CUTOFF)
  sl <- function(i) if (length(i) > 2) unname(coef(lm(all$logFC_B[i] ~ 0 + all$logFC_A[i]))) else NA_real_
  att_rows[[gse]] <- tibble(cohort = gse, n_adj = fb$n_early + fb$n_late, genes_tested = nrow(all),
    sig_unadj_FDR_LFC = length(own), lost_FDR_LFC = sum(!(all$fdr_B[own] < FDR_CUTOFF & abs(all$logFC_B[own]) >= LFC_CUTOFF)),
    sig_unadj_FDR = length(f05), lost_FDR = sum(all$fdr_B[f05] >= FDR_CUTOFF), slope_FDR_genes = sl(f05),
    sig_adj_FDR = sum(all$fdr_B < FDR_CUTOFF),
    tcga_genes_on_array = sum(tg), slope_tcga_genes = sl(which(tg)), median_ratio_tcga_genes = median(all$logFC_B[tg] / all$logFC_A[tg]),
    same_dir_tcga_unadj = 100 * mean(sign(all$logFC_A[tg]) == sign(A_tcga$log2FC[match(all$symbol[tg], A_tcga$symbol)])),
    r_unadj_tcga = cor(all$t_A, A_tcga$stat[match(all$symbol, A_tcga$symbol)], method = "spearman", use = "complete"),
    r_adj_tcga = cor(m$statB, m$t_B, method = "spearman", use = "complete"))
  val[[gse]] <- all %>% mutate(cohort = gse)
}

save_table(bind_rows(att_rows), "validation_attenuation"); print(as.data.frame(t(bind_rows(att_rows))))
# Hallmark GSEA in the validation cohorts, unadjusted and adjusted
suppressPackageStartupMessages({library(fgsea); library(msigdbr)})
hall <- msigdbr(species = "Homo sapiens", category = "H"); pw <- split(hall$gene_symbol, hall$gs_name); set.seed(SEED)
vg <- bind_rows(lapply(GEO_COHORTS, function(x) bind_rows(lapply(c("A", "B"), function(k) {
  d <- val[[x]]; st <- setNames(d[[paste0("t_", k)]], d$symbol); st <- st[!is.na(st)]
  as_tibble(fgsea(pw, st, minSize = GSEA_MIN_SIZE, maxSize = GSEA_MAX_SIZE, eps = 0)) %>% transmute(cohort = x, model = k, pathway, NES, pval, padj, size) }))))
save_table(vg, "validation_gsea")

if (nrow(panel) == 0) {
  message("\nNo panel genes (see results/gate_result.txt): replication and meta-analysis skipped.")
} else {
# ---- panel replication -------------------------------------------------------
pv <- bind_rows(val) %>% filter(symbol %in% panel$symbol) %>%
  select(cohort, symbol, logFC_B, t_B, p_B) %>%
  left_join(panel %>% select(symbol, log2FC_tcga = log2FC), by = "symbol") %>%
  mutate(same_direction = sign(logFC_B) == sign(log2FC_tcga),
         replicated = same_direction & p_B < VALIDATION_P)
rep_tab <- pv %>% group_by(symbol) %>%
  summarise(cohorts_tested = n(), cohorts_replicated = sum(replicated, na.rm = TRUE), .groups = "drop") %>%
  mutate(validation_status = ifelse(cohorts_replicated >= 1, "replicated", "not replicated"))
save_table(pv, "validation_panel")
save_table(rep_tab, "validation_status")

# ---- random-effects meta-analysis on standardised effect sizes ---------------------
# d from a t (or Wald z) statistic: d = t * sqrt(1/n1 + 1/n2)
d_from_t <- function(t, n1, n2) t * sqrt(1 / n1 + 1 / n2)
var_d <- function(d, n1, n2) 1 / n1 + 1 / n2 + d^2 / (2 * (n1 + n2))
eff <- bind_rows(
  panel %>% transmute(symbol, cohort = "TCGA", t = stat),
  pv %>% transmute(symbol, cohort, t = t_B)
) %>% rowwise() %>%
  mutate(n1 = sizes[[cohort]][["early"]], n2 = sizes[[cohort]][["late"]],
         d = d_from_t(t, n1, n2), vi = var_d(d, n1, n2)) %>% ungroup()
meta <- eff %>% group_by(symbol) %>% filter(n() >= 2) %>%
  group_modify(~ {
    m <- rma(yi = .x$d, vi = .x$vi, method = "REML")
    tibble(pooled_d = as.numeric(m$b), ci_low = m$ci.lb, ci_high = m$ci.ub, p = m$pval, I2 = m$I2, k = m$k)
  }) %>% ungroup() %>% mutate(fdr = p.adjust(p, "BH")) %>% arrange(p)
save_table(meta, "meta_analysis_panel")

# v1.2.0: validation cohorts only (TCGA selected the genes, so pooling it inflates the effect)
meta_v <- eff %>% filter(cohort != "TCGA") %>% group_by(symbol) %>% filter(n() == 2) %>% group_modify(~ {
    m <- rma(yi = .x$d, vi = .x$vi, method = "REML"); f <- rma(yi = .x$d, vi = .x$vi, method = "FE")
    tibble(pooled_d = as.numeric(m$b), ci_low = m$ci.lb, ci_high = m$ci.ub, p = m$pval, I2 = m$I2, p_fixed = f$pval) }) %>%
  ungroup() %>% mutate(fdr = p.adjust(p, "BH"), fdr_fixed = p.adjust(p_fixed, "BH"),
    tcga_d = eff$d[eff$cohort == "TCGA"][match(symbol, eff$symbol[eff$cohort == "TCGA"])], same_dir = sign(tcga_d) == sign(pooled_d)) %>% arrange(p)
save_table(meta_v, "meta_validation_only"); print(head(as.data.frame(meta_v), 12))

# ---- Figure 5: forest plot (top 30 genes by pooled effect) ----------------------------
top <- meta_v %>% slice_max(abs(pooled_d), n = 30)
fd <- bind_rows(
  eff %>% filter(symbol %in% top$symbol) %>%
    transmute(symbol, cohort, d, lo = d - 1.96 * sqrt(vi), hi = d + 1.96 * sqrt(vi)),
  top %>% transmute(symbol, cohort = "Pooled validation", d = pooled_d, lo = ci_low, hi = ci_high)
) %>% mutate(symbol = factor(symbol, levels = top$symbol[order(top$pooled_d)]),
             cohort = factor(cohort, levels = c("TCGA", GEO_COHORTS, "Pooled validation")))
p <- ggplot(fd, aes(d, symbol, colour = cohort)) +
  geom_vline(xintercept = 0, colour = "grey50") +
  geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.6), size = 0.25) +
  scale_colour_manual(values = c(TCGA = "#0072B2", GSE39582 = "#E69F00", GSE17536 = "#CC79A7", `Pooled validation` = "black")) +
  labs(x = "Standardized difference, late vs early (adjusted)", y = NULL, colour = NULL,
       title = "Panel genes across three cohorts")
# figure drawn by 14_figures.R
}
message("\n06 done.")
