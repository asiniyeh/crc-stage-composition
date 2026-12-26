# =============================================================================
# 10_sensitivity.R  -  robustness, decomposition and expression-independent composition measures (limma-voom)
# v1.2.0: (1) EMT FDR now corrects over all 50 Hallmark sets; (2) A3 is labelled as keeping CMS, and models with
# expression-independent measures and NO CMS are added; (3) each score alone; (4) signature genes removed;
# (5) MSI from the PanCancer Atlas MANTIS score, known for most tumours.
# =============================================================================
source("R/00_config.R")
suppressPackageStartupMessages({ library(limma); library(edgeR); library(fgsea); library(msigdbr) })
tcga <- readRDS(file.path(DIR_DATA, "tcga.rds")); clin <- left_join(tcga$clin, tcga$purity_published, by = "sample_id")
g <- tcga$genes; kt <- g$gene_type %in% c("protein_coding", "lncRNA")
hall <- msigdbr(species = "Homo sapiens", category = "H"); pw <- split(hall$gene_symbol, hall$gs_name); EMT <- "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"
fitv <- function(d, terms, coef = "stage_grouplate") { cn <- tcga$counts[kt, d$sample_id]
  cn <- cn[rowSums(cn >= MIN_COUNT) >= ceiling(MIN_SAMPLE_FRAC * ncol(cn)), ]; X <- model.matrix(reformulate(terms), d)
  tt <- topTable(eBayes(lmFit(voom(calcNormFactors(DGEList(cn)), X), X)), coef = coef, number = Inf, sort.by = "none")
  tibble(ensg = rownames(tt), symbol = g$gene_name[match(rownames(tt), g$ensg)], logFC = tt$logFC, t = tt$t, fdr = tt$adj.P.Val) }
emt <- function(r) { set.seed(SEED); r <- r %>% filter(!is.na(symbol)) %>% group_by(symbol) %>% slice_max(abs(t), n = 1, with_ties = FALSE)
  f <- fgsea(pw, setNames(r$t, r$symbol), minSize = GSEA_MIN_SIZE, maxSize = GSEA_MAX_SIZE, eps = 0); f <- f[f$pathway == EMT, ]; c(f$NES, f$padj) }
cmp <- function(lab, d, a, b, coef = "stage_grouplate", lfc = LFC_CUTOFF, A = fitv(d, a, coef)) { B <- fitv(d, b, coef)
  sA <- A$fdr < FDR_CUTOFF & abs(A$logFC) >= lfc; sB <- B$fdr < FDR_CUTOFF & abs(B$logFC) >= lfc; ea <- emt(A); eb <- emt(B)
  inr <- A$ensg %in% REF
  o <- tibble(analysis = lab, n = nrow(d), n_early = sum(d$stage_group == "early"), n_late = sum(d$stage_group == "late"),
    unadjusted = paste(setdiff(a, c("stage_group", "stage_num")), collapse = "+"), adjusted = paste(setdiff(b, c("stage_group", "stage_num")), collapse = "+"),
    sig_unadj = sum(sA), lost = sum(sA & !sB), pct_lost = 100 * mean(!sB[sA]), lost_fdr_fails = sum(sA & B$fdr >= FDR_CUTOFF), new = sum(!sA & sB),
    slope = if (sum(sA) > 2) coef(lm(B$logFC[sA] ~ 0 + A$logFC[sA]))[[1]] else NA, slope_ref_genes = if (length(REF)) coef(lm(B$logFC[inr] ~ 0 + A$logFC[inr]))[[1]] else NA,
    EMT_NES_un = ea[1], EMT_FDR_un = ea[2], EMT_NES_adj = eb[1], EMT_FDR_adj = eb[2]); print(as.data.frame(o)); o }
z <- function(x) as.numeric(scale(x))
base <- clin %>% filter(complete.cases(stage_group, site, side, cms, stromal, immune)) %>%
  mutate(stage_group = factor(stage_group, levels = c("early", "late")), cms = relevel(factor(cms), ref = "CMS2"), stromal_z = z(stromal), immune_z = z(immune))
S <- "stage_group"; REF <- character(0)
A0 <- fitv(base, c("site", S)); A1 <- fitv(base, c("site", "side", S)); REF <- A1$ensg[A1$fdr < FDR_CUTOFF & abs(A1$logFC) >= LFC_CUTOFF]
save_table(A1, "voom_site_side"); cat("reference genes (site + side):", length(REF), "\n")
full <- c("site", "side", "cms", "stromal_z", "immune_z", S); out <- list()
out$A1 <- cmp("A1 Main model, limma-voom", base, c("site", S), full, A = A0)
co <- filter(base, site == "colon"); out$A2 <- cmp("A2 Colon only", co, S, setdiff(full, "site"))
ab <- filter(base, !is.na(absolute)) %>% mutate(abs_z = z(absolute))
out$A3 <- cmp("A3 ABSOLUTE purity + CMS (no ESTIMATE)", ab, c("site", S), c("site", "side", "cms", "abs_z", S))
ms <- filter(base, !is.na(msi_mantis)) %>% mutate(msi = factor(msi_mantis, levels = c("MSS", "MSI-H")))
out$A4 <- cmp("A4 MSI known, MSI added", ms, c("site", S), c("site", "side", "msi", full[3:6]))
tr <- mutate(base, stage_num = match(stage4, c("I", "II", "III", "IV")))
out$A5 <- cmp("A5 Stage as ordinal trend", tr, c("site", "stage_num"), c(full[1:5], "stage_num"), "stage_num", LFC_CUTOFF / 2)
save_table(bind_rows(out), "sensitivity_summary")
# decomposition: reference is site + side, same 497 tumours
R0 <- c("site", "side", S); dec <- list()
for (k in list(c("Stromal score alone", "stromal_z"), c("Immune score alone", "immune_z"), c("Stromal + immune scores", "stromal_z", "immune_z"),
               c("CMS alone", "cms"), c("CMS + both scores", "cms", "stromal_z", "immune_z")))
  dec[[k[1]]] <- cmp(k[1], base, R0, c("site", "side", k[-1], S), A = A1)
dec$side <- cmp("Side alone (vs site only)", base, c("site", S), R0, A = A0)
save_table(bind_rows(dec), "decomposition")
# expression-independent composition measures, no CMS, no expression score
ind <- list(); vars <- c(absolute = "ABSOLUTE purity (DNA copy number)", lump = "LUMP leukocyte purity (DNA methylation)", ihc_purity = "Pathologist purity (H&E, IHC column)", path_stroma = "Pathologist stromal %", tsr = "Tumour-stroma ratio (deep learning, H&E)")
stg <- list()
for (v in names(vars)) { d <- base[!is.na(base[[v]]), ]; d$q <- z(d[[v]]); a <- fitv(d, R0)
  ind[[v]] <- cmp(paste(vars[[v]], "alone"), d, R0, c("site", "side", "q", S), A = a)
  ind[[paste0(v, "_s")]] <- cmp(paste("ESTIMATE scores, same tumours as", v), d, R0, c("site", "side", "stromal_z", "immune_z", S), A = a)
  al <- clin[!is.na(clin[[v]]) & !is.na(clin$stage4), ]; ct <- cor.test(al[[v]], match(al$stage4, c("I", "II", "III", "IV")), method = "spearman", exact = FALSE)
  c2 <- cor(d[[v]], d$stromal, method = "spearman"); c3 <- cor(d[[v]], d$immune, method = "spearman")
  stg[[v]] <- tibble(measure = vars[[v]], n = nrow(al), rho_stage = ct$estimate, p_stage = ct$p.value, median_early = median(al[[v]][al$stage_group == "early"]),
    median_late = median(al[[v]][al$stage_group == "late"]), rho_stromal_score = c2, rho_immune_score = c3, cms4_minus_rest = median(d[[v]][d$cms == "CMS4"]) - median(d[[v]][d$cms != "CMS4"])) }
save_table(bind_rows(ind), "independent_composition"); save_table(bind_rows(stg), "independent_vs_stage"); print(as.data.frame(bind_rows(stg)))
# why do scores that barely track stage remove stage genes? stage effect on each score given the other
sc <- function(co) bind_rows(lapply(c("stromal", "immune"), function(v) { o <- setdiff(c("stromal", "immune"), v); d <- co; d$y <- z(d[[v]]); d$x <- z(d[[o]])
  u <- summary(lm(y ~ stage_group, d))$coefficients["stage_grouplate", ]; a <- summary(lm(y ~ x + stage_group, d))$coefficients["stage_grouplate", ]
  tibble(score = v, stage_effect_SD = u[1], p = u[4], stage_effect_given_other = a[1], p_given_other = a[4], r_scores = cor(d$stromal, d$immune)) }))
sup <- bind_rows(TCGA = sc(base), .id = "cohort")
for (x in GEO_COHORTS) { cc <- readRDS(file.path(DIR_DATA, paste0(x, ".rds")))$clin; cc$stage_group <- factor(cc$stage_group, levels = c("early", "late")); sup <- bind_rows(sup, bind_rows(setNames(list(sc(cc)), x), .id = "cohort")) }
save_table(sup, "score_suppression"); print(as.data.frame(sup))
# signature genes removed from the tested set
sig_genes <- unique(c(tidyestimate::gene_sets$stromal_signature, tidyestimate::gene_sets$immune_signature, CMScaller::templates.CMS$symbol))
D <- lapply(c(A = "de_modelA", B = "de_modelB"), function(f) read_csv(file.path(DIR_RESULTS, paste0(f, ".csv")), show_col_types = FALSE))
k <- !D$A$symbol %in% sig_genes; s <- D$A$sig
save_table(tibble(set = c("all", "ESTIMATE and CMScaller template genes removed"), sig_A = c(sum(s), sum(s & k)), lost = c(sum(s & !D$B$sig), sum(s & k & !D$B$sig))) %>% mutate(pct = 100 * lost / sig_A), "loss_without_signature_genes")
