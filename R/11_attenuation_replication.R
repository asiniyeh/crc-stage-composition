# =============================================================================
# 11_attenuation_replication.R
# v1.2.0: attenuation uses UNSHRUNKEN fold changes (v1.1.0 mixed shrunken fold changes with unshrunken standard errors).
# =============================================================================
source("R/00_config.R"); suppressPackageStartupMessages({ library(limma) }); set.seed(SEED)
rd <- function(f) read_csv(file.path(DIR_RESULTS, paste0(f, ".csv")), show_col_types = FALSE)
A <- rd("de_modelA"); B <- rd("de_modelB"); m <- inner_join(A, B, by = "ensg", suffix = c("A", "B")) %>% filter(sigA)
att <- function(d, lab) { r <- d$log2FC_rawB / d$log2FC_rawA; rs <- d$log2FCB / d$log2FCA
  tibble(set = lab, n = nrow(d), median_ratio_raw = median(r), q25 = quantile(r, .25), q75 = quantile(r, .75), slope_raw = coef(lm(log2FC_rawB ~ 0 + log2FC_rawA, d))[[1]],
    median_ratio_shrunken = median(rs), slope_shrunken = coef(lm(log2FCB ~ 0 + log2FCA, d))[[1]],
    pct_A_outside_B_CI = 100 * mean(abs(d$log2FC_rawA - d$log2FC_rawB) > 1.96 * d$lfcSEB), median_SE_ratio = median(d$lfcSEB / d$lfcSEA)) }
r1 <- bind_rows(att(m, "all"), att(filter(m, !sigB), "lost"), att(filter(m, sigB), "kept")); save_table(r1, "rev_R1_attenuation"); print(as.data.frame(r1))
tc <- readRDS(file.path(DIR_DATA, "tcga_vst.rds"))$clin; X <- model.matrix(~ site + side + cms + stromal_z + immune_z, tc)[, -1]; y <- as.numeric(tc$stage_group == "late")
R2 <- summary(lm(y ~ X))$r.squared; save_table(tibble(R2_stage = R2, VIF_stage = 1 / (1 - R2), R2_stromal_on_cms = summary(lm(stromal ~ cms, tc))$r.squared), "rev_R2_collinearity")
# replication of the panel, with permutation nulls for counts and for agreement in direction
panel <- rd("panel_genes"); geo <- lapply(setNames(GEO_COHORTS, GEO_COHORTS), function(x) readRDS(file.path(DIR_DATA, paste0(x, ".rds")))); pdir <- setNames(sign(panel$log2FC), panel$symbol)
fl <- function(x, covs, perm = FALSE) { cl <- geo[[x]]$clin; cl <- cl[complete.cases(cl[, c("stage_group", covs)]), ]; cl$stage_group <- factor(cl$stage_group, levels = c("early", "late"))
  if (perm) cl$stage_group <- sample(cl$stage_group); cl$cms <- droplevels(relevel(factor(cl$cms), ref = "CMS2"))
  f <- eBayes(lmFit(geo[[x]]$expr[, cl$sample_id], model.matrix(reformulate(c(covs, "stage_group")), cl))); i <- rownames(f) %in% names(pdir)
  data.frame(symbol = rownames(f)[i], t = f$t[i, "stage_grouplate"], p = f$p.value[i, "stage_grouplate"]) }
cnt <- function(r) { L <- lapply(r, function(d) setNames(sign(d$t) == pdir[d$symbol] & d$p < VALIDATION_P, d$symbol)); dr <- sapply(r, function(d) mean(sign(d$t) == pdir[d$symbol]))
  g <- intersect(names(L[[1]]), names(L[[2]])); c(tested = length(g), any = sum(L[[1]][g] | L[[2]][g]), both = sum(L[[1]][g] & L[[2]][g]), dir39 = 100 * dr[[1]], dir17 = 100 * dr[[2]]) }
covs <- list(main = list(GSE39582 = c("stromal", "immune", "cms", "msi", "side"), GSE17536 = c("stromal", "immune", "cms")), matched = list(GSE39582 = c("stromal", "immune", "cms"), GSE17536 = c("stromal", "immune", "cms")))
NP <- if (nzchar(Sys.getenv("CRC_QUICK"))) 20 else 1000; res <- list()
for (w in names(covs)) { o <- cnt(lapply(GEO_COHORTS, function(x) fl(x, covs[[w]][[x]]))); RNGkind("L'Ecuyer-CMRG"); set.seed(SEED)
  P <- do.call(rbind, parallel::mclapply(seq_len(NP), function(i) cnt(lapply(GEO_COHORTS, function(x) fl(x, covs[[w]][[x]], TRUE))), mc.cores = 2))
  pv <- function(k) (sum(P[, k] >= o[[k]]) + 1) / (NP + 1); pv2 <- function(k) (sum(abs(P[, k] - 50) >= abs(o[[k]] - 50)) + 1) / (NP + 1)
  res[[w]] <- tibble(covariates = w, tested = o[["tested"]], replicated_any = o[["any"]], replicated_both = o[["both"]], null_median = median(P[, "any"]), null_95 = quantile(P[, "any"], .95), p_any = pv("any"),
    dir_GSE39582 = o[["dir39"]], p_dir_GSE39582 = pv2("dir39"), dir_GSE17536 = o[["dir17"]], p_dir_GSE17536 = pv2("dir17"), dir_null_sd39 = sd(P[, "dir39"]), dir_null_sd17 = sd(P[, "dir17"])) ; print(as.data.frame(res[[w]])) }
save_table(bind_rows(res), "rev_R6_replication")
ex <- readRDS(file.path(DIR_DATA, "tcga.rds"))$clin %>% mutate(inc = sample_id %in% tc$sample_id)
save_table(tibble(excluded = sum(!ex$inc), missing_side = sum(is.na(ex$side[!ex$inc])), p_stage = chisq.test(table(ex$inc, ex$stage4))$p.value, p_cms = chisq.test(table(ex$inc, ex$cms))$p.value), "rev_R8_excluded_tests")
