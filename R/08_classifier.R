# =============================================================================
# 08_classifier.R  -  secondary: can expression separate stage I-II from III-IV? (TRIPOD+AI)
# v1.2.0: one script holds everything. Genes are limited to those measured on all three platforms.
#  (a) headline: gene selection repeated inside every outer training fold
#  (b) optimistic comparison: genes pre-selected on all TCGA tumours
#  (c) one frozen model, used for both external AUC and external calibration
# =============================================================================
source("R/00_config.R")
suppressPackageStartupMessages({ library(glmnet); library(pROC); library(limma); library(edgeR) })
B <- read_csv(file.path(DIR_RESULTS, "de_modelB.csv"), show_col_types = FALSE)
tc <- readRDS(file.path(DIR_DATA, "tcga_vst.rds")); tcga <- readRDS(file.path(DIR_DATA, "tcga.rds"))
geo <- lapply(setNames(GEO_COHORTS, GEO_COHORTS), function(g) readRDS(file.path(DIR_DATA, paste0(g, ".rds"))))
shared <- Reduce(intersect, c(list(rownames(tc$vst)), lapply(geo, function(x) rownames(x$expr))))
feat <- B %>% filter(sig, !is.na(symbol)) %>% pull(symbol) %>% unique() %>% intersect(shared)
cat("features shared by all platforms:", length(feat), "\n")
cl <- tc$clin; y <- as.integer(cl$stage_group == "late")
zs <- function(M) { Z <- scale(t(M)); Z[is.na(Z)] <- 0; Z }
cnt <- tcga$counts[B$ensg, cl$sample_id]; sym <- B$symbol
sel <- function(tr) { d <- cl[tr, ]; X <- model.matrix(~ site + side + cms + stromal_z + immune_z + stage_group, d); X <- X[, colSums(abs(X)) > 0]
  fit <- eBayes(lmFit(voom(calcNormFactors(DGEList(cnt[, tr])), X), X)); tt <- topTable(fit, coef = "stage_grouplate", number = Inf, sort.by = "none")
  intersect(unique(sym[tt$adj.P.Val < FDR_CUTOFF & abs(tt$logFC) >= LFC_CUTOFF]), shared) }
set.seed(SEED); folds <- sample(rep(seq_len(CV_FOLDS), length.out = length(y)))
pre <- nest <- numeric(length(y)); nf <- integer(CV_FOLDS)
for (k in seq_len(CV_FOLDS)) { tr <- folds != k
  for (w in c("pre", "nest")) { f <- if (w == "pre") feat else sel(which(tr)); if (w == "nest") nf[k] <- length(f)
    # scale the test fold with the training fold's mean and SD
    mu <- rowMeans(tc$vst[f, tr]); s <- apply(tc$vst[f, tr], 1, sd); X <- t((tc$vst[f, ] - mu) / s)
    m <- cv.glmnet(X[tr, ], y[tr], family = "binomial", alpha = 1, nfolds = CV_FOLDS, type.measure = "auc")
    p <- as.numeric(predict(m, X[!tr, ], s = "lambda.1se", type = "response")); if (w == "pre") pre[!tr] <- p else nest[!tr] <- p } }
final <- cv.glmnet(zs(tc$vst[feat, cl$sample_id]), y, family = "binomial", alpha = 1, nfolds = CV_FOLDS, type.measure = "auc")
cf <- as.matrix(coef(final, s = "lambda.1se")); g <- tibble(symbol = rownames(cf), coefficient = cf[, 1]) %>%
  filter(coefficient != 0, symbol != "(Intercept)") %>% arrange(desc(abs(coefficient))); save_table(g, "classifier_genes")
save_table(tibble(term = c("(Intercept)", "lambda.1se"), value = c(cf["(Intercept)", 1], final$lambda.1se)), "classifier_intercept")
calib <- function(yy, p) { lp <- qlogis(pmin(pmax(p, 1e-6), 1 - 1e-6)); f <- glm(yy ~ lp, family = binomial)
  c(slope = coef(f)[[2]], intercept = coef(glm(yy ~ offset(lp), family = binomial))[[1]]) }
row <- function(lab, yy, p) { r <- roc(yy, p, quiet = TRUE, direction = "<"); ci <- ci.auc(r); cb <- calib(yy, p)
  list(roc = r, tab = tibble(cohort = lab, n = length(yy), auc = as.numeric(auc(r)), ci_low = ci[1], ci_high = ci[3], calib_slope = cb[["slope"]], calib_in_large = cb[["intercept"]])) }
R <- list(`TCGA, nested CV` = row("TCGA, nested CV (selection inside folds)", y, nest), pre = row("TCGA, genes pre-selected (optimistic)", y, pre))
for (x in GEO_COHORTS) { c2 <- geo[[x]]$clin
  R[[x]] <- row(paste(x, "(frozen model)"), as.integer(c2$stage_group == "late"),
                as.numeric(predict(final, zs(geo[[x]]$expr[feat, c2$sample_id]), s = "lambda.1se", type = "response"))) }
perf <- bind_rows(lapply(R, `[[`, "tab")) %>% mutate(genes_in_final = nrow(g), candidate_genes = length(feat), genes_per_fold = paste(nf, collapse = "/"))
save_table(perf, "classifier_performance"); print(as.data.frame(perf))
p <- ggroc(lapply(R[c("TCGA, nested CV", GEO_COHORTS)], `[[`, "roc"), legacy.axes = TRUE) + geom_abline(linetype = 2, colour = "grey60") +
  scale_colour_manual(values = c("TCGA, nested CV" = "#0072B2", GSE39582 = "#E69F00", GSE17536 = "#CC79A7")) +
  labs(colour = NULL, x = "1 - specificity", y = "Sensitivity") + coord_equal() + theme(legend.position = "bottom")
save_fig(p, "figS1_classifier_roc", width = 5.5, height = 6)
