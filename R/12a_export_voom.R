# 12a_export_voom.R - writes voom values, weights and covariates for the null benchmark (12b_null_benchmark.py)
source("R/00_config.R"); suppressPackageStartupMessages({ library(limma); library(edgeR) })
tcga <- readRDS(file.path(DIR_DATA, "tcga.rds")); g <- tcga$genes
d <- tcga$clin %>% filter(complete.cases(stage_group, site, side, cms, stromal, immune)) %>%
  mutate(stage_group = factor(stage_group, levels = c("early", "late")), cms = relevel(factor(cms), ref = "CMS2"), stromal_z = as.numeric(scale(stromal)), immune_z = as.numeric(scale(immune)))
cn <- tcga$counts[g$gene_type %in% c("protein_coding", "lncRNA"), d$sample_id]; cn <- cn[rowSums(cn >= MIN_COUNT) >= ceiling(MIN_SAMPLE_FRAC * ncol(cn)), ]
X <- model.matrix(~ stage_group + site + side + cms + stromal_z + immune_z, d); v <- voom(calcNormFactors(DGEList(cn)), X)
o <- file.path(DIR_DATA, "null"); dir.create(o, showWarnings = FALSE)
writeBin(as.vector(t(v$E)), file.path(o, "E.f8")); writeBin(as.vector(t(v$weights)), file.path(o, "W.f8")); write.csv(X, file.path(o, "X.csv"), row.names = FALSE)
f <- eBayes(lmFit(v, X[, 1:4])); fb <- eBayes(lmFit(v, X))
lc <- rowMeans(v$E)
sym <- g$gene_name[match(rownames(cn), g$ensg)]; est <- c(tidyestimate::gene_sets$stromal_signature, tidyestimate::gene_sets$immune_signature, CMScaller::templates.CMS$symbol)
r1 <- cor(t(v$E), d$stromal, method = "spearman")[, 1]; r2 <- cor(t(v$E), d$immune, method = "spearman")[, 1]
write.csv(data.frame(ensg = rownames(cn), symbol = sym, mean = lc, sd = apply(v$E, 1, sd), signature = sym %in% est, rho_s = r1, rho_i = r2,
  b_ref = f$coefficients[, 2], t_ref = f$t[, 2], b_full = fb$coefficients[, 2], t_full = fb$t[, 2]), file.path(o, "genes.csv"), row.names = FALSE)
