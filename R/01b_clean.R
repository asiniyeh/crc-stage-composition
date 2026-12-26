# =============================================================================
# 01b_clean.R  -  build one clean table per cohort from the files fetched by 01a_download.py
# Output: data/tcga.rds, data/GSE39582.rds, data/GSE17536.rds, results/table1_characteristics.csv,
#         results/flow_counts.csv
# Changes in v1.2.0: MSI from the PanCancer Atlas MANTIS score (kept beside the 2012 calls),
# history of neoadjuvant treatment, expression-independent composition measures
# (ABSOLUTE purity, slide tumour-stroma ratio, pathologist stromal %), reverse Kaplan-Meier follow-up.
# =============================================================================
source("R/00_config.R")
suppressPackageStartupMessages({ library(GEOquery); library(Biobase); library(survival) })
RAW <- Sys.getenv("CRC_RAW", DIR_RAW)
flow <- list()
log_flow <- function(cohort, step, n) { flow[[length(flow) + 1]] <<- tibble(cohort = cohort, step = step, n = n)
  cat(sprintf("  [%s] %-45s n = %d\n", cohort, step, n)) }
first_or_na <- function(x) if (length(x) == 0 || is.null(x)) NA else x[[1]]

# ---- TCGA ---------------------------------------------------------------------
files <- read.csv(file.path(RAW, "manifest.csv")); genes <- read.csv(file.path(RAW, "genes.csv"))
genes$ensg <- sub("\\..*$", "", genes$gene_id); ng <- nrow(genes); nf <- nrow(files)
rd <- function(f, what, size) matrix(readBin(file.path(RAW, f), what, n = ng * nf, size = size), ng, nf,
                                     dimnames = list(genes$ensg, files$aliquot))
counts <- rd("counts.i32", "integer", 4); tpm <- rd("tpm.f32", "numeric", 4)
cl <- read.csv(file.path(RAW, "tcga_clinical.csv"), na.strings = c("", "NA"))
patient <- files$patient; cd <- cl[match(patient, cl$submitter_id), ]
e <- new.env(); st <- TCGAbiolinks::TCGAquery_subtype("coad")
msi_2012 <- as.character(st$MSI_status[match(patient, substr(st$patient, 1, 12))])
cb <- read.csv(file.path(RAW, "cbio.csv")); cbm <- cb[match(patient, cb$patientId), ]
side_map <- function(site) { s <- tolower(site)
  ifelse(grepl("cecum|ascending|hepatic|transverse", s), "right",
  ifelse(grepl("splenic|descending|sigmoid|rect", s), "left", NA)) }
clin_all <- tibble(sample_id = files$aliquot, patient = patient, sample_code = substr(files$aliquot, 14, 15),
  project = files$project, stage4 = parse_stage(cd$ajcc_pathologic_stage), age = as.numeric(cd$age_at_index),
  sex = tolower(cd$gender), organ = cd$tissue_or_organ_of_origin, side = side_map(cd$tissue_or_organ_of_origin),
  site = ifelse(grepl("rect", tolower(cd$tissue_or_organ_of_origin)) | files$project == "TCGA-READ", "rectum", "colon"),
  msi = case_when(msi_2012 == "MSI-H" ~ "MSI-H", msi_2012 %in% c("MSS", "MSI-L") ~ "MSS", TRUE ~ NA_character_),
  msi_mantis = ifelse(is.na(cbm$MSI_SCORE_MANTIS), NA, ifelse(cbm$MSI_SCORE_MANTIS > 0.4, "MSI-H", "MSS")),
  neoadjuvant = cbm$HISTORY_NEOADJUVANT_TRTYN,
  os_time = as.numeric(ifelse(is.na(cd$days_to_death), cd$days_to_last_follow_up, cd$days_to_death)) / 30.44,
  os_event = as.numeric(tolower(cd$vital_status) == "dead"))
log_flow("TCGA", "All RNA-seq samples downloaded", nrow(clin_all))
is_normal <- clin_all$sample_code == "11"
normal <- list(counts = counts[, is_normal, drop = FALSE], clin = clin_all[is_normal, ])
tum_idx <- which(clin_all$sample_code == "01"); log_flow("TCGA", "Primary tumour samples", length(tum_idx))
tum_idx <- tum_idx[order(clin_all$sample_id[tum_idx])]; tum_idx <- tum_idx[!duplicated(clin_all$patient[tum_idx])]
keep <- seq_len(nrow(clin_all)) %in% tum_idx; log_flow("TCGA", "One sample per patient", sum(keep))
keep <- keep & !is.na(clin_all$stage4); log_flow("TCGA", "Stage I-IV recorded", sum(keep))
clin <- clin_all[keep, ] %>% mutate(cohort = "TCGA", stage_group = stage_group(stage4))
# expression-independent composition measures
data("Tumor.purity", package = "TCGAbiolinks", envir = e); tp <- e$Tumor.purity
num <- function(x) suppressWarnings(as.numeric(sub(",", ".", x)))
i <- match(substr(clin$sample_id, 1, 16), substr(tp$Sample.ID, 1, 16))
tsr <- read.csv(file.path(RAW, "tsr.csv")) %>% group_by(patient_id) %>% summarise(tsr = mean(tsr_wsi))
sl <- read.csv(file.path(RAW, "slides.csv")) %>% filter(!is.na(percent_stromal_cells)) %>%
  mutate(s15 = substr(sample, 1, 15)) %>% group_by(s15) %>% summarise(ps = mean(percent_stromal_cells))
purity_published <- tibble(sample_id = clin$sample_id, absolute = num(tp$ABSOLUTE[i]), ihc_purity = num(tp$IHC[i]),
  lump = num(tp$LUMP[i]), tsr = tsr$tsr[match(clin$patient, tsr$patient_id)],
  path_stroma = sl$ps[match(substr(clin$sample_id, 1, 15), sl$s15)])
print(colSums(!is.na(purity_published)))
saveRDS(list(counts = counts[, keep], tpm = tpm[, keep], genes = genes, clin = clin, normal = normal,
             purity_published = purity_published), file.path(DIR_DATA, "tcga.rds"))
rm(counts, tpm); invisible(gc())

# ---- GEO ------------------------------------------------------------------------
gl <- readLines(gzfile(file.path(RAW, "GPL570.annot.gz")), n = 200)
gpl <- read.delim(gzfile(file.path(RAW, "GPL570.annot.gz")), skip = grep("^ID\t", gl)[1] - 1, quote = "",
                  comment.char = "", stringsAsFactors = FALSE, check.names = FALSE)
gpl <- gpl[!grepl("^!", gpl$ID), ]; p2s <- setNames(gpl[["Gene symbol"]], gpl$ID)
load_geo <- function(gse) { eset <- getGEO(filename = file.path(RAW, paste0(gse, "_series_matrix.txt.gz")), getGPL = FALSE)
  ex <- exprs(eset); if (max(ex, na.rm = TRUE) > 50) ex <- log2(ex + 1)
  list(expr = collapse_by_symbol(ex, unname(p2s[rownames(ex)])), pd = pData(eset)) }
nn <- function(x) suppressWarnings(as.numeric(x))
g <- load_geo("GSE39582"); pd <- g$pd; log_flow("GSE39582", "All samples", nrow(pd))
tum <- !grepl("non tumoral", tolower(pd[[find_col(pd, "^source_name_ch1$")]]))
loc <- tolower(pd[[find_col(pd, "tumor\\.location:ch1")]]); mmr <- tolower(pd[[find_col(pd, "mmr\\.status:ch1")]])
clin <- tibble(sample_id = rownames(pd), cohort = "GSE39582", stage4 = parse_stage(pd[[find_col(pd, "tnm\\.stage:ch1")]]),
  age = nn(pd[[find_col(pd, "age\\.at\\.diagnosis")]]), sex = tolower(pd[[find_col(pd, "^sex:ch1")]]),
  side = ifelse(loc == "proximal", "right", ifelse(loc == "distal", "left", NA)), site = "colon",
  msi = ifelse(grepl("dmmr", mmr), "MSI-H", ifelse(grepl("pmmr", mmr), "MSS", NA)),
  chemo = dplyr::recode(tolower(pd[[find_col(pd, "chemotherapy\\.adjuvant:ch1")]]), y = "yes", n = "no", .default = NA_character_),
  os_time = nn(pd[[find_col(pd, "os\\.delay")]]), os_event = to_event(pd[[find_col(pd, "os\\.event")]]),
  rfs_time = nn(pd[[find_col(pd, "rfs\\.delay")]]), rfs_event = to_event(pd[[find_col(pd, "rfs\\.event")]]))
log_flow("GSE39582", "Tumour samples", sum(tum)); k <- tum & !is.na(clin$stage4); log_flow("GSE39582", "Stage I-IV recorded", sum(k))
clin <- clin[k, ] %>% mutate(stage_group = stage_group(stage4)); c39 <- clin
saveRDS(list(expr = g$expr[, clin$sample_id], clin = clin), file.path(DIR_DATA, "GSE39582.rds"))
g <- load_geo("GSE17536"); pd <- g$pd; log_flow("GSE17536", "All samples", nrow(pd))
clin <- tibble(sample_id = rownames(pd), cohort = "GSE17536", stage4 = parse_stage(pd[[find_col(pd, "ajcc")]]),
  age = nn(pd[[find_col(pd, "^age")]]), sex = tolower(pd[[find_col(pd, "gender|^sex")]]), side = NA_character_,
  site = NA_character_, msi = NA_character_, chemo = NA_character_,
  os_time = nn(pd[[find_col(pd, "overall survival follow-up time")]]), os_event = to_event(pd[[find_col(pd, "overall_event")]]),
  rfs_time = nn(pd[[find_col(pd, "dfs_time")]]), rfs_event = to_event(pd[[find_col(pd, "dfs_event")]]))
k <- !is.na(clin$stage4); log_flow("GSE17536", "Stage I-IV recorded", sum(k))
clin <- clin[k, ] %>% mutate(stage_group = stage_group(stage4))
saveRDS(list(expr = g$expr[, clin$sample_id], clin = clin), file.path(DIR_DATA, "GSE17536.rds"))

# ---- Table 1 --------------------------------------------------------------------
all_clin <- bind_rows(readRDS(file.path(DIR_DATA, "tcga.rds"))$clin, c39, clin)
pct <- function(x, l) sprintf("%d (%.0f%%)", sum(x == l, na.rm = TRUE), 100 * mean(x == l, na.rm = TRUE))
rkm <- function(t, ev) { f <- survfit(Surv(t, 1 - ev) ~ 1, subset = !is.na(t) & !is.na(ev)); round(unname(summary(f)$table["median"]), 1) }
table1 <- all_clin %>% group_by(cohort) %>% summarise(n = n(),
  age = sprintf("%.0f (%.0f-%.0f)", median(age, na.rm = TRUE), quantile(age, .25, na.rm = TRUE), quantile(age, .75, na.rm = TRUE)),
  female = pct(sex, "female"), I = pct(stage4, "I"), II = pct(stage4, "II"), III = pct(stage4, "III"), IV = pct(stage4, "IV"),
  MSI_2012_or_MMR = pct(msi, "MSI-H"), MSI_missing = sum(is.na(msi)), MSI_mantis = pct(msi_mantis, "MSI-H"), mantis_missing = sum(is.na(msi_mantis)),
  neoadj_yes = sum(neoadjuvant == "Yes", na.rm = TRUE), neoadj_known = sum(!is.na(neoadjuvant)),
  right = pct(side, "right"), rectum = pct(site, "rectum"), deaths = sum(os_event, na.rm = TRUE), relapses = sum(rfs_event, na.rm = TRUE),
  median_observed = round(median(os_time, na.rm = TRUE), 1), followup_reverseKM = rkm(os_time, os_event))
save_table(table1, "table1_characteristics"); save_table(bind_rows(flow), "flow_counts"); print(as.data.frame(t(table1)))
