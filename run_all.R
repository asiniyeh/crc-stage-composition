# =============================================================================
# run_all.R  -  run the whole pipeline in order
# Open R or RStudio IN THIS FOLDER, then:   source("run_all.R")
# If a step fails, fix it and re-run from that step: each script saves its own outputs.
# =============================================================================
py <- function(...) if (system(paste(Sys.getenv("PYTHON", "python3"), ...)) != 0) stop("python step failed: ", ...)
scripts <- list(
  function() py("R/01a_download.py data_raw"), function() py("R/clinical_from_json.py data_raw"),
  "R/01b_clean.R", "R/02_purity_cms.R", "R/03_confounding.R", "R/04_de_tcga.R", "R/05_panel_gsea.R", "R/06_validation.R",
  "R/07_survival.R", "R/08_classifier.R", "R/09_literature_genes.R", "R/10_sensitivity.R", "R/10b_joint_independent.R",
  "R/11_attenuation_replication.R", "R/12a_export_voom.R", function() py("R/12b_null_benchmark.py data/null results", if (nzchar(Sys.getenv("CRC_QUICK"))) 20 else 1000),
  function() py("R/13_single_cell.py data_raw results"), "R/14_figures.R", function() py("R/fig1_flow.py figures/fig1_flow"))
start_at <- 1          # change to e.g. 4 to resume from script 04

dir.create("logs", showWarnings = FALSE)
for (i in start_at:length(scripts)) {
  s <- scripts[[i]]; message("\n==== step ", i, if (is.character(s)) paste0(": ", s))
  if (is.function(s)) s() else source(s, local = new.env())
}
writeLines(capture.output(sessionInfo()), "results/session_info.txt")
message("Done.")
