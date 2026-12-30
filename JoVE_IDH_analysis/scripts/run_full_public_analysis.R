# Complete public-data workflow (R3). Run from the project root after scripts/download_public_data.py
# and after placing the frozen KEGG snapshot (data/ref/kegg_frozen_2026-11-11.rds).
# Stages (execution = dependency order):
#   A: 02_load_tcga.R, 03_external.R, 00_reference.R, 05_dmp.R  (cohorts, probe reference, QC, DMP models)
#   B: 06_dmr.R, 17_gokegg.R, 14_enrich.R                       (regions, GO/KEGG/Reactome, Hallmark fgsea/gsameth)
#   C: 07_rna.R, 08_pathway.R, 09_feature.R, 09b_feature_cv.R   (DE, per-gene promoter coupling, scores, 20-CpG feature & CV)
#   D: 10_panel.R, 18_plate.R, 11_validation.R, 12_cgga_audit.R, 13_survival.R, 15_sensitivity.R, 16_subset_auc.R
#   E: 23_release_outputs.R, 19_fig_qc.R, 20_fig_main.R, 21_fig_supp.R, 24_fig_supp2.R, 22_tables.R
options(ExperimentHub.localHub = identical(Sys.getenv("IDH_LOCAL_HUB"), "1"))   # set IDH_LOCAL_HUB=1 once DMRcatedata objects are cached

# ---- Preflight input check before any expensive stage starts ----
sums <- read.table("data/metadata/SHA256SUMS.txt", col.names = c("sha256", "path"), stringsAsFactors = FALSE)
missing_inputs <- sums$path[!file.exists(sums$path)]
if (length(missing_inputs) > 0) {
  stop("Missing required input file(s) before Stage A:\n  - ", paste(missing_inputs, collapse = "\n  - "),
       "\nRun `python3 scripts/download_public_data.py --source all --max-priority 2` and supply data/ref/kegg_frozen_2026-11-11.rds.")
}
actual_sha <- vapply(sums$path, function(p) unname(tools::sha256sum(p)), character(1))
bad_sha <- sums$path[actual_sha != sums$sha256]
if (length(bad_sha) > 0) {
  stop("SHA-256 mismatch for required input file(s) before Stage A:\n  - ", paste(bad_sha, collapse = "\n  - "))
}
message("[preflight] Verified ", nrow(sums), " required input files and SHA-256 digests.")

stages <- list(A = c("02_load_tcga.R", "03_external.R", "00_reference.R", "05_dmp.R"),
               B = c("06_dmr.R", "17_gokegg.R", "14_enrich.R"),
               C = c("07_rna.R", "08_pathway.R", "09_feature.R", "09b_feature_cv.R"),
               D = c("10_panel.R", "18_plate.R", "11_validation.R", "12_cgga_audit.R", "13_survival.R", "15_sensitivity.R", "16_subset_auc.R"),
               E = c("23_release_outputs.R", "19_fig_qc.R", "20_fig_main.R", "21_fig_supp.R", "24_fig_supp2.R", "22_tables.R"))
for (d in c("logs", "results/qc", "results/tables", "figures/source_data", "data/processed")) dir.create(d, recursive = TRUE, showWarnings = FALSE)
env <- c(capture.output(print(sessionInfo())), "", paste("platform:", R.version$platform),
         paste("os:", paste(Sys.info()[c("sysname", "release", "machine")], collapse = " ")),
         paste("cores:", parallel::detectCores()),
         paste("python:", tryCatch(system2("python3", "--version", stdout = TRUE), error = function(e) "not found")),
         paste("gzip:", tryCatch(system2("gzip", "--version", stdout = TRUE, stderr = TRUE)[1], error = function(e) "not found")),
         paste("cairo:", capabilities("cairo")), paste("started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")))
writeLines(env, "results/qc/run_environment.txt")
tm <- list()
for (s in names(stages)) for (f in stages[[s]]) {
  message("[stage ", s, "] ", f); lg <- file.path("logs", sprintf("stage_%s_%s", s, sub(".R$", ".log", f))); t0 <- Sys.time()
  st <- system2("Rscript", file.path("scripts", f), stdout = lg, stderr = lg)
  tm[[length(tm) + 1]] <- data.frame(stage = s, script = f, exit_status = st, minutes = round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2), log = lg)
  write.table(do.call(rbind, tm), "logs/stage_times.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
  if (st != 0) stop("failed: ", f, " (see ", lg, ")")
}
st <- system2("Rscript", c("-e", shQuote('testthat::test_dir("tests/testthat", reporter = "location", stop_on_failure = TRUE)')), stdout = "logs/testthat.log", stderr = "logs/testthat.log")
if (st != 0) stop("tests failed (see logs/testthat.log)")
st <- system2("Rscript", "scripts/finalize_full_analysis_qa.R", stdout = "logs/finalize.log", stderr = "logs/finalize.log")
if (st != 0) stop("finalize failed (see logs/finalize.log)")
message("workflow complete")
