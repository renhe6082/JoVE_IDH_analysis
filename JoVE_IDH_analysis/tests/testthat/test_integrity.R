library(testthat); suppressMessages(library(data.table)); setwd("../..")
test_that("discovery cohort, TCGA attrition, and probe counts", {
  att <- fread("results/tcga_attrition.tsv"); expect_equal(att$retained, c(656L, 647L, 368L, 295L))
  q <- readRDS("results/tcga_qc.rds"); expect_equal(dim(q$beta), c(367459L, 295L)); expect_equal(sum(q$na), 33070L)
  expect_equal(as.vector(table(q$meta$grade, q$meta$idh)), c(67L, 118L, 104L, 6L))
})
test_that("grade-3 DMP counts and model decomposition", {
  d <- readRDS("results/dmp_g3_full.rds"); r <- d$res; expect_equal(length(d$samples), 144L); expect_equal(sum(r$FDR < 0.05), 190927L)
  e <- r$FDR < 0.05 & abs(r$delta_beta) >= 0.15; expect_equal(sum(e), 64839L); expect_equal(sum(e & r$delta_beta > 0), 61337L)
  m <- readRDS("results/dmp_g3_min.rds")$res; expect_equal(sum(m$FDR < 0.05 & abs(m$delta_beta) >= 0.15), 65425L)
  m144 <- readRDS("results/dmp_g3_min144.rds")$res; expect_equal(sum(m144$FDR < 0.05 & abs(m144$delta_beta) >= 0.15), 65129L)
  cmp <- fread("results/dmp_model_comparison.tsv"); expect_equal(nrow(cmp), 3L); expect_equal(cmp$shared[1], 64795L)
})
test_that("DMR candidates and Hallmark fgsea audit", {
  d <- fread("results/dmr_call_audit.tsv"); expect_equal(nrow(d), 21256L); expect_equal(sum(d$retained), 9240L)
  fa <- fread("results/hallmark_fgsea_audit.tsv"); expect_equal(fa$sets_submitted, 50L); expect_equal(fa$sets_finite_bh_denom, 49L); expect_equal(fa$na_pathway, "HALLMARK_MYC_TARGETS_V2")
})
test_that("per-gene promoter coupling, calibration, and 5-program summaries", {
  pa <- fread("results/promoter_assignment_audit.tsv"); expect_equal(pa$legacy_any_token_pairs, 187026L); expect_equal(pa$verified_per_gene_pairs, 172712L)
  c3 <- readRDS("results/couple_g3.rds"); expect_equal(nrow(c3), 172712L); expect_equal(sum(is.finite(c3$rho)), 171353L)
  expect_equal(sum(c3$FDR < 0.05 & c3$rho <= -0.30, na.rm = TRUE), 13701L)
  expect_equal(nrow(fread("results/program_coupling_summary.tsv")), 6L)
  expect_equal(nrow(fread("results/coupling_calibration_audit.tsv")), 4L)
  expect_equal(nrow(fread("results/coupling_g3_purity_sensitivity.tsv")), 2L)
})
test_that("locked panel and external-label isolation", {
  p <- fread("results/locked_cpg_panel.tsv"); expect_equal(nrow(p), 15L); expect_false(anyDuplicated(p$cpg) > 0); expect_true(all(p$coef == 1)); expect_true(all(is.finite(p$mad) & p$mad > 0))
  expect_equal(p$cpg[1], "cg18877506"); for (ch in unique(p$chr)) { x <- sort(p[chr == ch]$pos); if (length(x) > 1) expect_true(all(diff(x) > 1000)) }
  iso <- fread("results/qc/panel_label_isolation_check.tsv"); expect_true(iso$identical)
})
test_that("external cohorts (GSE58218 non-methylation n=117), AUCs, masking, and 3416-site replication", {
  ext <- readRDS("results/external.rds"); expect_equal(ncol(ext$GSE123678$beta), 32L); expect_equal(ncol(ext$GSE58218$beta), 117L); expect_equal(ncol(ext$CGGA$beta), 20L)
  a <- fread("results/external_auc.tsv"); f <- a[grepl("^frozen", method)]; expect_equal(round(f$auc, 4), c(1, 0.9787, 0.5238))
  cn <- a[grepl("^cohort", method)]; expect_true(all(cn$zeroMAD == 0))
  expect_equal(nrow(fread("results/panel_dominant_masking.tsv")), 15L)
  expect_equal(nrow(fread("results/external_dmp_replication_summary.tsv")), 6L)
})
test_that("no prospective cfDNA data or SuppFigure14 in the release", {
  expect_false(any(grepl("cfdna|plasma|SuppFigure14", list.files(".", recursive = TRUE), ignore.case = TRUE)))
})
test_that("frozen KEGG collection is checksum-verified and used for the reported counts", {
  f <- "data/ref/kegg_frozen_2026-11-11.rds"; k <- readRDS(f); expect_equal(length(k$idList), 373L); expect_equal(sum(lengths(k$idList)), 40028L)
  s <- read.table("data/metadata/SHA256SUMS.txt", col.names = c("sha", "path")); expect_equal(unname(tools::sha256sum(f)), s$sha[s$path == f])
  e <- readRDS("results/enrich_gokeggreactome.rds"); expect_equal(nrow(e$hyper$kegg), 373L); expect_equal(sum(e$hyper$kegg$FDR < 0.05), 105L); expect_equal(sum(e$hypo$kegg$FDR < 0.05), 4L)
  expect_false(any(grepl("getKEGG|collection *= *\"KEGG\"", unlist(lapply(list.files("scripts", pattern = "\\.R$", full.names = TRUE), readLines)))))
})
test_that("plate mapping", {
  m <- fread("results/SuppTable5c_sample_plate_map.tsv"); expect_equal(nrow(m), 295L)
  expect_true(all(mapply(function(b, p) strsplit(b, "-")[[1]][6] == p, m$barcode, m$plate)))
  expect_true(all(substr(m$barcode, 1, 15) == m$sample))
})
test_that("CGGA validation set is primary anaplastic astrocytoma with 19/20 untested for 1p/19q", {
  v <- fread("results/cgga_validation_ids.tsv"); expect_equal(nrow(v), 20L); expect_true(all(v$prs == "Primary" & v$hist == "AA" & v$grade == "WHO III"))
  expect_equal(as.vector(table(v$idh)), c(6L, 14L)); expect_equal(sum(is.na(v$codel) | v$codel == ""), 19L)
  cm <- fread("data/processed/cohort_master.tsv"); expect_setequal(cm[cohort == "CGGA methylation-159" & eligible == TRUE]$sample_id, v$id)
})
test_that("survival exports include CGGA IDH-wildtype stratum and non-blank PH status", {
  sv <- fread("results/survival_models.tsv"); expect_true(any(grepl("CGGA IDH-wildtype", sv$model))); expect_false(any(is.na(sv$ph_status) | sv$ph_status == ""))
  expect_equal(nrow(fread("results/survival_timevarying.tsv")), 6L); expect_equal(nrow(fread("results/survival_joint_tests.tsv")), 2L); expect_true(file.exists("results/survival_incremental_value.tsv"))
})
test_that("held-out cross-validation covers orig20, one_per_gene20, and matched_bg20 across grade 3 and all paired", {
  a <- fread("results/feature20_cv_audit.tsv"); expect_equal(nrow(a), 50L); expect_true(all(a$n_train + a$n_test == 295L))
  cvf <- fread("results/feature20_cv_full.tsv"); expect_equal(uniqueN(cvf$feature), 3L); expect_equal(uniqueN(cvf$population), 2L)
  expect_equal(nrow(fread("results/feature20_g3_purity_sensitivity.tsv")), 30L)
})
test_that("every cited figure (Figures 1-5 and SuppFigures 1-13) is exported with source data", {
  for (f in c(paste0("Figure", 1:5), paste0("SuppFigure", 1:13))) expect_true(all(file.exists(sprintf("figures/%s.%s", f, c("pdf", "png", "tiff")))), info = f)
  expect_gt(length(list.files("figures/source_data")), 50)
})
