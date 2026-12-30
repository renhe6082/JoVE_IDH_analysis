# Lock the 15-CpG tissue panel using ONLY TCGA discovery evidence and external platform probe-ID lists (C14),
# then assemble the independent external cohorts (with GSE58218 primary eligibility independent of methylation profile, C8).
suppressMessages({library(data.table)})

# ---- Pure panel-selection function (C14): takes NO external phenotypes, labels, or beta values ----
select_locked_panel <- function(dmp_res, couple_res, dmr_cpgs, qc_ann, qc_na, hallmark_genes, external_probe_ids, panel_size = 15L, prune_bp = 1000L) {
  eff <- dmp_res[FDR < 0.05 & abs(delta_beta) >= 0.15]
  common_probes <- Reduce(intersect, external_probe_ids)
  el <- eff[cpg %in% common_probes]
  el[, chr := qc_ann[cpg, "chr"]][, pos := qc_ann[cpg, "pos"]][, genes := qc_ann[cpg, "UCSC_RefGene_Name"]]
  el[, dmr := cpg %in% dmr_cpgs]
  el[, inv := cpg %in% couple_res[FDR < 0.05 & rho <= -0.30]$cpg]
  el[, miss := rowMeans(qc_na[cpg, , drop = FALSE])]
  el[, path := sapply(strsplit(genes, ";"), function(g) any(g %in% hallmark_genes))]
  el <- el[order(-dmr, -inv, -path, -abs(delta_beta), miss, cpg)]
  keep <- integer()
  for (i in seq_len(nrow(el))) {
    if (length(keep) >= panel_size) break
    k <- el[keep]
    if (!any(k$chr == el$chr[i] & abs(k$pos - el$pos[i]) <= prune_bp)) keep <- c(keep, i)
  }
  stopifnot(length(keep) >= 5L)
  pan <- el[keep]
  pan[, gene := sapply(strsplit(genes, ";"), function(g) paste(unique(g), collapse = "/"))]
  list(panel = pan, eligible = el)
}

# ---- 1. Load TCGA discovery evidence and ONLY probe-ID vectors from the three external platforms ----
q <- readRDS("results/tcga_qc.rds"); ann <- q$ann; na <- q$na
r <- readRDS("results/dmp_g3_full.rds")$res
cp <- readRDS("results/couple_g3.rds")
mem <- readRDS("results/dmr_member_cpgs.rds")

a <- readRDS("results/GSE123678_raw.rds")
b <- readRDS("results/GSE58218_raw.rds")
cg_probes <- fread("data/cgga/CGGA.Methyl_array_159_probe_level.20200506.txt", select = 1)$Probe_ID
ext_probe_ids <- list(
  GSE123678 = rownames(a$beta),
  GSE58218  = rownames(b$beta),
  CGGA      = cg_probes
)
saveRDS(ext_probe_ids, "results/external_probe_ids.rds")

L <- strsplit(readLines("data/ref/h.all.v2026.1.Hs.symbols.gmt"), "\t")
gm <- lapply(L, function(z) z[-(1:2)]); names(gm) <- sapply(L, `[`, 1)
H5 <- c("HALLMARK_HYPOXIA","HALLMARK_INTERFERON_GAMMA_RESPONSE","HALLMARK_INFLAMMATORY_RESPONSE","HALLMARK_COMPLEMENT","HALLMARK_IL6_JAK_STAT3_SIGNALING")
pg <- unique(unlist(gm[H5]))

sel <- select_locked_panel(r, cp, mem, ann, na, pg, ext_probe_ids)
pan <- sel$panel; el <- sel$eligible
cat("shared eligible CpGs:", nrow(el), "| dmr:", sum(el$dmr), "| inv:", sum(el$inv), "| path:", sum(el$path), "\n")
options(width = 200); print(pan[, .(cpg, chr, pos, gene, delta_beta = round(delta_beta, 3), FDR = signif(FDR, 3), dmr, inv, path, miss)])

# Compute SHA-256 of the ordered panel produced without external phenotype access
tmp_pan <- tempfile(fileext = ".tsv")
fwrite(pan[, .(cpg, chr, pos, gene, delta_beta, FDR, dmr, inv, path, miss)], tmp_pan, sep = "\t")
sha_probe_only <- unname(tools::sha256sum(tmp_pan))
unlink(tmp_pan)
saveRDS(list(panel = pan, eligible = el, sha256_probe_only = sha_probe_only), "results/panel.rds")

# ---- 2. Separately assemble external validation cohorts AFTER panel lock ----
pa <- copy(a$pheno); setnames(pa, c("gsm","title","disease","gender","idh","grade"))
pa <- pa[grade == "Grade IIII" & idh %in% c("IDHmut","IDHwt")]; pa[, idh := fifelse(idh == "IDHmut", "IDH-mutant", "IDH-wildtype")]

# C8: GSE58218 primary eligibility uses non-methylation fields ONLY (1p/19q intact + known IDH; n = 117: 80 mut, 37 wt)
pb <- copy(b$pheno); setnames(pb, c("gsm","title","codel","idh","cimp","tissue")); pb_all <- copy(pb)
pb <- pb[codel == "intact" & idh %in% c("mut","wt")]; pb[, idh := fifelse(idh == "mut", "IDH-mutant", "IDH-wildtype")]

cl <- fread("data/cgga/CGGA.Methyl_array_159_clinical.20200506.txt")
setnames(cl, c("id","prs","hist","grade","sex","age","os","event","radio","chemo","idh","codel","mgmt"))
pc <- cl[prs == "Primary" & grade == "WHO III" & hist == "AA" & idh %in% c("Mutant","Wildtype") & (is.na(codel) | codel != "Codel")]
pc[, idh := fifelse(idh == "Mutant", "IDH-mutant", "IDH-wildtype")]
cg <- fread("data/cgga/CGGA.Methyl_array_159_probe_level.20200506.txt"); CB <- as.matrix(cg[, -(1:2)]); rownames(CB) <- cg$Probe_ID

ext <- list(
  GSE123678 = list(beta = a$beta[, pa$gsm], idh = pa$idh, ph = pa),
  GSE58218  = list(beta = b$beta[, pb$gsm], idh = pb$idh, ph = pb),
  CGGA      = list(beta = CB[, pc$id],      idh = pc$idh, ph = pc)
)
for (n in names(ext)) cat(n, dim(ext[[n]]$beta), table(ext[[n]]$idh), "range", range(ext[[n]]$beta, na.rm = TRUE), "NA", sum(is.na(ext[[n]]$beta)), "\n")
saveRDS(ext, "results/external.rds")
saveRDS(list(pb_all = pb_all, cl = cl), "results/external_pheno_all.rds")

eff <- r[FDR < 0.05 & abs(delta_beta) >= 0.15]
cat("coverage:", sapply(ext, function(e) sum(eff$cpg %in% rownames(e$beta))), "\n")

# Verify reproducibility of panel selection after withholding all external phenotypes
sel_verify <- select_locked_panel(r, cp, mem, ann, na, pg, list(GSE123678 = rownames(ext$GSE123678$beta), GSE58218 = rownames(ext$GSE58218$beta), CGGA = rownames(ext$CGGA$beta)))
tmp_v <- tempfile(fileext = ".tsv")
fwrite(sel_verify$panel[, .(cpg, chr, pos, gene, delta_beta, FDR, dmr, inv, path, miss)], tmp_v, sep = "\t")
sha_verify <- unname(tools::sha256sum(tmp_v)); unlink(tmp_v)
stopifnot(identical(pan$cpg, sel_verify$panel$cpg), identical(sha_probe_only, sha_verify))
dir.create("results/qc", recursive = TRUE, showWarnings = FALSE)
fwrite(data.table(panel_sha256_probe_ids_only = sha_probe_only, panel_sha256_recheck = sha_verify, identical = identical(sha_probe_only, sha_verify), n_panel = nrow(pan)), "results/qc/panel_label_isolation_check.tsv", sep = "\t")
cat("panel label isolation verified; SHA-256:", sha_probe_only, "\n")
