suppressMessages({library(data.table); library(limma)}); setDTthreads(8)
q <- readRDS("results/tcga_qc.rds"); B <- q$beta; meta <- q$meta; ann <- q$ann
rd <- function(f, tag){
  d <- fread(cmd=paste("gzip -dc", f)); m <- as.matrix(d[,-1]); g <- d[[1]]
  ndup <- sum(duplicated(g))
  cat(tag, "RNA rows:", nrow(d), "| unique gene symbols:", uniqueN(g), "| duplicates:", ndup, "\n")
  if (ndup > 0) {
    iq <- matrixStats::rowIQRs(m, na.rm=TRUE); o <- order(g, -iq, seq_along(g))
    k <- sort(o[!duplicated(g[o])]); m <- m[k,]; rownames(m) <- g[k]
  } else {
    rownames(m) <- g
  }
  m
}
L <- rd("data/tcga/TCGA.LGG.sampleMap_HiSeqV2.gz", "LGG")
G <- rd("data/tcga/TCGA.GBM.sampleMap_HiSeqV2.gz", "GBM")
gs <- intersect(rownames(L), rownames(G)); E <- cbind(L[gs,], G[gs,]); cat("genes", nrow(E), "\n")
E <- E[, substr(colnames(E),14,15)=="01"]; E <- E[, !duplicated(substr(colnames(E),1,12))]; colnames(E) <- substr(colnames(E),1,12)
meta$has_rna <- meta$PATIENT_ID %in% colnames(E); pm <- meta[meta$has_rna,]; cat("pairs", nrow(pm), "g3", sum(pm$grade==3), "\n")
print(table(pm$grade, pm$idh)); cat("purity nonmissing frac", mean(!is.na(pm$purity)), " mgmt", mean(!is.na(pm$mgmt)), "\n")
E <- E[, pm$PATIENT_ID]; M <- log2((B[,pm$sample]+1e-6)/(1-B[,pm$sample]+1e-6)); colnames(M) <- pm$PATIENT_ID; rownames(pm) <- pm$PATIENT_ID
saveRDS(list(expr=E, pm=pm), "results/tcga_rna_paired.rds")

de <- function(sub, form, tag){
  d <- pm[sub,]; d <- d[complete.cases(d[,all.vars(form)]),]; X <- model.matrix(form, d)
  f <- eBayes(lmFit(E[,d$PATIENT_ID], X), trend=TRUE, robust=TRUE); tt <- topTable(f, coef="idhIDH-mutant", number=Inf, sort.by="none")
  cat(tag, "n", nrow(d), "tested", nrow(tt), "FDR", sum(tt$adj.P.Val<0.05), "lfc1", sum(tt$adj.P.Val<0.05 & abs(tt$logFC)>=1), "\n")
  saveRDS(tt, sprintf("results/de_%s.rds", tag)); d
}
d3 <- de(pm$grade==3, ~ idh + age + sex + mgmt, "g3")
d34 <- de(rep(TRUE,nrow(pm)), ~ idh + gradef + age + sex + mgmt, "g34")

# ---- Per-gene promoter CpG-gene pairs (C10: pair each gene with its OWN UCSC_RefGene_Group token) ----
tok <- strsplit(ann$UCSC_RefGene_Group, ";"); gn <- strsplit(ann$UCSC_RefGene_Name, ";")
stopifnot(all(lengths(tok) == lengths(gn)))
pr_all <- data.table(cpg=rep(rownames(ann), lengths(tok)), gene=unlist(gn), grp=unlist(tok))
promo_toks <- c("TSS200","TSS1500","5'UTR","1stExon")
# Audit previous (any-token on CpG) vs corrected (per-gene token) promoter pairs
anyp_cpgs <- pr_all[grp %in% promo_toks, unique(cpg)]
pr_legacy <- unique(pr_all[cpg %in% anyp_cpgs, .(cpg, gene)])[gene %in% rownames(E)]
pr <- unique(pr_all[grp %in% promo_toks, .(cpg, gene)])[gene %in% rownames(E)]
setkey(pr, cpg, gene)
cat("promoter pairs (per-gene verified):", nrow(pr), "| legacy (any-token on CpG):", nrow(pr_legacy), "| dropped non-promoter secondary-gene pairs:", nrow(pr_legacy) - nrow(pr), "\n")
fwrite(data.table(legacy_any_token_pairs=nrow(pr_legacy), verified_per_gene_pairs=nrow(pr), dropped_pairs=nrow(pr_legacy)-nrow(pr)), "results/promoter_assignment_audit.tsv", sep="\t")
saveRDS(pr, "results/promoter_pairs.rds")

resid_mat <- function(Y, X){ Y - t(X %*% qr.coef(qr(X), t(Y))) }
rowcor_sp <- function(A, Bm){ ra <- t(apply(A,1,rank)); rb <- t(apply(Bm,1,rank)); ra <- ra-rowMeans(ra); rb <- rb-rowMeans(rb); rowSums(ra*rb)/sqrt(rowSums(ra^2)*rowSums(rb^2)) }
rowcor_pr <- function(A, Bm){ ra <- A-rowMeans(A); rb <- Bm-rowMeans(Bm); rowSums(ra*rb)/sqrt(rowSums(ra^2)*rowSums(rb^2)) }
bw_ci <- function(rho, df_eff){
  se <- sqrt((1 + rho^2 / 2) / pmax(df_eff - 1, 1))
  z <- atanh(pmin(pmax(rho, -0.999999), 0.999999))
  list(lo = tanh(z - qnorm(0.975) * se), hi = tanh(z + qnorm(0.975) * se))
}

couple <- function(d, form, tag){
  X <- model.matrix(form, d); id <- d$PATIENT_ID; n <- length(id); p_col <- ncol(X)
  df_res <- n - p_col - 1L
  uc <- unique(pr$cpg); ug <- unique(pr$gene)
  RM <- resid_mat(M[uc,id], X); RE <- resid_mat(E[ug,id], X)
  sdm <- matrixStats::rowSds(M[uc,id]); sde <- matrixStats::rowSds(E[ug,id]); names(sdm) <- uc; names(sde) <- ug
  rho <- rowcor_sp(RM[pr$cpg,], RE[pr$gene,])
  rho[sdm[pr$cpg]==0 | sde[pr$gene]==0 | !is.finite(rho)] <- NA_real_
  tstat <- rho * sqrt(df_res / pmax(1 - rho^2, 1e-15))
  p <- 2 * pt(-abs(tstat), df_res); fdr <- p.adjust(p, "BH")
  ci <- bw_ci(rho, df_res)
  o <- data.table(pr, rho=rho, lo=ci$lo, hi=ci$hi, P=p, FDR=fdr)
  cat(sprintf("%s n=%d p=%d df=%d | pairs=%d finite=%d nonest=%d | inv=%d pos=%d\n",
      tag, n, p_col, df_res, nrow(o), sum(is.finite(rho)), sum(!is.finite(rho)),
      sum(o$FDR<0.05 & o$rho<=-0.30, na.rm=TRUE), sum(o$FDR<0.05 & o$rho>=0.30, na.rm=TRUE)))
  saveRDS(o, sprintf("results/couple_%s.rds", tag)); o
}

c3  <- couple(d3, ~ age + sex + mgmt, "g3")
c34 <- couple(d34, ~ gradef + age + sex + mgmt, "g34")
c3i <- couple(d3, ~ idh + age + sex + mgmt, "g3_idhadj")
c3m <- couple(d3[d3$idh=="IDH-mutant",], ~ age + sex + mgmt, "g3_mut")
c3w <- couple(d3[d3$idh=="IDH-wildtype",], ~ age + sex + mgmt, "g3_wt")

# ---- C22: Grade-3 purity sensitivity on the 144 paired grade-3 tumors with purity ----
d3_p <- d3[!is.na(d3$purity),]
c3_p0 <- couple(d3_p, ~ idh + age + sex + mgmt, "g3_p144_idhadj_nopurity")
c3_p1 <- couple(d3_p, ~ idh + age + sex + mgmt + purity, "g3_p144_idhadj_withpurity")
c3_pm0 <- couple(d3_p[d3_p$idh=="IDH-mutant",], ~ age + sex + mgmt, "g3_p144_mut_nopurity")
c3_pm1 <- couple(d3_p[d3_p$idh=="IDH-mutant",], ~ age + sex + mgmt + purity, "g3_p144_mut_withpurity")
c3_pw0 <- couple(d3_p[d3_p$idh=="IDH-wildtype",], ~ age + sex + mgmt, "g3_p144_wt_nopurity")
c3_pw1 <- couple(d3_p[d3_p$idh=="IDH-wildtype",], ~ age + sex + mgmt + purity, "g3_p144_wt_withpurity")

st <- function(o) o$FDR<0.05 & o$rho<=-0.30 & !is.na(o$rho)
inv <- st(c3)
cat("of", sum(inv), "pooled inverse pairs: remain after IDH adj", sum(inv & st(c3i)), sprintf("(%.1f%%)", 100*mean(st(c3i)[inv])),
    "| in mut", sum(inv & st(c3m)), sprintf("(%.1f%%)", 100*mean(st(c3m)[inv])),
    "| in wt", sum(inv & st(c3w)), sprintf("(%.1f%%)", 100*mean(st(c3w)[inv])),
    "| both strata", sum(inv & st(c3m) & st(c3w)), sprintf("(%.1f%%)", 100*mean((st(c3m)&st(c3w))[inv])), "\n")
cat("frac negative rho among pooled-inverse: idhadj", round(100*mean(c3i$rho[inv]<0,na.rm=T),2),
    "mut", round(100*mean(c3m$rho[inv]<0,na.rm=T),2), "wt", round(100*mean(c3w$rho[inv]<0,na.rm=T),2), "\n")

# ---- C11: Covariate-aware Freedman-Lane calibration audit & rank(resid) vs resid(rank) comparison ----
set.seed(20260822)
sub_cal <- sample(nrow(pr), 1000)
cal_specs <- list(
  list(tag="g3_pooled", d=d3, form=~ age + sex + mgmt),
  list(tag="g3_idhadj", d=d3, form=~ idh + age + sex + mgmt),
  list(tag="g3_mut", d=d3[d3$idh=="IDH-mutant",], form=~ age + sex + mgmt),
  list(tag="g3_wt", d=d3[d3$idh=="IDH-wildtype",], form=~ age + sex + mgmt)
)
cal_rows <- rbindlist(lapply(cal_specs, function(sp){
  X <- model.matrix(sp$form, sp$d); id <- sp$d$PATIENT_ID; n <- length(id); p_col <- ncol(X); df_res <- n - p_col - 1L
  ps <- pr[sub_cal]
  Rm <- resid_mat(M[ps$cpg, id], X); Re <- resid_mat(E[ps$gene, id], X)
  ok <- matrixStats::rowSds(Rm) > 0 & matrixStats::rowSds(Re) > 0
  Rm <- Rm[ok,]; Re <- Re[ok,]; ps_ok <- ps[ok]
  # Compare rank(resid) vs resid(rank)
  rho_rr <- rowcor_sp(Rm, Re)
  rkM <- t(apply(M[ps_ok$cpg, id], 1, rank)); rkE <- t(apply(E[ps_ok$gene, id], 1, rank))
  rho_resrk <- rowcor_pr(resid_mat(rkM, X), resid_mat(rkE, X))
  # Freedman-Lane null permutation (40 permutations x ~990 pairs ~= 40,000 null tests per stratum)
  null_rhos <- unlist(lapply(1:40, function(b){
    Re_p <- resid_mat(Re[, sample(n)], X)
    rowcor_sp(Rm, Re_p)
  }))
  p_n2 <- 2 * pt(-abs(null_rhos * sqrt((n - 2) / pmax(1 - null_rhos^2, 1e-15))), n - 2)
  p_df <- 2 * pt(-abs(null_rhos * sqrt(df_res / pmax(1 - null_rhos^2, 1e-15))), df_res)
  data.table(
    stratum = sp$tag, n = n, covariates_df = p_col - 1L, residual_df = df_res,
    finite_pairs_full = sum(is.finite(get(switch(sp$tag, g3_pooled="c3", g3_idhadj="c3i", g3_mut="c3m", g3_wt="c3w"))$rho)),
    cor_rankResid_vs_residRank = round(cor(rho_rr, rho_resrk), 4),
    median_abs_diff_estimators = round(median(abs(rho_rr - rho_resrk)), 4),
    null_tests = length(null_rhos),
    emp_fpr_05_n2 = round(mean(p_n2 < 0.05), 4),
    emp_fpr_05_dfres = round(mean(p_df < 0.05), 4),
    emp_fpr_01_n2 = round(mean(p_n2 < 0.01), 4),
    emp_fpr_01_dfres = round(mean(p_df < 0.01), 4)
  )
}))
fwrite(cal_rows, "results/coupling_calibration_audit.tsv", sep="\t")
options(width=220); print(cal_rows)

# ---- C21: Program-level coupling in the five prespecified Hallmark sets (+ union) ----
L <- strsplit(readLines("data/ref/h.all.v2026.1.Hs.symbols.gmt"), "\t")
gm <- lapply(L, function(z) z[-(1:2)]); names(gm) <- sapply(L, `[`, 1)
H5 <- c("HALLMARK_HYPOXIA","HALLMARK_INTERFERON_GAMMA_RESPONSE","HALLMARK_INFLAMMATORY_RESPONSE","HALLMARK_COMPLEMENT","HALLMARK_IL6_JAK_STAT3_SIGNALING")
prog_sets <- c(gm[H5], list(UNION_FIVE_PROGRAMS = unique(unlist(gm[H5]))))

prog_sum <- rbindlist(lapply(names(prog_sets), function(nm){
  gs <- prog_sets[[nm]]
  idx <- which(c3$gene %in% gs)
  s3 <- c3[idx]; s3i <- c3i[idx]; s3m <- c3m[idx]; s3w <- c3w[idx]
  sp0 <- c3_p0[idx]; sp1 <- c3_p1[idx]
  ip <- st(s3); ii <- st(s3i); im <- st(s3m); iw <- st(s3w)
  ip0 <- st(sp0); ip1 <- st(sp1)
  # Gene-level summary using each gene's strongest pooled inverse CpG (controls for repeated probes per gene)
  ppg <- s3[, .N, by=gene]$N
  g_top <- s3[ip, .SD[which.min(rho)], by=gene]
  g_key <- paste(g_top$cpg, g_top$gene)
  s_key <- paste(s3$cpg, s3$gene)
  gi_idx <- match(g_key, s_key)
  data.table(
    program = sub("^HALLMARK_", "", nm),
    genes_in_set = length(gs),
    genes_with_promoter_pairs = uniqueN(s3$gene),
    promoter_pairs = nrow(s3),
    finite_pairs_pooled = sum(is.finite(s3$rho)),
    median_probes_per_gene = median(ppg),
    pooled_inv_pairs = sum(ip),
    pooled_inv_genes = uniqueN(s3$gene[ip]),
    idhadj_inv_pairs_of_pooled = sum(ip & ii),
    idhadj_inv_genes_of_pooled = uniqueN(s3$gene[ip & ii]),
    mut_inv_pairs_of_pooled = sum(ip & im),
    mut_inv_genes_of_pooled = uniqueN(s3$gene[ip & im]),
    wt_inv_pairs_of_pooled = sum(ip & iw),
    wt_inv_genes_of_pooled = uniqueN(s3$gene[ip & iw]),
    both_strata_pairs_of_pooled = sum(ip & im & iw),
    both_strata_genes_of_pooled = uniqueN(s3$gene[ip & im & iw]),
    top1probe_genes_idhadj = sum(ii[gi_idx], na.rm=TRUE),
    top1probe_genes_mut = sum(im[gi_idx], na.rm=TRUE),
    top1probe_genes_wt = sum(iw[gi_idx], na.rm=TRUE),
    top1probe_genes_both = sum(im[gi_idx] & iw[gi_idx], na.rm=TRUE),
    median_rho_pooled_inv = round(median(s3$rho[ip], na.rm=TRUE), 3),
    median_rho_idhadj = round(median(s3i$rho[ip], na.rm=TRUE), 3),
    median_rho_mut = round(median(s3m$rho[ip], na.rm=TRUE), 3),
    median_rho_wt = round(median(s3w$rho[ip], na.rm=TRUE), 3),
    purity144_idhadj_nopurity = sum(ip & ip0),
    purity144_idhadj_withpurity = sum(ip & ip1)
  )
}))
fwrite(prog_sum, "results/program_coupling_summary.tsv", sep="\t")
print(prog_sum[, .(program, genes=genes_with_promoter_pairs, pairs=promoter_pairs, pool_p=pooled_inv_pairs, pool_g=pooled_inv_genes, adj_p=idhadj_inv_pairs_of_pooled, mut_p=mut_inv_pairs_of_pooled, wt_p=wt_inv_pairs_of_pooled, both_p=both_strata_pairs_of_pooled, both_g=both_strata_genes_of_pooled, p144_0=purity144_idhadj_nopurity, p144_1=purity144_idhadj_withpurity)])

# ---- C22: Genome-wide + 5-program purity coupling sensitivity summary in n=144 ----
pur_sum <- rbind(
  data.table(scope="Genome-wide (all 172,712 promoter pairs)", pooled_inv_n171=sum(inv),
    idhadj_n144_nopurity=sum(inv & st(c3_p0)), idhadj_n144_withpurity=sum(inv & st(c3_p1)),
    mut_n87_nopurity=sum(inv & st(c3_pm0)), mut_n87_withpurity=sum(inv & st(c3_pm1)),
    wt_n57_nopurity=sum(inv & st(c3_pw0)), wt_n57_withpurity=sum(inv & st(c3_pw1)),
    both_n144_nopurity=sum(inv & st(c3_pm0) & st(c3_pw0)), both_n144_withpurity=sum(inv & st(c3_pm1) & st(c3_pw1)),
    cor_rho_nopurity_vs_withpurity=round(cor(c3_p0$rho[inv], c3_p1$rho[inv], use="complete.obs"), 4)),
  data.table(scope="Five prespecified Hallmark programs (union)",
    pooled_inv_n171=sum(inv & c3$gene %in% prog_sets$UNION_FIVE_PROGRAMS),
    idhadj_n144_nopurity=sum(inv & c3$gene %in% prog_sets$UNION_FIVE_PROGRAMS & st(c3_p0)),
    idhadj_n144_withpurity=sum(inv & c3$gene %in% prog_sets$UNION_FIVE_PROGRAMS & st(c3_p1)),
    mut_n87_nopurity=sum(inv & c3$gene %in% prog_sets$UNION_FIVE_PROGRAMS & st(c3_pm0)),
    mut_n87_withpurity=sum(inv & c3$gene %in% prog_sets$UNION_FIVE_PROGRAMS & st(c3_pm1)),
    wt_n57_nopurity=sum(inv & c3$gene %in% prog_sets$UNION_FIVE_PROGRAMS & st(c3_pw0)),
    wt_n57_withpurity=sum(inv & c3$gene %in% prog_sets$UNION_FIVE_PROGRAMS & st(c3_pw1)),
    both_n144_nopurity=sum(inv & c3$gene %in% prog_sets$UNION_FIVE_PROGRAMS & st(c3_pm0) & st(c3_pw0)),
    both_n144_withpurity=sum(inv & c3$gene %in% prog_sets$UNION_FIVE_PROGRAMS & st(c3_pm1) & st(c3_pw1)),
    cor_rho_nopurity_vs_withpurity=round(cor(c3_p0$rho[inv & c3$gene %in% prog_sets$UNION_FIVE_PROGRAMS], c3_p1$rho[inv & c3$gene %in% prog_sets$UNION_FIVE_PROGRAMS], use="complete.obs"), 4))
)
fwrite(pur_sum, "results/coupling_g3_purity_sensitivity.tsv", sep="\t")
print(pur_sum)

# ---- Top exemplar pairs per Hallmark program with covariate-aware bootstrap 95% CIs (C11, C21) ----
boot_ci_pair <- function(d, form, cpg, gene, B_boot=500){
  id <- d$PATIENT_ID; yM <- M[cpg, id]; yE <- E[gene, id]; n <- length(id)
  if (sd(yM)==0 || sd(yE)==0) return(c(NA_real_, NA_real_))
  vals <- replicate(B_boot, {
    i <- sample.int(n, replace=TRUE)
    db <- d[i,]
    Xb <- tryCatch(model.matrix(form, db), error=function(e) NULL)
    if (is.null(Xb) || qr(Xb)$rank < ncol(Xb)) return(NA_real_)
    rm_ <- residuals(lm.fit(Xb, yM[i])); re_ <- residuals(lm.fit(Xb, yE[i]))
    if (sd(rm_)==0 || sd(re_)==0) return(NA_real_)
    cor(rm_, re_, method="spearman")
  })
  as.numeric(quantile(vals, c(0.025, 0.975), na.rm=TRUE))
}
set.seed(20260822)
top_ex <- rbindlist(lapply(H5, function(h){
  gs <- gm[[h]]
  idx <- which(c3$gene %in% gs & st(c3) & st(c3m) & st(c3w))
  if (!length(idx)) idx <- which(c3$gene %in% gs & st(c3) & st(c3i))
  sub <- data.table(idx=idx, cpg=c3$cpg[idx], gene=c3$gene[idx], rho_pool=c3$rho[idx], rho_adj=c3i$rho[idx],
                    rho_mut=c3m$rho[idx], rho_wt=c3w$rho[idx])
  # pick top 5 unique genes by strongest IDH-adjusted rho
  sub <- sub[order(rho_adj)][!duplicated(gene)][1:min(5, .N)]
  rbindlist(lapply(seq_len(nrow(sub)), function(k){
    ii <- sub$idx[k]; cc <- sub$cpg[k]; gg <- sub$gene[k]
    ba <- boot_ci_pair(d3, ~ idh + age + sex + mgmt, cc, gg, 500)
    bm <- boot_ci_pair(d3[d3$idh=="IDH-mutant",], ~ age + sex + mgmt, cc, gg, 500)
    bw_ <- boot_ci_pair(d3[d3$idh=="IDH-wildtype",], ~ age + sex + mgmt, cc, gg, 500)
    data.table(program=sub("^HALLMARK_","",h), cpg=cc, gene=gg,
      rho_pooled=round(c3$rho[ii],3), ci_pooled=sprintf("%.3f to %.3f", c3$lo[ii], c3$hi[ii]), FDR_pooled=signif(c3$FDR[ii],3),
      rho_idhadj=round(c3i$rho[ii],3), ci_idhadj_boot=sprintf("%.3f to %.3f", ba[1], ba[2]), FDR_idhadj=signif(c3i$FDR[ii],3),
      rho_mut=round(c3m$rho[ii],3), ci_mut_boot=sprintf("%.3f to %.3f", bm[1], bm[2]), FDR_mut=signif(c3m$FDR[ii],3),
      rho_wt=round(c3w$rho[ii],3), ci_wt_boot=sprintf("%.3f to %.3f", bw_[1], bw_[2]), FDR_wt=signif(c3w$FDR[ii],3),
      rho_p144_nopurity=round(c3_p0$rho[ii],3), rho_p144_withpurity=round(c3_p1$rho[ii],3))
  }))
}))
fwrite(top_ex, "results/program_coupling_top_pairs.tsv", sep="\t")
print(top_ex[, .(program, cpg, gene, rho_pooled, rho_idhadj, ci_idhadj_boot, rho_mut, rho_wt, rho_p144_nopurity, rho_p144_withpurity)])
