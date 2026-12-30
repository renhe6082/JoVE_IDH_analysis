# Fully held-out repeated 5-fold cross-validation of the 20-CpG exploratory methylation features (R3).
# C13: Promoter CpG-gene annotation map is built BEFORE sample-dependent 5% missingness filtering (never loaded from full-cohort promoter_pairs.rds).
#      Per-sample ssGSEA uses normalize = FALSE here (distinct from Step 9.2 normalize = TRUE) so test-fold scores do not depend on training/cohort distributions.
# C23: Inside each of the 50 training folds, refit and evaluate three features:
#        (1) orig20: top 20 grade-3 effect-filtered coupled DMPs
#        (2) one_per_gene20: top 20 with at most one probe per coupled gene (eliminates multi-probe dominance by KIAA0495/KIAA1614/CFLAR)
#        (3) matched_bg20: 20 non-coupled effect-filtered DMPs matched by training |delta-beta| to one_per_gene20
#      Evaluate in both grade-3 held-out tumors (primary, n=171) and all paired held-out tumors (n=216).
suppressMessages({library(data.table); library(limma); library(GSVA); library(MCPcounter); library(minfi); library(IlluminaHumanMethylation450kanno.ilmn12.hg19)})
setDTthreads(8)
x <- readRDS("results/tcga_beta_raw295.rds"); Braw <- x$beta; q <- readRDS("results/tcga_qc.rds"); meta <- q$meta; ref <- readRDS("results/dmrcate_ref.rds")
ann_full <- as.data.frame(getAnnotation(IlluminaHumanMethylation450kanno.ilmn12.hg19))[rownames(Braw),]
badsnp <- unique(as.character(ref$snpsall$probe[ref$snpsall$distances <= 2 & ref$snpsall$mafs > 0.05]))
indep <- !(ann_full$chr %in% c("chrX","chrY")) & !(rownames(Braw) %in% as.character(ref$crosshyb)) & !(rownames(Braw) %in% badsnp) & grepl("^cg", rownames(Braw))
Braw <- Braw[indep, meta$sample]; ann_indep <- ann_full[indep,]; rm(x, ann_full)
cat("probes after data-independent filters:", nrow(Braw), "\n")

r0 <- readRDS("results/tcga_rna_paired.rds"); E <- r0$expr; pm <- r0$pm
f0_orig <- readRDS("results/feature20.rds"); f0_1pg <- readRDS("results/feature20_one_per_gene.rds")

# C13: Build per-gene promoter map directly from data-independent probes & expression gene symbols (no full-cohort missingness filter!)
tok <- strsplit(ann_indep$UCSC_RefGene_Group, ";"); gn <- strsplit(ann_indep$UCSC_RefGene_Name, ";")
stopifnot(all(lengths(tok) == lengths(gn)))
pr_indep <- unique(data.table(cpg=rep(rownames(ann_indep), lengths(tok)), gene=unlist(gn), grp=unlist(tok))[grp %in% c("TSS200","TSS1500","5'UTR","1stExon"), .(cpg, gene)])
pr_indep <- pr_indep[gene %in% rownames(E)]
cat("pre-filter data-independent per-gene promoter pairs:", nrow(pr_indep), "\n")

L <- strsplit(readLines("data/ref/h.all.v2026.1.Hs.symbols.gmt"), "\t"); gm <- lapply(L, function(z) z[-(1:2)]); names(gm) <- sapply(L, `[`, 1)
H5 <- c("HALLMARK_HYPOXIA","HALLMARK_INTERFERON_GAMMA_RESPONSE","HALLMARK_INFLAMMATORY_RESPONSE","HALLMARK_COMPLEMENT","HALLMARK_IL6_JAK_STAT3_SIGNALING")
ssr <- gsva(ssgseaParam(E, gm[H5], normalize=FALSE), verbose=FALSE) # per-sample statistic (normalize=FALSE avoids cohort-level leakage across folds)
mg <- fread("data/ref/mcp_genes.txt"); setnames(mg, c("sym","pop","entrez","ens"))
pops <- c("T cells","CD8 T cells","Cytotoxic lymphocytes","NK cells","B lineage","Monocytic lineage","Myeloid dendritic cells","Neutrophils","Endothelial cells","Fibroblasts")
mc <- MCPcounter.estimate(E, featuresType="HUGO_symbols", genes=data.frame(`HUGO symbols`=mg$sym, `Cell population`=mg$pop, check.names=FALSE))[pops,]
RAW <- rbind(ssr, mc)

resid_mat <- function(Y, X){ Y - t(X %*% qr.coef(qr(X), t(Y))) }
rowcor_sp <- function(A, Bm){ ra <- t(apply(A,1,rank)); rb <- t(apply(Bm,1,rank)); ra <- ra-rowMeans(ra); rb <- rb-rowMeans(rb); rowSums(ra*rb)/sqrt(rowSums(ra^2)*rowSums(rb^2)) }
rr <- function(a, b) residuals(lm(rank(a) ~ b))

pick_one_per_gene <- function(cand, st){
  used <- character(); keep <- integer()
  for (i in seq_len(nrow(cand))) {
    gs <- unique(st[cpg == cand$cpg[i]]$gene)
    if (!any(gs %in% used)) { keep <- c(keep, i); used <- c(used, gs) }
    if (length(keep) == 20L) break
  }
  cand[keep]
}
pick_matched_bg <- function(rk, st, ref_feat){
  pool <- rk[FDR<0.05 & abs(delta_beta)>=0.15 & !(cpg %in% st$cpg)]
  picked <- character()
  for (db in abs(ref_feat$delta_beta)) {
    avail <- pool[!(cpg %in% picked)]
    picked <- c(picked, avail$cpg[which.min(abs(abs(avail$delta_beta) - db))])
  }
  rk[match(picked, cpg)]
}

set.seed(20260822)
fold_res <- list(); pooled <- list(); sel_orig <- list(); sel_1pg <- list(); audit <- list()
fnames <- c("orig20", "one_per_gene20", "matched_bg20")
pm_g3_ids <- pm$PATIENT_ID[pm$grade == 3]

for (rep in 1:10) {
  fold <- integer(nrow(meta))
  for (g in levels(meta$idh)) { i <- which(meta$idh==g); fold[i] <- sample(rep(1:5, length.out=length(i))) }
  heldF <- setNames(lapply(fnames, function(x) setNames(rep(NA_real_, nrow(pm)), pm$PATIENT_ID)), fnames)
  heldS <- matrix(NA_real_, nrow(RAW), nrow(pm), dimnames=list(rownames(RAW), pm$PATIENT_ID))

  for (k in 1:5) {
    tr <- meta[fold!=k,]; te <- meta[fold==k,]
    keep <- rowMeans(is.na(Braw[, tr$sample])) <= 0.05
    B <- Braw[keep,]
    med <- matrixStats::rowMedians(B[, tr$sample], na.rm=TRUE)
    idx <- which(is.na(B), arr.ind=TRUE); B[idx] <- med[idx[,1]]
    M <- log2((B+1e-6)/(1-B+1e-6))

    d <- tr[tr$grade==3,]; d <- d[complete.cases(d[,c("age","sex","purity","mgmt")]),]
    X <- model.matrix(~idh+age+sex+purity+mgmt, d)
    tt <- topTable(eBayes(lmFit(M[,d$sample], X)), coef=2, number=Inf, sort.by="none")
    rk <- data.table(cpg=rownames(tt), FDR=tt$adj.P.Val, delta_beta=rowMeans(B[,d$sample[d$idh=="IDH-mutant"]]) - rowMeans(B[,d$sample[d$idh=="IDH-wildtype"]]))

    dp <- pm[pm$grade==3 & pm$PATIENT_ID %in% tr$PATIENT_ID & !is.na(pm$mgmt),]
    Xc <- model.matrix(~age+sex+mgmt, dp); id <- dp$PATIENT_ID; nn <- length(id); df_res <- nn - ncol(Xc) - 1L
    prk <- pr_indep[cpg %in% rownames(M)]
    uc <- unique(prk$cpg); ug <- unique(prk$gene)
    ME <- M[uc, dp$sample]; colnames(ME) <- id
    sdm <- matrixStats::rowSds(ME); sde <- matrixStats::rowSds(E[ug, id]); names(sdm) <- uc; names(sde) <- ug
    rho <- rowcor_sp(resid_mat(ME, Xc)[prk$cpg,], resid_mat(E[ug, id], Xc)[prk$gene,])
    rho[sdm[prk$cpg]==0 | sde[prk$gene]==0 | !is.finite(rho)] <- NA_real_
    p <- 2 * pt(-abs(rho * sqrt(df_res / pmax(1 - rho^2, 1e-15))), df_res)
    cpa <- data.table(prk, rho=rho, FDR=p.adjust(p, "BH"))
    st <- cpa[FDR<0.05 & abs(rho)>=0.30]

    cand <- rk[FDR<0.05 & abs(delta_beta)>=0.15 & cpg %in% st$cpg][order(FDR, -abs(delta_beta), cpg)]
    e_orig <- cand[1:20]
    e_1pg  <- pick_one_per_gene(cand, st)
    e_bg   <- pick_matched_bg(rk, st, e_1pg)
    feats <- list(orig20=e_orig, one_per_gene20=e_1pg, matched_bg20=e_bg)

    tp <- pm[pm$PATIENT_ID %in% te$PATIENT_ID,]
    tp3 <- tp[tp$grade == 3,]
    trp <- pm$PATIENT_ID[pm$PATIENT_ID %in% tr$PATIENT_ID]
    Sz <- (RAW[, tp$PATIENT_ID, drop=FALSE] - rowMeans(RAW[, trp, drop=FALSE])) / matrixStats::rowSds(RAW[, trp, drop=FALSE])
    heldS[, tp$PATIENT_ID] <- Sz

    for (fn in fnames) {
      ef_ <- feats[[fn]]
      f_all <- colMeans(sign(ef_$delta_beta) * B[ef_$cpg, tp$sample, drop=FALSE]); names(f_all) <- tp$PATIENT_ID
      ftr <- colMeans(sign(ef_$delta_beta) * B[ef_$cpg, pm$sample[match(trp, pm$PATIENT_ID)], drop=FALSE])
      heldF[[fn]][tp$PATIENT_ID] <- (f_all - mean(ftr)) / sd(ftr)

      for (pop_lbl in c("all216", "g3_171")) {
        tsub <- if (pop_lbl == "all216") tp else tp3
        fv <- f_all[tsub$PATIENT_ID]
        fold_res[[length(fold_res)+1]] <- data.table(
          rep=rep, fold=k, feature=fn, population=pop_lbl, n_test=nrow(tsub), score=rownames(RAW),
          rho=sapply(rownames(RAW), function(s) cor(fv, RAW[s, tsub$PATIENT_ID], method="spearman")),
          rho_adj=sapply(rownames(RAW), function(s) cor(rr(fv, tsub$idh), rr(RAW[s, tsub$PATIENT_ID], tsub$idh)))
        )
      }
    }
    sel_orig[[length(sel_orig)+1]] <- data.table(rep=rep, fold=k, cpg=e_orig$cpg)
    sel_1pg[[length(sel_1pg)+1]]   <- data.table(rep=rep, fold=k, cpg=e_1pg$cpg)
    audit[[length(audit)+1]] <- data.table(
      rep=rep, fold=k, n_train=nrow(tr), n_test=nrow(te),
      probes_after_training_filter=sum(keep), promoter_pairs_in_fold=nrow(prk),
      train_dmp_n=nrow(d), train_pairs_n=nn, test_paired_all=nrow(tp), test_paired_g3=nrow(tp3),
      overlap_orig20=sum(e_orig$cpg %in% f0_orig$cpg),
      overlap_one_per_gene20=sum(e_1pg$cpg %in% f0_1pg$cpg)
    )
  }
  for (fn in fnames) {
    for (pop_lbl in c("all216", "g3_171")) {
      ids <- if (pop_lbl == "all216") pm$PATIENT_ID else pm_g3_ids
      idhv <- pm$idh[match(ids, pm$PATIENT_ID)]
      pooled[[length(pooled)+1]] <- data.table(
        rep=rep, feature=fn, population=pop_lbl, score=rownames(RAW),
        rho_pooled=sapply(rownames(RAW), function(s) cor(heldF[[fn]][ids], heldS[s, ids], method="spearman")),
        rho_pooled_adj=sapply(rownames(RAW), function(s) cor(rr(heldF[[fn]][ids], idhv), rr(heldS[s, ids], idhv)))
      )
    }
  }
  cat("rep", rep, "done\n")
}

fr <- rbindlist(fold_res)
zc <- function(r, n) tanh(sum((n - 3) * atanh(pmin(pmax(r, -0.999999), 0.999999))) / sum(n - 3))
cv_all <- merge(fr[, .(rho=zc(rho, n_test), rho_adj=zc(rho_adj, n_test)), by=.(rep, feature, population, score)],
                rbindlist(pooled), by=c("rep","feature","population","score"))
fwrite(cv_all, "results/feature20_cv_full.tsv", sep="\t")
fwrite(cv_all[feature=="orig20" & population=="all216"], "results/feature20_cv.tsv", sep="\t")
fwrite(fr[feature=="orig20" & population=="all216"], "results/feature20_cv_by_fold.tsv", sep="\t")

au <- rbindlist(audit); fwrite(au, "results/feature20_cv_audit.tsv", sep="\t")
sl_o <- rbindlist(sel_orig); sl_1 <- rbindlist(sel_1pg)
fwrite(sl_o[, .(n_training_sets=.N), by=cpg][order(-n_training_sets)], "results/feature20_cv_selection_frequency.tsv", sep="\t")
fwrite(sl_1[, .(n_training_sets=.N), by=cpg][order(-n_training_sets)], "results/feature20_cv_1pg_selection_frequency.tsv", sep="\t")

cv_sum <- cv_all[, .(
  foldwise=round(median(rho),3), lo=round(min(rho),3), hi=round(max(rho),3),
  foldwise_adj=round(median(rho_adj),3), lo_adj=round(min(rho_adj),3), hi_adj=round(max(rho_adj),3),
  pooled=round(median(rho_pooled),3), pooled_adj=round(median(rho_pooled_adj),3)
), by=.(feature, population, score)]
fwrite(cv_sum, "results/feature20_cv_summary.tsv", sep="\t")
options(width=220)
print(cv_sum[grepl("^HALLMARK_", score)][order(population, score, feature)])
cat("orig20 distinct CpGs:", uniqueN(sl_o$cpg), "| mean overlap:", round(mean(au$overlap_orig20),2),
    "| 1-per-gene distinct CpGs:", uniqueN(sl_1$cpg), "| mean overlap:", round(mean(au$overlap_one_per_gene20),2),
    "| probes retained range:", range(au$probes_after_training_filter), "\n")
