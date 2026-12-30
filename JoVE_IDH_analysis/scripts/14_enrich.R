suppressMessages({library(data.table); library(fgsea); library(missMethyl); library(org.Hs.eg.db)})
q <- readRDS("results/tcga_qc.rds"); ann <- q$ann; r <- readRDS("results/dmp_g3_full.rds")$res
L <- strsplit(readLines("data/ref/h.all.v2026.1.Hs.symbols.gmt"), "\t"); gm <- lapply(L, function(z) z[-(1:2)]); names(gm) <- sapply(L, `[`, 1)
cat("FDR exactly zero:", sum(r$FDR==0), " min FDR", min(r$FDR), "\n")
st <- sign(r$delta_beta) * -log10(r$FDR); g <- strsplit(ann[r$cpg, "UCSC_RefGene_Name"], ";")
dt <- data.table(cpg=rep(r$cpg, lengths(g)), gene=unlist(g), st=rep(st, lengths(g))); dt <- unique(dt)[order(gene, -abs(st), cpg)]; rk <- dt[!duplicated(gene)]
v <- setNames(rk$st, rk$gene)
cat("ranked genes:", length(v), "| positive:", sum(v > 0), sprintf("(%.1f%%)", 100*mean(v > 0)), "| negative:", sum(v < 0), sprintf("(%.1f%%)", 100*mean(v < 0)), "\n")

fg_warns <- character()
set.seed(20260822)
fg <- withCallingHandlers(
  fgseaMultilevel(gm, v, minSize=10, maxSize=500, eps=0, nproc=1),
  warning = function(w){ fg_warns <<- c(fg_warns, conditionMessage(w)); invokeRestart("muffleWarning") }
)
fg <- as.data.table(fg)
cat("fgsea warnings:\n"); if (length(fg_warns)) cat(paste0("  - ", fg_warns), sep="\n")
cat("sets submitted:", nrow(fg), "| sets with finite NES/pval (BH denominator):", sum(!is.na(fg$pval)), "| sets with NA:", sum(is.na(fg$pval)), "| padj < 0.05:", sum(fg$padj < 0.05, na.rm=TRUE), "\n")
# Verify BH adjustment matches p.adjust(pval, 'BH') across finite sets
stopifnot(max(abs(fg$padj[!is.na(fg$pval)] - p.adjust(fg$pval[!is.na(fg$pval)], "BH"))) < 1e-12)

# Targeted check on HALLMARK_MYC_TARGETS_V2 with nPermSimple = 10000
na_sets <- fg[is.na(pval)]$pathway
check_10k <- if (length(na_sets) > 0) {
  set.seed(20260822)
  as.data.table(suppressWarnings(fgseaMultilevel(gm[na_sets], v, minSize=10, maxSize=500, eps=0, nPermSimple=10000, nproc=1)))
} else NULL
if (!is.null(check_10k)) {
  cat("Targeted nPermSimple=10000 check for NA set(s):\n")
  print(check_10k[, .(pathway, size, ES, NES, pval, padj)])
}

fg[, dir := ifelse(is.na(NES), "non-estimable", ifelse(NES>0,"hyper","hypo"))]
fg[, FDR_dir := NA_real_]; fg[!is.na(pval), FDR_dir := p.adjust(pval,"BH"), by=dir]
audit_fg <- data.table(
  ranked_genes = length(v),
  positive_genes = sum(v > 0),
  negative_genes = sum(v < 0),
  pct_positive = round(100 * mean(v > 0), 2),
  sets_submitted = nrow(fg),
  sets_finite_bh_denom = sum(!is.na(fg$pval)),
  sets_na = sum(is.na(fg$pval)),
  na_pathway = paste(na_sets, collapse=";"),
  na_pathway_size = if (length(na_sets)) fg[pathway == na_sets[1]]$size else NA_integer_,
  na_pathway_ES = if (length(na_sets)) round(fg[pathway == na_sets[1]]$ES, 4) else NA_real_,
  na_remains_at_nPermSimple_10000 = if (!is.null(check_10k)) all(is.na(check_10k$pval)) else FALSE,
  significant_fdr_lt_0_05 = sum(fg$padj < 0.05, na.rm=TRUE),
  warnings = paste(gsub("[\r\n]+", " ", fg_warns), collapse=" | ")
)
fwrite(audit_fg, "results/hallmark_fgsea_audit.tsv", sep="\t")

H5 <- c("HALLMARK_HYPOXIA","HALLMARK_INTERFERON_GAMMA_RESPONSE","HALLMARK_INFLAMMATORY_RESPONSE","HALLMARK_COMPLEMENT","HALLMARK_IL6_JAK_STAT3_SIGNALING")
options(width=200); print(fg[order(pval), .(pathway=sub("HALLMARK_","",pathway), size, ES=round(ES,3), NES=round(NES,3), P=signif(pval,3), FDR49=signif(padj,3), FDR_dir=signif(FDR_dir,3))][1:50])
fg$leadingEdge <- sapply(fg$leadingEdge, paste, collapse=";"); fwrite(fg, "results/SuppTable2_hallmark_fgsea_all50.tsv", sep="\t")

# gsameth with probe-number adjustment
ent <- suppressMessages(lapply(gm, function(s) na.omit(mapIds(org.Hs.eg.db, s, "ENTREZID", "SYMBOL"))))
for (d in c("hyper","hypo")) {
  sig <- if (d=="hyper") r[FDR<0.05 & delta_beta>=0.15]$cpg else r[FDR<0.05 & delta_beta<=-0.15]$cpg
  gs <- gsameth(sig.cpg=sig, all.cpg=r$cpg, collection=ent, array.type="450K", prior.prob=TRUE, plot.bias=FALSE)
  gs$set <- rownames(gs); gs <- as.data.table(gs)[order(P.DE)]
  cat("gsameth", d, ": sets FDR<0.05:", sum(gs$FDR<0.05), "\n")
  print(gs[set %in% H5 | FDR<0.05, .(set=sub("HALLMARK_","",set), N, DE, P=signif(P.DE,3), FDR=signif(FDR,3))])
  fwrite(gs, sprintf("results/hallmark_gsameth_%s.tsv", d), sep="\t")
}
