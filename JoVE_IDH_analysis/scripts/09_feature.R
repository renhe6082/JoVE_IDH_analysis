suppressMessages({library(data.table); library(limma)})
q <- readRDS("results/tcga_qc.rds"); B <- q$beta; meta <- q$meta; ann <- q$ann
x <- readRDS("results/tcga_rna_paired.rds"); E <- x$expr; pm <- x$pm
sc <- readRDS("results/scores.rds"); S <- sc$S; fam <- sc$fam
r <- readRDS("results/dmp_g3_full.rds")$res; cp <- readRDS("results/couple_g3.rds")

pick20 <- function(r, cp, mode="any", one_per_gene=FALSE){
  st <- if (mode=="inv") cp[FDR<0.05 & rho<=-0.30] else cp[FDR<0.05 & abs(rho)>=0.30]
  e <- r[FDR<0.05 & abs(delta_beta)>=0.15 & cpg %in% st$cpg][order(FDR, -abs(delta_beta), cpg)]
  if (!one_per_gene) return(e[1:20])
  used <- character(); keep <- integer()
  for (i in seq_len(nrow(e))) {
    gs <- unique(st[cpg == e$cpg[i]]$gene)
    if (!any(gs %in% used)) { keep <- c(keep, i); used <- c(used, gs) }
    if (length(keep) == 20L) break
  }
  e[keep]
}
# Matched IDH-associated background score: 20 effect-filtered DMPs NOT in strong promoter coupling, matched by |delta-beta|
pick_matched_bg <- function(r, cp, ref_feat){
  st <- cp[FDR<0.05 & abs(rho)>=0.30]
  pool <- r[FDR<0.05 & abs(delta_beta)>=0.15 & !(cpg %in% st$cpg)]
  picked <- character()
  for (db in abs(ref_feat$delta_beta)) {
    avail <- pool[!(cpg %in% picked)]
    picked <- c(picked, avail$cpg[which.min(abs(abs(avail$delta_beta) - db))])
  }
  r[match(picked, cpg)]
}

f_orig <- pick20(r, cp, "any", one_per_gene=FALSE)
f_1pg  <- pick20(r, cp, "any", one_per_gene=TRUE)
f_bg   <- pick_matched_bg(r, cp, f_1pg)
saveRDS(f_orig, "results/feature20.rds")
saveRDS(f_1pg, "results/feature20_one_per_gene.rds")
saveRDS(f_bg, "results/feature20_matched_bg.rds")
cat("orig20:", paste(f_orig$cpg, collapse=","), "\n")
cat("one_per_gene20:", paste(f_1pg$cpg, collapse=","), "\n")
cat("matched_bg20:", paste(f_bg$cpg, collapse=","), "\n")

bw <- function(rho, n){ se <- sqrt((1+rho^2/2)/(n-3)); tanh(atanh(rho)+c(-1,1)*qnorm(.975)*se) }
rr <- function(a, b) residuals(lm(rank(a) ~ b))
rr_cov <- function(a, d, form) residuals(lm(update(form, rank_a ~ .), data=transform(d, rank_a=rank(a))))

assoc_table <- function(feat, sub_pm, tag){
  sco <- colMeans(sign(feat$delta_beta) * B[feat$cpg, sub_pm$sample, drop=FALSE])
  z <- as.numeric(scale(sco)); n <- nrow(sub_pm)
  out <- rbindlist(lapply(seq_len(nrow(S)), function(i){
    y <- S[i, sub_pm$PATIENT_ID]
    rho <- cor(z, y, method="spearman"); ci <- bw(rho, n); p <- cor.test(z, y, method="spearman", exact=FALSE)$p.value
    pr_ <- cor(rr(z, sub_pm$idh), rr(y, sub_pm$idh)); tp <- pr_*sqrt((n-3)/(1-pr_^2)); pp <- 2*pt(-abs(tp), n-3)
    cip <- tanh(atanh(pr_)+c(-1,1)*qnorm(.975)*sqrt((1+pr_^2/2)/(n-4)))
    m <- sub_pm$idh=="IDH-mutant"; rm_ <- cor(z[m], y[m], method="spearman"); rw <- cor(z[!m], y[!m], method="spearman")
    data.table(feature=tag, n=n, score=rownames(S)[i], fam=fam[i],
      rho=rho, lo=ci[1], hi=ci[2], P=p,
      rho_idhadj=pr_, lo_adj=cip[1], hi_adj=cip[2], P_adj=pp,
      rho_mut=rm_, lo_mut=bw(rm_,sum(m))[1], hi_mut=bw(rm_,sum(m))[2], P_mut=cor.test(z[m],y[m],method="spearman",exact=FALSE)$p.value,
      rho_wt=rw, lo_wt=bw(rw,sum(!m))[1], hi_wt=bw(rw,sum(!m))[2], P_wt=cor.test(z[!m],y[!m],method="spearman",exact=FALSE)$p.value)
  }))
  out[, FDR := p.adjust(P,"BH"), by=fam][, FDR_adj := p.adjust(P_adj,"BH"), by=fam][, FDR_mut := p.adjust(P_mut,"BH"), by=fam][, FDR_wt := p.adjust(P_wt,"BH"), by=fam]
  out
}

pm_g3 <- pm[pm$grade==3,]
# Primary full-sample table (all 216 paired + grade-3 171 + 1-per-gene + matched background)
a_orig216 <- assoc_table(f_orig, pm, "orig20_all216")
a_orig171 <- assoc_table(f_orig, pm_g3, "orig20_g3_171")
a_1pg216  <- assoc_table(f_1pg, pm, "one_per_gene20_all216")
a_1pg171  <- assoc_table(f_1pg, pm_g3, "one_per_gene20_g3_171")
a_bg216   <- assoc_table(f_bg, pm, "matched_bg20_all216")
a_bg171   <- assoc_table(f_bg, pm_g3, "matched_bg20_g3_171")

# Primary Figure 4c source (now grade-3 171 primary + keep all216 in sensitivity table)
fwrite(a_orig171, "results/feature20_assoc_g3.tsv", sep="\t")
fwrite(a_orig216, "results/feature20_assoc.tsv", sep="\t")
fwrite(rbind(a_orig171, a_1pg171, a_bg171, a_orig216, a_1pg216, a_bg216), "results/feature20_sensitivity_assoc.tsv", sep="\t")

# C22: Grade-3 purity sensitivity of the 20-CpG feature correlations in n = 144 (without vs with purity)
pm_g3p <- pm[pm$grade==3 & !is.na(pm$purity) & !is.na(pm$mgmt) & !is.na(pm$age) & !is.na(pm$sex),]
sco144 <- colMeans(sign(f_orig$delta_beta) * B[f_orig$cpg, pm_g3p$sample, drop=FALSE])
sco144_1pg <- colMeans(sign(f_1pg$delta_beta) * B[f_1pg$cpg, pm_g3p$sample, drop=FALSE])
n144 <- nrow(pm_g3p)
pur_feat <- rbindlist(lapply(list(list(nm="orig20", sc=sco144), list(nm="one_per_gene20", sc=sco144_1pg)), function(obj){
  rbindlist(lapply(seq_len(nrow(S)), function(i){
    y <- S[i, pm_g3p$PATIENT_ID]
    r0 <- cor(rr_cov(obj$sc, pm_g3p, ~ idh + age + sex + mgmt), rr_cov(y, pm_g3p, ~ idh + age + sex + mgmt))
    r1 <- cor(rr_cov(obj$sc, pm_g3p, ~ idh + age + sex + mgmt + purity), rr_cov(y, pm_g3p, ~ idh + age + sex + mgmt + purity))
    p0 <- 2*pt(-abs(r0*sqrt((n144-6)/(1-r0^2))), n144-6)
    p1 <- 2*pt(-abs(r1*sqrt((n144-7)/(1-r1^2))), n144-7)
    data.table(feature=obj$nm, n=n144, score=rownames(S)[i], fam=fam[i],
               rho_idhadj_nopurity=round(r0,3), P_nopurity=signif(p0,3),
               rho_idhadj_withpurity=round(r1,3), P_withpurity=signif(p1,3))
  }))
}))
pur_feat[, FDR_nopurity := signif(p.adjust(P_nopurity, "BH"), 3), by=.(feature, fam)]
pur_feat[, FDR_withpurity := signif(p.adjust(P_withpurity, "BH"), 3), by=.(feature, fam)]
fwrite(pur_feat, "results/feature20_g3_purity_sensitivity.tsv", sep="\t")

options(width=220)
print(rbind(a_orig171, a_1pg171, a_bg171)[fam=="Hallmark", .(feature, score=sub("HALLMARK_","",score), rho=round(rho,3), rho_idhadj=round(rho_idhadj,3), FDR_adj=signif(FDR_adj,3), rho_mut=round(rho_mut,3), rho_wt=round(rho_wt,3))])
print(pur_feat[fam=="Hallmark"])
