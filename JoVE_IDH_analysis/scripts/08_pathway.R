suppressMessages({library(data.table); library(limma); library(GSVA); library(MCPcounter)})
x <- readRDS("results/tcga_rna_paired.rds"); E <- x$expr; pm <- x$pm
gm <- lapply(strsplit(readLines("data/ref/h.all.v2026.1.Hs.symbols.gmt"), "\t"), function(z) z[-(1:2)])
names(gm) <- sapply(strsplit(readLines("data/ref/h.all.v2026.1.Hs.symbols.gmt"), "\t"), `[`, 1)
H5 <- c("HALLMARK_HYPOXIA","HALLMARK_INTERFERON_GAMMA_RESPONSE","HALLMARK_INFLAMMATORY_RESPONSE","HALLMARK_COMPLEMENT","HALLMARK_IL6_JAK_STAT3_SIGNALING")
ss <- gsva(ssgseaParam(E, gm[H5], normalize=TRUE), verbose=FALSE); HZ <- t(scale(t(ss)))
mg <- fread("data/ref/mcp_genes.txt"); setnames(mg, c("sym","pop","entrez","ens"))
pops <- c("T cells","CD8 T cells","Cytotoxic lymphocytes","NK cells","B lineage","Monocytic lineage","Myeloid dendritic cells","Neutrophils","Endothelial cells","Fibroblasts")
print(mg[pop %in% pops, .(n=.N, matched=sum(sym %in% rownames(E))), by=pop])
mc <- MCPcounter.estimate(E, featuresType="HUGO_symbols", genes=data.frame(`HUGO symbols`=mg$sym, `Cell population`=mg$pop, check.names=FALSE))
MZ <- t(scale(t(mc[pops,])))
S <- rbind(HZ, MZ); fam <- rep(c("Hallmark","MCP"), c(5,10)); saveRDS(list(S=S, fam=fam), "results/scores.rds")

mod <- function(d, form, tag){
  d <- d[complete.cases(d[,all.vars(form)]),]
  o <- rbindlist(lapply(rownames(S), function(k){
    d$y <- S[k, d$PATIENT_ID]; f <- lm(update(form, y ~ .), d)
    ci <- confint(f)["idhIDH-mutant",]; cf <- summary(f)$coef["idhIDH-mutant",]
    data.table(score=k, est=cf[1], lo=ci[1], hi=ci[2], P=cf[4], n=nrow(d))
  }))
  o$fam <- fam; o[, FDR := p.adjust(P,"BH"), by=fam]; o$model <- tag; o
}
# C12: Grade 3 (n = 171) is PRIMARY; Grades 3-4 (n = 213) is SECONDARY sensitivity
r3  <- mod(pm[pm$grade==3,], ~ idh + age + sex + mgmt, "g3")
r34 <- mod(pm, ~ idh + gradef + age + sex + mgmt, "g34")
# C22: Grade-3 purity sensitivity in n = 144 grade-3 complete cases with purity, plus mixed-grade n = 185
pp3 <- pm[pm$grade==3 & !is.na(pm$purity),]
rp3_0 <- mod(pp3, ~ idh + age + sex + mgmt, "g3_purity_subset_nopurity")
rp3_1 <- mod(pp3, ~ idh + age + sex + mgmt + purity, "g3_purity_subset_withpurity")
pp34 <- pm[!is.na(pm$purity),]
rp34_0 <- mod(pp34, ~ idh + gradef + age + sex + mgmt, "g34_purity_subset_nopurity")
rp34_1 <- mod(pp34, ~ idh + gradef + age + sex + mgmt + purity, "g34_purity_subset_withpurity")

all <- rbind(r3, r34, rp3_0, rp3_1, rp34_0, rp34_1)
fwrite(all, "results/score_models.tsv", sep="\t")
options(width=200)
print(all[, .(model, score=sub("HALLMARK_","",score), est=round(est,3), lo=round(lo,3), hi=round(hi,3), P=signif(P,3), FDR=signif(FDR,3), n)])
