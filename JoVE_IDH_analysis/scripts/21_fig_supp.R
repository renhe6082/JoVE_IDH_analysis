# Supplementary Figures 8, 10, 11, 12, 13 (R3: SuppFigure14 unexecuted cfDNA pilot removed per C30;
# SuppFigure8 expanded with matched CpG-transcript scatter plots split by IDH status per C21;
# SuppFigure10a-b wrapped labels & staggered percentages + 3,416-site matched points per C25;
# SuppFigure11b distinct random-set vs bootstrap intervals per C27; SuppFigure12 includes CGGA WT stratum per C18)
suppressMessages({library(data.table); library(ggplot2); library(patchwork); library(pROC); library(survival)})
MUT <- "#2166AC"; WT <- "#E08214"; cols <- c("IDH-mutant"=MUT, "IDH-wildtype"=WT)
th <- theme_classic(base_size=7, base_family="Helvetica") + theme(strip.background=element_blank(), strip.text=element_text(size=6.5, face="bold"), legend.key.size=unit(3,"mm"), axis.text=element_text(colour="black")); theme_set(th)
tg <- function(p) p + plot_annotation(tag_levels="a") & theme(plot.tag=element_text(size=10, face="bold"))
sv <- function(p, n, w, h){ ggsave(sprintf("figures/%s.pdf", n), p, width=w, height=h, units="mm", device=cairo_pdf); ggsave(sprintf("figures/%s.png", n), p, width=w, height=h, units="mm", dpi=400); ggsave(sprintf("figures/%s.tiff", n), p, width=w, height=h, units="mm", dpi=300, compression="lzw") }
src <- function(d, n) fwrite(d, sprintf("figures/source_data/%s.tsv", n), sep="\t")
cn <- c(GSE123678="GSE123678", GSE58218="GSE58218", CGGA="CGGA methylation-159")
cn_wrap <- c("GSE123678"="GSE123678", "GSE58218"="GSE58218", "CGGA methylation-159"="CGGA\nmethylation-159")
q <- readRDS("results/tcga_qc.rds"); meta <- as.data.table(q$meta); ann <- q$ann; ext <- readRDS("results/external_scored.rds")

## ---------------- S8 (C10 per-gene promoter pairs + C21 matched CpG-transcript scatter plots split by IDH!)
c3 <- readRDS("results/couple_g3.rds"); c34 <- readRDS("results/couple_g34.rds")
h <- c3[is.finite(rho), .N, by=.(bin=round(rho/0.02)*0.02)]; src(h, "SuppFig8a")
a <- ggplot(h, aes(bin, N)) + geom_col(width=0.02, fill="grey50") + geom_vline(xintercept=c(-0.3,0.3), linetype=2, linewidth=0.2) + labs(x="Grade-3 residual Spearman rho", y="Probe-gene pairs")
b2 <- data.table(g3=c3$rho, g34=c34$rho, s=(c3$FDR<0.05 & abs(c3$rho)>=0.3) & (c34$FDR<0.05 & abs(c34$rho)>=0.3))[is.finite(g3) & is.finite(g34)]
bb <- b2[, .(N=.N, strong=mean(s)), by=.(x=round(g3/0.04)*0.04, y=round(g34/0.04)*0.04)]; src(bb, "SuppFig8b")
b <- ggplot(bb, aes(x, y)) + geom_tile(aes(fill=log10(N))) + geom_tile(data=bb[strong>0.5], fill=NA, colour="#B2182B", linewidth=0.15) + scale_fill_gradient(low="grey92", high="grey10", name="log10(pairs)") + geom_abline(linetype=2, linewidth=0.2) + coord_equal() + labs(x="Grade-3 rho", y="Grades 3-4 rho (grade-adjusted)")
ni <- sum(c3$FDR<0.05 & c3$rho<=-0.30, na.rm=TRUE); np_ <- sum(c3$FDR<0.05 & c3$rho>=0.30, na.rm=TRUE); nf <- sum(is.finite(c3$rho)); cl <- data.table(class=c("Strong inverse","Strong positive","Other finite","Not estimable"), n=c(ni, np_, nf-ni-np_, nrow(c3)-nf)); cl[, class := factor(class, levels=class)]; src(cl, "SuppFig8c")
c_ <- ggplot(cl, aes(class, n, fill=class)) + geom_col(width=0.7) + geom_text(aes(label=format(n, big.mark=",")), vjust=-0.3, size=1.9) + scale_fill_manual(values=c("#2166AC","#B2182B","grey70","grey90"), guide="none") + scale_y_continuous(expand=expansion(mult=c(0,0.12)), labels=scales::comma) + labs(x=NULL, y=sprintf("Pairs (of %s candidates;\nBH denominator %s)", format(nrow(c3), big.mark=","), format(nf, big.mark=","))) + theme(axis.text.x=element_text(angle=20, hjust=1))
g <- strsplit(ann$UCSC_RefGene_Name, ";"); rows <- unique(data.table(cpg=rep(rownames(ann), lengths(g)), gene=unlist(g)))
r <- readRDS("results/dmp_g3_full.rds")$res; mem <- readRDS("results/dmr_member_cpgs.rds"); de <- readRDS("results/de_g3.rds"); rp_rna <- readRDS("results/tcga_rna_paired.rds"); E <- rp_rna$expr; pm_rna <- rp_rna$pm
L <- strsplit(readLines("data/ref/h.all.v2026.1.Hs.symbols.gmt"), "\t"); gm <- lapply(L, function(z) z[-(1:2)]); names(gm) <- sapply(L, `[`, 1); pg <- unique(unlist(gm[c("HALLMARK_HYPOXIA","HALLMARK_INTERFERON_GAMMA_RESPONSE","HALLMARK_INFLAMMATORY_RESPONSE","HALLMARK_COMPLEMENT","HALLMARK_IL6_JAK_STAT3_SIGNALING")]))
eff <- r[FDR<0.05 & abs(delta_beta)>=0.15]$cpg; strong <- c3[FDR<0.05 & abs(rho)>=0.3, paste(cpg, gene)]; deg <- rownames(de)[de$adj.P.Val<0.05]
ev <- data.table(evidence=c("Effect-filtered DMP","Retained-DMR member","Gene differentially expressed (FDR < 0.05)","Gene in the five Hallmark sets","Strong promoter coupling","Gene absent from expression matrix"),
  pct=100*c(mean(rows$cpg %in% eff), mean(rows$cpg %in% mem), mean(rows$gene %in% deg), mean(rows$gene %in% pg), mean(paste(rows$cpg, rows$gene) %in% strong), mean(!(rows$gene %in% rownames(E))))); ev[, evidence := factor(evidence, levels=rev(evidence))]; cat("candidate rows", nrow(rows), "\n"); src(ev, "SuppFig8d")
d_ <- ggplot(ev, aes(pct, evidence)) + geom_col(width=0.7, fill="grey45") + geom_text(aes(label=sprintf("%.1f%%", pct)), hjust=-0.1, size=1.9) + scale_x_continuous(expand=expansion(mult=c(0,0.22))) + labs(x=sprintf("Share of %s candidate probe-gene rows (%%)", format(nrow(rows), big.mark=",")), y=NULL)

# Panels e-h (C21): 4 exemplar matched CpG-transcript scatter plots split by IDH status in grade 3 (n = 171)
tp_ex <- fread("results/program_coupling_top_pairs.tsv")
# Pick 4 distinct genes across Complement, Hypoxia, Interferon-gamma, Inflammatory/IL6
picked_ex <- rbindlist(lapply(c("COMPLEMENT","HYPOXIA","INTERFERON_GAMMA_RESPONSE","INFLAMMATORY_RESPONSE"), function(p_nm){
  tp_ex[program == p_nm][1]
}))
# Ensure unique genes (if any overlap across programs, pick next distinct gene)
for (idx_p in 2:nrow(picked_ex)) {
  if (picked_ex$gene[idx_p] %in% picked_ex$gene[1:(idx_p-1)]) {
    cand_p <- tp_ex[program == picked_ex$program[idx_p] & !(gene %in% picked_ex$gene[1:(idx_p-1)])]
    if (nrow(cand_p) > 0) picked_ex[idx_p] <- cand_p[1]
  }
}
d3_rna <- pm_rna[pm_rna$grade == 3 & complete.cases(pm_rna[, c("idh","age","sex","mgmt")]),]
B_all <- q$beta
sc_dt <- rbindlist(lapply(seq_len(nrow(picked_ex)), function(k){
  cc <- picked_ex$cpg[k]; gg <- picked_ex$gene[k]
  p_lbl <- c(COMPLEMENT="Complement", HYPOXIA="Hypoxia", INTERFERON_GAMMA_RESPONSE="IFN-gamma", INFLAMMATORY_RESPONSE="Inflammatory")[picked_ex$program[k]]
  data.table(
    panel = sprintf("%s: %s (%s)\nmut rho=%.2f, wt rho=%.2f", p_lbl, gg, cc, picked_ex$rho_mut[k], picked_ex$rho_wt[k]),
    program = p_lbl, cpg = cc, gene = gg, PATIENT_ID = d3_rna$PATIENT_ID,
    idh = as.character(d3_rna$idh),
    beta = as.numeric(B_all[cc, d3_rna$sample]),
    expr = as.numeric(E[gg, d3_rna$PATIENT_ID])
  )
}))
sc_dt[, panel := factor(panel, levels=unique(panel))]
src(sc_dt, "SuppFig8e")
e_sc <- ggplot(sc_dt, aes(beta, expr, colour=idh)) +
  geom_point(size=0.65, alpha=0.65) +
  geom_smooth(method="lm", se=FALSE, linewidth=0.45) +
  facet_wrap(~panel, nrow=1, scales="free") +
  scale_colour_manual(values=cols, name=NULL) +
  labs(x="Promoter CpG beta value (grade 3, n = 171)", y="Gene expression (log2 RSEM)") +
  theme(legend.position="top", strip.text=element_text(size=5.3), axis.text=element_text(size=5.5))

sv(((a | b) / (c_ | d_) / e_sc + plot_layout(heights=c(1, 1, 1.05)) + plot_annotation(tag_levels="a")) & theme(plot.tag=element_text(size=10, face="bold")), "SuppFigure8", 180, 205)

## ---------------- S10 (C25: wrapped cohort names, staggered percentage labels, and exact 3,416-site matched overlay!)
rp <- readRDS("results/external_dmp_effects.rds")
rep_sum <- fread("results/external_dmp_replication_summary.tsv")
cv <- rp[, .(pct=100*.N/64839, n=.N), by=cohort]; cv[, cohort := factor(cn[cohort], levels=cn)]; src(cv, "SuppFig10a")
a <- ggplot(cv, aes(cohort, pct)) + geom_col(width=0.58, fill="grey45") +
  geom_text(aes(label=sprintf("%.2f%%\n(%s)", pct, format(n, big.mark=","))), vjust=-0.2, size=1.85, lineheight=0.9) +
  scale_y_continuous(limits=c(0,122), breaks=seq(0,100,25)) +
  scale_x_discrete(labels=cn_wrap) +
  labs(x=NULL, y="Coverage of 64,839 discovery DMPs (%)") + theme(axis.text.x=element_text(size=5.5))

cc <- rbind(rp[, .(dir="Overall", tested=.N, conc=sum(sign(d)==sign(disc))), by=cohort],
            rp[, .(tested=.N, conc=sum(sign(d)==sign(disc))), by=.(cohort, dir=ifelse(disc>0,"Hypermethylated","Hypomethylated"))])
cc[, pct := 100*conc/tested][, cohort := factor(cn[cohort], levels=cn)][, dir := factor(dir, levels=c("Overall","Hypermethylated","Hypomethylated"))]
# C25: stagger y-offset of percentage labels so adjacent 99.1/99.1/97.6 and 100/100/99.6 labels never overlap
cc[, lab_y := pct + ifelse(dir=="Overall", 4.5, ifelse(dir=="Hypermethylated", 11.0, 4.5))]
src(cc, "SuppFig10b")
b <- ggplot(cc, aes(cohort, pct, fill=dir)) + geom_col(position=position_dodge(0.82), width=0.74) +
  geom_hline(yintercept=50, linetype=2, linewidth=0.2) +
  geom_text(aes(y=lab_y, label=sprintf("%.1f", pct)), position=position_dodge(0.82), size=1.65) +
  scale_fill_manual(values=c(Overall="grey45", Hypermethylated="#B2182B", Hypomethylated="#2166AC"), name="Discovery direction") +
  scale_y_continuous(limits=c(0,118), breaks=seq(0,100,25)) +
  scale_x_discrete(labels=cn_wrap) +
  labs(x=NULL, y="Direction concordance (%)") + guides(fill=guide_legend(nrow=2, title.position="top")) + theme(legend.position="top", axis.text.x=element_text(size=5.5), legend.text=element_text(size=5.2), legend.title=element_text(size=5.5))

ce <- copy(rep_sum)[, cohort_lbl := cn[cohort]][, scope_short := ifelse(grepl("3,416", scope), "Shared 3,416 DMPs", "All available DMPs")]
src(ce, "SuppFig10c")
c_ <- ggplot(ce, aes(pct, rho, shape=scope_short)) +
  geom_point(size=2.0, colour="black", fill="white") +
  geom_text(data=ce[scope_short=="All available DMPs"], aes(label=cohort_lbl), vjust=-1.1, size=1.75) +
  scale_shape_manual(values=c("All available DMPs"=16, "Shared 3,416 DMPs"=23), name=NULL) +
  scale_x_continuous(limits=c(58,108)) + scale_y_continuous(limits=c(-0.1,1.08)) +
  labs(x="Direction concordance (%)", y="Spearman rho of effects") + theme(legend.position=c(0.38, 0.88), legend.background=element_rect(fill="white", colour=NA), legend.text=element_text(size=5.2))

hb <- rp[, .N, by=.(cohort, x=round(disc/0.05)*0.05, y=round(d/0.05)*0.05)]; hb[, cohort := factor(cn[cohort], levels=cn)]; src(hb, "SuppFig10d")
d_ <- ggplot(hb, aes(x, y, fill=log10(N))) + geom_tile() + geom_hline(yintercept=0, linewidth=0.2) + geom_vline(xintercept=0, linewidth=0.2) + geom_abline(linetype=2, linewidth=0.2) + facet_wrap(~cohort) + scale_fill_gradient(low="grey88", high="grey5", name="log10(CpGs)") + labs(x="Discovery delta-beta (TCGA)", y="Validation delta-beta")
sv(tg((a | b | c_) / d_), "SuppFigure10", 185, 140)

## ---------------- S11 (C16, C27)
rc <- rbindlist(lapply(names(ext), function(n){ e <- ext[[n]]; rbindlist(lapply(c("score_frozen","score_cohort"), function(k){ ro <- roc(factor(e$idh, levels=c("IDH-wildtype","IDH-mutant")), e[[k]], direction="<", quiet=TRUE); data.table(cohort=cn[n], scaling=ifelse(k=="score_frozen","Frozen TCGA scaling","Cohort-specific scaling"), fpr=rev(1-ro$specificities), tpr=rev(ro$sensitivities)) })) })); rc[, cohort := factor(cohort, levels=cn)]; src(rc, "SuppFig11a")
a <- ggplot(rc, aes(fpr, tpr, colour=scaling, linetype=scaling)) + geom_abline(linetype=2, linewidth=0.2, colour="grey50") + geom_step(linewidth=0.4) + facet_wrap(~cohort) + scale_colour_manual(values=c("Frozen TCGA scaling"="black","Cohort-specific scaling"="#D6604D"), name=NULL) + scale_linetype_manual(values=c("Frozen TCGA scaling"=1,"Cohort-specific scaling"=2), name=NULL) + labs(x="1 - specificity", y="Sensitivity") + theme(legend.position="top")

au <- fread("results/external_auc.tsv"); au[, cohort := factor(cn[cohort], levels=cn)]
au[, m := sub(" \\(median.*", "", sub("15-CpG", "15-CpG score", method))]
au[, interval_type := ifelse(grepl("random", method), "2.5th-97.5th pct across 1,000 random sets (not a sampling CI)", "95% bootstrap CI")]
au[, m := factor(m, levels=rev(unique(m)))]; src(au, "SuppFig11b")
b <- ggplot(au, aes(auc, m)) + geom_vline(xintercept=0.5, linetype=2, linewidth=0.2) +
  geom_errorbarh(aes(xmin=lo, xmax=hi, linetype=interval_type), height=0, linewidth=0.3) +
  geom_point(aes(shape=interval_type), size=1.3, fill="white") +
  scale_shape_manual(values=c("95% bootstrap CI"=16, "2.5th-97.5th pct across 1,000 random sets (not a sampling CI)"=23), name=NULL) +
  scale_linetype_manual(values=c("95% bootstrap CI"=1, "2.5th-97.5th pct across 1,000 random sets (not a sampling CI)"=2), name=NULL) +
  geom_text(aes(x=1.04, label=sprintf("%.3f", auc)), hjust=0, size=1.65) +
  facet_wrap(~cohort) + scale_x_continuous(limits=c(0.1,1.22), breaks=c(0.25,0.5,0.75,1)) +
  labs(x="AUC (solid: 95% bootstrap CI; dashed: 2.5th-97.5th pct across random sets)", y=NULL) +
  theme(axis.text.y=element_text(size=4.7), legend.position="top", legend.text=element_text(size=5.5))

ma <- fread("results/meta.tsv"); ma[, warned := warn!=""]; src(ma[, .(cpg, re, I2, tau2, fe, warned, disc)], "SuppFig11c")
c_ <- ggplot(ma, aes(re, I2)) + geom_point(data=ma[warned==FALSE], size=0.15, alpha=0.3, colour="grey35") + geom_point(data=ma[warned==TRUE], size=1.2, shape=4, colour="#B2182B") + geom_hline(yintercept=50, linetype=2, linewidth=0.2) + geom_vline(xintercept=0, linewidth=0.2) + labs(x="Random-effects pooled delta-beta", y="I-squared (%)", subtitle=sprintf("%s CpGs; red crosses: %d fits with REML warning", format(nrow(ma), big.mark=","), sum(ma$warned))) + theme(plot.subtitle=element_text(size=6))
om <- rbindlist(lapply(c("GSE123678","GSE58218","CGGA"), function(k) data.table(omitted=cn[k], conc=100*mean(sign(ma[[paste0("fe_no",k)]])==sign(ma$disc)), medI2=median(ma[[paste0("I2_no",k)]]), rho=cor(ma[[paste0("fe_no",k)]], ma$disc, method="spearman")))); src(om, "SuppFig11d")
oml <- melt(om, id.vars="omitted"); oml[, variable := c(conc="Concordant\ndirection (%)", medI2="Median I2 (%)", rho="Rho with\nTCGA effect")[as.character(variable)]][, omitted := factor(omitted, levels=cn)]
d_ <- ggplot(oml, aes(omitted, value)) + geom_col(width=0.6, fill="grey45") + geom_text(aes(label=ifelse(value>1.5, sprintf("%.1f", value), sprintf("%.3f", value))), vjust=-0.3, size=1.9) + facet_wrap(~variable, scales="free_y") + scale_y_continuous(expand=expansion(mult=c(0,0.15))) + scale_x_discrete(labels=c("GSE123678"="GSE123678","GSE58218"="GSE58218","CGGA methylation-159"="CGGA-159")) + labs(x="Omitted cohort", y=NULL) + theme(axis.text.x=element_text(size=5, angle=45, hjust=1), strip.text=element_text(size=5.5), strip.clip="off")
sv(tg(a / b / (c_ | d_) + plot_layout(heights=c(1,1.25,1.15))), "SuppFigure11", 180, 220)

## ---------------- S12 (C18: includes CGGA IDH-wildtype models; C26: stratified TCGA first)
sm <- fread("results/survival_models.tsv"); ph <- sm[!is.na(ph_global), .(model, Score=ph_score, Global=ph_global)]; phl <- melt(ph, id.vars="model")[!is.na(value)]; phl[, model := factor(model, levels=rev(ph$model))]; src(phl, "SuppFig12a")
a <- ggplot(phl, aes(-log10(value), model, shape=variable)) + geom_vline(xintercept=-log10(0.05), linetype=2, linewidth=0.2) + geom_point(size=1.3) + scale_shape_manual(values=c(Score=16, Global=1), name="Schoenfeld test") + labs(x="-log10(P)", y=NULL) + theme(axis.text.y=element_text(size=4.4), legend.position="top")
wi <- sm[grepl("IDH-mutant|IDH-wildtype|CGGA", model)]; wi[, model := factor(model, levels=rev(model))]; src(wi, "SuppFig12b")
b <- ggplot(wi, aes(HR, model)) + geom_vline(xintercept=1, linetype=2, linewidth=0.2) + geom_errorbarh(aes(xmin=lo, xmax=hi), height=0, linewidth=0.3) + geom_point(size=1.2) + scale_x_log10() + labs(x="HR per 1-MAD-unit increase (95% CI)", y=NULL) + theme(axis.text.y=element_text(size=4.4), plot.margin=margin(2, 6, 2, 2))
tv <- fread("results/survival_timevarying.tsv"); tv[, spec := ifelse(grepl("unstratified", model), "Unstratified (diagnostic)", "Stratified by grade and IDH (primary)")]; src(tv, "SuppFig12c")
c_ <- ggplot(tv, aes(factor(month), HR, shape=spec)) + geom_hline(yintercept=1, linetype=2, linewidth=0.2) + geom_errorbar(aes(ymin=lo, ymax=hi), width=0, linewidth=0.3, position=position_dodge(0.4)) + geom_point(size=1.4, position=position_dodge(0.4)) + scale_shape_manual(values=c("Stratified by grade and IDH (primary)"=16, "Unstratified (diagnostic)"=1), name=NULL) + labs(x="Months", y="Time-specific HR (score x log-time model)") + theme(legend.position="top", legend.text=element_text(size=5.5))
fs <- readRDS("results/frozen_score.rds"); meta$score <- fs$tcga_score[meta$sample]; meta[, os := as.numeric(OS_MONTHS)][, ev := as.integer(sub(":.*","",OS_STATUS))]; d <- meta[is.finite(os) & os>0]; d[, grp := ifelse(score > median(meta$score), "High score", "Low score")]
km <- survfit(Surv(os, ev) ~ grp, d); s <- summary(km, times=c(12,24,60), extend=TRUE); kd <- data.table(grp=sub("grp=","",s$strata), month=s$time, surv=s$surv, lo=s$lower, hi=s$upper, at_risk=s$n.risk); src(kd, "SuppFig12d")
d_ <- ggplot(kd, aes(factor(month), surv, colour=grp)) + geom_errorbar(aes(ymin=lo, ymax=hi), width=0, linewidth=0.3, position=position_dodge(0.4)) + geom_point(size=1.4, position=position_dodge(0.4)) + geom_text(aes(y=-0.04, label=at_risk), position=position_dodge(0.6), size=1.8, show.legend=FALSE) + scale_colour_manual(values=c("High score"=MUT, "Low score"=WT), name="TCGA median split") + scale_y_continuous(limits=c(-0.08,1), breaks=seq(0,1,0.25)) + labs(x="Months (numbers at risk shown below axis)", y="Kaplan-Meier survival probability") + theme(legend.position="top")
sv(tg((a | b) / (c_ | d_)), "SuppFigure12", 185, 160)

## ---------------- S13
fz <- fs$fz; pan <- readRDS("results/panel.rds")$panel; fz$delta_beta <- pan$delta_beta; fz[, lab := factor(paste0(cpg, " (", gene, ")"), levels=rev(paste0(cpg, " (", gene, ")")))]; src(fz, "SuppFig13")
a <- ggplot(fz, aes(delta_beta, lab)) + geom_col(width=0.65, fill="#B2182B") + labs(x="Discovery delta-beta", y=NULL) + theme(axis.text.y=element_text(size=5))
b <- ggplot(fz, aes(median, lab)) + geom_errorbarh(aes(xmin=pmax(median-mad,0), xmax=median+mad), height=0, linewidth=0.3) + geom_point(size=1.2) + labs(x="Reference median +/- MAD", y=NULL) + theme(axis.text.y=element_blank())
c1 <- ggplot(fz, aes(weight, lab)) + geom_col(width=0.65, fill="grey45") + geom_text(aes(label=sprintf("%.1f", weight)), hjust=-0.15, size=1.7) + scale_x_continuous(expand=expansion(mult=c(0,0.22))) + labs(x="Raw weight (1/MAD)", y=NULL) + theme(axis.text.y=element_blank())
c2 <- ggplot(fz, aes(100*share, lab)) + geom_col(width=0.65, fill="grey45") + geom_text(aes(label=sprintf("%.1f%%", 100*share)), hjust=-0.15, size=1.7) + scale_x_continuous(expand=expansion(mult=c(0,0.25))) + labs(x="Contribution share (%)", y=NULL) + theme(axis.text.y=element_blank())
p13 <- (a | b | c1 | c2) + plot_layout(widths=c(1.2,1,1,1)) + plot_annotation(tag_levels=list(c("a","b","c",""))) & theme(plot.tag=element_text(size=10, face="bold")); sv(p13, "SuppFigure13", 180, 85)
cat("supp figures done (SuppFigure14 removed per R3 review)\n")
