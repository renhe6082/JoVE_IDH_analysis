suppressMessages(library(data.table)); dir.create("results/tables", recursive=TRUE, showWarnings=FALSE); W <- function(d, n) fwrite(d, sprintf("results/tables/%s.tsv", n), sep="\t")
q <- readRDS("results/tcga_qc.rds"); meta <- as.data.table(q$meta); ext <- readRDS("results/external.rds"); s144 <- readRDS("results/dmp_g3_full.rds")$samples
ms <- function(v) if (all(is.na(v))) "not available" else sprintf("%.0f (%.0f-%.0f)", median(v,na.rm=TRUE), quantile(v,.25,na.rm=TRUE), quantile(v,.75,na.rm=TRUE))
np <- function(x, lev) if (all(is.na(x))) "not available" else sprintf("%d/%d (%.1f%%)", sum(x==lev,na.rm=TRUE), sum(!is.na(x)), 100*mean(x==lev,na.rm=TRUE))
row <- function(coh, plat, grade, idh, n, age, fem, mg, codel, hist, miss, extra) data.table(Cohort=coh, Platform=plat, Grade=grade, `IDH group`=idh, n=n, `Age, median (IQR)`=age, `Female, n/known (%)`=fem, `MGMT methylated, n/known (%)`=mg, `1p/19q status`=codel, Histology=hist, `Missing covariates`=miss, `Other molecular annotation`=extra)

# ---- Table 1 (C7, C8: GSE58218 n=117 non-methylation eligibility; CGGA 19/20 untested explicitly shown)
t1 <- rbindlist(c(
 lapply(split(meta, list(meta$grade, meta$idh), drop=TRUE), function(d) row("TCGA (LGG, GBM)", "HM450", d$grade[1], as.character(d$idh[1]), nrow(d), ms(d$age), np(d$sex,"Female"), np(d$mgmt,"Methylated"), "non-codeleted (all; IDH_CODEL_SUBTYPE)", paste(names(sort(table(d$HISTOLOGICAL_DIAGNOSIS), decreasing=TRUE)), sort(table(d$HISTOLOGICAL_DIAGNOSIS), decreasing=TRUE), collapse="; "), sprintf("purity %d; MGMT %d", sum(is.na(d$purity)), sum(is.na(d$mgmt))), sprintf("ATRX mutant %s; TERT promoter mutant %s", np(d$ATRX_STATUS,"Mutant"), np(d$TERT_PROMOTER_STATUS,"Mutant")))),
 lapply(split(ext$GSE123678$ph, ext$GSE123678$ph$idh), function(d) list(row("GSE123678", "HM450", 3, d$idh[1], nrow(d), "not available", np(d$gender,"Female"), "not available", "not annotated", "not annotated (GEO label 'Grade IIII')", "age, MGMT, 1p/19q", "none"))[[1]]),
 lapply(split(ext$GSE58218$ph, ext$GSE58218$ph$idh), function(d) row("GSE58218", "HM450", 3, d$idh[1], nrow(d), "not available", "not available", "not available", "intact (all; codeleted excluded; no methylation filter)", "anaplastic glioma (cohort-level)", "age, sex, MGMT", paste(names(table(d$cimp)), table(d$cimp), collapse="; "))),
 lapply(split(ext$CGGA$ph, ext$CGGA$ph$idh), function(d) row("CGGA methylation-159", "HM27", 3, d$idh[1], nrow(d), ms(as.numeric(d$age)), np(d$sex,"Female"), np(d$mgmt,"methylated"), sprintf("non-codeleted %d; not tested %d (19/20 cohort untested)", sum(d$codel=="Non-codel",na.rm=TRUE), sum(is.na(d$codel))), "primary anaplastic astrocytoma", sprintf("MGMT %d; survival %d", sum(is.na(d$mgmt)), sum(is.na(d$os))), "none"))))
W(t1[order(Cohort!="TCGA (LGG, GBM)", Cohort, Grade, `IDH group`)], "Table1")

# ---- Table 2 (C9, C19: includes g3_min144 on identical 144 patients + both overlap denominators + M-value logFC r)
r <- readRDS("results/dmp_g3_full.rds")$res; rm_ <- readRDS("results/dmp_g3_min.rds")$res; rm144 <- readRDS("results/dmp_g3_min144.rds")$res
dmp_cmp <- fread("results/dmp_model_comparison.tsv")
fm <- function(x) format(x, big.mark=",", trim=TRUE); pr_ <- fread("results/probe_retention.tsv"); ef <- function(x) x$FDR<0.05 & abs(x$delta_beta)>=0.15
gs <- function(tag){ ss <- readRDS(sprintf("results/dmp_%s.rds", tag))$samples; i <- q$meta$idh[match(ss, q$meta$sample)]; sprintf("%d (%d / %d)", length(ss), sum(i=="IDH-mutant"), sum(i=="IDH-wildtype")) }
dm <- fread("results/dmr_call_audit.tsv")
t2 <- data.table(
  Item=c("Input probes","Removed: missing beta fraction > 0.05","Removed: chromosome X or Y","Removed: cross-reactive","Removed: common SNP (<= 2 bp from CpG, MAF > 0.05)","Removed: non-CpG","Retained autosomal CpGs","Imputed beta values (probe median)",
    "Grade-3 fully adjusted model (IDH + age + sex + purity + MGMT): tumors (mut / wt)","  FDR < 0.05","  FDR < 0.05 and |delta-beta| >= 0.15","  Hypermethylated / hypomethylated",
    "Grade-3 minimal model on identical 144 cases (IDH + age + sex): tumors (mut / wt)","  FDR < 0.05","  FDR < 0.05 and |delta-beta| >= 0.15","  Hypermethylated / hypomethylated","  Overlap with full model (cov. adjustment effect; % of full / % of min-144; M-value logFC r)",
    "Grade-3 minimal model in all eligible grade 3 (IDH + age + sex): tumors (mut / wt)","  FDR < 0.05","  FDR < 0.05 and |delta-beta| >= 0.15","  Hypermethylated / hypomethylated","  Overlap with min-144 (case-exclusion effect; % of min-144 / % of min-171; M-value logFC r)","  Overlap with full model (combined; % of full / % of min-171; M-value logFC r)",
    "DMRcate candidate intervals (descriptive)","  Retained (>= 3 CpGs, |mean delta-beta| >= 0.10)","  Positive / negative mean effect","  Below effect threshold"),
  Value=c(fm(pr_$remaining[1]), fm(pr_$removed[2:6]), fm(pr_$remaining[6]), fm(sum(q$na)),
    gs("g3_full"), fm(sum(r$FDR<0.05)), fm(sum(ef(r))), paste(fm(sum(ef(r)&r$delta_beta>0)), fm(sum(ef(r)&r$delta_beta<0)), sep=" / "),
    gs("g3_min144"), fm(sum(rm144$FDR<0.05)), fm(sum(ef(rm144))), paste(fm(sum(ef(rm144)&rm144$delta_beta>0)), fm(sum(ef(rm144)&rm144$delta_beta<0)), sep=" / "),
    sprintf("%s (%.2f%% / %.2f%%; r = %.4f)", fm(dmp_cmp$shared[1]), dmp_cmp$pct_of_A[1], dmp_cmp$pct_of_B[1], dmp_cmp$cor_logFC_M[1]),
    gs("g3_min"), fm(sum(rm_$FDR<0.05)), fm(sum(ef(rm_))), paste(fm(sum(ef(rm_)&rm_$delta_beta>0)), fm(sum(ef(rm_)&rm_$delta_beta<0)), sep=" / "),
    sprintf("%s (%.2f%% / %.2f%%; r = %.4f)", fm(dmp_cmp$shared[2]), dmp_cmp$pct_of_A[2], dmp_cmp$pct_of_B[2], dmp_cmp$cor_logFC_M[2]),
    sprintf("%s (%.2f%% / %.2f%%; r = %.4f)", fm(dmp_cmp$shared[3]), dmp_cmp$pct_of_A[3], dmp_cmp$pct_of_B[3], dmp_cmp$cor_logFC_M[3]),
    fm(nrow(dm)), fm(sum(dm$retained)), paste(fm(sum(dm$retained & dm$mean_delta_beta>0)), fm(sum(dm$retained & dm$mean_delta_beta<0)), sep=" / "), fm(sum(!dm$retained))))
W(t2, "Table2")

# ---- Table 3 (C12: Grade 3 primary FIRST, Grades 3-4 secondary SECOND; C22: Grade 3 n=144 purity sensitivity!)
sm <- fread("results/score_models.tsv")
f3 <- function(m) sm[model==m, .(Score=sub("HALLMARK_","",score), Family=fam, Estimate=round(est,3), `95% CI`=sprintf("%.3f to %.3f", lo, hi), P=signif(P,3), FDR=signif(FDR,3), n)]
t3 <- merge(f3("g3"), f3("g34"), by=c("Score","Family"), suffixes=c(" (grade 3, primary)"," (grades 3-4, sensitivity)"), sort=FALSE)
W(t3, "Table3")
t3p <- merge(f3("g3")[, .(Score, Family, `Est (grade 3, n=171)`=Estimate, `95% CI (n=171)`=`95% CI`, `FDR (n=171)`=FDR)],
             merge(f3("g3_purity_subset_nopurity")[, .(Score, `Est (g3 purity sub, no purity, n=144)`=Estimate, `95% CI (g3 no purity)`=`95% CI`, `FDR (g3 no purity)`=FDR)],
                   f3("g3_purity_subset_withpurity")[, .(Score, `Est (g3 purity sub, +purity, n=144)`=Estimate, `95% CI (g3 +purity)`=`95% CI`, `FDR (g3 +purity)`=FDR)], by="Score", sort=FALSE),
             by="Score", sort=FALSE)
t3p <- merge(t3p, merge(f3("g34_purity_subset_nopurity")[, .(Score, `Est (g3-4 no purity, n=185)`=Estimate, `FDR (g3-4 no purity)`=FDR)],
                        f3("g34_purity_subset_withpurity")[, .(Score, `Est (g3-4 +purity, n=185)`=Estimate, `FDR (g3-4 +purity)`=FDR)], by="Score", sort=FALSE), by="Score", sort=FALSE)
W(t3p, "Table3_purity_subset")

# ---- Table 4 (C10, C15: raw 1/MAD weight vs contribution share clearly separated)
pan <- readRDS("results/panel.rds")$panel; fz <- readRDS("results/frozen_score.rds")$fz; cp <- readRDS("results/couple_g3.rds")
t4 <- data.table(Rank=1:15, CpG=pan$cpg, `hg19 position`=paste0(pan$chr, ":", format(pan$pos, big.mark=",", trim=TRUE)), Gene=pan$gene,
  `Discovery delta-beta`=round(pan$delta_beta,3), `Discovery FDR`=signif(pan$FDR,3), `Retained-DMR member`="yes",
  `Verified promoter coupling (min rho)`=sapply(pan$cpg, function(c) round(min(cp[cpg==c]$rho, na.rm=TRUE),3)),
  `On HM450 / HM27`="yes / yes", Coefficient="+1", `TCGA reference median`=round(fz$median,4), `TCGA reference MAD`=round(fz$mad,4),
  `Raw weight (1/MAD)`=round(fz$weight,1), `Mean abs. contribution share (%)`=round(100*fz$share,1))
W(t4, "Table4")

# ---- Table 5 (C8, C16, C24: GSE58218 80/37; GSE123678 degenerate CI flagged directly; random-set pct clearly distinguished)
au <- fread("results/external_auc.tsv")
n_lbl <- setNames(sapply(names(ext), function(co) sprintf("%d / %d", sum(ext[[co]]$idh=="IDH-mutant"), sum(ext[[co]]$idh=="IDH-wildtype"))), names(ext))
au[, `IDH-mutant / IDH-wildtype` := n_lbl[cohort]]
au[, Note := fifelse(
  grepl("random", method),
  sprintf("2.5th-97.5th pct across 1,000 random sets from 3,416 shared pool (not a sampling CI); fraction >= panel: %.3f", n),
  fifelse(cohort=="GSE123678" & round(lo,4)==1 & round(hi,4)==1,
          "degenerate bootstrap CI (4 mutant tumors; complete separation; exchangeability P = 1/35,960)",
          fifelse(grepl("^cohort", method), sprintf("CpGs with zero cohort MAD: %d", zeroMAD), ""))
)]
t5 <- au[, .(Cohort=cohort, `IDH-mutant / IDH-wildtype`, Method=method, AUC=sprintf("%.4f", auc), `95% interval`=sprintf("%.4f-%.4f", lo, hi), Note)]
W(t5, "Table5")
W(fread("results/external_auc_paired_differences.tsv")[, .(Cohort=cohort, Comparator=comparator, `AUC, frozen panel`=round(auc_panel_frozen,4), `AUC, comparator`=round(auc_comparator,4), `Difference (panel - comparator)`=round(difference,4), `95% bootstrap CI`=sprintf("%.4f to %.4f", lo, hi))], "Table5_paired_differences")

# ---- Table 6 (C18, C26: stratified primary first; explicit PH status with zero blank ambiguity; CGGA WT fitted)
sv <- fread("results/survival_models.tsv"); tvv <- fread("results/survival_timevarying.tsv"); jtt <- fread("results/survival_joint_tests.tsv"); cs <- fread("results/survival_cgga_strata.tsv"); inc <- fread("results/survival_incremental_value.tsv")
fmt_p <- function(v) ifelse(is.na(v), "not applicable", as.character(signif(v, 3)))
t6 <- sv[, .(Model=model, HR=sprintf("%.3f", HR), `95% CI`=sprintf("%.3f-%.3f", lo, hi), P=signif(P,3), n, Events=ev, `Parameters (df)`=df, `Events per parameter`=round(ev/df,1), `PH test P, score`=fmt_p(ph_score), `PH test P, global`=fmt_p(ph_global), `PH assessment`=ph_status)]
cm_ <- cs[idh=="IDH-mutant"]
t6 <- rbind(t6,
  tvv[, .(Model=sprintf("%s, HR at %d months", model, month), HR=sprintf("%.3f", HR), `95% CI`=sprintf("%.3f-%.3f", lo, hi), P=signif(P,3), n, Events=ev, `PH test P, score`="not applicable", `PH test P, global`="not applicable", `PH assessment`="time-varying score model")],
  jtt[, .(Model=paste0(model, ", joint 2-df Wald test of both score terms"), HR="-", `95% CI`=sprintf("chi-square %.2f; interaction P = %.3g", wald_chisq_2df, P_interaction), P=signif(P_joint,3), n, Events=ev, `Parameters (df)`=2L, `PH test P, score`="not applicable", `PH test P, global`="not applicable", `PH assessment`="time-varying joint test")],
  data.table(Model="CGGA IDH-mutant stratum", HR="not fitted", `95% CI`=sprintf("%d observations, %d events (< 8 observations)", cm_$n, cm_$events), n=cm_$n, Events=cm_$events, `PH test P, score`="not applicable", `PH test P, global`="not applicable", `PH assessment`="not fitted (< 8 observations)"),
  fill=TRUE)
W(t6, "Table6")
W(inc[, .(Model=model, `C-index or difference`=round(c_index,4), `95% bootstrap CI`=ifelse(is.na(lo), "-", sprintf("%.4f to %.4f", lo, hi)), `LR chi-square (1 df)`=round(LR_chisq,3), `LR P`=signif(LR_P,3), n, Events=events)], "Table6_incremental_value")

# ---- SuppTable 1
ip <- as.data.frame(installed.packages()[, c("Package","Version")])
st1 <- rbind(data.table(Package="R", Version=paste(R.version$major, R.version$minor, sep=".")),
             as.data.table(ip)[Package %in% c("limma","minfi","DMRcate","DMRcatedata","missMethyl","GSVA","fgsea","ReactomePA","MCPcounter","pROC","metafor","survival","coxphf","data.table","ggplot2","patchwork","IlluminaHumanMethylation450kanno.ilmn12.hg19","org.Hs.eg.db","ExperimentHub","matrixStats")])
W(st1, "SuppTable1")

# ---- SuppTable 2 (C20: 49 finite of 50 submitted + ES + fgsea audit)
fg <- fread("results/SuppTable2_hallmark_fgsea_all50.tsv"); gh <- fread("results/hallmark_gsameth_hyper.tsv"); gl <- fread("results/hallmark_gsameth_hypo.tsv")
st2 <- merge(fg[, .(set=pathway, `fgsea size`=size, `fgsea ES`=round(ES,3), NES=round(NES,3), `fgsea P`=signif(pval,3), `fgsea FDR (49 finite sets of 50 submitted)`=signif(padj,3), `Leading-edge genes`=leadingEdge)],
             gh[, .(set, `gsameth N`=N, `gsameth DE (hyper)`=DE, `gsameth P (hyper)`=signif(P.DE,3), `gsameth FDR (hyper)`=signif(FDR,3))], by="set", all=TRUE)
st2 <- merge(st2, gl[, .(set, `gsameth DE (hypo)`=DE, `gsameth P (hypo)`=signif(P.DE,3), `gsameth FDR (hypo)`=signif(FDR,3))], by="set", all=TRUE)[order(`fgsea P`)]
W(st2, "SuppTable2")
W(fread("results/hallmark_fgsea_audit.tsv"), "SuppTable2b_fgsea_audit")

# ---- SuppTable 3 (C30: unexecuted cfDNA draft REMOVED; REPLACED by C10/C11/C21/C22 program-level coupling & calibration!)
W(fread("results/program_coupling_summary.tsv"), "SuppTable3a_program_coupling")
W(fread("results/program_coupling_top_pairs.tsv"), "SuppTable3b_program_top_pairs")
W(fread("results/coupling_calibration_audit.tsv"), "SuppTable3c_coupling_calibration")
W(fread("results/coupling_g3_purity_sensitivity.tsv"), "SuppTable3d_g3_purity_coupling")
W(fread("results/promoter_assignment_audit.tsv"), "SuppTable3e_promoter_assignment_audit")

# ---- SuppTable 4 (C13, C23: 20-CpG feature, 1-probe-per-gene, matched background, grade-3 & all-paired CV + purity sensitivity)
f20 <- readRDS("results/feature20.rds"); f1pg <- readRDS("results/feature20_one_per_gene.rds"); ann <- q$ann
fa_g3 <- fread("results/feature20_assoc_g3.tsv")
cv_full <- fread("results/feature20_cv_summary.tsv")
W(data.table(Rank=1:20, CpG=f20$cpg, `hg19 position`=paste0(ann[f20$cpg,"chr"], ":", ann[f20$cpg,"pos"]), Gene=ann[f20$cpg,"UCSC_RefGene_Name"], `DMP FDR`=signif(f20$FDR,3), `Delta-beta`=round(f20$delta_beta,3), `Strongest promoter coupling rho`=sapply(f20$cpg, function(c){ v <- cp[cpg==c & FDR<0.05]$rho; round(v[which.max(abs(v))],3) })), "SuppTable4a_feature_definition")
W(merge(fa_g3, cv_full[feature=="orig20" & population=="g3_171", .(score, heldout_g3_median=foldwise, heldout_g3_min=lo, heldout_g3_max=hi, heldout_g3_idhadj_median=foldwise_adj, heldout_g3_idhadj_min=lo_adj, heldout_g3_idhadj_max=hi_adj, heldout_g3_pooled=pooled, heldout_g3_pooled_idhadj=pooled_adj)], by="score", sort=FALSE)[, lapply(.SD, function(v) if (is.numeric(v)) signif(v,4) else v)], "SuppTable4b_Figure4c_source")
W(fread("results/feature20_cv_audit.tsv"), "SuppTable4c_cv_audit")
W(fread("results/feature20_sensitivity_assoc.tsv")[, lapply(.SD, function(v) if (is.numeric(v)) signif(v,4) else v)], "SuppTable4d_sensitivity_fullsample")
W(cv_full, "SuppTable4e_sensitivity_cv_1pg_bg")
W(data.table(Rank=1:20, CpG=f1pg$cpg, `hg19 position`=paste0(ann[f1pg$cpg,"chr"], ":", ann[f1pg$cpg,"pos"]), Gene=ann[f1pg$cpg,"UCSC_RefGene_Name"], `DMP FDR`=signif(f1pg$FDR,3), `Delta-beta`=round(f1pg$delta_beta,3), `Strongest promoter coupling rho`=sapply(f1pg$cpg, function(c){ v <- cp[cpg==c & FDR<0.05]$rho; round(v[which.max(abs(v))],3) })), "SuppTable4f_one_per_gene_def")
W(fread("results/feature20_g3_purity_sensitivity.tsv"), "SuppTable4g_g3_purity_feature")

# ---- SuppTable 5
W(fread("results/SuppTable5b_plate_by_IDH_grade.tsv"), "SuppTable5a_plate")
W(fread("results/SuppTable5_TSS_by_IDH_grade.tsv"), "SuppTable5b_tissue_source_site")
W(fread("results/SuppTable5c_sample_plate_map.tsv"), "SuppTable5c_sample_map")

# ---- SuppTable 6 (C7, C9)
W(fread("results/SuppTable6_included_vs_excluded.tsv")[, .(Variable=var, `Included (n = 144)`=inc, `Excluded (n = 27)`=exc, P=signif(P,3))], "SuppTable6a_included_vs_excluded")
g3 <- meta[grade==3]; W(g3[, .(`Grade-3 eligible`=.N, `Missing purity`=sum(is.na(purity)), `Missing MGMT`=sum(is.na(mgmt)), `Complete cases`=sum(sample %in% s144)), by=.(`IDH group`=idh)], "SuppTable6b_exclusions_by_covariate")
ma_ <- readRDS("results/tcga_meta_all516plus.rds"); mt_ <- as.data.table(q$meta); pm_ <- as.data.table(readRDS("results/tcga_rna_paired.rds")$pm); s247 <- readRDS("results/dmp_g34_full.rds")$samples; svm <- fread("results/survival_models.tsv")
cnt <- function(d) c(nrow(d), sum(d$idh=="IDH-mutant"), sum(d$idh=="IDH-wildtype"))
fl <- rbind(c(nrow(ma_), NA, NA), cnt(mt_), cnt(mt_[grade==3]), cnt(mt_[sample %in% s144]), cnt(mt_[sample %in% s247]), cnt(pm_), cnt(pm_[grade==3]), cnt(pm_[!is.na(mgmt)]), cnt(mt_), c(svm[grepl("^TCGA univariable", model)]$n, NA, NA), c(svm[grepl("^TCGA stratified \\(grade, IDH;", model)]$n, NA, NA))
W(data.table(Step=c("TCGA primary HM450 tumors, LGG + GBM","Grade 3-4, known IDH, non-codeleted (discovery set)","Grade 3","Grade-3 complete cases (fully adjusted DMP model)","Grades 3-4 complete cases","Paired HM450-RNA (all grades 3-4)","Paired, grade 3 (primary RNA cohort)","Paired, complete for grades 3-4 RNA sensitivity","Scored with the 15-CpG panel","With survival time and status (univariable Cox)","Complete for the primary stratified Cox model"), n=fl[,1], `IDH-mutant`=fl[,2], `IDH-wildtype`=fl[,3]), "SuppTable6c_sample_flow")
W(fread("results/imputation_by_group.tsv"), "SuppTable6d_imputation_by_group")
W(fread("results/tcga_attrition.tsv"), "SuppTable6e_tcga_attrition")
W(fread("results/dmp_model_comparison.tsv"), "SuppTable6f_dmp_model_decomp")

# ---- SuppTable 7 (C8, C25)
W(fread("results/subset_auc.tsv"), "SuppTable7_cohort_definition_and_CGGA_audit")
W(fread("results/cgga_audit_single_cpg_by_stratum.tsv"), "SuppTable7b_CGGA_single_CpG")
W(fread("results/external_dmp_replication_summary.tsv"), "SuppTable7c_shared3416_replication")

# ---- SuppTable 8 (C15)
W(fread("results/external_marker_contrib.tsv"), "SuppTable8_marker_level_external")
W(fread("results/panel_dominant_masking.tsv"), "SuppTable8b_dominant_cpg_masking")
cat("all tables written successfully\n")
