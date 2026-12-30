suppressMessages(library(data.table)); setDTthreads(8)
s <- fread("data/ref/lgggbm_data_clinical_sample.txt", skip=4, na.strings=c("","NA","[Not Available]"))
p <- fread("data/ref/lgggbm_data_clinical_patient.txt", skip=4, na.strings=c("","NA","[Not Available]"))
cl <- merge(s, p, by="PATIENT_ID", all.x=TRUE)
rd <- function(f){ d <- fread(cmd=paste("gzip -dc", f)); m <- as.matrix(d[,-1]); rownames(m) <- d[[1]]; m }
L <- rd("data/tcga/TCGA.LGG.sampleMap_HumanMethylation450.gz"); G <- rd("data/tcga/TCGA.GBM.sampleMap_HumanMethylation450.gz")
stopifnot(identical(rownames(L), rownames(G)))
B <- cbind(L,G); proj <- rep(c("LGG","GBM"), c(ncol(L),ncol(G))); rm(L,G)
keep <- substr(colnames(B),14,15)=="01"; B <- B[,keep]; proj <- proj[keep]
stopifnot(!anyDuplicated(substr(colnames(B),1,12)))
meta <- data.table(sample=colnames(B), PATIENT_ID=substr(colnames(B),1,12), proj=proj)
meta <- merge(meta, cl, by="PATIENT_ID", all.x=TRUE, sort=FALSE)
meta[, idh := fifelse(IDH_STATUS=="Mutant","IDH-mutant", fifelse(IDH_STATUS=="WT","IDH-wildtype",NA_character_))]
meta[, grade := fifelse(GRADE=="G3",3L, fifelse(GRADE=="G4",4L, fifelse(GRADE=="G2",2L,NA_integer_)))]
meta[, elig := !is.na(idh) & grade %in% 3:4 & IDH_CODEL_SUBTYPE %in% c("IDHmut-non-codel","IDHwt")]

# Sequential attrition audit from 656 primary tumors to 295 eligible discovery cases
s1 <- meta[!is.na(idh)]
s2 <- s1[grade %in% 3:4]
s3 <- s2[IDH_CODEL_SUBTYPE %in% c("IDHmut-non-codel","IDHwt")]
attrition <- data.table(
  step = c(
    "Primary (-01) TCGA HM450 tumors (LGG + GBM)",
    "Known IDH status (IDH_STATUS in {Mutant, WT})",
    "Historical grade 3 or 4 (GRADE in {G3, G4})",
    "Molecularly non-codeleted or IDH-wildtype (IDH_CODEL_SUBTYPE in {IDHmut-non-codel, IDHwt})"
  ),
  retained = c(nrow(meta), nrow(s1), nrow(s2), nrow(s3)),
  excluded = c(0L, nrow(meta) - nrow(s1), nrow(s1) - nrow(s2), nrow(s2) - nrow(s3)),
  exclusion_detail = c(
    sprintf("LGG %d; GBM %d", sum(meta$proj=="LGG"), sum(meta$proj=="GBM")),
    sprintf("IDH unknown: %d", sum(is.na(meta$idh))),
    sprintf("Grade 2: %d; grade unknown: %d", sum(s1$grade==2, na.rm=TRUE), sum(is.na(s1$grade))),
    sprintf("IDHmut-codel: %d; IDH_CODEL_SUBTYPE missing: %d",
            sum(s2$IDH_CODEL_SUBTYPE=="IDHmut-codel", na.rm=TRUE), sum(is.na(s2$IDH_CODEL_SUBTYPE)))
  )
)
dir.create("results", showWarnings=FALSE, recursive=TRUE)
fwrite(attrition, "results/tcga_attrition.tsv", sep="\t")
print(attrition)
saveRDS(meta, "results/tcga_meta_all516plus.rds")
m <- meta[elig==TRUE]; print(m[, .N, by=.(grade, idh)][order(grade,idh)])
print(table(m$HISTOLOGICAL_DIAGNOSIS, m$IDH_CODEL_SUBTYPE, m$grade, useNA="a"))
B <- B[, m$sample]
saveRDS(list(beta=B, meta=m), "results/tcga_beta_raw295.rds")
cat("dim", dim(B), "\n")
