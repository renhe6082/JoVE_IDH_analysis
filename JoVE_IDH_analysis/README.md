# IDH-Associated DNA Methylation and Bulk Hypoxia and Immune Expression Scores in Historically Graded Diffuse Gliomas

Retrospective reanalysis of public bulk-tumor data from TCGA (UCSC Xena and cBioPortal pan-glioma annotations), NCBI GEO (`GSE123678`, `GSE58218`), and CGGA (`CGGA methylation-159`), together with MSigDB Hallmark (`2026.1.Hs`), MCP-counter signatures, and a frozen KEGG pathway-to-gene snapshot (`kegg_frozen_2026-11-11.rds`). No new patient contact, specimen collection, or plasma/cfDNA data are included.

## Git source vs. companion archive

- **Git source (`r3-20261223`)**: contains all analysis scripts (`scripts/`), integrity tests (`tests/testthat/test_integrity.R`), data-source and package manifests (`config/`), expected input SHA-256 digests (`data/metadata/SHA256SUMS.txt`), `renv.lock`, and this `README.md`.
- **Companion archive (`JoVE_IDH_analysis_R3_20261223.zip`)**: contains the same source files plus the frozen KEGG snapshot (`data/ref/kegg_frozen_2026-11-11.rds`), the harmonized cohort master (`data/processed/cohort_master.tsv`), all regenerated result tables (`results/` and `results/tables/`), all main and supplementary figures (`Figures 1–5` and `Supplementary Figures 1–13` in PDF, PNG, and 300-dpi TIFF) with panel source data (`figures/source_data/`), full stage logs (`logs/`), run environment (`results/qc/run_environment.txt`), and a verified file inventory (`results/qc/artifact_inventory.tsv`).
- **What can be regenerated from Git alone**: every public dataset (14 files in `config/data_sources.tsv`) and every stage except exact historical KEGG reproduction can be fetched and regenerated from Git alone. Exact reproduction of the frozen KEGG enrichment requires `data/ref/kegg_frozen_2026-11-11.rds` (SHA-256 `0bf8997a04270398e51a8f9e8d44a2fb03051eae360a21df0c1cb6fd30a3e3a6`), supplied in the companion archive subject to applicable KEGG licensing terms.

## System requirements

- R 4.6.1 with Bioconductor 3.23 and Cairo support (`capabilities("cairo")` must be `TRUE`); package versions recorded in `renv.lock` and `config/r_analysis_packages.tsv`.
- Python 3.9 or later with `requests` (used only by `scripts/download_public_data.py`).
- `gzip` on `PATH`; internet access for downloading the 14 public inputs and first-time retrieval of DMRcatedata ExperimentHub records (`EH3129`, `EH3130`).
- Tested on macOS (Apple silicon). Linux is expected to work with the same commands but was not tested. Windows is not supported because the scripts read `.gz` files through a `gzip -dc` pipe.

## Executable sequence from an empty directory

Run the following steps in order from the repository or unpacked archive root:

1. **Restore R packages**:
   ```sh
   mkdir -p .r-library
   export R_LIBS_USER="$PWD/.r-library"
   Rscript -e 'if (!requireNamespace("renv", quietly = TRUE)) install.packages("renv", repos = "https://cloud.r-project.org"); renv::restore(project = ".", library = Sys.getenv("R_LIBS_USER"), prompt = FALSE)'
   ```
   (When `renv` is unavailable, run `Rscript scripts/install_analysis_dependencies.R`.)

2. **Download and checksum-verify the 14 public inputs**:
   ```sh
   python3 scripts/download_public_data.py --source all --max-priority 2
   ```
   Each file is finalized only if both its byte count and SHA-256 digest match `config/data_sources.tsv`.

3. **Place and verify the frozen KEGG snapshot**:
   Place `kegg_frozen_2026-11-11.rds` from the companion archive at `data/ref/kegg_frozen_2026-11-11.rds` and verify its digest:
   ```sh
   Rscript -e 'p <- "data/ref/kegg_frozen_2026-11-11.rds"; stopifnot(file.exists(p), unname(tools::sha256sum(p)) == "0bf8997a04270398e51a8f9e8d44a2fb03051eae360a21df0c1cb6fd30a3e3a6")'
   ```

4. **Run the complete workflow (with upfront input preflight)**:
   ```sh
   Rscript scripts/run_full_public_analysis.R
   ```
   Before Stage A starts, the driver checks that all 17 files listed in `data/metadata/SHA256SUMS.txt` (14 downloads, 2 extracted CGGA text files, and the frozen KEGG snapshot) exist with matching SHA-256 digests and stops immediately if any input is missing or altered. Set `IDH_LOCAL_HUB=1` to use cached ExperimentHub records offline.
   Each script writes `logs/stage_<stage>_<script>.log`; timing and exit status for every script are recorded in `logs/stage_times.tsv`; the full testthat log is written to `logs/testthat.log`; and `scripts/finalize_full_analysis_qa.R` writes `results/qc/artifact_inventory.tsv`.

5. **Verify a fresh companion-archive extraction**:
   Extract `JoVE_IDH_analysis_R3_20261223.zip` into a fresh empty directory, change into `analysis_release/`, and run:
   ```sh
   Rscript scripts/verify_inventory.R
   ```
   before adding downloads or running the workflow there.

## Stages (exact execution and dependency order)

| Stage | Scripts (in execution order) | Output |
|---|---|---|
| Preflight | `run_full_public_analysis.R` | Verifies all 17 required input files and SHA-256 digests before Stage A |
| A | `02_load_tcga.R`, `03_external.R`, `00_reference.R`, `05_dmp.R` | TCGA attrition (`656 -> 295`) and external cohort loading, DMRcatedata probe reference (`EH3129`/`EH3130`), QC, grade-3 DMP models (`g3_full`, `g3_min144`, `g3_min`, `g34_full`, `g34_min`) and adjustment/exclusion decomposition |
| B | `06_dmr.R`, `17_gokegg.R`, `14_enrich.R` | Descriptive DMRcate intervals, GO/frozen-KEGG/Reactome enrichment, Hallmark `fgsea` (with 49-of-50 finite audit) and `gsameth` |
| C | `07_rna.R`, `08_pathway.R`, `09_feature.R`, `09b_feature_cv.R` | RNA DE, per-gene verified promoter coupling (`172,712` pairs, residual-df testing, Freedman-Lane calibration audit, 5-program summaries, grade-3 purity coupling sensitivity), grade-3 primary and grades 3-4 / purity score models, 20-CpG exploratory features (`orig20`, `one_per_gene20`, `matched_bg20`) and leak-free 50-split held-out CV |
| D | `10_panel.R`, `18_plate.R`, `11_validation.R`, `12_cgga_audit.R`, `13_survival.R`, `15_sensitivity.R`, `16_subset_auc.R` | Label-isolated 15-CpG panel lock (with probe-ID-only SHA-256 verification), plate/TSS sensitivity and barcode audit, external AUCs (GSE58218 primary `n=117` non-methylation rule), fixed/shared/platform-wide comparators, dominant-CpG masking, 3,416-site matched replication, meta-analysis, CGGA audit, Cox/stratified/time-varying/Firth survival (including CGGA IDH-wildtype stratum) and incremental C-index |
| E | `23_release_outputs.R`, `19_fig_qc.R`, `20_fig_main.R`, `21_fig_supp.R`, `24_fig_supp2.R`, `22_tables.R` | `cohort_master.tsv`, panel definitions, Figures 1–5 and Supplementary Figures 1–13 (PDF, PNG, TIFF) with panel source data, Tables 1–6 and Supplementary Tables 1–8 |

`scripts/maintenance/kegg_reference_check.R` is optional and outside the formal workflow. Random seed: `20260822`.
