# Proteome-Wide cis-pQTL Mendelian Randomization & Colocalization Pipeline

Automated R workflow for causal plasma protein discovery in structural cardiomyopathies (Dilated / Hypertrophic Cardiomyopathy).

## Overview
* **Discovery (Zero Sample Overlap):** deCODE SomaScan (`N = 35,559`; 4,907 aptamers) vs. HERMES GWAS.
* **Cross-Platform Validation (Separate Stage):** UKB-PPP Olink.
* **Author:** Eben Leonel Albano Maiopué — Heart Institute & Szentágothai Research Centre, University of Pécs.

## Pipeline Steps
1. **Instrument Selection & QC:** Cis-window filtering (`±1 Mb` around TSS), genome-wide significance (`P < 5 × 10⁻⁸`), and weak-instrument removal (`F > 10`).
2. **LD Clumping:** Strict independence filtering (`r² < 0.001`, `10,000 kb`, `EUR` reference panel) via `TwoSampleMR::clump_data()`.
3. **Outcome Retrieval:** Toggle between fault-tolerant batched **OpenGWAS API** queries (with exponential backoff) or local summary statistics.
4. **Harmonization & MR Estimation:** Wald ratio for single-SNP loci; IVW, MR-Egger, and Weighted Median for multi-SNP loci, with Benjamini-Hochberg FDR calibration.
5. **Sensitivity & Colocalization:** Heterogeneity (`mr_heterogeneity`), horizontal pleiotropy (`mr_pleiotropy_test`), and Bayesian colocalization (`coloc.abf`, `PP.H4 > 0.80`) on FDR-significant hits.

## Requirements
```r
install.packages(c("data.table", "dplyr", "coloc"))
# TwoSampleMR and ieugwasr via GitHub / MRCIEU R-universe
