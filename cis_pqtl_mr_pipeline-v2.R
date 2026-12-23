# ==============================================================================
# Proteome-Wide cis-pQTL Mendelian Randomization & Colocalization Pipeline
# Author: Eben Leonel Albano Maiopué
# Affiliation: Heart Institute & Szentágothai Research Centre, University of Pécs
# Repository: https://github.com/ebenmaiopue-svg
#
# Description:
#   Automated R workflow for causal plasma protein discovery in structural
#   cardiomyopathies (Dilated / Hypertrophic Cardiomyopathy).
#   - Discovery: deCODE SomaScan (N = 35,559; 4,907 aptamers) vs. HERMES GWAS
#     (zero sample overlap).
#   - Cross-platform validation (separate stage): UKB-PPP Olink.
#   - Includes cis-window filtering (±1 Mb, P < 5e-8, F > 10), LD clumping,
#     fault-tolerant OpenGWAS API batching, Wald ratio / IVW estimation,
#     Benjamini-Hochberg FDR calibration, sensitivity tests, and Bayesian
#     colocalization (coloc.abf) executed on FDR-significant loci.
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(TwoSampleMR)
  library(ieugwasr)
  library(coloc)
  library(dplyr)
})

# ------------------------------------------------------------------------------
# 1. CONFIGURATION
# ------------------------------------------------------------------------------
CONFIG <- list(
  # Input exposure file (deCODE SomaScan cis-pQTL summary statistics)
  exposure_file    = "data/decode_cis_pqtl_filtered.tsv.gz",

  # HERMES outcome GWAS: either a local summary stats file OR an OpenGWAS ID
  outcome_mode     = "opengwas",          # "opengwas" or "local"
  outcome_gwas_id  = "YOUR_HERMES_ID",    # Replace with exact HERMES DCM/HCM ID
  outcome_file     = "data/hermes_dcm_gwas.tsv.gz",
  outcome_n        = NULL,                # Total N for HERMES outcome (for coloc)
  outcome_s        = NULL,                # Case proportion s = n_cases / N (for coloc)

  # Output directory
  output_dir       = "results/",

  # Instrument selection & LD clumping
  cis_window_bp    = 1e6,     # ±1 Mb around gene TSS / boundary
  p_thresh         = 5e-8,    # Genome-wide significance
  f_stat_thresh    = 10,      # Weak instrument threshold
  clump_kb         = 10000,   # LD clumping window (kb)
  clump_r2         = 0.001,   # Strict independence for multi-SNP IVW
  clump_pop        = "EUR",   # Reference panel population

  # OpenGWAS API batching
  batch_size       = 250,     # SNPs per API request
  max_retries      = 3,       # Retry limit per batch

  # Colocalization threshold
  coloc_h4_thresh  = 0.80,    # PP.H4 threshold for shared causal variant
  exposure_n       = 35559    # deCODE SomaScan sample size
)

dir.create(CONFIG$output_dir, showWarnings = FALSE, recursive = TRUE)

# ------------------------------------------------------------------------------
# 2. LOAD, FILTER & LD-CLUMP cis-pQTL INSTRUMENTS (deCODE SomaScan)
# ------------------------------------------------------------------------------
message("[1/6] Loading and filtering deCODE cis-pQTL instruments...")

exp_raw <- fread(CONFIG$exposure_file)

# Expected columns: SNP, effect_allele, other_allele, eaf, beta, se, pval,
#                   exposure (protein/aptamer), chr, pos, tss_pos
exp_filt <- exp_raw %>%
  filter(
    pval < CONFIG$p_thresh,
    abs(pos - tss_pos) <= CONFIG$cis_window_bp
  ) %>%
  mutate(
    f_stat = (beta / se)^2
  ) %>%
  filter(f_stat > CONFIG$f_stat_thresh) %>%
  transmute(
    SNP                    = SNP,
    exposure               = exposure,
    id.exposure            = exposure,
    chr.exposure           = chr,
    pos.exposure           = pos,
    effect_allele.exposure = effect_allele,
    other_allele.exposure  = other_allele,
    eaf.exposure           = eaf,
    beta.exposure          = beta,
    se.exposure            = se,
    pval.exposure          = pval,
    f_stat                 = f_stat
  )

message(sprintf(
  "Pre-clumping: %d SNPs across %d unique cis-instrumented proteins.",
  nrow(exp_filt), length(unique(exp_filt$exposure))
))

message("[2/6] Running LD clumping (r2 < ", CONFIG$clump_r2, ")...")
exp_clumped <- clump_data(
  exp_filt,
  clump_kb  = CONFIG$clump_kb,
  clump_r2  = CONFIG$clump_r2,
  clump_p1  = CONFIG$p_thresh,
  pop       = CONFIG$clump_pop
)

message(sprintf(
  "Post-clumping: %d independent SNPs across %d unique proteins.",
  nrow(exp_clumped), length(unique(exp_clumped$exposure))
))

# ------------------------------------------------------------------------------
# 3. FETCH OUTCOME DATA (HERMES GWAS — OPENGWAS BATCHED OR LOCAL)
# ------------------------------------------------------------------------------
fetch_outcome_batched <- function(snps, gwas_id, batch_size = 250, max_retries = 3) {
  snps <- unique(snps)
  chunks <- split(snps, ceiling(seq_along(snps) / batch_size))
  out_list <- vector("list", length(chunks))

  for (i in seq_along(chunks)) {
    attempt <- 1
    success <- FALSE

    while (attempt <= max_retries && !success) {
      res <- tryCatch({
        extract_outcome_data(
          snps     = chunks[[i]],
          outcomes = gwas_id,
          proxies  = TRUE,
          rsq      = 0.8
        )
      }, error = function(e) {
        message(sprintf("  Batch %d/%d failed (attempt %d): %s",
                        i, length(chunks), attempt, e$message))
        Sys.sleep(2^attempt)
        NULL
      })

      if (!is.null(res)) {
        out_list[[i]] <- res
        success <- TRUE
      } else {
        attempt <- attempt + 1
      }
    }
    if (i %% 10 == 0 || i == length(chunks)) {
      message(sprintf("  Processed batch %d/%d", i, length(chunks)))
    }
  }

  rbindlist(out_list, fill = TRUE) %>% as.data.frame()
}

message("[3/6] Retrieving HERMES outcome data (mode: ", CONFIG$outcome_mode, ")...")
if (CONFIG$outcome_mode == "opengwas") {
  out_dat <- fetch_outcome_batched(
    snps        = exp_clumped$SNP,
    gwas_id     = CONFIG$outcome_gwas_id,
    batch_size  = CONFIG$batch_size,
    max_retries = CONFIG$max_retries
  )
} else {
  out_dat <- read_outcome_data(
    filename          = CONFIG$outcome_file,
    snps              = exp_clumped$SNP,
    sep               = "	",
    snp_col           = "SNP",
    beta_col          = "beta",
    se_col            = "se",
    effect_allele_col = "effect_allele",
    other_allele_col  = "other_allele",
    eaf_col           = "eaf",
    pval_col          = "pval"
  )
}

# ------------------------------------------------------------------------------
# 4. HARMONIZATION, MENDELIAN RANDOMIZATION & FDR CALIBRATION
# ------------------------------------------------------------------------------
message("[4/6] Harmonizing exposure-outcome data and running MR...")

harm_dat <- harmonise_data(
  exposure_dat = exp_clumped,
  outcome_dat  = out_dat,
  action       = 2
)

# Wald ratio for single-SNP loci; IVW / Egger / Weighted Median for multi-SNP
mr_results <- mr(
  harm_dat,
  method_list = c("mr_wald_ratio", "mr_ivw", "mr_egger_regression", "mr_weighted_median")
)

mr_primary <- mr_results %>%
  filter(
    (nsnp == 1 & method == "Wald ratio") |
    (nsnp > 1  & method == "Inverse variance weighted")
  ) %>%
  mutate(fdr_bh = p.adjust(pval, method = "BH")) %>%
  arrange(fdr_bh, pval)

fwrite(mr_results, file.path(CONFIG$output_dir, "mr_all_methods.csv"))
fwrite(mr_primary, file.path(CONFIG$output_dir, "mr_primary_fdr.csv"))

sig_proteins <- mr_primary %>%
  filter(fdr_bh < 0.05) %>%
  pull(exposure)

message(sprintf("MR complete. %d proteins reached FDR < 0.05.", length(sig_proteins)))

# ------------------------------------------------------------------------------
# 5. SENSITIVITY ANALYSES & BAYESIAN COLOCALIZATION (coloc.abf)
# ------------------------------------------------------------------------------
message("[5/6] Running heterogeneity, pleiotropy & colocalization checks...")

het_res   <- mr_heterogeneity(harm_dat)
pleio_res <- mr_pleiotropy_test(harm_dat)

fwrite(het_res,   file.path(CONFIG$output_dir, "mr_heterogeneity.csv"))
fwrite(pleio_res, file.path(CONFIG$output_dir, "mr_pleiotropy.csv"))

run_coloc_locus <- function(df_exp, df_out, n_exp, n_out, s_out) {
  merged <- inner_join(df_exp, df_out, by = "SNP", suffix = c(".exp", ".out"))
  if (nrow(merged) < 10) return(NULL)

  d1 <- list(
    beta    = merged$beta.exp,
    varbeta = merged$se.exp^2,
    snp     = merged$SNP,
    type    = "quant",
    N       = n_exp,
    sdY     = 1
  )

  d2 <- list(
    beta    = merged$beta.out,
    varbeta = merged$se.out^2,
    snp     = merged$SNP,
    type    = "cc",
    s       = s_out,
    N       = n_out
  )

  as.data.frame(t(coloc.abf(dataset1 = d1, dataset2 = d2)$summary))
}

# Execute coloc.abf on FDR-significant proteins if outcome N and case ratio are set
if (length(sig_proteins) > 0 && !is.null(CONFIG$outcome_n) && !is.null(CONFIG$outcome_s)) {
  coloc_list <- lapply(sig_proteins, function(prot) {
    df_e <- exp_filt %>% filter(exposure == prot) %>%
      select(SNP, beta = beta.exposure, se = se.exposure)
    df_o <- out_dat %>% filter(SNP %in% df_e$SNP) %>%
      select(SNP, beta = beta.outcome, se = se.outcome)
    res <- run_coloc_locus(df_e, df_o, CONFIG$exposure_n, CONFIG$outcome_n, CONFIG$outcome_s)
    if (!is.null(res)) res$exposure <- prot
    res
  })
  coloc_df <- rbindlist(coloc_list, fill = TRUE)
  fwrite(coloc_df, file.path(CONFIG$output_dir, "coloc_results.csv"))
  message("Colocalization complete. Results saved to coloc_results.csv.")
} else {
  message("Skipping coloc execution (set outcome_n and outcome_s in CONFIG to run).")
}

message("[6/6] Done. All outputs written to: ", CONFIG$output_dir)
