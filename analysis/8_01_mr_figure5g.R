suppressPackageStartupMessages(library(data.table))
root <- Sys.getenv("STUDY_PROJECT")
brain <- file.path(root, "144_BrainSeq_SREBF2_multiSNP_MR_20261019", "tables")
lipids <- file.path(root, "149_SREBF2_multicohort_lipid_MR_20261019", "tables")
reference <- file.path(root, "138_SREBF_epilepsy_expansion_20261019", "tables")
brain_variants <- fread(file.path(brain, "10_every_SNP_used_and_single_ratios.csv"))[regime == "all_reference"]
lipid_variants <- fread(file.path(lipids, "07_every_SNP_and_allele_alignment.csv"))[
  dataset == "PanUKBB_EUR" & regime == "all_five_requested"]
brain_ld <- fread(file.path(brain, "04_allele_signed_EUR_LD.csv"))
lipid_ld <- fread(file.path(reference, "02_EUR_candidate_LD.csv"))

estimate <- function(variants, ld, expected_n) {
  stopifnot(nrow(variants) == expected_n, !anyDuplicated(variants$snp))
  snps <- variants$snp
  pair <- CJ(snp1 = snps, snp2 = snps, sorted = FALSE)
  coefficients <- ld[pair, on = .(snp1, snp2), r]
  stopifnot(length(coefficients) == expected_n^2, all(is.finite(coefficients)))
  R <- matrix(coefficients, nrow = expected_n, byrow = TRUE)
  stopifnot(isSymmetric(R, tol = 1e-10), all(abs(diag(R) - 1) < 1e-10))
  V <- R * tcrossprod(variants$yse)
  inverse_x <- solve(V, variants$bx)
  denominator <- sum(variants$bx * inverse_x)
  beta <- sum(variants$by * inverse_x) / denominator
  residual <- variants$by - beta * variants$bx
  Q <- sum(residual * solve(V, residual))
  se <- sqrt(max(1, Q / (expected_n - 1)) / denominator)
  data.table(n_snp = expected_n, beta = beta, se_MRE = se,
             lo_MRE = beta - qnorm(.975) * se, hi_MRE = beta + qnorm(.975) * se,
             p_MRE = 2 * pnorm(-abs(beta / se)))
}

epilepsy <- c("ILAE2023_all_EUR", "ILAE2023_lesion_negative_EUR")
traits <- c("TC", "HDL_C")
brain_results <- rbindlist(lapply(epilepsy, function(id) {
  estimate(brain_variants[dataset == id], brain_ld, 7)[, outcome := id]
}))
lipid_results <- rbindlist(lapply(traits, function(id) {
  estimate(lipid_variants[trait == id], lipid_ld, 5)[, outcome := id]
}))
results <- rbind(brain_results, lipid_results)

saved_brain <- fread(file.path(brain, "08_all21_multiSNP_results.csv"))[
  regime == "all_reference"][match(epilepsy, dataset)]
saved_lipids <- fread(file.path(lipids, "03_all_planned_MR_results_and_unavailable_slots.csv"))[
  dataset == "PanUKBB_EUR" & regime == "all_five_requested"][match(traits, trait)]
columns <- c("beta", "se_MRE", "lo_MRE", "hi_MRE", "p_MRE")
expected <- rbind(saved_brain[, ..columns], saved_lipids[, ..columns])
stopifnot(max(abs(as.matrix(results[, ..columns]) - as.matrix(expected))) < 1e-9)

out <- file.path(root, "150_SREBF2_epilepsy_PanUKBB_forest_20261020", "tables")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
fwrite(results, file.path(out, "03_recomputed_GLS_IVW.csv"))
