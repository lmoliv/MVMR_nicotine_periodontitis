#' ---------
#' title: "Univariable MR: NMR (Buchwald 2021) and CPD (Liu 2019) on periodontitis (Salminen 2025); positive control, Wald ratios, heterogeneity, MR-Steiger"
#' author: "LM Oliveira"
#' version: "28.12.2026"
#' ---------
source("00_setup_functions.R")
list2env(readRDS("cache/01_instruments.rds"), environment())

tsmr_dat <- function(d, expo, k) {
  data.frame(SNP = d$SNP, beta.exposure = d[[paste0("b_", expo)]],
             se.exposure = d[[paste0("se_", expo)]], pval.exposure = d[[paste0("p_", expo)]],
             samplesize.exposure = d[[paste0("n_", expo)]], eaf.exposure = d$eaf,
             units.exposure = "SD", beta.outcome = d$by, se.outcome = d$byse,
             pval.outcome = 2 * pnorm(-abs(d$by / d$byse)), samplesize.outcome = out_n[k],
             eaf.outcome = d$eaf_out, units.outcome = if (out_binary[k]) "log odds" else "SD",
             ncase.outcome = out_ncase[k], ncontrol.outcome = out_nctrl[k],
             prevalence.outcome = if (out_binary[k]) out_ncase[k] / out_n[k] else NA,
             exposure = toupper(expo), outcome = out_label[k],
             id.exposure = expo, id.outcome = k, mr_keep = TRUE)
}

uni <- het <- wald <- steiger <- list()
for (k in names(harmonised)) for (expo in c("nmr", "cpd")) {
  # Each exposure is instrumented by its own variants
  td <- tsmr_dat(harmonised[[k]][set == toupper(expo)], expo, k)
  set.seed(seed)
  uni[[paste(k, expo)]] <- mr(td, method_list = c("mr_ivw", "mr_weighted_median",
                                                  "mr_weighted_mode", "mr_egger_regression"))
  het[[paste(k, expo)]] <- mr_heterogeneity(td, method_list = "mr_ivw")
  steiger[[paste(k, expo)]] <- directionality_test(td)    # liability scale for binary outcomes
  if (expo == "nmr") wald[[k]] <- mr_singlesnp(td)
}
fwrite(rbindlist(uni, fill = TRUE), "output/TableS2a_univariable.csv")
fwrite(rbindlist(het, fill = TRUE), "output/Table2_heterogeneity_by_set.csv")
fwrite(rbindlist(steiger, fill = TRUE), "output/Table2_steiger.csv")
fwrite(rbindlist(wald, fill = TRUE), "output/TableS5_wald_ratios_NMR.csv")

# Positive control: CPD -> periodontitis-diagnosis
print(uni[["diag cpd"]][, c("method", "nsnp", "b", "se", "pval")])
