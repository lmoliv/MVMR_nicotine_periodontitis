#' ---------
#' title: "Effects excluded by the confidence interval, minimum detectable ORs, and phenome-wide look-up of the NMR instruments"
#' author: "LM Oliveira"
#' version: "28.12.2026"
#' ---------
source("00_setup_functions.R")
list2env(readRDS("cache/01_instruments.rds"), environment())
mv <- readRDS("cache/03_mvmr.rds")$TableS2b_mvmr_ivw

#--------------------
# A higher NMR means faster clearance and less circulating nicotine, so a harmful
# effect of nicotine appears as an OR below 1 and the informative limit is the
# lower one. Effects are expressed per SD lower NMR. Dilution: an OR of x confined
# to a fraction p of the sample appears as x^p in the whole sample.
# Ever smoking: Salminen et al. 2025, Supplementary Table 3, weighted by cases and
# controls. Current smoking: assumed 20% to 25%.
#--------------------
z <- qnorm(0.975) + qnorm(0.80)
dil <- list(diag = c(none = 1, ever = 0.465, current_25 = 0.25, current_20 = 0.20),
            cpib = c(none = 1, ever = 0.447, current_25 = 0.25, current_20 = 0.20))
pw <- rbindlist(lapply(c("diag", "cpib"), function(k) {
  r <- mv[outcome == k & exposure == "NMR"]
  data.table(outcome = k, scenario = names(dil[[k]]), dilution = dil[[k]],
             OR_excluded_above = round(exp(-r$lci / dil[[k]]), 3),
             minimum_detectable_OR = round(exp(z * r$se / dil[[k]]), 3))
}))
fwrite(pw, "output/TableS3_excluded_effects_power.csv"); print(pw)

#--------------------
# Phenome-wide look-up of the NMR instruments (IEU OpenGWAS, P < 5e-8)
#--------------------
phe <- as.data.table(phewas(variants = nmr_inst$SNP, pval = 5e-8))
fwrite(phe, "output/TableS6_phewas_NMR_instruments.csv")

writeLines(capture.output(sessionInfo()), "output/sessionInfo.txt")
