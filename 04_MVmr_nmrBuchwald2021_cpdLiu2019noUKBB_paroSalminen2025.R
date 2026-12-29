#' ---------
#' title: "MVMR with the instrument set of Burke et al. 2025: NMR (Buchwald 2021) and CPD (Liu 2019, without UK Biobank and 23andMe) on periodontitis (Salminen 2025)"
#' author: "LM Oliveira"
#' version: "28.12.2026"
#' ---------
#' Sensitivity analysis. Exposure associations are used exactly as harmonized by
#' Burke et al. (48 variants; https://github.com/chloeeburke/NicDep_MVMR).
source("00_setup_functions.R")

bk <- fread(f_burke)
bk[, id.exposure := as.character(id.exposure)]
bk <- merge(bk[id.exposure == "1", .(SNP, ea = effect_allele.exposure, oa = other_allele.exposure,
                                     eaf = eaf.exposure, b_nmr = beta.exposure, se_nmr = se.exposure)],
            bk[id.exposure == "2", .(SNP, ea2 = effect_allele.exposure,
                                     b_cpd = beta.exposure, se_cpd = se.exposure)], by = "SNP")
bk[ea2 != ea, b_cpd := -b_cpd]

burke <- rbindlist(lapply(names(f_out), function(k) {
  d <- merge(bk, harmonise_out(bk, k), by = "SNP")
  cbind(outcome = k, n_snp = nrow(d), mv_ivw(cbind(NMR = d$b_nmr, CPD = d$b_cpd), d$by, d$byse))
}))
fwrite(burke, "output/TableS4d_mvmr_burke_set.csv")
print(burke[, .(outcome, exposure, n_snp, est = or_txt(b, lci, uci), P = signif(p, 2))])
