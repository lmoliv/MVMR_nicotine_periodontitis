#' ---------
#' title: "Instrument selection and harmonisation: NMR (Buchwald 2021), CPD (Liu 2019, without 23andMe) and periodontitis (Salminen 2025)"
#' author: "LM Oliveira"
#' version: "28.12.2026"
#' ---------
source("00_setup_functions.R")

#--------------------
# 1) NMR instruments: conditionally independent signals reported by Buchwald et
#    al. 2021, retained if marginally associated with NMR at P < 5e-8 (six variants;
#    rs117090198 has marginal P = 0.98)
#--------------------
nmr_reported <- c("rs34638591", "rs117090198", "rs11667314", "rs112292570",
                  "rs56113850", "rs117824460", "rs3181842")
nmr_inst <- standardise(read_snps(f_nmr, nmr_reported))[p < 5e-8]
cat("NMR instruments:", nrow(nmr_inst), "\n")

#--------------------
# 2) Allele coding check: rs16969968 (CHRNA5) allele A increases CPD
#--------------------
chk <- cpd_get("rs16969968")
stopifnot(ifelse(chk$ea == "A", chk$beta, -chk$beta) > 0)

#--------------------
# 3) CPD instruments: P < 5e-8, clumped at r2 < 0.001 within 10,000 kb
#    (1000 Genomes EUR, OpenGWAS server)
#--------------------
cpd_inst <- standardise(as.data.table(ieugwasr::tophits(
  id = id_cpd, pval = 5e-8, clump = 1, r2 = 0.001, kb = 10000, pop = "EUR")))
cat("CPD instruments after clumping:", nrow(cpd_inst), "\n")

#--------------------
# 4) Remove CPD instruments within 10,000 kb and r2 >= 0.001 of any NMR
#    instrument, so that CYP2A6 is represented only by the NMR instruments
#--------------------
drop_cpd <- character(0)
for (s_nmr in nmr_inst$SNP) {
  cl <- ld_clump(dplyr::tibble(rsid = c(s_nmr, cpd_inst$SNP),
                               pval = c(1e-300, cpd_inst$p), id = "x"),
                 clump_kb = 10000, clump_r2 = 0.001, clump_p = 1, pop = "EUR")
  drop_cpd <- union(drop_cpd, setdiff(cpd_inst$SNP, cl$rsid))
}
cpd_inst <- cpd_inst[!SNP %in% drop_cpd]
cat("Removed:", paste(drop_cpd, collapse = ", "), "| CPD instruments:", nrow(cpd_inst), "\n")

#--------------------
# 5) Variant-exposure matrix (effect allele = NMR file allele)
#--------------------
inst <- unique(c(nmr_inst$SNP, cpd_inst$SNP))
nmr_all <- standardise(read_snps(f_nmr, inst))[SNP %in% inst]
cpd_all <- align_to(cpd_get(inst)[SNP %in% inst], nmr_all)
exp_dat <- merge(nmr_all[, .(SNP, ea, oa, eaf, b_nmr = beta, se_nmr = se, p_nmr = p, n_nmr = n)],
                 cpd_all[, .(SNP, b_cpd = beta, se_cpd = se, p_cpd = p, n_cpd = n)], by = "SNP")
exp_dat[, set := fifelse(SNP %in% nmr_inst$SNP, "NMR", "CPD")]
fwrite(exp_dat, "output/TableS1_instruments.csv")

#--------------------
# 6) Harmonisation with the three periodontitis phenotypes
#--------------------
harmonised <- lapply(setNames(names(f_out), names(f_out)), function(k)
  merge(exp_dat, harmonise_out(exp_dat, k), by = "SNP"))
print(sapply(harmonised, nrow))

saveRDS(list(nmr_inst = nmr_inst, cpd_inst = cpd_inst, exp_dat = exp_dat,
             harmonised = harmonised), "cache/01_instruments.rds")
