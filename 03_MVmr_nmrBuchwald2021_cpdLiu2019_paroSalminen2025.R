#' ---------
#' title: "MVMR: NMR (Buchwald 2021) and CPD (Liu 2019, without 23andMe) on periodontitis (Salminen 2025); primary analysis and sensitivity analyses"
#' author: "LM Oliveira"
#' version: "28.12.2026"
#' ---------
source("00_setup_functions.R")
list2env(readRDS("cache/01_instruments.rds"), environment())

#--------------------
# LD matrix of the instruments, signs aligned to the effect alleles
#--------------------
ld_full <- ld_matrix(exp_dat$SNP, pop = "EUR", with_alleles = TRUE)
nm <- do.call(rbind, strsplit(rownames(ld_full), "_"))
s  <- exp_dat[match(nm[, 1], exp_dat$SNP)]
sg <- ifelse(s$ea == nm[, 2], 1, ifelse(s$ea == nm[, 3], -1, NA))
ld_al <- ld_full[!is.na(sg), !is.na(sg)] * outer(sg[!is.na(sg)], sg[!is.na(sg)])
dimnames(ld_al) <- list(nm[!is.na(sg), 1], nm[!is.na(sg), 1])
fwrite(as.data.table(ld_al^2, keep.rownames = "SNP"), "output/TableS4a_LD_r2.csv")

mv <- fst <- qmod <- egg <- med <- loo <- ldr <- qmin <- list()
for (k in names(harmonised)) {
  d  <- harmonised[[k]]
  bx <- cbind(NMR = d$b_nmr, CPD = d$b_cpd); sx <- cbind(NMR = d$se_nmr, CPD = d$se_cpd)

  # Primary analysis: multivariable IVW
  mv[[k]] <- cbind(outcome = k, mv_ivw(bx, d$by, d$byse))

  # Conditional F and modified Q, accounting for the NMR-CPD correlation
  r_in <- format_mvmr(BXGs = bx, BYG = d$by, seBXGs = sx, seBYG = d$byse, RSID = d$SNP)
  gcov <- phenocov_mvmr(pcor, sx)
  f <- strength_mvmr(r_in, gencov = gcov); f0 <- strength_mvmr(r_in, gencov = 0)
  fst[[k]] <- data.table(outcome = k, F_NMR = f[1, 1], F_CPD = f[1, 2],
                         F_NMR_cov0 = f0[1, 1], F_CPD_cov0 = f0[1, 2])
  q <- pleiotropy_mvmr(r_in, gencov = gcov)
  qmod[[k]] <- data.table(outcome = k, Q = q$Qstat, P = q$Qpval, df = nrow(d) - 2)

  # MVMR-Egger (both orientations) and multivariable weighted median
  mri <- mr_mvinput(bx = bx, bxse = sx, by = d$by, byse = d$byse,
                    exposure = c("NMR", "CPD"), snps = d$SNP)
  for (o in 1:2) {
    e <- mr_mvegger(mri, orientate = o)
    egg[[paste(k, o)]] <- data.table(outcome = k, orientation = colnames(bx)[o],
      exposure = colnames(bx), b = e@Estimate, lci = e@CILower.Est, uci = e@CIUpper.Est,
      p = e@Pvalue.Est, intercept = e@Intercept, p_intercept = e@Pvalue.Int)
  }
  m <- mr_mvmedian(mri, iterations = 10000, seed = seed)
  med[[k]] <- data.table(outcome = k, exposure = colnames(bx), b = m@Estimate,
                         lci = m@CILower, uci = m@CIUpper, p = m@Pvalue)

  # Leave-one-out
  loo[[k]] <- rbindlist(lapply(seq_len(nrow(d)), function(i)
    cbind(outcome = k, left_out = d$SNP[i], mv_ivw(bx[-i, ], d$by[-i], d$byse[-i]))))

  # LD-adjusted model (fixed effect) and the same model without the matrix.
  # A separate input object is needed: when a matrix is stored in the object,
  # mr_mvivw uses it whatever the value of correl.
  ok <- d$SNP %in% rownames(ld_al)
  mri_ld <- mr_mvinput(bx = bx[ok, ], bxse = sx[ok, ], by = d$by[ok], byse = d$byse[ok],
                       correlation = ld_al[d$SNP[ok], d$SNP[ok]],
                       exposure = c("NMR", "CPD"), snps = d$SNP[ok])
  mri_0  <- mr_mvinput(bx = bx[ok, ], bxse = sx[ok, ], by = d$by[ok], byse = d$byse[ok],
                       exposure = c("NMR", "CPD"), snps = d$SNP[ok])
  a <- mr_mvivw(mri_ld, model = "fixed", correl = TRUE)
  b <- mr_mvivw(mri_0, model = "fixed")
  ldr[[k]] <- data.table(outcome = k, exposure = c("NMR", "CPD"), b = a@Estimate,
                         lci = a@CILower, uci = a@CIUpper, p = a@Pvalue,
                         se_ratio = a@StdError / b@StdError)

  # Q-statistic minimisation (robust to weak instruments and pleiotropy);
  # bootstrap CI, about 10 minutes per phenotype. qhet_mvmr returns the CI as text.
  set.seed(seed)
  qm <- qhet_mvmr(r_in, pcor = pcor, CI = TRUE, iterations = 1000)
  ci <- regmatches(qm[, 2], regexec("^(-?[0-9.]+(?:e-?[0-9]+)?)-(-?[0-9.]+(?:e-?[0-9]+)?)$",
                                    qm[, 2], perl = TRUE))
  qmin[[k]] <- data.table(outcome = k, exposure = c("NMR", "CPD"), b = qm[, 1],
                          lci = as.numeric(sapply(ci, `[`, 2)), uci = as.numeric(sapply(ci, `[`, 3)))
}

#--------------------
# Strict pooled clumping (r2 < 0.001 within 10,000 kb), NMR instruments prioritised
#--------------------
st <- ld_clump(dplyr::tibble(rsid = exp_dat$SNP,
                             pval = ifelse(exp_dat$set == "CPD", exp_dat$p_cpd, 1e-300),
                             id = "pooled"),
               clump_kb = 10000, clump_r2 = 0.001, clump_p = 1, pop = "EUR")
strict <- lapply(names(harmonised), function(k) {
  d <- harmonised[[k]][SNP %in% st$rsid]
  sx <- cbind(d$se_nmr, d$se_cpd)
  f <- strength_mvmr(format_mvmr(cbind(d$b_nmr, d$b_cpd), d$by, sx, d$byse, d$SNP),
                     gencov = phenocov_mvmr(pcor, sx))
  cbind(outcome = k, n_snp = nrow(d), n_nmr = sum(d$set == "NMR"), F_NMR = f[1, 1],
        F_CPD = f[1, 2], mv_ivw(cbind(NMR = d$b_nmr, CPD = d$b_cpd), d$by, d$byse))
})

#--------------------
# Save
#--------------------
out <- list(TableS2b_mvmr_ivw = mv, Table2_conditional_F = fst, Table2_modified_Q = qmod,
            TableS2c_mvmr_egger = egg, TableS2d_mvmr_median = med, TableS2e_mvmr_qmin = qmin,
            Table2_leave_one_out = loo, TableS4b_LD_adjusted = ldr, TableS4c_strict_clumping = strict)
for (n in names(out)) fwrite(rbindlist(out[[n]]), paste0("output/", n, ".csv"))
saveRDS(lapply(out, rbindlist), "cache/03_mvmr.rds")

print(rbindlist(mv)[, .(outcome, exposure, est = ifelse(outcome == "cpic",
  sprintf("%.3f (%.3f, %.3f)", b, lci, uci), or_txt(b, lci, uci)), P = signif(p, 2))])
