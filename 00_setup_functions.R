#' ---------
#' title: "Setup and helper functions: MVMR of nicotine metabolism (NMR) and cigarettes per day (CPD) on periodontitis"
#' author: "LM Oliveira"
#' version: "28.12.2026"
#' ---------
#' Sourced at the top of every analysis script (01 to 05).
#' Requires an OpenGWAS token saved in .Renviron as OPENGWAS_JWT=<token>.

#--------------------
# Packages
#--------------------
cran <- c("data.table", "ggplot2", "dplyr", "remotes", "MendelianRandomization", "ieugwasr")
miss <- cran[!cran %in% rownames(installed.packages())]
if (length(miss)) install.packages(miss)
if (!"TwoSampleMR" %in% rownames(installed.packages()))
  remotes::install_github("MRCIEU/TwoSampleMR", upgrade = "never")
if (!"MVMR" %in% rownames(installed.packages()))
  remotes::install_github("WSpiller/MVMR", build_vignettes = FALSE, upgrade = "never")
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(TwoSampleMR)
  library(MVMR); library(MendelianRandomization); library(ieugwasr)
})

dir.create("data", showWarnings = FALSE)
dir.create("cache", showWarnings = FALSE)
dir.create("output", showWarnings = FALSE)
seed <- 2025

#--------------------
# Data sources
#--------------------
# NMR: Buchwald et al. 2021 (PMID 32157176), GWAS Catalog GCST009971
f_nmr <- "data/NMR_GCST009971.tsv.gz"
url_nmr <- "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST009001-GCST010000/GCST009971/GCST009971_buildGRCh37.tsv.gz"
# CPD: GSCAN 2019, Liu et al. 2019 (PMID 30643251), meta-analysis without 23andMe,
# read from OpenGWAS (ieu-b-25)
id_cpd <- "ieu-b-25"
# Instrument set harmonized by Burke et al. 2025 (sensitivity analysis)
f_burke <- "data/burke_mvdat_ever.csv"
url_burke <- "https://raw.githubusercontent.com/chloeeburke/NicDep_MVMR/main/Data/mvdat_ever.csv"
# Periodontitis: FinnGen R11, Salminen et al. 2025 (doi:10.1111/jcpe.14193)
f_out <- c(diag = "data/periodontitis_diagnosis_results.txt.gz",
           cpib = "data/CPI_binary_results.txt.gz",
           cpic = "data/CPI_continuous_results.txt.gz")
out_label  <- c(diag = "Periodontitis-diagnosis", cpib = "CPI-binary", cpic = "CPI-continuous")
out_binary <- c(diag = TRUE, cpib = TRUE, cpic = FALSE)
out_ncase  <- c(diag = 38157,  cpib = 23674,  cpic = NA)
out_nctrl  <- c(diag = 209208, cpib = 149012, cpic = NA)
out_n      <- c(diag = 247365, cpib = 172686, cpic = 229398)

for (f in c(f_nmr, f_burke)) if (!file.exists(f)) {
  options(timeout = 7200)
  download.file(if (f == f_nmr) url_nmr else url_burke, f, mode = "wb")
}
stopifnot(all(file.exists(f_out)))

# Phenotypic correlation between NMR and CPD reported by Buchwald et al. (2021),
# used because the two exposure GWAS share participants (Finnish Twin Cohort)
pcor <- matrix(c(1, -0.019, -0.019, 1), 2)

#--------------------
# Helper functions
#--------------------
# Reads only the rows of a (gzipped) file that contain the requested rsIDs
read_snps <- function(file, snps) {
  tmp <- tempfile(); writeLines(snps, tmp)
  hdr <- names(fread(cmd = paste("zcat -f", shQuote(file), "| head -n 2")))
  res <- try(fread(cmd = paste("zcat -f", shQuote(file), "| grep -w -F -f", tmp),
                   header = FALSE, col.names = hdr), silent = TRUE)
  if (inherits(res, "try-error")) stop("None of the requested variants found in ", file)
  res
}
pick <- function(dt, options) {
  hit <- names(dt)[tolower(names(dt)) %in% tolower(options)]
  if (!length(hit)) stop("Column not found: ", paste(options, collapse = ", "))
  hit[1]
}
# Puts GWAS Catalog, OpenGWAS and FinnGen tables into one format
standardise <- function(dt, n = NA) {
  dt <- as.data.table(dt)
  out <- data.table(
    SNP  = dt[[pick(dt, c("rsid", "rsids", "SNP", "variant_id"))]],
    ea   = toupper(dt[[pick(dt, c("effect_allele", "alt", "ea"))]]),
    oa   = toupper(dt[[pick(dt, c("other_allele", "ref", "nea"))]]),
    beta = as.numeric(dt[[pick(dt, c("beta"))]]),
    se   = as.numeric(dt[[pick(dt, c("standard_error", "sebeta", "se"))]]),
    p    = as.numeric(dt[[pick(dt, c("p_value", "pval", "p"))]]),
    eaf  = as.numeric(dt[[pick(dt, c("effect_allele_frequency", "af_alt", "eaf"))]]))
  coln <- names(dt)[tolower(names(dt)) %in% c("samplesize", "n")]
  out$n <- if (length(coln)) as.numeric(dt[[coln[1]]]) else n
  out <- out[, .(SNP = unlist(strsplit(SNP, ","))), by = setdiff(names(out), "SNP")]
  unique(out, by = "SNP")
}
# Aligns betas to the effect allele of a reference table
align_to <- function(dt, ref) {
  m <- merge(ref[, .(SNP, ref_ea = ea, ref_oa = oa)], dt, by = "SNP")
  flip <- m$ea == m$ref_oa & m$oa == m$ref_ea
  keep <- (m$ea == m$ref_ea & m$oa == m$ref_oa) | flip
  m[flip, `:=`(beta = -beta, eaf = 1 - eaf, ea = ref_ea, oa = ref_oa)]
  m[keep, !c("ref_ea", "ref_oa")]
}
# CPD associations from OpenGWAS
cpd_get <- function(snps) standardise(as.data.table(
  ieugwasr::associations(variants = snps, id = id_cpd, proxies = 0)))
# Outcome rows. The CPI files carry no rsIDs; their variants are located by
# chromosome, position and alleles taken from the diagnosis file (same FinnGen analysis)
read_outcome <- function(k, snps) {
  hdr <- names(fread(cmd = paste("zcat -f", shQuote(f_out[k]), "| head -n 2")))
  if (any(tolower(hdr) %in% c("rsids", "rsid", "snp"))) return(read_snps(f_out[k], snps))
  mp <- read_snps(f_out["diag"], snps)
  setnames(mp, 1:4, c("chrom", "pos", "ref", "alt"))
  mp <- mp[, .(chrom = as.character(chrom), pos = as.character(pos), ref, alt, rsids)]
  tmp <- tempfile(); writeLines(paste(mp$chrom, mp$pos, mp$ref, mp$alt, sep = ":"), tmp)
  dt <- fread(cmd = paste0("zcat -f ", shQuote(f_out[k]),
    " | awk -F'\\t' 'NR==FNR{k[$1];next} FNR==1 || (($1\":\"$2\":\"$3\":\"$4) in k)' ",
    tmp, " -"), colClasses = list(character = 1:2))
  setnames(dt, 1:4, c("chrom", "pos", "ref", "alt"))
  merge(dt, mp, by = c("chrom", "pos", "ref", "alt"))
}
# Harmonises one outcome to the exposure alleles (TwoSampleMR rules, action = 2)
harmonise_out <- function(ref, k) {
  o <- standardise(read_outcome(k, ref$SNP), n = out_n[k])[SNP %in% ref$SNP]
  ex <- data.frame(SNP = ref$SNP, effect_allele.exposure = ref$ea,
                   other_allele.exposure = ref$oa, eaf.exposure = ref$eaf,
                   beta.exposure = 0, se.exposure = 1, id.exposure = "X", exposure = "X")
  ou <- data.frame(SNP = o$SNP, effect_allele.outcome = o$ea, other_allele.outcome = o$oa,
                   eaf.outcome = o$eaf, beta.outcome = o$beta, se.outcome = o$se,
                   pval.outcome = o$p, samplesize.outcome = o$n,
                   id.outcome = k, outcome = unname(out_label[k]))
  h <- as.data.table(harmonise_data(ex, ou, action = 2))[mr_keep == TRUE]
  h[, .(SNP, by = beta.outcome, byse = se.outcome, eaf_out = eaf.outcome)]
}
# Multivariable IVW: weighted regression without intercept, residual standard
# error scaling, CI and P from the t distribution (identical to MVMR::ivw_mvmr)
mv_ivw <- function(bx, by, byse) {
  co <- summary(lm(by ~ 0 + bx, weights = 1 / byse^2))$coefficients
  df <- nrow(bx) - ncol(bx); tq <- qt(0.975, df)
  data.table(exposure = sub("^bx", "", rownames(co)), b = co[, 1], se = co[, 2],
             lci = co[, 1] - tq * co[, 2], uci = co[, 1] + tq * co[, 2],
             p = co[, 4], df = df)
}
or_txt <- function(b, l, u) sprintf("%.3f (%.3f, %.3f)", exp(b), exp(l), exp(u))
