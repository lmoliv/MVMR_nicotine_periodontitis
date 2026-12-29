# MVMR of nicotine metabolism, cigarettes per day and periodontitis

R code for the study "Disentangling the effects of circulating nicotine from those of other tobacco smoke constituents on periodontitis: a multivariable Mendelian randomization study" (Oliveira LM, Oliveira JPM, Siqueira LS, Zaleski CB, Zanatta FB).

## Data

All analyses use publicly available summary statistics. No individual-level data were accessed.

| Phenotype | Source | Access |
| --- | --- | --- |
| Nicotine metabolite ratio (NMR) | Buchwald et al., 2021 | GWAS Catalog GCST009971 (downloaded by `00_setup_functions.R`) |
| Cigarettes per day (CPD) | GSCAN 2019, Liu et al., 2019, without 23andMe | IEU OpenGWAS `ieu-b-25` (queried through the API) |
| CPD, sensitivity analysis | Instrument set harmonized by Burke et al., 2025 | [chloeeburke/NicDep_MVMR](https://github.com/chloeeburke/NicDep_MVMR) (downloaded by `00_setup_functions.R`) |
| Periodontitis-diagnosis, CPI-binary, CPI-continuous | FinnGen R11, Salminen et al., 2025 | [summary_statistics_periodontitis.zip](https://storage.googleapis.com/fg-publication-green-public/F_2023_026_20250625/summary_statistics_periodontitis.zip), released with Salminen et al. (2025); unzip and place the three files in `data/`|

## Scripts

Run in order. Each script reads what the previous one saved in `cache/` and writes tables to `output/`.

| Script | Content |
| --- | --- |
| `00_setup_functions.R` | Packages, file paths, helper functions (sourced by all scripts) |
| `01_instruments_nmrBuchwald2021_cpdLiu2019_paroSalminen2025.R` | Instrument selection and harmonisation with the outcomes |
| `02_mr_nmrBuchwald2021_cpdLiu2019_paroSalminen2025.R` | Univariable MR, positive control, Wald ratios, heterogeneity, MR-Steiger |
| `03_MVmr_nmrBuchwald2021_cpdLiu2019_paroSalminen2025.R` | Primary MVMR and sensitivity analyses |
| `04_MVmr_nmrBuchwald2021_cpdLiu2019noUKBB_paroSalminen2025.R` | MVMR with the instrument set of Burke et al. |
| `05_excluded_effects_power_phewas.R` | Effects excluded by the confidence interval, minimum detectable ORs, phenome-wide look-up |

The LD clumping and LD matrices use the 1000 Genomes European reference panel through the IEU OpenGWAS API, which requires a token saved in `.Renviron` as `OPENGWAS_JWT=<token>`.

## Software

R 4.6.2; TwoSampleMR 0.7.9; MVMR 0.4.8; MendelianRandomization 0.10.0; ieugwasr 1.1.0.9000; data.table 1.18.6.1. The random seed is fixed at 2025.

## License

MIT
