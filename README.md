# Rifamycin-associated loss of efficacy of co-administered drugs: FAERS analysis code

Code and result files for the study *"Rifamycin-associated loss of efficacy of co-administered drugs: an active-comparator drug–drug interaction analysis of the FDA Adverse Event Reporting System, 2015–2026"*.

**Authors:** Jonathan Yarnga, Janeth Sitta Tungu, Molaym Yadav, Mary Enyo-jo Akor, Afroj Ansari, Yug Trivedi, Rahul Makwana, Jahnvi Panara, Kushal Parekh, Hitesh Vekaria  
**Affiliation:** School of Pharmacy, RK University, Rajkot, Gujarat, India
**Corresponding author:** Jonathan Yarnga (yjonathan890@rku.ac.in)
**Archived version:** Zenodo (the DOI is shown on the Zenodo record and in the GitHub release)

## Data source

FDA Adverse Event Reporting System (FAERS) quarterly ASCII files, 2015 Q1 to 2026 Q3 (47 quarters), downloaded from the FDA website. FAERS data are public and de-identified. The raw data are not redistributed here.

## Requirements

- R 4.3 or later (analyses were run in R 4.6.1)
- Packages: `data.table`, `logistf`, `ggplot2`
- About 8 GB of RAM. The scripts read one quarter at a time.

## Folder layout expected by the scripts

```
<project folder>/
  raw_zip/        FAERS quarterly zip files as downloaded (read by step 0)
  ascii/          unzipped FAERS quarterly files (DRUG, REAC, DEMO .txt)
  derived_ici/    keys_dedup_all_reports.rds  (unique report list, made by step 0)
  derived_rif/    created by script 01
  output_rif/     created by script 01; all results are written here
```

Set the project folder in the `proj <-` line near the top of each script.

## How to run

| Step | Script | What it does | Time with 8 GB of RAM |
|---|---|---|---|
| 0 | `00_build_dedup_keys.R` | Reads DEMO and the FDA deleted-case lists from the quarterly zips; keeps the latest copy of each report, removes FDA-deleted cases and keeps the latest case version of each case; saves `keys_dedup_all_reports.rds` (16,141,038 reports) | ~15–30 min |
| 1 | `01_rif_feasibility.R` | Reads all DRUG and REAC files, finds victim drugs, rifamycins, controls and comparators; feasibility counts | ~90 min |
| 2 | `02_rif_analysis.R` | Reads DEMO and REAC for covariates and outcome terms across the whole database | ~45 min |
| 3 | `03_rif_final.R` | Final analysis: case-level de-duplication, Firth-adjusted ROR, Ω interaction measure, rifabutin comparison, sensitivity analyses, per-drug results, Table 1, Supplementary Table S1 | ~75 min |
| 4 | `04_rif_figures.R` | Figures 1 and 2 and Table 2 | < 1 min |

Steps 1 and 2 save their slow parts to `derived_rif/`, so re-running them skips the file reading.

## Results included in this repository

| File | Contents |
|---|---|
| `results/03_results_final.csv` | All estimates: counts, crude ROR, Firth-adjusted ROR, sensitivity analyses, Ω |
| `results/04_table2_main_results.csv` | Table 2 of the manuscript |
| `results/03_table1_rifampicin_cases.csv` | Table 1: characteristics of rifampicin cases |
| `results/03_rifampicin_vs_rifabutin.csv` | Direct rifampicin vs rifabutin comparison |
| `results/03_per_victim_drug.csv` | Rifampicin results by individual victim drug |
| `results/03_deduplication_summary.csv` | Reports removed by each de-duplication rule, per analysis |
| `results/manual_deduplication.csv` | The four reports removed by manual review, with the report kept and the reason |
| `results/03_supplementary_table_S1_outcome_terms.csv` | Every MedDRA preferred term counted for each outcome, with report counts |
| `figures/` | Figures 1 and 2 (PDF and PNG) |

## Methods in brief

- **Design:** active-comparator case–non-case analysis. Rifampicin co-reports are compared with co-reports of non-inducing systemic antibacterials.
- **Exposure groups (mutually exclusive):** rifampicin, rifabutin, rifapentine, positive-control inducers (carbamazepine, phenytoin, phenobarbital), rifaximin (negative control), comparator antibacterials, victim drug only.
- **Models:** Firth penalized logistic regression adjusted for age group, sex, year of FDA receipt and reporter type, with profile-likelihood confidence intervals. The Ω shrinkage interaction measure (Norén et al., Stat Med 2008) is computed across the whole database.
- **Case-level de-duplication:** (A) matching sex, age, event date, country, victim drug(s), exposure group and outcome terms; (B) the same literature reference and patient profile; (C) four reports removed after manual review.
- **Sensitivity analyses:** healthcare-professional reports only; literature reports removed; without case-level de-duplication.

MedDRA® is a registered trademark of ICH. Only preferred-term names are listed here; the MedDRA dictionary itself is not distributed.

## License

Code: MIT License (see `LICENSE`). Result files: CC BY 4.0.

## How to cite

Please cite the archived code as:

Yarnga J, Tungu JS, Yadav M, Akor ME, Ansari A, Trivedi Y, Makwana R, Panara J, Parekh K, Vekaria H. *Rifamycin-associated loss of efficacy of co-administered drugs: analysis code for an active-comparator drug-drug interaction study in FAERS, 2015-2026* (v1.0.0). Zenodo.

The citation of the published article will be added here after publication.
