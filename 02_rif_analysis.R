###############################################################################
# 02_rif_analysis.R
# Rifamycin drug-drug interaction study - MAIN ANALYSIS
#
# Run this AFTER 01_rif_feasibility.R. It reuses the drug matches saved by
# script 01 (derived_rif/rif_drug_hits.rds), so the DRUG files are not re-read.
#
# What this script does:
#   1. Refined outcome definitions (after review of the feasibility term lists):
#        - HIV virologic failure: HIV-specific terms only (no CMV/EBV/BK
#          viremia, no "drug resistance", which was picking up MDR-TB)
#        - Opioid withdrawal: excludes alcohol, steroid and neonatal withdrawal
#        - Transplant rejection: solid-organ only (no GVHD, no "prophylaxis
#          against transplant rejection")
#        - Azoles: drug-level outcome instead of "fungal infection"
#   2. Reads DEMO (age, sex, reporter, country, literature reference) for
#      victim-drug reports.                                    [~15-25 min]
#   3. Reads REAC for ALL reports, keeping only outcome terms, so the
#      Omega (Ω) interaction measure can use the whole database. [~15-25 min]
#   4. For each analysis: counts, crude ROR, ADJUSTED ROR (logistic
#      regression vs. comparator antibacterials), rifampicin-vs-rifabutin
#      gradient, Ω shrinkage interaction, and two sensitivity analyses
#      (healthcare professionals only; literature reports removed).
#   5. Audits the contraceptive signal (duplicates, literature, country).
#   6. Builds a "Table 1" of the rifampicin co-reported cases.
#
# Steps 2 and 3 are saved to disk, so re-running the script skips them.
# Outputs: C:/FAERS_project/output_rif/02_*
###############################################################################

## ---- 0. Setup --------------------------------------------------------------

library(data.table)

proj      <- "C:/FAERS_project"   # <-- change to your project folder (holds ascii/ and derived_ici/)
ascii_dir <- file.path(proj, "ascii")
der_dir   <- file.path(proj, "derived_rif")
out_dir   <- file.path(proj, "output_rif")
setDTthreads(2)

sink(file.path(out_dir, "02_analysis_log.txt"), split = TRUE)
cat("Run started:", format(Sys.time()), "\n")

## ---- 1. Inputs from earlier steps ------------------------------------------

drug_hits <- readRDS(file.path(der_dir, "rif_drug_hits.rds"))   # from script 01

keys <- readRDS(file.path(proj, "derived_ici", "keys_dedup_all_reports.rds"))
keys <- keys[, .(primaryid = as.numeric(primaryid), year = fda_dt %/% 10000L)]
N_total  <- nrow(keys)                     # every de-duplicated report = Ω denominator
keep_ids <- keys$primaryid
cat("De-duplicated reports:", format(N_total, big.mark = ","), "\n")

victim_ids <- unique(drug_hits[role == "victim", primaryid])
cat("Reports with any victim drug:", format(length(victim_ids), big.mark = ","), "\n")

## ---- 2. Refined outcome definitions ----------------------------------------
# 'include' and 'exclude' are patterns searched in the lower-case MedDRA PT.

outcome_def <- list(
  thromboembolic = list(
    include = "embol|thrombos|thrombus|thrombotic|infarct|ischaemic stroke|ischemic stroke|cerebrovascular accident|transient ischaemic attack|^stroke|embolic stroke",
    exclude = "thrombocyt|haemorrhag|hemorrhag|thrombolysis|heat|sun|microangiopath|fat embol|air embol|septic embol|tumour embol|tumor embol"),
  bleeding = list(                                   # negative-control outcome
    include = "haemorrhag|hemorrhag|bleed|haematoma|hematoma|melaena|haematuria|epistaxis|haemoptysis",
    exclude = "withdrawal bleed|breakthrough bleeding"),
  anticoag_level_low = list(
    include = "^anticoagulation drug level (below therapeutic|decreased)$|^international normali[sz]ed ratio decreased$",
    exclude = "^$"),
  unintended_pregnancy = list(
    include = "unintended pregnancy|pregnancy on oral contraceptive|pregnancy on contraceptive|pregnancy with (contraceptive|implant|injectable)|contracepti.*(failure|ineffective)",
    exclude = "^$"),
  opioid_withdrawal = list(
    include = "^drug withdrawal syndrome$|^withdrawal syndrome$|^opioid withdrawal syndrome$|^drug withdrawal convulsions$|^withdrawal symptom|^inadequate analgesia$",
    exclude = "neonatal|alcohol|steroid|dopamine|tobacco|nicotine"),
  hiv_virologic = list(                              # strict HIV definition
    include = "^virologic failure$|^virological failure$|^hiv viraemia$|^hiv viremia$",
    exclude = "^$"),
  hiv_virologic_broad = list(                        # sensitivity: adds viral load increased
    include = "^virologic failure$|^virological failure$|^hiv viraemia$|^hiv viremia$|^viral load increased$",
    exclude = "^$"),
  sot_rejection = list(                              # solid-organ transplant rejection
    include = "transplant rejection|^graft loss$|^graft dysfunction$|^graft failure$",
    exclude = "prophylaxis|versus host|engraft"),
  immuno_level_low = list(
    include = "^immunosuppressant drug level (decreased|below therapeutic)$",
    exclude = "^$"),
  drug_level_low = list(                             # used for azoles
    include = "^drug level decreased$|^drug level below therapeutic$|^antifungal drug level (decreased|below therapeutic)$",
    exclude = "^$")
)
union_pattern <- paste(sapply(outcome_def, `[[`, "include"), collapse = "|")

## ---- 3. DEMO pass: covariates for victim-drug reports ------------------------

demo_file <- file.path(der_dir, "rif_demo_victims.rds")
if (file.exists(demo_file)) {
  demo <- readRDS(demo_file)
} else {
  demo_files <- sort(list.files(ascii_dir, pattern = "^DEMO[0-9]{2}Q[0-9](_new)?\\.txt$",
                                recursive = TRUE, full.names = TRUE, ignore.case = TRUE))
  cat("DEMO files found:", length(demo_files), "\n")
  if (length(demo_files) != 47) warning("Expected 47 DEMO files.")
  wanted <- c("primaryid", "caseid", "event_dt", "rept_cod", "mfr_sndr", "lit_ref",
              "age", "age_cod", "sex", "occp_cod", "reporter_country")
  demo_list <- vector("list", length(demo_files))
  for (i in seq_along(demo_files)) {
    hdr <- names(fread(demo_files[i], sep = "$", quote = "", nrows = 0))
    sel <- hdr[tolower(hdr) %in% wanted]                 # same names, any letter case
    d <- fread(demo_files[i], sep = "$", quote = "", fill = TRUE,
               colClasses = "character", select = sel, showProgress = FALSE)
    setnames(d, tolower(names(d)))
    d[, primaryid := as.numeric(primaryid)]
    demo_list[[i]] <- d[primaryid %in% victim_ids]
    cat(sprintf("[%2d/%d] %s done\n", i, length(demo_files), basename(demo_files[i])))
    rm(d); invisible(gc())
  }
  demo <- unique(rbindlist(demo_list, fill = TRUE), by = "primaryid")
  rm(demo_list); invisible(gc())
  saveRDS(demo, demo_file)
}

# Age in years (FAERS stores age with a unit code)
demo[, age_y := suppressWarnings(as.numeric(age)) * fcase(
  age_cod == "YR", 1, age_cod == "DEC", 10, age_cod == "MON", 1/12,
  age_cod == "WK", 1/52, age_cod == "DY", 1/365, age_cod == "HR", 1/8760,
  default = NA_real_)]
demo[!(age_y >= 0 & age_y <= 110), age_y := NA]
demo[, `:=`(
  age_cat  = fcase(is.na(age_y), "unknown", age_y < 18, "<18", age_y < 45, "18-44",
                   age_y < 65, "45-64", age_y < 75, "65-74", default = "75+"),
  sex_c    = fcase(sex == "F", "F", sex == "M", "M", default = "unknown"),
  reporter = fcase(occp_cod %in% c("MD", "PH", "OT", "HP", "RN"), "HCP",
                   occp_cod %in% c("CN", "LW"), "non-HCP", default = "unknown"),
  literature = !is.na(lit_ref) & nchar(trimws(lit_ref)) > 0)]

## ---- 4. REAC pass: outcome terms for ALL reports -----------------------------

reac_file <- file.path(der_dir, "rif_reac_all_outcomes.rds")
if (file.exists(reac_file)) {
  reac <- readRDS(reac_file)
} else {
  reac_files <- sort(list.files(ascii_dir, pattern = "^REAC[0-9]{2}Q[0-9]\\.txt$",
                                recursive = TRUE, full.names = TRUE, ignore.case = TRUE))
  cat("REAC files found:", length(reac_files), "\n")
  reac_list <- vector("list", length(reac_files))
  for (i in seq_along(reac_files)) {
    r <- fread(reac_files[i], sep = "$", quote = "", fill = TRUE,
               colClasses = "character", select = c("primaryid", "pt"), showProgress = FALSE)
    r[, pt := tolower(trimws(pt))]
    r <- r[grepl(union_pattern, pt, perl = TRUE)]          # outcome-like terms only
    r[, primaryid := as.numeric(primaryid)]
    reac_list[[i]] <- unique(r[primaryid %in% keep_ids])
    cat(sprintf("[%2d/%d] %s done\n", i, length(reac_files), basename(reac_files[i])))
    rm(r); invisible(gc())
  }
  reac <- unique(rbindlist(reac_list))
  rm(reac_list); invisible(gc())
  saveRDS(reac, reac_file)
}

# For each outcome: the set of reports (whole database) that have it
event_ids <- lapply(outcome_def, function(o)
  unique(reac[grepl(o$include, pt, perl = TRUE) & !grepl(o$exclude, pt, perl = TRUE), primaryid]))

# Every PT counted per outcome, for term review
fwrite(rbindlist(lapply(names(outcome_def), function(o) {
  x <- reac[grepl(outcome_def[[o]]$include, pt, perl = TRUE) &
            !grepl(outcome_def[[o]]$exclude, pt, perl = TRUE), .(reports = uniqueN(primaryid)), by = pt]
  x[, outcome := o]})) [order(outcome, -reports)],
  file.path(out_dir, "02_outcome_terms_final.csv"))

## ---- 5. Exposure groups --------------------------------------------------

exp_flags <- drug_hits[, .(
  rifampicin  = any(drug == "rifampicin"),  rifabutin = any(drug == "rifabutin"),
  rifapentine = any(drug == "rifapentine"), rifaximin = any(drug == "rifaximin"),
  inducer_aed = any(class == "inducer_aed"), comp_abx  = any(class == "comparator_abx")),
  by = primaryid]

exp_flags[, group := fcase(
  rifampicin,  "1_rifampicin",
  rifabutin,   "2_rifabutin",
  rifapentine, "3_rifapentine",
  inducer_aed, "4_inducer_AED_posctrl",
  rifaximin,   "5_rifaximin_negctrl",
  comp_abx,    "6_comparator_antibacterial",
  default =    "7_victim_only")]

# Perpetrator sets across the WHOLE database (for Ω)
perp_ids <- list(
  rifampicin  = unique(drug_hits[drug == "rifampicin",  primaryid]),
  rifabutin   = unique(drug_hits[drug == "rifabutin",   primaryid]),
  rifapentine = unique(drug_hits[drug == "rifapentine", primaryid]),
  inducer_aed = unique(drug_hits[class == "inducer_aed", primaryid]),
  rifaximin   = unique(drug_hits[drug == "rifaximin",   primaryid]))

## ---- 6. Analysis plan ------------------------------------------------------
# tier: primary / negative_control / secondary / subgroup / sensitivity

plan <- rbindlist(list(
  data.table(analysis = "A1 anticoagulants",                 class = "anticoagulant",     drugs = list(NULL), ctype = list(NULL), outcome = "thromboembolic",       tier = "primary"),
  data.table(analysis = "A1 anticoagulants - bleeding",      class = "anticoagulant",     drugs = list(NULL), ctype = list(NULL), outcome = "bleeding",             tier = "negative_control_outcome"),
  data.table(analysis = "A1 anticoagulants - drug level",    class = "anticoagulant",     drugs = list(NULL), ctype = list(NULL), outcome = "anticoag_level_low",   tier = "secondary"),
  data.table(analysis = "A1a DOACs",                         class = "anticoagulant",     drugs = list(c("apixaban","rivaroxaban","edoxaban","dabigatran")), ctype = list(NULL), outcome = "thromboembolic", tier = "subgroup"),
  data.table(analysis = "A1b warfarin",                      class = "anticoagulant",     drugs = list("warfarin"), ctype = list(NULL), outcome = "thromboembolic", tier = "subgroup"),
  data.table(analysis = "A2 systemic contraceptives",        class = "contraceptive",     drugs = list(NULL), ctype = list(c("oral/other","implant","ring","patch")), outcome = "unintended_pregnancy", tier = "primary"),
  data.table(analysis = "A2a contraceptive implant",         class = "contraceptive",     drugs = list(NULL), ctype = list("implant"),    outcome = "unintended_pregnancy", tier = "subgroup"),
  data.table(analysis = "A2b oral/other contraceptive",      class = "contraceptive",     drugs = list(NULL), ctype = list("oral/other"), outcome = "unintended_pregnancy", tier = "subgroup"),
  data.table(analysis = "A2c levonorgestrel IUD (local)",    class = "contraceptive",     drugs = list(NULL), ctype = list("IUD"),        outcome = "unintended_pregnancy", tier = "negative_control_victim"),
  data.table(analysis = "A3 methadone/buprenorphine",        class = "opioid",            drugs = list(c("methadone","buprenorphine")), ctype = list(NULL), outcome = "opioid_withdrawal", tier = "primary"),
  data.table(analysis = "A3a methadone",                     class = "opioid",            drugs = list("methadone"), ctype = list(NULL), outcome = "opioid_withdrawal", tier = "subgroup"),
  data.table(analysis = "A3b other opioids",                 class = "opioid",            drugs = list(c("oxycodone","fentanyl","tramadol","morphine","hydrocodone")), ctype = list(NULL), outcome = "opioid_withdrawal", tier = "secondary"),
  data.table(analysis = "A4 antiretrovirals",                class = "antiretroviral",    drugs = list(NULL), ctype = list(NULL), outcome = "hiv_virologic",        tier = "primary"),
  data.table(analysis = "A4 antiretrovirals - broad",        class = "antiretroviral",    drugs = list(NULL), ctype = list(NULL), outcome = "hiv_virologic_broad",  tier = "sensitivity"),
  data.table(analysis = "A5 immunosuppressants - rejection", class = "immunosuppressant", drugs = list(NULL), ctype = list(NULL), outcome = "sot_rejection",        tier = "secondary"),
  data.table(analysis = "A5 immunosuppressants - level",     class = "immunosuppressant", drugs = list(NULL), ctype = list(NULL), outcome = "immuno_level_low",     tier = "secondary"),
  data.table(analysis = "A6 azoles - drug level",            class = "azole",             drugs = list(NULL), ctype = list(NULL), outcome = "drug_level_low",       tier = "secondary")
))

## ---- 7. Helper functions ---------------------------------------------------

# Crude ROR with Haldane correction when a cell is zero
crude_ror <- function(a, b, c, d) {
  if (min(a, b, c, d) == 0) { a <- a + .5; b <- b + .5; c <- c + .5; d <- d + .5 }
  r <- (a / b) / (c / d); se <- sqrt(1/a + 1/b + 1/c + 1/d)
  c(r, exp(log(r) - 1.96 * se), exp(log(r) + 1.96 * se))
}

# Ω shrinkage interaction measure (Norén et al., Stat Med 2008), whole database.
# Ω > 0 means more events with BOTH drugs than expected from each drug alone.
# Signal if the lower 95% limit (Ω025) > 0.
omega <- function(V, P, E) {
  # V = victim report ids, P = perpetrator ids, E = event ids
  both <- intersect(V, P); v_only <- setdiff(V, P); p_only <- setdiff(P, V)
  n11 <- length(both); n10 <- length(v_only); n01 <- length(p_only)
  n00 <- N_total - n11 - n10 - n01
  e11 <- sum(both %in% E);  e10 <- sum(v_only %in% E); e01 <- sum(p_only %in% E)
  e00 <- length(E) - e11 - e10 - e01
  f00 <- e00 / n00; f10 <- e10 / n10; f01 <- e01 / n01
  od <- function(f) f / (1 - f)
  g11 <- 1 - 1 / (max(od(f00), od(f10)) + max(od(f00), od(f01)) - od(f00) + 1)
  E111 <- g11 * n11
  om <- log2((e11 + 0.5) / (E111 + 0.5))
  # Credibility interval approximation (Norén 2006/2008)
  lo <- om - 3.3 * (e11 + 0.5)^(-1/2) - 2 * (e11 + 0.5)^(-3/2)
  hi <- om + 2.4 * (e11 + 0.5)^(-1/2) - 0.5 * (e11 + 0.5)^(-3/2)
  data.table(omega_n_both = n11, omega_obs = e11, omega_exp = round(E111, 1),
             omega = round(om, 2), omega_025 = round(lo, 2), omega_975 = round(hi, 2))
}

# Adjusted logistic regression, comparator antibacterials as reference.
# Returns adjusted RORs for every exposure group present.
fit_adj <- function(dt, drop_reporter = FALSE) {
  m <- dt[group != "7_victim_only"]
  m[, group := relevel(factor(group), ref = "6_comparator_antibacterial")]
  if (sum(m$y) < 10 || nlevels(m$group) < 2) return(NULL)
  f <- if (drop_reporter) y ~ group + age_cat + sex_c + factor(year)
       else               y ~ group + age_cat + sex_c + factor(year) + reporter
  fit <- tryCatch(glm(f, data = m, family = binomial()), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  co <- summary(fit)$coefficients
  rows <- grep("^group", rownames(co))
  out <- data.table(group = sub("^group", "", rownames(co)[rows]),
                    b = co[rows, 1], se = co[rows, 2])
  out[, `:=`(aROR = exp(b), aLo = exp(b - 1.96 * se), aHi = exp(b + 1.96 * se))]
  # Gradient: rifampicin vs rifabutin (should be > 1 if induction strength matters)
  v <- vcov(fit); nr <- "group1_rifampicin"; nb <- "group2_rifabutin"
  grad <- if (all(c(nr, nb) %in% rownames(v))) {
    d <- v[nr, nr] + v[nb, nb] - 2 * v[nr, nb]; diff <- coef(fit)[nr] - coef(fit)[nb]
    c(exp(diff), exp(diff - 1.96 * sqrt(d)), exp(diff + 1.96 * sqrt(d)))
  } else c(NA, NA, NA)
  list(table = out, gradient = grad)
}

fmt <- function(x, lo, hi) ifelse(is.na(x), NA_character_,
                                  sprintf("%.2f (%.2f-%.2f)", x, lo, hi))

## ---- 8. Run every analysis -------------------------------------------------

res_rows <- list(); grad_rows <- list(); count_rows <- list(); cases_list <- list()

for (k in seq_len(nrow(plan))) {
  p <- plan[k]
  vh <- drug_hits[role == "victim" & class == p$class]
  if (!is.null(p$drugs[[1]])) vh <- vh[drug %in% p$drugs[[1]]]
  if (!is.null(p$ctype[[1]])) vh <- vh[contra_type %in% p$ctype[[1]]]
  V <- unique(vh$primaryid)

  dt <- data.table(primaryid = V)
  dt <- merge(dt, exp_flags[, .(primaryid, group)], by = "primaryid", all.x = TRUE)
  dt[is.na(group), group := "7_victim_only"]
  dt <- merge(dt, demo[, .(primaryid, age_cat, sex_c, reporter, literature)], by = "primaryid", all.x = TRUE)
  dt <- merge(dt, keys[primaryid %in% V], by = "primaryid", all.x = TRUE)
  dt[is.na(age_cat), age_cat := "unknown"]; dt[is.na(sex_c), sex_c := "unknown"]
  dt[is.na(reporter), reporter := "unknown"]; dt[is.na(literature), literature := FALSE]
  dt[, y := as.integer(primaryid %in% event_ids[[p$outcome]])]

  # Counts by group
  cnt <- dt[, .(reports = .N, cases = sum(y)), by = group][order(group)]
  count_rows[[k]] <- cbind(analysis = p$analysis, outcome = p$outcome, cnt)
  get_n <- function(g, col) { x <- cnt[group == g, get(col)]; if (length(x)) x else 0L }

  # Adjusted models: main + 2 sensitivity analyses
  adj      <- fit_adj(dt)
  adj_hcp  <- fit_adj(dt[reporter == "HCP"], drop_reporter = TRUE)
  adj_nolit <- fit_adj(dt[literature == FALSE])

  for (g in c("1_rifampicin", "2_rifabutin", "3_rifapentine",
              "4_inducer_AED_posctrl", "5_rifaximin_negctrl")) {
    a <- get_n(g, "cases"); n <- get_n(g, "reports")
    if (n == 0) next
    cc <- get_n("6_comparator_antibacterial", "cases"); cn <- get_n("6_comparator_antibacterial", "reports")
    cr <- if (a >= 3) crude_ror(a, n - a, cc, cn - cc) else c(NA, NA, NA)  # need >= 3 cases
    pick <- function(obj) { if (is.null(obj)) return(c(NA, NA, NA))
      x <- obj$table[group == g]
      if (a < 3 || !nrow(x) || x$se > 10) c(NA, NA, NA) else c(x$aROR, x$aLo, x$aHi) }
    am <- pick(adj); ah <- pick(adj_hcp); al <- pick(adj_nolit)
    pname <- c("1_rifampicin" = "rifampicin", "2_rifabutin" = "rifabutin",
               "3_rifapentine" = "rifapentine", "4_inducer_AED_posctrl" = "inducer_aed",
               "5_rifaximin_negctrl" = "rifaximin")[[g]]
    om <- omega(V, perp_ids[[pname]], event_ids[[p$outcome]])
    res_rows[[length(res_rows) + 1]] <- data.table(
      analysis = p$analysis, tier = p$tier, outcome = p$outcome, exposure = g,
      cases = a, reports = n, comparator_cases = cc, comparator_reports = cn,
      crude_ROR = fmt(cr[1], cr[2], cr[3]),
      adj_ROR = fmt(am[1], am[2], am[3]), adj_lower = am[2],
      adj_ROR_HCP_only = fmt(ah[1], ah[2], ah[3]),
      adj_ROR_no_literature = fmt(al[1], al[2], al[3]), om)
  }
  # Gradient is only reported when both rifampicin and rifabutin have >= 3 cases
  if (!is.null(adj) && get_n("1_rifampicin", "cases") >= 3 && get_n("2_rifabutin", "cases") >= 3)
    grad_rows[[length(grad_rows) + 1]] <- data.table(
    analysis = p$analysis, outcome = p$outcome,
    rifampicin_vs_rifabutin_ROR = fmt(adj$gradient[1], adj$gradient[2], adj$gradient[3]))

  # Keep the rifampicin cases for Table 1 and the audit
  cases_list[[k]] <- dt[group == "1_rifampicin" & y == 1, .(analysis = p$analysis, primaryid)]
  cat(sprintf("Done: %-36s rifampicin cases = %d\n", p$analysis, get_n("1_rifampicin", "cases")))
}

results <- rbindlist(res_rows)
# Simple signal flags (both the adjusted ROR and Ω must agree).
# Estimates are left blank when an exposure group has fewer than 3 cases.
results[, signal := fcase(
  !is.na(adj_lower) & adj_lower > 1 & omega_025 > 0, "signal (aROR and Ω)",
  !is.na(adj_lower) & adj_lower > 1,                 "aROR only",
  omega_025 > 0,                                     "Ω only",
  default =                                          "no signal")]

fwrite(results,                 file.path(out_dir, "02_results_main.csv"))
fwrite(rbindlist(count_rows),   file.path(out_dir, "02_counts_by_group.csv"))
fwrite(rbindlist(grad_rows),    file.path(out_dir, "02_gradient_rifampicin_vs_rifabutin.csv"))

## ---- 9. Table 1: rifampicin co-reported cases ----------------------------------

cases <- merge(rbindlist(cases_list), demo, by = "primaryid", all.x = TRUE)
cases <- merge(cases, keys[primaryid %in% cases$primaryid], by = "primaryid", all.x = TRUE)
table1 <- cases[, .(
  n_cases        = .N,
  female_pct     = round(100 * mean(sex_c == "F", na.rm = TRUE), 1),
  age_median_IQR = sprintf("%.0f (%.0f-%.0f)", median(age_y, na.rm = TRUE),
                           quantile(age_y, .25, na.rm = TRUE), quantile(age_y, .75, na.rm = TRUE)),
  age_missing_pct = round(100 * mean(is.na(age_y)), 1),
  HCP_reporter_pct = round(100 * mean(reporter == "HCP", na.rm = TRUE), 1),
  US_pct         = round(100 * mean(reporter_country == "US", na.rm = TRUE), 1),
  literature_pct = round(100 * mean(literature, na.rm = TRUE), 1),
  years          = paste(range(year, na.rm = TRUE), collapse = "-")), by = analysis]
fwrite(table1, file.path(out_dir, "02_table1_rifampicin_cases.csv"))

## ---- 10. Audit of the contraceptive signal -------------------------------------

aud_ids <- unique(cases[grepl("^A2", analysis), primaryid])
aud <- demo[primaryid %in% aud_ids]
aud <- merge(aud, keys[primaryid %in% aud_ids], by = "primaryid", all.x = TRUE)
aud <- merge(aud, drug_hits[primaryid %in% aud_ids & class == "contraceptive",
                            .(contraceptive = paste(sort(unique(drug)), collapse = "+"),
                              type = paste(sort(unique(contra_type)), collapse = "+")), by = primaryid],
             by = "primaryid", all.x = TRUE)
aud <- merge(aud, drug_hits[primaryid %in% aud_ids & drug == "rifampicin",
                            .(rifampicin_role = paste(sort(unique(role_cod)), collapse = "+")), by = primaryid],
             by = "primaryid", all.x = TRUE)
aud <- merge(aud, reac[primaryid %in% aud_ids, .(outcome_PTs = paste(sort(unique(pt)), collapse = "; ")),
                       by = primaryid], by = "primaryid", all.x = TRUE)
# Possible duplicates: same age, sex, event date, country and product
aud[, dup_key := paste(age, sex, event_dt, reporter_country, contraceptive)]
aud[, possible_duplicate := .N > 1 & !is.na(event_dt) & event_dt != "", by = dup_key]
aud[, lit_ref := substr(lit_ref, 1, 150)]
fwrite(aud[order(year, primaryid), .(primaryid, caseid, year, event_dt, age_y, sex, reporter_country,
                                     occp_cod, rept_cod, mfr_sndr, literature, lit_ref, contraceptive,
                                     type, rifampicin_role, outcome_PTs, possible_duplicate)],
       file.path(out_dir, "02_contraceptive_case_audit.csv"))

cat("\n========== CONTRACEPTIVE AUDIT (rifampicin + unintended pregnancy) ==========\n")
cat("Cases:", nrow(aud), " | literature-based:", sum(aud$literature),
    " | possible duplicates:", sum(aud$possible_duplicate), "\n")
print(aud[, .N, by = .(year)][order(year)])
print(aud[, .N, by = .(reporter_country)][order(-N)])
print(head(aud[, .N, by = .(mfr_sndr)][order(-N)], 10))
print(aud[, .N, by = .(type)][order(-N)])

## ---- 11. Print summary ------------------------------------------------------

cat("\n=========================== MAIN RESULTS ===========================\n")
print(results[, .(analysis, exposure, cases, reports, crude_ROR, adj_ROR,
                  omega = sprintf("%.2f (%.2f to %.2f)", omega, omega_025, omega_975), signal)],
      nrows = 300)
cat("\n=================== SENSITIVITY (rifampicin only) ===================\n")
print(results[exposure == "1_rifampicin", .(analysis, adj_ROR, adj_ROR_HCP_only, adj_ROR_no_literature)])
cat("\n============ GRADIENT: rifampicin vs rifabutin (adjusted) ============\n")
print(rbindlist(grad_rows))
cat("\n============================== TABLE 1 ==============================\n")
print(table1)
cat("\nRun finished:", format(Sys.time()), "\n")
sink()
