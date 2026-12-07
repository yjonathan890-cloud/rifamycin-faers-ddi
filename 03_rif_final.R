###############################################################################
# 03_rif_final.R
# Rifamycin drug-drug interaction study - FINAL ANALYSIS
#
# Run AFTER scripts 01 and 02. It only reads the files they saved in
# C:/FAERS_project/derived_rif, so no FAERS text files are read and it
# finishes in a few minutes.
#
# What is new compared with script 02:
#   1. Etonogestrel reclassification: etonogestrel that is not a vaginal ring = implant.
#   2. Case-level de-duplication (same patient reported by several
#      manufacturers or from the same published case report):
#        Rule A - same sex, age, event date, reporter country, victim
#                 drug(s), exposure group and outcome term(s)
#        Rule B - same literature reference, victim drug(s), exposure
#                 group and outcome status
#        Rule C - a short list of extra duplicates found by manual review
#                 of the contraceptive audit (documented below)
#   3. Firth penalized logistic regression (package 'logistf') instead of
#      ordinary logistic regression - stable when cases are few or when
#      almost every exposed report is a case (e.g. the implant).
#   4. Antiretrovirals: rifabutin used as a second active comparator
#      (same infections, weaker inducer).
#   5. Per-drug results for every victim class.
#   Sensitivity analyses: HCP reporters only; literature reports removed;
#   without the extra de-duplication (FDA case-version de-duplication only).
#   6. Analyses organized in two layers:
#        PK  = drug level below therapeutic (shows the mechanism)
#        CLIN = clinical loss of efficacy (shows the consequence)
#
# Outputs: C:/FAERS_project/output_rif/03_*
###############################################################################

## ---- 0. Setup --------------------------------------------------------------

# One-time install of the Firth regression package (skipped if already there)
if (!requireNamespace("logistf", quietly = TRUE)) install.packages("logistf")

library(data.table)
library(logistf)

proj    <- "C:/FAERS_project"   # <-- change to your project folder (holds ascii/ and derived_ici/)
der_dir <- file.path(proj, "derived_rif")
out_dir <- file.path(proj, "output_rif")
setDTthreads(2)

sink(file.path(out_dir, "03_final_log.txt"), split = TRUE)
cat("Run started:", format(Sys.time()), "\n")

## ---- 1. Load saved data ----------------------------------------------------

drug_hits <- readRDS(file.path(der_dir, "rif_drug_hits.rds"))
demo      <- readRDS(file.path(der_dir, "rif_demo_victims.rds"))
reac      <- readRDS(file.path(der_dir, "rif_reac_all_outcomes.rds"))
keys      <- readRDS(file.path(proj, "derived_ici", "keys_dedup_all_reports.rds"))
keys      <- keys[, .(primaryid = as.numeric(primaryid), year = fda_dt %/% 10000L)]
N_total   <- nrow(keys)

# Etonogestrel reclassification: etonogestrel that is not a ring is the implant (Nexplanon/Implanon)
drug_hits[drug == "etonogestrel" & contra_type == "oral/other", contra_type := "implant"]

## ---- 2. Covariates (same definitions as script 02) -------------------------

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
  literature = !is.na(lit_ref) & nchar(trimws(lit_ref)) > 0,
  # literature reference reduced to letters/numbers, first 60 characters
  lit_key  = substr(gsub("[^a-z0-9]", "", tolower(lit_ref)), 1, 60))]

## ---- 3. Outcome definitions (identical to script 02) ------------------------

outcome_def <- list(
  thromboembolic = list(
    include = "embol|thrombos|thrombus|thrombotic|infarct|ischaemic stroke|ischemic stroke|cerebrovascular accident|transient ischaemic attack|^stroke|embolic stroke",
    # excluded: procedures, prophylaxis, non-event terms, septic/infective emboli
    # (endocarditis), tumour/foreign-material emboli, fetal/neonatal and genetic terms
    exclude = paste0("thrombocyt|haemorrhag|hemorrhag|thrombolysis|heat|sun|microangiopath|",
                     "fat embol|air embol|gas embol|septic|infective|tumour|tumor|paraneoplastic|",
                     "foreign body|cement|calcium embol|oil microembol|embolia cutis|",
                     "embolisation|embolization|radioembol|chemoembol|ectomy|prophylaxis|",
                     "stroke volume|stroke-like|ecg signs|postinfarction|post thrombotic|",
                     "migrain|bone infarction|foetal|fetal|neonatal|autosomal|device embol")),
  bleeding = list(
    include = "haemorrhag|hemorrhag|bleed|haematoma|hematoma|melaena|haematuria|epistaxis|haemoptysis",
    # excluded: tests, procedures, infections, menstrual/obstetric, congenital and neonatal terms
    exclude = paste0("withdrawal bleed|breakthrough bleeding|bleeding time|risk assessment|",
                     "evacuation|embolisation|fever|varicella|cystitis|conjunctivitis|",
                     "leukoencephalitis|encephalitis|oedema of infancy|angina bullosa|",
                     "telangiectasia|hereditary|benign familial|foetal|fetal|neonatal|newborn|",
                     "menstrual|anovulatory|intermenstrual|postmenopausal|uterine bleeding|",
                     "iud|pregnancy|partum|abortion|placenta|subchorionic|retroplacental|",
                     "chorioretinopathy|vasculitis|urticaria|dermatosis|tumour|tumor|neoplasm|cyst")),
  anticoag_level_low = list(
    include = "^anticoagulation drug level (below therapeutic|decreased)$|^international normali[sz]ed ratio decreased$",
    exclude = "^$"),
  unintended_pregnancy = list(
    include = "unintended pregnancy|pregnancy on oral contraceptive|pregnancy on contraceptive|pregnancy with (contraceptive|implant|injectable)|contracepti.*(failure|ineffective)",
    exclude = "^$"),
  opioid_withdrawal = list(
    include = "^drug withdrawal syndrome$|^withdrawal syndrome$|^opioid withdrawal syndrome$|^drug withdrawal convulsions$|^withdrawal symptom|^inadequate analgesia$",
    exclude = "neonatal|alcohol|steroid|dopamine|tobacco|nicotine"),
  hiv_virologic = list(
    include = "^virologic failure$|^virological failure$|^hiv viraemia$|^hiv viremia$",
    exclude = "^$"),
  hiv_virologic_broad = list(
    include = "^virologic failure$|^virological failure$|^hiv viraemia$|^hiv viremia$|^viral load increased$",
    exclude = "^$"),
  sot_rejection = list(
    include = "transplant rejection|^graft loss$|^graft dysfunction$|^graft failure$",
    exclude = "prophylaxis|versus host|engraft|bone marrow|stem cell"),
  immuno_level_low = list(
    include = "^immunosuppressant drug level (decreased|below therapeutic)$",
    exclude = "^$"),
  drug_level_low = list(
    include = "^drug level decreased$|^drug level below therapeutic$|^antifungal drug level (decreased|below therapeutic)$",
    exclude = "^$")
)
outcome_pts <- lapply(outcome_def, function(o)
  reac[grepl(o$include, pt, perl = TRUE) & !grepl(o$exclude, pt, perl = TRUE)])
event_ids <- lapply(outcome_pts, function(x) unique(x$primaryid))

# Supplementary Table S1: every MedDRA preferred term counted, per outcome
fwrite(rbindlist(lapply(names(outcome_pts), function(o)
  outcome_pts[[o]][, .(reports = uniqueN(primaryid)), by = pt][, outcome := o]))[
  order(outcome, -reports), .(outcome, preferred_term = pt, reports)],
  file.path(out_dir, "03_supplementary_table_S1_outcome_terms.csv"))
rm(reac); invisible(gc())   # the full reaction table is no longer needed; frees memory

## ---- 4. Exposure groups ----------------------------------------------------

exp_flags <- drug_hits[, .(
  rifampicin  = any(drug == "rifampicin"),  rifabutin = any(drug == "rifabutin"),
  rifapentine = any(drug == "rifapentine"), rifaximin = any(drug == "rifaximin"),
  inducer_aed = any(class == "inducer_aed"), comp_abx  = any(class == "comparator_abx")),
  by = primaryid]
exp_flags[, group := fcase(
  rifampicin,  "1_rifampicin",  rifabutin,   "2_rifabutin",
  rifapentine, "3_rifapentine", inducer_aed, "4_inducer_AED_posctrl",
  rifaximin,   "5_rifaximin_negctrl", comp_abx, "6_comparator_antibacterial",
  default =    "7_victim_only")]

perp_ids <- list(
  rifampicin  = unique(drug_hits[drug == "rifampicin",  primaryid]),
  rifabutin   = unique(drug_hits[drug == "rifabutin",   primaryid]),
  rifapentine = unique(drug_hits[drug == "rifapentine", primaryid]),
  inducer_aed = unique(drug_hits[class == "inducer_aed", primaryid]),
  rifaximin   = unique(drug_hits[drug == "rifaximin",   primaryid]))
pname <- c("1_rifampicin" = "rifampicin", "2_rifabutin" = "rifabutin",
           "3_rifapentine" = "rifapentine", "4_inducer_AED_posctrl" = "inducer_aed",
           "5_rifaximin_negctrl" = "rifaximin")

## ---- 5. Rule C: duplicates confirmed by manual review -------------------------
# From 02_contraceptive_case_audit.csv. Each pair/triplet describes the same
# patient (same country, event date and story) sent by different
# manufacturers but with a missing or slightly different field, so Rules A
# and B cannot catch them. The most recent/complete report is kept.
manual_dups <- c(
  106721442,  # GB, Oct 2013, etonogestrel implant (Mylan; age missing) = 106931071 / 106718133
  153782402,  # FR, Jan 2010, implant + post-abortion haemorrhage (Sanofi, age 34) = 153844694 (Merck, age 32)
  145534201,  # Levonorgestrel implant, 2017, age 25 (Bayer, GB) = 145540481 (Population Council)
  211411292   # Tufa et al. case report, Ethiopia (Lupin; age missing) = 208380391 (Organon)
)

## ---- 6. Analysis plan ------------------------------------------------------
# layer: PK (drug level) or CLIN (clinical failure)
# tier : primary / secondary / subgroup / sensitivity / control

plan <- rbindlist(list(
  data.table(analysis = "CLIN-1 anticoagulants: thromboembolism", class = "anticoagulant", drugs = list(NULL), ctype = list(NULL), outcome = "thromboembolic", layer = "CLIN", tier = "primary"),
  data.table(analysis = "CLIN-1a DOACs: thromboembolism", class = "anticoagulant", drugs = list(c("apixaban","rivaroxaban","edoxaban","dabigatran")), ctype = list(NULL), outcome = "thromboembolic", layer = "CLIN", tier = "subgroup"),
  data.table(analysis = "CLIN-1b warfarin: thromboembolism", class = "anticoagulant", drugs = list("warfarin"), ctype = list(NULL), outcome = "thromboembolic", layer = "CLIN", tier = "subgroup"),
  data.table(analysis = "CTRL anticoagulants: bleeding (neg. control outcome)", class = "anticoagulant", drugs = list(NULL), ctype = list(NULL), outcome = "bleeding", layer = "CLIN", tier = "control"),
  data.table(analysis = "CLIN-2 contraceptive implant: pregnancy", class = "contraceptive", drugs = list(NULL), ctype = list("implant"), outcome = "unintended_pregnancy", layer = "CLIN", tier = "primary"),
  data.table(analysis = "CLIN-2a oral/ring/patch contraceptives: pregnancy", class = "contraceptive", drugs = list(NULL), ctype = list(c("oral/other","ring","patch")), outcome = "unintended_pregnancy", layer = "CLIN", tier = "secondary"),
  data.table(analysis = "CTRL levonorgestrel IUD: pregnancy (neg. control victim)", class = "contraceptive", drugs = list(NULL), ctype = list("IUD"), outcome = "unintended_pregnancy", layer = "CLIN", tier = "control"),
  data.table(analysis = "CLIN-3 methadone/buprenorphine: withdrawal", class = "opioid", drugs = list(c("methadone","buprenorphine")), ctype = list(NULL), outcome = "opioid_withdrawal", layer = "CLIN", tier = "primary"),
  data.table(analysis = "CLIN-3a methadone: withdrawal", class = "opioid", drugs = list("methadone"), ctype = list(NULL), outcome = "opioid_withdrawal", layer = "CLIN", tier = "subgroup"),
  data.table(analysis = "CLIN-4 antiretrovirals: HIV virologic failure", class = "antiretroviral", drugs = list(NULL), ctype = list(NULL), outcome = "hiv_virologic", layer = "CLIN", tier = "primary"),
  data.table(analysis = "CLIN-4s antiretrovirals: broad definition", class = "antiretroviral", drugs = list(NULL), ctype = list(NULL), outcome = "hiv_virologic_broad", layer = "CLIN", tier = "sensitivity"),
  data.table(analysis = "CLIN-5 immunosuppressants: SOT rejection", class = "immunosuppressant", drugs = list(NULL), ctype = list(NULL), outcome = "sot_rejection", layer = "CLIN", tier = "secondary"),
  data.table(analysis = "PK-1 anticoagulants: drug level low", class = "anticoagulant", drugs = list(NULL), ctype = list(NULL), outcome = "anticoag_level_low", layer = "PK", tier = "primary"),
  data.table(analysis = "PK-2 azoles: drug level low", class = "azole", drugs = list(NULL), ctype = list(NULL), outcome = "drug_level_low", layer = "PK", tier = "primary"),
  data.table(analysis = "PK-3 immunosuppressants: drug level low", class = "immunosuppressant", drugs = list(NULL), ctype = list(NULL), outcome = "immuno_level_low", layer = "PK", tier = "secondary")
))

## ---- 7. Helper functions ---------------------------------------------------

crude_ror <- function(a, b, c, d) {
  if (min(a, b, c, d) == 0) { a <- a + .5; b <- b + .5; c <- c + .5; d <- d + .5 }
  r <- (a / b) / (c / d); se <- sqrt(1/a + 1/b + 1/c + 1/d)
  c(r, exp(log(r) - 1.96 * se), exp(log(r) + 1.96 * se))
}

# Ω shrinkage interaction measure (Norén et al., Stat Med 2008).
# N = database size after removing duplicates; signal if Ω025 > 0.
omega <- function(V, P, E, N) {
  both <- intersect(V, P); v_only <- setdiff(V, P); p_only <- setdiff(P, V)
  n11 <- length(both); n10 <- length(v_only); n01 <- length(p_only)
  n00 <- N - n11 - n10 - n01
  e11 <- sum(both %in% E); e10 <- sum(v_only %in% E); e01 <- sum(p_only %in% E)
  e00 <- length(E) - e11 - e10 - e01
  od <- function(f) f / (1 - f)
  f00 <- e00 / n00; f10 <- e10 / n10; f01 <- e01 / n01
  g11 <- 1 - 1 / (max(od(f00), od(f10)) + max(od(f00), od(f01)) - od(f00) + 1)
  E111 <- g11 * n11
  om <- log2((e11 + 0.5) / (E111 + 0.5))
  c(omega = om,
    lo = om - 3.3 * (e11 + 0.5)^(-1/2) - 2 * (e11 + 0.5)^(-3/2),
    hi = om + 2.4 * (e11 + 0.5)^(-1/2) - 0.5 * (e11 + 0.5)^(-3/2))
}

# Firth logistic regression; returns adjusted RORs for the chosen groups.
# 'ref' = reference group; profile-likelihood CIs for the exposure terms only.
fit_firth <- function(dt, ref, keep_groups, drop_reporter = FALSE) {
  m <- dt[group %in% keep_groups]
  m[, group := relevel(factor(group), ref = ref)]
  if (sum(m$y) < 5 || nlevels(m$group) < 2) return(NULL)
  m[, `:=`(age_cat = factor(age_cat), sex_c = factor(sex_c),
           year_f = factor(year), reporter = factor(reporter))]
  # drop covariates that have a single level in this subset
  covs <- c("age_cat", "sex_c", "year_f", if (!drop_reporter) "reporter")
  covs <- covs[sapply(covs, function(v) nlevels(droplevels(m[[v]])) > 1)]
  f <- as.formula(paste("y ~ group", if (length(covs)) paste("+", paste(covs, collapse = " + "))))
  grp_terms <- paste0("group", setdiff(levels(m$group), ref))
  fit <- tryCatch(logistf(f, data = m, plconf = which(c("(Intercept)",
                    colnames(model.matrix(f, m))[-1]) %in% grp_terms)),
                  error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  i <- match(grp_terms, names(coef(fit)))
  data.table(group = sub("^group", "", grp_terms),
             aROR = exp(coef(fit)[i]), aLo = exp(fit$ci.lower[i]), aHi = exp(fit$ci.upper[i]))
}

fmt <- function(x, lo, hi) ifelse(is.na(x), NA_character_, sprintf("%.2f (%.2f-%.2f)", x, lo, hi))

## ---- 8. Run every analysis -------------------------------------------------

res <- list(); dedup_log <- list(); per_drug <- list(); cases_list <- list(); rfb_ref <- list()
grp_main <- c("1_rifampicin", "2_rifabutin", "3_rifapentine", "4_inducer_AED_posctrl",
              "5_rifaximin_negctrl", "6_comparator_antibacterial")

for (k in seq_len(nrow(plan))) {
  p <- plan[k]
  vh <- drug_hits[role == "victim" & class == p$class]
  if (!is.null(p$drugs[[1]])) vh <- vh[drug %in% p$drugs[[1]]]
  if (!is.null(p$ctype[[1]])) vh <- vh[contra_type %in% p$ctype[[1]]]
  V <- unique(vh$primaryid)

  dt <- data.table(primaryid = V)
  dt <- merge(dt, exp_flags[, .(primaryid, group)], by = "primaryid", all.x = TRUE)
  dt[is.na(group), group := "7_victim_only"]
  dt <- merge(dt, demo[, .(primaryid, age_y, age_cat, sex_c, reporter, literature, lit_key,
                           event_dt, reporter_country)], by = "primaryid", all.x = TRUE)
  dt <- merge(dt, keys[primaryid %in% V], by = "primaryid", all.x = TRUE)
  dt[is.na(age_cat), age_cat := "unknown"]; dt[is.na(sex_c), sex_c := "unknown"]
  dt[is.na(reporter), reporter := "unknown"]; dt[is.na(literature), literature := FALSE]
  dt[, y := as.integer(primaryid %in% event_ids[[p$outcome]])]

  # Victim drug(s) and outcome term(s) of each report (used for matching)
  dt <- merge(dt, vh[, .(vset = paste(sort(unique(drug)), collapse = "+")), by = primaryid],
              by = "primaryid", all.x = TRUE)
  dt <- merge(dt, outcome_pts[[p$outcome]][primaryid %in% V,
                .(ptset = paste(sort(unique(pt)), collapse = ";")), by = primaryid],
              by = "primaryid", all.x = TRUE)
  dt[is.na(ptset), ptset := ""]

  # Copy kept BEFORE the extra de-duplication (sensitivity analysis)
  dt0 <- copy(dt)

  # ---- De-duplication (keep the most recent report = highest primaryid)
  n0 <- nrow(dt); setorder(dt, -primaryid)
  # Rule A is strict for non-cases (full event date AND known age) and a bit
  # looser for cases (any event date), because cases also share outcome terms.
  ev_ok <- !is.na(dt$event_dt) &
           ((dt$y == 0 & nchar(dt$event_dt) == 8 & !is.na(dt$age_y)) |
            (dt$y == 1 & nchar(dt$event_dt) >= 4))
  dt[, keyA := ifelse(ev_ok, paste(sex_c, round(age_y), event_dt, reporter_country,
                                   vset, group, ptset, sep = "|"), NA_character_)]
  dupA <- dt[!is.na(keyA), primaryid[duplicated(keyA)]]
  dt <- dt[!primaryid %in% dupA]
  # Rule B: same article AND same patient profile (one article can describe
  # several different patients, so sex, age and outcome terms must match too)
  dt[, keyB := ifelse(!is.na(lit_key) & nchar(lit_key) >= 20,
                      paste(lit_key, sex_c, round(age_y), vset, group, ptset, sep = "|"), NA_character_)]
  dupB <- dt[!is.na(keyB), primaryid[duplicated(keyB)]]
  dt <- dt[!primaryid %in% dupB]
  dupC <- intersect(dt$primaryid, manual_dups)
  dt <- dt[!primaryid %in% dupC]
  dropped <- c(dupA, dupB, dupC)
  dedup_log[[k]] <- data.table(analysis = p$analysis, reports_before = n0,
                               removed_ruleA = length(dupA), removed_ruleB = length(dupB),
                               removed_manual = length(dupC), reports_after = nrow(dt),
                               rif_cases_after = dt[group == "1_rifampicin", sum(y)])

  # ---- Counts
  cnt <- dt[, .(reports = .N, cases = sum(y)), by = group]
  get_n <- function(g, col) { x <- cnt[group == g, get(col)]; if (length(x)) x else 0L }
  cc <- get_n("6_comparator_antibacterial", "cases"); cn <- get_n("6_comparator_antibacterial", "reports")

  # ---- Firth models: main, HCP-only, no-literature (reference = comparator)
  adj   <- fit_firth(dt, "6_comparator_antibacterial", grp_main)
  adj_h <- fit_firth(dt[reporter == "HCP"], "6_comparator_antibacterial", grp_main, drop_reporter = TRUE)
  adj_l <- fit_firth(dt[literature == FALSE], "6_comparator_antibacterial", grp_main)
  adj_0 <- fit_firth(dt0, "6_comparator_antibacterial", grp_main)   # FDA case-version de-dup only

  # ---- Rifampicin vs rifabutin (second active comparator)
  rr <- if (get_n("1_rifampicin", "cases") >= 3 && get_n("2_rifabutin", "reports") >= 10)
          fit_firth(dt, "2_rifabutin", c("1_rifampicin", "2_rifabutin")) else NULL
  if (!is.null(rr)) rfb_ref[[k]] <- data.table(
    analysis = p$analysis, rif_cases = get_n("1_rifampicin", "cases"), rif_reports = get_n("1_rifampicin", "reports"),
    rfb_cases = get_n("2_rifabutin", "cases"), rfb_reports = get_n("2_rifabutin", "reports"),
    aROR_rifampicin_vs_rifabutin = fmt(rr$aROR, rr$aLo, rr$aHi))

  pick <- function(obj, g, a) {
    if (is.null(obj) || a < 3) return(c(NA, NA, NA))
    x <- obj[group == g]; if (!nrow(x) || !is.finite(x$aHi)) c(NA, NA, NA) else c(x$aROR, x$aLo, x$aHi) }

  Vd <- setdiff(V, dropped)
  for (g in names(pname)) {
    a <- get_n(g, "cases"); n <- get_n(g, "reports")
    if (n == 0) next
    cr <- if (a >= 3) crude_ror(a, n - a, cc, cn - cc) else c(NA, NA, NA)
    am <- pick(adj, g, a); ah <- pick(adj_h, g, a); al <- pick(adj_l, g, a)
    a0 <- dt0[group == g, sum(y)]; a0r <- pick(adj_0, g, a0)
    om <- omega(Vd, setdiff(perp_ids[[pname[[g]]]], dropped),
                setdiff(event_ids[[p$outcome]], dropped), N_total - length(dropped))
    res[[length(res) + 1]] <- data.table(
      layer = p$layer, tier = p$tier, analysis = p$analysis, outcome = p$outcome, exposure = g,
      cases = a, reports = n, comparator_cases = cc, comparator_reports = cn,
      crude_ROR = fmt(cr[1], cr[2], cr[3]),
      aROR = am[1], aROR_lo = am[2], aROR_hi = am[3],
      adj_ROR_firth = fmt(am[1], am[2], am[3]),
      adj_ROR_HCP_only = fmt(ah[1], ah[2], ah[3]),
      adj_ROR_no_literature = fmt(al[1], al[2], al[3]),
      adj_ROR_no_extra_dedup = fmt(a0r[1], a0r[2], a0r[3]),
      omega = round(om[["omega"]], 2), omega_025 = round(om[["lo"]], 2), omega_975 = round(om[["hi"]], 2))
  }

  # ---- Per-victim-drug results for rifampicin (crude, vs comparator)
  dd <- merge(dt[, .(primaryid, group, y)], unique(vh[, .(primaryid, drug)]), by = "primaryid")  # one row per report and drug
  per_drug[[k]] <- dd[group %in% c("1_rifampicin", "6_comparator_antibacterial"),
    .(rif_cases = sum(y[group == "1_rifampicin"]), rif_reports = sum(group == "1_rifampicin"),
      comp_cases = sum(y[group == "6_comparator_antibacterial"]),
      comp_reports = sum(group == "6_comparator_antibacterial")), by = drug][
    , crude_ROR := ifelse(rif_cases >= 3, {
        r <- mapply(function(a, n, c, m) paste(sprintf("%.2f", crude_ror(a, n - a, c, m - c)), collapse = "|"),
                    rif_cases, rif_reports, comp_cases, comp_reports)
        sub("^([^|]+)\\|([^|]+)\\|([^|]+)$", "\\1 (\\2-\\3)", r) }, NA_character_)][
    , analysis := p$analysis][order(-rif_reports)]

  cases_list[[k]] <- dt[group == "1_rifampicin" & y == 1, .(analysis = p$analysis, primaryid)]
  cat(sprintf("Done: %-55s rifampicin cases after de-dup = %d\n", p$analysis, get_n("1_rifampicin", "cases")))
  rm(dt); invisible(gc())   # free memory before the next analysis
}

results <- rbindlist(res)
results[, signal := fcase(
  !is.na(aROR_lo) & aROR_lo > 1 & omega_025 > 0, "aROR + Omega",
  !is.na(aROR_lo) & aROR_lo > 1,                 "aROR only",
  omega_025 > 0,                                 "Omega only",
  default =                                      "none")]

fwrite(results,                  file.path(out_dir, "03_results_final.csv"))
fwrite(rbindlist(dedup_log),     file.path(out_dir, "03_deduplication_summary.csv"))
fwrite(rbindlist(rfb_ref),       file.path(out_dir, "03_rifampicin_vs_rifabutin.csv"))
fwrite(rbindlist(per_drug, fill = TRUE)[, .(analysis, drug, rif_cases, rif_reports, comp_cases, comp_reports, crude_ROR)],
       file.path(out_dir, "03_per_victim_drug.csv"))

## ---- 9. Table 1 (rifampicin cases, after de-duplication) --------------------

cases <- merge(rbindlist(cases_list), demo, by = "primaryid", all.x = TRUE)
cases <- merge(cases, keys[primaryid %in% cases$primaryid], by = "primaryid", all.x = TRUE)
table1 <- cases[, .(
  n_cases          = .N,
  female_pct       = round(100 * mean(sex_c == "F", na.rm = TRUE), 1),
  age_median_IQR   = sprintf("%.0f (%.0f-%.0f)", median(age_y, na.rm = TRUE),
                             quantile(age_y, .25, na.rm = TRUE), quantile(age_y, .75, na.rm = TRUE)),
  age_missing_pct  = round(100 * mean(is.na(age_y)), 1),
  HCP_reporter_pct = round(100 * mean(reporter == "HCP", na.rm = TRUE), 1),
  US_pct           = round(100 * mean(reporter_country == "US", na.rm = TRUE), 1),
  literature_pct   = round(100 * mean(literature, na.rm = TRUE), 1),
  years            = paste(range(year, na.rm = TRUE), collapse = "-")), by = analysis]
fwrite(table1, file.path(out_dir, "03_table1_rifampicin_cases.csv"))

## ---- 10. Print summary ------------------------------------------------------

cat("\n======================= DE-DUPLICATION =======================\n")
print(rbindlist(dedup_log))
cat("\n========================= MAIN RESULTS =========================\n")
print(results[, .(analysis, exposure, cases, reports, adj_ROR_firth,
                  Omega = sprintf("%.2f (%.2f to %.2f)", omega, omega_025, omega_975), signal)], nrows = 300)
cat("\n================ SENSITIVITY (rifampicin only) ================\n")
print(results[exposure == "1_rifampicin", .(analysis, adj_ROR_firth, adj_ROR_HCP_only,
                                             adj_ROR_no_literature, adj_ROR_no_extra_dedup)])
cat("\n=========== RIFAMPICIN vs RIFABUTIN (Firth, adjusted) ===========\n")
print(rbindlist(rfb_ref))
cat("\n============ PER VICTIM DRUG (rifampicin, crude vs comparator) ============\n")
print(rbindlist(per_drug, fill = TRUE)[rif_reports > 0, .(analysis, drug, rif_cases, rif_reports, crude_ROR)], nrows = 300)
cat("\n=========================== TABLE 1 ===========================\n")
print(table1)
cat("\nRun finished:", format(Sys.time()), "\n")
sink()
