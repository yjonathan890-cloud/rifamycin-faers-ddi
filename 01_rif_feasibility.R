###############################################################################
# 01_rif_feasibility.R
# Rifamycin drug-drug interaction study - FEASIBILITY COUNTS (go / no-go)
#
# What this script does:
#   1. Loads the list of de-duplicated FAERS reports made by
#      00_build_dedup_keys.R (16,141,038 reports, 2015Q1-2026Q3).
#   2. Reads the DRUG file of every quarter, ONE QUARTER AT A TIME (8 GB RAM),
#      and keeps only rows for the study drugs:
#        - victim drugs (anticoagulants, transplant immunosuppressants,
#          hormonal contraceptives, opioids, antiretrovirals, azole antifungals)
#        - rifamycins (rifampicin, rifabutin, rifapentine) + rifaximin
#        - positive-control inducers (carbamazepine, phenytoin, phenobarbital)
#        - comparator antibacterials (same infections, but NOT inducers)
#   3. Reads the REAC file of every quarter and keeps the reactions of reports
#      that contain a victim drug.
#   4. Counts, for each victim class, how many reports have the outcome of
#      interest with rifampicin vs. with comparator antibacterials, and gives a
#      crude ROR as a first look.
#
# Outputs go to C:/FAERS_project/output_rif/
###############################################################################

## ---- 0. Setup --------------------------------------------------------------

library(data.table)                       # fast reading and grouping of big tables

proj      <- "C:/FAERS_project"   # <-- change to your project folder (holds ascii/ and derived_ici/)
ascii_dir <- file.path(proj, "ascii")     # unzipped quarterly FAERS files
der_dir   <- file.path(proj, "derived_rif")   # intermediate files for this study
out_dir   <- file.path(proj, "output_rif")    # results for this study
dir.create(der_dir, showWarnings = FALSE)     # create the folders if missing
dir.create(out_dir, showWarnings = FALSE)

setDTthreads(2)                           # use 2 CPU threads to keep memory use low

# Everything printed from here on is also saved to a log file.
sink(file.path(out_dir, "01_feasibility_log.txt"), split = TRUE)
cat("Run started:", format(Sys.time()), "\n")

## ---- 1. De-duplicated report list (from step 0) ------------------

keys     <- readRDS(file.path(proj, "derived_ici", "keys_dedup_all_reports.rds"))
keep_ids <- as.numeric(keys$primaryid)    # only the primaryid column is needed
rm(keys); invisible(gc())                 # free memory
cat("De-duplicated reports available:", format(length(keep_ids), big.mark = ","), "\n")

## ---- 2. Drug dictionary ----------------------------------------------------
# Each row: role in the study, class, drug name we will use, and the text
# pattern searched for in DRUGNAME and PROD_AI (both upper case in FAERS).

drug_map <- rbindlist(list(
  # --- Perpetrators of interest
  data.table(role = "perpetrator", class = "rifamycin", drug = "rifampicin",
             pattern = "RIFAMP|RIFADIN|RIMACTAN|RIFATER|RIFAMATE"),
  data.table(role = "perpetrator", class = "rifamycin", drug = "rifabutin",
             pattern = "RIFABUT|MYCOBUTIN"),
  data.table(role = "perpetrator", class = "rifamycin", drug = "rifapentine",
             pattern = "RIFAPENT|PRIFTIN"),
  # --- Negative-control perpetrator (gut-only rifamycin, no systemic induction)
  data.table(role = "negctrl_perp", class = "rifaximin", drug = "rifaximin",
             pattern = "RIFAXIM|XIFAXAN"),
  # --- Positive-control perpetrators (known strong inducers)
  data.table(role = "posctrl_perp", class = "inducer_aed", drug = "carbamazepine",
             pattern = "CARBAMAZEPIN|TEGRETOL"),
  data.table(role = "posctrl_perp", class = "inducer_aed", drug = "phenytoin",
             pattern = "PHENYTOIN|DILANTIN"),
  data.table(role = "posctrl_perp", class = "inducer_aed", drug = "phenobarbital",
             pattern = "PHENOBARB|PRIMIDON"),
  # --- Active-comparator antibacterials (not enzyme inducers)
  data.table(role = "comparator", class = "comparator_abx",
             drug = c("vancomycin", "daptomycin", "linezolid", "cefazolin",
                      "ceftriaxone", "cefepime", "levofloxacin", "moxifloxacin",
                      "ciprofloxacin", "doxycycline", "amoxicillin",
                      "piperacillin", "meropenem", "clindamycin",
                      "isoniazid", "ethambutol", "pyrazinamide"),
             pattern = c("VANCOMYCIN", "DAPTOMYCIN", "LINEZOLID", "CEFAZOLIN",
                         "CEFTRIAXON", "CEFEPIM", "LEVOFLOXACIN", "MOXIFLOXACIN",
                         "CIPROFLOXACIN", "DOXYCYCLIN", "AMOXICILLIN",
                         "PIPERACILLIN", "MEROPENEM", "CLINDAMYCIN",
                         "ISONIAZID", "ETHAMBUTOL", "PYRAZINAMID")),
  # --- Victim class 1: oral anticoagulants
  data.table(role = "victim", class = "anticoagulant",
             drug = c("apixaban", "rivaroxaban", "edoxaban", "dabigatran", "warfarin"),
             pattern = c("APIXABAN|ELIQUIS", "RIVAROXABAN|XARELTO",
                         "EDOXABAN|SAVAYSA|LIXIANA", "DABIGATRAN|PRADAXA",
                         "WARFARIN|COUMADIN|JANTOVEN")),
  # --- Victim class 2: transplant immunosuppressants
  data.table(role = "victim", class = "immunosuppressant",
             drug = c("tacrolimus", "ciclosporin", "sirolimus"),
             pattern = c("TACROLIMUS|PROGRAF|ENVARSUS|ADVAGRAF|ASTAGRAF",
                         "CICLOSPORIN|CYCLOSPORIN|NEORAL|SANDIMMUN|GENGRAF",
                         "SIROLIMUS|RAPAMUNE")),
  # --- Victim class 3: hormonal contraceptives
  data.table(role = "victim", class = "contraceptive",
             drug = c("levonorgestrel", "etonogestrel", "ethinylestradiol",
                      "norethisterone", "desogestrel", "drospirenone",
                      "norgestimate", "norelgestromin"),
             pattern = c("LEVONORGESTREL|MIRENA|KYLEENA|SKYLA|LILETTA",
                         "ETONOGESTREL|NEXPLANON|IMPLANON|NUVARING",
                         "ETHINYL",
                         "NORETHINDRON|NORETHISTERON",
                         "DESOGESTREL", "DROSPIRENON", "NORGESTIMAT",
                         "NORELGESTROMIN|XULANE")),
  # --- Victim class 4: opioids
  data.table(role = "victim", class = "opioid",
             drug = c("methadone", "buprenorphine", "oxycodone", "fentanyl",
                      "tramadol", "morphine", "hydrocodone"),
             pattern = c("METHADON|DOLOPHINE", "BUPRENORPH|SUBOXONE|SUBUTEX|ZUBSOLV|SUBLOCADE",
                         "OXYCODON|OXYCONTIN|PERCOCET", "FENTANYL|DURAGESIC",
                         "TRAMADOL|ULTRAM", "MORPHIN", "HYDROCODON|VICODIN|NORCO")),
  # --- Victim class 5: antiretrovirals
  data.table(role = "victim", class = "antiretroviral",
             drug = c("dolutegravir", "bictegravir", "raltegravir", "elvitegravir",
                      "rilpivirine", "cabotegravir", "doravirine", "darunavir",
                      "atazanavir", "lopinavir", "efavirenz", "nevirapine",
                      "lenacapavir"),
             pattern = c("DOLUTEGRAVIR|TIVICAY|TRIUMEQ|JULUCA|DOVATO",
                         "BICTEGRAVIR|BIKTARVY", "RALTEGRAVIR|ISENTRESS",
                         "ELVITEGRAVIR|GENVOYA|STRIBILD",
                         "RILPIVIRIN|EDURANT|COMPLERA|ODEFSEY|JULUCA|CABENUVA",
                         "CABOTEGRAVIR|VOCABRIA|APRETUDE|CABENUVA",
                         "DORAVIRIN|PIFELTRO|DELSTRIGO",
                         "DARUNAVIR|PREZISTA|PREZCOBIX|SYMTUZA",
                         "ATAZANAVIR|REYATAZ|EVOTAZ", "LOPINAVIR|KALETRA",
                         "EFAVIRENZ|SUSTIVA|ATRIPLA|SYMFI",
                         "NEVIRAPIN|VIRAMUNE", "LENACAPAVIR|SUNLENCA|YEZTUGO")),
  # --- Victim class 6: azole antifungals
  data.table(role = "victim", class = "azole",
             drug = c("voriconazole", "itraconazole", "posaconazole", "isavuconazole"),
             pattern = c("VORICONAZOL|VFEND", "ITRACONAZOL|SPORANOX",
                         "POSACONAZOL|NOXAFIL", "ISAVUCONAZ|CRESEMBA"))
))

# One combined pattern used as a quick first filter on each quarter
all_pattern <- paste(drug_map$pattern, collapse = "|")

## ---- 3. Find the quarterly files -------------------------------------------

drug_files <- sort(list.files(ascii_dir, pattern = "^DRUG[0-9]{2}Q[0-9]\\.txt$",
                              recursive = TRUE, full.names = TRUE, ignore.case = TRUE))
reac_files <- sort(list.files(ascii_dir, pattern = "^REAC[0-9]{2}Q[0-9]\\.txt$",
                              recursive = TRUE, full.names = TRUE, ignore.case = TRUE))
cat("DRUG files found:", length(drug_files), " REAC files found:", length(reac_files), "\n")
if (length(drug_files) != 47 || length(reac_files) != 47)
  warning("Expected 47 files of each type (2015Q1-2026Q3). Check the ascii folder.")

## ---- 4. PASS 1: DRUG files -> drug hits ------------------------------------
# Saved to disk, so if you re-run the script this slow step is skipped.

hits_file <- file.path(der_dir, "rif_drug_hits.rds")

if (file.exists(hits_file)) {
  drug_hits <- readRDS(hits_file)
  cat("Loaded saved drug hits:", format(nrow(drug_hits), big.mark = ","), "rows\n")
} else {
  hits_list <- vector("list", length(drug_files))
  for (i in seq_along(drug_files)) {
    f <- drug_files[i]
    # Read only the 5 columns we need; every column as text ('$' separated)
    d <- fread(f, sep = "$", quote = "", fill = TRUE, colClasses = "character",
               select = c("primaryid", "role_cod", "drugname", "prod_ai", "route"),
               showProgress = FALSE)
    d[, txt := toupper(paste(drugname, prod_ai))]        # search both name fields
    d <- d[grepl(all_pattern, txt, perl = TRUE)]           # quick filter: any drug of interest
    d[, primaryid := as.numeric(primaryid)]
    d <- d[primaryid %in% keep_ids]                        # keep de-duplicated reports only

    # Assign each row to every dictionary drug it matches (combination
    # products such as JULUCA match two drugs, which is what we want)
    out <- rbindlist(lapply(seq_len(nrow(drug_map)), function(j) {
      m <- d[grepl(drug_map$pattern[j], txt, perl = TRUE),
             .(primaryid, role_cod, drugname, route)]
      m[, `:=`(role = drug_map$role[j], class = drug_map$class[j],
                            drug = drug_map$drug[j])]
      m
    }))

    # Remove non-systemic immunosuppressant use (eye drops, skin ointments)
    out <- out[!(class == "immunosuppressant" &
                 (grepl("TOPIC|CUTANE|OPHTHAL|INTRAOCUL", toupper(route)) |
                  grepl("PROTOPIC|RESTASIS|CEQUA|VEVYE|OINT|OPHTH|EYE", toupper(drugname))))]

    # Contraceptive delivery type (the levonorgestrel IUD acts locally,
    # so it should NOT show an inducer effect: a useful internal control)
    out[class == "contraceptive", contra_type := fcase(
      grepl("MIRENA|KYLEENA|SKYLA|LILETTA|JAYDESS|INTRAUTER", toupper(drugname)) |
        grepl("INTRAUTER", toupper(route)), "IUD",
      grepl("NEXPLANON|IMPLANON|JADELLE|IMPLANT", toupper(drugname)) |
        grepl("SUBDERMAL|IMPLANT", toupper(route)), "implant",
      grepl("NUVARING|RING|ANNOVERA", toupper(drugname)) |
        grepl("VAGINAL", toupper(route)), "ring",
      grepl("XULANE|PATCH|EVRA|TWIRLA", toupper(drugname)) |
        grepl("TRANSDERMAL", toupper(route)), "patch",
      default = "oral/other")]

    hits_list[[i]] <- unique(out[, .(primaryid, role_cod, role, class, drug, contra_type)])
    cat(sprintf("[%2d/%d] %s : %s matched rows\n", i, length(drug_files),
                basename(f), format(nrow(hits_list[[i]]), big.mark = ",")))
    rm(d, out); invisible(gc())
  }
  drug_hits <- rbindlist(hits_list, fill = TRUE)
  rm(hits_list); invisible(gc())
  saveRDS(drug_hits, hits_file)
}

## ---- 5. PASS 2: REAC files -> outcome reactions -----------------------------

# Outcome definitions (searched in the lower-case preferred term, PT).
# Data-derived lists of MedDRA preferred terms; every matched PT is
# written to a CSV for review.
outcomes <- list(
  thromboembolic = list(
    include = "embol|thrombos|thrombus|thrombotic|infarct|ischaemic stroke|ischemic stroke|cerebrovascular accident|transient ischaemic attack|^stroke|embolic stroke",
    exclude = "thrombocyt|haemorrhag|hemorrhag|thrombolysis|heat|sun|microangiopath|fat embol|air embol|septic embol|tumour embol|tumor embol"),
  bleeding = list(                         # NEGATIVE-control outcome for anticoagulants
    include = "haemorrhag|hemorrhag|bleed|haematoma|hematoma|melaena|haematuria|epistaxis|haemoptysis",
    exclude = "^$"),
  rejection = list(
    include = "rejection|graft loss|graft dysfunction|graft failure|graft versus host",
    exclude = "^$"),
  unintended_pregnancy = list(
    include = "unintended pregnancy|pregnancy on oral contraceptive|pregnancy on contraceptive|pregnancy with contraceptive|pregnancy with implant|pregnancy with injectable|contracepti.*(failure|ineffective)",
    exclude = "^$"),
  withdrawal = list(
    include = "withdrawal syndrome|withdrawal symptom|drug withdrawal|opioid withdrawal|inadequate analgesia",
    exclude = "neonatal|foetal|fetal"),
  virologic_failure = list(
    include = "virologic|virological|viral load increased|viraemia|viremia|hiv.*resistan|drug resistance|pathogen resistance|viral mutation|genotype drug resistance",
    exclude = "^$"),
  fungal_breakthrough = list(
    include = "fungal infection|aspergill|candid|mucormyc|fusari|cryptococc|histoplasm|coccidioid",
    exclude = "test|antigen positive$"),
  loss_of_efficacy_generic = list(
    include = "drug ineffective|therapeutic product effect decreased|therapeutic response decreased|drug level decreased|level below therapeutic|treatment failure|therapeutic product ineffective",
    exclude = "unapproved"),
  drug_interaction_pt = list(
    include = "^drug interaction$",
    exclude = "^$")
)

# Which outcome is PRIMARY for each victim class
primary_outcome <- c(anticoagulant     = "thromboembolic",
                     immunosuppressant = "rejection",
                     contraceptive     = "unintended_pregnancy",
                     opioid            = "withdrawal",
                     antiretroviral    = "virologic_failure",
                     azole             = "fungal_breakthrough")

any_outcome_pattern <- paste(sapply(outcomes, `[[`, "include"), collapse = "|")
victim_ids <- unique(drug_hits[role == "victim", primaryid])
cat("Reports with any victim drug:", format(length(victim_ids), big.mark = ","), "\n")

reac_file_out <- file.path(der_dir, "rif_victim_reac.rds")
if (file.exists(reac_file_out)) {
  reac <- readRDS(reac_file_out)
} else {
  reac_list <- vector("list", length(reac_files))
  for (i in seq_along(reac_files)) {
    r <- fread(reac_files[i], sep = "$", quote = "", fill = TRUE,
               colClasses = "character", select = c("primaryid", "pt"),
               showProgress = FALSE)
    r[, primaryid := as.numeric(primaryid)]
    r <- r[primaryid %in% victim_ids]                     # victim-drug reports only
    r[, pt := tolower(trimws(pt))]
    reac_list[[i]] <- unique(r[grepl(any_outcome_pattern, pt, perl = TRUE)])  # outcome-like PTs only
    cat(sprintf("[%2d/%d] %s done\n", i, length(reac_files), basename(reac_files[i])))
    rm(r); invisible(gc())
  }
  reac <- unique(rbindlist(reac_list))
  rm(reac_list); invisible(gc())
  saveRDS(reac, reac_file_out)
}

# Flag each reaction row with each outcome, then keep one row per report
for (o in names(outcomes)) {
  reac[, (o) := grepl(outcomes[[o]]$include, pt, perl = TRUE) &
                !grepl(outcomes[[o]]$exclude, pt, perl = TRUE)]
}

# List of every PT counted under each outcome -> for manual review
pt_review <- rbindlist(lapply(names(outcomes), function(o)
  reac[get(o) == TRUE, .(reports = uniqueN(primaryid)), by = pt][, outcome := o]))
setcolorder(pt_review, c("outcome", "pt", "reports"))
fwrite(pt_review[order(outcome, -reports)], file.path(out_dir, "outcome_terms_for_review.csv"))

report_flags <- reac[, lapply(.SD, any), by = primaryid, .SDcols = names(outcomes)]

## ---- 6. Exposure groups per victim class -----------------------------------

# Report-level indicators for perpetrators and comparators (any reported role)
exp_flags <- drug_hits[, .(
  rifampicin  = any(drug == "rifampicin"),
  rifabutin   = any(drug == "rifabutin"),
  rifapentine = any(drug == "rifapentine"),
  rifaximin   = any(drug == "rifaximin"),
  inducer_aed = any(class == "inducer_aed"),
  comp_abx    = any(class == "comparator_abx"),
  interacting_role = any(role_cod == "I")       # reporter coded a drug as 'interacting'
), by = primaryid]

classes <- names(primary_outcome)
results <- list(); per_drug <- list()

for (cl in classes) {
  ids <- unique(drug_hits[role == "victim" & class == cl, primaryid])
  dt  <- data.table(primaryid = ids)
  dt  <- merge(dt, exp_flags,    by = "primaryid", all.x = TRUE)
  dt  <- merge(dt, report_flags, by = "primaryid", all.x = TRUE)
  for (v in c(names(outcomes))) set(dt, which(is.na(dt[[v]])), v, FALSE)

  # Mutually exclusive exposure groups (a report goes in the first that applies)
  dt[, group := fcase(
    rifampicin,                                    "1_rifampicin",
    rifabutin,                                     "2_rifabutin",
    rifapentine,                                   "3_rifapentine",
    inducer_aed,                                   "4_inducer_AED_posctrl",
    rifaximin,                                     "5_rifaximin_negctrl",
    comp_abx,                                      "6_comparator_antibacterial",
    default =                                      "7_victim_only")]

  po <- primary_outcome[[cl]]
  tab <- dt[, .(reports         = .N,
                primary_outcome = sum(get(po)),
                bleeding_negctrl_outcome = if (cl == "anticoagulant") sum(bleeding) else NA_integer_,
                generic_loss_of_efficacy = sum(loss_of_efficacy_generic),
                drug_interaction_PT      = sum(drug_interaction_pt),
                interacting_role_coded   = sum(interacting_role)),
            by = group][order(group)]
  tab[, `:=`(victim_class = cl, primary_outcome_name = po)]
  results[[cl]] <- tab

  # Rifampicin co-reports broken down by individual victim drug
  rif_ids <- dt[group == "1_rifampicin", primaryid]
  pdrug <- drug_hits[role == "victim" & class == cl & primaryid %in% rif_ids,
                     .(primaryid, drug, contra_type)]
  pdrug <- unique(merge(pdrug, dt[, c("primaryid", po), with = FALSE], by = "primaryid"))
  if (cl != "contraceptive") pdrug[, contra_type := NA_character_]  # type only matters for contraceptives
  pdrug <- unique(pdrug)
  per_drug[[cl]] <- pdrug[, .(rifampicin_coreports = uniqueN(primaryid),
                              with_primary_outcome = uniqueN(primaryid[get(po)])),
                          by = .(drug, contra_type)][, victim_class := cl]
}

counts <- rbindlist(results)
setcolorder(counts, c("victim_class", "primary_outcome_name", "group"))
fwrite(counts, file.path(out_dir, "feasibility_counts_by_group.csv"))
fwrite(rbindlist(per_drug, fill = TRUE)[order(victim_class, -rifampicin_coreports)],
       file.path(out_dir, "feasibility_rifampicin_by_victim_drug.csv"))

## ---- 7. Crude RORs (first look only - NOT the final analysis) --------------

crude_ror <- function(a, b, c, d) {
  # Haldane correction (add 0.5 to every cell) when any cell is zero
  if (min(a, b, c, d) == 0) { a <- a + .5; b <- b + .5; c <- c + .5; d <- d + .5 }
  ror <- (a / b) / (c / d); se <- sqrt(1/a + 1/b + 1/c + 1/d)
  c(ROR = ror, lower = exp(log(ror) - 1.96 * se), upper = exp(log(ror) + 1.96 * se))
}

ror_rows <- list()
for (cl in classes) {
  t <- counts[victim_class == cl]
  get_n <- function(g, col) { x <- t[group == g, get(col)]; if (length(x)) x else 0 }
  for (g in c("1_rifampicin", "2_rifabutin", "3_rifapentine",
              "4_inducer_AED_posctrl", "5_rifaximin_negctrl")) {
    for (ref in c("6_comparator_antibacterial", "7_victim_only")) {
      a <- get_n(g, "primary_outcome");   b <- get_n(g, "reports") - a
      c <- get_n(ref, "primary_outcome"); d <- get_n(ref, "reports") - c
      if (a + b == 0) next
      r <- crude_ror(a, b, c, d)
      ror_rows[[length(ror_rows) + 1]] <- data.table(
        victim_class = cl, outcome = primary_outcome[[cl]], exposed = g, reference = ref,
        cases_exposed = a, reports_exposed = a + b,
        ROR = round(r[["ROR"]], 2), lower95 = round(r[["lower"]], 2), upper95 = round(r[["upper"]], 2))
    }
  }
  # Negative-control outcome: bleeding with anticoagulants should NOT rise
  if (cl == "anticoagulant") {
    a <- get_n("1_rifampicin", "bleeding_negctrl_outcome"); b <- get_n("1_rifampicin", "reports") - a
    c <- get_n("6_comparator_antibacterial", "bleeding_negctrl_outcome")
    d <- get_n("6_comparator_antibacterial", "reports") - c
    r <- crude_ror(a, b, c, d)
    ror_rows[[length(ror_rows) + 1]] <- data.table(
      victim_class = cl, outcome = "bleeding (negative control)", exposed = "1_rifampicin",
      reference = "6_comparator_antibacterial", cases_exposed = a, reports_exposed = a + b,
      ROR = round(r[["ROR"]], 2), lower95 = round(r[["lower"]], 2), upper95 = round(r[["upper"]], 2))
  }
}
rors <- rbindlist(ror_rows)
fwrite(rors, file.path(out_dir, "crude_ROR_first_look.csv"))

## ---- 8. Go / no-go summary --------------------------------------------------

go <- counts[group == "1_rifampicin",
             .(victim_class, rifampicin_reports = reports,
               rifampicin_with_primary_outcome = primary_outcome)]
go[, decision := fcase(rifampicin_with_primary_outcome >= 20, "GO (>=20 cases)",
                       rifampicin_with_primary_outcome >= 5,  "BORDERLINE (5-19)",
                       default =                              "NO-GO (<5)")]
fwrite(go, file.path(out_dir, "go_no_go_summary.csv"))

cat("\n================ GO / NO-GO ================\n"); print(go)
cat("\n=========== COUNTS BY EXPOSURE GROUP ===========\n"); print(counts, nrows = 200)
cat("\n=========== CRUDE ROR (first look) ===========\n");  print(rors, nrows = 200)
cat("\nClasses rated GO:", sum(grepl("^GO", go$decision)), "of", nrow(go),
    "\nRule agreed: proceed if at least 3 classes are GO.\n")
cat("Run finished:", format(Sys.time()), "\n")
sink()
