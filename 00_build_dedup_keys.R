# =============================================================================
# 00_build_dedup_keys.R
# Rifamycin drug–drug interaction study (FAERS 2015Q1–2026Q3)
#
# STEP 0: builds the list of unique FAERS reports used by all later scripts.
#
# What this script does:
#   1. Goes through every FAERS quarterly zip (2015Q1 to 2026Q3), ONE QUARTER
#      AT A TIME, so it fits in 8 GB of RAM.
#   2. From each quarter it reads only two things:
#        - the DEMO table's key columns for every report
#          (primaryid, caseid, caseversion, fda_dt)
#        - the FDA list of deleted cases (DELE file, where present)
#   3. Removes duplicates in three steps:
#        a. the same primaryid sent in two quarters -> keep the latest quarter
#        b. cases the FDA has deleted -> removed
#        c. one report per case: highest caseversion; ties broken by the
#           latest FDA date, then the largest primaryid
#   4. Saves the surviving reports as
#        derived_ici/keys_dedup_all_reports.rds
#      (columns: primaryid, caseid, caseversion, fda_dt, quarter)
#
# Note on provenance: this de-duplication was first written as part of the
# extraction script of an earlier study by the same team (01_ici_extract.R).
# This file keeps that script's de-duplication code UNCHANGED and drops the
# parts that were specific to that study, so the output file is identical.
# The folder name "derived_ici" is kept because scripts 01-03 read from it.
#
# Expected result: 16,141,038 reports (2015Q1–2026Q3 data as downloaded).
# Expected run time with 8 GB of RAM: roughly 15–30 minutes.
# =============================================================================


# ---- 0. Packages ------------------------------------------------------------
if (!requireNamespace("data.table", quietly = TRUE)) install.packages("data.table")
library(data.table)


# ---- 1. Folders -------------------------------------------------------------
project_dir <- "C:/FAERS_project"   # <-- change to your project folder
raw_dir     <- file.path(project_dir, "raw_zip")      # downloaded FAERS zips
out_dir     <- file.path(project_dir, "derived_ici")  # where the key file goes
tmp_dir     <- file.path(tempdir(), "faers_unzip")    # scratch space, auto-cleaned

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(tmp_dir, showWarnings = FALSE, recursive = TRUE)


# ---- 2. Helper functions ----------------------------------------------------

# Finds a file inside the zip by its table code (e.g. "DEMO").
# FAERS zips are not consistent: folders are "ascii" or "ASCII", and some
# files are named like DEMO18Q1_new.txt. This handles all of those.
find_in_zip <- function(zip_listing, code) {
  hit <- grep(paste0("(^|/)", code, "[0-9]{2}Q[1-4].*\\.txt$"),
              zip_listing, ignore.case = TRUE, value = TRUE)
  if (length(hit) == 0) return(NA_character_)
  hit[1]
}

# Unzips one table from one quarter, reads it as text, and deletes the copy.
# Column names are made lower case so 2015 and 2026 files look the same.
read_table <- function(zip_path, zip_listing, code, cols = NULL) {
  inner <- find_in_zip(zip_listing, code)
  if (is.na(inner)) return(NULL)
  unzip(zip_path, files = inner, exdir = tmp_dir, junkpaths = TRUE)
  f  <- file.path(tmp_dir, basename(inner))
  dt <- fread(f, sep = "$", quote = "", fill = TRUE, header = TRUE, colClasses = "character",
              showProgress = FALSE, encoding = "Latin-1")
  unlink(f)
  setnames(dt, tolower(names(dt)))
  if (!is.null(cols)) dt <- dt[, intersect(cols, names(dt)), with = FALSE]
  dt
}


# ---- 3. List the quarters ---------------------------------------------------
zips <- list.files(raw_dir, pattern = "\\.zip$", full.names = TRUE, ignore.case = TRUE)
# Pull "2015Q1"-style labels out of the file names so we can sort and label.
quarter_of <- function(x) {
  q <- regmatches(basename(x), regexpr("20[0-9]{2}[Qq][1-4]", basename(x)))
  if (length(q) == 0) NA_character_ else toupper(q)
}
zip_tab <- data.table(path = zips, quarter = vapply(zips, quarter_of, ""))
zip_tab <- zip_tab[!is.na(quarter)][order(quarter)]
cat("Quarters found:", nrow(zip_tab), "(", zip_tab$quarter[1], "to",
    zip_tab$quarter[nrow(zip_tab)], ")\n\n")
stopifnot(nrow(zip_tab) > 0)


# ---- 4. Loop over quarters --------------------------------------------------
keys <- dele_l <- list()

for (i in seq_len(nrow(zip_tab))) {
  zp <- zip_tab$path[i]; qt <- zip_tab$quarter[i]
  cat(sprintf("[%02d/%02d] %s ... ", i, nrow(zip_tab), qt))
  listing <- unzip(zp, list = TRUE)$Name

  # 4a. DEMO: key columns for every report (numbers use far less memory)
  demo <- read_table(zp, listing, "DEMO",
                     c("primaryid", "caseid", "caseversion", "fda_dt"))
  keys[[qt]] <- demo[, .(primaryid   = as.numeric(primaryid),
                         caseid      = as.numeric(caseid),
                         caseversion = as.integer(caseversion),
                         fda_dt      = as.integer(fda_dt),
                         quarter     = qt)]
  n_q <- nrow(demo)
  rm(demo)

  # 4b. FDA deleted-case list (present in the zips from around 2019 onward)
  dele_inner <- grep("DELE.*\\.txt$", listing, ignore.case = TRUE, value = TRUE)
  for (d in dele_inner) {
    unzip(zp, files = d, exdir = tmp_dir, junkpaths = TRUE)
    f <- file.path(tmp_dir, basename(d))
    dele_l[[paste(qt, d)]] <- data.table(caseid = as.numeric(trimws(readLines(f, warn = FALSE))))
    unlink(f)
  }

  cat(format(n_q, big.mark = ","), "reports\n")
  invisible(gc())   # free memory after each quarter
}


# ---- 5. Join quarters -------------------------------------------------------
keys    <- rbindlist(keys)
deleted <- unique(rbindlist(dele_l)[!is.na(caseid)]); rm(dele_l)
invisible(gc())


# ---- 6. De-duplication ------------------------------------------------------
n_raw <- nrow(keys)

# 6a. The same primaryid can appear in two quarters; keep its latest copy.
setorder(keys, primaryid, -quarter)
keys <- keys[!duplicated(primaryid)]
n_pid <- nrow(keys)

# 6b. Drop every case the FDA says was deleted.
keys <- keys[!caseid %in% deleted$caseid]
n_del <- nrow(keys)

# 6c. One report per case: highest caseversion; ties broken by the latest
#     FDA date, then the largest primaryid (FDA-recommended approach).
setorder(keys, caseid, -caseversion, -fda_dt, -primaryid)
keys <- keys[!duplicated(caseid)]
n_final <- nrow(keys)


# ---- 7. Save ----------------------------------------------------------------
saveRDS(keys, file.path(out_dir, "keys_dedup_all_reports.rds"))

flow <- data.table(
  step    = c("Raw report rows (all quarters)",
              "After cross-quarter primaryid repeats",
              "After removing FDA-deleted cases",
              "After latest caseversion per case"),
  reports = c(n_raw, n_pid, n_del, n_final))
fwrite(flow, file.path(out_dir, "00_dedup_flow.csv"))

cat("\n================ DATA FLOW ================\n")
print(flow)
cat("\nDone. Saved", file.path(out_dir, "keys_dedup_all_reports.rds"), "\n")
