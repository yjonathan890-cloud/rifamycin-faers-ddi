###############################################################################
# 04_rif_figures.R
# Rifamycin drug-drug interaction study - PUBLICATION FIGURES
#
# Reads only output_rif/03_results_final.csv (made by script 03), so it is
# fast and light on memory.
#
# Figure 1: forest plot of rifampicin vs comparator antibacterials for every
#           analysis, in two layers (pharmacokinetic, clinical), with case
#           counts, Firth-adjusted ROR and Omega printed beside each row.
# Figure 2: the control check for the six primary analyses - rifampicin next
#           to rifabutin (weaker inducer), carbamazepine/phenytoin/
#           phenobarbital (positive control) and rifaximin (negative control).
#
# Each figure is saved as PDF (vector, for submission), TIFF (600 dpi, LZW)
# and PNG (for quick viewing) in C:/FAERS_project/output_rif/
###############################################################################

if (!requireNamespace("ggplot2", quietly = TRUE)) install.packages("ggplot2")
library(data.table)
library(ggplot2)

proj    <- "C:/FAERS_project"   # <-- change to your project folder (holds ascii/ and derived_ici/)
out_dir <- file.path(proj, "output_rif")
res     <- fread(file.path(out_dir, "03_results_final.csv"))

ink   <- "#1F1F1F"   # main text and marks
muted <- "#6B6B6B"   # secondary text, reference line
grid  <- "#E6E6E6"   # light guides

## ---- Shared helpers ---------------------------------------------------------

om_txt <- function(o, lo, hi) sprintf("%.2f (%.2f to %.2f)", o, lo, hi)

save_fig <- function(p, name, w, h) {
  ggsave(file.path(out_dir, paste0(name, ".pdf")),  p, width = w, height = h, units = "in")
  ggsave(file.path(out_dir, paste0(name, ".tiff")), p, width = w, height = h, units = "in",
         dpi = 600, compression = "lzw", bg = "white")
  ggsave(file.path(out_dir, paste0(name, ".png")),  p, width = w, height = h, units = "in",
         dpi = 300, bg = "white")
}

## ---- Figure 1: forest plot (rifampicin only) --------------------------------

# Row labels and order (top to bottom). '*' = secondary analysis
rows <- data.table(
  analysis = c(
    "PK-1 anticoagulants: drug level low",
    "PK-2 azoles: drug level low",
    "PK-3 immunosuppressants: drug level low",
    "CLIN-2 contraceptive implant: pregnancy",
    "CLIN-2a oral/ring/patch contraceptives: pregnancy",
    "CTRL levonorgestrel IUD: pregnancy (neg. control victim)",
    "CLIN-4 antiretrovirals: HIV virologic failure",
    "CLIN-3a methadone: withdrawal",
    "CLIN-3 methadone/buprenorphine: withdrawal",
    "CLIN-1 anticoagulants: thromboembolism",
    "CLIN-1a DOACs: thromboembolism",
    "CLIN-1b warfarin: thromboembolism",
    "CTRL anticoagulants: bleeding (neg. control outcome)",
    "CLIN-5 immunosuppressants: SOT rejection"),
  label = c(
    "Oral anticoagulants: drug level below therapeutic",
    "Azole antifungals: drug level below therapeutic",
    "Immunosuppressants: drug level below therapeutic*",
    "Etonogestrel/levonorgestrel implant: pregnancy",
    "Oral, ring or patch contraceptives: pregnancy",
    "Levonorgestrel IUD: pregnancy (control victim)",
    "Antiretrovirals: HIV virologic failure",
    "Methadone: withdrawal",
    "Methadone or buprenorphine: withdrawal",
    "Oral anticoagulants: thromboembolism",
    "\u2013 DOACs",
    "\u2013 Warfarin",
    "Oral anticoagulants: bleeding (control outcome)",
    "Immunosuppressants: solid-organ rejection*"),
  block = c(rep("Pharmacokinetic signal", 3), rep("Clinical loss of efficacy", 11)))

f1 <- merge(rows, res[exposure == "1_rifampicin"], by = "analysis", all.x = TRUE, sort = FALSE)
f1 <- f1[match(rows$analysis, analysis)]
f1[, `:=`(
  n_txt   = sprintf("%d/%d", cases, reports),
  ror_txt = ifelse(is.na(aROR), "not estimable", sprintf("%.2f (%.2f-%.2f)", aROR, aROR_lo, aROR_hi)),
  om_lab  = ifelse(cases == 0, "\u2013", om_txt(omega, omega_025, omega_975)),
  sig     = !is.na(aROR_lo) & aROR_lo > 1 & omega_025 > 0)]

# y positions with a gap and a heading line for each block
f1[, y := rev(seq_len(.N)) + ifelse(block == "Pharmacokinetic signal", 2, 0)]
heads <- data.table(y = c(max(f1$y) + 1, max(f1[block != "Pharmacokinetic signal", y]) + 1),
                    txt = c("Pharmacokinetic signal", "Clinical loss of efficacy"))

x_lim <- c(0.2, 1000)                  # log axis range
x_n <- 3.0e3; x_ror <- 3.0e4; x_om <- 4.0e5   # text columns, placed right of the axis

p1 <- ggplot(f1, aes(y = y)) +
  geom_vline(xintercept = 1, colour = muted, linewidth = 0.4, linetype = "dashed") +
  geom_errorbarh(aes(xmin = aROR_lo, xmax = pmin(aROR_hi, x_lim[2])),
                 height = 0, linewidth = 0.6, colour = ink, na.rm = TRUE) +
  geom_point(aes(x = aROR, shape = sig), size = 2.6, colour = ink, fill = ink,
             stroke = 0.7, na.rm = TRUE) +
  scale_shape_manual(values = c(`TRUE` = 21, `FALSE` = 1),
                     labels = c(`TRUE` = "Adjusted ROR and \u03A9 both above null",
                                `FALSE` = "Adjusted ROR only, or no signal"),
                     name = NULL) +
  # left labels
  geom_text(aes(x = x_lim[1] / 1.25, label = label), hjust = 1, size = 3.1, colour = ink) +
  annotate("text", x = x_lim[1] / 1.25, y = heads$y, label = heads$txt,
           hjust = 1, fontface = "bold", size = 3.3, colour = ink) +
  # right columns
  geom_text(aes(x = x_n,   label = n_txt),   hjust = 0.5, size = 3.0, colour = ink) +
  geom_text(aes(x = x_ror, label = ror_txt), hjust = 0.5, size = 3.0, colour = ink) +
  geom_text(aes(x = x_om,  label = om_lab),  hjust = 0.5, size = 3.0, colour = ink) +
  annotate("text", x = c(x_n, x_ror, x_om), y = max(f1$y) + 2.2,
           label = c("Cases/reports", "Adjusted ROR (95% CI)", "\u03A9 (95% CrI)"),
           fontface = "bold", size = 3.1, colour = ink) +
  scale_x_log10(breaks = c(0.25, 0.5, 1, 2, 5, 10, 30, 100, 500),
                labels = c("0.25", "0.5", "1", "2", "5", "10", "30", "100", "500")) +
  coord_cartesian(xlim = x_lim, ylim = c(0.5, max(f1$y) + 2.4), clip = "off") +
  labs(x = "Adjusted reporting odds ratio, rifampicin vs comparator antibacterials (log scale)",
       y = NULL) +
  theme_minimal(base_size = 10) +
  theme(axis.text.y = element_blank(), axis.title.x = element_text(colour = ink, size = 9),
        axis.text.x = element_text(colour = muted),
        panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        panel.grid.major.x = element_line(colour = grid, linewidth = 0.3),
        legend.position = "bottom", legend.text = element_text(size = 8.5, colour = ink),
        plot.margin = margin(t = 10, r = 430, b = 10, l = 255))

save_fig(p1, "04_figure1_forest_rifampicin", w = 15, h = 6.6)

## ---- Figure 2: control check for the primary analyses -------------------------

prim <- c("PK-1 anticoagulants: drug level low"          = "Anticoagulants: drug level low",
          "PK-2 azoles: drug level low"                  = "Azoles: drug level low",
          "CLIN-2 contraceptive implant: pregnancy"      = "Contraceptive implant: pregnancy",
          "CLIN-4 antiretrovirals: HIV virologic failure" = "Antiretrovirals: virologic failure",
          "CLIN-3 methadone/buprenorphine: withdrawal"   = "Methadone/buprenorphine: withdrawal",
          "CLIN-1 anticoagulants: thromboembolism"       = "Anticoagulants: thromboembolism")
expo <- c("1_rifampicin" = "Rifampicin", "2_rifabutin" = "Rifabutin (weaker inducer)",
          "4_inducer_AED_posctrl" = "Carbamazepine/phenytoin/\nphenobarbital (positive control)",
          "5_rifaximin_negctrl" = "Rifaximin (negative control)")

f2 <- res[analysis %in% names(prim) & exposure %in% names(expo)]
f2[, panel := factor(prim[analysis], levels = prim)]
f2[, who := factor(expo[exposure], levels = rev(expo))]
f2[, lab := ifelse(is.na(aROR), sprintf("n=%d, not estimable", cases),
                   sprintf("%.1f (%.1f-%.1f)", aROR, aROR_lo, aROR_hi))]
f2[, x_lab := 20000]

p2 <- ggplot(f2, aes(y = who)) +
  geom_vline(xintercept = 1, colour = muted, linewidth = 0.4, linetype = "dashed") +
  geom_errorbarh(aes(xmin = aROR_lo, xmax = pmin(aROR_hi, 1000)), height = 0,
                 linewidth = 0.55, colour = ink, na.rm = TRUE) +
  geom_point(aes(x = aROR, shape = who), size = 2.4, colour = ink, fill = ink, na.rm = TRUE) +
  geom_text(aes(x = x_lab, label = lab), hjust = 1, size = 2.6, colour = muted) +
  scale_shape_manual(values = c(21, 22, 24, 1)[4:1], guide = "none") +
  scale_x_log10(breaks = c(0.25, 1, 4, 16, 64, 256), labels = c("0.25", "1", "4", "16", "64", "256")) +
  coord_cartesian(xlim = c(0.1, 20000)) +
  facet_wrap(~ panel, ncol = 2) +
  labs(x = "Adjusted reporting odds ratio vs comparator antibacterials (log scale)", y = NULL) +
  theme_minimal(base_size = 10) +
  theme(strip.text = element_text(face = "bold", hjust = 0, colour = ink),
        axis.text.y = element_text(colour = ink, size = 8.5),
        axis.text.x = element_text(colour = muted),
        panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
        panel.grid.major.x = element_line(colour = grid, linewidth = 0.3),
        panel.spacing = unit(1.2, "lines"))

save_fig(p2, "04_figure2_controls", w = 11, h = 7)

## ---- Table 2 (manuscript-ready version of Figure 1) ---------------------------

tab2 <- f1[, .(Block = block, Analysis = label, `Cases/reports` = n_txt,
               `Comparator cases/reports` = sprintf("%d/%d", comparator_cases, comparator_reports),
               `Crude ROR (95% CI)` = crude_ROR, `Adjusted ROR (95% CI)` = ror_txt,
               `Omega (95% CrI)` = om_lab, `HCP reports only` = adj_ROR_HCP_only,
               `Literature removed` = adj_ROR_no_literature,
               `Without extra de-duplication` = adj_ROR_no_extra_dedup)]
fwrite(tab2, file.path(out_dir, "04_table2_main_results.csv"))

cat("Figures and Table 2 saved in", out_dir, "\n")
