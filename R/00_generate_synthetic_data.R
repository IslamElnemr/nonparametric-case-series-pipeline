# ==============================================================================
# 00_generate_synthetic_data.R
# Builds the synthetic single-arm case series (n = 31) used by the pipeline.
#
# Variables are drawn from a Gaussian copula whose marginal distributions and
# rank correlations were set to resemble a real surgical case series
# (graft survival after a two-stage scalp procedure). Dates are not simulated;
# only the interval between the two stages is kept. No real record is used.
# ==============================================================================

source(file.path("R", "utils_synthetic.R"))

# ---- Aggregate simulation parameters (quantile curves + latent correlations) ----
spec_margins <- list(
  age_years = list(type = "numeric", digits = 0,
    p = c(0, 0.01, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 0.99, 1),
    q = c(15.25, 15.6, 17, 17, 18, 18, 19, 20, 21.5, 23, 24, 27, 27.5, 29, 29, 29, 31.5, 34, 36, 39, 40, 40, 40)),
  gender = list(type = "categorical",
    levels = c("Female", "Male"),
    prob = c(0.194, 0.806)),
  clinical_assessment = list(type = "categorical",
    levels = c("Post-burn massive cicatricial alopecia", "Post-craniotomy incisional-induced alopecia", "Post-periosteal skull graft", "Post-scald-burn cicatricial alopecia", "Post-traumatic wound alopecia"),
    prob = c(0.194, 0.194, 0.258, 0.129, 0.226)),
  hb = list(type = "numeric", digits = 1,
    p = c(0, 0.01, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 0.99, 1),
    q = c(10.49, 10.53, 10.7, 10.9, 11, 11, 11.05, 11.2, 11.25, 11.3, 11.75, 11.8, 12.15, 12.2, 12.25, 12.3, 12.3, 12.5, 12.85, 13, 13.15, 13.27, 13.3)),
  tlc = list(type = "numeric", digits = 1,
    p = c(0, 0.01, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 0.99, 1),
    q = c(4, 4, 4, 4.3, 4.45, 4.8, 4.9, 5, 5.2, 5.2, 5.25, 5.6, 5.65, 6, 6, 6.1, 6.4, 6.7, 6.9, 7, 7.05, 7.1, 7.112)),
  plt = list(type = "numeric", digits = 0,
    p = c(0, 0.01, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 0.99, 1),
    q = c(145, 145, 145, 147, 148, 149, 151, 152, 155, 155, 158, 160, 162.5, 166, 169, 171, 172, 178, 178.5, 180, 180, 182.1, 182.6)),
  na = list(type = "numeric", digits = 0,
    p = c(0, 0.01, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 0.99, 1),
    q = c(132.4, 132.9, 135, 137, 137, 138, 138.5, 139, 139.5, 140, 141, 141, 142, 142, 142.5, 143, 143, 143, 144.5, 145, 145, 145, 145)),
  k = list(type = "numeric", digits = 1,
    p = c(0, 0.01, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 0.99, 1),
    q = c(3.9, 3.9, 3.9, 3.9, 4, 4, 4.05, 4.1, 4.15, 4.2, 4.3, 4.4, 4.5, 4.5, 4.5, 4.6, 4.6, 4.7, 4.7, 4.8, 4.85, 4.9, 4.913)),
  creatinine = list(type = "discrete",
    levels = c("0.8", "0.9", "1", "1.1"),
    prob = c(0.065, 0.355, 0.452, 0.129)),
  pt = list(type = "discrete",
    levels = c("11", "12", "13"),
    prob = c(0.452, 0.355, 0.194)),
  inr = list(type = "discrete",
    levels = c("0.8", "0.9", "1", "1.1"),
    prob = c(0.29, 0.258, 0.323, 0.129)),
  alopecia_region = list(type = "categorical",
    levels = c("Frontal", "Frontotemporal/parietal", "Temporal", "Vertex", "Occipital", "Other"),
    prob = c(0.194, 0.29, 0.065, 0.258, 0.129, 0.065)),
  interval_days = list(type = "numeric", digits = 0,
    p = c(0, 0.01, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 0.99, 1),
    q = c(3, 7.5, 25.5, 27, 29, 29, 30.5, 31, 32, 32, 34, 34, 46.5, 56, 58, 60, 65, 87, 91.5, 117, 120.5, 123.7, 124.5)),
  donor_area = list(type = "categorical",
    levels = c("Occipital", "Temporal", "Frontal flap"),
    prob = c(0.677, 0.226, 0.097)),
  follow_up_1 = list(type = "categorical",
    levels = c("Normal hair gross with few scars", "Normal hair gross with aggressive scars"),
    prob = c(0.839, 0.161)),
  follow_up_2 = list(type = "categorical",
    levels = c("Normal hair gross of all follicles", "Normal hair gross of most follicles", "Loss of some follicles", "Loss of half of follicles"),
    prob = c(0.419, 0.258, 0.226, 0.097)),
  graft_survival_pct = list(type = "discrete",
    levels = c("40", "80", "85", "90", "95", "100"),
    prob = c(0.097, 0.258, 0.129, 0.129, 0.129, 0.258)),
  aesthetic_outcome = list(type = "categorical",
    levels = c("Not effective", "Satisfying", "Excellent"),
    prob = c(0.323, 0.29, 0.387)),
  complications = list(type = "categorical",
    levels = c("None", "Dandruff", "Extensive dandruff", "Mild donor-site hematoma", "Graft loss", "Massive graft loss"),
    prob = c(0.614, 0.032, 0.129, 0.032, 0.032, 0.161))
)

# Latent (normal-scale) correlation matrix, rows/columns in the order above
spec_corr <- matrix(c(
   1.00, 0.24,-0.49, 0.10, 0.09, 0.00, 0.04, 0.27,-0.12, 0.00,-0.15,-0.28,-0.23,-0.12,-0.13, 0.35,-0.39,-0.30, 0.27,
   0.24, 1.00,-0.12,-0.08,-0.14,-0.03,-0.07, 0.12,-0.08, 0.05, 0.40,-0.07,-0.03, 0.02,-0.24,-0.11, 0.01, 0.14,-0.10,
  -0.49,-0.12, 1.00, 0.12,-0.03, 0.24,-0.06,-0.19, 0.03, 0.28, 0.20, 0.04, 0.13, 0.34, 0.26,-0.30, 0.32, 0.37,-0.24,
   0.10,-0.08, 0.12, 1.00, 0.08,-0.10,-0.14, 0.04, 0.07, 0.00,-0.02,-0.08,-0.19,-0.17,-0.13, 0.16,-0.05,-0.15, 0.01,
   0.09,-0.14,-0.03, 0.08, 1.00, 0.01, 0.15, 0.23,-0.02, 0.16, 0.03, 0.17, 0.37, 0.21,-0.06, 0.03,-0.01, 0.01,-0.08,
   0.00,-0.03, 0.24,-0.10, 0.01, 1.00, 0.02,-0.18, 0.01, 0.11,-0.01, 0.24,-0.03, 0.18, 0.31, 0.02, 0.00, 0.00,-0.15,
   0.04,-0.07,-0.06,-0.14, 0.15, 0.02, 1.00, 0.24, 0.47, 0.01,-0.36,-0.01, 0.08, 0.22, 0.22, 0.09, 0.02,-0.14,-0.08,
   0.27, 0.12,-0.19, 0.04, 0.23,-0.18, 0.24, 1.00, 0.12,-0.02,-0.02, 0.33,-0.08, 0.02,-0.31,-0.13, 0.08, 0.18,-0.27,
  -0.12,-0.08, 0.03, 0.07,-0.02, 0.01, 0.47, 0.12, 1.00,-0.21,-0.25, 0.16, 0.26, 0.10,-0.03, 0.15,-0.12,-0.18, 0.08,
   0.00, 0.05, 0.28, 0.00, 0.16, 0.11, 0.01,-0.02,-0.21, 1.00, 0.04, 0.01,-0.04, 0.08, 0.18, 0.17,-0.24,-0.16, 0.05,
  -0.15, 0.40, 0.20,-0.02, 0.03,-0.01,-0.36,-0.02,-0.25, 0.04, 1.00, 0.31, 0.07, 0.21,-0.05, 0.14,-0.13,-0.07, 0.14,
  -0.28,-0.07, 0.04,-0.08, 0.17, 0.24,-0.01, 0.33, 0.16, 0.01, 0.31, 1.00, 0.11, 0.11,-0.12, 0.06,-0.08,-0.13, 0.04,
  -0.23,-0.03, 0.13,-0.19, 0.37,-0.03, 0.08,-0.08, 0.26,-0.04, 0.07, 0.11, 1.00, 0.09, 0.10, 0.17,-0.22,-0.07, 0.13,
  -0.12, 0.02, 0.34,-0.17, 0.21, 0.18, 0.22, 0.02, 0.10, 0.08, 0.21, 0.11, 0.09, 1.00, 0.21,-0.15, 0.24, 0.20,-0.29,
  -0.13,-0.24, 0.26,-0.13,-0.06, 0.31, 0.22,-0.31,-0.03, 0.18,-0.05,-0.12, 0.10, 0.21, 1.00, 0.10,-0.08,-0.04, 0.02,
   0.35,-0.11,-0.30, 0.16, 0.03, 0.02, 0.09,-0.13, 0.15, 0.17, 0.14, 0.06, 0.17,-0.15, 0.10, 1.00,-0.95,-0.97, 0.86,
  -0.39, 0.01, 0.32,-0.05,-0.01, 0.00, 0.02, 0.08,-0.12,-0.24,-0.13,-0.08,-0.22, 0.24,-0.08,-0.95, 1.00, 0.91,-0.86,
  -0.30, 0.14, 0.37,-0.15, 0.01, 0.00,-0.14, 0.18,-0.18,-0.16,-0.07,-0.13,-0.07, 0.20,-0.04,-0.97, 0.91, 1.00,-0.84,
   0.27,-0.10,-0.24, 0.01,-0.08,-0.15,-0.08,-0.27, 0.08, 0.05, 0.14, 0.04, 0.13,-0.29, 0.02, 0.86,-0.86,-0.84, 1.00
), nrow = 19, byrow = TRUE, dimnames = list(names(spec_margins), names(spec_margins)))

spec <- list(margins = spec_margins, corr = spec_corr)

n <- 31
dat <- simulate_copula(spec, n = n, seed = 2026)

dat$patient_id <- sprintf("SYN-%02d", seq_len(n))
dat$interval_months <- round(dat$interval_days / 30)
dat$interval_within_protocol <- ifelse(dat$interval_months >= 1 & dat$interval_months <= 3, "Yes", "No")
dat$aesthetic_favorable <- ifelse(dat$aesthetic_outcome %in% c("Excellent", "Satisfying"), "Yes", "No")
dat$complication_any <- ifelse(dat$complications == "None", "No", "Yes")

dat <- dat[, c("patient_id", setdiff(names(dat), "patient_id"))]
dir.create("data", showWarnings = FALSE)
write.csv(dat, file.path("data", "synthetic_case_series_n31.csv"), row.names = FALSE)
message("Synthetic dataset written: ", nrow(dat), " rows x ", ncol(dat), " columns")
