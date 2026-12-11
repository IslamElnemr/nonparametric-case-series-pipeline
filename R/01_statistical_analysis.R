# ==============================================================================
# 01_statistical_analysis.R
# Tables 1-7 for a small single-arm case series analysed with
# distribution-free methods and effect sizes.
# ==============================================================================

suppressPackageStartupMessages(library(dplyr))
source(file.path("R", "utils_stats.R"))
dir.create(file.path("output", "tables"), recursive = TRUE, showWarnings = FALSE)

dat <- read.csv(file.path("data", "synthetic_case_series_n31.csv"))
dat <- dat %>% mutate(
  aesthetic_outcome = factor(aesthetic_outcome, levels = c("Excellent", "Satisfying", "Not effective")),
  complication_any  = factor(complication_any, levels = c("No", "Yes")),
  interval_within_protocol = factor(interval_within_protocol, levels = c("Yes", "No"))
)
y <- dat$graft_survival_pct

# Helper: rank-biserial correlation from a two-sample Wilcoxon statistic
rank_biserial <- function(W, n1, n2) as.numeric(1 - 2 * W / (n1 * n2))

two_group <- function(x, g) {
  g <- droplevels(factor(g))
  wt <- suppressWarnings(wilcox.test(x ~ g, exact = FALSE))
  n <- table(g)
  data.frame(Test = "Wilcoxon rank-sum", Statistic = round(wt$statistic, 1),
             Effect_size = round(rank_biserial(wt$statistic, n[1], n[2]), 3),
             Effect_measure = "rank-biserial r", P_value = wt$p.value)
}
multi_group <- function(x, g) {
  g <- droplevels(factor(g))
  kw <- kruskal.test(x ~ g)
  eps2 <- as.numeric(kw$statistic) * (length(x) + 1) / (length(x)^2 - 1)
  data.frame(Test = "Kruskal-Wallis", Statistic = round(kw$statistic, 3),
             Effect_size = round(eps2, 3), Effect_measure = "epsilon-squared", P_value = kw$p.value)
}

# ---- Table 1: data checks and normality --------------------------------------
cont <- c("age_years", "hb", "tlc", "plt", "na", "k", "creatinine", "pt", "inr", "interval_days", "graft_survival_pct")
t1 <- do.call(rbind, lapply(cont, function(v) {
  x <- dat[[v]]
  data.frame(Variable = v, N = sum(!is.na(x)), Missing = sum(is.na(x)),
             Mean_SD = mean_sd(x, 2), Median_IQR = median_iqr(x, 2),
             Range = sprintf("%g–%g", min(x), max(x)),
             Shapiro_W = round(shapiro.test(x)$statistic, 3),
             Shapiro_P = fmt_p(shapiro.test(x)$p.value))
}))
save_table(t1, "Table1_continuous_summary_and_normality")

# ---- Table 2: categorical characteristics ------------------------------------
cats <- c("gender", "clinical_assessment", "alopecia_region", "donor_area", "interval_within_protocol",
          "follow_up_1", "follow_up_2", "aesthetic_outcome", "complications", "complication_any")
t2 <- do.call(rbind, lapply(cats, function(v) {
  tb <- table(dat[[v]])
  ci <- t(sapply(tb, function(k) binom.test(k, nrow(dat))$conf.int * 100))
  data.frame(Variable = v, Level = names(tb), n = as.integer(tb),
             Percent = round(100 * as.numeric(tb) / nrow(dat), 1),
             CI95 = sprintf("%.1f–%.1f", ci[, 1], ci[, 2]))
}))
save_table(t2, "Table2_categorical_characteristics_exactCI")

# ---- Table 3: graft survival by protocol interval ----------------------------
t3 <- cbind(Comparison = "Graft survival by interval within protocol",
            two_group(y, dat$interval_within_protocol))
t3$Groups <- paste(tapply(y, dat$interval_within_protocol, median_iqr, d = 1), collapse = " vs ")
t3$P_value <- fmt_p(t3$P_value)
save_table(t3, "Table3_graft_survival_by_interval")

# ---- Table 4: graft survival by aesthetic outcome + Holm post hoc ------------
kw <- multi_group(y, dat$aesthetic_outcome); kw$P_value <- fmt_p(kw$P_value)
save_table(cbind(data.frame(t(tapply(y, dat$aesthetic_outcome, median_iqr, d = 1)), check.names = FALSE), kw),
           "Table4_graft_survival_by_aesthetic_outcome")
pw <- suppressWarnings(pairwise.wilcox.test(y, dat$aesthetic_outcome, p.adjust.method = "holm", exact = FALSE))
pw_long <- as.data.frame(as.table(pw$p.value)); names(pw_long) <- c("Group_1", "Group_2", "P_Holm")
pw_long <- pw_long[!is.na(pw_long$P_Holm), ]; pw_long$P_Holm <- fmt_p(pw_long$P_Holm)
save_table(pw_long, "Table4B_pairwise_wilcoxon_holm")

# ---- Table 5: complications vs graft survival and aesthetic outcome ----------
t5a <- two_group(y, dat$complication_any); t5a$P_value <- fmt_p(t5a$P_value)
t5a$Groups <- paste(tapply(y, dat$complication_any, median_iqr, d = 1), collapse = " vs ")
save_table(t5a, "Table5_graft_survival_by_complication")
tab <- table(Complication = dat$complication_any, Aesthetic = dat$aesthetic_outcome)
fe <- fisher.test(tab)
cramer_v <- sqrt(suppressWarnings(chisq.test(tab, correct = FALSE))$statistic / (sum(tab) * (min(dim(tab)) - 1)))
t5b <- as.data.frame.matrix(tab); t5b$Complication <- rownames(t5b)
t5b$Fisher_P <- c(fmt_p(fe$p.value), ""); t5b$Cramers_V <- c(round(cramer_v, 3), "")
save_table(t5b[, c("Complication", levels(dat$aesthetic_outcome), "Fisher_P", "Cramers_V")],
           "Table6_complication_by_aesthetic_outcome")

# ---- Table 7: exploratory factors associated with graft survival -------------
expl <- rbind(
  { ct <- suppressWarnings(cor.test(dat$age_years, y, method = "spearman", exact = FALSE))
    data.frame(Factor = "Age (years)", Test = "Spearman", Effect_size = round(ct$estimate, 3),
               Effect_measure = "rho", P_value = ct$p.value) },
  { ct <- suppressWarnings(cor.test(dat$interval_days, y, method = "spearman", exact = FALSE))
    data.frame(Factor = "Stage interval (days)", Test = "Spearman", Effect_size = round(ct$estimate, 3),
               Effect_measure = "rho", P_value = ct$p.value) },
  cbind(Factor = "Sex", two_group(y, dat$gender)[, c("Test", "Effect_size", "Effect_measure", "P_value")]),
  cbind(Factor = "Clinical assessment", multi_group(y, dat$clinical_assessment)[, c("Test", "Effect_size", "Effect_measure", "P_value")]),
  cbind(Factor = "Donor area", multi_group(y, dat$donor_area)[, c("Test", "Effect_size", "Effect_measure", "P_value")])
)
expl$P_Holm <- fmt_p(p.adjust(expl$P_value, "holm")); expl$P_value <- fmt_p(expl$P_value)
save_table(expl, "Table7_exploratory_factors_holm")

message("Tables written to output/tables")
