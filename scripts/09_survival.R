# =============================================================================
# Step 11: Survival analysis (are the MOFA+ factors linked to survival?)
# =============================================================================
# What this script does:
#   1) tests every MOFA+ factor against overall survival with Cox regression
#   2) asks whether a factor still matters after age and grade are taken
#      into account, and after the IDH/codel group is taken into account
#   3) draws Kaplan-Meier curves for the factors that matter
#   4) repeats everything on the TEST patients, with the cut-off from training
#   5) repeats everything with a second endpoint (PFI) as a check
#
# Survival words (see also scripts/05_clinical.R):
#   event      what we wait for. For OS: death. For PFI: the tumor grew or
#              came back.
#   censored   the patient had no event up to the last contact. The time
#              still counts.
#   hazard     the risk of the event at one moment, among the patients who
#              are still at risk at that moment.
#   hazard ratio (HR)
#              how much the hazard changes when a factor goes up.
#                HR above 1 = higher risk, HR below 1 = lower risk.
#                HR = 2 means the risk is doubled at any moment.
#   Cox regression
#              the model that estimates the hazard ratio. It handles
#              censored patients correctly.
#   Kaplan-Meier curve
#              a step line that shows what share of the patients is still
#              alive (or free of progression) over time.
#
# What you need before running:
#   - scripts/05_clinical.R finished   (meta.rds)
#   - scripts/07_mofa.R finished       (mofa_factors.rds)
#
# What you get after running:
#   results/survival_cox.csv          every factor, both endpoints, training
#                                     and test, three models
#   results/survival_ph_check.csv     check of the Cox assumption
#   results/survival_km_groups.csv    patients and events in the High and
#                                     Low halves
#   results/figures/working/survival_km_factor1_train.png   Kaplan-Meier, Factor 1
#   results/figures/working/survival_km_factor1_test.png
#   results/figures/working/survival_km_factor6_train.png   Kaplan-Meier, Factor 6
#   results/figures/working/survival_km_factor6_test.png
#   results/figures/working/survival_forest.png             all hazard ratios in one plot
#
# How to run:
#   Run one part at a time. Select the lines of a part and press Ctrl+Enter.
#   The whole script takes a few seconds.
# =============================================================================

# Load the shared settings first.
source("scripts/00_config.R")

library(survival)    # Cox regression and Kaplan-Meier
library(survminer)   # survival plots
library(ggplot2)     # plots


# ---- Part 1: Read the data and build one table per patient set ---------------

meta <- readRDS("data/processed/meta.rds")           # clinical table
mofa <- readRDS("data/processed/mofa_factors.rds")   # factor scores, Step 8

Z_train <- mofa$Z_train   # 356 training patients x 10 factors
Z_test  <- mofa$Z_test    # 152 test patients x 10 factors
factors <- colnames(Z_train)

# Put all factors on the same scale: mean 0 and sd 1 in the training set.
#
# Why: the hazard ratio is "per 1 unit of the factor". The factors have
# different spreads, so 1 unit means something different for each. After
# this step, every hazard ratio means "per 1 standard deviation", and the
# factors can be compared with each other.
#
# The mean and sd come from TRAINING and are applied to the test patients
# as well. The test set must not influence anything.
mu <- colMeans(Z_train)
s  <- apply(Z_train, 2, sd)

# This helper builds the analysis table for one set of patients:
# the clinical columns, the scaled factors, and the times in years.
make_table <- function(Z) {
  df <- cbind(meta[rownames(Z), ], scale(Z, center = mu, scale = s))
  df$OS.years  <- df$OS.time  / 365.25
  df$PFI.years <- df$PFI.time / 365.25
  df
}
df_train <- make_table(Z_train)
df_test  <- make_table(Z_test)

# Check: expect 356 and 152 patients.
nrow(df_train)
nrow(df_test)

# Check: the number of events. Expect 86 deaths and 128 progressions in
# training, 37 and 62 in test.
# Keep these numbers in mind. A survival analysis is only as strong as its
# number of events, not its number of patients. 37 deaths in the test set
# is not many, so the test results will have wide confidence intervals.
c(train_deaths = sum(df_train$OS), train_progressions = sum(df_train$PFI),
  test_deaths  = sum(df_test$OS),  test_progressions  = sum(df_test$PFI))


# ---- Part 2: A helper that runs one Cox model --------------------------------

# We will run the same kind of model many times: for 10 factors, 2 patient
# sets, 2 endpoints and 3 sets of extra variables. So we write the steps
# once, as a function.
#
#   data     df_train or df_test
#   f        the name of the factor, for example "Factor1"
#   time     the time column: "OS.years" or "PFI.years"
#   event    the event column: "OS" or "PFI"
#   adjust   extra variables to put in the model, for example "+ age + grade"
#
# Surv(time, event) is how R writes "a survival time with its event".
# The function returns the hazard ratio of the factor, its 95% confidence
# interval and its p value.
#
# Confidence interval: the range in which the true hazard ratio most
# likely lies. If the range includes 1, the link is not shown.
cox_one <- function(data, f, time, event, adjust = "") {
  form <- as.formula(paste0("Surv(", time, ", ", event, ") ~ ", f, adjust))
  fit  <- coxph(form, data = data)
  est  <- summary(fit)
  data.frame(factor = f,
             HR     = est$conf.int[1, "exp(coef)"],
             lower  = est$conf.int[1, "lower .95"],
             upper  = est$conf.int[1, "upper .95"],
             p      = est$coefficients[1, "Pr(>|z|)"])
}

# The three models we use for every factor:
#
#   "factor alone"        Is the factor linked to survival at all?
#
#   "+ age + grade"       Older age and higher grade make survival worse on
#                         their own. If a factor only copies age or grade,
#                         it tells us nothing new. This model shows what
#                         the factor adds on top of them.
#
#   "+ age + grade + group"
#                         The IDH/codel group is the strongest known marker
#                         in glioma. If the effect of a factor disappears
#                         here, the factor was telling us what the groups
#                         already tell us. That is not a bad result, but it
#                         must be said clearly in the report.
models <- c("factor alone"          = "",
            "+ age + grade"         = " + age + grade",
            "+ age + grade + group" = " + age + grade + group")

# This helper runs all 10 factors through the three models, for one
# patient set and one endpoint.
#
# FDR: with 10 factors, one can get a small p value by luck alone. The FDR
# (Benjamini-Hochberg) corrects for that. We call a link "found" when the
# FDR is below 0.05.
cox_all <- function(data, set, endpoint) {
  time  <- paste0(endpoint, ".years")
  out <- do.call(rbind, lapply(names(models), function(m) {
    res <- do.call(rbind, lapply(factors, function(f)
      cox_one(data, f, time, endpoint, models[[m]])))
    res$FDR   <- p.adjust(res$p, method = "BH")
    res$model <- m
    res
  }))
  cbind(endpoint = endpoint, set = set, out[, c("model", "factor", "HR", "lower", "upper", "p", "FDR")])
}

# This helper prints a result table with rounded numbers.
show <- function(tab) {
  tab[, c("HR", "lower", "upper")] <- round(tab[, c("HR", "lower", "upper")], 2)
  tab[, c("p", "FDR")] <- signif(tab[, c("p", "FDR")], 2)
  rownames(tab) <- NULL
  tab
}


# ---- Part 3: Overall survival in the training patients -----------------------

os_train <- cox_all(df_train, "train", "OS")

# Model 1: each factor alone.
# Expect two factors with an FDR far below 0.05:
#   Factor 1  HR about 2.2  (higher score = higher risk of death)
#   Factor 6  HR about 0.5  (higher score = lower risk of death)
# Factor 1 is the "IDH-wildtype or not" factor, so this is expected:
# IDH-wildtype tumors have the worst survival.
show(os_train[os_train$model == "factor alone", ])

# Model 2: with age and grade.
# Expect Factor 1 (about 1.9) and Factor 6 (about 0.6) to stay clearly
# linked to survival. They add something beyond age and grade.
show(os_train[os_train$model == "+ age + grade", ])

# Model 3: with age, grade and the IDH/codel group.
# Expect Factor 6 to stay (HR about 0.63, p about 0.0002).
# Factor 6 was not about the group (Step 10), so the group cannot replace it.
#
# Be careful with Factor 1 in this model. Factor 1 and the group are almost
# the same thing (the group explains 90% of Factor 1). When two variables
# carry the same information, the model cannot tell them apart, and the
# numbers for both become unstable. We look at the test set before we
# believe this row.
show(os_train[os_train$model == "+ age + grade + group", ])


# ---- Part 4: Check the Cox assumption ----------------------------------------

# Cox regression assumes "proportional hazards": the hazard ratio stays the
# same over the whole follow-up time. cox.zph() tests this.
#   p above 0.05 = no sign of a problem
#   p below 0.05 = the effect changes over time
fit_f1 <- coxph(Surv(OS.years, OS) ~ Factor1 + age + grade, data = df_train)
fit_f6 <- coxph(Surv(OS.years, OS) ~ Factor6 + age + grade, data = df_train)

# The full model for Factor 1, to see age and grade as well.
summary(fit_f1)

zph_f1 <- cox.zph(fit_f1)
zph_f6 <- cox.zph(fit_f6)

# Expect a small p value (about 0.004) for Factor 1, and no problem for
# Factor 6 itself (p about 0.94). In the Factor 6 model, age has a small
# p value (about 0.01): the effect of age changes a little over time.
#
# What the small p value for Factor 1 means: its effect is not constant.
# The plot below shows it. The line goes down with time: the risk
# difference is largest in the first years and gets smaller later. This
# fits the disease: IDH-wildtype tumors kill early.
#
# What to do with it: the hazard ratio of Factor 1 is then an AVERAGE over
# the follow-up time. The direction is not in doubt, but the single number
# should be reported with this note. It goes into the Limitations.
zph_f1
zph_f6

# The plot for Factor 1: the effect of the factor (y) over time (x).
# A flat line would mean a constant effect.
plot(zph_f1[1], main = "Factor 1: does the effect change over time?")
abline(h = 0, lty = 2)

ph_check <- rbind(
  data.frame(model = "Factor1 + age + grade", term = rownames(zph_f1$table), zph_f1$table),
  data.frame(model = "Factor6 + age + grade", term = rownames(zph_f6$table), zph_f6$table))
rownames(ph_check) <- NULL
ph_check$p <- signif(ph_check$p, 2)
ph_check$chisq <- round(ph_check$chisq, 2)


# ---- Part 5: Kaplan-Meier curves in the training patients --------------------

# A Cox model gives a number. A Kaplan-Meier plot shows the same thing as
# a picture. For the picture we need two groups of patients, so we split
# them at the middle value (the median) of the factor:
#   High = score above the median, Low = the rest.
#
# The cut-off is the median of the TRAINING patients. We keep it and use
# the same number for the test patients in Part 6.
cut_f1 <- median(df_train$Factor1)
cut_f6 <- median(df_train$Factor6)

split_high_low <- function(score, cut) {
  factor(ifelse(score > cut, "High", "Low"), levels = c("Low", "High"))
}
df_train$F1 <- split_high_low(df_train$Factor1, cut_f1)
df_train$F6 <- split_high_low(df_train$Factor6, cut_f6)

# This helper draws one Kaplan-Meier plot and saves it to a file.
# It prints the message "Ignoring unknown labels: colour". That message
# comes from the plotting package and can be ignored.
#   pval = TRUE        prints the p value of the log-rank test, which asks:
#                      are the two curves really different?
#   risk.table = TRUE  adds a table with the number of patients still
#                      under observation at each time. When that number
#                      gets small, the right end of the curve is not
#                      reliable any more.
km_plot <- function(data, group_col, time, event, title, file) {
  form <- as.formula(paste0("Surv(", time, ", ", event, ") ~ ", group_col))
  # surv_fit() is the survminer version of survfit(). It keeps track of
  # the data, which ggsurvplot() needs when it is called inside a function.
  fit <- surv_fit(form, data = data)
  p <- ggsurvplot(fit, data = data, pval = TRUE, risk.table = TRUE,
                  conf.int = TRUE, palette = c("#2166ac", "#b2182b"),
                  legend.title = "Factor score", legend.labs = c("Low", "High"),
                  xlab = "Years since diagnosis",
                  ylab = ifelse(event == "OS", "Share alive", "Share without progression"),
                  title = title, risk.table.height = 0.25)
  print(p)
  png(file, width = 2400, height = 2100, res = 300)
  print(p)
  dev.off()
  invisible(p)
}

# Factor 1. Expect the High curve (red) to fall much faster.
# (61 deaths in the High half against 25 in the Low half.)
km_plot(df_train, "F1", "OS.years", "OS",
        "Factor 1 and overall survival (training patients)",
        "results/figures/working/survival_km_factor1_train.png")

# Factor 6. Expect the opposite: the Low curve (blue) falls faster.
# (59 deaths in the Low half against 27 in the High half.)
km_plot(df_train, "F6", "OS.years", "OS",
        "Factor 6 and overall survival (training patients)",
        "results/figures/working/survival_km_factor6_train.png")


# ---- Part 6: The honest test: the same analysis in the test patients ---------

# Nothing is fitted or chosen again here. The factor scores of the test
# patients come from the training weights (Step 8), the scaling comes from
# training (Part 1), and the High/Low cut-off comes from training (Part 5).
#
# Why the same cut-off? If we split the test patients at their own median,
# the test data would help to decide its own result.

os_test <- cox_all(df_test, "test", "OS")

# Model 1: each factor alone. Compare with Part 3.
# Expect the same direction and a similar size for the two main factors:
#   Factor 1  HR about 2.3 (training 2.2)
#   Factor 6  HR about 0.5 (training 0.5)
# A result that comes back in patients the model never saw is a solid one.
show(os_test[os_test$model == "factor alone", ])

# Model 2: with age and grade. Expect both to hold (about 1.9 and 0.6).
show(os_test[os_test$model == "+ age + grade", ])

# Model 3: with age, grade and group.
# Expect:
#   Factor 1  HR about 0.9, p about 0.75. In the test set, Factor 1 adds
#             NOTHING once the group is known. In training this row said
#             HR 2.2. The two disagree, which is what the warning in
#             Part 3 was about. The honest conclusion: Factor 1 carries the
#             same survival information as the IDH/codel group, not more.
#   Factor 6  HR about 0.67, p about 0.03, the same direction and size as
#             in training (0.63). So Factor 6 seems to add something beyond
#             age, grade and group in the test patients too. Be honest
#             about the strength: with only 37 deaths, the FDR over the ten
#             factors is 0.22 here. The test set supports the training
#             result, but it could not prove it on its own.
show(os_test[os_test$model == "+ age + grade + group", ])

# Kaplan-Meier in the test patients, with the training cut-offs.
# Expect the same picture as in training for both factors. Look at the
# "Number at risk" table: after 5 years fewer than 20 test patients are
# still under observation, so the right half of these curves is rough.
df_test$F1 <- split_high_low(df_test$Factor1, cut_f1)
df_test$F6 <- split_high_low(df_test$Factor6, cut_f6)

km_plot(df_test, "F1", "OS.years", "OS",
        "Factor 1 and overall survival (test patients)",
        "results/figures/working/survival_km_factor1_test.png")

km_plot(df_test, "F6", "OS.years", "OS",
        "Factor 6 and overall survival (test patients)",
        "results/figures/working/survival_km_factor6_test.png")

# Patients and deaths in each half, for the report.
km_groups <- rbind(
  data.frame(set = "train", factor = "Factor1", half = levels(df_train$F1),
             patients = as.vector(table(df_train$F1)),
             deaths   = as.vector(tapply(df_train$OS, df_train$F1, sum))),
  data.frame(set = "train", factor = "Factor6", half = levels(df_train$F6),
             patients = as.vector(table(df_train$F6)),
             deaths   = as.vector(tapply(df_train$OS, df_train$F6, sum))),
  data.frame(set = "test", factor = "Factor1", half = levels(df_test$F1),
             patients = as.vector(table(df_test$F1)),
             deaths   = as.vector(tapply(df_test$OS, df_test$F1, sum))),
  data.frame(set = "test", factor = "Factor6", half = levels(df_test$F6),
             patients = as.vector(table(df_test$F6)),
             deaths   = as.vector(tapply(df_test$OS, df_test$F6, sum))))

# Note: the test halves are not exactly equal in size, because the cut-off
# comes from training. That is expected.
km_groups


# ---- Part 7: The second endpoint: progression (PFI) --------------------------

# LGG grows slowly, so deaths are few. Progression happens more often
# (128 events in training against 86 deaths), which gives more power.
# If a factor shows the same picture for PFI as for OS, the result does
# not hang on one endpoint.

pfi_train <- cox_all(df_train, "train", "PFI")
pfi_test  <- cox_all(df_test,  "test",  "PFI")

# Each factor alone, training and test.
# Expect Factor 1 (about 2.0 and 1.9) and Factor 6 (about 0.64 and 0.70)
# to show the same direction as for overall survival.
show(pfi_train[pfi_train$model == "factor alone", ])
show(pfi_test[pfi_test$model == "factor alone", ])

# With age, grade and group.
# Expect Factor 6 to be weaker here than for OS (about 0.80 in training,
# 0.76 in test, with p values around 0.04 to 0.09). So for progression,
# the extra information of Factor 6 beyond the group is less certain.
show(pfi_train[pfi_train$model == "+ age + grade + group", ])
show(pfi_test[pfi_test$model == "+ age + grade + group", ])


# ---- Part 8: One plot with all hazard ratios ---------------------------------

# A forest plot: one dot per factor (the hazard ratio) with a line (the
# 95% confidence interval). The dashed line marks HR = 1, "no effect".
# A line that does not touch the dashed line is a clear result.
# We show overall survival, training and test, for the three models.
cox_tab <- rbind(os_train, os_test, pfi_train, pfi_test)

forest_df <- cox_tab[cox_tab$endpoint == "OS", ]
forest_df$factor <- factor(forest_df$factor, levels = rev(factors))
forest_df$model  <- factor(forest_df$model, levels = names(models))
forest_df$set    <- factor(forest_df$set, levels = c("train", "test"),
                           labels = c("Training (86 deaths)", "Test (37 deaths)"))

p_forest <- ggplot(forest_df, aes(HR, factor, color = set)) +
  geom_vline(xintercept = 1, linetype = "dashed") +
  geom_pointrange(aes(xmin = lower, xmax = upper),
                  position = position_dodge(width = 0.6), size = 0.3) +
  scale_x_log10() +
  scale_color_manual(values = c("#1b7837", "#762a83")) +
  facet_wrap(~ model) +
  labs(title = "MOFA+ factors and overall survival",
       subtitle = "Hazard ratio per 1 standard deviation of the factor, with 95% confidence interval",
       x = "Hazard ratio (log scale)", y = NULL, color = NULL) +
  theme_bw() +
  theme(legend.position = "bottom")
p_forest

ggsave("results/figures/working/survival_forest.png", p_forest, width = 11, height = 6, dpi = 300)


# ---- Part 9: Save the results ------------------------------------------------

cox_save <- cox_tab
cox_save[, c("HR", "lower", "upper")] <- round(cox_save[, c("HR", "lower", "upper")], 3)
cox_save[, c("p", "FDR")] <- signif(cox_save[, c("p", "FDR")], 3)

write.csv(cox_save,  "results/survival_cox.csv",       row.names = FALSE)
write.csv(ph_check,  "results/survival_ph_check.csv",  row.names = FALSE)
write.csv(km_groups, "results/survival_km_groups.csv", row.names = FALSE)

# The summary of this step, in words:
#   - Factor 1 (IDH-wildtype or not) is strongly linked to survival in
#     training and in test. But it tells us what the IDH/codel group
#     already tells us.
#   - Factor 6 is linked to better survival, in training and in test, and
#     it keeps part of that link after age, grade and group are taken into
#     account. MOFA+ found it without labels, and DIABLO could not have
#     found it. Step 12 looks at what biology is behind it.
#   - These are associations. They do not show that a factor causes better
#     or worse survival.


# ---- Part 10: Final check ----------------------------------------------------

# All files must exist. Every line of the result should say TRUE.
files <- c("results/survival_cox.csv",
           "results/survival_ph_check.csv",
           "results/survival_km_groups.csv",
           "results/figures/working/survival_km_factor1_train.png",
           "results/figures/working/survival_km_factor1_test.png",
           "results/figures/working/survival_km_factor6_train.png",
           "results/figures/working/survival_km_factor6_test.png",
           "results/figures/working/survival_forest.png")
data.frame(file = files, exists = file.exists(files))
