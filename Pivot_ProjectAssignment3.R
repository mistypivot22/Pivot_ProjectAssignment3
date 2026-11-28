#!/usr/bin/env Rscript
# =============================================================================
# Research question: Do salinity and water temperature affect the PRESENCE of
#                    Karenia brevis?
# Technique:         CLASSIFICATION, logistic regression
#                    (outcome: presence = CELLCOUNT > 0)
#
# Usage:   Rscript model_presence_logit.R "path/to/workbook.xlsx" "output_dir"
#          (both arguments optional; defaults are set below)
# Input:   the cleaned/flagged workbook (columns SALINITY_USE, WATER_TEMP_USE,
#          REGION, DUP_STATUS, ... produced by the cleaning step)
# Packages: readxl, dplyr, tidyr, ggplot2, pROC, sandwich, lmtest
#           (splines and stats are part of base R)
#
# Sections follow the assignment:
#   1. Modeling approach            2. Preprocessing (split, scale, one-hot)
#   3. Train and validate           4. Interpretation inputs (effects, tables)
# =============================================================================

suppressPackageStartupMessages({
  library(readxl); library(dplyr); library(tidyr); library(ggplot2)
  library(splines); library(pROC); library(sandwich); library(lmtest)
})
set.seed(42)

args      <- commandArgs(trailingOnly = TRUE)
data_path <- if (length(args) >= 1) args[1] else "KareniaBrevis_habsos20240430_CLEANED_11.13.2026.xlsx"
out_dir   <- if (length(args) >= 2) args[2] else "model_outputs"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
stopifnot(file.exists(data_path))

# =============================================================================
# 0. LOAD AND CHECK
# =============================================================================
cache <- file.path(out_dir, "workbook_cache.rds")   # reading a 200k-row xlsx is slow; reuse if newer
if (file.exists(cache) && file.mtime(cache) > file.mtime(data_path)) {
  raw <- readRDS(cache)
} else {
  raw <- read_excel(data_path, guess_max = 50000)
  saveRDS(raw, cache)
}
need <- c("OBJECTID", "STATE_ID", "LATITUDE", "LONGITUDE", "SAMPLE_DATE", "CELLCOUNT",
          "SALINITY_USE", "WATER_TEMP_USE", "REGION", "DUP_STATUS", "SAMPLE_YEAR", "SAMPLE_MONTH")
stopifnot(all(need %in% names(raw)))

to_date <- function(x) {
  if (inherits(x, "POSIXt") || inherits(x, "Date")) as.Date(x)
  else as.Date(x, tryFormats = c("%m/%d/%Y", "%Y-%m-%d"))
}

# =============================================================================
# 1. MODELING APPROACH
# -----------------------------------------------------------------------------
# Classification, because the question is about PRESENCE (yes/no), and ~77% of
# CELLCOUNT values are exactly 0, so a regression on counts would be dominated
# by zeros and a few extreme values. Logistic regression is used because it is
# interpretable (effects of salinity and temperature are explicit), handles the
# inverted-U shapes seen in the EDA when salinity/temperature enter as splines,
# and supports nested-model comparisons ("do salinity and temperature add
# anything beyond WHERE and WHEN the sample was taken?").
# =============================================================================
d <- raw %>%
  mutate(date     = to_date(SAMPLE_DATE),
         presence = as.integer(CELLCOUNT > 0),
         has_env  = !is.na(SALINITY_USE) & !is.na(WATER_TEMP_USE))

# =============================================================================
# 2. PREPROCESSING
# =============================================================================
# 2a. Analysis set (every exclusion is counted and saved)
n_all     <- nrow(d)
d_nodup   <- d %>% filter(DUP_STATUS != "exact_duplicate")           # double counting
dat       <- d_nodup %>% filter(has_env, !is.na(presence), !is.na(date), !is.na(REGION))
attrition <- tibble(
  step = c("All rows in workbook",
           "After removing exact duplicates (DUP_STATUS)",
           "After keeping rows with BOTH SALINITY_USE and WATER_TEMP_USE (complete cases)"),
  n    = c(n_all, nrow(d_nodup), nrow(dat)))
print(attrition)

# Selection check: rows with and without both measurements are NOT interchangeable
selection <- d_nodup %>%
  group_by(has_env) %>%
  summarise(n = n(), pct_present = 100 * mean(presence, na.rm = TRUE), .groups = "drop") %>%
  mutate(group = ifelse(has_env, "Has salinity AND temperature (modeled)", "Missing one or both (not modeled)"))
print(selection)

# 2b. Categorical variables -> one-hot encoding
#     REGION and MONTH are factors; glm() expands them to dummy (one-hot, minus the
#     reference level) columns. The explicit matrix is built here to show the encoding.
region_ref <- names(which.max(table(dat$REGION)))
dat <- dat %>%
  mutate(REGION = relevel(factor(REGION), ref = region_ref),
         MONTH  = factor(SAMPLE_MONTH, levels = 1:12),
         # Rows from the same place and month are strongly correlated (repeat visits, depth
         # profiles, one bloom). This block id is used for splitting and robust SEs.
         block  = paste(round(LATITUDE, 1), round(LONGITUDE, 1), SAMPLE_YEAR, SAMPLE_MONTH, sep = "_"))
onehot <- model.matrix(~ REGION + MONTH, dat)
cat("\nOne-hot encoded columns for REGION + MONTH:", ncol(onehot) - 1,
    "(reference REGION =", region_ref, "; reference MONTH = 1)\n")
cat("Presence rate in analysis set:", round(100 * mean(dat$presence), 1), "%\n")

# 2c. Train/test split, 80/20.
#     PRIMARY: split by place-month BLOCK so that no block appears in both sets. A random
#     row split would put near-identical neighbouring samples in train and test and
#     overstate accuracy (shown below for comparison).
split_by_block <- function(df, frac = 0.8) {
  blocks <- unique(df$block)
  tr <- sample(blocks, size = round(frac * length(blocks)))
  df$set <- ifelse(df$block %in% tr, "train", "test")
  df
}
dat <- split_by_block(dat)
train <- droplevels(filter(dat, set == "train"))
test  <- filter(dat, set == "test")
test  <- test[test$REGION %in% levels(train$REGION), ]                # guard against unseen levels
cat("Train rows:", nrow(train), "| Test rows:", nrow(test),
    "| Train blocks:", n_distinct(train$block), "| Test blocks:", n_distinct(test$block), "\n")
cat("Presence rate train / test:", round(100 * mean(train$presence), 1), "/",
    round(100 * mean(test$presence), 1), "%\n")

# 2d. Scaling. Standardize salinity and temperature with TRAIN mean/SD only (no leakage),
#     so the linear model's odds ratios are "per 1 SD". Spline terms are scale-invariant
#     and use the raw values.
sc <- list(sal  = c(mean(train$SALINITY_USE),   sd(train$SALINITY_USE)),
           temp = c(mean(train$WATER_TEMP_USE), sd(train$WATER_TEMP_USE)))
add_z <- function(df) mutate(df,
                             z_sal  = (SALINITY_USE   - sc$sal[1])  / sc$sal[2],
                             z_temp = (WATER_TEMP_USE - sc$temp[1]) / sc$temp[2])
train <- add_z(train); test <- add_z(test); dat <- add_z(dat)
cat(sprintf("Scaling (train): salinity mean %.2f SD %.2f | temperature mean %.2f SD %.2f\n",
            sc$sal[1], sc$sal[2], sc$temp[1], sc$temp[2]))

# =============================================================================
# 3. TRAIN AND VALIDATE
# =============================================================================
forms <- list(
  "M0 context only (region + month)"
    = presence ~ REGION + MONTH,
  "M1 salinity + temperature (linear, z-scored)"
    = presence ~ z_sal + z_temp,
  "M2 salinity + temperature (splines)"
    = presence ~ ns(SALINITY_USE, 4) + ns(WATER_TEMP_USE, 4),
  "M3 region + month + salinity + temperature (splines)"
    = presence ~ REGION + MONTH + ns(SALINITY_USE, 4) + ns(WATER_TEMP_USE, 4))

fit_all <- function(tr) lapply(forms, function(f) glm(f, data = tr, family = binomial()))

# ---- metric helpers --------------------------------------------------------
auc_fast <- function(y, p) {                       # rank-based AUC (Mann-Whitney)
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  (sum(rank(p)[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
avg_precision <- function(y, p) {                  # area under the precision-recall curve
  o <- order(p, decreasing = TRUE); y <- y[o]
  sum((cumsum(y) / seq_along(y))[y == 1]) / sum(y)
}
brier   <- function(y, p) mean((p - y)^2)
logloss <- function(y, p) { p <- pmin(pmax(p, 1e-12), 1 - 1e-12); -mean(y * log(p) + (1 - y) * log(1 - p)) }
f1_at   <- function(y, p, t) {
  pr <- as.integer(p >= t); tp <- sum(pr == 1 & y == 1); fp <- sum(pr == 1 & y == 0); fn <- sum(pr == 0 & y == 1)
  if (tp == 0) 0 else 2 * tp / (2 * tp + fp + fn)
}
best_threshold <- function(y, p) {                 # threshold chosen on TRAIN data only (max F1)
  grid <- seq(0.05, 0.95, by = 0.01)
  grid[which.max(sapply(grid, function(t) f1_at(y, p, t)))]
}
class_metrics <- function(y, p, thr) {
  pr <- as.integer(p >= thr)
  tp <- sum(pr == 1 & y == 1); fp <- sum(pr == 1 & y == 0)
  tn <- sum(pr == 0 & y == 0); fn <- sum(pr == 0 & y == 1)
  tibble(accuracy    = (tp + tn) / length(y),
         precision   = ifelse(tp + fp == 0, NA, tp / (tp + fp)),
         recall      = tp / (tp + fn),
         specificity = tn / (tn + fp),
         f1          = ifelse(tp == 0, 0, 2 * tp / (2 * tp + fp + fn)),
         balanced_accuracy = (tp / (tp + fn) + tn / (tn + fp)) / 2)
}

evaluate <- function(fits, tr, te, scheme) {
  prev_tr <- mean(tr$presence); prev_te <- mean(te$presence)
  base <- tibble(scheme = scheme, model = "Baseline: constant prevalence (always 'absent')",
                 n_train = nrow(tr), n_test = nrow(te), threshold = NA_real_,
                 accuracy = 1 - prev_te, precision = NA_real_, recall = 0, specificity = 1,
                 f1 = 0, balanced_accuracy = 0.5, auc = 0.5, avg_precision = prev_te,
                 brier = brier(te$presence, rep(prev_tr, nrow(te))),
                 logloss = logloss(te$presence, rep(prev_tr, nrow(te))))
  rows <- lapply(names(fits), function(nm) {
    m <- fits[[nm]]
    ptr <- predict(m, tr, type = "response"); pte <- predict(m, te, type = "response")
    thr <- best_threshold(tr$presence, ptr)
    bind_cols(tibble(scheme = scheme, model = nm, n_train = nrow(tr), n_test = nrow(te), threshold = thr),
              class_metrics(te$presence, pte, thr),
              tibble(auc = auc_fast(te$presence, pte), avg_precision = avg_precision(te$presence, pte),
                     brier = brier(te$presence, pte), logloss = logloss(te$presence, pte)))
  })
  bind_rows(base, rows)
}

# ---- 3a. PRIMARY validation: block-grouped 80/20 -----------------------------
fits <- fit_all(train)
primary <- evaluate(fits, train, test, "Primary: 80/20 split by place-month block")
test_p <- lapply(fits, function(m) predict(m, test, type = "response"))

# Block-bootstrap 95% CIs on test AUC (resampling whole blocks respects the clustering)
block_boot <- function(te, preds, B = 500) {
  idx_by_block <- split(seq_len(nrow(te)), te$block); nb <- length(idx_by_block)
  t(replicate(B, {
    idx <- unlist(idx_by_block[sample.int(nb, nb, replace = TRUE)], use.names = FALSE)
    sapply(preds, function(p) auc_fast(te$presence[idx], p[idx]))
  }))
}
bb <- block_boot(test, test_p)
m_ctx <- names(forms)[1]; m_full <- names(forms)[4]; m_env <- names(forms)[3]
auc_ci <- tibble(model = names(forms),
                 auc = sapply(test_p, function(p) auc_fast(test$presence, p)),
                 auc_lo = apply(bb, 2, quantile, 0.025), auc_hi = apply(bb, 2, quantile, 0.975))
d_boot <- bb[, m_full] - bb[, m_ctx]                 # one value per bootstrap replicate
delta_tab <- tibble(comparison = "AUC(M3) - AUC(M0): what salinity + temperature add beyond region + month",
                    delta_auc = auc_fast(test$presence, test_p[[m_full]]) - auc_fast(test$presence, test_p[[m_ctx]]),
                    lo = unname(quantile(d_boot, 0.025)), hi = unname(quantile(d_boot, 0.975)))
cat("\n--- Test-set AUC with block-bootstrap 95% CI ---\n"); print(auc_ci)
print(delta_tab)

# ---- 3b. Grouped 5-fold cross-validation inside the TRAINING set -----------------------
cv_auc <- function(f, tr, k = 5) {
  blocks <- unique(tr$block); fold <- sample(rep(seq_len(k), length.out = length(blocks))); names(fold) <- blocks
  tr$fold <- fold[tr$block]
  a <- sapply(seq_len(k), function(i) {
    a_tr <- droplevels(tr[tr$fold != i, ]); a_te <- tr[tr$fold == i, ]
    a_te <- a_te[a_te$REGION %in% levels(a_tr$REGION), ]
    auc_fast(a_te$presence, predict(glm(f, data = a_tr, family = binomial()), a_te, type = "response"))
  })
  c(cv_auc_mean = mean(a), cv_auc_sd = sd(a))
}
cv_tab <- bind_rows(lapply(names(forms), function(nm) {
  r <- cv_auc(forms[[nm]], train)
  tibble(model = nm, cv_auc_mean = r[["cv_auc_mean"]], cv_auc_sd = r[["cv_auc_sd"]])
}))
cat("\n--- 5-fold block-grouped CV (training set) ---\n"); print(cv_tab)

# ---- 3c. Sensitivity: how much do other splitting schemes change the picture? --------------
# (i) random ROW split: ignores dependence between neighbouring samples (leaky, optimistic)
idx_r <- sample(nrow(dat), round(0.8 * nrow(dat)))
tr_r <- droplevels(dat[idx_r, ]); te_r <- dat[-idx_r, ]; te_r <- te_r[te_r$REGION %in% levels(tr_r$REGION), ]
sens_random <- evaluate(fit_all(tr_r), tr_r, te_r, "Sensitivity: random 80/20 row split (leaky)")
# (ii) temporal holdout: train on earliest 80% of dates, test on the latest 20%
cut_date <- quantile(as.numeric(dat$date), 0.8)
tr_t <- droplevels(dat[as.numeric(dat$date) <= cut_date, ]); te_t <- dat[as.numeric(dat$date) > cut_date, ]
te_t <- te_t[te_t$REGION %in% levels(tr_t$REGION), ]
sens_time <- evaluate(fit_all(tr_t), tr_t, te_t,
                      paste0("Sensitivity: temporal holdout (test after ", as.Date(cut_date, origin = "1970-01-01"), ")"))
all_metrics <- bind_rows(primary, sens_random, sens_time)

# ---- 3d. Does salinity/temperature add information beyond region + month? -------------
m0 <- fits[[1]]; m1 <- fits[[2]]; m3 <- fits[[4]]
vc_fun <- function(x) vcovCL(x, cluster = train$block)       # cluster-robust by place-month block
wald <- waldtest(m0, m3, vcov = vc_fun, test = "Chisq")
lrt  <- anova(m0, m3, test = "Chisq")
cat("\n--- Joint test: salinity + temperature terms, given region + month ---\n")
cat("Cluster-robust Wald test:\n"); print(wald)
cat("Likelihood-ratio test (assumes independent rows; p-value too optimistic):\n"); print(lrt)

# =============================================================================
# 4. INTERPRETATION INPUTS
# =============================================================================
# 4a. Odds ratios per 1 SD (linear model M1), cluster-robust CIs
ct1 <- coeftest(m1, vcov = vc_fun(m1))
or_tab <- tibble(term = rownames(ct1), estimate = ct1[, 1], robust_se = ct1[, 2], p_value = ct1[, 4]) %>%
  mutate(odds_ratio = exp(estimate), or_lo = exp(estimate - 1.96 * robust_se), or_hi = exp(estimate + 1.96 * robust_se),
         per = case_when(term == "z_sal" ~ sprintf("+1 SD salinity (%.1f ppt)", sc$sal[2]),
                         term == "z_temp" ~ sprintf("+1 SD temperature (%.1f C)", sc$temp[2]),
                         TRUE ~ "intercept"))
cat("\n--- M1 odds ratios (linear, per 1 SD) ---\n"); print(or_tab)
coef3 <- coeftest(m3, vcov = vc_fun(m3))
coef_tab <- tibble(term = rownames(coef3), estimate = coef3[, 1], robust_se = coef3[, 2], p_value = coef3[, 4])

# 4b. Effect curves: predicted probability of presence across salinity and temperature
eff_curve <- function(m, newdata, vc) {
  tt <- delete.response(terms(m))
  X  <- model.matrix(tt, model.frame(tt, newdata, xlev = m$xlevels), contrasts.arg = m$contrasts)
  eta <- drop(X %*% coef(m)); se <- sqrt(rowSums((X %*% vc) * X))
  tibble(fit = plogis(eta), lo = plogis(eta - 1.96 * se), hi = plogis(eta + 1.96 * se))
}
rng <- function(x) seq(quantile(x, 0.01), quantile(x, 0.99), length.out = 120)
mode_level <- function(x) factor(names(which.max(table(x))), levels = levels(x))
ref <- tibble(REGION = mode_level(train$REGION), MONTH = mode_level(train$MONTH))
med_sal <- median(train$SALINITY_USE); med_tmp <- median(train$WATER_TEMP_USE)
g_sal <- bind_cols(tibble(SALINITY_USE = rng(train$SALINITY_USE), WATER_TEMP_USE = med_tmp), ref[rep(1, 120), ])
g_tmp <- bind_cols(tibble(WATER_TEMP_USE = rng(train$WATER_TEMP_USE), SALINITY_USE = med_sal), ref[rep(1, 120), ])
curves <- bind_rows(
  lapply(list(list(nm = "Salinity (ppt)", g = g_sal, x = "SALINITY_USE"),
              list(nm = "Water temperature (deg C)", g = g_tmp, x = "WATER_TEMP_USE")), function(s) {
    bind_rows(
      bind_cols(tibble(variable = s$nm, x = s$g[[s$x]], model = "Salinity + temperature only (M2)"),
                eff_curve(fits[[3]], s$g, vc_fun(fits[[3]]))),
      bind_cols(tibble(variable = s$nm, x = s$g[[s$x]],
                       model = sprintf("Adjusted for region + month (M3; %s, month %s)", ref$REGION, ref$MONTH)),
                eff_curve(m3, s$g, vc_fun(m3))))
  }))

p_eff <- ggplot(curves, aes(x, fit, colour = model, fill = model)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 1) +
  facet_wrap(~variable, scales = "free_x") +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  scale_colour_manual(values = c("#4c78a8", "#f58518")) + scale_fill_manual(values = c("#4c78a8", "#f58518")) +
  labs(x = NULL, y = "Predicted probability K. brevis is present",
       title = "Effect of salinity and water temperature on presence",
       subtitle = "Other variable held at its median; 95% bands are cluster-robust (place-month blocks)",
       colour = NULL, fill = NULL) +
  theme_minimal(base_size = 12) + theme(legend.position = "bottom")
ggsave(file.path(out_dir, "fig_effect_curves.png"), p_eff, width = 10, height = 5, dpi = 150)

# 4c. ROC curves on the held-out test set
roc_list <- lapply(test_p[c(1, 3, 4)], function(p) roc(test$presence, p, quiet = TRUE, direction = "<"))
names(roc_list) <- c("M0 region + month", "M2 salinity + temperature", "M3 all combined")
p_roc <- ggroc(roc_list, legacy.axes = TRUE, linewidth = 1) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey50") +
  scale_colour_manual(values = c("#7f7f7f", "#4c78a8", "#f58518")) +
  labs(x = "False positive rate", y = "True positive rate (recall)", colour = NULL,
       title = "Held-out test set ROC (split by place-month block)") +
  theme_minimal(base_size = 12) + theme(legend.position = "bottom")
ggsave(file.path(out_dir, "fig_roc_test.png"), p_roc, width = 6.5, height = 6, dpi = 150)

# 4d. Calibration of the full model on the test set (do predicted probabilities match reality?)
cal <- tibble(p = test_p[[m_full]], y = test$presence) %>%
  mutate(bin = ntile(p, 10)) %>% group_by(bin) %>%
  summarise(predicted = mean(p), observed = mean(y), .groups = "drop")
p_cal <- ggplot(cal, aes(predicted, observed)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey50") +
  geom_point(size = 3, colour = "#f58518") + geom_line(colour = "#f58518") +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(x = "Mean predicted probability (decile of test rows)", y = "Observed share present",
       title = "Calibration, model M3, held-out test set") +
  theme_minimal(base_size = 12)
ggsave(file.path(out_dir, "fig_calibration_test.png"), p_cal, width = 6, height = 6, dpi = 150)

# 4e. Save tables
write.csv(attrition,   file.path(out_dir, "data_attrition.csv"),            row.names = FALSE)
write.csv(selection,   file.path(out_dir, "selection_check.csv"),           row.names = FALSE)
write.csv(all_metrics, file.path(out_dir, "validation_metrics.csv"),        row.names = FALSE)
write.csv(auc_ci,      file.path(out_dir, "test_auc_block_bootstrap_ci.csv"), row.names = FALSE)
write.csv(delta_tab,   file.path(out_dir, "delta_auc_env_beyond_context.csv"), row.names = FALSE)
write.csv(cv_tab,      file.path(out_dir, "cv_auc_grouped.csv"),            row.names = FALSE)
write.csv(or_tab,      file.path(out_dir, "m1_odds_ratios_per_sd.csv"),    row.names = FALSE)
write.csv(coef_tab,    file.path(out_dir, "m3_coefficients_cluster_robust.csv"), row.names = FALSE)
write.csv(cal,         file.path(out_dir, "calibration_deciles.csv"),      row.names = FALSE)
capture.output(sessionInfo(), file = file.path(out_dir, "session_info.txt"))

cat("\n--- Validation metrics (primary scheme) ---\n")
print(primary %>% mutate(across(where(is.numeric), ~ round(., 3))), width = 200)
cat("\n--- Validation metrics (all schemes, AUC / average precision) ---\n")
print(all_metrics %>% select(scheme, model, auc, avg_precision, f1, recall, precision) %>%
        mutate(across(where(is.numeric), ~ round(., 3))), width = 220)
cat("\nDone. Outputs in:", normalizePath(out_dir), "\n")

