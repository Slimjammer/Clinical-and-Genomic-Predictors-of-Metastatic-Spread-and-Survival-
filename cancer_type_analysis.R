# 0. SETTINGS AND FILE PATHS

n_boot <- 200     # bootstrap resamples for confidence intervals
min_n  <- 20      # smallest group (patients) shown in per-type comparisons

eda          <- "/Users/sohamdunbray/Documents/Northeastern/Essentials of Data Science/Project/files/EDA.R"
out_dir      <- "/Users/sohamdunbray/Documents/Northeastern/Essentials of Data Science/Project/files/model_outputs"
met_run_dir  <- "/Users/sohamdunbray/Documents/Northeastern/Essentials of Data Science/Project/files/model_outputs/runs"
surv_run_dir <- "/Users/sohamdunbray/Documents/Northeastern/Essentials of Data Science/Project/files/model_outputs/survival_runs"
res_dir      <- "/Users/sohamdunbray/Documents/Northeastern/Essentials of Data Science/Project/files/model_outputs/cancer_types"
fig_dir      <- "/Users/sohamdunbray/Documents/Northeastern/Essentials of Data Science/Project/files/model_outputs/cancer_types/figures"

library(survival)
library(patchwork)



# 1. DATA AND SAVED MODEL OUTPUTS

source(eda)   # loads the tidyverse and builds model_data
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

theme_set(
  theme_minimal(base_size = 11) +
    theme(plot.title = element_text(face = "bold"), legend.position = "top",
          panel.grid.minor = element_blank())
)
save_fig <- function(p, name, w = 10, h = 6) {
  print(p)
  ggsave(file.path(fig_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 200, bg = "white")
}

type_order <- model_data %>% count(tumor_type, sort = TRUE) %>% pull(tumor_type) %>% as.character()
top6       <- type_order[1:min(6, length(type_order))]

d <- model_data %>%
  mutate(tumor_type = factor(as.character(tumor_type), levels = type_order),
         time       = pmax(os_months, 0.01),        # months from sequencing
         event      = os_event,                     # 1 = died
         met_at_seq = baseline_met)                 # 1 = metastasis known at sequencing (NA = timing unknown)

# Saved model outputs
met_pred   <- read_csv(file.path(out_dir, "metastasis_predictions_test.csv"), show_col_types = FALSE)
surv_pred  <- read_csv(file.path(out_dir, "survival_predictions_test.csv"),   show_col_types = FALSE)
best_surv_model <- read_csv(file.path(out_dir, "survival_best_model.csv"), show_col_types = FALSE)$model[1]
run_file   <- function(label) paste0(gsub("[^A-Za-z0-9]+", "_", label), ".rds")
best_surv  <- readRDS(file.path(surv_run_dir, run_file(best_surv_model)))
message("Best survival model: ", best_surv_model)



# 2. HELPERS

# Kaplan-Meier survival at chosen months
km_curve <- function(time, event, grid) {
  fit <- survfit(Surv(time, event) ~ 1)
  stepfun(fit$time, c(1, fit$surv))(grid)
}

# Kaplan-Meier survival with 95% CI at 1, 3 and 5 years, plus median survival
km_summary <- function(time, event) {
  fit <- survfit(Surv(time, event) ~ 1)
  s   <- summary(fit, times = c(12, 36, 60), extend = TRUE)
  tibble(month = c(12, 36, 60), surv = s$surv, lower = s$lower, upper = s$upper,
         median_months = unname(summary(fit)$table["median"]))
}

# Tidy Kaplan-Meier curves for several groups, for plotting
km_groups <- function(time, event, group, grid = 0:60) {
  map_dfr(sort(unique(as.character(group[!is.na(group)]))), function(g) {
    j <- which(group == g)
    tibble(group = g, month = grid, surv = km_curve(time[j], event[j], grid), n = length(j))
  })
}

cindex <- function(time, event, risk) {
  ok <- !is.na(time) & !is.na(event) & !is.na(risk)
  tt <- time[ok]; ee <- event[ok]; rr <- risk[ok]
  concordance(Surv(tt, ee) ~ rr, reverse = TRUE)$concordance
}

auc_fn <- function(y, p) {
  ok <- !is.na(y) & !is.na(p); y <- y[ok]; p <- p[ok]
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  (sum(rank(p)[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

boot_ci <- function(stat_fun, i, B = n_boot) {
  vals <- replicate(B, stat_fun(i[sample.int(length(i), replace = TRUE)]))
  unname(quantile(vals, c(0.025, 0.975), na.rm = TRUE))
}

set.seed(split_seed)



# =====================================================================================
#  PART A: SURVIVAL PATTERNS BY CANCER TYPE (all patients)
# =====================================================================================

# C01 1-, 3- and 5-year survival and median survival per type
type_surv <- map_dfr(type_order, function(tt) {
  g <- d %>% filter(tumor_type == tt)
  km_summary(g$time, g$event) %>% mutate(tumor_type = tt, n = nrow(g), deaths = sum(g$event), .before = 1)
})
write_csv(type_surv %>%
            select(tumor_type, n, deaths, median_months, month, surv) %>%
            pivot_wider(names_from = month, values_from = surv, names_prefix = "surv_") ,
          file.path(res_dir, "type_survival.csv"))

ord_surv <- type_surv %>% filter(month == 36) %>% arrange(surv) %>% pull(tumor_type)
p <- type_surv %>%
  mutate(tumor_type = factor(tumor_type, levels = ord_surv),
         horizon    = factor(paste0(month / 12, "-year survival"),
                             levels = c("1-year survival", "3-year survival", "5-year survival")),
         label      = if_else(is.na(median_months), "median not reached",
                              paste0("median ", round(median_months), " mo"))) %>%
  ggplot(aes(surv, tumor_type)) +
  geom_errorbar(aes(xmin = lower, xmax = upper), width = 0.3, colour = "grey50", na.rm = TRUE) +
  geom_point(aes(colour = horizon), size = 2.4) +
  geom_text(data = function(x) filter(x, month == 60), aes(x = 1.02, label = label),
            hjust = 0, size = 2.7, colour = "grey35") +
  facet_wrap(~ horizon, nrow = 1) +
  scale_x_continuous(labels = scales::percent, limits = c(0, 1.45), breaks = seq(0, 1, 0.25)) +
  scale_colour_manual(values = c("#2E86DE", "#F4A259", "#E4572E"), guide = "none") +
  labs(title = "C01. How long do patients with each cancer type survive?",
       subtitle = "Kaplan-Meier estimate with 95% CI, from sequencing. Sorted by 3-year survival; right: median survival.",
       x = "Share alive", y = NULL)
save_fig(p, "C01_survival_by_type", 15, 7.5)


# C02 survival curve of each type against all patients (dashed grey)
overall <- tibble(month = 0:60, surv = km_curve(d$time, d$event, 0:60))
curves  <- km_groups(d$time, d$event, d$tumor_type) %>%
  mutate(group = factor(group, levels = rev(ord_surv)))
p <- ggplot(curves, aes(month, surv)) +
  geom_line(data = overall, colour = "grey60", linetype = 2) +
  geom_line(colour = "#2E86DE", linewidth = 0.9) +
  facet_wrap(~ group, ncol = 6) +
  scale_x_continuous(breaks = seq(0, 60, 24)) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  labs(title = "C02. Survival curve of each cancer type (blue) against all patients (dashed)",
       subtitle = "Ordered from best to worst 3-year survival.",
       x = "Months from sequencing", y = "Share alive")
save_fig(p, "C02_survival_curves_by_type", 15, 9)


# C03 metastasis at sequencing vs not, within each type (3-year survival)
met_gap <- d %>%
  filter(!is.na(met_at_seq)) %>%
  group_by(tumor_type, met_at_seq) %>%
  filter(n() >= min_n) %>%
  summarise(n = n(), surv36 = km_curve(time, event, 36), .groups = "drop") %>%
  mutate(status = if_else(met_at_seq == 1, "Metastatic at sequencing", "Not metastatic at sequencing"))
gap_order <- met_gap %>%
  group_by(tumor_type) %>%
  summarise(gap = diff(range(surv36)), .groups = "drop") %>%
  arrange(gap) %>% pull(tumor_type) %>% as.character()
p <- met_gap %>%
  mutate(tumor_type = factor(as.character(tumor_type), levels = gap_order)) %>%
  ggplot(aes(surv36, tumor_type)) +
  geom_line(aes(group = tumor_type), colour = "grey70", linewidth = 1.2) +
  geom_point(aes(colour = status, size = n)) +
  scale_x_continuous(labels = scales::percent, limits = c(0, 1)) +
  scale_colour_manual(values = c("Metastatic at sequencing" = "#E4572E",
                                 "Not metastatic at sequencing" = "#2E86DE"), name = NULL) +
  labs(title = "C03. How much does metastasis at sequencing cut 3-year survival, in each type?",
       subtitle = "Kaplan-Meier 3-year survival. Longer grey bar = bigger survival gap. Sorted by the size of the gap.",
       x = "3-year survival", y = NULL, size = "Patients")
save_fig(p, "C03_metastasis_at_sequencing_by_type", 11, 7.5)


# C04 profile of each cancer type
profile <- d %>%
  group_by(tumor_type) %>%
  summarise(
    Patients                     = n(),
    `Median age`                 = median(age, na.rm = TRUE),
    `% male`                     = 100 * mean(male, na.rm = TRUE),
    `Median FGA (%)`             = 100 * median(fga, na.rm = TRUE),
    `Median TMB (mut/Mb)`        = median(2^tmb_log - 1, na.rm = TRUE),   # tmb_log = log2(TMB + 1)
    `% MSI-H`                    = 100 * mean(msi_status == "MSI-H", na.rm = TRUE),
    `% metastatic at sequencing` = 100 * mean(met_at_seq == 1, na.rm = TRUE),
    `% ever distant metastasis`  = 100 * mean(any_dist_met, na.rm = TRUE),
    `Mean metastatic sites`      = mean(met_burden, na.rm = TRUE),
    `3-year survival (%)`        = 100 * km_curve(time, event, 36),
    .groups = "drop")
write_csv(profile, file.path(res_dir, "type_profile.csv"))

p <- profile %>%
  pivot_longer(-tumor_type, names_to = "measure", values_to = "value") %>%
  group_by(measure) %>%
  mutate(z = (value - mean(value, na.rm = TRUE)) / sd(value, na.rm = TRUE)) %>%
  ungroup() %>%
  mutate(measure    = factor(measure, levels = setdiff(names(profile), "tumor_type")),
         tumor_type = factor(as.character(tumor_type), levels = ord_surv),
         label      = if_else(measure == "Patients", scales::comma(value, 1), sprintf("%.1f", value))) %>%
  ggplot(aes(measure, tumor_type, fill = z)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = label), size = 2.6) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
                       limits = c(-2.5, 2.5), oob = scales::squish, name = "Compared with\nother types\n(z-score)") +
  scale_x_discrete(position = "top") +
  labs(title = "C04. Profile of each cancer type",
       subtitle = "Numbers are the actual values; colour shows high (red) or low (blue) compared with the other types. Sorted by 3-year survival (worst at the top).",
       x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 30, hjust = 0), panel.grid = element_blank(),
        legend.position = "right")
save_fig(p, "C04_type_profiles", 14, 8)


# C05 across cancer types: instability, spread and survival
scatter_panel <- function(xvar, title) {
  rho <- cor(profile[[xvar]], profile[["3-year survival (%)"]], method = "spearman", use = "complete.obs")
  ggplot(profile, aes(.data[[xvar]], `3-year survival (%)`)) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linetype = 2, colour = "grey50") +
    geom_point(aes(size = Patients), colour = "#2E86DE", alpha = 0.7) +
    geom_text(aes(label = tumor_type), size = 2.3, vjust = -1, check_overlap = TRUE) +
    labs(title = title, subtitle = sprintf("Spearman correlation across types: %.2f", rho),
         x = xvar, y = "3-year survival (%)") +
    theme(legend.position = "none")
}
p <- (scatter_panel("Median FGA (%)", "Genome instability") |
      scatter_panel("% ever distant metastasis", "How often it spreads") |
      scatter_panel("% metastatic at sequencing", "Already spread at sequencing")) +
  plot_annotation(title = "C05. Across cancer types: do more unstable or more metastatic types survive worse?",
                  subtitle = "One point per cancer type (size = patients). These are patterns between types, not within them.")
save_fig(p, "C05_type_level_patterns", 16, 6)



#  PART B: WHICH FACTORS GO WITH SURVIVAL, INSIDE EACH CANCER TYPE (all patients)


# One Cox model per cancer type with all factors together, so each hazard ratio is adjusted for the others. A factor is left out in a type where it hardly varies (e.g. sex in prostate cancer, MSI-H where fewer than 10 patients have it).
d_cox <- d %>%
  mutate(age10 = age / 10,                 # per 10 years
         fga10 = fga * 10,                 # per 10 percentage points of the genome altered
         msi_h = case_when(msi_status == "MSI-H" ~ 1, msi_status == "MSS" ~ 0, TRUE ~ NA_real_))

factor_labels <- c(age10      = "Age (+10 years)",
                   male       = "Male (vs female)",
                   fga10      = "FGA (+10 points)",
                   tmb_log    = "TMB (doubling)",
                   msi_h      = "MSI-H (vs MSS)",
                   met_at_seq = "Metastatic at sequencing")

fit_hr <- function(g, terms = names(factor_labels)) {
  usable <- terms[vapply(terms, function(v) {
    x <- g[[v]][!is.na(g[[v]])]
    if (length(unique(x)) < 2) return(FALSE)
    if (all(x %in% c(0, 1))) return(min(sum(x == 1), sum(x == 0)) >= 10)
    TRUE
  }, logical(1))]
  if (length(usable) == 0) return(NULL)
  f   <- as.formula(paste("Surv(time, event) ~", paste(usable, collapse = " + ")))
  fit <- tryCatch(coxph(f, data = g), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  sm <- summary(fit)
  tibble(term   = rownames(sm$coefficients),
         hr     = sm$conf.int[, "exp(coef)"],
         lower  = sm$conf.int[, "lower .95"],
         upper  = sm$conf.int[, "upper .95"],
         p      = sm$coefficients[, "Pr(>|z|)"],
         n      = fit$n,
         deaths = fit$nevent)
}

# C06 hazard ratio of each factor in each type
type_hr <- map_dfr(type_order, function(tt) {
  res <- fit_hr(d_cox %>% filter(tumor_type == tt))
  if (is.null(res)) NULL else mutate(res, tumor_type = tt, .before = 1)
}) %>%
  mutate(p_adj     = p.adjust(p, method = "BH"),      # corrected for testing many types x factors
         predictor = factor_labels[term])
write_csv(type_hr, file.path(res_dir, "type_hazard_ratios.csv"))

p <- type_hr %>%
  mutate(tumor_type = factor(tumor_type, levels = rev(type_order)),
         predictor  = factor(predictor, levels = factor_labels),
         label      = paste0(sprintf("%.2f", hr), if_else(!is.na(p_adj) & p_adj < 0.05, "*", ""))) %>%
  ggplot(aes(predictor, tumor_type, fill = log2(hr))) +
  geom_tile(colour = "white") +
  geom_text(aes(label = label), size = 2.7) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
                       limits = c(-1.5, 1.5), oob = scales::squish,
                       labels = function(x) sprintf("%.2f", 2^x), name = "Hazard ratio") +
  scale_x_discrete(position = "top") +
  labs(title = "C06. Which factors go with shorter survival, inside each cancer type?",
       subtitle = paste0("Hazard ratio from one Cox model per type (factors adjusted for each other). Red = higher risk of death, blue = lower.\n",
                         "* = significant after correcting for multiple tests (FDR < 0.05). Blank = factor hardly varies in that type. Largest types at the top."),
       x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 20, hjust = 0), panel.grid = element_blank(),
        legend.position = "right")
save_fig(p, "C06_hazard_ratios_by_type", 12, 8.5)


# C07 the same factors averaged across types (Cox model stratified by cancer type: every type keeps its own baseline survival, so these are WITHIN-type effects)
pooled_fit <- coxph(Surv(time, event) ~ age10 + male + fga10 + tmb_log + msi_h + met_at_seq + strata(tumor_type),
                    data = d_cox)
sm <- summary(pooled_fit)
pooled_hr <- tibble(term  = rownames(sm$coefficients),
                    hr    = sm$conf.int[, "exp(coef)"],
                    lower = sm$conf.int[, "lower .95"],
                    upper = sm$conf.int[, "upper .95"],
                    p     = sm$coefficients[, "Pr(>|z|)"]) %>%
  mutate(predictor = factor_labels[term])
write_csv(pooled_hr, file.path(res_dir, "pooled_hazard_ratios.csv"))

n_sig <- type_hr %>%
  group_by(predictor) %>%
  summarise(worse = sum(p_adj < 0.05 & hr > 1), better = sum(p_adj < 0.05 & hr < 1), types = n(), .groups = "drop")
p <- pooled_hr %>%
  left_join(n_sig, by = "predictor") %>%
  mutate(predictor = fct_reorder(predictor, hr),
         note = sprintf("HR %.2f (%.2f-%.2f) | significant in %d of %d types (%d worse, %d better)",
                        hr, lower, upper, worse + better, types, worse, better)) %>%
  ggplot(aes(hr, predictor)) +
  geom_vline(xintercept = 1, linetype = 2) +
  geom_pointrange(aes(xmin = lower, xmax = upper), colour = "#E4572E") +
  geom_text(aes(label = note), vjust = -1.1, size = 2.8, colour = "grey30") +
  scale_x_log10() +
  labs(title = "C07. Effect of each factor on survival, averaged across cancer types",
       subtitle = sprintf("Cox model stratified by cancer type (%s patients, %s deaths). Right of the dashed line = shorter survival.",
                          scales::comma(pooled_fit$n), scales::comma(pooled_fit$nevent)),
       x = "Hazard ratio (log scale)", y = NULL)
save_fig(p, "C07_pooled_hazard_ratios", 11, 5.5)




#  PART C: METASTASIS PATTERNS AND SURVIVAL
#  Descriptive only. These metastases were recorded at ANY time, including after sequencing, and patients who lived longer had more time to develop them, which makes metastases look less harmful than they are (so real effects are likely stronger).
# C08 among patients whose cancer spread: survival with vs without each organ, per type
metastatic <- d %>% filter(any_dist_met == 1)
organ_hr <- map_dfr(type_order, function(tt) {
  g <- metastatic %>% filter(tumor_type == tt)
  map_dfr(organ_targets, function(o) {
    x <- g[[o]]
    if (sum(x == 1, na.rm = TRUE) < min_n || sum(x == 0, na.rm = TRUE) < min_n) return(NULL)
    gd  <- tibble(time = g$time, event = g$event, organ = x, age10 = g$age / 10)
    fit <- tryCatch(coxph(Surv(time, event) ~ organ + age10, data = gd), error = function(e) NULL)
    if (is.null(fit)) return(NULL)
    sm <- summary(fit)
    tibble(tumor_type = tt, organ = str_remove(o, "^met_"), patients_with = sum(x == 1, na.rm = TRUE),
           hr = sm$conf.int["organ", "exp(coef)"], lower = sm$conf.int["organ", "lower .95"],
           upper = sm$conf.int["organ", "upper .95"], p = sm$coefficients["organ", "Pr(>|z|)"])
  })
}) %>%
  mutate(p_adj = p.adjust(p, method = "BH"))
write_csv(organ_hr, file.path(res_dir, "organ_hazard_ratios.csv"))

if (nrow(organ_hr) > 0) {
  organ_order <- organ_hr %>% group_by(organ) %>% summarise(m = median(log(hr)), .groups = "drop") %>%
    arrange(desc(m)) %>% pull(organ)
  p <- organ_hr %>%
    mutate(tumor_type = factor(tumor_type, levels = rev(type_order)),
           organ      = factor(organ, levels = organ_order),
           label      = paste0(sprintf("%.1f", hr), if_else(!is.na(p_adj) & p_adj < 0.05, "*", ""))) %>%
    ggplot(aes(organ, tumor_type, fill = log2(hr))) +
    geom_tile(colour = "white") +
    geom_text(aes(label = label), size = 2.5) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
                         limits = c(-1.5, 1.5), oob = scales::squish,
                         labels = function(x) sprintf("%.2f", 2^x), name = "Hazard ratio") +
    labs(title = "C08. Among patients whose cancer spread: which organs go with shorter survival?",
         subtitle = paste0("Hazard ratio for metastasis to that organ vs other metastatic patients of the same type (adjusted for age). * = FDR < 0.05.\n",
                           "Descriptive: includes metastases found after sequencing, which makes them look less harmful than they are. Organs sorted by typical effect."),
         x = NULL, y = NULL) +
    theme(axis.text.x = element_text(angle = 40, hjust = 1), panel.grid = element_blank(),
          legend.position = "right")
  save_fig(p, "C08_organ_hazard_ratios", 14, 8.5)
}


# C09 survival by number of metastatic sites (6 largest types)
sites_df <- d %>%
  filter(tumor_type %in% top6) %>%
  mutate(sites = factor(case_when(met_burden == 0 ~ "0", met_burden == 1 ~ "1",
                                  met_burden == 2 ~ "2", TRUE ~ "3 or more"),
                        levels = c("0", "1", "2", "3 or more")))
sites_curves <- map_dfr(top6, function(tt) {
  g <- sites_df %>% filter(tumor_type == tt)
  km_groups(g$time, g$event, g$sites) %>% filter(n >= min_n) %>% mutate(tumor_type = tt)
})
p <- ggplot(sites_curves, aes(month, surv, colour = group)) +
  geom_step(linewidth = 0.9) +
  facet_wrap(~ factor(tumor_type, levels = top6)) +
  scale_x_continuous(breaks = seq(0, 60, 12)) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  scale_colour_manual(values = c("0" = "#2E86DE", "1" = "#F4A259", "2" = "#E4572E", "3 or more" = "#7B2CBF"),
                      name = "Metastatic sites") +
  labs(title = "C09. Survival by number of metastatic sites (6 largest cancer types)",
       subtitle = "Kaplan-Meier. Descriptive: sites include metastases found after sequencing.",
       x = "Months from sequencing", y = "Share alive")
save_fig(p, "C09_survival_by_sites", 12, 7.5)




#  PART D: HOW WELL THE MODELS WORK IN EACH CANCER TYPE (test patients only)

test <- d %>%
  filter(in_train == 0) %>%
  left_join(tibble(patient_id = best_surv$patient_id, risk = best_surv$risk), by = "patient_id") %>%
  left_join(surv_pred %>% select(patient_id, surv_12mo, surv_36mo, surv_60mo), by = "patient_id")

# C10 survival model C-index inside each type
overall_c <- cindex(test$time, test$event, test$risk)
c_type <- map_dfr(type_order, function(tt) {
  g <- test %>% filter(tumor_type == tt, !is.na(risk))
  if (sum(g$event) < 10) return(NULL)
  ci <- boot_ci(function(j) cindex(g$time[j], g$event[j], g$risk[j]), seq_len(nrow(g)))
  tibble(tumor_type = tt, n = nrow(g), deaths = sum(g$event),
         c_index = cindex(g$time, g$event, g$risk), lower = ci[1], upper = ci[2])
})
write_csv(c_type, file.path(res_dir, "survival_cindex_by_type.csv"))
p <- ggplot(c_type, aes(c_index, fct_reorder(tumor_type, c_index))) +
  geom_vline(xintercept = 0.5, linetype = 2, colour = "grey50") +
  geom_vline(xintercept = overall_c, linetype = 3, colour = "#2E86DE") +
  geom_pointrange(aes(xmin = lower, xmax = upper), colour = "#2E86DE") +
  geom_text(aes(x = 1.01, label = sprintf("n=%d, %d deaths", n, deaths)), hjust = 0, size = 2.7, colour = "grey40") +
  scale_x_continuous(limits = c(0.3, 1.2), breaks = seq(0.3, 1, 0.1)) +
  labs(title = paste("C10. How well", best_surv_model, "ranks patients INSIDE each cancer type (test set)"),
       subtitle = sprintf(paste0("C-index with 95%% bootstrap CI. Dotted blue = %.3f across all types (helped by knowing the type); ",
                                 "dashed grey = random.\nWithin-type values show how much the model adds beyond the cancer type itself."), overall_c),
       x = "C-index within cancer type", y = NULL)
save_fig(p, "C10_cindex_by_type", 11, 7.5)


# C11 predicted vs observed 3-year survival per type
cal_type <- test %>%
  filter(!is.na(surv_36mo)) %>%
  group_by(tumor_type) %>%
  summarise(n = n(), predicted = mean(surv_36mo), observed = km_curve(time, event, 36), .groups = "drop")
p <- ggplot(cal_type, aes(observed, predicted)) +
  geom_abline(linetype = 2, colour = "grey50") +
  geom_point(aes(size = n), colour = "#2E86DE", alpha = 0.7) +
  geom_text(aes(label = tumor_type), size = 2.4, vjust = -1.1, check_overlap = TRUE) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  scale_x_continuous(labels = scales::percent) +
  scale_y_continuous(labels = scales::percent) +
  labs(title = "C11. Predicted vs observed 3-year survival for each cancer type (test set)",
       subtitle = paste0(best_surv_model, ". On the dashed line = the model's average prediction matches what happened."),
       x = "Observed 3-year survival (Kaplan-Meier)", y = "Average predicted 3-year survival", size = "Patients")
save_fig(p, "C11_calibration_by_type", 8.5, 8.5)


# C12 spread of predicted 3-year survival inside each type
p <- test %>%
  filter(!is.na(surv_36mo)) %>%
  mutate(tumor_type = factor(as.character(tumor_type), levels = ord_surv)) %>%
  ggplot(aes(surv_36mo, tumor_type)) +
  geom_boxplot(fill = "#BFD7F2", outlier.size = 0.4, width = 0.6) +
  geom_point(data = cal_type %>% mutate(tumor_type = factor(as.character(tumor_type), levels = ord_surv)),
             aes(x = observed), shape = 23, fill = "#E4572E", size = 2.6) +
  scale_x_continuous(labels = scales::percent, limits = c(0, 1)) +
  labs(title = "C12. Not every patient with the same cancer is predicted the same (test set)",
       subtitle = "Boxes = predicted 3-year survival of individual patients; red diamond = observed 3-year survival of that type.\nWide boxes = the model separates good- and poor-prognosis patients within the type.",
       x = "Predicted 3-year survival", y = NULL)
save_fig(p, "C12_prediction_spread_by_type", 11, 7.5)


# C13 observed survival of predicted risk thirds inside each type (6 largest)
thirds <- test %>%
  filter(tumor_type %in% top6, !is.na(surv_36mo)) %>%
  group_by(tumor_type) %>%
  mutate(risk_third = c("High risk", "Medium risk", "Low risk")[ntile(surv_36mo, 3)]) %>%
  ungroup()
thirds_curves <- map_dfr(top6, function(tt) {
  g <- thirds %>% filter(tumor_type == tt)
  km_groups(g$time, g$event, g$risk_third) %>% mutate(tumor_type = tt)
})
p <- ggplot(thirds_curves, aes(month, surv, colour = group)) +
  geom_step(linewidth = 0.9) +
  facet_wrap(~ factor(tumor_type, levels = top6)) +
  scale_x_continuous(breaks = seq(0, 60, 12)) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  scale_colour_manual(values = c("High risk" = "#E4572E", "Medium risk" = "#F4A259", "Low risk" = "#2E86DE"),
                      name = NULL) +
  labs(title = "C13. Within one cancer type, do the model's risk groups really survive differently? (test set)",
       subtitle = "Patients of each type split into thirds of predicted 3-year survival; curves show what actually happened (Kaplan-Meier).",
       x = "Months from sequencing", y = "Share alive")
save_fig(p, "C13_risk_groups_within_type", 12, 7.5)


# C14 organ predictions: AUROC inside each type (metastatic primary-tumour test patients)
mp <- met_pred %>%
  select(patient_id, matches("^p_.*_given_met$")) %>%
  inner_join(d %>% select(patient_id, tumor_type, in_tropism, all_of(organ_targets)), by = "patient_id") %>%
  filter(in_tropism == 1)
pred_cols <- names(mp)[str_detect(names(mp), "^p_.*_given_met$")]
organ_auc <- map_dfr(pred_cols, function(pc) {
  organ_col <- paste0("met_", str_remove(str_remove(pc, "^p_"), "_given_met$"))
  if (!organ_col %in% names(mp)) return(NULL)
  map_dfr(type_order, function(tt) {
    g <- mp %>% filter(tumor_type == tt)
    y <- g[[organ_col]]
    if (sum(y == 1, na.rm = TRUE) < 10 || sum(y == 0, na.rm = TRUE) < 10) return(NULL)
    tibble(organ = str_remove(organ_col, "^met_"), tumor_type = tt,
           auroc = auc_fn(y, g[[pc]]), patients = sum(!is.na(y)), with_organ = sum(y == 1, na.rm = TRUE))
  })
})
write_csv(organ_auc, file.path(res_dir, "organ_auroc_by_type.csv"))
if (nrow(organ_auc) > 0) {
  p <- organ_auc %>%
    mutate(tumor_type = factor(tumor_type, levels = rev(type_order)),
           organ      = fct_reorder(organ, auroc, .fun = median, .desc = TRUE)) %>%
    ggplot(aes(organ, tumor_type, fill = auroc)) +
    geom_tile(colour = "white") +
    geom_text(aes(label = sprintf("%.2f", auroc)), size = 2.5) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0.5,
                         limits = c(0.3, 0.9), oob = scales::squish, name = "AUROC") +
    labs(title = "C14. Can the organ models tell, within one cancer type, whose cancer will reach each organ? (test set)",
         subtitle = "AUROC among metastatic patients of that type (10+ with and without the organ). 0.5 = no better than chance; red = useful.",
         x = NULL, y = NULL) +
    theme(axis.text.x = element_text(angle = 40, hjust = 1), panel.grid = element_blank(),
          legend.position = "right")
  save_fig(p, "C14_organ_auroc_by_type", 14, 8.5)
}


# C15 survival by predicted metastasis risk (output of problem 1 vs actual survival)
risk_met <- met_pred %>%
  select(patient_id, p_any_met) %>%
  inner_join(d %>% select(patient_id, tumor_type, time, event), by = "patient_id") %>%
  filter(!is.na(p_any_met))
cuts <- quantile(risk_met$p_any_met, c(1/3, 2/3))
risk_met <- risk_met %>%
  mutate(group = cut(p_any_met, breaks = c(-Inf, cuts, Inf),
                     labels = c("Low predicted metastasis risk", "Middle", "High predicted metastasis risk")))
panel_types <- c("All types", top6[1:min(5, length(top6))])
met_curves <- map_dfr(panel_types, function(tt) {
  g <- if (tt == "All types") risk_met else risk_met %>% filter(tumor_type == tt)
  km_groups(g$time, g$event, g$group) %>% filter(n >= min_n) %>% mutate(panel = tt)
})
p <- ggplot(met_curves, aes(month, surv, colour = group)) +
  geom_step(linewidth = 0.9) +
  facet_wrap(~ factor(panel, levels = panel_types)) +
  scale_x_continuous(breaks = seq(0, 60, 12)) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  scale_colour_manual(values = c("Low predicted metastasis risk" = "#2E86DE", "Middle" = "#F4A259",
                                 "High predicted metastasis risk" = "#E4572E"), name = NULL) +
  labs(title = "C15. Does problem 1's predicted metastasis risk also separate survival? (primary-tumour test patients)",
       subtitle = "Patients split into thirds of predicted chance of distant metastasis; curves show actual survival (Kaplan-Meier).\nIf the curves separate, metastasis risk carries survival information, which is why it is chained into the survival model.",
       x = "Months from sequencing", y = "Share alive")
save_fig(p, "C15_survival_by_predicted_metastasis_risk", 12, 7.5)




#  PART E: PREDICTORS ACROSS ALL MODELS (SHAP importance)

# Readable feature names; related columns are added together (e.g. age + age_missing)
feature_group <- function(f) {
  case_when(f == "tumor_type"                       ~ "Cancer type",
            f %in% c("age", "age_missing")          ~ "Age",
            f == "male"                             ~ "Sex",
            f == "race"                             ~ "Race",
            f == "panel"                            ~ "Gene panel (technical)",
            f %in% c("purity", "purity_missing")    ~ "Tumour purity (technical)",
            f == "tmb_log"                          ~ "TMB",
            f == "fga"                              ~ "FGA",
            f == "msi_status"                       ~ "MSI",
            f == "sample_metastatic"                ~ "Sample from a metastasis",
            f == "baseline_status"                  ~ "Metastatic at sequencing",
            str_starts(f, "p_") | f %in% c("pred_sites", "ttm_risk") ~ "Predicted metastasis (problem 1)",
            TRUE                                    ~ f)
}

met_shap <- map_dfr(list.files(met_run_dir, pattern = "__", full.names = TRUE), function(f) {
  r <- readRDS(f)
  if (r$status != "ok" || is.null(r$shap)) return(NULL)
  target <- case_when(r$task == "any_met" ~ "Any metastasis",
                      r$task == "burden"  ~ "Number of sites",
                      r$task == "ttm"     ~ "Time to metastasis",
                      TRUE                ~ paste("Organ:", r$task_label))
  r$shap %>% mutate(target = target)
})
surv_shap <- readRDS(file.path(surv_run_dir, run_file("XGBoost Cox [chain]")))$shap   # NULL if that model failed
all_shap  <- bind_rows(met_shap, if (!is.null(surv_shap)) surv_shap %>% mutate(target = "Survival")) %>%
  mutate(group = feature_group(feature)) %>%
  group_by(target, group) %>%
  summarise(importance = sum(mean_abs_shap), .groups = "drop") %>%
  group_by(target) %>%
  mutate(share = importance / sum(importance)) %>%
  ungroup()
write_csv(all_shap, file.path(res_dir, "predictor_importance.csv"))

if (nrow(all_shap) > 0) {
  target_levels <- c("Any metastasis", "Number of sites", "Time to metastasis",
                     sort(unique(all_shap$target[str_starts(all_shap$target, "Organ:")])), "Survival")
  group_levels <- all_shap %>% group_by(group) %>% summarise(m = mean(share), .groups = "drop") %>%
    arrange(m) %>% pull(group)
  p <- all_shap %>%
    mutate(target = factor(target, levels = intersect(target_levels, unique(target))),
           group  = factor(group, levels = group_levels)) %>%
    ggplot(aes(target, group, fill = share)) +
    geom_tile(colour = "white") +
    geom_text(aes(label = round(100 * share)), size = 2.6) +
    scale_fill_gradient(low = "white", high = "#7B2CBF", labels = scales::percent, name = "Share of\nimportance") +
    scale_x_discrete(position = "top") +
    labs(title = "C16. What drives each model? Every prediction target in one view",
         subtitle = "Percent of each XGBoost model's total mean |SHAP| (test set). Columns add up to 100%.\nCancer type usually dominates; genomic rows (TMB, FGA, MSI) show where biology adds information.",
         x = NULL, y = NULL) +
    theme(axis.text.x = element_text(angle = 50, hjust = 0, vjust = 0), panel.grid = element_blank(),
          legend.position = "right")
  save_fig(p, "C16_predictor_importance_all_models", 15, 6.5)
}



# KEY NUMBERS 

s36 <- type_surv %>% filter(month == 36) %>% arrange(surv)
message("\nWorst 3-year survival: ", paste(sprintf("%s (%.0f%%)", head(s36$tumor_type, 3), 100 * head(s36$surv, 3)), collapse = ", "))
message("Best 3-year survival:  ", paste(sprintf("%s (%.0f%%)", tail(s36$tumor_type, 3), 100 * tail(s36$surv, 3)), collapse = ", "))
message("\nFactors averaged across types (C07):")
print(pooled_hr %>% transmute(predictor, hazard_ratio = round(hr, 2), lower = round(lower, 2),
                              upper = round(upper, 2), p_value = signif(p, 2)))
if (nrow(c_type) > 0) {
  message(sprintf("\nSurvival model C-index: %.3f across all types; within types from %.2f (%s) to %.2f (%s).",
                  overall_c, min(c_type$c_index), c_type$tumor_type[which.min(c_type$c_index)],
                  max(c_type$c_index), c_type$tumor_type[which.max(c_type$c_index)]))
}
message("\nDone. Figures in ", fig_dir, " and tables in ", res_dir)
