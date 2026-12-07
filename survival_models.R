#  Feature sets
#    [no features] nothing: everyone gets the same Kaplan-Meier curve (the floor to beat)
#    [clinical]    tumour type, age, sex, race, panel, purity, sample type, metastasis at sequencing
#    [genomic]     + TMB, FGA, MSI
#    [chain]       + the predictions from problem 1


# 0. FILE PATHS

met_file     <- "/Users/sohamdunbray/Documents/Northeastern/Essentials of Data Science/Project/files/metastasis_models.R"
surv_run_dir <- "/Users/sohamdunbray/Documents/Northeastern/Essentials of Data Science/Project/files/model_outputs/survival_runs"



# 1. PROBLEM 1: RUN THE METASTASIS MODELS

# metastasis_models.R is used exactly as it is. If its tables/figures part hits an error, its models have already been fitted by then, so the error is printed and the survival analysis carries on with them.
tryCatch(source(met_file),
         error = function(e) message("\nmetastasis_models.R stopped with an error: ", conditionMessage(e),
                                     "\nContinuing with the metastasis models it fitted.\n"))
if (!exists("md")) stop("metastasis_models.R did not get far enough to build the data (md): see the error above.")



# 2. SURVIVAL SETTINGS (after section 1, so metastasis_models.R cannot overwrite them)

knn_k      <- 200              # neighbours in the AFT + nearest-neighbour Kaplan-Meier model
surv_grid  <- 1:120            # months at which survival curves are computed
eval_times <- seq(6, 60, by = 6)   # months at which Brier scores are computed
ibs_name   <- "Integrated Brier (6-60 mo)"

dir.create(surv_run_dir, recursive = TRUE, showWarnings = FALSE)



# 3. DATA + CHAINED INPUTS FROM PROBLEM 1

# md comes from metastasis_models.R: same patients, same train/test split, same CV folds
md <- md %>%
  mutate(
    # baseline_met is NA when metastasis timing is unknown: keep those patients as a category
    baseline_status = factor(case_when(baseline_met == 1 ~ "Yes",
                                       baseline_met == 0 ~ "No",
                                       TRUE              ~ "Unknown"),
                             levels = c("No", "Yes", "Unknown"))
  )
t_all <- pmax(md$os_months, 0.01)   # a few survival times are 0
e_all <- md$os_event

# Metastasis models fitted in section 1 (kept in memory by metastasis_models.R as `runs`)
met_ok <- keep(runs, ~ .x$status == "ok")
if (length(met_ok) == 0) stop("No metastasis model finished successfully: see the messages from section 1.")

# Best metastasis model per target, chosen on CV exactly as in metastasis_models.R
met_primary <- c(binary = "AUROC", count = "Poisson deviance", surv = "C-index")
met_higher  <- c(binary = TRUE,    count = FALSE,              surv = TRUE)
best_met <- bind_rows(map(met_ok, "metrics")) %>%
  filter(split == "CV (train)", metric == met_primary[type]) %>%
  mutate(score = if_else(met_higher[type], value, -value)) %>%
  group_by(task) %>%
  slice_max(score, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  transmute(task, task_label, type, model, cv_metric = metric, cv_value = value,
            chain_col = case_when(task == "any_met" ~ "p_any_met",
                                  task == "burden"  ~ "pred_sites",
                                  task == "ttm"     ~ "ttm_risk",
                                  TRUE              ~ paste0("p_", str_remove(task, "^organ_"), "_given_met")),
            organ     = if_else(str_starts(task, "organ_"),
                                paste0("met_", str_remove(task, "^organ_")), NA_character_))

# Refit one metastasis model with the same folds, settings and seed as metastasis_models.R, but predict EVERY patient: fold k's training patients (all of them, not only the target's group) by a model fitted on the other folds; test patients by a model fitted on all training patients in the target's group. Uses tasks, learner_lookup and feat_sets from that file.
chain_predict <- function(task_id, model_label) {
  task  <- tasks[[task_id]]
  L     <- learner_lookup[[task$type]][[model_label]]
  feats <- feat_sets[[L$set]]
  set.seed(split_seed)
  pred <- rep(NA_real_, nrow(md))
  for (k in seq_len(cv_folds)) {
    in_fit    <- which(md$in_train == 1 & md$fold != k & md[[task$cohort]] == 1)
    idx       <- which(md$in_train == 1 & md$fold == k)
    pred[idx] <- as.numeric(L$fit(md[in_fit, ], md[idx, ], feats, task$tgt))
  }
  in_fit    <- which(md$in_train == 1 & md[[task$cohort]] == 1)
  idx       <- which(md$in_train == 0)
  pred[idx] <- as.numeric(L$fit(md[in_fit, ], md[idx, ], feats, task$tgt))
  pred
}

chain <- tibble(patient_id = md$patient_id)
message("\nRefitting the best metastasis model for each target so every patient gets a prediction:")
for (r in seq_len(nrow(best_met))) {
  t0 <- Sys.time()
  v  <- chain_predict(best_met$task[r], best_met$model[r])
  message(sprintf("  %-22s %-34s %5.1f s", best_met$task[r], best_met$model[r],
                  as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  if (best_met$type[r] == "surv") v <- ecdf(v[md$in_train == 1])(v)   # risk score -> percentile (0-1)
  org <- best_met$organ[r]
  if (!is.na(org) && org %in% female_sites) v[which(md$male == 1)] <- 0
  if (!is.na(org) && org %in% male_sites)   v[which(md$male == 0)] <- 0
  chain[[best_met$chain_col[r]]] <- v
}
chain_cols <- best_met$chain_col
md <- md %>% select(-any_of(chain_cols)) %>% left_join(chain, by = "patient_id")
write_csv(best_met %>% select(chain_col, task_label, model, cv_metric, cv_value),
          file.path(out_dir, "survival_chain_sources.csv"))
message("\nChained inputs from problem 1: ", paste(chain_cols, collapse = ", "))



# 4. SURVIVAL HELPERS (the general helpers come from metastasis_models.R)

# Kaplan-Meier survival at chosen times (fast, no survfit object)
km_at <- function(time, event, grid) {
  ut <- sort(unique(time[event == 1]))
  if (length(ut) == 0) return(rep(1, length(grid)))
  n_risk <- vapply(ut, function(u) sum(time >= u), numeric(1))
  d      <- vapply(ut, function(u) sum(time == u & event == 1), numeric(1))
  s      <- cumprod(1 - d / n_risk)
  c(1, s)[findInterval(grid, ut) + 1]
}

# Censoring distribution G(t) (Kaplan-Meier of censoring), for IPCW Brier scores
cens_G <- function(time, event) {
  fit <- survival::survfit(survival::Surv(time, 1 - event) ~ 1)
  sf  <- stepfun(fit$time, c(1, fit$surv))
  function(t) pmax(sf(t), 0.05)               # floor avoids huge weights late in follow-up
}

# Brier score at time t with inverse-probability-of-censoring weights: patients censored before t carry no information about t and get weight 0
brier_at <- function(time, event, s, t, G) {
  w <- ifelse(time <= t & event == 1, 1 / G(time - 1e-6),
              ifelse(time > t, 1 / G(t), 0))
  mean(w * (as.numeric(time > t) - s)^2)
}

score_surv <- function(time, event, risk, S_eval) {
  G  <- cens_G(time, event)
  br <- vapply(seq_along(eval_times),
               function(j) brier_at(time, event, S_eval[, j], eval_times[j], G), numeric(1))
  c(`C-index`                    = cindex(time, event, risk),
    `Brier 12 mo`                = br[eval_times == 12],
    `Brier 36 mo`                = br[eval_times == 36],
    `Brier 60 mo`                = br[eval_times == 60],
    `Integrated Brier (6-60 mo)` = mean(br))
}



# 5. SURVIVAL MODELS
# Every model has the same signature (tr, nw, feats, tgt, shap) and returns list(risk, S):
#   risk = one number per patient in nw (higher = worse prognosis), used for the C-index
#   S    = survival matrix: one row per patient in nw, one column per month in surv_grid

# Survival helper: Breslow baseline hazard -> survival curves for Cox-type models
breslow_S <- function(time, event, lp_train, lp_new, grid) {
  ctr <- mean(lp_train)                        # centring keeps exp() numerically stable
  r   <- exp(lp_train - ctr)
  o   <- order(time)
  t_s <- time[o]; e_s <- event[o]; r_s <- r[o]
  risk_set <- rev(cumsum(rev(r_s)))            # sum of risk over patients still at risk
  ut  <- unique(t_s[e_s == 1])                 # sorted event times
  d   <- tabulate(match(t_s[e_s == 1], ut), nbins = length(ut))
  H0  <- cumsum(d / risk_set[match(ut, t_s)])
  H_grid <- c(0, H0)[findInterval(grid, ut) + 1]
  exp(-outer(exp(lp_new - ctr), H_grid))
}

median_from_S <- function(S, grid) {
  apply(S, 1, function(s) { i <- which(s <= 0.5)[1]; if (is.na(i)) NA_real_ else grid[i] })
}

# Survival: Kaplan-Meier with no features (everyone gets the same curve): the floor to beat
surv_km_null <- function(tr, nw, feats, tgt, shap = FALSE) {
  tr <- drop_missing_target(tr, tgt)
  y  <- get_surv_y(tr, tgt)
  s  <- km_at(y$time, y$event, surv_grid)
  list(risk = rep(0, nrow(nw)), S = matrix(s, nrow(nw), length(surv_grid), byrow = TRUE))
}

# Survival: Cox proportional hazards
surv_cox <- function(tr, nw, feats, tgt, shap = FALSE) {
  tr  <- drop_missing_target(tr, tgt)
  m   <- make_mats(tr, nw, feats)
  y   <- get_surv_y(tr, tgt)
  X   <- m$X
  fit <- suppressWarnings(survival::coxph(survival::Surv(y$time, y$event) ~ X, ties = "breslow"))
  b   <- coef(fit); b[is.na(b)] <- 0
  lp_tr <- as.numeric(m$X %*% b)
  lp_nw <- as.numeric(m$Xn %*% b)
  list(risk = lp_nw, S = breslow_S(y$time, y$event, lp_tr, lp_nw, surv_grid))
}

# Survival: elastic-net Cox
surv_enet <- function(tr, nw, feats, tgt, shap = FALSE) {
  tr <- drop_missing_target(tr, tgt)
  m  <- make_mats(tr, nw, feats)
  y  <- get_surv_y(tr, tgt)
  cv <- glmnet::cv.glmnet(m$X, cbind(time = y$time, status = y$event),
                          family = "cox", alpha = 0.5, nfolds = 5)
  lp_tr <- as.numeric(predict(cv, newx = m$X,  s = "lambda.min", type = "link"))
  lp_nw <- as.numeric(predict(cv, newx = m$Xn, s = "lambda.min", type = "link"))
  list(risk = lp_nw, S = breslow_S(y$time, y$event, lp_tr, lp_nw, surv_grid))
}

# Survival: Weibull accelerated failure time model. Predicts survival TIME directly while treating censored patients correctly (step 1 of your two-step idea).
surv_weibull <- function(tr, nw, feats, tgt, shap = FALSE) {
  tr  <- drop_missing_target(tr, tgt)
  m   <- make_mats(tr, nw, feats)
  y   <- get_surv_y(tr, tgt)
  X   <- m$X
  fit <- suppressWarnings(survival::survreg(survival::Surv(y$time, y$event) ~ X, dist = "weibull"))
  b   <- coef(fit); b[is.na(b)] <- 0
  lp  <- as.numeric(cbind(1, m$Xn) %*% b)      # log of the time scale
  sc  <- fit$scale
  S   <- exp(-outer(exp(-lp / sc), surv_grid^(1 / sc)))   # S(t) = exp(-(t / e^lp)^(1/scale))
  list(risk = -lp, S = S, median = exp(lp) * log(2)^sc)
}

# Survival: your two-step idea, done with censoring handled.
#   Step 1: Weibull AFT predicts median survival (training patients get out-of-fold predictions from an inner 5-fold split, so their own outcome is not used).
#   Step 2: for each new patient, take the knn_k training patients of the same tumour type with the closest predicted median, and use their Kaplan-Meier curve.
surv_aft_knn <- function(tr, nw, feats, tgt, shap = FALSE) {
  tr    <- drop_missing_target(tr, tgt)
  inner <- sample(rep_len(1:5, nrow(tr)))
  tr_med <- numeric(nrow(tr))
  for (j in 1:5) {
    tr_med[inner == j] <- surv_weibull(tr[inner != j, ], tr[inner == j, ], feats, tgt)$median
  }
  nw_med <- surv_weibull(tr, nw, feats, tgt)$median
  y       <- get_surv_y(tr, tgt)
  tr_type <- as.character(tr$tumor_type)
  nw_type <- as.character(nw$tumor_type)
  S <- t(vapply(seq_len(nrow(nw)), function(i) {
    pool <- which(tr_type == nw_type[i])
    if (length(pool) < 30) pool <- seq_len(nrow(tr))          # rare type: use everyone
    dist <- abs(log(tr_med[pool]) - log(nw_med[i]))
    nb   <- pool[order(dist)[seq_len(min(knn_k, length(pool)))]]
    km_at(y$time[nb], y$event[nb], surv_grid)
  }, numeric(length(surv_grid))))
  list(risk = -rowSums(S[, surv_grid <= 60, drop = FALSE]), S = S)   # risk = minus 5-year mean survival
}

# Survival: random survival forest (times rounded up to whole months: far faster, little lost)
surv_rsf <- function(tr, nw, feats, tgt, shap = FALSE) {
  tr <- drop_missing_target(tr, tgt)
  m  <- make_mats(tr, nw, feats)
  y  <- get_surv_y(tr, tgt)
  d  <- data.frame(rsf_time = pmax(ceiling(y$time), 1), rsf_status = y$event, m$X)
  rf <- ranger::ranger(dependent.variable.name = "rsf_time", status.variable.name = "rsf_status",
                       data = d, num.trees = rf_trees, min.node.size = 20,
                       num.threads = n_threads, seed = split_seed)
  pr  <- predict(rf, data = as.data.frame(m$Xn), num.threads = n_threads)
  idx <- findInterval(surv_grid, pr$unique.death.times)
  list(risk = rowSums(pr$chf), S = cbind(1, pr$survival)[, idx + 1, drop = FALSE])
}

# Survival: gradient-boosted Cox model
surv_xgb <- function(tr, nw, feats, tgt, shap = FALSE) {
  tr    <- drop_missing_target(tr, tgt)
  m     <- make_mats(tr, nw, feats)
  y     <- get_surv_y(tr, tgt)
  label <- ifelse(y$event == 1, y$time, -y$time)          # xgboost: negative time = censored
  r     <- xgb_fit_predict(m$X, label, m$Xn, "survival:cox", "cox-nloglik", margin = TRUE)
  lp_tr <- predict(r$model, xgboost::xgb.DMatrix(m$X), outputmargin = TRUE)
  out   <- list(risk = as.numeric(r$pred),
                S    = breslow_S(y$time, y$event, lp_tr, as.numeric(r$pred), surv_grid))
  if (shap) out$shap <- xgb_shap(r$model, m$Xn, m$feature)
  out
}



# 6. ENGINE: cross-validation + test predictions for one survival model
# Training patients get OUT-OF-FOLD predictions (fold k predicted by a model fitted on the
# other folds): these give the CV scores used to choose the best model.
# Test patients get predictions from a model fitted on every training patient.
# Errors are caught and returned, so one failing model never stops the others.

store_surv_pred <- function(res, idx, p, final = FALSE) {
  res$risk[idx]     <- p$risk
  res$S_eval[idx, ] <- p$S[, match(eval_times, surv_grid), drop = FALSE]
  res$median[idx]   <- if (!is.null(p$median)) p$median else median_from_S(p$S, surv_grid)
  if (final) {
    res$S_test <- p$S          # full curves (1-120 months) for the test patients
    res$shap   <- p$shap
  }
  res
}

run_surv_model <- function(fit_fun, feats, shap = FALSE) {
  set.seed(split_seed)
  t0  <- Sys.time()
  res <- list(risk   = rep(NA_real_, nrow(md)),
              S_eval = matrix(NA_real_, nrow(md), length(eval_times)),
              median = rep(NA_real_, nrow(md)),
              S_test = NULL, shap = NULL)
  err <- NA_character_
  ok  <- tryCatch({
    for (k in seq_len(cv_folds)) {
      in_fit <- which(md$in_train == 1 & md$fold != k)
      idx    <- which(md$in_train == 1 & md$fold == k)
      res    <- store_surv_pred(res, idx, fit_fun(md[in_fit, ], md[idx, ], feats, tgt_os))
    }
    in_fit <- which(md$in_train == 1)
    idx    <- which(md$in_train == 0)
    res    <- store_surv_pred(res, idx, fit_fun(md[in_fit, ], md[idx, ], feats, tgt_os, shap = shap), final = TRUE)
    TRUE
  }, error = function(e) {
    err <<- conditionMessage(e)
    FALSE
  })
  c(res, list(ok = ok, error = err, seconds = as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}

# CV score = mean over the folds; test score = held-out test set
evaluate_surv <- function(score_fun) {
  cv <- do.call(rbind, lapply(seq_len(cv_folds), function(k)
    score_fun(which(md$in_train == 1 & md$fold == k))))
  list(cv = colMeans(cv, na.rm = TRUE), test = score_fun(which(md$in_train == 0)))
}

# metric_rows() comes from metastasis_models.R



# 7. FEATURE SETS, MODELS, AND RUN EACH MODEL SEPARATELY

tgt_os <- list(time = "os_months", event = "os_event", cause = 1)

surv_base <- c(pred_clinical, pred_technical, "sample_metastatic", "baseline_status")
surv_sets <- list(
  `no features` = character(0),
  clinical      = surv_base,
  genomic       = c(surv_base, pred_genomic),
  chain         = c(surv_base, pred_genomic, chain_cols)
)

surv_models <- list(
  list(name = "Kaplan-Meier",               fit = surv_km_null, set = "no features"),
  list(name = "Cox",                        fit = surv_cox,     set = "clinical"),
  list(name = "Cox",                        fit = surv_cox,     set = "genomic"),
  list(name = "Cox",                        fit = surv_cox,     set = "chain"),
  list(name = "Elastic-net Cox",            fit = surv_enet,    set = "chain"),
  list(name = "Weibull AFT",                fit = surv_weibull, set = "chain"),
  list(name = "AFT + nearest-neighbour KM", fit = surv_aft_knn, set = "chain"),
  list(name = "Random survival forest",     fit = surv_rsf,     set = "chain"),
  list(name = "XGBoost Cox",                fit = surv_xgb,     set = "genomic"),
  list(name = "XGBoost Cox",                fit = surv_xgb,     set = "chain", shap = TRUE)
)
surv_model_lookup <- set_names(surv_models, map_chr(surv_models, ~ paste0(.x$name, " [", .x$set, "]")))

# run_one_surv() fits ONE survival model, scores it, prints a one-line summary and saves everything to
# model_outputs/survival_runs/<model>.rds (overwriting any earlier run of that model).
surv_runs <- list()

run_one_surv <- function(model_label) {
  L <- surv_model_lookup[[model_label]]
  if (is.null(L)) stop("Unknown model '", model_label, "'. Choose from: ", paste(names(surv_model_lookup), collapse = ", "))

  fit <- run_surv_model(L$fit, surv_sets[[L$set]], shap = isTRUE(L$shap))
  out <- list(model = model_label, learner = L$name, features = L$set,
              status = if (fit$ok) "ok" else "failed", error = fit$error, seconds = fit$seconds,
              risk = fit$risk, S_eval = fit$S_eval, median = fit$median, S_test = fit$S_test,
              shap = fit$shap, metrics = NULL, patient_id = md$patient_id)

  if (fit$ok) {
    metric_error <- tryCatch({
      score_fun <- function(i) score_surv(t_all[i], e_all[i], fit$risk[i], fit$S_eval[i, , drop = FALSE])
      ev <- evaluate_surv(score_fun)
      ci <- boot_ci(function(i) cindex(t_all[i], e_all[i], fit$risk[i]), which(md$in_train == 0))
      out$metrics <- metric_rows(ev, model = model_label, learner = L$name, features = L$set) %>%
        mutate(ci_low  = if_else(split == "Test" & metric == "C-index", ci[1], NA_real_),
               ci_high = if_else(split == "Test" & metric == "C-index", ci[2], NA_real_))
      message(sprintf("%-36s ok %6.1f s | CV C-index %.3f, IBS %.3f | test C-index %.3f [%.3f-%.3f], IBS %.3f",
                      model_label, fit$seconds, ev$cv[["C-index"]], ev$cv[[ibs_name]],
                      ev$test[["C-index"]], ci[1], ci[2], ev$test[[ibs_name]]))
      NA_character_
    }, error = function(e) conditionMessage(e))
    if (!is.na(metric_error)) {
      out$status <- "failed"
      out$error  <- paste("scoring:", metric_error)
    }
  }
  if (out$status == "failed") message(sprintf("%-36s FAILED: %s", model_label, out$error))

  saveRDS(out, file.path(surv_run_dir, paste0(gsub("[^A-Za-z0-9]+", "_", model_label), ".rds")))
  surv_runs[[model_label]] <<- out
  invisible(out)
}

run_one_surv("Kaplan-Meier [no features]")
run_one_surv("Cox [clinical]")
run_one_surv("Cox [genomic]")
run_one_surv("Cox [chain]")
run_one_surv("Elastic-net Cox [chain]")
run_one_surv("Weibull AFT [chain]")
run_one_surv("AFT + nearest-neighbour KM [chain]")
run_one_surv("Random survival forest [chain]")
run_one_surv("XGBoost Cox [genomic]")
run_one_surv("XGBoost Cox [chain]")



# 8. SUMMARY OF THIS SESSION'S RUNS

message(sum(map_chr(surv_runs, "status") == "ok"), " of ", length(surv_runs), " survival models ran successfully. ",
        "Saved in ", surv_run_dir, ". Part 2 below makes the survival tables and figures.")


# =====================================================================================
#  PART 2: TABLES AND FIGURES
#
#  Figures (model_outputs/figures/)
#    A. How accurate is each model?     S01  C-index and Brier scores, CV and test
#                                       S02  what genomics and the chained predictions add
#    B. Can the probabilities be trusted? S03  calibration at 1, 3 and 5 years
#                                       S04  observed survival of predicted low / medium / high risk groups
#                                       S05  predicted vs observed survival by tumour type
#    C. What the output looks like      S06  predicted survival curves for individual patients
#                                       S07  predicted median survival months vs actual (Weibull AFT)
#    D. What drives the predictions     S08  SHAP importance (XGBoost Cox [chain])
#
#  Tables (model_outputs/)
#    survival_model_comparison.csv, survival_best_model.csv, survival_feature_gains.csv,
#    survival_predictions_test.csv, survival_chain_sources.csv (written in section 2)
# =====================================================================================



# 9. LOAD EVERY SAVED SURVIVAL MODEL

theme_set(
  theme_minimal(base_size = 11) +
    theme(plot.title = element_text(face = "bold"), legend.position = "top",
          panel.grid.minor = element_blank())
)
save_fig <- function(p, name, w = 10, h = 6) {
  print(p)
  ggsave(file.path(fig_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 200, bg = "white")
}

surv_saved        <- map(list.files(surv_run_dir, pattern = "\\.rds$", full.names = TRUE), readRDS)
names(surv_saved) <- map_chr(surv_saved, "model")
surv_ok           <- keep(surv_saved, ~ .x$status == "ok")
message(length(surv_ok), " of ", length(surv_saved), " saved survival models are usable.")
if (length(surv_ok) == 0) stop("No survival model finished successfully: see the FAILED lines from section 6.")

surv_results <- bind_rows(map(surv_ok, "metrics"))
write_csv(surv_results, file.path(out_dir, "survival_model_comparison.csv"))

surv_model_levels <- names(surv_model_lookup)          # the order models are defined in
test_i <- which(md$in_train == 0)
tr_i   <- which(md$in_train == 1)



# 10. BEST MODEL (lowest CV integrated Brier: the goal is accurate survival PROBABILITIES)

best_model <- surv_results %>%
  filter(split == "CV (train)", metric == ibs_name) %>%
  slice_min(value, n = 1, with_ties = FALSE) %>%
  pull(model)
bf <- surv_ok[[best_model]]
write_csv(surv_results %>% filter(model == best_model), file.path(out_dir, "survival_best_model.csv"))

message("\nC-index (higher = better) and integrated Brier (lower = better):")
print(surv_results %>%
        filter(metric %in% c("C-index", ibs_name)) %>%
        select(model, split, metric, value) %>%
        pivot_wider(names_from = c(metric, split), values_from = value), n = Inf)
message("Best model (CV integrated Brier): ", best_model)



# 11. DOES EACH ADDED LAYER HELP? (test C-index difference, paired bootstrap 95% CI)

comparisons <- tribble(
  ~label,                                              ~a,                     ~b,
  "Cox: + genomic vs clinical only",                   "Cox [genomic]",        "Cox [clinical]",
  "Cox: + metastasis predictions vs genomic",          "Cox [chain]",          "Cox [genomic]",
  "XGBoost Cox: + metastasis predictions vs genomic",  "XGBoost Cox [chain]",  "XGBoost Cox [genomic]"
)
gains <- comparisons %>%
  filter(a %in% names(surv_ok), b %in% names(surv_ok)) %>%
  mutate(res = map2(a, b, function(ma, mb) {
    ra <- surv_ok[[ma]]$risk
    rb <- surv_ok[[mb]]$risk
    f  <- function(i) cindex(t_all[i], e_all[i], ra[i]) - cindex(t_all[i], e_all[i], rb[i])
    ci <- boot_ci(f, test_i)
    tibble(c_index_gain = f(test_i), ci_low = ci[1], ci_high = ci[2])
  })) %>%
  unnest(res)
write_csv(gains, file.path(out_dir, "survival_feature_gains.csv"))



# 12. PATIENT-LEVEL OUTPUT (test patients, best model)
# surv_12mo / surv_36mo / surv_60mo  predicted chance of being alive at 1, 3 and 5 years
# predicted_median_months            month at which the predicted curve drops below 50%
#                                    (NA = still above 50% at 120 months)
# risk_group                         thirds of predicted 3-year survival (cut-offs from training)

col12 <- which(eval_times == 12); col36 <- which(eval_times == 36); col60 <- which(eval_times == 60)
cuts36 <- unique(quantile(bf$S_eval[tr_i, col36], c(1/3, 2/3), na.rm = TRUE))
risk_labels <- c("High risk", "Medium risk", "Low risk")[seq_len(length(cuts36) + 1)]
risk_group_of <- function(s36) cut(s36, breaks = c(-Inf, cuts36, Inf), labels = risk_labels)

surv_pred_out <- md[test_i, ] %>%
  select(patient_id, tumor_type, age, male, sample_metastatic, baseline_status, os_months, os_event,
         any_of(c("p_any_met", "pred_sites", "ttm_risk"))) %>%
  mutate(model     = best_model,
         surv_12mo = bf$S_eval[test_i, col12],
         surv_36mo = bf$S_eval[test_i, col36],
         surv_60mo = bf$S_eval[test_i, col60],
         predicted_median_months = bf$median[test_i],
         risk_group = risk_group_of(surv_36mo))
if ("Weibull AFT [chain]" %in% names(surv_ok)) {
  surv_pred_out$weibull_median_months <- surv_ok[["Weibull AFT [chain]"]]$median[test_i]
}
write_csv(surv_pred_out, file.path(out_dir, "survival_predictions_test.csv"))



# 13. A. HOW ACCURATE IS EACH MODEL?

p <- surv_results %>%
  filter(metric %in% c("C-index", ibs_name, "Brier 36 mo")) %>%
  mutate(model  = factor(model, levels = rev(intersect(surv_model_levels, model))),
         metric = factor(metric, levels = c("C-index", ibs_name, "Brier 36 mo"))) %>%
  ggplot(aes(value, model, colour = split)) +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), width = 0.3, na.rm = TRUE) +
  geom_point(size = 2.6) +
  facet_wrap(~ metric, scales = "free_x") +
  scale_colour_manual(values = c("CV (train)" = "grey55", "Test" = "#2E86DE"), name = NULL) +
  labs(title = "S01. Overall survival: model comparison",
       subtitle = paste0("C-index: higher = better ranking of who dies sooner. Brier: lower = more accurate probabilities.\n",
                         "Grey = CV mean (training), blue = test (95% CI on C-index). Best model (CV integrated Brier): ",
                         best_model),
       x = NULL, y = NULL)
save_fig(p, "S01_survival_models", 14, 6)

if (nrow(gains) > 0) {
  p <- ggplot(gains, aes(c_index_gain, fct_rev(factor(label, levels = label)))) +
    geom_vline(xintercept = 0, linetype = 2) +
    geom_pointrange(aes(xmin = ci_low, xmax = ci_high), colour = "#2E86DE") +
    labs(title = "S02. Does each added layer of information improve survival prediction?",
         subtitle = "Test C-index difference, paired bootstrap 95% CI. Right of the dashed line = the added features help.",
         x = "C-index gain", y = NULL)
  save_fig(p, "S02_feature_gains", 10, 3.5)
}



# 14. B. CAN THE PROBABILITIES BE TRUSTED?

# S03 calibration at 1, 3 and 5 years
cal <- map_dfr(c(12, 36, 60), function(h) {
  col <- which(eval_times == h)
  tibble(s = bf$S_eval[test_i, col], time = t_all[test_i], event = e_all[test_i]) %>%
    mutate(bin = ntile(s, 10)) %>%
    group_by(bin) %>%
    summarise(pred = mean(s), obs = km_at(time, event, h), n = n(), .groups = "drop") %>%
    mutate(horizon = factor(paste(h, "months"), levels = c("12 months", "36 months", "60 months")))
})
p <- ggplot(cal, aes(pred, obs)) +
  geom_abline(linetype = 2, colour = "grey50") +
  geom_line(colour = "#2E86DE") +
  geom_point(aes(size = n), colour = "#2E86DE") +
  facet_wrap(~ horizon) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  scale_x_continuous(labels = scales::percent) +
  scale_y_continuous(labels = scales::percent) +
  labs(title = paste("S03. Calibration:", best_model, "(test set)"),
       subtitle = "Patients in tenths of predicted survival; observed = Kaplan-Meier in each tenth. On the dashed line = probabilities can be taken at face value.",
       x = "Predicted survival", y = "Observed survival", size = "Patients")
save_fig(p, "S03_calibration", 13, 5)

# S04 observed vs predicted survival of the three risk groups
grp_test <- risk_group_of(bf$S_eval[test_i, col36])
grp_df <- map_dfr(risk_labels, function(g) {
  pos <- which(grp_test == g)                  # positions within the test set
  j   <- test_i[pos]
  bind_rows(
    tibble(group = g, month = c(0, surv_grid), source = "Observed (Kaplan-Meier)",
           surv = c(1, km_at(t_all[j], e_all[j], surv_grid))),
    tibble(group = g, month = c(0, surv_grid), source = "Predicted (average of patients)",
           surv = c(1, colMeans(bf$S_test[pos, , drop = FALSE])))
  )
})
p <- ggplot(grp_df, aes(month, surv, colour = group, linetype = source)) +
  geom_line(linewidth = 0.9) +
  coord_cartesian(xlim = c(0, 60)) +
  scale_x_continuous(breaks = seq(0, 60, 12)) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  scale_colour_manual(values = c("High risk" = "#E4572E", "Medium risk" = "#F4A259", "Low risk" = "#2E86DE"),
                      name = NULL) +
  scale_linetype_manual(values = c("Observed (Kaplan-Meier)" = 1, "Predicted (average of patients)" = 2),
                        name = NULL) +
  labs(title = paste("S04. Do predicted risk groups really survive differently?", best_model, "(test set)"),
       subtitle = "Thirds of predicted 3-year survival (cut-offs from training). Solid = what happened, dashed = what the model predicted.\nWide gaps between colours = good separation; solid close to dashed = good calibration.",
       x = "Months from sequencing", y = "Survival probability")
save_fig(p, "S04_risk_groups", 11, 6)

# S05 predicted vs observed survival by tumour type (6 largest types)
test_type <- as.character(md$tumor_type[test_i])
surv_top_types <- names(sort(table(test_type), decreasing = TRUE))[1:min(6, n_distinct(test_type))]
type_df <- map_dfr(surv_top_types, function(tt) {
  pos <- which(test_type == tt)
  j   <- test_i[pos]
  bind_rows(
    tibble(type = tt, month = c(0, surv_grid), source = "Observed (Kaplan-Meier)",
           surv = c(1, km_at(t_all[j], e_all[j], surv_grid))),
    tibble(type = tt, month = c(0, surv_grid), source = "Predicted (average of patients)",
           surv = c(1, colMeans(bf$S_test[pos, , drop = FALSE])))
  )
})
p <- ggplot(type_df, aes(month, surv, colour = source, linetype = source)) +
  geom_line(linewidth = 0.9) +
  facet_wrap(~ type) +
  coord_cartesian(xlim = c(0, 60)) +
  scale_x_continuous(breaks = seq(0, 60, 12)) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  scale_colour_manual(values = c("Observed (Kaplan-Meier)" = "grey30", "Predicted (average of patients)" = "#2E86DE"),
                      name = NULL) +
  scale_linetype_manual(values = c("Observed (Kaplan-Meier)" = 2, "Predicted (average of patients)" = 1),
                        name = NULL) +
  labs(title = paste("S05. Predicted vs observed survival by tumour type:", best_model, "(test set)"),
       subtitle = "Lines close together = the model is well calibrated for that tumour type.",
       x = "Months from sequencing", y = "Survival probability")
save_fig(p, "S05_by_tumour_type", 12, 7.5)



# 15. C. WHAT THE OUTPUT LOOKS LIKE

# S06 predicted survival curves for individual test patients
m36 <- which(surv_grid == 36)
ex <- map_dfr(surv_top_types[1:min(2, length(surv_top_types))], function(tt) {
  pos  <- which(test_type == tt)
  s36  <- bf$S_test[pos, m36]
  pick <- pos[vapply(c(0.1, 0.5, 0.9), function(q) which.min(abs(s36 - quantile(s36, q))), integer(1))]
  map_dfr(seq_along(pick), function(k)
    tibble(type    = tt,
           patient = c("Higher risk (10th percentile)", "Typical (50th)", "Lower risk (90th)")[k],
           month   = surv_grid,
           surv    = bf$S_test[pick[k], ]))
})
p <- ggplot(ex, aes(month, surv, colour = patient)) +
  geom_hline(yintercept = 0.5, linetype = 3, colour = "grey50") +
  geom_line(linewidth = 1) +
  facet_wrap(~ type) +
  scale_x_continuous(breaks = seq(0, 120, 12)) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  scale_colour_manual(values = c("Higher risk (10th percentile)" = "#E4572E",
                                 "Typical (50th)"                = "#F4A259",
                                 "Lower risk (90th)"             = "#2E86DE"), name = NULL) +
  labs(title = "S06. Predicted survival curves for individual test patients",
       subtitle = paste0(best_model, ". The model gives every patient a full curve; where it crosses the dotted line = predicted median survival."),
       x = "Months from sequencing", y = "Survival probability")
save_fig(p, "S06_example_patients", 12, 5.5)

# S07 predicted median survival months (Weibull AFT) vs actual survival of patients who died
if ("Weibull AFT [chain]" %in% names(surv_ok)) {
  wb <- tibble(predicted = surv_ok[["Weibull AFT [chain]"]]$median[test_i],
               actual    = t_all[test_i], died = e_all[test_i] == 1) %>%
    filter(died, predicted > 0)
  rho <- cor(wb$predicted, wb$actual, method = "spearman")
  p <- ggplot(wb, aes(predicted, actual)) +
    geom_point(alpha = 0.25, size = 0.9, colour = "#2E86DE") +
    geom_abline(linetype = 2) +
    scale_x_log10() +
    scale_y_log10() +
    labs(title = "S07. Predicted median survival (Weibull AFT [chain]) vs actual survival, test patients who died",
         subtitle = sprintf(paste0("Spearman correlation %.2f. A median is a midpoint, so individual patients scatter around it; ",
                                   "patients still alive are not shown,\nwhich pulls the cloud below the dashed line. ",
                                   "This is why the model reports probabilities over time, not one number of months."), rho),
         x = "Predicted median survival (months, log scale)", y = "Actual survival (months, log scale)")
  save_fig(p, "S07_predicted_months", 10, 6.5)
}



# 16. D. WHAT DRIVES THE PREDICTIONS

shap_df <- surv_ok[["XGBoost Cox [chain]"]]$shap
if (!is.null(shap_df)) {
  p <- shap_df %>%
    slice_max(mean_abs_shap, n = 25) %>%
    mutate(source = case_when(feature %in% chain_cols   ~ "Predicted metastasis (problem 1)",
                              feature %in% pred_genomic ~ "Genomic",
                              TRUE                      ~ "Clinical / technical")) %>%
    ggplot(aes(mean_abs_shap, fct_reorder(feature, mean_abs_shap), fill = source)) +
    geom_col(width = 0.7) +
    scale_fill_manual(values = c("Predicted metastasis (problem 1)" = "#E4572E",
                                 "Genomic"                          = "#7B2CBF",
                                 "Clinical / technical"             = "#2E86DE"), name = NULL) +
    labs(title = "S08. What drives the survival predictions? (XGBoost Cox [chain], mean |SHAP|, test set)",
         subtitle = "Top 25 features, on the log-hazard scale. Red bars are the inputs chained from problem 1.",
         x = "Mean |SHAP|", y = NULL)
  save_fig(p, "S08_shap_survival", 11, 7)
}

message("\nDone. Tables in ", out_dir, " and figures in ", fig_dir)
