
#    any_met  Any distant metastasis      primary-tumour cohort (in_status_model), yes/no
#    organ_*  Organ tropism               metastatic patients (in_tropism), one yes/no target
#                                         per organ: "given that it spreads, does it reach X?"
#    burden   Number of metastatic sites  primary-tumour cohort, count
#    ttm      Time to metastasis          no metastasis at sequencing (in_prospective); death is
#                                         a competing event. The only target that is a true forecast.

#   models are chosen on 5-fold CV inside the training set; the test set
#  (in_train == 0, from EDA.R) only scores them; missing values are filled with medians
#  of the fitting data only.

#  Packages (once): install.packages(c("tidyverse", "glmnet", "ranger", "xgboost", "patchwork"))




min_organ_events <- 100   # organ modelled only if the training tropism cohort has at least
                          # this many patients WITH and WITHOUT that metastasis
cv_folds  <- 5            # CV folds inside the training set
rf_trees  <- 300          # trees per random forest
n_boot    <- 200          # bootstrap resamples for test-set confidence intervals
n_threads <- max(1, parallel::detectCores() - 1)

# File paths 
eda <- "/Users/sohamdunbray/Documents/Northeastern/Essentials of Data Science/Project/files/EDA.R"
out_dir    <- "/Users/sohamdunbray/Documents/Northeastern/Essentials of Data Science/Project/files/model_outputs"
run_dir    <- "/Users/sohamdunbray/Documents/Northeastern/Essentials of Data Science/Project/files/model_outputs/runs"
fig_dir    <- "/Users/sohamdunbray/Documents/Northeastern/Essentials of Data Science/Project/files/model_outputs/figures"

female_sites <- c("met_female_genital", "met_ovary")
male_sites   <- c("met_male_genital")


library(survival)
library(patchwork)
library(glmnet)
library(ranger)
library(xgboost)
library(patchwork)



# 1. DATA

source(eda)   # loads the tidyverse and builds model_data, cohorts and the train/test split
dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# CV folds inside the training set, balanced across tumour types (test rows get fold 0)
set.seed(split_seed)
md <- model_data %>%
  group_by(in_train, tumor_type) %>%
  mutate(fold = if (first(in_train) == 1) sample(rep_len(seq_len(cv_folds), n())) else 0L) %>%
  ungroup()

# Feature sets
#   clinical = tumour type, age, sex, race + technical adjustment (panel, purity)
#   full     = clinical + TMB, FGA, MSI
feat_sets <- list(
  clinical = c(pred_clinical, pred_technical),
  full     = c(pred_clinical, pred_technical, pred_genomic)
)



# Filling numeric NAs with medians from the fitting data only
impute_median <- function(tr, nw, feats) {
  for (v in feats) {
    if (is.numeric(tr[[v]]) && (anyNA(tr[[v]]) || anyNA(nw[[v]]))) {
      m <- median(tr[[v]], na.rm = TRUE)
      if (is.na(m)) m <- 0
      tr[[v]][is.na(tr[[v]])] <- m
      nw[[v]][is.na(nw[[v]])] <- m
    }
  }
  list(tr = tr, nw = nw)
}

# Numeric matrices with identical columns for fitting data (X) and new data (Xn).
# Factors become 0/1 columns (reference level dropped); columns constant in X are removed.
# `feature` maps each column back to its original feature (used to add up SHAP values).
make_mats <- function(tr, nw, feats) {
  pp    <- impute_median(tr, nw, feats)
  f     <- reformulate(paste0("`", feats, "`"))
  mm_tr <- model.matrix(f, data = pp$tr)
  mm_nw <- model.matrix(f, data = pp$nw)
  stopifnot(nrow(mm_tr) == nrow(tr), nrow(mm_nw) == nrow(nw), ncol(mm_tr) == ncol(mm_nw))
  assign <- attr(mm_tr, "assign")
  keep   <- assign != 0 & apply(mm_tr, 2, function(col) any(col != col[1]))
  X  <- mm_tr[, keep, drop = FALSE]
  Xn <- mm_nw[, keep, drop = FALSE]
  colnames(X) <- colnames(Xn) <- make.names(colnames(X), unique = TRUE)
  list(X = X, Xn = Xn, feature = feats[assign[keep]])
}

drop_missing_target <- function(tr, tgt) {
  col <- if (!is.null(tgt$y)) tgt$y else tgt$time
  tr[!is.na(tr[[col]]), ]
}

get_surv_y <- function(df, tgt) {
  list(time  = pmax(df[[tgt$time]], 0.01),
       event = as.integer(df[[tgt$event]] == tgt$cause))
}

# Metrics
auc_fn <- function(y, p) {                     # area under the ROC curve
  ok <- !is.na(y) & !is.na(p); y <- y[ok]; p <- p[ok]
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  (sum(rank(p)[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

ap_fn <- function(y, p) {                      # area under the precision-recall curve
  ok <- !is.na(y) & !is.na(p); y <- y[ok]; p <- p[ok]
  if (sum(y == 1) == 0) return(NA_real_)
  y <- y[order(p, decreasing = TRUE)]
  sum((cumsum(y) / seq_along(y))[y == 1]) / sum(y)
}

# AUROC inside each tumour type, averaged (weighted by size). Pooled AUROC is inflated
# because tumour type alone separates patients; this asks how well patients are
# ranked WITHIN the same tumour type.
within_auc <- function(y, p, type, min_n = 10) {
  per <- tibble(y = y, p = p, type = as.character(type)) %>%
    filter(!is.na(y), !is.na(p)) %>%
    group_by(type) %>%
    filter(sum(y == 1) >= min_n, sum(y == 0) >= min_n) %>%
    summarise(auc = auc_fn(y, p), n = n(), .groups = "drop")
  if (nrow(per) == 0) NA_real_ else weighted.mean(per$auc, per$n)
}

score_binary <- function(y, p, type) {
  ok <- !is.na(y) & !is.na(p)
  c(AUROC               = auc_fn(y, p),
    AUPRC               = ap_fn(y, p),
    Brier               = mean((p[ok] - y[ok])^2),
    `Within-type AUROC` = within_auc(y, p, type))
}

score_count <- function(y, mu) {
  ok <- !is.na(y) & !is.na(mu); y <- y[ok]; mu <- pmax(mu[ok], 1e-8)
  dev <- 2 * (ifelse(y > 0, y * log(y / mu), 0) - (y - mu))
  c(MAE                = mean(abs(y - mu)),
    RMSE               = sqrt(mean((y - mu)^2)),
    Spearman           = suppressWarnings(cor(y, mu, method = "spearman")),
    `Poisson deviance` = mean(dev))
}

cindex <- function(time, event, risk) {        # Harrell's C: higher risk = earlier event
  ok <- !is.na(time) & !is.na(event) & !is.na(risk)
  tt <- time[ok]; ee <- event[ok]; rr <- risk[ok]
  survival::concordance(survival::Surv(tt, ee) ~ rr, reverse = TRUE)$concordance
}

boot_ci <- function(stat_fun, i, B = n_boot) { # 95% bootstrap interval on test rows i
  vals <- replicate(B, stat_fun(i[sample.int(length(i), replace = TRUE)]))
  unname(quantile(vals, c(0.025, 0.975), na.rm = TRUE))
}

# XGBoost helpers (work with xgboost 1.x and 3.x)
xgb_best_iter <- function(bst) {
  b <- tryCatch(bst$best_iteration, error = function(e) NULL)
  if (is.null(b)) b <- attr(bst, "best_iteration")
  if (is.null(b)) b <- tryCatch(as.numeric(xgboost::xgb.attr(bst, "best_iteration")) + 1,
                                error = function(e) NULL)
  if (is.null(b) || length(b) == 0 || is.na(b[1])) b <- 300
  max(10L, as.integer(b[1]))
}

# Early stopping on an inner 15% split picks the number of trees,
# then the model is refitted on all fitting data with that number.
xgb_fit_predict <- function(X, label, Xn, objective, eval_metric, margin = FALSE) {
  params <- list(objective = objective, eval_metric = eval_metric, eta = 0.05, max_depth = 4,
                 subsample = 0.8, colsample_bytree = 0.8, min_child_weight = 5, nthread = n_threads)
  idx  <- sample(nrow(X), floor(0.15 * nrow(X)))
  dtr  <- xgboost::xgb.DMatrix(X[-idx, , drop = FALSE], label = label[-idx])
  dva  <- xgboost::xgb.DMatrix(X[idx, , drop = FALSE],  label = label[idx])
  args <- list(params = params, data = dtr, nrounds = 2000, early_stopping_rounds = 50, verbose = 0)
  ev   <- list(train = dtr, valid = dva)
  if ("evals" %in% names(formals(xgboost::xgb.train))) args$evals <- ev else args$watchlist <- ev
  n_best <- xgb_best_iter(do.call(xgboost::xgb.train, args))
  final  <- xgboost::xgb.train(params = params, data = xgboost::xgb.DMatrix(X, label = label),
                               nrounds = n_best, verbose = 0)
  list(model = final, pred = predict(final, xgboost::xgb.DMatrix(Xn), outputmargin = margin))
}

# Mean |SHAP| per ORIGINAL feature: the 0/1 columns of a factor (e.g. every tumour type) are added together first, which is valid because SHAP values are additive.
xgb_shap <- function(model, Xn, feature) {
  sh  <- predict(model, xgboost::xgb.DMatrix(Xn), predcontrib = TRUE)
  sh  <- sh[, seq_len(ncol(Xn)), drop = FALSE]          # drop the bias column (last)
  agg <- vapply(split(seq_along(feature), feature),
                function(j) rowSums(sh[, j, drop = FALSE]), numeric(nrow(sh)))
  if (is.null(dim(agg))) agg <- matrix(agg, nrow = 1, dimnames = list(NULL, names(agg)))
  tibble(feature = colnames(agg), mean_abs_shap = colMeans(abs(agg)))
}



# 3. MODELS
# Every model has the same signature (tr, nw, feats, tgt, shap) and returns one number per patient in nw: a probability (yes/no), an expected count, or a risk score (time to metastasis; higher = earlier metastasis).
# Yes/no targets
fit_logistic <- function(tr, nw, feats, tgt, shap = FALSE) {
  tr  <- drop_missing_target(tr, tgt)
  m   <- make_mats(tr, nw, feats)
  fit <- suppressWarnings(glm.fit(cbind(1, m$X), tr[[tgt$y]], family = binomial()))
  b   <- fit$coefficients; b[is.na(b)] <- 0
  as.numeric(plogis(cbind(1, m$Xn) %*% b))
}

fit_enet_bin <- function(tr, nw, feats, tgt, shap = FALSE) {
  tr <- drop_missing_target(tr, tgt)
  m  <- make_mats(tr, nw, feats)
  cv <- glmnet::cv.glmnet(m$X, tr[[tgt$y]], family = "binomial", alpha = 0.5, nfolds = 5)
  as.numeric(predict(cv, newx = m$Xn, s = "lambda.min", type = "response"))
}

fit_rf_bin <- function(tr, nw, feats, tgt, shap = FALSE) {
  tr <- drop_missing_target(tr, tgt)
  m  <- make_mats(tr, nw, feats)
  rf <- ranger::ranger(x = as.data.frame(m$X), y = factor(tr[[tgt$y]], levels = c(0, 1)),
                       probability = TRUE, num.trees = rf_trees, min.node.size = 10,
                       num.threads = n_threads, seed = split_seed)
  predict(rf, data = as.data.frame(m$Xn), num.threads = n_threads)$predictions[, "1"]
}

fit_xgb_bin <- function(tr, nw, feats, tgt, shap = FALSE) {
  tr  <- drop_missing_target(tr, tgt)
  m   <- make_mats(tr, nw, feats)
  r   <- xgb_fit_predict(m$X, tr[[tgt$y]], m$Xn, "binary:logistic", "logloss")
  out <- as.numeric(r$pred)
  if (shap) attr(out, "shap") <- xgb_shap(r$model, m$Xn, m$feature)
  out
}

# Count target
fit_poisson <- function(tr, nw, feats, tgt, shap = FALSE) {
  tr  <- drop_missing_target(tr, tgt)
  m   <- make_mats(tr, nw, feats)
  fit <- suppressWarnings(glm.fit(cbind(1, m$X), tr[[tgt$y]], family = poisson()))
  b   <- fit$coefficients; b[is.na(b)] <- 0
  as.numeric(exp(cbind(1, m$Xn) %*% b))
}

fit_negbin <- function(tr, nw, feats, tgt, shap = FALSE) {   # falls back to Poisson if it fails
  tr  <- drop_missing_target(tr, tgt)
  m   <- make_mats(tr, nw, feats)
  y   <- tr[[tgt$y]]
  X   <- m$X
  fit <- tryCatch(suppressWarnings(MASS::glm.nb(y ~ X)), error = function(e) NULL)
  if (is.null(fit)) return(fit_poisson(tr, nw, feats, tgt))
  b <- coef(fit); b[is.na(b)] <- 0
  as.numeric(exp(cbind(1, m$Xn) %*% b))
}

fit_rf_reg <- function(tr, nw, feats, tgt, shap = FALSE) {
  tr <- drop_missing_target(tr, tgt)
  m  <- make_mats(tr, nw, feats)
  rf <- ranger::ranger(x = as.data.frame(m$X), y = tr[[tgt$y]], num.trees = rf_trees,
                       min.node.size = 10, num.threads = n_threads, seed = split_seed)
  predict(rf, data = as.data.frame(m$Xn), num.threads = n_threads)$predictions
}

fit_xgb_count <- function(tr, nw, feats, tgt, shap = FALSE) {
  tr  <- drop_missing_target(tr, tgt)
  m   <- make_mats(tr, nw, feats)
  r   <- xgb_fit_predict(m$X, tr[[tgt$y]], m$Xn, "count:poisson", "poisson-nloglik")
  out <- as.numeric(r$pred)
  if (shap) attr(out, "shap") <- xgb_shap(r$model, m$Xn, m$feature)
  out
}

# Time to metastasis (cause-specific models: death counts as censoring)
fit_cox <- function(tr, nw, feats, tgt, shap = FALSE) {
  tr  <- drop_missing_target(tr, tgt)
  m   <- make_mats(tr, nw, feats)
  y   <- get_surv_y(tr, tgt)
  X   <- m$X
  fit <- suppressWarnings(survival::coxph(survival::Surv(y$time, y$event) ~ X, ties = "breslow"))
  b   <- coef(fit); b[is.na(b)] <- 0
  as.numeric(m$Xn %*% b)
}

fit_enet_cox <- function(tr, nw, feats, tgt, shap = FALSE) {
  tr <- drop_missing_target(tr, tgt)
  m  <- make_mats(tr, nw, feats)
  y  <- get_surv_y(tr, tgt)
  cv <- glmnet::cv.glmnet(m$X, cbind(time = y$time, status = y$event),
                          family = "cox", alpha = 0.5, nfolds = 5)
  as.numeric(predict(cv, newx = m$Xn, s = "lambda.min", type = "link"))
}

fit_rsf <- function(tr, nw, feats, tgt, shap = FALSE) {      # times rounded up to whole months
  tr <- drop_missing_target(tr, tgt)
  m  <- make_mats(tr, nw, feats)
  y  <- get_surv_y(tr, tgt)
  d  <- data.frame(rsf_time = pmax(ceiling(y$time), 1), rsf_status = y$event, m$X)
  rf <- ranger::ranger(dependent.variable.name = "rsf_time", status.variable.name = "rsf_status",
                       data = d, num.trees = rf_trees, min.node.size = 20,
                       num.threads = n_threads, seed = split_seed)
  rowSums(predict(rf, data = as.data.frame(m$Xn), num.threads = n_threads)$chf)
}

fit_xgb_cox <- function(tr, nw, feats, tgt, shap = FALSE) {
  tr    <- drop_missing_target(tr, tgt)
  m     <- make_mats(tr, nw, feats)
  y     <- get_surv_y(tr, tgt)
  label <- ifelse(y$event == 1, y$time, -y$time)               # negative time = censored
  r     <- xgb_fit_predict(m$X, label, m$Xn, "survival:cox", "cox-nloglik", margin = TRUE)
  out   <- as.numeric(r$pred)
  if (shap) attr(out, "shap") <- xgb_shap(r$model, m$Xn, m$feature)
  out
}

# Time to metastasis, competing risks: Fine-Gray (death as a competing event). Needs the event column coded 0 = censored, 1 = metastasis, 2 = death first.
fit_finegray <- function(tr, nw, feats, tgt, shap = FALSE) {
  tr <- drop_missing_target(tr, tgt)
  m  <- make_mats(tr, nw, feats)
  colnames(m$X) <- colnames(m$Xn) <- paste0("x", seq_len(ncol(m$X)))
  d  <- data.frame(fg_time   = pmax(tr[[tgt$time]], 0.01),
                   fg_status = factor(tr[[tgt$event]], levels = 0:2,
                                      labels = c("censor", "event", "competing")),
                   m$X)
  fg  <- survival::finegray(survival::Surv(fg_time, fg_status) ~ ., data = d, etype = "event")
  f   <- as.formula(paste("survival::Surv(fgstart, fgstop, fgstatus) ~",
                          paste(colnames(m$X), collapse = " + ")))
  fit <- suppressWarnings(survival::coxph(f, data = fg, weights = fgwt))
  b   <- coef(fit); b[is.na(b)] <- 0
  as.numeric(m$Xn %*% b)
}



# 4. ENGINE: cross-validation + test predictions for one model
# Training cohort patients get OUT-OF-FOLD predictions (fold k predicted by a model fitted on the other folds): these give the CV scores used to choose the best model.
# ALL test patients get predictions from a model fitted on every training cohort patient.
# Errors are caught and returned, so one failing model never stops the others.

run_model <- function(fit_fun, feats, tgt, cohort_col, shap = FALSE) {
  set.seed(split_seed)
  t0       <- Sys.time()
  pred     <- rep(NA_real_, nrow(md))
  shap_out <- NULL
  err      <- NA_character_
  ok <- tryCatch({
    for (k in seq_len(cv_folds)) {
      in_fit <- which(md$in_train == 1 & md$fold != k & md[[cohort_col]] == 1)
      idx    <- which(md$in_train == 1 & md$fold == k & md[[cohort_col]] == 1)
      pred[idx] <- as.numeric(fit_fun(md[in_fit, ], md[idx, ], feats, tgt))
    }
    in_fit    <- which(md$in_train == 1 & md[[cohort_col]] == 1)
    idx       <- which(md$in_train == 0)
    p         <- fit_fun(md[in_fit, ], md[idx, ], feats, tgt, shap = shap)
    pred[idx] <- as.numeric(p)
    shap_out  <- attr(p, "shap")
    TRUE
  }, error = function(e) {
    err <<- conditionMessage(e)
    FALSE
  })
  list(ok = ok, pred = pred, shap = shap_out, error = err,
       seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")))
}

# CV score = mean over the folds; test score = held-out test set
evaluate_model <- function(rows_ok, score_fun) {
  cv <- do.call(rbind, lapply(seq_len(cv_folds), function(k)
    score_fun(which(rows_ok & md$in_train == 1 & md$fold == k))))
  list(cv = colMeans(cv, na.rm = TRUE), test = score_fun(which(rows_ok & md$in_train == 0)))
}

metric_rows <- function(ev, ...) {
  # Evaluate the label arguments FIRST. Passing them straight into tibble() fails, because
  # makes a text column called task, `task_label = task$label` would read that column.
  info <- list(...)
  bind_rows(
    tibble(!!!info, split = "CV (train)", metric = names(ev$cv),   value = unname(ev$cv)),
    tibble(!!!info, split = "Test",       metric = names(ev$test), value = unname(ev$test))
  )
}



# 5. TARGETS AND MODELS

trop_train   <- md %>% filter(in_train == 1, in_tropism == 1)
organ_counts <- tibble(
  organ = organ_targets,
  yes   = map_dbl(organ_targets, ~ sum(trop_train[[.x]] == 1, na.rm = TRUE)),
  no    = map_dbl(organ_targets, ~ sum(trop_train[[.x]] == 0, na.rm = TRUE))
)
model_organs <- organ_counts %>% filter(yes >= min_organ_events, no >= min_organ_events) %>% pull(organ)

# Named list of targets
tasks <- list(
  any_met = list(id = "any_met", label = "Any distant metastasis", type = "binary",
                 cohort = "in_status_model", tgt = list(y = "any_dist_met")),
  burden  = list(id = "burden", label = "Number of metastatic sites", type = "count",
                 cohort = "in_status_model", tgt = list(y = "met_burden")),
  ttm     = list(id = "ttm", label = "Time to metastasis", type = "surv",
                 cohort = "in_prospective",
                 tgt = list(time = "ttm_months", event = "ttm_event", cause = 1))
)
for (o in model_organs) {
  short <- str_remove(o, "^met_")
  tasks[[paste0("organ_", short)]] <- list(id = paste0("organ_", short), label = short, type = "binary",
                                           cohort = "in_tropism", tgt = list(y = o), organ = o)
}
organ_task_ids <- paste0("organ_", str_remove(model_organs, "^met_"))

learners <- list(
  binary = list(
    list(name = "Logistic regression",    fit = fit_logistic,  set = "clinical"),
    list(name = "Logistic regression",    fit = fit_logistic,  set = "full"),
    list(name = "Elastic-net logistic",   fit = fit_enet_bin,  set = "full"),
    list(name = "Random forest",          fit = fit_rf_bin,    set = "full"),
    list(name = "XGBoost",                fit = fit_xgb_bin,   set = "clinical"),
    list(name = "XGBoost",                fit = fit_xgb_bin,   set = "full", shap = TRUE)
  ),
  count = list(
    list(name = "Poisson regression",     fit = fit_poisson,   set = "clinical"),
    list(name = "Poisson regression",     fit = fit_poisson,   set = "full"),
    list(name = "Negative binomial",      fit = fit_negbin,    set = "full"),
    list(name = "Random forest",          fit = fit_rf_reg,    set = "full"),
    list(name = "XGBoost (Poisson)",      fit = fit_xgb_count, set = "full", shap = TRUE)
  ),
  surv = list(
    list(name = "Cox (cause-specific)",   fit = fit_cox,       set = "clinical"),
    list(name = "Cox (cause-specific)",   fit = fit_cox,       set = "full"),
    list(name = "Fine-Gray",              fit = fit_finegray,  set = "full"),
    list(name = "Elastic-net Cox",        fit = fit_enet_cox,  set = "full"),
    list(name = "Random survival forest", fit = fit_rsf,       set = "full"),
    list(name = "XGBoost Cox",            fit = fit_xgb_cox,   set = "full", shap = TRUE)
  )
)
# Look models up by their label, e.g. learner_lookup$binary[["XGBoost [full]"]]
learner_lookup <- map(learners, function(ls) set_names(ls, map_chr(ls, ~ paste0(.x$name, " [", .x$set, "]"))))

primary_metric <- c(binary = "AUROC", count = "Poisson deviance", surv = "C-index")

make_scorer <- function(task, p) {
  force(p)
  if (task$type == "binary") {
    y <- md[[task$tgt$y]]
    list(all     = function(i) score_binary(y[i], p[i], md$tumor_type[i]),
         primary = function(i) auc_fn(y[i], p[i]))
  } else if (task$type == "count") {
    y <- md[[task$tgt$y]]
    list(all     = function(i) score_count(y[i], p[i]),
         primary = function(i) score_count(y[i], p[i])[["Poisson deviance"]])
  } else {
    tt <- md[[task$tgt$time]]
    ee <- as.integer(md[[task$tgt$event]] == task$tgt$cause)
    list(all     = function(i) c(`C-index` = cindex(tt[i], ee[i], p[i])),
         primary = function(i) cindex(tt[i], ee[i], p[i]))
  }
}

# Target descriptions and patient columns used by part 2
task_meta <- map_dfr(tasks, ~ tibble(
  task   = .x$id, task_label = .x$label, type = .x$type, cohort = .x$cohort,
  target = if (.x$type == "surv") .x$tgt$time else .x$tgt$y,
  event  = if (.x$type == "surv") .x$tgt$event else NA_character_,
  organ  = if (is.null(.x$organ)) NA_character_ else .x$organ))
patient_cols <- c("patient_id", "tumor_type", "age", "male", "in_train", "fold", "in_primary",
                  "in_status_model", "in_tropism", "in_prospective", "any_dist_met", "met_burden",
                  organ_targets, "ttm_months", "ttm_event")

message("Targets: ", paste(names(tasks), collapse = ", "))



# 6. RUN EACH MODEL SEPARATELY
# run_one() fits ONE model on ONE target, scores it, prints a one-line summary and saves everything to model_outputs/runs/<target>__<model>.rds (overwriting any earlier run).

runs <- list()   

run_file_name <- function(task_id, model_label) {
  paste0(task_id, "__", gsub("[^A-Za-z0-9]+", "_", model_label), ".rds")
}

run_one <- function(task_id, model_label) {
  task <- tasks[[task_id]]
  if (is.null(task)) stop("Unknown target '", task_id, "'. Choose from: ", paste(names(tasks), collapse = ", "))
  L <- learner_lookup[[task$type]][[model_label]]
  if (is.null(L)) stop("Unknown model '", model_label, "' for ", task_id, ". Choose from: ",
                       paste(names(learner_lookup[[task$type]]), collapse = ", "))

  fit <- run_model(L$fit, feat_sets[[L$set]], task$tgt, task$cohort, shap = isTRUE(L$shap))
  out <- list(task = task_id, task_label = task$label, type = task$type, cohort = task$cohort,
              model = model_label, learner = L$name, features = L$set,
              status = if (fit$ok) "ok" else "failed", error = fit$error, seconds = fit$seconds,
              pred = fit$pred, shap = fit$shap, metrics = NULL)

  if (fit$ok) {
    pm <- primary_metric[[task$type]]
    metric_error <- tryCatch({
      target_col <- if (task$type == "surv") task$tgt$time else task$tgt$y
      rows_ok    <- md[[task$cohort]] == 1 & !is.na(md[[target_col]])
      sc <- make_scorer(task, fit$pred)
      ev <- evaluate_model(rows_ok, sc$all)
      ci <- boot_ci(sc$primary, which(rows_ok & md$in_train == 0))
      out$metrics <- metric_rows(ev, task = task_id, task_label = task$label, type = task$type,
                                 model = model_label, learner = L$name, features = L$set) %>%
        mutate(ci_low  = if_else(split == "Test" & metric == pm, ci[1], NA_real_),
               ci_high = if_else(split == "Test" & metric == pm, ci[2], NA_real_))
      message(sprintf("%-14s %-34s ok %6.1f s | CV %s %.3f | test %.3f [%.3f-%.3f]",
                      task_id, model_label, fit$seconds, pm, ev$cv[[pm]], ev$test[[pm]], ci[1], ci[2]))
      NA_character_
    }, error = function(e) conditionMessage(e))
    if (!is.na(metric_error)) {
      out$status <- "failed"
      out$error  <- paste("scoring:", metric_error)
    }
  }
  if (out$status == "failed") {
    message(sprintf("%-14s %-34s FAILED: %s", task_id, model_label, out$error))
  }

  saveRDS(out, file.path(run_dir, run_file_name(task_id, model_label)))
  runs[[paste(task_id, model_label, sep = " | ")]] <<- out
  invisible(out)
}


# ---- A. Any distant metastasis ----
run_one("any_met", "Logistic regression [clinical]")
run_one("any_met", "Logistic regression [full]")
run_one("any_met", "Elastic-net logistic [full]")
run_one("any_met", "Random forest [full]")
run_one("any_met", "XGBoost [clinical]")
run_one("any_met", "XGBoost [full]")

# ---- B. Number of metastatic sites ----
run_one("burden", "Poisson regression [clinical]")
run_one("burden", "Poisson regression [full]")
run_one("burden", "Negative binomial [full]")
run_one("burden", "Random forest [full]")
run_one("burden", "XGBoost (Poisson) [full]")

# ---- C. Time to metastasis ----
run_one("ttm", "Cox (cause-specific) [clinical]")
run_one("ttm", "Cox (cause-specific) [full]")
run_one("ttm", "Fine-Gray [full]")
run_one("ttm", "Elastic-net Cox [full]")
run_one("ttm", "Random survival forest [full]")
run_one("ttm", "XGBoost Cox [full]")

# ---- D. Organ tropism: the same six models for every organ with enough patients ----
message("Organs: ", paste(organ_task_ids, collapse = ", "))
for (organ_task in organ_task_ids) {
  run_one(organ_task, "Logistic regression [clinical]")
  run_one(organ_task, "Logistic regression [full]")
  run_one(organ_task, "Elastic-net logistic [full]")
  run_one(organ_task, "Random forest [full]")
  run_one(organ_task, "XGBoost [clinical]")
  run_one(organ_task, "XGBoost [full]")
}



# 7. SUMMARY OF THIS SESSION'S RUNS

message(sum(map_chr(runs, "status") == "ok"), " of ", length(runs), " models ran successfully. ",
        "Saved in ", run_dir, ". Part 2 below makes the tables and figures.")


# =====================================================================================
#  PART 2: TABLES AND FIGURES
#
#  Figures (model_outputs/figures/)
#    A. How accurate is each model? V02  all metrics, any metastasis / sites / time to metastasis
#                                   V03  organ models: AUROC and within-type AUROC
#                                   V04  does genomic data help?
#    B. Any distant metastasis      V05  ROC curves (all models)
#                                   V06  precision-recall curves (all models)
#                                   V07  predicted probabilities for patients with vs without metastasis
#                                   V08  calibration: predicted vs observed (all models)
#                                   V09  confusion matrix at a CV-chosen threshold (accuracy, sensitivity...)
#                                   V10  AUROC inside each tumour type
#    C. Organ tropism               V11  ROC curve per organ (best model)
#                                   V12  predicted vs observed organ rates per tumour type
#                                   V13  sensitivity / specificity / PPV / NPV per organ
#    D. Number of sites             V14  predicted vs observed number of sites
#    E. Time to metastasis          V15  cumulative incidence by predicted risk group
#    F. What drives predictions     V16  SHAP importance (main targets)
#                                   V17  SHAP importance across organs
#    G. What the output looks like  V18  predicted organ-by-organ risk for example patients
#
#  Tables (model_outputs/)
#    metastasis_model_comparison.csv, best_models.csv, genomic_gain.csv,
#    threshold_metrics.csv, any_met_auroc_by_type.csv, metastasis_predictions_test.csv
# =====================================================================================



# 8. LOAD EVERY SAVED MODEL RUN
# Reads all files in model_outputs/runs/, including models re-run on their own later.

theme_set(
  theme_minimal(base_size = 11) +
    theme(plot.title = element_text(face = "bold"), legend.position = "top",
          panel.grid.minor = element_blank())
)
save_fig <- function(p, name, w = 10, h = 6) {
  print(p)
  ggsave(file.path(fig_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 200, bg = "white")
}

patients <- md %>% select(all_of(patient_cols))

run_files         <- list.files(run_dir, pattern = "__", full.names = TRUE)   # one file per model run
saved_runs        <- map(run_files, readRDS)
names(saved_runs) <- map_chr(saved_runs, ~ paste(.x$task, .x$model, sep = " | "))
ok_runs           <- keep(saved_runs, ~ .x$status == "ok")

message(length(ok_runs), " of ", length(saved_runs), " saved model runs are usable.")
if (length(ok_runs) == 0) {
  stop("No model finished successfully: see the FAILED lines printed while section 6 ran.")
}

results <- bind_rows(map(ok_runs, "metrics"))
write_csv(results, file.path(out_dir, "metastasis_model_comparison.csv"))

model_levels <- unique(unlist(map(learner_lookup, names)))   # the order models were defined in
pred_of  <- function(task, model) ok_runs[[paste(task, model, sep = " | ")]]$pred
has_task <- function(task) task %in% results$task



# 9. PLOTTING HELPERS (auc_fn and boot_ci come from section 2)

roc_points <- function(y, p) {                 # one point per threshold, highest first
  ok <- !is.na(y) & !is.na(p); y <- y[ok]; p <- p[ok]
  y  <- y[order(p, decreasing = TRUE)]
  tibble(fpr = c(0, cumsum(y == 0) / sum(y == 0)),
         tpr = c(0, cumsum(y == 1) / sum(y == 1)))
}

pr_points <- function(y, p) {
  ok <- !is.na(y) & !is.na(p); y <- y[ok]; p <- p[ok]
  y  <- y[order(p, decreasing = TRUE)]
  tp <- cumsum(y == 1)
  tibble(recall = tp / sum(y == 1), precision = tp / seq_along(y))
}

# Threshold that maximises sensitivity + specificity (Youden's J), chosen on TRAINING
# out-of-fold predictions so the test set plays no part in it
youden <- function(y, p) {
  ok   <- !is.na(y) & !is.na(p); y <- y[ok]; p <- p[ok]
  cand <- unique(quantile(p, seq(0.01, 0.99, by = 0.01)))
  j    <- vapply(cand, function(t) mean(p[y == 1] >= t) + mean(p[y == 0] < t) - 1, numeric(1))
  unname(cand[which.max(j)])
}

confusion <- function(y, p, thr) {
  ok <- !is.na(y) & !is.na(p); y <- y[ok]; yes <- p[ok] >= thr
  tp <- sum(yes & y == 1); fp <- sum(yes & y == 0); tn <- sum(!yes & y == 0); fn <- sum(!yes & y == 1)
  tibble(threshold = thr, TP = tp, FP = fp, TN = tn, FN = fn,
         sensitivity = tp / (tp + fn), specificity = tn / (tn + fp),
         PPV = tp / (tp + fp), NPV = tn / (tn + fn),
         accuracy = (tp + tn) / length(y),
         majority_baseline = max(mean(y), 1 - mean(y)))   # accuracy of always guessing the commoner answer
}

# Row indices of a target's cohort in the training or test set
rows_of <- function(task, set = c("test", "train")) {
  set  <- match.arg(set)
  meta <- task_meta[task_meta$task == task, ]
  which(patients[[meta$cohort]] == 1 & !is.na(patients[[meta$target]]) &
          patients$in_train == as.integer(set == "train"))
}



# 10. BEST MODEL PER TARGET (chosen on CV) AND GENOMIC GAIN

higher_better  <- c(binary = TRUE,    count = FALSE,              surv = TRUE)

best <- results %>%
  filter(split == "CV (train)", metric == primary_metric[type]) %>%
  mutate(score = if_else(higher_better[type], value, -value)) %>%
  group_by(task) %>%
  slice_max(score, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(task, task_label, model, metric, cv_value = value) %>%
  left_join(results %>% filter(split == "Test") %>%
              select(task, model, metric, test_value = value, ci_low, ci_high),
            by = c("task", "model", "metric")) %>%
  left_join(task_meta %>% select(task, type, cohort, target, organ), by = "task")
write_csv(best, file.path(out_dir, "best_models.csv"))
best_model_of <- function(task) best$model[best$task == task]

message("\nBest model per target (chosen on CV; test value for reporting only):")
print(best %>% select(task_label, model, metric, cv_value, test_value, ci_low, ci_high), n = Inf)

gain <- map_dfr(task_meta$task[task_meta$type == "binary"], function(t) {
  y <- patients[[task_meta$target[task_meta$task == t]]]
  i <- rows_of(t, "test")
  map_dfr(c("Logistic regression", "XGBoost"), function(lr) {
    pf <- pred_of(t, paste0(lr, " [full]"))
    pc <- pred_of(t, paste0(lr, " [clinical]"))
    if (is.null(pf) || is.null(pc)) return(NULL)
    diff_fun <- function(j) auc_fn(y[j], pf[j]) - auc_fn(y[j], pc[j])
    ci <- boot_ci(diff_fun, i)
    tibble(task = t, task_label = task_meta$task_label[task_meta$task == t], learner = lr,
           auroc_clinical = auc_fn(y[i], pc[i]), auroc_full = auc_fn(y[i], pf[i]),
           gain = diff_fun(i), ci_low = ci[1], ci_high = ci[2])
  })
})
write_csv(gain, file.path(out_dir, "genomic_gain.csv"))



# 11. A. HOW ACCURATE IS EACH MODEL?

plot_metrics <- function(task_id, title, file, h = 5) {
  d <- results %>%
    filter(task == task_id) %>%
    mutate(model = factor(model, levels = rev(intersect(model_levels, model))))
  if (nrow(d) == 0) return(invisible(NULL))
  p <- ggplot(d, aes(value, model, colour = split)) +
    geom_errorbar(aes(xmin = ci_low, xmax = ci_high), width = 0.3, na.rm = TRUE) +
    geom_point(size = 2.6) +
    facet_wrap(~ metric, scales = "free_x", nrow = 1) +
    scale_colour_manual(values = c("CV (train)" = "grey55", "Test" = "#E4572E"), name = NULL) +
    labs(title = title,
         subtitle = paste0("Grey = mean over ", cv_folds, " CV folds (training set); red = held-out test set ",
                           "(bar = 95% bootstrap CI on the main metric). Best model is chosen on grey, never on red."),
         x = NULL, y = NULL)
  save_fig(p, file, 14, h)
}
plot_metrics("any_met", "V02a. Any distant metastasis: every metric for every model", "V02a_any_met_metrics")
plot_metrics("burden",  "V02b. Number of sites: every metric (lower MAE / RMSE / deviance = better)",
             "V02b_burden_metrics")
plot_metrics("ttm",     "V02c. Time to metastasis: C-index (death treated as censoring)",
             "V02c_ttm_metrics", h = 4.5)

organ_res <- results %>%
  filter(str_starts(task, "organ_"), split == "Test", metric %in% c("AUROC", "Within-type AUROC"))
if (nrow(organ_res) > 0) {
  p <- organ_res %>%
    mutate(model = factor(model, levels = intersect(model_levels, model))) %>%
    ggplot(aes(model, fct_reorder(task_label, value), fill = value)) +
    geom_tile(colour = "white") +
    geom_text(aes(label = sprintf("%.2f", value)), size = 2.7) +
    facet_wrap(~ metric) +
    scale_fill_gradient(low = "white", high = "#E4572E", limits = c(0.5, NA),
                        oob = scales::squish, name = "AUROC") +
    labs(title = "V03. Organ tropism: which organ will a metastatic tumour reach? (test set)",
         subtitle = "Within-type AUROC ranks patients inside the same tumour type, so knowing the tumour type alone cannot score well.",
         x = NULL, y = NULL) +
    theme(axis.text.x = element_text(angle = 35, hjust = 1), panel.grid = element_blank(),
          legend.position = "right")
  save_fig(p, "V03_organ_auroc", 14, 0.35 * n_distinct(organ_res$task) + 3)
}

if (nrow(gain) > 0) {
  p <- ggplot(gain, aes(gain, fct_reorder(task_label, gain), colour = learner)) +
    geom_vline(xintercept = 0, linetype = 2) +
    geom_pointrange(aes(xmin = ci_low, xmax = ci_high), position = position_dodge(width = 0.5)) +
    scale_colour_manual(values = c("Logistic regression" = "#2E86DE", "XGBoost" = "#E4572E"), name = NULL) +
    labs(title = "V04. Does genomic data improve prediction beyond clinical data?",
         subtitle = "Test AUROC [clinical + genomic] minus [clinical only], paired bootstrap 95% CI. Right of the dashed line = genomics helps.",
         x = "AUROC gain", y = NULL)
  save_fig(p, "V04_genomic_gain", 11, 0.3 * nrow(gain) + 2.5)
}



# 12. B. ANY DISTANT METASTASIS: what the predictions look like

if (has_task("any_met")) {
  y_any      <- patients$any_dist_met
  te_any     <- rows_of("any_met", "test")
  tr_any     <- rows_of("any_met", "train")
  any_models <- intersect(model_levels, unique(results$model[results$task == "any_met"]))
  bm_any     <- best_model_of("any_met")
  p_best     <- pred_of("any_met", bm_any)

  # V05 ROC curves
  roc_df <- map_dfr(any_models, function(m) {
    p <- pred_of("any_met", m)
    roc_points(y_any[te_any], p[te_any]) %>%
      mutate(model = sprintf("%s  (AUROC %.3f)", m, auc_fn(y_any[te_any], p[te_any])))
  })
  p <- ggplot(roc_df, aes(fpr, tpr, colour = model)) +
    geom_abline(linetype = 2, colour = "grey60") +
    geom_path(linewidth = 0.7) +
    coord_equal() +
    labs(title = "V05. ROC curves: any distant metastasis (test set)",
         subtitle = "Higher and further left = better. The dashed line is random guessing (AUROC 0.5).",
         x = "False positive rate (1 - specificity)", y = "True positive rate (sensitivity)", colour = NULL) +
    theme(legend.position = "right")
  save_fig(p, "V05_any_met_roc", 11, 6.5)

  # V06 precision-recall curves
  prevalence <- mean(y_any[te_any])
  pr_df <- map_dfr(any_models, function(m) {
    p <- pred_of("any_met", m)
    pr_points(y_any[te_any], p[te_any]) %>% mutate(model = m)
  })
  p <- ggplot(pr_df, aes(recall, precision, colour = model)) +
    geom_hline(yintercept = prevalence, linetype = 2, colour = "grey60") +
    geom_path(linewidth = 0.7) +
    coord_cartesian(ylim = c(0, 1)) +
    labs(title = "V06. Precision-recall curves: any distant metastasis (test set)",
         subtitle = sprintf("Dashed line = %.0f%% of test patients metastasised (what random guessing achieves).", 100 * prevalence),
         x = "Recall (sensitivity)", y = "Precision (PPV)", colour = NULL) +
    theme(legend.position = "right")
  save_fig(p, "V06_any_met_pr", 11, 6)

  # V07 predicted probabilities by actual outcome (best model)
  thr_any <- youden(y_any[tr_any], p_best[tr_any])
  p <- tibble(p = p_best[te_any],
              outcome = if_else(y_any[te_any] == 1, "Did metastasise", "Did not metastasise")) %>%
    ggplot(aes(p, fill = outcome)) +
    geom_histogram(bins = 40, position = "identity", alpha = 0.55) +
    geom_vline(xintercept = thr_any, linetype = 2) +
    scale_x_continuous(labels = scales::percent) +
    scale_fill_manual(values = c("Did metastasise" = "#E4572E", "Did not metastasise" = "#2E86DE"), name = NULL) +
    labs(title = paste("V07. Predicted probability of metastasis:", bm_any, "(test set)"),
         subtitle = sprintf("The less the two colours overlap, the better the model separates patients. Dashed line = threshold %.2f (chosen on training CV).", thr_any),
         x = "Predicted probability of any distant metastasis", y = "Patients")
  save_fig(p, "V07_any_met_prob_distribution", 11, 5.5)

  # V08 calibration curves (all models)
  cal_df <- map_dfr(any_models, function(m) {
    tibble(p = pred_of("any_met", m)[te_any], y = y_any[te_any]) %>%
      mutate(bin = ntile(p, 10)) %>%
      group_by(bin) %>%
      summarise(pred = mean(p), obs = mean(y), n = n(), .groups = "drop") %>%
      mutate(model = factor(m, levels = any_models))
  })
  p <- ggplot(cal_df, aes(pred, obs)) +
    geom_abline(linetype = 2, colour = "grey60") +
    geom_line(colour = "#E4572E") +
    geom_point(colour = "#E4572E", size = 1.8) +
    facet_wrap(~ model) +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    scale_x_continuous(labels = scales::percent) +
    scale_y_continuous(labels = scales::percent) +
    labs(title = "V08. Calibration: when a model says 70%, do 70% of those patients metastasise? (test set)",
         subtitle = "Each point = one tenth of patients. On the dashed line = predicted probabilities can be taken at face value.",
         x = "Predicted probability", y = "Observed share with metastasis")
  save_fig(p, "V08_any_met_calibration", 12, 8)

  # V10 AUROC inside each tumour type (best model)
  type_auc <- map_dfr(unique(as.character(patients$tumor_type[te_any])), function(tt) {
    j <- te_any[as.character(patients$tumor_type[te_any]) == tt]
    y <- y_any[j]
    if (sum(y == 1) < 10 || sum(y == 0) < 10) return(NULL)
    ci <- boot_ci(function(k) auc_fn(y_any[k], p_best[k]), j)
    tibble(tumor_type = tt, n = length(j), metastasised = mean(y),
           auroc = auc_fn(y, p_best[j]), ci_low = ci[1], ci_high = ci[2])
  })
  write_csv(type_auc, file.path(out_dir, "any_met_auroc_by_type.csv"))
  if (nrow(type_auc) > 0) {
    p <- ggplot(type_auc, aes(auroc, fct_reorder(tumor_type, auroc))) +
      geom_vline(xintercept = 0.5, linetype = 2, colour = "grey50") +
      geom_pointrange(aes(xmin = ci_low, xmax = ci_high), colour = "#E4572E") +
      geom_text(aes(x = 1.02, label = sprintf("n=%d, %.0f%% met", n, 100 * metastasised)),
                hjust = 0, size = 2.8, colour = "grey40") +
      scale_x_continuous(limits = c(0.3, 1.2), breaks = seq(0.3, 1, 0.1)) +
      labs(title = paste("V10. How well", bm_any, "ranks patients inside each tumour type (test set)"),
           subtitle = "AUROC with 95% bootstrap CI. Near 0.5 = within that type, the model cannot tell who will metastasise.",
           x = "AUROC within tumour type", y = NULL)
    save_fig(p, "V10_any_met_auroc_by_type", 11, 0.3 * nrow(type_auc) + 2)
  }
}



# 13. THRESHOLD METRICS (accuracy, sensitivity, specificity, PPV, NPV) FOR EVERY YES/NO TARGET
# Threshold chosen on training CV predictions of the best model, then applied to the test set.

binary_best <- best %>% filter(type == "binary")
threshold_tbl <- map_dfr(seq_len(nrow(binary_best)), function(r) {
  t  <- binary_best$task[r]
  y  <- patients[[binary_best$target[r]]]
  p  <- pred_of(t, binary_best$model[r])
  tr <- rows_of(t, "train"); te <- rows_of(t, "test")
  confusion(y[te], p[te], youden(y[tr], p[tr])) %>%
    mutate(task = t, task_label = binary_best$task_label[r], model = binary_best$model[r], .before = 1)
})
write_csv(threshold_tbl, file.path(out_dir, "threshold_metrics.csv"))

# V09 confusion matrix for any distant metastasis
cm <- threshold_tbl %>% filter(task == "any_met")
if (nrow(cm) == 1) {
  tiles <- tibble(actual    = c("Metastasis", "Metastasis", "No metastasis", "No metastasis"),
                  predicted = c("Metastasis", "No metastasis", "Metastasis", "No metastasis"),
                  n         = c(cm$TP, cm$FN, cm$FP, cm$TN),
                  correct   = c(TRUE, FALSE, FALSE, TRUE)) %>%
    mutate(label = paste0(scales::comma(n), "\n", scales::percent(n / sum(n), 0.1)))
  p <- ggplot(tiles, aes(predicted, fct_rev(actual), fill = correct)) +
    geom_tile(colour = "white", linewidth = 1) +
    geom_text(aes(label = label), size = 5) +
    scale_fill_manual(values = c(`TRUE` = "#BFE3C0", `FALSE` = "#F4C7C3"), guide = "none") +
    labs(title = paste("V09. Confusion matrix:", cm$model, "(any distant metastasis, test set)"),
         subtitle = sprintf(paste0("Threshold %.2f chosen on training CV. Sensitivity %.0f%%, specificity %.0f%%, PPV %.0f%%, NPV %.0f%%.\n",
                                   "Accuracy %.0f%%, compared with %.0f%% for always guessing the more common answer."),
                            cm$threshold, 100 * cm$sensitivity, 100 * cm$specificity, 100 * cm$PPV,
                            100 * cm$NPV, 100 * cm$accuracy, 100 * cm$majority_baseline),
         x = "Model predicted", y = "What actually happened")
  save_fig(p, "V09_any_met_confusion", 9, 6)
}



# 14. C. ORGAN TROPISM

organ_best <- best %>% filter(!is.na(organ))
if (nrow(organ_best) > 0) {

  # V11 ROC curve per organ (best model)
  roc_org <- map_dfr(seq_len(nrow(organ_best)), function(r) {
    t <- organ_best$task[r]; y <- patients[[organ_best$target[r]]]
    i <- rows_of(t, "test"); p <- pred_of(t, organ_best$model[r])
    roc_points(y[i], p[i]) %>%
      mutate(organ = sprintf("%s (AUROC %.2f)", organ_best$task_label[r], auc_fn(y[i], p[i])))
  })
  p <- ggplot(roc_org, aes(fpr, tpr)) +
    geom_abline(linetype = 2, colour = "grey60") +
    geom_path(colour = "#E4572E", linewidth = 0.7) +
    facet_wrap(~ organ) +
    coord_equal() +
    labs(title = "V11. ROC curve per organ, best model for each (metastatic patients, test set)",
         x = "False positive rate", y = "True positive rate")
  save_fig(p, "V11_organ_roc", 12, 9)

  # V12 predicted vs observed organ rates for each tumour type
  org_cal <- map_dfr(seq_len(nrow(organ_best)), function(r) {
    t <- organ_best$task[r]; y <- patients[[organ_best$target[r]]]
    i <- rows_of(t, "test"); p <- pred_of(t, organ_best$model[r])
    tibble(organ = organ_best$task_label[r], tumor_type = as.character(patients$tumor_type[i]),
           y = y[i], p = p[i]) %>%
      group_by(organ, tumor_type) %>%
      summarise(observed = mean(y), predicted = mean(p), n = n(), .groups = "drop")
  })
  p <- ggplot(org_cal %>% filter(n >= 20), aes(observed, predicted)) +
    geom_abline(linetype = 2, colour = "grey60") +
    geom_point(aes(size = n), colour = "#E4572E", alpha = 0.6) +
    facet_wrap(~ organ) +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    scale_x_continuous(labels = scales::percent) +
    scale_y_continuous(labels = scales::percent) +
    labs(title = "V12. Has each organ model learned each tumour type's spread pattern? (test set)",
         subtitle = "One point = one tumour type (20+ metastatic test patients). On the dashed line = predicted organ rate matches the observed rate.",
         x = "Observed share reaching the organ", y = "Average predicted probability", size = "Patients")
  save_fig(p, "V12_organ_pred_vs_obs", 12, 9)

  # V13 threshold metrics per organ
  org_thr <- threshold_tbl %>% filter(str_starts(task, "organ_"))
  if (nrow(org_thr) > 0) {
    p <- org_thr %>%
      select(task_label, sensitivity, specificity, PPV, NPV) %>%
      pivot_longer(-task_label, names_to = "metric", values_to = "value") %>%
      mutate(metric = factor(metric, levels = c("sensitivity", "specificity", "PPV", "NPV"))) %>%
      ggplot(aes(value, fct_reorder(task_label, value, .fun = max))) +
      geom_col(fill = "#7B2CBF", width = 0.7) +
      geom_text(aes(label = scales::percent(value, 1)), hjust = -0.1, size = 2.7) +
      facet_wrap(~ metric, nrow = 1) +
      scale_x_continuous(labels = scales::percent, limits = c(0, 1.15), breaks = c(0, 0.5, 1)) +
      labs(title = "V13. Organ models as yes/no predictions (best model, CV-chosen threshold, test set)",
           subtitle = "Sensitivity = share of real organ metastases caught; PPV = share of 'yes' predictions that were right.",
           x = NULL, y = NULL)
    save_fig(p, "V13_organ_thresholds", 14, 0.3 * nrow(org_thr) + 2.5)
  }
}



# 15. D. NUMBER OF METASTATIC SITES

if (has_task("burden")) {
  bm_b <- best_model_of("burden")
  i    <- rows_of("burden", "test")
  mu   <- pred_of("burden", bm_b)[i]
  yb   <- patients$met_burden[i]
  site_labels <- c(as.character(0:7), "8+")

  p_a <- tibble(observed = factor(pmin(yb, 8), levels = 0:8, labels = site_labels), predicted = mu) %>%
    ggplot(aes(observed, predicted)) +
    geom_boxplot(fill = "#F4A259", outlier.size = 0.5) +
    labs(title = "Predicted vs actual number of sites",
         subtitle = "Rising boxes = the model orders patients correctly.",
         x = "Actual number of metastatic sites", y = "Predicted (expected) number")

  dist <- tibble(k = 0:8, label = factor(site_labels, levels = site_labels)) %>%
    mutate(Observed  = map_dbl(k, ~ if (.x < 8) mean(yb == .x) else mean(yb >= 8)),
           Predicted = map_dbl(k, ~ if (.x < 8) mean(dpois(.x, mu)) else mean(1 - ppois(7, mu)))) %>%
    pivot_longer(c(Observed, Predicted), names_to = "source", values_to = "share")
  p_b <- ggplot(dist, aes(label, share, fill = source)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.75) +
    scale_y_continuous(labels = scales::percent) +
    scale_fill_manual(values = c(Observed = "grey45", Predicted = "#F4A259"), name = NULL) +
    labs(title = "Share of patients with each number of sites",
         subtitle = "Predicted shares assume a Poisson spread around each patient's prediction.",
         x = "Number of metastatic sites", y = "Share of test patients")

  p <- (p_a + p_b) + plot_annotation(title = paste("V14. Number of metastatic sites:", bm_b, "(test set)"))
  save_fig(p, "V14_burden_pred_vs_obs", 14, 5.5)
}



# 16. E. TIME TO METASTASIS

if (has_task("ttm")) {
  bm_t <- best_model_of("ttm")
  p    <- pred_of("ttm", bm_t)
  tr   <- rows_of("ttm", "train"); te <- rows_of("ttm", "test")
  cuts <- unique(quantile(p[tr], c(1/3, 2/3), na.rm = TRUE))   # risk groups defined on training patients
  grp_labels <- c("Low predicted risk", "Middle predicted risk", "High predicted risk")[seq_len(length(cuts) + 1)]
  d <- tibble(time   = pmax(patients$ttm_months[te], 0.01),
              status = factor(patients$ttm_event[te], levels = 0:2, labels = c("censor", "metastasis", "death")),
              group  = cut(p[te], breaks = c(-Inf, cuts, Inf), labels = grp_labels))

  # Aalen-Johansen cumulative incidence of metastasis, with death as a competing event
  cif <- tryCatch({
    fit <- survfit(Surv(time, status) ~ group, data = d)
    tibble(time  = fit$time,
           cif   = fit$pstate[, which(fit$states == "metastasis")],
           group = str_remove(rep(names(fit$strata), fit$strata), "^group="))
  }, error = function(e) { message("Cumulative incidence failed: ", conditionMessage(e)); NULL })

  if (!is.null(cif)) {
    cif <- bind_rows(tibble(group = unique(cif$group), time = 0, cif = 0), cif) %>% arrange(group, time)   # group first: see metric_rows()
    p <- ggplot(cif, aes(time, cif, colour = group)) +
      geom_step(linewidth = 0.9) +
      coord_cartesian(xlim = c(0, 60)) +
      scale_x_continuous(breaks = seq(0, 60, 12)) +
      scale_y_continuous(labels = scales::percent) +
      scale_colour_manual(values = c("Low predicted risk" = "#2E86DE", "Middle predicted risk" = "#F4A259",
                                     "High predicted risk" = "#E4572E"), name = NULL) +
      labs(title = paste("V15. Who actually developed metastasis, by predicted risk:", bm_t, "(test set)"),
           subtitle = "Patients with no metastasis at sequencing, split into thirds of predicted risk (cut-offs from training).\nCumulative incidence accounts for death as a competing event. Wider gaps = better forecasts.",
           x = "Months from sequencing", y = "Share who developed metastasis")
    save_fig(p, "V15_ttm_cumulative_incidence", 11, 6)
  }
}



# 17. F. WHAT DRIVES THE PREDICTIONS (SHAP, XGBoost [full] models)

shap_runs <- keep(ok_runs, ~ !is.null(.x$shap))
shap_all  <- map_dfr(shap_runs, ~ .x$shap %>% mutate(task = .x$task))

main_shap <- shap_all %>% filter(task %in% c("any_met", "burden", "ttm"))
if (nrow(main_shap) > 0) {
  p <- main_shap %>%
    mutate(task = recode(task, any_met = "Any metastasis", burden = "Number of sites",
                         ttm = "Time to metastasis")) %>%
    ggplot(aes(mean_abs_shap, reorder(paste(feature, task, sep = "___"), mean_abs_shap))) +
    geom_col(fill = "#2E86DE", width = 0.7) +
    facet_wrap(~ task, scales = "free") +
    scale_y_discrete(labels = function(x) str_remove(x, "___.*$")) +
    labs(title = "V16. Which features drive the XGBoost predictions? (mean |SHAP|, test set)",
         subtitle = "Longer bar = the feature moves predictions more. All tumour-type columns are added together into one feature.",
         x = "Mean |SHAP| (model output scale)", y = NULL)
  save_fig(p, "V16_shap_main", 14, 5.5)
}

organ_shap <- shap_all %>% filter(str_starts(task, "organ_"))
if (nrow(organ_shap) > 0) {
  p <- organ_shap %>%
    group_by(task) %>%
    mutate(share = mean_abs_shap / sum(mean_abs_shap), organ = str_remove(task, "^organ_")) %>%
    ungroup() %>%
    ggplot(aes(organ, fct_reorder(feature, share), fill = share)) +
    geom_tile(colour = "white") +
    geom_text(aes(label = round(100 * share)), size = 2.7) +
    scale_fill_gradient(low = "white", high = "#7B2CBF", labels = scales::percent, name = "Share") +
    labs(title = "V17. What drives each organ model? (XGBoost [full], % of each model's total mean |SHAP|)",
         subtitle = "Genomic rows (fga, tmb_log, msi_status) show where biology adds to tumour type.",
         x = NULL, y = NULL) +
    theme(axis.text.x = element_text(angle = 35, hjust = 1), panel.grid = element_blank(),
          legend.position = "right")
  save_fig(p, "V17_shap_organs", 12, 6)
}



# 18. G. WHAT THE OUTPUT LOOKS LIKE FOR ONE PATIENT
# For each test patient with a primary tumour, using the best model per target:
#   p_any_met            chance of any distant metastasis
#   expected_sites       expected number of metastatic sites
#   ttm_risk_percentile  time-to-metastasis risk compared with other test patients (0-1)
#   p_<organ>_given_met  chance of that organ IF the tumour spreads
#   p_<organ>            overall chance = p_any_met x p_<organ>_given_met

test_rows <- which(patients$in_train == 0 & patients$in_primary == 1)
pred_out  <- patients[test_rows, ] %>% select(patient_id, tumor_type, age, male, any_dist_met, met_burden)

zero_wrong_sex <- function(p, organ, male) {
  if (organ %in% female_sites) p[which(male == 1)] <- 0
  if (organ %in% male_sites)   p[which(male == 0)] <- 0
  p
}

if (has_task("any_met")) pred_out$p_any_met <- pred_of("any_met", best_model_of("any_met"))[test_rows]
if (has_task("burden"))  pred_out$expected_sites <- pred_of("burden", best_model_of("burden"))[test_rows]
if (has_task("ttm"))     pred_out$ttm_risk_percentile <- percent_rank(pred_of("ttm", best_model_of("ttm"))[test_rows])
for (r in seq_len(nrow(organ_best))) {
  short <- organ_best$task_label[r]
  pg    <- zero_wrong_sex(pred_of(organ_best$task[r], organ_best$model[r])[test_rows],
                          organ_best$organ[r], pred_out$male)
  pred_out[[paste0("p_", short, "_given_met")]] <- pg
  if ("p_any_met" %in% names(pred_out)) pred_out[[paste0("p_", short)]] <- pred_out$p_any_met * pg
}
write_csv(pred_out, file.path(out_dir, "metastasis_predictions_test.csv"))


# V18 example patients: in the two largest tumour types, one lower-risk and one higher-risk patient
if ("p_any_met" %in% names(pred_out) && nrow(organ_best) > 0) {
  top_types <- pred_out %>% count(tumor_type, sort = TRUE) %>% slice_head(n = 2) %>%
    pull(tumor_type) %>% as.character()
  picks <- unlist(map(top_types, function(tt) {
    j <- which(as.character(pred_out$tumor_type) == tt)
    q <- pred_out$p_any_met[j]
    j[c(which.min(abs(q - quantile(q, 0.1))), which.min(abs(q - quantile(q, 0.9))))]
  }))

  profile <- map_dfr(picks, function(k) {
    map_dfr(seq_len(nrow(organ_best)), function(r) {
      actual <- patients[[organ_best$organ[r]]][test_rows[k]]
      tibble(patient = sprintf("%s, age %s, %s\nPredicted chance of spread %s | actually %s",
                               pred_out$tumor_type[k], round(pred_out$age[k]),
                               if_else(pred_out$male[k] == 1, "male", "female"),
                               scales::percent(pred_out$p_any_met[k], 1),
                               if_else(pred_out$any_dist_met[k] == 1, "spread", "did not spread")),
             organ   = organ_best$task_label[r],
             p_overall = pred_out[[paste0("p_", organ_best$task_label[r])]][k],
             actual  = case_when(is.na(actual) ~ "Not applicable", actual == 1 ~ "Yes", TRUE ~ "No"))
    })
  })
  organ_order <- profile %>% group_by(organ) %>% summarise(m = mean(p_overall, na.rm = TRUE)) %>%
    arrange(m) %>% pull(organ)

  p <- profile %>%
    mutate(organ = factor(organ, levels = organ_order)) %>%
    ggplot(aes(p_overall, organ, fill = actual)) +
    geom_col(width = 0.7) +
    facet_wrap(~ patient, ncol = 2) +
    scale_x_continuous(labels = scales::percent) +
    scale_fill_manual(values = c(Yes = "#E4572E", No = "grey70", `Not applicable` = "grey90"),
                      name = "Did this organ actually get a metastasis?") +
    labs(title = "V18. What the model output looks like for individual patients (test set)",
         subtitle = "Bar = predicted overall chance of a metastasis in that organ (chance of spread x chance of that organ if it spreads).",
         x = "Predicted chance", y = NULL)
  save_fig(p, "V18_patient_examples", 13, 9)
}

