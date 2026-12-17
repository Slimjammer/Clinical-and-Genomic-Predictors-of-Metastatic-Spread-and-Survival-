#  EDA_visualizations.R
#
#  Purpose : Produce the exploratory data analysis (EDA) figures for the project.
#            The script walks through the data in five stages:
#              1. The raw file as it was received           (plots 01-05)
#              2. What changed during cleaning / EDA         (plots 06-10)
#              3. Correlations between columns               (plots 11-13)
#              4. Choosing the target column                 (plot  14)
#              5. How each predictor relates to the target   (plots 15-20)
#
#  Inputs  : EDA.R, which must be run first (it is sourced below). It loads the
#            tidyverse and creates these objects used throughout this script:
#              raw                - the original data, untouched
#              clean              - intermediate cleaned data
#              model_data         - cleaned data, one row per patient
#              model_data_encoded - model_data with categories turned into 1/0 columns
#            plus helper vectors: big_types, min_patients, outcomes, cohorts, predictors
#
#
#  How to run: put this file in the same folder as EDA.R, set the working
#            directory to that folder, then Source this file.



# 0. SETUP

# Run the cleaning script first so all the data objects exist.
# runs it, change it to source("EDA.R") and set the working directory instead.
source("/Users/sohamdunbray/Documents/Northeastern/Essentials of Data Science/Project/files/EDA.R")

library(patchwork)   # combine several ggplots into one figure (p1 + p2)
library(scales)      # nice axis labels: percent(), comma()

# Folder where every figure is saved (no warning if it already exists)
dir.create("eda_visuals", showWarnings = FALSE)

# Helper: show a plot in RStudio AND save it as a PNG in eda_visuals/
#   p    = the ggplot object
#   name = file name without ".png"
#   w, h = width and height in inches
save_plot <- function(p, name, w = 10, h = 6) {
  print(p)
  ggsave(
    file.path("eda_visuals", paste0(name, ".png")),   # file name
    p,                                                # the plot
    width    = w,
    height   = h,
    dpi      = 200,
    bg       = "white"
  )
}

# One shared look for every plot: minimal theme, bold titles,
# legend on top, no minor grid lines
theme_set(
  theme_minimal(base_size = 11) +
    theme(
      plot.title       = element_text(face = "bold"),
      legend.position  = "top",
      panel.grid.minor = element_blank()
    )
)

# Raw and cleaned data joined side by side (one row per patient that survived
# cleaning). Used to draw "before vs after" comparisons.
both <- raw %>%
  inner_join(model_data, by = c("Patient ID" = "patient_id"))



# 1. THE RAW FILE  (plots 01-05)
#    What did the data look like before any cleaning?


# 01  Every column: its data type and the share of blank cells
# Build a small table with one row per raw column
raw_cols <- tibble(
  column  = names(raw),
  type    = map_chr(raw, ~ class(.x)[1]),     # e.g. "numeric", "character"
  missing = map_dbl(raw, ~ mean(is.na(.x)))   # share of NA values (0 to 1)
)

p <- ggplot(raw_cols, aes(missing, fct_reorder(column, missing), colour = type)) +
  geom_point(size = 2.5) +
  scale_x_continuous(labels = percent) +
  labs(
    title    = paste0("Raw file: ", comma(nrow(raw)), " patients x ", ncol(raw), " columns"),
    subtitle = "Each column, its type, and the share of blank cells",
    x = "Blank cells", y = NULL, colour = NULL
  )
save_plot(p, "01_raw_columns", 10, 12)


# 02  Histograms of every numeric column
p <- raw %>%
  select(where(is.numeric), -`Number of Samples Per Patient`) %>%  # numeric columns only
  pivot_longer(everything()) %>%       # long format: one row per (column, value)
  drop_na(value) %>%
  ggplot(aes(value)) +
  geom_histogram(bins = 40, fill = "#2E86DE") +
  facet_wrap(~ name, scales = "free", ncol = 4) +   # one small panel per column
  labs(
    title    = "Raw numeric columns",
    subtitle = "Note the skew in TMB and Mutation Count, and Tumor Purity on a 0-100 scale",
    x = NULL, y = "Patients"
  )
save_plot(p, "02_raw_numeric", 14, 10)


# 03  Counts for each value of the main categorical columns
cat_cols <- c("Sex", "Race Category", "Sample Type", "MSI Type", "Gene Panel",
              "Overall Survival Status", "Metastatic patient")

p <- raw %>%
  select(all_of(cat_cols)) %>%
  mutate(across(everything(), as.character)) %>%     # same type so they can be stacked
  pivot_longer(everything()) %>%
  mutate(value = replace_na(value, "<blank>")) %>%   # show NAs as their own bar
  count(name, value) %>%
  ggplot(aes(n, reorder(value, n))) +
  geom_col(fill = "#7B2CBF") +
  geom_text(aes(label = comma(n)), hjust = -0.1, size = 3) +   # count next to each bar
  facet_wrap(~ name, scales = "free", ncol = 3) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.3))) +   # room for the labels
  labs(
    title    = "Raw categorical columns",
    subtitle = "Placeholders such as 'Do not report', 'No value entered' and '<blank>' are missing values in disguise",
    x = "Patients", y = NULL
  )
save_plot(p, "03_raw_categorical", 14, 9)


# 04  Number of patients per tumour type, and which types were kept
# big_types and min_patients come from EDA.R (types with enough patients to keep)
p <- raw %>%
  count(Subtype) %>%
  mutate(kept = Subtype %in% big_types) %>%
  ggplot(aes(n, reorder(Subtype, n), fill = kept)) +
  geom_col() +
  geom_vline(xintercept = min_patients, linetype = 2) +   # dashed cut-off line
  scale_x_log10(labels = comma) +                         # log scale: counts vary a lot
  scale_fill_manual(
    values = c(`TRUE` = "#2E86DE", `FALSE` = "grey70"),
    labels = c(`TRUE` = "Kept", `FALSE` = "Removed (< 300 patients)"),
    name   = NULL
  ) +
  labs(title = "50 tumour types (Subtype)", x = "Patients (log scale)", y = NULL)
save_plot(p, "04_raw_tumor_types", 10, 12)


# 05  Share of patients with metastasis in each organ
p <- raw %>%
  summarise(across(starts_with("Distant Mets: "), ~ mean(.x == "Yes"))) %>%  # % "Yes" per organ
  pivot_longer(everything()) %>%
  mutate(name = str_remove(name, "Distant Mets: ")) %>%   # shorter labels: just the organ
  ggplot(aes(value, reorder(name, value))) +
  geom_col(fill = "#F4A259") +
  geom_text(aes(label = percent(value, 0.1)), hjust = -0.1, size = 3) +
  scale_x_continuous(labels = percent, expand = expansion(mult = c(0, 0.15))) +
  labs(
    title    = "Share of patients with metastasis in each organ (21 'Distant Mets' columns)",
    subtitle = "These are outcomes, never predictors",
    x = "Patients", y = NULL
  )
save_plot(p, "05_raw_metastatic_sites", 10, 7)







# 2. AFTER CLEANING / EDA  (plots 06-10)
#    What changed between the raw file and the cleaned data?






# 06  Number of rows and columns at each stage
# Why rows were removed:
n_no_os <- sum(is.na(raw$`Overall Survival (Months)`))   # no survival data
n_small <- nrow(raw) - n_no_os - nrow(model_data)        # tumour type too rare

size <- tibble(
  # factor() with levels keeps the stages in this order on the x-axis
  stage   = factor(c("Raw file", "model_data", "model_data_encoded"),
                   levels = c("Raw file", "model_data", "model_data_encoded")),
  Rows    = c(nrow(raw), nrow(model_data), nrow(model_data_encoded)),
  Columns = c(ncol(raw), ncol(model_data), ncol(model_data_encoded))
)

p <- size %>%
  pivot_longer(c(Rows, Columns)) %>%
  ggplot(aes(stage, value, fill = stage)) +
  geom_col(show.legend = FALSE, width = 0.6) +
  geom_text(aes(label = comma(value)), vjust = -0.3) +
  facet_wrap(~ name, scales = "free_y") +           # separate panels for rows and columns
  scale_fill_manual(values = c("grey60", "#2E86DE", "#2E86DE")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(
    title    = "Size before and after EDA",
    subtitle = paste0("Rows removed: ", comma(n_no_os), " without survival data, ",
                      comma(n_small), " in tumour types with < 300 patients"),
    x = NULL, y = NULL
  )
save_plot(p, "06_size_before_after", 11, 5)


# 07  Missing values before vs after cleaning
# "Before" counts both true blanks AND placeholder text (e.g. "Unknown") as missing
missing_compare <- tibble(
  variable = c("Race", "MSI", "Age", "Purity", "Survival time"),
  Before = c(
    mean(is.na(raw$`Race Category`) | raw$`Race Category` %in% c("Unknown", "No value entered")),
    mean(is.na(raw$`MSI Type`)      | raw$`MSI Type` %in% "Do not report"),
    mean(is.na(raw$`Age at Sequencing`)),
    mean(is.na(raw$`Tumor Purity`)),
    mean(is.na(raw$`Overall Survival (Months)`))
  ),
  After = c(
    mean(is.na(model_data$race)),
    mean(is.na(model_data$msi_status)),
    mean(is.na(model_data$age)),
    mean(is.na(model_data$purity)),
    mean(is.na(model_data$os_months))
  )
)

p <- missing_compare %>%
  pivot_longer(c(Before, After), names_to = "when") %>%
  mutate(when = factor(when, c("Before", "After"))) %>%    # Before bar first
  ggplot(aes(value, variable, fill = when)) +
  geom_col(position = position_dodge(0.8), width = 0.7) +  # bars side by side
  geom_text(aes(label = percent(value, 0.1)),
            position = position_dodge(0.8), hjust = -0.1, size = 3) +
  scale_fill_manual(values = c(Before = "grey60", After = "#2E86DE"), name = NULL) +
  scale_x_continuous(labels = percent, expand = expansion(mult = c(0, 0.2))) +
  labs(
    title    = "Missing values before vs after EDA (blank or placeholder)",
    subtitle = "Placeholders became explicit categories ('Unknown', 'Not assessable').\nAge and purity blanks are kept but flagged (age_missing, purity_missing).",
    x = "Share of patients", y = NULL
  )
save_plot(p, "07_missing_before_after", 10, 5)


# 08  How raw category values were mapped to cleaned categories
# Each tile = number of patients with that (raw value, cleaned value) pair

# Race
p_race <- both %>%
  count(raw = `Race Category`, clean = race) %>%
  ggplot(aes(clean, raw, fill = n)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = comma(n)), size = 3) +
  scale_fill_gradient(low = "#DCEBFA", high = "#2E86DE", guide = "none") +
  labs(title = "Race", x = "After EDA", y = "Raw value") +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

# MSI status
p_msi <- both %>%
  count(raw = `MSI Type`, clean = msi_status) %>%
  ggplot(aes(clean, raw, fill = n)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = comma(n)), size = 3) +
  scale_fill_gradient(low = "#DCEBFA", high = "#2E86DE", guide = "none") +
  labs(title = "MSI", x = "After EDA", y = "Raw value") +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

# Put both heatmaps next to each other (patchwork)
p <- p_race + p_msi +
  plot_annotation(title = "How raw categories were recoded (numbers = patients)")
save_plot(p, "08_category_mapping", 13, 5.5)


# 09  Columns that were transformed (before = grey, after = blue)
# 2 x 2 grid built with patchwork ( + joins plots ):
#   row 1 = TMB,    before (grey) | after (blue)
#   row 2 = purity, before (grey) | after (blue)
p <- (ggplot(both, aes(`TMB (nonsynonymous)`)) +                 # TMB before
        geom_histogram(bins = 60, fill = "grey60") +
        labs(title = "Before: TMB", subtitle = "Extremely skewed", x = NULL, y = "Patients")) +
     (ggplot(both, aes(tmb_log)) +                               # TMB after
        geom_histogram(bins = 60, fill = "#2E86DE") +
        labs(title = "After: log2(TMB + 1)", subtitle = "Spread out", x = NULL, y = "Patients")) +
     (ggplot(both, aes(`Tumor Purity`)) +                        # purity before
        geom_histogram(bins = 40, fill = "grey60") +
        labs(title = "Before: purity (0-100)", x = NULL, y = "Patients")) +
     (ggplot(both, aes(purity)) +                                # purity after
        geom_histogram(bins = 40, fill = "#2E86DE") +
        labs(title = "After: purity (0-1)", x = NULL, y = "Patients")) +
  plot_layout(ncol = 2) +
  plot_annotation(title = "Columns that were transformed")
save_plot(p, "09_transformations", 12, 8)


# 10  What happened to each raw column (kept, converted, dropped, new)
# Raw columns that were kept (possibly renamed or recoded)
kept_raw <- c("Patient ID", "Subtype", "Age at Sequencing", "Fraction Genome Altered",
              "Gene Panel", "Overall Survival (Months)", "Sex", "Race Category",
              "Sample Type", "TMB (nonsynonymous)", "Tumor Purity", "MSI Type",
              "Overall Survival Status", "Age at First Mets Dx")

# The 21 "Distant Mets: ..." columns (converted to met_* 1/0 columns)
site_raw <- names(raw)[str_starts(names(raw), "Distant Mets: ")]

# Everything else in the raw file was dropped
dropped <- setdiff(names(raw), c(kept_raw, site_raw))

# Columns that did not exist in the raw file and were created during EDA
new_cols <- c("age_missing", "purity_missing", "met_burden", "any_dist_met",
              "ttm_months", "ttm_event", "in_primary", "in_status_model", "in_prospective")

# Left panel: how many columns fall into each group
p1 <- tibble(
  group = c("Kept / recoded", "Distant Mets -> met_* (1/0)", "Dropped", "New columns created"),
  n     = c(length(kept_raw), length(site_raw), length(dropped), length(new_cols))
) %>%
  ggplot(aes(n, reorder(group, n))) +
  geom_col(fill = "#2E86DE", width = 0.6) +
  geom_text(aes(label = n), hjust = -0.3) +
  labs(title = "Columns by what happened to them", x = "Columns", y = NULL)

# Right panel: the names of the dropped columns
p2 <- tibble(column = dropped) %>%
  ggplot(aes(1, reorder(column, desc(column)))) +   # alphabetical, top to bottom
  geom_point(colour = "#E4572E", size = 3) +
  labs(title = "Dropped columns", x = NULL, y = NULL) +
  theme(axis.text.x = element_blank(), panel.grid = element_blank())

p <- p1 + p2 +
  plot_layout(widths = c(2, 1)) +                   # left panel twice as wide
  plot_annotation(subtitle = paste("New columns:", paste(new_cols, collapse = ", ")))
save_plot(p, "10_column_changes", 12, 7)







# 3. CORRELATION  (plots 11-13)
#    Which columns move together?
#    r near +1 = rise together, near -1 = one rises as the other falls, 0 = unrelated




# 11  Correlation heatmap of ALL encoded columns
enc <- model_data_encoded %>% select(-patient_id)   # ID is not a real variable

# Use whatever rows are available for each pair of columns
cor_all <- cor(enc, use = "pairwise.complete.obs")
cor_all[is.na(cor_all)] <- 0   # pairs that never overlap -> treat as 0

# Order columns with hierarchical clustering so related columns sit side by side
ord <- colnames(cor_all)[hclust(as.dist(1 - abs(cor_all)))$order]

p <- as_tibble(cor_all, rownames = "a") %>%
  pivot_longer(-a, names_to = "b", values_to = "r") %>%   # one row per column pair
  mutate(a = factor(a, ord), b = factor(b, rev(ord))) %>%
  ggplot(aes(a, b, fill = r)) +
  geom_tile() +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-1, 1)) +
  labs(
    title    = paste("Correlation between all", ncol(enc), "columns"),
    subtitle = "Red = rise together, blue = one rises as the other falls",
    x = NULL, y = NULL, fill = "r"
  ) +
  theme(
    axis.text.x     = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6),
    axis.text.y     = element_text(size = 6),
    panel.grid      = element_blank(),
    legend.position = "right"
  )
save_plot(p, "11_correlation_all_columns", 15, 14)



# 12  Correlation between predictors only (multicollinearity check)
# Predictors = everything except the ID, the outcome columns and the cohort flags
# (outcomes and cohorts are defined in EDA.R)
pred_enc <- setdiff(names(model_data_encoded), c("patient_id", outcomes, cohorts))
cor_pred <- cor(model_data_encoded[pred_enc], use = "pairwise.complete.obs")

p <- as_tibble(cor_pred, rownames = "a") %>%
  pivot_longer(-a, names_to = "b", values_to = "r") %>%
  ggplot(aes(a, b, fill = r)) +
  geom_tile() +
  # Print the value only for strong-ish correlations, and not on the diagonal
  geom_text(aes(label = ifelse(abs(r) >= 0.3 & a != b, round(r, 2), "")), size = 2.3) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-1, 1)) +
  labs(
    title    = "Correlation between predictor columns",
    subtitle = "Values near +1 or -1 mean two columns carry the same information (numbers shown for |r| >= 0.3)",
    x = NULL, y = NULL, fill = "r"
  ) +
  theme(
    axis.text.x     = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7),
    axis.text.y     = element_text(size = 7),
    panel.grid      = element_blank(),
    legend.position = "right"
  )
save_plot(p, "12_correlation_predictors", 13, 12)


# 13  The 15 most correlated predictor pairs
top_pairs <- as_tibble(cor_pred, rownames = "a") %>%
  pivot_longer(-a, names_to = "b", values_to = "r") %>%
  filter(a < b) %>%                  # keep each pair once (drops A~B duplicate B~A and A~A)
  slice_max(abs(r), n = 15)

p <- ggplot(top_pairs, aes(r, reorder(paste(a, "~", b), abs(r)), fill = r > 0)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = round(r, 2)),
            hjust = ifelse(top_pairs$r > 0, -0.15, 1.15), size = 3) +
  scale_fill_manual(values = c(`TRUE` = "#B2182B", `FALSE` = "#2166AC"), guide = "none") +
  scale_x_continuous(limits = c(-1, 1)) +
  labs(
    title    = "Most correlated predictor pairs",
    subtitle = "Above about |0.7|, keep only one of the pair",
    x = "Correlation", y = NULL
  )
save_plot(p, "13_top_predictor_pairs", 10, 6)



# 4. CHOOSING THE TARGET COLUMN  (plot 14)
#    Which outcome should the model predict?
# Two patient subsets (cohorts) used for different targets
status <- model_data %>% filter(in_status_model == 1)   # primary-tumour cohort
pros   <- model_data %>% filter(in_prospective == 1)    # no metastasis at sequencing



# 14  Event rate for each candidate target
# For each candidate: how many patients it applies to, and how many had the event
candidates <- tibble(
  target = c("any_dist_met", "future metastasis (ttm_event = 1)", "os_event",
             "met_liver", "met_lung", "met_bone", "met_cns_brain"),
  patients = c(
    nrow(status),
    nrow(pros),
    nrow(model_data),
    sum(!is.na(status$met_liver)),
    sum(!is.na(status$met_lung)),
    sum(!is.na(status$met_bone)),
    sum(!is.na(status$met_cns_brain))
  ),
  events = c(
    sum(status$any_dist_met),
    sum(pros$ttm_event == 1),
    sum(model_data$os_event),
    sum(status$met_liver,     na.rm = TRUE),
    sum(status$met_lung,      na.rm = TRUE),
    sum(status$met_bone,      na.rm = TRUE),
    sum(status$met_cns_brain, na.rm = TRUE)
  )
) %>%
  mutate(rate = events / patients)

p <- ggplot(candidates, aes(rate, reorder(target, rate), fill = target == "any_dist_met")) +
  geom_col(width = 0.65) +
  geom_text(aes(label = paste0(percent(rate, 0.1), "  (", comma(events), " of ", comma(patients), ")")),
            hjust = -0.05, size = 3.2) +
  scale_fill_manual(
    values = c(`TRUE` = "#E4572E", `FALSE` = "grey65"),
    labels = c(`TRUE` = "Chosen target", `FALSE` = "Other options"),
    name   = NULL
  ) +
  scale_x_continuous(labels = percent, limits = c(0, 1.25), breaks = seq(0, 1, 0.25)) +
  labs(
    title    = "Which column should the model predict?",
    subtitle = "Event rate and counts for each candidate target",
    x = "Share of patients with the event", y = NULL
  )
save_plot(p, "14_target_candidates", 11, 5.5)



# 5. THE CHOSEN TARGET: any_dist_met IN THE PRIMARY-TUMOUR COHORT  (plots 15-20)
#    How strongly does each predictor relate to the target? To try a different target, replace any_dist_met in the next line and Source the script again.

target_data <- status %>% mutate(y = any_dist_met)   # y = the outcome (1 = metastasis)

# Predictors to rank. sample_metastatic is removed because every patient here
# has a primary tumour, so it never varies. (predictors is defined in EDA.R)
rank_vars <- setdiff(predictors, "sample_metastatic")



# 15  Metastasis rate by tumour type
p <- target_data %>%
  group_by(tumor_type) %>%
  summarise(rate = mean(y)) %>%                             # share with metastasis
  ggplot(aes(rate, reorder(tumor_type, rate))) +
  geom_col(fill = "#E4572E") +
  geom_vline(xintercept = mean(target_data$y), linetype = 2) +   # overall rate
  scale_x_continuous(labels = percent) +
  labs(
    title    = "Target (any_dist_met) by tumour type",
    subtitle = "Dashed line = overall rate. Big differences mean tumour type alone predicts a lot.",
    x = "Share with distant metastasis", y = NULL
  )
save_plot(p, "15_target_by_tumor_type", 10, 7)



# 16  Correlation of each encoded predictor column with the target (top 30)
enc_t <- model_data_encoded %>% filter(in_status_model == 1)   # same cohort as target_data

cor_target <- tibble(
  column = pred_enc,
  r = suppressWarnings(
    map_dbl(pred_enc, ~ cor(enc_t[[.x]], enc_t$any_dist_met, use = "complete.obs"))
  )
) %>%
  drop_na(r) %>%
  slice_max(abs(r), n = 30)          # 30 strongest, positive or negative

p <- ggplot(cor_target, aes(r, reorder(column, r), fill = r > 0)) +
  geom_col(width = 0.7) +
  geom_vline(xintercept = 0) +
  scale_fill_manual(
    values = c(`TRUE` = "#E4572E", `FALSE` = "#2E86DE"),
    labels = c(`TRUE` = "Higher -> more metastasis", `FALSE` = "Higher -> less metastasis"),
    name   = NULL
  ) +
  labs(
    title    = "Which encoded columns correlate most with the target? (top 30)",
    subtitle = "type_* columns compare each tumour type with the most common type (Lung Adenocarcinoma)",
    x = "Correlation with any_dist_met", y = NULL
  )
save_plot(p, "16_columns_vs_target", 10, 8.5)


# 17  Three ways to rank each predictor using logistic regression
# Each method measures how much a column reduces the model's deviance
# (likelihood-ratio chi-square). Bigger = more information about the target.
#   1. alone       : the column on its own
#   2. beyond_type : what it adds once tumour type is already in the model
#   3. adjusted    : what it adds when ALL other predictors are in the model

# Fill missing age/purity with the median. This is only so the models run for this ranking; it is not the imputation used for the final model.
target_imp <- target_data %>%
  mutate(
    age    = replace_na(age,    median(age,    na.rm = TRUE)),
    purity = replace_na(purity, median(purity, na.rm = TRUE))
  )

other_vars <- setdiff(rank_vars, "tumor_type")   # every predictor except tumour type

base_model <- glm(y ~ tumor_type,                  family = binomial, data = target_imp)
full_model <- glm(reformulate(rank_vars, "y"),     family = binomial, data = target_imp)

# Method 1: one model per column, column on its own (y ~ column)
alone <- map_dbl(rank_vars, function(v) {
  m <- glm(reformulate(v, "y"), family = binomial, data = target_imp)
  m$null.deviance - m$deviance
})

# Method 2: one model per column, added on top of tumour type (y ~ tumor_type + column)
beyond <- map_dbl(other_vars, function(v) {
  m <- glm(reformulate(c("tumor_type", v), "y"), family = binomial, data = target_imp)
  deviance(base_model) - deviance(m)
})

# Method 3: drop each column from the full model and see how much worse it gets
adjusted <- as_tibble(drop1(full_model, test = "Chisq"), rownames = "variable") %>%
  filter(variable != "<none>") %>%
  select(variable, adjusted = LRT)

# Combine the three scores, rank each one (1 = best), then average the ranks
ranking <- tibble(variable = rank_vars, alone = alone) %>%
  left_join(tibble(variable = other_vars, beyond_type = beyond), by = "variable") %>%
  left_join(adjusted, by = "variable") %>%
  mutate(
    rank_alone    = rank(-alone),
    rank_beyond   = rank(-beyond_type, na.last = "keep"),   # tumor_type has no value here
    rank_adjusted = rank(-adjusted),
    mean_rank     = rowMeans(cbind(rank_alone, rank_beyond, rank_adjusted), na.rm = TRUE)
  ) %>%
  arrange(mean_rank)                                         # best first

write_csv(ranking, "eda_visuals/predictor_ranking.csv")

# Plot: one panel per method
p <- ranking %>%
  select(variable,
         `1. On its own`              = alone,
         `2. On top of tumour type`   = beyond_type,
         `3. Adjusted for all others` = adjusted) %>%
  pivot_longer(-variable) %>%
  drop_na(value) %>%
  ggplot(aes(value, reorder(paste(variable, name, sep = "___"), value))) +
  geom_col(fill = "#2E86DE", width = 0.7) +
  geom_text(aes(label = round(value, 1)), hjust = -0.1, size = 3) +
  facet_wrap(~ name, scales = "free") +
  scale_y_discrete(labels = function(x) str_remove(x, "___.*$")) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.25))) +
  labs(
    title    = "How much information each column gives about the target",
    subtitle = "Likelihood-ratio chi-square from logistic regression (bigger = more informative).\nPanel 2 is the honest test: what a column adds once tumour type is known.",
    caption  = "Columns with many categories (tumor_type: 21 types) get larger values partly because they have more categories.",
    x = "Likelihood-ratio chi-square", y = NULL
  )
save_plot(p, "17_three_rankings", 15, 6)



# 18  Final ranking: rank under each method, rows ordered by average rank
p <- ranking %>%
  select(variable, mean_rank,
         `On its own`              = rank_alone,
         `On top of tumour type`   = rank_beyond,
         `Adjusted for all others` = rank_adjusted) %>%
  pivot_longer(-c(variable, mean_rank), names_to = "view", values_to = "rank") %>%
  mutate(view = factor(view, c("On its own", "On top of tumour type", "Adjusted for all others"))) %>%
  ggplot(aes(view, reorder(variable, -mean_rank), fill = rank)) +   # best at the top
  geom_tile(colour = "white") +
  geom_text(aes(label = replace_na(as.character(rank), "-")), size = 3.5) +   # "-" = not ranked
  scale_fill_gradient(low = "#2E86DE", high = "#F2F2F2", na.value = "grey92", name = "Rank") +
  labs(
    title    = paste("Best column overall:", ranking$variable[1]),
    subtitle = "Rank under each view (1 = best). Rows ordered by average rank, best at the top.",
    x = NULL, y = NULL
  ) +
  theme(panel.grid = element_blank(), legend.position = "right")
save_plot(p, "18_final_ranking", 9, 6)


# 19  Metastasis rate across each numeric predictor
# Split each predictor into 10 equal-sized groups (deciles) and plot the
# metastasis rate in each group against the group's median value
p <- target_data %>%
  select(y, fga, tmb_log, age, purity) %>%
  pivot_longer(-y) %>%
  drop_na(value) %>%
  group_by(name) %>%
  mutate(decile = ntile(value, 10)) %>%          # 1 = lowest 10%, 10 = highest 10%
  group_by(name, decile) %>%
  summarise(value = median(value), rate = mean(y), .groups = "drop") %>%
  ggplot(aes(value, rate)) +
  geom_line(colour = "#2E86DE", linewidth = 1) +
  geom_point(colour = "#2E86DE") +
  facet_wrap(~ name, scales = "free_x") +
  scale_y_continuous(labels = percent) +
  labs(
    title    = "Metastasis rate across each numeric predictor",
    subtitle = "Each point = one tenth of patients. A rising line = higher values go with more metastasis.",
    x = NULL, y = "Share with distant metastasis"
  )
save_plot(p, "19_numeric_predictors_vs_target", 11, 7)


# 20  Metastasis rate in each category of the categorical predictors
p <- target_data %>%
  select(y, msi_status, race, panel) %>%
  mutate(across(-y, as.character)) %>%          # same type so they can be stacked
  pivot_longer(-y) %>%
  group_by(name, value) %>%
  summarise(rate = mean(y), n = n(), .groups = "drop") %>%
  ggplot(aes(rate, reorder(value, rate))) +
  geom_col(fill = "#7B2CBF", width = 0.7) +
  geom_text(aes(label = paste0(percent(rate, 0.1), " (n=", comma(n), ")")),
            hjust = -0.05, size = 3) +
  facet_wrap(~ name, scales = "free_y", ncol = 1) +
  scale_x_continuous(labels = percent, limits = c(0, 1.2), breaks = seq(0, 1, 0.25)) +
  labs(title = "Metastasis rate in each category",
       x = "Share with distant metastasis", y = NULL)
save_plot(p, "20_categorical_predictors_vs_target", 10, 9)



# Ranking
print(ranking)
message("Done. Figures saved in eda_visuals/. Best column overall: ", ranking$variable[1])
