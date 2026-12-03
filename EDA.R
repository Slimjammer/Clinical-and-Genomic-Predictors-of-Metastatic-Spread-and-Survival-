library(car)
library(MASS)
library(tidyverse)


min_patients <- 300   # tumour types with fewer patients are left out 
dir.create("model_data", showWarnings = FALSE)



raw <- read_tsv("msk_met_2021_clinical_data.tsv", guess_max = 30000, show_col_types = FALSE)
message("Loaded ", nrow(raw), " patients x ", ncol(raw), " columns")   # 25,775 x 55


# 21 metastatic-site columns: "Distant Mets: CNS/Brain" (Yes/No) -> met_cns_brain (1/0)
sites <- raw %>%
  select(starts_with("Distant Mets: ")) %>%
  rename_with(~ .x %>% str_remove("Distant Mets: ") %>% tolower() %>%
                str_replace_all("[^a-z0-9]+", "_") %>% paste0("met_", .)) %>%
  mutate(across(everything(), ~ as.integer(.x == "Yes")))
site_cols <- names(sites)

clean <- raw %>%
  transmute(
    patient_id    = `Patient ID`,
    tumor_type    = Subtype,                    # the paper's 50 tumour types
    sample_type   = `Sample Type`,              # "Primary" or "Metastasis"
    age           = `Age at Sequencing`,
    sex           = Sex,
    race          = case_when(
      `Race Category` == "White"                         ~ "White",
      `Race Category` == "Black or african american"     ~ "Black",
      `Race Category` %in% c("Asian-far east/indian subcont",
                             "Native hawaiian or pacific isl") ~ "Asian / Pacific Islander",
      `Race Category` %in% c("Other",
                             "Native american-am ind/alaska") ~ "Other",  # Native American: ~30 patients, too few alone
      `Race Category` == "Pt refused to answer"          ~ "Declined",
      TRUE                                               ~ "Unknown"),     # "Unknown", "No value entered", blank
    panel         = `Gene Panel`,               # IMPACT341 / 410 / 468 (technical)
    tmb           = `TMB (nonsynonymous)`,
    fga           = `Fraction Genome Altered`,  # 0-1
    purity        = `Tumor Purity` / 100,       # file stores 0-100
    msi_status    = case_when(
      `MSI Type` == "Stable"        ~ "MSS",
      `MSI Type` == "Instable"      ~ "MSI-H",
      `MSI Type` == "Indeterminate" ~ "Indeterminate",
      TRUE                          ~ "Not assessable"),   # "Do not report" (score unreliable) or blank
    os_months     = `Overall Survival (Months)`,   # from sequencing
    os_event      = as.integer(`Overall Survival Status` == "1:DECEASED"),
    met_time_mo   = (`Age at First Mets Dx` - `Age at Sequencing`) * 12   # sequencing -> first metastasis
  ) %>%
  bind_cols(sites) %>%
  mutate(
    # Same-sex denominators: a man cannot have an ovarian metastasis.
    across(c(met_female_genital, met_ovary), ~ if_else(sex == "Male", NA_integer_, .x)),
    met_male_genital = if_else(sex == "Female", NA_integer_, met_male_genital),
    met_burden   = rowSums(across(all_of(site_cols)), na.rm = TRUE),
    any_dist_met = as.integer(met_burden > 0)
  )

# Checks against the file's own summaries (both should be 100%).
message("Burden matches 'Met Site Count':  ", round(100 * mean(clean$met_burden == raw$`Met Site Count`), 1), "%")
message("Matches 'Metastatic patient' flag: ", round(100 * mean(clean$any_dist_met == raw$`Metastatic patient`), 1), "%")

# Keeping patients with survival data, in tumour types large enough to model.
big_types <- clean %>% filter(!is.na(os_months)) %>% count(tumor_type) %>%
  filter(n >= min_patients) %>% pull(tumor_type)
clean <- clean %>% filter(!is.na(os_months), tumor_type %in% big_types)


# Categories become factors; the FIRST level is the reference the modelcompares against (most common type, White, IMPACT468, MSS).
# TMB is extremely skewed (median ~4, max ~400), so it is log2(TMB + 1).
# Yes/no variables become 0/1 (male, metastatic specimen).
# Missing age (~0.6%) and purity (~1.7%) are FLAGGED here but not filled in. Fill them inside the model using training data only (e.g. median), so the test set never influences the training data.

model_data <- clean %>%
  mutate(
    tumor_type        = fct_infreq(tumor_type),   # reference = most common type
    race              = fct_relevel(factor(race), "White"),
    panel             = fct_relevel(factor(panel), "IMPACT468"),
    msi_status        = factor(msi_status, levels = c("MSS", "MSI-H", "Indeterminate", "Not assessable")),
    male              = as.integer(sex == "Male"),
    sample_metastatic = as.integer(sample_type == "Metastasis"),
    tmb_log           = log2(tmb + 1),
    age_missing       = as.integer(is.na(age)),
    purity_missing    = as.integer(is.na(purity)),

    # Which analysis each patient belongs to (1 = included)
    in_primary      = as.integer(sample_type == "Primary"),   # status models: tissue cannot encode the outcome
    in_status_model = as.integer(in_primary == 1 & (os_months >= 12 | os_event == 1)),
    met_status_at_seq = case_when(
      any_dist_met == 0  ~ "Never",
      is.na(met_time_mo) ~ "Timing unknown",
      met_time_mo <= 1   ~ "At sequencing",        # within 1 month = already present
      TRUE               ~ "After sequencing"),
    in_prospective  = as.integer(in_primary == 1 & met_status_at_seq %in% c("Never", "After sequencing")),

    # Outcome for predicting FUTURE metastasis (prospective cohort only):
    # time from sequencing; event 1 = metastasis, 2 = death first, 0 = censored
    ttm_months = if_else(in_prospective == 1,
                         pmax(if_else(met_status_at_seq == "After sequencing",
                                      pmin(met_time_mo, os_months), os_months), 0.03),
                         NA_real_),
    ttm_event  = case_when(in_prospective != 1                    ~ NA_integer_,
                           met_status_at_seq == "After sequencing" ~ 1L,
                           os_event == 1                           ~ 2L,
                           TRUE                                    ~ 0L)
  )


predictors <- c("tumor_type", "age", "age_missing", "male", "race", "panel",
                "sample_metastatic", "tmb_log", "fga", "msi_status", "purity", "purity_missing")
outcomes   <- c("any_dist_met", "met_burden", site_cols,   # metastatic status / organs
                "os_months", "os_event",                   # survival
                "ttm_months", "ttm_event")                 # future metastasis
cohorts    <- c("in_primary", "in_status_model", "in_prospective")

model_data <- model_data %>% select(patient_id, all_of(predictors), all_of(outcomes), all_of(cohorts))

# One-hot version: one 0/1 column per non-reference category level.
one_hot <- function(x, prefix) {
  lv  <- levels(x)[-1]   # the reference level is left out
  out <- map_dfc(lv, ~ tibble(!!paste0(prefix, "_", str_replace_all(tolower(.x), "[^a-z0-9]+", "_")) :=
                                as.integer(x == .x)))
  out
}
model_data_encoded <- bind_cols(
  model_data %>% select(patient_id, age, age_missing, male, sample_metastatic,
                        tmb_log, fga, purity, purity_missing),
  one_hot(model_data$tumor_type, "type"),
  one_hot(model_data$race, "race"),
  one_hot(model_data$panel, "panel"),
  one_hot(model_data$msi_status, "msi"),
  model_data %>% select(all_of(outcomes), all_of(cohorts))
)


view(model_data_encoded)


# visualizations
# choose just the patients in model data
cohort_data <- model_data |> filter(in_status_model == 1)

# 1. metastasis rate across tumors
cohort_data |> group_by(tumor_type) |>
  summarise(avg = mean(any_dist_met), n = n()) |>
  ggplot(aes(x= reorder(tumor_type, avg), y=avg)) +
  geom_col() + 
  coord_flip() + 
  labs(x="Tumor Type", y="Metastasis Rate", title="Proportion of Metastasis Across Tumor Types")

# 2. metastasis rate across organs
cohort_data |>
  select(all_of(site_cols)) |>
  summarise(across(everything(), ~ mean(.x, na.rm = TRUE))) |>
  pivot_longer(everything(), names_to = "organ", values_to = "prop") |>
  mutate(organ_clean = organ |>
           str_remove("met_") |>
           str_replace_all("_", " ")) |>
  ggplot(aes(x= reorder(organ_clean, prop), y = prop)) +
  geom_col() + 
  coord_flip() +
  labs(x="Organ", y="Metastasis Rate", title="Proportion of Metastasis Across Organ Types")

# 3. continuous predictor variables vs metastatic burden/# of metastatic sites
cont_vars <- c("age", "tmb_log", "fga", "purity")

pred_labels_cont <- c(age= "Age at Sequencing", tmb_log = "Log TMB", fga = "Fraction Genome Altered",
                      purity = "Tumor Purity")

cohort_data |>
  mutate(burden_group = factor(
    case_when(met_burden == 0 ~ "0",
              met_burden == 1 ~ "1",
              met_burden == 2 ~ "2",
              met_burden == 3 ~ "3",
              met_burden == 4 ~ "4",
              met_burden >= 5 ~ "5+"))) |>
  select(burden_group, all_of(cont_vars)) |>
  pivot_longer(all_of(cont_vars), names_to = "predictor", values_to = "value") |>
  filter(!is.na(value)) |>
  ggplot(aes(burden_group, value, fill = burden_group)) +
  geom_boxplot() +
  facet_wrap(~ predictor, scales = "free_y", nrow = 1, labeller = labeller(predictor = pred_labels_cont)) +
  theme(legend.position = "none") +
  labs(x = "Number of metastatic sites", y = "Predictor Variable Values", title="Predictor Variables Versus Metastatic Burden")

# 4. continuous predictor variables vs metastatic status
cohort_data |>
  select(any_dist_met, all_of(cont_vars)) |>
  pivot_longer(all_of(cont_vars), names_to = "predictor", values_to = "value") |>
  filter(!is.na(value)) |>
  mutate(any_dist_met = factor(any_dist_met, levels = c(0, 1), labels = c("No", "Yes"))) |>
  ggplot(aes(any_dist_met, value, fill = any_dist_met)) +
  geom_boxplot() +
  facet_wrap(~ predictor, scales = "free_y", nrow = 1, labeller = labeller(predictor = pred_labels_cont)) +
  theme(legend.position = "none") +
  labs(x = "Is there metastasis?", y = "Predictor Variable Values", title="Predictor Variables Versus Metastatic Status")

# 5. categorical predictor variables vs metastatic burden -> proportion of patients per category
cat_vars <- c("race", "panel", "msi_status", "male")

pred_labels_cat <- c(race= "Race", panel = "Panel", msi_status = "Metastatic Status", male = "Sex")

plot_data <- cohort_data |>
  mutate(burden_group = factor(
    case_when(met_burden == 0 ~ "0",
              met_burden == 1 ~ "1",
              met_burden == 2 ~ "2",
              met_burden == 3 ~ "3",
              met_burden == 4 ~ "4",
              met_burden >= 5 ~ "5+"))) |>
  select(burden_group, all_of(cat_vars)) |>
  mutate(male = case_when(
    male == 0 ~ "Female",
    male == 1 ~ "Male"
  )) |>
  mutate(across(all_of(cat_vars))) |>
  pivot_longer(all_of(cat_vars), names_to = "predictor", values_to = "level") |>
  count(predictor, level, burden_group) |>
  group_by(predictor, level) |>
  mutate(prop = n / sum(n)) |>
  ungroup()

ggplot(plot_data, aes(level, prop, fill = burden_group)) +
  geom_col() +
  facet_wrap(~ predictor, scales = "free_x", nrow=1, labeller=labeller(predictor=pred_labels_cat)) +
  labs(x = "Predictor Variable Values", y = "Proportion of patients", 
       title = "Proportion of patients vs Metastatic Burden", fill = "Number of Metastatic sites") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# 6. categorical predictor variables vs metastatic status 
plot_data <- cohort_data |>
  select(any_dist_met, all_of(cat_vars)) |>
  mutate(male = case_when(
    male == 0 ~ "Female",
    male == 1 ~ "Male"
  )) |>
  pivot_longer(all_of(cat_vars), names_to = "predictor", values_to = "level") |>
  group_by(predictor, level) |>
  summarise(prop = mean(any_dist_met)) |>
  ungroup()

ggplot(plot_data, aes(level, prop)) +
  geom_col() +
  facet_wrap(~ predictor, scales = "free_x", nrow = 1,
             labeller = labeller(predictor = pred_labels_cat)) +
  labs(x = "Predictor Variable Values", y = "Proportion with metastasis",
       title = "Proportion of patients per Metastatic Status") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
