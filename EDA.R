library(tidyverse)   # includes dplyr, so library(dplyr) is not needed


# ---- Settings (change here, not further down) ----
min_patients      <- 300   # tumour types with fewer patients are left out
min_followup_mo   <- 12    # status model: alive patients need at least this much follow-up
at_seq_window_mo  <- 1     # first metastasis within this many months of sequencing = "already present"
test_share        <- 0.20  # share of patients held out as the final test set
split_seed        <- 2026  # fixed seed so the split is the same for every team member


# Dataset path
data_path <- "/Users/sohamdunbray/Documents/Northeastern/Essentials of Data Science/Project/files/msk_met_2021_clinical_data.tsv"

dir.create("model_data", showWarnings = FALSE)

raw <- read_tsv(data_path, guess_max = 30000, show_col_types = FALSE)
message("Loaded ", nrow(raw), " patients x ", ncol(raw), " columns")   # 25,775 x 55

# x 12) can only be 0, +/-12, +/-24 ... months, and the 1-month "at sequencing"
# window cannot work at that resolution. Plot 21 shows the result visually.
whole_seq <- mean(raw$`Age at Sequencing`    %% 1 == 0, na.rm = TRUE)
whole_met <- mean(raw$`Age at First Mets Dx` %% 1 == 0, na.rm = TRUE)
message("Ages stored as whole years: sequencing ", round(100 * whole_seq, 1),
        "%, first metastasis ", round(100 * whole_met, 1), "%")
if (whole_seq > 0.9 || whole_met > 0.9) {
  warning("Ages look like whole years: met_time_mo moves in 12-month steps, so ",
          "'At sequencing' really means 'same year of age'. Mention this limitation ",
          "in the report and check plot 21.")
}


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


# Categories become factors; the FIRST level is the reference the model compares against (most common type, White, IMPACT468, MSS).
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
    in_status_model = as.integer(in_primary == 1 & (os_months >= min_followup_mo | os_event == 1)),
    met_status_at_seq = case_when(
      any_dist_met == 0                ~ "Never",
      is.na(met_time_mo)               ~ "Timing unknown",
      met_time_mo <= at_seq_window_mo  ~ "At sequencing",        # already present
      TRUE                             ~ "After sequencing"),
    in_prospective  = as.integer(in_primary == 1 & met_status_at_seq %in% c("Never", "After sequencing")),

    
    
    # Organ models fitted here answer "where does it go?", separately from "does it spread?".
    in_tropism = as.integer(in_status_model == 1 & any_dist_met == 1),


    # organ flags and met_burden include metastases found later (future information).
    # Never use baseline_met as a predictor for metastasis outcomes (it implies any_dist_met = 1).
    baseline_met = case_when(
      sample_metastatic == 1                                ~ 1L,   # sequenced sample is a metastasis
      met_status_at_seq == "At sequencing"                  ~ 1L,
      met_status_at_seq %in% c("Never", "After sequencing") ~ 0L,
      TRUE                                                  ~ NA_integer_),   # primary, timing unknown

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



pred_clinical  <- c("tumor_type", "age", "age_missing", "male", "race")
pred_genomic   <- c("tmb_log", "fga", "msi_status")           # gene-level features get added here later
pred_technical <- c("panel", "purity", "purity_missing")      # adjustment only: panel tracks sequencing era
                                                              # (= follow-up length), purity affects FGA/TMB
surv_only      <- c("sample_metastatic", "baseline_met")      # survival only: both encode metastasis status

predictors_met  <- c(pred_clinical, pred_genomic, pred_technical)   # metastasis targets
predictors_surv <- c(predictors_met, surv_only)                     # survival target

organ_targets <- setdiff(site_cols, "met_unspecified")   # "Unspecified" is not an organ
timing        <- c("met_time_mo", "met_status_at_seq")   # NEW: kept for checks / time-varying survival models

outcomes   <- c("any_dist_met", "met_burden", site_cols,   # metastatic status / organs
                "os_months", "os_event",                   # survival
                "ttm_months", "ttm_event")                 # future metastasis
cohorts    <- c("in_primary", "in_status_model", "in_prospective", "in_tropism", "in_train")

# Stratified so every tumour type, sample type and outcome is split 80/20.
# Rule: any plot or test that relates a predictor to an outcome uses in_train == 1 only;
# the test set is touched once, to score the final models.
set.seed(split_seed)
model_data <- model_data %>%
  group_by(tumor_type, sample_metastatic, any_dist_met, os_event) %>%
  mutate(in_train = as.integer(!row_number() %in% sample(n(), round(test_share * n())))) %>%
  ungroup()

model_data <- model_data %>%
  select(patient_id, all_of(predictors_surv), all_of(timing), all_of(outcomes), all_of(cohorts))

message("Cohorts: all = ", nrow(model_data),
        " | status = ",      sum(model_data$in_status_model),
        " | tropism = ",     sum(model_data$in_tropism),
        " | prospective = ", sum(model_data$in_prospective),
        " | train = ",       sum(model_data$in_train))

# One-hot version: one 0/1 column per non-reference category level.
one_hot <- function(x, prefix) {
  lv  <- levels(x)[-1]   # the reference level is left out
  out <- map_dfc(lv, ~ tibble(!!paste0(prefix, "_", str_replace_all(tolower(.x), "[^a-z0-9]+", "_")) :=
                                as.integer(x == .x)))
  out
}
model_data_encoded <- bind_cols(
  model_data %>% select(patient_id, age, age_missing, male, sample_metastatic, baseline_met,
                        tmb_log, fga, purity, purity_missing),
  one_hot(model_data$tumor_type, "type"),
  one_hot(model_data$race, "race"),
  one_hot(model_data$panel, "panel"),
  one_hot(model_data$msi_status, "msi"),
  model_data %>% select(all_of(outcomes), all_of(cohorts))
)




