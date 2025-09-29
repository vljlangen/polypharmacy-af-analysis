
# ===========================================
# POLYPHARMACY ANALYSIS IN ATRIAL FIBRILLATION PATIENTS
# ===========================================
#
# DATA SOURCES:
# - prescriptions_before_af.sav: Drug prescriptions before AF diagnosis
# - patient_demographics.sav: Patient demographics and comorbidities
# - income_data.sav: Income tertiles and cohort information
# - prescriptions_after_af.sav: Drug prescriptions after AF diagnosis
#
# OUTPUTS:
# - Publication-ready figures (PDF, PNG, TIFF, JPEG formats)
# - Final dataset: polypharmacy_analysis_data.sav
# - Statistical analysis results
#
# REQUIRED PACKAGES:
# - haven: For reading SPSS files
# - dplyr, tidyr: Data manipulation
# - ggplot2: Visualization
# - broom: Statistical model summaries
# - magick: Image format conversion
#
# ===========================================



# ===========================================
# SECTION 1: PACKAGE LOADING AND DATA PREPARATION
# ===========================================

# Load all required packages
library(haven)
library(dplyr)
library(tidyr)
library(lubridate)
library(tidyverse)
library(RColorBrewer)
library(ggplot2)
library(scales)
library(broom)
library(magick)

# ===========================================
# 1.1: LOAD PRESCRIPTION DATA BEFORE AF DIAGNOSIS
# ===========================================
# This dataset contains drug prescriptions in the 120 days before AF diagnosis
# ATC codes are used for drug classification (Anatomical Therapeutic Chemical)

# Load the SPSS file containing prescription data
data <- read_sav("prescriptions_before_af.sav")

# View the first few rows to inspect data structure
head(data)

# ===========================================
# 1.2: CREATE DRUG CLASSIFICATION VARIABLES
# ===========================================
# Extract ATC-4 codes (first 4 characters) for broader drug class categorization
# This allows analysis at both individual drug level (full ATC) and drug class level (ATC-4)

# Ensure ATC is a character column and create ATC-4 classification
data <- data %>%
  mutate(ATC_4 = substr(atc, 1, 4))  # Extract first 4 characters of ATC code

# ===========================================
# 1.3: CALCULATE UNIQUE DRUG COUNTS PER PATIENT
# ===========================================
# Create summary statistics for each patient (SID = Study ID)
# Count unique drugs at both full ATC and ATC-4 levels

# Get unique drugs per SID (ignore repeated purchases of same drug)
data_unique <- data %>%
  select(SID, atc, ATC_4) %>%   # Keep only relevant columns
  distinct()                     # Remove duplicates (same ATC for same SID)

# Calculate unique drug counts per patient
data_summary <- data_unique %>%
  group_by(SID) %>%
  summarise(
    Unique_Drugs_ATC = n_distinct(atc),      # Count of unique individual drugs
    Unique_Drugs_ATC4 = n_distinct(ATC_4)    # Count of unique drug classes
  )


# View the updated dataset
head(data_summary)

# Convert SID to numeric for merging
data_summary <- data_summary %>% mutate(SID = as.numeric(SID))

# ===========================================
# SECTION 2: LOAD PATIENT DEMOGRAPHICS AND COMORBIDITIES
# ===========================================

# ===========================================
# 2.1: LOAD MULTIMORBIDITY DATA
# ===========================================
# This dataset contains patient demographics, comorbidities, and clinical characteristics
# Includes CHA2DS2-VASc score components and other cardiovascular risk factors

# Read the .sav file containing patient characteristics
additional_data <- read_sav("patient_demographics.sav")


# View column names to verify data structure
colnames(additional_data)

# ===========================================
# 2.2: SELECT RELEVANT CLINICAL VARIABLES
# ===========================================
# Select key variables for analysis including:
# - Demographics: age, sex, cohort entry year
# - CHA2DS2-VASc components: stroke, heart failure, diabetes, vascular disease, age, sex
# - Other comorbidities: hypertension, bleeding risk factors, etc.
# - Study inclusion criteria: age ≥20, no emigration, etc.

# Select only relevant columns from additional_data
additional_data <- additional_data %>%
  select(
    SID,
    CohortEntryYear,
    SexCategory,
    CohortEntryDate,
    AgeJuly1stCohort,
    BirthYear,
    IncidentAge20EmigrationWarfarinAbsoluteOAC2007Filter,
    INTERNATIONALCHADVASC,
    EmigrationDate,
    EmigrationBeforeOrAt2018,
    CohortEntryAgeoveror20,
    Deathyear,
    DeathDate,
    # CHA2DS2-VASc components:
    HypertensionBOAC,
    CongestiveHeartFailureBOAC,
    HyperlipidemiaBOAC,
    DiabetesBOAC,
    IschemicStrokeOrTIABOAC,
    VascularDiseaseBOAC,
    AbnormalRenalFunctionBOAC,
    AbnormalLiverFunctionBOAC,
    IschemicStrokeBOAC,
    BleedingsBOAC,
    AlcoholBOAC,
    AntiplateletsOrNSAIDSBOAC,
    HASBLED,
    AnyVascularDiseaseBOAC,
    MyocardialInfarctionBOAC,
    CoronaryHeartDiseaseBOAC,
    OtherVascularDiseaseBOAC,
    ThyrotoxicosisBOAC,
    CardiomyopathyBOAC,
    PulmonaryEmbolismBOAC,
    VenousThromboEmbolismBOAC,
    CancerBeforeOrAtCohort,
    DementiaBOAC,
    PsychiatricDiseaseBOAC
  )

# Convert SID to numeric for merging
additional_data <- additional_data %>% mutate(SID = as.numeric(SID))

# ===========================================
# 2.3: MERGE DRUG DATA WITH PATIENT CHARACTERISTICS
# ===========================================
# Combine prescription data with patient demographics and comorbidities

# Merge the summary dataset with additional_data based on SID
df_summary <- left_join(additional_data, data_summary, by = "SID")

# ===========================================
# 2.4: LOAD INCOME DATA
# ===========================================
# Add socioeconomic status (income tertiles) to the analysis

# Load income data containing income information
incident_cohort <- read_sav("income_data.sav")

# Select relevant columns (SID and income tertiles)
incident_cohort_subset <- incident_cohort %>%
  select(SID, Incometertiles)

# Merge income tertiles from incident_cohort_subset by SID
df_summary <- left_join(df_summary, incident_cohort_subset, by = "SID")



# ===========================================
# SECTION 3: DATA FILTERING AND CLEANING
# ===========================================

# ===========================================
# 3.1: APPLY INCLUSION CRITERIA
# ===========================================
# Filter patients based on study inclusion criteria:
# - Cohort entry year ≥ 2007 (modern AF management era)
# - Age ≥ 20 at entry, no emigration, no warfarin use before 2007

df_summary <- df_summary %>% 
  filter(CohortEntryYear >= 2007,
         IncidentAge20EmigrationWarfarinAbsoluteOAC2007Filter == 1
  )

# ===========================================
# 3.2: HANDLE MISSING DRUG DATA
# ===========================================
# Patients without prescription data should have 0 drugs (not missing)
# This ensures all patients are included in the analysis

df_summary <- df_summary %>%
  mutate(
    Unique_Drugs_ATC = if_else(is.na(Unique_Drugs_ATC), 0, Unique_Drugs_ATC),
    Unique_Drugs_ATC4 = if_else(is.na(Unique_Drugs_ATC4), 0, Unique_Drugs_ATC4)
  )



# View the updated dataset
head(df_summary)

# ===========================================
# SECTION 4: POLYPHARMACY CATEGORIZATION
# ===========================================

# ===========================================
# 4.1: CREATE POLYPHARMACY CATEGORIES
# ===========================================
# Categorize patients into polypharmacy groups based on number of unique drugs
# Categories: 0-2 (no/minimal), 3-4 (moderate), 5-9 (polypharmacy), 10+ (excessive polypharmacy)
# This categorization is based on clinical definitions of polypharmacy

# Categorize Unique_Drugs_ATC with clinical breakpoints
df_summary <- df_summary %>%
  mutate(Unique_Drugs_ATC_Category = case_when(
    Unique_Drugs_ATC >= 0 & Unique_Drugs_ATC <= 2 ~ "0–2 drugs",
    Unique_Drugs_ATC >= 3 & Unique_Drugs_ATC <= 4 ~ "3–4 drugs",
    Unique_Drugs_ATC >= 5 & Unique_Drugs_ATC <= 9 ~ "5–9 drugs",
    Unique_Drugs_ATC >= 10 ~ "10+ drugs"
  ))

# Categorize Unique_Drugs_ATC4 (drug classes) with same breakpoints
df_summary <- df_summary %>%
  mutate(Unique_Drugs_ATC4_Category = case_when(
    Unique_Drugs_ATC4 >= 0 & Unique_Drugs_ATC4 <= 2 ~ "0–2 classes",
    Unique_Drugs_ATC4 >= 3 & Unique_Drugs_ATC4 <= 4 ~ "3–4 classes",
    Unique_Drugs_ATC4 >= 5 & Unique_Drugs_ATC4 <= 9 ~ "5–9 classes",
    Unique_Drugs_ATC4 >= 10 ~ "10+ classes"
  ))

# ===========================================
# 4.2: CONVERT TO ORDERED FACTORS
# ===========================================
# Convert categories to ordered factors for proper statistical analysis and plotting
# Order matters for trend analysis and visualization

# Convert to ordered factors for proper ordering in plots and analysis
df_summary$Unique_Drugs_ATC_Category <- factor(df_summary$Unique_Drugs_ATC_Category, 
                                               levels = c("0–2 drugs", "3–4 drugs", "5–9 drugs", "10+ drugs"))

df_summary$Unique_Drugs_ATC4_Category <- factor(df_summary$Unique_Drugs_ATC4_Category, 
                                                levels = c("0–2 classes", "3–4 classes", "5–9 classes", "10+ classes"))

# View the updated dataset
head(df_summary)

# ===========================================
# SECTION 5: TEMPORAL ANALYSIS PREPARATION
# ===========================================

# ===========================================
# 5.1: APPLY FILTERS (REDUNDANT BUT SAFE)
# ===========================================
# Re-apply inclusion criteria to ensure data consistency

df_summary <- df_summary %>% 
  filter(CohortEntryYear >= 2007,
         IncidentAge20EmigrationWarfarinAbsoluteOAC2007Filter == 1
  )


# ===========================================
# 5.2: CREATE TEMPORAL PERIODS
# ===========================================
# Group years into 2-year periods for temporal trend analysis
# This allows for sufficient sample sizes in each period while showing trends

# Filter and categorize into temporal periods
df_summary <- df_summary %>%
  filter(CohortEntryYear >= 2007,
         IncidentAge20EmigrationWarfarinAbsoluteOAC2007Filter == 1) %>%
  mutate(CohortEntryPeriod = case_when(
    CohortEntryYear %in% c(2007, 2008) ~ "2007–2008",
    CohortEntryYear %in% c(2009, 2010) ~ "2009–2010",
    CohortEntryYear %in% c(2011, 2012) ~ "2011–2012",
    CohortEntryYear %in% c(2013, 2014) ~ "2013–2014",
    CohortEntryYear %in% c(2015, 2016) ~ "2015–2016",
    CohortEntryYear %in% c(2017, 2018) ~ "2017–2018"
  ),
  # Convert to ordered factor for proper temporal ordering
  CohortEntryPeriod = factor(CohortEntryPeriod, levels = c(
    "2007–2008", "2009–2010", "2011–2012", "2013–2014", "2015–2016", "2017–2018"))
  )

# ===========================================
# 5.3: CREATE ATC LETTER BINARY FLAGS
# ===========================================
# Create binary indicators for major ATC drug classes (first letter of ATC code)
# This allows analysis of which drug classes patients are using

# List of ATC first letters to analyze (major drug classes)
atc_letters <- c("A", "B", "C", "D", "G", "H", "J", "L", "M", "N", "P", "R", "S")

# Extract first letter of each ATC code for classification
data <- data %>%
  mutate(ATC_First_Letter = substr(atc, 1, 1))

# Keep only relevant columns and remove duplicates
data_letter_flags <- data %>%
  select(SID, ATC_First_Letter) %>%
  distinct() %>%
  filter(ATC_First_Letter %in% atc_letters)

# Create binary variables for each ATC letter (1 = used, 0 = not used)
data_binary_flags <- data_letter_flags %>%
  mutate(flag = 1) %>%
  pivot_wider(names_from = ATC_First_Letter,
              values_from = flag,
              values_fill = 0,
              names_prefix = "ATC_")

# Merge binary flags into the existing df_summary
df_summary <- left_join(df_summary, data_binary_flags, by = "SID")

# If any ATC letter wasn't present for a person, fill missing (NA) with 0
df_summary <- df_summary %>%
  mutate(across(starts_with("ATC_"), ~ if_else(is.na(.), 0, .)))


# ===========================================
# SECTION 6: POST-AF DIAGNOSIS DRUG ANALYSIS
# ===========================================

# ===========================================
# 6.1: LOAD POST-DIAGNOSIS PRESCRIPTION DATA
# ===========================================
# Analyze drug use patterns in the 120 days after AF diagnosis
# This captures the immediate post-diagnosis medication management


# Load the original full dataset containing post-diagnosis prescriptions
data_A <- read_sav("prescriptions_after_af.sav")

# ===========================================
# 6.2: FILTER POST-DIAGNOSIS PRESCRIPTIONS
# ===========================================
# Focus on prescriptions within 120 days after AF diagnosis
# This captures the immediate post-diagnosis medication management period

# Make sure dates are in proper format
data_A <- data_A %>%
  mutate(
    PVM = as.Date(PVM),                    # Prescription date
    CohortEntryDate = as.Date(CohortEntryDate)  # AF diagnosis date
  )

# Filter: drug purchases on or within 120 days after cohort entry
data_after <- data_A %>%
  filter(PVM >= CohortEntryDate & PVM <= CohortEntryDate + 120)

# ===========================================
# 6.3: CALCULATE POST-DIAGNOSIS DRUG COUNTS
# ===========================================
# Calculate unique drug counts for the 120-day post-diagnosis period
# This allows comparison of drug use before vs. after AF diagnosis

# Add ATC-4 classification for post-diagnosis data
data_after <- data_after %>%
  mutate(ATC_4 = substr(ATC, 1, 4))  # Add ATC_4 column

# Calculate unique drug counts per patient for post-diagnosis period
atc_counts <- data_after %>%
  distinct(SID, ATC, ATC_4) %>%
  group_by(SID) %>%
  summarise(
    Unique_Drugs_ATC_AFTER = n_distinct(ATC),      # Count of unique individual drugs
    Unique_Drugs_ATC4_AFTER = n_distinct(ATC_4),   # Count of unique drug classes
    .groups = "drop"
  ) %>%
  mutate(
    # Handle missing values (patients with no prescriptions = 0 drugs)
    Unique_Drugs_ATC_AFTER = if_else(is.na(Unique_Drugs_ATC_AFTER), 0L, Unique_Drugs_ATC_AFTER),
    Unique_Drugs_ATC4_AFTER = if_else(is.na(Unique_Drugs_ATC4_AFTER), 0L, Unique_Drugs_ATC4_AFTER)
  )

# ===========================================
# 6.4: CREATE POST-DIAGNOSIS ATC LETTER FLAGS
# ===========================================
# Create binary indicators for drug classes used after AF diagnosis

# List of ATC first letters to analyze (same as before)
atc_letters <- c("A", "B", "C", "D", "G", "H", "J", "L", "M", "N", "P", "R", "S")

# Extract first letter of each ATC code for post-diagnosis data
data_after <- data_after %>%
  mutate(ATC_First_Letter = substr(ATC, 1, 1))

# Create binary flags for post-diagnosis drug classes
data_letter_flags_after <- data_after %>%
  select(SID, ATC_First_Letter) %>%
  distinct() %>%
  filter(ATC_First_Letter %in% atc_letters) %>%
  mutate(flag = 1) %>%
  pivot_wider(
    names_from = ATC_First_Letter,
    values_from = flag,
    values_fill = 0,
    names_prefix = "ATC_"
  )

# ===========================================
# 6.5: RENAME FLAGS TO INDICATE "AFTER" PERIOD
# ===========================================
# Distinguish between pre- and post-diagnosis drug class usage

# Rename flags to indicate "AFTER" period
data_letter_flags_after <- data_letter_flags_after %>%
  rename_with(.fn = ~ paste0(., "_AFTER"), .cols = starts_with("ATC_"))

# ===========================================
# 6.6: COMBINE POST-DIAGNOSIS DATA
# ===========================================
# Merge drug counts and drug class flags for post-diagnosis period

# Join summary table with post-diagnosis data
summary_after <- full_join(atc_counts, data_letter_flags_after, by = "SID") %>%
  mutate(across(ends_with("_AFTER"), ~ if_else(is.na(.), 0L, .)))

# Convert SID to numeric for merging
summary_after <- summary_after %>% mutate(SID = as.numeric(SID))

# ===========================================
# 6.7: MERGE POST-DIAGNOSIS DATA AND CREATE CATEGORIES
# ===========================================
# Combine pre- and post-diagnosis data and create polypharmacy categories

# Merge post-diagnosis data into main dataset
df_summary <- df_summary %>%
  left_join(summary_after, by = "SID") %>%
  mutate(
    # Handle missing values for post-diagnosis data
    across(ends_with("_AFTER"), ~ if_else(is.na(.), 0L, .)),
    
    # Create polypharmacy categories for post-diagnosis period
    Unique_Drugs_ATC_CategoryAFTER = case_when(
      Unique_Drugs_ATC_AFTER <= 2 ~ "0–2 drugs",
      Unique_Drugs_ATC_AFTER <= 4 ~ "3–4 drugs",
      Unique_Drugs_ATC_AFTER <= 9 ~ "5–9 drugs",
      Unique_Drugs_ATC_AFTER >= 10 ~ "10+ drugs",
      TRUE ~ NA_character_
    ),
    
    # Create drug class categories for post-diagnosis period
    Unique_Drugs_ATC4_CategoryAFTER = case_when(
      Unique_Drugs_ATC4_AFTER <= 2 ~ "0–2 classes",
      Unique_Drugs_ATC4_AFTER <= 4 ~ "3–4 classes",
      Unique_Drugs_ATC4_AFTER <= 9 ~ "5–9 classes",
      Unique_Drugs_ATC4_AFTER >= 10 ~ "10+ classes",
      TRUE ~ NA_character_
    )
  )

# ===========================================
# 6.8: CONVERT TO ORDERED FACTORS
# ===========================================
# Convert post-diagnosis categories to ordered factors for proper analysis

# Convert categories to ordered factors for proper ordering
df_summary$Unique_Drugs_ATC_CategoryAFTER <- factor(
  df_summary$Unique_Drugs_ATC_CategoryAFTER,
  levels = c("0–2 drugs", "3–4 drugs", "5–9 drugs", "10+ drugs")
)

df_summary$Unique_Drugs_ATC4_CategoryAFTER <- factor(
  df_summary$Unique_Drugs_ATC4_CategoryAFTER,
  levels = c("0–2 classes", "3–4 classes", "5–9 classes", "10+ classes")
)

# ===========================================
# 6.9: SAVE FINAL DATASET
# ===========================================
# Save the complete dataset for further analysis

# Save final dataset as SPSS file
write_sav(df_summary, "polypharmacy_analysis_data.sav")




# ===========================================
# SECTION 7: VISUALIZATION
# ===========================================

# ===========================================
# 7.1: SET UP COLOR PALETTE
# ===========================================
# Define consistent color scheme for all plots
# Colors represent increasing levels of polypharmacy

color_palette <- c("#E76F51", "#F4A261", "#FFF3B0", "#A8D5BA")

# ===========================================
# 7.2: TEMPORAL TRENDS IN DRUG COMPOUNDS
# ===========================================
# Create stacked bar chart showing how polypharmacy patterns change over time
# This plot shows the proportion of patients in each drug count category by year

# Calculate proportions for temporal trends in drug compounds
category_proportions_ATC <- df_summary %>%
  group_by(CohortEntryPeriod, Unique_Drugs_ATC_CategoryAFTER) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(CohortEntryPeriod) %>%
  mutate(proportion = count / sum(count)) %>%
  ungroup()

# Reverse the order of levels for proper stacking (highest values on top)
category_proportions_ATC$Unique_Drugs_ATC_CategoryAFTER <- 
  factor(category_proportions_ATC$Unique_Drugs_ATC_CategoryAFTER, 
         levels = rev(levels(factor(category_proportions_ATC$Unique_Drugs_ATC_CategoryAFTER))))

# Create temporal trends plot for drug compounds
plotATC <- ggplot(category_proportions_ATC, aes(x = CohortEntryPeriod, y = proportion, fill = Unique_Drugs_ATC_CategoryAFTER)) +
  geom_bar(stat = "identity", position = "stack") +
  labs(
    x = "Year of AF diagnosis",
    y = "Proportion",
    title = "Temporal trends in drug compounds",
    fill = "Number of different \ndrug compounds"
  ) +
  theme_minimal(base_family = "sans") +
  theme(
    axis.text = element_text(size = 14, color = "black"),
    axis.title = element_text(size = 17, face = "bold"),
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
    axis.title.x = element_text(margin = margin(t = 15)),
    axis.title.y = element_text(margin = margin(r = 15)),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.title = element_text(size = 16, face = "bold"),
    legend.text = element_text(size = 14)
  ) +
  scale_y_continuous(labels = scales::percent, expand = c(0, 0)) +
  scale_x_discrete() +
  scale_fill_manual(values = color_palette)

# Display the plot
plotATC

# ===========================================
# 7.3: TEMPORAL TRENDS IN DRUG CLASSES
# ===========================================
# Create stacked bar chart showing how drug class usage changes over time
# This plot shows the proportion of patients in each drug class category by year

# Calculate proportions for temporal trends in drug classes
category_proportions_ATC4 <- df_summary %>%
  group_by(CohortEntryPeriod, Unique_Drugs_ATC4_CategoryAFTER) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(CohortEntryPeriod) %>%
  mutate(proportion = count / sum(count)) %>%
  ungroup()

# Reverse the order of levels for proper stacking (highest values on top)
category_proportions_ATC4$Unique_Drugs_ATC4_CategoryAFTER <- 
  factor(category_proportions_ATC4$Unique_Drugs_ATC4_CategoryAFTER, 
         levels = rev(levels(factor(category_proportions_ATC4$Unique_Drugs_ATC4_CategoryAFTER))))

# Create temporal trends plot for drug classes
plot_drug_classes <- ggplot(category_proportions_ATC4, aes(x = CohortEntryPeriod, y = proportion, fill = Unique_Drugs_ATC4_CategoryAFTER)) +
  geom_bar(stat = "identity", position = "stack") +
  labs(
    x = "Year of AF diagnosis",
    y = "Proportion",
    title = "Temporal trends in drug classes",
    fill = "Number of different \ndrug classes"
  ) +
  theme_minimal(base_family = "sans") +
  theme(
    axis.text = element_text(size = 14, color = "black"),
    axis.title = element_text(size = 17, face = "bold"),
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
    axis.title.x = element_text(margin = margin(t = 15)),
    axis.title.y = element_text(margin = margin(r = 15)),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.title = element_text(size = 16, face = "bold"),
    legend.text = element_text(size = 14)
  ) +
  scale_y_continuous(labels = scales::percent, expand = c(0, 0)) +
  scale_x_discrete() +
  scale_fill_manual(values = color_palette)

# Display the plot
plot_drug_classes

# ===========================================
# 7.4: POLYPHARMACY BY AGE GROUP
# ===========================================
# Analyze how polypharmacy patterns vary by age groups
# This helps understand age-related differences in medication complexity

# Create age groups for analysis
df_summary <- df_summary %>%
  mutate(AgeGroup = case_when(
    AgeJuly1stCohort < 40 ~ "<40",
    AgeJuly1stCohort >= 40 & AgeJuly1stCohort < 60 ~ "40–59",
    AgeJuly1stCohort >= 60 & AgeJuly1stCohort < 80 ~ "60–79",
    AgeJuly1stCohort >= 80 ~ "80+"
  ))

# Convert to ordered factor for proper age ordering
df_summary$AgeGroup <- factor(df_summary$AgeGroup, levels = c("<40", "40–59", "60–79", "80+"))

# ===========================================
# 7.5: DRUG COMPOUNDS BY AGE GROUP
# ===========================================
# Create plot showing drug compound usage patterns by age group

# Calculate proportions for drug compounds by age group
age_group_proportions_ATC <- df_summary %>%
  group_by(AgeGroup, Unique_Drugs_ATC_CategoryAFTER) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(AgeGroup) %>%
  mutate(proportion = count / sum(count)) %>%
  ungroup()

# Reverse factor levels for proper stacking (highest values on top)
age_group_proportions_ATC$Unique_Drugs_ATC_CategoryAFTER <- factor(
  age_group_proportions_ATC$Unique_Drugs_ATC_CategoryAFTER,
  levels = rev(levels(age_group_proportions_ATC$Unique_Drugs_ATC_CategoryAFTER))
)

# Define color palette for age group plots
color_palette_atc <- c("#E76F51", "#F4A261", "#FFF3B0", "#A8D5BA")

# Create drug compounds by age group plot
plotATC_by_age <- ggplot(age_group_proportions_ATC, aes(x = AgeGroup, y = proportion, fill = Unique_Drugs_ATC_CategoryAFTER)) +
  geom_bar(stat = "identity", position = "stack") +
  labs(
    x = "Age group",
    y = "Proportion",
    title = "Drug compound use by age group",
    fill = "Number of different \ndrug compounds"
  ) +
  theme_minimal(base_family = "sans") +
  theme(
    axis.text = element_text(size = 14, color = "black"),
    axis.title = element_text(size = 17, face = "bold", color = "black"),
    plot.title = element_text(size = 18, face = "bold", color = "black", hjust = 0.5),
    legend.title = element_text(face = "bold", size = 16),
    legend.text = element_text(size = 14)
  ) +
  scale_y_continuous(expand = c(0, 0), labels = scales::percent) +
  scale_fill_manual(values = color_palette_atc)

# Display the plot
plotATC_by_age

# ===========================================
# 7.6: DRUG CLASSES BY AGE GROUP
# ===========================================
# Create plot showing drug class usage patterns by age group

# Calculate proportions for drug classes by age group
age_group_proportions_ATC4 <- df_summary %>%
  group_by(AgeGroup, Unique_Drugs_ATC4_CategoryAFTER) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(AgeGroup) %>%
  mutate(proportion = count / sum(count)) %>%
  ungroup()

# Reverse factor levels for proper stacking (highest values on top)
age_group_proportions_ATC4$Unique_Drugs_ATC4_CategoryAFTER <- factor(
  age_group_proportions_ATC4$Unique_Drugs_ATC4_CategoryAFTER,
  levels = rev(levels(age_group_proportions_ATC4$Unique_Drugs_ATC4_CategoryAFTER))
)

# Define color palette for drug class plots
color_palette_atc4 <- c("#E76F51", "#F4A261", "#FFF3B0", "#A8D5BA")

# Create drug classes by age group plot
plotATC4_by_age <- ggplot(age_group_proportions_ATC4, aes(x = AgeGroup, y = proportion, fill = Unique_Drugs_ATC4_CategoryAFTER)) +
  geom_bar(stat = "identity", position = "stack") +
  labs(
    x = "Age group",
    y = "Proportion",
    title = "Drug class use by age group",
    fill = "Number of different \ndrug classes"
  ) +
  theme_minimal(base_family = "sans") +
  theme(
    axis.text = element_text(size = 14, color = "black"),
    axis.title = element_text(size = 17, face = "bold", color = "black"),
    plot.title = element_text(size = 18, face = "bold", color = "black", hjust = 0.5),
    legend.title = element_text(face = "bold", size = 16),
    legend.text = element_text(size = 14)
  ) +
  scale_y_continuous(expand = c(0, 0), labels = scales::percent) +
  scale_fill_manual(values = color_palette_atc4)

# Display the plot
plotATC4_by_age



# ===========================================
# SECTION 8: STATISTICAL ANALYSIS
# ===========================================

# ===========================================
# 8.1: LINEAR REGRESSION ANALYSIS
# ===========================================
# Analyze factors associated with polypharmacy using linear regression
# Both unadjusted and adjusted models are fitted


# ===========================================
# 8.2: PREPARE DATA FOR REGRESSION
# ===========================================
# Create variables suitable for regression analysis
# Age is scaled by 10 for interpretability (per 10-year increase)

# Prepare data for regression analysis
df_summary <- df_summary %>%
  mutate(
    Age10 = AgeJuly1stCohort / 10,                    # Age per 10 years
    SexCategory = factor(SexCategory),                # Ensure it's a factor
    Incometertiles = factor(Incometertiles, ordered = TRUE)  # Ensure ordering
  )

# ===========================================
# 8.3: UNADJUSTED MODELS
# ===========================================
# Run separate unadjusted models for each predictor
# This shows the crude association between each factor and polypharmacy

# List of predictors to analyze
predictors <- c("Age10", "SexCategory", "HypertensionBOAC", "CongestiveHeartFailureBOAC", 
                "HyperlipidemiaBOAC", "DiabetesBOAC", "AnyVascularDiseaseBOAC", 
                "IschemicStrokeBOAC", "BleedingsBOAC", "AlcoholBOAC", 
                "DementiaBOAC", "PsychiatricDiseaseBOAC", "Incometertiles")

# Run unadjusted linear models for each predictor
unadj_models <- lapply(predictors, function(var) {
  formula <- as.formula(paste("Unique_Drugs_ATC_AFTER ~", var))
  lm(formula, data = df_summary)
})
names(unadj_models) <- predictors

# ===========================================
# 8.4: ADJUSTED MODEL
# ===========================================
# Run multivariable model adjusting for all predictors simultaneously
# This shows independent associations after controlling for confounders

# Multivariable linear regression model
model_adj <- lm(Unique_Drugs_ATC_AFTER ~ Age10 + SexCategory +
                  HypertensionBOAC + CongestiveHeartFailureBOAC +
                  HyperlipidemiaBOAC + DiabetesBOAC + AnyVascularDiseaseBOAC +
                  IschemicStrokeBOAC + BleedingsBOAC + AlcoholBOAC +
                  DementiaBOAC + PsychiatricDiseaseBOAC + Incometertiles,
                data = df_summary)

# ===========================================
# 8.5: REGRESSION RESULTS SUMMARY FUNCTION
# ===========================================
# Create function to format regression results for publication
# Results show mean differences in number of drugs with 95% confidence intervals

# Summary function for linear models (rounded to 2 decimals)
summary_table_lm <- function(model) {
  tidy(model, conf.int = TRUE) %>%
    filter(term != "(Intercept)") %>%
    mutate(
      estimate = round(estimate, 2),
      conf.low = round(conf.low, 2),
      conf.high = round(conf.high, 2),
      p.value = round(p.value, 2)
    ) %>%
    rename(
      Mean_Diff = estimate,        # Mean difference in number of drugs
      CI_lower = conf.low,         # Lower 95% confidence interval
      CI_upper = conf.high         # Upper 95% confidence interval
    ) %>%
    select(term, Mean_Diff, CI_lower, CI_upper, p.value)
}

# ===========================================
# 8.6: PRINT REGRESSION RESULTS
# ===========================================
# Display results from both unadjusted and adjusted models

# Print unadjusted results
cat("\n--- UNADJUSTED LINEAR MODELS (Absolute differences) ---\n")
for (var in predictors) {
  cat("\nVariable:", var, "\n")
  print(summary_table_lm(unadj_models[[var]]))
}

# Print adjusted results
cat("\n--- ADJUSTED LINEAR MODEL (Absolute differences) ---\n")
print(summary_table_lm(model_adj))


# ===========================================
# 8.7: DISPLAY KEY PLOTS
# ===========================================
# Display the main plots for visual inspection

# Display key plots
plotATC4_by_age
plotATC_by_age
plotATC
plot_drug_classes

# ===========================================
# SECTION 9: SUBGROUP ANALYSES
# ===========================================

# ===========================================
# 9.1: AGE-BASED SUBGROUP ANALYSIS
# ===========================================
# Analyze polypharmacy patterns by age groups (<75 vs ≥75 years)
# This helps identify age-specific patterns in medication use

# Create age groups under and over 75 years
df_summary <- df_summary %>%
  mutate(Age75Group = if_else(AgeJuly1stCohort < 75, "<75", ">=75")) %>%
  mutate(Age75Group = factor(Age75Group, levels = c("<75", ">=75")))

# ===========================================
# 9.2: TEMPORAL TRENDS BY AGE SUBGROUP
# ===========================================
# Create faceted plots showing temporal trends separately for age groups

# Calculate proportions by age group and time period
temporal_trends_75 <- df_summary %>%
  group_by(Age75Group, CohortEntryPeriod, Unique_Drugs_ATC_CategoryAFTER) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(Age75Group, CohortEntryPeriod) %>%
  mutate(proportion = count / sum(count)) %>%
  ungroup()

# Reverse factor levels for proper stacking (highest values on top)
temporal_trends_75$Unique_Drugs_ATC_CategoryAFTER <- factor(
  temporal_trends_75$Unique_Drugs_ATC_CategoryAFTER,
  levels = rev(levels(df_summary$Unique_Drugs_ATC_CategoryAFTER))
)

# Define color palette for subgroup plots
color_palette <- c("#E76F51", "#F4A261", "#FFF3B0", "#A8D5BA")

# Create faceted plot for age subgroups
plotATC_by_age75 <- ggplot(temporal_trends_75, 
                           aes(x = CohortEntryPeriod, y = proportion, fill = Unique_Drugs_ATC_CategoryAFTER)) +
  geom_bar(stat = "identity", position = "stack") +
  facet_wrap(~Age75Group) +
  labs(
    x = "Year of AF diagnosis",
    y = "Proportion",
    title = "Temporal trends in drug compounds by age (<75 vs >=75)",
    fill = "Number of different \ndrug compounds"
  ) +
  theme_minimal(base_family = "sans") +
  theme(
    axis.text = element_text(size = 14, color = "black"),
    axis.title = element_text(size = 17, face = "bold"),
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
    axis.title.x = element_text(margin = margin(t = 15)),
    axis.title.y = element_text(margin = margin(r = 15)),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.title = element_text(size = 16, face = "bold"),
    legend.text = element_text(size = 14),
    strip.text = element_text(size = 16, face = "bold")  # Facet titles
  ) +
  scale_y_continuous(labels = scales::percent, expand = c(0, 0)) +
  scale_fill_manual(values = color_palette)

# Display the plot
plotATC_by_age75

# Print counts table for reference
temporal_trends_75

# ===========================================
# 9.3: SUMMARY STATISTICS BY AGE SUBGROUP
# ===========================================
# Calculate descriptive statistics for age subgroups

# Calculate summary statistics by age group
drugs_summary_age75 <- df_summary %>%
  mutate(Age75Group = if_else(AgeJuly1stCohort < 75, "<75", ">=75")) %>%
  group_by(Age75Group) %>%
  summarise(
    Mean_Unique_Drugs = mean(Unique_Drugs_ATC_AFTER, na.rm = TRUE),
    SD_Unique_Drugs = sd(Unique_Drugs_ATC_AFTER, na.rm = TRUE),
    Total_Patients = n(),
    .groups = "drop"
  )

# Display summary statistics
drugs_summary_age75


# ===========================================
# 9.4: STROKE AND CHA2DS2-VASc SUBGROUP ANALYSIS
# ===========================================
# Analyze polypharmacy patterns by stroke history and stroke risk score
# This helps understand how cardiovascular risk affects medication complexity

# ===========================================
# 9.5: CORRECT CHA2DS2-VASc SCORE
# ===========================================
# CHA2DS2-VASc score needs correction for sex (subtract 1 for females)
# This ensures proper interpretation of stroke risk

# Define CHA2DS2-VASc correctly (subtract 1 for females)
df_summary <- df_summary %>%
  mutate(
    CHA2DS2VASc_corrected = if_else(SexCategory == "N",
                                    INTERNATIONALCHADVASC - 1,
                                    INTERNATIONALCHADVASC)
  )

# ===========================================
# 9.6: SUMMARY STATISTICS BY STROKE HISTORY
# ===========================================
# Calculate descriptive statistics for patients with and without stroke history

# Calculate summary statistics by stroke history
stroke_stats <- df_summary %>%
  group_by(IschemicStrokeBOAC) %>%
  summarise(
    Mean_Unique_Drugs = mean(Unique_Drugs_ATC_AFTER, na.rm = TRUE),
    SD_Unique_Drugs   = sd(Unique_Drugs_ATC_AFTER, na.rm = TRUE),
    Total_Patients    = n(),
    .groups = "drop"
  )

# ===========================================
# 9.7: SUMMARY STATISTICS BY CHA2DS2-VASc SCORE
# ===========================================
# Calculate descriptive statistics for high vs low stroke risk groups
# CHA2DS2-VASc ≥4 indicates high stroke risk

# Calculate summary statistics by CHA2DS2-VASc score
chadsvasc_stats <- df_summary %>%
  mutate(CHA2DS2VASc4plus = if_else(CHA2DS2VASc_corrected >= 4, "≥4", "<4")) %>%
  group_by(CHA2DS2VASc4plus) %>%
  summarise(
    Mean_Unique_Drugs = mean(Unique_Drugs_ATC_AFTER, na.rm = TRUE),
    SD_Unique_Drugs   = sd(Unique_Drugs_ATC_AFTER, na.rm = TRUE),
    Total_Patients    = n(),
    .groups = "drop"
  )

# ===========================================
# 9.8: TEMPORAL TRENDS BY STROKE HISTORY
# ===========================================
# Create faceted plots showing temporal trends by stroke history

# Calculate proportions by stroke history and time period
stroke_trends <- df_summary %>%
  mutate(StrokeGroup = if_else(IschemicStrokeBOAC == 1, "Stroke", "No Stroke")) %>%
  group_by(StrokeGroup, CohortEntryPeriod, Unique_Drugs_ATC_CategoryAFTER) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(StrokeGroup, CohortEntryPeriod) %>%
  mutate(proportion = count / sum(count)) %>%
  ungroup()

# Reverse factor levels for proper stacking (highest values on top)
stroke_trends$Unique_Drugs_ATC_CategoryAFTER <- factor(
  stroke_trends$Unique_Drugs_ATC_CategoryAFTER,
  levels = rev(levels(df_summary$Unique_Drugs_ATC_CategoryAFTER))
)

# Define color palette for stroke subgroup plots
color_palette <- c("#E76F51", "#F4A261", "#FFF3B0", "#A8D5BA")

# Create faceted plot for stroke subgroups
plotATC_by_stroke <- ggplot(stroke_trends,
                            aes(x = CohortEntryPeriod, y = proportion, fill = Unique_Drugs_ATC_CategoryAFTER)) +
  geom_bar(stat = "identity", position = "stack") +
  facet_wrap(~StrokeGroup) +
  labs(
    x = "Year of AF diagnosis",
    y = "Proportion",
    title = "Temporal trends in drug compounds by stroke history",
    fill = "Number of different \ndrug compounds"
  ) +
  theme_minimal(base_family = "sans") +
  theme(
    axis.text = element_text(size = 14, color = "black"),
    axis.title = element_text(size = 17, face = "bold"),
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.title = element_text(size = 16, face = "bold"),
    legend.text = element_text(size = 14),
    strip.text = element_text(size = 16, face = "bold")
  ) +
  scale_y_continuous(labels = percent, expand = c(0, 0)) +
  scale_fill_manual(values = color_palette)

# ===========================================
# 9.9: TEMPORAL TRENDS BY CHA2DS2-VASc SCORE
# ===========================================
# Create faceted plots showing temporal trends by stroke risk score

# Calculate proportions by CHA2DS2-VASc score and time period
chadsvasc_trends <- df_summary %>%
  mutate(CHA2DS2VASc4plus = if_else(CHA2DS2VASc_corrected >= 4, "≥4", "<4")) %>%
  group_by(CHA2DS2VASc4plus, CohortEntryPeriod, Unique_Drugs_ATC_CategoryAFTER) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(CHA2DS2VASc4plus, CohortEntryPeriod) %>%
  mutate(proportion = count / sum(count)) %>%
  ungroup()

# Reverse factor levels for proper stacking (highest values on top)
chadsvasc_trends$Unique_Drugs_ATC_CategoryAFTER <- factor(
  chadsvasc_trends$Unique_Drugs_ATC_CategoryAFTER,
  levels = rev(levels(df_summary$Unique_Drugs_ATC_CategoryAFTER))
)

# Create faceted plot for CHA2DS2-VASc subgroups
plotATC_by_chadsvasc <- ggplot(chadsvasc_trends,
                               aes(x = CohortEntryPeriod, y = proportion, fill = Unique_Drugs_ATC_CategoryAFTER)) +
  geom_bar(stat = "identity", position = "stack") +
  facet_wrap(~CHA2DS2VASc4plus) +
  labs(
    x = "Year of AF diagnosis",
    y = "Proportion",
    title = "Temporal trends in drug compounds by stroke risk score",
    fill = "Number of different \ndrug compounds"
  ) +
  theme_minimal(base_family = "sans") +
  theme(
    axis.text = element_text(size = 14, color = "black"),
    axis.title = element_text(size = 17, face = "bold"),
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.title = element_text(size = 16, face = "bold"),
    legend.text = element_text(size = 14),
    strip.text = element_text(size = 16, face = "bold")
  ) +
  scale_y_continuous(labels = percent, expand = c(0, 0)) +
  scale_fill_manual(values = color_palette)

# ===========================================
# 9.10: DISPLAY SUBGROUP RESULTS
# ===========================================
# Display summary statistics and plots for subgroup analyses

# Display summary statistics
stroke_stats
chadsvasc_stats

# Display subgroup plots
plotATC_by_stroke
plotATC_by_chadsvasc

# ===========================================
# SECTION 10: STATISTICAL TESTS FOR SUBGROUPS
# ===========================================

# ===========================================
# 10.1: PREPARE VARIABLES FOR STATISTICAL TESTING
# ===========================================
# Create variables needed for statistical comparisons between subgroups

# Prepare variables for statistical testing
df_summary <- df_summary %>%
  mutate(
    Age75Group = if_else(AgeJuly1stCohort < 75, "<75", ">=75"),
    StrokeGroup = if_else(IschemicStrokeBOAC == 1, "Stroke", "No Stroke"),
    CHA2DS2VASc_corrected = if_else(SexCategory == "N",
                                    INTERNATIONALCHADVASC - 1,
                                    INTERNATIONALCHADVASC),
    CHA2DS2VASc4plus = if_else(CHA2DS2VASc_corrected >= 4, "≥4", "<4")
  )

# ===========================================
# 10.2: STATISTICAL TESTS FOR SUBGROUP COMPARISONS
# ===========================================
# Perform t-tests and Wilcoxon tests to compare drug counts between subgroups
# Both parametric and non-parametric tests are used for robustness

# Test for age groups (<75 vs ≥75)
t_age <- t.test(Unique_Drugs_ATC_AFTER ~ Age75Group, data = df_summary)
wilcox_age <- wilcox.test(Unique_Drugs_ATC_AFTER ~ Age75Group, data = df_summary)

# Test for stroke groups (Stroke vs No Stroke)
t_stroke <- t.test(Unique_Drugs_ATC_AFTER ~ StrokeGroup, data = df_summary)
wilcox_stroke <- wilcox.test(Unique_Drugs_ATC_AFTER ~ StrokeGroup, data = df_summary)

# Test for CHA2DS2-VASc groups (<4 vs ≥4)
t_chads <- t.test(Unique_Drugs_ATC_AFTER ~ CHA2DS2VASc4plus, data = df_summary)
wilcox_chads <- wilcox.test(Unique_Drugs_ATC_AFTER ~ CHA2DS2VASc4plus, data = df_summary)

# ===========================================
# 10.3: DISPLAY STATISTICAL TEST RESULTS
# ===========================================
# Display results from all statistical tests

# Print results from all tests
list(
  Age_ttest = t_age,
  Age_wilcox = wilcox_age,
  Stroke_ttest = t_stroke,
  Stroke_wilcox = wilcox_stroke,
  CHADS_ttest = t_chads,
  CHADS_wilcox = wilcox_chads
)

# ===========================================
# 10.4: SAVE SUBGROUP PLOTS
# ===========================================
# Save subgroup analysis plots as PDF files

# Save plots as PDF
ggsave("plotATC_by_age75.pdf", plotATC_by_age75, width = 10, height = 6)
ggsave("plotATC_by_stroke.pdf", plotATC_by_stroke, width = 10, height = 6)
ggsave("plotATC_by_chadsvasc.pdf", plotATC_by_chadsvasc, width = 10, height = 6)

# ===========================================
# SECTION 11: PUBLICATION-READY PLOTS
# ===========================================

# ===========================================
# 11.1: SET UP CUSTOM STYLING
# ===========================================
# Create publication-ready plots with consistent styling
# This section creates the final figures for publication

# Set up custom colors and style (similar to figure_2.R)
set.seed(123456)
my_colors <- c("#024B7B", "#5B7DB2", "#E19A3F", "#46BAC5", "#FF00FF",
               "#00FFFF", "#800080", "#008000", "#000080", "#FFA500")

# Create custom ggthemr style
my_style <- define_palette(
  swatch = my_colors,
  gradient = c(lower = my_colors[1L], upper = my_colors[2L])
)

# Set plot style
ggthemr(my_style)

# Color palette for the drug categories
color_palette <- c("#5A8A94", "#B6B298", "#FFD08F", "#8BB8C8")

# ===========================================
# 11.2: FIGURE 1: DRUG USE BY AGE GROUP
# ===========================================
# Create publication-ready plot showing drug compound use by age group
# This is the main figure showing age-related differences in polypharmacy

plotATC_by_age <- ggplot(age_group_proportions_ATC, aes(x = AgeGroup, y = proportion, fill = Unique_Drugs_ATC_CategoryAFTER)) +
  geom_bar(stat = "identity", position = "stack", width = 0.7, color = "black") +
  ggtitle("Drug compound use by age group") +
  theme_classic(base_family = "rosario") +
  labs(
    y = "Proportion",
    x = "Age group",
    fill = "Number of different \ndrug compounds"
  ) +
  theme(
    axis.text = element_text(size = 14),
    axis.title = element_text(size = 17),
    plot.margin = margin(20, 20, 20, 20),
    axis.title.x = element_text(face = "bold"), 
    axis.title.y = element_text(face = "bold"),
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5, margin = margin(b = 15)),
    legend.text = element_text(size = 14),
    legend.title = element_text(size = 16, face = "bold")
  ) +
  theme(axis.title.x = element_text(
    margin = margin(t = 19, unit = "pt")),
    axis.title.y = element_text(
      margin = margin(r = 15, unit = "pt"))) +
  scale_y_continuous(expand = c(0, 0), labels = scales::percent) +
  scale_fill_manual(values = color_palette)

# Display the plot
plotATC_by_age

# ===========================================
# 11.3: FIGURE 2: DRUG USE BY YEAR OF AF DIAGNOSIS
# ===========================================
# Create publication-ready plot showing temporal trends in drug compound use
# This figure shows how polypharmacy patterns have changed over time

plotATC <- ggplot(category_proportions_ATC, aes(x = CohortEntryPeriod, y = proportion, fill = Unique_Drugs_ATC_CategoryAFTER)) +
  geom_bar(stat = "identity", position = "stack", width = 0.7, color = "black") +
  ggtitle("Temporal trends in drug compounds") +
  theme_classic(base_family = "rosario") +
  labs(
    y = "Proportion",
    x = "Year of AF diagnosis",
    fill = "Number of different \ndrug compounds"
  ) +
  theme(
    axis.text = element_text(size = 14),
    axis.title = element_text(size = 17),
    plot.margin = margin(20, 20, 20, 20),
    axis.title.x = element_text(face = "bold"), 
    axis.title.y = element_text(face = "bold"),
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5, margin = margin(b = 15)),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.text = element_text(size = 14),
    legend.title = element_text(size = 16, face = "bold")
  ) +
  theme(axis.title.x = element_text(
    margin = margin(t = 19, unit = "pt")),
    axis.title.y = element_text(
      margin = margin(r = 15, unit = "pt"))) +
  scale_y_continuous(labels = scales::percent, expand = c(0, 0)) +
  scale_x_discrete() +
  scale_fill_manual(values = color_palette)

# Display the plot
plotATC

# ===========================================
# 11.4: SAVE PUBLICATION-READY PLOTS
# ===========================================
# Save plots in multiple formats for publication and presentation
# High-resolution images suitable for journals and presentations

# Define file paths for Figure 1 (Age group analysis)
pdf_file1 <- "Figure1_DrugUse_by_Age.pdf"
png_file1 <- "Figure1_DrugUse_by_Age.png"
tiff_file1 <- "Figure1_DrugUse_by_Age.tiff"
jpeg_file1 <- "Figure1_DrugUse_by_Age.jpeg"

# Define file paths for Figure 2 (Temporal trends)
pdf_file2 <- "Figure2_DrugUse_by_Year.pdf"
png_file2 <- "Figure2_DrugUse_by_Year.png"
tiff_file2 <- "Figure2_DrugUse_by_Year.tiff"
jpeg_file2 <- "Figure2_DrugUse_by_Year.jpeg"

# Save Figure 1 as PDF with high resolution
ggsave(pdf_file1, plotATC_by_age, dpi = 300, bg = "white", width = 7, height = 6)

# Load PDF and convert to other formats
pdf_image1 <- magick::image_read_pdf(pdf_file1, density = 300)

# Save Figure 1 in multiple formats
image_write(pdf_image1, path = png_file1, format = "png", density = 300)
image_write(pdf_image1, path = tiff_file1, format = "tiff", density = 300, compression = "LZW")
image_write(pdf_image1, path = jpeg_file1, format = "jpeg", density = 300, quality = 100)

# Save Figure 2 as PDF with high resolution
ggsave(pdf_file2, plotATC, dpi = 300, bg = "white", width = 7, height = 6)

# Load PDF and convert to other formats
pdf_image2 <- magick::image_read_pdf(pdf_file2, density = 300)

# Save Figure 2 in multiple formats
image_write(pdf_image2, path = png_file2, format = "png", density = 300)
image_write(pdf_image2, path = tiff_file2, format = "tiff", density = 300, compression = "LZW")
image_write(pdf_image2, path = jpeg_file2, format = "jpeg", density = 300, quality = 100)

# Clean up variables to free memory
rm(pdf_file1, png_file1, tiff_file1, jpeg_file1, pdf_image1,
   pdf_file2, png_file2, tiff_file2, jpeg_file2, pdf_image2)

# ===========================================
# END OF SCRIPT
# ===========================================
# This script has completed the polypharmacy analysis for atrial fibrillation patients
# All plots have been saved and the final dataset is available as 'niklas_data_2.sav'

