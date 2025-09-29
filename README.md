# Polypharmacy Analysis in Atrial Fibrillation Patients

Analysis of polypharmacy patterns in Finnish AF patients using FinACAF registry data.

**Author:** Ville Langén  
**License:** MIT

## Data Sources

- `prescriptions_before_af.sav` - Drug prescriptions before AF diagnosis
- `patient_demographics.sav` - Patient demographics and comorbidities  
- `income_data.sav` - Income tertiles and cohort information
- `prescriptions_after_af.sav` - Drug prescriptions after AF diagnosis

## Requirements

```r
install.packages(c("haven", "dplyr", "tidyr", "lubridate", "tidyverse", 
                   "RColorBrewer", "ggplot2", "scales", "broom", "magick"))
```

## Usage

```r
source("Polypharmacy_FinACAF.R")
```

## Outputs

- Publication-ready figures (PDF, PNG, TIFF, JPEG)
- Final dataset: `polypharmacy_analysis_data.sav`
- Statistical analysis results

## Analysis

- Temporal trends in drug use (2007-2018)
- Age-related polypharmacy patterns
- Subgroup analyses by stroke risk and comorbidities
- Linear regression models for polypharmacy predictors
