# Cardiovascular Disease Risk Analysis

Stratifying cardiac patients by bleeding and thrombotic risk to enable earlier clinical intervention. This repo contains the current analysis pipeline using a public dataset as a development platform.

## What this does

Uses PCA, logistic regression, and a linear probability model to quantify how clinical biomarkers and lifestyle factors contribute to cardiovascular disease risk, based on a 70,000-patient dataset from Kaggle.

Main findings so far: systolic BP and cholesterol are the strongest risk factors; physical activity is protective; both models get ~72% accuracy with AUC ~0.78.

## Data

Download `cardio_train.csv` from [Kaggle](https://www.kaggle.com/datasets/sulianova/cardiovascular-disease-dataset) and put it in `data/`.

70k patient records, 11 features (demographics, biomarkers, lifestyle), binary CVD outcome.

## Structure

```
src/
  01_data_cleaning.R          - load, clean, descriptive stats -> cardio_clean.csv
  02_logistic_regression.R    - PCA + logistic regression + odds ratios + ROC
  03_linear_regression.R      - PCA + linear probability model + VIF + ROC
data/
  (put cardio_train.csv here)
```

Run in order:
```r
source("src/01_data_cleaning.R")
source("src/02_logistic_regression.R")
source("src/03_linear_regression.R")
```

Requires R >= 4.0 and packages: `ggplot2`, `factoextra`, `pROC`, `car`.

## Methods

PCA on standardized features to visualize CVD vs non-CVD separation. Logistic regression (binomial GLM) with a cholesterol × glucose interaction term for odds ratio estimation. Linear probability model (OLS on binary outcome) for directly interpretable probability-scale coefficients, with VIF to check collinearity. Both models evaluated with confusion matrix, sensitivity/specificity, and ROC/AUC.

## Context

Part of an ongoing project on cardiovascular patient risk stratification under Prof. Wenrui Hao at Penn State. Currently using this public dataset for development; future work will use richer clinical data (e.g., MIMIC-IV) with coagulation indicators, cardiac enzymes, and renal function markers.
