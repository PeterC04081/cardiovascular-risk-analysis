# Cardiovascular Disease Risk Analysis

Biomarker-based risk factor analysis for cardiovascular disease (CVD) using PCA dimensionality reduction, logistic regression, and linear probability modeling on a 70,000-patient clinical dataset.

## Overview

This project investigates how clinical biomarkers and lifestyle factors contribute to cardiovascular disease risk. The analysis pipeline includes:

1. **Data cleaning** — outlier removal, feature engineering (BMI, age conversion), and descriptive statistics
2. **PCA visualization** — dimensionality reduction to explore data structure and variable contributions
3. **Logistic regression** — odds ratio estimation with 95% confidence intervals and a cholesterol × glucose interaction term
4. **Linear probability model** — direct probability-scale coefficients with VIF-based collinearity diagnostics
5. **Model evaluation** — confusion matrix, accuracy, sensitivity, specificity, ROC curves, and AUC

## Key Findings

- Systolic blood pressure (`ap_hi`) and cholesterol are the strongest risk factors for CVD
- Physical activity (`active`) is a significant protective factor
- Both models achieve ~72% classification accuracy with AUC ~0.78
- Logistic and linear models yield consistent variable importance rankings

## Data

**Source:** [Kaggle — Cardiovascular Disease Dataset](https://www.kaggle.com/datasets/sulianova/cardiovascular-disease-dataset)

The dataset contains 70,000 patient records with 11 features covering demographics, clinical biomarkers, and lifestyle factors. The target variable indicates presence or absence of cardiovascular disease.

To reproduce the analysis, download `cardio_train.csv` from the link above and place it in the `data/` directory.

## Project Structure

```
cardiovascular-risk-analysis/
├── README.md
├── data/                          # Place cardio_train.csv here
├── src/
│   ├── 01_data_cleaning.R         # Data loading, cleaning, descriptive stats
│   ├── 02_logistic_regression.R   # PCA + logistic regression + odds ratios
│   └── 03_linear_regression.R     # PCA + linear probability model + VIF
```

## Requirements

- R (>= 4.0)
- R packages: `ggplot2`, `factoextra`, `pROC`, `car`

Install dependencies in R:
```r
install.packages(c("ggplot2", "factoextra", "pROC", "car"))
```

## Usage

Run the scripts sequentially from the project root directory:

```r
source("src/01_data_cleaning.R")         # Generates data/cardio_clean.csv
source("src/02_logistic_regression.R")   # Logistic regression analysis
source("src/03_linear_regression.R")     # Linear regression analysis
```

## Methods

### PCA
Principal Component Analysis is applied to standardized features to visualize the separation (or overlap) between CVD and non-CVD patients in reduced dimensions, and to examine which variables drive the most variance.

### Logistic Regression
A binomial GLM models log-odds of CVD as a function of all 10 predictors plus a cholesterol × glucose interaction. Exponentiated coefficients yield odds ratios with 95% confidence intervals. Model discrimination is evaluated via ROC/AUC.

### Linear Probability Model
An OLS regression on the binary outcome provides coefficients directly interpretable as changes in CVD probability (in percentage points) per unit increase in each predictor. Variance Inflation Factors (VIF) are computed to check for multicollinearity.

## Context

This analysis is part of an ongoing research project on cardiovascular patient risk stratification under Prof. Wenrui Hao at Penn State. The current work uses this public dataset as a development platform; future work will incorporate richer clinical data sources (e.g., MIMIC-IV) with additional biomarkers including coagulation indicators, cardiac enzymes, and renal function markers.

## License

This project is for academic and research purposes.
