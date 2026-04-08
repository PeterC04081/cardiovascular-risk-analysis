# ==========================================================
# 01_data_cleaning.R - Data Loading, Cleaning & Descriptive Statistics
# Data source: Kaggle Cardiovascular Disease Dataset (70,000 records)
# Goal: Clean raw data and compute derived features (age_years, BMI)
#       for downstream regression analysis
# ==========================================================

# == Part 1: Load Data ==

# read.csv() 读取CSV文件
# sep = ";" 因为这个数据集用分号分隔
cardio <- read.csv("data/cardio_train.csv", sep = ";")

head(cardio)
str(cardio)
nrow(cardio)  # 70000

# == Column Description ==
# 
# [Demographics / Physical]
# id          - Patient ID (not used in analysis)
# age         - Age in days (needs conversion to years)
# gender      - Sex (1=Female, 2=Male)
# height      - Height (cm)
# weight      - Weight (kg)
#
# [Biomarkers / Clinical]
# ap_hi       - Systolic blood pressure (mmHg)
#               Normal < 120, Hypertension >= 140
# ap_lo       - Diastolic blood pressure (mmHg)
#               Normal < 80, Hypertension >= 90
# cholesterol - Cholesterol level (1=Normal, 2=Above normal, 3=Well above normal)
# gluc        - Glucose level (1=Normal, 2=Above normal, 3=Well above normal)
#
# [Lifestyle]
# smoke       - Smoking status (0=No, 1=Yes)
# alco        - Alcohol intake (0=No, 1=Yes)
# active      - Physical activity (0=No, 1=Yes)
#
# [Target]
# cardio      - Cardiovascular disease (0=Absent, 1=Present)


# == Part 2: Data Cleaning ==

# --- 2.1 Convert age from days to years ---
cardio$age_years <- round(cardio$age / 365.25)

# --- 2.2 Compute BMI ---
# BMI = weight(kg) / height(m)^2
cardio$bmi <- cardio$weight / (cardio$height / 100)^2

# --- 2.3 Remove outliers ---
cat("Rows before cleaning:", nrow(cardio), "\n")

# Systolic BP: keep 60-250 mmHg
cardio <- cardio[cardio$ap_hi > 60 & cardio$ap_hi < 250, ]

# Diastolic BP: keep 40-200 mmHg
cardio <- cardio[cardio$ap_lo > 40 & cardio$ap_lo < 200, ]

# Systolic must exceed diastolic
cardio <- cardio[cardio$ap_hi > cardio$ap_lo, ]

# Height: keep 100-220 cm
cardio <- cardio[cardio$height > 100 & cardio$height < 220, ]

# Weight: keep 30-250 kg
cardio <- cardio[cardio$weight > 30 & cardio$weight < 250, ]

# BMI: keep 10-60
cardio <- cardio[cardio$bmi > 10 & cardio$bmi < 60, ]

cat("Rows after cleaning:", nrow(cardio), "\n")

# --- 2.4 Recode gender ---
# Original: 1=Female, 2=Male -> Convert to: 0=Female, 1=Male
cardio$gender_num <- ifelse(cardio$gender == 2, 1, 0)


# == Part 3: Descriptive Statistics ==

summary(cardio[, c("age_years", "gender_num", "ap_hi", "ap_lo",
                   "cholesterol", "gluc", "bmi", "smoke", "alco",
                   "active", "cardio")])

# --- 3.1 CVD prevalence ---
cat("\nCardiovascular disease distribution:\n")
table(cardio$cardio)
cat("Prevalence:", round(mean(cardio$cardio) * 100, 1), "%\n")

# --- 3.2 Gender distribution ---
cat("\nGender distribution (0=Female, 1=Male):\n")
table(cardio$gender_num)

# --- 3.3 Group means by CVD status ---
cat("\nFeature means by CVD status:\n")
aggregate(cbind(age_years, ap_hi, ap_lo, cholesterol, gluc, bmi) ~ cardio,
          data = cardio, FUN = mean)


# == Part 4: Save Cleaned Data ==

write.csv(cardio, "data/cardio_clean.csv", row.names = FALSE)

cat("\nCleaned data saved to data/cardio_clean.csv\n")
cat("Total records:", nrow(cardio), "\n")
cat("Total columns:", ncol(cardio), "\n")
