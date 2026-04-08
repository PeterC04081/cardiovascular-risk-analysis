# 01_data_cleaning.R
# Load and clean Kaggle Cardiovascular Disease Dataset (70k records)
# Outputs cardio_clean.csv for downstream analysis

cardio <- read.csv("data/cardio_train.csv", sep = ";")

head(cardio)
str(cardio)
nrow(cardio)  # 70000

# Column notes:
# id - patient ID (unused)
# age - in days, needs conversion
# gender - 1=Female, 2=Male
# height (cm), weight (kg)
# ap_hi - systolic BP (mmHg), ap_lo - diastolic BP (mmHg)
# cholesterol - 1=normal, 2=above normal, 3=well above normal
# gluc - same scale as cholesterol
# smoke, alco, active - binary 0/1
# cardio - target, 0=no CVD, 1=CVD

# convert age to years
cardio$age_years <- round(cardio$age / 365.25)

# compute BMI
cardio$bmi <- cardio$weight / (cardio$height / 100)^2

# remove outliers
cat("Rows before cleaning:", nrow(cardio), "\n")

cardio <- cardio[cardio$ap_hi > 60 & cardio$ap_hi < 250, ]
cardio <- cardio[cardio$ap_lo > 40 & cardio$ap_lo < 200, ]
cardio <- cardio[cardio$ap_hi > cardio$ap_lo, ]       # systolic must exceed diastolic
cardio <- cardio[cardio$height > 100 & cardio$height < 220, ]
cardio <- cardio[cardio$weight > 30 & cardio$weight < 250, ]
cardio <- cardio[cardio$bmi > 10 & cardio$bmi < 60, ]

cat("Rows after cleaning:", nrow(cardio), "\n")

# recode gender: 1=Female,2=Male -> 0=Female,1=Male
cardio$gender_num <- ifelse(cardio$gender == 2, 1, 0)


# descriptive stats
summary(cardio[, c("age_years", "gender_num", "ap_hi", "ap_lo",
                   "cholesterol", "gluc", "bmi", "smoke", "alco",
                   "active", "cardio")])

cat("\nCVD distribution:\n")
table(cardio$cardio)
cat("Prevalence:", round(mean(cardio$cardio) * 100, 1), "%\n")

cat("\nGender distribution (0=F, 1=M):\n")
table(cardio$gender_num)

cat("\nMeans by CVD status:\n")
aggregate(cbind(age_years, ap_hi, ap_lo, cholesterol, gluc, bmi) ~ cardio,
          data = cardio, FUN = mean)


# save
write.csv(cardio, "data/cardio_clean.csv", row.names = FALSE)
cat("\nSaved cardio_clean.csv:", nrow(cardio), "rows,", ncol(cardio), "cols\n")
