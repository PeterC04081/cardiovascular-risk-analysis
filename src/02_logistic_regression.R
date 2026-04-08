# ==========================================================
# 02_logistic_regression.R - PCA + Logistic Regression Analysis
# Prerequisite: Run 01_data_cleaning.R first to generate cardio_clean.csv
# Goal: Quantify each biomarker's contribution to CVD risk
#       using odds ratios from logistic regression
# ==========================================================

# == Part 1: Load Data and Packages ==

library(factoextra)   # PCA visualization
library(ggplot2)

cardio <- read.csv("data/cardio_clean.csv")

# Select features for analysis
features <- cardio[, c("age_years",    # Age (years)
                       "gender_num",   # Sex (0=Female, 1=Male)
                       "ap_hi",        # Systolic BP (mmHg)
                       "ap_lo",        # Diastolic BP (mmHg)
                       "cholesterol",  # Cholesterol level (1/2/3)
                       "gluc",         # Glucose level (1/2/3)
                       "bmi",          # Body mass index
                       "smoke",        # Smoking (0/1)
                       "alco",         # Alcohol (0/1)
                       "active")]      # Physical activity (0/1)

features_scaled <- scale(features)


# == Part 2: PCA Visualization ==

pca_result <- prcomp(features_scaled)
summary(pca_result)

# --- 2.1 PCA scatter plot colored by CVD status ---
pca_df <- data.frame(PC1 = pca_result$x[,1],
                     PC2 = pca_result$x[,2],
                     cardio = as.factor(cardio$cardio))

ggplot(pca_df, aes(x = PC1, y = PC2, color = cardio)) +
  geom_point(alpha = 0.3, size = 0.5) +
  scale_color_manual(values = c("0" = "steelblue", "1" = "red"),
                     labels = c("No CVD", "CVD")) +
  labs(title = "PCA - Colored by Cardiovascular Disease",
       x = paste0("PC1 (", round(summary(pca_result)$importance[2,1]*100, 1), "%)"),
       y = paste0("PC2 (", round(summary(pca_result)$importance[2,2]*100, 1), "%)")) +
  theme_minimal()

# --- 2.2 PCA variable contribution plot ---
fviz_pca_var(pca_result, col.var = "contrib",
             gradient.cols = c("blue", "yellow", "red"),
             repel = TRUE) +
  labs(title = "PCA Variable Contributions")


# == Part 3: Logistic Regression ==
# Logistic regression is appropriate here because the outcome (cardio)
# is binary (0/1). It models the log-odds of disease as a linear
# combination of predictors, yielding odds ratios for interpretation.

# --- 3.1 Fit model ---
# Includes cholesterol * gluc interaction term
model <- glm(cardio ~ age_years + gender_num + ap_hi + ap_lo +
               cholesterol + gluc + cholesterol * gluc + bmi + smoke + alco + active,
             data = cardio, family = binomial)

cat("\n====================================\n")
cat("Logistic Regression Results\n")
cat("====================================\n")
summary(model)


# --- 3.2 Odds Ratios ---
# exp(coefficient) converts log-odds to odds ratios:
#   OR = 1: no effect
#   OR > 1: increases risk (e.g., OR=1.5 means 50% higher odds)
#   OR < 1: decreases risk (e.g., OR=0.8 means 20% lower odds)

odds_ratios <- exp(coef(model))
ci <- exp(confint(model))

or_table <- data.frame(
  Variable = names(odds_ratios),
  OddsRatio = round(odds_ratios, 4),
  CI_Lower = round(ci[, 1], 4),
  CI_Upper = round(ci[, 2], 4),
  P_Value = round(summary(model)$coefficients[, 4], 6)
)
or_table <- or_table[-1, ]  # Remove intercept

cat("\n====================================\n")
cat("Odds Ratio Table\n")
cat("====================================\n")
cat("OR > 1 = increases risk, OR < 1 = decreases risk\n\n")
print(or_table, row.names = FALSE)


# --- 3.3 Forest plot of odds ratios ---
ggplot(or_table, aes(x = OddsRatio, y = reorder(Variable, OddsRatio))) +
  geom_point(size = 3, color = "darkblue") +
  geom_errorbarh(aes(xmin = CI_Lower, xmax = CI_Upper), height = 0.2, color = "darkblue") +
  geom_vline(xintercept = 1, linetype = "dashed", color = "red") +
  labs(title = "Odds Ratios for Cardiovascular Disease Risk",
       subtitle = "OR > 1 = increases risk, OR < 1 = decreases risk",
       x = "Odds Ratio (95% CI)",
       y = "") +
  theme_minimal() +
  theme(plot.title = element_text(face = "bold"))


# --- 3.4 Risk interpretation per biomarker ---
cat("\n====================================\n")
cat("Biomarker Risk Interpretation\n")
cat("====================================\n")
for (i in 1:nrow(or_table)) {
  var_name <- or_table$Variable[i]
  or_val <- or_table$OddsRatio[i]
  p_val <- or_table$P_Value[i]
  sig <- ifelse(p_val < 0.001, "***", ifelse(p_val < 0.01, "**", ifelse(p_val < 0.05, "*", "n.s.")))
  
  if (or_val > 1) {
    pct_change <- round((or_val - 1) * 100, 2)
    cat(sprintf("%-20s: OR=%.4f, risk increases by %.2f%% %s\n", var_name, or_val, pct_change, sig))
  } else {
    pct_change <- round((1 - or_val) * 100, 2)
    cat(sprintf("%-20s: OR=%.4f, risk decreases by %.2f%% %s\n", var_name, or_val, pct_change, sig))
  }
}
cat("\n*** p<0.001  ** p<0.01  * p<0.05  n.s.=not significant\n")


# --- 3.5 Model evaluation ---
cardio$predicted_prob <- predict(model, type = "response")
summary(cardio$predicted_prob)

cardio$predicted_class <- ifelse(cardio$predicted_prob > 0.5, 1, 0)

cat("\n====================================\n")
cat("Model Prediction Accuracy\n")
cat("====================================\n")
confusion <- table(Actual = cardio$cardio, Predicted = cardio$predicted_class)
print(confusion)

accuracy <- sum(diag(confusion)) / sum(confusion)
cat("\nAccuracy:", round(accuracy * 100, 2), "%\n")

sensitivity <- confusion[2,2] / sum(confusion[2,])
cat("Sensitivity (Recall):", round(sensitivity * 100, 2), "%\n")

specificity <- confusion[1,1] / sum(confusion[1,])
cat("Specificity:", round(specificity * 100, 2), "%\n")


# --- 3.6 ROC Curve and AUC ---
if (!require(pROC)) install.packages("pROC")
library(pROC)

roc_obj <- roc(cardio$cardio, cardio$predicted_prob)
auc_value <- auc(roc_obj)
cat("\nAUC:", round(auc_value, 4), "\n")

plot(roc_obj, main = paste0("ROC Curve (AUC = ", round(auc_value, 3), ")"),
     col = "darkblue", lwd = 2)
abline(a = 0, b = 1, lty = 2, col = "gray")


# == Part 4: Save Results ==
write.csv(or_table, "data/odds_ratio_results.csv", row.names = FALSE)
write.csv(cardio, "data/cardio_with_predictions_logistic.csv", row.names = FALSE)
cat("\nResults saved:\n")
cat("- data/odds_ratio_results.csv\n")
cat("- data/cardio_with_predictions_logistic.csv\n")
