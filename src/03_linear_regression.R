# ==========================================================
# 03_linear_regression.R - PCA + Linear Regression Risk Analysis
# Prerequisite: Run 01_data_cleaning.R first to generate cardio_clean.csv
# Goal: Quantify each biomarker's contribution to CVD risk
#       using linear probability model coefficients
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


# == Part 3: Linear Probability Model ==
# A linear regression on a binary outcome (linear probability model).
# Coefficients are directly interpretable as changes in probability:
#   coef = 0.05 means a 1-unit increase raises CVD probability by 5 percentage points.

# --- 3.1 Fit model ---
model <- lm(cardio ~ age_years + gender_num + ap_hi + ap_lo +
              cholesterol + gluc + bmi + smoke + alco + active,
            data = cardio)

cat("\n====================================\n")
cat("Linear Regression Results\n")
cat("====================================\n")
summary(model)

# --- 3.1.1 Multicollinearity check (VIF) ---
if (!require(car)) install.packages("car")
library(car)

cat("\n====================================\n")
cat("Variance Inflation Factor (VIF)\n")
cat("====================================\n")
vif_values <- vif(model)
print(vif_values)
cat("\nVIF < 5: low collinearity | VIF 5-10: moderate | VIF > 10: severe\n")


# --- 3.2 Coefficient table ---
coefs <- summary(model)$coefficients
ci <- confint(model)

risk_table <- data.frame(
  Variable = rownames(coefs),
  Coefficient = round(coefs[, 1], 6),
  CI_Lower = round(ci[, 1], 6),
  CI_Upper = round(ci[, 2], 6),
  P_Value = round(coefs[, 4], 6)
)
risk_table <- risk_table[-1, ]  # Remove intercept

cat("\n====================================\n")
cat("Risk Contribution per Biomarker (Regression Coefficients)\n")
cat("====================================\n")
cat("Coefficient > 0 = increases risk, < 0 = decreases risk\n")
cat("Interpretation: per 1-unit increase, CVD probability changes by this amount\n\n")
print(risk_table, row.names = FALSE)


# --- 3.3 Risk interpretation per biomarker ---
cat("\n====================================\n")
cat("Biomarker Risk Interpretation\n")
cat("====================================\n")
for (i in 1:nrow(risk_table)) {
  var_name <- risk_table$Variable[i]
  coef_val <- risk_table$Coefficient[i]
  p_val <- risk_table$P_Value[i]
  sig <- ifelse(p_val < 0.001, "***",
                ifelse(p_val < 0.01, "**",
                       ifelse(p_val < 0.05, "*", "n.s.")))
  
  pct_change <- round(coef_val * 100, 2)
  
  if (coef_val > 0) {
    cat(sprintf("%-15s: +%.2f percentage points per unit %s\n",
                var_name, pct_change, sig))
  } else {
    cat(sprintf("%-15s: %.2f percentage points per unit %s\n",
                var_name, pct_change, sig))
  }
}
cat("\n*** p<0.001  ** p<0.01  * p<0.05  n.s.=not significant\n")

# --- Clinical examples ---
cat("\n====================================\n")
cat("Clinical Examples\n")
cat("====================================\n")
ap_hi_coef <- risk_table$Coefficient[risk_table$Variable == "ap_hi"]
chol_coef <- risk_table$Coefficient[risk_table$Variable == "cholesterol"]
age_coef <- risk_table$Coefficient[risk_table$Variable == "age_years"]
active_coef <- risk_table$Coefficient[risk_table$Variable == "active"]

cat(sprintf("- Systolic BP 120 -> 150 (+30 mmHg): risk increases by %.1f pp\n",
            ap_hi_coef * 30 * 100))
cat(sprintf("- Cholesterol normal(1) -> high(3) (+2 levels): risk increases by %.1f pp\n",
            chol_coef * 2 * 100))
cat(sprintf("- Age 40 -> 60 (+20 years): risk increases by %.1f pp\n",
            age_coef * 20 * 100))
cat(sprintf("- Becoming physically active (0 -> 1): risk decreases by %.1f pp\n",
            abs(active_coef) * 100))


# --- 3.4 Forest plot of coefficients ---
ggplot(risk_table, aes(x = Coefficient, y = reorder(Variable, Coefficient))) +
  geom_point(size = 3, color = "darkblue") +
  geom_errorbarh(aes(xmin = CI_Lower, xmax = CI_Upper),
                 height = 0.2, color = "darkblue") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "red") +
  labs(title = "Linear Regression Coefficients for CVD Risk",
       subtitle = "Coefficient > 0 = increases risk, < 0 = decreases risk",
       x = "Coefficient (change in probability per unit increase)",
       y = "") +
  theme_minimal() +
  theme(plot.title = element_text(face = "bold"))


# --- 3.5 Model evaluation ---
cardio$predicted_risk <- predict(model)

cat("\n====================================\n")
cat("Predicted Risk Distribution\n")
cat("====================================\n")
cat("Min:", round(min(cardio$predicted_risk), 4), "\n")
cat("Max:", round(max(cardio$predicted_risk), 4), "\n")
cat("Mean:", round(mean(cardio$predicted_risk), 4), "\n")

cardio$predicted_class <- ifelse(cardio$predicted_risk > 0.5, 1, 0)

confusion <- table(Actual = cardio$cardio, Predicted = cardio$predicted_class)
cat("\nConfusion Matrix:\n")
print(confusion)

accuracy <- sum(diag(confusion)) / sum(confusion)
cat("\nAccuracy:", round(accuracy * 100, 2), "%\n")

sensitivity <- confusion[2,2] / sum(confusion[2,])
cat("Sensitivity:", round(sensitivity * 100, 2), "%\n")

specificity <- confusion[1,1] / sum(confusion[1,])
cat("Specificity:", round(specificity * 100, 2), "%\n")

r_squared <- summary(model)$r.squared
adj_r_squared <- summary(model)$adj.r.squared
cat("\nR-squared:", round(r_squared, 4),
    "(model explains", round(r_squared * 100, 1), "% of variance)\n")
cat("Adjusted R-squared:", round(adj_r_squared, 4), "\n")


# --- 3.6 ROC Curve and AUC ---
if (!require(pROC)) install.packages("pROC")
library(pROC)

roc_obj <- roc(cardio$cardio, cardio$predicted_risk)
auc_value <- auc(roc_obj)
cat("\nAUC:", round(auc_value, 4), "\n")

plot(roc_obj, main = paste0("ROC Curve (AUC = ", round(auc_value, 3), ")"),
     col = "darkblue", lwd = 2)
abline(a = 0, b = 1, lty = 2, col = "gray")


# == Part 4: Save Results ==
write.csv(risk_table, "data/risk_coefficients.csv", row.names = FALSE)
write.csv(cardio, "data/cardio_with_predictions_linear.csv", row.names = FALSE)
cat("\nResults saved:\n")
cat("- data/risk_coefficients.csv\n")
cat("- data/cardio_with_predictions_linear.csv\n")
