# 03_linear_regression.R
# PCA + linear probability model on cleaned CVD data
# Run 01_data_cleaning.R first

library(factoextra)
library(ggplot2)

cardio <- read.csv("data/cardio_clean.csv")

features <- cardio[, c("age_years", "gender_num", "ap_hi", "ap_lo",
                       "cholesterol", "gluc", "bmi", "smoke", "alco", "active")]
features_scaled <- scale(features)


# PCA
pca_result <- prcomp(features_scaled)
summary(pca_result)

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

fviz_pca_var(pca_result, col.var = "contrib",
             gradient.cols = c("blue", "yellow", "red"),
             repel = TRUE) +
  labs(title = "PCA Variable Contributions")


# linear probability model
# coefficients = change in P(CVD) per unit increase
model <- lm(cardio ~ age_years + gender_num + ap_hi + ap_lo +
              cholesterol + gluc + bmi + smoke + alco + active,
            data = cardio)

cat("\nLinear Regression Results\n")
summary(model)

# VIF check
if (!require(car)) install.packages("car")
library(car)

cat("\nVIF\n")
vif_values <- vif(model)
print(vif_values)


# coefficient table + 95% CI
coefs <- summary(model)$coefficients
ci <- confint(model)

risk_table <- data.frame(
  Variable = rownames(coefs),
  Coefficient = round(coefs[, 1], 6),
  CI_Lower = round(ci[, 1], 6),
  CI_Upper = round(ci[, 2], 6),
  P_Value = round(coefs[, 4], 6)
)
risk_table <- risk_table[-1, ]

cat("\nCoefficient Table\n")
print(risk_table, row.names = FALSE)


# per-variable interpretation
cat("\nBiomarker Risk Interpretation\n")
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

# clinical examples
ap_hi_coef <- risk_table$Coefficient[risk_table$Variable == "ap_hi"]
chol_coef <- risk_table$Coefficient[risk_table$Variable == "cholesterol"]
age_coef <- risk_table$Coefficient[risk_table$Variable == "age_years"]
active_coef <- risk_table$Coefficient[risk_table$Variable == "active"]

cat("\nClinical examples:\n")
cat(sprintf("- Systolic BP 120 -> 150 (+30 mmHg): risk +%.1f pp\n", ap_hi_coef * 30 * 100))
cat(sprintf("- Cholesterol 1 -> 3 (+2 levels): risk +%.1f pp\n", chol_coef * 2 * 100))
cat(sprintf("- Age 40 -> 60 (+20 years): risk +%.1f pp\n", age_coef * 20 * 100))
cat(sprintf("- Becoming active (0 -> 1): risk %.1f pp\n", active_coef * 100))


# forest plot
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


# model evaluation
cardio$predicted_risk <- predict(model)

cat("\nPredicted risk range:", round(min(cardio$predicted_risk), 4),
    "to", round(max(cardio$predicted_risk), 4), "\n")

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
    "(explains", round(r_squared * 100, 1), "% of variance)\n")
cat("Adjusted R-squared:", round(adj_r_squared, 4), "\n")


# ROC / AUC
if (!require(pROC)) install.packages("pROC")
library(pROC)

roc_obj <- roc(cardio$cardio, cardio$predicted_risk)
auc_value <- auc(roc_obj)
cat("\nAUC:", round(auc_value, 4), "\n")

plot(roc_obj, main = paste0("ROC Curve (AUC = ", round(auc_value, 3), ")"),
     col = "darkblue", lwd = 2)
abline(a = 0, b = 1, lty = 2, col = "gray")


# save
write.csv(risk_table, "data/risk_coefficients.csv", row.names = FALSE)
write.csv(cardio, "data/cardio_with_predictions_linear.csv", row.names = FALSE)
cat("\nSaved risk_coefficients.csv and cardio_with_predictions_linear.csv\n")
