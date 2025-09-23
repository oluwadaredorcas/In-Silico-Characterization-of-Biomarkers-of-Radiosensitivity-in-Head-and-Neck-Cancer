# Load libraries
library(ggplot2)
library(tidyr)
library(dplyr)

# Create the data frame
fc_data <- data.frame(
  Biomarker = c("PSMC3IP", "RAD54L", "LAT2 (SLC7A8)", "OCT4 (POU5F1)", "MET", "LAT1 (SLC7A5)",
                "CD98hc (SLC3A2)", "HIF1A", "CD44", "ATG5", "EGFR", "xCT (SLC7A11)",
                "JMJD3 (KDM6B)", "BMI1", "UTX (KDM6A)", "SOX2", "ALDH1A3", 
                "CD133 (PROM1)", "ALDH3A1", "ALDH1A1", "NANOG"),
  UACLAN = c(4, 3.8, 3.2, 3, 3, 2.5, 2.4, 2.3, 1.9, 1.7, 1.7, 1.7, 1.4, 1.4, 1.1, 0.7, 0.55, 0.22, 0.16, 0.07, 0),
  TNMplot = c(2.23, 3.82, 3.6, 2.8, 3.98, 2.16, 2.41, 2.38, 2.01, 1.39, 2.02, NA, 1.67, 1.32, 1.09, 0.75, 0.32, 0.05, 0.16, 0.07, 0)
)

# Convert to long format
fc_long <- pivot_longer(fc_data, cols = c(UACLAN, TNMplot), names_to = "Dataset", values_to = "FoldChange")

# Plot
ggplot(fc_long, aes(x = Dataset, y = reorder(Biomarker, -FoldChange), fill = FoldChange)) +
  geom_tile(color = "white") +
  scale_fill_gradientn(colors = c("blue", "white", "red"), na.value = "grey80") +
  geom_text(aes(label = round(FoldChange, 2)), size = 3, na.rm = TRUE) +
  labs(
    title = "Heatmap of Fold Changes in Biomarkers (UACLAN vs TNMplot)",
    x = "Dataset", y = "Biomarker", fill = "Fold Change"
  ) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
