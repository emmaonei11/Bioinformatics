# install.packages("ggpubr")

library(tidyverse)
library(ggpubr)
library(ggplot2)
library(ggrepel)

df_anomalies <- subset(df2, V3_pct_positive < 40 & IHC_pct_positive > 0.75)

df2_high_counts$anomaly <- (df2_high_counts$V6_pct_positive < 40 & df2_high_counts$IHC_pct_positive > 0.75) | 
  (df2_high_counts$V6_pct_positive > 70 & df2_high_counts$IHC_pct_positive < 0.4)
table(df2_high_counts$anomaly, useNA = "ifany")   # should print counts, not an error

df2 <- summary_ER_analysis
df2_high_counts <- subset(df2, V6_cells_in_tumour > 100)

df_limited
## TOTAL
p <- ggplot(df2, aes(x = V6_pct_positive, y = IHC_pct_positive, fill = V6_cells_in_tumour)) +
  geom_point(aes(colour = anomaly), size = 3, shape = 21, stroke = 1.2, na.rm = TRUE) +
  geom_text_repel(data = df2[df2$anomaly %in% TRUE, ], aes(label = position),
                  colour = "black", min.segment.length = 0) +
  geom_smooth(method = "lm", se = FALSE, colour = "red") +   # linear fit line
  xlim(c(0, 100)) + 
  ylim(c(0, 1)) + 
  labs(
    x = "FL Positive %",
    y = "IHC Positive %",
    fill = "FL Cell Count",
    colour = "Anomaly"
  ) +
  scale_fill_gradient(trans = "log1p", low = "navy", high = "turquoise",
                      limits = c(10, 5000), breaks = c(10, 100, 1000, 5000),
                      labels = scales::label_comma(), oob = scales::squish) +
  scale_colour_manual(values = c("FALSE" = "grey30", "TRUE" = "orange")) +
  theme_minimal()

p <- p + stat_cor(method = "pearson", label.x = 40, label.y = 0.06)
p

## HIGH COUNTS
p <- ggplot(df2_high_counts, aes(x = V6_pct_positive, y = IHC_pct_positive, fill = V6_cells_in_tumour)) +
  geom_point(aes(colour = anomaly), size = 3, shape = 21, stroke = 1.2, na.rm = TRUE) +
  geom_text_repel(data = df2_high_counts[df2_high_counts$anomaly %in% TRUE, ], aes(label = position),
                  colour = "black", min.segment.length = 0) +
  geom_smooth(method = "lm", se = FALSE, colour = "red") +   # linear fit line
  xlim(c(0, 100)) + 
  ylim(c(0, 1)) + 
  labs(
    x = "FL Positive %",
    y = "IHC Positive %",
    fill = "FL Cell Count",
    colour = "Anomaly"
  ) +
  scale_fill_gradient(trans = "log1p", low = "navy", high = "turquoise",
                      limits = c(10, 5000), breaks = c(10, 100, 1000, 5000),
                      labels = scales::label_comma(), oob = scales::squish) +
  scale_colour_manual(values = c("FALSE" = "grey30", "TRUE" = "orange")) +
  theme_minimal()

p <- p + stat_cor(method = "pearson", label.x = 40, label.y = 0.06)
p



print(p)

print(range(df2$FL_cells_in_tumour, na.rm = TRUE))

print(q)

df3 <- All_Positive_Cells_Comparison

p <- ggplot(df3, aes(x = `Positive FL`, y = `Positive IHC`)) +
  geom_point(size = 3, shape = 20, colour = 'blue', stroke = 1.2, na.rm = TRUE) +
  geom_smooth(method = "lm", se = FALSE, colour = "red") +   # linear fit line
  xlim(c(0, 100)) + 
  ylim(c(0, 100)) + 
  labs(
    x = "FL Positive %",
    y = "IHC Positive %",
    title = "ER FL (with Ki67) vs ER IHC"
  ) +
  theme_minimal()

p <- p + stat_cor(method = "pearson", label.x = 50, label.y = 0.06)
p
