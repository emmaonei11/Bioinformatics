# install.packages("ggpubr")

library(tidyverse)
library(ggpubr)
library(ggplot2)

# 1. Read the data (tab-delimited export, e.g. from QuPath)
# df <- read_excel("your_file.txt", show_col_types = FALSE)
df <- All_Positive_Cells_Comparison
# If your file is a CSV, use: read_csv("your_file.csv")

# 2. Keep only what we need
#    Note: the position column is called "x" in your data, and the % column
#    has "Positive % 1.100" as its name. Adjust the names if yours differ.
df2_small <- df %>%
  select(Image, Position = x, Pos_pct = `Positive %`)

# 3. Pivot wide: one column per image, one row per position
df_wide <- df_small %>%
  pivot_wider(names_from = Image, values_from = Pos_pct)

# 4. Grab the two image names (used for axis labels)
img_names <- names(df_wide)[-1]
DAB_img <- img_names[1]   # e.g. "Ki67_1.100_try_1.ome.tif"
All_mix_img <- img_names[2]   # e.g. "Ki67 TMA 15+16 (14) DAB"
hundred_img <- img_names[3]

# 5. Keep only positions present in BOTH images
df_plot <- df_wide %>%
  filter(!is.na(.data[[All_mix_img]]), !is.na(.data[[DAB_img]]),!is.na(.data[[hundred_img]]))

# 6. Plot
p <- ggplot(df_plot, aes(x = .data[[DAB_img]], y = .data[[hundred_img]])) +
  geom_point(size = 3, colour = "steelblue") +
  geom_smooth(method = "lm", se = FALSE, colour = "red") +   # linear fit line
  geom_text(aes(label = Position), vjust = -1, size = 3) +   # optional point labels
  xlim(c(0, 100)) + 
  ylim(c(0, 100)) + 
  labs(
    x = paste(DAB_img, "- Positive %"),
    y = paste(hundred_img, "- Positive %")
  ) +
  theme_minimal()

q <- p+stat_cor(method="pearson")

print(q)

# Optional: save
# ggsave("positive_pct_comparison.png", p, width = 7, height = 6, dpi = 300)
