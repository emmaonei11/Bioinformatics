# install.packages("ggpubr")
#install.packages("ggpmisc")

library(tidyverse)
library(ggpubr)
library(ggplot2)
library(ggpmisc)

# 1. Read the data (tab-delimited export, e.g. from QuPath)
# df <- read_excel("your_file.txt", show_col_types = FALSE)
df <- ER_Fluor_positive
# If your file is a CSV, use: read_csv("your_file.csv")

# 2. Keep only what we need
#    Note: the position column is called "x" in your data, and the % column
#    has "Positive % 1.100" as its name. Adjust the names if yours differ.
df_small <- df %>%
  select(Image, Position = Name, Pos_pct = `Positive %`, Num_det = `Num Detections`)

# 3. Pivot wide: one column per image, one row per position
df_wide <- df_small %>%
  pivot_wider(names_from = Image, 
              values_from = c(Pos_pct, Num_det),
              names_glue  = "{ifelse(.value == 'Pos_pct', '', 'num_detections_')}{Image}"
  )

# 3.5 make it wider again
#df_widest <- df_wide %>%
#  pivot_wider(names_from = Image, values_from=Num_detect)

# 4. Grab the two image names (used for axis labels)
img_names <- names(df_wide) %>%
  setdiff("Position") %>%
  str_subset("^num_detections_", negate = TRUE)
All_mix_img <- img_names[1]   # e.g. "Ki67_1.100_try_1.ome.tif"
DAB_img <- img_names[2]   # e.g. "Ki67 TMA 15+16 (14) DAB"

# 5. Keep only positions present in BOTH images, and build the quality score
det_x <- paste0("num_detections_", DAB_img)
det_y <- paste0("num_detections_", All_mix_img)

df_plot <- df_wide %>%
  filter(!is.na(.data[[All_mix_img]]),
         !is.na(.data[[DAB_img]])) %>%
  mutate(min_det = pmin(.data[[det_x]], .data[[det_y]]))   # weakest-link quality score

# 6. Plot - switch in and out the x,y for desired img comparisons
p <- ggplot(df_plot, aes(x = .data[[All_mix_img]], y = .data[[DAB_img]])) +
  geom_smooth(aes(weight = min_det), method = "lm", se = FALSE, colour = "red") +
  geom_point(aes(colour = min_det), size = 4) +          # colour only on points
  stat_poly_eq(
    aes(label = paste(..eq.label..)),
    formula = y ~ x,
    parse = TRUE,
    label.x = "right",
    label.y = "top"
  ) +
  geom_text(aes(label = Position), vjust = -1.2, size = 3) +
  scale_colour_viridis_c(
    option = "plasma",
    trans  = "log10",
    direction = -1,                       # dark = high quality, light = low
    name   = "Min. detections\n(quality)",
    breaks = c(200, 500, 1000, 2500, 5000),
    limits    = c(200, 5000),
    oob       = scales::squish   
  ) +
  xlim(c(0, 100)) +
  ylim(c(0, 100)) +
  labs(
    x = paste(All_mix_img, "- Positive %"),
    y = paste(DAB_img, "- Positive %")
  ) +
  theme_minimal()

q <- p + stat_cor(method = "pearson")

print(q)


# Optional: save
# ggsave("positive_pct_comparison.png", p, width = 7, height = 6, dpi = 300)
