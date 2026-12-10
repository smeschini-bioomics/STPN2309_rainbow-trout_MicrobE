# =============================================================================
# ASV_3132 (Lactobacillus) × PLASMA D-LACTATE
# All fish pooled — colored by diet
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
})

# =============================================================================
# 1. LOAD DATA
# =============================================================================

dat <- read_tsv(
  "export_for_R/spearman_corr_digesta/digesta_CLR_sample_level_for_R.tsv",
  show_col_types = FALSE
)

# =============================================================================
# 2. PREPARE DATA
# =============================================================================

plot_df <- dat %>%
  select(
    sample_id,
    Diet,
    `Plasma_D-Lactate`,
    ASV_3132
  ) %>%
  rename(
    Lactobacillus_CLR = ASV_3132,
    D_lactate = `Plasma_D-Lactate`
  ) %>%
  drop_na(Lactobacillus_CLR, D_lactate, Diet) %>%
  mutate(
    Diet = factor(Diet, levels = c("NC", "HC"))
  )

# =============================================================================
# 3. SPEARMAN CORRELATION — ALL FISH
# =============================================================================

test <- cor.test(
  plot_df$Lactobacillus_CLR,
  plot_df$D_lactate,
  method = "spearman",
  exact = FALSE
)

label <- paste0(
  "n = ", nrow(plot_df),
  "\nSpearman \u03c1 = ", sprintf("%.2f", unname(test$estimate)),
  "\np = ", format.pval(test$p.value, digits = 2, eps = 0.001)
)

print(test)

# =============================================================================
# 4. PLOT
# =============================================================================

p <- ggplot(
  plot_df,
  aes(
    x = Lactobacillus_CLR,
    y = D_lactate
  )
) +
  
  geom_point(
    aes(colour = Diet),
    size = 5,
    alpha = 0.75
  ) +
  
  geom_smooth(
    method = "lm",
    formula = y ~ x,
    se = TRUE,
    colour = "black",
    linewidth = 0.8
  ) +
  
  annotate("text", x = -Inf, y = 0.073, label = "n = 163",
           hjust = -0.1, size = 7) +
  annotate("text", x = -Inf, y = 0.066, label = "Spearman ρ = 0.26",
           hjust = -0.1, size = 7) +
  annotate("text", x = -Inf, y = 0.059, label = "p < 0.001",
           hjust = -0.1, size = 7) +
  
  scale_colour_manual(
    values = c(
      "NC" = "#44a7c4",
      "HC" = "#f99943"
    )
  ) +
  
  labs(
    x = "Lactobacillus (ASV_3132, CLR)",
    y = expression("Plasma D-lactate (" * mu * "M)"),
    colour = "Diet"
  ) +
  
  theme_classic(base_size = 18) +
  
  theme(
    axis.title = element_text(face = "bold"),
    legend.position = "top"
  )

print(p)

# =============================================================================
# 5. EXPORT
# =============================================================================

out_dir <- "export_for_R/spearman_corr_digesta"

ggsave(
  file.path(out_dir, "ASV_3132_Dlactate_all_fish.pdf"),
  p,
  width = 6,
  height = 5
)

ggsave(
  file.path(out_dir, "ASV_3132_Dlactate_all_fish.tiff"),
  p,
  width = 6,
  height = 5,
  dpi = 1200,
  compression = "lzw"
)
