# Libraries
library(readr)
library(tidyr)
library(dplyr)
library(ggplot2)
library(glmmTMB)
library(emmeans)
library(DHARMa)
library(performance)
library(insight)
library(purrr)
library(ggsignif)
library(ggbeeswarm)

# Load file
file_path <- "input_files/plasma_glucose.tsv"
# setting output directory
analysis_name <- tools::file_path_sans_ext(basename(file_path))
file_base <- analysis_name
results_dir <- file.path("results", analysis_name)
rds_dir <- "RDS"
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(rds_dir, recursive = TRUE, showWarnings = FALSE)

# Inspect file
data <- read_tsv(file_path)
str(data)

# Pivoting from wide to long format because repeated measures are the values
data_long <- data %>%
  pivot_longer(cols = starts_with("rep"), # Select replicate columns
               names_to = "replicate",    # New column for replicate ID
               values_to = "glucose")     # New column for glucose values
# View transformed data
head(data_long)

str(data)

# Convert factors to the correct format
data$day <- as.factor(data$day)
data$group <- as.factor(data$group)
data$diet <- as.factor(data$diet)

levels(data$diet)
levels(data$day)
levels(data$group)


# Add a new column with the median of the replicates
data <- data %>%
  mutate(glucose_median = apply(select(., replicate_1, replicate_2, replicate_3), 1, median, na.rm = TRUE))
# Add a new column with the mean of the replicates
data <- data %>%
  mutate(plasma_glucose = rowMeans(select(., replicate_1, replicate_2, replicate_3), na.rm = TRUE))

# View the updated dataset
head(data)

# Convert to data frame and inspect structure
data <- as.data.frame(data)
str(data)

# Filter out Fasted group
data_no_fasted <- data %>%
  filter(diet != "Fasted") %>%
  droplevels()

# Tank is the experimental unit for diet assignment
data_no_fasted$rearing_tank <- factor(data_no_fasted$rearing_tank)
print(table(data_no_fasted$diet, data_no_fasted$rearing_tank))

str(data_no_fasted)

# Factor ordering
data_no_fasted$diet <- factor(data_no_fasted$diet, levels = c("NC","HC"))
data_no_fasted <- data_no_fasted %>%
  mutate(day_num = parse_number(as.character(day)))
# check
table(data_no_fasted$day, data_no_fasted$day_num)

# Ensure day is a factor and rename levels for clarity
data_no_fasted$day <- factor(
  data_no_fasted$day,
  levels = c("day_01", "day_02", "day_03", "day_04", "day_10", "day_15", "day_22"),
  labels = c("Day 1", "Day 2", "Day 3", "Day 4", "Day 10", "Day 15", "Day 22")
)




# Data Exploratory Visualization

ggplot(data_no_fasted, aes(x = plasma_glucose)) +
  # Histogram of plasma_glucose (scaled to density)
  geom_histogram(aes(y = after_stat(density)), bins = 30, fill = "steelblue", alpha = 0.5) +
  
  # Kernel density estimate overlay
  geom_density(color = "red", linewidth = 1.2) +
  
  # Vertical line for the mean
  geom_vline(aes(xintercept = mean(plasma_glucose, na.rm = TRUE)), 
             color = "darkgreen", linetype = "dashed", linewidth = 1) +
  
  # Vertical line for the median
  geom_vline(aes(xintercept = median(plasma_glucose, na.rm = TRUE)), 
             color = "orange", linetype = "dotted", linewidth = 1) +
  
  # Labels and theme
  labs(
    title = "Distribution of Plasma Glucose concentration (g/L)",
    subtitle = "Histogram with density curve, mean (dashed), and median (dotted)",
    x = "Plasma Glucose (g/L)",
    y = "Density"
  ) +
  
  theme_minimal(base_size = 14)


# Compute per-diet statistics
stats_by_diet <- data_no_fasted %>%
  group_by(diet) %>%
  summarise(
    mean_lla   = mean(plasma_glucose, na.rm = TRUE),
    median_lla = median(plasma_glucose, na.rm = TRUE),
    logmean_lla = exp(mean(log(plasma_glucose[plasma_glucose > 0]), na.rm = TRUE)),
    .groups = "drop"
  )

# Plot with per-diet summary lines
ggplot(data_no_fasted, aes(x = plasma_glucose)) +
  geom_histogram(aes(y = after_stat(density)), bins = 30, fill = "steelblue", alpha = 0.5) +
  geom_density(color = "red", linewidth = 1.2) +
  # Facet-specific lines for each diet
  geom_vline(data = stats_by_diet, aes(xintercept = mean_lla, color = "Mean"), 
             linetype = "dashed", linewidth = 1) +
  geom_vline(data = stats_by_diet, aes(xintercept = median_lla, color = "Median"), 
             linetype = "dotted", linewidth = 1) +
  geom_vline(data = stats_by_diet, aes(xintercept = logmean_lla, color = "Log-mean"), 
             linetype = "dotdash", linewidth = 1) +
  geom_rug(alpha = 0.2) +
  facet_wrap(~ diet, scales = "free") +
  scale_color_manual(
    name = "Statistics",
    values = c("Mean" = "darkgreen", "Median" = "orange", "Log-mean" = "purple")
  ) +
  labs(
    title = "Distribution of Plasma Glucose concentration (g/L)",
    x = "Plasma Glucose (g/L)",
    y = "Density"
  ) +
  theme_minimal(base_size = 14) +
  theme(legend.position = "top")


# Fit candidate models

data_no_fasted <- data_no_fasted %>%
  mutate(
    diet = factor(diet, levels = c("NC", "HC")),
    day  = factor(day, levels = levels(day))
  )

# Use the same fish for all candidate models; Gamma/log models require positive glucose
if (anyNA(data_no_fasted$plasma_glucose) ||
    any(!is.finite(data_no_fasted$plasma_glucose)) ||
    any(data_no_fasted$plasma_glucose <= 0)) {
  stop("Plasma glucose must be finite, nonmissing and strictly positive for all models.")
}

model_gaussian <- glmmTMB(
  plasma_glucose ~ day * diet + (1 | rearing_tank),
  data = data_no_fasted,
  family = gaussian(link = "identity")
)

model_gaussian_disp <- glmmTMB(
  plasma_glucose ~ day * diet + (1 | rearing_tank),
  dispformula = ~ day * diet,
  data = data_no_fasted,
  family = gaussian(link = "identity")
)

model_gaussian_log <- glmmTMB(
  log(plasma_glucose) ~ day * diet + (1 | rearing_tank),
  data = data_no_fasted,
  family = gaussian(link = "identity")
)

model_gaussian_log_disp <- glmmTMB(
  log(plasma_glucose) ~ day * diet + (1 | rearing_tank),
  dispformula = ~ day * diet,
  data = data_no_fasted,
  family = gaussian(link = "identity")
)

model_student <- glmmTMB(
  plasma_glucose ~ day * diet + (1 | rearing_tank),
  data = data_no_fasted,
  family = t_family(link = "identity")
)

model_student_disp <- glmmTMB(
  plasma_glucose ~ day * diet + (1 | rearing_tank),
  dispformula = ~ day * diet,
  data = data_no_fasted,
  family = t_family(link = "identity")
)

model_gamma <- glmmTMB(
  plasma_glucose ~ day * diet + (1 | rearing_tank),
  data = data_no_fasted,
  family = Gamma(link = "log")
)

model_gamma_disp <- glmmTMB(
  plasma_glucose ~ day * diet + (1 | rearing_tank),
  dispformula = ~ day * diet,
  data = data_no_fasted,
  family = Gamma(link = "log")
)


# Model comparison: corrected AIC, convergence and DHARMa
models <- list(
  gaussian = model_gaussian,
  gaussian_disp = model_gaussian_disp,
  gaussian_log = model_gaussian_log,
  gaussian_log_disp = model_gaussian_log_disp,
  student = model_student,
  student_disp = model_student_disp,
  gamma = model_gamma,
  gamma_disp = model_gamma_disp
)

stopifnot(length(unique(vapply(models, nobs, numeric(1)))) == 1)

# AIC of log-response models must be converted to the original glucose scale
jacobian <- 2 * sum(log(data_no_fasted$plasma_glucose))
set.seed(123)

model_summaries <- purrr::map_df(names(models), function(name) {
  m <- models[[name]]
  converged <- identical(as.integer(m$fit$convergence), 0L) && isTRUE(m$sdr$pdHess)
  p_uniformity <- p_dispersion <- p_outliers <- NA_real_

  if (converged) {
    res <- DHARMa::simulateResiduals(m, n = 1000, refit = FALSE)
    p_uniformity <- DHARMa::testUniformity(res, plot = FALSE)$p.value
    p_dispersion <- DHARMa::testDispersion(res, plot = FALSE)$p.value
    p_outliers <- DHARMa::testOutliers(res, plot = FALSE)$p.value
  }

  data.frame(
    model = name,
    AIC = AIC(m) + if (name %in% c("gaussian_log", "gaussian_log_disp")) jacobian else 0,
    convergence = m$fit$convergence,
    pdHess = m$sdr$pdHess,
    p_uniformity = p_uniformity,
    p_dispersion = p_dispersion,
    p_outliers = p_outliers
  )
})

model_summaries <- model_summaries %>%
  mutate(
    adequate = convergence == 0 & pdHess &
      p_uniformity > 0.05 & p_dispersion > 0.05 & p_outliers > 0.05
  ) %>%
  arrange(AIC)

print(model_summaries)
valid_models <- model_summaries %>% filter(adequate %in% TRUE, is.finite(AIC))
if (nrow(valid_models) == 0) {
  stop("No candidate model passed convergence and DHARMa screening; inspect models manually.")
}
best_model_name <- valid_models$model[1]
final_model <- models[[best_model_name]]

cat("\nSELECTED MODEL:", best_model_name, "\n")
cat("Corrected AIC:", valid_models$AIC[1], "\n")
summary(final_model)
performance::check_convergence(final_model)
insight::is_converged(final_model)

# Independent DHARMa simulation for final model and exported diagnostic plots
res_final <- DHARMa::simulateResiduals(final_model, n = 1000, refit = FALSE)
plot(res_final, quantreg = FALSE)
print(DHARMa::testUniformity(res_final))
print(DHARMa::testDispersion(res_final))
print(DHARMa::testOutliers(res_final))


# Pairwise contrasts

emm <- emmeans(final_model, ~ diet | day)

print(summary(emm, type = "response"))

all_contrasts <- contrast(
  emm,
  method = "revpairwise",
  adjust = "none"
) %>%
  as.data.frame() %>%
  mutate(
    p_adj = p.adjust(p.value, method = "BH"),
    fold_change = if (best_model_name %in%
                       c("gamma", "gamma_disp", "gaussian_log", "gaussian_log_disp"))
      exp(estimate) else NA_real_,
    sig = case_when(
      p_adj < 0.001 ~ "***",
      p_adj < 0.01  ~ "**",
      p_adj < 0.05  ~ "*",
      TRUE ~ ""
    )
  )

all_contrasts$day <- factor(
  as.character(all_contrasts$day),
  levels = levels(data_no_fasted$day)
)


# Plot data

day_labs <- setNames(
  paste("Day", gsub("^Day\\s*", "", levels(data_no_fasted$day))),
  levels(data_no_fasted$day)
)

data_plot <- data_no_fasted %>%
  mutate(
    diet = factor(diet, levels = c("NC", "HC")),
    x_pos = case_when(
      diet == "NC" ~ 1,
      diet == "HC" ~ 3
    )
  )

yrng <- range(data_plot$plasma_glucose, na.rm = TRUE)
pad  <- diff(yrng) * 0.08

sig_df <- data_plot %>%
  group_by(day) %>%
  summarise(
    y_position = max(plasma_glucose, na.rm = TRUE) + pad,
    .groups = "drop"
  ) %>%
  left_join(
    all_contrasts %>%
      filter(contrast %in% c("HC - NC", "NC - HC")) %>%
      select(day, p_adj, sig),
    by = "day"
  ) %>%
  filter(!is.na(p_adj), p_adj < 0.05, sig != "") %>%
  mutate(
    xmin = 1,
    xmax = 3,
    annotations = sig
  )


# Final plot


p_glucose <- ggplot(data_plot, aes(x = x_pos, y = plasma_glucose)) +
  ggbeeswarm::geom_beeswarm(
    aes(color = diet, group = diet),
    method = "swarm",
    priority = "density",
    cex = 4,
    size = 1.5,
    alpha = 0.55,
    corral = "none",
    preserve.data.axis = TRUE
  ) +
  facet_wrap(
    ~ day,
    nrow = 1,
    scales = "free_x",
    labeller = labeller(day = day_labs)
  ) +
  scale_color_manual(values = c(NC = "#44a7c4", HC = "#f99943")) +
  scale_x_continuous(
    limits = c(0, 4),
    breaks = c(1, 3),
    labels = c("", "")
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0.05, 0.18))
  ) +
  labs(
    title = "Plasma Glucose",
    x = NULL,
    y = "g/L",
    color = "Diet"
  ) +
  {
    if (nrow(sig_df) > 0) {
      ggsignif::geom_signif(
        data = sig_df,
        aes(
          xmin = xmin,
          xmax = xmax,
          annotations = annotations,
          y_position = y_position
        ),
        manual = TRUE,
        inherit.aes = FALSE,
        tip_length = 0.02,
        textsize = 7,
        vjust = 0.4
      )
    } else {
      NULL
    }
  } +
  theme(
    plot.title = element_text(
      size = 20,
      face = "plain",
      hjust = 0.5,
      family = "mono"
    ),
    strip.text = element_text(size = 12),
    legend.position = "right",
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.title.x = element_blank(),
    axis.title.y = element_text(size = 18),
    axis.text.y = element_text(size = 14),
    legend.title = element_text(size = 16),
    legend.text = element_text(size = 16)
  )

p_glucose
# Save plot
saveRDS(p_glucose, file.path(rds_dir, paste0(file_base, "_plot.rds")))

ggsave(file.path(results_dir, paste0(file_base, "_facet_plot.pdf")),
       p_glucose, width = 6, height = 3.5)
ggsave(file.path(results_dir, paste0(file_base, "_facet_plot.tiff")),
       p_glucose, width = 6, height = 3.5, dpi = 1200, compression = "lzw")

# Save final-model DHARMa plots
pdf(file.path(results_dir, paste0(file_base, "_DHARMa_residuals.pdf")),
    width = 7, height = 7)
plot(res_final, quantreg = FALSE)
dev.off()

tiff(file.path(results_dir, paste0(file_base, "_DHARMa_residuals.tiff")),
     width = 7, height = 7, units = "in", res = 300)
plot(res_final, quantreg = FALSE)
dev.off()

# Save model summary and diagnostics
model_report <- capture.output({
  cat("Selected model:", best_model_name, "\n")
  cat("Corrected AIC:", valid_models$AIC[1], "\n\n")
  print(summary(final_model))
  cat("\nConvergence checks:\n")
  print(performance::check_convergence(final_model))
  print(insight::is_converged(final_model))
  cat("Convergence code:", final_model$fit$convergence, "\n")
  cat("Optimizer message:", final_model$fit$message, "\n")
  cat("Positive-definite Hessian:", final_model$sdr$pdHess, "\n")
  cat("\nDHARMa diagnostics (independent final run):\n")
  print(DHARMa::testUniformity(res_final, plot = FALSE))
  print(DHARMa::testDispersion(res_final, plot = FALSE))
  print(DHARMa::testOutliers(res_final, plot = FALSE))
})
writeLines(model_report, file.path(results_dir, paste0(file_base, "_model_summary.txt")))

write.csv(model_summaries,
          file.path(results_dir, paste0(file_base, "_model_comparison.csv")), row.names = FALSE)
write.csv(all_contrasts,
          file.path(results_dir, paste0(file_base, "_contrasts.csv")), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(results_dir, "sessionInfo.txt"))

