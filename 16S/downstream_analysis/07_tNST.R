suppressPackageStartupMessages({
  library(NST)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})
# make sure to define seed and use 1 worker, otherwise nor reproducible results
# could be expected if the script is run several times 
set.seed(42)
rand.time <- 1000
nboot <- 1000
nworker <- 1

# SETTINGS
OUTPUT_DIR <- "tNST_results"
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
compartments <- c("digesta", "mucus")
days <- c(
  "day_01", "day_02", "day_03", "day_04",
  "day_10", "day_15", "day_22"
)
day_labels <- c(
  "Day 1", "Day 2", "Day 3", "Day 4",
  "Day 10", "Day 15", "Day 22"
)
cols_diet <- c(
  NC = "#44a7c4",
  HC = "#f99943"
)



# RUN tNST

results <- lapply(compartments, function(comp) {
  
  e <- new.env()
  
  if (comp == "digesta") {
    load("RData/16s_dataset_digesta.RData", envir = e)
    mt <- e$mt_dig
  } else {
    load("RData/16s_dataset_mucus.RData", envir = e)
    mt <- e$mt_mucus
  }
  
  mt <- mt$clone(deep = TRUE)
  mt$tidy_dataset()
  
  comm <- t(as.matrix(mt$otu_table))
  meta <- as.data.frame(mt$sample_table)
  
  meta <- meta[rownames(comm), , drop = FALSE]
  
  group <- data.frame(
    Group = paste(meta$Diet, meta$Day, sep = "_"),
    row.names = rownames(meta)
  )
  
  set.seed(42)
  
  tnst <- NST::tNST(
    comm = comm,
    group = group,
    dist.method = "bray",
    abundance.weighted = TRUE,
    null.model = "PF",
    rand = rand.time,
    output.rand = TRUE,
    nworker = nworker,
    between.group = FALSE
  )
  
  saveRDS(
    tnst,
    file.path(OUTPUT_DIR, paste0(comp, "_tNST.rds"))
  )
  
  # Bootstrap
  set.seed(42)
  
  bt <- NST::nst.boot(
    nst.result = tnst,
    rand = nboot,
    trace = TRUE,
    two.tail = TRUE,
    out.detail = TRUE,
    between.group = FALSE,
    nworker = nworker
  )
  
  saveRDS(
    bt,
    file.path(OUTPUT_DIR, paste0(comp, "_tNST_boot.rds"))
  )
  
  list(tNST = tnst, boot = bt)
  
})

names(results) <- compartments

# EXTRACT OBSERVED tNST
plot_df <- bind_rows(
  lapply(compartments, function(comp) {
    
    results[[comp]]$tNST$index.grp %>%
      mutate(Compartment = comp)
    
  })
) %>%
  transmute(
    Compartment = factor(
      Compartment,
      levels = c("digesta", "mucus"),
      labels = c("Digesta", "Mucus")
    ),
    Diet = factor(
      sub("_day_.*$", "", group),
      levels = c("NC", "HC")
    ),
    Day = factor(
      sub("^(NC|HC)_", "", group),
      levels = days
    ),
    Group = group,
    NST = NST.i.bray * 100
  )


# BOOTSTRAP CONFIDENCE INTERVALS
boot_df <- bind_rows(
  lapply(compartments, function(comp) {
    
    bt <- results[[comp]]$boot
    
    bind_rows(
      lapply(names(bt$detail$NST.boot), function(grp) {
        
        data.frame(
          Compartment = comp,
          Group = grp,
          NST = as.numeric(bt$detail$NST.boot[[grp]]) * 100
        )
        
      })
    )
    
  })
) %>%
  mutate(
    Compartment = factor(
      Compartment,
      levels = c("digesta", "mucus"),
      labels = c("Digesta", "Mucus")
    ),
    Diet = factor(
      sub("_day_.*$", "", Group),
      levels = c("NC", "HC")
    ),
    Day = factor(
      sub("^(NC|HC)_", "", Group),
      levels = days
    )
  )

ci_df <- boot_df %>%
  group_by(Compartment, Diet, Day) %>%
  summarise(
    CI_low = quantile(NST, 0.025, na.rm = TRUE),
    CI_high = quantile(NST, 0.975, na.rm = TRUE),
    .groups = "drop"
  )

plot_df <- plot_df %>%
  left_join(
    ci_df,
    by = c("Compartment", "Diet", "Day")
  )

write.csv(
  plot_df,
  file.path(OUTPUT_DIR, "tNST_temporal_estimates_CI.csv"),
  row.names = FALSE
)

# NC vs HC bootstrap statistics
stats <- bind_rows(
  lapply(compartments, function(comp) {
    
    results[[comp]]$boot$compare %>%
      as.data.frame() %>%
      filter(Index == "NST") %>%
      mutate(Compartment = comp)
    
  })
) %>%
  filter(
    sub("^(NC|HC)_", "", group1) ==
      sub("^(NC|HC)_", "", group2),
    
    sub("_day_.*$", "", group1) !=
      sub("_day_.*$", "", group2)
  ) %>%
  mutate(
    Day = sub("^(NC|HC)_", "", group1),
    
    P_raw = pmin(1, as.numeric(p.count)),
    
    Difference_HC_NC = if_else(
      sub("_day_.*$", "", group1) == "HC",
      as.numeric(group1.obs) - as.numeric(group2.obs),
      as.numeric(group2.obs) - as.numeric(group1.obs)
    ) * 100
  ) %>%
  select(
    Compartment, Day,
    group1, group2,
    group1.obs, group2.obs,
    Difference_HC_NC,
    P_raw
  )

write.csv(
  stats,
  file.path(OUTPUT_DIR, "tNST_NC_vs_HC_statistics.csv"),
  row.names = FALSE
)

print(stats)

# FIGURE
sig_df <- stats %>%
  mutate(
    Compartment = factor(
      Compartment,
      levels = c("digesta", "mucus"),
      labels = c("Digesta", "Mucus")
    ),
    Day = factor(Day, levels = days),
    Stars = case_when(
      P_raw < 0.001 ~ "***",
      P_raw < 0.01  ~ "**",
      P_raw < 0.05  ~ "*",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(Stars)) %>%
  left_join(
    plot_df %>%
      group_by(Compartment, Day) %>%
      summarise(
        y = max(CI_high, NST, na.rm = TRUE) + 7,
        .groups = "drop"
      ),
    by = c("Compartment", "Day")
  ) %>%
  mutate(y = pmin(y, 97))


p <- ggplot(
  plot_df,
  aes(x = Day, y = NST, color = Diet, group = Diet)
) +
  
  geom_hline(
    yintercept = 50,
    linetype = "dashed",
    color = "grey60",
    linewidth = 0.5
  ) +
  
  geom_point(
    data = boot_df,
    aes(x = Day, y = NST, color = Diet),
    inherit.aes = FALSE,
    position = position_jitter(
      width = 0.12,
      height = 0,
      seed = 42
    ),
    alpha = 0.035,
    size = 0.5
  ) +
  
  geom_line(linewidth = 1) +
  
  geom_errorbar(
    aes(ymin = CI_low, ymax = CI_high),
    width = 0.12,
    linewidth = 0.55
  ) +
  
  geom_point(size = 3) +
  
  geom_text(
    data = sig_df,
    aes(x = Day, y = y, label = Stars),
    inherit.aes = FALSE,
    color = "black",
    size = 10,
    fontface = "bold"
  ) +
  
  facet_wrap(~Compartment, nrow = 1) +
  
  scale_color_manual(values = cols_diet) +
  
  scale_x_discrete(
    labels = setNames(day_labels, days)
  ) +
  
  scale_y_continuous(
    limits = c(0, 100),
    breaks = seq(0, 100, 20)
  ) +
  
  labs(
    x = NULL,
    y = "Taxonomic NST (%)",
    color = "Diet"
  ) +
  
  theme_bw(base_size = 12) +
  
  theme(
    panel.background = element_rect(
      fill = "grey95",
      color = "black",
      linewidth = 0.5
    ),
    panel.grid = element_blank(),
    strip.background = element_rect(
      fill = "grey90",
      color = "black",
      linewidth = 0.5
    ),
    strip.text = element_text(
      face = "bold",
      size = 13
    ),
    axis.text.x = element_text(
      angle = 90,
      hjust = 1,
      size = 10
    ),
    legend.position = "bottom",
    legend.title = element_blank(),
    panel.spacing = grid::unit(1.5, "lines")
  )

print(p)

ggsave(
  file.path(OUTPUT_DIR, "tNST_temporal_dynamics.pdf"),
  p,
  width = 7,
  height = 4.5,
  bg = "white"
)

ggsave(
  file.path(OUTPUT_DIR, "tNST_temporal_dynamics.tiff"),
  p,
  width = 7,
  height = 4.5,
  dpi = 1200,
  compression = "lzw",
  bg = "white"
)

writeLines(
  capture.output(sessionInfo()),
  file.path(OUTPUT_DIR, "sessionInfo.txt")
)