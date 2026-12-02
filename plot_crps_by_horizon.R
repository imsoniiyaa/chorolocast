library(readr)
library(dplyr)
library(ggplot2)

dir.create("plots", showWarnings = FALSE)

models <- c("ens3", "arima", "rf", "timesfm", "chronos")

model_labels <- c(
    "ens3"    = "ens3 (Ensemble)",
    "arima"   = "ARIMA",
    "rf"      = "Random Forest",
    "timesfm" = "TimesFM",
    "chronos" = "Chronos"
)

model_colors <- c(
    "ens3" = "#12e667",
    "arima" = "#16431b",
    "rf" = "#4CAF50",
    "timesfm" = "#032105",
    "chronos" = "#addbbe"
)

crps_by_h <- read_csv("results_all5/metrics_by_horizon.csv",
    show_col_types = FALSE
) %>%
    filter(split == "test", variant == "calibrated", model %in% models) %>%
    mutate(model_label = model_labels[model])

p <- ggplot(crps_by_h, aes(x = h, y = CRPS, color = model, group = model)) +
    geom_line(linewidth = 0.9) +
    geom_point(size = 1.8) +
    scale_color_manual(values = model_colors, labels = model_labels) +
    labs(
        title = "CRPS by Forecast Horizon (Test Set, Calibrated)",
        x = "Forecast Horizon (days)",
        y = "CRPS",
        color = "Model"
    ) +
    theme_minimal(base_size = 13) +
    theme(legend.position = "bottom")

ggsave("plots/crps_by_horizon.png", p, width = 10, height = 5, dpi = 300)
cat("Saved plots/crps_by_horizon.png\n")
