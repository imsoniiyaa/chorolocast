library(readr)
library(dplyr)
library(ggplot2)

dir.create("plots", showWarnings = FALSE)

model_labels <- c(
    "ens3"        = "ens3 (Ensemble)",
    "arima"       = "ARIMA",
    "rf"          = "Random Forest",
    "timesfm"     = "TimesFM",
    "chronos"     = "Chronos",
    "persistence" = "Persistence"
)

model_colors <- c(
    "ens3"        = "#12e667",
    "arima"       = "#16431b",
    "rf"          = "#4CAF50",
    "timesfm"     = "#032105",
    "chronos"     = "#addbbe",
    "persistence" = "#3d5940"
)

df <- read_csv("results_all5/metrics_overall.csv", show_col_types = FALSE) %>%
    filter(split == "test", variant == "calibrated") %>%
    mutate(
        model_label = factor(model_labels[model],
            levels = model_labels[c("persistence", "chronos", "rf", "timesfm", "arima", "ens3")]
        )
    )

p <- ggplot(df, aes(x = model_label, y = CRPS, fill = model)) +
    geom_col(width = 0.6) +
    geom_text(aes(label = round(CRPS, 3)), vjust = -0.4, size = 4) +
    scale_fill_manual(values = model_colors) +
    labs(
        title = "Overall CRPS by Model (Test Set, Calibrated)",
        x = "Model", y = "CRPS (lower is better)"
    ) +
    theme_minimal(base_size = 13) +
    theme(legend.position = "none")

ggsave("plots/crps_overall.png", p, width = 8, height = 5, dpi = 300)
cat("Saved plots/crps_overall.png\n")