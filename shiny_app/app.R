library(shiny)
library(ggplot2)
library(dplyr)
library(readr)
library(tidyr)
library(plotly)

base_url <- "https://raw.githubusercontent.com/imsoniiyaa/chorolocast/main/"

model_info <- list(
  ens3    = "Ensemble of ARIMA + RF + TimesFM with isotonic calibration (Best CRPS)",
  arima   = "AutoRegressive Integrated Moving Average — classical statistical model",
  rf      = "Random Forest — tree-based machine learning model",
  timesfm = "TimesFM 2.5 — Google's foundation model for time series (zero-shot)",
  chronos = "Chronos — Amazon's foundation model for time series (zero-shot)"
)

colors <- list(
  primary    = "#2D6A4F",
  secondary  = "#52B788",
  accent     = "#95D5B2",
  light      = "#D8F3DC",
  bg         = "#F8FFF9",
  gray       = "#B0B0B0",
  ml         = "#40916C",
  foundation = "#1B4332"
)

model_colors <- c(
  "ens3"    = "#1B4332",
  "arima"   = "#95D5B2",
  "rf"      = "#52B788",
  "timesfm" = "#2D6A4F",
  "chronos" = "#74C69D"
)

ui <- fluidPage(
  tags$head(
    tags$style(HTML(sprintf(
      "
      body { background-color: %s; font-family: 'Helvetica Neue', sans-serif; }
      .title-panel {
        background: linear-gradient(135deg, %s, %s);
        color: white; padding: 25px 30px; border-radius: 12px;
        margin-bottom: 20px;
      }
      .card {
        background: white; border-radius: 12px;
        padding: 20px; margin-bottom: 20px;
        box-shadow: 0 2px 8px rgba(0,0,0,0.08);
      }
      .stat-box {
        background: linear-gradient(135deg, %s, %s);
        color: white; border-radius: 10px;
        padding: 15px; text-align: center; margin: 5px;
      }
      .stat-box h3 { font-size: 28px; margin: 0; font-weight: bold; }
      .stat-box p  { margin: 0; font-size: 13px; opacity: 0.9; }
      h3 { color: %s; }
      .model-tooltip { font-size: 12px; color: gray; margin-top: -8px; margin-bottom: 10px; }
      .download-btn { margin-top: 10px; }
      .irs--shiny .irs-bar { background: %s; border-top: 1px solid %s; border-bottom: 1px solid %s; }
      .irs--shiny .irs-handle { background: %s; }
    ",
      colors$bg, colors$primary, colors$secondary,
      colors$secondary, colors$primary, colors$primary,
      colors$primary, colors$primary, colors$primary, colors$primary
    )))
  ),

  # Header
  div(
    class = "title-panel",
    h2("🌿 Chlorocast Dashboard", style = "margin:0; font-size:28px;"),
    p("Chlorophyll-a Forecasting Dashboard | Falling Creek Reservoir, Virginia",
      style = "margin:5px 0 0 0; opacity:0.85;"
    )
  ),

  # Stat boxes
  fluidRow(
    # stat boxes 부분
    column(3, div(class = "stat-box", h3(textOutput("best_crps")), p(textOutput("best_model_name")))),
    column(3, div(class = "stat-box", h3("2,529"), p("Daily Records (2020–2026)"))),
    column(3, div(class = "stat-box", h3("35"), p("Days Forecast Horizon"))),
    column(3, div(class = "stat-box", h3(textOutput("last_updated")), p("Last Forecast Update")))
  ),


  # CRPS + Horizon plots
  fluidRow(
    column(6, div(
      class = "card",
      h3("Model Comparison: CRPS"),
      p("Lower CRPS = Better probabilistic accuracy", style = "color:gray; margin-top:-10px;"),
      plotlyOutput("crps_plot", height = "350px")
    )),
    column(6, div(
      class = "card",
      h3("CRPS by Forecast Horizon"),
      p("Performance across 1–35 day horizons", style = "color:gray; margin-top:-10px;"),
      plotlyOutput("horizon_plot", height = "350px")
    ))
  ),

  # Model Forecast Comparison with date slider + download
  fluidRow(
    column(12, div(
      class = "card",
      h3("Model Forecast Comparison"),
      p("Median forecast for each model", style = "color:gray; margin-top:-10px;"),
      sliderInput("date_range", "Date Range:",
        min = Sys.Date(),
        max = Sys.Date() + 35,
        value = c(Sys.Date(), Sys.Date() + 35),
        timeFormat = "%b %d"
      ),
      plotlyOutput("all_models_plot", height = "400px"),
      div(
        class = "download-btn",
        downloadButton("download_forecast", "⬇ Download Forecast CSV", class = "btn-sm")
      )
    ))
  ),

  # Individual model forecast
  fluidRow(
    column(12, div(
      class = "card",
      h3("Individual Model Forecast"),
      p("Shaded area = 90% prediction interval", style = "color:gray; margin-top:-10px;"),
      fluidRow(
        column(
          4,
          selectInput("selected_model", "Select Model:",
            choices  = c("ens3", "arima", "chronos", "rf", "timesfm"),
            selected = "ens3"
          ),
          p(textOutput("model_description"), class = "model-tooltip")
        )
      ),
      plotlyOutput("single_model_plot", height = "400px"),
      div(
        class = "download-btn",
        downloadButton("download_single", "⬇ Download Model CSV", class = "btn-sm")
      )
    ))
  )
)

server <- function(input, output, session) {
  metrics <- reactive({
    read_csv(paste0(base_url, "results_all5/metrics_overall.csv"), show_col_types = FALSE)
  })

  by_h <- reactive({
    read_csv(paste0(base_url, "results_all5/metrics_by_horizon.csv"), show_col_types = FALSE)
  })

  all_forecasts_raw <- reactive({
    models <- c("ens3", "arima", "chronos", "rf", "timesfm")
    dfs <- lapply(models, function(m) {
      read_csv(paste0(base_url, "forecasts/chlorocast_", m, ".csv"),
        show_col_types = FALSE
      ) %>%
        mutate(datetime = as.Date(datetime), model = m)
    })
    bind_rows(dfs)
  })

  all_forecasts_median <- reactive({
    all_forecasts_raw() %>%
      group_by(datetime, model) %>%
      summarise(prediction = median(prediction), .groups = "drop")
  })

  # Update slider range once data loads
  observe({
    df <- all_forecasts_median()
    if (nrow(df) > 0) {
      updateSliderInput(session, "date_range",
        min   = min(df$datetime),
        max   = max(df$datetime),
        value = c(min(df$datetime), max(df$datetime))
      )
    }
  })

  # Last updated
  output$last_updated <- renderText({
    df <- all_forecasts_raw()
    if ("reference_datetime" %in% names(df)) {
      as.character(max(as.Date(df$reference_datetime), na.rm = TRUE))
    } else {
      as.character(Sys.Date())
    }
  })

  output$best_crps <- renderText({
    df <- metrics() %>%
      filter(split == "test", variant == "calibrated")
    round(min(df$CRPS), 3)
  })

  output$best_model_name <- renderText({
    df <- metrics() %>%
      filter(split == "test", variant == "calibrated")
    best <- df$model[which.min(df$CRPS)]
    paste0("Best CRPS (", toupper(best), ")")
  })

  output$model_description <- renderText({
    model_info[[input$selected_model]]
  })

  output$crps_plot <- renderPlotly({
    df <- metrics() %>%
      filter(split == "test", variant == "calibrated") %>%
      mutate(
        model = factor(model, levels = model[order(CRPS, decreasing = TRUE)]),
        color = case_when(
          model == "ens3" ~ colors$foundation,
          model %in% c("timesfm", "chronos") ~ colors$primary,
          model == "persistence" ~ colors$gray,
          TRUE ~ colors$secondary
        ),
        tooltip = paste0(
          "Model: ", model,
          "<br>CRPS: ", round(CRPS, 3),
          "<br>Coverage95: ", round(coverage95 * 100, 1), "%",
          "<br>Width95: ", round(width95, 1)
        )
      )
    p <- ggplot(df, aes(x = CRPS, y = model, fill = model, text = tooltip)) +
      geom_bar(stat = "identity", width = 0.6) +
      geom_vline(
        xintercept = df$CRPS[df$model == "persistence"],
        linetype = "dashed", color = "gray50"
      ) +
      scale_fill_manual(values = setNames(df$color, df$model)) +
      xlim(0, 15) +
      labs(x = "CRPS (lower = better)", y = NULL) +
      theme_minimal(base_size = 13) +
      theme(
        legend.position = "none",
        panel.background = element_rect(fill = "white", color = NA),
        plot.background = element_rect(fill = "white", color = NA)
      )
    ggplotly(p, tooltip = "text")
  })

  output$horizon_plot <- renderPlotly({
    df <- by_h() %>%
      filter(split == "test", variant == "calibrated") %>%
      mutate(tooltip = paste0(
        "Model: ", model,
        "<br>Horizon: ", h, " days",
        "<br>CRPS: ", round(CRPS, 3)
      ))
    p <- ggplot(df, aes(x = h, y = CRPS, color = model, group = model, text = tooltip)) +
      geom_line(linewidth = 1) +
      geom_point(size = 2.5) +
      scale_color_manual(values = c(
        "persistence" = colors$gray,
        "arima"       = colors$accent,
        "rf"          = colors$secondary,
        "timesfm"     = colors$primary,
        "chronos"     = "#74C69D",
        "ens3"        = colors$foundation
      )) +
      labs(x = "Forecast Horizon (days)", y = "CRPS", color = "Model") +
      theme_minimal(base_size = 13) +
      theme(
        panel.background = element_rect(fill = "white", color = NA),
        plot.background = element_rect(fill = "white", color = NA)
      )
    ggplotly(p, tooltip = "text")
  })

  output$all_models_plot <- renderPlotly({
    df <- all_forecasts_median() %>%
      filter(datetime >= input$date_range[1], datetime <= input$date_range[2])
    p <- ggplot(df, aes(
      x = datetime, y = prediction, color = model, group = model,
      text = paste0(
        "Model: ", model, "<br>Date: ", datetime,
        "<br>Chla: ", round(prediction, 2), " μg/L"
      )
    )) +
      geom_line(linewidth = 1) +
      scale_color_manual(values = model_colors) +
      labs(x = "Date", y = "Chlorophyll-a (μg/L)", color = "Model") +
      theme_minimal(base_size = 13) +
      theme(
        panel.background = element_rect(fill = "white", color = NA),
        plot.background = element_rect(fill = "white", color = NA)
      )
    ggplotly(p, tooltip = "text")
  })

  output$single_model_plot <- renderPlotly({
    m <- input$selected_model
    df <- read_csv(paste0(base_url, "forecasts/chlorocast_", m, ".csv"),
      show_col_types = FALSE
    ) %>%
      mutate(datetime = as.Date(datetime)) %>%
      filter(datetime >= input$date_range[1], datetime <= input$date_range[2]) %>%
      group_by(datetime) %>%
      summarise(
        lo = quantile(prediction, 0.05), mid = median(prediction),
        hi = quantile(prediction, 0.95), .groups = "drop"
      )
    mc <- model_colors[m]
    plot_ly(df, x = ~datetime) %>%
      add_ribbons(
        ymin = ~lo, ymax = ~hi,
        fillcolor = "rgba(82,183,136,0.2)",
        line = list(color = "transparent"), name = "90% Interval"
      ) %>%
      add_lines(
        y = ~mid, line = list(color = mc, width = 2),
        name = paste("Median -", toupper(m)),
        hovertemplate = "Date: %{x}<br>Chla: %{y:.2f} μg/L<extra></extra>"
      ) %>%
      layout(
        xaxis = list(title = "Date"),
        yaxis = list(title = "Chlorophyll-a (μg/L)"),
        paper_bgcolor = "white", plot_bgcolor = "white",
        legend = list(orientation = "h")
      )
  })

  # Downloads
  output$download_forecast <- downloadHandler(
    filename = function() paste0("chlorocast_all_models_", Sys.Date(), ".csv"),
    content = function(file) {
      write_csv(all_forecasts_median() %>%
        filter(datetime >= input$date_range[1], datetime <= input$date_range[2]), file)
    }
  )

  output$download_single <- downloadHandler(
    filename = function() paste0("chlorocast_", input$selected_model, "_", Sys.Date(), ".csv"),
    content = function(file) {
      df <- read_csv(paste0(base_url, "forecasts/chlorocast_", input$selected_model, ".csv"),
        show_col_types = FALSE
      ) %>%
        mutate(datetime = as.Date(datetime)) %>%
        filter(datetime >= input$date_range[1], datetime <= input$date_range[2])
      write_csv(df, file)
    }
  )
}

shinyApp(ui = ui, server = server)
