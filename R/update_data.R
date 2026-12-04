library(readr)
library(dplyr)
library(tidyr)

url_insitu <- "https://amnh1.osn.mghpcc.org/bio230121-bucket01/vera4cast/targets/project_id=vera4cast/duration=P1D/daily-insitu-targets.csv.gz"
url_inflow <- "https://amnh1.osn.mghpcc.org/bio230121-bucket01/vera4cast/targets/project_id=vera4cast/duration=P1D/daily-inflow-targets.csv.gz"
url_met <- "https://amnh1.osn.mghpcc.org/bio230121-bucket01/vera4cast/targets/project_id=vera4cast/duration=P1D/daily-met-targets.csv.gz"

insitu <- read_csv(url_insitu, show_col_types = FALSE)
inflow <- read_csv(url_inflow, show_col_types = FALSE)
met <- read_csv(url_met, show_col_types = FALSE)

targets <- dplyr::bind_rows(insitu, inflow, met)

chla <- targets %>%
    filter(site_id == "fcre") %>%
    pivot_wider(
        id_cols = c(datetime, site_id, depth_m),
        names_from = variable,
        values_from = observation,
        values_fn = mean
    ) %>%
    filter(depth_m == 1.6 | is.na(depth_m)) %>%
    mutate(date = as.Date(substr(as.character(datetime), 1, 10))) %>%
    filter(date >= as.Date("2020-01-01")) %>%
    group_by(date) %>%
    summarise(across(where(is.numeric), ~ mean(.x, na.rm = TRUE))) %>%
    ungroup()

required_cols <- c(
    "date", "Chla_ugL_mean", "DO_mgL_mean",
    "DOsat_percent_mean", "Temp_C_mean",
    "AirTemp_C_mean", "SpCond_uScm_mean",
    "fDOM_QSU_mean", "Turbidity_FNU_mean",
    "Flow_cms_mean", "inflow_Temp_C_mean",
    "PAR_umolm2s_mean", "BP_kPa_mean",
    "RH_percent_mean", "WindSpeed_ms_mean",
    "WindDir_degrees_mean", "Rain_mm_sum"
)

for (col in required_cols) {
    if (!col %in% names(chla)) chla[[col]] <- NA
}
chla <- chla %>%
    select(all_of(required_cols)) %>%
    rename(
        lake_DO_mgL_mean = DO_mgL_mean,
        lake_DOsat_percent_mean = DOsat_percent_mean,
        lake_Temp_C_mean = Temp_C_mean,
        met_AirTemp_C_mean = AirTemp_C_mean,
        lake_SpCond_uScm_mean = SpCond_uScm_mean,
        lake_fDOM_QSU_mean = fDOM_QSU_mean,
        lake_Turbidity_FNU_mean = Turbidity_FNU_mean,
        inflow_Flow_cms_mean = Flow_cms_mean,
        met_PAR_umolm2s_mean = PAR_umolm2s_mean,
        met_BP_kPa_mean = BP_kPa_mean,
        met_RH_percent_mean = RH_percent_mean,
        met_WindSpeed_ms_mean = WindSpeed_ms_mean,
        met_WindDir_degrees_mean = WindDir_degrees_mean,
        met_Rain_mm_sum = Rain_mm_sum
    )

write_csv(chla, "chla_daily.csv")
cat("Updated chla_daily.csv:", nrow(chla), "rows\n")
cat("Columns:", paste(names(chla), collapse = ", "), "\n")
