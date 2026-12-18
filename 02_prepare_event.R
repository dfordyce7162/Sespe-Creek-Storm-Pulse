storm <- results %>%
  filter(abs(total_precip_in - 3.06) < 0.001) %>%
  slice(1)

stopifnot(nrow(storm) == 1)

print(storm[, c(
  "start", "rain_end", "total_precip_in",
  "missing_rain_hours", "max_q_gap_min"
)])
# Average the four discharge observations in each hour.
# Rainfall and discharge are both labeled by the hour ending, in UTC.
hourly_q <- q %>%
  filter(datetime > storm$start, datetime <= storm$response_end) %>%
  group_by(time = lubridate::ceiling_date(datetime, "hour")) %>%
  summarise(
    discharge_m3s = mean(discharge_cfs) * 0.028316846592,
    readings = n(),
    .groups = "drop"
  )

event <- p %>%
  filter(datetime > storm$start, datetime <= storm$response_end) %>%
  transmute(time = datetime, precip_mm = precip_in * 25.4) %>%
  left_join(hourly_q, by = "time") %>%
  mutate(
    runoff_coefficient = storm$runoff_ratio,
    effective_precipitation_mm = precip_mm * runoff_coefficient
  )

stopifnot(
  !anyNA(event),
  all(event$readings >= 1),
  all(event$effective_precipitation_mm >= 0),
  all(event$effective_precipitation_mm <= event$precip_mm)
)

data_dir <- file.path(folder, "data")
dir.create(data_dir, showWarnings = FALSE)
output <- file.path(data_dir, "event_with_effective_precipitation.csv")
readr::write_csv(select(event, -readings), output)
message("Saved: ", output)