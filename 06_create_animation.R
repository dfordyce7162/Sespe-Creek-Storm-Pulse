if (!requireNamespace("gifski", quietly = TRUE)) install.packages("gifski")

storm_hourly <- readr::read_csv(
  file.path(data_dir, "event_with_effective_precipitation.csv"),
  show_col_types = FALSE
)
stopifnot(
  nrow(storm_hourly) > 1L,
  all(diff(as.numeric(storm_hourly$time)) == 3600)
)

output_dir <- file.path(dirname(data_dir), "outputs")
dir.create(output_dir, showWarnings = FALSE)
frame_dir <- tempfile("sespe_frames_")
dir.create(frame_dir)

# Simplify the map for display. Routing still uses the original reach lengths.
geometry <- sf::st_simplify(
  sf::st_geometry(routed_reaches), dTolerance = 15,
  preserveTopology = FALSE
)
xy <- sf::st_coordinates(sf::st_cast(geometry, "MULTILINESTRING"))
reach_row <- xy[, "L2"]
order <- routed_reaches$grid_code
lag <- routed_reaches$lag_hr

# Group line parts by stream order and travel-time delay.
groups <- split(seq_len(nrow(xy)), paste(order[reach_row], lag[reach_row]))
map_lines <- lapply(groups, function(rows) {
  parts <- xy[rows, , drop = FALSE]
  breaks <- c(FALSE, diff(parts[, "L1"]) != 0 | diff(parts[, "L2"]) != 0)
  position <- seq_along(rows) + cumsum(breaks)
  x <- y <- rep(NA_real_, max(position))
  x[position] <- parts[, "X"]
  y[position] <- parts[, "Y"]
  reach <- reach_row[rows[1]]
  list(x = x, y = y, order = order[reach], lag = lag[reach])
})
map_lines <- map_lines[base::order(vapply(map_lines, `[[`, numeric(1), "order"))]

bounds <- sf::st_bbox(routed_reaches)
gage_line <- sf::st_geometry(routed_reaches[routed_reaches$to_node == 91849, ])
gage_xy <- tail(sf::st_coordinates(gage_line), 1)

rain <- storm_hourly$precip_mm
flow <- storm_hourly$discharge_m3s
effective <- storm_hourly$effective_precipitation_mm
hours <- seq_along(rain)
peak_flow <- which.max(flow)
peak_rain <- which.max(rain)
ticks <- seq(1, length(hours), by = 24)
tick_labels <- format(storm_hourly$time[ticks], "%b %d\n%H:%M", tz = "Etc/GMT+8")
colors <- grDevices::colorRampPalette(c("#73CDE6", "#00518A"))(8)

draw_frame <- function(i, file) {
  png(file, width = 1050, height = 800, res = 110, bg = "white")
  on.exit(dev.off())
  layout(matrix(1:3, ncol = 1), heights = c(4.3, 2, 2))
  
  par(mar = c(0.6, 4.6, 3.3, 1.5))
  plot(NA, xlim = bounds[c(1, 3)], ylim = bounds[c(2, 4)],
       asp = 1, axes = FALSE, xlab = "", ylab = "")
  title("Storm Pulse Through the Sespe Creek Stream Network", line = 1.6)
  mtext(format(storm_hourly$time[i], "%b %d, %Y  %H:%M PST",
               tz = "Etc/GMT+8"), side = 3, line = 0.4)
  for (line in map_lines) {
    lines(line$x, line$y, col = "#CCD2D8", lwd = 0.15 + 0.15 * line$order)
  }
  for (line in map_lines) {
    source_hour <- i - line$lag
    if (source_hour >= 1L && effective[source_hour] > 0) {
      color_index <- max(1L, ceiling(8 * effective[source_hour] / max(effective)))
      lines(line$x, line$y, col = colors[color_index],
            lwd = 0.25 + 0.18 * line$order)
    }
  }
  points(gage_xy[1, "X"], gage_xy[1, "Y"], pch = 21, bg = "#CA4D32")
  legend("bottomleft", c("Modeled pulse", "USGS gage"),
         col = c("#00518A", "#CA4D32"), pch = c(15, 16),
         bty = "n", cex = 0.8)
  
  par(mar = c(0.7, 4.6, 2, 1.5))
  plot(hours, flow, type = "l", lwd = 2, col = "#233E55",
       xaxt = "n", xlab = "", ylab = "Discharge (m³/s)",
       main = "Observed discharge (hourly means)")
  abline(v = peak_rain, col = "#2786A8", lty = 3)
  abline(v = peak_flow, col = "#233E55", lty = 3)
  abline(v = i, col = "#CA4D32", lwd = 2)
  points(peak_flow, flow[peak_flow], pch = 16, col = "#233E55")
  legend("topright", c("Rain peak hour", "Discharge peak hour"),
         col = c("#2786A8", "#233E55"), lty = 3, bty = "n", cex = 0.72)
  
  par(mar = c(3.5, 4.6, 2, 1.5))
  plot(hours, rain, type = "h", lwd = 3, col = "#2786A8",
       xaxt = "n", xlab = "", ylab = "Rainfall (mm)",
       main = "Hourly precipitation")
  axis(1, at = ticks, labels = tick_labels, cex.axis = 0.72)
  abline(v = i, col = "#CA4D32", lwd = 2)
}

frames <- file.path(frame_dir, sprintf("frame_%03d.png", hours))
for (i in hours) {
  draw_frame(i, frames[i])
  if (i %% 20L == 0L) message("Rendered ", i, " of ", length(hours), " frames")
}

file.copy(frames[peak_flow], file.path(output_dir, "sespe_storm_still.png"),
          overwrite = TRUE)
gifski::gifski(
  png_files = frames,
  gif_file = file.path(output_dir, "sespe_storm_pulse.gif"),
  width = 1050, height = 800, delay = 0.12
)
message("Saved animation and still image in ", output_dir)