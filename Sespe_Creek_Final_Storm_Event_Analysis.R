# ================================================================
# GEOG 576 | SESPE CREEK | STEP 6 - METHODOLOGICAL AUDIT
# Standalone: run THIS file only. No data downloads.
# Inputs: Sespe_Discharge_Continuous.csv and
#         Sespe_Westates_Hourly_Precip_2025.csv
# ================================================================
packages <- c('readr','dplyr','ggplot2','patchwork','lubridate','tidyr')
for (pkg in packages) if (!requireNamespace(pkg, quietly=TRUE)) install.packages(pkg)
suppressPackageStartupMessages(invisible(lapply(packages, library, character.only=TRUE)))

# Choose existing discharge CSV. Rainfall CSV must be in same folder.
message('Choose Sespe_Discharge_Continuous.csv (existing file)')
q_file <- file.choose()
folder <- dirname(q_file)
p_file <- file.path(folder, 'Sespe_Westates_Hourly_Precip_2025.csv')
if (!file.exists(p_file)) { message('Choose existing Sespe-Westates hourly precipitation CSV'); p_file <- file.choose() }
stopifnot(file.exists(q_file), file.exists(p_file))
area_mi2 <- 251
area_ft2 <- area_mi2 * 5280^2
rain_tz <- 'Etc/GMT+8' # Ventura County fixed PST, no DST
storm_dry_hours <- 12L
response_hours <- 72
min_rain_for_screen <- 0.05 # sensitivity threshold, not a professor-specified cutoff
max_q_gap_for_screen_min <- 30

# Discharge time is already UTC in source CSV.
q_raw <- readr::read_csv(q_file, show_col_types=FALSE)
stopifnot(all(c('time','Discharge_cfs') %in% names(q_raw)))
q <- q_raw %>% transmute(
  datetime=lubridate::ymd_hms(time, tz='UTC', quiet=TRUE),
  discharge_cfs=suppressWarnings(as.numeric(Discharge_cfs))
) %>% filter(!is.na(datetime), is.finite(discharge_cfs), discharge_cfs >= 0) %>%
  arrange(datetime) %>% distinct(datetime, .keep_all=TRUE)

# Ventura County CSV: 13 metadata rows, then 5-column header.
# read_csv with skip=13 uses the actual header, avoiding previous import error.
p_raw <- readr::read_csv(
  p_file,
  skip = 14,
  col_names = c(
    "1 Hour Total Ending At",
    "Rainfall (in)",
    "Code",
    "Quality Code",
    "Publish"
  ),
  col_types = readr::cols(.default = "c"),
  show_col_types = FALSE
)
expected <- c('1 Hour Total Ending At','Rainfall (in)','Code','Quality Code','Publish')
if (!all(expected %in% names(p_raw))) {
  stop('Unexpected rainfall CSV columns: ', paste(names(p_raw), collapse=', '),
       '. Expected 5 Ventura County hourly-data columns.')
}
p0 <- p_raw %>% transmute(
  local_time=lubridate::mdy_hm(`1 Hour Total Ending At`, tz=rain_tz, quiet=TRUE),
  datetime=lubridate::with_tz(local_time, 'UTC'),
  precip_in=suppressWarnings(as.numeric(`Rainfall (in)`)),
  quality_code=`Quality Code`, publication=Publish
) %>% filter(!is.na(datetime)) %>% arrange(datetime) %>%
  distinct(datetime, .keep_all=TRUE) %>%
  mutate(precip_in=ifelse(precip_in < 0, NA_real_, precip_in))

# Check hourly spacing; do not turn missing observations into zero.
overlap_start <- max(min(q$datetime), min(p0$datetime))
overlap_end <- min(max(q$datetime), max(p0$datetime))
stopifnot(overlap_end > overlap_start)
q <- q %>% filter(datetime >= overlap_start, datetime <= overlap_end)
p0 <- p0 %>% filter(datetime >= overlap_start, datetime <= overlap_end)
p <- tibble(datetime=seq(min(p0$datetime), max(p0$datetime), by='hour')) %>%
  left_join(p0 %>% select(datetime,precip_in,quality_code,publication), by='datetime')

# Events: positive-rain hours separated by >=12 observed, consecutive dry hours.
# Unknown hours never count as confirmed dry hours.
wet_idx <- which(!is.na(p$precip_in) & p$precip_in > 0)
stopifnot(length(wet_idx) > 0)
ids <- rep(NA_integer_, nrow(p)); current <- 1L; ids[wet_idx[1]] <- current
if (length(wet_idx) > 1L) for (j in 2:length(wet_idx)) {
  between <- if (wet_idx[j] > wet_idx[j-1]+1L) seq.int(wet_idx[j-1]+1L,wet_idx[j]-1L) else integer(0)
  if (length(between) >= storm_dry_hours &&
      all(!is.na(p$precip_in[between]) & p$precip_in[between]==0)) current <- current+1L
  ids[wet_idx[j]] <- current
}
p$event_id <- ids
storms <- p %>% filter(!is.na(event_id)) %>% group_by(event_id) %>% summarise(
  start=min(datetime)-lubridate::hours(1),
  rain_end=max(datetime), total_precip_in=sum(precip_in),
  peak_precip_in_hr=max(precip_in),
  peak_p_time=datetime[which.max(precip_in)], rainy_hours=n(), .groups='drop') %>% arrange(start)

# Calculate each storm without silently dropping any event.
# A response ends at the earlier of 72h after rain or next storm onset.
# Gap-spanning trapezoids are ESTIMATES; number/length of gaps are retained.
calculate_event <- function(i) {
  ev <- storms[i,]
  next_start <- if (i<nrow(storms)) storms$start[i+1] else max(q$datetime)
  response_end <- min(ev$rain_end+lubridate::hours(response_hours), next_start, max(q$datetime))
  pe <- p %>% filter(datetime>ev$start, datetime<=ev$rain_end)
  qe <- q %>% filter(datetime>=ev$start, datetime<=response_end) %>% arrange(datetime)
  missing_rain <- sum(is.na(pe$precip_in))
  unverified <- sum(pe$publication=='U', na.rm=TRUE)
  preliminary <- sum(pe$publication=='P', na.rm=TRUE)
  out <- tibble(event_id=ev$event_id, response_end=response_end,
    missing_rain_hours=missing_rain, unverified_hours=unverified,
    preliminary_hours=preliminary, q_count=nrow(qe),
    peak_q_cfs=NA_real_, peak_q_time=as.POSIXct(NA,tz='UTC'),
    lag_hours=NA_real_, baseflow_cfs=NA_real_, direct_runoff_ft3=NA_real_,
    runoff_ratio=NA_real_, q_gap_count=NA_integer_, max_q_gap_min=NA_real_,
    boundary_peak=NA, recession_not_complete=NA, no_detectable_rise=NA)
  if (nrow(qe)<2 || response_end<=ev$start) return(out)
  qvals <- qe$discharge_cfs
  dt <- diff(as.numeric(qe$datetime))
  if (any(dt<=0)) stop('Discharge timestamps are not strictly increasing')
  peak_i <- which.max(qvals)
  base <- qvals[1]
  direct <- pmax(qvals-base,0)
  runoff <- sum((head(direct,-1)+tail(direct,-1))/2*dt)
  precip_vol <- (ev$total_precip_in/12)*area_ft2
  out$peak_q_cfs <- qvals[peak_i]
  out$peak_q_time <- qe$datetime[peak_i]
  out$lag_hours <- as.numeric(difftime(out$peak_q_time, ev$peak_p_time,units='hours'))
  out$baseflow_cfs <- base
  out$direct_runoff_ft3 <- runoff
  out$runoff_ratio <- if (precip_vol>0) runoff/precip_vol else NA_real_
  out$q_gap_count <- sum(dt>max_q_gap_for_screen_min*60)
  out$max_q_gap_min <- max(dt)/60
  out$boundary_peak <- peak_i %in% c(1L,nrow(qe))
  # If Q has not returned close to its starting value, the runoff estimate
  # is window-limited. A 10% peak-rise tolerance is an audit heuristic.
  rise <- max(qvals)-base
  out$no_detectable_rise <- rise <= max(1, 0.05*base)
  out$recession_not_complete <- rise>0 &&
    tail(qvals,1)>base+0.10*rise
  out
}
analysis <- dplyr::bind_rows(lapply(seq_len(nrow(storms)), calculate_event))
results <- storms %>% left_join(analysis, by='event_id') %>% mutate(
  tiny_rain=total_precip_in<min_rain_for_screen,
  negative_lag=!is.na(lag_hours) & lag_hours<0,
  # Distinguish cautionary gap / publication flags from strict response screen.
  caution_flag=missing_rain_hours>0 | unverified_hours>0 |
    q_gap_count>0 | recession_not_complete,
  response_screen_pass= !is.na(runoff_ratio) & !is.na(lag_hours) &
    !tiny_rain & !negative_lag & !boundary_peak &
    !no_detectable_rise & missing_rain_hours==0 & q_gap_count==0 &
    !recession_not_complete,
  review_reason=paste0(
    ifelse(tiny_rain,'small rainfall; ',''),
    ifelse(negative_lag,'Q peak precedes rainfall peak; ',''),
    ifelse(is.na(q_gap_count)|q_gap_count>0,'discharge gaps; ',''),
    ifelse(missing_rain_hours>0,'missing rain; ',''),
    ifelse(unverified_hours>0,'unverified rain; ',''),
    ifelse(!is.na(boundary_peak)&boundary_peak,'boundary Q peak; ',''),
    ifelse(!is.na(no_detectable_rise)&no_detectable_rise,'no clear Q rise; ',''),
    ifelse(!is.na(recession_not_complete)&recession_not_complete,'recession truncated; ','')
  )
) %>% arrange(desc(total_precip_in))
# All 29 events remain in the file, including questionable events.
top5 <- head(results,5)
write_csv(results,file.path(folder,'Sespe_Step6_All_Events_Audited.csv'))
write_csv(top5,file.path(folder,'Sespe_Step6_Top5_Audited.csv'))

# Both statistics reported: all numerically calculable vs screened.
all_numeric <- results %>% filter(is.finite(runoff_ratio),is.finite(lag_hours))
screened <- results %>% filter(response_screen_pass %in% TRUE)
mean_or_na <- function(x) if(length(x)) mean(x) else NA_real_
summary_stats <- tibble(
  population=c('All numerically calculable events','Response-screened events'),
  count=c(nrow(all_numeric),nrow(screened)),
  mean_lag_hours=c(mean_or_na(all_numeric$lag_hours),mean_or_na(screened$lag_hours)),
  mean_runoff_ratio=c(mean_or_na(all_numeric$runoff_ratio),mean_or_na(screened$runoff_ratio))
)
write_csv(summary_stats,file.path(folder,'Sespe_Step6_Mean_Comparison.csv'))
print(summary_stats)
print(top5 %>% select(event_id,total_precip_in,peak_q_cfs,lag_hours,runoff_ratio,review_reason))

# Prepare plot lines aligned to each storm onset.
valid_events <- results %>% filter(!is.na(response_end),response_end>start)
make_q <- function(ev) q %>% filter(datetime>=ev$start,datetime<=ev$response_end) %>%
  mutate(elapsed_hours=as.numeric(difftime(datetime,ev$start,units='hours')),
         event=paste0('Event ',ev$event_id))
make_p <- function(ev) p %>% filter(datetime>ev$start,datetime<=ev$rain_end) %>%
  mutate(elapsed_hours=as.numeric(difftime(datetime,ev$start,units='hours'))-0.5,
         event=paste0('Event ',ev$event_id))
q_all <- bind_rows(lapply(seq_len(nrow(valid_events)),function(i)make_q(valid_events[i,])))
p_all <- bind_rows(lapply(seq_len(nrow(valid_events)),function(i)make_p(valid_events[i,])))
top5$event <- paste0('Event ',top5$event_id)
top_ids <- top5$event
cols <- setNames(c('#B93E4D','#D78B25','#2376B6','#269579','#8058AC'),top_ids)
labels <- setNames(paste0(format(top5$start,'%b %d',tz='UTC'),
  ' | P=',sprintf('%.2f',top5$total_precip_in),' in',
  ' | peak Q=',sprintf('%.1f',top5$peak_q_cfs),' cfs',
  ' | lag=',sprintf('%.2f',top5$lag_hours),' h',
  ' | C=',sprintf('%.4f',top5$runoff_ratio),
  ifelse(nchar(top5$review_reason)>0,' *','')),top_ids)

# 1: Top 5 with complete legend and explicit warning.
g1 <- ggplot(filter(q_all,event %in% top_ids),
  aes(elapsed_hours,discharge_cfs,color=event))+
  geom_line(linewidth=.85)+scale_color_manual(values=cols,breaks=top_ids,labels=labels)+
  labs(title='Sespe Creek | Five largest rainfall events',
       subtitle='Water year 2025 | USGS 11113000 | drainage area 251 mi2',
       y='Discharge (cfs)',x=NULL,color='Event: date | precipitation | peak Q | lag | runoff ratio',
       caption='* Audit flag: see Sespe_Step6_Top5_Audited.csv. Runoff uses initial-Q baseflow and gap-spanning trapezoids; single-gauge rainfall.')+
  theme_minimal(base_size=12)+theme(legend.position='bottom',legend.text=element_text(size=9),plot.caption=element_text(size=8,hjust=0))+
  guides(color=guide_legend(ncol=1))
g2 <- ggplot(filter(p_all,event %in% top_ids),
  aes(elapsed_hours,-precip_in,fill=event))+
  geom_col(position='identity',alpha=.5,width=.85,na.rm=TRUE)+
  scale_fill_manual(values=cols)+scale_y_continuous(labels=abs)+
  labs(x='Hours since first rainfall hour',y='Hourly precipitation (in)')+
  theme_minimal(base_size=12)+theme(legend.position='none')
fig1 <- g1/g2+plot_layout(heights=c(3,1))
ggsave(file.path(folder,'Sespe_Step6_Top5_Audited.png'),fig1,width=18,height=12,dpi=240)

# 2: Histogram of all calculable ratios, with screened mean as secondary line.
if(nrow(all_numeric)>0){
  hist <- ggplot(all_numeric,aes(runoff_ratio))+
    geom_histogram(bins=20,fill='#427DAD',color='white')+
    geom_vline(xintercept=mean_or_na(all_numeric$runoff_ratio),linetype='dashed',color='#C24C4C',linewidth=1)+
    {if(nrow(screened)>0)geom_vline(xintercept=mean_or_na(screened$runoff_ratio),linetype='dotted',color='#36806B',linewidth=1) }+
    labs(title='Sespe Creek | Event runoff ratios',
      subtitle=paste0('Detected: ',nrow(results),' | Calculable: ',nrow(all_numeric),
                      ' | Response-screened: ',nrow(screened)),
      x='Direct runoff / rainfall volume (dimensionless)',y='Number of events',
      caption=paste0('Dashed red = all-calculable mean ',signif(mean_or_na(all_numeric$runoff_ratio),4),
        '; dotted green = screened mean ',signif(mean_or_na(screened$runoff_ratio),4),
        '\nAll-calculable mean lag: ',round(mean_or_na(all_numeric$lag_hours),2),
        ' h; screened mean lag: ',round(mean_or_na(screened$lag_hours),2),
        ' h. Negative lags retained in all-calculable mean. Screening is a sensitivity analysis.'))+
    theme_minimal(base_size=13)+theme(plot.caption=element_text(hjust=0,size=9))
  ggsave(file.path(folder,'Sespe_Step6_Runoff_Histogram_Audited.png'),hist,width=15,height=9,dpi=240)
}

# 3: Every event as thin curves; top five bold. Same x-axis for Q and P.
q_all$top <- q_all$event %in% top_ids
p_all$top <- p_all$event %in% top_ids
allq <- ggplot()+
  geom_line(data=filter(q_all,!top),aes(elapsed_hours,discharge_cfs,group=event),linewidth=.17,color='gray60',alpha=.4)+
  geom_line(data=filter(q_all,top),aes(elapsed_hours,discharge_cfs,color=event,group=event),linewidth=1)+
  scale_color_manual(values=cols,breaks=top_ids,labels=labels)+
  labs(title='Sespe Creek | All detected rainfall events',
    subtitle=paste0(nrow(results),' storms; ',nrow(all_numeric),' calculable; ',nrow(screened),' response-screened'),
    x=NULL,y='Discharge (cfs)',color='Five largest storms',
    caption=paste0('All-event mean lag: ',round(mean_or_na(all_numeric$lag_hours),2),' h; mean runoff ratio: ',signif(mean_or_na(all_numeric$runoff_ratio),4),
      ' | Screened mean lag: ',round(mean_or_na(screened$lag_hours),2),' h; ratio: ',signif(mean_or_na(screened$runoff_ratio),4),
      '\n* Flags explained in audited CSV. Gray lines show remaining detected storms.'))+
  theme_minimal(base_size=12)+theme(legend.position='bottom',legend.text=element_text(size=9),plot.caption=element_text(hjust=0,size=8))+
  guides(color=guide_legend(ncol=1))
allp <- ggplot()+
  geom_segment(data=filter(p_all,!top),aes(x=elapsed_hours,xend=elapsed_hours,y=0,yend=-precip_in,group=event),linewidth=.2,color='gray60',alpha=.4,na.rm=TRUE)+
  geom_segment(data=filter(p_all,top),aes(x=elapsed_hours,xend=elapsed_hours,y=0,yend=-precip_in,color=event),linewidth=.7,na.rm=TRUE)+
  scale_color_manual(values=cols)+scale_y_continuous(labels=abs)+
  labs(x='Hours since first rainfall hour',y='Hourly precipitation (in)')+
  theme_minimal(base_size=12)+theme(legend.position='none')
fig3 <- allq/allp+plot_layout(heights=c(3,1))
ggsave(file.path(folder,'Sespe_Step6_All_Events_Audited.png'),fig3,width=18,height=12,dpi=240)

report <- c(
  'GEOG 576 - SESPE CREEK - STEP 6 METHODOLOGICAL AUDIT',
  paste('USGS station: 11113000; drainage area:',area_mi2,'square miles'),
  'Rainfall: Ventura County 224A, fixed PST converted to UTC',
  paste('Detected storms:',nrow(results)),
  paste('Numerically calculable storms:',nrow(all_numeric)),
  paste('Response-screened storms:',nrow(screened)),
  paste('Missing hourly precipitation values:',sum(is.na(p$precip_in))),
  'Event separation: 12 consecutive observed dry hours.',
  'Peak-to-peak lag: observed discharge peak time minus observed rain peak time.',
  'Negative lags retained and flagged, not converted to positive values.',
  'Direct runoff: observed discharge minus initial event discharge, clipped at zero.',
  'Volume: trapezoidal integration across all observations, including gaps.',
  'Gaps are linearly interpolated estimates; not observed data.',
  'Response window: rain end + 72 h, or next event start, whichever is earlier.',
  'Screening excludes small rainfall (<0.05 in), negative lags, gaps >30 min,',
  'missing rainfall, boundary peaks, absent Q rise, and unfinished recessions.',
  'Screen threshold is an analyst sensitivity choice, not a course requirement.',
  'Preliminary and unverified publication flags remain visible in CSV.',
  'Single-gauge rainfall may differ from basin-average precipitation.',
  'Hydrograph attribution, baseflow separation and event boundaries are assumptions.',
  'Screened averages are not equivalent to means of every event.',
  'Review flagged events and instructor preferences before final submission.'
)
writeLines(report,file.path(folder,'Sespe_Step6_Audit_Notes.txt'))
cat('\nSTEP 6 COMPLETE. Files saved to:\n',folder,'\n')
cat('All detected:',nrow(results),' | calculable:',nrow(all_numeric),' | screened:',nrow(screened),'\n')
cat('Open Sespe_Step6_Audit_Notes.txt and audited CSVs before submission.\n')

# ============================================================
# STEP 7 - IMPROVE GRAPH TEXT READABILITY
# No changes to calculations or data
# ============================================================

library(ggplot2)
library(patchwork)

# Consistent, moderately larger text
readable_theme <- theme(
  plot.title = element_text(
    size = 19, face = "bold"
  ),
  plot.subtitle = element_text(size = 13),
  plot.caption = element_text(size = 11),
  axis.title = element_text(size = 13),
  axis.text = element_text(size = 11),
  legend.title = element_text(size = 12),
  legend.text = element_text(size = 11),
  legend.key.height = grid::unit(0.35, "cm"),
  plot.margin = margin(12, 16, 12, 12)
)

# Show plotting objects currently available
cat("\nAvailable plot objects:\n")
print(ls(pattern = "^(g1|g2|histogram|all_q|all_p|top_graph|all_graph)"))

# TOP FIVE HYDROGRAPH
if (exists("g1") && exists("g2")) {
  
  top_readable <- (
    (g1 + readable_theme) /
      (g2 + readable_theme)
  ) +
    plot_layout(heights = c(3, 1))
  
  ggsave(
    file.path(
      folder,
      "Sespe_Top5_Hydrograph_Readable.png"
    ),
    top_readable,
    width = 18,
    height = 12,
    dpi = 300
  )
}

# RUNOFF RATIO HISTOGRAM
if (exists("histogram")) {
  
  histogram_readable <- histogram +
    readable_theme
  
  ggsave(
    file.path(
      folder,
      "Sespe_Runoff_Histogram_Readable.png"
    ),
    histogram_readable,
    width = 16,
    height = 10,
    dpi = 300
  )
}

# ALL EVENTS HYDROGRAPH
if (exists("all_q") && exists("all_p")) {
  
  all_readable <- (
    (all_q + readable_theme) /
      (all_p + readable_theme)
  ) +
    plot_layout(heights = c(3, 1))
  
  ggsave(
    file.path(
      folder,
      "Sespe_All_Events_Hydrograph_Readable.png"
    ),
    all_readable,
    width = 18,
    height = 12,
    dpi = 300
  )
}

cat("\nSTEP 7 COMPLETE\n")
cat("Readable graphs saved in:\n", folder, "\n")

# ==================================================
# STEP 8 - FINAL FONT SIZES AND REMOVE SMALL NOTES
# No changes to data or calculations
# ==================================================

library(ggplot2)
library(patchwork)

# Check that Step 6 graph objects are available
needed <- c("g1", "g2", "hist", "allq", "allp", "folder")
missing <- needed[!vapply(needed, exists, logical(1))]

if (length(missing) > 0) {
  stop("Missing objects: ", paste(missing, collapse = ", "),
       ". Run Step 6 first, not Steps 1-5.")
}

# Font sizes: 2 points above Step 7
final_theme <- theme(
  plot.title = element_text(size = 21, face = "bold"),
  plot.subtitle = element_text(size = 15),
  axis.title = element_text(size = 15),
  axis.text = element_text(size = 13),
  legend.title = element_text(size = 14),
  legend.text = element_text(size = 13),
  plot.margin = margin(12, 16, 12, 12)
)

# 1. TOP FIVE HYDROGRAPH
top_final <- (
  (g1 + labs(caption = NULL) + final_theme) /
    (g2 + final_theme)
) + plot_layout(heights = c(3, 1))

ggsave(
  file.path(folder, "Sespe_Top5_Final_Readable.png"),
  top_final, width = 18, height = 12, dpi = 300
)

# 2. RUNOFF RATIO HISTOGRAM
hist_final <- hist +
  labs(caption = NULL) +
  final_theme

ggsave(
  file.path(folder, "Sespe_Histogram_Final_Readable.png"),
  hist_final, width = 16, height = 10, dpi = 300
)

# 3. ALL EVENTS HYDROGRAPH
all_final <- (
  (allq + labs(caption = NULL) + final_theme) /
    (allp + final_theme)
) + plot_layout(heights = c(3, 1))

ggsave(
  file.path(folder, "Sespe_All_Events_Final_Readable.png"),
  all_final, width = 18, height = 12, dpi = 300
)

cat("\nSTEP 8 COMPLETE - THREE GRAPHS SAVED\n")

# ============================================================
# STEP 9 - FINAL TOP FIVE HYDROGRAPH FOR POWERPOINT
# GEOG 576 - SESPE CREEK
# Uses existing Step 6 results - no recalculation
# ============================================================

library(ggplot2)
library(dplyr)
library(patchwork)

# Confirm the necessary Step 6 objects exist
needed <- c("g1", "g2", "top5", "folder")
missing <- needed[!vapply(needed, exists, logical(1))]

if (length(missing) > 0) {
  stop(
    "Missing Step 6 objects: ",
    paste(missing, collapse = ", "),
    ". Run Step 6 first."
  )
}

# Slightly larger, readable graph text
final_theme <- theme(
  plot.title = element_text(
    size = 21,
    face = "bold"
  ),
  plot.subtitle = element_text(size = 15),
  axis.title = element_text(size = 15),
  axis.text = element_text(size = 13),
  legend.title = element_text(size = 14),
  legend.text = element_text(size = 13),
  legend.key.height = grid::unit(0.4, "cm"),
  plot.margin = margin(12, 15, 12, 12)
)

# Main discharge hydrograph
top_q_final <- g1 +
  labs(caption = NULL) +
  final_theme +
  theme(
    legend.position = "bottom",
    legend.direction = "vertical",
    legend.box = "vertical",
    legend.text = element_text(size = 13)
  ) +
  guides(
    color = guide_legend(ncol = 1)
  )

# Precipitation bars
top_p_final <- g2 +
  labs(caption = NULL) +
  final_theme +
  theme(legend.position = "none")

# Combine the two graphs
top_final <- (
  top_q_final / top_p_final
) +
  plot_layout(heights = c(3, 1))

# Save the updated graph
output_file <- file.path(
  folder,
  "Sespe_Top5_PowerPoint_Final.png"
)

ggsave(
  filename = output_file,
  plot = top_final,
  width = 18,
  height = 12,
  dpi = 300,
  bg = "white"
)

cat("\nSTEP 9 COMPLETE\n")
cat("Final hydrograph saved to:\n")
cat(output_file, "\n")

# ==========================================================
# STEP 10 - IMPROVE ALL-EVENTS HYDROGRAPH VISIBILITY
# GEOG 576 - SESPE CREEK
# No recalculation or new downloads
# ==========================================================

library(ggplot2)
library(dplyr)
library(patchwork)

# Confirm Step 6 objects are available
needed <- c("allq", "allp", "folder")
missing <- needed[
  !vapply(needed, exists, logical(1))
]

if (length(missing) > 0) {
  stop(
    "Missing Step 6 objects: ",
    paste(missing, collapse = ", "),
    ". Run Step 6 to recreate plotting objects."
  )
}

# Consistent readable text
clean_theme <- theme(
  plot.title = element_text(size = 19, face = "bold"),
  plot.subtitle = element_text(size = 13),
  axis.title = element_text(size = 13),
  axis.text = element_text(size = 11),
  legend.title = element_text(size = 12),
  legend.text = element_text(size = 11),
  plot.caption = element_blank(),
  plot.margin = margin(8, 12, 8, 12)
)

# PANEL 1 - Full discharge range
full_q <- allq +
  labs(
    title = "Sespe Creek | All 29 Rainfall Events",
    subtitle = paste(
      "Water Year 2025 | USGS 11113000",
      "| Full discharge range"
    ),
    caption = NULL
  ) +
  clean_theme +
  theme(legend.position = "bottom") +
  guides(color = guide_legend(ncol = 1))

# PANEL 2 - Zoom in on smaller discharge responses
zoom_q <- allq +
  coord_cartesian(ylim = c(0, 200)) +
  labs(
    title = "Detailed View: Lower Discharge Responses",
    subtitle = "Zoomed to 0-200 cfs; large peaks extend beyond view",
    x = NULL,
    y = "Discharge (cfs)",
    caption = NULL
  ) +
  clean_theme +
  theme(
    legend.position = "none",
    plot.title = element_text(size = 15, face = "bold"),
    plot.subtitle = element_text(size = 11)
  )

# PANEL 3 - Hourly precipitation
rain_final <- allp +
  labs(caption = NULL) +
  clean_theme +
  theme(legend.position = "none")

# Combine panels
final_all_events <- (
  full_q /
    zoom_q /
    rain_final
) +
  plot_layout(heights = c(3.3, 1.7, 1.5))

# Save
output_file <- file.path(
  folder,
  "Sespe_All_Events_Zoomed_Final.png"
)

ggsave(
  filename = output_file,
  plot = final_all_events,
  width = 16,
  height = 12,
  dpi = 300,
  bg = "white"
)

cat("\nSTEP 10 COMPLETE\n")
cat("Improved graph saved to:\n")
cat(output_file, "\n")

