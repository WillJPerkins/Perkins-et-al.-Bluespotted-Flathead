setwd(dirname(rstudioapi::getSourceEditorContext()$path))
getwd()
################################################################################################################################
# Load libraries
################################################################################################################################
library(dplyr)
library(ggplot2)
library(circular)
library(geosphere)
library(gridExtra)
library(grid)
################################################################################################################################
# Function Definitions
################################################################################################################################

# Compute step length and turning angle
tidy_sl_ta <- function(df, x_col = "x", y_col = "y") {
  stopifnot(all(c(x_col, y_col) %in% names(df)))
  
  x <- df[[x_col]]
  y <- df[[y_col]]
  n <- length(x)
  
  sl <- sqrt(diff(x)^2 + diff(y)^2)
  sl <- c(NA, sl)
  
  dir1 <- atan2(y[2:(n-1)] - y[1:(n-2)], x[2:(n-1)] - x[1:(n-2)])
  dir2 <- atan2(y[3:n] - y[2:(n-1)], x[3:n] - x[2:(n-1)])
  angle <- dir2 - dir1
  ta <- angle * 180 / pi
  ta <- ifelse(ta > 180, ta - 360, ifelse(ta < -180, ta + 360, ta))
  ta <- c(NA, NA, ta)
  
  df$SL <- sl
  df$TA <- ta
  return(df)
}

# Generate random walks based on observed trajectory
generate_random_walk <- function(fish_data, num_permutations=10000) {
  num_steps <- nrow(fish_data)
  start_point <- fish_data[1, c("LON", "LAT")]
  start_lon <- start_point$LON
  start_lat <- start_point$LAT
  
  fish_random_walks <- vector("list", num_permutations)
  set.seed(as.integer(factor(fish_data$TRANSMITTER[1])))
  
  for (i in 1:num_permutations) {
    angles <- runif(num_steps, 0, 2*pi)
    steps <- runif(num_steps, min = min(fish_data$SL, na.rm = TRUE), max = max(fish_data$SL, na.rm = TRUE))
    
    lat_disp <- steps / 111320 * sin(angles)
    lon_disp <- steps / (111320 * cos(start_lat * pi/180)) * cos(angles)
    
    lon_walk <- start_lon + cumsum(lon_disp)
    lat_walk <- start_lat + cumsum(lat_disp)
    
    fish_random_walks[[i]] <- data.frame(
      LON = lon_walk,
      LAT = lat_walk,
      walk_id = i,
      fish_id = fish_data$TRANSMITTER[1]
    )
  }
  
  do.call(rbind, fish_random_walks)
}

# Mean squared displacement using Haversine distance
calc_center_msd_meters <- function(lat, lon) {
  center <- c(mean(lon), mean(lat))
  dists <- distGeo(p1 = cbind(lon, lat), p2 = matrix(center, nrow=length(lat), ncol=2, byrow=TRUE))
  mean(dists^2)
}

# Merge first and last bin to fix -180/180 gap
merge_edge_bins <- function(df) {
  first_bin <- min(df$mid)
  last_bin  <- max(df$mid)
  
  df$Freq[df$mid == last_bin] <- df$Freq[df$mid == last_bin] + df$Freq[df$mid == first_bin]
  df$Perc[df$mid == last_bin] <- df$Perc[df$mid == last_bin] + df$Perc[df$mid == first_bin]
  df <- df[df$mid != first_bin, ]
  
  return(df)
}

# Convert bin labels to midpoints in degrees
get_midpoints_deg <- function(breaks) {
  sapply(strsplit(as.character(breaks), ","), function(x) {
    rng <- gsub("\\[|\\(|\\]|\\)", "", x)
    parts <- as.numeric(strsplit(rng, ",")[[1]])
    mean(parts) * 180/pi
  })
}

# Compute histogram and midpoints from angles (radians)
get_rose_df <- function(angles_rad) {
  bins <- cut(angles_rad, breaks = seq(-pi, pi, 15 * pi/180), include.lowest = TRUE, right = TRUE)
  df <- as.data.frame(table(bins))
  colnames(df) <- c("bin", "Freq")
  
  get_mid <- function(b) {
    rng <- gsub("\\[|\\(|\\]|\\)", "", b)
    parts <- as.numeric(strsplit(rng, ",")[[1]])
    mean(parts) * 180/pi
  }
  
  df$mid <- sapply(df$bin, get_mid)
  return(df)
}

# Rose plot function
make_rose_deg <- function(df, title) {
  ggplot(df, aes(x = mid, y = Freq)) +
    geom_bar(stat = "identity", fill = "steelblue", color = "black", width = 15) +
    coord_polar(start = -pi, direction = 1) +
    scale_x_continuous(
      limits = c(-180, 180),
      breaks = seq(-180, 180, 45),
      labels = seq(-180, 180, 45)
    ) +
    theme_minimal() +
    labs(title = title, x = NULL, y = "Frequency") +
    theme(
      axis.title.y = element_text(size = 14),
      axis.ticks.y = element_blank(),
      plot.title = element_text(face = "bold")
    )
}

# Compute average random walk histogram
get_rw_avg_df <- function(rw_df, bin_width = 15) {
  rw_df <- rw_df %>% mutate(angle_rad = TA * pi/180)
  bin_seq <- seq(-pi, pi, bin_width * pi/180)
  rw_df <- rw_df %>% mutate(bin = cut(angle_rad, breaks = bin_seq, include.lowest = TRUE, right = FALSE))
  
  rw_avg <- rw_df %>%
    group_by(walk_id, bin) %>%
    summarise(Freq = n(), .groups = "drop") %>%
    group_by(walk_id) %>%
    mutate(Perc = 100 * Freq / sum(Freq)) %>%
    group_by(bin) %>%
    summarise(Perc = mean(Perc), .groups = "drop")
  
  get_mid <- function(b) {
    rng <- gsub("\\[|\\(|\\]|\\)", "", b)
    parts <- as.numeric(strsplit(rng, ",")[[1]])
    mean(parts)
  }
  rw_avg$mid_rad <- sapply(rw_avg$bin, get_mid)
  return(rw_avg)
}

# Sample angles proportional to average RW distribution
sample_angles_from_avg <- function(rw_avg, n_samples) {
  counts <- round(rw_avg$Perc / 100 * n_samples)
  angles <- rep(rw_avg$mid_rad, counts)
  circular(angles, type="angles", units="radians", modulo="asis")
}


################################################################################################################################
# Load and preprocess data
################################################################################################################################
all.pos <- read.csv("BSF_Positions.csv")
all.pos$interval <- as.POSIXct(all.pos$interval_unix, origin="1970-01-01", tz="UTC")

filtered_data <- all.pos %>%
  filter(dt >= 1.8333 & dt <= 4.1666)

consecutive_data <- filtered_data %>%
  group_by(TRANSMITTER) %>%
  arrange(interval) %>%
  mutate(consecutive_group = cumsum(c(1, diff(row_number()) != 1)))

consecutive_counts <- consecutive_data %>%
  group_by(TRANSMITTER, consecutive_group) %>%
  summarise(consecutive_positions = n(), .groups = 'drop')

long_periods <- consecutive_counts %>%
  filter(consecutive_positions > 120)

longest_periods_filtered <- consecutive_data %>%
  semi_join(long_periods, by = c("TRANSMITTER", "consecutive_group"))

all.pos <- longest_periods_filtered

df_list <- split(all.pos, all.pos$TRANSMITTER)
list2env(df_list, envir = .GlobalEnv)


################################################################################################################################
# Generate Random Walks
################################################################################################################################
all_fish_random_walks <- lapply(df_list, generate_random_walk)


################################################################################################################################
# Calculate MSD for actual and random walks
################################################################################################################################
actual_msd_df <- all.pos %>%
  group_by(TRANSMITTER) %>%
  summarise(
    center_msd_m2 = calc_center_msd_meters(LAT, LON),
    center_msd_m = sqrt(center_msd_m2)
  )

rw_msd_list <- lapply(all_fish_random_walks, function(rw_data) {
  rw_split <- split(rw_data, rw_data$walk_id)
  center_vals <- sapply(rw_split, function(df) {
    calc_center_msd_meters(df$LAT, df$LON)
  })
  data.frame(
    fish_id = unique(rw_data$fish_id),
    center_msd_rw_m2 = mean(center_vals),
    center_msd_rw_m = sqrt(mean(center_vals))
  )
})

rw_msd_df <- do.call(rbind, rw_msd_list)

msd_compare <- merge(actual_msd_df, rw_msd_df, by.x="TRANSMITTER", by.y="fish_id") %>%
  mutate(difference_m = center_msd_m - center_msd_rw_m)


################################################################################################################################
# Compute turning angles
################################################################################################################################
observed_ta_list <- lapply(split(all.pos, all.pos$TRANSMITTER), function(fish_df) {
  tidy_sl_ta(fish_df, x_col = "LON", y_col = "LAT") %>%
    select(SL, TA)
})
names(observed_ta_list) <- unique(all.pos$TRANSMITTER)

random_ta_list <- lapply(all_fish_random_walks, function(rw_data) {
  rw_split <- split(rw_data, rw_data$walk_id)
  rw_ta_all <- lapply(names(rw_split), function(id) {
    tidy_sl_ta(rw_split[[id]], x_col = "LON", y_col = "LAT") %>%
      select(SL, TA) %>%
      mutate(walk_id = id)
  })
  do.call(rbind, rw_ta_all)
})
names(random_ta_list) <- names(all_fish_random_walks)


################################################################################################################################
# Example rose plots for F19
################################################################################################################################
fish_id <- "F19"
obs_df <- observed_ta_list[[fish_id]]
rw_df  <- random_ta_list[[fish_id]]

obs_ta <- na.omit(obs_df$TA) * pi/180
rw_ta  <- na.omit(rw_df$TA) * pi/180

obs_counts <- get_rose_df(obs_ta)
rw_counts  <- get_rose_df(rw_ta)

total_obs <- sum(obs_counts$Freq)
total_rw <- sum(rw_counts$Freq)
rw_counts$Freq <- rw_counts$Freq * (total_obs / total_rw)

p_obs <- make_rose_deg(obs_counts, paste("a)"))
p_rw  <- make_rose_deg(rw_counts,  paste("b)"))

x_lab <- textGrob("Turning angle (°)", gp = gpar(fontsize = 14), hjust = 0.45, vjust = -1)
y_lab <- textGrob("Frequency", gp = gpar(fontsize = 14), hjust = 0.5, rot = 90)

grid.arrange(p_obs, p_rw, nrow = 2, bottom = x_lab)


################################################################################################################################
# Kuiper's Test for observed TAs
################################################################################################################################
kuiper_results <- lapply(observed_ta_list, function(df) {
  ta_rad <- na.omit(df$TA) * pi/180
  ta_circular <- circular(ta_rad, type="angles", units="radians", modulo="asis")
  kuiper.test(ta_circular)
})

################################################################################################################################
# Kuiper's Test for average random walk TAs
################################################################################################################################
kuiper_rw_avg <- lapply(names(random_ta_list), function(fish_id) {
  rw_df <- random_ta_list[[fish_id]]
  obs_df <- observed_ta_list[[fish_id]]
  if(nrow(rw_df) == 0 || nrow(obs_df) == 0) return(NULL)
  
  rw_avg <- get_rw_avg_df(rw_df)
  sampled_angles <- sample_angles_from_avg(rw_avg, n_samples = length(na.omit(obs_df$TA)))
  kuiper.test(sampled_angles)
})
names(kuiper_rw_avg) <- names(random_ta_list)
