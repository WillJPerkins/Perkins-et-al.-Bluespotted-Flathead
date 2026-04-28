setwd(dirname(rstudioapi::getSourceEditorContext()$path))
getwd()

library(sp)
library(adehabitatHR)
library(dplyr)
library(progress)
library(mgcv)
library(MuMIn)


#Input Good fish Flathead data
all.pos <- read.csv("BSF_POSITIONS.csv") %>% 
  filter(HPE < 10)

all.pos$date.time <- as.POSIXct(all.pos$exact_unix, tz = 'Australia/Sydney')
all.pos$interval <- as.POSIXct(all.pos$interval_unix, tz = 'Australia/Sydney')

fish <- unique(all.pos$TRANSMITTER)

# Organize the data by fish ID and interval
fish.pos.sort <- all.pos %>%
  arrange(TRANSMITTER, interval) %>%
  group_by(TRANSMITTER, interval) %>%
  arrange(date.time, .by_group = TRUE)

# Filter the data to remove intervals with fewer than 5 GPS positions for each fish
fish.pos.clean <- fish.pos.sort %>%
  group_by(TRANSMITTER, interval) %>%    # Group by TRANSMITTER and interval
  filter(n() >= 5) %>%                   # Keep groups with 5 or more rows
  ungroup()                              # Ungroup after filtering

fish.pos.clean$TRANSMITTER <- as.factor(fish.pos.clean$TRANSMITTER)

fish <- unique(fish.pos.clean$TRANSMITTER)
# Split the data and name the list elements by FishID
fish_data_list <- fish.pos.clean %>%
  group_split(TRANSMITTER) %>%
  set_names(unique(fish.pos.clean$TRANSMITTER))

# Loop through each fish and save the data to a separate data frame
for (fish_name in fish) {
  # Extract the data for the current fish
  fish_data <- fish_data_list[[fish_name]]
  
  # Create a variable name for the data frame
  df_name <- fish_name
  
  # Assign the data frame to the global environment
  assign(df_name, fish_data)
}

############################################################################################################
############################################################################################################
analyze_fish <- function(fish_data, fish_id) {
  # Precompute reference kernel for bandwidth scaling
  base_kernel <- kernelUD(
    xy = SpatialPoints(coords = fish_data[, c("UTM_Longitude", "UTM_Latitude")]), 
    h = "href",
    grid = 200,
    extent = 1,
    kern = "bivnorm"
  )
  
  # Range of h multipliers
  hValsCorr <- seq(1.5, 0.3, by = -0.05)
  intervals <- unique(fish_data$interval)
  
  # Progress bar for intervals
  pb_intervals <- progress_bar$new(
    format = paste0("Fish ", fish_id, " [:bar] :percent | Interval :current/:total | Elapsed: :elapsed"),
    total = length(intervals),
    clear = FALSE,
    width = 80
  )
  
  # Dataframe to store minH values
  results_minH <- data.frame(
    Interval = as.POSIXct(rep(NA, length(intervals)), origin = "1970-01-01", tz = "Australia/Sydney"),
    MinHval = rep(NA_real_, length(intervals))
  )
  
  # Loop through each interval
  for (i in seq_along(intervals)) {
    pb_intervals$tick()
    
    interval_data <- fish_data[fish_data$interval == intervals[i], ]
    if (nrow(interval_data) < 2) next
    
    hValsA <- numeric(length(hValsCorr))
    nPolygons <- numeric(length(hValsCorr))
    
    found_valid_h <- FALSE
    grid_val <- 500
    extent_val <- 10
    
    for (attempt in 1:10) {
      tryCatch({
        for (j in seq_along(hValsCorr)) {
          udKerHvals <- kernelUD(
            xy = SpatialPoints(coords = interval_data[, c("UTM_Longitude", "UTM_Latitude")]), 
            h = base_kernel@h$h * hValsCorr[j], 
            grid = grid_val, 
            extent = extent_val, 
            kern = "bivnorm", 
            same4all = TRUE
          )
          hValsA[j] <- as.numeric(udKerHvals@h$h)
          
          hrKer95 <- getverticeshr(udKerHvals, percent = 95)
          
          if (!is.null(hrKer95@polygons[[1]])) {
            nPolygons[j] <- length(hrKer95@polygons[[1]]@Polygons)
          } else {
            nPolygons[j] <- NA
          }
        }
        
        if (any(nPolygons == 1, na.rm = TRUE)) {
          minHval <- hValsA[max(which(nPolygons == 1))]
          results_minH$Interval[i] <- intervals[i]
          results_minH$MinHval[i] <- minHval
          found_valid_h <- TRUE
        }
        
        break
      }, error = function(e) {
        grid_val <- grid_val + 500
        extent_val <- extent_val + 10
      })
    }
    
    if (!found_valid_h) {
      results_minH$Interval[i] <- intervals[i]
      results_minH$MinHval[i] <- NA
    }
  }
  
  # Drop rows without MinH
  results_minH <- results_minH[!is.na(results_minH$MinHval), ]
  
  # ---- SPACE USE CALCULATION ----
  results_space <- list()
  
  for (interval in unique(fish_data$interval)) {
    subset_data <- fish_data[fish_data$interval == interval, ]
    if (nrow(subset_data) < 2) next
    
    href_value <- results_minH$MinHval[results_minH$Interval == interval]
    if (length(href_value) == 0) next
    
    subset_kernel <- kernelUD(
      xy = SpatialPoints(coords = subset_data[, c("UTM_Longitude", "UTM_Latitude")]), 
      h = href_value, 
      grid = 500, 
      extent = 3, 
      kern = "bivnorm"
    )
    
    subset_iso95 <- tryCatch(getverticeshr(subset_kernel, percent = 95), error = function(e) NULL)
    subset_iso50 <- tryCatch(getverticeshr(subset_kernel, percent = 50), error = function(e) NULL)
    
    area_95 <- if (!is.null(subset_iso95) && !is.null(subset_iso95@polygons)) {
      sum(sapply(subset_iso95@polygons, function(p) sum(sapply(p@Polygons, function(poly) poly@area))))
    } else {
      NA
    }
    
    area_50 <- if (!is.null(subset_iso50) && !is.null(subset_iso50@polygons)) {
      sum(sapply(subset_iso50@polygons, function(p) sum(sapply(p@Polygons, function(poly) poly@area))))
    } else {
      NA
    }
    
    results_space[[as.character(interval)]] <- data.frame(
      Interval = interval,
      `Space Use 95% m^2` = area_95,
      `Space Use 50% m^2` = area_50
    )
  }
  
  results_space <- do.call(rbind, results_space)
  results_space$interval <- as.POSIXct(results_space$Interval, origin = "1970-01-01", tz = "Australia/Sydney")
  
  # Save CSVs per fish
  write.csv(results_minH, paste0(fish_id, "_minHval.csv"), row.names = FALSE)
  write.csv(results_space, paste0(fish_id, "_spaceuse.csv"), row.names = FALSE)
  
  list(minHval = results_minH, space = results_space)
}




all_results <- list()

pb_fish <- progress_bar$new(
  format = "Overall [:bar] :percent | Fish :current/:total | Elapsed: :elapsed",
  total = length(fish_data_list),
  clear = FALSE,
  width = 80
)

for (fish_id in names(fish_data_list)) {
  pb_fish$tick()
  fish_data <- fish_data_list[[fish_id]]
  if (nrow(fish_data) < 5) next
  all_results[[fish_id]] <- analyze_fish(fish_data, fish_id)
}


fish_space <- bind_rows(
  lapply(names(all_results), function(f) {
    df <- all_results[[f]]$space
    df$FishID <- f
    df
  })
)

###########################################################################################################
############################################################################################################
# Working with the combined dataset
###########################################################################################################
############################################################################################################

# Check the combined dataframe
summary(fish_space)

fish_space <- fish_space %>%
  rename(interval_unix = Interval)

fish_space$interval <- as.POSIXct(fish_space$interval_unix)

#add in the fish lengths to the data
lengths <- read.csv("BSF_lengths.csv", stringsAsFactors = FALSE)
fish_space$FishID <- as.factor(fish_space$FishID)
lengths$ID <- as.factor(lengths$ID)

# Keep only fish in fish_space
lengths <- lengths[lengths$ID %in% unique(fish_space$FishID), ]

# Merge on FishID (rename column first so they match)
names(lengths)[names(lengths) == "ID"] <- "FishID"

fish_space <- merge(fish_space, lengths, by = "FishID", all.x = TRUE)

#Bring in the environmental data

Envi <- read.csv("BSF_Environmental.csv")

Envi$interval <- as.POSIXct(Envi$interval_unix)
Envi$interval_unix.x <-NULL

fish.envi <- merge(fish_space, Envi, by = 'interval')
fish.envi$ID <- as.factor(fish.envi$FishID)


fish.envi <- fish.envi %>%
  rename(space_95 = Space.Use.95..m.2,
         space_50 = Space.Use.50..m.2)

#Removing any data from first 5 days to match everything else
# Specify the cutoff datetime
cutoff_datetime <- as.POSIXct("23/09/2014 00:00", format = "%d/%m/%Y %H:%M")

# Filter the data to remove rows with dates before the cutoff date
fish.envi <- fish.envi %>% filter(interval >= cutoff_datetime)


#write.csv(fish.envi, "KDE_MODEL_DATA.csv", row.names = F)
###########################################################################################################
############################################################################################################
# Checking for correlation between predictors
###########################################################################################################
############################################################################################################
#Testing VIF and Pearsons
library(usdm)

vif_results <- vifcor(Envi[, c("rainfall","SST", "pressure","winds","windd","waveah",
                               "tod","toy")], th = 0.9)
print(vif_results)
# Your original variables
variables <- c("rainfall","SST", "pressure","winds", "windd", "waveah", "tod","toy")

# Custom labels you want to display on the corrplot
custom_labels <- c("Rainfall (mm)",
                   "Sea surface temp (°C)",
                   "Atmospheric pressure (hPa)",
                   "Wind speed (km/h)",
                   "Wind direction (°)",
                   "Wave height (m)",
                   "Time of day",
                   "Time of year")
# Compute the correlation matrix
cor_matrix <- cor(Envi[, variables],
                  use = "pairwise.complete.obs")

# Load corrplot library
library(corrplot)

# Create the correlation plot with custom labels
# Assign custom labels to the correlation matrix
rownames(cor_matrix) <- custom_labels
colnames(cor_matrix) <- custom_labels

# Plot the correlation matrix
corrplot(cor_matrix,
         method = "color",
         addCoef.col = "black",
         tl.cex = 0.8)  # Adjust text size if needed
# Adjust label size if necessaryrm(vif_results,cor_matrix)

###########################################################################################################
############################################################################################################
# Creating a model
###########################################################################################################
############################################################################################################
#fish.envi <- read.csv("KDE_MODEL_DATA.csv")

fish.envi$interval <- as.POSIXct(fish.envi$interval_unix.x)
fish.envi$FishID <- as.factor(fish.envi$FishID)

n_distinct(fish.envi$FishID)

KDE_MODEL_SP <- bam(space_95 ~ rainfall + winds + SST + waveah  + 
            pressure + length + s(windd, bs = "cc") + ti(windd, winds) +
            s(tod, bs = "cc") + s(toy, bs = "cc") + s(FishID, bs = "re"),
            family = Gamma(link = "log"), data = fish.envi)

summary(KDE_MODEL_SP)
AIC(KDE_MODEL_SP)

#create the model df and order by ID and interval
dat <- fish.envi %>%
  rename(TRANSMITTER = FishID) %>%
  filter(!is.na(space_95), space_95 > 0) %>%
  arrange(TRANSMITTER, interval) %>%
  group_by(TRANSMITTER) %>%
  mutate(dt = as.numeric(difftime(interval, lag(interval), units = "secs"))) %>%
  ungroup()

#what is the typical time between space use estimates
typ_dt <- median(dat$dt, na.rm = TRUE)

#Assign breaks in each fish based on time between estimates (establish which estimates may be correlated by time)
dat <- dat %>%
  group_by(TRANSMITTER) %>%
  mutate(AR_start = row_number() == 1 | is.na(dt) | dt > 1.5 * typ_dt) %>%
  ungroup()

# Keep a factor copy in the data so prediction helpers such as ggpredict do not
# fail on a logical column stored with the fitted model.
dat$AR.start <- factor(dat$AR_start, levels = c(FALSE, TRUE))

# Cyclic basis setup for direction, time of day, and time of year.
k_tod <- min(12, dplyr::n_distinct(dat$tod) - 1)
k_toy <- 40
kn2 <- list(windd = c(0, 360), tod = c(0, 24), toy = c(1, 365))

n_distinct(fish.envi$FishID)

#base model
m_base <- bam(
  space_95 ~ cum.rainfall + winds + SST + waveah +
    s(windd, bs = "cc", k = 12) +
    ti(windd, winds, bs = c("cc", "tp"), k = c(12, 10)) +
    pressure + length +
    s(tod, bs = "cc", k = k_tod) +
    s(toy, bs = "cc", k = k_toy) +
    s(TRANSMITTER, bs = "re"),
  family = Gamma(link = "log"),
  data = dat,
  method = "fREML",
  knots = kn2,
  discrete = TRUE
)

dat$resid_p_base <- residuals(m_base, type = "pearson")

summary(m_base)
summary(dat$resid_p_base)
quantile(dat$resid_p_base, probs = c(.001, .01, .05, .5, .95, .99, .999), na.rm = TRUE)
mean(abs(dat$resid_p_base) > 2, na.rm = TRUE)

head(dat)

rho_by_fish <- dat %>%
  filter(!AR_start) %>%
  arrange(TRANSMITTER, interval) %>%
  group_by(TRANSMITTER) %>%
  mutate(lag_resid = lag(resid_p_base)) %>%
  summarise(
    n   = sum(!is.na(resid_p_base) & !is.na(lag_resid)),
    rho = if (n >= 2) cor(resid_p_base, lag_resid, use = "complete.obs") else NA_real_,
    .groups = "drop"
  ) %>%
  filter(is.finite(rho), n >= 5)

summary(rho_by_fish$rho)

rho_hat <- median(rho_by_fish$rho, na.rm = TRUE)
rho_hat <- max(0, min(rho_hat, 0.99))
rho_hat

top_ids <- dat %>%
  count(TRANSMITTER, sort = TRUE) %>%
  slice_head(n = 3) %>%
  pull(TRANSMITTER)

for (id in top_ids) {
  r <- dat$resid_p_base[dat$TRANSMITTER == id]
  cat("\n--- Base-model ACF for", id, " (n =", length(r), ") ---\n")
  print(acf(r, na.action = na.pass))
}

#AR(1) model
m_ar1 <- bam(
  space_95 ~ cum.rainfall + winds + SST + waveah +
    s(windd, bs = "cc", k = 12) +
    ti(windd, winds, bs = c("cc", "tp"), k = c(12, 10)) +
    pressure + length +
    s(tod, bs = "cc", k = k_tod) +
    s(toy, bs = "cc", k = k_toy) +
    s(TRANSMITTER, bs = "re"),
  family = Gamma(link = "log"),
  data = dat,
  method = "fREML",
  knots = kn2,
  discrete = TRUE,
  rho = rho_hat,
  AR.start = dat$AR_start
)
summary(m_ar1)

#Removing Wind Direction
m_ar1_nowindd <- bam(
  space_95 ~ cum.rainfall + winds + SST + waveah +
    ti(windd, winds, bs = c("cc", "tp"), k = c(12, 10)) +
    pressure + length +
    s(tod, bs = "cc", k = k_tod) +
    s(toy, bs = "cc", k = k_toy) +
    s(TRANSMITTER, bs = "re"),
  family = Gamma(link = "log"),
  data = dat,
  method = "fREML",
  knots = kn2,
  discrete = TRUE,
  rho = rho_hat,
  AR.start = dat$AR_start
)

summary(m_ar1_nowindd)

#Removing wind direction and the wind interactio term
m_ar1_nowing <- bam(
  space_95 ~ cum.rainfall + winds + SST + waveah +
    pressure + length +
    s(tod, bs = "cc", k = k_tod) +
    s(toy, bs = "cc", k = k_toy) +
    s(TRANSMITTER, bs = "re"),
  family = Gamma(link = "log"),
  data = dat,
  method = "fREML",
  knots = kn2,
  discrete = TRUE,
  rho = rho_hat,
  AR.start = dat$AR_start
)
summary(m_ar1_nowing)

n_distinct(dat$TRANSMITTER)
AIC(m_base, m_ar1, m_ar1_nowindd, m_ar1_nowing)

m_final <- m_ar1
dat$resid_p_final <- residuals(m_final, type = "pearson")

summary(m_final)
summary(dat$resid_p_final)
quantile(dat$resid_p_final, probs = c(.001, .01, .05, .5, .95, .99, .999), na.rm = TRUE)
mean(abs(dat$resid_p_final) > 2, na.rm = TRUE)

gam.check(m_final)
concurvity(m_final, full = TRUE)

top_ids <- dat %>%
  count(TRANSMITTER, sort = TRUE) %>%
  slice_head(n = 3) %>%
  pull(TRANSMITTER)

for (id in top_ids) {
  r_before <- dat$resid_p_base[dat$TRANSMITTER == id]
  r_after <- dat$resid_p_final[dat$TRANSMITTER == id]
  
  cat("\n============================\n")
  cat("TRANSMITTER:", id, "\n")
  cat("============================\n")
  
  cat("\nPre-AR ACF\n")
  print(acf(r_before, na.action = na.pass))
  
  cat("\nPost-AR ACF\n")
  print(acf(r_after, na.action = na.pass))
}


rho_final_by_fish <- dat %>%
  filter(!AR_start) %>%
  group_by(TRANSMITTER) %>%
   mutate(lag_resid = lag(resid_p_final)) %>%
  summarise(
    n = sum(!is.na(resid_p_final) & !is.na(lag(resid_p_final))),
    rho = if(n >= 2) cor(resid_p_final, lag_resid, use = "complete.obs") else NA_real_,
    .groups = "drop"
  ) %>%
  filter(is.finite(rho), n >= 5)


summary(rho_final_by_fish$rho)








############################################################################################################
########################################################################################################################################################################################################################
########################################################################################################################################################################################################################
############################################################################################################
############################################################################################################

# Space Use KUD Estimation Method Sensitivity Analysis

############################################################################################################
############################################################################################################
############################################################################################################
############################################################################################################
############################################################################################################

#Input Good fish Flathead data
all.pos <- read.csv("BSF_Positions.csv") %>% 
  filter(HPE < 10)

n_distinct(all.pos$TRANSMITTER)

all.pos$date.time <- as.POSIXct(all.pos$exact_unix, tz = 'Australia/Sydney')
all.pos$interval <- as.POSIXct(all.pos$interval_unix, tz = 'Australia/Sydney')

fish <- unique(all.pos$TRANSMITTER)

# Organize the data by fish ID and interval
fish.pos.sort <- all.pos %>%
  arrange(TRANSMITTER, interval) %>%
  group_by(TRANSMITTER, interval) %>%
  arrange(date.time, .by_group = TRUE)

# Filter the data to remove intervals with fewer than 5 GPS positions for each fish
fish.pos.clean <- fish.pos.sort %>%
  group_by(TRANSMITTER, interval) %>%
  filter(n() >= 5) %>%
  ungroup()

fish.pos.clean$TRANSMITTER <- as.factor(fish.pos.clean$TRANSMITTER)

fish <- unique(fish.pos.clean$TRANSMITTER)

# Split the data and name the list elements by FishID
fish_data_list <- fish.pos.clean %>%
  group_split(TRANSMITTER) %>%
  set_names(unique(fish.pos.clean$TRANSMITTER))

# Loop through each fish and save the data to a separate data frame
for (fish_name in fish) {
  fish_data <- fish_data_list[[fish_name]]
  df_name <- fish_name
  assign(df_name, fish_data)
}

############################################################################################################
############################################################################################################

# BASE METHOD

# SIMPLIFIED analyze_fish: uses standard href bandwidth for all fish/intervals
# No single-polygon constraint — estimates may include multiple polygons
############################################################################################################
############################################################################################################

analyze_fish <- function(fish_data, fish_id) {
  
  results_space <- list()
  
  pb_intervals <- progress_bar$new(
    format = paste0("Fish ", fish_id, " [:bar] :percent | Interval :current/:total | Elapsed: :elapsed"),
    total = length(unique(fish_data$interval)),
    clear = FALSE,
    width = 80
  )
  
  for (interval in unique(fish_data$interval)) {
    pb_intervals$tick()
    
    subset_data <- fish_data[fish_data$interval == interval, ]
    if (nrow(subset_data) < 2) next
    
    # Use standard href bandwidth — no single-polygon constraint
    subset_kernel <- tryCatch(
      kernelUD(
        xy = SpatialPoints(coords = subset_data[, c("UTM_Longitude", "UTM_Latitude")]),
        h = "href",
        grid = 500,
        extent = 10,
        kern = "bivnorm"
      ),
      error = function(e) NULL
    )
    
    if (is.null(subset_kernel)) next
    
    subset_iso95 <- tryCatch(getverticeshr(subset_kernel, percent = 95), error = function(e) NULL)
    subset_iso50 <- tryCatch(getverticeshr(subset_kernel, percent = 50), error = function(e) NULL)
    
    area_95 <- if (!is.null(subset_iso95) && !is.null(subset_iso95@polygons)) {
      sum(sapply(subset_iso95@polygons, function(p) sum(sapply(p@Polygons, function(poly) poly@area))))
    } else {
      NA
    }
    
    area_50 <- if (!is.null(subset_iso50) && !is.null(subset_iso50@polygons)) {
      sum(sapply(subset_iso50@polygons, function(p) sum(sapply(p@Polygons, function(poly) poly@area))))
    } else {
      NA
    }
    
    results_space[[as.character(interval)]] <- data.frame(
      Interval = interval,
      `Space Use 95% m^2` = area_95,
      `Space Use 50% m^2` = area_50
    )
  }
  
  results_space <- do.call(rbind, results_space)
  results_space$interval <- as.POSIXct(results_space$Interval, origin = "1970-01-01", tz = "Australia/Sydney")
  
  write.csv(results_space, paste0(fish_id, "_href_spaceuse.csv"), row.names = FALSE)
  
  list(space = results_space)
}

############################################################################################################
# Run analysis across all fish
############################################################################################################

all_results_href <- list()

pb_fish <- progress_bar$new(
  format = "Overall [:bar] :percent | Fish :current/:total | Elapsed: :elapsed",
  total = length(fish_data_list),
  clear = FALSE,
  width = 80
)

for (fish_id in names(fish_data_list)) {
  pb_fish$tick()
  fish_data <- fish_data_list[[fish_id]]
  if (nrow(fish_data) < 5) next
  all_results_href[[fish_id]] <- analyze_fish(fish_data, fish_id)
}

############################################################################################################
# Combine results
############################################################################################################

fish_space_BASE <- bind_rows(
  lapply(names(all_results_href), function(f) {
    df <- all_results_href[[f]]$space
    df$FishID <- f
    df
  })
)

############################################################################################################
############################################################################################################
# Working with the combined href dataset
############################################################################################################
############################################################################################################

summary(fish_space_BASE)

fish_space_BASE <- fish_space_BASE %>%
  rename(interval_unix = Interval)

fish_space_BASE$interval <- as.POSIXct(fish_space_BASE$interval_unix)

# Add fish lengths
lengths <- read.csv("BSF_lengths.csv", stringsAsFactors = FALSE)
fish_space_BASE$FishID <- as.factor(fish_space_BASE$FishID)
lengths$ID <- as.factor(lengths$ID)

lengths <- lengths[lengths$ID %in% unique(fish_space_BASE$FishID), ]
names(lengths)[names(lengths) == "ID"] <- "FishID"

fish_space_BASE <- merge(fish_space_BASE, lengths, by = "FishID", all.x = TRUE)

# Bring in environmental data
Envi <- read.csv("BSF_Environmental.csv")
Envi$interval <- as.POSIXct(Envi$interval_unix)
Envi$interval_unix.x <- NULL

fish.envi.BASE <- merge(fish_space_BASE, Envi, by = 'interval')
fish.envi.BASE$ID <- as.factor(fish.envi.BASE$FishID)

fish.envi.BASE <- fish.envi.BASE %>%
  rename(space_95 = Space.Use.95..m.2,
         space_50 = Space.Use.50..m.2)

# Remove first 5 days to match original dataset
cutoff_datetime <- as.POSIXct("23/09/2014 00:00", format = "%d/%m/%Y %H:%M")
fish.envi.BASE <- fish.envi.BASE %>% filter(interval >= cutoff_datetime)

# Optional: save combined dataset
# write.csv(fish.envi.BASE, "KDE_href_MODEL_DATA.csv", row.names = FALSE)

############################################################################################################
############################################################################################################
# Checking for correlation between predictors (same as original — skip if already done)
############################################################################################################
############################################################################################################

library(usdm)

vif_results <- vifcor(Envi[, c("rainfall","SST", "pressure","winds","windd","waveah",
                               "tod","toy")], th = 0.9)
print(vif_results)

variables <- c("rainfall","SST", "pressure","winds", "windd", "waveah", "tod","toy")

custom_labels <- c("Rainfall (mm)",
                   "Sea surface temp (°C)",
                   "Atmospheric pressure (hPa)",
                   "Wind speed (km/h)",
                   "Wind direction (°)",
                   "Wave height (m)",
                   "Time of day",
                   "Time of year")

cor_matrix <- cor(Envi[, variables], use = "pairwise.complete.obs")

library(corrplot)

rownames(cor_matrix) <- custom_labels
colnames(cor_matrix) <- custom_labels

corrplot(cor_matrix,
         method = "color",
         addCoef.col = "black",
         tl.cex = 0.8)

############################################################################################################
############################################################################################################
# MODEL: href bandwidth data (full dataset)
############################################################################################################
############################################################################################################
fish.envi.BASE <- read.csv("KDE_href_MODEL_DATA.csv")
fish.envi.BASE$interval <- as.POSIXct(fish.envi.BASE$interval_unix.x)
fish.envi.BASE$FishID <- as.factor(fish.envi.BASE$FishID)

n_distinct(fish.envi.BASE$FishID)

KDE_MODEL_BASE <- bam(space_95 ~ rainfall + winds + SST + waveah +
                        pressure + length + s(windd, bs = "cc") + ti(windd, winds) +
                        s(tod, bs = "cc") + s(toy, bs = "cc") + s(FishID, bs = "re"),
                      family = Gamma(link = "log"), data = fish.envi.BASE)

summary(KDE_MODEL_BASE)
AIC(KDE_MODEL_BASE)


dat <- fish.envi.BASE %>%
  rename(TRANSMITTER = FishID) %>%
  filter(!is.na(space_95), space_95 > 0) %>%
  arrange(TRANSMITTER, interval) %>%
  group_by(TRANSMITTER) %>%
  mutate(dt = as.numeric(difftime(interval, lag(interval), units = "secs"))) %>%
  ungroup()

#what is the typical time between space use estimates
typ_dt <- median(dat$dt, na.rm = TRUE)

#Assign breaks in each fish based on time between estimates (establish which estimates may be correlated by time)
dat <- dat %>%
  group_by(TRANSMITTER) %>%
  mutate(AR_start = row_number() == 1 | is.na(dt) | dt > 1.5 * typ_dt) %>%
  ungroup()

# Keep a factor copy in the data so prediction helpers such as ggpredict do not
# fail on a logical column stored with the fitted model.
dat$AR.start <- factor(dat$AR_start, levels = c(FALSE, TRUE))

# Cyclic basis setup for direction, time of day, and time of year.
k_tod <- min(12, dplyr::n_distinct(dat$tod) - 1)
k_toy <- 40
kn2 <- list(windd = c(0, 360), tod = c(0, 24), toy = c(1, 365))

n_distinct(fish.envi$FishID)

#base model
m_base <- bam(
  space_95 ~ cum.rainfall + winds + SST + waveah +
    s(windd, bs = "cc", k = 12) +
    ti(windd, winds, bs = c("cc", "tp"), k = c(12, 10)) +
    pressure + length +
    s(tod, bs = "cc", k = k_tod) +
    s(toy, bs = "cc", k = k_toy) +
    s(TRANSMITTER, bs = "re"),
  family = Gamma(link = "log"),
  data = dat,
  method = "fREML",
  knots = kn2,
  discrete = TRUE
)

dat$resid_p_base <- residuals(m_base, type = "pearson")

summary(m_base)
summary(dat$resid_p_base)
quantile(dat$resid_p_base, probs = c(.001, .01, .05, .5, .95, .99, .999), na.rm = TRUE)
mean(abs(dat$resid_p_base) > 2, na.rm = TRUE)

head(dat)

rho_by_fish <- dat %>%
  filter(!AR_start) %>%
  arrange(TRANSMITTER, interval) %>%
  group_by(TRANSMITTER) %>%
  mutate(lag_resid = lag(resid_p_base)) %>%
  summarise(
    n   = sum(!is.na(resid_p_base) & !is.na(lag_resid)),
    rho = if (n >= 2) cor(resid_p_base, lag_resid, use = "complete.obs") else NA_real_,
    .groups = "drop"
  ) %>%
  filter(is.finite(rho), n >= 5)

summary(rho_by_fish$rho)

rho_hat <- median(rho_by_fish$rho, na.rm = TRUE)
rho_hat <- max(0, min(rho_hat, 0.99))
rho_hat

top_ids <- dat %>%
  count(TRANSMITTER, sort = TRUE) %>%
  slice_head(n = 3) %>%
  pull(TRANSMITTER)

for (id in top_ids) {
  r <- dat$resid_p_base[dat$TRANSMITTER == id]
  cat("\n--- Base-model ACF for", id, " (n =", length(r), ") ---\n")
  print(acf(r, na.action = na.pass))
}

#AR(1) model
base_m_ar1 <- bam(
  space_95 ~ cum.rainfall + winds + SST + waveah +
    s(windd, bs = "cc", k = 12) +
    ti(windd, winds, bs = c("cc", "tp"), k = c(12, 10)) +
    pressure + length +
    s(tod, bs = "cc", k = k_tod) +
    s(toy, bs = "cc", k = k_toy) +
    s(TRANSMITTER, bs = "re"),
  family = Gamma(link = "log"),
  data = dat,
  method = "fREML",
  knots = kn2,
  discrete = TRUE,
  rho = rho_hat,
  AR.start = dat$AR_start
)
summary(base_m_ar1)
summary(m_ar1)
AIC(base_m_ar1)
AIC(m_ar1)


# Residual diagnostics
residuals_BASE <- residuals(KDE_MODEL_BASE, type = "pearson")
acf(residuals_BASE, plot = TRUE, main = "ACF - href model (full)")
Box.test(residuals_BASE, lag = 20, type = "Ljung-Box")

############################################################################################
############################################################################################################
# MODEL COMPARISON:  single polygon models vs BASE models
############################################################################################################
############################################################################################################


# --- Compare full models ---
cat("\n========== FULL MODEL COMPARISON ==========\n")
cat("\nOriginal (min-H) model summary:\n")
summary(KDE_MODEL_SP)
cat("\nOriginal (min-H) AIC:", AIC(KDE_MODEL_SP), "\n")

cat("\nhref model summary:\n")
summary(KDE_MODEL_BASE)
cat("\nhref model AIC:", AIC(KDE_MODEL_BASE), "\n")

# --- Compare space use distributions ---
cat("\n========== SPACE USE DISTRIBUTION COMPARISON ==========\n")

# Load original fish.envi if needed
# fish.envi <- read.csv("KDE_MODEL_DATA.csv")

cat("Original Single Polygon space_95 summary:\n")
print(summary(fish.envi$space_95))

cat("\nhref space_95 summary:\n")
print(summary(fish.envi.BASE$space_95))

