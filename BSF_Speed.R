# Set working directory
setwd(dirname(rstudioapi::getSourceEditorContext()$path))
getwd()
Sys.setenv(TZ = "Australia/Sydney") # Set the session time zone to be correct for the field site

# Load necessary packages
# Create a vector of necessary packages
libraries <- c("tidyverse",
               "corrplot", 
               "usdm",       
               "mgcv",    
               "MuMIn",    
               "qpcR",
               "DHARMa",
               "mgcViz") 

# Load all libraries
lapply(libraries, library, character.only = TRUE)

pacman::p_load(lubridate, geosphere,
               pacman, broom, corrplot, dplyr, forecast, ggplot2, ggeffects,pe,
               grid, gridExtra, gtsummary, kableExtra, lubridate,
               mgcv, MuMIn, patchwork, tidyr, tidyverse, usdm, see, performance, MuMIn, qpcR
)

rm(libraries)

#load the base fish position dataframe
fish.pos <- read.csv("BSF_POSITIONS.csv")

#########################################################################################################################
# Data cleaning and processing
###############################################################################################################################

# Remove unnecessary columns
fish.pos <- fish.pos[, !names(fish.pos) %in% c("ACCEL", "DEPTH","TEMP","DATETIME","DRX","URX","timestamp","date",'time',"D","X","Y","n","HPEm")]

# Ensure the time columns are in the correct format
fish.pos$date.time = as_datetime(fish.pos$exact_unix, tz = "Australia/Sydney")
fish.pos$interval  = as_datetime(fish.pos$interval_unix, tz = "Australia/Sydney")

fish.pos <- fish.pos %>% 
  mutate(date.time = as.POSIXct(date.time, format = "%m/%d/%Y %H:%M", tz = "Australia/Sydney")) %>%
  arrange(TRANSMITTER, date.time) %>%
  group_by(TRANSMITTER) %>%
  mutate(
    SL = distHaversine(
      matrix(c(lag(LON), lag(LAT)), ncol = 2),
      matrix(c(LON, LAT), ncol = 2)),
    dt = as.numeric(difftime(date.time, lag(date.time), units = "secs"))) %>%
  ungroup()

fish.pos <- fish.pos %>%
  group_by(TRANSMITTER) %>%
  mutate(
    mps = SL / dt,
    speed = mps*3.6
  ) %>%
  ungroup()


#########################################################################################################################
# Defining speed values
###############################################################################################################################

# calculate speed only for consecutive positions with HPE < 10
fish.pos <- fish.pos %>%
  group_by(TRANSMITTER) %>% 
  filter(HPE < 10) %>% 
  filter(dt >= 110 & dt <= 250) %>% 
  mutate(
    cons.mps = SL / dt,
    cons.speed = mps*3.6
  ) %>% 
  ungroup()%>%
  filter(
    date.time >= ymd_hms("2014-09-16 00:00:00", tz = "Australia/Sydney"),
    date.time <= ymd_hms("2016-01-01 00:00:00", tz = "Australia/Sydney"),
    !is.na(cons.speed))

# Check number of fish with data
n_distinct(fish.pos$TRANSMITTER) 

#########################################################################################################################
# Introducing the Environmental Data
###############################################################################################################################

# Load the environmental data
Envi <- read.csv("BSF_ENVIRONMENTAL.csv")

Envi$interval  = as_datetime(Envi$interval_unix, tz = "Australia/Sydney")

Envi$interval_unix.x <-NULL # Remove the double up unix column

# Merge the fish positions and environmental data by the interval column
fish.envi <- merge(fish.pos, Envi, by = 'interval')

# Make TagID a factor for modelling
fish.envi$TRANSMITTER <- as.factor(fish.envi$TRANSMITTER)
fish.envi$interval_unix.y <-NULL # Remove duplicate unix column

# clean up
rm(Envi, fish.pos)

#########################################################################################################################
#Testing VIF and Pearsons before modelling
###############################################################################################################################

#check VIF correlations
vif_results <- vifcor(fish.envi[, c("rainfall","SST", "pressure","winds","windd","waveah",
                                    "tod","toy")], th = 0.9)
print(vif_results)

# Create lists of the variable names and display names
variables <- c("rainfall","SST", "pressure","winds", "windd", "waveah", "tod","toy")
custom_labels <- c("Rainfall (mm)",
                   "Sea surface temp (°C)",
                   "Atmospheric pressure (hPa)",
                   "Wind speed (km/h)",
                   "Wind direction (°)",
                   "Wave height (m)",
                   "Time of day",
                   "Time of year")

# Compute the Pearson correlation matrix
cor_matrix <- cor(fish.envi[, variables],
                  use = "pairwise.complete.obs")

# Assign custom labels to the correlation matrix
rownames(cor_matrix) <- custom_labels
colnames(cor_matrix) <- custom_labels

# Plot the correlation matrix
corrplot(cor_matrix,
         method = "color",
         addCoef.col = "black",
         tl.cex = 0.8)

# Clean up
rm(vif_results,cor_matrix, custom_labels, variables)

#########################################################################################################################
# Final speed GAM workflow
#########################################################################################################################
# Order by true detection time and define independent AR sections using the
# observed inter-detection gap. With the current filtered data, typ_dt is
# expected to be close to 180 seconds.
dat <- fish.envi %>%
  filter(cons.speed > 0) %>%           # Gamma requires >0
  arrange(TRANSMITTER, date.time)

typ_dt <- median(dat$dt, na.rm = TRUE)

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

#########################################################################################################################
# Base Gamma GAM used to estimate residual autocorrelation
#########################################################################################################################
m_base <- bam(
  cons.speed ~ cum.rainfall + winds + SST + waveah +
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

# The date.time-ordered model showed modest but non-negligible within-fish
# lag-1 residual autocorrelation, so rho_hat is estimated and carried into the
# AR(1) bam refits below.
rho_by_fish <- dat %>%
  filter(!AR_start) %>%
  group_by(TRANSMITTER) %>%
  summarise(
    n = sum(!is.na(resid_p_base) & !is.na(lag(resid_p_base))),
    rho = cor(resid_p_base, lag(resid_p_base), use = "complete.obs"),
    .groups = "drop"
  ) %>%
  filter(is.finite(rho), n >= 5)

summary(rho_by_fish$rho)

rho_hat <- median(rho_by_fish$rho, na.rm = TRUE)
rho_hat <- max(0, min(rho_hat, 0.99))
rho_hat

#########################################################################################################################
# Within-fish residual autocorrelation check for the base model
#########################################################################################################################
top_ids <- dat %>%
  count(TRANSMITTER, sort = TRUE) %>%
  slice_head(n = 3) %>%
  pull(TRANSMITTER)

for (id in top_ids) {
  r <- dat$resid_p_base[dat$TRANSMITTER == id]
  cat("\n--- Base-model ACF for", id, " (n =", length(r), ") ---\n")
  print(acf(r, na.action = na.pass))
}

#########################################################################################################################
# AR(1) candidate models
#########################################################################################################################
# Adding AR(1) improved model fit strongly relative to the non-AR model, while
# leaving the residual tail shape broadly similar. This indicates that the AR
# term is mainly improving the handling of serial dependence.
m_ar1 <- bam(
  cons.speed ~ cum.rainfall + winds + SST + waveah +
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

# The standalone smooth for wind direction was consistently penalized to
# essentially zero edf, so the preferred model drops s(windd) but retains the
# wind speed by wind direction interaction.
m_ar1_nowindd <- bam(
  cons.speed ~ cum.rainfall + winds + SST + waveah +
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

# Removing both wind-direction terms worsened AIC substantially, so the final
# model keeps ti(winds, windd) even though s(windd) is omitted.
m_ar1_nowing <- bam(
  cons.speed ~ cum.rainfall + winds + SST + waveah +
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

AIC(m_base, m_ar1, m_ar1_nowindd, m_ar1_nowing)


#########################################################################################################################
# Final model diagnostics
#########################################################################################################################
m_final <- m_ar1_nowindd
dat$resid_p_final <- residuals(m_final, type = "pearson")

summary(m_final)
summary(dat$resid_p_final)
quantile(dat$resid_p_final, probs = c(.001, .01, .05, .5, .95, .99, .999), na.rm = TRUE)
mean(abs(dat$resid_p_final) > 2, na.rm = TRUE)

gam.check(m_final)
concurvity(m_final, full = TRUE)

#########################################################################################################################
# Post-AR residual autocorrelation checks
#########################################################################################################################
# For non-Gaussian bam models with discrete = TRUE, the AR structure is applied
# to the working residuals. Pearson-residual ACFs may therefore remain positive
# even when the AR(1) term improves fit and inference.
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
  summarise(
    n = sum(!is.na(resid_p_final) & !is.na(lag(resid_p_final))),
    rho = cor(resid_p_final, lag(resid_p_final), use = "complete.obs"),
    .groups = "drop"
  ) %>%
  filter(is.finite(rho), n >= 5)

summary(rho_final_by_fish$rho)
