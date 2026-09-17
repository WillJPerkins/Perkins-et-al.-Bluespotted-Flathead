# GENERAL INFORMATION

## Date of data collection

16 September 2014 to 02 June 2016

## Geographic location(s) of data collection

Hare Bay Sanctuary Zone, Jervis Bay, NSW 2540, Australia 
LAT: 35°00'35.5"S
LON: 150°45'25.4"E



# DATA FILES AND VARIABLES

## 1. BSF_LENGHTS.csv

File containing length data for tagged individuals

 - ID: ID of individual
 - DETECTEDID: ID of tag unit
 - length: total length from snout to tail (cm)

##2. BSF_POSITIONS.csv

File containing position data for tagged individuals including calculated movement parameters (e.g. SL, TA)

 - DETECTEDID: ID of tag unit
 - TRANSMITTER: ID of the individual
 - date.time: Date and time of position
 - X: X-coordinate of position (projected)
 - Y: Y-coordinate of position (projected)
 - LAT: Latitude of detection
 - LON: Longitude of detection
 - HPE: Horizontal Position Error (m)
 - DRX: Receiver IDs that detected ping
 - URX: Unique Receiver IDs that detected ping
 - timestamp: backup timestamp column
 - jday: days after Jan-01
 - UTM_Latitude: Latitude in UTM coordinates
 - UTM_Longitude: Longitude in UTM coordinates
 - exact_unix: Numeric format of date.time
 - length: Total length from snout to tail (cm) of individual
 - interval: 3-hour time interval containing position record
 - interval_unix: Numeric format of interval
 - num.ID: Numeric format of TRANSMITTER
 - firstRec: Indicator if this is the first detection of the individual
 - SL: Step length between consecutive positions (m)
 - dt: Time difference between consecutive positions (seconds)
 - ta: Turning angle between position and previous positions (degrees)
 - cons.ta: Turning angle(degrees) between position and previous positions only if positions are continuous (i.e. no time gap) 
 
##3. BSF_ENVIRONMENTAL.csv

File containing environmental data matched to 3-hour time intervals for comparison with position data for tagged individuals

 - interval: 3-hour time interval containing position record
 - SST: Sea Surface Temperature (°C)
 - interval_unix.x: Numeric format of interval 
 - waveah: wave height (m)
 - cum.rainfall: Cumulative rainfall since 9 am (mm)
 - winds: Wind speed (km/h)
 - windd: Wind direction (degrees)
 - pressure: Atmospheric pressure (hPa)
 - date: Date format of interval
 - rainfall: Rainfall during interval (mm)
 - interval_unix.y: Numeric format of interval (backup)
 - toy: Time of year (days since Jan-01)
 - tod: Time of day (hour of day for the start of the 3-hour interval)
 


#CODE SCRIPTS AND WORKFLOW

##1. BSF_Random_Walk

Code to produce trajectories for tagged individuals and model random walk trajectories for comparison. Includes analysis of mean square displacement and Kuiper's test.

##2. BSF_Speed

Code to evaluate relationships between environmental variables and mvoement velocity for tagged individuals. Includes modelling code and model selection components.

##3. BSF_Space_Use

Code to evaluate relationships between environmental variables and space use of tagged individuals. Includes modelling code and model selection components.


#SOFTWARE VERSIONS

## R version 4.5.1

**loaded packages:**

adehabitatHR: 0.4.22
circular: 0.5.2
corrplot: 0.95
dplyr: 1.1.4
geosphere: 1.5.20
grid: 4.5.1
gridExtra: 2.3
ggplot2: 4.0.0
Mgcv: 1.9.3
MuMIn: 1.48.11
progress: 1.2.3
qpcR: 1.4.2
tidyverse: 2.0.0
usdm: 2.1.7
sp: 2.2.0
