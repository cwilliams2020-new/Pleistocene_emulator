## Does a combination of as cjrw3a and cjrw4, i.e. using 5 proxy locations (Which have had anomalies recalculated using absolutes averaged over first ~3 kyr, except Dome C), reads in and
## plots proxy data on same figure as emulated data (at that location), using various CO2 inputs

## Program to read in new proxy data (from Rachel) and interpolate to 1000 kyr resolution, read in emulated temperature, find relevant locations, and plot (anomalies only)
## Working (as of 13/10/23)

.libPaths(c("C:/Users/cw18831/OneDrive - University of Bristol/Documents/R/win-library/4.1", .libPaths()))

# Need to run this once the first time:
#install.packages("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Emulator/Packages/GP_0.1.4/GP",repos = NULL, type="source")
# Will not be able to load plotrix library, so separately (at command line), do install.packages("plotrix")
#install.packages("plotrix")

library(maps)
library(ggplot2)
library(viridis)
library(plyr)
library(plotrix)
library(gstat)
library(fields)
library(ncdf4)

require(colorspace)
require(graphics)
require(corrplot)

source('C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Emulator/2015_Bristol_5D_v001/R/col_parula.R')
source('C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Emulator/2015_Bristol_5D_v001/R/col_bwr.R')
source('C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Emulator/2015_Bristol_5D_v001/R/col_wr.R')

#################### Read in proxy data and interpolate to 1 kyr intervals ##############################

print("Reading data")

times = matrix(seq(-2579, 0, 1)) # Create times for the last 2.58 Myr, starting at -2.58
times2 = matrix(seq(-799, 0, 1)) # Create times for the last 800 kyr, starting at -800, used for differentiating between ice core CO2 and VdW CO2 in Simulation 1
proxy_anom_temp = array(0,c(2580,5)) # Create array to hold interpolated (to 1 kyr) SST anomalies for all timeslices for the last 2.58 Myr (rows) by 5 locations (columns)

# Read in SAT from Dome C, and save this in first location of array

source("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Emulator/2015_Bristol_5D_v001/Data/2018-08-01 Final report/Import_D_Jouzeletal07_800kyr_BP_cjrw.R") # Dome C + EPICA

data_interp = approx(data_D_Jouzeletal07_800kyr_BP[,2],data_D_Jouzeletal07_800kyr_BP[,3], xout=rev(times)) # Interpolate proxy data to 1 kyr resolution
data_anom_interp = array(c(data_interp[1]$x,data_interp[2]$y),c(length(rev(times)),2))
data_anom_interp = data_anom_interp[,2]

proxy_anom_temp[,1] = data_anom_interp

# Then read in other SST locations, where files contain: Site [,1], age [,2], proxy type [,3], latitude [,4], longitude [,5], temporal resolution [,6], SST [,7], SST 1 SD [,8], SST anomaly [,9]

nloc = 4

all_filenames <- c("ODP1012_UK37", "ODP1123_MAT", "ODP1239_UK37b", "ODP806_MgCa")

for (loc in 1:nloc){         # Begin filename loop
  
  print(loc)
  print(all_filenames[loc])

# Text files in directory v2 have been modified (using Excel) so that rather than the anomalies being calculated for us, here we calculate new anomalies based on averaging
# the absolute values from the first ~ 0-3 kyr
  
  filename=file.path(paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/Papers/My papers/Charlie/Work/New proxy from Rachel/Individual locations/v2/",all_filenames[loc],".txt", sep=""))
  cont_paramdat <- read.table(filename, sep="")
  print(filename)
  
  data = data.matrix(cont_paramdat)
  data[,2]=data[,2]*-1.0 # Multiply years by -1 so they are negative
  
  data_interp = approx(data[,2],data[,9], xout=rev(times)) # Interpolate proxy data anomalies to 1 kyr resolution
  data_anom_interp = array(c(data_interp[1]$x,data_interp[2]$y),c(length(rev(times)),2))
  data_anom_interp = data_anom_interp[,2]
  
  proxy_anom_temp[,loc+1] = data_anom_interp # Save data, but beginning at 2 (because Dome is already in 1)
  
  rm(list=ls()[(ls() %in% c('cont_paramdat','filename'))])

} # Close filename loop

#################### Read in emulated data and find relevant locations ##############################

### Simulation 1: using ice core CO2 for most recent 800 kyr, then VdW for the rest

print("Reading emulated data, Simulation 1")

# Open emulated SAT anomalies.  Here, initially, data are upside down.  Also, time slices are reversed i.e. time 1 = -2579 kyr

nc_file = nc_open("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output 2Ma/Data/Global/Em_output_data_temp_anomalies_Global_2.58_to_0MyrBP.nc")
longs = ncvar_get(nc_file,"longitude")
lats = ncvar_get(nc_file,"latitude")
time_emul = ncvar_get(nc_file,"time")
emul_anom_temp = ncvar_get(nc_file,"SAT")

nx = length(longs)
ny = length(lats)
nt = length(time_emul)

# Open emulated SAT variances.  Here, initially, data are upside down.  Also, time slices are reversed i.e. time 1 = -2579 kyr

nc_file = nc_open("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output 2Ma/Data/Global/Em_output_data_temp_variances_Global_2.58_to_0MyrBP.nc")
emul_var_temp = ncvar_get(nc_file,"SAT")

# Flip data to be right way up, for all timesteps

emul_anom_temp_new_sim1 = array(0,c(nx,ny,nt))
emul_var_temp_new_sim1 = array(0,c(nx,ny,nt))

n = ny

for (y in c(1:ny)){
  emul_anom_temp_new_sim1[1:nx,y,] = emul_anom_temp[(1:nx),n,]
  emul_var_temp_new_sim1[1:nx,y,] = emul_var_temp[(1:nx),n,]
  n = n-1
}

# Read locations (GB) at emulator resolution, i.e. GB corresponding to location closest to actual proxy location (manually calculated and listed in
# ~/New proxy from Rachel/New proxy locations.txt, contained in proxy_gb.txt)

nloc = 5 # Reinitialise this so that it now contains all 5 locations, including Dome C

filename=file.path("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/Papers/My papers/Charlie/Work/New proxy from Rachel/proxy_gb_v2_incDC.txt")
cont_paramdat <- read.table(filename, sep="")
data = data.matrix(cont_paramdat)

emul_loc = array(0,c(nloc,2)) # Create array to hold all GB i.e. nloc locations (rows) by 2 GB (lon, lat)

emul_loc[,1] = data[,1]
emul_loc[,2] = data[,2]

# Extract data

emul_anom_temp_loc_sim1 = array(0,c(nt,nloc)) # Create array to hold emulated SAT anomalies/variances for all timeslices for the last 2.58 Myr (rows) by nloc locations (columns)
emul_var_temp_loc_sim1 = array(0,c(nt,nloc)) 

for (loc in c(1:nloc)){ 
  
  emul_anom_temp_loc_sim1[,loc] = emul_anom_temp_new_sim1[emul_loc[loc,1],emul_loc[loc,2],] # Save data at every location for all timeslices
  emul_var_temp_loc_sim1[,loc] = emul_var_temp_new_sim1[emul_loc[loc,1],emul_loc[loc,2],]
  
}

# Extract first 800 kya (i.e. last 800 values from timeseries, because timeslices are reversed), anomalies only

emul_anom_temp_loc_800_sim1 = array(0,c(800,nloc)) # Create array to hold emulated SAT for all timeslices for the last 800 kyr (rows) by nloc locations (columns)

for (loc in c(1:nloc)){ 
  
  emul_anom_temp_loc_800_sim1[,loc] = emul_anom_temp_loc_sim1[1781:2580,loc] # Save data at every location for all timeslices
  
}


# Calculate error bars at every location (where lower = anomalies - square root of variances, upper = anomalies + square root of variances)

lower_1sd_loc_sim1 = array(0,c(nt,nloc)) # Create array to hold lower error bars for all timeslices for the last 2.58 Myr (rows) by nloc locations (columns)
upper_1sd_loc_sim1 = array(0,c(nt,nloc)) # Create array to hold upper error bars for all timeslices for the last 2.58 Myr (rows) by nloc locations (columns)

for (loc in c(1:nloc)){ 
  
  lower_1sd_loc_sim1[,loc] = emul_anom_temp_loc_sim1[,loc]-sqrt(emul_var_temp_loc_sim1[,loc])
  upper_1sd_loc_sim1[,loc] = emul_anom_temp_loc_sim1[,loc]+sqrt(emul_var_temp_loc_sim1[,loc])
  
}

### Simulation 2: VdW CO2 for entire 2.58 Myr

print("Reading emulated data, Simulation 2")

# Open emulated SAT anomalies.  Here, initially, data are upside down.  Also, time slices are reversed i.e. time 1 = -2579 kyr

nc_file = nc_open("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output 2Ma/Data/Global/Em_output_data_temp_anomalies_Global_2.58_to_0MyrBP_vdwCO2-only.nc")
emul_anom_temp = ncvar_get(nc_file,"SAT") # Don't need to read in longitudes, latitudes and times again, because these = Simulation 1

# Open emulated SAT variances.  Here, initially, data are upside down.  Also, time slices are reversed i.e. time 1 = -2579 kyr

nc_file = nc_open("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output 2Ma/Data/Global/Em_output_data_temp_variances_Global_2.58_to_0MyrBP_vdwCO2-only.nc")
emul_var_temp = ncvar_get(nc_file,"SAT")

# Flip data to be right way up, for all timesteps

emul_anom_temp_new_sim2 = array(0,c(nx,ny,nt))
emul_var_temp_new_sim2 = array(0,c(nx,ny,nt))

n = ny

for (y in c(1:ny)){
  emul_anom_temp_new_sim2[1:nx,y,] = emul_anom_temp[(1:nx),n,]
  emul_var_temp_new_sim2[1:nx,y,] = emul_var_temp[(1:nx),n,]
  n = n-1
}

# Don't need to read in locations (GB) at emulator resolution again, as these were always be the same regardless of simulation

# Extract data

emul_anom_temp_loc_sim2 = array(0,c(nt,nloc)) # Create array to hold emulated SAT anomalies/variances for all timeslices for the last 2.58 Myr (rows) by nloc locations (columns)
emul_var_temp_loc_sim2 = array(0,c(nt,nloc)) 

for (loc in c(1:nloc)){ 
  
  emul_anom_temp_loc_sim2[,loc] = emul_anom_temp_new_sim2[emul_loc[loc,1],emul_loc[loc,2],] # Save data at every location for all timeslices
  emul_var_temp_loc_sim2[,loc] = emul_var_temp_new_sim2[emul_loc[loc,1],emul_loc[loc,2],]
  
}

# Calculate error bars at every location (where lower = anomalies - square root of variances, upper = anomalies + square root of variances)

lower_1sd_loc_sim2 = array(0,c(nt,nloc)) # Create array to hold lower error bars for all timeslices for the last 2.58 Myr (rows) by nloc locations (columns)
upper_1sd_loc_sim2 = array(0,c(nt,nloc)) # Create array to hold upper error bars for all timeslices for the last 2.58 Myr (rows) by nloc locations (columns)

for (loc in c(1:nloc)){ 
  
  lower_1sd_loc_sim2[,loc] = emul_anom_temp_loc_sim2[,loc]-sqrt(emul_var_temp_loc_sim2[,loc])
  upper_1sd_loc_sim2[,loc] = emul_anom_temp_loc_sim2[,loc]+sqrt(emul_var_temp_loc_sim2[,loc])
  
}

### Simulation 3: Chalk et al. 2017 CO2 (ODP 999, -1089 to -1244 kyr)

print("Reading emulated data, Simulation 3")

# Open emulated SAT anomalies.  Here, initially, data are upside down.  Also, time slices are reversed i.e. time 1 = -1244 kyr

nc_file = nc_open("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output 2Ma/Data/Global/Em_output_data_temp_anomalies_Global_1.244_to_1.089MyrBP_c17b-only.nc")
time_emul_sim3 = ncvar_get(nc_file,"time")
emul_anom_temp = ncvar_get(nc_file,"SAT") # Don't need to read in longitudes, latitudes again, because these = Simulation 1, but do need to read times because these are different

nt_sim3 = length(time_emul_sim3)

# Open emulated SAT variances.  Here, initially, data are upside down.  Also, time slices are reversed i.e. time 1 = -1244 kyr

nc_file = nc_open("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output 2Ma/Data/Global/Em_output_data_temp_variances_Global_1.244_to_1.089MyrBP_c17b-only.nc")
emul_var_temp = ncvar_get(nc_file,"SAT")

# Flip data to be right way up, for all timesteps

emul_anom_temp_new_sim3 = array(0,c(nx,ny,nt_sim3))
emul_var_temp_new_sim3 = array(0,c(nx,ny,nt_sim3))

n = ny

for (y in c(1:ny)){
  emul_anom_temp_new_sim3[1:nx,y,] = emul_anom_temp[(1:nx),n,]
  emul_var_temp_new_sim3[1:nx,y,] = emul_var_temp[(1:nx),n,]
  n = n-1
}

# Don't need to read in locations (GB) at emulator resolution again, as these were always be the same regardless of simulation

# Extract data

emul_anom_temp_loc_sim3 = array(0,c(nt_sim3,nloc)) # Create array to hold emulated SAT anomalies/variances for all timeslices for the last 156 kyr (rows) by nloc locations (columns)
emul_var_temp_loc_sim3 = array(0,c(nt_sim3,nloc)) 

for (loc in c(1:nloc)){ 
  
  emul_anom_temp_loc_sim3[,loc] = emul_anom_temp_new_sim3[emul_loc[loc,1],emul_loc[loc,2],] # Save data at every location for all timeslices
  emul_var_temp_loc_sim3[,loc] = emul_var_temp_new_sim3[emul_loc[loc,1],emul_loc[loc,2],]
  
}

# Calculate error bars at every location (where lower = anomalies - square root of variances, upper = anomalies + square root of variances)

lower_1sd_loc_sim3 = array(0,c(nt_sim3,nloc)) # Create array to hold lower error bars for all timeslices for the last 156 kyr (rows) by nloc locations (columns)
upper_1sd_loc_sim3 = array(0,c(nt_sim3,nloc)) # Create array to hold upper error bars for all timeslices for the last 156 kyr (rows) by nloc locations (columns)

for (loc in c(1:nloc)){ 
  
  lower_1sd_loc_sim3[,loc] = emul_anom_temp_loc_sim3[,loc]-sqrt(emul_var_temp_loc_sim3[,loc])
  upper_1sd_loc_sim3[,loc] = emul_anom_temp_loc_sim3[,loc]+sqrt(emul_var_temp_loc_sim3[,loc])
  
}
lower_1sd_loc_sim2[,loc] = emul_anom_temp_loc_sim2[,loc]-sqrt(emul_var_temp_loc_sim2[,loc])
upper_1sd_loc_sim2[,loc] = emul_anom_temp_loc_sim2[,loc]+sqrt(emul_var_temp_loc_sim2[,loc])


# Need an extra step here, in order to insert above data (156 kyr) into entire 2.58 Myr timeseries, with values before and after = missing

emul_anom_temp_loc_sim3_allyears = array(0,c(nt,nloc)) # Create array to hold anomalies for all timeslices for the last 2.58 Myr (rows) by nloc locations (columns)
emul_var_temp_loc_sim3_allyears = array(0,c(nt,nloc)) # Create array to hold variances for all timeslices for the last 2.58 Myr (rows) by nloc locations (columns)
emul_lower_1sd_temp_loc_sim3_allyears = array(0,c(nt,nloc)) # Create array to hold lower error bars for all timeslices for the last 2.58 Myr (rows) by nloc locations (columns)
emul_upper_1sd_temp_loc_sim3_allyears = array(0,c(nt,nloc)) # Create array to hold upper error bars for all timeslices for the last 2.58 Myr (rows) by nloc locations (columns)

emul_anom_temp_loc_sim3_allyears[,] = NA # Make all of these missing data
emul_var_temp_loc_sim3_allyears[,] = NA
emul_lower_1sd_temp_loc_sim3_allyears[,] = NA 
emul_upper_1sd_temp_loc_sim3_allyears[,] = NA

for (loc in c(1:nloc)){ 
  
  emul_anom_temp_loc_sim3_allyears[1336:1491,loc] = emul_anom_temp_loc_sim3[,loc] # At years -1244 to -1089 (positions 1336 to 1491, given that entire timeseries starts at -2579), insert data
  emul_var_temp_loc_sim3_allyears[1336:1491,loc] = emul_var_temp_loc_sim3[,loc] 
  emul_lower_1sd_temp_loc_sim3_allyears[1336:1491,loc] = lower_1sd_loc_sim3[,loc] 
  emul_upper_1sd_temp_loc_sim3_allyears[1336:1491,loc] = upper_1sd_loc_sim3[,loc] 
  
}

### Simulation 4: Dyez et al. 2018 CO2 (ODP 668, -1384 to -1535 kyr)

print("Reading emulated data, Simulation 4")

# Open emulated SAT anomalies.  Here, initially, data are upside down.  Also, time slices are reversed i.e. time 1 = -1535 kyr

nc_file = nc_open("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output 2Ma/Data/Global/Em_output_data_temp_anomalies_Global_1.535_to_1.384MyrBP_d18-only.nc")
time_emul_sim4 = ncvar_get(nc_file,"time")
emul_anom_temp = ncvar_get(nc_file,"SAT") # Don't need to read in longitudes, latitudes again, because these = Simulation 1, but do need to read times because these are different

nt_sim4 = length(time_emul_sim4)

# Open emulated SAT variances.  Here, initially, data are upside down.  Also, time slices are reversed i.e. time 1 = -1535 kyr

nc_file = nc_open("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output 2Ma/Data/Global/Em_output_data_temp_variances_Global_1.535_to_1.384MyrBP_d18-only.nc")
emul_var_temp = ncvar_get(nc_file,"SAT")

# Flip data to be right way up, for all timesteps

emul_anom_temp_new_sim4 = array(0,c(nx,ny,nt_sim4))
emul_var_temp_new_sim4 = array(0,c(nx,ny,nt_sim4))

n = ny

for (y in c(1:ny)){
  emul_anom_temp_new_sim4[1:nx,y,] = emul_anom_temp[(1:nx),n,]
  emul_var_temp_new_sim4[1:nx,y,] = emul_var_temp[(1:nx),n,]
  n = n-1
}

# Don't need to read in locations (GB) at emulator resolution again, as these were always be the same regardless of simulation

# Extract data

emul_anom_temp_loc_sim4 = array(0,c(nt_sim4,nloc)) # Create array to hold emulated SAT anomalies/variances for all timeslices for the last 152 kyr (rows) by nloc locations (columns)
emul_var_temp_loc_sim4 = array(0,c(nt_sim4,nloc)) 

for (loc in c(1:nloc)){ 
  
  emul_anom_temp_loc_sim4[,loc] = emul_anom_temp_new_sim4[emul_loc[loc,1],emul_loc[loc,2],] # Save data at every location for all timeslices
  emul_var_temp_loc_sim4[,loc] = emul_var_temp_new_sim4[emul_loc[loc,1],emul_loc[loc,2],]
  
}

# Calculate error bars at every location (where lower = anomalies - square root of variances, upper = anomalies + square root of variances)

lower_1sd_loc_sim4 = array(0,c(nt_sim4,nloc)) # Create array to hold lower error bars for all timeslices for the last 152 kyr (rows) by nloc locations (columns)
upper_1sd_loc_sim4 = array(0,c(nt_sim4,nloc)) # Create array to hold upper error bars for all timeslices for the last 152 kyr (rows) by nloc locations (columns)

for (loc in c(1:nloc)){ 
  
  lower_1sd_loc_sim4[,loc] = emul_anom_temp_loc_sim4[,loc]-sqrt(emul_var_temp_loc_sim4[,loc])
  upper_1sd_loc_sim4[,loc] = emul_anom_temp_loc_sim4[,loc]+sqrt(emul_var_temp_loc_sim4[,loc])
  
}


# Need an extra step here, in order to insert above data (152 kyr) into entire 2.58 Myr timeseries, with values before and after = missing

emul_anom_temp_loc_sim4_allyears = array(0,c(nt,nloc)) # Create array to hold anomalies for all timeslices for the last 2.58 Myr (rows) by nloc locations (columns)
emul_var_temp_loc_sim4_allyears = array(0,c(nt,nloc)) # Create array to hold variances for all timeslices for the last 2.58 Myr (rows) by nloc locations (columns)
emul_lower_1sd_temp_loc_sim4_allyears = array(0,c(nt,nloc)) # Create array to hold lower error bars for all timeslices for the last 2.58 Myr (rows) by nloc locations (columns)
emul_upper_1sd_temp_loc_sim4_allyears = array(0,c(nt,nloc)) # Create array to hold upper error bars for all timeslices for the last 2.58 Myr (rows) by nloc locations (columns)

emul_anom_temp_loc_sim4_allyears[,] = NA # Make all of these missing data
emul_var_temp_loc_sim4_allyears[,] = NA
emul_lower_1sd_temp_loc_sim4_allyears[,] = NA 
emul_upper_1sd_temp_loc_sim4_allyears[,] = NA

for (loc in c(1:nloc)){ 
  
  emul_anom_temp_loc_sim4_allyears[1045:1196,loc] = emul_anom_temp_loc_sim4[,loc] # At years -1535 to -1384 (positions 1045 to 1196, given that entire timeseries starts at -2579), insert data
  emul_var_temp_loc_sim4_allyears[1045:1196,loc] = emul_var_temp_loc_sim4[,loc] 
  emul_lower_1sd_temp_loc_sim4_allyears[1045:1196,loc] = lower_1sd_loc_sim4[,loc] 
  emul_upper_1sd_temp_loc_sim4_allyears[1045:1196,loc] = upper_1sd_loc_sim4[,loc] 
  
}

### Simulation 5: Martínez-Botí et al. 2015 CO2 (ODP 999, -2334 to -2580 kyr)

print("Reading emulated data, Simulation 5")

# Open emulated SAT anomalies.  Here, initially, data are upside down.  Also, time slices are reversed i.e. time 1 = -2580 kyr

nc_file = nc_open("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output 2Ma/Data/Global/Em_output_data_temp_anomalies_Global_2.58_to_2.334MyrBP_mb15-only.nc")
time_emul_sim5 = ncvar_get(nc_file,"time")
emul_anom_temp = ncvar_get(nc_file,"SAT") # Don't need to read in longitudes, latitudes again, because these = Simulation 1, but do need to read times because these are different

nt_sim5 = length(time_emul_sim5)

# Open emulated SAT variances.  Here, initially, data are upside down.  Also, time slices are reversed i.e. time 1 = -2580 kyr

nc_file = nc_open("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output 2Ma/Data/Global/Em_output_data_temp_variances_Global_2.58_to_2.334MyrBP_mb15-only.nc")
emul_var_temp = ncvar_get(nc_file,"SAT")

# Flip data to be right way up, for all timesteps

emul_anom_temp_new_sim5 = array(0,c(nx,ny,nt_sim5))
emul_var_temp_new_sim5 = array(0,c(nx,ny,nt_sim5))

n = ny

for (y in c(1:ny)){
  emul_anom_temp_new_sim5[1:nx,y,] = emul_anom_temp[(1:nx),n,]
  emul_var_temp_new_sim5[1:nx,y,] = emul_var_temp[(1:nx),n,]
  n = n-1
}

# Don't need to read in locations (GB) at emulator resolution again, as these were always be the same regardless of simulation

# Extract data

emul_anom_temp_loc_sim5 = array(0,c(nt_sim5,nloc)) # Create array to hold emulated SAT anomalies/variances for all timeslices for the last 247 kyr (rows) by nloc locations (columns)
emul_var_temp_loc_sim5 = array(0,c(nt_sim5,nloc)) 

for (loc in c(1:nloc)){ 
  
  emul_anom_temp_loc_sim5[,loc] = emul_anom_temp_new_sim5[emul_loc[loc,1],emul_loc[loc,2],] # Save data at every location for all timeslices
  emul_var_temp_loc_sim5[,loc] = emul_var_temp_new_sim5[emul_loc[loc,1],emul_loc[loc,2],]
  
}

# Calculate error bars at every location (where lower = anomalies - square root of variances, upper = anomalies + square root of variances)

lower_1sd_loc_sim5 = array(0,c(nt_sim5,nloc)) # Create array to hold lower error bars for all timeslices for the last 247 kyr (rows) by nloc locations (columns)
upper_1sd_loc_sim5 = array(0,c(nt_sim5,nloc)) # Create array to hold upper error bars for all timeslices for the last 247 kyr (rows) by nloc locations (columns)

for (loc in c(1:nloc)){ 
  
  lower_1sd_loc_sim5[,loc] = emul_anom_temp_loc_sim5[,loc]-sqrt(emul_var_temp_loc_sim5[,loc])
  upper_1sd_loc_sim5[,loc] = emul_anom_temp_loc_sim5[,loc]+sqrt(emul_var_temp_loc_sim5[,loc])
  
}


# Need an extra step here, in order to insert above data (247 kyr) into entire 2.58 Myr timeseries, with values before and after = missing

emul_anom_temp_loc_sim5_allyears = array(0,c(nt,nloc)) # Create array to hold anomalies for all timeslices for the last 2.58 Myr (rows) by nloc locations (columns)
emul_var_temp_loc_sim5_allyears = array(0,c(nt,nloc)) # Create array to hold variances for all timeslices for the last 2.58 Myr (rows) by nloc locations (columns)
emul_lower_1sd_temp_loc_sim5_allyears = array(0,c(nt,nloc)) # Create array to hold lower error bars for all timeslices for the last 2.58 Myr (rows) by nloc locations (columns)
emul_upper_1sd_temp_loc_sim5_allyears = array(0,c(nt,nloc)) # Create array to hold upper error bars for all timeslices for the last 2.58 Myr (rows) by nloc locations (columns)

emul_anom_temp_loc_sim5_allyears[,] = NA # Make all of these missing data
emul_var_temp_loc_sim5_allyears[,] = NA
emul_lower_1sd_temp_loc_sim5_allyears[,] = NA 
emul_upper_1sd_temp_loc_sim5_allyears[,] = NA

for (loc in c(1:nloc)){ 
  
  emul_anom_temp_loc_sim5_allyears[1:247,loc] = emul_anom_temp_loc_sim5[,loc] # At years -2580  to -2334 (positions 1 to 247, given that entire timeseries starts at -2579), insert data
  emul_var_temp_loc_sim5_allyears[1:247,loc] = emul_var_temp_loc_sim5[,loc] 
  emul_lower_1sd_temp_loc_sim5_allyears[1:247,loc] = lower_1sd_loc_sim5[,loc] 
  emul_upper_1sd_temp_loc_sim5_allyears[1:247,loc] = upper_1sd_loc_sim5[,loc] 
  
}

#################### Visualise ##############################

print("Creating plots")

# Setup constants for all figures

xlimits = c(0, 2580)
ylimits = c(-12, 8)

xticks = seq(0, 2580, by = 250)
yticks=seq(-12, 8, by=1)

xlabels = c("0", "", "500", "", "1000", "", "1500", "", "2000", "", "2500")
ylabels = c("-12", "", "-10", "", "-8", "", "-6", "", "-4", "", "-2", "", "0", "", "2", "", "4", "", "6", "", "8")

fs = 1 # Size of font
fs2 = 0.5 # Size of font
fs3 = 0.75 # Size of font
fs4 = 1.75 # Size of font
lns = 1.5 # Width of lines
lns2 = 5 # Width of lines
pts = 0.75 # Size of points

lb=0.01 # Left border
rb=0.985 # Right border
bb=0.04 # Bottom border
ht=(1-bb)/1 # Height of panel

opacity_shading = 0.5

col_proxy = "black"
col_emul_sim1 = "blue"
col_emul_sim1_800 = "red"
col_emul_sim2 = "blue"
col_emul_sim3 = "green"
col_emul_sim4 = "purple"
col_emul_sim5 = "orange"

col_shade_grey = c(col2rgb("darkgrey")/255, opacity_shading)

all_filenames <- c("DomeC", "ODP1012_UK37", "ODP1123_MAT", "ODP1239_UK37b", "ODP806_MgCa") # Reinitialise this so that it now contains all 5 locations, including Dome C

# Plot, for every location individually, with first 800 kya shown in a different colour for Simulation 1

for (loc in 1:nloc){         # Begin filename loop
  
png(file=paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output 2Ma/Plots/SST_anom_",all_filenames[loc],"_v2_allCO2s.png", sep=""),width=3000,height=850,res=300)
par(fig=c(lb,rb,(bb),(bb+ht)), mar=c(2,4.5,0.5,3), pty="m", mgp=c(2,0.5,0), las=1, lwd=lns)
plot(-(times), emul_anom_temp_loc_sim1[,loc], type="l", cex=lns, col=col_emul_sim1, xlab="", ylab="", xlim=xlimits, ylim=ylimits, xaxt="n", yaxt="n", xaxs="i", yaxs="i", axes=FALSE)

lines(xlimits,c(0,0), lty=3, lwd=lns, col="grey49")

# For now, as might not use these anyway in paper, leave out uncertainty shading, because it looks weird for simulation 3-5

#polygon(c(-(times), rev(-(times))), c(lower_1sd_loc_sim1[,loc],rev(upper_1sd_loc_sim1[,loc])), col = rgb(col_shade_grey[1],col_shade_grey[2],col_shade_grey[3],col_shade_grey[4]), border = NA)
lines(-(times), emul_anom_temp_loc_sim1[,loc], lwd=lns, col=col_emul_sim1)
lines(-(times2), emul_anom_temp_loc_800_sim1[,loc], lwd=lns, col=col_emul_sim1_800)

#polygon(c(-(times), rev(-(times))), c(lower_1sd_loc_sim2[,loc],rev(upper_1sd_loc_sim2[,loc])), col = rgb(col_shade_grey[1],col_shade_grey[2],col_shade_grey[3],col_shade_grey[4]), border = NA)
lines(-(times), emul_anom_temp_loc_sim2[,loc], lwd=lns, col=col_emul_sim2)

#polygon(c(-(times), rev(-(times))), c(emul_lower_1sd_temp_loc_sim3_allyears[,loc],rev(emul_upper_1sd_temp_loc_sim3_allyears[,loc])), col = rgb(col_shade_grey[1],col_shade_grey[2],col_shade_grey[3],col_shade_grey[4]), border = NA)
lines(-(times), emul_anom_temp_loc_sim3_allyears[,loc], lwd=lns, col=col_emul_sim3)

#polygon(c(-(times), rev(-(times))), c(emul_lower_1sd_temp_loc_sim4_allyears[,loc],rev(emul_upper_1sd_temp_loc_sim4_allyears[,loc])), col = rgb(col_shade_grey[1],col_shade_grey[2],col_shade_grey[3],col_shade_grey[4]), border = NA)
lines(-(times), emul_anom_temp_loc_sim4_allyears[,loc], lwd=lns, col=col_emul_sim4)

#polygon(c(-(times), rev(-(times))), c(emul_lower_1sd_temp_loc_sim5_allyears[,loc],rev(emul_upper_1sd_temp_loc_sim5_allyears[,loc])), col = rgb(col_shade_grey[1],col_shade_grey[2],col_shade_grey[3],col_shade_grey[4]), border = NA)
lines(-(times), emul_anom_temp_loc_sim5_allyears[,loc], lwd=lns, col=col_emul_sim5)

lines(-(rev(times)),proxy_anom_temp[,loc], lty=2, lwd=lns, col=col_proxy)

axis(1, at = xticks, labels=xlabels, tck=0.01, lwd=lns, cex.axis=fs)
axis(2, at = yticks, labels=ylabels, tck=0.01, lwd=lns, cex.axis=fs)
par(las=0, xpd=TRUE,lwd=lns)
mtext("Time BP (kyr)", side=1, line=1.5, font=1, cex=fs)
mtext("Temperature anomaly", side=2, line=3.5, font=1, cex=fs)
mtext("("~ degree*C*")", side=2, line=2.25, font=1, cex=fs)

if (loc == 1) {
  
legend((xlimits[2]-900), (((ylimits[2]-ylimits[1])*1.05)+ylimits[1]), c("Proxy record"), pch=NA, lty=c(2), lwd=lns, cex=fs3, pt.cex=pts, adj = 0.05, col=c(col_proxy), ncol=1, bty="n")
legend((xlimits[2]-900), (((ylimits[2]-ylimits[1])*0.98)+ylimits[1]), c("Ice core CO2 (B15)"), pch=NA, lty=c(1), lwd=lns, cex=fs3, pt.cex=pts, adj = 0.05, col=c(col_emul_sim1_800), ncol=1, bty="n")
legend((xlimits[2]-900), (((ylimits[2]-ylimits[1])*0.91)+ylimits[1]), c("Modelled CO2 (vdW11)"), pch=NA, lty=c(1), lwd=lns, cex=fs3, pt.cex=pts, adj = 0.05, col=c(col_emul_sim2), ncol=1, bty="n")
legend((xlimits[2]-900), (((ylimits[2]-ylimits[1])*0.84)+ylimits[1]), c("ODP 999 (C17)"), pch=NA, lty=c(1), lwd=lns, cex=fs3, pt.cex=pts, adj = 0.05, col=c(col_emul_sim3), ncol=1, bty="n")
legend((xlimits[2]-900), (((ylimits[2]-ylimits[1])*0.77)+ylimits[1]), c("ODP 668 (D18)"), pch=NA, lty=c(1), lwd=lns, cex=fs3, pt.cex=pts, adj = 0.05, col=c(col_emul_sim4), ncol=1, bty="n")
legend((xlimits[2]-900), (((ylimits[2]-ylimits[1])*0.7)+ylimits[1]), c("ODP 999 (MB15)"), pch=NA, lty=c(1), lwd=lns, cex=fs3, pt.cex=pts, adj = 0.05, col=c(col_emul_sim5), ncol=3, bty="n")

}

par(las=1)

dev.off()

print(loc)

}

print("Finished")

