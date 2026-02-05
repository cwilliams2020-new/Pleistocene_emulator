## Begins the same as cjrw5b i.e. reads in proxy data at 5 proxy locations (Which have had anomalies recalculated using absolutes averaged over first ~3 kyr, except Dome C), and extracts
## emulated temperature data (using various idealised CO2 inputs) at each location.  Also reads into an array values for constant CO2s i.e. (PPM = 70.1, 140.2, 280.4, 560.8, 1121.6,
## and 2243.2).  Then interpolates, at every year, in order to get the CO2 value corresponding to the temperature value for the proxy data.

## Interpolation method: want to find CO2 (y) corresponding to each temperature (x).  So at each site (individually), find proxy temperature (this = x).  Then find corresponding 
## (i.e. same year) temperature above and below this from idealised runs (these = x1 and x2).  Then find corresponding CO2 (from idealised runs) to these temperatures (these = y1 
## and y2).  Then: y = y1 + ((x - x1)/(x2 - x1) * (y2 - y1))
## Repeat for every time slice.  Do all of the above for each location individually, as proxy data = different lengths (and therefore so will optimised CO2 be)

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

#################### Read in constant CO2 values ##############################

# First way is using actual CO2 values.  But this is not quite right.  Instead, need to interpolate CO2 in log space, rather than actual CO2, then invert back (after interpolation) 
# to actual CO2. So rather than actual values (e.g. 1x = 280, 2x = 560, etc), do equation in log space i.e. 0.125x = 2^-3 = 0.125, 0.25x = 2^-2 = 0.25, 0.5x = 2^-1 = 0.5,
# 1x = 2^0 = 1, 2x = 2^1 = 2, 4x = 2^2 = 4, 8x = 2^3 = 8. So rather than actual values, our constant CO2s become -3, -2, -1, 0, 1, 2, 3 (i.e. these are what we use for y1 and y2).

const_co2 <- c(35.05, 70.1, 140.2, 280.4, 560.8, 1121.6, 2243.2) # Don't need to read in full timeseries of constant CO2, because they are constant in time
const_co2_log <- c(-3, -2, -1, 0, 1, 2, 3) 

#################### Read in proxy data and interpolate to 1 kyr intervals ##############################

print("Reading data")

times = matrix(seq(-2579, 0, 1)) # Create times for the last 2.58 Myr, starting at -2.58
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

### Does this slightly differently to cjrw5a*, by rather than reading in individual simulations, does everything in a loop so ends up with an array of 2580 times by 4 locations by 6 simulations

nloc = 5 # Reinitialise this so that it now contains all 5 locations, including Dome C
nt = 2580 # Number of years
nsim = 7 # Number of simulations

emul_anom_temp_loc_sim = array(0,c(nt,nloc,nsim)) # Create array to hold emulated SAT anomalies/variances for all timeslices for the last 2.58 Myr by nloc locations by nsim simulations

co2_forcings <- c("constCO2_0125xPI", "constCO2_025xPI", "constCO2_05xPI", "constCO2_1xPI", "constCO2_2xPI", "constCO2_4xPI", "constCO2_8xPI") # PPM = 35.05, 70.1, 140.2, 280.4, 560.8, 1121.6, 2243.2

for (sim in 1:nsim){         # Begin simulation loop
  
  print(sim)
  print(co2_forcings[sim])
  
# Open emulated SAT anomalies.  Here, initially, data are upside down.  Also, time slices are reversed i.e. time 1 = -2579 kyr

nc_file = nc_open(paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output 2Ma/Data/Global/Em_output_data_temp_anomalies_Global_2.58_to_0MyrBP_",co2_forcings[sim],".nc", sep=""))
longs = ncvar_get(nc_file,"longitude")
lats = ncvar_get(nc_file,"latitude")
time_emul = ncvar_get(nc_file,"time")
emul_anom_temp = ncvar_get(nc_file,"SAT")

nx = length(longs)
ny = length(lats)

# Flip data to be right way up, for all timesteps

emul_anom_temp_new = array(0,c(nx,ny,nt))

n = ny

for (y in c(1:ny)){
  emul_anom_temp_new[1:nx,y,] = emul_anom_temp[(1:nx),n,]
  n = n-1
}

# Read locations (GB) at emulator resolution, i.e. GB corresponding to location closest to actual proxy location (manually calculated and listed in
# ~/New proxy from Rachel/New proxy locations.txt, contained in proxy_gb.txt)

filename=file.path("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/Papers/My papers/Charlie/Work/New proxy from Rachel/proxy_gb_v2_incDC.txt")
cont_paramdat <- read.table(filename, sep="")
data = data.matrix(cont_paramdat)

emul_loc = array(0,c(nloc,2)) # Create array to hold all GB i.e. nloc locations (rows) by 2 GB (lon, lat)

emul_loc[,1] = data[,1]
emul_loc[,2] = data[,2]

# Extract data

for (loc in c(1:nloc)){ 
  
  emul_anom_temp_loc_sim[,loc,sim] = emul_anom_temp_new[emul_loc[loc,1],emul_loc[loc,2],] # Save data at every location for all timeslices

} # Close location loop

} # Close simulation loop

#################### Interpolation ##############################

opt_co2_allyears_allloc = array(0,c(nt,nloc)) # Create array to hold new optimised CO2 for 2580 years by 5 locations

for (loc in c(1:nloc)){ # Begin location loop, so that all of the below is done for each location

print(loc)
  
# Extract each location (easier than doing this at every line in the below)
  
proxy_anom_temp_loc = proxy_anom_temp[,loc] # Becomes 2580 years by 1 location
emul_anom_temp_sim_loc = emul_anom_temp_loc_sim[,loc,] # Becomes 2580 years by 1 location by 7 simulations
  
# Only want to conduct interpolation on valid data (i.e. ignoring missing values), which will be different for every location

tmp <- is.na(proxy_anom_temp_loc) # Identifies missing data, where TRUE = missing and FALSE = valid
valid = which (tmp == 0) # Returns indices of FALSEs (i.e. valid data).  If this = 1, returns indices of TRUEs (i.e. missing data)

proxy_anom_temp_loc_valid = proxy_anom_temp_loc[valid] # Select valid values and store in new array (799 values in this example)
length(proxy_anom_temp_loc_valid)
       
# Identify same years from emulated data

emul_anom_temp_sim_loc_valid = array(0,c(length(proxy_anom_temp_loc_valid),nsim)) # Create array to hold emulated data corresponding to valid proxy data (i.e. this number of years by 6 locations)

for (sim in 1:nsim){
  
  emul_anom_temp_sim_loc[,sim] = rev(emul_anom_temp_sim_loc[,sim]) # Reverse emulated data so that year 0 at the beginning, for each simulation
  emul_anom_temp_sim_loc_valid[,sim] = emul_anom_temp_sim_loc[valid,sim] # Extract values corresponding to valid proxy data, for each simulation

}

# So now have valid proxy data only (n years by 1 location), and corresponding valid emulated data (n years by 1 location by 6 simulations)

# Extract x, x1, x2, y1 and y2, where proxy temp = x, emul temp above and below this = x1 and x2, and corresponding CO2 log to these = y1 and y2

nyears = length(proxy_anom_temp_loc_valid) # Create variable to hold number of years (which will be different at every location)

opt_co2 = array(0,c(nyears)) # Create array to hold new optimised CO2 for every year

for (year in 1:nyears){ # Begin year loop
  
print(year)
  
x = proxy_anom_temp_loc_valid[year] # Each year, identify proxy temperature

ii = which(emul_anom_temp_sim_loc_valid[year,] > x) # Each year, identify all emulated temperatures above proxy temperature
#ii # Show indices of these
#emul_anom_temp_sim_loc_valid[year,ii] # Show values at these indices
x1 = emul_anom_temp_sim_loc_valid[year,ii[1]] # Extract value at the first of the indices (i.e. the emulated temperature directly above the proxy temperature)

jj = which(emul_anom_temp_sim_loc_valid[year,] < x) # Each year, identify all emulated temperatures below proxy temperature

#jj # Show indices of these
#emul_anom_temp_sim_loc_valid[year,jj] # Show values at these indices

# Need an extra step here, because can't just take value at first of indices (because this would not be directly below), and can't just take the second index (because
# although this is right for this location/year, it might not be for others).  So instead identify length Of these indices and take this number i.e. if length = 2, take
# the second index, if length = 4, take the fourth index, and so on

x2 = emul_anom_temp_sim_loc_valid[year,jj[length(jj)]] # Extract value (i.e. the emulated temperature directly below the proxy temperature)

y1 = const_co2_log[ii[1]] # Extract CO2 value corresponding to the first of the indices for temperature

y2 = const_co2_log[length(jj)] # Extract CO2 value corresponding to the nth of the indices for temperature

# Conduct interpolation

y = y1 + ((x-x1)/(x2-x1)) * (y2-y1)

#print(y)

# Convert back from log CO2 to CO2 i.e. CO2 = 280 * 2^y

co2_final = 280 * 2^y

#print(co2_final)

opt_co2[year] = co2_final # Save interpolated CO2 before moving on to the next year

} # Close year loop

# After all years are done, but still within location loop, write out

ncol = 2

years2 = matrix(seq(0, -2579, -1)) # Create times for the last 2.58 Myr, starting at 0

all_filenames <- c("DomeC", "ODP1012_UK37", "ODP1123_MAT", "ODP1239_UK37b", "ODP806_MgCa") # Reinitialise this so that it now contains all 5 locations, including Dome C

data_to_save = array(c(years2[valid], round(opt_co2, digits = 5)),c(length(years2[valid]),ncol))
colnames(data_to_save) = c("Time_kyrAP", "CO2")
file_nam = paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output 2Ma/Data/Optimised CO2/CO2_log_opt_",all_filenames[loc],".txt", sep="")
write.table(data_to_save, file = file_nam, append = FALSE, sep = " ", col.names = TRUE, row.names = FALSE, quote = FALSE)

# For visualising, insert each optimised CO2 into all 2580 years (at relevant times)

opt_co2_allyears = array(0,c(nt)) # Create array to hold new optimised CO2 for every year and every location, inserted into timeseries of all 2580 years (at appropriate place)

opt_co2_allyears[] = NA # Make all of these values missing so that they are not plotted (and otherwise they would be 0 which would distort image)

opt_co2_allyears[valid] = opt_co2 # At the same locations as above (i.e. where they were valid data), insert optimised CO2 into this array

opt_co2_allyears_allloc[,loc] = opt_co2_allyears # Save valid interpolated CO2 before moving on to next location

} # Close location loop

stop()

# Average over all locations.  2 ways of doing this: either discounting NaNs (= longer timeseries, but may only have 1-2 locations in certain years); or
# including NaNs (= shorter timeseries, but will only consider years where every location has data)

av_opt_co2_v1 = array(0,c(nt)) # Create array to hold new optimised CO2 for every year, averaged over every location
av_opt_co2_v2 = array(0,c(nt)) # Create array to hold new optimised CO2 for every year, averaged over every location

for (year in 1:nyears){ # Begin year loop
  
  av_opt_co2_v1[year] = mean(opt_co2_allyears_allloc[year,], na.rm=TRUE)
  av_opt_co2_v2[year] = mean(opt_co2_allyears_allloc[year,])

}

# Because there is only 1 location with valid data from year ~1300 onwards, and R returns a 0 if averaging over 1 number, replace all 0 with NaNs

ii = which(av_opt_co2_v1 == 0)
av_opt_co2_v1[ii] = NA

#################### Visualise ##############################

print("Creating plots")

# Firstly read in original CO2 (i.e. ice core + modelled, which will be the same regardless of location

source(paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Emulator/2015_Bristol_5D_v001/Data/2018-08-01 Final report/Import_forcing_paleodata_2Ma_BP_cjrw_v2.R", sep=""))

# This is currently reading all 5 forcings, reversed so that first year = year 2581 (appropriate for running emulator), so need to just
# extract first column (i.e. CO2) and reverse again so first year = year 0

orig_co2 = rev(model_input_paleodata_2myr_BP[,1])

times2 = matrix(seq(-2580, 0, 1)) # Create times for the last 2.58 Myr, starting at -2.58

# Setup constants for all figures

xlimits = c(0, 2580)
ylimits = c(0, 600)

xticks = seq(0, 2580, by = 250)
yticks = seq(0, 600, by = 100)

xlabels = c("0", "", "500", "", "1000", "", "1500", "", "2000", "", "2500")
ylabels = c("0", "100", "200", "300", "400", "500", "600")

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

col_co2_orig = "black"
col_co2_opt = "red"
col_co2_av1 = "red"
col_co2_av2 = "blue"

# Plot every location individually

for (loc in 1:5){         # Begin filename loop
  
  png(file=paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output 2Ma/Plots/CO2_log_opt_",all_filenames[loc],".png", sep=""),width=3000,height=850,res=300)
  par(fig=c(lb,rb,(bb),(bb+ht)), mar=c(2,4.5,0.5,3), pty="m", mgp=c(2,0.5,0), las=1, lwd=lns)
  plot(-(rev(times2)), orig_co2, type="l", cex=lns, col=col_co2_orig, xlab="", ylab="", xlim=xlimits, ylim=ylimits, xaxt="n", yaxt="n", xaxs="i", yaxs="i", axes=FALSE)
  
  lines(xlimits,c(0,0), lty=3, lwd=lns, col="grey49")
  
  lines(-(rev(times2)), orig_co2, lwd=lns, col=col_co2_orig) # For each location, plot original CO2
  lines(-(rev(times)), opt_co2_allyears_allloc[,loc], lwd=lns, col=col_co2_opt)  # For each location, plot optimised CO2
  
  axis(1, at = xticks, labels=xlabels, tck=0.01, lwd=lns, cex.axis=fs)
  axis(2, at = yticks, labels=ylabels, tck=0.01, lwd=lns, cex.axis=fs)
  par(las=0, xpd=TRUE,lwd=lns)
  mtext("Time BP (kyr)", side=1, line=1.5, font=1, cex=fs)
  mtext("CO2 (ppm)", side=2, line=2.25, font=1, cex=fs)
  
#  if (loc == 1) {
    
    legend((xlimits[2]-1000), (((ylimits[2]-ylimits[1])*1.05)+ylimits[1]), c("Original CO2", "Optimised CO2"), pch=NA, lty=c(1,1), lwd=lns, cex=fs3, pt.cex=pts, adj = 0.05, col=c(col_co2_orig, col_co2_opt), ncol=2, bty="n")
    
#  }
  
  par(las=1)
  
  dev.off()
  
  print(loc)
  
}

# Average

png(file=paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output 2Ma/Plots/CO2_logMost_opt_av.png", sep=""),width=3000,height=850,res=300)
par(fig=c(lb,rb,(bb),(bb+ht)), mar=c(2,4.5,0.5,3), pty="m", mgp=c(2,0.5,0), las=1, lwd=lns)
plot(-(rev(times2)), orig_co2, type="l", cex=lns, col=col_co2_orig, xlab="", ylab="", xlim=xlimits, ylim=ylimits, xaxt="n", yaxt="n", xaxs="i", yaxs="i", axes=FALSE)

lines(xlimits,c(0,0), lty=3, lwd=lns, col="grey49")

lines(-(rev(times2)), orig_co2, lwd=lns, col=col_co2_orig) # For each location, plot original CO2
lines(-(rev(times)), av_opt_co2_v1, lwd=lns, col=col_co2_av1)  # For each location, plot optimised CO2 (v1, i.e. longer timeseries)
lines(-(rev(times)), av_opt_co2_v2, lwd=lns, col=col_co2_av2)  # For each location, plot optimised CO2 (v2, i.e. shorter timeseries)

axis(1, at = xticks, labels=xlabels, tck=0.01, lwd=lns, cex.axis=fs)
axis(2, at = yticks, labels=ylabels, tck=0.01, lwd=lns, cex.axis=fs)
par(las=0, xpd=TRUE,lwd=lns)
mtext("Time BP (kyr)", side=1, line=1.5, font=1, cex=fs)
mtext("CO2 (ppm)", side=2, line=2.25, font=1, cex=fs)

legend((xlimits[2]-1000), (((ylimits[2]-ylimits[1])*1.05)+ylimits[1]), c("Original CO2", "Optimised CO2", "Optimised CO2"), pch=NA, lty=c(1,1,1), lwd=lns, cex=fs3, pt.cex=pts, adj = 0.05, col=c(col_co2_orig, col_co2_av1, col_co2_av2), ncol=3, bty="n")

par(las=1)

dev.off()


print("Finished")







