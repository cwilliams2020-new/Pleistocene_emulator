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

#################### Read in original (i.e. based on original global CO2) emulated data and find relevant locations ##############################

nloc = 5 # Reinitialise this so that it now contains all 5 locations, including Dome C
nt = 2580 # Number of years

# Open emulated SAT anomalies.  Here, initially, data are upside down.  Also, time slices are reversed i.e. time 1 = -2579 kyr

nc_file = nc_open("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output 2Ma/Data/Global/Em_output_data_temp_anomalies_Global_2.58_to_0MyrBP.nc")
longs = ncvar_get(nc_file,"longitude")
lats = ncvar_get(nc_file,"latitude")
time_emul = ncvar_get(nc_file,"time")
emul_anom_temp = ncvar_get(nc_file,"SAT")

nx = length(longs)
ny = length(lats)
nt = length(time_emul)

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

emul_anom_temp_loc = array(0,c(nt,nloc)) # Create array to hold emulated SAT anomalies for all timeslices (rows) by nloc locations (columns)

for (loc in c(1:nloc)){ 
  
  emul_anom_temp_loc[,loc] = emul_anom_temp_new[emul_loc[loc,1],emul_loc[loc,2],] # Save data at every location for all timeslices

} # Close location loop

#################### Read in new (i.e. based on optimised CO2 for each location) emulated data and find relevant locations ##############################

### Does this slightly differently to above, by rather than reading in individual simulations, does everything in a loop so ends up with an array of 
### n times by 5 simulations

co2_forcings <- c("DomeC", "ODP1012", "ODP1123", "ODP1239", "ODP806")

optCO2_emul_anom_temp_loc_all = array(0,c(nt,nloc)) # Create array to hold emulated SAT anomalies for all timeslices (rows) by all simulations (which = locations) (columns)
optCO2_emul_anom_temp_loc_all[] = NA # Make all of these missing data

for (expt in 1:5){         # CW: Begin simulation/location loop
  
  print(expt)
  print(co2_forcings[expt])
  
# Open emulated SAT anomalies.  Here, initially, data are upside down.  Also, time slices are reversed i.e. time 1 = -n kyr

nc_file = nc_open(paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output 2Ma/Data/Global/Em_output_data_temp_anomalies_Global_optCO2_",co2_forcings[expt],".nc", sep=""))
longs = ncvar_get(nc_file,"longitude")
lats = ncvar_get(nc_file,"latitude")
time_emul = ncvar_get(nc_file,"time")
emul_anom_temp = ncvar_get(nc_file,"SAT")

nx = length(longs)
ny = length(lats)
nt2 = length(time_emul) # This will be different for every simulation/location

# Get start year (i.e. first value, because years start at e.g. -799), and end year (i.e. last value, which is calculated by the length of the years, 
# because years finish at e.g. -1)

yearstart=time_emul[1]
yearend=time_emul[length(time_emul)]

# Flip data to be right way up, for all timesteps

emul_anom_temp_new = array(0,c(nx,ny,nt2))

n = ny

for (y in c(1:ny)){
  emul_anom_temp_new[1:nx,y,] = emul_anom_temp[(1:nx),n,]
  n = n-1
}

# Extract data for each simulation/location, and insert data into large array (created above, i.e. 2580 years) at appropriate start and end point, 
# before moving onto next simulation (i.e. next location).  Can't just do yearstart:yearend, because these are always negative whereas indices 
# are always positive i.e. year -2579 = position 1, year -2578 = position 2, and... year -1 = position 2579.  So need to identify within times 
# (which start at year -2597) the position of yearstart and yearend, and then insert data into these positions

ii = which(times == yearstart)
jj = which(times == yearend)

optCO2_emul_anom_temp_loc_all[ii:jj,expt] = emul_anom_temp_new[emul_loc[expt,1],emul_loc[expt,2],] 

} # Close simution loop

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
col_orig_emul = c("blue")
col_opt_emul = c("red")

# Plot every location individually

for (loc in 1:5){         # Begin filename loop
  
  png(file=paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output 2Ma/Plots/SST_anom_",co2_forcings[loc],"_v2_optlogCO2s.png", sep=""),width=3000,height=850,res=300)
  par(fig=c(lb,rb,(bb),(bb+ht)), mar=c(2,4.5,0.5,3), pty="m", mgp=c(2,0.5,0), las=1, lwd=lns)
  plot(-(rev(times)), proxy_anom_temp[,loc], type="l", cex=lns, col=col_proxy, xlab="", ylab="", xlim=xlimits, ylim=ylimits, xaxt="n", yaxt="n", xaxs="i", yaxs="i", axes=FALSE)
  
  lines(-(rev(times)),proxy_anom_temp[,loc], lty=2, lwd=lns, col=col_proxy)
  lines(-(times),emul_anom_temp_loc[,loc], lwd=lns, col=col_orig_emul)
  lines(-(times),optCO2_emul_anom_temp_loc_all[,loc], lwd=lns, col=col_opt_emul)
  
  axis(1, at = xticks, labels=xlabels, tck=0.01, lwd=lns, cex.axis=fs)
  axis(2, at = yticks, labels=ylabels, tck=0.01, lwd=lns, cex.axis=fs)
  par(las=0, xpd=TRUE,lwd=lns)
  mtext("Time BP (kyr)", side=1, line=1.5, font=1, cex=fs)
  mtext("Temperature anomaly", side=2, line=3.5, font=1, cex=fs)
  mtext("("~ degree*C*")", side=2, line=2.25, font=1, cex=fs)
  
#  if (loc == 1) {
    
  legend((xlimits[2]-2000), (((ylimits[2]-ylimits[1])*1.05)+ylimits[1]), c("Proxy", "Original CO2", "Optimised CO2"), pch=NA, lty=c(2,1,1), lwd=lns, cex=fs3, pt.cex=pts, adj = 0.05, col=c(col_proxy, col_orig_emul, col_opt_emul), ncol=3, bty="n")
#  legend((xlimits[2]-300), (((ylimits[2]-ylimits[1])*1.05)+ylimits[1]), c("Proxy", "Original CO2", "Optimised CO2"), pch=NA, lty=c(2,1,1), lwd=lns, cex=fs3, pt.cex=pts, adj = 0.05, col=c(col_proxy, col_orig_emul, col_opt_emul), ncol=3, bty="n")
    
#  }
  
  par(las=1)
  
  dev.off()
  
  print(loc)
  
}


print("Finished")







