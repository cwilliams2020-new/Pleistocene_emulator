## Does a combination of as cjrw3a and cjrw4, i.e. using 5 proxy locations (Which have had anomalies recalculated using absolutes averaged over first ~3 kyr, except Dome C), reads in and
## plots proxy data on same figure as emulated data (at that location), using various idealised CO2 inputs as multiples of PI (PPM = 35.05, 70.1, 140.2, 280.4, 560.8, 1121.6, 2243.2)

## Program to read in new proxy data (from Rachel) and interpolate to 1000 kyr resolution, read in emulated temperature, find relevant locations, and plot (anomalies only)
## Working (as of 18/10/23)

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

### Does this slightly differently to cjrw5a*, by rather than reading in individual simulations, does everything in a loop so ends up with an array of 2580 times by 4 locations by 6 simulations

nloc = 5 # Reinitialise this so that it now contains all 5 locations, including Dome C
nt = 2580 # Number of years
nsim = 7 # Number of simulations

emul_anom_temp_loc_sim = array(0,c(nt,nloc,nsim)) # Create array to hold emulated SAT anomalies/variances for all timeslices for the last 2.58 Myr by nloc locations by nsim simulations
emul_var_temp_loc_sim = array(0,c(nt,nloc,nsim)) 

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

# Open emulated SAT variances.  Here, initially, data are upside down.  Also, time slices are reversed i.e. time 1 = -2579 kyr

nc_file = nc_open(paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output 2Ma/Data/Global/Em_output_data_temp_variances_Global_2.58_to_0MyrBP_",co2_forcings[sim],".nc", sep=""))
emul_var_temp = ncvar_get(nc_file,"SAT")

# Flip data to be right way up, for all timesteps

emul_anom_temp_new = array(0,c(nx,ny,nt))
emul_var_temp_new = array(0,c(nx,ny,nt))

n = ny

for (y in c(1:ny)){
  emul_anom_temp_new[1:nx,y,] = emul_anom_temp[(1:nx),n,]
  emul_var_temp_new[1:nx,y,] = emul_var_temp[(1:nx),n,]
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

# Extract data (and don't worry about calculating lower/upper STD)

for (loc in c(1:nloc)){ 
  
  emul_anom_temp_loc_sim[,loc,sim] = emul_anom_temp_new[emul_loc[loc,1],emul_loc[loc,2],] # Save data at every location for all timeslices
  emul_var_temp_loc_sim[,loc,sim] = emul_var_temp_new[emul_loc[loc,1],emul_loc[loc,2],]
  
}

} # Close simulation loop

#################### Visualise ##############################

print("Creating plots")

# Setup constants for all figures

xlimits = c(0, 2580)
ylimits = c(-30, 25)

xticks = seq(0, 2580, by = 250)
yticks=seq(-30, 25, by=5)

xlabels = c("0", "", "500", "", "1000", "", "1500", "", "2000", "", "2500")
ylabels = c("-30", "", "-20", "", "-10", "", "0", "", "10", "", "20", "")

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
col_emul = c("grey", "blue", "lightblue", "orange", "pink", "red", "purple")

col_shade_grey = c(col2rgb("darkgrey")/255, opacity_shading)

all_filenames <- c("DomeC", "ODP1012_UK37", "ODP1123_MAT", "ODP1239_UK37b", "ODP806_MgCa") # Reinitialise this so that it now contains all 5 locations, including Dome C

# Plot every location individually

for (loc in 1:nloc){         # Begin filename loop
  
png(file=paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output 2Ma/Plots/SST_anom_",all_filenames[loc],"_v2_constCO2s.png", sep=""),width=3000,height=850,res=300)
par(fig=c(lb,rb,(bb),(bb+ht)), mar=c(2,4.5,0.5,3), pty="m", mgp=c(2,0.5,0), las=1, lwd=lns)
plot(-(times), emul_anom_temp_loc_sim[,loc,1], type="l", cex=lns, col=col_emul[1], xlab="", ylab="", xlim=xlimits, ylim=ylimits, xaxt="n", yaxt="n", xaxs="i", yaxs="i", axes=FALSE)

lines(xlimits,c(0,0), lty=3, lwd=lns, col="grey49")

for (sim in 1:nsim){
  
 lines(-(times), emul_anom_temp_loc_sim[,loc,sim], lwd=lns, col=col_emul[sim]) # For each location, plot all simulations

}

lines(-(rev(times)),proxy_anom_temp[,loc], lty=2, lwd=lns, col=col_proxy)

axis(1, at = xticks, labels=xlabels, tck=0.01, lwd=lns, cex.axis=fs)
axis(2, at = yticks, labels=ylabels, tck=0.01, lwd=lns, cex.axis=fs)
par(las=0, xpd=TRUE,lwd=lns)
mtext("Time BP (kyr)", side=1, line=1.5, font=1, cex=fs)
mtext("Temperature anomaly", side=2, line=3.5, font=1, cex=fs)
mtext("("~ degree*C*")", side=2, line=2.25, font=1, cex=fs)

if (loc == 1) {
  
  legend((xlimits[2]-2500), (((ylimits[2]-ylimits[1])*1.05)+ylimits[1]), c("Proxy record", "0.125x PI", "0.25x PI", "0.5x PI", "1x PI", "2x PI", "4x PI", "8x PI"), pch=NA, lty=c(2,1,1,1,1,1,1,1), lwd=lns, cex=fs3, pt.cex=pts, adj = 0.05, col=c(col_proxy, col_emul[1], col_emul[2], col_emul[3], col_emul[4], col_emul[5], col_emul[6], col_emul[7]), ncol=8, bty="n")

}

par(las=1)

dev.off()

print(loc)

}

print("Finished")

