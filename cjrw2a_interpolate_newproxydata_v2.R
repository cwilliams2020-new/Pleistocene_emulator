## Does the same as cjrw2, but using 4 proxy locations, Which have had anomalies recalculated using absolutes averaged over first ~3 kyr

## Program to read in new proxy data (from Rachel) and interpolate to 1000 kyr resolution, before writing out
## Working (as of 25/9/23)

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

require(colorspace)
require(graphics)
require(corrplot)

source('C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Emulator/2015_Bristol_5D_v001/R/col_parula.R')
source('C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Emulator/2015_Bristol_5D_v001/R/col_bwr.R')
source('C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Emulator/2015_Bristol_5D_v001/R/col_wr.R')

#################### Read in proxy data and interpolate to 1 kyr intervals ##############################

print("Reading data")

# Files contain: Site [,1], age [,2], proxy type [,3], latitude [,4], longitude [,5], temporal resolution [,6], SST [,7], SST 1 SD [,8], SST anomaly [,9]

times = matrix(seq(-2579, 0, 1)) # Create times for the last 2.58 Myr, starting at 0
data_ab_all = array(0,c(2580,4)) # Create array to hold interpolated (to 1 kyr) SST absolute values for all timeslices for the last 2.58 Myr (rows) by 4 locations (columns)
data_anom_all = array(0,c(2580,4)) # Create array to hold interpolated (to 1 kyr) SST anomalies for all timeslices for the last 2.58 Myr (rows) by 4 locations (columns)

all_filenames <- c("ODP1012_UK37", "ODP1123_MAT", "ODP1239_UK37b", "ODP806_MgCa")

for (n in 1:4){         # Begin filename loop
  
  print(n)
  print(all_filenames[n])

# Text files in directory v2 have been modified (using Excel) so that rather than the anomalies being calculated for us, here we calculate new anomalies based on averaging
# the absolute values from the first ~ 0-3 kyr
  
  filename=file.path(paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/Papers/My papers/Charlie/Work/New proxy from Rachel/Individual locations/v2/",all_filenames[n],".txt", sep=""))
  cont_paramdat <- read.table(filename, sep="")
  print(filename)
  
  data = data.matrix(cont_paramdat)
  data[,2]=data[,2]*-1.0 # Multiply years by -1 so they are negative

  data_interp1 = approx(data[,2],data[,7], xout=rev(times)) # Interpolate proxy data absolutes to 1 kyr resolution
  data_ab_interp = array(c(data_interp1[1]$x,data_interp1[2]$y),c(length(rev(times)),2))
  data_ab_interp = data_ab_interp[,2]

  
  data_interp2 = approx(data[,2],data[,9], xout=rev(times)) # Interpolate proxy data anomalies to 1 kyr resolution
  data_anom_interp = array(c(data_interp2[1]$x,data_interp2[2]$y),c(length(rev(times)),2))
  data_anom_interp = data_anom_interp[,2]
  
  data_ab_all[,n] = data_ab_interp
  data_anom_all[,n] = data_anom_interp
  
  rm(list=ls()[(ls() %in% c('cont_paramdat','filename'))])

#plot(data[,2],data[,7], type="l")
#plot(data_ab_interp[,1], type="l")
#plot(data_ab_all[,1], type="l")
  
} # Close filename loop

# Write out (in case plotting is done elsewhere, e.g. IDL)

print("Writing out")

ncol = 5

datapath = ("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/Papers/My papers/Charlie/Work/New proxy from Rachel/Individual locations/v2/")
      
data_to_save = array(c((rev(times)), round(data_ab_all[,1], digits = 4), round(data_ab_all[,2], digits = 4), round(data_ab_all[,3], digits = 4), round(data_ab_all[,4], digits = 4)), c(length(rev(times)),ncol))
colnames(data_to_save) = c("Time_kyrAP", "ODP1012_UK37", "ODP1123_MAT", "ODP1239_UK37b", "ODP806_MgCa")
write.table(data_to_save, file = paste(datapath,"SST_ab_all_v2.txt"), append = FALSE, sep = " ", col.names = TRUE, row.names = FALSE, quote = FALSE)

data_to_save = array(c((rev(times)), round(data_anom_all[,1], digits = 4), round(data_anom_all[,2], digits = 4), round(data_anom_all[,3], digits = 4), round(data_anom_all[,4], digits = 4)), c(length(rev(times)),ncol))
colnames(data_to_save) = c("Time_kyrAP", "ODP1012_UK37", "ODP1123_MAT", "ODP1239_UK37b", "ODP806_MgCa")
write.table(data_to_save, file = paste(datapath,"SST_anom_all_v2.txt"), append = FALSE, sep = " ", col.names = TRUE, row.names = FALSE, quote = FALSE)
