## Program to read in new CO2 data (from Rachel) and interpolate to 1000 kyr resolution, before writing out
## Working (as of 30/9/23)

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

#################### CO2: C17a (-257 to -3 kyr) ##############################

print("Reading data")

# Files contain: Age [,1], CO2 [,2]

times = matrix(seq(-257, -3, 1)) # Create 255 times
co2_c17a = array(0,c(255)) # Create array to hold interpolated (to 1 kyr) CO2

filename=file.path("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/Papers/My papers/Charlie/Work/CO2_C17a_orig.txt")
cont_paramdat <- read.table(filename, sep="")
print(filename)

data = data.matrix(cont_paramdat)
data[,1]=data[,1]*-1.0 # Multiply years by -1 so they are negative

data_interp = approx(data[,1],data[,2], xout=rev(times)) # Interpolate to 1 kyr resolution
co2_c17a = array(c(data_interp[1]$x,data_interp[2]$y),c(length(rev(times)),2))

rm(list=ls()[(ls() %in% c('cont_paramdat','filename'))])

plot(data[,1],data[,2], type="l")
plot(co2_c17a[,1],co2_c17a[,2], type="l")

print("Writing out")

ncol = 2

datapath = ("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/Papers/My papers/Charlie/Work/")

# For unknown reasons, this produces a space at the beginning of the file name, so simply rename manually

data_to_save = array(c((rev(times)), round(co2_c17a[,2], digits = 4)), c(length(rev(times)),ncol))
colnames(data_to_save) = c("Age", "CO2")
write.table(data_to_save, file = paste(datapath,"CO2_C17a_interp.txt"), append = FALSE, sep = " ", col.names = TRUE, row.names = FALSE, quote = FALSE)

#################### CO2: C17b (-1244 to -1088 kyr) ##############################

print("Reading data")

# Files contain: Age [,1], CO2 [,2]

times = matrix(seq(-1244, -1088, 1)) # Create 157 times
co2_c17b = array(0,c(157)) # Create array to hold interpolated (to 1 kyr) CO2

filename=file.path("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/Papers/My papers/Charlie/Work/CO2_C17b_orig.txt")
cont_paramdat <- read.table(filename, sep="")
print(filename)

data = data.matrix(cont_paramdat)
data[,1]=data[,1]*-1.0 # Multiply years by -1 so they are negative

data_interp = approx(data[,1],data[,2], xout=rev(times)) # Interpolate to 1 kyr resolution
co2_c17b = array(c(data_interp[1]$x,data_interp[2]$y),c(length(rev(times)),2))

rm(list=ls()[(ls() %in% c('cont_paramdat','filename'))])

plot(data[,1],data[,2], type="l")
plot(co2_c17b[,1],co2_c17b[,2], type="l")

print("Writing out")

ncol = 2

datapath = ("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/Papers/My papers/Charlie/Work/")

# For unknown reasons, this produces a space at the beginning of the file name, so simply rename manually

data_to_save = array(c((rev(times)), round(co2_c17b[,2], digits = 4)), c(length(rev(times)),ncol))
colnames(data_to_save) = c("Age", "CO2")
write.table(data_to_save, file = paste(datapath,"CO2_C17b_interp.txt"), append = FALSE, sep = " ", col.names = TRUE, row.names = FALSE, quote = FALSE)

#################### CO2: D18 (-1535 to -1384 kyr) ##############################

print("Reading data")

# Files contain: Age [,1], CO2 [,2]

times = matrix(seq(-1535, -1384, 1)) # Create 152 times
co2_d18 = array(0,c(152)) # Create array to hold interpolated (to 1 kyr) CO2

filename=file.path("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/Papers/My papers/Charlie/Work/CO2_D18_orig.txt")
cont_paramdat <- read.table(filename, sep="")
print(filename)

data = data.matrix(cont_paramdat)
data[,1]=data[,1]*-1.0 # Multiply years by -1 so they are negative

data_interp = approx(data[,1],data[,2], xout=rev(times)) # Interpolate to 1 kyr resolution
co2_d18 = array(c(data_interp[1]$x,data_interp[2]$y),c(length(rev(times)),2))

rm(list=ls()[(ls() %in% c('cont_paramdat','filename'))])

plot(data[,1],data[,2], type="l")
plot(co2_d18[,1],co2_d18[,2], type="l")

print("Writing out")

ncol = 2

datapath = ("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/Papers/My papers/Charlie/Work/")

# For unknown reasons, this produces a space at the beginning of the file name, so simply rename manually

data_to_save = array(c((rev(times)), round(co2_d18[,2], digits = 4)), c(length(rev(times)),ncol))
colnames(data_to_save) = c("Age", "CO2")
write.table(data_to_save, file = paste(datapath,"CO2_D18_interp.txt"), append = FALSE, sep = " ", col.names = TRUE, row.names = FALSE, quote = FALSE)

stop()
#################### CO2: Vega 871 (-420 to -160 kyr) ##############################

print("Reading data")

# Files contain: Age [,1], CO2 [,2]

times = matrix(seq(-420, -160, 1)) # Create 261 times
co2_v871 = array(0,c(261)) # Create array to hold interpolated (to 1 kyr) CO2

filename=file.path("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/Papers/My papers/Charlie/Work/CO2_Vega871_orig.txt")
cont_paramdat <- read.table(filename, sep="")
print(filename)

data = data.matrix(cont_paramdat)
data[,1]=data[,1]*-1.0 # Multiply years by -1 so they are negative

data_interp = approx(data[,1],data[,2], xout=rev(times)) # Interpolate to 1 kyr resolution
co2_v871 = array(c(data_interp[1]$x,data_interp[2]$y),c(length(rev(times)),2))

rm(list=ls()[(ls() %in% c('cont_paramdat','filename'))])

plot(data[,1],data[,2], type="l")
plot(co2_v871[,1],co2_v871[,2], type="l")

print("Writing out")

ncol = 2

datapath = ("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/Papers/My papers/Charlie/Work/")

# For unknown reasons, this produces a space at the beginning of the file name, so simply rename manually

data_to_save = array(c((rev(times)), round(co2_v871[,2], digits = 4)), c(length(rev(times)),ncol))
colnames(data_to_save) = c("Age", "CO2")
write.table(data_to_save, file = paste(datapath,"CO2_Vega871_interp.txt"), append = FALSE, sep = " ", col.names = TRUE, row.names = FALSE, quote = FALSE)

#################### CO2: Vega 999 (-419 to -268 kyr) ##############################

print("Reading data")

# Files contain: Age [,1], CO2 [,2]

times = matrix(seq(-419, -268, 1)) # Create 152 times
co2_v999 = array(0,c(152)) # Create array to hold interpolated (to 1 kyr) CO2

filename=file.path("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/Papers/My papers/Charlie/Work/CO2_Vega999_orig.txt")
cont_paramdat <- read.table(filename, sep="")
print(filename)

data = data.matrix(cont_paramdat)
data[,1]=data[,1]*-1.0 # Multiply years by -1 so they are negative

data_interp = approx(data[,1],data[,2], xout=rev(times)) # Interpolate to 1 kyr resolution
co2_v999 = array(c(data_interp[1]$x,data_interp[2]$y),c(length(rev(times)),2))

rm(list=ls()[(ls() %in% c('cont_paramdat','filename'))])

plot(data[,1],data[,2], type="l")
plot(co2_v999[,1],co2_v999[,2], type="l")

print("Writing out")

ncol = 2

datapath = ("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/Papers/My papers/Charlie/Work/")

# For unknown reasons, this produces a space at the beginning of the file name, so simply rename manually

data_to_save = array(c((rev(times)), round(co2_v999[,2], digits = 4)), c(length(rev(times)),ncol))
colnames(data_to_save) = c("Age", "CO2")
write.table(data_to_save, file = paste(datapath,"CO2_Vega999_interp.txt"), append = FALSE, sep = " ", col.names = TRUE, row.names = FALSE, quote = FALSE)

#################### CO2: MB15 (-3270 to -2333 kyr) ##############################

print("Reading data")

# Files contain: Age [,1], CO2 [,2]

times = matrix(seq(-3270, -2333, 1)) # Create 938 times
co2_mb15 = array(0,c(938)) # Create array to hold interpolated (to 1 kyr) CO2

filename=file.path("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/Papers/My papers/Charlie/Work/CO2_MB15_orig.txt")
cont_paramdat <- read.table(filename, sep="")
print(filename)
  
data = data.matrix(cont_paramdat)
data[,1]=data[,1]*-1.0 # Multiply years by -1 so they are negative

data_interp = approx(data[,1],data[,2], xout=rev(times)) # Interpolate to 1 kyr resolution
co2_mb15 = array(c(data_interp[1]$x,data_interp[2]$y),c(length(rev(times)),2))

rm(list=ls()[(ls() %in% c('cont_paramdat','filename'))])

plot(data[,1],data[,2], type="l")
plot(co2_mb15[,1],co2_mb15[,2], type="l")

print("Writing out")

ncol = 2

datapath = ("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/Papers/My papers/Charlie/Work/")

# For unknown reasons, this produces a space at the beginning of the file name, so simply rename manually
      
data_to_save = array(c((rev(times)), round(co2_mb15[,2], digits = 4)), c(length(rev(times)),ncol))
colnames(data_to_save) = c("Age", "CO2")
write.table(data_to_save, file = paste(datapath,"CO2_MB15_interp.txt"), append = FALSE, sep = " ", col.names = TRUE, row.names = FALSE, quote = FALSE)

#################### CO2: EDV20 (-3332 to -3149 kyr) ##############################

print("Reading data")

# Files contain: Age [,1], CO2 [,2]

times = matrix(seq(-3332, -3149, 1)) # Create 184 times
co2_edv20 = array(0,c(184)) # Create array to hold interpolated (to 1 kyr) CO2

filename=file.path("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/Papers/My papers/Charlie/Work/CO2_EDV20_orig.txt")
cont_paramdat <- read.table(filename, sep="")
print(filename)

data = data.matrix(cont_paramdat)
data[,1]=data[,1]*-1.0 # Multiply years by -1 so they are negative

data_interp = approx(data[,1],data[,2], xout=rev(times)) # Interpolate to 1 kyr resolution
co2_edv20 = array(c(data_interp[1]$x,data_interp[2]$y),c(length(rev(times)),2))

rm(list=ls()[(ls() %in% c('cont_paramdat','filename'))])

plot(data[,1],data[,2], type="l")
plot(co2_edv20[,1],co2_edv20[,2], type="l")

print("Writing out")

ncol = 2

datapath = ("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/Papers/My papers/Charlie/Work/")

# For unknown reasons, this produces a space at the beginning of the file name, so simply rename manually

data_to_save = array(c((rev(times)), round(co2_mb15[,2], digits = 4)), c(length(rev(times)),ncol))
colnames(data_to_save) = c("Age", "CO2")
write.table(data_to_save, file = paste(datapath,"CO2_EDV20_interp.txt"), append = FALSE, sep = " ", col.names = TRUE, row.names = FALSE, quote = FALSE)

