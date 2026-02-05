#!/usr/bin/env Rscript

# Reads in global arrays (produced by Emul_out_2ma_0kyrBP_paleo_Temp_cjrw_v3.R) as well as new proxy data provided by Rachel, and visualises. Working (as of ?/?/23).

##############################################################################################################################################################
##############################################################################################################################################################
##############################################################################################################################################################

# install.packages("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/KAERI/Emulator code/Emulator/Packages/GP_0.1.4/GP",repos = NULL, type="source")
# install.packages("plotrix")

################## Load libraries and setup workspace ########################################

.libPaths(c("C:/Users/cw18831/OneDrive - University of Bristol/Documents/R/win-library/4.1", .libPaths()))
setwd("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/KAERI/Emulator code/Emulator/2015_Bristol_5D_v001/R")

library(maps)
library(ggplot2)
library(viridis)
library(plyr)
library(plotrix)
library(gstat)
library(fields)
library(ncdf4)
library(colorspace)
library(gdata)

require(colorspace)
require(graphics)

################# Set some constants #######################################################

proxyinpath = paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/Papers/My papers/Charlie/Work/New proxy from Rachel/Individual locations/",sep="")
emulinpath = paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output 2Ma/Data/Global/",sep="")
plotspath = paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output 2Ma/Plots/",sep="")

fs = 1 # Size of font
fs2 = 0.5 # Size of font
fs3 = 1.75 # Size of font
lns = 1.5 # Width of lines
lns2 = 1 # Width of lines
pts = 0.75 # Size of points
lb = 0.01 # Left border
rb = 0.985 # Right border
bb = 0.04 # Bottom border
ht = (1-bb)/1 # Height of panel

##############################################################################################################################################################
################################################################ PROXY DATA ##################################################################################
##############################################################################################################################################################

Proxy_list = c("a", "b", "c", "d", "e", "f", "g", "h", "i", "j", "k", "l", "m", "n", "o", "p", "q", "r", "s", "t", "u", "v", "w", "x", "y", "z")





























##############################################################################################################################################################
######################################################### EMULATED DATA (I.E. HADCM3 RESOLUTION) #############################################################
##############################################################################################################################################################

nlocations_all = 4 # Total number of locations
nlocations_land = 1 # Land locations
nlocations_sea = 3 # Ocean locations

loc_all = array(0,c(nlocations_all,2)) # Create array to hold GB at each location (all 4 locations by 2 GB (lon by lat)), then manually input locations
loc_land = array(0,c(nlocations_land,2)) # Create array to hold GB at each location over land (1 location by 2 GB (lon by lat)), then manually input locations
loc_sea = array(0,c(nlocations_sea,2)) # Create array to hold GB at each location over ocean (3 locations by 2 GB (lon by lat)), then manually input locations

loc_all[1,1] = 83
loc_all[1,2] = 22
loc_all[2,1] = 82
loc_all[2,2] = 22
loc_all[3,1] = 83
loc_all[3,2] = 23
loc_all[4,1] = 84
loc_all[4,2] = 22

loc_land[1,1] = 83
loc_land[1,2] = 22

loc_sea[1,1] = 82
loc_sea[1,2] = 22
loc_sea[2,1] = 83
loc_sea[2,2] = 23
loc_sea[3,1] = 84
loc_sea[3,2] = 22

# Open any file to get longitudes, latitudes and times (which will always be the same regardless of variable or ensemble member)

nc_file = nc_open("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/KAERI/Emulator code/UpdatedData/Emulator/Output/noice0/1/Em_output_data_means_Temp_Global_natural_0_to_1MyrAP_cjrw.nc")
longs = ncvar_get(nc_file,"longitude")
lats = ncvar_get(nc_file,"latitude")
times = ncvar_get(nc_file,"time")

# Get dimension sizes for longitudes, latitudes

nx = length(longs)
ny = length(lats)

################ Temperature ###########################

print("Creating temperature plot")

# Create arrays to hold data at each individual location i.e. time by location by scenario by ensemble members.  This needs to be done outside ensemble member loop.
# All locations

data_loc_means = array(0,c(nyears,nlocations_all,nscenarios,nmembers))
data_loc_anom = array(0,c(nyears,nlocations_all,nscenarios,nmembers))
data_loc_var = array(0,c(nyears,nlocations_all,nscenarios,nmembers))

for (memnumber in 1:nmembers) { # Begin ensemble member loop, to read through all 90 ensemble members
  
  # Create path for data text files, where each one goes into a separate directory according to ensemble member
  
  datapath = paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/KAERI/Emulator code/UpdatedData/Emulator/Output/noice0/",members[memnumber],"/",sep="")
  
  print(members[memnumber])
  
  data_all_means = array(0,c(nx,ny,nyears,nscenarios)) # Create array to hold means at every global location i.e. longitude by latitude by time by scenario
  
  nc_file = nc_open(paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/KAERI/Emulator code/UpdatedData/Emulator/Output/noice0/",members[memnumber],"/Em_output_data_means_Temp_Global_natural_0_to_1MyrAP_cjrw.nc",sep=""))
  data_all_means[,,,1] = ncvar_get(nc_file,"SAT")
  nc_close(nc_file)
  
  nc_file = nc_open(paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/KAERI/Emulator code/UpdatedData/Emulator/Output/noice0/",members[memnumber],"/Em_output_data_means_Temp_Global_RCP2.6_0_to_1MyrAP_cjrw.nc",sep=""))
  data_all_means[,,,2] = ncvar_get(nc_file,"SAT")
  nc_close(nc_file)
  
  nc_file = nc_open(paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/KAERI/Emulator code/UpdatedData/Emulator/Output/noice0/",members[memnumber],"/Em_output_data_means_Temp_Global_RCP4.5_0_to_1MyrAP_cjrw.nc",sep=""))
  data_all_means[,,,3] = ncvar_get(nc_file,"SAT")
  nc_close(nc_file)
  
  nc_file = nc_open(paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/KAERI/Emulator code/UpdatedData/Emulator/Output/noice0/",members[memnumber],"/Em_output_data_means_Temp_Global_RCP8.5_0_to_1MyrAP_cjrw.nc",sep=""))
  data_all_means[,,,4] = ncvar_get(nc_file,"SAT")
  nc_close(nc_file)
  
  data_all_anom = array(0,c(nx,ny,nyears,nscenarios)) # Create array to hold anomalies at every global location i.e. longitude by latitude by time by scenario
  
  nc_file = nc_open(paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/KAERI/Emulator code/UpdatedData/Emulator/Output/noice0/",members[memnumber],"/Em_output_data_anom_Temp_Global_natural_0_to_1MyrAP_cjrw.nc",sep=""))
  data_all_anom[,,,1] = ncvar_get(nc_file,"SAT_anomaly")
  nc_close(nc_file)
  
  nc_file = nc_open(paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/KAERI/Emulator code/UpdatedData/Emulator/Output/noice0/",members[memnumber],"/Em_output_data_anom_Temp_Global_RCP2.6_0_to_1MyrAP_cjrw.nc",sep=""))
  data_all_anom[,,,2] = ncvar_get(nc_file,"SAT_anomaly")
  nc_close(nc_file)
  
  nc_file = nc_open(paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/KAERI/Emulator code/UpdatedData/Emulator/Output/noice0/",members[memnumber],"/Em_output_data_anom_Temp_Global_RCP4.5_0_to_1MyrAP_cjrw.nc",sep=""))
  data_all_anom[,,,3] = ncvar_get(nc_file,"SAT_anomaly")
  nc_close(nc_file)
  
  nc_file = nc_open(paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/KAERI/Emulator code/UpdatedData/Emulator/Output/noice0/",members[memnumber],"/Em_output_data_anom_Temp_Global_RCP8.5_0_to_1MyrAP_cjrw.nc",sep=""))
  data_all_anom[,,,4] = ncvar_get(nc_file,"SAT_anomaly")
  nc_close(nc_file)
  
  data_all_var = array(0,c(nx,ny,nyears,nscenarios)) # Create array to hold variances at every global location i.e. longitude by latitude by time by scenario
  
  nc_file = nc_open(paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/KAERI/Emulator code/UpdatedData/Emulator/Output/noice0/",members[memnumber],"/Em_output_data_var_Temp_Global_natural_0_to_1MyrAP_cjrw.nc",sep=""))
  data_all_var[,,,1] = ncvar_get(nc_file,"SAT_var")
  nc_close(nc_file)
  
  nc_file = nc_open(paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/KAERI/Emulator code/UpdatedData/Emulator/Output/noice0/",members[memnumber],"/Em_output_data_var_Temp_Global_RCP2.6_0_to_1MyrAP_cjrw.nc",sep=""))
  data_all_var[,,,2] = ncvar_get(nc_file,"SAT_var")
  nc_close(nc_file)
  
  nc_file = nc_open(paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/KAERI/Emulator code/UpdatedData/Emulator/Output/noice0/",members[memnumber],"/Em_output_data_var_Temp_Global_RCP4.5_0_to_1MyrAP_cjrw.nc",sep=""))
  data_all_var[,,,3] = ncvar_get(nc_file,"SAT_var")
  nc_close(nc_file)
  
  nc_file = nc_open(paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/KAERI/Emulator code/UpdatedData/Emulator/Output/noice0/",members[memnumber],"/Em_output_data_var_Temp_Global_RCP8.5_0_to_1MyrAP_cjrw.nc",sep=""))
  data_all_var[,,,4] = ncvar_get(nc_file,"SAT_var")
  nc_close(nc_file)
  
  # Extract data at locations
  
  for (loc in 1:nlocations_all){
    
    for (scen in 1:nscenarios){
      
      data_loc_means[,loc,scen,memnumber]=data_all_means[loc_all[loc,1],loc_all[loc,2],,scen]
      data_loc_anom[,loc,scen,memnumber]=data_all_anom[loc_all[loc,1],loc_all[loc,2],,scen]
      data_loc_var[,loc,scen,memnumber]=data_all_var[loc_all[loc,1],loc_all[loc,2],,scen]
      
    }
    
  }
  
} # Close ensemble member loop

# At every location and for each scenario, calculate mean across all members (i.e. 1001 years by 4 locations by 4 scenarios, where each value is the mean across ensemble members)
# Only do this for anomalies for now, as these are what will be plotted

data_loc_anom_mean = array(0,c(nyears,nlocations_all,nscenarios))

for (year in 1:nyears) {
  
  for (loc in 1:nlocations_all) {
    
    for (scen in 1:nscenarios) {
      
      data_loc_anom_mean[year,loc,scen]=mean(data_loc_anom[year,loc,scen,])
      
    }
    
  }
  
}

# Write out

ncol = 4

for (loc in 1:nlocations_all) {
  
  for (scen in 1:nscenarios) {
    
    for (mem in 1:nmembers) {
      
      data_to_save = array(c((times), round(data_loc_means[,loc,scen,mem], digits = 4), round(data_loc_anom[,loc,scen,mem], digits = 4), round(data_loc_var[,loc,scen,mem], digits = 4)), c(length(rev(times)),ncol))
      colnames(data_to_save) = c("Time_kyrAP", "Temp_degC", "dTemp_degC", "vTemp_degC")
      write.table(data_to_save, file = paste(datapath,"textfiles/Em_output_data_temp_loc",loc,"_",scenarios[scen],"_mem",mem,"_0_to_1MyrAP_cjrw.txt",sep=""), append = FALSE, sep = " ", col.names = TRUE, row.names = FALSE, quote = FALSE)
      
    }
    
  }
  
}

# Visualise

ylabels = c("-10", "", "-5", "", "0", "", "5", "", "10")

# Do this within 2 loops, locations and scenarios, so end up with an image for every location and every scenario (4*4 = 16)

for (loc in 1:nlocations_all) {
  
  for (scen in 1:nscenarios) {
    
    png(file=paste(plotspath,"emul_anom_temp_allmems_loc_",loc,"_",scenarios[scen],".png", sep = ""), width=3000, height=800, res=300)
    
    par(fig=c(lb,rb,(bb),(bb+ht)), mar=c(2,4.5,0.5,3), pty="m", mgp=c(2,0.5,0), las=1, lwd=lns)
    
    plot(times, data_loc_anom[,loc,scen,1], type="l", col="grey80", cex=lns, xlab="", ylab="", xlim=c(1, 1001), ylim=c(-10, 10), xaxt="n", yaxt="n", xaxs="i", yaxs="i", axes=FALSE)
    
    for (mem in 1:nmembers) {
      lines(times, data_loc_anom[,loc,scen,mem], type="l", col="grey80", lwd=lns) # Plot each member for each scenario
    }
    
    lines(times, data_loc_anom_mean[,loc,scen], type="l", col="black", lwd=lns) # Then plot mean of all members for each scenario
    
    axis(1, at = seq(1, 1001, by = 100), labels=xlabels, tck=0.01, lwd=lns, cex.axis=fs)
    axis(2, at = seq(-10, 10, by = 2.5), labels=ylabels, tck=0.01, lwd=lns, cex.axis=fs)
    par(las=0, xpd=TRUE,lwd=lns)
    mtext("Temperature", side=2, line=3.5, font=1, cex=fs)
    mtext("anomaly (degC)", side=2, line=2, font=1, cex=fs)
    par(las=1)
    dev.off()
    
  }
  
}