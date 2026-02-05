###################################################################################################
## USE TWO EMULATORS TO PREDICT PAST TEMP FOR 800-0 kyr BP AT VARIOUS SITES #######################
## modice+tdab emulator (gl) AND modlowice emulator (ig), calibrated on temp ######################
## Using palaeo-proxy CO2 data [Luthi et al 2008] #################################################
## For Pleistocene paper 2020-02-03 ###############################################################
###################################################################################################

## CW's version 7 of original palaeo-emulator, Which is the same as version 6 but also writes out global absolutes and anomalies as netCDF.  Also adds in
## 5 more sensitivity experiments, which are all forcings without X
## Working (as of 8/11/22)

.libPaths(c("C:/Users/cw18831/OneDrive - University of Bristol/Documents/R/win-library/4.1", .libPaths()))

# Need to run this once the first time using the emulator:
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

par_orig = par()

## Load and calibrate emulator #########################################################################################

print("Loading emulator")

source('C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Emulator/2015_Bristol_5D_v001/R/Loading/Emul_in_modice_tdab_+_modlowice_LT2000ppm_optd_on_Temp_sim_Temp_cjrw.R')

## Set up #########################################################################################

forcings_included <- c("F", "Fo", "Foo", "Foew", "Fc", "Fs", "Fcs", "Focs", "Foepc", "Foeps", "Eoepi", "Eoepc", "Eoeic", "Eopic", "Eepic")

for (expt in 1:15){         # CW: Begin sensitivity experiment loop
  
print(expt)
print(forcings_included[expt])
  
## CW: Create switch for figures, which = 1 for Focs (i.e. produce figures) and 0 for the others (i.e. don't produce figures).
## This is no longer needed, because it is now done (for Focs only, again) further down, just before figures are created
#  savefigs = 0

#forcings_included = "F"    # CW: This is a straight line set to PI values i.e. no forcing, just to test the code

#forcings_included = "Fo"   # CW: Orbital forcings only (eccentricity, obliquity and precession)
#forcings_included = "Foo"  # CW: Obliquity forcing only
#forcings_included = "Foew" # CW: Eccentricity and precession forcing only
#forcings_included = "Fc"   # CW: CO2 forcing only
#forcings_included = "Fs"   # CW: Sea level/ice volume forcing only
#forcings_included = "Fcs"  # CW: CO2 and sea level forcing only
#forcings_included = "Focs"  # CW: This is Nat's original version, i.e. all forcings combination

#forcings_included = "Foepc"  # CW: This is CW's new sensitivity experiment: orbital forcings (eccentricity, obliquity and precession) + CO2
#forcings_included = "Foeps"  # CW: This is CW's new sensitivity experiment: orbital forcings (eccentricity, obliquity and precession) + sea level/ice volume

# CW: New new sensitivity experiments, where one element is removed (which = held constant) from all forcings experiment
# So if obliquity = o, eccentricity = e, precession = p, ice = i and co2 = c, then E = everything constant (i.e. the same as F), and Eoepic = everything
# varying (i.e. the same as Focs).  Then do 
#  Eoepi (i.e. everything varying except CO2, which is constant)
#  Eoepc (i.e. everything varying except ice, which is constant)
#  Eoeic (i.e. everything varying except precession, which is constant)
#  Eopic (i.e. everything varying except eccentricity, which is constant)
#  Eepic (i.e. everything varying except obliquity, which is constant)

# CW: in all of the above, for the Rnum* input files these only want to have varying ice when ice varies.  When ice is constant, keep these constant (as 1)

# CW: Don't actually think this section is necessary, because only other place exp_name is used is in a commented out, figure-producing part

#exp_name = expression(paste(bold("F")))       # CW: Test

#exp_name = expression(paste(bold("F"[O])))    # CW: Orbital only
#exp_name = expression(paste(bold("F"[Oo])))   # CW: Obliquity only
#exp_name = expression(paste(bold("F"[Oew])))  # CW: Eccentricity/precession only
#exp_name = expression(paste(bold("F"[C])))    # CW: CO2 only
#exp_name = expression(paste(bold("F"[S])))    # CW: Sea level only
#exp_name = "CS"                               # CW: CO2/sea level only
#exp_name = "OCS"                               # CW: All forcing combination

#exp_name = expression(paste(bold("F"[Oepc])))  # CW: Orbital + CO2
#exp_name = expression(paste(bold("F"[Oepp])))  # CW: Orbital + sea level

# Load data

print("Loading input data for emulator")

source(paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Emulator/2015_Bristol_5D_v001/Data/2018-08-01 Final report/Import_forcing_paleodata_",forcings_included[expt],"_800kyr_BP_cjrw.R", sep=""))
source(paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Emulator/2015_Bristol_5D_v001/Data/2018-08-01 Final report/Import_Rnum_paleodata_",forcings_included[expt],"_800kyr_BP_cjrw.R", sep=""))

source('C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Emulator/2015_Bristol_5D_v001/Data/Data - Climate NC/Tdst_temp_mm_1_5m_cjrw.R')
source('C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Emulator/2015_Bristol_5D_v001/Data/Data - Climate NC/Tdst_temp_mm_uo_cjrw.R')

source(paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Emulator/2015_Bristol_5D_v001/Data/2018-08-01 Final report/GSL_CGSLM_120kyr_BP_cjrw.R", sep=""))

source(paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Emulator/2015_Bristol_5D_v001/Data/2018-08-01 Final report/Import_insol_Laskar_jul_65N_800kyr_BP_cjrw.R", sep=""))


times = matrix(seq(-799, 0, 1))

K = 273.15


# Run emulator with LGM conditions

print("Running emulator")
Sys.time()
check1 = Sys.time()

paleoclimate_LGM_time = times[which(times == -21)]
paleoclimate_LGM_pos = which(times == -21)

model_input_lgm = matrix(rep(1,5),c(1,5),dimnames = list(NULL, colnames(model_input_paleodata_800kyr_BP)))
model_input_lgm[1] = model_input_paleodata_800kyr_BP[paleoclimate_LGM_pos,1] # CO2 (190.9) at -20.96 kyr [Bereiter et al 2014]
model_input_lgm[2] = model_input_paleodata_800kyr_BP[paleoclimate_LGM_pos,2] # Orbital (22.96) at -21 kyr [Laskar et al 2004]
model_input_lgm[3] = model_input_paleodata_800kyr_BP[paleoclimate_LGM_pos,3] # Orbital (0.017037) at -21 kyr [Laskar et al 2004]
model_input_lgm[4] = model_input_paleodata_800kyr_BP[paleoclimate_LGM_pos,4] # Orbital (-0.008031) at -21 kyr [Laskar et al 2004]
model_input_lgm[5] = model_input_paleodata_800kyr_BP[paleoclimate_LGM_pos,5] #c(-129.481) # GSL at -21 kyr [Spratt + Lisiecki]


Scenario_paleodata <- data.frame(model_input_paleodata_800kyr_BP)
Rnum_rcp <- data.frame(data_input_Rnum_paleodata_800kyr_BP)

Scenario_lgm <- data.frame(model_input_lgm)



# set CO2 to be log (natural) of CO2
Scenario_paleodata[,1] = log(Scenario_paleodata[,1])

Scenario_lgm[1] = log(Scenario_lgm[1])


# rescaled to make it compatible with the 'X' used to calibrate the emulator

XScenario_paleodata <- sweep(Scenario_paleodata,  2, attr(X_all, "scaled:center"), '-')

XScenario_paleodata <- sweep(XScenario_paleodata, 2, attr(X_all, "scaled:scale"), '/')

XScenario_lgm <- sweep(Scenario_lgm,  2, attr(X_all, "scaled:center"), '-')

XScenario_lgm <- sweep(XScenario_lgm, 2, attr(X_all, "scaled:scale"), '/')


## Run emulator using input data for last 800 kyr #################################################

# run emulator (feed every row of XScenario into emulator, put this in a list, 
# and repack this into an array.

OUT_gl_paleodata = lapply(seq(nrow(XScenario_paleodata)), function(i) pe_p((XScenario_paleodata[i,, drop=FALSE]) , E_gl ) )

OUT_ig_paleodata = lapply(seq(nrow(XScenario_paleodata)), function(i) pe_p((XScenario_paleodata[i,, drop=FALSE]) , E_ig ) )

OUT_gl_lgm = lapply(seq(nrow(XScenario_lgm)), function(i) pe_p((XScenario_lgm[i,, drop=FALSE]) , E_gl ) )

#rm(list=ls()[(ls() %in% c('E_gl', 'E_ig'))]) # CW: Not entirely sure why these are being removed (other than to save space), but this needs to be commented out when running all sensitivity experiments together


# extract mean and variance

scenario_means_gl_paleodata_anom <- simplify2array( lapply(OUT_gl_paleodata, function(i) i$mean))

scenario_means_ig_paleodata_anom <- simplify2array( lapply(OUT_ig_paleodata, function(i) i$mean))

scenario_var_gl_paleodata_anom <- simplify2array( lapply(OUT_gl_paleodata, function(i) i$var))

scenario_var_ig_paleodata_anom <- simplify2array( lapply(OUT_ig_paleodata, function(i) i$var))

scenario_means_gl_lgm_anom <- simplify2array( lapply(OUT_gl_lgm, function(i) i$mean))

rm(list=ls()[(ls() %in% c('OUT_gl_paleodata'))])
rm(list=ls()[(ls() %in% c('OUT_ig_paleodata'))])


# attach times as an attribute

attr(scenario_means_gl_paleodata_anom, 'times') <- times

attr(scenario_means_ig_paleodata_anom, 'times') <- times

attr(scenario_var_gl_paleodata_anom, 'times') <- times

attr(scenario_var_ig_paleodata_anom, 'times') <- times


# Extract data depending on glacial state to create full timeseries

glacial_state_paleodata = array(0,c(length(Scenario_paleodata[,1]),1))

for (n in 1:length(Scenario_paleodata[,1])){
  if (Scenario_paleodata[n,5] < 0){ # GLACIAL
    glacial_state_paleodata[n,1] = 0
  } else { # INTERGLACIAL
    glacial_state_paleodata[n,1] = 1
  }
}


scenario_means_paleodata_anom = array(0,c(dim(scenario_means_gl_paleodata_anom)[1],dim(scenario_means_gl_paleodata_anom)[2],dim(scenario_means_gl_paleodata_anom)[3]))

scenario_var_paleodata_anom = array(0,c(dim(scenario_var_gl_paleodata_anom)[1],dim(scenario_var_gl_paleodata_anom)[2],dim(scenario_var_gl_paleodata_anom)[3]))

for (n in 1:dim(scenario_means_gl_paleodata_anom)[3]){
  if (glacial_state_paleodata[n,1] == 0){ # GLACIAL
    #  message(n, " Glacial")
    scenario_means_paleodata_anom[,,n] = scenario_means_gl_paleodata_anom[,,n]
    scenario_var_paleodata_anom[,,n] = scenario_var_gl_paleodata_anom[,,n]
  } else { # INTERGLACIAL
    #  message(n, " Interglacial")
    scenario_means_paleodata_anom[,,n] = scenario_means_ig_paleodata_anom[,,n]
    scenario_var_paleodata_anom[,,n] = scenario_var_ig_paleodata_anom[,,n]
  }
}

#rm(list=ls()[(ls() %in% c('scenario_means_gl_paleodata_anom', 'scenario_means_ig_paleodata_anom', 'scenario_var_gl_paleodata_anom', 'scenario_var_ig_paleodata_anom'))])

# CW: For unknown reasons, possibly because of the removal line (123) or possibly because of call to Emulator_remove_vars2.R, various colour bars need to be sourced again
# as otherwise it does not recognise bwr function

source('C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Emulator/2015_Bristol_5D_v001/R/col_parula.R')
source('C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Emulator/2015_Bristol_5D_v001/R/col_bwr.R')
source('C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Emulator/2015_Bristol_5D_v001/R/col_wr.R')

col_bwr = rgb(bwr(20))

#image.plot(scenario_means_paleodata_anom[,,1]-scenario_var_gl_paleodata_anom[,,1],zlim=c(-0.1,0.1))
#image.plot(scenario_means_paleodata_anom[,,1]-scenario_means_ig_paleodata_anom[,,1],zlim=c(-0.1,0.1))

#image.plot(scenario_var_paleodata_anom[,,1]-scenario_var_gl_paleodata_anom[,,1],zlim=c(-0.1,0.1))
#image.plot(scenario_var_paleodata_anom[,,1]-scenario_means_ig_paleodata_anom[,,1],zlim=c(-0.1,0.1))


# Use pythag. to calculate eccentricity value (hypotenuse)

model_input_paleodata_800kyr_BP_ep = model_input_paleodata_800kyr_BP
colnames(model_input_paleodata_800kyr_BP_ep, do.NULL = TRUE, prefix = "col")
colnames(model_input_paleodata_800kyr_BP_ep) = c("co2","obliquity","eccentricity","l. of perihelion","ice")

for (i in 1:length(model_input_paleodata_800kyr_BP_ep[,1])) {
  model_input_paleodata_800kyr_BP_ep[i,3] = sqrt((model_input_paleodata_800kyr_BP[i,3]^2) + (model_input_paleodata_800kyr_BP[i,4]^2)) # Calculate Ecc
  model_input_paleodata_800kyr_BP_ep[i,4] = atan2(model_input_paleodata_800kyr_BP[i,3]*pi/180,model_input_paleodata_800kyr_BP[i,4]*pi/180) # Calculate Per
  model_input_paleodata_800kyr_BP_ep[i,4] = model_input_paleodata_800kyr_BP_ep[i,4]*180/pi
}

for (i in 1:length(model_input_paleodata_800kyr_BP_ep[,1])) {
  if (model_input_paleodata_800kyr_BP_ep[i,4] < 0) {
    model_input_paleodata_800kyr_BP_ep[i,4] = model_input_paleodata_800kyr_BP_ep[i,4] + 360; # Correct Per to be between 0 and 360 (from -180 to 180)
  }
}



## Format results from emulator #####################################################################

# Convert SAT to Deg C

model_output_tdst = model_output_tdst - K


# Calculate true global mean annual temperature evolution for next 200 kyr ------------------------
# i.e grid box area weighted mean

nx = 96 # lon
ny = 73 # lat
nx2 = nx/2
ne = length(times) # timeslice exps
nc = 5 # control exps

lons <- array(0:(nx-1))*3.75 # lons for atmospheric data
lons[1:(nx+1)] <- c(lons[(nx2+1):nx]-360,lons[1:nx2],lons[nx2+1]) # lons for atmospheric data

lats <- array(0:(ny-1))*2.5-90 # lats for atmospheric data


lons_o <- array(0:(288-1))*1.25 # lons for ocean data
lons_o[1:(288+1)] <- c(lons_o[(144+1):288]-360,lons_o[1:144],lons_o[144+1]) # lons for ocean data

lats_o <- array(0:(144-1))*1.25-89.375 # lats for ocean data (not wrong was round!)


gb_lat_length = 2.5 # degrees
gb_lat_length_pole = gb_lat_length/2 # degrees
gb_lon_length = 3.75 # degrees

lats_true = array(0,c((ny+1),1))
lats_true[1,] = lats[1];
lats_true[ny+1,] = lats[ny];
lats_true[2,] = lats_true[1,]+gb_lat_length_pole;
lats_true[ny,] = lats_true[ny+1,]-gb_lat_length_pole;


for (ncol in 3:(ny-1)){
  lats_true[ncol,] = lats_true[ncol-1,]+gb_lat_length;
}


lons_true = array(0,c((nx+2),1))
lons_true[1,] = lons[1];
lons_true[2,] = lons[1]+(gb_lon_length/2);
lons_true[nx+2,] = lons[nx+1];
lons_true[nx+1,] = lons[nx+1]-(gb_lon_length/2);

for (nrow in 3:nx){
  lons_true[nrow,] = lons_true[nrow-1,]+gb_lon_length;
}


# Convert latitude and longitude to radians

lats_true_rad = lats_true*(pi/180);

lons_true_rad = lons_true*(pi/180);


# Calculate grid box areas manually

gb_area_manual_split = array(0,c((nx+1),ny))
gb_area_manual = array(0,c(nx,ny))

for (ncol in 1:ny){
  for (nrow in 1:nx+1){
    gb_area_manual_split[nrow,ncol] = abs(sin(lats_true_rad[ncol,])-sin(lats_true_rad[ncol+1,]))*abs(lons_true_rad[nrow,]-lons_true_rad[nrow+1,])/(4*pi)
  }
}

gb_area_manual_split[1,] = gb_area_manual_split[(nx+1),]

gb_area_manual_total = sum(sum(gb_area_manual_split))

gb_area_manual[1,] = gb_area_manual_split[1,]+gb_area_manual_split[nx+1,]
gb_area_manual[2:nx,] = gb_area_manual_split[2:nx,]


# Calculate true global mean annual temperature (anom compared to tdstb)

my_tim_paleodata_e_truemean = array(0,c(ne,1))

my_tim_lgm_e_truemean = array(0,c(ne,1))

for (y in 1:ne){
  my_tim_paleodata_e_truemean[y,] = sum(sum((scenario_means_paleodata_anom[,,y]*gb_area_manual[,])))
}

my_tim_lgm_e_truemean = sum(sum((scenario_means_gl_lgm_anom[,,1]*gb_area_manual[,])))

my_tim_tdstb_e_truemean = sum(sum((model_output_tdst[,,1]*gb_area_manual[,])))


# Calculate non-weighted global mean annual temperature (anom compared to tdstb)

my_tim_paleodata_e_mean = apply(scenario_means_paleodata_anom, c(3), mean)


# Convert data to correct format for mapping
# CW: This changes array to be firstly Eurocentric (i.e. Europe/Africa in the middle) and secondly to be slightly larger (hence "big") in longitudes/rows (97 instead of 96)
# This is where the anomalies come from, so need to use "big" arrays

scenario_means_paleodata_big_anom = array(0,c((nx+1),ny,ne))
for (y in c(1:ne))
  for (x in c(1:ny))
    scenario_means_paleodata_big_anom[1:(nx+1),x,y] = c(scenario_means_paleodata_anom[(nx2+1):nx,x,y],scenario_means_paleodata_anom[1:nx2,x,y],scenario_means_paleodata_anom[(nx2+1),x,y])

scenario_means_lgm_big_anom = array(0,c((nx+1),ny,1))
for (y in c(1:1))
  for (x in c(1:ny))
    scenario_means_lgm_big_anom[1:(nx+1),x,y] = c(scenario_means_gl_lgm_anom[(nx2+1):nx,x,y],scenario_means_gl_lgm_anom[1:nx2,x,y],scenario_means_gl_lgm_anom[(nx2+1),x,y])


model_output_tdst_big = array(0,c((nx+1),ny,nc))
for (y in c(1:nc))
  for (x in c(1:ny))
    model_output_tdst_big[1:(nx+1),x,y] = c(model_output_tdst[(nx2+1):nx,x,y],model_output_tdst[1:nx2,x,y],model_output_tdst[(nx2+1),x,y])

model_output_tdst_SST_big = array(0,c((288+1),144,nc))
for (y in c(1:nc))
  for (x in c(1:144))
    model_output_tdst_SST_big[1:(288+1),x,y] = c(model_output_tdst_SST[(144+1):288,x,y],model_output_tdst_SST[1:144,x,y],model_output_tdst_SST[(144+1),x,y])

model_output_modice_tdab_big = array(0,c((nx+1),ny,dim(model_input_modice_tdab)[1]))
for (y in c(1:dim(model_input_modice_tdab)[1]))
  for (x in c(1:ny))
    model_output_modice_tdab_big[1:(nx+1),x,y] = c(model_output_modice_tdab[(nx2+1):nx,x,y],model_output_modice_tdab[1:nx2,x,y],model_output_modice_tdab[(nx2+1),x,y])


scenario_var_paleodata_big_anom = array(0,c((nx+1),ny,ne))
for (y in c(1:ne))
  for (x in c(1:ny))
    scenario_var_paleodata_big_anom[1:(nx+1),x,y] = c(scenario_var_paleodata_anom[(nx2+1):nx,x,y],scenario_var_paleodata_anom[1:nx2,x,y],scenario_var_paleodata_anom[(nx2+1),x,y])


# Calculate actual global annual temperature (add pre-industrial back on) ------------------------
# CW: Emulator works with anomalies, not absolutes i.e. GCM data going into emulator = anomalies, so direct output = anomalies.  If absolutes are wanted from emulator, need to take
# first value from GCM (of which there are 5 values, where 1st = PI) and add this back on.  As it says below, need to use "big" arrays for both emulatted anomalies and GCM

scenario_means_paleodata_orig = array(0,c(nx,ny,ne))
scenario_means_lgm_orig = array(0,c(nx,ny,1))

scenario_means_paleodata_orig_big = array(0,c((nx+1),ny,ne))
scenario_means_lgm_orig_big = array(0,c((nx+1),ny,1))

# CW: If wanting to extract proxy locations from emulated data, need to use "big" arrays

for (e in c(1:ne)){
  scenario_means_paleodata_orig[,,e] = scenario_means_paleodata_anom[,,e]+model_output_tdst[,,1]
}

for (e in c(1:ne)){
  scenario_means_paleodata_orig_big[,,e] = scenario_means_paleodata_big_anom[,,e]+model_output_tdst_big[,,1]
}

scenario_means_lgm_orig_big[,,1] = scenario_means_lgm_big_anom[,,1]+model_output_tdst_big[,,1]

# Select GCM reproduction of LGM temperature anomaly compared to tdstb ----------

tdab_exps_count = (seq(1, Exp_num_tdab))-1
tdab_LGM_time = tdab_exps_count[which(tdab_exps_count == 21)]
tdab_LGM_pos = tdab_exps[which(tdab_exps_count == 21)]

model_output_tdab_lgm_big_anom = model_output_modice_tdab_big[,,tdab_LGM_pos]



# Calculate individual timeslice maps for emulated experiments anomaly compared to tdstb ----------
# (800-0 kyr BP)

timeslices = array(c(800,782,700,300,1))

plot_timeslices_paleodata = array(0,c((nx+1),ny,length(timeslices)))


for (i in 1:length(timeslices)){
  plot_timeslices_paleodata[,,i] = scenario_means_paleodata_big_anom[,,timeslices[i]]
}



# Timeslices at 0, 18, 100, 500, 799kyr BP
# SLR (m) is 0, -130, 42, 44, 105 m

nam_timeslice = c(0, 18, 100, 500, 799)
nam_SLR = c(0, -130, 42, 44, 105)

plot_timeslices_paleodata_mod = plot_timeslices_paleodata

for (n in 1:length(plot_timeslices_paleodata)){
  if (plot_timeslices_paleodata[n] < -20){
    plot_timeslices_paleodata_mod[n] = -20
  } else {
  }
  if (plot_timeslices_paleodata[n] > 20){
    plot_timeslices_paleodata_mod[n] = 20
  } else {
  }
}


col_bwr = rgb(bwr(20))

i_order = c(1, 2, 3, 4)
labels_plot = c("<-20","-16","-12","-8","-4","0","4","8","12","16",">20")

#for (i in 1:length(timeslices)){
  #png(file=paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output/Plots/Other\\SAT\\Mp_em_SAT_rcp8.5_upd_",i_order[i],"_SLR",nam_SLR[i],"m_",nam_timeslice[i],"kyrAP.png", sep=""),width=1000,height=600)
  #image.plot(lons, lats, plot_timeslices_paleodata_mod[,c(73:1),i], zlim=c(-20,20), col=col_bwr, xlab="", ylab="", main=paste("Upd RCP8.5 SAT anomaly at ",nam_timeslice[i]," kyr AP (SLR ",nam_SLR[i]," m)", sep=""),
  #           axis.args=list(at=seq(-20, 20, 4),labels=labels_plot,cex.axis=1), 
  #           legend.args=list(text='', side=4, font=4, line=2.5, cex=0.8))
  #map(add=T, interior=F, col="black")
  #dev.off()
#}


timeslices_tdab = array(c(61, 65, 68, 115, 101, 91, 79, 117))

nam_timeslice_tdab = c(0, 4, 7, 92, 58, 38, 18, 100)
nam_SLR_tdab = c(0, -0.2, -9.5, -54.2, -88.9, -103.7, -123.8, -41)

model_output_modice_tdab_big_mod = model_output_modice_tdab_big

for (n in 1:length(model_output_modice_tdab_big)){
  if (model_output_modice_tdab_big[n] < -20){
    model_output_modice_tdab_big_mod[n] = -20
  } else {
  }
  if (model_output_modice_tdab_big[n] > 20){
    model_output_modice_tdab_big_mod[n] = 20
  } else {
  }
}


i_order_tdab = c(8, 9, 10, 12, 13, 14, 15, 11)

#for (i in 1:length(timeslices_tdab)){
  #png(file=paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output/Plots/Other\\SAT\\Mp_tdab_SAT_",i_order_tdab[i],"_SLR",nam_SLR_tdab[i],"m_",nam_timeslice_tdab[i],"kyrBP.png", sep=""),width=1000,height=600)
  #image.plot(lons, lats, model_output_modice_tdab_big_mod[,c(73:1),timeslices_tdab[i]], zlim=c(-20,20), col=col_bwr, xlab="", ylab="", main=paste("tdab SAT anomaly at ",nam_timeslice_tdab[i]," kyr BP (SLR ",nam_SLR_tdab[i]," m)", sep=""),
  #           axis.args=list(at=seq(-20, 20, 4),labels=labels_plot,cex.axis=1), 
  #           legend.args=list(text='', side=4, font=4, line=2.5, cex=0.8))
  #map(add=T, interior=F, col="black")
  #dev.off()
#}


# Timeslices every kyr

col_bwr = rgb(bwr(20))

num = sprintf("%04d",1:length(times))
  
for (i in 1:length(times)){
  #png(file=paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output/Plots/Other\\SAT\\gif\\",num[i],".png", sep=""),width=500,height=300)
  #image.plot(lons, lats, scenario_means_rcp45_big_anom[,c(73:1),i], zlim=c(-20,20), col=col_bwr, xlab="", ylab="", main=paste("Upd RCP4.5 SAT anomaly at ",(i-1)," kyr AP (SLR ",model_input_rcp45_800kyr_BP[i,5]," m)", sep=""),
   #          axis.args=list(at=seq(-20, 20, 4),labels=seq(-20, 20, 4),cex.axis=1), 
    #         legend.args=list(text='', side=4, font=4, line=2.5, cex=0.8))
  #map(add=T, interior=F, col="black")
  #dev.off()
}

# CW: Write out netcdf of global anomalies and absolutes #################################################################################################

print("Writing out global absolutes")

# define global attributes
nc_institution = "University of Bristol, 2022"
nc_datasource = "Climate emulator"

nc_title = "2m air temperature"
nc_file_name <- paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output/Data/Global/Em_output_data_temp_absolutes_",forcings_included[expt],"_Global_0.8_to_0MyrBP.nc", sep="")

# define dimensions
lon_dim <- ncdim_def("longitude","degrees_east",as.double(lons))
lat_dim <- ncdim_def("latitude","degrees_north",as.double(rev(lats))) # CW: Need to reverse the latitudes, as otherwise data are upside down
time_dim <- ncdim_def("time","",as.double(times))

# define variables
miss_value <- 2e20
nc_var_name <- "SAT"
nc_var_unit <- "degC"
nc_var_lname <- "2m air temperature"

# create variable and ncdf file with first variable so dimensions are set
var_def <- ncvar_def(nc_var_name,nc_var_unit,list(lon_dim,lat_dim,time_dim),miss_value,nc_var_lname,prec="double")
nc_file <- nc_create(nc_file_name,list(var_def))

# define data to save
data_to_save = scenario_means_paleodata_orig_big[,,]

# add data to variable in ncdf file
ncvar_put(nc_file,var_def,data_to_save)

# put additional attributes into dimension and data variables
ncatt_put(nc_file,"longitude","axis","X")
ncatt_put(nc_file,"latitude","axis","Y")
ncatt_put(nc_file,"time","axis","T")

# add global attributes
ncatt_put(nc_file,0,"title",nc_title)
ncatt_put(nc_file,0,"institution",nc_institution)
ncatt_put(nc_file,0,"source",nc_datasource)

# close the file, writing data to disk
nc_close(nc_file)

print("Writing out global anomalies")

# define global attributes
nc_institution = "University of Bristol, 2022"
nc_datasource = "Climate emulator"

nc_title = "2m air temperature"
nc_file_name <- paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output/Data/Global/Em_output_data_temp_anomalies_",forcings_included[expt],"_Global_0.8_to_0MyrBP.nc", sep="")

# define dimensions
lon_dim <- ncdim_def("longitude","degrees_east",as.double(lons))
lat_dim <- ncdim_def("latitude","degrees_north",as.double(lats))
time_dim <- ncdim_def("time","",as.double(times))

# define variables
miss_value <- 2e20
nc_var_name <- "SAT"
nc_var_unit <- "degC"
nc_var_lname <- "2m air temperature"

# create variable and ncdf file with first variable so dimensions are set
var_def <- ncvar_def(nc_var_name,nc_var_unit,list(lon_dim,lat_dim,time_dim),miss_value,nc_var_lname,prec="double")
nc_file <- nc_create(nc_file_name,list(var_def))

# define data to save
data_to_save = scenario_means_paleodata_big_anom[,,]

# add data to variable in ncdf file
ncvar_put(nc_file,var_def,data_to_save)

# put additional attributes into dimension and data variables
ncatt_put(nc_file,"longitude","axis","X")
ncatt_put(nc_file,"latitude","axis","Y")
ncatt_put(nc_file,"time","axis","T")

# add global attributes
ncatt_put(nc_file,0,"title",nc_title)
ncatt_put(nc_file,0,"institution",nc_institution)
ncatt_put(nc_file,0,"source",nc_datasource)

# close the file, writing data to disk
nc_close(nc_file)

##########################################################################################################################################################

# Extract emulated climate for each site ----------------------------------------------------------------------------

# ODP-982, North Atlantic (lat=57.8, lon=-15.9) -----------------------------------------------------------
# Equivalent lat GB=57.5, #14, lon GB=-15, #45 (#37 = 0 lat, #49 = 0 lon)

lats_ODP982 = 14
lons_ODP982 = 45

# Extract site data

my_tim_anom_ODP982_paleodata_e = matrix(scenario_means_paleodata_big_anom[lons_ODP982,lats_ODP982,])  # CW: These are the anomalies coming out of the emulator, using "big" array

my_var_anom_ODP982_paleodata_e = scenario_var_paleodata_big_anom[lons_ODP982,lats_ODP982,]            # CW: These are the variability coming out of the emulator, using "big" array

my_tim_means_ODP982_paleodata_e = matrix(scenario_means_paleodata_orig_big[lons_ODP982,lats_ODP982,]) # CW: These are the absolutes, calculated above as anomalies + PI, using "big" array

my_tim_pi_ODP982_paleodata_e = matrix(model_output_tdst[lons_ODP982,lats_ODP982,])                    # CW: These are the GCM values (where ,1 = PI), using original array

my_tim_pi_ODP982_paleodata_e_big = matrix(model_output_tdst_big[lons_ODP982,lats_ODP982,])            # CW: These are the GCM values (where ,1 = PI), using "big" array

# Using "big" array, my_tim_means* = my_time_anom* + my_tim_pi_*_big i.e. absolutes = anomalies from big array + PI from big array

# ODP-722, Arabian Sea (lat=16.6, lon=59.8) -----------------------------------------------------------
# Equivalent lat GB=17.5, #30, lon GB=60, #65 (#37 = 0 lat, #49 = 0 lon)

lats_ODP722 = 30
lons_ODP722 = 65

# Extract site data

my_tim_anom_ODP722_paleodata_e = matrix(scenario_means_paleodata_big_anom[lons_ODP722,lats_ODP722,])

my_var_anom_ODP722_paleodata_e = scenario_var_paleodata_big_anom[lons_ODP722,lats_ODP722,]

my_tim_means_ODP722_paleodata_e = matrix(scenario_means_paleodata_orig_big[lons_ODP722,lats_ODP722,]) # CW: These are the absolutes, calculated above as anomalies + PI, using "big" array

my_tim_pi_ODP722_paleodata_e_big = matrix(model_output_tdst_big[lons_ODP722,lats_ODP722,])            # CW: These are the GCM values (where ,1 = PI), using "big" array

# ODP-1143, South China Sea (lat=9.4, lon=113.3) -----------------------------------------------------------
# Equivalent lat GB=10, #33, lon GB=112.5, #79 (#37 = 0 lat, #49 = 0 lon)

lats_ODP1143 = 33
lons_ODP1143 = 79

# Extract site data

my_tim_anom_ODP1143_paleodata_e = matrix(scenario_means_paleodata_big_anom[lons_ODP1143,lats_ODP1143,])

my_var_anom_ODP1143_paleodata_e = scenario_var_paleodata_big_anom[lons_ODP1143,lats_ODP1143,]

my_tim_means_ODP1143_paleodata_e = matrix(scenario_means_paleodata_orig_big[lons_ODP1143,lats_ODP1143,]) # CW: These are the absolutes, calculated above as anomalies + PI, using "big" array

my_tim_pi_ODP1143_paleodata_e_big = matrix(model_output_tdst_big[lons_ODP1143,lats_ODP1143,])            # CW: These are the GCM values (where ,1 = PI), using "big" array

# ODP-846, Equatorial East Pacific (lat=-3.1, lon=-90.07) -----------------------------------------------------------
# Equivalent lat GB=-2.5, #38, lon GB=-90, #25 (#37 = 0 lat, #49 = 0 lon)

lats_ODP846 = 38
lons_ODP846 = 25
  
# Extract site data

my_tim_anom_ODP846_paleodata_e = matrix(scenario_means_paleodata_big_anom[lons_ODP846,lats_ODP846,])

my_var_anom_ODP846_paleodata_e = scenario_var_paleodata_big_anom[lons_ODP846,lats_ODP846,]

my_tim_means_ODP846_paleodata_e = matrix(scenario_means_paleodata_orig_big[lons_ODP846,lats_ODP846,]) # CW: These are the absolutes, calculated above as anomalies + PI, using "big" array

my_tim_pi_ODP846_paleodata_e_big = matrix(model_output_tdst_big[lons_ODP846,lats_ODP846,])            # CW: These are the GCM values (where ,1 = PI), using "big" array

# ODP-1090, Central Subantarctic (lat=-42.9, lon=8.9) -----------------------------------------------------------
# Equivalent lat GB=-42.5, #54, lon GB=7.5, #51 (#37 = 0 lat, #49 = 0 lon)

lats_ODP1090 = 54
lons_ODP1090 = 51

# Extract site data

my_tim_anom_ODP1090_paleodata_e = matrix(scenario_means_paleodata_big_anom[lons_ODP1090,lats_ODP1090,])

my_var_anom_ODP1090_paleodata_e = scenario_var_paleodata_big_anom[lons_ODP1090,lats_ODP1090,]

my_tim_means_ODP1090_paleodata_e = matrix(scenario_means_paleodata_orig_big[lons_ODP1090,lats_ODP1090,]) # CW: These are the absolutes, calculated above as anomalies + PI, using "big" array

my_tim_pi_ODP1090_paleodata_e_big = matrix(model_output_tdst_big[lons_ODP1090,lats_ODP1090,])            # CW: These are the GCM values (where ,1 = PI), using "big" array


# Dome C, Antarctica (lat=-75.1, lon=123.3) -----------------------------------------------------------
# Equivalent lat GB=-75, #67, lon GB=123.75, #82 (#37 = 0 lat, #49 = 0 lon)

lats_DomeC = 67
lons_DomeC = 82

# Extract site data

my_tim_anom_DomeC_paleodata_e = matrix(scenario_means_paleodata_big_anom[lons_DomeC,lats_DomeC,])

my_var_anom_DomeC_paleodata_e = scenario_var_paleodata_big_anom[lons_DomeC,lats_DomeC,]

my_tim_means_DomeC_paleodata_e = matrix(scenario_means_paleodata_orig_big[lons_DomeC,lats_DomeC,]) # CW: These are the absolutes, calculated above as anomalies + PI, using "big" array

my_tim_pi_DomeC_paleodata_e_big = matrix(model_output_tdst_big[lons_DomeC,lats_DomeC,])            # CW: These are the GCM values (where ,1 = PI), using "big" array


# Hulu Cave, China (lat=32.5, lon=119.2) -----------------------------------------------------------
# Equivalent lat GB=32.5, #24, lon GB=120, #81 (#37 = 0 lat, #49 = 0 lon)

lats_Hulu = 24
lons_Hulu = 81

# Extract site data

my_tim_anom_Sanbao_paleodata_e = matrix(scenario_means_paleodata_big_anom[lons_Hulu,lats_Hulu,])

my_var_anom_Sanbao_paleodata_e = scenario_var_paleodata_big_anom[lons_Hulu,lats_Hulu,]



# Sanbao Cave, China (lat=31.7, lon=110.4) -----------------------------------------------------------
# Equivalent lat GB=32.5, #24, lon GB=108.75, #78 (#37 = 0 lat, #49 = 0 lon)

lats_Sanbao = 24
lons_Sanbao = 78

# Extract site data

my_tim_anom_Sanbao_paleodata_e = matrix(scenario_means_paleodata_big_anom[lons_Sanbao,lats_Sanbao,])

my_var_anom_Sanbao_paleodata_e = scenario_var_paleodata_big_anom[lons_Sanbao,lats_Sanbao,]



# Dongge Cave, China (lat=25.3, lon=108.1) -----------------------------------------------------------
# Equivalent lat GB=25, #27, lon GB=108.75, #78 (#37 = 0 lat, #49 = 0 lon)

lats_Dongge = 25
lons_Dongge = 78

# Extract site data

my_tim_anom_Dongge_paleodata_e = matrix(scenario_means_paleodata_big_anom[lons_Dongge,lats_Dongge,])

my_var_anom_Dongge_paleodata_e = scenario_var_paleodata_big_anom[lons_Dongge,lats_Dongge,]


# Plot map showing all sites (emulated experiments anomaly compared to tdstb)

scenario_means_sites_paleodata_big = array(0,c((nx+1),ny,1))

scenario_means_sites_paleodata_big[lons_ODP982,lats_ODP982,1] = 20 # ODP-982, North Atlantic
scenario_means_sites_paleodata_big[lons_ODP722,lats_ODP722,1] = 20 # ODP-722, Arabian Sea
scenario_means_sites_paleodata_big[lons_ODP1143,lats_ODP1143,1] = 20 # ODP-1143, South China Sea
scenario_means_sites_paleodata_big[lons_ODP846,lats_ODP846,1] = 20 # ODP-846, Equatorial East Pacific
scenario_means_sites_paleodata_big[lons_ODP1090,lats_ODP1090,1] = 20 # ODP-1090, Central Subarctic
scenario_means_sites_paleodata_big[lons_DomeC,lats_DomeC,1] = 20 # Dome C
scenario_means_sites_paleodata_big[lons_Hulu,lats_Hulu,1] = 20 # Hulu, China
scenario_means_sites_paleodata_big[lons_Sanbao,lats_Sanbao,1] = 20 # Sanbao, China
scenario_means_sites_paleodata_big[lons_Dongge,lats_Dongge,1] = 20 # Dongge, China


image.plot(lons, lats, scenario_means_sites_paleodata_big[,c(73:1),1], zlim=c(-25,25), xlab="Longitude", ylab="Latitude", main="Sites")
map(add=T, interior=F, col="black")

print("Reading SST data")

# Read in proxy data and interpolate to 1 kyr intervals ----------------------------------------------------------------------------

# Read in SST data at ODP-982 for 800-0 kyr BP [Lawrence et al 2009]

source("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Emulator/2015_Bristol_5D_v001/Data/2018-08-01 Final report/Import_SST_ODP982_Lawrenceetal09_800kyr_BP_cjrw.R") # North Atlantic

data_interp = approx(data_SST_ODP982_Lawrenceetal09_800kyr_BP[,2],data_SST_ODP982_Lawrenceetal09_800kyr_BP[,3], xout=rev(times)) # Interpolate proxy data to 1 kyr resolution for calculating correlation coefficient
data_SST_ODP982_Lawrenceetal09_800kyr_BP_interp = array(c(data_interp[1]$x,data_interp[2]$y),c(length(rev(times)),2))

# plot(data_SST_ODP982_Lawrenceetal09_800kyr_BP[,2],data_SST_ODP982_Lawrenceetal09_800kyr_BP[,3], type="l")
# plot(data_SST_ODP982_Lawrenceetal09_800kyr_BP_interp[,1],data_SST_ODP982_Lawrenceetal09_800kyr_BP_interp[,2], type="l")


# Read in SST data at ODP-722 for 800-0 kyr BP [Herbert et al 2010]

source("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Emulator/2015_Bristol_5D_v001/Data/2018-08-01 Final report/Import_SST_ODP722_Herbertetal10_800kyr_BP_cjrw.R") # Arabian Sea

data_interp = approx(data_SST_ODP722_Herbertetal10_800kyr_BP[,2],data_SST_ODP722_Herbertetal10_800kyr_BP[,3], xout=rev(times)) # Interpolate proxy data to 1 kyr resolution for calculating correlation coefficient
data_SST_ODP722_Herbertetal10_800kyr_BP_interp = array(c(data_interp[1]$x,data_interp[2]$y),c(length(rev(times)),2))

# plot(data_SST_ODP722_Herbertetal10_800kyr_BP[,2],data_SST_ODP722_Herbertetal10_800kyr_BP[,3], type="l")
# plot(data_SST_ODP722_Herbertetal10_800kyr_BP_interp[,1],data_SST_ODP722_Herbertetal10_800kyr_BP_interp[,2], type="l")


# Read in SST data at ODP-1143 for 800-0 kyr BP [Li et al 2011]

source("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Emulator/2015_Bristol_5D_v001/Data/2018-08-01 Final report/Import_SST_ODP1143_Lietal11_800kyr_BP_cjrw.R") # South China Sea

data_interp = approx(data_SST_ODP1143_Lietal11_800kyr_BP[,2],data_SST_ODP1143_Lietal11_800kyr_BP[,3], xout=rev(times)) # Interpolate proxy data to 1 kyr resolution for calculating correlation coefficient
data_SST_ODP1143_Lietal11_800kyr_BP_interp = array(c(data_interp[1]$x,data_interp[2]$y),c(length(rev(times)),2))

# plot(data_SST_ODP1143_Lietal11_800kyr_BP[,2],data_SST_ODP1143_Lietal11_800kyr_BP[,3], type="l")
# plot(data_SST_ODP1143_Lietal11_800kyr_BP_interp[,1],data_SST_ODP1143_Lietal11_800kyr_BP_interp[,2], type="l")


# Read in SST data at ODP-846 for 800-0 kyr BP [Herbert et al 2010]

source("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Emulator/2015_Bristol_5D_v001/Data/2018-08-01 Final report/Import_SST_ODP846_Herbertetal10_800kyr_BP_cjrw.R") # Equatorial East Pacific

data_interp = approx(data_SST_ODP846_Herbertetal10_800kyr_BP[,2],data_SST_ODP846_Herbertetal10_800kyr_BP[,3], xout=rev(times)) # Interpolate proxy data to 1 kyr resolution for calculating correlation coefficient
data_SST_ODP846_Herbertetal10_800kyr_BP_interp = array(c(data_interp[1]$x,data_interp[2]$y),c(length(rev(times)),2))

# plot(data_SST_ODP846_Herbertetal10_800kyr_BP[,2],data_SST_ODP846_Herbertetal10_800kyr_BP[,3], type="l")
# plot(data_SST_ODP846_Herbertetal10_800kyr_BP_interp[,1],data_SST_ODP846_Herbertetal10_800kyr_BP_interp[,2], type="l")


# Read in SST data at ODP-1090 for 800-0 kyr BP [Martinez-Garcia et al 2010]

source("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Emulator/2015_Bristol_5D_v001/Data/2018-08-01 Final report/Import_SST_ODP1090_MartinezGarciaetal10_800kyr_BP_cjrw.R") # Central Subarctic

data_interp = approx(data_SST_ODP1090_MartinezGarciaetal10_800kyr_BP[,2],data_SST_ODP1090_MartinezGarciaetal10_800kyr_BP[,3], xout=rev(times)) # Interpolate proxy data to 1 kyr resolution for calculating correlation coefficient
data_SST_ODP1090_MartinezGarciaetal10_800kyr_BP_interp = array(c(data_interp[1]$x,data_interp[2]$y),c(length(rev(times)),2))

# plot(data_SST_ODP1090_MartinezGarciaetal10_800kyr_BP[,2],data_SST_ODP1090_MartinezGarciaetal10_800kyr_BP[,3], type="l")
# plot(data_SST_ODP1090_MartinezGarciaetal10_800kyr_BP_interp[,1],data_SST_ODP1090_MartinezGarciaetal10_800kyr_BP_interp[,2], type="l")


# Read in Deuterium temperature data at Dome C for 800-0 kyr BP [Jouzel et al 2007]
# This is already in anomaly space, so if absolute values are wanted they need to be calculated by adding first valid year (i.e. year 1) back onto anomalies

source("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Emulator/2015_Bristol_5D_v001/Data/2018-08-01 Final report/Import_D_Jouzeletal07_800kyr_BP_cjrw.R") # Dome C + EPICA

data_interp = approx(data_D_Jouzeletal07_800kyr_BP[,2],data_D_Jouzeletal07_800kyr_BP[,3], xout=rev(times)) # Interpolate proxy data to 1 kyr resolution for calculating correlation coefficient
data_D_Jouzeletal07_800kyr_BP_interp = array(c(data_interp[1]$x,data_interp[2]$y),c(length(rev(times)),2))

data_D_Jouzeletal07_800kyr_BP_interp_ab = array(c(data_interp[1]$x,data_interp[2]$y),c(length(rev(times)),2)) # Create another array identical to above
data_D_Jouzeletal07_800kyr_BP_interp_ab[,2] = data_D_Jouzeletal07_800kyr_BP_interp_ab[,2] + data_D_Jouzeletal07_800kyr_BP_interp_ab[2,2] # Add first valid year (2nd row) onto all anomalies

# plot(data_D_Jouzeletal07_800kyr_BP[,2],data_D_Jouzeletal07_800kyr_BP[,3], type="l")
# plot(data_D_Jouzeletal07_800kyr_BP_interp[,1],data_D_Jouzeletal07_800kyr_BP_interp[,2], type="l")


# Read in SST stack data for 800-0 kyr BP [Shakun et al 2015] #  CW: This doesn't appear to be used anywhere else?

source("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Emulator/2015_Bristol_5D_v001/Data/2018-08-01 Final report/Import_SST_stack_Shakunetal15_800kyr_BP_cjrw.R") # Global stack

data_interp = approx(data_SST_stack_Shakunetal15_800kyr_BP[,2],data_SST_stack_Shakunetal15_800kyr_BP[,3], xout=rev(times)) # Interpolate proxy data to 1 kyr resolution for calculating correlation coefficient
data_SST_stack_Shakunetal15_800kyr_BP_interp = array(c(data_interp[1]$x,data_interp[2]$y),c(length(rev(times)),2))

# plot(data_SST_stack_Shakunetal15_800kyr_BP[,2],data_SST_stack_Shakunetal15_800kyr_BP[,3], type="l")
# plot(data_SST_stack_Shakunetal15_800kyr_BP_interp[,1],data_SST_stack_Shakunetal15_800kyr_BP_interp[,2], type="l")

###############################################################################################################################################################

# CW: Save SST data - Need to do this, using interpolated SST data (i.e. 800 values) in order to calculate RMSE at each location with each of the forcing
# experiments, in order to create table 2 (for all forcings experiment) and table 3 (for all of them together).

print("Saving SST data absolute values")

ncol = 2

data_to_save = array(c(times, round(data_SST_ODP982_Lawrenceetal09_800kyr_BP_interp[,2], digits = 5)),c(length(times),ncol)) # CW: Need to take 2nd column i.e. temperature [,2]
colnames(data_to_save) = c("Time_kyrAP", "Temp_degC")
file_nam = paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output/Interpolated proxy SST data/proxy_SST_ODP982_interp_natural_0.8_to_0MyrBP.txt", sep="")
write.table(data_to_save, file = file_nam, append = FALSE, sep = " ", col.names = TRUE, row.names = FALSE, quote = FALSE)

data_to_save = array(c(times, round(data_SST_ODP722_Herbertetal10_800kyr_BP_interp[,2], digits = 5)),c(length(times),ncol)) # CW: Need to take 2nd column i.e. temperature [,2]
colnames(data_to_save) = c("Time_kyrAP", "Temp_degC")
file_nam = paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output/Interpolated proxy SST data/proxy_SST_ODP722_interp_natural_0.8_to_0MyrBP.txt", sep="")
write.table(data_to_save, file = file_nam, append = FALSE, sep = " ", col.names = TRUE, row.names = FALSE, quote = FALSE)

data_to_save = array(c(times, round(data_SST_ODP1143_Lietal11_800kyr_BP_interp[,2], digits = 5)),c(length(times),ncol)) # CW: Need to take 2nd column i.e. temperature [,2]
colnames(data_to_save) = c("Time_kyrAP", "Temp_degC")
file_nam = paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output/Interpolated proxy SST data/proxy_SST_ODP1143_interp_natural_0.8_to_0MyrBP.txt", sep="")
write.table(data_to_save, file = file_nam, append = FALSE, sep = " ", col.names = TRUE, row.names = FALSE, quote = FALSE)

data_to_save = array(c(times, round(data_SST_ODP846_Herbertetal10_800kyr_BP_interp[,2], digits = 5)),c(length(times),ncol)) # CW: Need to take 2nd column i.e. temperature [,2]
colnames(data_to_save) = c("Time_kyrAP", "Temp_degC")
file_nam = paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output/Interpolated proxy SST data/proxy_SST_ODP846_interp_natural_0.8_to_0MyrBP.txt", sep="")
write.table(data_to_save, file = file_nam, append = FALSE, sep = " ", col.names = TRUE, row.names = FALSE, quote = FALSE)

data_to_save = array(c(times, round(data_SST_ODP1090_MartinezGarciaetal10_800kyr_BP_interp[,2], digits = 5)),c(length(times),ncol)) # CW: Need to take 2nd column i.e. temperature [,2]
colnames(data_to_save) = c("Time_kyrAP", "Temp_degC")
file_nam = paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output/Interpolated proxy SST data/proxy_SST_ODP1090_interp_natural_0.8_to_0MyrBP.txt", sep="")
write.table(data_to_save, file = file_nam, append = FALSE, sep = " ", col.names = TRUE, row.names = FALSE, quote = FALSE)

data_to_save = array(c(times, round(data_D_Jouzeletal07_800kyr_BP_interp[,2], digits = 5)),c(length(times),ncol)) # CW: Need to take 2nd column i.e. temperature [,2]
colnames(data_to_save) = c("Time_kyrAP", "Temp_degC")
file_nam = paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output/Interpolated proxy SST data/proxy_SAT_anom_DomeC_interp_natural_0.8_to_0MyrBP.txt", sep="")
write.table(data_to_save, file = file_nam, append = FALSE, sep = " ", col.names = TRUE, row.names = FALSE, quote = FALSE)

#stop()

# Pre-industrial SST observations (HadISST) -----------------------------------------------------

# Load data

source('C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Emulator/2015_Bristol_5D_v001/Data/2018-08-01 Final report/Import_HadISST_SST_mon_1870_1900_BP_cjrw.R')

data_HadISST_SST_mon_1870_1900_BP_all = data_HadISST_SST_mon_1870_1900_BP_all[,2:361]

lats_HadISST = seq(-89.5,89.5,1)
lons_HadISST = seq(-179.5,179.5,1)

print("Finished reading SST data")

# Split data into separate months

mx = 180
my = 360
mmon = 12
myr = 31
me = mmon*myr

nrow_start = 2
nrow_end = mx+1

data_HadISST_SST_mon_1870_1900_BP = array(0,c(mx,my,me))
for (month in c(1:me)){
  data_HadISST_SST_mon_1870_1900_BP[,,month] = data_HadISST_SST_mon_1870_1900_BP_all[nrow_start:nrow_end,]
  data_HadISST_SST_mon_1870_1900_BP[,,month] = data_HadISST_SST_mon_1870_1900_BP[,,month]/100 # Convert to degC as currently degC*100
  nrow_start = nrow_start+mx+1
  nrow_end = nrow_end+mx+1
}


for (month in 1:me) { # Change land grid boxes (-327.68) to NA
  for (row in 1:mx) { 
    for (col in 1:my) {
      if (data_HadISST_SST_mon_1870_1900_BP[row,col,month] == -327.68) {
        data_HadISST_SST_mon_1870_1900_BP[row,col,month] = NA
      }
    }
  }
}


# Calculate annual averages for period

nyr_start = 1
nyr_end = 12

data_HadISST_SST_ann_1870_1900_BP = array(0,c(mx,my,myr))
for (year in 1:myr) {
  data_HadISST_SST_ann_1870_1900_BP[,,year] = apply(data_HadISST_SST_mon_1870_1900_BP[,,nyr_start:nyr_end], c(1,2), mean)
  nyr_start = nyr_start+mmon
  nyr_end = nyr_end+mmon
}


# Calculate average for entire period

data_HadISST_SST_av_1870_1900_BP = array(0,c(mx,my))
data_HadISST_SST_av_1870_1900_BP[,] = apply(data_HadISST_SST_ann_1870_1900_BP[,,], c(1,2), mean)


data_HadISST_SST_av_1870_1900_BP_flipped = t(data_HadISST_SST_av_1870_1900_BP)



# Extract proxy data climate for each site ----------------------------------------------------------------------------

print("Extracting proxy data")

# Select site data

lats_HadISST_ODP982 = 33 # ODP-982, North Atlantic
lons_HadISST_ODP982 = 165
lats_HadISST_ODP722 = 74 # ODP-722, Arabian Sea
lons_HadISST_ODP722 = 240
lats_HadISST_ODP1143 = 81 # ODP-1143, South China Sea
lons_HadISST_ODP1143 = 294
lats_HadISST_ODP846 = 94 # ODP-846, Equatorial East Pacific
lons_HadISST_ODP846 = 90
lats_HadISST_ODP1090 = 133 # ODP-1090, Central Subantarctic
lons_HadISST_ODP1090 = 189

data_site_982_HadISST_SST_av_1870_1900_BP = data_HadISST_SST_av_1870_1900_BP_flipped[lons_HadISST_ODP982,lats_HadISST_ODP982] # ODP-982, North Atlantic
data_site_722_HadISST_SST_av_1870_1900_BP = data_HadISST_SST_av_1870_1900_BP_flipped[lons_HadISST_ODP722,lats_HadISST_ODP722] # ODP-722, Arabian Sea
data_site_1143_HadISST_SST_av_1870_1900_BP = data_HadISST_SST_av_1870_1900_BP_flipped[lons_HadISST_ODP1143,lats_HadISST_ODP1143] # ODP-1143, South China Sea
data_site_846_HadISST_SST_av_1870_1900_BP = data_HadISST_SST_av_1870_1900_BP_flipped[lons_HadISST_ODP846,lats_HadISST_ODP846] # ODP-846, Equatorial East Pacific
data_site_1090_HadISST_SST_av_1870_1900_BP = data_HadISST_SST_av_1870_1900_BP_flipped[lons_HadISST_ODP1090,lats_HadISST_ODP1090] # ODP-1090, Central Subarctic


# image.plot(lats_HadISST, lons_HadISST, data_HadISST_SST_av_1870_1900_BP[,], zlim=c(-30,30), xlab="Longitude", ylab="Latitude", main="HadISST observations 1870-1900")
# 
# image.plot(lons_HadISST, lats_HadISST, data_HadISST_SST_av_1870_1900_BP_flipped[,c(180:1)], zlim=c(-30,30), xlab="Longitude", ylab="Latitude", main="HadISST observations 1870-1900")
# map(add=T, interior=F, col="black")


# Plot map showing all sites

data_sites_HadISST_SST_av_1870_1900_BP = matrix(0,nrow=360, ncol=180)

data_sites_HadISST_SST_av_1870_1900_BP[lons_HadISST_ODP982,lats_HadISST_ODP982] = 5 # ODP 982, North Atlantic
data_sites_HadISST_SST_av_1870_1900_BP[lons_HadISST_ODP722,lats_HadISST_ODP722] = 5 # ODP-722, Arabian Sea
data_sites_HadISST_SST_av_1870_1900_BP[lons_HadISST_ODP1143,lats_HadISST_ODP1143] = 5 # ODP-1143, South China Sea
data_sites_HadISST_SST_av_1870_1900_BP[lons_HadISST_ODP846,lats_HadISST_ODP846] = 5 # ODP-846, Equatorial East Pacific
data_sites_HadISST_SST_av_1870_1900_BP[lons_HadISST_ODP1090,lats_HadISST_ODP1090] = 5 # ODP-1090, Central Subarctic


col <- colorRampPalette(c("white","red"))(5)

image.plot(lons_HadISST, lats_HadISST, data_sites_HadISST_SST_av_1870_1900_BP[,c(180:1)], zlim=c(0,5), xlab="Longitude", ylab="Latitude", main="HadISST observations 1870-1900",col=col)
map(add=T, interior=F, col="black")



# Calculate anomaly between proxy data and PI in proxy data -----------------------------------------------------
# and proxy data and PI SST observations (HadISST) ---

data_SST_anom_ODP982_Lawrenceetal09_800kyr_BP = array(c(data_SST_ODP982_Lawrenceetal09_800kyr_BP[,2],data_SST_ODP982_Lawrenceetal09_800kyr_BP[,3],data_SST_ODP982_Lawrenceetal09_800kyr_BP[,3],data_SST_ODP982_Lawrenceetal09_800kyr_BP[,3]),c(dim(data_SST_ODP982_Lawrenceetal09_800kyr_BP)[1],4))
data_SST_anom_ODP722_Herbertetal10_800kyr_BP = array(c(data_SST_ODP722_Herbertetal10_800kyr_BP[,2],data_SST_ODP722_Herbertetal10_800kyr_BP[,3],data_SST_ODP722_Herbertetal10_800kyr_BP[,3],data_SST_ODP722_Herbertetal10_800kyr_BP[,3]),c(dim(data_SST_ODP722_Herbertetal10_800kyr_BP)[1],4))
data_SST_anom_ODP1143_Lietal11_800kyr_BP = array(c(data_SST_ODP1143_Lietal11_800kyr_BP[,2],data_SST_ODP1143_Lietal11_800kyr_BP[,3],data_SST_ODP1143_Lietal11_800kyr_BP[,3],data_SST_ODP1143_Lietal11_800kyr_BP[,3]),c(dim(data_SST_ODP1143_Lietal11_800kyr_BP)[1],4))
data_SST_anom_ODP846_Herbertetal10_800kyr_BP = array(c(data_SST_ODP846_Herbertetal10_800kyr_BP[,2],data_SST_ODP846_Herbertetal10_800kyr_BP[,3],data_SST_ODP846_Herbertetal10_800kyr_BP[,3],data_SST_ODP846_Herbertetal10_800kyr_BP[,3]),c(dim(data_SST_ODP846_Herbertetal10_800kyr_BP)[1],4))
data_SST_anom_ODP1090_MartinezGarciaetal10_800kyr_BP = array(c(data_SST_ODP1090_MartinezGarciaetal10_800kyr_BP[,2],data_SST_ODP1090_MartinezGarciaetal10_800kyr_BP[,3],data_SST_ODP1090_MartinezGarciaetal10_800kyr_BP[,3],data_SST_ODP1090_MartinezGarciaetal10_800kyr_BP[,3]),c(dim(data_SST_ODP1090_MartinezGarciaetal10_800kyr_BP)[1],4))

data_SST_anom_ODP982_Lawrenceetal09_800kyr_BP_interp = array(c(data_SST_ODP982_Lawrenceetal09_800kyr_BP_interp[,1],data_SST_ODP982_Lawrenceetal09_800kyr_BP_interp[,2],data_SST_ODP982_Lawrenceetal09_800kyr_BP_interp[,2],data_SST_ODP982_Lawrenceetal09_800kyr_BP_interp[,2]),c(dim(data_SST_ODP982_Lawrenceetal09_800kyr_BP_interp)[1],4))
data_SST_anom_ODP722_Herbertetal10_800kyr_BP_interp = array(c(data_SST_ODP722_Herbertetal10_800kyr_BP_interp[,1],data_SST_ODP722_Herbertetal10_800kyr_BP_interp[,2],data_SST_ODP722_Herbertetal10_800kyr_BP_interp[,2],data_SST_ODP722_Herbertetal10_800kyr_BP_interp[,2]),c(dim(data_SST_ODP722_Herbertetal10_800kyr_BP_interp)[1],4))
data_SST_anom_ODP1143_Lietal11_800kyr_BP_interp = array(c(data_SST_ODP1143_Lietal11_800kyr_BP_interp[,1],data_SST_ODP1143_Lietal11_800kyr_BP_interp[,2],data_SST_ODP1143_Lietal11_800kyr_BP_interp[,2],data_SST_ODP1143_Lietal11_800kyr_BP_interp[,2]),c(dim(data_SST_ODP1143_Lietal11_800kyr_BP_interp)[1],4))
data_SST_anom_ODP846_Herbertetal10_800kyr_BP_interp = array(c(data_SST_ODP846_Herbertetal10_800kyr_BP_interp[,1],data_SST_ODP846_Herbertetal10_800kyr_BP_interp[,2],data_SST_ODP846_Herbertetal10_800kyr_BP_interp[,2],data_SST_ODP846_Herbertetal10_800kyr_BP_interp[,2]),c(dim(data_SST_ODP846_Herbertetal10_800kyr_BP_interp)[1],4))
data_SST_anom_ODP1090_MartinezGarciaetal10_800kyr_BP_interp = array(c(data_SST_ODP1090_MartinezGarciaetal10_800kyr_BP_interp[,1],data_SST_ODP1090_MartinezGarciaetal10_800kyr_BP_interp[,2],data_SST_ODP1090_MartinezGarciaetal10_800kyr_BP_interp[,2],data_SST_ODP1090_MartinezGarciaetal10_800kyr_BP_interp[,2]),c(dim(data_SST_ODP1090_MartinezGarciaetal10_800kyr_BP_interp)[1],4))


data_SST_anom_ODP982_Lawrenceetal09_800kyr_BP[,3] = data_SST_anom_ODP982_Lawrenceetal09_800kyr_BP[,2] - data_SST_anom_ODP982_Lawrenceetal09_800kyr_BP[1,2]
data_SST_anom_ODP982_Lawrenceetal09_800kyr_BP[,4] = data_SST_anom_ODP982_Lawrenceetal09_800kyr_BP[,2] - data_site_982_HadISST_SST_av_1870_1900_BP
data_SST_anom_ODP982_Lawrenceetal09_800kyr_BP_interp[,3] = data_SST_anom_ODP982_Lawrenceetal09_800kyr_BP_interp[,2] - data_SST_anom_ODP982_Lawrenceetal09_800kyr_BP_interp[1,2]
data_SST_anom_ODP982_Lawrenceetal09_800kyr_BP_interp[,4] = data_SST_anom_ODP982_Lawrenceetal09_800kyr_BP_interp[,2] - data_site_982_HadISST_SST_av_1870_1900_BP

data_SST_anom_ODP722_Herbertetal10_800kyr_BP[,3] = data_SST_anom_ODP722_Herbertetal10_800kyr_BP[,2] - data_SST_anom_ODP722_Herbertetal10_800kyr_BP[1,2]
data_SST_anom_ODP722_Herbertetal10_800kyr_BP[,4] = data_SST_anom_ODP722_Herbertetal10_800kyr_BP[,2] - data_site_722_HadISST_SST_av_1870_1900_BP
data_SST_anom_ODP722_Herbertetal10_800kyr_BP_interp[,3] = data_SST_anom_ODP722_Herbertetal10_800kyr_BP_interp[,2] - data_SST_anom_ODP722_Herbertetal10_800kyr_BP_interp[9,2]
data_SST_anom_ODP722_Herbertetal10_800kyr_BP_interp[,4] = data_SST_anom_ODP722_Herbertetal10_800kyr_BP_interp[,2] - data_site_722_HadISST_SST_av_1870_1900_BP

data_SST_anom_ODP1143_Lietal11_800kyr_BP[,3] = data_SST_anom_ODP1143_Lietal11_800kyr_BP[,2] - data_SST_anom_ODP1143_Lietal11_800kyr_BP[1,2]
data_SST_anom_ODP1143_Lietal11_800kyr_BP[,4] = data_SST_anom_ODP1143_Lietal11_800kyr_BP[,2] - data_site_1143_HadISST_SST_av_1870_1900_BP
data_SST_anom_ODP1143_Lietal11_800kyr_BP_interp[,3] = data_SST_anom_ODP1143_Lietal11_800kyr_BP_interp[,2] - data_SST_anom_ODP1143_Lietal11_800kyr_BP_interp[7,2]
data_SST_anom_ODP1143_Lietal11_800kyr_BP_interp[,4] = data_SST_anom_ODP1143_Lietal11_800kyr_BP_interp[,2] - data_site_1143_HadISST_SST_av_1870_1900_BP

data_SST_anom_ODP846_Herbertetal10_800kyr_BP[,3] = data_SST_anom_ODP846_Herbertetal10_800kyr_BP[,2] - data_SST_anom_ODP846_Herbertetal10_800kyr_BP[1,2]
data_SST_anom_ODP846_Herbertetal10_800kyr_BP[,4] = data_SST_anom_ODP846_Herbertetal10_800kyr_BP[,2] - data_site_846_HadISST_SST_av_1870_1900_BP
data_SST_anom_ODP846_Herbertetal10_800kyr_BP_interp[,3] = data_SST_anom_ODP846_Herbertetal10_800kyr_BP_interp[,2] - data_SST_anom_ODP846_Herbertetal10_800kyr_BP_interp[7,2]
data_SST_anom_ODP846_Herbertetal10_800kyr_BP_interp[,4] = data_SST_anom_ODP846_Herbertetal10_800kyr_BP_interp[,2] - data_site_846_HadISST_SST_av_1870_1900_BP

data_SST_anom_ODP1090_MartinezGarciaetal10_800kyr_BP[,3] = data_SST_anom_ODP1090_MartinezGarciaetal10_800kyr_BP[,2] - data_SST_anom_ODP1090_MartinezGarciaetal10_800kyr_BP[1,2]
data_SST_anom_ODP1090_MartinezGarciaetal10_800kyr_BP[,4] = data_SST_anom_ODP1090_MartinezGarciaetal10_800kyr_BP[,2] - data_site_1090_HadISST_SST_av_1870_1900_BP
data_SST_anom_ODP1090_MartinezGarciaetal10_800kyr_BP_interp[,3] = data_SST_anom_ODP1090_MartinezGarciaetal10_800kyr_BP_interp[,2] - data_SST_anom_ODP1090_MartinezGarciaetal10_800kyr_BP_interp[1,2]
data_SST_anom_ODP1090_MartinezGarciaetal10_800kyr_BP_interp[,4] = data_SST_anom_ODP1090_MartinezGarciaetal10_800kyr_BP_interp[,2] - data_site_1090_HadISST_SST_av_1870_1900_BP

###############################################################################################################################################################

# CW: Save SST data - Need to do this, using interpolated SST data (i.e. 800 values) in order to calculate RMSE at each location with each of the forcing
# experiments, in order to create table 2 (for all forcings experiment) and table 3 (for all of them together).

print("Saving SST data anomalies")

ncol = 2

# Here, 3rd column = anomalies of proxy versus PI proxy, whereas 4th column = anomalies of proxy versus modern (HadISST)

data_to_save = array(c(times, round(data_SST_anom_ODP982_Lawrenceetal09_800kyr_BP_interp[,3], digits = 5)),c(length(times),ncol)) # CW: Need to take 3rd column i.e. temperature [,3]
colnames(data_to_save) = c("Time_kyrAP", "Temp_degC")
file_nam = paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output/Interpolated proxy SST data/proxy_SST_anom_ODP982_interp_natural_0.8_to_0MyrBP.txt", sep="")
write.table(data_to_save, file = file_nam, append = FALSE, sep = " ", col.names = TRUE, row.names = FALSE, quote = FALSE)

data_to_save = array(c(times, round(data_SST_anom_ODP722_Herbertetal10_800kyr_BP_interp[,3], digits = 5)),c(length(times),ncol)) # CW: Need to take 3rd column i.e. temperature [,3]
colnames(data_to_save) = c("Time_kyrAP", "Temp_degC")
file_nam = paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output/Interpolated proxy SST data/proxy_SST_anom_ODP722_interp_natural_0.8_to_0MyrBP.txt", sep="")
write.table(data_to_save, file = file_nam, append = FALSE, sep = " ", col.names = TRUE, row.names = FALSE, quote = FALSE)

data_to_save = array(c(times, round(data_SST_anom_ODP1143_Lietal11_800kyr_BP_interp[,3], digits = 5)),c(length(times),ncol)) # CW: Need to take 3rd column i.e. temperature [,3]
colnames(data_to_save) = c("Time_kyrAP", "Temp_degC")
file_nam = paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output/Interpolated proxy SST data/proxy_SST_anom_ODP1143_interp_natural_0.8_to_0MyrBP.txt", sep="")
write.table(data_to_save, file = file_nam, append = FALSE, sep = " ", col.names = TRUE, row.names = FALSE, quote = FALSE)

data_to_save = array(c(times, round(data_SST_anom_ODP846_Herbertetal10_800kyr_BP_interp[,3], digits = 5)),c(length(times),ncol)) # CW: Need to take 3rd column i.e. temperature [,3]
colnames(data_to_save) = c("Time_kyrAP", "Temp_degC")
file_nam = paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output/Interpolated proxy SST data/proxy_SST_anom_ODP846_interp_natural_0.8_to_0MyrBP.txt", sep="")
write.table(data_to_save, file = file_nam, append = FALSE, sep = " ", col.names = TRUE, row.names = FALSE, quote = FALSE)

data_to_save = array(c(times, round(data_SST_anom_ODP1090_MartinezGarciaetal10_800kyr_BP_interp[,3], digits = 5)),c(length(times),ncol)) # CW: Need to take 3rd column i.e. temperature [,3]
colnames(data_to_save) = c("Time_kyrAP", "Temp_degC")
file_nam = paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output/Interpolated proxy SST data/proxy_SST_anom_ODP1090_interp_natural_0.8_to_0MyrBP.txt", sep="")
write.table(data_to_save, file = file_nam, append = FALSE, sep = " ", col.names = TRUE, row.names = FALSE, quote = FALSE)

# CW: Don't need to write out a separate file containing anomalies for Dome C, because these are already written out higher up i.e. the data read in are the anomalies!

############ CW: Calculate skill scores (correlation coefficient, RMSEs and AMSs) for both anomalies and absolutes ########################################################

# Calculate correlation coefficients on anomalies -----------------------------------------------------

data_proxy = array(c(data_SST_anom_ODP982_Lawrenceetal09_800kyr_BP_interp[,3], data_SST_anom_ODP722_Herbertetal10_800kyr_BP_interp[,3], data_SST_anom_ODP1143_Lietal11_800kyr_BP_interp[,3],data_SST_anom_ODP846_Herbertetal10_800kyr_BP_interp[,3],data_SST_anom_ODP1090_MartinezGarciaetal10_800kyr_BP_interp[,3], data_D_Jouzeletal07_800kyr_BP_interp[,2]),c(length(rev(times)),6))
colnames(data_proxy) = c("ODP982", "ODP722", "ODP1143", "ODP846", "ODP1090", "Dome C")
rownames(data_proxy) = c(rev(-799:0))

data_emulated = array(c(rev(my_tim_anom_ODP982_paleodata_e[,1]), rev(my_tim_anom_ODP722_paleodata_e[,1]), rev(my_tim_anom_ODP1143_paleodata_e[,1]), rev(my_tim_anom_ODP846_paleodata_e[,1]), rev(my_tim_anom_ODP1090_paleodata_e[,1]), rev(my_tim_anom_DomeC_paleodata_e[,1])),c(length(rev(times)),6))
colnames(data_emulated) = c("ODP982", "ODP722", "ODP1143", "ODP846", "ODP1090", "Dome C")
rownames(data_emulated) = c(rev(-799:0))

data_proxy_emulated = array(c(data_proxy, data_emulated), c(length(rev(times)),12))
colnames(data_proxy_emulated) = c("P ODP982", "P ODP722", "P ODP1143", "P ODP846", "P ODP1090", "P Dome C", "E ODP982", "E ODP722", "E ODP1143", "E ODP846", "E ODP1090", "E Dome C")
rownames(data_proxy_emulated) = c(rev(-799:0))

#rcorr(data_proxy_emulated)

data_proxy_vs_emulated_corr_s = cor(data_proxy,data_emulated, method="pearson", use="complete.obs")
data_proxy_vs_emulated_corr_d = cor(data_proxy_emulated, method="pearson", use="complete.obs")
data_proxy_vs_emulated_res_d = cor.mtest(data_proxy_emulated, method="pearson", use="complete.obs")
round(data_proxy_vs_emulated_corr_s, 2)
round(data_proxy_vs_emulated_corr_d, 2)

a = max(data_proxy_vs_emulated_corr_s) - min(data_proxy_vs_emulated_corr_s) #0.3 - 0.05 # max diff
b = data_proxy_vs_emulated_corr_s - min(data_proxy_vs_emulated_corr_s) # diff from min
data_proxy_vs_emulated_corr_s_norm = b / a # calculate normalised correlation (between 0 and 1)

c = max(data_proxy_vs_emulated_corr_d) - min(data_proxy_vs_emulated_corr_d) #0.3 - 0.05 # max diff
d = data_proxy_vs_emulated_corr_d - min(data_proxy_vs_emulated_corr_d) # diff from min
data_proxy_vs_emulated_corr_d_norm = d / c # calculate normalised correlation (between 0 and 1)

print("Anomaly correlations")
print(data_proxy_vs_emulated_corr_s)

# Calculate correlation coefficients on absolutes -----------------------------------------------------

data_proxy_ab = array(c(data_SST_ODP982_Lawrenceetal09_800kyr_BP_interp[,2], data_SST_ODP722_Herbertetal10_800kyr_BP_interp[,2], data_SST_ODP1143_Lietal11_800kyr_BP_interp[,2],data_SST_ODP846_Herbertetal10_800kyr_BP_interp[,2],data_SST_ODP1090_MartinezGarciaetal10_800kyr_BP_interp[,2], data_D_Jouzeletal07_800kyr_BP_interp_ab[,2]),c(length(rev(times)),6))
colnames(data_proxy_ab) = c("ODP982", "ODP722", "ODP1143", "ODP846", "ODP1090", "Dome C")
rownames(data_proxy_ab) = c(rev(-799:0))

data_emulated_ab = array(c(rev(my_tim_means_ODP982_paleodata_e[,1]), rev(my_tim_means_ODP722_paleodata_e[,1]), rev(my_tim_means_ODP1143_paleodata_e[,1]), rev(my_tim_means_ODP846_paleodata_e[,1]), rev(my_tim_means_ODP1090_paleodata_e[,1]), rev(my_tim_means_DomeC_paleodata_e[,1])),c(length(rev(times)),6))
colnames(data_emulated_ab) = c("ODP982", "ODP722", "ODP1143", "ODP846", "ODP1090", "Dome C")
rownames(data_emulated_ab) = c(rev(-799:0))

data_proxy_vs_emulated_corr_s_ab = cor(data_proxy_ab,data_emulated_ab, method="pearson", use="complete.obs")
round(data_proxy_vs_emulated_corr_s_ab, 2)

print("Absolute value correlations")    # CW: The correlation coefficients for anomalies and absolute values should be identical, and indeed they are
print(data_proxy_vs_emulated_corr_s_ab)

# CW: Calculate RMSE on the anomalies and absolute values, for every proxy location versus every emulated location (i.e. 36 values)
# There is an automatic function to do this, i.e. rmse(data_proxy,data_emulated), but for unknown reasons this doesn't work, so best to do it manually

RMSE_scores_anom = array(0,c(6,6)) # Create an array of 6,6

for (prox in 1:6){
  for (emul in 1:6){
    RMSE_scores_anom[prox,emul] = sqrt(mean(na.omit((data_proxy[,prox]-data_emulated[,emul])^2))) # For each location, calculate RMSE
  }
}

print("Anomaly RMSEs")
print(RMSE_scores_anom)

RMSE_scores_ab = array(0,c(6,6)) # Create an array of 6,6

for (prox in 1:6){
  for (emul in 1:6){
    RMSE_scores_ab[prox,emul] = sqrt(mean(na.omit((data_proxy_ab[,prox]-data_emulated_ab[,emul])^2))) # For each location, calculate RMSE
  }
}

print("Absolute value RMSEs")
print(RMSE_scores_ab)

# CW: Calculate Arcsine Mielke skill score on anomalies

# Temporarily (for checking purposes) separate out 2 sets of timeseries
#
#obs = array(c(data_SST_anom_ODP982_Lawrenceetal09_800kyr_BP_interp[,3]))
#mod = array(c(rev(my_tim_anom_ODP982_paleodata_e[,1])))
#
# Do it manual way (i.e. line by line)
#
#mse=mean((obs-mod)^2, na.rm = TRUE)  # Calculate MSE
#v_obs=var(obs, na.rm = TRUE)         # Calculate variance of proxy data (ignoring missing values)
#v_mod=var(mod)                       # Calculate variance of emulated data
#m_obs=mean(obs, na.rm = TRUE)        # Calculate mean of proxy data (ignoring missing values)
#m_mod=mean(mod)                      # Calculate mean of emulated data
#
#M = (2/pi)*asin(1-mse/(v_mod+v_obs+(m_mod-m_obs)^2))*1000
#
# Combined into one line
#
#M = (2/pi)*asin(1-mean((obs-mod)^2, na.rm = TRUE)/(var(mod)+var(obs, na.rm = TRUE)+(mean(mod)-mean(obs, na.rm = TRUE))^2))*1000
#
#print(M)

AMS_anom = array(0,c(6,6)) # Create an array of 6,6

for (prox in 1:6){
  for (emul in 1:6){
    AMS_anom[prox,emul] = (2/pi)*asin(1-mean((data_proxy[,prox]-data_emulated[,emul])^2, na.rm = TRUE)/(var(data_emulated[,emul])+var(data_proxy[,prox], na.rm = TRUE)+(mean(data_emulated[,emul])-mean(data_proxy[,prox], na.rm = TRUE))^2))*1000 # For each location, calculate AMS
  }
}

print("Anomaly AMSs")
print(AMS_anom)

AMS_ab = array(0,c(6,6)) # Create an array of 6,6

for (prox in 1:6){
  for (emul in 1:6){
    AMS_ab[prox,emul] = (2/pi)*asin(1-mean((data_proxy_ab[,prox]-data_emulated_ab[,emul])^2, na.rm = TRUE)/(var(data_emulated_ab[,emul])+var(data_proxy_ab[,prox], na.rm = TRUE)+(mean(data_emulated_ab[,emul])-mean(data_proxy_ab[,prox], na.rm = TRUE))^2))*1000 # For each location, calculate AMS
  }
}

print("Absolute value AMSs")
print(AMS_ab)

#stop()

####################################################################################################################################################################

# Compare emulated LGM to reconstruction of Annan + Hargreaves 2013 (based on multi-model regression) ----------------------------------------------------------

# Import Annan + Hargreaves 2013

nc_file = nc_open("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Emulator/2015_Bristol_5D_v001/Data/sat.nc")
temp_lgm_AH13 = ncvar_get(nc_file,"SAT")
lats_AH13 = ncvar_get(nc_file,"latitude")
lons_AH13 = ncvar_get(nc_file,"longitude")
nc_close(nc_file)

# image.plot(temp_lgm_AH13, zlim=c(-20,20))
# map(add=T, interior=F, col="black")

# image.plot(scenario_means_gl_lgm_anom[,ny:1,1], zlim=c(-20,20))
# map(add=T, interior=F, col="black")

# image.plot(model_output_tdab_lgm_big_anom[,ny:1], zlim=c(-20,20))
# map(add=T, interior=F, col="black")


# Calculate true global mean annual temperature at LGM ------------------------
# i.e grid box area weighted mean

nx_AH13 = 180 # lon
ny_AH13 = 90 # lat
nx2_AH13 = nx_AH13/2


gb_lat_length_AH13=2 # degrees
gb_lat_length_pole_AH13=2 # degrees
gb_lon_length_AH13=2 # degrees

lats_true_AH13=array(0,c((ny_AH13+1),1))
lats_true_AH13[1:ny_AH13,]=lats_AH13[1:ny_AH13]-1;
lats_true_AH13[ny_AH13+1,]=lats_AH13[ny_AH13]+1;


for (ncol in 3:(ny_AH13-1)){
  lats_true_AH13[ncol,]=lats_true_AH13[ncol-1,]+gb_lat_length_AH13;
}


lons_true_AH13=array(0,c((nx_AH13+1),1))
lons_true_AH13[1:nx_AH13,]=lons_AH13[1:nx_AH13]-1;
lons_true_AH13[nx_AH13+1,]=lons_AH13[nx_AH13]+1;

for (nrow in 3:nx_AH13){
  lons_true_AH13[nrow,]=lons_true_AH13[nrow-1,]+gb_lon_length_AH13;
}


# Convert latitude and longitude to radians

lats_true_rad_AH13=lats_true_AH13*(pi/180);

lons_true_rad_AH13=lons_true_AH13*(pi/180);


# Calculate grid box areas manually

gb_area_manual_split_AH13=array(0,c((nx_AH13),ny_AH13))
gb_area_manual_AH13=array(0,c(nx_AH13,ny_AH13))

for (ncol in 1:ny_AH13){
  for (nrow in 1:nx_AH13){
    gb_area_manual_split_AH13[nrow,ncol]=abs(sin(lats_true_rad_AH13[ncol,])-sin(lats_true_rad_AH13[ncol+1,]))*abs(lons_true_rad_AH13[nrow,]-lons_true_rad_AH13[nrow+1,])/(4*pi)
  }
}

gb_area_manual_split_AH13[1,]=gb_area_manual_split_AH13[(nx_AH13),]

gb_area_manual_total_AH13=sum(sum(gb_area_manual_split_AH13))

gb_area_manual_AH13[1,]=gb_area_manual_split_AH13[1,]+gb_area_manual_split_AH13[nx_AH13,]
gb_area_manual_AH13[2:nx_AH13,]=gb_area_manual_split_AH13[2:nx_AH13,]


# Calculate true global mean annual temperature (anom compared to tdstb)

temp_lgm_AH13_truemean=array(0,c(1,1))

temp_lgm_AH13_truemean=sum(sum((temp_lgm_AH13[,]*gb_area_manual_AH13[,])))



## FOR PLEISTOCENE PAPER #########################################################################

# Calculate stats ---------------------------------------------------------

# # Maximum SAT # NOT QUOTED
# max(my_tim_anom_Sanbao_paleodata_e)
# 
# # 1 SD of maximum SAT # QUOTED IN CH4
# my_tim_anom_Sanbao_paleodata_e[1:3] # ALSO QUOTED IN CH5
# sqrt(my_var_anom_Sanbao_paleodata_e[1:3]) # ALSO QUOTED IN CH5
# 
# # Maximum drop in sea level # NOT QUOTED
# min(model_input_paleodata_800kyr_BP[,5]) # = row 226
# min(model_input_paleodata_800kyr_BP[,5]) # = row 226
# min(model_input_paleodata_800kyr_BP[,5]) # = row 799
# 
# # Min SAT # PARTLY QUOTED
# min(my_tim_anom_Sanbao_paleodata_e) # = row 798
# sqrt(my_var_anom_Sanbao_paleodata_e[798])
# 
# # Min SAT coinciding with max drop in sea level
# my_tim_anom_Sanbao_paleodata_e[225] # QUOTED IN CH4 AS MAX
# sqrt(my_var_anom_Sanbao_paleodata_e[225])
# 
# # Average SD for min SAT coinciding with max drop in sea level # QUOTED IN CH4 AS ESTIMATE
# (sqrt(my_var_anom_finland_paleodata_e[225]) + sqrt(my_var_anom_finland_rcp26_e[224]) + sqrt(my_var_anom_finland_paleodata_e[798]) + sqrt(my_var_anom_Sanbao_paleodata_e[225]) + sqrt(my_var_anom_Sanbao_rcp26_e[224]) + sqrt(my_var_anom_Sanbao_paleodata_e[798]))/6

var(my_tim_anom_ODP982_paleodata_e)
var(my_tim_anom_ODP722_paleodata_e)
var(my_tim_anom_ODP1143_paleodata_e)
var(my_tim_anom_ODP846_paleodata_e)
var(my_tim_anom_ODP1090_paleodata_e)
var(my_tim_anom_DomeC_paleodata_e)


############################################################################################################################################################################################
############################################################################################################################################################################################
############################################################################################################################################################################################

print("Finished running emulator, extracting locations and comparing to proxy data")

check2 = Sys.time()
print(check2-check1)

# Save data ---------------------------------------------------------

# SAT ANOMALY AT PROXY LOCATIONS (TS) ---------------------------------------------------------------

print("Saving emulated anomalies")

ncol = 3

data_to_save = array(c(times, round(my_tim_anom_ODP982_paleodata_e, digits = 5), round(my_var_anom_ODP982_paleodata_e, digits = 5)),c(length(times),ncol))
colnames(data_to_save) = c("Time_kyrAP", "Temp_degC", "Uncertainty_degC")
file_nam = paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output/Data/Em_output_data_temp_",forcings_included[expt],"_ODP982_natural_0.8_to_0MyrBP.txt", sep="")
write.table(data_to_save, file = file_nam, append = FALSE, sep = " ", col.names = TRUE, row.names = FALSE, quote = FALSE)

data_to_save = array(c(times, round(my_tim_anom_ODP722_paleodata_e, digits = 5), round(my_var_anom_ODP722_paleodata_e, digits = 5)),c(length(times),ncol))
colnames(data_to_save) = c("Time_kyrAP", "Temp_degC", "Uncertainty_degC")
file_nam = paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output/Data/Em_output_data_temp_",forcings_included[expt],"_ODP722_natural_0.8_to_0MyrBP.txt", sep="")
write.table(data_to_save, file = file_nam, append = FALSE, sep = " ", col.names = TRUE, row.names = FALSE, quote = FALSE)

data_to_save = array(c(times, round(my_tim_anom_ODP1143_paleodata_e, digits = 5), round(my_var_anom_ODP1143_paleodata_e, digits = 5)),c(length(times),ncol))
colnames(data_to_save) = c("Time_kyrAP", "Temp_degC", "Uncertainty_degC")
file_nam = paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output/Data/Em_output_data_temp_",forcings_included[expt],"_ODP1143_natural_0.8_to_0MyrBP.txt", sep="")
write.table(data_to_save, file = file_nam, append = FALSE, sep = " ", col.names = TRUE, row.names = FALSE, quote = FALSE)

data_to_save = array(c(times, round(my_tim_anom_ODP846_paleodata_e, digits = 5), round(my_var_anom_ODP846_paleodata_e, digits = 5)),c(length(times),ncol))
colnames(data_to_save) = c("Time_kyrAP", "Temp_degC", "Uncertainty_degC")
file_nam = paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output/Data/Em_output_data_temp_",forcings_included[expt],"_ODP846_natural_0.8_to_0MyrBP.txt", sep="")
write.table(data_to_save, file = file_nam, append = FALSE, sep = " ", col.names = TRUE, row.names = FALSE, quote = FALSE)

data_to_save = array(c(times, round(my_tim_anom_ODP1090_paleodata_e, digits = 5), round(my_var_anom_ODP1090_paleodata_e, digits = 5)),c(length(times),ncol))
colnames(data_to_save) = c("Time_kyrAP", "Temp_degC", "Uncertainty_degC")
file_nam = paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output/Data/Em_output_data_temp_",forcings_included[expt],"_ODP1090_natural_0.8_to_0MyrBP.txt", sep="")
write.table(data_to_save, file = file_nam, append = FALSE, sep = " ", col.names = TRUE, row.names = FALSE, quote = FALSE)

data_to_save = array(c(times, round(my_tim_anom_DomeC_paleodata_e, digits = 5), round(my_var_anom_DomeC_paleodata_e, digits = 5)),c(length(times),ncol))
colnames(data_to_save) = c("Time_kyrAP", "Temp_degC", "Uncertainty_degC")
file_nam = paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output/Data/Em_output_data_temp_",forcings_included[expt],"_DomeC_natural_0.8_to_0MyrBP.txt", sep="")
write.table(data_to_save, file = file_nam, append = FALSE, sep = " ", col.names = TRUE, row.names = FALSE, quote = FALSE)

# SAT ABSOLUTE VALUES AT PROXY LOCATIONS (TS) ---------------------------------------------------------------

print("Saving emulated absolutes")

ncol = 2

data_to_save = array(c(times, round(my_tim_means_ODP982_paleodata_e, digits = 5)),c(length(times),ncol))
colnames(data_to_save) = c("Time_kyrAP", "Temp_degC")
file_nam = paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output/Data/Em_output_data_temp_absolutes_",forcings_included[expt],"_ODP982_natural_0.8_to_0MyrBP.txt", sep="")
write.table(data_to_save, file = file_nam, append = FALSE, sep = " ", col.names = TRUE, row.names = FALSE, quote = FALSE)

data_to_save = array(c(times, round(my_tim_means_ODP722_paleodata_e, digits = 5)),c(length(times),ncol))
colnames(data_to_save) = c("Time_kyrAP", "Temp_degC")
file_nam = paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output/Data/Em_output_data_temp_absolutes_",forcings_included[expt],"_ODP722_natural_0.8_to_0MyrBP.txt", sep="")
write.table(data_to_save, file = file_nam, append = FALSE, sep = " ", col.names = TRUE, row.names = FALSE, quote = FALSE)

data_to_save = array(c(times, round(my_tim_means_ODP1143_paleodata_e, digits = 5)),c(length(times),ncol))
colnames(data_to_save) = c("Time_kyrAP", "Temp_degC")
file_nam = paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output/Data/Em_output_data_temp_absolutes_",forcings_included[expt],"_ODP1143_natural_0.8_to_0MyrBP.txt", sep="")
write.table(data_to_save, file = file_nam, append = FALSE, sep = " ", col.names = TRUE, row.names = FALSE, quote = FALSE)

data_to_save = array(c(times, round(my_tim_means_ODP846_paleodata_e, digits = 5)),c(length(times),ncol))
colnames(data_to_save) = c("Time_kyrAP", "Temp_degC")
file_nam = paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output/Data/Em_output_data_temp_absolutes_",forcings_included[expt],"_ODP846_natural_0.8_to_0MyrBP.txt", sep="")
write.table(data_to_save, file = file_nam, append = FALSE, sep = " ", col.names = TRUE, row.names = FALSE, quote = FALSE)

data_to_save = array(c(times, round(my_tim_means_ODP1090_paleodata_e, digits = 5)),c(length(times),ncol))
colnames(data_to_save) = c("Time_kyrAP", "Temp_degC")
file_nam = paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output/Data/Em_output_data_temp_absolutes_",forcings_included[expt],"_ODP1090_natural_0.8_to_0MyrBP.txt", sep="")
write.table(data_to_save, file = file_nam, append = FALSE, sep = " ", col.names = TRUE, row.names = FALSE, quote = FALSE)

data_to_save = array(c(times, round(my_tim_means_DomeC_paleodata_e, digits = 5)),c(length(times),ncol))
colnames(data_to_save) = c("Time_kyrAP", "Temp_degC")
file_nam = paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output/Data/Em_output_data_temp_absolutes_",forcings_included[expt],"_DomeC_natural_0.8_to_0MyrBP.txt", sep="")
write.table(data_to_save, file = file_nam, append = FALSE, sep = " ", col.names = TRUE, row.names = FALSE, quote = FALSE)

############################################################################################################################################################################################
############################################################################################################################################################################################
############################################################################################################################################################################################

if (forcings_included[expt] == "Focs") {  # CW: Open figure saving loop, so that figures are only created if forcing combination = Fcos

print("Creating figures (Fcos only)")
  
# Save figures ------------------------------------------------------------

source('C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Emulator/2015_Bristol_5D_v001/R/col_parula.R')
source('C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Emulator/2015_Bristol_5D_v001/R/col_bwr.R')
source('C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Emulator/2015_Bristol_5D_v001/R/col_wr.R')

# FIGURE 2a - Plot map of GCM LGM SAT ---------------------------------------------------------

model_output_tdab_lgm_big_anom_min30 = model_output_tdab_lgm_big_anom

for (row in 1:97){
  for (col in 1:73){
    if (model_output_tdab_lgm_big_anom[row,col] <= -30)
      model_output_tdab_lgm_big_anom_min30[row,col] = -30
  }
}


xlimits = c(-180,180)
ylimits = c(-90,90)
zlimits = c(-30,5)

xticks = seq(-180, 180, by = 30)
yticks = seq(-90, 90, by = 15)
zticks = seq(-30,5, by=2.5)

xlabels = c(expression("180"*degree*"W"), "", expression("120"*degree*"W"), "", expression("60"*degree*"W"), "", "0", "", expression("60"*degree*"E"), "", expression("120"*degree*"E"), "", expression("180"*degree*"E"))
ylabels = c(expression("90"*degree*"S"), "", expression("60"*degree*"S"), "", expression("30"*degree*"S"), "", "0", "", expression("90"*degree*"N"), "", expression("60"*degree*"N"), "", expression("90"*degree*"N"))
zlabels = c("<-30","","-25","","-20","","-15","","-10","","5","","0","","5")

fs=2.5 # Size of font
fs2=1.5 # Size of font
fs3 = 3 # Size of font
lns=2 # Width of lines
lns2 = 1
pts=1.75 # Size of points

col=rgb(parula(29))


png(file="C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output/Plots/Fig2a_Mp_GCM_LGM_SAT.png",width=1600,height=850,res=300, pointsize=5)
par(mfrow=c(1,1),mar=c(3,4,3,1.5), mgp=c(2,0.5,0), lwd=lns)
image.plot(lons, lats, model_output_tdab_lgm_big_anom_min30[,c(73:1)], xlim=xlimits, ylim=ylimits, zlim=zlimits, col=col,  xaxt="n", yaxt="n",
           xlab="", ylab="", main="", legend.cex=fs2, axis.args=list(at=zticks, labels=zlabels, cex.axis=1))
map(add=T, interior=F, col="black", lwd=lns2)
box(which = "plot", lty = 'solid', col = 'black', lwd=lns)
axis(1, at=xticks, labels=xlabels, tck=0.01, cex.axis=fs2, padj=0.5)
par(las=1)
axis(2, at=yticks, labels=ylabels, tck=0.01, cex.axis=fs2, adj=1)
axis(3, at=xticks, labels=FALSE, tck=0.01, cex.axis=fs2, hadj=0.3)
axis(4, at=yticks, labels=FALSE, tck=0.01, cex.axis=fs2, hadj=0.3)
par(xpd=TRUE)
text(-190, (((90--90)*1.06)+-90), labels="(a)", font=1.75, cex=fs3, col="black")

dev.off()


# FIGURE 2b - Plot map of emulated LGM SAT ---------------------------------------------------------

my_tim_lgm_e_truemean

scenario_means_lgm_big_anom_min30 = scenario_means_lgm_big_anom[,,1]

for (row in 1:97){
  for (col in 1:73){
    if (scenario_means_lgm_big_anom[row,col,1] <= -30)
      scenario_means_lgm_big_anom_min30[row,col] = -30
  }
}


xlimits = c(-180,180)
ylimits = c(-90,90)
zlimits = c(-30,5)

xticks = seq(-180, 180, by = 30)
yticks = seq(-90, 90, by = 15)
zticks = seq(-30,5, by=2.5)

xlabels = c(expression("180"*degree*"W"), "", expression("120"*degree*"W"), "", expression("60"*degree*"W"), "", "0", "", expression("60"*degree*"E"), "", expression("120"*degree*"E"), "", expression("180"*degree*"E"))
ylabels = c(expression("90"*degree*"S"), "", expression("60"*degree*"S"), "", expression("30"*degree*"S"), "", "0", "", expression("90"*degree*"N"), "", expression("60"*degree*"N"), "", expression("90"*degree*"N"))
zlabels = c("<-30","","-25","","-20","","-15","","-10","","5","","0","","5")

fs=2.5 # Size of font
fs2=1.5 # Size of font
fs3 = 3 # Size of font
lns=2 # Width of lines
lns2 = 1
pts=1.75 # Size of points

col=rgb(parula(29))


png(file="C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output/Plots/Fig2b_Mp_em_LGM_SAT.png",width=1600,height=850,res=300, pointsize=5)
par(mfrow=c(1,1),mar=c(3,4,3,1.5), mgp=c(2,0.5,0), lwd=lns)
image.plot(lons, lats, scenario_means_lgm_big_anom_min30[,c(73:1)], xlim=xlimits, ylim=ylimits, zlim=zlimits, col=col,  xaxt="n", yaxt="n",
           xlab="", ylab="", main="", legend.cex=fs2, axis.args=list(at=zticks, labels=zlabels, cex.axis=1))
map(add=T, interior=F, col="black", lwd=lns2)
box(which = "plot", lty = 'solid', col = 'black', lwd=lns)
axis(1, at=xticks, labels=xlabels, tck=0.01, cex.axis=fs2, padj=0.5)
par(las=1)
axis(2, at=yticks, labels=ylabels, tck=0.01, cex.axis=fs2, adj=1)
axis(3, at=xticks, labels=FALSE, tck=0.01, cex.axis=fs2, hadj=0.3)
axis(4, at=yticks, labels=FALSE, tck=0.01, cex.axis=fs2, hadj=0.3)
par(xpd=TRUE)
text(-190, (((90--90)*1.06)+-90), labels="(b)", font=1.75, cex=fs3, col="black")

dev.off()


# FIGURE 2c - Plot map of AH13 LGM SAT ---------------------------------------------------------

temp_lgm_AH13_truemean

temp_lgm_AH13_min30 = temp_lgm_AH13

for (row in 1:180){
  for (col in 1:90){
    if (temp_lgm_AH13[row,col] <= -30)
      temp_lgm_AH13_min30[row,col] = -30
  }
}


xlimits = c(-180,180)
ylimits = c(-90,90)
zlimits = c(-30,5)

xticks = seq(-180, 180, by = 30)
yticks = seq(-90, 90, by = 15)
zticks = seq(-30,5, by=2.5)

xlabels = c(expression("180"*degree*"W"), "", expression("120"*degree*"W"), "", expression("60"*degree*"W"), "", "0", "", expression("60"*degree*"E"), "", expression("120"*degree*"E"), "", expression("180"*degree*"E"))
ylabels = c(expression("90"*degree*"S"), "", expression("60"*degree*"S"), "", expression("30"*degree*"S"), "", "0", "", expression("90"*degree*"N"), "", expression("60"*degree*"N"), "", expression("90"*degree*"N"))
zlabels = c("<-30","","-25","","-20","","-15","","-10","","5","","0","","5")

fs=2.5 # Size of font
fs2=1.5 # Size of font
fs3 = 3 # Size of font
lns=2 # Width of lines
lns2 = 1
pts=1.75 # Size of points

col=rgb(parula(29))


png(file="C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output/Plots/Fig2c_Mp_AH13_LGM_SAT.png",width=1600,height=850,res=300, pointsize=5)
par(mfrow=c(1,1),mar=c(3,4,3,1.5), mgp=c(2,0.5,0), lwd=lns)
image.plot(lons_AH13, lats_AH13, temp_lgm_AH13_min30, xlim=xlimits, ylim=ylimits, zlim=zlimits, col=col,  xaxt="n", yaxt="n",
           xlab="", ylab="", main="", legend.cex=fs2, axis.args=list(at=zticks,labels=zlabels,cex.axis=1))
map(add=T, interior=F, col="black", lwd=lns2)
box(which = "plot", lty = 'solid', col = 'black', lwd=lns)
axis(1, at = xticks, labels=xlabels, tck=0.01, cex.axis=fs2, padj=0.5)
par(las=1)
axis(2, at = yticks, labels=ylabels, tck=0.01, cex.axis=fs2, adj=1)
axis(3, at = xticks, labels=FALSE, tck=0.01, cex.axis=fs2, hadj=0.3)
axis(4, at = yticks, labels=FALSE, tck=0.01, cex.axis=fs2, hadj=0.3)
par(xpd=TRUE)
text(-190, (((90--90)*1.06)+-90), labels="(c)", font=1.75, cex=fs3, col="black")

dev.off()



# FIGURE 3 - Plot evolution of orbital parameters and CO2 and ice volume for -800-0 kyr AP (input to emulator) ---------------------------------------------------------

glacial_state_paleodata_i1 = array(Rnum_rcp[,2], c(dim(Rnum_rcp)[1],1))

#glacial_state_paleodata_t = array(glacial_state_paleodata, c(length(glacial_state_paleodata),1))


for (n in 1:dim(Rnum_rcp)[1]){
  if (glacial_state_paleodata_i1[n,]==1){ # interglacial
    glacial_state_paleodata_i1[n,] = 30
  } else{
    glacial_state_paleodata_i1[n,] = NA # glacial
  }
}

xlimits = c(0,800)
ylimits_orb_a = c(-0.06,0.06)
ylimits_orb_b = c(22,24.6)
ylimits_co2 = c(150,300)
ylimits_ice = c(-150,50)

xticks = seq(0, 800, by = 50)
yticks_orb_a = seq(-0.06, 0.06, by = 0.01)
yticks_orb_b = seq(22, 24.6, by = 0.2)
yticks_co2 = seq(150, 300, by = 10)
yticks_ice = seq(-150, 50, by = 25)

xlabels = c("0", "", "100", "", "200", "", "300", "", "400", "", "500", "", "600", "", "700", "", "800")
ylabels_orb_a = c("-0.06", "", "-0.04", "", "-0.02", "", "0", "", "0.02", "", "0.04", "", "0.06")
ylabels_orb_b = c("22.0", "", "", "", "", "23.0", "", "", "", "", "24.0", "", "", "24.6")
ylabels_co2 = c("150","","","","","200","","","","","250","","","","","300")
ylabels_ice = c("-150", "-125", "-100", "-75", "-50", "-25", "0", "25", "")

fs = 1 # Size of font
fs2 = 0.5 # Size of font
fs4 = 1.75 # Size of font
lns = 1.5 # Width of lines
lns2 = 5 # Width of lines
pts = 0.75 # Size of points

lb = 0.01 # Left border
rb = 0.985 # Right border
bb = 0.04 # Bottom border
ht = (1-bb)/3 # Height of panel

col_Focs = 'blue'
col_Foo = 'red'
col_Foes = 'orange'
col_Fc = 'darkgreen'
col_Fs = 'purple'


png(file=paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output/Plots/Fig3_Ts_paleo_orb_CO2_GSL_800kyrBP.png", sep=""),width=3000,height=2440,res=300)
#par(fig=c(lb,rb,(bb+ht+ht),(bb+ht+ht+ht)), mar=c(0.5,6.8,1.5,5.5), pty="m", mgp=c(2,0.5,0), las=1, lwd=lns)
par(fig=c(lb,rb,(bb+ht+ht),(bb+ht+ht+ht)), mar=c(1,4.5,0.5,3), pty="m", mgp=c(2,0.5,0), las=1, lwd=lns)
plot(-(times), model_input_paleodata_800kyr_BP_ep[,3], type="l", cex=lns, col='black', xlab=NA, ylab=NA, xlim=xlimits, ylim=ylimits_orb_a, xaxt="n", yaxt="n", xaxs="i", yaxs="i", axes=FALSE)
lines(-(times), model_input_paleodata_800kyr_BP[,3], cex=lns, col=col_Foes)
axis(2, at = yticks_orb_a, labels=ylabels_orb_a, tck=0.01, lwd=lns, cex.axis=fs, padj=0.4)
par(new=TRUE)
plot(-(times), model_input_paleodata_800kyr_BP[,2], type="l", cex=lns, col=col_Foo, xlab=NA, ylab=NA, xlim=xlimits, ylim=ylimits_orb_b, xaxt="n", yaxt="n", xaxs="i", yaxs="i", axes=FALSE)
axis(4, at = yticks_orb_b, labels=ylabels_orb_b, tck=0.01, lwd=lns, cex.axis=fs)
text((xlimits[1]+10), (((ylimits_orb_b[2]-ylimits_orb_b[1])*0.96)+ylimits_orb_b[1]), "Orbital variations", font=2, cex=fs, adj = c(0,NA))
#text((xlimits[1]+10), (((ylimits_orb_b[2]-ylimits_orb_b[1])*0.96)+ylimits_orb_b[1]), expression(paste(bold("Orbital variations (F"[O]*")"))), font=1, cex=fs, adj = c(0,NA))
par(las=0, xpd=TRUE,lwd=lns)
mtext("Eccentricity +", side=2, line=4, adj=0.5, padj=0.5 , font=1, cex=fs, col="black")
mtext("Precession", side=2, line=2.75, adj=0.5, padj=0.5 , font=1, cex=fs, col=col_Foes)
mtext("Obliquity ("~ degree*")", side=4, line=2.5, font=1, cex=fs, col=col_Foo)
par(las=1)
text((xlimits[1]-55), (((ylimits_orb_b[2]-ylimits_orb_b[1])*0.96)+ylimits_orb_b[1]), labels="(a)", font=2, cex=fs4, col="black", adj=1)

#par(fig=c(lb,rb,(bb+ht),(bb+ht+ht)), new=TRUE, mar=c(0.5,6.7,1,5.5), pty="m", mgp=c(2,0.5,0), las=1, lwd=lns)
par(fig=c(lb,rb,(bb+ht),(bb+ht+ht)), new=TRUE, mar=c(1,4.5,0.5,3), pty="m", mgp=c(2,0.5,0), las=1, lwd=lns)
plot(-(times), model_input_paleodata_800kyr_BP[,1], type="l", cex=lns, col=col_Fc, xlab=NA, ylab=NA, xlim=xlimits, ylim=ylimits_co2, xaxt="n", yaxt="n", xaxs="i", yaxs="i", axes=FALSE)
lines(xlimits,c(280,280), lty=3, lwd=lns, col="dark grey")
lines(-(times), model_input_paleodata_800kyr_BP[,1], cex=lns, col=col_Fc)
axis(2, at = yticks_co2, labels=ylabels_co2, tck=0.01, lwd=lns, cex.axis=fs, padj=0.6)
par(new=TRUE)
text((xlimits[1]+10), (((ylimits_co2[2]-ylimits_co2[1])*0.96)+ylimits_co2[1]), "Carbon dioxide", font=2, cex=fs, adj = c(0,NA))
#text((xlimits[1]+10), (((ylimits_co2[2]-ylimits_co2[1])*0.96)+ylimits_co2[1]), expression(paste(bold("Carbon dioxide (F"[C]*")"))), font=2, cex=fs, adj = c(0,NA))
par(las=0, xpd=TRUE,lwd=lns)
mtext(expression("Atmospheric pCO"[2]*" "), side=2, line=3.5, font=1, cex=fs)
mtext("(ppmv)", side=2, line=2.25, font=1, cex=fs)
#legend(-100, 300, c("Natural"), pch=c(NA), lty=1, lwd=lns, cex=fs, pt.cex=pts, col=c("black","green","red","blue"), bty="n")
par(las=1)
text((xlimits[1]-50), (((ylimits_co2[2]-ylimits_co2[1])*0.96)+ylimits_co2[1]), labels="(b)", font=2, cex=fs4, col="black", adj=1)

#par(fig=c(lb,rb,(bb),(bb+ht)), new=TRUE, mar=c(0.5,6.7,1,5.5), pty="m", mgp=c(2,0.5,0), las=1, lwd=lns)
par(fig=c(lb,rb,(bb),(bb+ht)), new=TRUE, mar=c(1,4.5,0.5,3), pty="m", mgp=c(2,0.5,0), las=1, lwd=lns)
plot(-(times), model_input_paleodata_800kyr_BP[,5], type="l", cex=lns, col=col_Fs, xlab=NA, ylab=NA, xlim=xlimits, ylim=ylimits_ice, xaxt="n", yaxt="n", xaxs="i", yaxs="i", axes=FALSE)
lines(xlimits,c(0,0), lty=3, lwd=lns, col="dark grey")
lines(-(times), model_input_paleodata_800kyr_BP[,5], cex=lns, col=col_Fs)
lines(-(times), glacial_state_paleodata_i1, col = col_Fs, lwd=9)
axis(1, at = xticks, labels=xlabels, tck=0.01, lwd=lns, cex.axis=fs, padj=0.5, hadj=0.4)
axis(2, at = yticks_ice, labels=ylabels_ice, tck=0.01, lwd=lns, cex.axis=fs, padj=0.4)
par(new=TRUE)
text((xlimits[1]+10), (((ylimits_ice[2]-ylimits_ice[1])*0.96)+ylimits_ice[1]), "Global sea level (proxy for global ice volume)", font=2, cex=fs, adj = c(0,NA))
#text((xlimits[1]+10), (((ylimits_ice[2]+ylimits_ice[1])*0.96)-ylimits_ice[1]), expression(paste(bold("Global sea level (proxy for global ice volume (F"[S]*")"))), font=2, cex=fs, adj = c(0,NA))
par(las=0, xpd=TRUE,lwd=lns)
mtext("Time BP (kyr)", side=1, line=1.5, font=1, cex=fs)
mtext(expression("Sea level"), side=2, line=3.5, font=1, cex=fs)
mtext("(m)", side=2, line=2.25, font=1, cex=fs)
par(las=1)
text((xlimits[1]-55), (((ylimits_ice[2]-ylimits_ice[1])*0.96)+ylimits_ice[1]), labels="(c)", font=2, cex=fs4, col="black", adj=1)

dev.off()



# FIGURE 4 - Plot map of global sites ---------------------------------------------------------

model_output_tdstb_big_max40 = model_output_tdst_big[,,1]

for (row in 1:97){
  for (col in 1:73){
    if (model_output_tdst_big[row,col,1] <= -40)
      model_output_tdstb_big_max40[row,col] = -40
    if (model_output_tdst_big[row,col,1] >= 30)
      model_output_tdstb_big_max40[row,col] = 30
  }
}


loc_ODP982 = c(-15.9,57.8)
loc_ODP722 = c(59.8,16.6)
loc_ODP1143 = c(113.3,9.4)
loc_ODP846 = c(-90.1,-3.1)
loc_ODP1090 = c(-8.9,-42.9)
loc_DomeC = c(123.3,-75.1)
loc_Hulu = c(119.2,32.5)
loc_Sanbao = c(110.4,31.7)
loc_Dongge = c(108.1,25.3)


xlimits = c(-180, 180)
ylimits = c(-90,90)
zlimits = c(-40,30)

xticks = seq(-180, 180, by = 30)
yticks = seq(-90, 90, by = 15)

xlabels = c(expression("180"*degree*"W"), "", expression("120"*degree*"W"), "", expression("60"*degree*"W"), "", "0", "", expression("60"*degree*"E"), "", expression("120"*degree*"E"), "", expression("180"*degree*"E"))
ylabels = c(expression("90"*degree*"S"), "", expression("60"*degree*"S"), "", expression("30"*degree*"S"), "", "0", "", expression("90"*degree*"N"), "", expression("60"*degree*"N"), "", expression("90"*degree*"N"))

zlabels = c("<-40","","","","-20","","","","0","","","","20","",">30")


fs = 2.5 # Size of font
fs2 = 1.5 # Size of font
lns = 2 # Width of lines
lns2 = 1 # Width of lines
pts = 1.75 # Size of points

col = rgb(parula(29))


png(file="C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output/Plots/Fig4_Mp_palaeo_sites.png",width=1600,height=800,res=300, pointsize=5)
par(mfrow=c(1,1),mar=c(3,4,1,1.5), mgp=c(2,0.5,0), lwd=lns)
image.plot(lons, lats, model_output_tdstb_big_max40[,c(73:1)], xlim=xlimits, ylim=ylimits, zlim=zlimits, col=col, xaxt="n", yaxt="n",
           xlab="", ylab="", main="", legend.lab = expression("SAT ("*degree*"C)"),  legend.line= 3, legend.cex=fs2, nlevel=14)
map(add=T, interior=F, col="black", lwd=lns2)
points(loc_ODP982[1],loc_ODP982[2], pch = 15, cex = 1, col="red")
points(loc_ODP722[1],loc_ODP722[2], pch = 15, cex = 1, col="red")
points(loc_ODP1143[1],loc_ODP1143[2], pch = 15, cex = 1, col="red")
points(loc_ODP846[1],loc_ODP846[2], pch = 15, cex = 1, col="red")
points(loc_ODP1090[1],loc_ODP1090[2], pch = 15, cex = 1, col="red")
points(loc_DomeC[1],loc_DomeC[2], pch = 15, cex = 1, col="red")
points(loc_Hulu[1],loc_Hulu[2], pch = 15, cex = 1, col="red")
points(loc_Sanbao[1],loc_Sanbao[2], pch = 15, cex = 1, col="red")
points(loc_Dongge[1],loc_Dongge[2], pch = 15, cex = 1, col="red")
box(which = "plot", lty = "solid", col = "black", lwd=lns)
axis(1, at = xticks, labels=xlabels, tck=0.01, cex.axis=fs2, padj=0.5)
par(las=1)
axis(2, at = yticks, labels=ylabels, tck=0.01, cex.axis=fs2, adj=1)
axis(3, at = xticks, labels=FALSE, tck=0.01, cex.axis=fs2, hadj=0.3)
axis(4, at = yticks, labels=FALSE, tck=0.01, cex.axis=fs2, hadj=0.3)
par(las=0, xpd=TRUE,lwd=lns)
text((loc_ODP982[1] - 35), (loc_ODP982[2]), "ODP 982", font=2, cex=fs2, adj = c(0,NA), col="red")
text((loc_ODP722[1] + 2.5), (loc_ODP722[2]), "ODP 722", font=2, cex=fs2, adj = c(0,NA), col="red")
text((loc_ODP1143[1] + 2.5), (loc_ODP1143[2]), "ODP 1143", font=2, cex=fs2, adj = c(0,NA), col="red")
text((loc_ODP846[1] + 2.5), (loc_ODP846[2]), "ODP 846", font=2, cex=fs2, adj = c(0,NA), col="red")
text((loc_ODP1090[1] + 2.5), (loc_ODP1090[2]), "ODP 1090", font=2, cex=fs2, adj = c(0,NA), col="red")
text((loc_DomeC[1] + 2.5), (loc_DomeC[2]), "Dome C", font=2, cex=fs2, adj = c(0,NA), col="red")
text((loc_Hulu[1] + 2.5), (loc_Hulu[2]), "Hulu", font=2, cex=fs2, adj = c(0,NA), col="red")
text((loc_Sanbao[1] - 32), (loc_Sanbao[2] + 1), "Sanbao", font=2, cex=fs2, adj = c(0,NA), col="red")
text((loc_Dongge[1] + 2.5), (loc_Dongge[2]), "Dongge", font=2, cex=fs2, adj = c(0,NA), col="red")

dev.off()



# FIGURE 5 - Plot emulated temperature and proxy data ---------------------------------------------------------

# Calculate error bars for mean annual temperature anomaly at sites for -800-0 kyr AP

my_tim_anom_ODP982_paleodata_e_lower_1sd = my_tim_anom_ODP982_paleodata_e-sqrt(my_var_anom_ODP982_paleodata_e)
my_tim_anom_ODP982_paleodata_e_upper_1sd = my_tim_anom_ODP982_paleodata_e+sqrt(my_var_anom_ODP982_paleodata_e)

my_tim_anom_ODP722_paleodata_e_lower_1sd = my_tim_anom_ODP722_paleodata_e-sqrt(my_var_anom_ODP722_paleodata_e)
my_tim_anom_ODP722_paleodata_e_upper_1sd = my_tim_anom_ODP722_paleodata_e+sqrt(my_var_anom_ODP722_paleodata_e)

my_tim_anom_ODP1143_paleodata_e_lower_1sd = my_tim_anom_ODP1143_paleodata_e-sqrt(my_var_anom_ODP1143_paleodata_e)
my_tim_anom_ODP1143_paleodata_e_upper_1sd = my_tim_anom_ODP1143_paleodata_e+sqrt(my_var_anom_ODP1143_paleodata_e)

my_tim_anom_ODP846_paleodata_e_lower_1sd = my_tim_anom_ODP846_paleodata_e-sqrt(my_var_anom_ODP846_paleodata_e)
my_tim_anom_ODP846_paleodata_e_upper_1sd = my_tim_anom_ODP846_paleodata_e+sqrt(my_var_anom_ODP846_paleodata_e)

my_tim_anom_ODP1090_paleodata_e_lower_1sd = my_tim_anom_ODP1090_paleodata_e-sqrt(my_var_anom_ODP1090_paleodata_e)
my_tim_anom_ODP1090_paleodata_e_upper_1sd=my_tim_anom_ODP1090_paleodata_e+sqrt(my_var_anom_ODP1090_paleodata_e)

my_tim_anom_DomeC_paleodata_e_lower_1sd = my_tim_anom_DomeC_paleodata_e-sqrt(my_var_anom_DomeC_paleodata_e)
my_tim_anom_DomeC_paleodata_e_upper_1sd = my_tim_anom_DomeC_paleodata_e+sqrt(my_var_anom_DomeC_paleodata_e)


SST_anom_PI_opt = 3 # Anomaly for proxy data from PI proxy data SST
#SST_anom_PI_opt = 4 # Anomaly for proxy data from PI HadISST SST

SST_anom_PI_opt_nam = "PIprox"
#SST_anom_PI_opt_nam = "PIobs"
  

# Plot evolution of mean annual temperature anomaly at Dome C, Antarctica site for -800-0 kyr AP

xlimits = c(0, 800)
ylimits = c(-12,8)

xticks = seq(0, 800, by = 50)
yticks=seq(-12, 8, by=1)

xlabels = c("0", "", "100", "", "200", "", "300", "", "400", "", "500", "", "600", "", "700", "", "800")
ylabels = c("-12", "", "", "", "-8", "", "", "", "-4", "", "", "", "0", "", "", "", "4", "", "", "", "8")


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
col_Focs = "blue"
col_shade_lightblue = c(col2rgb("royalblue1")/255, opacity_shading)


png(file=paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output/Plots/Fig5_Ts_paleo_SAT_",forcings_included[expt],"_DomeC_800kyrBP.png", sep=""),width=3000,height=850,res=300)
par(fig=c(lb,rb,(bb),(bb+ht)), mar=c(2,4.5,0.5,3), pty="m", mgp=c(2,0.5,0), las=1, lwd=lns)
plot(-(times), my_tim_anom_DomeC_paleodata_e,type="l", cex=lns, col=col_Focs, xlab="", ylab="", xlim=xlimits, ylim=ylimits, xaxt="n", yaxt="n", xaxs="i", yaxs="i", axes=FALSE)
lines(xlimits,c(0,0), lty=3, lwd=lns, col="grey49")
polygon(c(-(times), rev(-(times))), c(my_tim_anom_DomeC_paleodata_e_lower_1sd,rev(my_tim_anom_DomeC_paleodata_e_upper_1sd)), col = rgb(col_shade_lightblue[1],col_shade_lightblue[2],col_shade_lightblue[3],col_shade_lightblue[4]), border = NA)
lines(-(times), my_tim_anom_DomeC_paleodata_e, lwd=lns, col=col_Focs)
lines(-(data_D_Jouzeletal07_800kyr_BP_interp[,1]),data_D_Jouzeletal07_800kyr_BP_interp[,2], lty=2, lwd=lns, col=col_proxy)
axis(1, at = xticks, labels=xlabels, tck=0.01, lwd=lns, cex.axis=fs)
axis(2, at = yticks, labels=ylabels, tck=0.01, lwd=lns, cex.axis=fs)
text((xlimits[1]+10), (((ylimits[2]-ylimits[1])*0.96)+ylimits[1]), "Dome C", font=2, cex=fs, adj = c(0,NA))
par(las=0, xpd=TRUE,lwd=lns)
mtext("Time BP (kyr)", side=1, line=1.5, font=1, cex=fs)
mtext("Temperature anomaly", side=2, line=3.5, font=1, cex=fs)
mtext("("~ degree*C*")", side=2, line=2.25, font=1, cex=fs)
legend((xlimits[2]-105), (((ylimits[2]-ylimits[1])*0.95)+ylimits[1]), c("proxy record","model"), pch=c(NA), lty=c(2,1), lwd=lns, cex=fs3, pt.cex=pts, col=c(col_proxy,col_Focs), bty="n")
par(las=1)
#text((xlimits[1]-50), (((1+5)*0.96)-5), labels="(a)", font=2, cex=fs4, col="black", adj=1)

dev.off()


# Plot evolution of mean annual temperature anomaly at ODP-982, North Atlantic for -800-0 kyr AP

xlimits = c(0, 800)
ylimits=c(-6,4)

xticks=seq(0, 800, by = 50)
yticks=seq(-6, 4, by = 1)

xlabels = c("0", "", "100", "", "200", "", "300", "", "400", "", "500", "", "600", "", "700", "", "800")
ylabels=c("-6", "", "-4", "", "-2", "", "0", "", "2", "", "4")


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

opacity_shading=0.5

col_proxy = "black"
col_Focs = "blue"
col_shade_lightblue=c(col2rgb("royalblue1")/255, opacity_shading)


png(file=paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output/Plots/Fig5_Ts_paleo_SAT_SST_",SST_anom_PI_opt_nam,"_",forcings_included[expt],"_ODP982_800kyrBP.png", sep=""),width=3000,height=850,res=300)
par(fig=c(lb,rb,(bb),(bb+ht)), mar=c(2,4.5,0.5,3), pty="m", mgp=c(2,0.5,0), las=1, lwd=lns)
plot(-(times), my_tim_anom_ODP982_paleodata_e,type="l", cex=lns, col=col_Focs, xlab="", ylab="", xlim=xlimits, ylim=ylimits, xaxt="n", yaxt="n", xaxs="i", yaxs="i", axes=FALSE)
lines(xlimits,c(0,0), lty=3, lwd=lns, col="grey49")
polygon(c(-(times), rev(-(times))), c(my_tim_anom_ODP982_paleodata_e_lower_1sd,rev(my_tim_anom_ODP982_paleodata_e_upper_1sd)), col = rgb(col_shade_lightblue[1],col_shade_lightblue[2],col_shade_lightblue[3],col_shade_lightblue[4]), border = NA)
lines(-(times), my_tim_anom_ODP982_paleodata_e, lwd=lns, col=col_Focs)
lines(-(data_SST_anom_ODP982_Lawrenceetal09_800kyr_BP_interp[,1]),data_SST_anom_ODP982_Lawrenceetal09_800kyr_BP_interp[,SST_anom_PI_opt], lty=2, lwd=lns, col=col_proxy)
axis(1, at = xticks, labels=xlabels, tck=0.01, lwd=lns, cex.axis=fs)
axis(2, at = yticks, labels=ylabels, tck=0.01, lwd=lns, cex.axis=fs)
text((xlimits[1]+10), (((ylimits[2]-ylimits[1])*0.96)+ylimits[1]), "ODP-982", font=2, cex=fs, adj = c(0,NA))
#text((xlimits[1]+10), (((ylimits[2]-ylimits[1])*0.96)+ylimits[1]), expression(paste(bold("ODP-982 (F"[o]*")"))), font=2, cex=fs, adj = c(0,NA))
par(las=0, xpd=TRUE,lwd=lns)
mtext("Time BP (kyr)", side=1, line=1.5, font=1, cex=fs)
mtext("Temperature anomaly", side=2, line=3.5, font=1, cex=fs)
mtext("("~ degree*C*")", side=2, line=2.25, font=1, cex=fs)
par(las=1)
#text((xlimits[1]-50), (((6--6)*0.96)+-6), labels="(c)", font=2, cex=fs4, col="black", adj=1)

dev.off()



# Plot evolution of mean annual temperature anomaly at ODP-722, Arabian Sea for -800-0 kyr AP

xlimits = c(0, 800)
ylimits=c(-4,2)

xticks=seq(0, 800, by = 50)
yticks=seq(-4, 2, by = 1)

xlabels = c("0", "", "100", "", "200", "", "300", "", "400", "", "500", "", "600", "", "700", "", "800")
ylabels=c("-4", "", "-2", "", "0", "", "2")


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
col_Focs = "blue"
col_shade_lightblue=c(col2rgb("royalblue1")/255, opacity_shading)


png(file=paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output/Plots/Fig5_Ts_paleo_SAT_SST_",SST_anom_PI_opt_nam,"_",forcings_included[expt],"_ODP722_800kyrBP.png", sep=""),width=3000,height=850,res=300)
par(fig=c(lb,rb,(bb),(bb+ht)), mar=c(2,4.5,0.5,3), pty="m", mgp=c(2,0.5,0), las=1, lwd=lns)
plot(-(times), my_tim_anom_ODP722_paleodata_e,type="l", cex=lns, col=col_Focs, xlab="", ylab="", xlim=xlimits, ylim=ylimits, xaxt="n", yaxt="n", xaxs="i", yaxs="i", axes=FALSE)
lines(xlimits,c(0,0), lty=3, lwd=lns, col="grey49")
polygon(c(-(times), rev(-(times))), c(my_tim_anom_ODP722_paleodata_e_lower_1sd,rev(my_tim_anom_ODP722_paleodata_e_upper_1sd)), col = rgb(col_shade_lightblue[1],col_shade_lightblue[2],col_shade_lightblue[3],col_shade_lightblue[4]), border = NA)
lines(-(times), my_tim_anom_ODP722_paleodata_e, lwd=lns, col=col_Focs)
lines(-(data_SST_anom_ODP722_Herbertetal10_800kyr_BP_interp[,1]),data_SST_anom_ODP722_Herbertetal10_800kyr_BP_interp[,SST_anom_PI_opt], lty=2, lwd=lns, col=col_proxy)
axis(1, at = xticks, labels=xlabels, tck=0.01, lwd=lns, cex.axis=fs)
axis(2, at = yticks, labels=ylabels, tck=0.01, lwd=lns, cex.axis=fs)
text((xlimits[1]+10), (((ylimits[2]-ylimits[1])*0.96)+ylimits[1]), "ODP-722", font=2, cex=fs, adj = c(0,NA))
par(las=0, xpd=TRUE,lwd=lns)
mtext("Time BP (kyr)", side=1, line=1.5, font=1, cex=fs)
mtext("Temperature anomaly)", side=2, line=3.5, font=1, cex=fs)
mtext("("~ degree*C*")", side=2, line=2.25, font=1, cex=fs)
par(las=1)
#text((xlimits[1]-50), (((1+5)*0.96)-5), labels="(a)", font=2, cex=fs4, col="black", adj=1)

dev.off()


# Plot evolution of mean annual temperature anomaly at ODP-1143, South China Sea for -800-0 kyr AP

xlimits = c(0, 800)
ylimits=c(-4,2)

xticks=seq(0, 800, by = 50)
yticks=seq(-4, 2, by = 1)

xlabels = c("0", "", "100", "", "200", "", "300", "", "400", "", "500", "", "600", "", "700", "", "800")
ylabels=c("-4", "", "-2", "", "0", "", "2")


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
col_Focs = "blue"
col_shade_lightblue = c(col2rgb("royalblue1")/255, opacity_shading)


png(file=paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output/Plots/Fig5_Ts_paleo_SAT_SST_",SST_anom_PI_opt_nam,"_",forcings_included[expt],"_ODP1143_800kyrBP.png", sep=""),width=3000,height=850,res=300)
par(fig=c(lb,rb,(bb),(bb+ht)), mar=c(2,4.5,0.5,3), pty="m", mgp=c(2,0.5,0), las=1, lwd=lns)
plot(-(times), my_tim_anom_ODP1143_paleodata_e,type="l", cex=lns, col=col_Focs, xlab="", ylab="", xlim=xlimits, ylim=ylimits, xaxt="n", yaxt="n", xaxs="i", yaxs="i", axes=FALSE)
lines(xlimits,c(0,0), lty=3, lwd=lns, col="grey49")
polygon(c(-(times), rev(-(times))), c(my_tim_anom_ODP1143_paleodata_e_lower_1sd,rev(my_tim_anom_ODP1143_paleodata_e_upper_1sd)), col = rgb(col_shade_lightblue[1],col_shade_lightblue[2],col_shade_lightblue[3],col_shade_lightblue[4]), border = NA)
lines(-(times), my_tim_anom_ODP1143_paleodata_e, lwd=lns, col=col_Focs)
lines(-(data_SST_anom_ODP1143_Lietal11_800kyr_BP_interp[,1]),data_SST_anom_ODP1143_Lietal11_800kyr_BP_interp[,SST_anom_PI_opt], lty=2, lwd=lns, col=col_proxy)
axis(1, at = xticks, labels=xlabels, tck=0.01, lwd=lns, cex.axis=fs)
axis(2, at = yticks, labels=ylabels, tck=0.01, lwd=lns, cex.axis=fs)
text((xlimits[1]+10), (((ylimits[2]-ylimits[1])*0.96)+ylimits[1]), "ODP-1143", font=2, cex=fs, adj = c(0,NA))
par(las=0, xpd=TRUE,lwd=lns)
mtext("Time BP (kyr)", side=1, line=1.5, font=1, cex=fs)
mtext("Temperature anomaly", side=2, line=3.5, font=1, cex=fs)
mtext("("~ degree*C*")", side=2, line=2.25, font=1, cex=fs)
par(las=1)
#text((xlimits[1]-50), (((1+5)*0.96)-5), labels="(a)", font=2, cex=fs4, col="black", adj=1)

dev.off()


# Plot evolution of mean annual temperature anomaly at ODP-846, Equatorial Atlantic for -800-0 kyr AP

xlimits = c(0, 800)
ylimits=c(-4,2)

xticks=seq(0, 800, by = 50)
yticks=seq(-4, 2, by = 1)

xlabels = c("0", "", "100", "", "200", "", "300", "", "400", "", "500", "", "600", "", "700", "", "800")
ylabels=c("-4", "", "-2", "", "0", "", "2")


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
col_Focs = "blue"
col_shade_lightblue = c(col2rgb("royalblue1")/255, opacity_shading)


png(file=paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output/Plots/Fig5_Ts_paleo_SAT_SST_",SST_anom_PI_opt_nam,"_",forcings_included[expt],"_ODP846_800kyrBP.png", sep=""),width=3000,height=850,res=300)
par(fig=c(lb,rb,(bb),(bb+ht)), mar=c(2,4.5,0.5,3), pty="m", mgp=c(2,0.5,0), las=1, lwd=lns)
plot(-(times), my_tim_anom_ODP846_paleodata_e,type="l", cex=lns, col=col_Focs, xlab="", ylab="", xlim=xlimits, ylim=ylimits, xaxt="n", yaxt="n", xaxs="i", yaxs="i", axes=FALSE)
lines(xlimits,c(0,0), lty=3, lwd=lns, col="grey49")
polygon(c(-(times), rev(-(times))), c(my_tim_anom_ODP846_paleodata_e_lower_1sd,rev(my_tim_anom_ODP846_paleodata_e_upper_1sd)), col = rgb(col_shade_lightblue[1],col_shade_lightblue[2],col_shade_lightblue[3],col_shade_lightblue[4]), border = NA)
lines(-(times), my_tim_anom_ODP846_paleodata_e, lwd=lns, col=col_Focs)
lines(-(data_SST_anom_ODP846_Herbertetal10_800kyr_BP_interp[,1]),data_SST_anom_ODP846_Herbertetal10_800kyr_BP_interp[,SST_anom_PI_opt], lty=2, lwd=lns, col=col_proxy)
axis(1, at = xticks, labels=xlabels, tck=0.01, lwd=lns, cex.axis=fs)
axis(2, at = yticks, labels=ylabels, tck=0.01, lwd=lns, cex.axis=fs)
text((xlimits[1]+10), (((ylimits[2]-ylimits[1])*0.96)+ylimits[1]), "ODP-846", font=2, cex=fs, adj = c(0,NA))
par(las=0, xpd=TRUE,lwd=lns)
mtext("Time BP (kyr)", side=1, line=1.5, font=1, cex=fs)
mtext("Temperature anomaly", side=2, line=3.5, font=1, cex=fs)
mtext("("~ degree*C*")", side=2, line=2.25, font=1, cex=fs)
par(las=1)
#text((xlimits[1]-50), (((1+5)*0.96)-5), labels="(a)", font=2, cex=fs4, col="black", adj=1)

dev.off()


# Plot evolution of mean annual temperature anomaly at ODP-1090, Central Subarctic for -800-0 kyr AP

xlimits = c(0, 800)
ylimits = c(-7,7)

xticks = seq(0, 800, by = 50)
yticks = seq(-7, 7, by=1)

xlabels = c("0", "", "100", "", "200", "", "300", "", "400", "", "500", "", "600", "", "700", "", "800")
ylabels = c("-7", "", "-5", "", "-3", "", "-1", "0", "1", "", "3", "", "5", "", "7")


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
col_Focs = "blue"
col_shade_lightblue = c(col2rgb("royalblue1")/255, opacity_shading)


png(file=paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output/Plots/Fig5_Ts_paleo_SAT_SST_",SST_anom_PI_opt_nam,"_",forcings_included[expt],"_ODP1090_800kyrBP.png", sep=""),width=3000,height=850,res=300)
par(fig=c(lb,rb,(bb),(bb+ht)), mar=c(2,4.5,0.5,3), pty="m", mgp=c(2,0.5,0), las=1, lwd=lns)
plot(-(times), my_tim_anom_ODP1090_paleodata_e,type="l", cex=lns, col=col_Focs, xlab="", ylab="", xlim=xlimits, ylim=ylimits, xaxt="n", yaxt="n", xaxs="i", yaxs="i", axes=FALSE)
lines(xlimits,c(0,0), lty=3, lwd=lns, col="grey49")
polygon(c(-(times), rev(-(times))), c(my_tim_anom_ODP1090_paleodata_e_lower_1sd,rev(my_tim_anom_ODP1090_paleodata_e_upper_1sd)), col = rgb(col_shade_lightblue[1],col_shade_lightblue[2],col_shade_lightblue[3],col_shade_lightblue[4]), border = NA)
lines(-(times), my_tim_anom_ODP1090_paleodata_e, lwd=lns, col=col_Focs)
lines(-(data_SST_anom_ODP1090_MartinezGarciaetal10_800kyr_BP_interp[,1]),data_SST_anom_ODP1090_MartinezGarciaetal10_800kyr_BP_interp[,SST_anom_PI_opt], lty=2, lwd=lns, col=col_proxy)
axis(1, at = xticks, labels=xlabels, tck=0.01, lwd=lns, cex.axis=fs)
axis(2, at = yticks, labels=ylabels, tck=0.01, lwd=lns, cex.axis=fs)
text((xlimits[1]+10), (((ylimits[2]-ylimits[1])*0.96)+ylimits[1]), "ODP-1090", font=2, cex=fs, adj = c(0,NA))
par(las=0, xpd=TRUE,lwd=lns)
mtext("Time BP (kyr)", side=1, line=1.5, font=1, cex=fs)
mtext("Temperature anomaly", side=2, line=3.5, font=1, cex=fs)
mtext("("~ degree*C*")", side=2, line=2.25, font=1, cex=fs)
par(las=1)
#text((xlimits[1]-50), (((1+5)*0.96)-5), labels="(a)", font=2, cex=fs4, col="black", adj=1)

dev.off()



# # FIGURE x - Plot emulated global temperature ---------------------------------------------------------
# 
# # Plot evolution of global mean annual temperature anomaly for -800-0 kyr AP
# 
# xlimits = c(-800, 0)
# ylimits = c(-6,1)
# 
# xticks = seq(-800, 0, by=50)
# yticks = seq(-6, 1, by=0.5)
# 
# xlabels = c("-800", "", "-700", "", "-600", "", "-500", "", "-400", "", "-300", "", "-200", "", "-100", "", "0")
# ylabels = c("-6", "", "-5", "", "-4", "", "-3", "", "-2", "", "-1", "", "0", "", "1")
# 
# 
# fs = 1 # Size of font
# fs2 = 0.5 # Size of font
# fs3 = 0.75 # Size of font
# fs4 = 1.75 # Size of font
# lns = 1.5 # Width of lines
# lns2 = 5 # Width of lines
# pts = 0.75 # Size of points
# 
# lb=0.01 # Left border
# rb=0.985 # Right border
# bb=0.04 # Bottom border
# ht=(1-bb)/1 # Height of panel
# 
# opacity_shading = 0.5
# 
# col_proxy = "black"
# col_Focs = "blue"
# col_shade_lightblue = c(col2rgb("royalblue1")/255, opacity_shading)
# 
# 
# png(file=paste("C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output/Plots/Figx_Ts_paleo_SAT_",forcings_included,"_800kyrBP.png", sep=""),width=3000,height=850,res=300)
# par(fig=c(lb,rb,(bb),(bb+ht)), mar=c(2,4.5,0.5,3), pty="m", mgp=c(2,0.5,0), las=1, lwd=lns)
# plot(times, my_tim_paleodata_e_truemean,type="l", cex=lns, col=col_Focs, xlab="", ylab="", xlim=xlimits, ylim=ylimits, xaxt="n", yaxt="n", xaxs="i", yaxs="i", axes=FALSE)
# lines(c(-800, 0),c(0,0), lty=3, lwd=lns, col="grey49")
# lines(times, my_tim_paleodata_e_truemean, lwd=lns, col=col_Focs)
# axis(1, at = xticks, labels=xlabels, tck=0.01, lwd=lns, cex.axis=fs)
# axis(2, at = yticks, labels=ylabels, tck=0.01, lwd=lns, cex.axis=fs)
# text(-790, (((ylimits[2]-ylimits[1])*0.96)+ylimits[1]), exp_name, font=2, cex=fs, adj = c(0,NA))
# par(las=0, xpd=TRUE,lwd=lns)
# mtext("Time AP (kyr)", side=1, line=1.5, font=1, cex=fs)
# mtext("Temperature anomaly", side=2, line=3.5, font=1, cex=fs)
# mtext("("~ degree*C*")", side=2, line=2.25, font=1, cex=fs)
# par(las=1)
# #text(-850, (((1+5)*0.96)-5), labels="(a)", font=2, cex=fs4, col="black", adj=1)
# 
# dev.off()
# 
# 
# 
# # FIGURE x - Plot correlation coefficients for proxy data versus emulated data for all sites  ---------------------------------------------------------
# 
# fs = 2.5 # Size of font
# fs2 = 1.75 # Size of font
# lns = 2 # Width of lines
# pts = 1.75 # Size of points
# 
# col_bwr = rgb(bwr(37))
# 
# 
# # png(file="C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output/Plots/Figx_Pl_SAT_corrcoeffs_pr_vs_em_allsites.png",width=1100,height=850,res=300, pointsize=5)
# # corrplot(data_proxy_vs_emulated_corr_s, method = "color", col = col_bwr, cl.lim = c(0, 1), cl.cex = 1, tl.col = "black", tl.srt = 45, tl.cex = fs2, outline = TRUE, cl.ratio = .2, cl.align = "r", p.mat = data_proxy_vs_emulated_res_d$p, insig = "p-value", sig.level = -1)
# 
# # dev.off()
# 
# 
# # png(file="C:/Users/cw18831/OneDrive - University of Bristol/Documents/Research/SKB/SKB_Alan_Code_DJL/PosivaSKB/PosivaSKB/Palaeo output/Plots/Figx_Pl_SAT_corrcoeffd_pr_vs_em_allsites.png",width=1100,height=850,res=300, pointsize=5)
# # corrplot(data_proxy_vs_emulated_corr_d, method = "color", col = col_bwr, cl.lim = c(0, 1), cl.cex = 1, tl.col = "black", tl.srt = 45, tl.cex = fs2, outline = TRUE, cl.ratio = .2, cl.align = "r", p.mat = data_proxy_vs_emulated_res_d$p, insig = "blank")
# 
# # dev.off()
# 
# 
# # col_bwr = rgb(bwr(37))
# # corrplot(data_proxy_vs_emulated_corr_s, type = "upper", method = "color", col = col_bwr, cl.lim = c(0, 1), cl.cex = 1, tl.col = "black", tl.srt = 45, tl.cex = fs2, outline = TRUE, cl.ratio = .2, cl.align = "r", p.mat = data_proxy_vs_emulated_res_d$p, insig = "blank")


#########################################################################################

} # CW: Close off figure saving loop

print("Finished sensitivity experiment and onto the next")

} # CW: Close off sensitivity experiment loop

print("Finished everything")
