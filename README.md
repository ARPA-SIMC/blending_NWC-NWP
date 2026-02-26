# Blending

This repository contains the scripts to blend NWC and NWP forecasts.

## Description

`NWP_grib2netcdf.py`

The script allows the interpolation of instantaneous precipitation fields from the model on the same grid as the radar composite. This grid can be extracted from any instantaneous precipitation file of DPC composite (hdf5 format). A template is provided in the repository and used as default. The script handles input files in grib format, which can be either on a regular lat/lon grid (as provided by the ICON model) or on a rotated grid (COSMO model forecasts). The input grib must contain all forecast timestamps and must be located in the working directory. The programme returns a netcdf file for each forecast timestamp as output. The output field is the instantaneous precipitation interpolated on the latitudes and longitudes of the radar grid. The method chosen for interpolation is nearest-neighbour. 

`blending.py`

The script allows you to combinethe blending of the nowcasting output and of the instantaneous precipitation forecasts. All the functions supporting the combination are included in the script. 
The inputs required for this script are the nowcasting forecasts and the model forecasts interpolated on the radar grid. In our case, we use S-PROG forecasts updated every 10 minutes and ICON-RUC runs updated every 3 hours, with specific instantaneous precipitation output every 10 minutes.  
This frequency is hard-coded in the script. If you want to change it, you need to modify the forecast outputs.
To calculate the CSI and estimate the crossover time, you need nowcasting and model forecasts and the SRI fields of the radar composite for the previous 3 hours. For this reason, it is advisable to keep a temporary archive for coverage. This function depends on the python pySteps package, whose io (it is necessary to define the SRI file archive in the pystepsrc configuration file), rcparams and verification modules are used.  
The output is a file in hdf5 format, containing all the deadlines. 

## Usage

Required data:
 * 3-hour NWC forecast of instantaneous precipitation (format of the filename used operationally: sprog_YYYYMMDDhhmm_+180min.h5)
 * NWP forecast (one grib file containing all the forecasted fields of instantaneous precipitation with this name format: YYYYMMDDhhmm_prec.nc
 * Estimated instantaneous precipitation fields for the last three hours

Run the two scripts in sequence as in the example.

#### Example
```
# Script for NWP interpolation 
# python NWP_grib2netcdf.py -h
$ python NWP_grib2netcdf.py -f /home/vpoli/NWP_blending/prova.grb
# Script for blending
# python blending.py -h
# python blending.py -b 202510120000 -nwc_in /scratch/vpoli/sprog_nwc/ -nwp_in /scratch/vpoli/FCST_BLENDING/prate_10min/

```

Required python packages are listed in the `requirement.txt` file.
