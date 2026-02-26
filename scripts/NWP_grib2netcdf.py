#!/usr/bin/python
# -*- coding: utf-8 -*-

#-------------------------------------------------------------------------------
# This script takes as input a GRIB file containing NWP model forecasts and
# interpolates them onto the radar grid provided by a template.
#-------------------------------------------------------------------------------

import os, sys, pygrib, numpy as np
import netCDF4 as nc4, h5py
import argparse
from scipy.interpolate import griddata
import pyproj
from datetime import datetime
from math import *

#-------------------------------------------------------------------------------
def get_args():
    parser = argparse.ArgumentParser(description='Script for interpolating model forecasts onto the radar grid.',
                                     formatter_class=argparse.ArgumentDefaultsHelpFormatter)

    parser.add_argument('-f', '--file_name', dest="file_name", required=True,
                        help="Grib file containing NWP forecasts, required")
    parser.add_argument('-t', '--template', dest="template", required=False,
                        help="Radar grid template (hdf5 SRI file), optional",
                        type=str, default="../template/SRI_19-09-2020-00-00.hdf")
    parser.add_argument('-o', '--output_dir', dest="out_dir", required=False,
                        help="Output directory, optional")
    
    args = parser.parse_args()
    
    return args

def rotated_grid_transform(lon_arr, lat_arr, option, SP_coor):
    # Trasformazione di coordinate da "regular latlon" a "rotated latlon"
    # (option=1) e viceversa (option=0)

    # Conversione da gradi a radianti
    lon = (lon_arr*pi) / 180
    lat = (lat_arr*pi) / 180

    # Salvo coordinate del Southern Pole
    SP_lon, SP_lat = SP_coor[0], SP_coor[1]

    # Definisco l'angolo (in radianti) di rotazione attorno all'asse y (theta)
    # e z (phi)
    theta = (90+SP_lat)*pi / 180
    phi   = (SP_lon)*pi / 180

    # Converto da coordinate sferiche a cartesiane
    x = np.multiply(np.cos(lon), np.cos(lat)) 
    y = np.multiply(np.sin(lon), np.cos(lat))
    z = np.sin(lat)

    if option == 1: # Regular -> Rotated 
        cosphi_x = np.multiply(np.cos(phi),x)
        senphi_y = np.multiply(np.sin(phi),y)
        x_new = np.multiply(cosphi_x,np.cos(theta))+\
            np.multiply(senphi_y,np.cos(theta))+\
            np.multiply(np.sin(theta),z)
        y_new = -np.multiply(np.sin(phi),x)+np.multiply(np.cos(phi),y)
        z_new = -np.multiply(cosphi_x,np.sin(theta))-\
            np.multiply(senphi_y,np.sin(theta))+np.multiply(np.cos(theta),z)

    else:  # Rotated -> Regular
        phi = -phi
        theta = -theta

        costheta_x = np.multiply(np.cos(theta),x)
        sentheta_z = np.multiply(np.sin(theta),z)

        x_new = np.multiply(costheta_x,np.cos(phi))+np.multiply(np.sin(phi),y)+\
            np.multiply(sentheta_z,np.cos(phi))
        y_new = -np.multiply(costheta_x,np.sin(phi))+np.multiply(np.cos(phi),y)-\
            np.multiply(sentheta_z,np.sin(phi))
        z_new = -np.multiply(np.sin(theta),x)+np.multiply(np.cos(theta),z)

    # Ri-converto da coordinate cartesiane a sferiche e trasformo in radianti
    lon_new = (np.arctan2(y_new,x_new))*180 / pi
    lat_new = (np.arcsin(z_new))*180 / pi

    return lon_new, lat_new

def get_objects(name, obj):
    # Function to extract /where in the root group
    if 'where' in name:
        return obj

#-------------------------------------------------------------------------------
if __name__ == '__main__':

    args = get_args()

    gribname = args.file_name
    h5name = str(args.template)
    if args.out_dir:
        OUTDIR = str(args.out_dir)
    else:
        OUTDIR = os.getcwd()

    #---------------------------------------------------------------------------    
    # Radar grid definition:
    # 1) Read "where" attribute from template file
    f = h5py.File(h5name, 'r')
    group = f.visititems(get_objects)
    # Dictionary with attributes of '/where' group
    dict = {}
    for key, value in group.attrs.items():
        print(key,': ',value)
        dict[key] = value
    # Values needed for projection definition
    nx = dict.get('xsize')
    ny = dict.get('ysize')
    dx = dict.get('xscale')
    dy = dict.get('yscale')
    LL_lat = dict.get('LL_lat')
    LL_lon = dict.get('LL_lon')
    UR_lon = dict.get('UR_lon')
    UR_lat = dict.get('UR_lat')
    proj = dict.get('projdef')
    f.close()

    # 2) Projection definition
    p = pyproj.Proj(proj.decode("utf-8"))

    x1, y1 = p(LL_lon, LL_lat)
    x2, y2 = p(UR_lon, UR_lat)
    utmlons = np.linspace(x1, x2, nx)
    utmlats = np.linspace(y1, y2, ny)

    # Regular grid in km
    grid_utmlon, grid_utmlat = np.meshgrid(utmlons, utmlats)

    # Grid in Transverse Mercator (lat/lon)
    projlons, projlats = p(grid_utmlon, grid_utmlat, inverse=True)

    #---------------------------------------------------------------------------    
    # Opening NetCDF in writing mode
    pre, ext = os.path.splitext(gribname)
    ncname = pre+'_interp.nc'
    #print(ncname)
    f = nc4.Dataset(ncname,'w')
  
    #---------------------------------------------------------------------------    
    # Model data reading
    grbs = pygrib.open(gribname)
    nt = grbs.tell() # records number in the grib file (needed for 'time' dimension)
    #print(nt)
    grbs = grbs.select()
    nrec = 0
    for grb in grbs: 
        if not (grb.shortName == "tprate"): 
            sys.exit("\nERRORE! La variabile {} non è quella attesa\n".format(grb.shortName))
        nrec=nrec+1

        # If it is first record, read values needed to define grid points
        if (nrec == 1):
            datain = "%08s"%grb.dataDate + "%04d"%grb.dataTime + '00'
            datain_str = datetime.strptime(datain,'%Y%m%d%H%M%S').strftime('%Y-%m-%d %H:%M:%S')
            # Grid can be only "rotated_ll" or "regular_ll"
            if not (grb.gridType == "rotated_ll"  or  grb.gridType == "regular_ll"):
                sys.exit("\nERRORE! La griglia {} non è gestita\n".format(grb.gridType))

            # Grid dimensions
            Ni = int(grb['Ni'])
            Nj = int(grb['Nj'])

            # Lat/lon of first and last grid points
            # Check onto longitude values
            lat_first_point = float(grb['latitudeOfFirstGridPointInDegrees'])
            lon_first_point = float(grb['longitudeOfFirstGridPointInDegrees'])
            lat_last_point  = float(grb['latitudeOfLastGridPointInDegrees'])
            lon_last_point  = float(grb['longitudeOfLastGridPointInDegrees'])
            if lon_first_point > lon_last_point: lon_first_point = lon_first_point-360

            # Lats/lons for regular grid
            lons = np.linspace(lon_first_point,lon_last_point,Ni)
            lats = np.linspace(lat_first_point,lat_last_point,Nj)
            grid_lon, grid_lat = np.meshgrid(lons,lats)

            # If grid is "rotated_ll", I rotate it
            if grb.gridType == "rotated_ll":
                SP = [float(grb['longitudeOfSouthernPoleInDegrees']),
                      float(grb['latitudeOfSouthernPoleInDegrees'])]
                grid_lon, grid_lat = rotated_grid_transform(grid_lon, grid_lat, 0, SP)


            # Definitions of netCDF variables and dimensions
        
            # Dimensions
            f.createDimension('time', None)
            # Output dimensions come from radar grid
            f.createDimension('lon', nx)
            f.createDimension('lat', ny)
        
            # Variables
            time = f.createVariable('time'  , 'f4', ('time',), zlib=True)
            lon  = f.createVariable('lon'   , 'f4', ('lat','lon',), zlib=True)
            lat  = f.createVariable('lat'   , 'f4', ('lat','lon',), zlib=True)
            crs  = f.createVariable('crs'   , 'i4', zlib=True)
            tp   = f.createVariable('TOT_PR', 'f4', ('time','lat','lon',), zlib=True)

            # Variables attributes:
            # time
            time.standard_name = 'time'
            time.long_name = 'time'
            time.units = 'seconds since ' + datain_str
            time.calendar = 'proleptic_gregorian'

            # lon
            lon.standard_name = 'longitude'
            lon.long_name = 'longitude'
            lon.units = 'degrees_east'

            # lat 
            lat.standard_name = 'latitude'
            lat.long_name = 'latitude'
            lat.units = 'degrees_north'
    
            # tp
            tp.standard_name = 'precipitation_flux'
            tp.long_name = 'precipitation rate'
            tp.units = 'kg m-2 s-1'
            tp.grid_mapping = 'crs'
            tp.coordinates = 'lon lat'

            # crs (coordinate reference System)
            crs.grid_mapping_name = 'latitude_longitude'
        
            # Global attributes
            f.Conventions = 'CF-1.8'
            f.title = 'NWP precipitation rate'
            f.Institution = 'Arpae Emilia-Romagna, Bologna, Italy'

            lon[:,:] = projlons
            lat[:,:] = projlats

            # Point reshape for interpolation
            points = np.array( (grid_lon.flatten(), grid_lat.flatten()) ).T

            
        # Time is automatically changed
        time[nrec-1] = 10*60*nrec
        
        # Interpolation
        values = grb.values.flatten()
        tpinterp = griddata(points, values, (projlons, projlats), method='nearest')
        
        tp[nrec-1, :, :] = tpinterp

    f.close()
