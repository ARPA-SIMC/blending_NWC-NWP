#!/usr/bin/python
# -*- coding: utf-8 -*-

#-------------------------------------------------------------------------------
# This script takes as input NWC and NWP and performs the blending.
#-------------------------------------------------------------------------------

import os, sys, numpy as np
import h5py
from netCDF4 import Dataset

from pysteps import io, rcparams, verification
from pysteps.utils import conversion, transformation

from datetime import datetime, timedelta
import argparse 
import warnings

#-------------------------------------------------------------------------------
def get_args():
    parser = argparse.ArgumentParser(description='Script for blending NWC and NWP.',
                                     formatter_class=argparse.ArgumentDefaultsHelpFormatter)

    parser.add_argument('-b', '--begin', dest="begin_date", required=True,
                        help="Run date start YYYYmmddHHMM, required")
    parser.add_argument('-e', '--end', dest="end_date", required=False,
                        help="Run date end YYYYmmddHHMM, optional. If not specified the script can be used in real time.")
    parser.add_argument('-nwc_in', '--nwc_indir', dest="nwc_dir", required=True,
                        help="Nowcasting data directory, required")
    parser.add_argument('-nwp_in', '--nwp_indir', dest="nwp_dir", required=True,
                        help="Numerical model data directory, required")
    parser.add_argument('-rl', '--ruc_lag', dest="ruc_lag", required=False,
                        type=int, default=120, 
                        help="Lag time of the last RUC run available, optional")
    parser.add_argument('-o', '--output_dir', dest="out_dir", required=False,
                        help="Directory per i file di output, optional")
    
    args = parser.parse_args()
    
    return args


def datetime_range(start, end, delta):
    # Function that increases the start time until the end date.
    current = start
    while current < end:
        yield current
        current += delta

def cross_over_time(dt, min_fcst, timestep, model_path, sprog_path):
    # Function to calculate the cross-over time

    n_timesteps = int(min_fcst/timestep)
    
    """ 
    Source per osservazioni
    """
    data_source = rcparams.data_sources["sri_locale"]
    root_path = data_source["root_path"]
    path_fmt = data_source["path_fmt"]
    fn_pattern = data_source["fn_pattern"]
    fn_ext = data_source["fn_ext"]
    importer_name = data_source["importer"]
    importer_kwargs = data_source["importer_kwargs"]
    timestep = 10 #data_source["timestep"]
    importer = io.get_method(importer_name, "importer")

    try: 
        # Estraggo osservati:
        oss_prec = io.archive.find_by_date(
            dt+timedelta(minutes=timestep), root_path, path_fmt, fn_pattern, fn_ext, 
            timestep=timestep, num_prev_files=0, num_next_files=n_timesteps-1, silent=True
        )
        rrate_oss_prec = io.read_timeseries(oss_prec, importer)[0]

        # Estraggo previsione sprog da t0prec con tutte le 12 scadenze sprog_202009190440_+180min.h5
        sprog_f = sprog_path + 'sprog_{}_+180min.h5'.format((dt.strftime('%Y%m%d%H%M')))
        sprog_prec = extract_sprog_all_scads(sprog_f)

        # Estraggo modello a lag definito (operativamente 120 minuti)
        # Ritardo del modello di 2h --> t1=10.10 --> t1modello=10.10 come previsione di t0=08.00 
        # (prendo fcst dopo 2h10m dalle 8)
        t_match_mod_prec = dt - timedelta(minutes=120) 
        t_match_mod_prec_fname = t_match_mod_prec.strftime("%Y%m%d%H")
        cosmo_name = model_path + '{}00_prec_interp.nc'.format( t_match_mod_prec_fname )
        ind_cosmo = int( ( t_match_mod_prec - datetime.strptime(t_match_mod_prec_fname,'%Y%m%d%H') ).total_seconds()/60/10 )

        model_nc = Dataset(cosmo_name,'r')
        model_rrate_prec = model_nc['TOT_PR'][12+ind_cosmo:30+ind_cosmo]
        model_rrate_prec *= 3600
        model_nc.close()
        #print(sprog_f, cosmo_name)
        no_data = -9999.
        thresh = 1.0
        
        csi_sprog = []
        csi_cosmo = []

        for scad in range(n_timesteps):
    
            obs = rot_T(rrate_oss_prec[scad])
            n_tot_obs = np.count_nonzero(~np.isnan(rrate_oss_prec[scad]))
            n_obs = np.count_nonzero(obs[obs >= 1.])
            obs[np.isnan(obs)] = no_data
            
            # Estraggo previsione di sprog alla scadenza indicata
            sprog = rot_T(sprog_prec[scad])
            sprog[np.isnan(sprog)]=no_data
    
            # Estraggo campo modello alla scadenza indicata
            cosmo = model_rrate_prec[scad]

            if n_obs/n_tot_obs > 0.01:                                       
                ctsprog = verification.detcatscores.det_cat_fct_init(thresh, axis=None)
                ctcosmo = verification.detcatscores.det_cat_fct_init(thresh, axis=None)

                verification.detcatscores.det_cat_fct_accum(ctsprog,
                                                            sprog[(sprog!=no_data)&(obs!=no_data)],
                                                            obs[(sprog!=no_data)&(obs!=no_data)])
                verification.detcatscores.det_cat_fct_accum(ctcosmo,
                                                            cosmo[(sprog!=no_data)&(obs!=no_data)],
                                                            obs[(sprog!=no_data)&(obs!=no_data)])
        
                csi_sprog_scad = verification.detcatscores.det_cat_fct_compute(ctsprog, scores=['CSI'])['CSI'] 
                csi_cosmo_scad = verification.detcatscores.det_cat_fct_compute(ctcosmo, scores=['CSI'])['CSI']

                if np.isfinite(csi_sprog_scad) and np.isfinite(csi_cosmo_scad):
                    csi_sprog.append(csi_sprog_scad)
                    csi_cosmo.append(csi_cosmo_scad)
            else:
                 csi_sprog.append(-2)
                 csi_cosmo.append(-2)
        try:
            #contatore = np.where( (((np.asarray(csi_sprog) >= 0.) | (np.asarray(csi_cosmo) >= 0.)) & ((np.greater(csi_sprog,csi_cosmo) == False) | (np.asarray(csi_sprog) < 0.4)) ))[0][0]
            contatore = np.where( ((np.asarray(csi_sprog) >= 0.) | (np.asarray(csi_cosmo) >= 0.)) & (np.greater(csi_sprog, csi_cosmo) == False) )[0][0]
        except:
            if csi_sprog == csi_cosmo:
                contatore = None
            else:
                contatore = -1

    except:
        print("Manca il file di nowcasting")
        contatore = None

    return contatore

def rot_T(m):
    return np.rot90(np.rot90(m).T,2)

def extract_sprog_all_scads(f):

    hf = h5py.File(f,'r')
    nwc_sprog = hf['dataset1/data1/data'][:]
    #nodata = hf['dataset1/data1/what'].attrs['nodata']
    hf.close()
    
    return nwc_sprog

def norm_sigmoid(t_cross, T, timestep):

    """
    funzione peso sigmoide in cui il punto di flesso si trova a t = cross_over_time 
    """
    x = 1 / (1 + np.exp(T*(timestep-t_cross))) 
    return 1 * (x-min(x)) / (max(x)-min(x))


def export_hdf(fname, fcst, t0, timestep, modelname):

    t0 = t0
    hf = h5py.File(fname, mode='w')
    dset = hf.create_dataset('dataset1/data1/data', data=fcst, compression="gzip")
    g2 = hf.create_group('dataset1/what')
    #g2.attrs.__setitem__('nodata', -9999)
    g2.attrs.__setitem__('product','FORECAST_SURF'.encode('utf-8'))
    g2.attrs.__setitem__('quantity','RATE'.encode('utf-8'))
        
    g3 = hf.create_group('what')
    g3.attrs.__setitem__('date',t0.strftime('%Y%m%d').encode('utf-8'))
    g3.attrs.__setitem__('object','COMP'.encode('utf-8'))
    g3.attrs.__setitem__('time',t0.strftime('%H%M%S').encode('utf-8'))
    g3.attrs.__setitem__('forecast_runs', fcst.shape[0])
    g3.attrs.__setitem__('forecast_timestep', timestep*60) # secondi
    g3.attrs.__setitem__('version','h5py 2.10.0'.encode('utf-8'))

    g4 = hf.create_group('where')
    g4.attrs.__setitem__('LL_lat','35.0623')
    g4.attrs.__setitem__('LL_lon','5.92472')
    g4.attrs.__setitem__('UR_lat','47.573')
    g4.attrs.__setitem__('UR_lon','20.4801')
    g4.attrs.__setitem__('projdef',"+proj=tmerc +lat_0=42.0 +lon_0=12.5 +ellps=WGS84".encode('utf-8'))
    g4.attrs.__setitem__('xscale','1000')
    g4.attrs.__setitem__('xsize',fcst.shape[2])
    g4.attrs.__setitem__('yscale','1000')
    g4.attrs.__setitem__('ysize',fcst.shape[1])
        
    g5 = hf.create_group('dataset1/data1/what')
    g5.attrs.__setitem__('nodata', -9999)
    g5.attrs.__setitem__('product',f'{modelname}-FORECAST_SURF'.encode('utf-8'))
    g5.attrs.__setitem__('quantity','RATE'.encode('utf-8'))

    hf.close()

#-------------------------------------------------------------------------------
if __name__ == '__main__':

    warnings.filterwarnings("ignore")

    args = get_args()
    
    inizio = str(args.begin_date)
    if args.end_date:
        fine = str(args.end_date)
    else:
        fine = (datetime.strptime(inizio,"%Y%m%d%H%M") + timedelta(minutes=1)).strftime("%Y%m%d%H%M")

    model_path = args.nwp_dir
    sprog_path = args.nwc_dir
    ruc_lag = args.ruc_lag
    
    if args.out_dir:
        OUTDIR = str(args.out_dir)
    else:
        OUTDIR = os.getcwd()
    if not os.path.exists(OUTDIR):
        logging.debug("Creo directory di output {}".format(OUTDIR))
        os.makedirs(OUTDIR)

    min_fcst = 120 #Tempo previsione NWC va letto dal file da forecast_run * forecast_timestpe/60   

    timestep = 10  #forecast timestep/10
    n_timesteps = int(min_fcst/timestep)
    no_data = -9999.

    for dt in datetime_range(datetime.strptime(inizio,"%Y%m%d%H%M"),
                             datetime.strptime(fine,"%Y%m%d%H%M"),
                             timedelta(minutes=timestep)):
        
        print("Blending per l'istante {}".format(dt))

        #---------------------------------------------------------------------------
        # NOWCASTING FORECASTS
        try:
            # Read all nowcasting forecasts
            sprog_f = sprog_path + '/sprog_{}_+180min.h5'.format((dt.strftime('%Y%m%d%H%M')))
            sprog_prec = extract_sprog_all_scads(sprog_f)
            sprog_prec[np.isnan(sprog_prec)] = 0.
        except:
            print("File di nowcasting non presente, passo al ciclo successivo")
            dt = dt + timedelta(minutes=timestep)
            continue

        #---------------------------------------------------------------------------
        # NWP FORECASTS
        #
        # Estraggo modello a lag definito (operativamente 120 minuti)
        # Ritardo del modello di 2h --> t1=10.10 --> t1modello=10.10 come previsione di t0=08.00 
        # (prendo fcst dopo 2h10m dalle 8)
        t_match_mod_prec = dt - timedelta(minutes=ruc_lag) 
        t_match_mod_prec_fname = t_match_mod_prec.strftime("%Y%m%d%H")
        try:
            model_name = model_path + '/{}00_prec_interp.nc'.format( t_match_mod_prec_fname )
            ind_model = int( ( t_match_mod_prec - datetime.strptime(t_match_mod_prec_fname,'%Y%m%d%H') ).total_seconds()/60/10 )
            
            model_nc = Dataset(model_name,'r')
            model_rrate_prec = model_nc['TOT_PR'][12+ind_model:30+ind_model]
            model_rrate_prec *= 3600
            model_nc.close()
        except:
            print("RUC non presente, cerco il run precedente")
            t_match_mod_prec =  t_match_mod_prec - timedelta(minutes=180)
            t_match_mod_prec_fname = t_match_mod_prec.strftime("%Y%m%d%H")
            model_name = model_path + '{}00_prec_interp.nc'.format( t_match_mod_prec_fname )
            ind_model = int( ( t_match_mod_prec - datetime.strptime(t_match_mod_prec_fname,'%Y%m%d%H') ).total_seconds()/60/10 )
            
            model_nc = Dataset(model_name,'r')
            model_rrate_prec = model_nc['TOT_PR'][24+ind_model:42+ind_model]
            model_rrate_prec *= 3600
            model_nc.close()   
        else:
            print("NWP run too old, exit")
            exit
            
        print("Blending between {} and {}".format(sprog_f, model_f)) 

        #---------------------------------------------------------------------------
        # Cross-over time definition 
        cot = cross_over_time(dt - timedelta(minutes=180), min_fcst, timestep, model_path, sprog_path)
        if cot == -1:
            print("Contatore a -1")
            cot = (n_timesteps-1)
        print("Punto di flesso: {}".format(cot))

        if cot:
            blend = np.empty(shape=(n_timesteps,1400,1200))
            #-----------------------------------------------------------------------
            # Weights
            w = norm_sigmoid(cot/n_timesteps, n_timesteps, np.linspace(0, 1, n_timesteps))
            #-----------------------------------------------------------------------
            # Blending
            for scad in range(n_timesteps):
                blend[scad] = rot_T(sprog_prec[scad]) * w[scad] + model_rrate_prec[scad] * (1-w[scad])

            outfile = OUTDIR + "/blend_{}.h5".format(dt.strftime("%Y%m%d%H%M"))
            export_hdf(os.path.join(OUTDIR, outfile), blend, dt+timedelta(minutes=timestep), timestep, "BLEND")

        else:
            print("Peso non definito")
                
