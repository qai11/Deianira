"""
Title: Deianira.py
Author: Quin Aicken Davies, Heather Sinclair-Wentworth, Ethan Bull
Date: 11/03/24

Description: This is the main control file for running the modules of
Deianira. It opens the data, creates the cube, merges the orders, applies
barcentric correction, and creates the fits files for iSpec use.
"""

from astropy.io import fits
from astropy.io import ascii
import numpy as np
import scipy
import matplotlib.pyplot as plt
import glob
import os
import warnings
import pandas as pd
from scipy.io import loadmat
import time
from multiprocessing import Pool

# from ispec_files.Barycentric_correction_iSpec import calculate_barycentric_velocity_correction
from create_cube import create_cube
from bcorr import bcorr
from create_fits import create_fits
from order_merge import order_merge
from open_mats import open_mats
from vector import vector
from continuum import continuum
from errors import add_err_to_fits

warnings.filterwarnings("ignore")

start=time.time()

def run_deianira(star_name):
    raw_data = '/home/users/ebu36/data/ASTR690/MEGARA/RAW_DATA_EXOPLANETS/' #raw HERCULES fits files
    reduced_data = '/home/users/ebu36/data/ASTR690/MEGARA/REDUCED_DATA_EXOPLANETS/' #MEGARA matlab files
    post_reduced_data = '/home/users/ebu36/data/tellurics_workshop/deianira_files/' #Deianira fits files
    star_start = time.time()
    data_path = reduced_data + star_name + '/'
    min_wave=None #None for default, set to int for angstroms
    max_wave=11000 #None for default, set to int for angstroms
    
    
    if not os.path.exists(post_reduced_data):
        os.makedirs(post_reduced_data)

    if not os.path.exists(data_path):
        print(ValueError(f'The star {star_name} does not have reduced MEGARA data at {data_path}. Please check the path and try again.'))
        return None
    # Find all the raw files for error calculation later
    raw_files = glob.glob(raw_data + '**/' + '*.fit*')
    
    # set up dataframe to track star name and location of each raw file. This may take some time, if there are many files.
    census = pd.DataFrame(columns=['star_name', 'file_name', 'file_loc'])
    for i, file in enumerate(raw_files):
        with fits.open(file) as hdul:
            star_name_raw = hdul[0].header['OBJECT']
        census = pd.concat([census,pd.DataFrame({'star_name': star_name_raw, 'file_name': file[file.rindex('/')+1:], 'file_loc': file}, index = [0])], ignore_index=True)
        if (i+1)%10 == 0:
            print(f'{i+1}/{len(raw_files)} raw files added to census.')
        elif i==len(raw_files):
            print('Census completed.')

    # Find all files in the path that match the pattern *_reduced.fits
    file_pattern = data_path + 'J*.mat'
    reduced_files = glob.glob(file_pattern)
    for file in reduced_files:
        try:
            '''Load directly from the unmerged orders in .mat'''
            j_data, max_length = open_mats(file)
        except:
            print(f'Problem opening {file}.')
            continue
        
        try:
            '''Create the cube'''
            column_list, arrays_with_names = create_cube(file, j_data, max_length)
        except:
            print(f'Problem creating the cube for {file}.')
            continue
        
        try:
            '''Move to wavelength vector'''
            column_list, wavelength_vector = vector(column_list, min_wave = min_wave, max_wave = max_wave)
        except:
            print(f'Problem creating the wavelength vector for {file}.')
            continue
        
        try:
            '''Merge the orders'''
            wavelength_vector, old_orders, smooth_values, min_value = order_merge(column_list, wavelength_vector)
        except:
            print(f'Problem merging the orders for {file}.')
            continue
        
        try:
            '''Attempt to continuum fit'''
            norm_orders = continuum(wavelength_vector, old_orders, smooth_values, min_value) #It is known that this procedure does not handel emission well at all...
        except:
            print(f'Problem fitting the continuum for {file}.')
            continue
        
        try:
            '''Merge the orders'''
            norm_array = order_merge(norm_orders, wavelength_vector,continuum=True)[0]
        except: 
            print(f'Problem merging the orders (second pass) for {file}.')
            continue
        
        try:
            '''Barycentric correction'''
            corrected_long_array = bcorr(norm_array, arrays_with_names)
        except:
            print(f'Problem with barycentric correction for {file}.')
            continue
        
        try:
            '''Create the fits files'''
            create_fits(arrays_with_names,corrected_long_array, norm_array, post_reduced_data, star_name, file)
        except:
            print(f'Problem creating the fits files for {file}.')
            continue
    # add error to fits files
    '''Add error to fits files'''
    try:
        add_err_to_fits(star_name, census, post_reduced_data)
    except:
        print(f'Problem adding error to fits files for {star_name}.')

    star_end = time.time()
    print(f'It took {star_end-star_start} seconds to run {star_name}.')

#SAUCE
# star_list = ascii.read('/home/users/ebu36/data/ASTR690/SAUCE/code/setup_files/observing_list.csv')
# for i, name in enumerate(star_list['HD_ID']):
#     star_list['HD_ID'][i] = ' '.join(str(name).split()).lower().replace(' ', '_')

# stars = star_list['HD_ID']
# print(f'{len(stars)+1} stars to reduce.')

#GBS
# stars = ['HD_100407', 'HD_157244', 'HD_128620', 'HD_128621', 'HD_160691', 'HD_209100', 'HD_146233', 'HD_188887',
#             'HD_220572', 'HD_189319', 'HD_201891', 'HD_220009', 'HD_102870', 'HD_149661', 'HD_140538', 'HD_168723', 'HD_131977']
# stars = [x.upper() for x in star_list]
# stars = ['moon']

stars = ['hd_160691'] #Must be list of strings
if type(stars) != list:
    raise ValueError('names of stars to reduce must be a list of string(s).')
try:
    pool = Pool(os.cpu_count()-1)
    pool.map(run_deianira, stars)
finally:
    pool.close()
    pool.join()
end = time.time()
print(f'It took {end-start} seconds to run Deianira.')