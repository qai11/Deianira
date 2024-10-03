"""
Title: Deianira.py
Author: Quin Aicken Davies, Heather Sinclair-Wentworth, Ethan Bull
Date: 11/03/24

Description: This is the main control file for running the modules of
Deianira. It opens the data, creates the cube, merges the orders, applies
barcentric correction, and creates the fits files for iSpec use.
"""
#%%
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

warnings.filterwarnings("ignore")
#%%
# current_path = os.path.dirname(os.path.abspath(__file__))

'''For opening the data and showing the arrangement of the headers'''
start=time.time()
#Define stars to reduce as list of strings
# star_name = ['hd_69123']
# if star_name == None:
#     star_name = input('Enter the name of the star: ')

#Checks if the reduced data path is already defined    
# reduced_data = '/home/users/ebu36/data/ASTR690/MEGARA/REDUCED_DATA_EXOPLANETS/'
reduced_data = '/home/users/ebu36/data/ASTR211_2024/reduced_data/'
if reduced_data == None:
    reduced_data = input('Enter the path to the reduced data: ')

#Checks if the post reduced data path is already defined
# post_reduced_data = '/home/users/ebu36/data/ASTR690/SAUCE/echelle_fits/SAUCE_stars/'
post_reduced_data = '/home/users/ebu36/data/ASTR211_2024/deianira_files/'
if post_reduced_data == None:
    post_reduced_data = input('Enter the path to the reduced data: ')


def run_deianira(star_name):
    reduced_data = '/home/users/ebu36/data/ASTR211_2024/reduced_data/'
    post_reduced_data = '/home/users/ebu36/data/ASTR211_2024/deianira_files/'
    star_start = time.time()
    data_path = reduced_data + star_name + '/'

    if not os.path.exists(data_path):
        return None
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
            column_list, wavelength_vector = vector(column_list)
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
            norm_orders = continuum(wavelength_vector, old_orders, smooth_values, min_value)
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

    star_end = time.time()
    print(f'It took {star_end-star_start} seconds to run {star_name}.')

# run_deianira(star_name[0], reduced_data, post_reduced_data)
#SAUCE
star_list = ascii.read('/home/users/ebu36/data/ASTR690/SAUCE/code/setup_files/observing_list.csv')
for i, name in enumerate(star_list['HD_ID']):
    star_list['HD_ID'][i] = ' '.join(str(name).split()).lower().replace(' ', '_')

stars = star_list['HD_ID']
print(f'{len(stars)+1} stars to reduce.')
stars = ['jupiter']


#GBS
# stars = ['HD_100407', 'HD_157244', 'HD_128620', 'HD_128621', 'HD_160691', 'HD_209100', 'HD_146233', 'HD_188887',
#             'HD_220572', 'HD_189319', 'HD_201891', 'HD_220009', 'HD_102870', 'HD_149661', 'HD_140538', 'HD_168723', 'HD_131977']
# stars = [x.upper() for x in star_list]
# stars = ['moon']
try:
    pool = Pool(os.cpu_count()-1)
    pool.map(run_deianira, stars)
finally:
    pool.close()
    pool.join()
end = time.time()
print(f'It took {end-start} seconds to run Deianira.')