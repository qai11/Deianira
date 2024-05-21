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
star_name = ['hd_111998']
if star_name == None:
    star_name = input('Enter the name of the star: ')

#Checks if the reduced data path is already defined    
reduced_data = '/home/users/ebu36/data/ASTR690/MEGARA/REDUCED_DATA/'
if reduced_data == None:
    reduced_data = input('Enter the path to the reduced data: ')

#Checks if the post reduced data path is already defined
post_reduced_data = '/home/users/ebu36/data/ASTR690/SAUCE/echelle_fits/'
if post_reduced_data == None:
    post_reduced_data = input('Enter the path to the reduced data: ')


def run_deianira(star_name, reduced_data, post_reduced_data):
    data_path = reduced_data + star_name + '/'

    if not os.path.exists(data_path):
        return None
    # Find all files in the path that match the pattern *_reduced.fits
    file_pattern = data_path + 'J*.mat'
    reduced_files = glob.glob(file_pattern)

    for file in reduced_files:
        '''Load directly from the unmerged orders in .mat'''
        j_data, max_length = open_mats(file)
        
        '''Create the cube'''
        column_list, arrays_with_names = create_cube(file, j_data, max_length)
        
        '''Move to wavelength vector'''
        column_list, wavelength_vector = vector(column_list)
        
        '''Merge the orders'''
        wavelength_vector, old_orders, smooth_values, min_value = order_merge(column_list, wavelength_vector)
        
        '''Attempt to continuum fit'''
        norm_orders = continuum(wavelength_vector, old_orders, smooth_values, min_value)
        norm_array = order_merge(norm_orders, wavelength_vector,continuum=True)[0]
        
        '''Barycentric correction'''
        corrected_long_array = bcorr(norm_array, arrays_with_names)

        '''Create the fits files'''
        create_fits(arrays_with_names,corrected_long_array, norm_array, post_reduced_data, star_name, file)

#%%
run_deianira(star_name[0], reduced_data, post_reduced_data)

# star_list = ascii.read('/home/users/ebu36/data/ASTR690/SAUCE/observing_list.csv')
# for i, name in enumerate(star_list['HD_ID']):
#     star_list['HD_ID'][i] = ' '.join(str(name).split()).lower().replace(' ', '_')

# for i in star_list['HD_ID']:
#     star_start = time.time()
#     run_deianira(i, reduced_data, post_reduced_data)
#     star_end = time.time()
#     print(f'It took {star_end-star_start} seconds to run {i}.')

end = time.time()
print(f'It took {end-start} seconds to run Deianira.')