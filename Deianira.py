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
import numpy as np
import scipy
import matplotlib.pyplot as plt
import glob
import os
import warnings
import matplotlib.pyplot as plt
import pandas as pd
from scipy.io import loadmat

from Barycentric_correction_iSpec import calculate_barycentric_velocity_correction
from create_cube import create_cube
from bcorr import bcorr
from create_fits import create_fits
from order_merge import order_merge
from open_mats import open_mats
from vector import vector

warnings.filterwarnings("ignore")
#%%

# current_path = os.path.dirname(os.path.abspath(__file__))

'''For opening the data and showing the arrangement of the headers'''

#Define stars to reduce as list of strings
star_name = ["ngc_2808"]
if star_name == None:
    star_name = input('Enter the name of the star: ')

#Checks if the reduced data path is already defined    
reduced_data = '/home/users/hsi63/Masters/HERC/Megara/Reduced_Data/'
if reduced_data == None:
    reduced_data = input('Enter the path to the reduced data: ')

#Checks if the post reduced data path is already defined
post_reduced_data = '/home/users/hsi63/Masters/heather-masters/Meg_Fits/'
if post_reduced_data == None:
    post_reduced_data = input('Enter the path to the reduced data: ')


def run_deianira(star_name, reduced_data, post_reduced_data, ra=None, dec=None):
    path = reduced_data + star_name + '/'


    # Find all files in the path that match the pattern *_reduced.fits
    file_pattern = path + 'J*.mat'
    reduced_files = glob.glob(file_pattern)
    # print(reduced_files)

    for file in reduced_files:
        '''Load directly from the unmerged orders in .mat'''
        j_data, max_length = open_mats(file)
        # print(file)
        
        '''Create the cube'''
        column_list, arrays_with_names = create_cube(file, j_data, max_length)
        
        '''Move to wavelength vector'''
        column_list, wavelength_vector = vector(column_list)
        
        '''Merge the orders'''
        long_array = order_merge(column_list)
        # corrected_long_array = long_array
        '''Barycentric correction'''
        corrected_long_array, barycorr = bcorr(long_array, arrays_with_names, ra, dec)
        
        '''Create the fits files'''
        create_fits(arrays_with_names,corrected_long_array, long_array, post_reduced_data, star_name, file)
    return(column_list, arrays_with_names, wavelength_vector, long_array, corrected_long_array)

#%%

# ra = "00 00 00"
# dec = "00 00 00"

# ra = "19 10 52"
# dec = "-59 59 04"

# ra = "09 12 03.1"
# dec = "-64 51 48.6"

for i in star_name:
    column_list, arrays_with_names, wavelength_vector, long_array, corrected_long_array = run_deianira(i, reduced_data, post_reduced_data)
# %%
