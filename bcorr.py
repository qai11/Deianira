"""
Title: bcorr.py
Author: Quin Aicken Davies, Heather Sinclair-Wentworth, Ethan Bull
Date: 11/03/24

Description: Takes the '.mat' files from Megara and loads them into the pipeline. 
"""

import matplotlib.pyplot as plt
from Barycentric_correction_iSpec import calculate_barycentric_velocity_correction
import numpy as np

def bcorr(long_array, arrays_with_names, ra=None, dec=None): 
    initial_bcorr = arrays_with_names['bcorr'][0][0]

    if initial_bcorr.size == 0:
        'Calls Barycentric correction calculation if not in the .mat file'             
        datetime = [arrays_with_names['jd'].ravel()[0].item()]
        # if datetime[0][0]=='\'' or datetime[0][0]=='\"':
        #     datetime[0] = datetime[0][1:-1]
        #     datetime = datetime[0]
        
        if ra == None:
            ra = arrays_with_names['RA_j2000'].ravel()[0].item()
            dec = arrays_with_names['DEC_j2000'].ravel()[0].item()
        #split strings in to list of floats
        coordinates = [j for k in [[float(x) for x in ra.split()], [float(x) for x in dec.split()]] for j in k] #this prob wont work check later lol
        barycorr = calculate_barycentric_velocity_correction(datetime, coordinates, deq=0)
        print(f'Calculated barycentric correction: {barycorr}')
        c_light = 299792  # Speed of light in km/s
        d_lambda = barycorr * (long_array[:, 0] / c_light)
        if arrays_with_names["starname"].ravel()[0].item() == "Cal_Dark":
            d_lambda = 0
        corrected_long_array = long_array[:, 0] + d_lambda

        # Convert the list of corrected wavelengths to a NumPy array
        corrected_long_array = corrected_long_array.T
    else:
        """If the barycentric correction is in the .mat file, use that."""
        #Find and add in the barycentric correction into the dataset
        c_light = 299792  # Speed of light in km/s
        barycorr = arrays_with_names['bcorr'].ravel()[0].item()  # Barycentric correction in km/s
        d_lambda = barycorr * (long_array[:, 0] / c_light)
        
        if arrays_with_names["starname"].ravel()[0].item() == "Cal_Dark":
            d_lambda = 0
        # print(arrays_with_names["RA_j2000"].ravel())
        # if arrays_with_names["RA_j2000"].ravel()[0].size == 0 or "00 00 00" in arrays_with_names["RA_j2000"].ravel()[0].item():
        #     d_lambda = 0
        #     print("Skipped")
        if arrays_with_names["RA_j2000"].ravel()[0].size == 0:
            print("THERES NO COORDS HELP ME PLS")
            ra = input("Enter the RA of the star: ")
            dec = input("Enter the DEC of the star: ")
            datetime = [arrays_with_names['jd'].ravel()[0].item()]
            coordinates = [j for k in [[float(x) for x in ra.split()], [float(x) for x in dec.split()]] for j in k] #this prob wont work check later lol
            barycorr = calculate_barycentric_velocity_correction(datetime, coordinates, deq=0)
            d_lambda = barycorr * (long_array[:, 0] / c_light)
        corrected_long_array = long_array[:, 0] + d_lambda
        # Convert the list of corrected wavelengths to a NumPy array
        corrected_long_array = corrected_long_array.T
        # print(barycorr)
        
    return corrected_long_array, barycorr