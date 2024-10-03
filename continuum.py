"""
Title: continuum.py
Author: Quin Aicken Davies, Heather Sinclair-Wentworth, Ethan Bull
Date: 10/05/24

Attempts to normalise the spectrum.
"""
import numpy as np
import matplotlib.pyplot as plt
from ispec_files.continuum_ispec import fit_continuum
from ispec_files.lines import read_line_regions
def continuum(wavelength_vector, old_orders, smooth_values, min_value):
    model = "Splines" # "Polynomy"
    degree = 4
    nknots = 2000 # Automatic = None: 1 spline every 5 nm
    from_resolution = 41000
    # These values currently overfit very strong lines but should be ok if we are ignoring those anyway
    # Strategy: Filter first median values and secondly MAXIMUMs in order to find the continuum
    order='median+max'
    median_wave_range=0.01
    max_wave_range=6.0
    # median_wave_range=6.0
    # max_wave_range=0.01
    strong_lines = read_line_regions('ispec_files/absorption_lines.txt')
    star_continuum_model = fit_continuum(wavelength_vector, from_resolution=from_resolution, \
                                ignore=strong_lines, \
                                nknots=nknots, degree=degree, \
                                median_wave_range=median_wave_range, \
                                max_wave_range=max_wave_range, \
                                model=model, order=order, \
                                automatic_strong_line_detection=True, \
                                strong_line_probability=0.5, \
                                use_errors_for_fitting=False)
    
    # Continuum normalisation
    if len(smooth_values) < len(old_orders):
        smooth_values = np.append(smooth_values, 0)
    elif len(smooth_values) > len(old_orders):
        smooth_values = smooth_values[:len(old_orders)]
    for i, order in enumerate(old_orders):
        continuum = star_continuum_model(order[:,0]) - smooth_values[i] + min_value
        old_orders[i][:,1] /= continuum
    return old_orders