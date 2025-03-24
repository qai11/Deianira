"""
Title: vector.py
Author: Quin Aicken Davies, Heather Sinclair-Wentworth, Ethan Bull
Date: 09/05/24

Description: Moves the orders into a single wavelength vector. 
"""

import numpy as np
import matplotlib.pyplot as plt

def vector(column_list, min_wave = None, max_wave = None):
    #chop off end orders to simplify life :)))
    removed = []
    if min_wave is None:
        min_wave = 4200
    if max_wave is None:
        max_wave = 7200
    for i, order in enumerate(column_list):
        if any(order[:,0] < min_wave) or any(order[:,0] > max_wave):
            removed.append(i)
    removed = list(set(removed))
    column_list = [l for k, l in enumerate(column_list) if k not in removed]
    
    #find delta wavelength in first order to generate vector
    delta_wave = 0.01025
    #build monotonically increasing wavelength vector that contains all wavelengths
    #of all orders
    wavelength_vector = np.arange(min_wave, max_wave, delta_wave)
    #interpolate each order so it fits the wavelength vector
    for i, order in enumerate(column_list):
        #cut the wavelength vector so it only contains the wavelengths of the order
        order_vector = wavelength_vector[wavelength_vector >= order[0,0]]
        order_vector = order_vector[order_vector <= order[-1,0]]
        #interpolate the order to the wavelength vector
        intensity_vector = np.interp(order_vector, order[:,0], order[:,1])
        column_list[i] = np.column_stack((order_vector, intensity_vector))
    return column_list, wavelength_vector