"""
Title: order_merge.py
Author: Quin Aicken Davies, Heather Sinclair-Wentworth, Ethan Bull
Date: 11/03/24

Description: This module takes column_list, a list of numpy arrays, each containing 
a wavelength and intensity column, and merges the overlapping regions of the spectra. 
The overlapping regions are weighted by the sigmoid function of the wavelength values, 
and the weighted average is calculated. The weighted average is then added to the smoothed 
spectrum. The module returns a single numpy array containing the merged spectra.
"""
import numpy as np
import matplotlib.pyplot as plt
import scipy

#Defining the Sigmoid function for weighted average
# def sigmoid(x): #x is an array
#     delta_x = max(x)-min(x)
#     new_x = (x-min(x))-delta_x/2
#     return (1 / (1 + np.exp(-new_x)))

# def line(x, m, b):
#     return m*x + b

# def parabola(x, a, b, c):
#     return a*x**2 + b*x + c

def order_merge(column_list, wavelength_vector,continuum = False):
    old_orders = []
    for i in column_list:
        old_orders.append(i.copy())
    
    smooth_values = [0]
    #Takes the column list, find where the spectra overlap and cut them both in between.
    for i, order in enumerate(column_list):
        ##################################################
        #BEGIN ORDER MERGING
        ##################################################
        try:
            next_order = column_list[i+1]#Defining the second order
        except:
            continue
        if len(order[:,0])==0:
            continue
        wave_max = order[-1,0]
        wave_min = next_order[0,0]
        wave_mean = (wave_max + wave_min)/2
        #find the overlapping region
        overlap = order[:,0] >= wave_min
        overlap_next = next_order[:,0] <= wave_max
        if continuum == True:
            overlap_diff = 0
        elif wave_min < wave_max:
            overlap_diff = np.mean(order[overlap,1]) - np.mean(next_order[overlap_next,1])
        else:
            overlap_diff = 0
        #shift the second order to match the first
        next_order[:,1] = next_order[:,1] + overlap_diff
        smooth_values.append(overlap_diff)
        if (wave_min < wave_max):
            weights = 1 - (np.arctan(order[overlap,0]-wave_mean)/np.pi + 0.5)
            next_weights = np.arctan(next_order[overlap_next,0]-wave_mean)/np.pi + 0.5
            order[overlap,1] = order[overlap,1]*weights + np.interp(order[overlap,0], next_order[overlap_next,0], next_order[overlap_next,1]*next_weights)
        next_order = np.delete(next_order, overlap_next, axis=0)
        ##################################################
        #END ORDER MERGING
        ##################################################
        #save the orders
        column_list[i] = order
        column_list[i+1] = next_order
    # Concatenate all arrays into one long array
    long_array = np.concatenate(column_list)
    if continuum:
        min_value = 0
    else:
        min_value = min(long_array[:,1])
    long_array[:,1] -= min_value

    #Projecting orders back onto the wavelength vector
    wavelength_vector = np.column_stack((wavelength_vector, np.zeros(len(wavelength_vector))))
    indices = np.nonzero(np.in1d(wavelength_vector[:,0],long_array[:,0]))
    wavelength_vector[indices,1] = long_array[:,1]
    return wavelength_vector, old_orders, smooth_values, min_value
    #return long_array