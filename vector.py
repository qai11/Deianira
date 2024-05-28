import numpy as np
import matplotlib.pyplot as plt

def vector(column_list):
    #chop off end orders to simplify life :)))
    removed = []
    min_wave = 4200
    max_wave = 7200
    for i, order in enumerate(column_list):
        if any(order[:,0] < min_wave) or any(order[:,0] > max_wave):
            removed.append(i)
    removed = list(set(removed))
    column_list = [l for k, l in enumerate(column_list) if k not in removed]
    
    #find delta wavelength in first order to generate vector
    delta_wave = np.mean(np.diff(column_list[0][:,0]))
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