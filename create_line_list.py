from astropy.io import fits
import numpy as np
import matplotlib.pyplot as plt

file_sp = '69EA86B99Ec_pp_e2ds_AB.fits'
file_wave = 'spip_wave_sol.fits'

sp = fits.getdata(file_sp)
wave_sol = fits.getdata(file_wave)


for iord in range(sp.shape[0]):
    plt.plot(wave_sol[iord], sp[iord], label=f'Order {iord}')
plt.xlabel('Wavelength (Angstrom)')
plt.ylabel('Flux')
plt.show()