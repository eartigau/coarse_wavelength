import numpy as np
from astropy.io import fits
import matplotlib.pyplot as plt

file = '25D0A0B2E6f_pp_loco_AB.fits'
im = fits.getdata(file)
h = fits.getheader(file)

# fetch that info from params
NORDERS = 49

# width of an order in the LL
w = im.shape[0]//NORDERS

# find the middle of the array
mid = im.shape[1]//2

# median trace profile of the center of the image
med =  np.nanmedian(im[:,mid-100:mid+100],axis=1)

# Reshape the median profile to have NORDERS rows
med = med.reshape(NORDERS, med.shape[0]//NORDERS)

# normalize each order to a mean of 1
for iord in range(NORDERS):
    segment = med[iord]
    segment /= np.nansum(segment)

# we find the flux at the edges of the trace for each order. The total
# edge flux should be small and account for <1% of the total flux.
flux_edge = med[:,0] + med[:,-1]
flux_left = med[:,0]
flux_right = med[:,-1]

fig, ax = plt.subplots(figsize=(12, 6), nrows=1, ncols=2)

ax[0].imshow(med.T, aspect='auto', cmap='inferno',
           interpolation='nearest', origin='lower',
           extent=[0, NORDERS, 0, med.shape[1]])
#ax[0].colorbar(label='Normalized Flux')
ax[0].set_title('Line List Image')
ax[0].set_ylabel('Pixel')
ax[0].set_xlabel('Order Number')

ax[1].plot(flux_edge, label='Total Edge Flux')
ax[1].plot(flux_left, label='Left Edge Flux',alpha=0.5)
ax[1].plot(flux_right, label='Right Edge Flux',alpha=0.5)
ax[1].set_xlabel('Order Number')
ax[1].set_ylabel('Edge Flux')
ax[1].set_title('Edge Flux of Each Order in the Line List')
ax[1].grid()
ax[1].axhline(y=0.01, color='r', linestyle='--', label='1% Threshold')
ax[1].legend()
plt.tight_layout()
plt.show()

# check that the edge flux is less than 1% of the total flux for all orders