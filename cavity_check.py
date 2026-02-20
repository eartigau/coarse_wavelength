from astropy.io import fits
import numpy as np
import matplotlib.pyplot as plt

wave0 = np.load('wavelengths-cooldown12.npy')

sp_file = 'ilocater/cooldown13_composite_fp_hxrg_pp_q2dsff_A.fits'

sp = fits.getdata(sp_file)


sp5 = sp[5]

peaks = (sp5>np.roll(sp5, 1)) & (sp5>np.roll(sp5, -1)) & (sp5>np.nanpercentile(sp5, 50))


wave_ref = wave0[2::3][5]

plt.plot(sp[5])

# Plot red circles where peaks == True
peak_indices = np.where(peaks)[0][1:-1]

npeaks = len(peak_indices)-1
pix_first = peak_indices[0]
pix_last = peak_indices[-1]

print(wave_ref[pix_first], wave_ref[pix_last], npeaks)

print(pix_first, pix_last, npeaks)


"""
NFP_first*wave_first = NFP_last*wave_last 
NFP_first = NFP_last + npeaks

(NFP_last + npeaks)*wave_first = NFP_last*wave_last

NFP_last*(wave_first - wave_last) = -npeaks*wave_first
NFP_last = -npeaks*wave_first/(wave_first - wave_last)

cavity = NFP_last*wave_last

"""

cavity = -npeaks*wave_ref[pix_first]*wave_ref[pix_last]/(wave_ref[pix_first] - wave_ref[pix_last])

print(cavity )



plt.plot(peak_indices, sp5[peak_indices], 'ro', markersize=8, label='Peaks')
plt.legend()

plt.show()