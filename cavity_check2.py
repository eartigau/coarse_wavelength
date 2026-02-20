from astropy.io import fits
import numpy as np
import matplotlib.pyplot as plt
from astropy.table import Table

hc_table= Table.read('assets/J_ApJS_195_24_table2.dat.fits')

wave0 = np.load('wavelengths-cooldown12.npy')

fp_file = 'ilocater/cooldown13_composite_fp_hxrg_pp_q2dsff_A.fits'
hc_file = 'ilocater/cooldown13_composite_hc_hxrg_pp_q2dsff_A.fits'



iord = 3
fp = fits.getdata(fp_file)[iord]
hc = fits.getdata(hc_file)[iord]
tbl = Table.read(f'/Users/eartigau/spip/ilocater/temporary/wave_order_{iord}.csv')
wave = tbl['wavelength'].data


peaks =  (fp>np.roll(fp, 2)) & (fp>np.roll(fp, -2)) &(fp>np.roll(fp, 1)) & (fp>np.roll(fp, -1)) & (fp>np.nanpercentile(fp, 70))


# Plot red circles where peaks == True
peak_indices = np.where(peaks)[0][1:-1]

npeaks = len(peak_indices)-1
pix_first = peak_indices[0]
pix_last = peak_indices[-1]

print(wave[pix_first], wave[pix_last], npeaks)

print(pix_first, pix_last, npeaks)


"""
NFP_first*wave_first = NFP_last*wave_last 
NFP_first = NFP_last + npeaks

(NFP_last + npeaks)*wave_first = NFP_last*wave_last

NFP_last*(wave_first - wave_last) = -npeaks*wave_first
NFP_last = -npeaks*wave_first/(wave_first - wave_last)

cavity = NFP_last*wave_last

"""

cavity = -npeaks*wave[pix_first]*wave[pix_last]/(wave[pix_first] - wave[pix_last])

print(cavity )



fig, ax = plt.subplots(figsize=(10, 6), nrows = 2, sharex=True)
ax[0].plot(wave, fp, label='FP')
ax[0].plot(wave[peak_indices], fp[peak_indices], 'ro', markersize=6, label='Peaks')
ax[1].plot(wave, hc, label='HC')

# Add vertical lines at HC table wavelengths that fall within wave range
wave_min, wave_max = wave.min(), wave.max()
hc_lines = hc_table['lambda'].data
valid_lines = hc_lines[(hc_lines >= wave_min) & (hc_lines <= wave_max)]
for line_wave in valid_lines:
    ax[1].axvline(line_wave, color='red', alpha=0.5, linewidth=0.8)

ax[0].legend()
ax[1].legend()

plt.show()