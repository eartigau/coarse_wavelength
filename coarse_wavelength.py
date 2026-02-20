"""
===============================================================================
Code Steps (matches main code steps):
===============================================================================
    1. Change to working directory.
    2. Load and filter the Uranium-Neon line catalog.
    3. Deduplicate lines, keeping only the brightest within 20 km/s.
    4. Define function to get approximate wavelength for an order.
    5. Load hollow cathode (HC) and Fabry-Perot (FP) spectra.
    6. Prepare order list (start from middle order and alternate outwards).
    7. Initialize cavity fit and bookkeeping arrays.
    8. If enough previous solutions exist, robustly fit the cavity using all orders.
    9. Check for integer offset in cavity numbering and correct if needed.
    10. Fill missing values and robustly filter orders for cavity fit.
    11. Final robust fit to the cavity using all FP data and user validation.
    12. Main loop over orders to build wavelength solution:
        a. Extract 1D spectrum for this order.
        b. Find the NLINES brightest HC lines in this order.
        c. Find Fabry-Perot peaks for this order.
        d. Estimate the step between FP peaks and fit a polynomial to it.
        e. Normalize the step size to integer multiples of the fit.
        f. Assign a running index to each FP peak (cavity order).
        g. Remove outliers in the FP peak sequence.
        h. Create a synthetic spectrum with spikes at the HC line positions.
        i. Get the approximate wavelength range for this order.
        j. Estimate the range of possible FP cavity orders for this order.
        k. Try all possible FP cavity order guesses and find the best alignment.
        l. Normalize the nvalid2 array for plotting.
        m. Plot the results and ask the user for validation.
        n. If user accepts, save the wavelength solution and pickle.
    13. Build the final 2D wavelength solution for all orders:
        a. For each order, fit a Chebyshev polynomial to the wavelength solution.
        b. Smooth the Chebyshev coefficients across orders to remove outliers.
        c. For each order, compute the final wavelength solution and store coefficients in header.
    14. Save the final wavelength solution to a FITS file.
    15. Save the cavity fit coefficients to a file.
    16. Plot the final wavelength solution for all orders.
===============================================================================
"""

from astropy.io import fits
import numpy as np
import matplotlib.pyplot as plt
from astropy.table import Table
from scipy.optimize import curve_fit
import os
import argparse
import scipy.optimize
from tqdm import tqdm
from typing import List, Optional, Union, Any, Tuple
from scipy.signal import medfilt
import scipy
from scipy.interpolate import InterpolatedUnivariateSpline as ius
from etienne_tools import lowpassfilter
import pickle
import glob
import urllib.request
import warnings
from scipy.optimize import OptimizeWarning
from datetime import datetime
import yaml

# Suppress numpy warnings
np.seterr(all='ignore')
warnings.filterwarnings('ignore', category=RuntimeWarning)

# --- Utility Functions --------------------------------------------------------

def log_msg(msg: str, value=None) -> None:
    """Print a formatted message with timestamp and optional value."""
    timestamp = datetime.now().strftime('%H:%M:%S.%f')[:-3]
    if value is not None:
        print(f'{timestamp} | {msg} {value}')
    else:
        print(f'{timestamp} | {msg}')

def save_pickle(data: object, filename: str) -> None:
    """Save data to a pickle file."""
    with open(filename, 'wb') as f:
        pickle.dump(data, f)

def load_pickle(filename: str) -> object:
    """Load data from a pickle file."""
    with open(filename, 'rb') as f:
        return pickle.load(f)

def write_readme(output_dir: str, instrument_name: str, in_folder: str, hc_file: str, fp_file: str) -> None:
    """Write a self-explanatory README.md describing the run and usage."""
    content = f"""
# SPIP Coarse Wavelength Solution

This folder contains intermediate and final results for building a coarse wavelength solution using one hollow cathode (HC) lamp exposure and one Fabry–Perot (FP) exposure.

## Overview
- Instrument: {instrument_name}
- Input folder: {in_folder}
- Selected HC file (DPRTYPE=HCONE_HCONE): {os.path.basename(hc_file)}
- Selected FP file (DPRTYPE=FP_FP): {os.path.basename(fp_file)}
- Catalog source: Uranium–Neon lines from CDS (downloaded automatically if missing)
- Configuration: See config.yaml for instrument-specific parameters

## Requirements
- Python 3.9+
- Packages: astropy, numpy, scipy, matplotlib, tqdm, pandas, PyYAML

Install (conda or pip):
```
pip install astropy numpy scipy matplotlib tqdm pandas PyYAML
```

## How To Run
- Basic usage with instrument name (from repository root):
```
python coarse_wavelength.py iLocater
```
- Interactive mode (no arguments - select instrument from list):
```
python coarse_wavelength.py
```
- Custom output subfolder name:
```
python coarse_wavelength.py iLocater --output-name custom_output
```
- Quick catalog-only check (no processing):
```
SPIP_ONLY_DOWNLOAD=1 python coarse_wavelength.py iLocater
```

## Outputs (written here)
- wave_order_XX.csv/.pkl: Per-order wavelength solutions and FP match details
- {{instrument_name}}_{{YYYY-MM-DD}}_wave_sol.fits: 2D wavelength solution across all orders
- cavity_length_ll_fit.dat: Cavity fit coefficients

## Notes
- If multiple HC or FP files are detected in the input folder, the script will prompt you to select one by index.
- Intermediate plots will appear during processing for validation when needed.
- The script avoids common numerical warnings and improves robustness for peak detection.
"""
    try:
        with open(os.path.join(output_dir, 'README.md'), 'w') as f:
            f.write(content)
    except Exception:
        pass

def mad(v: np.ndarray) -> float:
    """Compute the median absolute deviation (MAD) of an array."""
    return np.nanmedian(np.abs(v - np.nanmedian(v)))

def gauss(x: float, mu: float, amp: float, sigma: float, zp: float) -> float:
    """Gaussian function."""
    return amp * np.exp(-0.5 * ((x - mu) / sigma) ** 2) + zp

def get_lines_pix(sp_tmp, fp = False):
    """
    Detect spectral line peaks and estimate their positions, FWHM, and amplitudes.
    """
    sp = np.array(sp_tmp.copy(), dtype=float)

    # --- Remove low-frequency background for HC spectra ---
    if not fp:
        sp -= lowpassfilter(sp, 15)

    # --- Clean up spectrum: set non-finite and edge values to zero ---
    sp[~np.isfinite(sp)] = 0
    sp[0:5] = 0
    sp[-5:] = 0

    # --- Find local maxima (peaks) in the spectrum ---
    peaks = np.where((sp > np.roll(sp, 1)) & (sp > np.roll(sp, -1)))[0]

    peaks_pixels = []
    peaks_max = []
    fwhm_pixels = []

    for ipeak in range(len(peaks)):
        if not fp:
            # Guard against zero or negative peak values to avoid division warnings
            peak_val = sp[peaks[ipeak]]
            if peak_val <= 0:
                continue
            # Ensure slice has expected length
            if (peaks[ipeak]-1 < 0) or (peaks[ipeak]+2 > len(sp)):
                continue
            pixidbit = [-1, 0, 1]
            pixbit = sp[peaks[ipeak]-1:peaks[ipeak]+2] / peak_val
            # Skip invalid or negative normalized neighborhood
            if (pixbit.size != 3) or (np.min(pixbit) < 0) or (not np.all(np.isfinite(pixbit))):
                continue
            fit = np.polyfit(pixidbit, pixbit, 2)
            fwhm = 2 * np.sqrt(np.abs(-0.5 / fit[0]))
            if (not np.isfinite(fwhm)) or (fwhm < 1) or (fwhm > 5):
                continue
            peak_pos = -0.5 * fit[1] / fit[0]
            peaks_pixels.append(peak_pos + peaks[ipeak])
            fwhm_pixels.append(fwhm)
            peaks_max.append(peak_val)
        else:
            # Skip first/last peaks and ensure a meaningful window
            if ipeak == 0 or ipeak == len(peaks) - 1:
                continue
            w = (peaks[ipeak+1] - peaks[ipeak-1]) / 4.0
            w = int(np.round(w))
            if w < 1:
                continue
            start = peaks[ipeak] - w
            end = peaks[ipeak] + w + 1
            if (start < 0) or (end > len(sp)):
                continue
            pixidbit = np.arange(-w, w+1)
            pixbit = sp[start:end]
            if (pixbit.size != (2*w+1)) or (np.max(pixbit) <= 0):
                continue
            try:
                # Silence covariance warnings from curve_fit for noisy peaks
                with warnings.catch_warnings():
                    warnings.simplefilter('ignore', OptimizeWarning)
                    fit, _ = scipy.optimize.curve_fit(gauss, pixidbit, pixbit, p0=[0, sp[peaks[ipeak]], 1, 0], maxfev=5000)
                fwhm = 2.35482 * fit[2]
                if (not np.isfinite(fwhm)) or (fwhm <= 0):
                    continue
                peaks_pixels.append(fit[0] + peaks[ipeak])
                fwhm_pixels.append(fwhm)
                peaks_max.append(fit[1])
            except Exception:
                continue

    mus = np.array(peaks_pixels)
    sigmas = np.array(fwhm_pixels)
    flux = np.array(peaks_max)

    # flux at pixel should be close to the peak flux
    flux_ratio =  flux/sp_tmp[np.array(mus,dtype=int)]
    # within a factor of 2 from the peak flux   
    bad = (flux_ratio < 0.5) | (flux_ratio > 2)

    flux = flux[~bad]
    mus = mus[~bad]
    sigmas = sigmas[~bad]

    # remove lines that are wrong in FWHM compared to median
    bad = (sigmas < 0.5 * np.nanmedian(sigmas)) | (sigmas > 2 * np.nanmedian(sigmas))



    keep = np.isfinite(mus) & np.isfinite(sigmas) & np.isfinite(flux) & (flux>0) & (~bad)
    mus = mus[keep]
    sigmas = sigmas[keep]
    flux = flux[keep]

    ord = np.argsort(mus)
    mus = mus[ord]
    sigmas = sigmas[ord]
    flux = flux[ord]

    if fp:
        # --- 12d. Estimate the step between FP peaks and fit a polynomial to it ---
        peak_step = np.diff(mus)
        mus = mus[1:]
        flux = flux[1:]

        for ite in range(2):
            fit, keep = robust_polyfit(mus, peak_step, FP_PEAK_STEP_POLY_DEG, 3)
            peak_step = peak_step[keep]
            mus = mus[keep]
            flux = flux[keep]

        # --- 12e. Normalize the step size to integer multiples of the fit ---
        denom = np.polyval(fit, mus)
        with np.errstate(divide='ignore', invalid='ignore'):
            nn = np.round(peak_step / denom)
        # Avoid division by zero
        nn[np.isnan(nn)] = 1
        nn[nn == 0] = 1
        peak_step = np.divide(peak_step, nn, out=peak_step.copy(), where=(nn != 0))

        # --- 12f. Assign a running index to each FP peak (cavity order) ---
        peak_count = np.zeros(len(mus), dtype=int)
        for i in range(1, len(mus)):
            step_from_last = (mus[i] - mus[i-1]) / np.polyval(fit, mus[i])
            peak_count[i] = peak_count[i-1] + np.round(step_from_last).astype(int)

        # --- 12g. Remove outliers in the FP peak sequence ---
        fit, keep = robust_polyfit(peak_count, mus, FP_PEAK_POLY_DEG, 7)

        residual = mus - np.polyval(fit, peak_count)
        #plt.plot(peak_count, residual, 'k.')
        #plt.plot(peak_count[keep], residual[keep], 'r.')
        #plt.xlabel('Peak count')
        #plt.ylabel('Residual')
        #plt.title('Residuals of FP peaks')
        #plt.show()

        mus = mus[keep]
        #mu_pix = mu_pix[keep]
        flux = flux[keep]
        peak_count = peak_count[keep]

        return mus, sigmas, flux, peak_count
    else:
        return mus, sigmas, flux

def fit_cheby(xvector: np.ndarray, yvector: np.ndarray, deg: int,
              domain: List[float], weight: Optional[np.ndarray] = None
              ) -> Union[np.ndarray, Any]:
    """
    Fit a chebyshev polynomial in form y(x) = T0(x) + T1(x) + ... Tn(x)
    returns the chebyshev polynomial coefficients
    """
    domain_cheby = 2 * (xvector - domain[0]) / (domain[1] - domain[0]) - 1
    coeffs = np.polynomial.chebyshev.chebfit(domain_cheby, yvector, deg, w=weight)
    return coeffs

def val_cheby(coeffs: np.ndarray, xvector: Union[np.ndarray, int, float],
              domain: List[float]) -> Union[np.ndarray, int, float]:
    """
    Using the output of fit_cheby calculate the fit to x  (i.e. y(x))
    where y(x) = T0(x) + T1(x) + ... Tn(x)
    """
    domain_cheby = 2 * (xvector - domain[0]) / (domain[1] - domain[0]) - 1
    yvector = np.polynomial.chebyshev.chebval(domain_cheby, coeffs)
    return yvector

def get_peak0_guess(iord):
    """
    Get the initial guess for the peak0 value.
    This function is a placeholder and should be implemented based on specific requirements.
    """



    pkls = glob.glob(os.path.join(TEMP_DIR, 'wave_order_*.pkl'))

    if len(pkls) <5:
        return np.nan

    orders = []
    peak0_guesses = []
    for pkl in pkls:
        dict_fp = load_pickle(pkl)
        orders.append(int(pkl.split('_')[-1].split('.')[0]))
        peak0_guesses.append(dict_fp['peak0_guess'])
    
    peak0_guesses = np.array(peak0_guesses)
    peak0_guesses = peak0_guesses[~np.isnan(peak0_guesses)]

    ord = np.argsort(orders)
    peak0_guesses = peak0_guesses[ord]
    orders = np.array(orders)[ord]

    fit = robust_polyfit(orders, peak0_guesses, 1, 3)[0]

    return np.polyval(fit, iord)

def robust_polyfit(x: np.ndarray, y: np.ndarray, degree: int, nsigcut: float, accept_width: Optional[float] = None) -> Tuple[np.ndarray, np.ndarray]:
    """
    Perform a robust polynomial fit to the data, iteratively rejecting outliers.
    """
    x = np.array(x, dtype=float)
    y = np.array(y, dtype=float)
    degree = np.array(degree, dtype=int)
    if accept_width is not None:
        nsigcut = 1.0
    keep = np.isfinite(y)
    nsigmax = np.inf
    fit = None
    while nsigmax > nsigcut:
        fit = np.polyfit(x[keep], y[keep], degree)
        res = y - np.polyval(fit, x)
        if accept_width is None:
            sig = np.nanmedian(np.abs(res))
        else:
            nsigcut = 1
            sig = accept_width
        if sig == 0:
            nsig = np.zeros_like(res)
            nsig[res != 0] = np.inf
        else:
            nsig = np.abs(res) / sig
        nsigmax = np.max(nsig[keep])
        keep = nsig < nsigcut
    return fit, keep

# --- MAIN PIPELINE ------------------------------------------------------------

def select_instrument_interactive(available_instruments: List[str]) -> Optional[str]:
    """Show instrument selection menu and return selected instrument or None for exit."""
    log_msg('Available instruments:')
    for i, instr in enumerate(available_instruments, start=1):
        log_msg(f'  [{i}] {instr}')
    log_msg(f'  [{len(available_instruments) + 1}] Exit')
    
    while True:
        try:
            choice = input(f'Select instrument (1-{len(available_instruments) + 1}): ')
            idx = int(choice) - 1  # Convert to 0-indexed
            
            if idx == len(available_instruments):
                log_msg('Exiting.')
                return None
            
            if 0 <= idx < len(available_instruments):
                return available_instruments[idx]
            else:
                log_msg('Invalid selection. Try again.')
        except (ValueError, IndexError):
            log_msg('Invalid input. Try again.')

if __name__ == "__main__":

    # --- 1. Parse instrument name and prepare output ---
    parser = argparse.ArgumentParser(description='Build coarse wavelength solution from HC/FP spectra using instrument-specific configuration.')
    parser.add_argument('instrument', nargs='?', default=None, help='Instrument name (must match a section in config.yaml). If not provided, you will be prompted to select.')
    parser.add_argument('--output-name', default='spip_output', help='Name of the subfolder to store intermediate and final results')
    args = parser.parse_args()

    # Load available instruments from config
    script_dir = os.path.dirname(os.path.abspath(__file__))
    config_file = os.path.join(script_dir, 'config.yaml')
    
    if not os.path.exists(config_file):
        raise FileNotFoundError(f"Configuration file not found: {config_file}")
    
    with open(config_file, 'r') as f:
        all_config = yaml.safe_load(f)
    
    available_instruments = list(all_config.keys())
    
    # Select instrument
    if args.instrument is None:
        instrument_name = select_instrument_interactive(available_instruments)
        if instrument_name is None:
            exit(0)
    else:
        instrument_name = args.instrument
        if instrument_name not in available_instruments:
            log_msg(f"Error: Instrument '{instrument_name}' not found in config.yaml")
            log_msg(f"Available instruments: {', '.join(available_instruments)}")
            exit(1)

    # TODO remove this    
    instrument_name = 'iLocater'

    # Load instrument-specific configuration
    INSTRUMENT_CONFIG = all_config[instrument_name]
    
    # Extract constants from config with explicit type conversions
    CAVITY0 = float(INSTRUMENT_CONFIG['CAVITY0'])
    WAVE_DOMAIN = list(INSTRUMENT_CONFIG['WAVE_DOMAIN'])
    N_ORDERS = int(INSTRUMENT_CONFIG['N_ORDERS'])
    WAVE_APPROX = float(INSTRUMENT_CONFIG['WAVE_APPROX'])
    NLINES = int(INSTRUMENT_CONFIG['NLINES'])
    WAVEDEGN = int(INSTRUMENT_CONFIG['WAVEDEGN'])
    FP_PEAK_STEP_POLY_DEG = int(INSTRUMENT_CONFIG['FP_PEAK_STEP_POLY_DEG'])
    FP_PEAK_POLY_DEG = int(INSTRUMENT_CONFIG['FP_PEAK_POLY_DEG'])
    FP_PEAK_KEEP_PERCENTILE = float(INSTRUMENT_CONFIG['FP_PEAK_KEEP_PERCENTILE'])
    FP_PEAK_KEEP_FACTOR = float(INSTRUMENT_CONFIG['FP_PEAK_KEEP_FACTOR'])
    FP_PEAK_STEP_WINDOW = int(INSTRUMENT_CONFIG['FP_PEAK_STEP_WINDOW'])
    FP_POLY_DEG = int(INSTRUMENT_CONFIG['FP_POLY_DEG'])
    FP_STEP_OFFS_RANGE = int(INSTRUMENT_CONFIG['FP_STEP_OFFS_RANGE'])
    FP_STEP_OFFS_STEP = int(INSTRUMENT_CONFIG['FP_STEP_OFFS_STEP'])
    FP_STEP_MAD_BINS = int(INSTRUMENT_CONFIG['FP_STEP_MAD_BINS'])
    FP_STEP_MAD_RANGE = tuple(INSTRUMENT_CONFIG['FP_STEP_MAD_RANGE'])
    FP_STEP_MAD_THRESHOLD = float(INSTRUMENT_CONFIG['FP_STEP_MAD_THRESHOLD'])
    FP_STEP_VALID_MIN = int(INSTRUMENT_CONFIG['FP_STEP_VALID_MIN'])
    CHEBY_FIT_DEG = int(INSTRUMENT_CONFIG['CHEBY_FIT_DEG'])
    ROBUST_POLYFIT_DEG = int(INSTRUMENT_CONFIG['ROBUST_POLYFIT_DEG'])
    ROBUST_POLYFIT_SIGMA = float(INSTRUMENT_CONFIG['ROBUST_POLYFIT_SIGMA'])
    hc_window_kms = INSTRUMENT_CONFIG['hc_window_kms']
    
    in_folder = os.path.abspath(INSTRUMENT_CONFIG['DATA_FOLDER'])
    OUTPUT_DIR = os.path.abspath(INSTRUMENT_CONFIG['OUTPUT_FOLDER'])
    TEMP_DIR = os.path.join(in_folder, 'temporary')
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    os.makedirs(TEMP_DIR, exist_ok=True)

    # Token file to remember selected files
    TOKEN_FILE = os.path.join(OUTPUT_DIR, '.file_selection_token')

    def find_spectra(folder: str):
        fits_files = [os.path.join(folder, f) for f in os.listdir(folder) if f.lower().endswith('.fits')]
        hc_files = []
        fp_files = []
        for f in fits_files:
            try:
                hdr = fits.getheader(f)
            except Exception:
                continue
            dpr = str(hdr.get('DPRTYPE', '')).strip()
            if dpr == 'HCONE_HCONE':
                hc_files.append(f)
            elif dpr == 'FP_FP':
                fp_files.append(f)
        return hc_files, fp_files

    def save_token(hc_file: str, fp_file: str) -> None:
        """Save selected file paths to a token file."""
        with open(TOKEN_FILE, 'w') as f:
            f.write(f"{hc_file}\n{fp_file}\n")
        log_msg('Saved file selection to token')

    def load_token() -> tuple:
        """Load selected file paths from token file if it exists."""
        if os.path.exists(TOKEN_FILE):
            try:
                with open(TOKEN_FILE, 'r') as f:
                    lines = f.read().strip().split('\n')
                    if len(lines) == 2:
                        hc_file, fp_file = lines
                        if os.path.exists(hc_file) and os.path.exists(fp_file):
                            log_msg('Using previously selected files from token')
                            return hc_file, fp_file
            except Exception:
                pass
        return None, None

    def choose_file(candidates, label):
        if len(candidates) == 0:
            raise RuntimeError(f'No {label} file found in {in_folder} (DPRTYPE={"HCONE_HCONE" if label=="HC" else "FP_FP"}).')
        if len(candidates) == 1:
            return candidates[0]
        # Sort candidates alphabetically
        candidates_sorted = sorted(candidates)
        log_msg(f'Multiple {label} files found:')
        for i, f in enumerate(candidates_sorted, start=1):
            log_msg(f'  [{i}] {os.path.basename(f)}')
        while True:
            sel = input(f'Select {label} index (1-{len(candidates_sorted)}): ')
            try:
                idx = int(sel) - 1  # Convert to 0-indexed
                if 0 <= idx < len(candidates_sorted):
                    return candidates_sorted[idx]
            except Exception:
                pass
            log_msg('Invalid selection. Try again.')

    # Try to load previously selected files from token
    hc_spectrum_file, fp_spectrum_file = load_token()

    if hc_spectrum_file is None or fp_spectrum_file is None:
        # If no token exists or files are missing, ask user
        hc_list, fp_list = find_spectra(in_folder)
        hc_spectrum_file = choose_file(hc_list, 'HC')
        fp_spectrum_file = choose_file(fp_list, 'FP')
        save_token(hc_spectrum_file, fp_spectrum_file)

    # Write a self-explanatory README into the output folder
    write_readme(OUTPUT_DIR, instrument_name, in_folder, hc_spectrum_file, fp_spectrum_file)

    # --- 2. Load and filter the Uranium-Neon line catalog ---
    # Assets directory (catalog) relative to this script location
    SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
    ASSETS_DIR = os.path.join(SCRIPT_DIR, 'assets')
    TABLE_FILE_NAME = 'J_ApJS_195_24_table2.dat.fits'
    TABLE_URL = 'https://cdsarc.cds.unistra.fr/cgi-bin/nph-Cat/fits/max=11956?J_other/ApJS/195/24/table2.dat'

    assets_path = os.path.join(ASSETS_DIR, TABLE_FILE_NAME)

    if os.path.exists(assets_path):
        tbl_hc_lines_file = assets_path
    elif os.path.exists(TABLE_FILE_NAME):
        # Use existing file in working directory if present
        tbl_hc_lines_file = TABLE_FILE_NAME
    else:
        # Create assets directory and download the file
        os.makedirs(ASSETS_DIR, exist_ok=True)
        try:
            print(f'Downloading HC line catalog to {assets_path}...')
            with urllib.request.urlopen(TABLE_URL) as resp:
                data = resp.read()
            with open(assets_path, 'wb') as f:
                f.write(data)
            print('Download complete.')
            tbl_hc_lines_file = assets_path
        except Exception as e:
            raise RuntimeError(f'Failed to download HC line catalog: {e}')

    tbl = Table.read(tbl_hc_lines_file)

    # Short-circuit: verify catalog presence and stop if requested
    if os.environ.get('SPIP_ONLY_DOWNLOAD') == '1':
        log_msg(f"Catalog ready: rows={len(tbl)}")
    ion = tbl['Ion']
    keep = np.array([True if 'U' in ion[i] else False for i in range(len(ion))])
    tbl = tbl[keep]
    keep = (tbl['lambda'].data > WAVE_DOMAIN[0] * (1 - WAVE_APPROX)) * (tbl['lambda'].data < (WAVE_DOMAIN[1] * (1 + WAVE_APPROX)))
    tbl = tbl[keep]
    wave_ref0 = tbl['lambda'].data
    flux_ref0 = tbl['RFlux'].data

    # --- 3. Deduplicate lines, keeping only the brightest within 20 km/s ---
    keep = np.zeros_like(wave_ref0, dtype=bool)
    for i in range(len(wave_ref0)):
        dv = (1-wave_ref0[i]/wave_ref0)*3e5
        g = np.abs(dv)<hc_window_kms
        if flux_ref0[i] == np.max(flux_ref0[g]):
            keep[i] = True
    tbl = tbl[keep]
    wave_ref0 = tbl['lambda'].data

    # --- 4. Define function to get approximate wavelength for an order ---
    def get_approx_wave(ord):
        wave0 = 1/np.polyval(np.polyfit([0.,N_ORDERS],[1/WAVE_DOMAIN[0],1/WAVE_DOMAIN[1] ],1),ord)
        return wave0, wave0*(1-WAVE_APPROX), wave0*(1+WAVE_APPROX)

    # --- 5. Load hollow cathode (HC) and Fabry-Perot (FP) spectra ---
    sp1 = fits.getdata(hc_spectrum_file)
    fp1 = fits.getdata(fp_spectrum_file)
    hdr_wavesol = fits.getheader(hc_spectrum_file)
    norders = sp1.shape[0]

    # --- 6. Prepare order list (start from middle order and alternate outwards) ---
    orders = np.arange(norders)
    orders = orders[np.argsort(np.abs(orders - norders / 2))]

    # --- 7. Initialize cavity fit and bookkeeping arrays ---
    flag_known_cavity = False
    n_pickles = len(glob.glob(os.path.join(TEMP_DIR, 'wave_order_*.pkl')))
    all_fp_wave = np.zeros(0)
    all_int_fp = np.zeros(0)
    orders_known = []
    orders_mid = []

    fit_cavity = [CAVITY0]

    # --- 8. If enough previous solutions exist, robustly fit the cavity using all orders ---
    if n_pickles > 5:
        flag_known_cavity = True
        iord_wave_center = np.zeros(len(orders)) + np.nan
        iord_cavity_center = np.zeros(len(orders)) + np.nan
        fit_cavity = None

        for ii, iord in enumerate(orders):
            wave_order_file = os.path.join(TEMP_DIR, f'wave_order_{iord}.csv')
            if os.path.exists(wave_order_file):
                tbl = Table.read(wave_order_file)
                orders_known.append(iord)
                orders_mid.append(np.mean(tbl['wavelength']))
                dict_fp = load_pickle(wave_order_file.replace('.csv', '.pkl'))

                if fit_cavity is None:
                    # --- Initial fit for the first order ---
                    #fit_cavity, _ = robust_polyfit(
                    #    dict_fp['fp_wave'],
                    #    dict_fp['fp_wave'] * dict_fp['int_fp'],
                    #    1, 3
                    #)
                    fit_cavity = [np.nanmedian(dict_fp['fp_wave'] * dict_fp['int_fp'])]
                    all_fp_wave = np.array(dict_fp['fp_wave'])
                    all_int_fp = np.round(np.polyval(fit_cavity, all_fp_wave) / all_fp_wave).astype(int)
                    all_ord = np.zeros(len(dict_fp['fp_wave'])) + iord
                else:
                    
                    # --- Update fit for subsequent orders ---
                    cavity = np.polyval(fit_cavity, dict_fp['fp_wave'])
                    prev_int_fp = dict_fp['int_fp']
                    new_int_fp = np.round(cavity / dict_fp['fp_wave']).astype(int)
                    if False in (new_int_fp == prev_int_fp):
                        log_msg(f"Warning: Intensity values have changed for order {iord}.")
                        dict_fp['int_fp'] = new_int_fp
                    all_fp_wave = np.append(all_fp_wave, dict_fp['fp_wave'])
                    all_int_fp = np.append(all_int_fp, dict_fp['int_fp'])
                    all_ord = np.append(all_ord, np.zeros(len(dict_fp['fp_wave'])) + iord)
                    save_pickle(dict_fp, wave_order_file.replace('.csv', '.pkl'))
                    fit_cavity, _ = robust_polyfit(
                        all_fp_wave,
                        all_fp_wave * all_int_fp,
                        3, 8
                    )
                    iord_wave_center[ii] = np.median(dict_fp['fp_wave'])
                    iord_cavity_center[ii] = np.median(dict_fp['fp_wave'] * dict_fp['int_fp'])

                plt.plot(dict_fp['fp_wave'], dict_fp['fp_wave'] * dict_fp['int_fp'], '.', alpha=0.3)
                med_wave = np.nanmedian(dict_fp['fp_wave'])
                med_cavity = np.nanmedian(dict_fp['fp_wave'] * dict_fp['int_fp'])

                plt.text(med_wave, med_cavity, '\n\n\n'+str(iord), fontsize=8)

        if False:

            # --- 9. Check for integer offset in cavity numbering and correct if needed ---
            offs = np.arange(-20, 21)
            mad_off = np.zeros(len(offs))
            for ioff, off in enumerate(offs):
                p95 = np.nanpercentile((all_int_fp + off) * all_fp_wave, [5, 95])
                mad_off[ioff] = p95[1] - p95[0]

            if offs[np.argmin(mad_off)] != 0:
                plt.close()
                plt.plot(offs, mad_off, 'k-')
                plt.xlabel('Offset')
                plt.ylabel('MAD')
                plt.title('MAD as a function of offset')
                plt.show()
                log_msg('We have a cavity offset and need to offset all pickles and shift by this value')
                resp = input('Do you want to apply this offset? (y/n)')

                if resp == 'y':
                    for ii, iord in enumerate(orders):
                        wave_order_file = os.path.join(TEMP_DIR, f'wave_order_{iord}.csv')
                        if not os.path.exists(wave_order_file):
                            continue
                        dict_fp = load_pickle(wave_order_file.replace('.csv', '.pkl'))
                        dict_fp['int_fp'] += offs[np.argmin(mad_off)]
                        save_pickle(dict_fp, wave_order_file.replace('.csv', '.pkl'))
                    exit()

        # --- 10. Fill missing values and robustly filter orders for cavity fit ---
        orders_known = np.array(orders_known)
        orders_mid = np.array(orders_mid)
        all_ord = np.array(all_ord)
        invalid = ~np.isfinite(iord_wave_center)
        iord_wave_center[invalid] = np.polyval(np.polyfit(orders_known, orders_mid, 2), orders[invalid])
        iord_cavity_center[invalid] = np.polyval(fit_cavity, iord_wave_center[invalid])
        fit, keep_orders = robust_polyfit(orders_known, 1 / orders_mid, 1, 3)
        keep_iord = np.zeros_like(iord_wave_center, dtype=bool)
        for ii in range(len(iord_wave_center)):
            keep_iord[ii] = all_ord[ii] in orders_known[keep_orders]
        iord_wave_center = iord_wave_center[keep_iord]
        iord_cavity_center = iord_cavity_center[keep_iord]

        # --- 11. Final robust fit to the cavity using all FP data and user validation ---
        fit_cavity_tmp, _ = robust_polyfit(
            all_fp_wave,
            all_int_fp * all_fp_wave,
            7, 3
        )
        oo = np.argsort(all_fp_wave)
        plt.plot(all_fp_wave[oo], np.polyval(fit_cavity_tmp, all_fp_wave[oo]), 'k-', label='Cavity fit')
        plt.legend()
        plt.show()
        input_user = input('Is this cavity valid and to be used as input? (y/n)')
        if input_user == 'y':
            fit_cavity = fit_cavity_tmp

    for ite in range(2):
        # --- 12. Main loop over orders to build wavelength solution ---
        for iord in orders:
            wave_order_file = os.path.join(TEMP_DIR, f'wave_order_{iord}.csv')
            if not os.path.exists(wave_order_file):
                # Improved progress printout
                try:
                    ord_pos = int(np.where(orders == iord)[0][0]) + 1
                except Exception:
                    ord_pos = 1
                log_msg(f'Processing order {iord} ({ord_pos}/{len(orders)})')

                # --- 12a. Extract 1D spectrum for this order ---
                sp = sp1[iord]

                # --- 12b. Find the NLINES brightest HC lines in this order ---
                linepix, _, flux = get_lines_pix(sp)
                if len(linepix) > NLINES:
                    oo = np.argsort(-flux)
                    linepix = linepix[oo[0:NLINES]]
                    flux = flux[oo[0:NLINES]]

                # hdr_wavesol already read above

                # --- 12c. Find Fabry-Perot peaks for this order ---
                fp_pix, mu_pix, amp, peak_count = get_lines_pix(fp1[iord], fp=True)

                # --- 12h. Create a synthetic spectrum with spikes at the HC line positions ---
                sp_test = np.zeros_like(sp)
                sp_test[linepix.astype(int)] = 1
                gg = gauss(np.arange(-5, 6), 0, 1, 1.5, 0)
                sp_test += np.convolve(sp_test, gg, mode='same')

                # --- 12i. Get the approximate wavelength range for this order ---
                wave0, wave_start, wave_end = get_approx_wave(iord)
                g = (wave_ref0 > wave_start) & (wave_ref0 < wave_end)
                wave_ref = wave_ref0[g]

                # --- 12j. Estimate the range of possible FP cavity orders for this order ---

                peak0_guess = get_peak0_guess(iord)

                if np.isnan(peak0_guess):
                    i_start = int(CAVITY0 / wave_end)
                    i_end = int(CAVITY0 / wave_start)
                    step = 0.2
                else:
                    i_start = peak0_guess - 200
                    i_end = peak0_guess + 200
                    step = 0.05

                peak0_guesses = np.arange(i_start, i_end,step)
                nvalid = np.zeros(len(peak0_guesses)) + np.nan
                nvalid2 = np.zeros(len(peak0_guesses)) + np.nan
                best_nvalid = 0

                # --- 12k. Try all possible FP cavity order guesses and find the best alignment ---
                for ii in tqdm(range(len(peak0_guesses)), leave=False):
                    
                    # --- Guess the peak0 value for this iteration ---
                    peak0_guess = peak0_guesses[ii]


                    # --- Compute the guessed wavelength solution for this peak0 ---
                    wave_guess = np.polyval(fit_cavity, wave0) / (peak0_guess - peak_count)

                    # --- Fit a polynomial between guessed wavelengths and FP pixel positions ---
                    with warnings.catch_warnings():
                        warnings.filterwarnings('ignore', category=np.RankWarning)
                        fit = np.polyfit(
                            wave_guess[::FP_PEAK_STEP_WINDOW],
                            fp_pix[::FP_PEAK_STEP_WINDOW],
                            FP_POLY_DEG
                        )

                    # --- Map reference wavelengths to pixel positions using the fit ---
                    pix_ref = np.polyval(fit, wave_ref)
                    g = (pix_ref > 0) & (pix_ref < len(sp))

                    # --- If enough valid points, count how many HC lines match FP peaks ---
                    if np.sum(g) > FP_STEP_VALID_MIN:
                        pix_ref2 = pix_ref[g].astype(int)
                        nvalid[ii] = np.sum(sp_test[pix_ref2])

                    # --- Compute a normalized metric for plotting and selection ---
                    nvalid2[ii] = nvalid[ii] - np.nanmedian(nvalid[ii-11:ii])

                    # --- If this guess is promising, refine the alignment ---
                    if nvalid2[ii] > 0:  # Only keep best

                        # --- Compute pixel offsets between HC and FP lines ---
                        mini = np.zeros(len(linepix))
                        mini_wave = np.zeros(len(linepix))

                        for i in range(len(linepix)):
                            imin = np.argmin(np.abs(pix_ref2 - linepix[i]))
                            mini[i] = pix_ref2[imin] - linepix[i]
                            mini_wave[i] = wave_ref[g][imin]

                        # --- Histogram the offsets to find the best alignment cluster ---
                        n, vals = np.histogram(
                            mini,
                            bins=FP_STEP_MAD_BINS,
                            range=FP_STEP_MAD_RANGE
                        )

                        g = np.abs(mini - vals[np.argmax(n)]) < FP_STEP_MAD_THRESHOLD

                        # --- If enough lines are well-aligned, fit a polynomial to them ---
                        if np.sum(g) > FP_STEP_VALID_MIN:
                            hc_pix2 = linepix[g]
                            mini2 = mini[g]
                            mini_wave2 = mini_wave[g]

                            if nvalid2[ii] > best_nvalid:
                                best_nvalid = nvalid2[ii]  # Update best_nvalid
                                # --- Robust fit to the best-matched lines ---
                                _, keep = robust_polyfit(hc_pix2, mini_wave2, 2, 3)
                                hc_pix2 = hc_pix2[keep]
                                mini_wave2 = mini_wave2[keep]

                                # --- Final polynomial fit for wavelength solution ---
                                # using warnings to remove pri
                                best_fit = np.polyfit(hc_pix2, mini_wave2, 3)
                                fp_wave = np.polyval(best_fit, fp_pix)

                                # --- Compute the cavity length from the polynomial fit ---
                                cavity = np.polyval(fit_cavity, fp_wave)

                                int_fp = np.array(np.round(cavity / fp_wave), dtype=int)

                                # --- Search for the best integer offset for FP orders ---
                                offs = np.arange(-FP_STEP_OFFS_RANGE, FP_STEP_OFFS_RANGE + 1, FP_STEP_OFFS_STEP)
                                mads = np.zeros(len(offs))

                                for ioff, off in enumerate(offs):
                                    mads[ioff] = mad((int_fp + off) * fp_wave)

                                # --- Compute the best-fit wavelength solution for all pixels ---
                                best_wave = np.polyval(best_fit, np.arange(len(sp)))
                                int_fp = int_fp + offs[np.argmin(mads)]

                                # --- Select valid FP peaks within the fitted wavelength range ---
                                valid = (fp_wave > np.min(mini_wave)) * (fp_wave < np.max(mini_wave))

                                # --- Only proceed if there are valid FP peaks ---
                                if len(fp_wave) > 0 and len(fp_pix) > 0:
                                    pass

                                # --- Store the FP solution for this guess ---
                                dict_fp = {
                                    'int_fp': int_fp[valid],
                                    'fp_wave': fp_wave[valid],
                                    'fp_pix': fp_pix[valid].astype(float),
                                    'peak0_guess': peak0_guess
                                }

                # --- 12l. Normalize the nvalid2 array for plotting ---
                nvalid2 /= mad(nvalid2)
                log_msg('Best peak index:', np.nanargmax(nvalid2))
                log_msg('Best score:', f'{np.nanmax(nvalid2):.2f}')

                if (ite==0)*(np.nanmax(nvalid2) <20):
                    log_msg('No valid solution found for this order')
                    continue

                # --- 12m. Plot the results and ask the user for validation ---
                if (ite ==0)*(np.nanmax(nvalid2) > 20):
                    input_user = 'y'
                else:
                    #if True:

                    # --- Create figure for diagnostics ---
                    fig, ax = plt.subplots(2, 1, figsize=(10, 5))
                    
                    # --- Plot number of valid lines as a function of peak0 guess ---
                    ax[0].plot(peak0_guesses, nvalid2, 'g-')
                    ax[0].plot(peak0_guesses, nvalid2, 'r.')
                    ax[0].set_xlabel('Peak0 guess')
                    ax[0].set_ylabel('Number of valid lines')
                    ax[0].set_title('Number of valid lines as a function of peak0 guess')
                    
                    # --- Plot spectrum and mark reference wavelengths ---
                    ax[1].plot(best_wave, sp)
                    keep = (wave_ref > np.min(best_wave)) & (wave_ref < np.max(best_wave))
                    wave_ref2 = wave_ref[keep]
                    for i in range(len(wave_ref2)):
                        ax[1].axvline(wave_ref2[i], color='0.5', alpha=0.5)
                    ax[1].set_yscale('log')
                    floor_val = np.nanmedian(sp[sp != 0]) * 0.1
                    ax[1].set_ylim(floor_val, np.nanmax(sp[sp != 0]))
                    ax[1].set_xlabel('Wavelength')
                    ax[1].set_ylabel('Flux')
                    
                    plt.show()
                    input_user = input('Is this valid? (y/n)')

                # --- 12n. If user accepts, save the wavelength solution and pickle ---
                if input_user == 'y':
                    tbl = Table((np.arange(len(best_wave)), best_wave), names=('pixel', 'wavelength'))
                    tbl.write(wave_order_file, format='csv', overwrite=True)
                    log_msg(f"Saved to {wave_order_file}")
                    pickle_file = wave_order_file.replace('.csv', '.pkl')
                    save_pickle(dict_fp, pickle_file)

    # --- 13. Build the final 2D wavelength solution for all orders ---
    final_wave_sol = np.zeros((N_ORDERS, sp1.shape[1])) + np.nan
    hdr_wavesol = fits.Header()
    all_cheby = np.zeros((N_ORDERS, WAVEDEGN + 1)) + np.nan
    ith_coeff = 0

    middle_pixel_fp_peak = np.zeros(sp1.shape[0]) + np.nan
    cavity_middle = np.zeros(sp1.shape[0]) + np.nan

    # --- 13a. For each order, fit a Chebyshev polynomial to the wavelength solution ---
    for iord in range(sp1.shape[0]):
        pkl_file = os.path.join(TEMP_DIR, f'wave_order_{iord}.pkl')
        if not os.path.exists(pkl_file):
            continue
        dict_fp = load_pickle(pkl_file)
        all_peaks = np.array(dict_fp['fp_wave'])
        cavity_residual = all_peaks - np.polyval(fit_cavity, all_peaks) / np.round(np.polyval(fit_cavity, all_peaks) / all_peaks)
        wave_from_cavity = np.polyval(fit_cavity, dict_fp['fp_wave']) / dict_fp['int_fp']

        fit_wave = np.polyfit(dict_fp['fp_pix'], wave_from_cavity, WAVEDEGN)
        final_wave = np.polyval(fit_wave, np.arange(sp1.shape[1]))
        fit_cheby_wave = fit_cheby(np.arange(sp1.shape[1]), final_wave, CHEBY_FIT_DEG, [0, sp1.shape[1] - 1])
        all_cheby[iord] = fit_cheby_wave

        wave_middle = final_wave[len(final_wave) // 2]
        cavity_middle[iord] = np.polyval(fit_cavity, wave_middle)
        middle_pixel_fp_peak[iord] = cavity_middle[iord]/wave_middle

    fit_middle_fp,keep = robust_polyfit(np.arange(sp1.shape[0]), middle_pixel_fp_peak, 4, 6)

    diff = middle_pixel_fp_peak - np.polyval(fit_middle_fp, np.arange(sp1.shape[0]))

    fig,ax = plt.subplots(2, 1, figsize=(10, 5))
    ax[0].plot(np.arange(sp1.shape[0]), middle_pixel_fp_peak, 'k.')
    ax[1].plot(np.arange(sp1.shape[0]), diff, 'r.')
    ax[1].plot(np.arange(sp1.shape[0])[keep], diff[keep], 'g.')
    ax[0].set_xlabel('Order')
    ax[0].set_ylabel('Nth FP peak at central pixel')
    ax[1].set_xlabel('Order')
    ax[1].set_ylabel('Nth FP peak - fit')
    ax[1].grid()
    plt.show()

    ith_coeff  = 0
    # --- 13c. For each order, compute the final wavelength solution and store coefficients in header ---
    for iord in (range(sp1.shape[0])):
        fp_pix, mu_pix, amp, peak_count = get_lines_pix(fp1[iord], fp=True)
        # because the Nth peak is decreasing 
        peak_count = np.max(peak_count) - peak_count


        if np.isfinite(all_cheby[iord][0]):
            wave = val_cheby(all_cheby[iord], fp_pix, domain=[0, fp1.shape[1] - 1])
            cavity = np.polyval(fit_cavity, wave)
            int_fp = cavity / wave
        else:
            valid = np.isfinite(cavity_middle)
            ord = np.arange(sp1.shape[0])[valid]
            fit_cavity_to_order = np.polyfit(ord, cavity_middle[valid], 7)
            cavity = np.polyval(fit_cavity_to_order, iord)
            int_fp = peak_count


        middle_fp = ius(fp_pix, int_fp, k=1)(2044)

        err_fp_pos = middle_fp - np.polyval(fit_middle_fp,iord)
        off = np.round(err_fp_pos)

        int_fp = int_fp - off
        log_msg(f'Order {iord}:', f'err={err_fp_pos:.3f} offset={off:.0f}')

        int_fp = np.round(int_fp).astype(int)

        for ite in range(3):
            wave =  cavity/int_fp
            cavity = np.polyval(fit_cavity, wave)



        all_cheby[iord] = fit_cheby(fp_pix, wave, CHEBY_FIT_DEG, [0, sp1.shape[1] - 1])
        for icoeff in range(WAVEDEGN + 1):
            hdr_wavesol[f'WAVE0{str(ith_coeff).zfill(3)}'] = fit_cheby_wave[icoeff], \
                f'Wavelength coefficients order={iord} coeffs={icoeff}'
            ith_coeff += 1
        final_wave_sol[iord] = val_cheby(all_cheby[iord], np.arange(sp1.shape[1]), domain=[0, sp1.shape[1] - 1])
    #plt.show()

    hdr_wavesol['WAVEORDN'] = N_ORDERS
    hdr_wavesol['WAVEDEGN'] = WAVEDEGN

    # --- 14. Save the final wavelength solution to a FITS file ---
    current_date = datetime.now().strftime('%Y-%m-%d')
    wave_sol_filename = f'{instrument_name}_{current_date}_wave_sol.fits'
    fits.writeto(os.path.join(OUTPUT_DIR, wave_sol_filename), final_wave_sol, header=hdr_wavesol, overwrite=True)

    print('This number should be close to a round integer and represents the optical order of the zeroth order on the detector. If it is not close to an integer, it may indicate an issue with the wavelength solution or the cavity fit or that orders are not centered at zero.')
    print('Optical order of the zeroth order on detector : ',number_zero_order)

    # --- 15. Save the cavity fit coefficients to a file ---
    outname_cavity_fit = os.path.join(OUTPUT_DIR, 'cavity_length_ll_fit.dat')
    with open(outname_cavity_fit, 'w') as f:
        for i in range(len(fit_cavity)):
            f.write(f"{fit_cavity[i]/2}\n")

    # --- 16. Plot the final wavelength solution for all orders ---
    fig, ax = plt.subplots(2, 1, figsize=(10, 5), sharex=True)
    for iord in range(sp1.shape[0]):
        ax[0].plot(final_wave_sol[iord], sp1[iord], '-', alpha=0.5)
        ax[0].text(np.mean(final_wave_sol[iord]), 0, str(iord), fontsize=8)
        ax[1].plot(final_wave_sol[iord], fp1[iord], '-', alpha=0.5)
        ax[0].set_yscale('log')
        ax[1].set_yscale('log')
        meanwave_order = np.mean(final_wave_sol[iord])
        mean_log_flux = np.log10(np.nanmedian(sp1[iord][sp1[iord] > 0]))
        ax[0].text(meanwave_order, mean_log_flux, str(iord), fontsize=8)
    plt.show()