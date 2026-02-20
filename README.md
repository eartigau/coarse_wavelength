# SPIP – Coarse Wavelength Solution

This repository builds a coarse wavelength solution for SPIRou using one Hollow Cathode (HC) exposure and one Fabry–Perot (FP) exposure.

## Get the Code

Clone from GitHub:

```bash
git clone https://github.com/eartigau/coarse_wavelength.git
cd coarse_wavelength
```

## Requirements

- Python 3.9+
- Packages: astropy, numpy, scipy, matplotlib, tqdm, pandas, PyYAML

Create and activate an environment (conda or pip):

```bash
# Conda (recommended)
conda create -n coarse_wavelength python=3.12 -y
conda activate coarse_wavelength
pip install astropy numpy scipy matplotlib tqdm pandas PyYAML

# Or plain pip (if you prefer)
# python -m venv .venv && source .venv/bin/activate
# pip install astropy numpy scipy matplotlib tqdm pandas PyYAML
```

## Configuration

All instrument-specific parameters (wavelength domain, polynomial degrees, etc.) are configured in [config.yaml](config.yaml). Each instrument section includes:
- `DATA_FOLDER`: Path to the directory containing FITS files
- Cavity parameters, wavelength domain, line detection settings, etc.

To add support for a new instrument, add a new section to `config.yaml` with the appropriate parameters.

## Prepare Your Data Folder

Create (or ensure) the `DATA_FOLDER` (defined in `config.yaml`) contains your FITS files for one HC exposure and one FP exposure.

- The script auto-detects files by FITS header `DPRTYPE`:
  - `HCONE_HCONE` → HC file
  - `FP_FP` → FP file
- If multiple candidates are present, you will be prompted to choose (sorted alphabetically, indices start at 1). Your choice is then remembered for future runs.

Example layout (for iLocater):

```
/path/to/data/
  ├── 0F154D3F35a_pp_e2dsff_AB.fits   # FP (DPRTYPE=FP_FP)
  └── F1D9ADE101c_pp_e2dsff_AB.fits   # HC (DPRTYPE=HCONE_HCONE)
```

## Run

From the repo root, run:

```bash
python coarse_wavelength.py /path/to/night
```

Optional: set a custom output subfolder name (defaults to `spip_output`):

```bash
python coarse_wavelength.py /path/to/night --output-name spip_output
```

Quick catalog-only check (downloads the Uranium–Neon catalog if missing and exits):

```bash
SPIP_ONLY_DOWNLOAD=1 python coarse_wavelength.py /path/to/night
```

## What Gets Written Where

- Final products (in the night folder’s output subfolder, e.g., `/path/to/night/spip_output/`):
  - `spip_wave_sol.fits` – 2D wavelength solution across all orders
  - `cavity_length_ll_fit.dat` – cavity fit coefficients
  - `.file_selection_token` – remembers your chosen HC/FP files (delete to reselect)

- Intermediate byproducts (in the night folder’s `temporary/`):
  - `wave_order_XX.csv` – per-order wavelength solutions
  - `wave_order_XX.pkl` – per-order FP match details

## Behavior & Conveniences

- File selection is sorted alphabetically and indexed from 1. A token is saved after selection to avoid re-prompting next runs.
- Logging uses timestamps: `HH:MM:SS.mmm | message`.
- Numerical warnings from NumPy are suppressed for a cleaner run.
- The Uranium–Neon catalog is auto-downloaded to the local `assets/` if missing.
- Progress bars use `tqdm(..., leave=False)` to keep output tidy.

## Troubleshooting

- To force the script to ask for file selection again, delete the `.file_selection_token` file in the output subfolder.
- Ensure your FITS files have `DPRTYPE` properly set to `HCONE_HCONE` or `FP_FP`.
- If dependencies are missing, install them as shown above and retry.
