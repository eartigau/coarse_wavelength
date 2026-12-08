# coarsewave: wavelength solutions from one FP and one HC, cavity unknown

`coarsewave` derives the wavelength solution of every fiber of an echelle
spectrograph from one Fabry-Perot (FP) and one hollow-cathode (HC, U/Ne)
extracted exposure per fiber (APERO e2ds/e2dsff files). **The FP cavity does
not need to be known**: it is found from the data. The only input about the
instrument is the approximate central wavelength of its first and last
orders (an approximate resolving power, if given, makes the search faster).

It comes with an interactive window (`coarsewave-gui`) and a command line
(`coarsewave`). Tested on iLocater, NIRPS-HE, SPIP and SPIRou.

## Install

```bash
git clone https://github.com/eartigau/coarse_wavelength.git
cd coarse_wavelength
pip install -e .
```

Python 3.9+, with numpy, scipy, astropy, matplotlib and PyYAML. The U/Ne
line list (Redman et al. 2011, VizieR J/ApJS/195/24) ships with the package,
so no download is needed; `python -c "from coarsewave import catalog; catalog.refresh()"`
fetches it again (CDS, then its mirrors).

## The window

```bash
coarsewave-gui --folder /path/to/folder/with/e2dsff/files
```

It opens in the browser (local server on 127.0.0.1, standard library only,
no internet needed). **Press Help (or the `?` key) for a step-by-step guide**;
it opens by itself the first time. The strip under the title always says what
to do next and, once solved, gives a first verdict (cavity peak, orders
confirmed, scatter, integer steps, orders worth a look); click a check to open
its panel.

1. **Folder / Scan**: the HC and FP files are recognised by their header
   (`DPRTYPE`, `FIBER`, `MJDMID`); for each fiber the HC is paired with the
   closest FP in time (each pair can be changed).
2. **Profile**: chosen from `INSTRUME`; the central wavelengths of the first
   and last orders, their tolerance, the resolving power (empty: unknown),
   an optional cavity range (empty: unknown), the species of the line list,
   and the sign (direction of wavelength along an order; auto by default).
3. **Solve**: the reference fiber (`ref`) is solved blind; the other fibers
   start from its cavity (same etalon) and only their integers are searched.
   "each fiber blind" solves all of them independently instead (a check: the
   cavities of the fibers must agree).
4. Inspect, per fiber:
   * **Cavity search**: the significance of HC/catalog coincidences against
     the cavity, per probe order and summed. Click another peak and "Use
     clicked cavity" to re-solve from it.
   * **Cavity D(lambda)**: every matched HC line gives `D = m * lambda_cat`;
     the polynomial and its residuals (m/s).
   * **Orders**: status, integer `M`, how it was found, lines matched, rms.
     Click a row (or use the arrow keys) to look at an order: its HC spectrum
     against the catalog (matched lines in green), residuals along the
     order, and the integer spike (lines matched for each integer `M` with
     the cavity tied to the curve). `M-1`/`M+1` force an integer, `free M`
     releases it, `exclude` leaves the order out; each re-solves.
   * **Integers**: the FP order at the centre of each order and its step
     between orders (FP orders per echelle order, smooth: a wrong integer
     stands out by one).
   * **HC residuals** of all orders and the rms per order.
5. **Save products** (default `FOLDER/coarsewave_output`).

All zooms: drag a box (shift: horizontal only), mouse wheel (alt: vertical),
double click to see everything again.

## Command line

```bash
coarsewave /path/to/folder                      # all fibers, profile from INSTRUME
coarsewave /path/to/folder --fibers A,B --ref A --out /path/to/out
coarsewave /path/to/folder --no-resolution      # nothing known but the wavelengths
coarsewave /path/to/folder --profile custom --wave 1000 2000 --wave-tol 0.1
coarsewave /path/to/folder --sign -1             # wavelength grows with x (skip the check)
```

## Products

Per fiber, `<instrument>_<fiber>_wavesol.fits`:

* primary: wavelength (nm, vacuum) of every pixel, orders x pixels (NaN for
  orders not solved); header in APERO's layout (`WAVEPOLY = Chebyshev`,
  `WAVEORDN`, `WAVEDEGN`, `WAVEnnnn`: per order, Chebyshev coefficients over
  pixels mapped from [0, npix-1] to [-1, 1]) and the cavity polynomial
  (`CAVnnn`, `CAVL0`, `CAVLS`, `SIGN`);
* `ORDERS`: status, `M`, source, lines, rms per order;
* `FP_LINES`: every FP peak (order, pixel, interference order m, wavelength);
* `HC_LINES`: every matched HC line (order, pixel, catalog wavelength,
  residual in m/s).

Once per run: `cavity_length_ll_fit.dat` (APERO's file: polynomial of the
cavity length d = D/2 in nm against wavelength in nm, highest power first),
`summary.json` and `<instrument>_wavesol_figures.pdf`.

Order status: `solved` (integer confirmed by HC lines), `filled` (too few HC
lines; the integer is predicted from the smooth trend of the solved orders
and the wavelengths come from the FP alone), `failed`, `excluded`.

## How the cavity is found

An FP peak of interference order `m` sits at `lambda = D(lambda) / m`, `D`
the effective cavity (2nd), slowly chromatic. Along an order the FP peaks
are counted (`k`), and every HC line gets its fractional position on the
comb, `kappa`. Within an order `m = M_o + s * kappa` for an integer `M_o`
and a sign `s` common to all orders: **the FP fixes the whole shape of the
dispersion of an order, leaving two numbers, `M_o` and `D`**.

1. **Sign**: the FP period in pixels grows toward the red end of every
   echelle order (213 of 213 orders of the four instruments), so `s` comes
   from the FP alone; one probe with the other sign checks it.
2. **Overlaps** (after Brandt et al. 2020): where adjacent orders overlap,
   the same HC lines sit at the same `m` in both, so their `kappa` differ by
   an exact integer, `M_{o+1} - M_o`, without any wavelength.
3. **Probes**: for a few orders, a 2D search over `M` and `D`: for a trial
   `M`, the cavity only shifts `ln(lambda)`, so all cavities are tested at
   once by histogramming catalog-implied `ln D`. Each trial is scored by its
   significance above its own chance coincidences. The range in `M` comes
   from `m = R * FWHM_kappa` (the resolving power times the HC line width
   counted in FP periods); the profiles of all probes are summed, and the
   cavity is their common peak.
4. **Narrow search** of every order near that cavity (two passes, the
   second within 4e-4): this pins each order's wavelengths.
5. **Integers**, outward from the best order: for each order, every
   integer `M` is scored with the cavity held to the smooth curve of the
   orders solved so far; one integer too many moves the order by a whole FP
   period, so the right one is a spike. Candidates come from that search,
   the trend of the integers across orders, overlaps and the order's own
   search.
6. **Fit**: all HC lines give `D(lambda)`, a polynomial whose degree is
   chosen from the data; every order is checked again against it; FP peaks
   get `lambda = D(lambda)/m` and each order a Chebyshev `lambda(x)`. The
   absolute `m` is degenerate with the linear term of `D(lambda)` (Bauer et
   al. 2015): the integer offset kept is the one with the flattest
   `D(lambda)`, which leaves the wavelengths unchanged.

## Validation

Blind runs (cavity unknown), every fiber of the test data; the reference is
APERO's solution in the e2dsff headers where present (v0.7). "Spread" is the
scatter between orders of the median difference to APERO.

| instrument | fiber | orders solved | HC rms | vs APERO: offset, spread | time (all fibers) |
|---|---|---|---|---|---|
| iLocater | A / B / C | 40 / 34 (+6 filled) / 40 of 40 | 55 / 62 / 35 m/s | -240, 46 / -265, 34 / -211, 24 m/s | 18 s |
| NIRPS-HE | A / B | 73 (+2) / 71 (+4) of 75 | 85 / 116 m/s | -481, 39 / -496, 39 m/s | 8 s |
| SPIP | A / B / C | 49 / 47 (+2) / 49 of 49 | 129 / 119 / 118 m/s | -1285, 51 / -1274, 69 / -1289, 64 m/s | 20 s |
| SPIRou | A / B / C | 49 / 48 (+1) / 48 (+1) of 49 | 110 / 115 / 116 m/s | (no solution in header) | 28 s |

Synthetic echelle spectra (tests/) are recovered within 60 m/s, with and
without a resolving power. Notes on the disagreements with APERO:

* the global offsets: our HC residuals have a median of 0 m/s against the
  Redman line list; APERO's v0.7 solutions put the same lines at a median of
  -1.2 km/s (SPIP), which is also the zero point between the cavity found
  here and the SPIP `cavity_length_ll_fit.dat` of this repository (after
  the one-FP-order degeneracy);
* SPIP: APERO v0.7 also tilts every order by about 1.4 km/s from end to end
  against this solution, whose HC residuals are flat;
* NIRPS orders 71, 73, 74 differ from APERO v0.7 by whole FP orders; there,
  this solution matches 22, 19 and 22 HC lines against 13, 7 and 7 for
  APERO's, and its integers step regularly from order to order; worth a look;
* NIRPS orders 44-45 (1370-1403 nm) have very low transmission (water in the
  fibers): 4 to 8 HC lines, so they are `filled` or barely confirmed; they
  differ from APERO by a constant 1.4 to 2.9 km/s, which neither solution's
  HC lines can settle.

## Instrument profiles

`coarsewave/instruments.yaml`: `wave_first`, `wave_last` (approximate
central wavelengths of the first and last orders, nm), `wave_tol`,
`resolution` (or null), `cavity_mm` (null: unknown), `ions`. A new
instrument needs only its two wavelengths (the `custom` profile).

## Tests

```bash
python -m pytest tests     # synthetic echelle, about 40 s
```

(In environments whose pytest plugins fail to import, prefix with
`PYTEST_DISABLE_PLUGIN_AUTOLOAD=1`.)

## The earlier script

`coarse_wavelength.py` (with `config.yaml`, `etienne_tools.py`) is the
earlier, interactive version, kept for reference. It needed the cavity
(`CAVITY0`) and is superseded by the package; besides, it forced the
instrument to iLocater (line 441), wrote the coefficients of the last order
into every order's `WAVE` keywords (line 1021), ended on an undefined
`number_zero_order` (line 1036), and its catalog URL at CDS now returns an
error page.

## References

* Bauer, Zechmeister & Reiners 2015, A&A 581, A117: FP + HC calibration, the
  `m`/cavity degeneracy.
* Brandt, Brandt & McCully 2020, AJ 160, 25: automatic echelle calibration
  from features duplicated in adjacent orders.
* Cersullo et al. 2019, A&A 624, A122; Hobson et al. 2021, A&A 648, A48
  (SPIRou): combined FP + HC solutions.
* Redman et al. 2011, ApJS 195, 24: the U/Ne line list.
