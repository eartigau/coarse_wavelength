# coarsewave: wavelength solutions from one FP and one HC, cavity unknown

`coarsewave` derives the wavelength solution of every fiber of an echelle
spectrograph from one Fabry-Perot (FP) and one hollow-cathode (HC, U/Ne)
extracted exposure per fiber (APERO e2ds/e2dsff files). **The FP cavity does
not need to be known**: it is found from the data. The only input about the
instrument is the approximate central wavelength of its first and last
orders (an approximate resolving power, if given, makes the search faster).

It comes with an interactive window (`coarsewave-gui`) and a command line
(`coarsewave`). Tested on iLocater, NIRPS-HE, SPIP and SPIRou.

![The coarsewave window on NIRPS-HE: page 5 (Orders) of fiber A, solved blind, with its story on top and water-band order 44 open](docs/gui_nirps.png)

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
no internet needed). It walks through **seven pages**, with **Next** and
**Previous** (or a click on a page in the bar); a page that cannot be used
yet is greyed out. Each page opens with a short **story**: what the page is
for, what the data say (written from the results: a green tick is fine, an
orange ! worth a look, a red cross needs one) and what to do next, often as
a button. **Help** (or the `?` key) opens the full guide at the page shown.

1. **Data** (set once): the folder (**Browse...** opens the system's folder
   dialog, Finder on a Mac, zenity or kdialog on Linux, and scans the folder
   chosen; where there is none, through an ssh tunnel say, a folder list in
   the page with the number of FITS files in each folder; or type the path
   and **Scan**). The HC and FP files are recognised by their headers
   (`DPRTYPE`, `FIBER`, `MJDMID`); for each fiber the HC is paired with the
   closest FP in time (each pair can be changed); `ref` is the fiber solved
   first. The output folder. Each setting has its explanation next to it.
2. **Instrument** (set once): the profile, chosen from `INSTRUME`, and its
   settings, one row each with what it is and what to put if you do not
   know: the central wavelengths of the first and last orders, their
   tolerance, the resolving power (empty: unknown), an optional cavity range
   (empty: unknown), the species of the line list, the sign (auto).
3. **Solve**: what will run, then one row per fiber whose stages light up
   as they go (FP peaks and lamp lines, sign, overlaps, cavity search,
   pinning each order, integers, cavity curve, continuity, wavelengths), and
   the log. The reference fiber is solved blind; the others start from its
   cavity (same etalon). "each fiber blind" solves all of them
   independently instead (a check: the cavities must agree). Once done, a
   verdict per fiber; when few orders are solved, buttons to widen the
   tolerance or drop R and solve again.
4. **Cavity**, per fiber (tabs): did the program find the etalon? The
   cavity search (the significance of HC/catalog coincidences against the
   cavity, per probe order and summed; click another peak and "Use clicked
   cavity" to solve again from it) and the cavity curve D(lambda) (every
   matched HC line gives `D = m * lambda_cat`; the polynomial and its
   residuals in m/s).
5. **Orders**: does every order have the right integer? The table (status,
   echelle order `p`, integer `M`, how it was found, lines matched, rms,
   `nb`: how far in m/s the order's wavelengths sit from what its
   neighbours predict), the order clicked (its HC spectrum against the line
   list, residuals along the order, the integer spike; `M-1`/`M+1` force an
   integer, `free M` releases it, `exclude` leaves the order out, each
   solves again) and the integers (the FP order at the centre of each order
   and its step between orders). The story lists the orders worth a look;
   a click on one opens it.
6. **Accuracy**: the HC residuals of all orders with the rms per order, and
   each order's offset from its neighbours' prediction (independent of its
   own lamp lines).
7. **Save**: the products (default `FOLDER/coarsewave_output`), listed with
   what each holds.

**All panels** (right of the bar) shows every plot of a fiber on one page,
with the log. All zooms: drag a box (shift: horizontal only), mouse wheel
(alt: vertical), double click to see everything again.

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
* `ORDERS`: status, `M`, source, lines, rms per order, echelle order number
  (`ECH_ORDER`), offset from the neighbours' prediction (`NB_MS`, m/s) and
  the continuity residual of the FP order (`CONT`, FP orders); header
  `ECHORD0`/`ECHORDN` (echelle orders of the first and last rows) and
  `NBMED`;
* `FP_LINES`: every FP peak (order, pixel, interference order m, wavelength);
* `HC_LINES`: every matched HC line (order, pixel, catalog wavelength,
  residual in m/s).

Once per run: `cavity_length_ll_fit.dat` (APERO's file: polynomial of the
cavity length d = D/2 in nm against wavelength in nm, highest power first),
`summary.json` and `<instrument>_wavesol_figures.pdf`.

Order status: `solved` (integer confirmed by HC lines), `filled` (too few HC
lines; the integer comes from the FP orders of the neighbouring orders, step
7, good to about 0.001 FP order, and the wavelengths from the FP), `failed`,
`excluded`.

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
   `D(lambda)`, which leaves the wavelengths unchanged. Each order's lines
   are first matched with the order's own offset from the curve, so that an
   order at the end of the range, where the polynomial is least held, still
   brings its lines to the fit that corrects it.
7. **Continuity across orders**: by the grating equation, `lambda(x, o) * p`
   is smooth from order to order at a fixed pixel (`p` the echelle order
   number), and so is the FP order `m(x, o) = M_o + s * kappa_o(x)`. On the
   test data an order's `m(x)` is predicted from its neighbours (a
   polynomial across orders at each pixel) to 0.0003 to 0.0014 FP order, its
   wavelengths to 3 to 15 m/s (median): far tighter than one integer (an FP
   order, about 20 km/s) and than the order's own HC lines. So each order is
   checked against its neighbours: an integer off by one is corrected,
   orders with an FP comb but too few HC lines get their integer this way,
   and a comb that covers only part of its order (the FP fades out in water
   bands and at faint order ends) is carried over the rest by the
   neighbours' FP orders, with no extrapolation. The echelle order numbers
   are the ones that make `lambda * p` smoothest (SPIRou: 79 to 31, as
   known).

The other fibers start from the reference fiber's cavity and keep its curve:
one etalon feeds them all, so their own `D(lambda)` is the reference's times
a cubic correction fitted on their own lines (drift between exposures),
which keeps the ends of the range, where a fiber may have few lines, on the
reference's curve.

In the FP comb, peaks are kept in runs of at least five consecutive ones:
where the FP fades out, noise peaks pass a spacing test by chance, but one
at a time.

## Validation

Blind runs (cavity unknown), every fiber of the test data; the reference is
APERO's solution in the e2dsff headers where present (v0.7). "Spread" is the
scatter between orders of the median difference to APERO.

| instrument | fiber | orders solved | HC rms | vs neighbours | vs APERO: offset, spread | time (all fibers) |
|---|---|---|---|---|---|---|
| iLocater | A / B / C | 40 / 34 (+6 filled) / 40 of 40 | 54 / 60 / 38 m/s | 14 / 14 / 8 m/s | -252, 40 / -263, 44 / -224, 34 m/s | 21 s |
| NIRPS-HE v07 | A / B | 73 (+2) / 71 (+4) of 75 | 85 / 114 m/s | 3 / 14 m/s | -475, 190 / -492, 39 m/s | 12 s |
| NIRPS-HE v08 | A / B | 73 (+1) / 71 (+3) of 75 | 90 / 120 m/s | 3 / 13 m/s | (no solution in header) | 13 s |
| SPIP | A / B / C | 49 / 47 (+2) / 49 of 49 | 129 / 118 / 116 m/s | 7 / 8 / 7 m/s | -1160, 39 / -1148, 56 / -1166, 34 m/s | 19 s |
| SPIRou | A / B / C | 49 / 48 (+1) / 48 (+1) of 49 | 112 / 110 / 116 m/s | 10 / 9 / 7 m/s | (no solution in header) | 18 s |

"vs neighbours" is the median offset of an order's wavelengths from what its
neighbours predict (`NB_MS`); no order of any fiber is beyond 300 m/s.
"Offset" is the median over orders of the median difference to APERO,
"spread" its scatter between orders, leaving out the orders where APERO is
more than 5 km/s away (NIRPS v07 orders 71, 73, 74; see below); NIRPS A's
spread holds APERO's water-band order 44.

Synthetic echelle spectra (tests/) are recovered within 60 m/s, with and
without a resolving power. Notes on the disagreements with APERO:

* the global offsets: our HC residuals have a median of 0 m/s against the
  Redman line list; APERO's v0.7 solutions put the same lines at a median of
  -1.2 km/s (SPIP), which is also the zero point between the cavity found
  here and the SPIP `cavity_length_ll_fit.dat` of this repository (after
  the one-FP-order degeneracy);
* SPIP: APERO v0.7 also tilts every order by about 1.4 km/s from end to end
  against this solution, whose HC residuals are flat;
* NIRPS v0.7 orders 71, 73 and 74: APERO's are shifted by 3 to 7 nm
  (order 71 runs from 1852.3 to 1877.4 nm, leaving a 5.5 nm gap after order
  70 and overlapping order 72 by 8 nm, where consecutive orders overlap by
  1 to 1.6 nm); this solution's overlap regularly, match more HC lines (22,
  19, 22 against 13, 7, 7) and sit within 10 m/s of their neighbours'
  prediction;
* NIRPS orders 44-45 (1370-1403 nm) have very low transmission (water in the
  fibers): 4 to 8 HC lines, and an FP that covers only part of each order
  (pixels 57 to 1033 in order 44, 1810 to 4076 in order 45). Here they sit
  within 113 m/s of what their neighbours predict; APERO v0.7's are 1.6 to
  3.0 km/s away from what APERO's own neighbouring orders predict.

## Diagnostics

`scripts/fp_order_step.py` checks a solution with the continuity of the
echelle: at a fixed pixel, the FP order `m(x, o) = M_o + s * kappa_o(x)`
changes smoothly from one order to the next, so its step between consecutive
orders follows a low-order polynomial in the order number; a wrong integer
shows as a residual of +1 then -1. `kappa` comes from each order's own FP
peaks, never from the comb extended from the neighbours. Where the HC file's
header holds a solution (APERO's `WAVEnnnn` keys), it is checked the same
way.

```bash
python scripts/fp_order_step.py ../nirps_he_v07 ../nirps_he_v08 --fiber B --x 2020 --out nirps_B
```

![FP order at pixel 2020, step between consecutive orders, NIRPS-HE fiber B](docs/fp_order_step_nirps_he_B.svg)

NIRPS-HE fiber B ([PDF](docs/fp_order_step_nirps_he_B.pdf)): the step is
165.50 to 165.55 FP orders, a quadratic in the order number leaves 0.0023
(v07) and 0.0017 (v08) FP order rms, at most 0.012; degrees 3 and 4 do no
better, a straight line leaves 0.021. The small wiggle left (about 0.005) is
the same in v07, v08 and APERO's solution: the instrument's. APERO v0.7's
header solution departs from the curve at the water band (-0.15 and +0.17 FP
order, 2 to 3 km/s) and at the red end (+53.0, -53.0, +25.0, +23.0 FP orders
between orders 70 and 74).

## Instrument profiles

`coarsewave/instruments.yaml`: `wave_first`, `wave_last` (approximate
central wavelengths of the first and last orders, nm), `wave_tol`,
`resolution` (or null), `cavity_mm` (null: unknown), `ions`. A new
instrument needs only its two wavelengths (the `custom` profile).

## Tests

```bash
python -m pytest tests     # synthetic echelle, about 50 s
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
