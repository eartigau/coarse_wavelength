"""What a run leaves on disk.

Per fiber, ``<instrument>_<fiber>_wavesol.fits``:

* primary: the wavelength of every pixel (nm, vacuum), orders x pixels;
  NaN for orders not solved. Header: ``WAVEPOLY = Chebyshev``,
  ``WAVEORDN``, ``WAVEDEGN`` and ``WAVEnnnn`` (APERO's layout: per order,
  Chebyshev coefficients over pixels mapped from [0, npix-1] to [-1, 1]);
  ``CAVnnn`` the cavity polynomial (see ``CAVL0``, ``CAVLS``).
* ``ORDERS``: per order the status, the integer ``M`` (FP order of the comb's
  first peak is ``M``; along the comb ``m = M + SIGN * k``), the HC lines
  matched and their scatter, the echelle order number ``ECH_ORDER``, and
  ``NB_MS``, the offset of the order's wavelengths from what its
  neighbours predict (grating equation, m/s).
* ``FP_LINES``: every FP peak (order, pixel, m, wavelength).
* ``HC_LINES``: every HC line matched (order, pixel, catalog wavelength,
  residual in m/s).

Once per run, from the reference fiber: ``cavity_length_ll_fit.dat`` (APERO's
file: the polynomial of the cavity length d = D/2 in nm against wavelength in
nm, highest power first, one coefficient per line), ``summary.json`` and
PDF figures.
"""
from __future__ import annotations

import json
import os
from datetime import datetime
from typing import Dict, List

import numpy as np
from astropy.io import fits
from astropy.table import Table

from . import __version__
from .log import log
from .solver import Solver, velocity


def wave_map(sol: Solver) -> np.ndarray:
    out = np.full((sol.norders, sol.npix), np.nan)
    for od in sol.orders:
        if od.wave is not None:
            out[od.o] = od.wave
    return out


def cavity_poly_lambda(sol: Solver, deg: int = None) -> np.ndarray:
    """D(lambda) as a polynomial of wavelength in nm (numpy.polyval order)."""
    l0, ls = sol.cav_scale
    lam = np.linspace(l0 - ls, l0 + ls, 400)
    D = sol.cavity(lam)
    deg = len(sol.cav_fit) - 1 if deg is None else deg
    return np.polyfit(lam, D, deg)


def write_fiber(sol: Solver, path: str, meta: Dict) -> str:
    st = sol.settings
    hdr = fits.Header()
    hdr["CWVERS"] = (__version__, "coarsewave version")
    hdr["CWDATE"] = (datetime.now().isoformat(timespec="seconds"), "time of the solution")
    hdr["INSTRUME"] = (meta.get("instrument", ""), "instrument")
    hdr["FIBER"] = (meta.get("fiber", ""), "fiber")
    hdr["HCFILE"] = (os.path.basename(meta.get("hc", "")), "HC exposure")
    hdr["FPFILE"] = (os.path.basename(meta.get("fp", "")), "FP exposure")
    if sol.ref_label:
        hdr["CAVREF"] = (sol.ref_label, "fiber whose cavity started this solution")
    hdr["WAVEPOLY"] = ("Chebyshev", "type of wave polynomial")
    hdr["WAVEORDN"] = (sol.norders, "nb orders in total")
    hdr["WAVEDEGN"] = (st.wave_deg, "degree of wave polyn fit")
    i = 0
    for od in sol.orders:
        coeffs = np.full(st.wave_deg + 1, np.nan)
        if od.cheb is not None and od.wave is not None:
            coeffs[: len(od.cheb)] = od.cheb
        for c in range(st.wave_deg + 1):
            hdr[f"WAVE{i:04d}"] = (float(coeffs[c]) if np.isfinite(coeffs[c]) else 0.0,
                                   f"order {od.o} coeff {c}")
            i += 1
    hdr["SIGN"] = (sol.s, "m = M + SIGN * k along the FP comb")
    l0, ls = sol.cav_scale
    hdr["CAVL0"] = (l0, "cavity polynomial: x = (lambda - CAVL0) / CAVLS")
    hdr["CAVLS"] = (ls, "cavity polynomial scale (nm)")
    hdr["CAVDEG"] = (len(sol.cav_fit) - 1, "cavity polynomial degree")
    for k, c in enumerate(sol.cav_fit[::-1]):
        hdr[f"CAV{k:03d}"] = (float(c), f"D = 2nd (nm), coeff of x^{k}")
    sm = sol.summary
    hdr["NORDSOL"] = (sm.get("n_orders", 0), "orders solved with HC confirmation")
    hdr["NHCLINE"] = (sm.get("n_lines", 0), "HC lines matched")
    hdr["HCRMS"] = (float(sm.get("rms", np.nan)), "robust rms of HC residuals (m/s)")
    if sm.get("p_first"):
        hdr["ECHORD0"] = (int(sm["p_first"]), "echelle order number of order 0")
        hdr["ECHORDN"] = (int(sm["p_last"]), "echelle order number of the last order")
        hdr["NBMED"] = (float(sm.get("grating_offset", np.nan)),
                        "median |offset| of an order from its neighbours (m/s)")

    rows = []
    for od in sol.orders:
        rows.append((od.o, od.status, -1 if od.M is None else int(od.M), od.source,
                     od.comb.n, od.hc.n, len(od.hc_res),
                     np.nan if not np.isfinite(od.rms) else od.rms,
                     np.nan if od.wave is None else float(np.nanmin(od.wave)),
                     np.nan if od.wave is None else float(np.nanmax(od.wave)),
                     int(od.p), float(od.nb_v), float(od.cont), od.note[:200]))
    t_ord = Table(rows=rows, names=("ORDER", "STATUS", "M", "SOURCE", "N_FP", "N_HC",
                                    "N_MATCH", "RMS_MS", "WAVE_MIN", "WAVE_MAX", "ECH_ORDER",
                                    "NB_MS", "CONT", "NOTE"))
    fp_rows = [[], [], [], []]
    hc_rows = [[], [], [], [], []]
    for od in sol.orders:
        if od.fp_wave is not None and od.wave is not None:
            fp_rows[0].append(np.full(od.comb.n, od.o))
            fp_rows[1].append(od.comb.x)
            fp_rows[2].append(od.M + sol.s * od.comb.k)
            fp_rows[3].append(od.fp_wave)
        if len(od.hc_res):
            hc_rows[0].append(np.full(len(od.hc_res), od.o))
            hc_rows[1].append(od.hc_x)
            hc_rows[2].append(od.hc_cat)
            hc_rows[3].append(od.hc_res)
            hc_rows[4].append(od.hc_amp)
    cat = lambda xs, dt=float: np.concatenate(xs).astype(dt) if xs else np.zeros(0, dt)
    t_fp = Table([cat(fp_rows[0], int), cat(fp_rows[1]), cat(fp_rows[2], int), cat(fp_rows[3])],
                 names=("ORDER", "PIXEL", "M", "WAVE"))
    t_hc = Table([cat(hc_rows[0], int), cat(hc_rows[1]), cat(hc_rows[2]), cat(hc_rows[3]),
                  cat(hc_rows[4])], names=("ORDER", "PIXEL", "WAVE_CAT", "RESID_MS", "AMP"))
    hdul = fits.HDUList([fits.PrimaryHDU(wave_map(sol), header=hdr),
                         fits.BinTableHDU(t_ord, name="ORDERS"),
                         fits.BinTableHDU(t_fp, name="FP_LINES"),
                         fits.BinTableHDU(t_hc, name="HC_LINES")])
    hdul.writeto(path, overwrite=True)
    return path


def write_cavity_file(sol: Solver, path: str, deg: int = None) -> str:
    """APERO's cavity_length_ll_fit.dat: d = D/2 against wavelength (nm)."""
    coeffs = cavity_poly_lambda(sol, deg) / 2
    with open(path, "w") as handle:
        for c in coeffs:
            handle.write(f"{c!r}\n")
    return path


def figures(sols: Dict[str, Solver], path: str) -> str:
    """One PDF: cavity search, cavity curve, HC residuals, per-order scatter."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages

    with PdfPages(path) as pdf:
        for fib, sol in sols.items():
            fig, ax = plt.subplots(2, 2, figsize=(11, 7.5))
            cp = sol.cavity_profile
            if cp is not None:
                D = np.exp(cp["lnD"]) / 1e6
                for o, zp in cp["per"].items():
                    ax[0, 0].plot(D, zp, lw=0.5, alpha=0.4)
                ax[0, 0].plot(D, cp["total"], "k-", lw=1)
                ax[0, 0].axvline(cp["peak"] / 1e6, color="r", lw=0.8)
                ax[0, 0].set_xscale("log")
                ax[0, 0].set_xlabel("cavity D = 2nd (mm)")
                ax[0, 0].set_ylabel("summed significance")
                ax[0, 0].set_title(f"fiber {fib}: cavity search", fontsize=10)
            else:
                ax[0, 0].text(0.5, 0.5, f"cavity from fiber {sol.ref_label}",
                              ha="center", transform=ax[0, 0].transAxes)
            p = sol.cav_points
            if p is not None:
                res = velocity(p["D"] / sol.cavity(p["lam"]))
                sc = ax[0, 1].scatter(p["lam"][p["keep"]], res[p["keep"]], c=p["order"][p["keep"]],
                                      s=3, cmap="viridis")
                ax[0, 1].set_ylim(np.nanpercentile(res, [1, 99]) * 1.5)
                ax[0, 1].set_xlabel("wavelength (nm)")
                ax[0, 1].set_ylabel("cavity residual (m/s)")
                ax[0, 1].set_title(f"D(lambda), degree {sol.cav_degree}", fontsize=10)
                fig.colorbar(sc, ax=ax[0, 1], label="order")
            for od in sol.orders:
                if len(od.hc_res):
                    ax[1, 0].plot(od.hc_cat, od.hc_res, ".", ms=2)
            ax[1, 0].set_xlabel("wavelength (nm)")
            ax[1, 0].set_ylabel("HC residual (m/s)")
            oo = [od.o for od in sol.orders]
            rms = [od.rms for od in sol.orders]
            col = ["k" if od.status == "solved" else "orange" for od in sol.orders]
            ax[1, 1].bar(oo, np.nan_to_num(rms), color=col)
            ax[1, 1].set_xlabel("order")
            ax[1, 1].set_ylabel("HC rms (m/s)")
            sm = sol.summary
            fig.suptitle(f"fiber {fib}: {sm.get('n_orders', 0)}/{sol.norders} orders, "
                         f"{sm.get('n_lines', 0)} HC lines, rms {sm.get('rms', np.nan):.0f} m/s",
                         fontsize=11)
            fig.tight_layout()
            pdf.savefig(fig)
            plt.close(fig)
    return path


def save(sols: Dict[str, Solver], meta: Dict[str, Dict], out_dir: str, ref: str,
         instrument: str) -> List[str]:
    os.makedirs(out_dir, exist_ok=True)
    tag = instrument or "instrument"
    written = []
    for fib, sol in sols.items():
        if sol.cav_fit is None:
            continue
        m = dict(meta.get(fib, {}), fiber=fib, instrument=instrument)
        written.append(write_fiber(sol, os.path.join(out_dir, f"{tag}_{fib}_wavesol.fits"), m))
    if ref in sols and sols[ref].cav_fit is not None:
        written.append(write_cavity_file(sols[ref], os.path.join(out_dir, "cavity_length_ll_fit.dat")))
    summary = {
        "instrument": instrument, "reference_fiber": ref, "version": __version__,
        "date": datetime.now().isoformat(timespec="seconds"),
        "fibers": {fib: dict(sol.summary, files=meta.get(fib, {}),
                             cavity_mm_at=[float(sol.cavity(sol.cav_scale[0]) / 1e6),
                                           float(sol.cav_scale[0])],
                             cavity_degree=int(sol.cav_degree), sign=int(sol.s),
                             timing=sol.timing)
                   for fib, sol in sols.items() if sol.cav_fit is not None},
    }
    spath = os.path.join(out_dir, "summary.json")
    with open(spath, "w") as handle:
        json.dump(summary, handle, indent=1, default=float)
    written.append(spath)
    written.append(figures({f: s for f, s in sols.items() if s.cav_fit is not None},
                           os.path.join(out_dir, f"{tag}_wavesol_figures.pdf")))
    for w in written:
        log(f"wrote {w}", "info")
    return written
