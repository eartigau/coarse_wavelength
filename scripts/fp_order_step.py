"""Continuity check of a wavelength solution: the FP order at one pixel,
order after order.

At a fixed pixel x, the FP interference order m(x, o) = M_o + s * kappa_o(x)
changes smoothly from one echelle order to the next (by the grating
equation, lambda(x, o) * p_o is smooth across orders, and m = D / lambda).
So the step m(o) - m(o + 1) must follow a low-order polynomial in o (a
quadratic on NIRPS-HE); an order with a wrong integer shows as a residual of
+1 then -1, a wavelength offset of v as a fraction v / (c / m) of an FP
order.

kappa_o(x) comes from the order's own FP peaks, detected again here, and only
where they reach x: never from the comb that coarsewave extends from the
neighbouring orders (that would check the method against itself).

When the HC file of the first folder holds a wavelength solution in its
header (APERO's WAVEPOLY / WAVEnnnn keys), the same quantity is computed from
it, with coarsewave's cavity D(lambda) (APERO's header cavity, WCAV*, does
not give whole FP orders at the FP peaks with any reading tried, so it is not
used).

    python scripts/fp_order_step.py FOLDER [FOLDER ...] --fiber B [--ref A]
                                    [--x 2020] [--out fp_order_step]

writes ``<out>.pdf`` and ``<out>.svg`` and prints the numbers.
"""
from __future__ import annotations

import argparse
import os
import sys

import numpy as np
from astropy.io import fits

from coarsewave import log as cwlog
from coarsewave.features import find_fp_peaks, robust_polyfit
from coarsewave.session import Session


def fp_order_at(sol, x: float):
    """Per order: (o, status, m(x)) with kappa from the order's own peaks."""
    out = []
    for od in sol.orders:
        m = np.nan
        if od.M is not None:
            c = find_fp_peaks(sol.fp[od.o])
            if c.ok and c.x.min() <= x <= c.x.max():
                m = od.M + sol.s * float(c.kappa(x))
        out.append((od.o, od.status, m))
    return out


def header_wave(path: str):
    """Wavelength map from APERO's header keys, or None."""
    h = fits.getheader(path, 0)
    keys = sorted(k for k in h if k.startswith("WAVE") and k[4:].isdigit())
    if not keys:
        return None
    with fits.open(path) as hdul:
        ext = 0 if hdul[0].data is not None else 1
        nord, npix = hdul[ext].data.shape
    coeffs = np.array([h[k] for k in keys], float).reshape(nord, -1)
    x = np.arange(npix)
    if str(h.get("WAVEPOLY", "")).lower().startswith("cheb"):
        return np.array([np.polynomial.chebyshev.chebval(2 * x / (npix - 1) - 1, c) for c in coeffs])
    return np.array([np.polyval(c[::-1], x) for c in coeffs])


def steps(o, m):
    o, m = np.asarray(o), np.asarray(m, float)
    i = np.where(np.isfinite(m[:-1]) & np.isfinite(m[1:]) & (np.diff(o) == 1))[0]
    return o[i], m[i] - m[i + 1]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("folders", nargs="+", help="data folders (one series each)")
    ap.add_argument("--fiber", default="B")
    ap.add_argument("--ref", default="A", help="reference fiber solved first (its cavity starts the others)")
    ap.add_argument("--x", type=float, default=2020.0, help="pixel")
    ap.add_argument("--deg", type=int, default=2, help="degree of the polynomial in order number")
    ap.add_argument("--out", default="fp_order_step")
    args = ap.parse_args(argv)
    cwlog.ECHO = False
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    series, header = [], None
    for folder in args.folders:
        ses = Session()
        ses.scan(folder)
        fibers = [f for f in (args.ref, args.fiber) if f in ses.pairs]
        if args.fiber not in ses.pairs:
            print(f"{folder}: no fiber {args.fiber}", file=sys.stderr)
            return 1
        ses.run(sorted(set(fibers), key=fibers.index), fibers[0], ses.profile, background=False)
        sol = ses.solvers[args.fiber]
        rows = fp_order_at(sol, args.x)
        o = [r[0] for r in rows]
        so, dm = steps(o, [r[2] for r in rows])
        fit, keep = robust_polyfit(so + 0.5, dm, args.deg, nsig=5)
        res = dm - np.polyval(fit, so + 0.5)
        stat = {r[0]: r[1] for r in rows}
        name = os.path.basename(os.path.normpath(folder))
        series.append(dict(name=name, so=so, dm=dm, res=res, fit=fit, keep=keep, stat=stat,
                           p0=sol.orders[0].p, norders=sol.norders))
        rms = 1.4826 * np.median(np.abs(res[keep]))
        print(f"{name} fiber {args.fiber}: {len(so)} steps, degree {args.deg}: rms {rms:.4f}, "
              f"max |residual| {np.max(np.abs(res)):.4f} FP order (a wrong integer: 1)")
        if header is None:
            w = header_wave(ses.meta[args.fiber]["hc"])
            if w is not None:
                i = int(args.x)
                lam = w[:, i] + (args.x - i) * (w[:, i + 1] - w[:, i])
                ho, hdm = steps(np.arange(len(lam)), sol.cavity(lam) / lam)
                hres = hdm - np.polyval(fit, ho + 0.5)
                header = dict(name=name, so=ho, dm=hdm, res=hres)
                far = [(int(a), round(float(r), 2)) for a, r in zip(ho, hres) if abs(r) > 0.05]
                print(f"{name} header solution: steps off the curve by more than 0.05 FP order: {far}")

    good, filled = "#1a8f5a", "#e08a00"
    fig, ax = plt.subplots(3 if header else 2, 1, figsize=(10, 10.5 if header else 7.5), sharex=True,
                           gridspec_kw=dict(height_ratios=[1.3, 1, 1] if header else [1.3, 1]))
    marks = ["o", "s", "^", "D"]
    allr = np.concatenate([s["dm"] for s in series])
    lo, hi = np.percentile(allr, 1) - 0.02, np.percentile(allr, 99) + 0.02
    for k, s in enumerate(series):
        c = [filled if "filled" in (s["stat"][a], s["stat"].get(a + 1)) else good for a in s["so"]]
        mk = marks[k % len(marks)]
        face = c if k == 0 else "none"
        ax[0].scatter(s["so"] + 0.5, s["dm"], marker=mk, s=20, facecolors=face, edgecolors=c, lw=0.9,
                      zorder=3, label=f"coarsewave, {s['name']}")
        ax[1].scatter(s["so"] + 0.5, s["res"], marker=mk, s=20, facecolors=face, edgecolors=c, lw=0.9,
                      zorder=3, label=f"{s['name']}: rms {1.4826 * np.median(np.abs(s['res'][s['keep']])):.4f}, "
                                      f"max {np.max(np.abs(s['res'])):.4f} FP order")
    xg = np.linspace(0, series[0]["norders"] - 1, 300)
    ax[0].plot(xg, np.polyval(series[0]["fit"], xg), color="k", lw=0.8, zorder=2,
               label=f"polynomial of degree {args.deg} in order number ({series[0]['name']})")
    if header:
        inside = (header["dm"] > lo) & (header["dm"] < hi)
        ax[0].scatter(header["so"][inside] + 0.5, header["dm"][inside], marker="x", color="#888", s=18,
                      lw=0.8, zorder=2, label=f"header solution of {header['name']}")
        out = ~inside
        if out.any():
            # off the axis: a red triangle on its edge, the values listed
            xo, do, ro = header["so"][out] + 0.5, header["dm"][out], header["res"][out]
            ax[0].scatter(xo[do > hi], np.full((do > hi).sum(), hi), marker="^", color="#c62828", s=30,
                          clip_on=False, zorder=4)
            ax[0].scatter(xo[do < lo], np.full((do < lo).sum(), lo), marker="v", color="#c62828", s=30,
                          clip_on=False, zorder=4)
            txt = "header solution off the axis (step - curve, FP orders):\n" + "\n".join(
                f"  {int(a - 0.5)} -> {int(a + 0.5)}: " + (f"{r:+.2f}" if abs(r) < 1 else f"{r:+.1f}")
                for a, r in zip(xo, ro))
            ax[0].text(0.5, 0.97, txt, transform=ax[0].transAxes, ha="center", va="top", fontsize=7,
                       color="#c62828", family="monospace",
                       bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#e8b4b4", lw=0.6))
        ax[2].axhline(0, color="k", lw=0.6)
        ax[2].scatter(series[0]["so"] + 0.5, series[0]["res"], color=good, s=14,
                      label=f"coarsewave, {series[0]['name']}")
        ax[2].scatter(header["so"] + 0.5, header["res"], marker="x", color="#c62828", s=20, lw=0.9,
                      label=f"header solution, {header['name']}")
        ax[2].set_yscale("symlog", linthresh=0.01)
        ax[2].set_ylabel("step - polynomial (FP orders)\nsymmetric log")
        ax[2].legend(fontsize=7.5, loc="lower left")
    ax[0].set_ylim(lo, hi)
    ax[0].set_ylabel(f"step of the FP order\nm(o) - m(o+1) at x = {args.x:.0f}")
    ax[0].legend(fontsize=7.5, loc="lower left")
    ax[0].set_title(f"fiber {args.fiber}: FP order at pixel {args.x:.0f}, step between consecutive "
                    f"orders (orange: an order of the pair has no HC confirmation)", fontsize=9.5)
    ax[1].axhline(0, color="k", lw=0.6)
    lim = max(0.02, 1.2 * max(np.max(np.abs(s["res"])) for s in series))
    ax[1].set_ylim(-lim, lim)
    ax[1].set_ylabel("step - polynomial\n(FP orders)")
    ax[1].legend(fontsize=7.5, loc="lower left")
    ax[1].text(0.99, 0.95, "a wrong integer shows as +1 then -1", transform=ax[1].transAxes,
               ha="right", va="top", fontsize=7.5)
    ax[-1].set_xlabel("order (the step between o and o+1 is plotted at o + 0.5)")
    p0 = series[0]["p0"]
    if p0:
        sec = ax[0].secondary_xaxis("top", functions=(lambda o: p0 - o, lambda p: p0 - p))
        sec.set_xlabel("echelle order number p", fontsize=8)
    for a in ax:
        a.grid(alpha=0.25, lw=0.5)
    fig.tight_layout()
    for ext in ("pdf", "svg"):
        fig.savefig(f"{args.out}.{ext}")
    print(f"wrote {args.out}.pdf and {args.out}.svg")
    return 0


if __name__ == "__main__":
    sys.exit(main())
