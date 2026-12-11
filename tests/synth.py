"""A synthetic echelle: FP and HC spectra of known wavelengths.

Orders follow the grating equation (central wavelength G / p), each with a
smooth, slightly curved dispersion; the FP is an Airy comb of a chromatic
cavity D(lambda); the HC holds the catalog's uranium lines with intensities
scattered around the catalog's, plus lines missing from the catalog. Both
are blurred by a Gaussian line spread function and get noise, a blaze and
NaN edges, as extracted orders do.
"""
from __future__ import annotations

import numpy as np

from coarsewave import catalog


def make(norders=12, npix=4088, p0=60, G=88000.0, D0=2.4e7, chroma=2e-5,
         fwhm_px=2.5, finesse_coeff=4.0, seed=1, extra_frac=0.2, snr=300.0,
         curvature=-0.065):
    rng = np.random.default_rng(seed)
    x = np.arange(npix)
    u = (x - npix / 2) / (npix / 2)
    waves = np.zeros((norders, npix))
    for o in range(norders):
        p = p0 - o
        lc = G / p
        # an echelle's dispersion per pixel falls toward the red end of an
        # order (cos(beta) decreases): curvature < 0
        d1, d2 = 0.62 / p, curvature * 0.62 / p
        waves[o] = lc * (1 + d1 * u + d2 * u ** 2)

    def cavity(lam):
        return D0 * (1 + chroma * ((lam - 1600) / 300) ** 2)

    sig = fwhm_px / 2.3548
    sub = 5
    xs = (np.arange(npix * sub) + 0.5) / sub - 0.5
    kern_x = np.arange(-int(5 * sig * sub), int(5 * sig * sub) + 1) / sub
    kern = np.exp(-0.5 * (kern_x / sig) ** 2)
    kern /= kern.sum()
    blaze = np.sinc(0.8 * u) ** 2

    lines = catalog.load().select(("UI", "UII"))
    fp = np.zeros((norders, npix))
    hc = np.zeros((norders, npix))
    for o in range(norders):
        lam_f = np.interp(xs, x, waves[o])
        phase = np.pi * cavity(lam_f) / lam_f
        airy = 1 / (1 + finesse_coeff * np.sin(phase) ** 2)
        a = np.convolve(airy, kern, mode="same").reshape(npix, sub).mean(axis=1)
        fp[o] = 1e4 * blaze * (0.05 + a)
        # HC: catalog lines + lines unknown to the catalog
        sel = (lines.wave > waves[o].min()) & (lines.wave < waves[o].max())
        lw = lines.wave[sel]
        amp = np.nan_to_num(lines.flux[sel], nan=10.0) * rng.lognormal(0, 0.6, sel.sum())
        nextra = int(extra_frac * sel.sum())
        lw = np.concatenate([lw, rng.uniform(waves[o].min(), waves[o].max(), nextra)])
        amp = np.concatenate([amp, rng.choice(amp, nextra) if len(amp) else np.zeros(nextra)])
        xl = np.interp(lw, waves[o], x)
        spec = np.zeros(npix)
        for xc, aa in zip(xl, amp):
            i0, i1 = int(max(0, xc - 6 * sig)), int(min(npix, xc + 6 * sig + 1))
            xx = np.arange(i0, i1)
            spec[i0:i1] += aa * np.exp(-0.5 * ((xx - xc) / sig) ** 2)
        hc[o] = blaze * (spec * 50 + 200)
    # noise and dead edges
    for arr, level in ((fp, 1e4), (hc, None)):
        noise_scale = (np.nanmax(arr, axis=1, keepdims=True) / snr)
        arr += rng.normal(0, 1, arr.shape) * np.sqrt(np.abs(arr) * noise_scale / np.maximum(1, arr.max()) + 1) * noise_scale * 0.2
    fp[:, :60] = np.nan
    fp[:, -60:] = np.nan
    hc[:, :60] = np.nan
    hc[:, -60:] = np.nan
    return dict(fp=fp, hc=hc, wave=waves, cavity=cavity, G=G, p0=p0)
