"""What one extracted order holds: FP peaks with their running index, HC lines.

Nothing here knows a wavelength. The FP peaks of an order are counted with
consecutive integers ``k`` (gaps in the comb are bridged with the local
period), and every HC line gets its fractional FP index ``kappa``: the
position of the line along the comb. Within an order, the FP order of a
line is then ``m = M_o + s * kappa`` for an integer ``M_o`` and a sign ``s``
common to all orders, which the solver finds.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Optional

import numpy as np
from scipy import ndimage


# ---------------------------------------------------------------------------
# small numerical helpers
# ---------------------------------------------------------------------------

def robust_polyfit(x, y, deg, nsig=4.0, niter=10, w=None):
    """Polynomial fit with iterative rejection (MAD based).

    Returns the coefficients (numpy.polyval order) and the mask of points
    kept. ``x`` is centred and scaled inside; the coefficients returned are
    for the raw ``x``.
    """
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    keep = np.isfinite(x) & np.isfinite(y)
    if w is not None:
        keep &= np.isfinite(w)
    if keep.sum() <= deg:
        return np.full(deg + 1, np.nan), keep
    for _ in range(niter):
        fit = np.polyfit(x[keep], y[keep], deg,
                         w=None if w is None else w[keep])
        res = y - np.polyval(fit, x)
        sig = 1.4826 * np.nanmedian(np.abs(res[keep]))
        if not np.isfinite(sig) or sig == 0:
            break
        new = np.isfinite(res) & (np.abs(res) < nsig * sig)
        if w is not None:
            new &= np.isfinite(w)
        if new.sum() <= deg or np.array_equal(new, keep):
            keep = new if new.sum() > deg else keep
            break
        keep = new
    fit = np.polyfit(x[keep], y[keep], deg, w=None if w is None else w[keep])
    return fit, keep


def fill_nans(sp: np.ndarray) -> np.ndarray:
    """Linear interpolation across NaNs (edges get the nearest value)."""
    sp = np.array(sp, float)
    good = np.isfinite(sp)
    if good.sum() < 2:
        return np.zeros_like(sp)
    idx = np.arange(len(sp))
    sp[~good] = np.interp(idx[~good], idx[good], sp[good])
    return sp


def subpixel_peaks(sp: np.ndarray, pix: np.ndarray, half: int = 1):
    """Gaussian centroid of peaks: weighted parabola on log flux.

    ``pix`` are integer positions of local maxima of ``sp`` (background
    removed, positive). Uses ``2 * half + 1`` points, weighted by flux**2
    (the log of a Gaussian is a parabola). Returns position, FWHM (pixels)
    and peak amplitude; NaN where the fit fails.
    """
    pix = np.asarray(pix, int)
    n = len(sp)
    offs = np.arange(-half, half + 1)
    idx = pix[:, None] + offs[None, :]
    valid = (idx >= 0) & (idx < n)
    idx = np.clip(idx, 0, n - 1)
    f = sp[idx]
    ok = valid & (f > 0)
    f = np.where(ok, f, np.nan)
    lf = np.log(f)
    w = np.where(ok, f ** 2, 0.0)
    xx = offs[None, :].astype(float)
    # weighted least squares for a + b x + c x^2, done in closed form
    s0 = np.nansum(w, axis=1)
    s1 = np.nansum(w * xx, axis=1)
    s2 = np.nansum(w * xx ** 2, axis=1)
    s3 = np.nansum(w * xx ** 3, axis=1)
    s4 = np.nansum(w * xx ** 4, axis=1)
    t0 = np.nansum(np.where(ok, w * lf, 0), axis=1)
    t1 = np.nansum(np.where(ok, w * lf * xx, 0), axis=1)
    t2 = np.nansum(np.where(ok, w * lf * xx ** 2, 0), axis=1)
    mat = np.stack([np.stack([s0, s1, s2], -1),
                    np.stack([s1, s2, s3], -1),
                    np.stack([s2, s3, s4], -1)], -2)
    rhs = np.stack([t0, t1, t2], -1)
    pos = np.full(len(pix), np.nan)
    fwhm = np.full(len(pix), np.nan)
    amp = np.full(len(pix), np.nan)
    good = ok.sum(axis=1) >= 3
    if good.any():
        det = np.linalg.det(mat[good])
        g2 = np.where(good)[0][np.abs(det) > 1e-12]
        if len(g2):
            sol = np.linalg.solve(mat[g2], rhs[g2][..., None])[..., 0]
            a, b, c = sol[:, 0], sol[:, 1], sol[:, 2]
            fine = c < 0
            dx = np.where(fine, -b / (2 * c), np.nan)
            fine &= np.abs(dx) < half + 0.5
            pos[g2[fine]] = pix[g2[fine]] + dx[fine]
            sig = np.sqrt(-1 / (2 * c[fine]))
            fwhm[g2[fine]] = 2.3548 * sig
            amp[g2[fine]] = np.exp(a[fine] - b[fine] ** 2 / (4 * c[fine]))
    return pos, fwhm, amp


def running_floor(sp: np.ndarray, width: int) -> np.ndarray:
    """Low envelope of a spectrum: running minimum, then smoothed."""
    width = max(3, int(width) | 1)
    lo = ndimage.minimum_filter1d(sp, width, mode="nearest")
    return ndimage.uniform_filter1d(lo, width, mode="nearest")


# ---------------------------------------------------------------------------
# FP comb
# ---------------------------------------------------------------------------

@dataclass
class FPComb:
    """The FP peaks of one order, counted along the comb."""
    x: np.ndarray            # peak positions (pixels)
    k: np.ndarray            # running integer index, increasing with x
    amp: np.ndarray          # peak amplitude
    fwhm: np.ndarray         # FWHM (pixels)
    period_fit: np.ndarray   # polyval coefficients of the local period P(x)
    kfit: np.ndarray         # polyval coefficients of k(x), x scaled (see kscale)
    kscale: tuple            # (x0, xs): k(x) = polyval(kfit, (x - x0) / xs)
    npix: int
    ok: bool = True
    note: str = ""

    def kappa(self, x) -> np.ndarray:
        """Fractional FP index at pixel x (smooth model of the comb)."""
        x0, xs = self.kscale
        return np.polyval(self.kfit, (np.asarray(x, float) - x0) / xs)

    def dkdx(self, x) -> np.ndarray:
        x0, xs = self.kscale
        return np.polyval(np.polyder(self.kfit), (np.asarray(x, float) - x0) / xs) / xs

    @property
    def n(self) -> int:
        return len(self.x)


def _dominant_period(sp: np.ndarray) -> float:
    """Period of the comb (pixels) from the autocorrelation of the order."""
    good = np.isfinite(sp)
    if good.sum() < 50:
        return np.nan
    s = fill_nans(sp)
    s = s - ndimage.uniform_filter1d(s, 101, mode="nearest")
    s[~good] = 0
    n = len(s)
    nfft = 1 << int(np.ceil(np.log2(2 * n)))
    f = np.fft.rfft(s, nfft)
    ac = np.fft.irfft(np.abs(f) ** 2, nfft)[: n // 4]
    ac /= ac[0] if ac[0] != 0 else 1
    # the first local maximum that is at least half the strongest one (a
    # comb sampled at a non-integer period beats at twice its period)
    d = np.diff(ac)
    start = np.argmax(d > 0) if np.any(d > 0) else 1
    if start >= len(ac) - 2:
        return np.nan
    peaks = np.where((ac[1:-1] > ac[:-2]) & (ac[1:-1] >= ac[2:]))[0] + 1
    peaks = peaks[peaks >= start]
    if len(peaks) == 0:
        return np.nan
    strong = peaks[ac[peaks] > 0.5 * ac[peaks].max()]
    lag = int(strong[0])
    if lag <= 1 or lag >= len(ac) - 1:
        return np.nan
    y0, y1, y2 = ac[lag - 1], ac[lag], ac[lag + 1]
    den = y0 - 2 * y1 + y2
    frac = 0.5 * (y0 - y2) / den if den != 0 else 0.0
    return lag + frac


def find_fp_peaks(sp: np.ndarray, kdeg: int = 5) -> FPComb:
    """Detect the FP peaks of one order and count them along the comb."""
    sp = np.asarray(sp, float)
    npix = len(sp)
    empty = FPComb(np.zeros(0), np.zeros(0, int), np.zeros(0), np.zeros(0),
                   np.array([np.nan]), np.array([np.nan]), (0.0, 1.0), npix,
                   ok=False)
    period = _dominant_period(sp)
    if not np.isfinite(period) or period < 2.5:
        empty.note = "no comb period found"
        return empty

    good = np.isfinite(sp)
    s = fill_nans(sp)
    bg = running_floor(s, int(2 * period) + 1)
    s = s - bg
    s[~good] = 0
    sm = ndimage.gaussian_filter1d(s, max(0.5, period / 10))
    # local maxima that are the highest within +-0.45 period
    win = max(3, int(0.9 * period) | 1)
    mx = ndimage.maximum_filter1d(sm, win, mode="nearest")
    cand = np.where((sm == mx) & (sm > 0))[0]
    cand = cand[(cand > 1) & (cand < npix - 2)]
    if len(cand) < 10:
        empty.note = "fewer than 10 FP peaks"
        return empty
    # reject peaks far below their neighbours (noise between real peaks)
    env = ndimage.maximum_filter1d(sm, int(6 * period) | 1, mode="nearest")
    cand = cand[sm[cand] > 0.15 * env[cand]]
    # also reject peaks next to NaNs (truncated)
    near_nan = ndimage.binary_dilation(~good, iterations=max(2, int(period / 2)))
    cand = cand[~near_nan[cand]]
    if len(cand) < 10:
        empty.note = "fewer than 10 FP peaks"
        return empty

    # centroids: half-width of the fit from the line width (FWHM ~ P/2 for a
    # low-finesse etalon, a few pixels for a high-finesse one)
    half = 1
    pos, fwhm, amp = subpixel_peaks(s, cand, half)
    fw_med = np.nanmedian(fwhm)
    if np.isfinite(fw_med) and fw_med > 4:
        half = int(min(np.floor(period / 4), max(1, round(fw_med / 2.5))))
        pos, fwhm, amp = subpixel_peaks(s, cand, half)
    keep = np.isfinite(pos) & np.isfinite(amp) & (amp > 0)
    x, fw, amp = pos[keep], fwhm[keep], amp[keep]
    order = np.argsort(x)
    x, fw, amp = x[order], fw[order], amp[order]

    # local period P(x), then remove extra peaks that break the count (one at
    # a time; noise where the FP fades out can give many)
    for _ in range(len(x)):
        if len(x) < 10:
            empty.note = "fewer than 10 FP peaks after cleaning"
            return empty
        d = np.diff(x)
        xm = 0.5 * (x[1:] + x[:-1])
        sel = (d > 0.6 * period) & (d < 1.4 * period)
        if sel.sum() < 5:
            empty.note = "comb spacing irregular"
            return empty
        pdeg = 2 if sel.sum() > 30 else 0
        pfit, _ = robust_polyfit(xm[sel], d[sel], pdeg, nsig=4)
        ploc = np.polyval(pfit, xm)
        r = d / ploc
        n = np.round(r).astype(int)
        bad = (np.abs(r - n) > 0.3) | (n < 1)
        if not bad.any():
            break
        # the worst gap: drop the weaker peak of the pair
        j = np.argmax(np.abs(r - n) * bad + (n < 1))
        drop = j if amp[j] < amp[j + 1] else j + 1
        x = np.delete(x, drop)
        fw = np.delete(fw, drop)
        amp = np.delete(amp, drop)
    else:
        empty.note = "comb spacing irregular"
        return empty
    # runs of consecutive peaks (steps of at most 2 periods): where the FP
    # fades out (water bands), noise peaks pass the spacing test by chance,
    # but one by one; real peaks come in runs. Then the steps between the
    # runs kept, counted again; a step whose count is unsure splits the comb
    # and the larger part is kept (the neighbouring orders carry the comb
    # over the rest, solver step 7)
    brk = np.where(n > 2)[0]
    keep = np.zeros(len(x), bool)
    for a, b in zip(np.r_[0, brk + 1], np.r_[brk, len(x) - 1]):
        if b - a + 1 >= 5:
            keep[a:b + 1] = True
    x, fw, amp = x[keep], fw[keep], amp[keep]
    while True:
        if len(x) < 10:
            empty.note = "fewer than 10 FP peaks in runs"
            return empty
        d = np.diff(x)
        r = d / np.polyval(pfit, 0.5 * (x[1:] + x[:-1]))
        n = np.round(r).astype(int)
        unsure = np.where((np.abs(r - n) > 0.3) | (n < 1))[0]
        if not len(unsure):
            break
        j = unsure[0]
        sl = slice(0, j + 1) if j + 1 >= len(x) - j - 1 else slice(j + 1, None)
        x, fw, amp = x[sl], fw[sl], amp[sl]
    k = np.concatenate([[0], np.cumsum(n)])

    # smooth model k(x); reject peaks that do not follow it
    x0, xs = 0.5 * npix, 0.5 * npix
    deg = int(min(kdeg, max(1, len(x) // 10)))
    kfit, keep = robust_polyfit((x - x0) / xs, k, deg, nsig=5)
    res = k - np.polyval(kfit, (x - x0) / xs)
    keep &= np.abs(res) < 0.15
    if keep.sum() < 10:
        empty.note = "comb count inconsistent"
        return empty
    kfit = np.polyfit((x[keep] - x0) / xs, k[keep], deg)
    x, k, amp, fw = x[keep], k[keep], amp[keep], fw[keep]
    k = k - k[0]
    kfit = np.polyfit((x - x0) / xs, k, deg)
    return FPComb(x=x, k=k, amp=amp, fwhm=fw, period_fit=pfit, kfit=kfit,
                  kscale=(x0, xs), npix=npix, ok=True,
                  note=f"{len(x)} peaks, period {np.nanmedian(np.diff(x) / np.diff(k)):.2f} px")


# ---------------------------------------------------------------------------
# HC lines
# ---------------------------------------------------------------------------

@dataclass
class HCLines:
    x: np.ndarray       # line positions (pixels)
    amp: np.ndarray     # amplitude above background
    fwhm: np.ndarray    # FWHM (pixels)
    snr: np.ndarray     # peak / noise
    noise: float = np.nan
    ok: bool = True
    note: str = ""

    @property
    def n(self) -> int:
        return len(self.x)


def find_hc_lines(sp: np.ndarray, nmax: int = 150, nsig: float = 8.0,
                  width_hint: Optional[float] = None) -> HCLines:
    """Emission lines of one order: position, amplitude, width.

    The background is a running low envelope; the noise a MAD of what is
    left once lines are masked. Lines must be ``nsig`` above the noise, have
    a width consistent with the order's median, and are sorted by
    amplitude, brightest first (``nmax`` at most).
    """
    sp = np.asarray(sp, float)
    npix = len(sp)
    good = np.isfinite(sp)
    if good.sum() < 100:
        return HCLines(*(np.zeros(0),) * 4, ok=False, note="no valid pixels")
    s = fill_nans(sp)
    wbg = 31 if width_hint is None else int(max(15, 8 * width_hint)) | 1
    bg = ndimage.median_filter(s, wbg, mode="nearest")
    bg = ndimage.uniform_filter1d(bg, wbg, mode="nearest")
    hp = s - bg
    hp[~good] = 0
    # noise from the pixels that are not in lines
    mad = np.nanmedian(np.abs(hp[good]))
    quiet = good & (np.abs(hp) < 5 * 1.4826 * mad)
    noise = 1.4826 * np.nanmedian(np.abs(hp[quiet])) if quiet.sum() > 50 else mad
    if not np.isfinite(noise) or noise <= 0:
        noise = np.nanstd(hp[good])
    cand = np.where((hp > np.roll(hp, 1)) & (hp >= np.roll(hp, -1))
                    & (hp > nsig * noise))[0]
    near_nan = ndimage.binary_dilation(~good, iterations=3)
    cand = cand[(cand > 2) & (cand < npix - 3) & ~near_nan[cand]]
    if len(cand) == 0:
        return HCLines(*(np.zeros(0),) * 4, noise=noise, ok=False,
                       note="no line above threshold")
    pos, fwhm, amp = subpixel_peaks(hp, cand, 1)
    keep = np.isfinite(pos) & np.isfinite(fwhm) & (amp > 0)
    pos, fwhm, amp = pos[keep], fwhm[keep], amp[keep]
    if len(pos) >= 5:
        med = np.nanmedian(fwhm)
        # refit with a wider window for well-sampled lines
        if med > 3.5:
            half = int(max(1, round(med / 2.5)))
            p2, f2, a2 = subpixel_peaks(hp, np.round(pos).astype(int), half)
            ok2 = np.isfinite(p2) & np.isfinite(f2) & (a2 > 0)
            pos, fwhm, amp = p2[ok2], f2[ok2], a2[ok2]
            med = np.nanmedian(fwhm)
        sel = (fwhm > 0.6 * med) & (fwhm < 1.6 * med)
        pos, fwhm, amp = pos[sel], fwhm[sel], amp[sel]
    # peak flux close to the fitted amplitude (no hot pixels, no blends)
    ipos = np.clip(np.round(pos).astype(int), 0, npix - 1)
    ratio = hp[ipos] / amp
    sel = (ratio > 0.6) & (ratio < 1.4)
    pos, fwhm, amp = pos[sel], fwhm[sel], amp[sel]
    order = np.argsort(-amp)[:nmax]
    pos, fwhm, amp = pos[order], fwhm[order], amp[order]
    return HCLines(x=pos, amp=amp, fwhm=fwhm, snr=amp / noise, noise=noise,
                   ok=len(pos) > 0, note=f"{len(pos)} lines")
