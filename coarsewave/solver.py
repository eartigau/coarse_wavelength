"""A wavelength solution from one FP and one HC exposure, cavity unknown.

The arithmetic
--------------
An FP peak of interference order ``m`` sits at ``lambda = D(lambda) / m``,
``D`` being the effective cavity (``2 n d``, slowly chromatic). Along one
extracted order the peaks are counted (``k``, features.FPComb) and every HC
line gets its fractional comb index ``kappa``. With an integer ``M_o`` per
order and a sign ``s`` common to all orders,

    m(kappa) = M_o + s * kappa,        lambda = D / m.

So the FP fixes the whole shape of the dispersion of an order and only
``M_o`` and ``D`` are left. The steps:

1. ``sign``: the FP period in pixels grows toward the red end of an echelle
   order, so ``s`` is read from the FP alone.
2. ``links``: where adjacent orders overlap, the same HC lines appear in
   both at the same ``m``; their ``kappa`` differ by an exact integer, which
   gives ``M_{o+1} - M_o`` without any wavelength (after Brandt et al. 2020,
   AJ 160, 25, who use duplicated features to fix the shape of the echelle
   solution).
3. ``probe``: on a few orders, a 2D search over ``M`` (grid) and ``ln D``
   (histogram of catalog-implied values: for a trial ``M`` the cavity only
   shifts ``ln lambda``). The search range in ``M`` comes from the cavity
   range given, or from the resolving power: ``m = R * FWHM_kappa``, the HC
   line width counted in FP periods. Each probe gives a score profile over
   ``ln D``; the cavity is the peak of their sum, since all orders share it.
4. ``narrow``: every order is searched again with ``D`` near that peak; this
   pins its wavelengths (``lambda_ref`` at the median ``kappa`` of its lines)
   but leaves ``M_o`` uncertain by a few units (the shape of one order is a
   weak lever on ``M``).
5. ``assign``: integers ``M_o`` from the smoothness of ``D(lambda)`` across
   orders, propagating outward from the best order: one unit of ``M`` moves
   ``D`` by ``lambda`` (~1e-4 relative), far more than the chromatic change
   between neighbouring orders. Links are checked against the result.
6. ``fit``: all HC lines matched to the catalog give ``D = m * lambda_cat``;
   a polynomial ``D(lambda)`` gives every FP peak its wavelength and each
   order a polynomial ``lambda(x)``. The absolute ``m`` is degenerate with
   the linear term of ``D(lambda)`` (Bauer et al. 2015, A&A 581, A117): the
   integer offset kept is the one with the flattest ``D(lambda)``, which
   leaves the wavelengths unchanged.
7. ``continuity``: by the grating equation, ``lambda(x, o) * p_o`` is smooth
   across orders at a fixed pixel (``p`` the echelle order number), and so
   is the FP order ``m(x, o)``. Each order is predicted from its neighbours
   (to ~0.001 FP order, ~10 m/s on the test instruments): this corrects
   wrong integers, gives orders without HC lines their integer, and extends
   combs that cover only part of an order (water bands); ``grating_check``
   then reports how far each order's wavelengths are from its neighbours'.
"""
from __future__ import annotations

import multiprocessing
import os
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass, field, replace
from typing import Dict, List, Optional, Tuple

import numpy as np
from astropy import constants

from .catalog import LineList
from .features import FPComb, HCLines, find_fp_peaks, find_hc_lines, robust_polyfit
from .log import log

C_MS = constants.c.value



def velocity(ratio):
    """Relativistic velocity (m/s) of a wavelength ratio."""
    r2 = np.asarray(ratio, float) ** 2
    return C_MS * (r2 - 1) / (r2 + 1)


# ---------------------------------------------------------------------------
# settings and per-order state
# ---------------------------------------------------------------------------

@dataclass
class Settings:
    wave_first: float                 # approx. central wavelength of order 0 (nm)
    wave_last: float                  # approx. central wavelength of the last order (nm)
    wave_tol: float = 0.05            # fractional tolerance on those (per order)
    resolution: Optional[float] = None  # approximate resolving power
    cavity_mm: Optional[Tuple[float, float]] = None  # prior range on D = 2nd (mm)
    ions: Tuple[str, ...] = ("UI", "UII")
    n_hc_search: int = 60             # brightest HC lines used in the searches
    n_hc_fit: int = 400               # HC lines per order used in the final fit
    n_probes: int = 6
    cavity_deg: int = 0               # degree of D(lambda); 0: chosen from the data
    wave_deg: int = 5                 # degree of lambda(x) per order
    sign: int = 0                     # +1/-1, 0: from the FP
    min_z: float = 5.0                # significance for an order's own solution
    oversamp: float = 1.5
    tol_scale: float = 1.0            # matching tolerance in HC half-widths
    narrow_window: float = 2e-3       # +- relative window on D, first narrow pass
    narrow_window2: float = 4e-4      # +- relative window on D, second narrow pass
    fill: bool = True                 # unsolved orders: integer from the trend, flagged "filled"
    ref_deg: int = 3                  # other fibers: degree of their correction to the reference cavity
    excluded: Tuple[int, ...] = ()    # orders left out by the user
    forced_m: Dict[int, int] = field(default_factory=dict)  # user's M_o
    cavity_override: Optional[float] = None  # user's choice of D (nm) for step 4

    def lam_prior(self, o: int, norders: int) -> float:
        if norders <= 1:
            return 0.5 * (self.wave_first + self.wave_last)
        inv = np.interp(o, [0, norders - 1], [1 / self.wave_first, 1 / self.wave_last])
        return 1 / inv


@dataclass
class OrderState:
    o: int
    comb: FPComb
    hc: HCLines
    lam_prior: float
    kappa: np.ndarray = field(default_factory=lambda: np.zeros(0))
    fwhm_k: float = np.nan
    kref: float = np.nan              # median kappa of the search lines
    probe: Optional[dict] = None
    narrow: Optional[dict] = None
    pin: Optional[dict] = None
    lam_ref: float = np.nan           # wavelength at kref, from the order's own HC lines
    M: Optional[int] = None           # assigned: m = M + s * kappa
    source: str = ""                  # how M was found
    rung: float = np.nan              # D residual in units of lambda (rungs)
    status: str = "pending"
    note: str = ""
    # final products
    wave: Optional[np.ndarray] = None
    fp_wave: Optional[np.ndarray] = None
    hc_x: np.ndarray = field(default_factory=lambda: np.zeros(0))
    hc_cat: np.ndarray = field(default_factory=lambda: np.zeros(0))
    hc_res: np.ndarray = field(default_factory=lambda: np.zeros(0))
    hc_amp: np.ndarray = field(default_factory=lambda: np.zeros(0))
    rms: float = np.nan
    cheb: Optional[np.ndarray] = None
    # continuity with the neighbouring orders (step 7)
    hc_all: Optional[HCLines] = None  # every HC line, also those beyond the comb
    extended: Optional[Tuple[float, float, float, float]] = None  # comb (lo, hi) and kappa's new range
    cont: float = np.nan              # neighbours' FP order minus this order's (FP orders)
    cont_bad: bool = False            # comb does not follow the neighbours
    p: int = 0                        # echelle order number (grating equation)
    nb_v: float = np.nan              # neighbours' wavelengths against this order's (m/s)

    @property
    def usable(self) -> bool:
        return self.comb.ok and self.hc.n >= 5


# ---------------------------------------------------------------------------
# the core vote: for trial M's, histogram of catalog-implied ln D
# ---------------------------------------------------------------------------

def vote(kc: np.ndarray, s: int, Ms: np.ndarray, lo: np.ndarray, hi: np.ndarray,
         tau_k: float, lnL: np.ndarray, chunk: int = 24,
         profile: Optional[dict] = None):
    """Best number of coincidences per trial ``M``.

    For trial ``M`` the HC line ``i`` and catalog line ``j`` agree when
    ``ln D = ln lambda_j + ln(M + s * kc_i)``; the votes are binned with a
    width of ``tau_k / M`` (the matching tolerance in ``ln lambda``) between
    ``lo`` and ``hi`` (per-trial bounds on ``ln D``). Returns the best count
    and its ``ln D`` per trial. ``profile`` (dict with ``g0``, ``step``,
    ``val``) is updated with the best count per global ``ln D`` bin.
    """
    nT = len(Ms)
    best = np.zeros(nT)
    bestD = np.full(nT, np.nan)
    bestsig = np.zeros(nT)
    nL = len(lnL)
    if nL == 0 or len(kc) == 0:
        return best, bestD, bestsig
    for a in range(0, nT, chunk):
        M = Ms[a:a + chunk]
        t = len(M)
        lo_t = lo[a:a + chunk]
        hi_t = hi[a:a + chunk]
        arg = M[:, None] + s * kc[None, :]
        u = np.log(np.where(arg > 0, arg, np.nan))
        umax = np.nanmax(u, axis=1)
        umin = np.nanmin(u, axis=1)
        i0 = np.searchsorted(lnL, lo_t - umax)
        i1 = np.searchsorted(lnL, hi_t - umin)
        Lw = int(np.max(i1 - i0)) if t else 0
        if Lw <= 0:
            continue
        idx = i0[:, None] + np.arange(Lw)[None, :]
        cvalid = idx < i1[:, None]
        idx = np.minimum(idx, nL - 1)
        c = lnL[idx]
        beta = tau_k / M
        nb = np.ceil((hi_t - lo_t) / beta).astype(np.int64) + 2
        NB = int(nb.max()) + 1
        b = np.floor((c[:, None, :] + u[:, :, None] - lo_t[:, None, None])
                     / beta[:, None, None])
        ok = cvalid[:, None, :] & np.isfinite(b) & (b >= 0) & (b < nb[:, None, None] - 1)
        flat = (np.arange(t)[:, None, None] * NB + np.where(ok, b, 0).astype(np.int64))[ok]
        cnt = np.bincount(flat, minlength=t * NB).reshape(t, NB)
        cnt2 = cnt[:, :-1] + cnt[:, 1:]
        ib = np.argmax(cnt2, axis=1)
        best[a:a + t] = cnt2[np.arange(t), ib]
        bestD[a:a + t] = lo_t + (ib + 1) * beta
        # chance coincidences expected per (double) bin in this trial: the
        # tolerance in ln(lambda) is tau_k / M, so small M (short cavities)
        # collect more of them; the significance makes trials comparable
        lam_bg = 2.0 * ok.sum(axis=(1, 2)) / (nb - 1)
        bestsig[a:a + t] = (best[a:a + t] - lam_bg) / np.sqrt(lam_bg + 1.0)
        if profile is not None:
            g0, gstep, val = profile["g0"], profile["step"], profile["val"]
            ng = len(val)
            centers = lo_t[:, None] + (np.arange(NB - 1)[None, :] + 1) * beta[:, None]
            g = np.clip(np.floor((centers - g0) / gstep).astype(np.int64), 0, ng - 1)
            G = (np.arange(t)[:, None] * ng + g).ravel()
            starts = np.flatnonzero(np.r_[True, np.diff(G) != 0])
            sig2 = (cnt2 - lam_bg[:, None]) / np.sqrt(lam_bg[:, None] + 1.0)
            vals = np.maximum.reduceat(sig2.ravel(), starts)
            np.maximum.at(val, G[starts] % ng, vals)
    return best, bestD, bestsig


def _probe_job(args):
    """One probe's vote (top level so that a process pool can run it)."""
    kc, s, Ms, lo, hi, tau, lnL, g0, gstep, ng = args
    prof = dict(g0=g0, step=gstep, val=np.full(ng, -np.inf))
    best, bestD, sig = vote(kc, s, Ms, lo, hi, tau, lnL, profile=prof)
    return best, bestD, sig, prof["val"]


def zscore(values: np.ndarray, at: float) -> float:
    v = np.asarray(values, float)
    v = v[np.isfinite(v)]
    if len(v) < 5:
        return np.nan
    med = np.median(v)
    mad = 1.4826 * np.median(np.abs(v - med))
    if mad <= 0:
        mad = max(np.std(v), 1.0)
    return (at - med) / mad


# ---------------------------------------------------------------------------
# the solver
# ---------------------------------------------------------------------------

class Solver:
    """Holds one fiber's data and every intermediate result (for the GUI)."""

    def __init__(self, fp: np.ndarray, hc: np.ndarray, settings: Settings,
                 lines: LineList, label: str = ""):
        self.fp = np.asarray(fp, float)
        self.hc = np.asarray(hc, float)
        self.settings = settings
        self.all_lines = lines
        self.label = label
        self.norders, self.npix = self.fp.shape
        self.orders: List[OrderState] = []
        self.s = 0
        self.links: Dict[int, dict] = {}
        self.cavity_profile: Optional[dict] = None
        self.D0: float = np.nan              # cavity from the probes (nm)
        self.D1: float = np.nan              # cavity from the narrow pass (nm)
        self.ref_label: str = ""             # fiber whose cavity started this one
        self.ref_cav = None                  # that fiber's cavity (fit, scale)
        self.cont_noise: float = np.nan      # continuity: FP order scatter between orders
        self.cont_ran: bool = False          # the continuity check could run
        self.sign_vote: float = 1.0          # fraction of orders agreeing on the sign
        self.sign_check: Optional[dict] = None
        self.cav_fit: Optional[np.ndarray] = None   # D(lambda), polyval in x=(lam-l0)/ls
        self.cav_scale: Tuple[float, float] = (1.0, 1.0)
        self.cav_points: Optional[dict] = None
        self.offset_applied: int = 0
        self.cav_degree: int = 0
        self.cav_degree_scan: dict = {}
        self.summary: dict = {}
        self.timing: dict = {}
        self.stage: str = ""                 # what the solver is doing (for the window)

    # -- small helpers ------------------------------------------------------

    def _lines(self, wmin=None, wmax=None) -> LineList:
        return self.all_lines.select(self.settings.ions, wmin, wmax)

    def cavity(self, lam) -> np.ndarray:
        l0, ls = self.cav_scale
        return np.polyval(self.cav_fit, (np.asarray(lam, float) - l0) / ls)

    def _tau(self, od: OrderState) -> float:
        return 0.5 * od.fwhm_k * self.settings.tol_scale

    # -- step 0: features -----------------------------------------------------

    def extract(self) -> None:
        t0 = time.time()
        st = self.settings
        self.orders = []
        for o in range(self.norders):
            comb = find_fp_peaks(self.fp[o])
            hc = find_hc_lines(self.hc[o], nmax=st.n_hc_fit)
            od = OrderState(o=o, comb=comb, hc=hc,
                            lam_prior=st.lam_prior(o, self.norders))
            if comb.ok and hc.n:
                # HC lines beyond the comb would get an extrapolated kappa
                # (water bands kill the FP over part of an order): kept aside,
                # used once the comb is extended from the neighbours (step 7)
                per = float(np.median(np.diff(comb.x) / np.diff(comb.k)))
                inside = (hc.x >= comb.x.min() - per) & (hc.x <= comb.x.max() + per)
                if not inside.all():
                    od.hc_all = hc
                    hc = od.hc = replace(hc, x=hc.x[inside], amp=hc.amp[inside],
                                         fwhm=hc.fwhm[inside], snr=hc.snr[inside])
                od.kappa = comb.kappa(hc.x)
                fk = hc.fwhm * comb.dkdx(hc.x)
                od.fwhm_k = float(np.nanmedian(fk[fk > 0])) if np.any(fk > 0) else np.nan
                ns = min(st.n_hc_search, hc.n)
                od.kref = float(np.median(od.kappa[:ns]))
            if o in st.excluded:
                od.status = "excluded"
            elif not od.usable:
                od.status = "failed"
                od.note = comb.note if not comb.ok else "too few HC lines"
            self.orders.append(od)
        ok = [od for od in self.orders if od.usable]
        log(f"[{self.label}] features: {len(ok)}/{self.norders} orders with an FP comb "
            f"and HC lines", "info")
        if ok:
            log(f"[{self.label}] median per order: "
                f"{np.median([od.comb.n for od in ok]):.0f} FP peaks, "
                f"{np.median([od.hc.n for od in ok]):.0f} HC lines, HC FWHM "
                f"{np.nanmedian([od.fwhm_k for od in ok]):.3f} FP periods", "value")
        self.timing["extract"] = time.time() - t0

    # -- step 1: sign ---------------------------------------------------------

    def find_sign(self) -> int:
        if self.settings.sign in (1, -1):
            self.s = int(self.settings.sign)
            log(f"[{self.label}] sign set by the user: s = {self.s:+d}", "info")
            return self.s
        votes = []
        for od in self.orders:
            if not od.comb.ok:
                continue
            xs = np.linspace(od.comb.x.min(), od.comb.x.max(), 50)
            per = 1 / od.comb.dkdx(xs)
            votes.append(np.sign(np.polyfit(xs, per, 1)[0]))
        votes = np.array(votes)
        up = int(np.sum(votes > 0))
        # period growing with x: wavelength grows with x, m decreases: s = -1
        self.s = -1 if up >= len(votes) / 2 else 1
        self.sign_vote = max(up, len(votes) - up) / max(1, len(votes))
        log(f"[{self.label}] FP period grows with pixel in {up}/{len(votes)} orders: "
            f"wavelength {'increases' if self.s < 0 else 'decreases'} along x (s = {self.s:+d})",
            "info")
        return self.s

    # -- step 2: links --------------------------------------------------------

    def find_links(self) -> None:
        """Integer kappa offset between adjacent orders from shared HC lines."""
        t0 = time.time()
        self.links = {}
        for o in range(self.norders - 1):
            a, b = self.orders[o], self.orders[o + 1]
            if not (a.usable and b.usable):
                continue
            ka, kb = a.kappa, b.kappa
            tol = 0.25 * np.nanmedian([a.fwhm_k, b.fwhm_k])
            d = ka[:, None] - kb[None, :]
            n_all = np.round(d)
            ok = np.abs(d - n_all) < tol
            if not ok.any():
                continue
            vals = n_all[ok].astype(int)
            lo = int(vals.min())
            counts = np.bincount(vals - lo)
            best = int(np.argmax(counts))
            n, c = best + lo, int(counts[best])
            others = np.delete(counts, best)
            second = int(others.max()) if len(others) else 0
            # random coincidences per integer: pairs * 2 tol / (range of d)
            span = max(1.0, d.max() - d.min())
            expect = ok.size * 2 * tol / span
            sig = (c - expect) / np.sqrt(max(expect, 1.0))
            self.links[o] = dict(n=n, count=c, second=second, expect=expect, sig=sig,
                                 accepted=bool(c >= 4 and c >= 1.5 * second + 1 and sig > 5))
        acc = [o for o, L in self.links.items() if L["accepted"]]
        log(f"[{self.label}] order overlaps: {len(acc)}/{self.norders - 1} adjacent pairs "
            f"linked by shared HC lines", "info" if acc else "warn")
        self.timing["links"] = time.time() - t0

    # -- step 3: probes -------------------------------------------------------

    def _m_range(self, od: OrderState) -> Tuple[float, float]:
        st = self.settings
        lam_lo = od.lam_prior * (1 - st.wave_tol)
        lam_hi = od.lam_prior * (1 + st.wave_tol)
        if st.cavity_override is not None:
            D = st.cavity_override
            return D * (1 - st.narrow_window) / lam_hi, D * (1 + st.narrow_window) / lam_lo
        rng = []
        if st.cavity_mm is not None:
            rng.append((st.cavity_mm[0] * 1e6 / lam_hi, st.cavity_mm[1] * 1e6 / lam_lo))
        if st.resolution:
            rng.append((0.5 * st.resolution * od.fwhm_k, 1.5 * st.resolution * od.fwhm_k))
        if not rng:
            # nothing known: any high-resolution spectrograph (m = R * FWHM_kappa)
            rng.append((3e4 * od.fwhm_k, 2.5e5 * od.fwhm_k))
        lo = max(r[0] for r in rng)
        hi = min(r[1] for r in rng)
        if hi <= lo:  # the two priors disagree: take their union
            lo = min(r[0] for r in rng)
            hi = max(r[1] for r in rng)
        S = np.ptp(od.kappa) if len(od.kappa) else 0
        return max(lo, 2 * S + 10), hi

    def _grid(self, od: OrderState, m_lo: float, m_hi: float, ns: int) -> np.ndarray:
        kk = od.kappa[:ns]
        S = max(np.ptp(kk), 1.0)
        step = 2 * self._tau(od) / S / self.settings.oversamp
        return np.exp(np.arange(np.log(m_lo), np.log(m_hi) + step, step))

    def _probe_args(self, od: OrderState, g0: float, gstep: float, ng: int):
        st = self.settings
        ns = min(st.n_hc_search, od.hc.n)
        kc = od.kappa[:ns] - od.kref
        lam_lo = od.lam_prior * (1 - st.wave_tol)
        lam_hi = od.lam_prior * (1 + st.wave_tol)
        m_lo, m_hi = self._m_range(od)
        Ms = self._grid(od, m_lo, m_hi, ns)
        lnL = self._lines(lam_lo * 0.9, lam_hi * 1.1).lnwave
        return (kc, self.s, Ms, np.log(Ms * lam_lo), np.log(Ms * lam_hi), self._tau(od),
                lnL, g0, gstep, ng)

    def _probe_result(self, od: OrderState, Ms, best, bestD, sig, val) -> dict:
        i = int(np.argmax(sig))
        visited = np.isfinite(val)
        z = np.full(len(val), np.nan)
        if visited.sum() > 10:
            v = val[visited]
            med = np.median(v)
            mad = 1.4826 * np.median(np.abs(v - med)) or 1.0
            z[visited] = (v - med) / mad
        res = dict(Ms=Ms, score=best, sig=sig, lnD=bestD, M=float(Ms[i]),
                   D=float(np.exp(bestD[i])), best=float(best[i]), z=zscore(sig, sig[i]),
                   profile=val, zprofile=z, ntrial=len(Ms))
        od.probe = res
        return res

    def choose_probes(self) -> List[int]:
        st = self.settings
        good = [od for od in self.orders if od.usable and od.status != "excluded"]
        if not good:
            return []
        n = min(st.n_probes, len(good))
        groups = np.array_split(np.array([od.o for od in good]), n)
        picks = []
        for g in groups:
            if len(g) == 0:
                continue
            cand = [self.orders[o] for o in g]
            picks.append(max(cand, key=lambda od: min(od.hc.n, st.n_hc_search) * np.ptp(od.kappa[:st.n_hc_search])).o)
        return picks

    def find_cavity(self, probes: Optional[List[int]] = None, check_sign: bool = False) -> float:
        """Probe orders, sum their ln D profiles, keep the peak."""
        t0 = time.time()
        st = self.settings
        if st.cavity_override is not None:
            self.D0 = float(st.cavity_override)
            log(f"[{self.label}] cavity set by the user: D = {self.D0 / 1e6:.5f} mm", "info")
            return self.D0
        if probes is None:
            probes = self.choose_probes()
        if not probes:
            raise RuntimeError("no order usable for the cavity search")
        # global ln D grid: bins of 2e-4
        rngs = []
        for o in probes:
            od = self.orders[o]
            m_lo, m_hi = self._m_range(od)
            rngs.append((np.log(m_lo * od.lam_prior * (1 - st.wave_tol)),
                         np.log(m_hi * od.lam_prior * (1 + st.wave_tol))))
        g0 = min(r[0] for r in rngs) - 1e-3
        g1 = max(r[1] for r in rngs) + 1e-3
        gstep = 2e-4
        ng = int((g1 - g0) / gstep) + 1
        total = np.zeros(ng)
        per = {}
        jobs = {o: self._probe_args(self.orders[o], g0, gstep, ng) for o in probes}
        # one more probe with the other sign, run alongside: the FP period
        # gives the sign for echelles, this catches a format where it lies
        flip_key = None
        if check_sign:
            o_chk = max(probes, key=lambda o: self.orders[o].hc.n)
            args = list(jobs[o_chk])
            args[1] = -self.s
            flip_key = ("flip", o_chk)
            jobs[flip_key] = tuple(args)
        keys = list(jobs)
        results = {}
        nwork = int(min(len(keys), max(1, (os.cpu_count() or 2) - 1)))
        t1 = time.time()
        if nwork > 1:
            try:
                ctx = multiprocessing.get_context("spawn")
                with ProcessPoolExecutor(max_workers=nwork, mp_context=ctx) as pool:
                    futs = {pool.submit(_probe_job, jobs[k]): k for k in keys}
                    for fut in as_completed(futs):
                        results[futs[fut]] = fut.result()
            except Exception as exc:
                log(f"[{self.label}] parallel probes failed ({exc}); running them in turn", "warn")
                results = {}
        for k in keys:
            if k not in results:
                results[k] = _probe_job(jobs[k])
        self.sign_check = None
        if flip_key is not None:
            o_chk = flip_key[1]
            sig_same = np.max(results[o_chk][2])
            sig_flip = np.max(results[flip_key][2])
            self.sign_check = dict(order=o_chk, same=float(sig_same), flip=float(sig_flip))
        for i, o in enumerate(probes):
            od = self.orders[o]
            best, bestD, sig, val = results[o]
            res = self._probe_result(od, jobs[o][2], best, bestD, sig, val)
            zp = np.nan_to_num(res["zprofile"], nan=0.0)
            # a wide bin: the cavity of one order is uncertain by the few
            # units of M its shape cannot fix
            zp = np.maximum.reduce([np.roll(zp, k) for k in range(-3, 4)])
            total += zp
            per[o] = zp
            log(f"[{self.label}] probe order {o}: {res['ntrial']} trial M, best {res['best']:.0f} "
                f"coincidences (z = {res['z']:.1f}) at D = {res['D'] / 1e6:.4f} mm", "value")
        log(f"[{self.label}] {len(probes)} probes in {time.time() - t1:.1f} s "
            f"({nwork} process{'es' if nwork > 1 else ''})", "info")
        lnD = g0 + (np.arange(ng) + 0.5) * gstep
        ipk = int(np.argmax(total))
        self.D0 = float(np.exp(lnD[ipk]))
        # second peak, away from the first
        away = np.abs(lnD - lnD[ipk]) > 3e-3
        second = float(np.max(total[away])) if away.any() else np.nan
        noise = 1.4826 * np.median(np.abs(total - np.median(total))) or 1.0
        self.cavity_profile = dict(lnD=lnD, total=total, per=per, probes=list(probes),
                                   peak=self.D0, second=second, noise=noise)
        log(f"[{self.label}] cavity from {len(probes)} probes: D = {self.D0 / 1e6:.4f} mm "
            f"(summed z {total[ipk]:.0f}, next peak {second:.0f}, noise {noise:.1f})", "value")
        if np.isfinite(second) and total[ipk] < 1.5 * second:
            log(f"[{self.label}] the cavity peak is not clearly above the next one; "
                f"check the cavity search plot", "warn")
        self.timing["cavity"] = time.time() - t0
        return self.D0

    # -- step 4: narrow search on every order --------------------------------

    def narrow_order(self, od: OrderState, D: float, w: Optional[float] = None) -> Optional[dict]:
        st = self.settings
        if not od.usable:
            return None
        ns = min(st.n_hc_search, od.hc.n)
        kc = od.kappa[:ns] - od.kref
        w = st.narrow_window if w is None else w
        lam_lo = od.lam_prior * (1 - st.wave_tol)
        lam_hi = od.lam_prior * (1 + st.wave_tol)
        m_lo = D * (1 - w) / lam_hi
        m_hi = D * (1 + w) / lam_lo
        Ms = self._grid(od, m_lo, m_hi, ns)
        lnL = self._lines(lam_lo * 0.95, lam_hi * 1.05).lnwave
        lo = np.full(len(Ms), np.log(D * (1 - w)))
        hi = np.full(len(Ms), np.log(D * (1 + w)))
        best, bestD, sig = vote(kc, self.s, Ms, lo, hi, self._tau(od), lnL)
        i = int(np.argmax(best))
        z = zscore(best, best[i])
        res = dict(Ms=Ms, score=best, lnD=bestD, M=float(Ms[i]), D=float(np.exp(bestD[i])),
                   best=float(best[i]), z=z)
        od.narrow = res
        od.lam_ref = res["D"] / res["M"]
        return res

    def narrow_all(self) -> None:
        """Two passes: every order near the probes' cavity, then the cavity
        is the median of the well pinned orders and the window shrinks. One
        order's shape only weakly fixes M, so within a wide window it may
        slide along its M-D ridge; a tight window keeps every order (and the
        seed) on the cavity all orders agree on."""
        t0 = time.time()
        st = self.settings
        live = [od for od in self.orders if od.status not in ("excluded", "failed") and od.usable]
        for od in live:
            self.narrow_order(od, self.D0, st.narrow_window)
        good = [od for od in live if od.narrow["z"] >= st.min_z]
        if len(good) >= 3:
            Ds = np.array([od.narrow["D"] for od in good])
            D1 = float(np.median(Ds))
            spread = 1.4826 * np.median(np.abs(Ds / D1 - 1))
            log(f"[{self.label}] narrow pass 1: {len(good)} orders pinned, cavity "
                f"{D1 / 1e6:.5f} mm (order to order spread {spread:.1e})", "value")
            self.D1 = D1
            for od in live:
                self.narrow_order(od, D1, st.narrow_window2)
        else:
            self.D1 = self.D0
        n_ok = sum(od.narrow is not None and od.narrow["z"] >= st.min_z for od in live)
        log(f"[{self.label}] narrow search: {n_ok} orders pinned on their own "
            f"(z >= {st.min_z:.0f})", "value")
        self.timing["narrow"] = time.time() - t0

    # -- matching and per-order refinement -------------------------------------

    def match(self, od: OrderState, M: int, Dfun, nlines: Optional[int] = None,
              tol_scale: float = 1.0):
        """HC lines of an order matched to the catalog for integer ``M``.

        ``Dfun(lam)`` gives the cavity. Returns indices of matched lines,
        catalog wavelengths and the relative residual (ln lambda)."""
        n = od.hc.n if nlines is None else min(nlines, od.hc.n)
        m = M + self.s * od.kappa[:n]
        lam = np.full(n, np.nan)
        good = m > 0
        lam[good] = Dfun(np.full(good.sum(), od.lam_ref if np.isfinite(od.lam_ref) else od.lam_prior)) / m[good]
        for _ in range(3):
            lam[good] = Dfun(lam[good]) / m[good]
        L = self._lines(np.nanmin(lam) * 0.999, np.nanmax(lam) * 1.001)
        if len(L) == 0:
            return np.zeros(0, int), np.zeros(0), np.zeros(0)
        j = np.clip(np.searchsorted(L.wave, lam), 1, len(L) - 1)
        left, right = L.wave[j - 1], L.wave[j]
        near = np.where(np.abs(left - lam) < np.abs(right - lam), left, right)
        dln = np.log(lam / near)
        tol = tol_scale * self._tau(od) / np.where(good, m, np.nan)
        ok = np.isfinite(dln) & (np.abs(dln) < tol)
        idx = np.where(ok)[0]
        return idx, near[idx], dln[idx]

    def score_m(self, od: OrderState, M: int, Dfun, nlines=None) -> int:
        idx, _, _ = self.match(od, M, Dfun, nlines)
        return len(idx)

    def refine_D(self, od: OrderState, M: int, D: float) -> Tuple[float, int]:
        """Best constant D for an order with M fixed (robust mean of matches)."""
        n = min(self.settings.n_hc_search * 2, od.hc.n)
        idx = np.zeros(0, int)
        for tol in (3.0, 2.0, 1.0, 1.0):
            idx, cat, dln = self.match(od, M, lambda lam: np.full_like(lam, D), n, tol)
            if len(idx) < 3:
                return D, len(idx)
            m = M + self.s * od.kappa[idx]
            D = float(np.median(m * cat))
        return D, len(idx)

    def integer_M(self, od: OrderState, M_grid: float, D: float) -> Tuple[int, float]:
        """Integer M (FP order of the comb's first peak) from a search's M at
        kref, with D rescaled so that the wavelengths stay where they were."""
        M = int(round(M_grid - self.s * od.kref))
        return M, D * (M + self.s * od.kref) / M_grid

    # -- step 5: integer assignment ----------------------------------------------

    @staticmethod
    def _dmodel(pts: List[Tuple[float, float]], deg_max: int = 2):
        """D(lambda) through the solved orders, as a function."""
        x = np.array([p[0] for p in pts])
        y = np.array([p[1] for p in pts])
        if len(x) == 1:
            return lambda lam: np.full_like(np.asarray(lam, float), y[0])
        deg = int(min(deg_max, len(x) - 1))
        l0 = float(np.mean(x))
        ls = float(max(np.ptp(x), 1.0))
        if len(x) >= 5:
            fit, _ = robust_polyfit((x - l0) / ls, y, deg, nsig=5)
        else:
            fit = np.polyfit((x - l0) / ls, y, deg)
        return lambda lam: np.polyval(fit, (np.asarray(lam, float) - l0) / ls)

    def pin_order(self, od: OrderState, Dfun, half_rungs: float = 0.6,
                  wave_tol: Optional[float] = None, around: Optional[int] = None,
                  span: int = 40) -> Optional[dict]:
        """Integer M over the whole prior wavelength range, cavity known.

        For each integer M the cavity may only move by ``half_rungs`` FP
        orders from ``Dfun``: one integer step moves the order by a whole FP
        period, so the background of the search stays low and its peak is the
        order's integer directly."""
        st = self.settings
        if not od.usable:
            return None
        W = st.wave_tol if wave_tol is None else wave_tol
        ns = min(2 * st.n_hc_search, od.hc.n)
        kc = od.kappa[:ns] - od.kref
        lam_lo, lam_hi = od.lam_prior * (1 - W), od.lam_prior * (1 + W)
        Dc = float(Dfun(od.lam_prior))
        i0 = int(np.floor(Dc / lam_hi - self.s * od.kref))
        i1 = int(np.ceil(Dc / lam_lo - self.s * od.kref))
        if around is not None:
            i0, i1 = around - span, around + span
        Mint = np.arange(i0, i1 + 1)
        Mref = (Mint + self.s * od.kref).astype(float)
        lam_t = Dc / Mref
        for _ in range(2):
            lam_t = Dfun(lam_t) / Mref
        lnDt = np.log(Dfun(lam_t))
        lo = lnDt - half_rungs / Mref
        hi = lnDt + half_rungs / Mref
        lnL = self._lines(lam_lo * 0.97, lam_hi * 1.03).lnwave
        best, bestD, _ = vote(kc, self.s, Mref, lo, hi, self._tau(od), lnL)
        i = int(np.argmax(best))
        far = np.abs(Mint - Mint[i]) > 1
        second = float(best[far].max()) if far.any() else 0.0
        res = dict(Ms=Mint, score=best, lnD=bestD, M=int(Mint[i]), D=float(np.exp(bestD[i])),
                   best=float(best[i]), second=second, z=zscore(best, best[i]))
        od.pin = res
        return res

    def choose_M(self, od: OrderState, Dfun, solved: List[OrderState]) -> Tuple[Optional[int], float, str, str]:
        """See _choose_M; near the trend first, over the whole range if that fails."""
        Mt = self._trend_M(od, solved)
        if Mt is not None:
            res = self._choose_M(od, Dfun, solved, around=Mt)
            if res[0] is not None:
                return res
        return self._choose_M(od, Dfun, solved)

    def _choose_M(self, od: OrderState, Dfun, solved: List[OrderState],
                  around: Optional[int] = None) -> Tuple[Optional[int], float, str, str]:
        """The integer of an order, cavity known (``Dfun``).

        Every candidate (the best of the full-range pin, the integer
        predicted by the trend of the solved orders +-2, links, the
        order's own narrow search) is scored by the pin: lines matched with
        the cavity tied to the curve within half an FP order. A wrong integer
        moves the whole order by one FP period, so the right one is a spike
        over its neighbours. Returns (M, D, source, note)."""
        st = self.settings
        pin = self.pin_order(od, Dfun, around=around)
        if pin is None:
            return None, np.nan, "", "no pin"
        score = dict(zip(pin["Ms"].tolist(), pin["score"].tolist()))
        lnD = dict(zip(pin["Ms"].tolist(), pin["lnD"].tolist()))
        cands = {}
        if od.o in st.forced_m:
            M = int(st.forced_m[od.o])
            D, n = self.refine_D(od, M, float(np.exp(lnD.get(M, np.log(Dfun(od.lam_prior))))))
            return M, D, "manual", ""
        if self._pin_ok(pin):
            cands["pin"] = pin["M"]
        Mt = self._trend_M(od, solved)
        if Mt is not None:
            cands["trend"] = Mt
        if od.narrow is not None and od.narrow["z"] >= st.min_z:
            lam_ref = od.narrow["D"] / od.narrow["M"]
            cands["cavity"] = int(round(float(Dfun(lam_ref)) / lam_ref - self.s * od.kref))
        sol_o = {q.o: q for q in solved}
        for nb in (od.o - 1, od.o + 1):
            if nb in sol_o and sol_o[nb].M is not None:
                L = self.links.get(min(od.o, nb))
                if L and L["accepted"]:
                    n = L["n"] if nb < od.o else -L["n"]
                    cands["link"] = sol_o[nb].M + self.s * n
        if not cands:
            return None, np.nan, "", "no candidate"

        def spike(M):
            """score at M over the best of its +-2 neighbours"""
            nbrs = [score.get(M + k, 0.0) for k in (-2, -1, 1, 2)]
            return score.get(M, 0.0), max(nbrs)

        best_M, best_src, best_val = None, "", -1
        for src, M in cands.items():
            sc, nb = spike(M)
            if sc > best_val:
                best_M, best_src, best_val = M, src, sc
        # around a trend or link prediction, the spike may sit one or two away
        for src in ("trend", "link", "cavity"):
            if src in cands:
                for k in (-2, -1, 1, 2):
                    M = cands[src] + k
                    sc, _ = spike(M)
                    if sc > best_val:
                        best_M, best_src, best_val = M, f"{src}{k:+d}", sc
        sc, nb = spike(best_M)
        ok_pin = best_M == pin["M"] and self._pin_ok(pin)
        z_M = zscore(pin["score"], sc)
        ok_spike = sc >= 5 and (sc >= 2.0 * nb or (z_M >= st.min_z and sc >= nb + 4))
        if not (ok_pin or ok_spike):
            return None, np.nan, "", (f"no clear integer: best {best_M} ({sc:.0f} lines, "
                                      f"neighbours {nb:.0f}, pin z {pin['z']:.1f})")
        srcs = [k for k, v in cands.items() if v == best_M] or [best_src]
        note = ""
        strong = {k: v for k, v in cands.items() if k in ("pin", "link", "cavity")}
        if len(set(strong.values()) | {best_M}) > 1:
            note = "candidates: " + ", ".join(f"{k} {v} ({score.get(v, 0):.0f})" for k, v in cands.items())
        D, n = self.refine_D(od, best_M, float(np.exp(lnD[best_M])))
        return int(best_M), D, "+".join(srcs), note

    def _pin_ok(self, pin: Optional[dict]) -> bool:
        return (pin is not None and pin["z"] >= self.settings.min_z and pin["best"] >= 5
                and pin["best"] >= 1.3 * pin["second"])

    def _evaluate(self, od: OrderState, M: int, Dfun) -> Tuple[int, float, float]:
        """Lines matched with M, cavity free; and how far (in FP orders) that
        cavity is from the model. A wrong M needs a cavity one lambda away."""
        lam_c = od.lam_ref if np.isfinite(od.lam_ref) else od.lam_prior
        Dm = float(Dfun(lam_c))
        D, n = self.refine_D(od, M, Dm)
        lam_ref = D / (M + self.s * od.kref)
        rung = (D - float(Dfun(lam_ref))) / lam_ref
        return n, rung, D

    def m_centre(self, od: OrderState) -> float:
        """FP order at the centre pixel of an order (needs od.M)."""
        return od.M + self.s * float(od.comb.kappa(0.5 * (self.npix - 1)))

    def _trend_M(self, od: OrderState, solved: List[OrderState]) -> Optional[int]:
        """Integer M predicted from the FP order at the centre of the nearest
        solved orders (smooth across orders: about D / lambda_centre)."""
        if len(solved) < 3 or not od.comb.ok:
            return None
        # a pixel inside this order's own comb: its kappa is not extrapolated
        x_ref = float(np.median(od.comb.x))
        cover = [q for q in solved if q.comb.ok and q.comb.x.min() < x_ref < q.comb.x.max()]
        if len(cover) < 3:
            cover = solved
        near = sorted(cover, key=lambda q: abs(q.o - od.o))[:8]
        oo = np.array([q.o for q in near], float)
        mx = np.array([q.M + self.s * float(q.comb.kappa(x_ref)) for q in near])
        deg = 2 if len(near) >= 5 else 1
        pred = np.polyval(np.polyfit(oo, mx, deg), od.o)
        return int(round(pred - self.s * float(od.comb.kappa(x_ref))))

    def assign(self) -> None:
        """Integer M per order, outward from the best order."""
        t0 = time.time()
        st = self.settings
        cand = [od for od in self.orders if od.narrow is not None and od.status not in ("excluded", "failed")]
        if not cand:
            raise RuntimeError("no order could be pinned")
        for od in self.orders:
            if od.status not in ("excluded",) and od.usable:
                od.M, od.status, od.source, od.note = None, "pending", "", ""
            elif od.status == "filled":
                od.M, od.status = None, "failed"
        # the seed: well pinned, with lines spread along the order (its shape
        # is then the strongest lever on M)
        spread = {od.o: float(np.std(od.kappa[:st.n_hc_search])) for od in cand}
        ref = np.median(list(spread.values())) or 1.0
        strong = [od for od in cand if od.narrow["z"] >= st.min_z] or cand
        seed = max(strong, key=lambda od: od.narrow["z"] * min(1.5, spread[od.o] / ref))
        if seed.narrow["z"] < st.min_z:
            log(f"[{self.label}] best order {seed.o} has z = {seed.narrow['z']:.1f} only; "
                f"the solution may be wrong", "warn")
        Mseed, Dstart = self.integer_M(seed, seed.narrow["M"], seed.narrow["D"])
        if seed.o in st.forced_m:
            Mseed = int(st.forced_m[seed.o])
            Dstart = seed.lam_ref * (Mseed + self.s * seed.kref)
        Dseed, nm = self.refine_D(seed, Mseed, Dstart)
        seed.M, seed.source, seed.status = Mseed, "seed", "solved"
        seed.lam_ref = Dseed / (Mseed + self.s * seed.kref)
        pts = {seed.o: (seed.lam_ref, Dseed)}
        log(f"[{self.label}] seed order {seed.o}: M = {Mseed}, {nm} lines matched, "
            f"D = {Dseed / 1e6:.6f} mm", "value")
        sequence = []
        for step in range(1, self.norders):
            for o in (seed.o + step, seed.o - step):
                if 0 <= o < self.norders:
                    sequence.append(o)
        for o in sequence:
            od = self.orders[o]
            if od.status != "pending":
                continue
            Dfun = self._dmodel(list(pts.values()))
            M, D_o, src, note = self.choose_M(od, Dfun, [self.orders[k] for k in pts])
            od.note = note
            if M is None:
                od.status = "failed"
                continue
            od.M, od.source, od.status = M, src, "solved"
            od.lam_ref = D_o / (M + self.s * od.kref)
            od.rung = float((D_o - float(Dfun(od.lam_ref))) / od.lam_ref)
            pts[o] = (od.lam_ref, D_o)
        nsol = sum(od.status == "solved" for od in self.orders)
        log(f"[{self.label}] integers assigned for {nsol} orders", "info")
        bad = [od.o for od in self.orders if od.note.startswith("candidates")]
        if bad:
            log(f"[{self.label}] candidates disagreed in orders {bad} (kept the clearest spike)", "warn")
        self.timing["assign"] = time.time() - t0

    # -- step 6: global fit ---------------------------------------------------------

    def _collect(self, solved: List[OrderState], tol: float):
        lam_all, D_all, o_all = [], [], []
        for od in solved:
            # the order's own offset from the curve first (wide tolerance): at
            # the ends of the range, where the polynomial is least held, an
            # offset of a fraction of a line width would leave most of the
            # order's lines out of the fit that could correct it
            idx, cat, dln = self.match(od, od.M, self.cavity, None, 3.0)
            shift = float(np.median(dln)) if len(idx) >= 5 else 0.0
            Dfun = (lambda lam, f=np.exp(-shift): self.cavity(lam) * f)
            idx, cat, dln = self.match(od, od.M, Dfun, None, tol)
            m = od.M + self.s * od.kappa[idx]
            lam_all.append(cat)
            D_all.append(m * cat)
            o_all.append(np.full(len(idx), od.o))
        return np.concatenate(lam_all), np.concatenate(D_all), np.concatenate(o_all)

    def _fit_cavity(self, lam, D, orders):
        """Polynomial D(lambda); degree from the settings or the lowest within
        5 % of the best scatter."""
        st = self.settings
        l0, ls = self.cav_scale
        x = (lam - l0) / ls
        if self.ref_cav is not None:
            # one etalon feeds every fiber: the reference fiber's curve times a
            # low-order correction of this fiber's own (drift between the
            # exposures, and the reference's own noise), so that where this
            # fiber has few lines (ends of the range) the curve stays the
            # reference's instead of wandering
            ref_fit = self.ref_cav[0]
            c, keep = robust_polyfit(x, D / np.polyval(ref_fit, x) - 1, st.ref_deg, nsig=4)
            c = np.array(c, float)
            c[-1] += 1.0
            fit = np.polymul(ref_fit, c)
            return fit, keep, len(fit) - 1
        nord = len(np.unique(orders))
        dmax = int(max(0, min(12, nord // 3, nord - 1)))
        if st.cavity_deg > 0:
            deg = int(min(st.cavity_deg, dmax))
            fit, keep = robust_polyfit(x, D, deg, nsig=4)
            return fit, keep, deg
        trials = {}
        for deg in range(min(1, dmax), dmax + 1):
            fit, keep = robust_polyfit(x, D, deg, nsig=4)
            res = D - np.polyval(fit, x)
            trials[deg] = (1.4826 * np.median(np.abs(res[keep])), fit, keep)
        best = min(t[0] for t in trials.values())
        deg = min(d for d, t in trials.items() if t[0] <= 1.05 * best)
        self.cav_degree_scan = {d: float(t[0]) for d, t in trials.items()}
        return trials[deg][1], trials[deg][2], deg

    def fit(self, niter: int = 3) -> None:
        t0 = time.time()
        self.stage = "cavity fit"
        st = self.settings
        solved = [od for od in self.orders if od.status == "solved"]
        if len(solved) == 0:
            raise RuntimeError("no order solved")
        pts = np.array([(od.lam_ref, od.lam_ref * (od.M + self.s * od.kref)) for od in solved])
        lam_min = min(od.lam_prior for od in self.orders) * (1 - st.wave_tol)
        lam_max = max(od.lam_prior for od in self.orders) * (1 + st.wave_tol)
        if self.ref_cav is not None:
            # same etalon as the reference fiber: start from its curve
            self.cav_fit, self.cav_scale = self.ref_cav[0].copy(), self.ref_cav[1]
            l0, ls = self.cav_scale
        else:
            l0 = 0.5 * (pts[:, 0].min() + pts[:, 0].max())
            ls = max(0.5 * (pts[:, 0].max() - pts[:, 0].min()), 1.0)
            self.cav_scale = (float(l0), float(ls))
            deg0 = int(min(2, max(0, len(solved) - 1)))
            self.cav_fit = np.polyfit((pts[:, 0] - l0) / ls, pts[:, 1], deg0)
        deg = len(self.cav_fit) - 1
        for it in range(niter + 1):
            if it > 0 and len(solved) >= 4:
                self._verify(solved, rescue=(it == niter))
                solved = [od for od in self.orders if od.status == "solved"]
            tol = 2.0 if it == 0 else 1.0
            lam_all, D_all, o_all = self._collect(solved, tol)
            fit, keep, deg = self._fit_cavity(lam_all, D_all, o_all)
            self.cav_fit = fit
            for od in solved:
                sel = keep & (o_all == od.o)
                if sel.sum() >= 3:
                    m_ref = od.M + self.s * od.kref
                    resid = np.median(D_all[sel] - self.cavity(lam_all[sel]))
                    od.lam_ref = float((self.cavity(od.lam_ref) + resid) / m_ref)
                    od.rung = float(resid / od.lam_ref)
        # continuity with the neighbouring orders: wrong integers corrected,
        # orders without HC confirmation filled, partial combs extended (their
        # HC lines beyond the comb join in); then the cavity once more
        self.stage = "continuity"
        self.continuity()
        # orders filled by continuity have a sure integer: their HC lines,
        # however few, hold the cavity where the others do not reach
        solved = [od for od in self.orders if od.status in ("solved", "filled")]
        lam_all, D_all, o_all = self._collect(solved, 1.0)
        self.cav_fit, keep, deg = self._fit_cavity(lam_all, D_all, o_all)
        # global integer offset: the flattest D(lambda) (wavelengths unchanged);
        # a fiber started from another's cavity keeps that fiber's convention
        slope = np.polyfit(lam_all - l0, D_all, 1)[0]
        delta = 0 if self.ref_label else -int(round(slope))
        if delta != 0:
            for od in self.orders:
                if od.M is not None:
                    od.M += delta
            for od in self.orders:
                # stored searches follow the new numbering, wavelengths kept:
                # M -> M + delta and D -> D (M + delta) / M
                if od.pin is not None:
                    p = od.pin
                    mref = p["Ms"] + self.s * od.kref
                    mbest = p["M"] + self.s * od.kref
                    od.pin = dict(p, Ms=p["Ms"] + delta, M=p["M"] + delta,
                                  lnD=p["lnD"] + np.log((mref + delta) / mref),
                                  D=p["D"] * (mbest + delta) / mbest)
                if od.narrow is not None:
                    n = od.narrow
                    od.narrow = dict(n, Ms=n["Ms"] + delta, M=n["M"] + delta,
                                     lnD=n["lnD"] + np.log((n["Ms"] + delta) / n["Ms"]),
                                     D=n["D"] * (n["M"] + delta) / n["M"])
            for k in list(self.settings.forced_m):
                self.settings.forced_m[k] += delta
            D_all = D_all + delta * lam_all
            self.cav_fit, keep, deg = self._fit_cavity(lam_all, D_all, o_all)
            self.offset_applied += delta
        self.cav_points = dict(lam=lam_all, D=D_all, order=o_all, keep=keep)
        self.cav_degree = deg
        dres = D_all - self.cavity(lam_all)
        log(f"[{self.label}] cavity D(lambda): degree {deg}, {keep.sum()} HC lines, "
            f"D = {self.cavity(l0) / 1e6:.6f} mm at {l0:.0f} nm, scatter "
            f"{velocity(1 + 1.4826 * np.median(np.abs(dres[keep])) / np.median(D_all)):.0f} m/s",
            "value")
        self.fill_unsolved()
        self.stage = "wavelengths"
        self.solve_orders()
        self.grating_check()
        self.stage = "done"
        self.timing["fit"] = time.time() - t0

    def fill_unsolved(self) -> None:
        """Fallback for when the continuity step could not run (too few
        solved orders, or an instrument whose orders do not follow each
        other): orders with an FP comb but no HC confirmation get the integer
        the trend of the solved orders predicts at one pixel (``filled``).
        Once continuity has run, an order it could not reach stays failed."""
        if not self.settings.fill or self.cont_ran:
            return
        solved = [od for od in self.orders if od.status == "solved"]
        filled = []
        for od in self.orders:
            if od.status == "failed" and od.comb.ok and not od.cont_bad:
                M = self._trend_M(od, solved)
                if M is None:
                    continue
                od.M, od.status, od.source = M, "filled", "trend"
                od.lam_ref = float(self.cavity(od.lam_prior)) / (M + self.s * od.kref) \
                    if np.isfinite(od.kref) else od.lam_prior
                filled.append(od.o)
        if filled:
            log(f"[{self.label}] orders {filled} filled from the trend of the integers "
                f"(no HC confirmation)", "warn")

    def _verify(self, solved: List[OrderState], rescue: bool = False) -> None:
        """Every order chosen again with the global cavity; with ``rescue``,
        failed orders too."""
        st = self.settings
        moved, rescued = [], []
        for od in self.orders:
            if od.status == "excluded" or not od.usable or od.o in st.forced_m:
                continue
            if od.status != "solved" and not rescue:
                continue
            others = [q for q in solved if q.o != od.o]
            M, D, src, note = self.choose_M(od, self.cavity, others)
            if M is None:
                continue
            if od.status == "solved":
                if M != od.M:
                    od.M, od.source, od.note = M, src + "+verify", note
                    od.lam_ref = D / (M + self.s * od.kref)
                    moved.append(od.o)
            else:
                od.M, od.source, od.status, od.note = M, src + "+rescue", "solved", note
                od.lam_ref = D / (M + self.s * od.kref)
                rescued.append(od.o)
        if moved:
            log(f"[{self.label}] orders {moved} moved to the integer that fits the cavity curve", "warn")
        if rescued:
            log(f"[{self.label}] orders {rescued} solved with the global cavity", "info")

    def solve_orders(self) -> None:
        """FP peak wavelengths from the cavity, then lambda(x) per order."""
        st = self.settings
        x_all = np.arange(self.npix)
        rms_all = []
        for od in self.orders:
            od.wave = None
            od.hc_x = od.hc_cat = od.hc_res = od.hc_amp = np.zeros(0)
            od.rms = np.nan
            if od.status not in ("solved", "filled"):
                continue
            m = od.M + self.s * od.comb.k
            xfit = od.comb.x
            if od.extended is not None:
                # beyond the comb: kappa(x) extended from the neighbours
                lo, hi, a, b = od.extended
                xg = np.arange(np.ceil(a), b + 1, 8.0)
                xg = xg[(xg < lo) | (xg > hi)]
                xfit = np.concatenate([xfit, xg])
                m = np.concatenate([m, od.M + self.s * od.comb.kappa(xg)])
            lam0 = od.lam_ref if np.isfinite(od.lam_ref) else od.lam_prior
            lam = self.cavity(np.full(len(m), lam0)) / m
            for _ in range(4):
                lam = self.cavity(lam) / m
            od.fp_wave = lam[:od.comb.n]
            dom = (0, self.npix - 1)
            xc = 2 * (xfit - dom[0]) / (dom[1] - dom[0]) - 1
            deg = int(min(st.wave_deg, max(1, len(xc) // 4)))
            keep = np.ones(len(xc), bool)
            for _ in range(3):
                cheb = np.polynomial.chebyshev.chebfit(xc[keep], lam[keep], deg)
                res = lam - np.polynomial.chebyshev.chebval(xc, cheb)
                sig = 1.4826 * np.median(np.abs(res[keep]))
                if sig == 0:
                    break
                keep = np.abs(res) < 5 * sig
            od.cheb = cheb
            od.wave = np.polynomial.chebyshev.chebval(2 * x_all / (self.npix - 1) - 1, cheb)
            # HC residuals against this solution
            n = min(st.n_hc_fit, od.hc.n)
            lam_hc = np.interp(od.hc.x[:n], x_all, od.wave)
            L = self._lines(np.nanmin(od.wave) * 0.999, np.nanmax(od.wave) * 1.001)
            if len(L) == 0:
                continue
            j = np.clip(np.searchsorted(L.wave, lam_hc), 1, len(L) - 1)
            near = np.where(np.abs(L.wave[j - 1] - lam_hc) < np.abs(L.wave[j] - lam_hc),
                            L.wave[j - 1], L.wave[j])
            v = velocity(lam_hc / near)
            mlocal = od.M + self.s * od.kappa[:n]
            tol_v = velocity(1 + self._tau(od) / np.median(mlocal))
            ok = np.abs(v) < tol_v
            od.hc_x, od.hc_cat, od.hc_res, od.hc_amp = od.hc.x[:n][ok], near[ok], v[ok], od.hc.amp[:n][ok]
            if ok.sum() >= 3:
                od.rms = float(1.4826 * np.median(np.abs(v[ok] - np.median(v[ok]))))
                if od.status == "solved":
                    rms_all.append(v[ok])
        if rms_all:
            v = np.concatenate(rms_all)
            nsol = sum(od.status == "solved" for od in self.orders)
            log(f"[{self.label}] solution: {nsol}/{self.norders} orders, {len(v)} HC lines, "
                f"residual {1.4826 * np.median(np.abs(v - np.median(v))):.0f} m/s (robust rms), "
                f"median {np.median(v):+.0f} m/s", "value")
            self.summary = dict(n_orders=nsol, n_lines=int(len(v)),
                                rms=float(1.4826 * np.median(np.abs(v - np.median(v)))),
                                median=float(np.median(v)),
                                D_ref=float(self.cavity(self.cav_scale[0])),
                                lam_ref=float(self.cav_scale[0]))

    # -- step 7: continuity across orders (grating equation) -------------------------------
    #
    # By the grating equation, lambda(x, o) * p_o is smooth across orders at a
    # fixed pixel x (p the echelle order number), and so is the FP order
    # m(x, o) = D / lambda = M_o + s kappa_o(x). On the four test instruments
    # an order's m(x) is predicted from its neighbours to about 0.001 FP
    # order, its wavelengths to about 10 m/s: far tighter than one integer
    # (an FP order, ~20 km/s) and than one order's own HC lines.

    def _xgrid(self) -> np.ndarray:
        # every 16 pixels or so: short combs (a few hundred pixels in water
        # bands) still get enough points
        return np.linspace(0.0, self.npix - 1.0, int(self.npix // 16) + 1)

    def _m_map(self, xs: np.ndarray) -> np.ndarray:
        """m(x) = M + s kappa(x) of every order with an integer, on the grid
        ``xs``, where the order's own comb reaches (NaN elsewhere)."""
        mm = np.full((self.norders, len(xs)), np.nan)
        for od in self.orders:
            if od.M is None or not od.comb.ok or od.status not in ("solved", "filled"):
                continue
            sel = (xs >= od.comb.x.min()) & (xs <= od.comb.x.max())
            mm[od.o, sel] = od.M + self.s * od.comb.kappa(xs[sel])
        return mm

    @staticmethod
    def _predict(Y: np.ndarray, pool: List[int], t: int, W: int = 6, deg: int = 3) -> np.ndarray:
        """Row ``t`` of ``Y`` (orders x grid) from the rows of ``pool`` within
        ``W`` orders: at each column a polynomial across orders, evaluated at
        ``t``. NaN where fewer than 4 orders reach, or where ``t`` would be
        extrapolated by more than 2 orders."""
        nx = Y.shape[1]
        out = np.full(nx, np.nan)
        nb = np.array([q for q in pool if q != t and abs(q - t) <= W], int)
        if len(nb) < 4:
            return out
        Yn = Y[nb]
        okm = np.isfinite(Yn)
        groups: Dict[bytes, List[int]] = {}
        for i in range(nx):
            groups.setdefault(okm[:, i].tobytes(), []).append(i)
        for cols in groups.values():
            ok = okm[:, cols[0]]
            q = nb[ok]
            if len(q) < 4:
                continue
            both = q.min() < t < q.max()
            if not both and np.min(np.abs(q - t)) > 2:
                continue
            d = min(deg if both else 2, len(q) - 2)
            c = np.polyfit(q - t, Yn[np.ix_(ok, cols)], d)
            out[cols] = c[-1]
        return out

    def _lam_at(self, od: OrderState, kap: float) -> float:
        m = od.M + self.s * kap
        lam = float(self.cavity(od.lam_prior)) / m
        for _ in range(4):
            lam = float(self.cavity(lam)) / m
        return lam

    def continuity(self) -> bool:
        """Every order's FP order m(x) against what its neighbours predict.

        The solved orders that agree with each other (within 0.25 FP order,
        worst dropped first) form the reference. An order off by a whole
        number has a wrong integer and is corrected; an order with an FP
        comb but no HC confirmation gets its integer this way (``filled``);
        a comb that does not follow the neighbours at all is flagged. Combs
        that cover only part of their order are then extended over the rest
        of it. Returns whether an integer changed."""
        st = self.settings
        for od in self.orders:
            od.cont, od.cont_bad = np.nan, False
        self.cont_noise = np.nan
        self.cont_ran = False
        xs = self._xgrid()
        mm = self._m_map(xs)
        clean = sorted(od.o for od in self.orders
                       if od.status == "solved" and np.isfinite(mm[od.o]).any())
        if len(clean) < 6:
            return False
        score: Dict[int, float] = {}
        while True:
            score, signed = {}, {}
            for t in clean:
                r = self._predict(mm, clean, t) - mm[t]
                r = r[np.isfinite(r)]
                if len(r) >= 3:
                    score[t] = float(np.median(np.abs(r)))
                    signed[t] = float(np.median(r))
            if not score:
                return False
            worst = max(score, key=score.get)
            if score[worst] < 0.25 or len(clean) <= 6:
                break
            clean.remove(worst)
        noise = float(np.median(list(score.values())))
        self.cont_noise = noise
        if noise > 0.05:
            log(f"[{self.label}] the FP orders of neighbouring orders do not follow a smooth "
                f"curve (scatter {noise:.3f} FP order): no continuity check", "warn")
            return False
        self.cont_ran = True
        for t, v in signed.items():
            self.orders[t].cont = v
        log(f"[{self.label}] continuity: an order's FP order is predicted by its neighbours "
            f"to {noise:.4f} (median; a wrong integer is off by 1)", "value")
        changed = False
        moved, filled, bad = [], [], []
        for od in self.orders:
            if od.o in clean or od.status == "excluded" or not od.comb.ok:
                continue
            pred = self._predict(mm, clean, od.o, W=8)
            sel = np.isfinite(pred) & (xs >= od.comb.x.min()) & (xs <= od.comb.x.max())
            if sel.sum() < 3:
                continue
            Mx = pred[sel] - self.s * od.comb.kappa(xs[sel])   # integer implied at each x
            Mc = float(np.median(Mx))
            Mn = int(round(Mc))
            spread = float(np.percentile(np.abs(Mx - Mc), 90))
            if abs(Mc - Mn) > 0.15 or spread > 0.15:
                od.cont_bad = True
                od.note = (f"FP comb does not follow the neighbours (off by {Mc - Mn:+.2f}, "
                           f"spread {spread:.2f} FP order)")
                bad.append(od.o)
                continue
            od.cont = Mc - Mn
            if od.o in st.forced_m:
                if Mn != od.M:
                    od.note = f"the neighbours' FP orders give M = {Mn}"
                continue
            if od.status == "solved" and od.M is not None:
                if Mn == od.M:
                    continue
                n_old = self.score_m(od, od.M, self.cavity)
                n_new = self.score_m(od, Mn, self.cavity)
                od.note = (f"moved from M = {od.M} by continuity with the neighbours "
                           f"({n_old} -> {n_new} HC lines)")
                od.M = Mn
                od.source = (od.source + "+continuity").lstrip("+")
                if n_new < 5:
                    od.status = "filled"
                moved.append(od.o)
            elif od.status == "failed" and st.fill:
                od.M, od.status, od.source = Mn, "filled", "continuity"
                od.note = "no HC confirmation: integer from the neighbours' FP orders"
                filled.append(od.o)
            else:
                continue
            changed = True
            od.lam_ref = self._lam_at(od, od.kref) if np.isfinite(od.kref) else od.lam_prior
        if moved:
            log(f"[{self.label}] orders {moved}: integer corrected by continuity with the "
                f"neighbouring orders", "warn")
        if filled:
            log(f"[{self.label}] orders {filled}: integer from the neighbours' FP orders "
                f"(no HC confirmation)", "info")
        if bad:
            log(f"[{self.label}] orders {bad}: FP comb does not follow the neighbours", "warn")
        self._extend(mm, clean)
        return changed

    def _extend(self, mm: np.ndarray, clean: List[int]) -> None:
        """Orders whose comb covers part of the order (water bands, faint
        ends): kappa(x) beyond the comb from the neighbours' FP orders, so
        that the whole order gets wavelengths and its HC lines there a
        kappa."""
        xs = self._xgrid()
        done = []
        for od in self.orders:
            if od.M is None or od.status not in ("solved", "filled") or not od.comb.ok:
                continue
            lo, hi = float(od.comb.x.min()), float(od.comb.x.max())
            per = float(np.median(np.diff(od.comb.x) / np.diff(od.comb.k)))
            out = (xs < lo - 2 * per) | (xs > hi + 2 * per)
            if not out.any():
                continue
            pred = self._predict(mm, clean, od.o, W=8)
            ins = np.isfinite(pred) & (xs >= lo) & (xs <= hi)
            use = out & np.isfinite(pred)
            if ins.sum() < 3 or not use.any():
                continue
            off = float(np.median(od.M + self.s * od.comb.kappa(xs[ins]) - pred[ins]))
            if abs(off) > 0.15:
                continue
            x_all = np.concatenate([od.comb.x, xs[use]])
            k_all = np.concatenate([od.comb.k.astype(float), self.s * (pred[use] + off - od.M)])
            x0, xsc = od.comb.kscale
            kfit = np.polyfit((x_all - x0) / xsc, k_all, 5)
            r = od.comb.k - np.polyval(kfit, (od.comb.x - x0) / xsc)
            if 1.4826 * np.median(np.abs(r)) > 0.02 or np.max(np.abs(r)) > 0.15:
                continue
            od.comb = replace(od.comb, kfit=kfit)
            od.extended = (lo, hi, float(x_all.min()), float(x_all.max()))
            if od.hc_all is not None and od.hc_all.n > od.hc.n:
                od.hc = od.hc_all
                od.kappa = od.comb.kappa(od.hc.x)
            done.append(od.o)
        if done:
            log(f"[{self.label}] orders {done}: FP comb extended from the neighbours "
                f"where it is too faint", "info")

    def grating_check(self) -> None:
        """Each order's wavelengths against those its neighbours predict
        (``nb_v``, m/s): lambda(x, o) * p_o is smooth across orders, p being
        the echelle order number, taken as the one that makes it smoothest.
        Independent of the order's own HC lines."""
        for od in self.orders:
            od.p, od.nb_v = 0, np.nan
        good = [od for od in self.orders if od.status == "solved" and od.wave is not None]
        if len(good) < 6:
            return
        npix = self.npix
        o = np.array([od.o for od in good], float)
        lc = np.array([od.wave[npix // 2] for od in good])
        d = -1 if np.polyfit(o, lc, 1)[0] > 0 else 1
        p0min = self.norders if d < 0 else 1
        best = None
        for p0 in range(p0min, p0min + 2000):
            g = lc * (p0 + d * o)
            r = float(np.std(g / np.polyval(np.polyfit(o, g, 3), o) - 1))
            if best is None or r < best[0]:
                best = (r, p0)
        p = best[1] + d * np.arange(self.norders)
        xs = np.arange(16, npix - 16, 32)
        G = np.full((self.norders, len(xs)), np.nan)
        for od in self.orders:
            if od.wave is not None and od.status in ("solved", "filled"):
                G[od.o] = od.wave[xs] * p[od.o]

        def offset(t, pool):
            pr = self._predict(G, pool, t)
            if not np.isfinite(pr).all():
                return np.nan
            return float(np.median(velocity(pr / G[t])))

        clean = [od.o for od in good]
        while len(clean) > 6:
            v = {t: offset(t, clean) for t in clean}
            v = {t: x for t, x in v.items() if np.isfinite(x)}
            if not v:
                break
            w = max(v, key=lambda k: abs(v[k]))
            if abs(v[w]) < 1000:
                break
            clean.remove(w)
        for od in self.orders:
            od.p = int(p[od.o])
            if od.status in ("solved", "filled") and od.wave is not None:
                od.nb_v = offset(od.o, clean)
        vals = np.array([od.nb_v for od in good if np.isfinite(od.nb_v)])
        if not len(vals):
            return
        med = float(np.median(np.abs(vals)))
        self.summary.update(grating_offset=med, p_first=int(p[0]), p_last=int(p[-1]),
                            cont_noise=getattr(self, "cont_noise", np.nan))
        log(f"[{self.label}] grating equation: echelle orders {p[0]} to {p[-1]}; an order's "
            f"wavelengths against its neighbours' prediction: median {med:.0f} m/s", "value")
        far = [od.o for od in self.orders if np.isfinite(od.nb_v) and abs(od.nb_v) > 300]
        if far:
            log(f"[{self.label}] orders {far}: more than 300 m/s from what their neighbours "
                f"predict", "warn")

    # -- the whole thing -----------------------------------------------------------------

    def run(self, until: str = "fit") -> None:
        t0 = time.time()
        self.stage = "features"
        self.extract()
        self.stage = "sign"
        self.find_sign()
        self.stage = "overlaps"
        self.find_links()
        if until == "links":
            return
        self.stage = "cavity search"
        both = False
        if self.settings.sign not in (1, -1):
            if self.sign_vote < 0.9:
                log(f"[{self.label}] the FP period does not give the sign clearly "
                    f"({100 * self.sign_vote:.0f}% of orders agree): probing both", "warn")
                both = True
            else:
                self.find_cavity(check_sign=True)
                chk = self.sign_check
                if chk is not None and chk["flip"] > chk["same"] + 1.0:
                    log(f"[{self.label}] order {chk['order']} fits better with the other sign "
                        f"({chk['flip']:.1f} vs {chk['same']:.1f}): probing both", "warn")
                    both = True
        if both:
            best = None
            for s in (-1, 1):
                self.s = s
                self.find_cavity()
                cp = self.cavity_profile
                score = float(np.max(cp["total"])) / max(cp["noise"], 1e-3)
                log(f"[{self.label}] sign {s:+d}: cavity peak {score:.1f} x noise", "value")
                if best is None or score > best[0]:
                    best = (score, s, self.D0, cp, {o: self.orders[o].probe for o in cp["probes"]})
            _, self.s, self.D0, self.cavity_profile, probes = best
            for o, pr in probes.items():
                self.orders[o].probe = pr
            log(f"[{self.label}] sign kept: s = {self.s:+d}", "info")
        elif self.settings.sign in (1, -1):
            self.find_cavity()
        if until == "cavity":
            return
        self.stage = "narrow search"
        self.narrow_all()
        self.stage = "integers"
        self.assign()
        self.fit()
        self.stage = "done"
        log(f"[{self.label}] done in {time.time() - t0:.1f} s", "info")

    def run_with_reference(self, ref: "Solver") -> None:
        """Another fiber of the same instrument: same etalon, so its cavity
        D(lambda) is taken as a start and only the integers are searched
        (pinned order by order, outward from the centre), then the cavity is
        fitted again on this fiber's own HC lines."""
        t0 = time.time()
        self.stage = "features"
        self.extract()
        if self.settings.sign not in (1, -1):
            self.s = ref.s
            log(f"[{self.label}] sign from {ref.label}: s = {self.s:+d}", "info")
        else:
            self.find_sign()
        self.find_links()
        self.cav_fit = np.array(ref.cav_fit, float)
        self.cav_scale = tuple(ref.cav_scale)
        self.ref_cav = (self.cav_fit.copy(), self.cav_scale)
        self.D0 = self.D1 = float(ref.cavity(ref.cav_scale[0]))
        self.ref_label = ref.label
        self.stage = "integers"
        self.assign_from_cavity()
        self.fit()
        self.stage = "done"
        log(f"[{self.label}] done in {time.time() - t0:.1f} s", "info")

    def assign_from_cavity(self) -> None:
        """Integers of every order with the reference fiber's cavity, pinned
        order by order outward from the centre."""
        t0 = time.time()
        self.cav_fit, self.cav_scale = self.ref_cav[0].copy(), self.ref_cav[1]
        for od in self.orders:
            if od.status == "filled":
                od.M, od.status = None, "failed"
        live = [od for od in self.orders if od.status != "excluded" and od.usable]
        centre = self.norders // 2
        live.sort(key=lambda od: abs(od.o - centre))
        solved: List[OrderState] = []
        for od in live:
            od.M, od.status, od.source, od.note = None, "pending", "", ""
            M, D, src, note = self.choose_M(od, self.cavity, solved)
            od.note = note
            if M is None:
                od.status = "failed"
                continue
            od.M, od.source, od.status = M, src + "+ref", "solved"
            od.lam_ref = D / (M + self.s * od.kref)
            solved.append(od)
        log(f"[{self.label}] integers from the cavity of fiber {self.ref_label}: "
            f"{len(solved)} orders", "info")
        self.timing["assign"] = time.time() - t0

    def rerun_from_cavity(self, D: Optional[float] = None) -> None:
        """After the user picks another cavity peak or changes an order."""
        if D is not None:
            self.D0 = float(D)
        self.stage = "narrow search"
        self.narrow_all()
        self.stage = "integers"
        self.assign()
        self.fit()

    def rerun_assign(self) -> None:
        """After the user changes an order (force, free, exclude, include)."""
        self.stage = "integers"
        if self.ref_label:
            # started from another fiber's cavity: there was no narrow search
            self.assign_from_cavity()
        else:
            self.assign()
        self.fit()
