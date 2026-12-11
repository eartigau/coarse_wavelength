"""One folder, its fibers and their solutions: what the CLI and the GUI drive."""
from __future__ import annotations

import os
import threading
import time
import traceback
from typing import Dict, List, Optional

import numpy as np
import yaml

from . import catalog, data, products
from .log import log
from .solver import Settings, Solver, velocity

PROFILES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "instruments.yaml")


def load_profiles() -> Dict[str, dict]:
    with open(PROFILES) as handle:
        return yaml.safe_load(handle)


def detect_profile(instrument: str, profiles: Dict[str, dict]) -> str:
    for name, p in profiles.items():
        if instrument and instrument in (p.get("match") or []):
            return name
    return "custom"


def settings_from(profile: dict, extra: Optional[dict] = None) -> Settings:
    p = dict(profile)
    p.update({k: v for k, v in (extra or {}).items() if v is not None})
    cav = p.get("cavity_mm")
    st = Settings(
        wave_first=float(p["wave_first"]), wave_last=float(p["wave_last"]),
        wave_tol=float(p.get("wave_tol", 0.05)),
        resolution=float(p["resolution"]) if p.get("resolution") else None,
        cavity_mm=tuple(float(c) for c in cav) if cav else None,
        ions=tuple(p.get("ions") or ("UI", "UII")),
    )
    for key in ("n_hc_search", "n_hc_fit", "n_probes", "cavity_deg", "wave_deg", "sign",
                "min_z", "tol_scale", "fill"):
        if key in p and p[key] is not None:
            setattr(st, key, type(getattr(st, key))(p[key]))
    return st


def _clean(x):
    """JSON-safe: numpy to lists, NaN/inf to None."""
    if isinstance(x, dict):
        return {str(k): _clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_clean(v) for v in x]
    if isinstance(x, np.ndarray):
        return _clean(x.tolist())
    if isinstance(x, (np.floating, float)):
        return float(x) if np.isfinite(x) else None
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, np.bool_):
        return bool(x)
    return x


class Session:
    def __init__(self):
        self.profiles = load_profiles()
        self.lines = catalog.load()
        self.folder = ""
        self.files: List[data.CalFile] = []
        self.pairs: Dict[str, dict] = {}
        self.instrument = ""
        self.profile_name = "custom"
        self.profile: dict = dict(self.profiles["custom"])
        self.solvers: Dict[str, Solver] = {}
        self.meta: Dict[str, dict] = {}
        self.ref = ""
        self.lock = threading.Lock()
        self.busy = False
        self.task = ""
        self.running = None       # the solver at work (its .stage), for the window
        self.plan: List[str] = []  # fibers of the current run, in order
        self.done_fibers: List[str] = []
        self.error = ""
        self.version = 0          # bumped whenever results change
        self.last_save: List[str] = []

    # -- folder ---------------------------------------------------------------------

    def scan(self, folder: str) -> dict:
        folder = os.path.abspath(os.path.expanduser(folder))
        if not os.path.isdir(folder):
            raise FileNotFoundError(f"no such folder: {folder}")
        self.folder = folder
        self.files = data.scan(folder)
        self.pairs = data.pairs(self.files)
        self.instrument = data.instrument_of(self.files)
        self.profile_name = detect_profile(self.instrument, self.profiles)
        self.profile = dict(self.profiles[self.profile_name])
        self.solvers, self.meta = {}, {}
        log(f"{folder}: {len(self.files)} calibration files, instrument "
            f"{self.instrument or '?'} (profile {self.profile_name}), fibers "
            f"{', '.join(self.pairs) or 'none paired'}", "info")
        self.version += 1
        return self.state()

    def state(self) -> dict:
        return _clean(dict(
            folder=self.folder, instrument=self.instrument, profile_name=self.profile_name,
            profile=self.profile, profiles=self.profiles,
            files=[f.to_dict() for f in self.files], pairs=self.pairs,
            fibers=sorted(self.solvers), ref=self.ref, busy=self.busy, task=self.task,
            error=self.error, version=self.version, last_save=self.last_save,
            summary={f: self.fiber_summary(f) for f in self.solvers},
        ))

    # -- running ------------------------------------------------------------------------

    def _guard(self, task: str):
        with self.lock:
            if self.busy:
                raise RuntimeError(f"busy: {self.task}")
            self.busy, self.task, self.error = True, task, ""

    def _done(self):
        with self.lock:
            self.busy, self.task = False, ""
            self.running = None
            self.version += 1

    def run(self, fibers: List[str], ref: str, profile: dict, pairs: Optional[Dict] = None,
            independent: bool = False, background: bool = True) -> None:
        """Solve ``ref`` blind, then the other fibers (with ``ref``'s cavity
        unless ``independent``)."""
        self._guard("solving")
        if pairs:
            self.pairs.update(pairs)
        self.profile = dict(profile)
        fibers = [f for f in fibers if f in self.pairs]
        if ref not in fibers:
            ref = fibers[0] if fibers else ""

        def job():
            try:
                self.last_save = []
                if not fibers:
                    raise RuntimeError("no fiber with both an HC and an FP")
                self.ref = ref
                order = [ref] + [f for f in fibers if f != ref]
                self.solvers = {}
                self.plan, self.done_fibers = list(order), []
                for fib in order:
                    pr = self.pairs[fib]
                    self.task = f"solving fiber {fib}"
                    t0 = time.time()
                    fp, hc = data.read(pr["fp"]), data.read(pr["hc"])
                    st = settings_from(self.profile)
                    sol = Solver(fp, hc, st, self.lines, label=fib)
                    self.running = sol
                    self.meta[fib] = dict(hc=pr["hc"], fp=pr["fp"])
                    if fib == ref or independent:
                        sol.run()
                    else:
                        sol.run_with_reference(self.solvers[ref])
                    self.solvers[fib] = sol
                    self.done_fibers.append(fib)
                    self.version += 1
                    log(f"fiber {fib} solved in {time.time() - t0:.1f} s", "info")
                self.compare_fibers()
            except Exception as exc:
                self.error = str(exc)
                log(f"run stopped: {exc}", "error")
                log(traceback.format_exc().splitlines()[-1], "error")
            finally:
                self._done()

        if background:
            threading.Thread(target=job, daemon=True).start()
        else:
            job()

    def compare_fibers(self) -> None:
        """Cavities of the fibers should agree (one etalon)."""
        if len(self.solvers) < 2 or self.ref not in self.solvers:
            return
        ref = self.solvers[self.ref]
        lam = np.linspace(ref.cav_scale[0] - 0.8 * ref.cav_scale[1],
                          ref.cav_scale[0] + 0.8 * ref.cav_scale[1], 50)
        for fib, sol in self.solvers.items():
            if fib == self.ref or sol.cav_fit is None:
                continue
            dv = velocity(sol.cavity(lam) / ref.cavity(lam))
            log(f"cavity of fiber {fib} vs {self.ref}: {np.median(dv):+.0f} m/s "
                f"(range {np.ptp(dv):.0f} m/s over {lam[0]:.0f}-{lam[-1]:.0f} nm)", "value")

    def action(self, fiber: str, kind: str, order: Optional[int] = None,
               M: Optional[int] = None, D: Optional[float] = None,
               background: bool = True) -> None:
        """What the GUI asks: exclude/include an order, force or free its
        integer, re-solve from another cavity."""
        sol = self.solvers.get(fiber)
        if sol is None:
            raise KeyError(f"no solution for fiber {fiber}")
        self._guard(f"{kind} on fiber {fiber}")

        def job():
            try:
                self.running, self.plan, self.done_fibers = sol, [fiber], []
                st = sol.settings
                if kind == "exclude":
                    st.excluded = tuple(sorted(set(st.excluded) | {int(order)}))
                    sol.orders[order].status, sol.orders[order].M = "excluded", None
                    sol.rerun_assign()
                elif kind == "include":
                    st.excluded = tuple(o for o in st.excluded if o != int(order))
                    od = sol.orders[order]
                    od.status = "pending" if od.usable else "failed"
                    if od.usable and od.narrow is None:
                        sol.narrow_order(od, sol.D1 if np.isfinite(sol.D1) else sol.D0,
                                         st.narrow_window2)
                    sol.rerun_assign()
                elif kind == "force":
                    st.forced_m[int(order)] = int(M)
                    od = sol.orders[order]
                    if od.status in ("failed", "filled") and od.usable:
                        od.status = "pending"
                    sol.rerun_assign()
                elif kind == "free":
                    st.forced_m.pop(int(order), None)
                    sol.rerun_assign()
                elif kind == "cavity":
                    st.cavity_override = float(D)
                    sol.D0 = float(D)
                    sol.rerun_from_cavity(float(D))
                elif kind == "cavity_auto":
                    st.cavity_override = None
                    sol.find_cavity()
                    sol.rerun_from_cavity()
                else:
                    raise ValueError(f"unknown action {kind}")
                self.compare_fibers()
            except Exception as exc:
                self.error = str(exc)
                log(f"{kind} failed: {exc}", "error")
            finally:
                self._done()

        if background:
            threading.Thread(target=job, daemon=True).start()
        else:
            job()

    def save(self, out_dir: str = "") -> List[str]:
        if not self.solvers:
            raise RuntimeError("nothing solved yet")
        out_dir = out_dir or os.path.join(self.folder, "coarsewave_output")
        self.last_save = products.save(self.solvers, self.meta, out_dir, self.ref,
                                       self.profile_name if self.profile_name != "custom"
                                       else (self.instrument or "custom"))
        self.version += 1
        return self.last_save

    # -- what the GUI plots ------------------------------------------------------------

    def fiber_summary(self, fiber: str) -> dict:
        sol = self.solvers.get(fiber)
        if sol is None:
            return {}
        sm = dict(sol.summary)
        sm.update(n_total=sol.norders, ref=sol.ref_label, sign=sol.s,
                  D0_mm=sol.D0 / 1e6 if np.isfinite(sol.D0) else None,
                  D_mm=float(sol.cavity(sol.cav_scale[0]) / 1e6) if sol.cav_fit is not None else None,
                  lam_ref=sol.cav_scale[0], degree=sol.cav_degree,
                  n_filled=sum(od.status == "filled" for od in sol.orders),
                  n_links=sum(L["accepted"] for L in sol.links.values()),
                  timing={k: round(v, 2) for k, v in sol.timing.items()})
        return sm

    def result(self, fiber: str) -> dict:
        sol = self.solvers.get(fiber)
        if sol is None:
            return {}
        orders = []
        for od in sol.orders:
            centre = 0.5 * (sol.npix - 1)
            inside = od.comb.ok and od.comb.n and od.comb.x.min() <= centre <= od.comb.x.max()
            if od.extended is not None:
                inside = od.extended[2] <= centre <= od.extended[3]
            # only where the comb reaches the centre (else kappa is extrapolated)
            mc = sol.m_centre(od) if od.M is not None and inside else None
            orders.append(dict(
                o=od.o, status=od.status, M=od.M, source=od.source, note=od.note,
                nfp=od.comb.n, nhc=od.hc.n, nmatch=int(len(od.hc_res)), rms=od.rms,
                z=None if od.narrow is None else od.narrow["z"],
                zpin=None if od.pin is None else od.pin["z"],
                lam_min=None if od.wave is None else float(np.nanmin(od.wave)),
                lam_max=None if od.wave is None else float(np.nanmax(od.wave)),
                lam_prior=od.lam_prior, m_centre=mc, rung=od.rung,
                period=None if not od.comb.ok else float(np.median(np.diff(od.comb.x) / np.diff(od.comb.k))),
                forced=od.o in sol.settings.forced_m,
                p=od.p or None, nb=od.nb_v, cont=od.cont, extended=od.extended is not None,
            ))
        cp = None
        if sol.cavity_profile is not None:
            c = sol.cavity_profile
            D = np.exp(c["lnD"]) / 1e6
            keep = np.isfinite(c["total"])
            # thin the curves: every bin where any probe has signal, else every 4th
            sig = np.zeros(len(D), bool)
            for zp in c["per"].values():
                sig |= zp > 2
            sel = sig | (np.arange(len(D)) % 4 == 0)
            cp = dict(D=D[sel], total=c["total"][sel],
                      per={str(o): zp[sel] for o, zp in c["per"].items()},
                      peak=c["peak"] / 1e6, second=c["second"], noise=c["noise"],
                      probes=c["probes"])
        pts = None
        if sol.cav_points is not None:
            p = sol.cav_points
            Dfit = sol.cavity(p["lam"])
            pts = dict(lam=p["lam"], D=p["D"] / 1e6, res=velocity(p["D"] / Dfit),
                       order=p["order"], keep=p["keep"])
        curve = None
        if sol.cav_fit is not None:
            l0, ls = sol.cav_scale
            lam = np.linspace(l0 - ls, l0 + ls, 300)
            curve = dict(lam=lam, D=sol.cavity(lam) / 1e6)
        links = [dict(o=o, n=L["n"], count=L["count"], sig=L["sig"], accepted=L["accepted"])
                 for o, L in sorted(sol.links.items())]
        hc_all = dict(lam=[], res=[], order=[])
        for od in sol.orders:
            if len(od.hc_res):
                hc_all["lam"].append(od.hc_cat)
                hc_all["res"].append(od.hc_res)
                hc_all["order"].append(np.full(len(od.hc_res), od.o))
        hc_all = {k: (np.concatenate(v) if v else np.zeros(0)) for k, v in hc_all.items()}
        return _clean(dict(fiber=fiber, summary=self.fiber_summary(fiber), orders=orders,
                           cavity_search=cp, cavity_points=pts, cavity_curve=curve,
                           links=links, hc=hc_all, npix=sol.npix,
                           forced=sol.settings.forced_m, excluded=list(sol.settings.excluded),
                           cavity_override=sol.settings.cavity_override))

    def order_detail(self, fiber: str, o: int, show_fp: bool = False) -> dict:
        sol = self.solvers.get(fiber)
        if sol is None:
            return {}
        od = sol.orders[o]
        x = np.arange(sol.npix)
        hc = sol.hc[o]
        out = dict(fiber=fiber, o=o, status=od.status, M=od.M, source=od.source, note=od.note,
                   x=x, hc=hc, wave=od.wave, rms=od.rms)
        if show_fp:
            out["fp"] = sol.fp[o]
        if od.comb.ok:
            out["fp_x"] = od.comb.x
            out["fp_wave"] = od.fp_wave if od.wave is not None else None
        # detected HC lines; which are matched
        matched = set(np.round(od.hc_x, 3).tolist())
        out["lines"] = dict(x=od.hc.x, amp=od.hc.amp,
                            matched=[round(v, 3) in matched for v in od.hc.x])
        out["res"] = dict(x=od.hc_x, res=od.hc_res, cat=od.hc_cat)
        if od.wave is not None:
            L = sol._lines(np.nanmin(od.wave), np.nanmax(od.wave))
            out["catalog"] = dict(wave=L.wave, flux=L.flux,
                                  matched=np.isin(np.round(L.wave, 4), np.round(od.hc_cat, 4)))
        for key in ("pin", "narrow"):
            r = getattr(od, key)
            if r is not None:
                out[key] = dict(M=r["Ms"] if key == "pin" else r["Ms"] - sol.s * od.kref,
                                score=r["score"], best=r["M"] if key == "pin" else None)
        return _clean(out)
