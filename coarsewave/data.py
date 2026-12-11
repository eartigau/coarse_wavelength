"""The extracted calibrations of a folder: what each file is, and pairs.

APERO e2ds/e2dsff files are recognised by their header: ``DPRTYPE``
(``FP_FP``, ``HCONE_HCONE``...), ``FIBER``, ``INSTRUME`` and the mid-exposure
time ``MJDMID``. For each fiber the HC is paired with the FP closest in time.
"""
from __future__ import annotations

import glob
import os
from dataclasses import dataclass, asdict
from typing import Dict, List, Optional

import numpy as np
from astropy.io import fits

FP_TYPES = ("FP_FP",)
HC_TYPES = ("HCONE_HCONE", "HC_HC", "HCTWO_HCTWO", "UN1_UN1")


@dataclass
class CalFile:
    path: str
    name: str
    kind: str          # "FP", "HC" or "?"
    fiber: str
    instrument: str
    mjd: float
    dprtype: str
    shape: tuple
    ext: int

    def to_dict(self) -> dict:
        d = asdict(self)
        d["shape"] = list(self.shape)
        return d


def _kind(dpr: str) -> str:
    dpr = dpr.strip().upper()
    if dpr in FP_TYPES:
        return "FP"
    if dpr in HC_TYPES or dpr.startswith("HC") or "UN1" in dpr:
        return "HC"
    return "?"


def _image_ext(hdul) -> int:
    for i, hdu in enumerate(hdul):
        if hdu.is_image and hdu.data is not None and getattr(hdu.data, "ndim", 0) == 2:
            return i
    return -1


def describe(path: str) -> Optional[CalFile]:
    try:
        with fits.open(path, memmap=False) as hdul:
            h0 = hdul[0].header
            ext = _image_ext(hdul)
            if ext < 0:
                return None
            shape = tuple(hdul[ext].data.shape)
            h = hdul[ext].header
    except Exception:
        return None

    def get(key, default=""):
        return h0.get(key, h.get(key, default))

    dpr = str(get("DPRTYPE", "")).strip()
    fiber = str(get("FIBER", "")).strip()
    if not fiber:
        # APERO names end in _<fiber>.fits
        stem = os.path.basename(path).rsplit(".", 1)[0]
        fiber = stem.rsplit("_", 1)[-1] if "_" in stem else "?"
    mjd = get("MJDMID", None)
    if mjd in (None, ""):
        mjd = get("MJD-OBS", np.nan)
    try:
        mjd = float(mjd)
    except (TypeError, ValueError):
        mjd = np.nan
    return CalFile(path=os.path.abspath(path), name=os.path.basename(path), kind=_kind(dpr),
                   fiber=fiber, instrument=str(get("INSTRUME", "")).strip(), mjd=mjd,
                   dprtype=dpr, shape=shape, ext=ext)


def scan(folder: str) -> List[CalFile]:
    """All 2D calibration images of a folder (not recursive)."""
    files = sorted(glob.glob(os.path.join(os.path.expanduser(folder), "*.fits")))
    out = []
    for f in files:
        d = describe(f)
        if d is not None and d.kind in ("FP", "HC"):
            out.append(d)
    return out


def pairs(files: List[CalFile]) -> Dict[str, dict]:
    """For each fiber, the HC and the FP closest to it in time."""
    out: Dict[str, dict] = {}
    for fiber in sorted({f.fiber for f in files}):
        hcs = [f for f in files if f.fiber == fiber and f.kind == "HC"]
        fps = [f for f in files if f.fiber == fiber and f.kind == "FP"]
        if not hcs or not fps:
            continue
        best = None
        for hc in hcs:
            for fp in fps:
                if hc.shape != fp.shape:
                    continue
                dt = abs(hc.mjd - fp.mjd) if np.isfinite(hc.mjd) and np.isfinite(fp.mjd) else 1e9
                if best is None or dt < best[0]:
                    best = (dt, hc, fp)
        if best is not None:
            out[fiber] = dict(hc=best[1].path, fp=best[2].path, dt_hours=best[0] * 24
                              if best[0] < 1e8 else None)
    return out


def read(path: str) -> np.ndarray:
    with fits.open(path, memmap=False) as hdul:
        ext = _image_ext(hdul)
        return np.array(hdul[ext].data, dtype=float)


def instrument_of(files: List[CalFile]) -> str:
    names = [f.instrument for f in files if f.instrument]
    if not names:
        return ""
    vals, counts = np.unique(names, return_counts=True)
    return str(vals[np.argmax(counts)])
