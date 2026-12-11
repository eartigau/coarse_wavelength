"""The uranium line list of Redman et al. (2011, ApJS 195, 24; VizieR
J/ApJS/195/24, table 2): vacuum wavelengths from FTS wavenumbers.

A copy ships with the package (``data/redman2011_une_lines.csv.gz``), so a
run never depends on the network; ``refresh()`` fetches the table again from
VizieR (CDS, then its mirrors) when asked.
"""
from __future__ import annotations

import gzip
import io
import os
import urllib.request
from dataclasses import dataclass

import numpy as np

from .log import log

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
LOCAL = os.path.join(DATA, "redman2011_une_lines.csv.gz")
MIRRORS = (
    "https://vizier.cds.unistra.fr",
    "https://vizier.cfa.harvard.edu",
    "https://vizier.iucaa.in",
    "http://vizier.china-vo.org",
)
QUERY = "/viz-bin/asu-tsv?-source=J/ApJS/195/24/table2&-out.max=unlimited&-out=lambda,RFlux,Ion"

#: species that may be used, as written in the table
IONS = ("UI", "UII", "Ne", "Ar", "?")


@dataclass
class LineList:
    wave: np.ndarray   # vacuum wavelength (nm), sorted
    flux: np.ndarray   # relative photon flux
    ion: np.ndarray    # species

    @property
    def lnwave(self) -> np.ndarray:
        return np.log(self.wave)

    def select(self, ions=("UI", "UII"), wmin=None, wmax=None,
               min_flux=None) -> "LineList":
        keep = np.isin(self.ion, list(ions))
        if wmin is not None:
            keep &= self.wave > wmin
        if wmax is not None:
            keep &= self.wave < wmax
        if min_flux is not None:
            keep &= self.flux >= min_flux
        return LineList(self.wave[keep], self.flux[keep], self.ion[keep])

    def __len__(self) -> int:
        return len(self.wave)


def _parse_tsv(text: str):
    rows = [ln for ln in text.splitlines() if ln and not ln.startswith("#")]
    head = rows[0].split("\t")
    # rows[1] holds the units, rows[2] the dashes
    body = [r.split("\t") for r in rows[3:]]
    col = {name.strip(): i for i, name in enumerate(head)}
    wave, flux, ion = [], [], []
    for r in body:
        try:
            w = float(r[col["lambda"]])
        except (ValueError, IndexError):
            continue
        try:
            f = float(r[col["RFlux"]])
        except (ValueError, IndexError):
            f = np.nan
        wave.append(w)
        flux.append(f)
        ion.append(r[col["Ion"]].strip())
    return np.array(wave), np.array(flux), np.array(ion)


def refresh(timeout: float = 60) -> str:
    """Download the table again from VizieR and replace the local copy."""
    last = None
    for mirror in MIRRORS:
        url = mirror + QUERY
        try:
            with urllib.request.urlopen(url, timeout=timeout) as resp:
                text = resp.read().decode("utf-8", "replace")
            if "<html" in text[:500].lower():
                raise ValueError("an HTML page, not the table")
            wave, flux, ion = _parse_tsv(text)
            if len(wave) < 1000:
                raise ValueError(f"only {len(wave)} lines")
            _write(wave, flux, ion)
            log(f"line list fetched from {mirror}: {len(wave)} lines", "info")
            return mirror
        except Exception as exc:  # try the next mirror
            last = exc
            log(f"VizieR mirror {mirror} failed ({exc})", "warn")
    raise RuntimeError(f"no VizieR mirror answered: {last}")


def _write(wave, flux, ion) -> None:
    os.makedirs(DATA, exist_ok=True)
    order = np.argsort(wave)
    buf = io.StringIO()
    buf.write("# Redman et al. 2011, ApJS 195, 24 (VizieR J/ApJS/195/24/table2)\n")
    buf.write("# vacuum wavelength (nm), relative photon flux, species\n")
    buf.write("lambda,RFlux,Ion\n")
    for i in order:
        buf.write(f"{wave[i]:.4f},{flux[i]:.2f},{ion[i]}\n")
    with gzip.open(LOCAL, "wt", encoding="utf-8") as handle:
        handle.write(buf.getvalue())


def load() -> LineList:
    """The local line list (fetched once if missing)."""
    if not os.path.exists(LOCAL):
        log("line list missing, fetching it from VizieR", "warn")
        refresh()
    with gzip.open(LOCAL, "rt", encoding="utf-8") as handle:
        lines = [ln for ln in handle if not ln.startswith("#")]
    body = [ln.strip().split(",") for ln in lines[1:] if ln.strip()]
    wave = np.array([float(b[0]) for b in body])
    flux = np.array([float(b[1]) if b[1] not in ("", "nan") else np.nan
                     for b in body])
    ion = np.array([b[2] for b in body])
    order = np.argsort(wave)
    return LineList(wave[order], flux[order], ion[order])
