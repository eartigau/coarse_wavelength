"""Blind solutions of a synthetic echelle against its known wavelengths."""
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from coarsewave import catalog, log  # noqa: E402
from coarsewave.features import find_fp_peaks, find_hc_lines  # noqa: E402
from coarsewave.solver import Settings, Solver, velocity  # noqa: E402

import synth  # noqa: E402

log.ECHO = False


@pytest.fixture(scope="module")
def sim():
    return synth.make()


def _check(sol, sim, max_orders_missing=0, tol_ms=60):
    dv = []
    for od in sol.orders:
        if od.wave is None:
            continue
        good = np.isfinite(sim["fp"][od.o])
        v = velocity(od.wave[good] / sim["wave"][od.o][good])
        dv.append((od.o, np.median(v), np.std(v)))
    dv = np.array(dv)
    assert sol.summary["n_orders"] >= sol.norders - max_orders_missing
    assert np.max(np.abs(dv[:, 1])) < tol_ms, dv
    assert np.max(dv[:, 2]) < 2 * tol_ms, dv
    return dv


def test_fp_comb_is_counted_without_gaps(sim):
    for o in range(sim["fp"].shape[0]):
        comb = find_fp_peaks(sim["fp"][o])
        assert comb.ok
        lam = np.interp(comb.x, np.arange(sim["fp"].shape[1]), sim["wave"][o])
        m = sim["cavity"](lam) / lam
        # consecutive peaks: m steps by exactly one
        steps = np.diff(m) / np.diff(comb.k)
        assert np.all(np.abs(np.abs(steps) - 1) < 0.05)


def test_sign_from_the_fp_alone(sim):
    st = Settings(wave_first=1470, wave_last=1790, resolution=75000)
    sol = Solver(sim["fp"], sim["hc"], st, catalog.load(), "synth")
    sol.extract()
    # wavelength grows with pixel in the simulation: m decreases, s = -1
    assert sol.find_sign() == -1


def test_blind_with_resolving_power(sim):
    st = Settings(wave_first=1480, wave_last=1775, wave_tol=0.05, resolution=75000, n_probes=4)
    sol = Solver(sim["fp"], sim["hc"], st, catalog.load(), "synth")
    sol.run()
    # the cavity found is the simulated one (up to the m <-> linear D degeneracy)
    lam = 1600.0
    D_true = sim["cavity"](lam)
    assert abs(sol.D0 / D_true - 1) < 2e-3
    _check(sol, sim)


def test_blind_without_any_prior_on_cavity_or_resolution(sim):
    st = Settings(wave_first=1480, wave_last=1775, wave_tol=0.05, resolution=None, n_probes=4)
    sol = Solver(sim["fp"], sim["hc"], st, catalog.load(), "synth")
    sol.run()
    _check(sol, sim)


def test_unphysical_dispersion_falls_back_on_both_signs():
    """Pixel dispersion growing toward the red (not an echelle): the FP
    period then misleads; the probes of both signs settle it."""
    sim2 = synth.make(curvature=+0.08, norders=8, seed=3)
    st = Settings(wave_first=1480, wave_last=1680, wave_tol=0.05, resolution=75000, n_probes=4)
    sol = Solver(sim2["fp"], sim2["hc"], st, catalog.load(), "synth2")
    sol.run()
    assert sol.s == -1
    _check(sol, sim2)


def test_hc_lines_are_found(sim):
    h = find_hc_lines(sim["hc"][5])
    assert h.n > 30
    assert 1.5 < np.median(h.fwhm) < 3.5
