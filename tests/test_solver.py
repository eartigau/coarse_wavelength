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
    # the echelle order numbers of the simulation (p0 - o), and every order
    # where its neighbours put it
    assert [od.p for od in sol.orders] == [sim["p0"] - o for o in range(sol.norders)]
    assert sol.cont_noise < 0.01
    assert all(abs(od.nb_v) < 100 for od in sol.orders)
    # another fiber from this one's cavity; a change of an order re-solves it
    sol2 = Solver(sim["fp"], sim["hc"], Settings(wave_first=1480, wave_last=1775, wave_tol=0.05,
                                                  resolution=75000), catalog.load(), "synth-B")
    sol2.run_with_reference(sol)
    _check(sol2, sim)
    sol2.settings.forced_m[3] = sol2.orders[3].M + 1
    sol2.rerun_assign()
    assert sol2.orders[3].M == sol.orders[3].M + 1
    sol2.settings.forced_m.pop(3)
    sol2.rerun_assign()
    _check(sol2, sim)


def test_order_absorbed_over_most_of_its_length():
    """An order whose FP and lamp fade out beyond pixel 1100 (as NIRPS's
    water band): its comb is carried over the rest of the order by the
    neighbours' FP orders, its integer comes from them, and its wavelengths
    hold over the whole order."""
    sim3 = synth.make(seed=5)
    rng = np.random.default_rng(0)
    o = 6
    n = sim3["fp"].shape[1] - 1100
    sim3["fp"][o, 1100:] = 30 + rng.normal(0, 3, n)
    sim3["hc"][o, 1100:] = 50 + rng.normal(0, 3, n)
    sim3["fp"][o, -60:] = np.nan
    sim3["hc"][o, -60:] = np.nan
    st = Settings(wave_first=1480, wave_last=1775, wave_tol=0.05, resolution=75000, n_probes=4)
    sol = Solver(sim3["fp"], sim3["hc"], st, catalog.load(), "synth3")
    sol.run()
    od = sol.orders[o]
    assert od.status in ("solved", "filled")
    assert od.extended is not None and od.comb.x.max() < 1200
    good = np.isfinite(sim3["fp"][o]) | (np.arange(sim3["fp"].shape[1]) >= 1100)
    good[:60] = good[-60:] = False
    v = velocity(od.wave[good] / sim3["wave"][o][good])
    assert np.max(np.abs(v)) < 150, (np.median(v), np.max(np.abs(v)))
    _check(sol, sim3)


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
