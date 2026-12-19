"""Verification of the reduced drying model (run: python3 -m pytest tests)."""
import json, math, os, sys
import numpy as np
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
from dryingmodel import run
from dryingmodel import properties as pr
from dryingmodel import evaporation as ev
from dryingmodel.shell import sweep_limit_lock
from dryingmodel.model import shell_inner_radius
from dryingmodel.calibrate import load_calibration

BASE = dict(F=50.0, brownian=False, phi0=0.1, R0=25e-6, dp=3e-6, phi_c=0.55, phi_max=0.64)


def test_saturation_and_boiling():
    assert abs(pr.p_sat(373.15) - 101418) < 200
    assert abs(pr.T_boil() - 373.12) < 0.1


def test_wet_bulb_150C_dry_air():
    s = ev.free_surface(25e-6, dict(T=423.15, Y=0.0, U=0.0), 1000.0)
    # psychrometric wet bulb of dry air at 150 C, 1 atm is ~36.5-37.5 C;
    # demInterFoam's own check used 36.56 C (constant properties)
    assert 35.5 < s["Ts"] - 273.15 < 38.0


def test_d2_law_in_still_gas():
    gas = dict(T=423.15, Y=0.0, U=0.0)
    k1 = ev.free_surface(25e-6, gas, 1000.0)["kappa"]
    k2 = ev.free_surface(10e-6, gas, 1000.0)["kappa"]
    assert abs(k1/k2 - 1) < 1e-6


def test_solids_conserved():
    for pe in (0.1, 10.0, 1e4):
        o = run(dict(BASE, Pe_mix=pe))
        assert abs(o["solids_error"]) < 1e-8


def test_low_peclet_limit_uniform_lock():
    o = run(dict(BASE, Pe_mix=1e-3))
    ref = (0.1/0.55)**(1/3)
    assert abs(o["rLockOverR0"]/ref - 1) < 0.005


def test_high_peclet_limit_sweep():
    o = run(dict(BASE, Pe_mix=1e6))
    ref = sweep_limit_lock(25e-6, 0.1, 0.55, 0.64, 3e-6)/25e-6
    assert abs(o["rLockOverR0"]/ref - 1) < 0.003


def test_lock_radius_monotone_in_peclet():
    r = [run(dict(BASE, Pe_mix=pe))["rLockOverR0"] for pe in (0.1, 1, 10, 100)]
    assert all(b >= a - 1e-6 for a, b in zip(r, r[1:]))


def test_grid_convergence():
    a = run(dict(BASE, Pe_mix=30.0))
    b = run(dict(BASE, Pe_mix=30.0, N=480, dR2_step=0.002))
    assert abs(a["rLockOverR0"]/b["rLockOverR0"] - 1) < 0.005
    assert abs(a["hOverR_lock"] - b["hOverR_lock"]) < 0.01


def test_shell_mass_balance():
    R, Vs = 1.0, 0.1
    r, phi = shell_inner_radius(R, Vs, 0.6, 0.6, 0.1)
    assert abs(phi*(R**3 - r**3) - Vs) < 1e-10
    r, phi = shell_inner_radius(R, 0.7, 0.6, 0.6, 0.1)
    assert r == 0.0


def test_calibration_reproduces_3d():
    cal = load_calibration(os.path.join(here, "..", "data", "calibration.json"))
    T = json.load(open(os.path.join(here, "..", "data", "targets_test2_3d.json")))
    for r in T["runs"]:
        o = run(dict(cal, **r["inputs"]))
        assert abs(o["rLockOverR0"] - r["targets"]["rLockOverR0"]) < 0.03
        assert abs(o["rInOverR0"] - r["targets"]["rInOverR0"]) < 0.04
        if "t_lock" in r["targets"]:
            assert abs(o["t_lock"]/r["targets"]["t_lock"] - 1) < 0.05


def test_real_drop_takes_F_times_longer():
    a = run(dict(BASE, Pe_mix=30.0))
    b = run(dict(BASE, Pe_mix=30.0, F=1.0))
    assert abs(b["t_lock"]/a["t_lock"]/50 - 1) < 0.01
    assert abs(b["rLockOverR0"] - a["rLockOverR0"]) < 1e-6


def test_monte_carlo_small():
    from dryingmodel.montecarlo import sample, summarise
    spec = dict(n=16, seed=3, fixed=dict(F=50.0, brownian=False),
                vary=dict(phi0=dict(dist="uniform", min=0.05, max=0.2)))
    inp, out, var = sample(spec, processes=2)
    S = summarise(inp, out, var)
    assert abs(sum(S["probability"].values()) - 1) < 1e-12
    assert "failed" not in S["probability"]
