"""Smoke tests for the key analyses: dFBA, CUE/BGE, uptake-kinetics fitting, growth-rate
fitting and OD calibration. Each runs a small case end to end and checks the output is sane
(and, where a committed result exists, that it is reproduced)."""

import json
import pickle

import matplotlib
import numpy as np
import pandas as pd
import pytest

matplotlib.use("Agg")  # fit_growth_curve makes figures
import matplotlib.pyplot as plt

from experiments.carbon_efficiency import biomass_carbon_content, carbon_efficiency
from experiments.fast_dFBA import ConstantBounds, dFBA
from parameters.fit_growth_rates import fit_growth_curve
from parameters.fit_uptake_rates import fit_exp_region_params, fit_K_M, get_exponential_region
from parameters.od_calibration import (CellDensityRegressor, fit_calibration,
                                       get_od_to_cell_density_calibration)

BIOMASS_ID = "Rpom_hwa_biomass"
CUE2_DATA = "data/clean/CUE2/dFBA.pkl"
FITTED_UPTAKE_RATES = "parameters/uptake_rates/fitted_uptake_rates.json"


# dFBA ============================================================================================

def test_dfba_constant_bounds_on_glucose(model):
    tmax, dt = 5, 0.1  # h
    glc0 = 2.0  # mM
    biomass0 = 0.01  # g/L
    with model:  # dFBA changes exchange bounds; keep the shared model untouched
        medium = [
            ConstantBounds(model.reactions.EX_glc, "Glucopyranose[e]", V=-5.37, dt=dt),
            ConstantBounds(model.reactions.EX_ac, "ACET[e]", V=-15, dt=dt),
        ]
        t, y, _ = dFBA(model, BIOMASS_ID, biomass0, [glc0, 0.0], medium, tmax, dt=dt)

    biomass, glc, ac = y.T
    # utils.math.integrate silently truncates the trajectory on an error, so check full length
    assert len(t) == len(np.arange(0, tmax, dt)), f"Trajectory truncated at t = {t[-1]} h"
    assert np.all(np.diff(biomass) > 0), "Biomass should increase while glucose remains"
    assert np.all(np.diff(glc) <= 1e-12) and np.all(glc >= -1e-9), "Glucose should only decrease, and stay >= 0"
    assert np.allclose(ac, 0), "No acetate is supplied or (in this model) secreted"
    assert glc[-1] < glc0


# CUE / BGE =======================================================================================

def test_biomass_carbon_content(model):
    # Value from notebooks/elemental_stoich.ipynb (12/2026); changes if the biomass composition does
    assert biomass_carbon_content(model) == pytest.approx(33.1484, abs=1e-3)


@pytest.mark.parametrize("exchange,lower_bound", [("EX_glc", -5.44), ("EX_ac", -15.0)])
def test_carbon_efficiency(model, exchange, lower_bound):
    with model:
        model.reactions.get_by_id(exchange).lower_bound = lower_bound
        r = carbon_efficiency(model, model.optimize())

    assert r["growth_rate"] > 0
    assert 0 < r["CUE"] < 1 and 0 < r["BGE"] < 1
    # The carbon budget must close: every carbon atom taken up leaves as CO2, organic secretion,
    # or biomass. This independently checks the biomass carbon content.
    accounted = r["C_CO2"] + r["C_organic_secretion"] + r["C_biomass"]
    assert accounted == pytest.approx(r["C_uptake"], rel=1e-6)


# Uptake kinetics =================================================================================

@pytest.fixture(scope="module")
def cue2_data():
    with open(CUE2_DATA, "rb") as f:
        return pickle.load(f)


@pytest.mark.parametrize("substrate", ["glucose", "acetate"])
def test_uptake_fit_reproduces_committed_rates(cue2_data, substrate):
    # Same fitting steps as parameters/fit_uptake_rates.py:main, without the plots and file output
    g, a = next((g, a) for g, a in cue2_data
                if (substrate == "glucose" and g > 0 and a == 0)
                or (substrate == "acetate" and a > 0 and g == 0))
    raw = cue2_data[(g, a)]["raw"]
    s = "g" if substrate == "glucose" else "a"
    t_X, X = raw["raw_b_t"], raw["raw_b"]
    t_N, N = raw[f"raw_{s}_t"], raw[f"raw_{s}_s"]

    region = get_exponential_region(t_X, X)
    mu, _, Vmax = fit_exp_region_params(t_N, N, t_X, X, region)
    K_M = fit_K_M(Vmax, t_X, X, t_N, N)

    assert mu > 0 and Vmax > 0 and K_M > 0 and np.isfinite([mu, Vmax, K_M]).all()
    with open(FITTED_UPTAKE_RATES) as f:
        committed = json.load(f)[substrate]
    assert Vmax == pytest.approx(committed["Vmax"], rel=1e-6)
    assert K_M == pytest.approx(committed["K_M"], rel=1e-6)


# Growth rates ====================================================================================

def test_growth_curve_fit_recovers_known_rate():
    mu_true = 0.3  # 1/h
    t = np.arange(0, 12, 0.5)
    rng = np.random.default_rng(0)
    # Two replicates of exponential growth with small multiplicative noise
    data = pd.DataFrame({
        "time (h)": t,
        "rep1": 0.01 * np.exp(mu_true * t) * rng.lognormal(0, 0.01, t.size),
        "rep2": 0.02 * np.exp(mu_true * t) * rng.lognormal(0, 0.01, t.size),
    })
    median_mus, fig, _ = fit_growth_curve(data, "synthetic")
    plt.close(fig)
    assert median_mus.to_numpy() == pytest.approx(mu_true, rel=0.05)


# OD calibration ==================================================================================

def test_od_calibration_loads_and_is_monotonic():
    reg = get_od_to_cell_density_calibration()
    assert isinstance(reg, CellDensityRegressor)
    od = np.linspace(0.01, 1.0, 50)
    # Only the linear branch is used downstream (fit_growth_rates.py and
    # data/cleaning/clean_growth_data.py call predict(..., always_linear=True)). The piecewise
    # prediction drops ~41% at the crossover (OD ~0.43), where it switches to the power law.
    cells = reg.predict(od, always_linear=True).ravel()
    assert np.all(cells > 0) and np.all(np.diff(cells) > 0)


def test_od_calibration_reproduces_committed_pickle():
    committed = get_od_to_cell_density_calibration()
    refit = fit_calibration()
    assert refit.crossover == pytest.approx(committed.crossover, rel=1e-9)
    od = np.linspace(0.01, 1.2, 50)
    # curve_fit differs at the ~1e-8 level between runs/platforms; predictions should agree closely
    assert refit.predict(od).ravel() == pytest.approx(committed.predict(od).ravel(), rel=1e-6)
