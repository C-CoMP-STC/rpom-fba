import marimo

__generated_with = "0.21.1"
app = marimo.App(width="medium")


@app.cell
def _():
    import marimo as mo

    return (mo,)


@app.cell
def _():
    import os
    import multiprocessing
    import pickle
    import numpy as np
    import matplotlib.pyplot as plt
    import mplcursors
    import plotly.express as px
    import pandas as pd
    import pyperclip

    from functools import reduce
    from concurrent.futures import ProcessPoolExecutor, as_completed
    from cobra.io import read_sbml_model
    from cobra.flux_analysis import pfba

    return (
        ProcessPoolExecutor,
        as_completed,
        mplcursors,
        multiprocessing,
        np,
        os,
        pd,
        pfba,
        pickle,
        plt,
        pyperclip,
        read_sbml_model,
    )


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Set up model and load experimental data
    """)
    return


@app.cell
def _(read_sbml_model):
    model = read_sbml_model("model/Rpom_05.xml")

    ex_glc = model.reactions.get_by_id('EX_glc')
    ex_ac = model.reactions.get_by_id('EX_ac')
    atpm = model.reactions.get_by_id("ATPM")

    GLC_MW = 180.16 # g / mol
    AC_MW = 59.044  # g / mol
    return AC_MW, GLC_MW, atpm, ex_ac, ex_glc, model


@app.cell
def _(pickle):
    with open("data/clean/CUE2/dFBA.pkl", "rb") as _f:
        data = pickle.load(_f)

    gk = None
    ak = None
    for _k in data.keys():
        if _k[0].magnitude > 0 and _k[1].magnitude == 0:
            gk = _k
        if _k[0].magnitude == 0 and _k[1].magnitude > 0:
            ak = _k
    return ak, data, gk


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Calculate experimental yield on glucose, acetate

    Yield of biomass X on a substrate S is defined as

    $$
    Y_{X|S} = \frac{dX}{dS}.
    $$

    From the data, we'll estimate this as simply the maximum biomass divided by the initial substrate quantity (i.e. all substrate is consumed).

    Yields from the model can be determined as

    $$
    \frac{\mu}{v_S \cdot MW_S}
    $$

    which, to confirm, has units

    $$
    \frac{1}{hr} \cdot \left(\frac{mmol}{g DCW \cdot hr} \cdot \frac{g S}{mmol S}\right)^{-1} = \frac{g DCW}{g S}.
    $$
    """)
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Yields from Data
    """)
    return


@app.cell(hide_code=True)
def _(AC_MW, GLC_MW, ak, data, gk, plt):
    # Extract g/L of glucose and acetate
    glc_g = data[gk]["mean"]["g_s"] * GLC_MW / 1000
    ac_g = data[ak]["mean"]["a_s"] * AC_MW / 1000


    # Plot
    _fig, (_axg, _axa) = plt.subplots(2, 1)

    # Extract gluose traces, calculate yield
    _tg = data[gk]["mean"]["g_t"]
    _tb = data[gk]["mean"]["b_t"]
    _X = data[gk]["mean"]["b_s"]
    glc_Y = _X.max() / glc_g[0]

    # Glucose, Yield
    _axg.plot(_tg, glc_g, color="tab:orange")
    _axg.hlines(glc_Y, 0, _tb.max(), color="tab:orange", linestyle="--")
    _axg.text(0, glc_Y, f"$Y_{{X|G}} = {glc_Y:.2g}$", ha="left", va="bottom")
    # Biomass
    _axg_b = _axg.twinx()
    _axg_b.plot(_tb, _X)

    _axg.set_ylabel("Glucose (g / L)\nYield (g / g)", color="tab:orange")
    _axg_b.set_ylabel("Biomass (g / L)", color="tab:blue")


    # Extract acetate traces, calculate yield
    _ta = data[ak]["mean"]["a_t"]
    _tb = data[ak]["mean"]["b_t"]
    _X = data[ak]["mean"]["b_s"]
    ac_Y = _X.max() / ac_g[0]

    # Acetate, Yield
    _axa.plot(data[ak]["mean"]["a_t"], ac_g, color="tab:orange")
    _axa.hlines(ac_Y, 0, _tb.max(), color="tab:orange", linestyle="--")
    _axa.text(0, ac_Y, f"$Y_{{X|A}} = {ac_Y:.2g}$", ha="left", va="bottom")
    # Biomass
    _axa_b = _axa.twinx()
    _axa_b.plot(data[ak]["mean"]["b_t"], data[ak]["mean"]["b_s"])

    _axa.set_xlabel("Time (hr)")
    _axa.set_ylabel("Acetate (g / L)\nYield (g / g)", color="tab:orange")
    _axa_b.set_ylabel("Biomass (g / L)", color="tab:blue")

    _fig
    return ac_Y, glc_Y


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Yields from Model
    """)
    return


@app.cell(hide_code=True)
def _(AC_MW, GLC_MW, ex_ac, ex_glc, model, np, pfba):
    def get_glc_yield(model):
        with model:
            ex_glc.bounds = (-5.44, 1000)

            # _sol = model.optimize()
            # _mu = _sol.objective_value
            try:
                _sol = pfba(model)
                _mu = _sol.fluxes["Rpom_hwa_biomass"]

                if ex_glc.flux == 0.0:
                    return np.nan

                _Y = _mu / np.abs(ex_glc.flux * (GLC_MW / 1000))
                return _Y
            except:
                return np.nan

    def get_ac_yield(model):
        with model:
            ex_ac.bounds = (-15, 1000)

            try:
                # _sol = model.optimize()
                # _mu = _sol.objective_value
                _sol = pfba(model)
                _mu = _sol.fluxes["Rpom_hwa_biomass"]

                if ex_ac.flux == 0.0:
                    return np.nan

                _Y = _mu / np.abs(ex_ac.flux * (AC_MW / 1000))
                return _Y
            except:
                return np.nan

    print(f"Y_X|G = {get_glc_yield(model)}")
    print(f"Y_X|A = {get_ac_yield(model)}")
    return get_ac_yield, get_glc_yield


@app.cell(hide_code=True)
def _(ac_Y, atpm, get_ac_yield, get_glc_yield, glc_Y, mo, model, np, plt):
    _atpm_range = np.linspace(0, 50, 50)
    _glc_Y = []
    _ac_Y = []
    for _atpm in mo.status.progress_bar(_atpm_range):
        with model:
            atpm.bounds = (_atpm, _atpm)

            _glc_Y.append(get_glc_yield(model))
            _ac_Y.append(get_ac_yield(model))


    _fig, _ax = plt.subplots()

    _ax.plot(_atpm_range, _glc_Y, label="Glucose", color="tab:blue")
    _ax.plot(_atpm_range, _ac_Y, label="Acetate", color="tab:orange")

    _ax.hlines(glc_Y, 0, _atpm_range.max(), color="tab:blue", linestyles="--")
    _ax.hlines(ac_Y, 0, _atpm_range.max(), color="tab:orange", linestyles="--")

    _ax.set_xlabel(r"ATPM $\left(\frac{mmol}{gDCW \cdot hr}\right)$")
    _ax.set_ylabel("Yield (g/g)")
    _ax.legend()

    _fig.set_size_inches(6, 3)
    _fig.tight_layout()
    _fig
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Knockout impacts on Yield

    Before running a more sophisticated sensitivity analysis, let's try knockouts:
    """)
    return


@app.cell(hide_code=True)
def _(
    ProcessPoolExecutor,
    as_completed,
    atpm,
    get_ac_yield,
    get_glc_yield,
    mo,
    model,
    multiprocessing,
    os,
    pd,
):
    def _get_KO_yields(rxnid, _atpm):
        with model:
            atpm.bounds = (_atpm, _atpm)

            _rxn = model.reactions.get_by_id(rxnid)
            _rxn.knock_out()

            return get_glc_yield(model), get_ac_yield(model)

    ko_Ys = []

    for _atpm in [0, 10, 20]:
        _mp_context = multiprocessing.get_context("fork")
        with (ProcessPoolExecutor(max_workers=os.cpu_count(), mp_context=_mp_context) as _ex,
              mo.status.progress_bar(total=len(model.reactions)) as _pbar):
            _futures_to_rxnids = {
                _ex.submit(_get_KO_yields, _rxn.id, _atpm): _rxn.id for _rxn in model.reactions
            }

            for _future in as_completed(_futures_to_rxnids):
                _rxnid = _futures_to_rxnids[_future]
                _gy, _ay = _future.result()

                ko_Ys.append({
                    "ID": _rxnid,
                    "Y_XG": _gy,
                    "Y_XA": _ay,
                    "ATPM": _atpm
                })

                _pbar.update(1)


    ko_Ys = pd.DataFrame(ko_Ys)
    ko_Ys
    return (ko_Ys,)


@app.cell(hide_code=True)
def _(ko_Ys, mo):
    _atpm_vals = ko_Ys["ATPM"].unique()

    show_atpms = mo.md("Show ATPM = " + "\n".join(f"{{atpm_{_atpm}}}" for _atpm in _atpm_vals)).batch(
        **{
            f"atpm_{_atpm}" : mo.ui.checkbox(label=f"{_atpm}", value=True)
            for _atpm in _atpm_vals
        }
    )

    show_atpms
    return (show_atpms,)


@app.cell(hide_code=True)
def _(ac_Y, glc_Y, ko_Ys, mo, mplcursors, plt, pyperclip, show_atpms):
    _fig, _ax = plt.subplots()

    # Calculate yield differences from target
    _kos_filtered = ko_Ys[ko_Ys["ATPM"].isin([float(_atpm[len("atpm_"):]) for _atpm, _show in show_atpms.value.items() if _show])]
    _glc_Y_diffs = _kos_filtered["Y_XG"] - glc_Y
    _ac_Y_diffs = _kos_filtered["Y_XA"] - ac_Y


    # Plot diffs
    _pts = _ax.scatter(_glc_Y_diffs, _ac_Y_diffs, c=_kos_filtered["ATPM"], cmap="winter", vmin=0, vmax=20, alpha=0.5)

    # Axes
    _ax.hlines(0, min(0, _glc_Y_diffs.min()), max(0, _glc_Y_diffs.max()), color="0.8")
    _ax.vlines(0, min(0, _ac_Y_diffs.min()), max(0, _ac_Y_diffs.max()), color="0.8")

    # Labels
    _ax.set_xlabel(r"$\Delta Y_{X|G}$")
    _ax.set_ylabel(r"$\Delta Y_{X|A}$")
    _cbar = _fig.colorbar(_pts, label="ATPM")
    _cbar.set_ticks([0, 10, 20])

    # Add hover behavior
    _cursor = mplcursors.cursor(_pts, hover=True, annotation_kwargs={"backgroundcolor": "0.9"})

    @_cursor.connect("add")
    def on_add(sel):
        sel.annotation.set_text(
            f"{_kos_filtered['ID'].values[sel.index]}\nx={sel.target[0]:.2f}, y={sel.target[1]:.2f}"
        )
        pyperclip.copy(_kos_filtered['ID'].values[sel.index])

    _fig
    mo.mpl.interactive(_fig)
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Small comment: several glycolysis/Entner-Doudoroff pathways appear close to the origin here (KDPGALDOL-RXN, GLU6PDEHYDROG-RXN...)
    """)
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Sensitivity Analysis

    Now, let's look at how small changes in flux are reflected in yield.

    To do so, we'll first get one reference solution on glucose and on acetate, using pFBA for increased reproducibility.

    Then, we'll iteratively constrain each flux to 1% less of its observed value, and calculate the yield sensitivity as

    $$
    \frac{Y_{X|S}' - Y_{X|S}}{v_s'-v_s} = \frac{Y_{X|S}' - Y_{X|S}}{- 0.01\ v_s}.
    $$
    """)
    return


@app.cell
def _(ex_ac, ex_glc, get_ac_yield, get_glc_yield, mo, model, np, pd, pfba):
    def yield_sensitivity(model, refsol_g, refsol_a, ref_Y_g, ref_Y_a, rxnid, eps=1e-5):
        rxn = model.reactions.get_by_id(rxnid)

        with model:
            # Glucose
            vs = refsol_g.fluxes[rxnid]
            sgn = np.sign(vs)
            rxn.bounds = (vs - sgn * eps, vs - sgn * eps)
            dY_dv_g = (get_glc_yield(model) - ref_Y_g) / (- sgn * eps) if vs != 0 else 0

            # Acetate
            vs = refsol_a.fluxes[rxnid]
            sgn = np.sign(vs)
            rxn.bounds = (vs - sgn * eps, vs - sgn * eps)
            dY_dv_a = (get_ac_yield(model) - ref_Y_a) / (- sgn * eps) if vs != 0 else 0

        return dY_dv_g, dY_dv_a

    # Get reference solutions
    with model:
        ex_glc.bounds = (-5.44, 1000)
        refsol_g = pfba(model)
    ref_Y_g = get_glc_yield(model)

    with model:
        ex_ac.bounds = (-15, 1000)
        refsol_a = pfba(model)
    ref_Y_a = get_ac_yield(model)

    # Calculate everythin'
    yield_sensitivities = []
    # _mp_context = multiprocessing.get_context("fork")
    # with (ProcessPoolExecutor(max_workers=os.cpu_count()//2, mp_context=_mp_context) as _ex,
    #       mo.status.progress_bar(total=len(model.reactions)) as _pbar):
    #     _futures_to_rxnids = {
    #         _ex.submit(yield_sensitivity, model, refsol_g, refsol_a, ref_Y_g, ref_Y_a, _rxn.id): _rxn.id
    #         for _rxn in model.reactions
    #     }

    #     for _future in as_completed(_futures_to_rxnids):
    #         _rxnid = _futures_to_rxnids[_future]
    #         _dY_dv_g, _dY_dv_a = _future.result()

    #         yield_sensitivities.append({
    #             "ID": _rxnid,
    #             "dYdv_glc": _dY_dv_g,
    #             "dYdv_ac": _dY_dv_a
    #         })
    #         _pbar.update(1)

    for _rxn in mo.status.progress_bar(model.reactions):
        _dY_dv_g, _dY_dv_a = yield_sensitivity(model, refsol_g, refsol_a, ref_Y_g, ref_Y_a, _rxn.id)
        yield_sensitivities.append({
                "ID": _rxn.id,
                "dYdv_glc": _dY_dv_g,
                "dYdv_ac": _dY_dv_a
            })

    yield_sensitivities = pd.DataFrame(yield_sensitivities)
    yield_sensitivities
    return ref_Y_g, refsol_g, yield_sensitivities


@app.cell
def _(get_glc_yield, model, np, plt, ref_Y_g, refsol_g):
    _fig, _ax = plt.subplots()

    _x = np.logspace(-10, -1, num=30, base=10)
    _y = []
    for _eps in _x:
        with model:
            _rxn = model.reactions.get_by_id("RIBULP3EPIM-RXN")
        
            # Glucose
            _vs = refsol_g.fluxes[_rxn.id]
            _sgn = np.sign(_vs)
            _rxn.bounds = (_vs - _sgn * _eps, _vs - _sgn * _eps)
            dY_dv_g = ((get_glc_yield(model)) - (ref_Y_g)) / (- _sgn * _eps) if _vs != 0 else 0

            _y.append(dY_dv_g)

    _ax.plot(_x, _y)
    _ax.set_xscale("log")
    # _ax.set_yscale("symlog")

    _fig
    return


@app.cell
def _(mo, mplcursors, plt, pyperclip, yield_sensitivities):
    _fig, _ax = plt.subplots()

    _dYdv_glc = yield_sensitivities["dYdv_glc"]
    _dYdv_ac = yield_sensitivities["dYdv_ac"]

    # Plot diffs
    _pts = _ax.scatter(_dYdv_glc, _dYdv_ac, alpha=0.5)
    _ax.set_xscale("symlog")
    _ax.set_yscale("symlog")

    # Axes, y=x
    _min_v = yield_sensitivities[["dYdv_glc", "dYdv_ac"]].min()
    _max_v = yield_sensitivities[["dYdv_glc", "dYdv_ac"]].max()
    _ax.plot([_min_v, _max_v],
             [_min_v, _max_v],
             color="0.8",
             linestyle="--",
             zorder=-2
            )
    _ax.hlines(0, min(0, _dYdv_glc.min()), max(0, _dYdv_glc.max()), color="0.8")
    _ax.vlines(0, min(0, _dYdv_ac.min()), max(0, _dYdv_ac.max()), color="0.8")
    _ax.set_xlim(1.1 * min(0, _dYdv_glc.min()), 1.1 * max(0, _dYdv_glc.max()))
    _ax.set_ylim(1.1 * min(0, _dYdv_ac.min()), 1.1 * max(0, _dYdv_ac.max()))

    # Labels
    _ax.set_xlabel(r"$\frac{dY_{X|G}}{dv}$")
    _ax.set_ylabel(r"$\frac{dY_{X|A}}{dv}$")

    # Add hover behavior
    _cursor = mplcursors.cursor(_pts, hover=True, annotation_kwargs={"backgroundcolor": "0.9"})

    @_cursor.connect("add")
    def _on_add(sel):
        sel.annotation.set_text(
            f"{yield_sensitivities['ID'].values[sel.index]}\nx={sel.target[0]:.2f}, y={sel.target[1]:.2f}"
        )
        pyperclip.copy(yield_sensitivities['ID'].values[sel.index])

    _fig.tight_layout()

    _fig
    mo.mpl.interactive(_fig)
    return


@app.cell
def _():
    return


if __name__ == "__main__":
    app.run()
