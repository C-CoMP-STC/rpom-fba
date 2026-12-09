"""Model validation checks shared by the pipeline's reporting stages (model_building/stages.py)
and the pytest suite (tests/).

Each function computes and returns results without printing or writing files; callers decide
how to report them.
"""

from collections import namedtuple

import networkx as nx
import pandas as pd
from cobra.core.model import Model
from cobra.core.reaction import Reaction
from macaw.main import dead_end_test, loop_test

from utils.network import model_to_network

# Reference uptake rates (mmol/gDCW/h) used for sanity checks and flux summaries
GLUCOSE_UPTAKE = 5.44
ACETATE_UPTAKE = 15.0
GROWTH_CONDITIONS = {
    "glucose": {"EX_glc": -GLUCOSE_UPTAKE},
    "acetate": {"EX_ac": -ACETATE_UPTAKE},
}

# Flux below this is treated as zero
FLUX_TOL = 1e-6


# Growth ==========================================================================================

def growth_rate(model: Model, exchange_bounds: dict) -> float:
    """Optimal objective value with the given {exchange_id: lower_bound} applied."""
    with model:
        for ex_id, lb in exchange_bounds.items():
            model.reactions.get_by_id(ex_id).lower_bound = lb
        return model.slim_optimize(error_value=float("nan"))


# Carbon-free production ("free lunch") checks ====================================================

def is_carbon_exchange(exchange: Reaction) -> bool:
    """True if the exchanged metabolite contains carbon (parsed from its formula, so that
    e.g. Cl, Ca, Co, Cu are not mistaken for carbon)."""
    return any(met.elements.get("C", 0) > 0 for met in exchange.metabolites)


def _block_carbon_and_maintenance(model: Model) -> None:
    """Close all carbon exchanges and fix ATPM at 0 (must be called inside a model context)."""
    for ex in model.exchanges:
        if is_carbon_exchange(ex):
            ex.bounds = (0, 0)
    model.reactions.get_by_id("ATPM").bounds = (0, 0)


def _sink_objective(model: Model, met_id: str) -> None:
    sink = model.add_boundary(
        model.metabolites.get_by_id(met_id),
        type="sink",
        reaction_id=f"{met_id}-sink",
        lb=0,
        ub=1000)
    model.objective = sink


def _oxidation_objective(model: Model, rxn_id: str, stoichiometry: dict) -> None:
    rxn = Reaction(rxn_id, lower_bound=0, upper_bound=1000)
    model.add_reactions([rxn])
    rxn.add_metabolites({model.metabolites.get_by_id(m): c for m, c in stoichiometry.items()})
    model.objective = rxn


def _atpm_objective(model: Model) -> None:
    atpm = model.reactions.get_by_id("ATPM")
    atpm.bounds = (0, 1000)
    model.objective = atpm


# Each check sets an objective that should be infeasible to drive without a carbon source.
CARBON_FREE_CHECKS = {
    "biomass": lambda m: None,  # keep the model's own objective
    "ATP production": lambda m: _sink_objective(m, "ATP[c]"),
    "ATPM": _atpm_objective,
    "NADH production": lambda m: _sink_objective(m, "NADH[c]"),
    "NADPH production": lambda m: _sink_objective(m, "NADPH[c]"),
    "FADH2 production": lambda m: _sink_objective(m, "FADH2[c]"),
    "NADH oxidation": lambda m: _oxidation_objective(m, "NADHM", {
        "NADH[c]": -2, "PROTON[c]": -2, "OXYGEN-MOLECULE[c]": -1, "NAD[c]": 2, "WATER[c]": 2}),
    "NADPH oxidation": lambda m: _oxidation_objective(m, "NADPHM", {
        "NADPH[c]": -2, "PROTON[c]": -2, "OXYGEN-MOLECULE[c]": -1, "NADP[c]": 2, "WATER[c]": 2}),
    "FADH2 oxidation": lambda m: _oxidation_objective(m, "FADH2M", {
        "FADH2[c]": -2, "OXYGEN-MOLECULE[c]": -1, "FAD[c]": 2, "PROTON[c]": 2, "WATER[c]": 2}),
}


def carbon_free_flux(model: Model, check: str) -> tuple[float, pd.Series]:
    """Run one carbon-free check. Returns (objective flux, nonzero fluxes of the solution)."""
    with model:
        _block_carbon_and_maintenance(model)
        CARBON_FREE_CHECKS[check](model)
        sol = model.optimize()
        flux = sol.objective_value if sol.status == "optimal" else 0.0
        nonzero = sol.fluxes[sol.fluxes.abs() > FLUX_TOL] if sol.status == "optimal" else pd.Series(dtype=float)
        return flux, nonzero


# Compartments ====================================================================================

CompartmentMismatch = namedtuple("CompartmentMismatch", ["metabolite", "tag", "compartment"])


def compartment_mismatches(model: Model) -> list[CompartmentMismatch]:
    """Metabolites whose ID compartment tag (e.g. the `c` in `GLC[c]`) doesn't match
    their stored compartment."""
    return [
        CompartmentMismatch(met.id, met.id[-2], met.compartment)
        for met in model.metabolites
        if met.id[-2] != met.compartment
    ]


# Network connectivity ============================================================================

def connected_components(model: Model) -> tuple[nx.Graph, list[set]]:
    """Bipartite reaction-metabolite graph and its connected components, largest first."""
    g = model_to_network(model)
    return g, sorted(nx.connected_components(g), key=len, reverse=True)


def disconnected_reactions(model: Model) -> set[str]:
    """IDs of reactions outside the largest connected component of the network."""
    g, components = connected_components(model)
    return {
        node
        for component in components[1:]
        for node in component
        if g.nodes[node]["node_type"] == "Reaction"
    }


# MACAW tests =====================================================================================

def macaw_dead_ends(model: Model):
    """MACAW dead-end test, with all exchanges opened (as in the DeadEnds stage).
    Returns (results DataFrame, edgelist)."""
    with model:
        for exchange in model.exchanges:
            exchange.bounds = (-100, 1000)
        return dead_end_test(model, verbose=0)


def macaw_loops(model: Model, verbose: int = 0):
    """MACAW loop test. Returns (results DataFrame, edgelist)."""
    return loop_test(model, verbose=verbose)


def flagged_reactions(results: pd.DataFrame, column: str) -> set[str]:
    """Reaction IDs flagged (status other than 'ok') in a MACAW results DataFrame."""
    return set(results.loc[results[column] != "ok", "reaction_id"])
