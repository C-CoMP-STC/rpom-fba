"""Carbon-use efficiency (CUE) and bacterial growth efficiency (BGE) from an FBA solution.

Uses gem2cue's lower-level functions (`get_c_ex_rxns`, `get_biomass_carbon`, `calculate_cue`,
`calculate_bge`), but not `get_c_ex_rxn_fluxes`: at gem2cue `remove-classes` @ a2c13cf it passes
the model where `get_biomass_carbon` now expects a precomputed carbon content, and raises.

gem2cue also can't compute biomass carbon for this model on its own: the biomass reaction
consumes lumped pseudo-metabolites (PROTEIN[c], DNA[c], ...) that have no formula. Instead,
`biomass_elemental_composition` expands each pseudo-metabolite through the reaction that
produces it (the method of notebooks/elemental_stoich.ipynb).

Units: exchange and atom fluxes are mmol/gDCW/h; the biomass reaction produces 1 gDCW per unit
flux, so its flux is the growth rate (1/h) and carbon content is mmol C/gDCW.
"""

from collections import Counter

from cobra.core.model import Model
from cobra.core.solution import Solution
from gem2cue import utils as cue

BIOMASS_ID = "Rpom_hwa_biomass"
CO2_EXCHANGE = "EX_co2"

# Lumped biomass pseudo-metabolites -> the reaction that makes 1 g of each from its components.
# The coefficients of each reaction are mmol component per g pseudo-metabolite.
PSEUDO_METABOLITES = {
    "PROTEIN[c]": "PROTEIN-RXN",
    "DNA[c]": "DNA-RXN",
    "RNA[c]": "RNA-RXN",
    "LIPID[c]": "LIPID-RXN",
    "COFACTORS[c]": "COFACTOR-RXN",
    "IONS[c]": "IONS-RXN",
    "MUREIN[c]": "MUREIN-RXN",
    "PHB-STORAGE[c]": "PHB-STORAGE-RXN",
}


def _net_elements(reaction, expanded=None) -> Counter:
    """Net elements consumed per unit flux of `reaction` (reactants minus products), in mmol.

    Metabolites in `expanded` are replaced by their precomputed elemental composition; all
    others use their formula. Products enter with a negative sign, so e.g. the ATP -> ADP + Pi
    of growth-associated maintenance nets out to the elements of water.
    """
    expanded = expanded or {}
    total = Counter()
    for met, coeff in reaction.metabolites.items():
        elements = expanded.get(met.id, met.elements)
        for elem, count in elements.items():
            total[elem] += -coeff * count
    return total


def biomass_elemental_composition(model: Model, biomass_id: str = BIOMASS_ID,
                                  pseudo_metabolites: dict = PSEUDO_METABOLITES) -> Counter:
    """mmol of each element per gDCW, net of what the biomass reaction gives back.

    Raises if a formula-less biomass reactant isn't in `pseudo_metabolites`, so that a newly
    added pseudo-metabolite can't silently contribute zero carbon.
    """
    biomass = model.reactions.get_by_id(biomass_id)
    unknown = [m.id for m in biomass.reactants
               if not m.elements and m.id not in pseudo_metabolites]
    if unknown:
        raise ValueError(f"Biomass reactants without a formula or expansion reaction: {unknown}")

    # mmol element per g pseudo-metabolite. Each expansion reaction produces its pseudo-metabolite
    # (which has no formula, so contributes nothing) from components with formulas.
    expanded = {
        met_id: _net_elements(model.reactions.get_by_id(rxn_id))
        for met_id, rxn_id in pseudo_metabolites.items()
        if met_id in model.metabolites
    }
    return _net_elements(biomass, expanded)


def biomass_carbon_content(model: Model, biomass_id: str = BIOMASS_ID) -> float:
    """mmol C per gDCW."""
    return biomass_elemental_composition(model, biomass_id)["C"]


def carbon_exchange_fluxes(model: Model, solution: Solution) -> tuple[dict, dict]:
    """Carbon atom fluxes (mmol C/gDCW/h) through exchange reactions, split into uptake and
    secretion dicts of {reaction_id: |atom flux|}.

    Same as the first half of gem2cue's `get_c_ex_rxn_fluxes` (cobrapy branch). Assumes exchanges
    are written `X[e] <=>`, so that negative flux is uptake.
    """
    atom_fluxes = {rxn_id: solution.fluxes[rxn_id] * n_c
                   for rxn_id, n_c in cue.get_c_ex_rxns(model).items()}
    uptake = {r: abs(f) for r, f in atom_fluxes.items() if f < 0}
    secretion = {r: abs(f) for r, f in atom_fluxes.items() if f > 0}
    return uptake, secretion


def carbon_efficiency(model: Model, solution: Solution, biomass_id: str = BIOMASS_ID,
                      co2_exchange: str = CO2_EXCHANGE, mol_c: float | None = None) -> dict:
    """CUE, BGE and the carbon budget for an FBA solution.

    CUE = 1 - CO2 / C uptake, and BGE = biomass C / (biomass C + CO2), as defined in gem2cue.
    `mol_c` (mmol C/gDCW) is computed from the model if not given.
    """
    if mol_c is None:
        mol_c = biomass_carbon_content(model, biomass_id)

    uptake, secretion = carbon_exchange_fluxes(model, solution)
    biomass_c = cue.get_biomass_carbon(solution, biomass_id, mol_c, "cobrapy")
    co2 = cue.get_co2_secretion(secretion, co2_exchange)

    return {
        "CUE": cue.calculate_cue(uptake, secretion, co2_exchange),
        "BGE": cue.calculate_bge(secretion, biomass_c, co2_exchange),
        "growth_rate": solution.fluxes[biomass_id],
        "C_uptake": cue.get_c_uptake(uptake),
        "C_CO2": co2,
        "C_organic_secretion": sum(secretion.values()) - co2,
        "C_biomass": biomass_c,
    }
