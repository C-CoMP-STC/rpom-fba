"""Helpers for building the model from a blueprint and diffing it against a reference model."""

import json
import os
import tempfile

from cobra.core.model import Model
from cobra.io import read_sbml_model, write_sbml_model

from model_building.model_factory import ModelFactory

# Stages that only report on the model (and write logs to model/logs/) without modifying it.
# They are dropped when rebuilding for comparison, so tests don't touch tracked log files.
VALIDATION_STAGES = {"DeadEnds", "LogMACAW", "NetworkChecks", "CheckCompartments", "SanityChecks"}

# Tolerance for comparing numeric values (stoichiometric coefficients, bounds, growth rates)
TOL = 1e-9


def build_model(blueprint: str, drop_stages=VALIDATION_STAGES) -> Model:
    """Build a model from a blueprint, skipping report-only stages, and round-trip it
    through SBML so it can be compared fairly against a model read from disk."""
    with open(blueprint) as f:
        config = json.load(f)
    config = {stage: params for stage, params in config.items() if stage not in drop_stages}

    model = ModelFactory(config).build_model(out=None, verbose=False)

    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "model.xml")
        write_sbml_model(model, path)
        return read_sbml_model(path)


def _close(a, b):
    if a is None or b is None:
        return a is b
    return abs(a - b) <= TOL


def _stoichiometry(rxn):
    return {met.id: coeff for met, coeff in rxn.metabolites.items()}


def _stoichiometry_equal(a: dict, b: dict) -> bool:
    return a.keys() == b.keys() and all(_close(a[k], b[k]) for k in a)


def diff_models(built: Model, reference: Model, growth_conditions=None) -> dict:
    """Return a dict of differences between two models (empty if identical).

    Compares reaction/metabolite/gene ID sets, reaction stoichiometry, bounds, GPRs,
    names, and subsystems; metabolite formulas, charges, compartments, and names;
    gene names; the objective; and optimal growth under the given conditions
    (a dict of {label: {exchange_id: lower_bound}}).
    Model-level notes (e.g. the git hash from the MetaData stage) are ignored.
    """
    diffs = {}

    # ID sets ---------------------------------------------------------------------------------
    for collection in ["reactions", "metabolites", "genes"]:
        built_ids = {x.id for x in getattr(built, collection)}
        ref_ids = {x.id for x in getattr(reference, collection)}
        if built_ids - ref_ids:
            diffs[f"{collection}: only in built"] = sorted(built_ids - ref_ids)
        if ref_ids - built_ids:
            diffs[f"{collection}: only in reference"] = sorted(ref_ids - built_ids)

    # Reactions -------------------------------------------------------------------------------
    rxn_diffs = {}
    for ref_rxn in reference.reactions:
        if ref_rxn.id not in built.reactions:
            continue
        rxn = built.reactions.get_by_id(ref_rxn.id)
        d = {}
        if not _stoichiometry_equal(_stoichiometry(rxn), _stoichiometry(ref_rxn)):
            d["reaction"] = (rxn.reaction, ref_rxn.reaction)
        if not (_close(rxn.lower_bound, ref_rxn.lower_bound) and _close(rxn.upper_bound, ref_rxn.upper_bound)):
            d["bounds"] = (rxn.bounds, ref_rxn.bounds)
        if rxn.gene_reaction_rule != ref_rxn.gene_reaction_rule:
            d["gpr"] = (rxn.gene_reaction_rule, ref_rxn.gene_reaction_rule)
        for attr in ["name", "subsystem"]:
            if getattr(rxn, attr) != getattr(ref_rxn, attr):
                d[attr] = (getattr(rxn, attr), getattr(ref_rxn, attr))
        if d:
            rxn_diffs[ref_rxn.id] = d
    if rxn_diffs:
        diffs["reaction attributes (built, reference)"] = rxn_diffs

    # Metabolites -----------------------------------------------------------------------------
    met_diffs = {}
    for ref_met in reference.metabolites:
        if ref_met.id not in built.metabolites:
            continue
        met = built.metabolites.get_by_id(ref_met.id)
        d = {}
        for attr in ["formula", "compartment", "name"]:
            if getattr(met, attr) != getattr(ref_met, attr):
                d[attr] = (getattr(met, attr), getattr(ref_met, attr))
        if not _close(met.charge, ref_met.charge):
            d["charge"] = (met.charge, ref_met.charge)
        if d:
            met_diffs[ref_met.id] = d
    if met_diffs:
        diffs["metabolite attributes (built, reference)"] = met_diffs

    # Genes -----------------------------------------------------------------------------------
    gene_diffs = {
        g.id: (built.genes.get_by_id(g.id).name, g.name)
        for g in reference.genes
        if g.id in built.genes and built.genes.get_by_id(g.id).name != g.name
    }
    if gene_diffs:
        diffs["gene names (built, reference)"] = gene_diffs

    # Objective and growth --------------------------------------------------------------------
    built_obj = str(built.objective.expression)
    ref_obj = str(reference.objective.expression)
    if built_obj != ref_obj:
        diffs["objective (built, reference)"] = (built_obj, ref_obj)

    growth_diffs = {}
    for label, bounds in (growth_conditions or {}).items():
        rates = []
        for m in (built, reference):
            with m:
                for ex_id, lb in bounds.items():
                    m.reactions.get_by_id(ex_id).lower_bound = lb
                rates.append(m.slim_optimize(error_value=float("nan")))
        if not abs(rates[0] - rates[1]) <= 1e-6:
            growth_diffs[label] = tuple(rates)
    if growth_diffs:
        diffs["growth rate (built, reference)"] = growth_diffs

    return diffs


def summarize_diff(diffs: dict, max_items: int = 20) -> str:
    """Human-readable summary of a diff_models result, truncated for test failure messages."""
    lines = []
    for key, value in diffs.items():
        items = list(value.items()) if isinstance(value, dict) else list(value) if isinstance(value, list) else [value]
        lines.append(f"{key}: {len(items)}")
        for item in items[:max_items]:
            lines.append(f"    {item}")
        if len(items) > max_items:
            lines.append(f"    ... and {len(items) - max_items} more")
    return "\n".join(lines)
