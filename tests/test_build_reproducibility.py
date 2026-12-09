"""Regression test: rebuilding the model from its blueprint must reproduce the committed model.

This is the safety net for refactoring the pipeline and deleting files: any change in the
built model's reactions, metabolites, genes, bounds, GPRs, objective, or growth shows up here.
If a change to the model is intended, rebuild and commit model/Rpom_05.xml along with it.
"""

import json
from pathlib import Path

import pytest
from cobra.io import read_sbml_model

from model_building import validation
from model_building.stages import StandardizeGenes
from tests.model_comparison import build_model, diff_models, summarize_diff
from tests.testing_utils import TEST_MODEL

BLUEPRINT = "model_building/blueprints/Rpom_05_hwa.json"


def _missing_inputs():
    """Input files the blueprint needs that aren't present (e.g. untracked files)."""
    with open(BLUEPRINT) as f:
        config = json.load(f)
    missing = []
    if "StandardizeGenes" in config:
        params = config["StandardizeGenes"] or {}
        gene_table = params.get("gene_table", StandardizeGenes.DEFAULT["gene_table"])
        if not Path(gene_table).exists():
            missing.append(gene_table)
    return missing


@pytest.mark.slow
@pytest.mark.skipif(bool(_missing_inputs()), reason=f"Missing pipeline inputs: {_missing_inputs()}")
def test_build_reproduces_committed_model():
    built = build_model(BLUEPRINT)
    reference = read_sbml_model(TEST_MODEL)

    diffs = diff_models(built, reference, growth_conditions=validation.GROWTH_CONDITIONS)
    assert not diffs, (
        f"Model built from {BLUEPRINT} differs from {TEST_MODEL}:\n{summarize_diff(diffs)}")
