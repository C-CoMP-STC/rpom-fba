"""Basic physiological sanity checks (mirrors the SanityChecks pipeline stage)."""

import pytest

from model_building import validation


@pytest.mark.parametrize("condition", validation.GROWTH_CONDITIONS)
def test_growth(model, condition):
    rate = validation.growth_rate(model, validation.GROWTH_CONDITIONS[condition])
    assert rate > validation.FLUX_TOL, f"No growth on {condition} (rate = {rate})"


@pytest.mark.parametrize("check", validation.CARBON_FREE_CHECKS)
def test_no_carbon_free_production(model, check):
    flux, nonzero = validation.carbon_free_flux(model, check)
    active = "\n".join(
        f"  {rxn_id}: {v:.3g}  ({model.reactions.get_by_id(rxn_id).reaction})"
        for rxn_id, v in nonzero.items() if rxn_id in model.reactions)
    assert flux <= validation.FLUX_TOL, (
        f"{check} is possible without a carbon source (flux = {flux:.3g}). Active reactions:\n{active}")
