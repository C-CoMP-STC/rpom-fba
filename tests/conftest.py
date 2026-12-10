import pytest
from cobra.io import read_sbml_model

from tests.testing_utils import TEST_MODEL


@pytest.fixture(scope="session")
def model():
    """The focal model, loaded once per test session.

    Shared across tests, so any test that changes the model must do so inside a
    `with model:` block (the model_building.validation functions already do).
    """
    return read_sbml_model(TEST_MODEL)


@pytest.fixture
def unsolved_model():
    """A freshly loaded copy of the focal model that has never been optimized.

    MACAW's loop test gives different results after any prior optimize() on the same model
    object (observed 12/09/2026: 36 vs 34 flagged reactions), and neither model.copy() nor
    rebuilding the solver resets this. Tests whose results depend on solver history use this
    fixture instead of the shared `model`.
    """
    return read_sbml_model(TEST_MODEL)
