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
