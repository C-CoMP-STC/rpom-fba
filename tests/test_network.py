"""Network-structure checks (mirroring the CheckCompartments, NetworkChecks, DeadEnds and
LogMACAW pipeline stages). Known issues are allowlisted in tests/known_issues/; see
tests/known_issues.py for how to regenerate the lists."""

from model_building import validation
from tests import known_issues


def test_compartment_tags(model):
    mismatches = validation.compartment_mismatches(model)
    assert not mismatches, "Compartment tag doesn't match stored compartment:\n" + "\n".join(
        f"  {m.metabolite}: tag [{m.tag}], compartment '{m.compartment}'" for m in mismatches)


def test_no_new_disconnected_reactions(model):
    known_issues.check("disconnected", validation.disconnected_reactions(model),
                       "outside the main network component")


def test_no_new_dead_ends(unsolved_model):
    results, _ = validation.macaw_dead_ends(unsolved_model)
    known_issues.check("dead_ends", validation.flagged_reactions(results, "dead_end_test"),
                       "flagged by the MACAW dead-end test")


def test_no_new_loops(unsolved_model):
    # Uses a never-optimized model: loop flags depend on solver history (see conftest.py)
    results, _ = validation.macaw_loops(unsolved_model)
    known_issues.check("loops", validation.flagged_reactions(results, "loop_test"),
                       "flagged by the MACAW loop test")
