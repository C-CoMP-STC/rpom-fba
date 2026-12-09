"""Allowlists of known model issues, so tests fail on *new* problems without requiring every
existing one to be fixed first.

Each allowlist is a JSON file in tests/known_issues/ listing reaction IDs. A test using an
allowlist fails if a reaction not on the list is flagged, and warns if a listed reaction is
no longer flagged (so it can be removed from the list).

To regenerate all allowlists from the current model (after reviewing that the changes are
expected!), run from the repo root:

    uv run python -m tests.known_issues
"""

import json
import warnings
from pathlib import Path

from cobra.io import read_sbml_model

from model_building import validation
from tests.testing_utils import TEST_MODEL

KNOWN_ISSUES_DIR = Path(__file__).parent / "known_issues"


def _path(name: str) -> Path:
    return KNOWN_ISSUES_DIR / f"{name}.json"


def load(name: str) -> set[str]:
    with open(_path(name)) as f:
        return set(json.load(f)["reactions"])


def save(name: str, reactions: set[str], description: str) -> None:
    KNOWN_ISSUES_DIR.mkdir(exist_ok=True)
    with open(_path(name), "w") as f:
        json.dump({"description": description, "reactions": sorted(reactions)}, f, indent=4)
        f.write("\n")


def check(name: str, found: set[str], what: str) -> None:
    """Assert that every reaction in `found` is on the `name` allowlist; warn about
    listed reactions that are no longer found."""
    known = load(name)

    resolved = known - found
    if resolved:
        warnings.warn(
            f"{len(resolved)} reaction(s) on the '{name}' allowlist are no longer {what}; "
            f"remove them from {_path(name).relative_to(Path.cwd())}: {', '.join(sorted(resolved))}")

    new = found - known
    assert not new, (
        f"{len(new)} new reaction(s) {what} (not on the '{name}' allowlist): {', '.join(sorted(new))}")


# Generators for each allowlist: name -> (description, function of model returning reaction IDs)
GENERATORS = {
    "dead_ends": (
        "Reactions flagged by the MACAW dead-end test (all exchanges open).",
        lambda m: validation.flagged_reactions(validation.macaw_dead_ends(m)[0], "dead_end_test")),
    "loops": (
        "Reactions flagged by the MACAW loop test.",
        lambda m: validation.flagged_reactions(validation.macaw_loops(m)[0], "loop_test")),
    "disconnected": (
        "Reactions outside the largest connected component of the reaction-metabolite network.",
        validation.disconnected_reactions),
}


def main():
    model = read_sbml_model(TEST_MODEL)
    for name, (description, generate) in GENERATORS.items():
        reactions = generate(model)
        old = load(name) if _path(name).exists() else set()
        save(name, reactions, description)
        print(f"{name}: {len(reactions)} reactions (+{len(reactions - old)}, -{len(old - reactions)})")


if __name__ == "__main__":
    main()
