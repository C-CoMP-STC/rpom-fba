# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project

A genome-scale metabolic model (GEM) of *Ruegeria pomeroyi* DSS-3, a marine heterotrophic bacterium, built with COBRApy. It started as an early-PhD project and has grown over a long time, so expect leftover code, stale notebooks and hardcoded paths. The author is now cleaning it up and trying to finish it. `scraps/` is gitignored scratch space.

## Environment and commands

Python 3.11 is managed with `uv` (`pyproject.toml` / `uv.lock`). Two dependencies come from git: `gem2cue` and `macaw` (MACAW is used for the dead-end, loop, dilution and duplicate tests).

All scripts use imports relative to the repo root (`from utils.cobra_utils import ...`, `from model_building.stages import ...`), and the paths inside them are relative to the root too. Run everything from the repo root, preferably as a module:

```bash
uv sync
uv run python -m model_building.model_factory                      # build with the default blueprint -> model/Rpom_05.{xml,json,xlsx}
uv run python -m model_building.model_factory <blueprint.json> -o model/<name>.xml
uv run pytest                                                      # tests load model/Rpom_05.xml (tests/testing_utils.py:TEST_MODEL)
uv run pytest -m "not slow"                                        # skip the rebuild-and-compare test
uv run pytest tests/test_sanity.py::test_growth
uv run python -m tests.known_issues                                # regenerate known-issue allowlists from the current model
uv run memote report snapshot model/Rpom_05.xml --filename out/memote.html
```

Most tests check the committed model `model/Rpom_05.xml`, using the session-scoped `model` fixture in `tests/conftest.py`. A test that changes the model must do so inside `with model:`. `tests/test_build_reproducibility.py` (marked `slow`) rebuilds the model from `Rpom_05_hwa.json` without the report-only stages and diffs it against the committed model (`tests/model_comparison.py`). If a change to the model is intended, rebuild and commit `model/Rpom_05.xml` in the same change.

MACAW's loop test gives different results after any earlier `optimize()` on the same model object. The MACAW tests therefore use the `unsolved_model` fixture, a fresh load, rather than the shared `model`. `tests/test_analyses.py` holds smoke tests for dFBA, CUE/BGE, uptake-rate fitting, growth-rate fitting and the OD calibration.

Validation logic lives in `model_building/validation.py` and is shared by the report-only pipeline stages (`SanityChecks`, `CheckCompartments`, `NetworkChecks`, `DeadEnds`, `LogMACAW`) and by the tests. Put new checks there, not inline in a stage. The MACAW dead-end and loop tests and the connectivity test compare against allowlists in `tests/known_issues/*.json`. They fail when a reaction not on the list is flagged, and warn when a listed reaction is no longer flagged. Regenerate the lists only after reviewing that the change is expected.

`tests/test_yield.py` and `tests/reaction_essentiality.py` are analysis scripts and are not collected by pytest. CI (`.github/workflows/ci.yml`) runs pytest; `.github/workflows/memote.yml` posts a report-only memote score on PRs.

Ruff runs as a pre-commit hook (`ruff check --fix`, core rules only, notebooks excluded; config in `pyproject.toml`). `ruff format` is not enabled yet. Install the hook with `uv run pre-commit install`.

## Model building pipeline (`model_building/`)

`model_factory.py` reads a JSON **blueprint** from `model_building/blueprints/`. A blueprint is an ordered dict of `StageName: params`. Each key is looked up in `STAGE_REGISTRY` (in `stages.py`, filled by the `@register_stage` decorator) and the stages run in order, each taking the model the previous stage returned. To add a stage, subclass `Stage`, implement `process(model, params) -> Model` and decorate it. The class name is the blueprint key. After the build, the factory writes SBML, JSON and an `.xlsx` with reaction, metabolite and gene sheets (`model_to_dfs` runs pFBA on glucose and acetate to fill the flux columns).

The main blueprint is `Rpom_05_hwa.json`: it starts from `base_model/Rpom_05.xml`, sets the "hwa" biomass objective and the L1 minimal medium, then applies the manual edits and BioCyc updates. The flux sanity checks use `EX_glc`, `EX_ac` and the `Rpom_hwa_biomass` objective.

### Required build sequence (a quirk of the pipeline)
1. Build with `model_building/blueprints/Rpom_05_hwa__no_biocyc.json`, which leaves out the `BioCycUpdates` stage.
2. Regenerate the BioCyc template: `uv run python -m model_building.biocyc_update_pipeline.transform.build_templates`. This reads `model/Rpom_05.xml` (the step-1 output) and the cached BioCyc pickles in `biocyc_update_pipeline/data/`, then writes `biocyc_update_pipeline/templates/template.xlsx`.
3. Build again with `Rpom_05_hwa.json`, which includes `BioCycUpdates` and reads that template.
4. Check the result: sanity-check output, tests, reaction and gene counts.

Both builds write to `model/Rpom_05.xml` by default, so step 3 overwrites step 1. `biocyc_update_pipeline/extract/get_biocyc_data.py` downloads fresh BioCyc data, which needs a BioCyc login (`utils/biocyc.get_session`). It is normally not rerun, because the pickles are cached. BioCyc data comes from two databases: `RUEGERIA_POMEROYI_DSS3` (DB1) and `GCF_000011965` (DB2).

### Manual curation files
The stages take lists of glob patterns pointing at JSON files:
- `reactions/add/*.json` (AddReactions) and `reactions/corrections/*.json` (ModifyReactions): lists of reaction dicts (`id`, `name`, `subsystem`, `metabolites`, `lower_bound`, `upper_bound`, `gene_reaction_rule`). `metabolites` can be a dict `{met_id: coeff}` or a reaction string such as `"A[c] + B[c] <=> C[c]"`. **Bare strings in these lists are treated as comments** and skipped. ModifyReactions only changes the fields you give it.
- `reactions/remove/*.json` (RemoveReactions) and `metabolites/remove/*.json`: plain lists of IDs. They can't hold comments.
- **The reasons behind curation decisions go in the `README` in each `reactions/{add,remove,corrections}/` folder.** It is organised by JSON filename and holds the literature, BLAST and database evidence. When you add, remove or correct a reaction, add an entry to the matching README.
- Setting a GPR manually marks it `notes["Gene Source"] = "manual"`. `BioCycUpdates` clears every GPR that is not manual and rebuilds it from the template, so a GPR fix only survives if it is made this way.

ID conventions: reaction and metabolite IDs are BioCyc/MetaCyc style (e.g. `PYRUVDEH-RXN`, `GLC[e]`), with the compartment in the metabolite ID's brackets. Boundary reactions must start with `EX_`, `DM_` or `SK_`; `tests/test_nomenclature.py` checks this.

## Other directories
- `base_model/`: the original `.mat` models (`Rpom_0` … `Rpom_06`) and `mat_to_sbml.py`, which converts them to SBML. Everything downstream builds on `Rpom_05`.
- `model/`: built models. `Rpom_05.xml` is the focal model used by the tests, notebooks and analyses.
- `data/`: raw and cleaned experimental data (drawdown and growth curves from Schroer et al. 2023; CUE, transcriptomics and proteomics from Cooper et al., in prep). `data/cleaning/` holds the cleaning scripts and `data/media/` the medium definitions.
- `parameters/`: fits of growth rates, logistic growth, uptake kinetics (Michaelis–Menten) and the OD-to-cell-density calibration. The outputs are JSON files used by `experiments/` and the tests.
- `experiments/`: dFBA and carbon-use efficiency (CUE) analyses. The author describes this directory as over-engineered.
  - `fast_dFBA.py`: `dFBA()` with `ConstantBounds` works. Its listeners (the per-step CUE/BGE/shadow-price/growth recorders) are currently broken: the module-level `bound_and_optimize` calls an undefined `bound`.
  - `carbon_efficiency.py`: computes CUE and BGE for one FBA solution. It uses gem2cue's lower-level functions, because `get_c_ex_rxn_fluxes` on the pinned `remove-classes` branch (`a2c13cf`) is broken. Biomass carbon (about 33.15 mmol C/gDCW) comes from expanding the lumped biomass pseudo-metabolites (`PROTEIN[c]`, ...), which have no formula.
- `utils/`: shared helpers. `cobra_utils.py` has `get_or_create_exchange` and `set_active_bound`; there are also BioCyc API helpers, network conversion, Escher maps, and `pint` units (`utils/units.u`).
- `notebooks/`, `figures/`, `multiscale/`: exploratory Jupyter and marimo notebooks. Many are stale and depend on hardcoded model paths.
