# Experiment & Export SPEC

## Purpose

Fulfill the manifesto’s **Proof-output and plotting layer** and **Notebook and command-line interfaces** capabilities by exposing explicit benchmark commands, reproducible regression suites, stable tabular outputs, scientific plots, and side-effect-free notebook functions over immutable execution results.

## Scope

This module must own command-line experiment selection, explicit save behavior, notebook-facing orchestration functions, human-readable summaries, registered E0–E6 experiment definitions and thresholds, output-directory naming, versioned CSV schemas, audit text, and static Matplotlib proof figures.

### Non-goals

- Never implement forces, state updates, integrators, execution stepping, invariant formulas, or reference solver internals.
- Never run a benchmark, open a plot, create a directory, or write a file at import time.
- Never save benchmark artifacts during normal Tkinter startup.
- Never modify accepted state or thresholds while plotting or exporting.
- Never overwrite failed-branch evidence with a later successful run.
- Never reinterpret a registered experiment after inspecting its result.

## Inherited invariants

- Require explicit user action before benchmark files or plots are created.
- Preserve time-zero records and complete required error histories.
- Report accuracy against acceleration evaluations and runtime, never step count alone.
- Retain total energy, linear momentum, angular momentum, reversibility, minimum pair separation, maximum acceleration, and trajectory evidence together.
- Preserve failed experiment evidence and pre-registered thresholds.
- Keep imports Jupyter-safe and side-effect free.
- Keep candidate methods on identical deterministic initial states and physical durations through Execution & Diagnostics requests.
- Keep IAS15 and DOP853 identified as references, not production methods.

## Interfaces / contracts

### Command-line contract

- Expose explicit mutually coherent experiment flags for E0 through E6 and a normal comparison mode.
- Expose `--no-show` independently from explicit save behavior.
- Expose an optional output directory; specifying it must explicitly authorize output creation.
- Keep ordinary imports and normal Tkinter entry points outside benchmark execution.
- Return a nonzero process status when a requested registered audit fails or execution cannot complete.

### Notebook contract

- Expose one callable runner per registered experiment and reusable plotting/save functions that accept completed immutable result objects.
- Return structured results without printing, plotting, or saving unless the caller explicitly invokes those actions.
- Permit notebooks to display or further analyze returned NumPy arrays and records without rerunning physics.

### Experiment-definition contract

- Store each experiment’s scenarios, durations, timesteps or tolerances, sampling policy, reference settings, metrics, thresholds, and decision rule as reviewable constants or immutable definitions.
- Identify every experiment and refinement unambiguously, including E1.1, E1.2, E2.1, E4.0, E4.1, and E6.0.
- Preserve historical failed outputs and distinguish refinements in separate output directories.
- Never let plotting or export options alter a run request.

### CSV contract

- Write UTF-8 CSV with a header row, stable ordered field names, one logical record per row, and enough metadata to identify experiment, method, scenario, seed/hash, settings, physical time, and units policy.
- Serialize booleans, integers, finite floats, explicit non-finite markers, and strings consistently.
- Keep summary, invariant history, adaptive attempt history, reference timeline, and switch log in separate tables when their row grains differ.
- Version schemas or retain backward-compatible columns when fields change.

### Plot contract

- Generate Matplotlib figures from completed result data only.
- Label method, axes, physical time, error normalization, units policy, and logarithmic scales accurately.
- Use stable method colors across figures.
- Show registered target lines where they clarify PASS/FAIL.
- Preserve signed error in linear panels and use absolute error only on explicitly labeled logarithmic panels.
- Return figure objects to callers and save PNG only after explicit request.

### Output-directory contract

- Resolve one explicit output root and one stable experiment subdirectory.
- Create only the requested experiment directory and parent directories required for it.
- Use deterministic descriptive filenames that do not collide across distinct experiment/refinement identities.
- Report every written absolute path to command-line users.
- Never delete or clean previous results automatically.

## Dependencies

- Depend on Execution & Diagnostics for run results, audits, reference evidence, and registered metrics.
- Depend indirectly on Canonical Physics and Integrator Suite only through Execution & Diagnostics interfaces.
- Depend on Matplotlib, NumPy, and standard-library argparse, csv, pathlib, dataclasses, and text formatting.
- Serve command-line users, Jupyter users, regression verification, and roadmap evidence capture.
- Remain independent of Tkinter’s normal application startup.

## Tech stack (this module)

- Use Python 3.13 or newer.
- Use Matplotlib for static proof figures.
- Use standard-library `argparse`, `csv`, and `pathlib` for command-line and output behavior.
- Use NumPy for read-only numeric transformation needed by plots and summary reductions.
- Use no spreadsheet or database dependency for required artifacts.

## Requirements & behavior

1. Importing any experiment/export module must produce no output and no side effects.
2. Every registered experiment must be invocable headlessly from one documented command.
3. Every experiment runner must be independently callable from Jupyter.
4. Running without an explicit save request must create no CSV, PNG, audit, or directory.
5. `--no-show` must prevent interactive plot windows without disabling explicitly requested saving.
6. Explicit saving must write all proof outputs promised by the registered experiment card.
7. Summary tables must include method, accuracy, invariant, work, runtime, and final-time evidence applicable to the experiment.
8. Adaptive histories must include accepted and rejected attempts and enough information to reconstruct accepted-time progression.
9. Long-horizon figures must include complete sampled histories and fitted evidence, not final energy alone.
10. Close-encounter outputs must include separation, maximum acceleration, endpoint state error, outgoing-angle error, adaptive response, and switch evidence when applicable.
11. Reference outputs must identify solver, version, tolerance, evaluation count, and shared-force policy.
12. Every audit file must include overall result and every named check/value.
13. A failed audit must still save its complete evidence when saving was explicitly requested.
14. Refinement experiments must never overwrite original inconclusive or failed outputs.
15. Plot creation and CSV serialization must leave all source arrays and records unchanged.
16. Saved filenames and table schemas must be deterministic for one experiment identity.
17. Human-readable summaries must distinguish measured facts, threshold results, decisions, and limitations of claim.
18. The command-line parser must reject conflicting experiment selections and malformed numeric settings clearly.

## Edge cases & error handling

1. Reject an output path that exists as a file when a directory is required.
2. Report filesystem permission, invalid-path, and partial-write failures without deleting prior evidence.
3. Write no empty CSV silently; reject a requested table with no rows unless the schema explicitly permits it.
4. Preserve NaN or unavailable metrics with a documented representation rather than converting them to zero.
5. Close figures explicitly in headless mode after saving to avoid resource leaks.
6. Avoid duplicate legends and unreadable scales when one method has much larger error; preserve raw values even when visualization requires separate panels.
7. Reject result objects whose experiment identity or schema does not match the requested exporter.
8. Preserve existing output files unless explicit overwrite semantics are documented and requested.
9. Handle absent optional reference dependencies through Execution & Diagnostics and report the missing adapter requirement without affecting unrelated experiments.
10. Keep command-line failure status nonzero when an audit fails even after evidence saves successfully.

## Success criteria (executable)

1. An import-safety test imports every experiment/export module in a temporary directory and verifies no output, files, directories, plots, windows, or random-state changes.
2. A no-save test runs a short comparison and verifies the filesystem remains unchanged.
3. An explicit-save test verifies every promised file exists, is nonempty, and is reported with an absolute path.
4. A schema test validates header order and required metadata for summary, invariant, attempt, reference, and switch tables.
5. A round-trip test reads every saved CSV and reproduces key summary values within floating-point serialization precision.
6. A mutation test hashes result arrays before and after summary, plotting, and saving and verifies byte-for-byte equality.
7. A headless test runs every registered command with `--no-show` and verifies no interactive figure remains open.
8. A failure-preservation test deliberately fails an audit, verifies nonzero status, and confirms complete explicitly requested evidence remains saved.
9. A refinement-preservation test verifies E2/E2.1 and E4/E4.1 occupy distinct directories and retain both results.
10. A deterministic-output test repeats export from the same result and verifies identical CSV content and stable filenames, excluding intentionally recorded wall-clock metadata.
11. A plot-label audit verifies physical time, error definitions, log scales, target lines, and method colors for E1.1 through E6 figures.
12. The E0–E6 command suite reproduces the roadmap’s stored PASS/FAIL decisions and required proof-output inventory.

## Open questions

- Choose the schema versioning convention and whether metadata is repeated in CSV rows or placed in a companion machine-readable manifest.
- Choose overwrite behavior: explicit replacement, timestamped run directories, or refusal when an output already exists.
- Choose the stable saved-scenario and run-history interchange format; CSV remains required for tables, while nested metadata may need a companion format.
- Choose whether a single command may request multiple experiments sequentially or each process invocation must select exactly one.
- Choose packaging extras for validation (`SciPy`, `REBOUND`) and plotting (`Matplotlib`) while keeping the minimum Tkinter runtime clear.
