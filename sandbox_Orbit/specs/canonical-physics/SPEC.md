# Canonical Physics SPEC

## Purpose

Fulfill the manifesto’s **Canonical state and force model** and **Deterministic scenario generation** capabilities by defining the single authoritative `(N, 6)` state vector, mass validation, softened Newtonian acceleration, complete state derivative, observational invariant diagnostics, seeded systems, and named benchmark initial conditions used by every integrator, runner, reference adapter, notebook, and presentation surface.

## Scope

This module must own:

- The canonical state vector and mass-vector contracts.
- Position and velocity column definitions.
- Global gravitational constant and softening-length configuration.
- Input validation and defensive copying at ownership boundaries.
- Complete-system softened gravitational acceleration.
- The complete state derivative for first-order ODE integrators.
- Kinetic energy, softened gravitational potential energy, total energy, linear momentum, angular momentum, and minimum pair separation.
- A maximum-acceleration diagnostic derived from the canonical force.
- Seeded random systems and named deterministic benchmark initial conditions.
- Canonical scenario identifiers, masses, state vectors, and initial-state hashes.

### Non-goals

- Never advance a state vector through time.
- Never implement Euler, RK4, Velocity Verlet, modified midpoint, Richardson extrapolation, or GBS.
- Never select tolerances, timesteps, output times, or integration methods.
- Never own accepted/rejected macro-steps, acceleration-evaluation counters, runtime measurement, plots, CSV files, command-line parsing, Jupyter behavior, or Tkinter widgets.
- Never implement collisions, mergers, relativistic corrections, non-gravitational forces, boundaries, or automatic method switching.
- Never import Tkinter, Matplotlib, SciPy, or REBOUND.

## Inherited invariants

- Keep one authoritative canonical state vector. Display objects must mirror it and must never become an independent source of physical truth.
- Use the same gravitational model, floating-point precision, and invariant calculations for every method comparison.
- Keep physics calculations independent of Tkinter drawing and wall-clock frame timing.
- Keep diagnostics observational: calculating a diagnostic must never mutate accepted state, masses, or caller-owned arrays.
- Count one complete call to the acceleration interface as one acceleration evaluation outside this module; never hide additional force calls inside a diagnostic result.
- Scale no position or velocity errors here. The Diagnostics and Validation module owns scaled trajectory error.
- Measure total energy, linear momentum, angular momentum, minimum pair separation, and maximum acceleration from the same accepted state.
- Use softened distance consistently in acceleration and gravitational potential energy while reporting minimum pair separation as physical, unsoftened center-to-center distance.
- Reject invalid shapes, non-finite values, and non-positive masses at explicit ownership boundaries.
- Return deterministic NumPy results for identical input arrays and constants on one machine.

## Interfaces / contracts

### Canonical state vector

- Accept a two-dimensional floating-point NumPy-compatible array with shape `(N, 6)`.
- Require `N >= 2`.
- Interpret each row exactly as `[x, y, z, vx, vy, vz]`.
- Define `POSITION` as columns `0:3` and `VELOCITY` as columns `3:6`.
- Preserve body ordering in every returned body-indexed array.
- Represent all positions, velocities, accelerations, energies, momenta, and masses in one internally consistent simulation-unit system.

### Mass vector

- Accept a one-dimensional floating-point NumPy-compatible array with shape `(N,)`.
- Require one finite, strictly positive mass per state-vector row.
- Treat masses as constant inputs; never mutate them.

### Validation contract

- Expose a validation operation that returns canonical floating-point array views or arrays for a state vector and mass vector.
- Reject a state vector whose rank or width differs from `(N, 6)`.
- Reject a mass vector whose length differs from `N`.
- Reject `N < 2`.
- Expose a copy operation for external ownership boundaries that produces independent state and mass arrays.
- Reject an initial-state container that is not exactly a `(state vector, mass vector)` pair.

### Acceleration contract

- Consume positions with shape `(N, 3)` and masses with shape `(N,)`.
- Produce accelerations with shape `(N, 3)` in the same body order.
- Compute, for each ordered pair `i != j`, the displacement `r_j - r_i` and contribution `G * m_j * (r_j - r_i) / (|r_j-r_i|^2 + softening^2)^(3/2)`.
- Exclude self-interaction exactly.
- Evaluate all bodies from the same input positions; never mix accepted and temporary states.
- Never mutate positions or masses.

### State-derivative contract

- Consume one canonical state vector and mass vector.
- Produce a new array with shape `(N, 6)`.
- Set derivative position columns equal to input velocity columns.
- Set derivative velocity columns equal to the acceleration contract evaluated from input position columns.
- Never mutate the input state vector or masses.

### Diagnostics contract

- Consume one canonical state vector and mass vector.
- Produce kinetic energy, softened gravitational potential energy, total energy, linear momentum with shape `(3,)`, angular momentum with shape `(3,)`, physical minimum pair separation, and maximum acceleration.
- Compute kinetic energy as the bodywise sum of `0.5 * mass * |velocity|^2`.
- Count each unordered body pair exactly once in potential energy.
- Compute potential energy with denominator `sqrt(physical_distance^2 + softening^2)`.
- Compute total energy as kinetic energy plus potential energy.
- Compute linear momentum as the bodywise sum of `mass * velocity`.
- Compute angular momentum about the coordinate origin as the bodywise sum of `mass * cross(position, velocity)`.
- Compute minimum pair separation from physical distance without softening.
- Compute maximum acceleration as the largest Euclidean acceleration magnitude returned by the acceleration contract.
- Permit a caller-supplied, validated unordered-pair index cache as an optimization; cached indices must not change results.

### Constants contract

- Expose one gravitational constant `G` and one softening length `SOFTENING` to all consumers.
- Require `G > 0` and `SOFTENING > 0` for the production model defined by this manifesto.
- Never permit an integrator or diagnostic caller to override one constant without applying the same value to force and potential-energy calculations.

### Deterministic scenario contract

- Consume an explicit integer seed and positive body count for a seeded random system.
- Produce an independent `(state vector, mass vector)` pair satisfying every canonical validation rule.
- Expose named deterministic benchmark scenarios with stable identifiers and documented physical intent.
- Produce a SHA-256 initial-state hash from a canonical byte representation of state and masses.
- Reproduce identical state, masses, and hash from identical scenario inputs on one machine.
- Isolate random-number state so scenario generation never changes unrelated module-level random behavior.
- Never advance the generated state or attach integrator settings to the physical initial condition.

## Dependencies

- Depend only on NumPy and Python mathematical, hashing, random-generation, dataclass, or typing facilities.
- Depend on no project module that owns integration, execution, diagnostics aggregation, plotting, exporting, scenarios, references, command-line behavior, notebooks, or Tkinter.
- Keep deterministic scenario generation as an outward-facing sub-capability that depends only on the canonical state contract within this module.
- Serve as an inward dependency of Fixed-step Teaching Integrators, Structure-preserving Integrator, Adaptive GBS Integrator, Common Execution and Sampling, Diagnostics and Validation, Reference Adapters, and Tkinter Presentation Layer.

## Tech stack (this module)

- Use Python 3.13-or-newer language features supported by the project runtime.
- Use NumPy `float64` arrays as the canonical numerical representation.
- Use vectorized NumPy operations for direct all-pairs acceleration and invariant calculations.
- Use a documented deterministic NumPy or Python pseudorandom generator strategy for seeded scenarios.
- Use standard Python exceptions with stable, human-readable messages for contract violations.
- Use no optional dependency.

## Requirements & behavior

1. The module must define the canonical state width as six and must expose position and velocity slices once.
2. Validation must preserve valid body ordering and numerical values while normalizing inputs to floating-point NumPy arrays.
3. Ownership-boundary copying must prevent an integrator from changing a caller’s initial state or masses through aliasing.
4. Acceleration must implement the shared softened Newtonian force for every body simultaneously.
5. Pairwise internal forces must preserve center-of-mass acceleration to roundoff for a closed system.
6. Acceleration must remain finite at zero physical separation because the production softening length is positive.
7. Potential energy must use the same `G`, masses, and softening length as acceleration.
8. State derivative must represent the complete N-body right-hand side and must be valid at temporary RK4, modified-midpoint, and GBS states.
9. Diagnostics must return values from one coherent input state and must perform no time update.
10. Repeated diagnostics on the same arrays must return identical values and leave the input bytes unchanged.
11. Minimum pair separation must report zero for coincident bodies even though force and potential energy remain softened and finite.
12. Maximum acceleration must use the canonical acceleration interface and must not implement a second force formula.
13. Every scalar diagnostic must be returned as a finite Python or NumPy floating-point value for every valid finite state within floating-point range.
14. Linear momentum and angular momentum must retain all three spatial components, including zero-valued components in planar runs.
15. Pair indexing must exclude the diagonal and must count each unordered pair exactly once for pair diagnostics.
16. This module must remain import-safe and must perform no simulation, printing, plotting, file creation, random generation, or GUI startup at import time.
17. Public contracts must document shapes, mutation behavior, units policy, and whether physical or softened distance is returned.
18. Seeded scenario generation must require an explicit seed and must return independent arrays on every call.
19. Named benchmark scenarios must remain stable regression fixtures and must never be changed silently to improve a method result.
20. Initial-state hashing must include shape, ordered state values, and ordered masses in a canonical representation.

## Edge cases & error handling

1. Reject an empty state vector and a one-body state vector because project diagnostics require at least one pair.
2. Reject state widths other than six, including transposed `(6, N)` input.
3. Reject scalar, multidimensional, missing, or mismatched mass arrays.
4. Reject NaN and positive or negative infinity in state or masses at ownership boundaries.
5. Reject zero and negative masses.
6. Preserve finite softened acceleration and potential energy for coincident positions.
7. Preserve exact zero net acceleration for equal masses at identical positions under the symmetric softened formula.
8. Return physical minimum pair separation as zero for coincident bodies.
9. Avoid division by zero in downstream relative errors by leaving normalization policy to Diagnostics and Validation.
10. Allow very large finite values to follow NumPy floating-point behavior; raise or fail validation when a produced canonical result becomes non-finite in a validated production check.
11. Reject invalid caller-supplied pair indices that are out of range, self-pairs, duplicated unordered pairs, or inconsistent with `N`.
12. Never repair malformed state silently by truncating columns, adding bodies, broadcasting masses, replacing non-finite values, or taking absolute mass.
13. Reject non-integer seeds, non-positive body counts, and unknown named scenario identifiers with clear errors.
14. Preserve the caller's and process-wide random-generator state when using any shared random facility.

## Success criteria (executable)

1. A shape-contract test accepts `(2, 6)` and `(25, 6)` state vectors with matching masses and rejects every malformed case listed under Edge cases.
2. A mutation test hashes state and masses before and after acceleration, state derivative, and diagnostics and verifies byte-for-byte equality.
3. A two-body symmetry test verifies equal-and-opposite mass-weighted accelerations and center-of-mass acceleration norm at most `1e-12`.
4. A hand-calculated softened two-body test verifies acceleration and potential energy to relative error at most `1e-12`.
5. A coincident-body test verifies finite acceleration, finite potential energy, and physical minimum pair separation equal to zero.
6. A derivative-layout test verifies derivative position columns equal velocity columns and derivative velocity columns equal the acceleration result exactly.
7. A conservation-definition test verifies kinetic energy, total energy, linear momentum, and angular momentum against hand-calculated two-body values to relative error at most `1e-12` where the analytic value is nonzero and absolute error at most `1e-12` where it is zero.
8. A pair-counting test compares vectorized potential energy and minimum separation with an independent double loop over unordered pairs on seeded systems from `N=2` through `N=25`.
9. A deterministic-repeat test invokes every public calculation twice on identical inputs and verifies identical returned arrays and scalars on one machine.
10. An import-safety test imports the module in an empty temporary working directory and verifies no window, output text, random-state change, or file creation.
11. A shared-model integration test runs Euler, RK4, Velocity Verlet, and GBS through injected canonical force/derivative contracts and verifies that no method owns a divergent force or potential-energy formula.
12. The existing E0 through E6 regression suite must continue to pass after this module becomes the production physics dependency.
13. A scenario-repeat test verifies identical state bytes, masses, and SHA-256 hash for repeated identical seed/body-count inputs.
14. A random-isolation test verifies scenario generation does not change unrelated global random-generator state.
15. A named-scenario fixture test verifies stable hashes and analytic initial invariants for every production preset.

## Open questions

- Decide whether project-wide constants remain module-level immutable values or move into an explicit immutable physics-configuration object while preserving one shared value per run.
- Decide the stable return type for the diagnostics contract: an immutable dataclass with named fields or a documented fixed tuple. The selected type must remain side-effect free and serialization-friendly.
- Decide whether validated pair-index caches are public inputs or private execution-layer optimizations.
- Decide whether unit metadata remains documented only or becomes an explicit saved-scenario field. The numerical core must remain unit-system agnostic either way.
- Choose the final production names and parameters for the regular orbit, eccentric orbit, periodic three-body, seeded many-body, and close-encounter presets without changing their validated physical definitions.
