# N-Body Simulation Manifesto

## Purpose & the problem

Build an understandable, visual N-body simulator centered on adaptive polynomial Gragg–Bulirsch–Stoer integration. The simulator must let learners and experimenters see how numerical choices affect trajectories, energy, momentum, angular momentum, close encounters, error estimates, and computational work. It must separate numerical truth from presentation timing and must never imply that a visually plausible orbit or a flat energy curve alone proves an accurate solution.

The project must remain an understandable, visual N-body simulator in which numerical behavior can be inspected rather than hidden. Every candidate integrator must use the same gravitational model, deterministic initial conditions, floating-point precision, and invariant calculations. Physics updates must remain separate from Tkinter drawing so interface timing never changes the numerical trajectory. Experiments must report accuracy against computational work, measured primarily by acceleration evaluations, because each direct N-body acceleration evaluation costs approximately O(N²). No method may be selected solely because its total-energy curve looks flatter; trajectory error, linear momentum, angular momentum, reversibility, close-encounter behavior, and runtime must also be measured. Production coding remains out of scope until the research-phase exit conditions are met.

The research-phase exit conditions are met. Production work now implements the measured numerical policy without reopening settled method comparisons.

## Core users & concrete use cases

- Learners inspect Euler, RK4, Velocity Verlet, modified midpoint, Richardson extrapolation, and GBS as distinct numerical ideas sharing one physical model.
- Experimenters run deterministic N-body scenarios, reproduce an initial state from a seed, and compare methods at a common physical duration.
- Users studying close encounters run adaptive GBS with visible accepted and rejected macro-steps, selected extrapolation order, tolerance, and work.
- Users studying regular long-horizon Hamiltonian motion run fixed-step Velocity Verlet and inspect bounded invariant error, phase behavior, and reversibility.
- Notebook users run the same physics and integrators headlessly and receive machine-readable state, invariant, and work histories.
- Tkinter users animate accepted states without allowing frame timing, drawing frequency, or plotting to change the numerical trajectory.

## Project-level measurable success criteria

1. Repeating a deterministic scenario with the same seed and settings produces the same initial-state hash, accepted state history, and diagnostics on one machine.
2. Every production integrator uses one canonical `(N, 6)` state vector and the same softened gravitational acceleration and potential-energy definitions.
3. Headless runs record time zero before the first update and report total energy, linear momentum, angular momentum, minimum pair separation, maximum acceleration, runtime, and acceleration evaluations.
4. Classical RK4 demonstrates measured global order from 3.5 through 4.5 on the deterministic convergence suite and performs four complete right-hand-side evaluations per fixed step.
5. Velocity Verlet demonstrates measured global order from 1.7 through 2.3, decreasing or roundoff-limited forward/reverse error, and bounded long-horizon energy under the registered E5 criteria.
6. GBS accepts only macro-steps with scaled local-error norm at most one, leaves accepted state unchanged after rejection, keeps all accepted states finite, and lands on the requested final time within `1e-12`.
7. On the registered close encounter, production GBS at tolerance `1e-10` reproduces scaled endpoint state, outgoing relative-velocity angle, and maximum relative energy error within `1e-8` of the validated reference behavior.
8. Plot sampling, CSV sampling, animation frame rate, and window redraws produce bitwise-identical final states when numerical settings are unchanged.
9. Every comparison reports error against acceleration evaluations and runtime; no result ranks methods from step count alone.
10. Automated regression checks retain the resolved E0 through E6 evidence and fail when force-law consistency, exact final time, finite-state, convergence-order, or registered accuracy gates regress.

## Scope boundaries

### In scope

- A shared softened Newtonian N-body model with canonical state vectors.
- Headless deterministic runners and a Tkinter presentation layer.
- Semi-implicit Euler as a simple baseline, classical RK4 as the high-order teaching baseline, fixed-step Velocity Verlet as the regular long-horizon method, and adaptive polynomial GBS as the primary high-accuracy and close-encounter method.
- Richardson and modified-midpoint demonstrations that expose the construction of GBS.
- Energy, momentum, angular momentum, trajectory, phase, reversibility, close-encounter, runtime, and acceleration-evaluation diagnostics.
- CSV and PNG proof outputs created only by explicit benchmark commands.
- Jupyter-friendly functions that return data without opening Tkinter or writing files implicitly.

### Non-goals

- Do not implement automatic switching between Velocity Verlet and GBS. The registered hybrid failed its trajectory, energy, and switching thresholds.
- Do not claim exact discrete energy preservation. The conditional energy-preserving branch was not triggered.
- Do not use IAS15 as the production solver. It remains an independent modern reference implementation.
- Do not rank a method from total-energy error alone.
- Do not couple physics steps to Tkinter callbacks, redraw frequency, or wall-clock frame timing.
- Do not add collisions, mergers, relativistic corrections, non-gravitational forces, GPU acceleration, distributed execution, or machine-learned dynamics to the initial production scope.
- Do not silently tune tolerances, timesteps, controller coefficients, switching rules, or benchmarks after observing comparison results.

## Capability/module map

### Canonical state and force model

Own the `(N, 6)` state vector, mass vector validation, position and velocity slices, softened gravitational acceleration, and energy/momentum diagnostics. Do not own an integration method, GUI behavior, plotting, or file output. Every integrator and diagnostic capability depends inward on this module; this module depends only on NumPy and mathematical constants.

### Deterministic scenario generation

Own seeded random systems and named deterministic benchmark initial conditions, including masses and initial state hashes. Do not advance state or calculate method-specific results. Headless execution, validation, notebooks, and Tkinter reset behavior depend on it; it depends on the canonical state contract.

### Fixed-step teaching integrators

Own semi-implicit Euler and classical RK4 state updates. RK4 owns complete temporary stage states and the weighted `k1`–`k4` combination. These integrators do not own force-law formulas, diagnostics, output sampling, or GUI timing. They depend on the canonical derivative and are consumed by the common runner, validation suite, notebooks, and method-selection UI.

### Structure-preserving integrator

Own fixed-step Velocity Verlet, including the kick-drift-kick update and a reusable accepted-state acceleration cache. It must invalidate the cache after reset or external state replacement. It does not own adaptive timestep selection or close-encounter switching. It depends on the canonical acceleration function and is consumed by long-horizon runs, comparisons, notebooks, and Tkinter.

### Extrapolation foundations

Own the standalone Richardson demonstration, modified-midpoint recurrence, endpoint smoothing, even substep sequence, and polynomial extrapolation table. It does not accept or reject production macro-steps. GBS depends on this capability; teaching experiments and validation inspect it directly.

### Adaptive GBS integrator

Own transactional macro-step attempts, component-scaled error estimation, rejection, accepted order, next-step selection, exact final-time landing, and derivative-evaluation accounting. The solver must expose accepted/rejected macro-steps, extrapolation order, and measured error rather than hiding adaptivity. It does not own the N-body force, benchmark policy, GUI drawing, or reference solver. It depends on the canonical derivative and extrapolation foundations and is consumed by headless execution, close-encounter runs, notebooks, diagnostics, and Tkinter.

### Common execution and sampling

Own independent state copies, fixed physical end time, numerical stepping, accepted-state sampling, progress reporting, and structured run results. Output sampling must observe accepted state without mutating it. It does not implement forces, integrators, plots, or widgets. It depends on scenario generation, canonical diagnostics, and an injected integrator; comparison, export, notebook, and GUI adapters depend on it.

### Diagnostics and validation

Own invariant histories, scaled position and velocity errors, trajectory and phase error, reversibility checks, close-encounter measurements, convergence-order estimates, reference comparisons, and registered PASS/FAIL audits. It does not alter accepted state or choose post-result thresholds. It depends on canonical diagnostics and common run results; release decisions and proof-output generation depend on it.

### Reference adapters

Own isolated adapters for SciPy DOP853 and REBOUND IAS15 used only to validate deterministic benchmarks. Each adapter must use the shared physical force or explicitly verify force equivalence and must count shared-force callbacks separately from solver steps. It does not participate in interactive production stepping. It depends on the canonical force model and feeds validation only.

### Proof-output and plotting layer

Own explicit CSV serialization, energy and invariant curves, error-versus-work plots, and registered output directories. It must write files only after an explicit benchmark or save request. It does not run physics or define numerical thresholds. It depends on immutable run and audit results.

### Tkinter presentation layer

Own controls, canvas drawing, status text, method selection, seeded reset, pause/resume scheduling, and embedded energy diagrams. It advances physics through the selected production integrator and renders accepted states. It does not calculate gravitational forces, duplicate integrator equations, run benchmark sweeps, or create benchmark files at startup. It depends on scenario generation, common execution contracts, diagnostics, and the selected integrator.

### Notebook and command-line interfaces

Own side-effect-free imports, documented runner functions, explicit benchmark commands, and human-readable summaries. They do not duplicate numerical methods. They depend on common execution, validation, and proof-output capabilities.

Dependency direction is one way: presentation and interfaces depend on execution and diagnostics; execution depends on integrator contracts; integrators depend on the canonical state and force model. The canonical state and force model never depend on Tkinter, plotting, files, notebooks, command-line parsing, or a particular integrator.

## Cross-cutting invariants & principles

- Keep one authoritative canonical state vector. Display objects mirror it and never become an independent source of physical truth.
- Use the same gravitational model, deterministic initial conditions, floating-point precision, and invariant calculations for every method comparison.
- Keep physics updates separate from Tkinter drawing so interface timing never changes the numerical trajectory.
- Record energy at time zero before the first physics step.
- Compare methods over the same physical duration and at common diagnostic times.
- Count complete-system acceleration evaluations as the primary work metric and record runtime as a secondary machine-dependent metric.
- Keep diagnostics observational: calculating, sampling, plotting, or exporting a diagnostic must not mutate accepted state.
- Keep rejected GBS attempts transactional: rejected work must not change accepted time, accepted state, or reusable cache state.
- Scale position and velocity errors separately before combining them, because they have different physical units.
- Measure total energy, linear momentum, angular momentum, reversibility, minimum pair separation, maximum acceleration, and trajectory error together.
- Preserve complete error-versus-time histories; do not infer long-horizon quality from a final value alone.
- Use fixed-step Velocity Verlet for regular long-horizon systems and adaptive GBS for close encounters and high-accuracy finite horizons. Expose this choice to the user; do not switch methods automatically.
- Keep RK4 as a transparent learning and comparison method, not as the selected long-horizon or close-encounter production method.
- Keep IAS15 and DOP853 outside production paths as independent references.
- Require explicit user action before benchmark files or plots are created. Normal simulator startup may display embedded live energy diagrams but must not create benchmark artifacts.
- Preserve failed experiment evidence and pre-registered thresholds. Do not rewrite history after a method fails.

## Key decisions with rationale

### Adaptive GBS is the close-encounter and high-accuracy method

GBS crossed the registered 100-period trajectory and energy targets with approximately `17.84x` fewer force evaluations than the first qualifying RK4 run. On the validated close encounter, it passed the `1e-8` endpoint, angle, and energy limits in 1,583 force evaluations. Its rejection and step-contraction behavior directly exposes close-encounter resolution.

### Velocity Verlet is the regular long-horizon method

At matched work over 10,000 orbital periods, Velocity Verlet retained a bounded energy-error envelope and near-roundoff 100-period reversibility while GBS and RK4 showed statistically significant secular energy drift. This decision concerns regular Hamiltonian structure, not universal endpoint accuracy.

### Automatic Verlet/GBS switching is excluded

The registered hybrid used less work but failed the endpoint, scattering-angle, energy, and switch-discontinuity limits by several orders of magnitude. Production exposes an explicit method choice and does not tune the failed switch rule after the result.

### RK4 remains a teaching baseline

RK4 supplies a clear fourth-order staged method and a validated accuracy comparator. It is retained for learning and regression testing without displacing GBS or Velocity Verlet in their measured roles.

### IAS15 and DOP853 remain reference solvers

Independent modern methods strengthen validation while keeping project behavior understandable and controlled by the project’s own integrators. They do not become silent runtime dependencies of the Tkinter simulator.

### Exact-energy integration remains outside scope

Exact discrete energy was not established as a hard requirement, and energy alone is insufficient evidence of trajectory quality. The implicit energy-preserving experiment remains optional future research.

### Build-phase open questions

- Choose the final control layout and terminology for explicit GBS, Velocity Verlet, RK4, and Euler selection.
- Choose the stable versioned schema for saved scenarios and run histories.
- Choose default presets for a regular orbit, eccentric orbit, periodic three-body case, seeded many-body case, and close encounter.
- Choose a packaging approach that keeps optional SciPy and REBOUND reference dependencies outside the minimum Tkinter runtime.

## Glossary

- **state vector** — all body positions and velocities at one simulation time.
- **acceleration evaluation** — one evaluation of the N-body gravitational right-hand side for the complete state vector.
- **physics step** — one accepted advance of the state vector.
- **macro-step** — the interval H over which an adaptive or extrapolation method attempts one physics step.
- **substep** — an internal step h = H/n used inside a macro-step.
- **invariant** — a quantity the continuous isolated system conserves: total energy, linear momentum, angular momentum, and center-of-mass motion.
- **relative energy error** — |E(t) - E(0)| / max(|E(0)|, tiny).
- **trajectory error** — normed state-vector difference from an independently computed reference trajectory at matched times.
- **convergence order** — the measured slope relating global error to step size on a log-log plot.
- **Runge–Kutta method** — a one-step method that combines multiple right-hand-side stages to obtain a higher-order state update.
- **Richardson extrapolation** — combination of solutions computed at different step sizes to cancel leading powers in their discretization error.
- **modified midpoint method** — a symmetric second-order recurrence whose fixed-macro-step error expansion is dominated by even powers of substep size.
- **Gragg–Bulirsch–Stoer method** — modified midpoint sequences combined with extrapolation, error estimation, and adaptive macro-step/order selection; abbreviated **GBS**.
- **symplectic method** — a method that preserves the Hamiltonian phase-space geometry and normally exhibits bounded rather than secular long-term energy error.
- **close encounter** — an interval in which pairwise separation becomes small enough that acceleration changes on a timescale shorter than the ordinary physics step.
- **reference trajectory** — a trajectory computed independently at substantially tighter tolerance or higher precision for benchmark comparison only.

## Tech stack

- Python 3.13 or newer for the production and validation code.
- NumPy for canonical state-vector calculations.
- Tkinter for the desktop presentation layer.
- Matplotlib for embedded and saved scientific plots.
- Python standard-library `dataclasses`, `argparse`, `csv`, `pathlib`, `random`, `math`, and timing facilities.
- SciPy DOP853 and REBOUND IAS15 as optional validation dependencies, not minimum production-runtime dependencies.
- Jupyter as an optional interactive analysis surface using the same import-safe runner functions.

## Provenance

This manifesto locks in terminal branch **M-GBS — High-accuracy adaptive simulator**, expanded by D5’s resolved **M-SYM** role for regular long-horizon systems. The path is supported by:

- E0: deterministic benchmark and invariant audit.
- E1 and E1.1: validated classical RK4 and fair seeded comparison harness.
- E1.2: validated second-order, reversible Velocity Verlet comparator.
- E2 and E2.1: validated standalone Richardson extrapolation and asymptotic refinement.
- E3: validated modified-midpoint even-power base sequence.
- E4.0, E4, and E4.1: validated transactional adaptive GBS and selected it as the efficient high-accuracy candidate.
- E5: selected Velocity Verlet for regular long-horizon bounded invariant behavior.
- E6.0: validated the deterministic softened close encounter and independent reference.
- E6: selected `pure adaptive sufficient`; GBS passed every registered close-encounter threshold, IAS15 confirmed the reference, and the registered hybrid failed.
- E7 was not triggered because exact discrete energy preservation is not a hard requirement.

## Implied-SPEC index

- **Canonical Physics SPEC** — canonical state, softened force, energy, momentum, angular momentum, validation, and deterministic scenarios.
- **Integrator Suite SPEC** — Euler, RK4, Velocity Verlet, modified midpoint, extrapolation, and adaptive GBS contracts and algorithms.
- **Execution & Diagnostics SPEC** — headless runs, sampling, work accounting, error metrics, audits, and reference adapters.
- **Tkinter Simulator SPEC** — interactive controls, method selection, animation scheduling, embedded live plots, and reset behavior.
- **Experiment & Export SPEC** — explicit benchmark commands, registered regression suites, CSV schemas, saved plots, and reproducible output directories.
