# Execution & Diagnostics SPEC

## Purpose

Fulfill the manifesto’s **Common execution and sampling**, **Diagnostics and validation**, and **Reference adapters** capabilities by running injected integrators from independent initial-state copies, observing accepted states at controlled times, measuring invariant and trajectory behavior, counting work, and producing immutable audit-ready results.

## Scope

This module must own headless run orchestration, fixed physical end time, accepted-state sampling, progress events, structured run results, acceleration-evaluation and runtime accounting, invariant histories, scaled state errors, convergence order, phase and reversibility checks, close-encounter measurements, registered PASS/FAIL audits, and isolated DOP853/IAS15 reference adapters.

### Non-goals

- Never define gravitational forces, potential energy, canonical state layout, or integrator equations.
- Never own Tkinter widgets, animation scheduling, Matplotlib figures, CSV schemas, or filesystem output.
- Never change registered thresholds after observing results.
- Never use IAS15 or DOP853 as production stepping methods.
- Never rank methods from step count or total-energy error alone.
- Never mutate accepted state while sampling or calculating diagnostics.

## Inherited invariants

- Start every run from an independent copy of one deterministic initial state.
- Record time zero before the first physics step.
- Compare methods over the same physical duration and at common diagnostic times.
- Count complete-system acceleration evaluations as primary work and runtime as secondary work.
- Keep diagnostics observational and preserve caller-owned and accepted state.
- Scale position and velocity errors separately before combining them.
- Measure total energy, linear momentum, angular momentum, reversibility, minimum pair separation, maximum acceleration, and trajectory error together.
- Preserve complete error-versus-time histories.
- Keep plotting, CSV sampling, and progress reporting numerically inert.
- Keep reference adapters outside production paths and use the shared physical force or verify exact force equivalence.

## Interfaces / contracts

### Run request

- Consume a validated scenario, explicit integrator identifier or injected integrator, physical duration, method settings, diagnostic sampling schedule, and optional progress callback.
- Require positive finite duration and a strictly increasing sampling schedule beginning at zero and ending at duration.
- Copy state and masses before advancing.
- Keep method settings immutable for the run.

### Run result

- Return method identity, accepted final state, accepted final time, sampled times and state snapshots, invariant history, acceleration evaluations, accepted/rejected steps where applicable, runtime, and method-specific attempt records.
- Preserve array shapes and body ordering from Canonical Physics.
- Make returned histories independent of live integrator buffers.
- Include the initial-state hash and complete numerical settings needed for deterministic replay.

### Sampling contract

- Observe only accepted state.
- Include an exact time-zero sample.
- Include the requested final time.
- Keep sampling frequency independent from fixed physics step count and adaptive macro-step selection.
- Record interpolated output only through a separately validated dense-output contract; otherwise sample accepted states at documented matched times without pretending they are exact common times.

### Diagnostic contract

- Convert Canonical Physics diagnostics into histories of kinetic, potential, and total energy; signed relative energy error; linear-momentum error; angular-momentum error; minimum pair separation; and maximum acceleration.
- Normalize energy by `max(abs(initial total), abs(initial kinetic)+abs(initial potential), tiny)`.
- Normalize momentum and angular momentum with documented nonzero scales and explicit zero-reference handling.
- Compute dimensionless position and velocity RMS errors using separate initial or reference scales, then combine them with a documented Euclidean combination.
- Compute convergence order as the logarithmic error ratio over the logarithmic refinement ratio.
- Compute wrapped phase or angle differences on the shortest signed angular interval.
- Compute reversibility error from forward integration, velocity reversal, and forward integration using the same scaled-state norm.

### Audit contract

- Consume immutable run results and pre-registered thresholds.
- Return named boolean checks, supporting scalar evidence, overall PASS/FAIL, and where-the-experiment-runs text.
- Keep failed checks and raw evidence; never collapse failure to one message.
- Never modify thresholds or run settings.

### Reference-adapter contract

- DOP853 must consume the canonical complete state derivative and return states on requested reference times with solver success and evaluation count.
- IAS15 must disable built-in gravity, supply Canonical Physics acceleration through a counted additional-force callback, and distinguish callback calls from solver timesteps.
- Both adapters must remain optional imports loaded only by explicit validation requests.
- Reference results must identify solver version, tolerances, output times, force model, evaluations, and runtime.

## Dependencies

- Depend on Canonical Physics for scenarios, validation, state derivative, acceleration, and invariant definitions.
- Depend on Integrator Suite for production step and adaptive-run contracts.
- Depend on NumPy and standard-library dataclasses, timing, hashing, and callback typing.
- Depend optionally on SciPy for DOP853 and REBOUND for IAS15 only inside reference adapters.
- Serve Tkinter Simulator and Experiment & Export through immutable run, history, and audit results.

## Tech stack (this module)

- Use Python 3.13 or newer and NumPy `float64` arrays.
- Use frozen or otherwise immutable dataclasses for requests, results, summaries, and audits.
- Use `time.perf_counter` for runtime.
- Use SciPy and REBOUND only behind optional validation boundaries with clear missing-dependency errors.

## Requirements & behavior

1. The runner must validate all request settings before copying or advancing state.
2. The runner must preserve the original scenario arrays byte-for-byte.
3. Time-zero diagnostics must precede every physics step.
4. Fixed-step runs must derive step count from duration and timestep and must reject a non-integral schedule unless an explicit final clipped step is part of the integrator contract.
5. Adaptive runs must trust only accepted times and accepted states returned by the integrator.
6. The runner must verify finite accepted states and exact requested final time within `1e-12`.
7. Progress callbacks must receive immutable snapshots or scalar progress and must never access mutable integration buffers.
8. Changing progress frequency or diagnostic sampling frequency must not change final state.
9. Work accounting must exclude diagnostics, reference generation, plotting, and serialization from candidate integrator counts.
10. Diagnostics must preserve complete histories required by each registered experiment.
11. Error comparisons must match body order, physical time, force model, and state shape.
12. Convergence calculations must mark undefined order explicitly when either error is zero or non-finite.
13. Audits must identify every threshold by name and retain measured values.
14. Reference adapters must fail clearly when optional dependencies are absent and must not affect normal simulator imports.
15. IAS15’s shared-force callback must be counted on every invocation and must use the same masses and softening as candidate methods.
16. Repeated identical run requests must produce identical state and diagnostic histories on one machine, excluding runtime.
17. The module must print nothing and write no files unless an interface layer explicitly requests a human-readable summary elsewhere.

## Edge cases & error handling

1. Reject zero, negative, NaN, or infinite duration, timestep, tolerance, or sampling interval.
2. Reject sampling times outside `[0, duration]`, duplicates, decreasing order, or schedules missing time zero or final time.
3. Reject candidate/reference comparisons with different body counts, masses, body order, force constants, or final times.
4. Report non-finite accepted state as an audit failure and terminate the run safely.
5. Propagate integrator failure with accepted history and failure metadata; never fabricate a final state.
6. Handle zero initial total energy with the manifesto’s combined kinetic/potential scale.
7. Handle zero initial momentum or angular momentum with an explicit absolute or tiny-denominator policy recorded in the result.
8. Reject an unknown method, scenario, audit, or reference identifier.
9. Report a missing SciPy or REBOUND dependency only when its adapter is requested.
10. Preserve reference-solver failure messages as data and never treat partial output as a converged reference.

## Success criteria (executable)

1. A replay test verifies identical initial hash, final state, accepted history, and diagnostics across repeated requests.
2. A sampling-invariance test changes sampling and progress frequencies and verifies bitwise-identical final state.
3. A time-zero test verifies the first energy and invariant record precedes all force work.
4. A common-duration test verifies all compared methods end within `1e-12` of the same requested time.
5. A work-spy test reconciles reported acceleration evaluations with actual Canonical Physics force calls.
6. A mutation test verifies scenario, accepted history, and reference arrays remain unchanged during every diagnostic and audit.
7. A scaling test independently verifies position, velocity, and combined state errors on hand-built arrays with different units.
8. A phase test verifies wraparound near `-pi` and `pi` returns the shortest angle difference.
9. A reversibility test reproduces the registered Velocity Verlet decreasing or roundoff-limited error rule.
10. DOP853 dual-tolerance reference tests agree within the E6.0 `1e-9` endpoint and angle limits.
11. IAS15 with counted shared force agrees with tight DOP853 within the E6 `1e-9` endpoint and angle limits.
12. Registered E0 through E6 audits reproduce their stored PASS/FAIL classifications without threshold changes.
13. An import test succeeds without SciPy or REBOUND installed until a corresponding reference adapter is explicitly requested.

## Open questions

- Choose whether common diagnostic times require validated dense output or a separate observer run for each adaptive method.
- Choose the immutable dataclass schema and array ownership policy for potentially large accepted-state histories.
- Choose a stable policy for normalizing momentum and angular momentum when the initial invariant is exactly zero.
- Choose whether runtime measurements include request validation and result materialization or integration only; report the selected boundary consistently.
