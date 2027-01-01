# Integrator Suite SPEC

## Purpose

Fulfill the manifesto’s **Fixed-step teaching integrators**, **Structure-preserving integrator**, **Extrapolation foundations**, and **Adaptive GBS integrator** capabilities through one coherent family of state-advance contracts built exclusively on Canonical Physics.

## Scope

This module must own semi-implicit Euler, classical RK4, fixed-step Velocity Verlet, standalone Richardson demonstration operations, modified midpoint with endpoint smoothing, polynomial extrapolation, and adaptive GBS. It must own each method’s numerical update, method-specific reusable state, local error estimate, and method-specific work count.

### Non-goals

- Never own the gravitational force, potential energy, canonical state validation, scenarios, plots, CSV files, Tkinter widgets, benchmark thresholds, or reference solvers.
- Never select a production method automatically from trajectory conditions.
- Never implement the failed Velocity-Verlet/GBS switching rule.
- Never make IAS15 or DOP853 production integrators.
- Never couple a physics step to animation timing or output sampling.
- Never claim accuracy from energy behavior alone.

## Inherited invariants

- Consume one authoritative canonical state vector and never create a competing body-state representation.
- Use only the Canonical Physics force and complete state derivative.
- Evaluate every RK4 stage and every modified-midpoint recurrence state from its own complete temporary state.
- Keep rejected GBS attempts transactional: rejected work must not change accepted time, accepted state, or reusable cache state.
- Count complete-system acceleration evaluations as the primary work metric.
- Use fixed-step Velocity Verlet for regular long-horizon systems and adaptive GBS for close encounters and high-accuracy finite horizons.
- Expose the method choice; never switch methods automatically.
- Keep RK4 as a transparent learning and comparison method.
- Keep every public import side-effect free.

## Interfaces / contracts

### Common fixed-step contract

- Consume a valid canonical state vector, matching mass vector, and positive finite `dt`.
- Return a new accepted state or a documented mutated private working copy, reusable method state, and exact acceleration-evaluation count.
- Advance exactly one interval `dt`.
- Never mutate caller-owned initial state or masses.

### Semi-implicit Euler

- Evaluate acceleration once at accepted positions.
- Update velocity by a full kick, then position by a full drift using updated velocity.
- Report one acceleration evaluation per physics step.

### Classical RK4

- Evaluate `k1` at the accepted complete state.
- Evaluate `k2` at `state + dt*k1/2`.
- Evaluate `k3` at `state + dt*k2/2`.
- Evaluate `k4` at `state + dt*k3`.
- Return `state + dt*(k1 + 2*k2 + 2*k3 + k4)/6`.
- Report four complete derivative or acceleration evaluations per physics step.
- Never mutate the accepted state while constructing stages.

### Velocity Verlet

- Consume the accepted acceleration cache or compute it once when absent.
- Apply a half velocity kick, full position drift, acceleration evaluation at new positions, and final half velocity kick.
- Return the new-position acceleration as reusable method state.
- Report one new acceleration evaluation per steady-state physics step and the initial cache evaluation separately.
- Require cache invalidation after reset, external state replacement, mass change, force-constant change, or method change.

### Richardson demonstration

- Advance the same interval using one coarse base-method step and two half steps.
- Form an extrapolated endpoint from the measured base error power.
- Return coarse, fine, extrapolated, and error-estimate values without becoming a production adaptive controller.

### Modified midpoint and extrapolation

- Consume a complete state, derivative callable, macro-step `H`, and even substep count `n >= 2`.
- Use the explicit midpoint starter, symmetric two-step recurrence, and final endpoint-smoothing formula.
- Build polynomial extrapolation in `(H/n)^2` from an ordered even substep sequence.
- Return every requested extrapolation level and exact derivative-evaluation count.
- Never use an odd substep count.

### Adaptive GBS

- Consume canonical state, derivative callable, target duration, positive initial macro-step, positive absolute and relative tolerances, and an even substep sequence.
- Scale every component using absolute plus relative tolerance and compute one dimensionless local-error norm.
- Accept only a finite extrapolated endpoint with local-error norm at most one.
- Reject without mutating accepted state or accepted time.
- Select extrapolation order and next macro-step from measured error and projected work using fixed documented controller coefficients.
- Clip the final attempted macro-step to land at the requested final time within `1e-12`.
- Return accepted times, accepted states, attempt records, accepted/rejected counts, derivative-evaluation count, final state, and elapsed runtime.

## Dependencies

- Depend on Canonical Physics for state shape, slices, acceleration, and complete state derivative.
- Depend on NumPy, Python dataclasses, mathematical functions, and timing facilities.
- Depend on no scenario, GUI, plotting, export, command-line, notebook, SciPy, or REBOUND module.
- Serve Common Execution and Sampling, Diagnostics and Validation, Tkinter Presentation, and notebook/command-line interfaces.

## Tech stack (this module)

- Use Python 3.13 or newer and NumPy `float64` arrays.
- Use dataclasses for immutable run and attempt records.
- Use `time.perf_counter` only for returned runtime metadata.
- Use no optional numerical solver dependency.

## Requirements & behavior

1. Every method must preserve canonical `(N, 6)` shape and body order.
2. Every method must reject non-positive or non-finite time intervals and incompatible state/mass inputs.
3. Fixed-step methods must advance exactly `dt` without hidden substepping, except RK4’s four prescribed stages.
4. RK4 must demonstrate global convergence order from 3.5 through 4.5 on the registered deterministic suite.
5. Velocity Verlet must demonstrate global convergence order from 1.7 through 2.3 and decreasing or roundoff-limited forward/reverse error.
6. Velocity Verlet must keep its timestep fixed throughout one run.
7. Modified midpoint must demonstrate second-order base convergence and the registered even-power extrapolation progression before serving GBS.
8. GBS must keep accepted state and attempted state in independent storage.
9. GBS must record each attempt’s start time, attempted macro-step, acceptance, error norm, selected order, completed levels, next macro-step, and work.
10. GBS must never expose a rejected endpoint as accepted history.
11. GBS must keep every accepted state finite and every accepted local-error norm at most one.
12. GBS must reduce endpoint error monotonically across the registered tolerance sweep.
13. GBS must contract its macro-step around the registered close encounter.
14. Every work count must equal actual calls to the complete derivative or acceleration contract and must exclude diagnostics and plotting.
15. Each method must run from an independent copy of identical initial state.
16. Importing the suite must run no simulation and create no UI, plot, directory, CSV, or PNG.

## Edge cases & error handling

1. Reject zero, negative, NaN, or infinite `dt`, macro-step, tolerance, or duration.
2. Reject empty, odd, duplicated, decreasing, or too-short GBS substep sequences.
3. Reject a Velocity Verlet cache with shape other than `(N, 3)` or non-finite values.
4. Invalidate rather than reuse a cache whose originating state or configuration is no longer accepted.
5. Reject a derivative result whose shape differs from the state or contains non-finite values.
6. Treat a non-finite modified-midpoint or extrapolated state as a failed GBS attempt.
7. Fail clearly when GBS cannot find an acceptable macro-step above its documented minimum step; never loop indefinitely.
8. Prevent a rejected final-time attempt from advancing accepted time.
9. Clamp only the last macro-step for exact final-time landing; never step beyond the requested duration.
10. Preserve exact zero-duration behavior as an open contract question rather than inventing implicit semantics.

## Success criteria (executable)

1. A shared-state test verifies that each method receives an independent copy and leaves the original bytes unchanged.
2. A work-count spy verifies Euler uses one, RK4 uses four, and steady-state Velocity Verlet uses one force evaluation per physics step.
3. Registered RK4 convergence tests report finest observed order from 3.5 through 4.5.
4. Registered Velocity Verlet tests report finest observed order from 1.7 through 2.3 and satisfy the reversibility rule.
5. Registered Richardson tests demonstrate the predicted first-to-second-order improvement and calibrated error estimate.
6. Registered modified-midpoint tests demonstrate second-order base, fourth-order first extrapolation, and approximately sixth-order second extrapolation behavior within established ranges.
7. A forced GBS rejection test verifies accepted state and time are byte-for-byte unchanged.
8. Every accepted GBS attempt in E4.0 through E6 has local-error norm at most one and every run lands within `1e-12` of final time.
9. E4.1 reproduces GBS scaled trajectory error at most `1e-8` and maximum relative energy error at most `1e-8` with fewer evaluations than qualifying RK4.
10. E5 reproduces bounded Velocity Verlet long-horizon energy under the registered drift and envelope rules.
11. E6 reproduces pure GBS endpoint, outgoing-angle, and maximum relative energy errors at most `1e-8`.
12. An import-safety test verifies no output, random-state change, files, plots, or windows are created.

## Open questions

- Decide whether the suite exposes one protocol implemented by method objects or independent pure step functions plus runner adapters.
- Decide the documented minimum GBS macro-step and maximum rejection count used to terminate an impossible tolerance request.
- Decide whether zero-duration GBS returns the initial state as a one-sample successful run or raises a contract error.
- Decide the stable serialization fields for GBS attempt records with the Experiment & Export SPEC.
