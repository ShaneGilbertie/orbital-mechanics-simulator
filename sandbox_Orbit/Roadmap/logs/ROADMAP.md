# N-Body Integrator Research Roadmap

## Purpose

Sequence the numerical experiments needed to choose an N-body integration strategy before locking a production plan.

## Invariant vision & boundaries

The project must remain an understandable, visual N-body simulator in which numerical behavior can be inspected rather than hidden. Every candidate integrator must use the same gravitational model, deterministic initial conditions, floating-point precision, and invariant calculations. Physics updates must remain separate from Tkinter drawing so interface timing never changes the numerical trajectory. Experiments must report accuracy against computational work, measured primarily by acceleration evaluations, because each direct N-body acceleration evaluation costs approximately O(N²). No method may be selected solely because its total-energy curve looks flatter; trajectory error, linear momentum, angular momentum, reversibility, close-encounter behavior, and runtime must also be measured. Production coding remains out of scope until the research-phase exit conditions are met.

## Glossary (cross-branch)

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

## Research-phase exit conditions

Research ends only when all of the following are true:

1. The benchmark suite is deterministic and produces total energy, linear momentum, angular momentum, scaled position and velocity error, accepted/rejected steps where applicable, acceleration evaluations, runtime, minimum pair separation, and maximum acceleration.
2. Classical fixed-step RK4 demonstrates measured global convergence order between 3.5 and 4.5 and reaches the accuracy-versus-acceleration-evaluation Pareto frontier for at least two benchmark cases.
3. Standalone Richardson extrapolation demonstrates the predicted increase in convergence order on a deliberately simple base method.
4. The modified midpoint implementation demonstrates second-order convergence and an even-power error pattern before it is used by GBS.
5. GBS meets its requested local tolerances and is compared at equal trajectory-error targets against RK4 and at least one modern reference method.
6. A fixed-step symplectic baseline is compared against GBS on long-duration energy behavior.
7. A close-encounter benchmark determines whether pure GBS is sufficient or a hybrid/modern adaptive branch is required.
8. One terminal branch is selected by its pre-registered decision rules, all failed branches retain their evidence, and the selected branch has enough evidence to support a manifesto.


## Decision Tree

______________________________________________________________________________________________________________________________________________________________________________________________________________________
"""
### D0 — Establish a trustworthy benchmark harness

- **Assumption under test:** The simulator can distinguish physics-model behavior from integrator error using deterministic, reproducible measurements.
- **Experiment ref:** E0
- **Decision rule:** Advance to D1 only if repeated runs are bitwise-identical on one machine, the two-body circular-orbit initial invariant values match hand calculations to 10⁻¹² relative error, and force symmetry keeps center-of-mass acceleration below 10⁻¹² in simulation units.
- **Outcomes:** `pass` -> D1; `measurement defect` -> repair E0 and repeat; `physics-model defect` -> stop and isolate the force/energy model before testing integrators.
- **Kill criteria:** Stop the integrator comparison if different methods are not receiving identical initial states or if drawing/frame timing changes physics results.
- **Status:** resolved — 2026-10-05; outcome `pass`, advancing to D1.
"""

"""
### D1 — Runge–Kutta learning and baseline

- **Assumption under test:** A correctly staged classical RK4 implementation provides fourth-order trajectory convergence and a clear improvement over the current Euler baseline.
- **Experiment ref:** E1
- **Decision rule:** Advance to D2 if measured convergence order is 3.5–4.5 and RK4 lies on the accuracy-versus-acceleration-evaluation Pareto frontier for at least two benchmark cases. If order is wrong, repair stage-state handling before proceeding. If order is correct but RK4 is dominated, retain it as a teaching baseline and still advance.
- **Outcomes:** `validated baseline` -> D2; `correct but dominated` -> D2; `implementation defect` -> repeat E1.
- **Kill criteria:** Do not add adaptive RK or extrapolation until every RK stage evaluates acceleration from its own temporary full-system state.
- **Status:** resolved — 2026-10-05; outcome `validated baseline`, advancing to D2.
"""
______________________________________________________________________________________________________________________________________________________________________________________________________________________


### D1.1 — Establish a fair interactive-method comparison

- **Assumption under test:** Euler, RK4, and later comparator methods can receive an identical seeded state and be assessed over an identical physical duration without GUI timing affecting the result.
- **Experiment ref:** E1.1
- **Decision rule:** Advance to D1.2 only if every method begins with the same state-vector hash, records energy at t = 0 before stepping, ends at the same physical time for every tested step size, and produces an energy-error history independent of drawing frequency.
- **Outcomes:** `comparison harness validated` -> D1.2; `reproducibility defect` -> repair E1.1 and repeat; `diagnostic coupling defect` -> separate plotting from physics and repeat.
- **Kill criteria:** Stop if matching seeds do not produce matching state-vector hashes or if changing the plotting/sampling schedule changes the accepted trajectory.
- **Status:** resolved — 2026-10-06; outcome `comparison harness validated`, advancing to D1.2.


### D1.2 — Add a preliminary Velocity Verlet comparator

- **Assumption under test:** A separately implemented fixed-step Velocity Verlet solver provides the expected second-order, time-reversible, symplectic baseline and may improve long-duration energy behavior relative to RK4.
- **Experiment ref:** E1.2
- **Decision rule:** Advance to D2 if Velocity Verlet's finest observed trajectory order is 1.7–2.3 in benchmarks A–C; its forward/reverse scaled state error decreases with refinement or remains at or below `1e-10` at every tested step size; and, over ten benchmark durations at the finest tested step size, the magnitude of fitted secular energy change is no more than 25% of the maximum absolute relative-energy-error envelope. Equal-work comparisons must match acceleration evaluations exactly. Retain RK4 as the high-order teaching baseline regardless of which method has the smaller energy drift.
- **Outcomes:** `validated comparator` -> D2; `implementation defect` -> repair E1.2 and repeat; `model incompatible` -> retain RK4 and advance to D2 while recording why Velocity Verlet is unsuitable.
- **Kill criteria:** Stop if the update is not a complete kick-drift-kick/drift-kick-drift map, if acceleration is evaluated from mixed-time positions, or if the force model becomes velocity-dependent without a suitable symplectic extension.
- **Status:** resolved — 2026-10-06; outcome `validated comparator`, advancing to D2.


### D2 — Isolate Richardson extrapolation

- **Assumption under test:** Step-doubling and extrapolation cancel the measured leading error term before midpoint symmetry is introduced.
- **Experiment ref:** E2, followed by E2.1 after E2 exposed a non-asymptotic benchmark-A range
- **Decision rule:** Advance to D3 only if explicit Euler's finest observed global order is 0.8–1.2, the first Richardson extrapolate's finest observed global order is 1.7–2.3, and the finest-level step-doubling estimate divided by independently measured fine-solution error is 0.5–2.0 on both the scalar test ODE and benchmark A. Failure returns to the error model, not to coefficient tuning.
- **Outcomes:** `validated` -> D3; `error model invalid` -> revise E2.
- **Kill criteria:** Never combine extrapolation with modified midpoint until standalone order cancellation is observed.
- **Status:** resolved — 2026-10-06; outcome `validated`, advancing to D3 after E2.1 reached the asymptotic regime without coefficient changes.



### D3 — Validate modified midpoint as the GBS base sequence

- **Assumption under test:** Modified midpoint produces second-order convergence with the even-power structure needed by GBS.
- **Experiment ref:** E3
- **Decision rule:** Advance to D4 only if, on the scalar test ODE and benchmarks A/B, the endpoint-smoothed base sequence has finest-pair order 1.7–2.3, the first polynomial extrapolation column has order 3.2–4.8, the second has order 4.5–7.5, every recurrence state remains finite, and endpoint smoothing reduces the finest base-sequence error relative to the unsmoothed endpoint. Parasitic or unstable behavior triggers a recurrence/start/end-smoothing review.
- **Outcomes:** `validated` -> D4; `not validated` -> revise E3.
- **Kill criteria:** Never label the final solver GBS if the base sequence or endpoint smoothing is unverified.
- **Status:** resolved — 2026-10-10; outcome `validated`, advancing to D4.


### D4 — Assemble and evaluate GBS

- **Assumption under test:** Adaptive polynomial-extrapolation GBS achieves the target trajectory accuracy more efficiently than fixed-step RK4 without unacceptable invariant drift.
- **Experiment ref:** E4.0, E4, then E4.1 if the original grid does not reach the target
- **Decision rule:** if GBS reaches relative trajectory error ≤ 10⁻⁸ and relative energy error ≤ 10⁻⁸ over 100 two-body periods using fewer acceleration evaluations than RK4 at the same trajectory-error target, advance to D5 as the high-accuracy candidate; otherwise retain the result and send the frontier directly to D5 for a structure-preserving alternative.
- **Outcomes:** `GBS candidate` -> D5; `GBS dominated` -> D5; `unstable near encounter` -> D6.
- **Kill criteria:** Reject a macro-step whenever the scaled extrapolation error exceeds tolerance; never display or record rejected states as accepted physics.
- **Status:** resolved — 2026-10-10; outcome `GBS candidate`. E4.1 met both accuracy targets and used approximately 17.84 times fewer evaluations than the lowest-work qualifying RK4 run.

### D5 — Decide whether energy behavior requires a symplectic final method

- **Assumption under test:** Long-duration goals are better served by a fixed-step symplectic method than by GBS or RK4.
- **Experiment ref:** E5
- **Decision rule:** at approximately 400 acceleration evaluations per period over 10,000 periods, call an energy history bounded when its fitted full-duration change is at most 25% of its maximum absolute energy-error envelope and its last-quarter envelope is at most twice its first-quarter envelope. Call drift statistically significant when the absolute slope t-statistic is at least 3 and its fitted full-duration change is at least 50% of the envelope. If velocity Verlet is bounded while GBS or RK4 has significant drift, choose M-SYM for regular orbital systems; if GBS instead remains below the `1e-8` trajectory target without significant drift at comparable work, choose M-GBS; otherwise retain all evidence and proceed to D6 without selecting a single regular-orbit method.
- **Outcomes:** `high-accuracy adaptive` -> M-GBS; `long-horizon symplectic` -> M-SYM for regular orbits and D6 for the still-required close-encounter branch; `close-encounter requirement` -> D6; `exact-energy requirement` -> D7.
- **Kill criteria:** Never infer long-term quality from only final energy error; require the full error-versus-time curve and a fitted drift slope.
- **Status:** resolved — 2026-10-10; outcome `long-horizon symplectic`. Velocity Verlet had bounded energy while both GBS and RK4 had statistically significant secular drift at matched work.

### D6 — Resolve the close-encounter branch

- **Assumption under test:** A hybrid method is necessary when long-term orbital structure and close-encounter resolution are both required.
- **Experiment ref:** E6.0, then E6
- **Decision rule:** first require E6.0 to establish a deterministic encounter with minimum separation at most twice the softening length, a converged independent reference, and measurable GBS step contraction. Then require endpoint scaled trajectory error and outgoing-angle error at most `1e-8`, maximum relative energy error at most `1e-8`, finite states, and exact final time. If pure GBS meets every threshold, select `pure adaptive sufficient`; select `hybrid required` only if pure GBS fails while the registered hybrid passes without switch discontinuity above the energy threshold.
- **Outcomes:** `pure adaptive sufficient` -> M-GBS; `hybrid required` -> M-HYBRID.
- **Kill criteria:** Do not use ordinary adaptive step-size changes inside a nominally symplectic method without demonstrating that the resulting map retains the required long-term behavior.
- **Status:** resolved — 2026-10-10; outcome `pure adaptive sufficient`. Pure GBS passed every physical threshold; the registered hybrid failed its trajectory, angle, energy, and switch-discontinuity limits.

### D7 — Test exact-energy preservation only if it becomes a hard requirement

- **Assumption under test:** Exact discrete energy conservation is worth the implicit-solve cost and possible tradeoffs in other geometric properties.
- **Experiment ref:** E7
- **Decision rule:** choose M-ENERGY only if an energy-preserving method meets the trajectory, momentum, and runtime thresholds better than the already-tested candidates for the actual use case.
- **Outcomes:** `worthwhile` -> M-ENERGY; `not worthwhile` -> return to the best result from D5/D6.
- **Kill criteria:** Never equate exact energy alone with correct trajectories or correct phase-space behavior.
- **Status:** not triggered — 2026-10-10; exact discrete energy preservation is not a hard project requirement, so E7 remains optional rather than blocking the selected D6 branch.

## Experiment Cards


______________________________________________________________________________________________________________________________________________________________________________________________________________________
### E0 — Deterministic benchmark and invariant audit

- **Assumption:** A shared harness can expose implementation error before method comparisons begin.
- **Method:** Build a throwaway, non-GUI benchmark runner around the same state vector and acceleration function. Use: (A) equal-mass two-body circular orbit in the center-of-mass frame; (B) eccentric two-body orbit; (C) a known periodic three-body case; (D) a seeded 25-body case matching the visual simulator; and later (E) a controlled close encounter. Record state snapshots at common output times independently of internal step times.
- **Runnable check/metric:** Verify analytic initial energy/momentum for A; repeat A–D twice; compare hashes and invariant histories; count acceleration evaluations and wall-clock time.
- **Timebox + effort:** 2–4 hours; low conceptual cost, moderate instrumentation effort.
- **Kill criteria:** Stop if GUI callbacks, random seeds, or output sampling alter the integration state.
- **Where it runs:** Standalone Python benchmark module without Tkinter animation.
- **Proof outputs:** CSV/JSON metrics, convergence-ready snapshots, invariant plots, reproducibility hashes, and a table of acceleration evaluations.

### E1 — Classical RK4

- **Assumption:** RK4 is implemented correctly and supplies the requested first learning stage.
- **Method:** Implement one throwaway `rk4_step(state, dt)` in which k1–k4 each evaluate the complete N-body right-hand side at their prescribed temporary state. Run fixed dt values H, H/2, H/4, H/8 on benchmarks A–C. Retain Euler only as the baseline.
- **Runnable check/metric:** Estimate convergence order p = log(error(H)/error(H/2))/log(2); plot trajectory and invariant error against acceleration evaluations; verify four acceleration evaluations per physics step.
- **Timebox + effort:** 3–5 hours; moderate.
- **Kill criteria:** Stop if any stage mutates the accepted state or uses positions from one stage with velocities/accelerations from another.
- **Where it runs:** Benchmark runner first; Tkinter only after validation.
- **Proof outputs:** Convergence table, log-log slope, energy/momentum curves, and cost-versus-error plot.
______________________________________________________________________________________________________________________________________________________________________________________________________________________

### E1.1 — Seeded interactive energy-error comparison

- **Assumption:** The simulator can compare integrators fairly from an identical generated system over an identical physical duration.
- **Method:** Add an editable random-seed input and an Euler/RK4 method option without replacing the current Tkinter window. Generate one initial state, save or hash that state, and give an independent copy to each method. Record kinetic, gravitational potential, and total energy at t = 0 before the first physics step. For each tested dt, set the step count from N = T/dt so every run ends at the same physical time T. Plot signed and absolute normalized energy error against physical time, not step number.
- **Runnable check/metric:** Verify matching initial-state hashes; verify the first energy sample is at t = 0; repeat dt, dt/2, dt/4, and dt/8 at fixed T; confirm that changing the GUI drawing or plot-sampling schedule does not change the final state; report energy error against acceleration evaluations.
- **Timebox + effort:** 3–5 hours; moderate GUI and benchmark instrumentation.
- **Kill criteria:** Stop if methods receive different initial states, if a reset cannot reproduce its displayed seed, or if diagnostics mutate the accepted state.
- **Where it runs:** Headless in `Error.py` from PowerShell/terminal with `python Error.py --e1-1 --seed <seed> --no-show`, or by importing `run_e1_1_experiment(...)` in Jupyter. It must never run inside the Tkinter frame loop; Tkinter remains a later presentation layer after numerical validation.
- **Proof outputs:** Seed and state hash, t = 0 energy record, equal-duration timestep table, signed and logarithmic absolute energy-error curves, and cost-versus-error comparison.

### E1.2 — Velocity Verlet implementation and preliminary comparison

- **Assumption:** Velocity Verlet provides a correct structure-preserving comparator that can outperform RK4 in long-term energy behavior even though it is only second order.
- **Method:** Use the separate `bodies_velocity_verlet.py` module with the shared body definition, gravitational interaction, initial-state generation, and Tkinter presentation from `bodies_Implicit_Euler.py`. Keep the method-specific state update in the Velocity Verlet module: compute acceleration at the accepted positions, apply a half velocity kick, drift positions for one full dt, recompute acceleration from the new positions, and apply the second half kick. Feed Euler, RK4, and Velocity Verlet independent copies of the same state vector and run fixed dt, dt/2, dt/4, and dt/8 trials to the same final physical time. Cache the ending acceleration for the next step when valid so the steady-state cost is approximately one new acceleration evaluation per physics step.
- **Runnable check/metric:** On benchmarks A–C, use 200, 400, 800, and 1,600 fixed steps per benchmark duration and a 12,800-step RK4 reference. Measure convergence order, trajectory error, signed and maximum relative energy error, fitted energy-drift slope, angular-momentum error, forward/reverse state error, acceleration evaluations, runtime, minimum pair separation, and maximum acceleration. Require Velocity Verlet's finest trajectory order to be 1.7–2.3. Accept reversibility when scaled forward/reverse error decreases with refinement or all tested errors are at or below `1e-10`, which accounts for a roundoff floor in a self-adjoint map. At the 1,600-step resolution, integrate ten benchmark durations and require the fitted secular energy change to be no more than 25% of the maximum absolute energy-error envelope. Compare methods at exact budgets of 400, 800, 1,600, and 3,200 acceleration evaluations rather than equal step counts.
- **Timebox + effort:** 4–6 hours; moderate.
- **Kill criteria:** Stop if the new module silently duplicates or changes the force/energy model, if the second acceleration uses old positions, if cached acceleration survives a reset or state replacement, or if adaptive dt is introduced into this fixed-step symplectic comparison.
- **Where it runs:** Headless in `Error.py` with `python Error.py --e1-2 --no-show`, or from Jupyter through `run_e1_2_experiment(...)`. The validated method also runs in its inherited Tkinter window through `bodies_velocity_verlet.py`; it remains a comparator rather than replacing `bodies_rk4.py`.
- **Proof outputs:** Second-order convergence table, equal-cost Euler/RK4/Velocity-Verlet comparison, energy-error envelopes, reversibility plot, angular-momentum curve, and a recorded decision about carrying the implementation forward to E5.

### E2 — Standalone Richardson extrapolation

- **Assumption:** The project can measure and cancel a leading discretization-error term before GBS complexity is introduced.
- **Method:** Over the same interval H, compare one explicit-Euler step with two H/2 steps, then form the first Richardson extrapolate using the measured first-order error model. Repeat with shrinking H. Keep this spike separate from RK4 and modified midpoint.
- **Runnable check/metric:** For 20, 40, 80, 160, and 320 coarse steps, demonstrate explicit Euler global order in 0.8–1.2 and first-Richardson global order in 1.7–2.3 on `y' = y`, `y(0) = 1`, `T = 1`, then repeat on benchmark A against a 12,800-step RK4 reference. Use `fine - coarse` as the first-order fine-solution error estimate and require its finest-level magnitude divided by independently measured fine-solution error to be 0.5–2.0 in both systems.
- **Timebox + effort:** 2–3 hours; low.
- **Kill criteria:** Stop if the assumed error power is not observed; do not tune coefficients to one orbit.
- **Where it runs:** Scalar test ODE first, then benchmark A.
- **Proof outputs:** Raw/coarse/fine/extrapolated values, observed orders, and error-estimator calibration plot.

### E2.1 — Richardson asymptotic-regime refinement

- **Assumption:** E2's benchmark-A failure came from testing explicit Euler at steps too large for its leading first-order error term to dominate, rather than from an incorrect Richardson coefficient or state-vector implementation.
- **Method:** Preserve E2's scalar result and failed benchmark table. Repeat benchmark A at 320, 640, 1,280, 2,560, and 5,120 coarse steps against the same independent 12,800-step RK4 reference; do not change the extrapolation formula or acceptance thresholds.
- **Runnable check/metric:** Require the finest explicit-Euler order to be 0.8–1.2, the finest Richardson order to be 1.7–2.3, and the finest `fine - coarse` estimate-to-reference-error ratio to be 0.5–2.0. Report the full progression so convergence toward the asymptotic orders is visible.
- **Timebox + effort:** 1 hour; low.
- **Kill criteria:** Stop and revise the error model if Richardson remains below order 1.7 at 5,120 coarse steps or if calibration leaves 0.5–2.0; never alter coefficients to force a pass.
- **Where it runs:** Headless in `Error.py` after the scalar E2 test; the failed E2 output remains preserved separately.
- **Proof outputs:** Refined benchmark-A table, order/calibration plot, PASS/FAIL audit, and explicit comparison with the failed E2 range.

### E3 — Modified midpoint sequence

- **Assumption:** The symmetric recurrence and endpoint smoothing provide the even-power error sequence required by GBS.
- **Method:** Integrate one fixed macro-step H using the explicit midpoint starter, the symmetric two-step recurrence, and the final endpoint-smoothing formula. Use even substep counts n = 2, 4, 6, 8, 10, 12, 14, 16. Set H = 1 for `y' = y`, `y(0) = 1`, and H = one twentieth of the benchmark duration for A/B. Compare scalar endpoints with the exact solution and N-body endpoints with independent 32,768-step RK4 references. Build polynomial extrapolation columns in x = (H/n)² without adaptive stepping.
- **Runnable check/metric:** Require finest-pair base-sequence order 1.7–2.3, first-extrapolation order 3.2–4.8, and second-extrapolation order 4.5–7.5 on all three systems. Require all recurrence states to remain finite and the finest endpoint-smoothed base result to be more accurate than the unsmoothed endpoint. Record acceleration evaluations separately from reference work.
- **Timebox + effort:** 3–5 hours; moderate.
- **Kill criteria:** Stop on odd-power-dominated error, recurrence instability, or inconsistent endpoint smoothing.
- **Where it runs:** Headless in `Error.py` through `--e3`, first on the scalar test ODE and then benchmarks A/B; never in the Tkinter frame loop.
- **Proof outputs:** Modified-midpoint sequence table, even-power fit, and endpoint-error plot.

### E4.0 — Adaptive GBS controller safety gate

- **Assumption:** The polynomial GBS controller can reject a failed macro-step without mutating accepted state, scale mixed position/velocity components consistently, land exactly on the requested final time, and convert tighter tolerances into lower trajectory error before long-duration efficiency is measured.
- **Method:** Implement a headless GBS module around the validated E3 modified-midpoint sequence. For each attempted macro-step, build polynomial extrapolation levels from even substep counts, estimate component-scaled error from adjacent table entries, and commit state only after acceptance. Select accepted order and the next macro-step by projected acceleration-evaluation work. Sweep relative/absolute tolerances `1e-6`, `1e-8`, and `1e-10` on `y'=y` over `T=1` and benchmark A over one period. Independently force at least one rejection from an oversized macro-step.
- **Runnable check/metric:** Require a forced rejected attempt to leave the accepted state bitwise unchanged; every accepted step to have scaled error ≤ 1; every run to finish at the requested time within `1e-12`; all states to remain finite; and tighter tolerances to reduce final scalar/trajectory error monotonically. Record accepted/rejected steps, selected order, attempted and accepted macro-step sizes, acceleration evaluations, runtime, and invariant errors.
- **Timebox + effort:** 4–6 hours; moderate-high.
- **Kill criteria:** Stop if rejected work changes accepted state, if the controller accepts scaled error > 1, if it cannot land exactly at final time, or if tighter tolerances fail to reduce reference trajectory error.
- **Where it runs:** Headless in a dedicated `bodies_gbs.py` solver and `Error.py --e4-0`; never in Tkinter.
- **Proof outputs:** Transactional-rejection audit, tolerance-versus-error/work table, accepted order/step history, invariant curves, and PASS/FAIL audit.
- **Status:** completed — 2026-10-10; every pre-registered safety and monotonicity check passed.

### E4 — Adaptive polynomial GBS

- **Assumption:** Modified midpoint plus extrapolation and adaptive control is the strongest high-accuracy candidate for this simulator.
- **Method:** Use the E4.0 polynomial controller without coefficient changes. Run benchmark A for exactly 100 analytic orbital periods with GBS tolerances `1e-6`, `1e-8`, `1e-10`, and `1e-12`, initial macro-step `T/4`, and even substep sequence `2,4,6,8,10,12,14,16`. Run fixed-step RK4 over the identical duration at 50, 100, 200, and 400 steps per period. Because benchmark A is an exact softened circular orbit, compare the terminal state directly with the initial state after 100 periods; no numerical reference solver is used for this decision endpoint. Retain benchmarks B/C as later supporting tests, and defer seeded-many-body/close-encounter D/E to E6 rather than mixing that branch into the D4 regular-orbit decision.
- **Runnable check/metric:** Require exact common final time, finite states, accepted GBS local-error norms ≤ 1, relative trajectory error ≤ `1e-8`, and maximum relative energy error ≤ `1e-8`. For each method, select the lowest-evaluation run meeting the trajectory target and compare acceleration/derivative evaluations; GBS advances as the high-accuracy candidate only if its qualifying run uses fewer evaluations than RK4. Record accepted/rejected steps, selected order, attempted macro-step sizes, trajectory error, invariant drift, acceleration evaluations, and runtime.
- **Timebox + effort:** 1–2 days; high.
- **Kill criteria:** Stop if tightening tolerance does not reduce trajectory error, if rejection does not protect close encounters, or if accepted-state bookkeeping is not transactional.
- **Where it runs:** Headless in `Error.py --e4` on benchmark A over 100 periods for the D4 decision; B/C remain supporting regular-orbit checks, D/E are deferred to E6, and animation remains deferred until numerical validation.
- **Proof outputs:** Extrapolation tables, tolerance-versus-error plots, work-versus-error plots, and invariant histories.

### E4.1 — Resolution-only refinement of the 100-period decision

- **Assumption:** E4's finite-state, monotonic accuracy/work trends indicate that the target lies beyond the original grid rather than that either method is defective.
- **Method:** Preserve the E4 algorithms and all controller coefficients. Add only GBS tolerance `1e-14` and RK4 resolutions 800, 1,600, and 3,200 steps per period over the same 100-period analytic circular orbit.
- **Runnable check/metric:** Apply the unchanged `1e-8` scaled trajectory target and `1e-8` GBS maximum-relative-energy target. Require finite states, exact final time, and accepted GBS local-error norms at most one. If both methods qualify, compare their lowest qualifying evaluation counts.
- **Timebox + effort:** 1–2 hours; moderate.
- **Kill criteria:** Never tune coefficients, reinterpret tolerance, alter the error norm, or change the target. Stop after this single grid extension if the target remains unbracketed.
- **Where it runs:** Headless in `Error.py --e4-refined`; never in Tkinter.
- **Proof outputs:** Separate refined summary/history/audit and work/invariant plots under `nbody_results/e4_1_refined`; original E4 outputs remain under `nbody_results/e4`.
- **Status:** completed — 2026-10-10; both methods qualified and GBS used approximately 17.84 times fewer evaluations.

### E5 — Fixed-step symplectic comparator

- **Assumption:** Velocity Verlet/leapfrog gives superior long-duration qualitative behavior for regular Hamiltonian orbits.
- **Method:** Use benchmark A for exactly 10,000 analytic periods. Compare the already-validated methods at approximately 400 force evaluations per period: Velocity Verlet at 400 steps/period, RK4 at 100 steps/period, and GBS at tolerance `1e-10` with initial macro-step `T/4`. Sample invariants every ten periods for fixed-step methods and at accepted GBS states. Add a 100-period forward/velocity-reversal/forward companion check for each method. Preserve each method's existing implementation and the common softened force model.
- **Runnable check/metric:** Record complete sampled signed relative-energy histories, maximum energy envelope, fitted drift slope and slope t-statistic, fitted-change/envelope fraction, first- versus last-quarter envelope ratio, terminal scaled trajectory error, wrapped terminal phase error, angular-momentum error, reversibility error, evaluations, and runtime. Require final-time agreement, finite states, accepted GBS error norms at most one, and evaluation counts within 10% of their mean. Classify bounded energy as drift fraction at most `0.25` and late/early envelope ratio at most `2`; classify significant secular drift as absolute t-statistic at least `3` and drift fraction at least `0.5`.
- **Timebox + effort:** 4–6 hours; moderate.
- **Kill criteria:** Stop if the force depends on velocity, if the tested setup violates the separable-Hamiltonian assumptions, if work differs by more than 10%, or if only final energy rather than the complete sampled history is available. Never change a timestep, tolerance, threshold, or fit rule after inspecting the result.
- **Where it runs:** Headless in `Error.py --e5` on benchmark A; Tkinter remains outside the experiment. Benchmarks B/C may be added only as a separately registered follow-up.
- **Proof outputs:** Summary CSV, complete invariant histories, GBS attempt history, PASS/FAIL audit, energy-envelope plot, drift-fit plot, and phase/work comparison.
- **Status:** completed — 2026-10-10; outcome `long-horizon symplectic` for regular orbits.

### E6 — Close-encounter adaptive/hybrid comparison

- **Assumption:** Close encounters require an adaptive high-order or hybrid strategy beyond fixed-step symplectic integration.
- **Method:** Reuse the validated E6.0 flyby and its tight DOP853 reference. Compare pure GBS at tolerance `1e-10`; REBOUND IAS15 5.2.2 at epsilon `1e-10`, with built-in gravity disabled and the shared `nbody_core.accelerations` supplied as a counted force callback; and a deterministic hybrid using Velocity Verlet with fixed far-field step `0.5` when separation exceeds `5*SOFTENING` and GBS tolerance `1e-10` in fixed outer intervals of at most `0.5` while separation is inside that threshold. Recompute the Velocity Verlet acceleration cache after every adaptive interval.
- **Runnable check/metric:** Require endpoint scaled trajectory error and outgoing relative-velocity angle error at most `1e-8`, maximum relative energy error at most `1e-8`, finite states, and exact final time. Require IAS15 and tight DOP853 endpoint/angle disagreement at most `1e-9`. Record post-encounter trajectory and scattering-angle errors, invariant change, minimum separation, maximum acceleration, adaptive rejections, mode switches, force evaluations, and runtime. Classify `pure adaptive sufficient` whenever pure GBS passes all physical thresholds; classify `hybrid required` only if pure GBS fails and the hybrid passes with maximum energy change across a mode switch at most `1e-8`.
- **Timebox + effort:** 1–3 days; high.
- **Kill criteria:** Stop a hybrid design if switching introduces energy discontinuity above `1e-8`, if its trajectory error exceeds pure GBS at comparable or greater work, or if either method changes the shared force law. Never count REBOUND timesteps as force evaluations; count calls to the shared force callback.
- **Where it runs:** Headless in `Error.py --e6` on validated benchmark E; the seeded many-body case remains a separately registered future extension.
- **Proof outputs:** Method summary, IAS15 force-call record, hybrid mode/switch log, invariant histories, post-encounter error/work plot, and PASS/FAIL decision audit under `nbody_results/e6`.
- **Status:** completed — 2026-10-10; outcome `pure adaptive sufficient`, selecting M-GBS for close-encounter/high-accuracy work while retaining M-SYM for regular long horizons.

### E6.0 — Controlled close-encounter and reference gate

- **Assumption:** A deterministic two-body flyby under the project's softened force law can create a numerically demanding but finite close encounter, and the existing adaptive GBS controller will respond by contracting its accepted macro-step.
- **Method:** Use two equal unit masses with state rows `[-10,-0.25,0, 0.5,0,0]` and `[10,0.25,0, -0.5,0,0]` over `T=40`. Build two independent SciPy DOP853 references on 2,001 common times: `rtol=1e-12, atol=1e-14` and a tighter `rtol=2e-13, atol=2e-15`. Run GBS at tolerances `1e-6`, `1e-8`, and `1e-10` from initial macro-step `H=10` without changing controller coefficients. REBOUND/IAS15 is explicitly deferred because it is not installed locally; E6.0 validates the benchmark before any dependency decision.
- **Runnable check/metric:** Require the tighter reference to reach minimum separation at most `2*SOFTENING` and maximum acceleration at least `0.1`; require reference endpoint scaled-state difference and outgoing relative-velocity angle difference at most `1e-9`; require all GBS states finite, accepted error norms at most one, exact final time, monotonically decreasing endpoint and outgoing-angle errors as tolerance tightens, at least one rejected attempt across the sweep, and the tightest run's minimum accepted encounter step to be at most one quarter of its median far-field accepted step.
- **Timebox + effort:** 2–4 hours; moderate.
- **Kill criteria:** Stop before hybrid implementation if the encounter is not close by the fixed thresholds, if the two references disagree, if GBS does not contract near closest approach, or if tighter tolerance does not reduce post-encounter error. Never tune the initial conditions after seeing candidate-method rankings; any replacement benchmark must be separately registered.
- **Where it runs:** Headless in `Error.py --e6-0`; never in Tkinter.
- **Proof outputs:** Reference-convergence audit, tolerance/error/work table, GBS attempt history, separation/acceleration timeline, step-size-versus-separation plot, and PASS/FAIL audit under `nbody_results/e6_0`.
- **Status:** completed — 2026-10-10; the encounter, reference, and adaptive-response gates all passed.

### E7 — Energy-preserving method spike

- **Assumption:** Exact discrete energy preservation provides useful accuracy rather than a cosmetically flat energy curve.
- **Method:** Prototype an average-vector-field or related energy-preserving method on benchmarks A/B and compare with velocity Verlet and GBS.
- **Runnable check/metric:** Energy residual, trajectory/phase error, momentum and angular-momentum error, nonlinear iterations, and runtime.
- **Timebox + effort:** 1 day; high because the method is implicit for the gravitational potential.
- **Kill criteria:** Stop if exact energy requires unacceptable trajectory error, loses more relevant invariants, or exceeds the selected method's cost by more than 5× at the same trajectory target.
- **Where it runs:** Small deterministic systems only.
- **Proof outputs:** Invariant comparison and nonlinear-solver convergence report.
- **Status:** not run; conditional branch not triggered.

## Status / current frontier

- **Active node:** Research decision tree complete; D6 resolved as `pure adaptive sufficient` and D7 was not triggered.
- **Running experiment:** None.
- **Next step:** Review the implementation specifications before preparing code-grounded designs.
- **Manifesto status:** [Manifesto](../../specs/MANIFESTO.md) and [five specifications](../../specs) complete.

## Manifesto Stubs

### M-GBS — High-accuracy adaptive simulator

- **One-line scope:** Build an understandable N-body simulator centered on adaptive polynomial Gragg–Bulirsch–Stoer integration.
- **Core users:** Learners and experimenters who need accurate trajectories, tolerance controls, and close-encounter resolution over finite horizons.
- **Defining constraint:** The solver must expose accepted/rejected macro-steps, extrapolation order, and measured error rather than hiding adaptivity.
- **Rough capability list:** RK4 teaching baseline; modified-midpoint sequence; GBS extrapolation table; adaptive order/step size; invariant and work plots; deterministic scenarios; Tkinter animation decoupled from physics.

### M-SYM — Long-horizon structure-preserving simulator

- **One-line scope:** Build an N-body simulator optimized for long-term Hamiltonian behavior using fixed-step symplectic integration.
- **Core users:** Learners and orbital-dynamics users studying long-term phase and bounded invariant error without frequent close encounters.
- **Defining constraint:** Fixed-step symplectic structure must outrank short-term local-error minimization.
- **Rough capability list:** Velocity Verlet/leapfrog baseline; optional Wisdom–Holman map when one central mass dominates; invariant envelopes; phase/reversibility tests; RK4 and GBS comparison modes.

### M-HYBRID — Long-horizon simulator with close encounters

- **One-line scope:** Combine a symplectic far-field method with an adaptive high-order close-encounter method.
- **Core users:** Users simulating planetary scattering, accretion, or other systems with both long regular intervals and occasional close encounters.
- **Defining constraint:** Switching must be measurable, smooth enough for the selected formulation, and validated against pure adaptive reference trajectories.
- **Rough capability list:** Encounter detection; symplectic far-field stepping; GBS or IAS15 encounter stepping; switch logs; invariant/trajectory diagnostics; deterministic replay.

### M-ENERGY — Explicitly energy-preserving research simulator

- **One-line scope:** Explore an implicit energy-preserving integrator when exact discrete energy is the primary requirement.
- **Core users:** Numerical-method researchers comparing energy preservation with symplecticity and trajectory fidelity.
- **Defining constraint:** Exact energy must never be presented as sufficient evidence of a correct trajectory.
- **Rough capability list:** Energy-preserving step; nonlinear solver diagnostics; comparisons against velocity Verlet and GBS; complete invariant and trajectory reporting.

- **Evidence:** Fehlberg's embedded Runge–Kutta work establishes practical stage-based error control ([NASA TR R-315](https://ntrs.nasa.gov/search.jsp?R=19690021375)); Gragg and Bulirsch–Stoer establish midpoint extrapolation ([Gragg 1965](https://epubs.siam.org/doi/10.1137/0702030), [Bulirsch & Stoer 1966](https://portal.fis.tum.de/en/publications/numerical-treatment-of-ordinary-differential-equations-by-extrapo/)); Deuflhard develops order/step selection ([1983 paper](https://eudml.org/doc/132856)); Störmer–Verlet literature motivates the long-horizon symplectic comparison ([Hairer, Lubich & Wanner 2003](https://www.cambridge.org/core/journals/acta-numerica/article/geometric-numerical-integration-illustrated-by-the-stormerverlet-method/E55395D5DD7A4E0526D10EA74DA6C46B)); modern gravitational alternatives motivate IAS15 and hybrid branches ([Rein & Spiegel 2015](https://academic.oup.com/mnras/article/446/2/1424/2892331), [Chambers 1999](https://academic.oup.com/mnras/article/304/4/793/1047461)); exact-energy methods remain a research branch rather than a default ([Quispel & McLaren 2008](https://doi.org/10.1088/1751-8113/41/4/045206)).

Possible future ideas still include training an LLM on open source orbital mechanics data and data from my simulation.
