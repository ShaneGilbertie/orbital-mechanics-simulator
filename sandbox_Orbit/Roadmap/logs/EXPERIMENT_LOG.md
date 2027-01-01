# N-Body Simulator Experiment Log

## Purpose

Record implementation progress, numerical checks, observations, and corrections while the integrator research in `ROADMAP.md` is carried out.

## Logging rules

- Add new entries in chronological order.
- Preserve previous entries; record corrections as new entries.
- Distinguish an implementation milestone from a validated numerical result.
- Record the code tested, test conditions, observed result, interpretation, and next action.
- Do not mark a roadmap decision as resolved unless its pre-registered experiment and decision rule have been completed.

## Entries

### 2026-10-03 — State-vector simulation foundation

- **Roadmap connection:** Preparation for E0 (deterministic benchmark and invariant audit) and E1 (classical RK4).
- **Status:** Implementation milestone; not yet a completed roadmap experiment.
- **Code added:** `bodies_state_vector.py`, created beside the existing `bodies.py`. The original file was left unchanged.
- **Change:** Positions and velocities are now stored in one authoritative NumPy state vector. Each body uses six consecutive entries in the order `[x, y, z, vx, vy, vz]`.
- **State size:** The simulator creates one Sun plus `n` orbiting bodies, so the vector contains `6 * (n + 1)` entries. At the current `n = 10`, it contains 66 entries.
- **Derivative model:** `state_derivative(state)` returns the complete ordinary-differential-equation derivative `[vx, vy, vz, ax, ay, az]` for every body without mutating the supplied state.
- **Integrator behavior:** The accepted state is still advanced with the existing semi-implicit Euler order: update velocity from acceleration first, then update position using the new velocity.
- **Energy behavior:** Kinetic, gravitational potential, and total energy are calculated from the same authoritative state vector used by the integrator. The existing gravitational constant and softening model were preserved.
- **Display behavior:** `Body` objects retain mass, radius, color, and Tkinter canvas information. After each accepted physics step, positions and velocities are copied from the state vector into those display objects.
- **Verification:** The new file compiled successfully. A two-body numerical smoke test produced a 12-entry state and a 12-entry derivative, equal-and-opposite x accelerations of approximately `+/-0.00498131`, and finite kinetic, potential, and total energies.
- **Interpretation:** The physics state can now be evaluated at temporary trial values without corrupting the accepted simulation state. This is the structural prerequisite for RK4 stages, modified midpoint substeps, Richardson extrapolation, and Gragg-Bulirsch-Stoer extrapolation.
- **Limitations:** This milestone does not implement RK4, Richardson extrapolation, modified midpoint, or GBS. Random initial conditions also mean E0 reproducibility requirements are not yet satisfied.
- **Next action:** Create the deterministic, non-GUI E0 benchmark harness and verify analytic invariant calculations before replacing the Euler baseline with RK4.

### 2026-10-04 — Classical RK4 implementation and benchmark-A smoke test

- **Roadmap connection:** Partial implementation and validation work for E1 (classical RK4). D0/E0 remains the formal active frontier.
- **Status:** E1 implementation milestone with one deterministic convergence check; E1 is not resolved.
- **Code added:** `bodies_rk4.py`, created beside `bodies_state_vector.py`. It inherits the existing state-vector simulator so the Tkinter interface, body creation, force law, energy calculations, drawing, and controls remain the same.
- **Baseline retained:** `bodies_state_vector.py` remains unchanged as the semi-implicit Euler baseline.
- **Integrator change:** `rk4_step(state, dt)` evaluates four complete trial derivatives: `k1` at the accepted state, `k2` and `k3` at half-step trial states, and `k4` at a full-step trial state. It combines them with weights `1, 2, 2, 1`.
- **Accepted-state safety:** The incoming state is copied before the RK4 stages. The live accepted state is replaced only after all four stages return successfully.
- **Work measurement:** Every complete N-body right-hand-side call increments `acceleration_evaluations`. One RK4 physics step was verified to use exactly four acceleration evaluations.
- **Structural verification:** The file compiled successfully; the input state remained byte-for-byte unchanged during `rk4_step`; the returned state used separate storage; and all returned values were finite.
- **Benchmark A smoke test:** An equal-mass circular two-body orbit was integrated for one analytic orbital period using 20, 40, 80, and 160 fixed steps. State-vector errors were approximately `5.45746e-2`, `2.31638e-3`, `1.10653e-4`, and `5.84447e-6`.
- **Observed convergence order:** Successive estimates were approximately `4.558`, `4.388`, and `4.243`. The finest comparison lies inside E1's required `3.5–4.5` interval and trends toward the classical fourth-order result.
- **Interpretation:** The RK4 stage construction and accepted-state handling behave correctly on the initial deterministic two-body check. This does not yet prove E1 across the complete benchmark suite.
- **Current source configuration:** The inherited state-vector source currently sets `n = 25`, so an ordinary GUI run creates 25 random orbiting bodies plus the Sun and uses 156 state entries.
- **Limitations:** Benchmarks B and C, Euler cost/error comparisons, energy and momentum curves, and cost-versus-error plots have not yet been produced. The random Tkinter initialization is not a substitute for E0's deterministic benchmark harness.
- **Next action:** Complete E0, then run the pre-registered E1 fixed-step sweep on deterministic benchmarks A–C and generate the proof outputs before changing D1's status.

### 2026-10-04 — E1 A–C benchmark runner, proof plots, and pre/post audit

- **Roadmap connection:** Additional E1 evidence. D0/E0 remains the formal active frontier because deterministic setup and invariant auditing must be established independently before D1 can be resolved.
- **Status:** The E1 code and proof-output machinery are implemented. E1 remains unresolved pending the formal E0 gate and review of the eccentric-case asymptotic range.
- **Pre-change audit:** Before adding benchmark code, the existing Euler and RK4 implementations were run for 400 fixed steps against a tight DOP853 reference on circular two-body, eccentric two-body, and scaled figure-eight cases.
- **Pre-change circular result:** Euler/RK4 relative final-state errors were approximately `1.094902e-3` and `9.414165e-9`; maximum relative kinetic-energy errors were `1.564866e-2` and `3.860209e-9`; maximum relative total-energy drifts were `2.455258e-4` and `1.660909e-10`.
- **Pre-change eccentric result:** Euler/RK4 relative final-state errors were approximately `8.702131e-3` and `3.334418e-5`; maximum relative kinetic-energy errors were `1.865555e-2` and `3.800241e-5`; maximum relative total-energy drifts were `6.791936e-2` and `5.581972e-6`.
- **Pre-change figure-eight result:** Euler/RK4 relative final-state errors were approximately `3.383413e-2` and `2.908582e-7`; maximum relative kinetic-energy errors were `5.067686e-2` and `4.628368e-7`; maximum relative total-energy drifts were `6.399181e-3` and `3.366993e-8`.
- **Code added:** `bodies_rk4.py` now includes deterministic benchmark cases A–C, the inherited semi-implicit Euler baseline, fixed-step sweeps at H, H/2, H/4, and H/8, a tight SciPy DOP853 reference, convergence-order calculation, acceleration-evaluation counting, kinetic-energy reference error, total-energy drift, linear-momentum drift, CSV output, and two proof figures.
- **Post-change audit:** The 400-step numerical results after adding the benchmark and plotting code match the pre-change values. The RK4 stepping equations and ordinary GUI path were not altered.
- **GUI verification:** A hidden Tkinter smoke test created 26 bodies from the current `n = 25` setting, produced 156 state entries, completed one physics step, and recorded exactly four acceleration evaluations.
- **Observed RK4 orders:** At the finest H/2 comparison, circular, eccentric, and figure-eight orders were approximately `4.114`, `4.571`, and `4.002`. Circular and figure-eight are inside the expected fourth-order region. The eccentric estimate is close but slightly above the registered upper bound, indicating that an additional finer step should be tested before using it as formal decision evidence.
- **Same-step improvement:** At 400 steps, RK4 reduced final-state error relative to Euler by approximately `1.16e5` times for circular, `261` times for eccentric, and `1.16e5` times for figure-eight. It used four times as many acceleration evaluations.
- **Equal-work finding:** At 400 total acceleration evaluations, RK4 was approximately `364` times more accurate than Euler for circular and `358` times more accurate for figure-eight. For eccentric motion, coarse RK4 was only `0.435` times as accurate as Euler at that work budget, meaning Euler was better at that one coarse budget.
- **Interpretation:** RK4 is highly effective after the time step is small enough to resolve the motion, but fourth-order weighting cannot rescue stage samples that skip over a rapid close-passage acceleration change. Accuracy per step and accuracy per acceleration evaluation are different questions.
- **Generated evidence:** `rk4_benchmark_results.csv`, `rk4_convergence_comparison.png`, and `rk4_energy_comparison.png` were written beside the simulation files.
- **Improvement needed:** Add at least one finer eccentric step, deterministic seeding and invariant checks under E0, adaptive local-error estimation and step rejection for close approaches, and long-duration symplectic comparison before choosing a final integrator.
- **Expected effect of later work:** Richardson extrapolation plus modified midpoint in GBS should improve close-passage resolution when coupled to adaptive macro-step rejection. It should reduce trajectory and total-energy errors but will not guarantee exact or bounded long-term energy behavior; the planned symplectic experiment remains necessary for that question.
- **Next action:** Complete E0, extend the eccentric sweep into its stable asymptotic range, and then decide whether D1 satisfies its pre-registered convergence and Pareto-frontier rules.

### 2026-10-05 — E0 and E1 completed; RK4 baseline finalized for E2

- **Roadmap connection:** E0/D0 and E1/D1 were evaluated against their pre-registered rules. Both passed, moving the active frontier to E2/D2.
- **Status:** `bodies_rk4.py` is finalized as the deterministic Euler/RK4 baseline for the standalone Richardson extrapolation experiment. Richardson extrapolation has not yet been implemented.
- **Eccentric refinement:** The eccentric benchmark now runs 800 and 1,600 steps in addition to 50, 100, 200, and 400. The scaled phase-space RK4 order changed from `4.581` at 800 steps to `4.407` at 1,600 steps, entering the registered `3.5–4.5` interval.
- **Angular momentum:** Total angular momentum is calculated as `sum(r cross m*v)`. Drift is divided by a characteristic initial angular-momentum scale so zero-net-angular-momentum cases remain measurable without division by zero.
- **Linear momentum correction:** Linear-momentum drift is now divided by a characteristic initial momentum scale instead of being reported only as an absolute number.
- **Dimensionally consistent trajectory error:** Position and velocity are compared with the DOP853 reference separately. Their relative errors are combined as `sqrt((position_error^2 + velocity_error^2) / 2)`, replacing the old norm that mixed position and velocity units.
- **Deterministic GUI:** Every Tkinter reset now uses seed `20261005` while restoring Python's external random-generator state afterward. The resulting 25-body-plus-Sun physical state has SHA-256 `79db620223b8ef0d73c21d4efe06793908557b1b93918b41000fc94b0d60c39e`.
- **E0 repeated-state result:** Benchmarks A–C and two separately generated seeded 25-body states produced identical hashes and arrays. Euler and RK4 received identical initial states and masses.
- **E0 analytic invariant result:** The circular two-body kinetic, potential, total-energy, linear-momentum, and angular-momentum values matched the hand formulas with maximum reported relative error `0.000e+00`, below the required `1e-12`.
- **E0 force-symmetry result:** Center-of-mass acceleration was `0.000e+00`, below the required `1e-12`.
- **E0 scheduling result:** One hundred RK4 steps produced a bitwise-identical state when executed as one block or in irregular frame-sized chunks with energy and encounter diagnostics sampled between steps. Repeated Tkinter drawing did not alter the physics state, and reset reproduced the original state exactly.
- **Encounter diagnostics:** Every stored trajectory now reports minimum unsoftened pair separation and maximum softened gravitational acceleration. For the finest eccentric runs, Euler/RK4 minimum separations were approximately `5.48399` and `5.48329`, while maximum accelerations were approximately `3.166e-2` and `3.167e-2`.
- **Runtime:** Fixed-step integration runtime is now recorded independently from acceleration-evaluation count. Runtime is supporting evidence; acceleration evaluations remain the primary work metric.
- **E1 convergence result:** Finest scaled phase-space RK4 orders were approximately `4.114` for circular two-body, `4.407` for eccentric two-body, and `4.124` for scaled figure-eight. All satisfy the registered `3.5–4.5` range.
- **E1 work result:** RK4 used exactly four acceleration evaluations per physics step and occupied the accuracy-versus-acceleration-evaluation Pareto frontier for all three benchmark cases, exceeding the requirement of at least two.
- **Invariant result:** At the finest runs, maximum scaled linear-momentum errors remained at zero or approximately `1e-15`. Maximum scaled angular-momentum errors were approximately `8.35e-11` for circular RK4, `6.86e-10` for eccentric RK4, and `3.88e-9` for figure-eight RK4.
- **Proof outputs refreshed:** `rk4_benchmark_results.csv`, `rk4_convergence_comparison.png`, and `rk4_energy_comparison.png` now contain the scaled trajectory metrics, angular momentum, deterministic refinements, runtime, and encounter diagnostics.
- **Decision triggered:** D0 resolved with outcome `pass`. D1 resolved with outcome `validated baseline`. D2 is now active.
- **Remaining work:** E2 must still demonstrate first-to-second-order Richardson cancellation and calibrate its error estimate. E3–E7 and the long-duration/close-encounter research exit conditions remain incomplete.
- **Next action:** Implement E2 separately from RK4 and modified midpoint: compare one explicit-Euler step over H with two H/2 steps, extrapolate using the first-order error model, and verify approximately second-order global convergence on a scalar ODE before benchmark A.

### 2026-10-05 — VS Code save conflict reconciled

- **Cause:** VS Code held older unsaved buffers while newer versions of `bodies_state_vector.py` and `bodies_rk4.py` had been written to disk, triggering the editor's newer-file save protection.
- **Recovery:** Exact copies of both unsaved buffers and both newer disk files were preserved under `.vscode-conflict-recovery-2026-10-05` before merging.
- **User edits recovered:** The unsaved buffers changed the orbiting-body count from `25` to `20`, the deterministic seed from `20261005` to `202764`, and the intended Sun mass from `1000` to `100`.
- **Consistency correction:** The Sun mass was changed to `100` in the inherited state-vector GUI source as well as the RK4 seeded snapshot. This prevents the visual simulation and E0 audit from silently testing different physical systems.
- **Current GUI configuration:** 20 orbiting bodies plus one Sun, 126 state-vector entries, seed `202764`, and Sun mass `100`.
- **New reproducibility result:** The merged 20-body state reproduces SHA-256 `f4f80d2a30296dd4c77e8123fa461e4b783e33872fa94e57bbe15ad6ec551443`. The Tkinter state and headless seeded snapshot are exactly equal.
- **Validation:** Both Python files compile. Deterministic reset, one-step RK4 evaluation count, E0 reproducibility/invariant checks, and all E1 convergence/Pareto checks pass after the merge.
- **Historical note:** Earlier log entries describing 25 planets, seed `20261005`, Sun mass `1000`, or hash `79db6202...` remain valid records of the configuration tested at that time but are superseded for current runs by this entry.
- **Roadmap effect:** D0 and D1 remain resolved; D2 remains active.

### 2026-10-05 — Automatic GUI plots disabled

- **Change:** `bodies_rk4.py` now sets `SHOW_STARTUP_PLOTS = False`.
- **Behavior:** Starting the normal Tkinter simulation no longer creates or refreshes the three embedded energy plots. The simulation canvas, RK4 stepping, energy calculations, terminal energy reports, and status line continue to run.
- **Benchmark behavior:** `python bodies_rk4.py --benchmark` still generates the CSV, convergence figure, and invariant/encounter figure when explicitly requested.
- **Re-enabling:** Set `SHOW_STARTUP_PLOTS = True` in `NBodyApp` to restore the inherited startup plots.
- **Roadmap effect:** No decision changed; D2 remains active.

### 2026-10-05 — Correction: live energy diagrams restored

- **Clarification:** The plots to suppress were the benchmark output files, not the live energy diagrams embedded in the Tkinter simulation.
- **GUI behavior:** Restored the inherited kinetic, potential, and total-energy diagrams in the running simulation window.
- **Benchmark behavior:** `--benchmark` now prints the benchmark results without writing CSV or PNG files by default.
- **Explicit output:** Add `--save-benchmark-files` (or provide `--output-dir`) when saved benchmark tables and plots are wanted.
- **Roadmap effect:** No experiment decision changed; only output behavior was corrected.

### 2026-10-05 — Velocity Verlet comparison pre-registered

- **Change:** Added D1.1/E1.1 for a reproducible, equal-duration seeded comparison and D1.2/E1.2 for a separate Velocity Verlet implementation and preliminary comparison against Euler and RK4.
- **Planned module:** E1.2 will create `bodies_velocity_verlet.py`, reusing the original `bodies.py` model and interface where compatible while keeping its integration update independent from `bodies_rk4.py`.
- **Reason for placement:** E1.2 follows the shared comparison harness so all methods receive identical initial states, then precedes Richardson extrapolation so Velocity Verlet is available as an independent baseline throughout later work.
- **Scope distinction:** E1.2 validates second-order convergence, reversibility, equal-cost accuracy, and preliminary energy behavior. E5 remains the later 10,000-period decision experiment comparing Velocity Verlet against RK4 and GBS.
- **Current frontier:** D1.1 is active; D1.2 is pending; D2 remains pre-registered and resumes after both supplemental stages.
- **Implementation status:** Planning only. No simulation source files were changed and no numerical outcome has been claimed.

### 2026-10-06 — Friend-contributed Velocity Verlet code connected and corrected

- **Implementation:** Added the annotated `bodies_velocity_verlet.py` module. Normal execution opens the inherited Tkinter simulation with Velocity Verlet; the headless Euler/Verlet comparison runs only with `--benchmark`.
- **Shared initialization:** Added `create_system(...)` to `bodies.py` so the original Euler GUI and the new comparator use one Sun/planet generator instead of duplicating random draw order and orbital-velocity setup.
- **Configuration correction:** Consolidated the inconsistent Sun masses (`200` in `bodies.py`, `1000` in the state-vector GUI, and `100` in the RK4 snapshot/contributed script) on the intended shared value `SUN_MASS = 100.0`.
- **Numerical corrections:** The comparator records energy at t = 0, identifies the original method as semi-implicit Euler, uses a guarded energy normalization, accepts explicit run parameters instead of global state, tracks encounter diagnostics and acceleration evaluations, and reuses Velocity Verlet's ending acceleration.
- **Side-effect correction:** Importing or normally launching the module no longer starts two one-million-step jobs, creates `nbody_results`, writes CSV/PNG files, or opens a standalone plot. Saving and plot display are explicit options.
- **Validation:** The vectorized force and softened energy calculations agree with `bodies.py`; GUI and headless seeded states match; the RK4 GUI now matches its headless seeded snapshot; E0 passes; and a 1,000-step smoke comparison produced maximum sampled normalized energy errors of approximately `8.24e-10` for Velocity Verlet and `1.98e-5` for semi-implicit Euler.
- **Decision status:** E1.2 implementation has started but is not validated. Full fixed-duration timestep convergence, reversibility, equal-cost RK4 comparison, and long-duration tests remain outstanding.

### 2026-10-06 — RK4 added to the shared energy comparison

- **Implementation:** Added an annotated array-based classical RK4 step to `bodies_velocity_verlet.py` and included RK4 in `run_comparison(...)` beside semi-implicit Euler and Velocity Verlet.
- **Fairness:** All three methods receive independent copies of one identical seeded state and use the same dt, number of steps, final physical time, and diagnostic sample times.
- **Plot behavior:** The signed normalized energy-error and total-energy panels now overlay Euler, RK4, and Velocity Verlet. File creation remains opt-in.
- **Work accounting:** RK4 records exactly four integrator acceleration evaluations per physics step. Accepted-state acceleration used only for sampled encounter diagnostics is excluded consistently from the integrator-work count.
- **Validation:** One RK4 array step agrees with the existing state-vector RK4 implementation to floating-point tolerance. In a 1,000-step smoke run at dt `0.01`, maximum sampled normalized energy error was approximately `1.98e-5` for semi-implicit Euler, `2.90e-16` for RK4, and `8.24e-10` for Velocity Verlet.
- **Interpretation:** The smoke result verifies wiring but does not establish a generally superior method; fixed-duration timestep sweeps, equal-work comparisons, reversibility, and long-duration drift tests remain required by E1.2/E5.

### 2026-10-06 — Correction: three-method overlay moved to Error.py

- **Clarification:** The Euler/Velocity-Verlet/RK4 energy comparison belongs in `Error.py`, not in `bodies_velocity_verlet.py` or `bodies_rk4.py`.
- **Correction:** Removed RK4 comparison handling from `bodies_velocity_verlet.py` and replaced the pre-existing top-level million-step contents of `Error.py` with the corrected comparison program.
- **Plot colors:** Semi-implicit Euler is blue, Velocity Verlet is orange, and RK4 is green on both the signed normalized energy-error panel and total-energy panel.
- **Behavior:** Running `Error.py` displays the comparison; importing it does nothing. CSV/PNG creation remains disabled unless `--save-results` or `--output-dir` is supplied.
- **Validation:** All three methods use identical seeded initial states and sample times. The RK4 step agrees with `bodies_rk4.py`, records four acceleration evaluations per step, and both plot panels contain the expected three labeled colored lines.

### 2026-10-06 — Seed-22 million-step energy comparison completed

- **Configuration:** Ran `Error.py` with seed `22`, `1,000,000` steps, dt `0.01`, sampling every `1,000` steps, and final physical time `10,000`.
- **Outputs:** Saved separate semi-implicit Euler, Velocity Verlet, and RK4 CSV files plus `energy_comparison_three_methods.png` under `nbody_results`.
- **Integrity:** Every CSV contains the common 11-column schema, 1,001 data samples from t = 0 through t = 10,000, and a final step of 1,000,000. The PNG is 1800×1260 and visibly contains all three labeled lines on both panels.
- **Energy result:** Semi-implicit Euler ended at `-1.45708%` signed normalized energy error with `6.14443%` maximum sampled absolute error. Velocity Verlet ended at `+0.0012459%` with `0.41184%` maximum. RK4 ended at `-0.0189899%`, which was also its maximum sampled absolute error.
- **Work/runtime:** Euler used `1,000,001` acceleration evaluations in `31.793 s`; Velocity Verlet used `1,000,001` in `33.486 s`; RK4 used `4,000,000` in `135.303 s`.
- **Interpretation:** At equal dt and final time, RK4 had the smallest maximum sampled energy error, while Velocity Verlet had the smallest final signed energy error and used approximately one quarter of RK4's force evaluations. This single seeded run is evidence for further equal-work and timestep-sweep comparisons, not a final method decision.

### 2026-10-06 — E1.1 enacted and passed

- **Where it runs:** E1.1 now runs headlessly in `Error.py` from PowerShell/terminal using `python Error.py --e1-1 --seed <seed> --no-show`, or from Jupyter by importing `run_e1_1_experiment(...)`. It never runs in the Tkinter frame loop.
- **Configuration:** Seed `22`, fixed T = `100`, common physical sampling interval `1`, dt values `0.02`, `0.01`, `0.005`, and `0.0025`, plus a reference RK4 run at dt `0.00125`.
- **Initial state:** Every method and timestep used SHA-256 state hash `3002d7e83450ba955882cc402a96f07bd18dc974dee340a8b6d4d073e8a16ef2`; repeated seed generation was bitwise identical.
- **Decision checks:** Every run recorded t = 0 energy, shared the same physical sample times, and ended at T = `100`. Ten-times-denser diagnostic sampling produced bitwise-identical final positions, velocities, and shared-time energy values for all three methods.
- **Convergence evidence:** Velocity Verlet's successive scaled-position orders were `1.9850`, `1.9959`, and `1.9989`; semi-implicit Euler approached first order; RK4 errors decreased at approximately fifth order relative to the selected finite-step RK4 reference over this interval, so E1.1 does not reinterpret the separately validated E1 RK4 order.
- **Outputs:** Wrote 12-row summary and 1,212-row energy-history CSVs, a PASS audit, signed and logarithmic absolute energy curves, and cost-versus-error plots under `nbody_results/e1_1_seed22`.
- **Decision:** D1.1 resolved with `comparison harness validated`. D1.2 is active; reversibility and equal-work checks remain before D2.

### 2026-10-06 — Integrators extracted from Error.py and E1.1 revalidated

- **Purpose:** Make `Error.py` describe the comparison and its measured errors instead of reimplementing the numerical methods it evaluates.
- **Shared numerical layer:** Added `nbody_core.py`. It contains the common `RunResult`, sample-field schema, vectorized acceleration and invariant diagnostics, validation, diagnostic sampling, force-evaluation accounting, and headless run loop. It contains no Tkinter code and no Euler, Velocity Verlet, or RK4 update formula.
- **Euler ownership:** Added `initial_conditions(...)`, `semi_implicit_euler_step(...)`, and `run_euler(...)` to `bodies.py`. The existing Tkinter Euler application remains available and retains the same physical constants and update behavior.
- **Velocity Verlet ownership:** `bodies_velocity_verlet.py` now exposes `velocity_verlet_step(...)` and `run_velocity_verlet(...)`. Its existing `run(method, ...)` entry point remains as a backward-compatible Euler/Verlet dispatcher.
- **RK4 ownership:** `bodies_rk4.py` now exposes a reusable `rk4_step(...)`, uses it in the Tkinter state-vector application, and provides `rk4_array_step(...)` plus `run_rk4(...)` for headless comparisons.
- **Error.py responsibility:** `Error.py` imports the three runners through `METHOD_RUNNERS`; it retains experiment setup, state hashing, fixed-duration and sampling audits, scaled errors, observed orders, plotting, output, and command-line handling. Its length decreased from 1,121 to 921 lines.
- **Exact-equivalence test:** Against locally reconstructed pre-refactor formulas for 500 steps at seed `22` and dt `0.01`, every method produced bitwise-identical final position and velocity arrays. All maximum component differences were `0.0`.
- **Compatibility checks:** All five affected modules compile. A 20-step three-method `Error.py` run passed, the standalone Euler/Velocity-Verlet benchmark path passed without creating files, and a 10-step state-vector RK4 benchmark returned 40 acceleration evaluations.
- **Full E1.1 rerun:** Seed `22`, T = `100`, sample interval `1`, dt values `0.02`, `0.01`, `0.005`, and `0.0025`, and reference RK4 dt `0.00125` completed with an overall PASS. The refreshed output contains 12 summary rows and 1,212 history rows plus the audit and three plots.
- **State-hash correction:** The older saved E1.1 output used hash `3002d7e8...`. Before this refactor, the current `bodies.py` source had already drifted to 20 orbiting bodies and `SUN_MASS = 500.0`; its seed-22 state is `4f1a825b748d423fdb075fad7c57ef8837e008701931fd1df5650574a08deef9`. The refactor preserved the current initializer and methods exactly, so the changed artifact hash records that pre-existing physical-configuration change rather than a refactor-induced numerical change.
- **Decision status:** D1.1 remains resolved and D1.2 remains active. Reversibility and equal-work validation are still the next numerical tasks.

### 2026-10-06 — bodies.py and bodies_state_vector.py consolidated

- **Canonical representation:** Every body now occupies one row of a floating-point state array with shape `(N, 6)` and order `[x, y, z, vx, vy, vz]`. The constant masses use a separate `(N,)` array. `STATE_WIDTH`, `POSITION`, and `VELOCITY` now have one definition in `nbody_core.py`.
- **Authoritative state:** `bodies.NBodyApp.state` is the sole physical source of truth for Tkinter. `Body` instances retain color, radius, and canvas identity and receive a one-way state-to-display synchronization after accepted steps.
- **Duplicate implementation removed:** `bodies_state_vector.py` is now a small compatibility module re-exporting the canonical implementation from `bodies.py` and `nbody_core.py`; it contains no duplicate `Body`, `NBodyApp`, force, energy, or Euler code.
- **Common physics:** `nbody_core.py` now computes the canonical state derivative and diagnostics. `bodies.py`, `bodies_velocity_verlet.py`, and `bodies_rk4.py` operate on the same state shape and masses. `Error.py` continues to receive `final_positions` and `final_velocities` through views of `RunResult.final_state`.
- **RK4 benchmark migration:** Stored benchmark trajectories now have shape `(sample, body, 6)`. The SciPy DOP853 boundary alone flattens and restores the state because `solve_ivp` requires a one-dimensional vector. E0 and E1 calculations consume the restored canonical shape.
- **Exact numerical comparison:** For seed `22`, dt `0.01`, and 500 steps, Euler, Velocity Verlet, and RK4 each matched their former separate-array formulas bit-for-bit with maximum component difference `0.0`.
- **Performance check:** A same-process 5,000-step RK4 comparison measured `0.782 s` for the former separate-array loop and `0.815 s` for the canonical runner, approximately 4% overhead, while preserving a bitwise-identical final state.
- **GUI checks:** Hidden Tkinter tests advanced Euler, Velocity Verlet, and RK4 once. All held `(21, 6)` state arrays, changed state, and matched every mirrored `Body` coordinate and velocity exactly. Velocity Verlet recorded two acceleration evaluations on its first cached step; RK4 recorded four.
- **Benchmark checks:** E0 passed all repeated-hash, analytic-invariant, force-symmetry, shared-state, and scheduling checks. E1 passed with finest RK4 orders `4.113898`, `4.406931`, and `4.123635`, exactly four evaluations per RK4 step, and three Pareto-frontier cases.
- **E1.1 rerun:** The full fixed-T seed-22 run passed every audit. The method metrics and convergence table match the preceding physical configuration. The canonical serialization hash is `d48c47b4831f7fb438ab91cdfbfd9fe566b063fe6819d76db67e708f8fcdd4b7`; the hash change from `4f1a825b...` is caused only by interleaving each body's position and velocity bytes in canonical row order.
- **Decision status:** D1.1 remains resolved. D1.2 remains active with reversibility and equal-work checks pending.

### 2026-10-06 — Compatibility wrapper removed after Euler-file rename

- **Reason:** The canonical `(N, 6)` state-vector implementation already lives in `nbody_core.py` and the Euler application. `bodies_state_vector.py` contained only re-exports and no independent simulation logic, and no active Python module imported it.
- **Current file layout:** The Euler application is now named `bodies_Implicit_Euler.py`. `Error.py`, `bodies_rk4.py`, and `bodies_velocity_verlet.py` import their shared initializer, Tkinter base class, and Euler runner directly from that module.
- **File reduction:** Removed `bodies_state_vector.py`; its former functionality remains available through `bodies_Implicit_Euler.py` and `nbody_core.py` without an extra compatibility file.
- **Decision status:** No numerical-method decision changed. D1.1 remains resolved, and D1.2 remains active with reversibility and equal-work checks pending.

### 2026-10-06 — Direct Tkinter launches repaired after module consolidation

- **Cause:** RK4, Velocity Verlet, and the comparison program imported `sandbox_Orbit.bodies_Implicit_Euler`. Running a solver file directly places `sandbox_Orbit` itself on Python's search path, not its parent, so Python could not resolve `sandbox_Orbit` as a package and stopped before Tkinter initialized.
- **Repair:** `bodies_rk4.py`, `bodies_velocity_verlet.py`, and `Error.py` now import the sibling module directly as `bodies_Implicit_Euler`.
- **Tkinter proof:** Hidden real-window tests initialized both method-specific applications and advanced one step. RK4 produced a `(21, 6)` state, incremented the step counter, changed the state, and recorded four acceleration evaluations. Velocity Verlet did the same and recorded two first-step acceleration evaluations.
- **Decision status:** No numerical-method decision changed. D1.2 remains active.

### 2026-10-06 — E1.2 Velocity Verlet validation completed

- **Where it runs:** E1.2 runs headlessly in `Error.py` with `python Error.py --e1-2 --no-show`, or from Jupyter through `run_e1_2_experiment(...)`; it does not depend on Tkinter frame timing.
- **Experiment coverage:** Benchmarks A–C use 200, 400, 800, and 1,600 steps per benchmark duration, a 12,800-step RK4 reference, exact equal-work budgets of 400–3,200 acceleration evaluations, forward/reverse integrations for all three methods, and ten-duration Velocity Verlet invariant histories.
- **Convergence:** Velocity Verlet's finest observed trajectory orders were `1.999973` for the circular two-body case, `1.999121` for the eccentric two-body case, and `2.001539` for the scaled figure-eight case.
- **Reversibility:** Velocity Verlet round-trip errors stayed at approximately `2e-15` to `6e-14`, passing the `1e-10` roundoff-floor criterion. RK4's non-self-adjoint round-trip error decreased with refinement, while semi-implicit Euler remained substantially less reversible.
- **Energy behavior:** Over ten benchmark durations, maximum relative-energy errors were `1.964e-11`, `1.901e-4`, and `6.061e-6`; fitted energy-change fractions were `0.01147`, `0.002573`, and `0.003488`, all below the pre-registered `0.25` limit. Maximum angular-momentum error norms remained below `4.4e-14`.
- **Equal work:** Every requested acceleration-evaluation budget matched exactly. RK4 had the smallest trajectory error in 11 of 12 comparisons; Velocity Verlet was best in the 400-evaluation eccentric case. This validates Velocity Verlet as a structure-preserving comparator without displacing RK4 as the high-order teaching baseline.
- **Outputs:** Saved convergence, equal-work, reversibility, long-energy summary, and long-invariant-history CSV files; a PASS audit; and accuracy/work, reversibility, and invariant PNG plots under `nbody_results/e1_2`.
- **Decision:** D1.2 resolved with outcome `validated comparator`. D2 standalone Richardson extrapolation is now active; E5 retains Velocity Verlet for the later long-horizon decision experiment.

### 2026-10-06 — E2 failure diagnosed and E2.1 Richardson refinement validated

- **Implementation:** Added a standalone `--e2` path to `Error.py`. It applies explicit-Euler step doubling and the first-order Richardson formula `2*fine - coarse` first to `y' = y`, then to circular benchmark A against an independent 12,800-step RK4 reference. It remains separate from modified midpoint and RK4 integration code.
- **Initial E2 result:** The scalar test passed with Euler order `0.997938`, Richardson order `1.993570`, and estimate calibration `0.997144`. Benchmark A failed at 20–320 coarse steps with finest orders `0.823406` and `1.400857`; those failed outputs are preserved under `nbody_results/e2`.
- **Failure diagnosis:** Benchmark A's approximately 398-unit duration made the initial coarse steps approximately `19.91` down to `1.244`, outside explicit Euler's clean leading-error regime. No extrapolation coefficient was changed.
- **E2.1 result:** A separately registered 320–5,120-step refinement produced finest Euler order `0.987642`, Richardson order `1.947539`, and estimate calibration `0.983264`, passing all unchanged thresholds. Successful outputs are under `nbody_results/e2_1_refined`.
- **Decision:** D2 resolved with outcome `validated`. D3 modified-midpoint sequence validation is now active.

### 2026-10-10 — E3 modified-midpoint sequence implemented and validated

- **Where it runs:** E3 runs headlessly in `Error.py` with `python Error.py --e3 --no-show`, or from Jupyter through `run_e3_experiment(...)`; it never runs in the Tkinter frame loop.
- **Implementation:** Added the explicit midpoint starter, symmetric two-step recurrence, endpoint-smoothing formula, and polynomial extrapolation table evaluated at `x = (H/n)^2`. The experiment uses even substep counts `2,4,6,8,10,12,14,16`, scalar `H=1`, benchmark A/B `H=T/20`, and independent 32,768-step RK4 references.
- **Measured orders:** Finest base orders were `1.992350` (scalar), `1.999892` (circular), and `1.998359` (eccentric). First-extrapolation orders were `4.289226`, `4.306085`, and `4.299711`. Second-extrapolation orders were `6.999214`, `7.035009`, and `7.021428`. All satisfy the pre-registered second-, fourth-, and higher-even-order bands.
- **Endpoint smoothing:** At `n=16`, smoothing reduced scalar error from `4.053e-3` to `1.764e-3`, circular error from `1.289e-4` to `7.658e-5`, and eccentric error from `2.169e-4` to `8.612e-5`.
- **Safety checks:** Every recurrence and extrapolation state remained finite. No adaptive stepping, coefficient tuning, or accepted-state mutation was introduced.
- **Outputs:** Saved a 24-row CSV, PASS audit, and three-panel convergence plot under `nbody_results/e3`.
- **Decision:** D3 resolved with outcome `validated`. D4 adaptive polynomial GBS is now active.

### 2026-10-10 — E4.0 adaptive GBS controller implemented and validated

- **Where it runs:** The adaptive solver is headless in `bodies_gbs.py`; its registered shake-down runs through `python Error.py --e4-0 --no-show` or by importing `run_e4_0_experiment(...)` in Jupyter. It is not connected to the Tkinter frame loop.
- **Implementation:** Added endpoint-smoothed modified-midpoint sequences, polynomial extrapolation at zero substep size, mixed absolute/relative component scaling, transactional acceptance/rejection, bounded step-size updates, and work-aware order selection. `Error.py` now imports the E3 midpoint/extrapolation operations from this single solver implementation.
- **Transactional safety:** A two-period macro-step restricted to substep counts 2 and 4 was forcibly rejected at tolerance `1e-12`. The caller's input and returned rejected state were both bitwise unchanged. Every normally accepted step had scaled local-error norm at most one, every run ended at the exact requested final time within `1e-12`, and all states remained finite.
- **Tolerance response:** Scalar endpoint errors were `8.589e-11`, `1.910e-14`, and `1.910e-14` at tolerances `1e-6`, `1e-8`, and `1e-10`. Circular-orbit scaled trajectory errors were `2.020e-4`, `8.318e-7`, and `5.617e-9`, using 303, 320, and 560 derivative evaluations.
- **Invariant response:** Circular-orbit maximum relative energy errors were `8.484e-6`, `9.882e-8`, and `3.225e-10`; maximum relative angular-momentum errors were `1.275e-5`, `1.485e-7`, and `4.846e-10`. The tightest run used six accepted and one rejected macro-step, selecting orders 12 through 16.
- **Repeatability:** Repeated numerical summaries excluding wall-clock timing, complete attempt histories, and audit results were identical. E3 and the short three-method comparison continued to pass.
- **Outputs:** Saved summary, attempt-history, and accepted-state invariant-history CSVs; PASS audit; tolerance/work, controller-history, and invariant-history plots under `nbody_results/e4_0`.
- **Decision:** E4.0 passed and is resolved as `validated controller`. D4 remains active; full E4 must still test 100-period trajectory/invariant accuracy and work against RK4 before any GUI integration.

### 2026-10-10 — E4 original 100-period grid completed but did not reach target

- **Registered setup:** Benchmark A ran for exactly 100 analytic periods. GBS used tolerances `1e-6`, `1e-8`, `1e-10`, and `1e-12`; RK4 used 50, 100, 200, and 400 steps per period. The unchanged decision targets were scaled trajectory error `1e-8` and GBS maximum relative energy error `1e-8`.
- **Safety result:** Every state remained finite, every run reached the same final time, and every accepted GBS step had local scaled error norm at most one.
- **GBS result:** Trajectory error decreased from `2.116` to `8.631e-3`, `9.218e-5`, and `5.185e-7` as tolerance tightened. The finest point used 52,160 derivative evaluations and had maximum relative energy error `2.612e-10`.
- **RK4 result:** Trajectory error decreased from `3.666e-1` to `1.160e-2`, `3.721e-4`, and `1.224e-5` as resolution increased. The finest point used 160,000 acceleration evaluations and had maximum relative energy error `5.555e-9`.
- **Decision:** Neither method reached the required trajectory target, so E4 is preserved as an inconclusive FAIL rather than declaring a winner from trend extrapolation. Outputs remain under `nbody_results/e4`.
- **Registered follow-up:** E4.1 changes resolution only: GBS tolerance `1e-14` and RK4 at 800, 1,600, and 3,200 steps per period. Algorithms, controller coefficients, error norm, targets, and physical duration remain unchanged. If either method still fails to qualify, D4 stops without another unregistered extension.

### 2026-10-10 — E4.1 resolution refinement passed and D4 resolved

- **GBS result:** At tolerance `1e-14`, GBS completed 100 analytic circular periods with scaled trajectory error `2.113e-9`, maximum relative energy error `9.576e-13`, maximum relative angular-momentum error `1.439e-12`, 896 accepted macro-steps, one rejected attempt, and 71,760 derivative evaluations.
- **RK4 result:** The 800- and 1,600-step-per-period runs remained above the trajectory target at `4.208e-7` and `1.556e-8`. RK4 first qualified at 3,200 steps per period with trajectory error `5.867e-10`, maximum relative energy error `1.486e-13`, and 1,280,000 acceleration evaluations.
- **Matched-target comparison:** Both qualifying runs were finite, ended at the same exact physical time, and met the `1e-8` trajectory target. GBS also met its `1e-8` energy target and used approximately `17.84x` fewer evaluations than qualifying RK4.
- **Interpretation:** RK4 achieved lower absolute errors at its qualifying point, but GBS crossed the registered target much more cheaply. This supports GBS as the high-accuracy adaptive candidate for regular finite-horizon orbits; it does not answer the symplectic long-horizon or close-encounter questions.
- **Outputs:** Separate refined summary, attempt history, invariant history, PASS audit, work/accuracy plot, and invariant plot are under `nbody_results/e4_1_refined`. The original E4 FAIL remains preserved under `nbody_results/e4`.
- **Decision:** D4 resolved with outcome `GBS candidate`. D5 and E5 are now active for the long-horizon GBS/RK4/Velocity-Verlet structure-preservation comparison. No GBS Tkinter integration was made during these headless experiments.

### 2026-10-10 — E5 long-horizon symplectic comparison completed

- **Where it runs:** E5 runs headlessly with `python Error.py --e5 --no-show` or by importing `run_e5_experiment(...)` in Jupyter. It does not run in the Tkinter frame loop.
- **Registered setup:** Benchmark A ran for 10,000 analytic periods at approximately 400 force evaluations per period: GBS tolerance `1e-10`, RK4 at 100 steps per period, and Velocity Verlet at 400 steps per period. The methods used 3,866,080, 4,000,000, and 4,000,001 evaluations respectively, a maximum deviation of `2.26%` from mean work.
- **Velocity Verlet result:** Maximum relative energy error was `5.026e-9`; fitted-change/envelope was `0.008627`; last-quarter/first-quarter envelope was `0.9998`; and slope t-statistic was `-0.2226`. It passed both pre-registered bounded-energy rules and neither significant-drift rule. Its 100-period reversal error was `1.846e-11`.
- **GBS result:** Maximum relative energy error was `4.667e-6`; fitted-change/envelope was `1.000`; envelope ratio was `4.000`; and slope t-statistic was `2.727e7`. It met the significant secular-drift rule. Its reversal error was `1.844e-4`.
- **RK4 result:** Maximum relative energy error was `5.741e-4`; fitted-change/envelope was `1.000`; envelope ratio was `4.026`; and slope t-statistic was `-1.434e4`. It met the significant secular-drift rule. Its reversal error was `2.258e-2`.
- **Trajectory limitation:** Equal-work terminal scaled trajectory errors were `0.9090` for GBS, `1.7957` for RK4, and `1.5662` for Velocity Verlet. The decision concerns bounded long-horizon invariant behavior, not uniformly accurate phase.
- **Outputs:** Saved a summary CSV, 50,328-row complete invariant history, 48,326-row GBS attempt history, PASS audit, complete energy-history plot, and phase/work/reversibility plot under `nbody_results/e5`.
- **Decision:** D5 resolved with outcome `long-horizon symplectic`. M-SYM is selected for regular long-duration systems; GBS remains the high-accuracy finite-horizon candidate. D6 is active because close-encounter behavior remains untested. No Tkinter implementation changed.

### 2026-10-10 — E6.0 close-encounter benchmark and reference gate passed

- **Registered encounter:** Two equal unit masses began at `(-10,-0.25)` and `(10,0.25)` with opposing x velocities `+0.5` and `-0.5`, using the project's `G=1`, softening length `1`, and duration `40`.
- **Reference validation:** The tight DOP853 trajectory reached minimum separation `0.230858` and maximum acceleration `0.384871`. References at `(rtol,atol)=(1e-12,1e-14)` and `(2e-13,2e-15)` disagreed by `1.051e-12` in scaled endpoint state and `1.239e-13` in outgoing relative-velocity angle, passing both `1e-9` limits.
- **GBS response:** At tolerances `1e-6`, `1e-8`, and `1e-10`, endpoint errors were `4.392e-5`, `4.706e-8`, and `4.997e-9`; angle errors were `2.221e-5`, `2.357e-8`, and `4.617e-10`. Runs used 9/3, 14/4, and 15/5 accepted/rejected steps. The tightest run's minimum near-encounter step was `0.09214` of its median far-field step.
- **Outputs:** Saved summary, complete GBS attempt history, tight-reference timeline, PASS audit, encounter timeline, and controller-response plot under `nbody_results/e6_0`.
- **Decision:** E6.0 resolved as `validated encounter`; D6 remains active. REBOUND 5.2.2 was subsequently installed from its compatible wheel so IAS15 can be tested, with built-in gravity disabled and the shared acceleration function supplied as a counted callback.
- **Registered follow-up:** E6 fixes pure GBS tolerance `1e-10`, IAS15 epsilon `1e-10`, hybrid far step `0.5`, and switch radius `5*SOFTENING`, with unchanged `1e-8` trajectory/angle/energy thresholds.

### 2026-10-10 — E6 close-encounter method decision completed

- **Where it runs:** Headlessly with `python Error.py --e6 --no-show`, or by importing `run_e6_experiment()` in Jupyter. It does not run inside Tkinter.
- **Pure GBS:** At tolerance `1e-10`, endpoint error was `4.997e-9`, outgoing-angle error was `4.617e-10`, maximum relative energy error was `6.249e-9`, and work was 1,583 force evaluations. All registered physical thresholds passed.
- **IAS15 reference:** REBOUND 5.2.2 used epsilon `1e-10`, disabled built-in gravity, and called the shared softened force 90,004 times while landing at 2,001 common diagnostic times. It agreed with tight DOP853 to `3.622e-13` in endpoint state and `3.197e-14` in outgoing angle; maximum relative energy error was `1.296e-15`.
- **Registered hybrid:** The fixed `0.5` far-field Verlet / near-field GBS rule switched twice and used 975 evaluations. It failed with endpoint error `1.763e-4`, angle error `1.012e-4`, maximum energy error `1.649e-3`, and maximum switching-interval energy change `4.941e-4`. No coefficients or thresholds were changed after observing this result.
- **Decision:** D6 resolved as `pure adaptive sufficient`. Use GBS for close encounters and high-accuracy finite horizons; retain Velocity Verlet for regular long horizons from D5. The tested hybrid is rejected, and D7 is not triggered because exact discrete-energy preservation is not a hard requirement.
- **Outputs:** `nbody_results/e6` contains the method summary, invariant history, hybrid mode log, audit, invariant plot, and error-versus-work plot.

### 2026-10-10 — Research decisions handed off to build specifications

- **Manifesto:** Locked the resolved M-GBS path into `MANIFESTO.md`, with GBS selected for adaptive close-encounter/high-accuracy work and Velocity Verlet retained for regular long horizons. RK4 remains the teaching baseline; the failed automatic hybrid and conditional exact-energy branch remain excluded.
- **Specifications:** Completed Canonical Physics, Integrator Suite, Execution & Diagnostics, Tkinter Simulator, and Experiment & Export SPECs under `specs/`. Corrected deterministic scenario generation ownership so it is defined with Canonical Physics and consumed by execution and presentation layers.
- **Validation:** The cascade validator returned PASS for the roadmap, manifesto, and all five SPECs. All current Python modules also compiled successfully. No simulator implementation was changed during this specification-only step.
- **Next build phase:** Produce code-grounded design documents from the SPECs, resolve each SPEC's recorded open questions deliberately, then generate module-level agent guidance before implementation.
