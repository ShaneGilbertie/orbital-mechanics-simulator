# Tkinter Simulator SPEC

## Purpose

Fulfill the manifesto’s **Tkinter presentation layer** capability by providing an interactive desktop window that selects an explicit integrator, advances accepted physics independently of redraw timing, renders canonical state, and displays live invariant behavior without duplicating numerical methods or creating benchmark artifacts at startup.

## Scope

This module must own window construction, controls, validation feedback, canvas projection and drawing, method and scenario selection, seeded reset, start/pause/single-step scheduling, display scaling, status text, and embedded live energy diagrams.

### Non-goals

- Never implement forces, energy formulas, Euler, RK4, Velocity Verlet, modified midpoint, Richardson extrapolation, GBS, or reference solvers.
- Never run convergence sweeps, E0–E6 benchmarks, IAS15, or DOP853 from the animation loop.
- Never create CSV, PNG, or benchmark directories during import or normal startup.
- Never select or switch methods automatically during a run.
- Never use wall-clock frame delay as the numerical timestep.
- Never make display objects authoritative physical state.

## Inherited invariants

- Keep one authoritative canonical state vector; canvas objects must mirror it.
- Keep physics updates separate from Tkinter drawing so interface timing never changes trajectory.
- Record energy at time zero before the first physics step.
- Expose explicit GBS, Velocity Verlet, RK4, and Euler selection; never switch methods automatically.
- Use Velocity Verlet for regular long-horizon presets and GBS for close-encounter/high-accuracy presets through user-visible guidance, not hidden selection.
- Invalidate Velocity Verlet acceleration cache after reset, state replacement, mass change, force change, or method change.
- Show live energy diagrams without creating benchmark files.
- Keep imports side-effect free; create a window only from an explicit application entry point.

## Interfaces / contracts

### Application construction

- Consume a Tk root and injected scenario, execution, diagnostics, and integrator interfaces.
- Construct no root at module import.
- Own all Tk variables and widgets within one application instance.

### User controls

- Provide scenario selection, seed input, body-count input for seeded scenarios, integrator selection, timestep for fixed-step methods, tolerance for GBS, simulation speed or steps-per-frame, start/pause, single step, reset, and quit.
- Clearly label GBS as adaptive/high accuracy and Velocity Verlet as fixed-step/long horizon.
- Keep RK4 and Euler available as teaching/comparison methods.
- Disable or ignore method-inapplicable controls visibly rather than silently repurposing them.

### Reset contract

- Parse and validate all requested scenario inputs before replacing accepted state.
- Request a fresh independent scenario from Canonical Physics.
- Reset simulation time, step count, method state, histories, initial diagnostics, trails, and display objects atomically.
- Record and display time-zero diagnostics before enabling the first update.
- Reproduce the displayed seed and initial-state hash.

### Physics scheduling contract

- Schedule UI callbacks through Tkinter’s event loop.
- Advance a configured number of physics steps or accepted adaptive advances per callback.
- Pass an explicit numerical timestep or GBS tolerance independent of callback delay.
- Pause by scheduling no further physics updates while keeping the UI responsive.
- Cancel pending callbacks during reset, method change, and window close.
- Draw only after accepted state advances.

### Rendering contract

- Read positions from the accepted canonical state and project them deterministically into canvas coordinates.
- Keep display scaling, centering, trails, colors, and body radii visual only.
- Preserve randomized or assigned body colors across frames until reset.
- Never clip, reflect, wrap, or otherwise change physical positions because of canvas boundaries.

### Live diagnostics contract

- Display method, scenario, seed/hash, simulation time, accepted step count, acceleration evaluations, kinetic energy, potential energy, total energy, and signed relative energy error.
- Display GBS accepted/rejected attempts, selected order, and current/next macro-step when GBS is active.
- Embed energy curves in the application window and update them from sampled accepted diagnostics.
- Bound displayed history or redraw decimation without altering the full numerical run result.

## Dependencies

- Depend on Canonical Physics for scenarios and state contracts.
- Depend on Integrator Suite through public method contracts only.
- Depend on Execution & Diagnostics for accepted advancement, histories, and work accounting.
- Depend on Tkinter and Matplotlib’s Tk-compatible embedding layer.
- Depend on no Experiment & Export filesystem behavior for normal operation.

## Tech stack (this module)

- Use Python 3.13 or newer and standard-library Tkinter/ttk.
- Use Matplotlib’s Tk canvas for embedded live plots.
- Use NumPy arrays only through injected canonical run state; never duplicate force calculations.
- Use Tkinter `after` callbacks for cooperative scheduling and cancellation.

## Requirements & behavior

1. Launching the application must show one responsive window with a valid time-zero state and no physics step taken.
2. Importing the module must not create a root, window, plot, file, directory, or simulation.
3. Start must begin scheduled advancement; pause must halt advancement without losing accepted state.
4. Single step must perform exactly one selected method advance while paused.
5. Reset with unchanged inputs must reproduce state, masses, colors policy, initial diagnostics, and initial-state hash.
6. Changing seed must visibly change the displayed seed/hash and regenerate only after reset or explicit apply action.
7. Method changes must pause, clear incompatible reusable method state, and preserve or reset accepted physical state according to one explicit UI policy.
8. Fixed-step timestep and GBS tolerance controls must reject invalid values before advancement.
9. Frame rate, window resize, plot redraw frequency, and steps-per-frame must not alter the final state reached after the same number of physics steps or same physical duration.
10. Canvas boundaries must remain visual and must impose no physical boundary conditions.
11. Live plots must begin at time zero and must use accepted diagnostic samples.
12. GBS rejected attempts must never be drawn as accepted bodies or appended to accepted trajectory trails.
13. UI errors must be readable and recoverable without terminating the application.
14. Long-running per-frame work must be bounded so event processing remains responsive; heavy benchmark runs must remain headless commands.
15. Closing the window must cancel callbacks and release Matplotlib/Tk resources cleanly.
16. Normal startup and shutdown must leave `nbody_results` and all benchmark files unchanged.

## Edge cases & error handling

1. Reject blank, nonnumeric, NaN, infinite, zero, or negative timestep and tolerance values.
2. Reject non-integer seeds and body counts and body counts below Canonical Physics minimum.
3. Prevent duplicate running callback chains after repeated Start clicks.
4. Treat Pause and Reset as idempotent.
5. Handle a reset during animation by cancelling the old callback before replacing state.
6. Handle integrator failure by pausing, preserving the last accepted state, and showing the failure reason.
7. Handle non-finite accepted state as a fatal run error without drawing invalid coordinates.
8. Handle canvas size zero or temporary widget unmapping without changing physics.
9. Decimate or bound plot rendering when history is large while retaining numerical history outside the widget.
10. Handle unavailable Matplotlib embedding with a clear startup error or documented reduced UI mode; never silently substitute a numerical behavior.

## Success criteria (executable)

1. An import-safety test verifies no Tk root, window, file, plot, random-state change, or output is produced by import.
2. A deterministic reset test verifies identical seed/hash/state and time-zero energy on repeated resets.
3. A callback-chain test verifies repeated Start creates only one active scheduled chain and Pause cancels it.
4. A single-step test verifies exactly one method advance and correct acceleration-evaluation increment.
5. A frame-invariance test runs identical physics with different callback delays, window sizes, redraw intervals, and steps-per-frame and verifies identical final state.
6. A sampling-invariance test changes live-plot update frequency and verifies identical accepted state history.
7. A method-cache test verifies Velocity Verlet cache invalidation on every required reset or replacement event.
8. A GBS-visibility test verifies accepted/rejected counts, selected order, macro-step, and work update from solver records while rejected endpoints are never drawn.
9. A boundary test moves bodies beyond every canvas edge and verifies physical coordinates and velocities remain unchanged by drawing.
10. A startup-artifact test hashes the filesystem before and after normal launch/close and verifies no benchmark CSV or PNG was created.
11. A close-encounter UI smoke test runs GBS without freezing and displays accepted states through the registered encounter.
12. A long-horizon UI smoke test runs Velocity Verlet and maintains responsive pause/reset controls.

## Open questions

- Choose the final control layout and user-facing terminology for methods and their settings.
- Choose whether changing methods preserves current accepted state or requires an explicit reset; the UI must make the chosen policy unmistakable.
- Choose the maximum live-history points and plot-decimation strategy.
- Choose deterministic color assignment from seed versus colors stored in scenario data.
- Choose the default scenario and method shown at startup from the manifesto’s production presets.
