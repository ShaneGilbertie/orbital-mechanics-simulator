# Orbital Mechanics Simulator

I started this project with a question I could picture but didn't yet know how to code. How do I take Newton's laws, put two objects on a screen, and make them fall toward or orbit each other? Once I could do that, I wanted to see what happened with three bodies or a whole system, and how I could tell whether the motion I was seeing was physically plausible.

This is where I keep the simulator and the experiments I use to answer those questions. I worked through the physics and numerical methods step by step, and used ChatGPT to help me work through parts of the Python and Tkinter code I was new to. I keep the equations, implementation, and benchmark results together so I can explain a change and show how I'd test it before building on it.

## Run the simulator

Use Python 3.13 or newer with Tkinter support. From the repository root, install the simulator dependencies:

```sh
python -m pip install -r requirements.txt
```

Choose a Tkinter entry point:

```sh
python sandbox_Orbit/bodies_Implicit_Euler.py
python sandbox_Orbit/bodies_rk4.py
python sandbox_Orbit/bodies_velocity_verlet.py
```

## How the simulation works

1. The interactive setup creates a massive central body and a configurable number of orbiting bodies. Their starting velocities are roughly tangential to the central body. The research benchmarks also include specific, reproducible configurations so I can compare methods from the same starting point.
2. Each body gets one row in a NumPy array, `[x, y, z, vx, vy, vz]`. Masses are stored separately. The shared force calculation adds the contribution of every other body to each body's acceleration.
3. The model uses simulation units with `G = 1` and softened Newtonian gravity. Softening changes the force at short distances and keeps the calculation finite at zero separation. The potential energy uses the same softening, and each pair is counted once.
4. The selected integrator advances positions and velocities by a numerical timestep. The diagnostics track kinetic, potential, and total energy. The benchmark comparisons take their energy baseline at time zero and also track quantities such as momentum, angular momentum, and trajectory error.
5. Tkinter projects the three-dimensional positions onto a two-dimensional canvas. The drawing can change with the window size and display scale. Bodies can leave the visible area. The numerical timestep and the delay between screen refreshes are separate settings.

## Why I kept several integrators

| Method | How it advances the state | What I use it for |
| --- | --- | --- |
| Semi-implicit Euler | Updates velocity from the current acceleration, then advances position with the new velocity. | My starting point and a first-order baseline for seeing timestep error. |
| Classical RK4 | Evaluates four slopes at temporary states and combines them with weights proportional to `1, 2, 2, 1`. | A fourth-order comparison for finite-duration runs. |
| Velocity Verlet | Uses a half velocity kick, full position drift, and final half kick. The ending acceleration can be reused on the next step. | Regular orbits over long times, where bounded energy error matters. |
| Gragg–Bulirsch–Stoer (GBS) | Runs modified midpoint over the same interval at several substep resolutions, extrapolates away leading error terms, and uses an error estimate to accept or retry the interval. | High-accuracy finite runs and the tested close encounter, currently through the headless experiments. |

Watching the energy plots taught me to ask what kind of accuracy I actually need. In the 10,000-period circular benchmark, Velocity Verlet kept its energy error bounded at similar force-evaluation counts, while RK4 and GBS showed secular drift. All three accumulated substantial phase error. In the softened two-body flyby, GBS passed the endpoint, outgoing-angle, and energy thresholds. The tested Verlet/GBS switching rule missed those thresholds. These are results for specific benchmarks, and the experiment log records the settings that produced them.

## Run comparisons

Run a short comparison of the three interactive methods:

```sh
python sandbox_Orbit/Error.py --steps 1000 --sample-every 10 --no-show
```

Add `--save-results` to save the comparison tables and plot. Registered experiment flags save their evidence even with `--no-show`. For the close-encounter experiment, use Python 3.13, the tested REBOUND environment:

```sh
python -m pip install -r requirements-validation.txt
python sandbox_Orbit/Error.py --e6 --no-show
```

Use `--output-dir` to choose a results folder. The default for E6 is `sandbox_Orbit/nbody_results/e6/`.

The experiment flags follow the order in which I built up the numerical work. Use each with `python sandbox_Orbit/Error.py` and add `--no-show` for a terminal-only run.

| Flags | What I was testing |
| --- | --- |
| `--e1-1`, `--e1-2` | Seeded timestep comparisons over the same physical duration, then Velocity Verlet convergence and reversibility. |
| `--e2`, `--e3` | Richardson extrapolation on its own, then the even-power error pattern of modified midpoint. |
| `--e4-0`, `--e4`, `--e4-refined` | GBS rejection and tolerance checks, followed by comparison with RK4 over 100 periods. |
| `--e5` | Energy drift, phase, and reversibility over long runs at comparable force work. |
| `--e6-0`, `--e6` | Reference agreement and adaptive step contraction during a close encounter, then the GBS, IAS15, and hybrid comparison. |

I compare methods using both error and work. One force evaluation calculates accelerations for the whole system. An RK4 step requires four evaluations, while a Velocity Verlet step can reuse the previous acceleration. For E6, SciPy DOP853 and REBOUND IAS15 provide independent numerical references using the same softened force. IAS15 was asked to land at every diagnostic output time in that experiment, so its evaluation count includes that extra work.

## Where I keep things

- [Shared physics and diagnostics](sandbox_Orbit/nbody_core.py), [Euler and the original Tkinter app](sandbox_Orbit/bodies_Implicit_Euler.py), [RK4](sandbox_Orbit/bodies_rk4.py), [Velocity Verlet](sandbox_Orbit/bodies_velocity_verlet.py), and [GBS](sandbox_Orbit/bodies_gbs.py) show how the equations become code.
- The [experiment runner](sandbox_Orbit/Error.py) runs the comparisons and produces tables, plots, and audits. The [research roadmap](sandbox_Orbit/Roadmap/logs/ROADMAP.md) records the questions and thresholds, and the [experiment log](sandbox_Orbit/Roadmap/logs/EXPERIMENT_LOG.md) records what happened, including tests that failed.
- The [manifesto](sandbox_Orbit/specs/MANIFESTO.md) and [five implementation specifications](sandbox_Orbit/specs) describe the next build phase. They cover physics, integrators, execution and diagnostics, Tkinter, and experiment exports.
- The [original project outline](README-Orbital-Mechanics.md), [equation notes](docs/02_equations_reference.md), [notebooks](notebooks), and [resource notes](saved_resources) trace the earlier work, from two-body motion to more general N-body systems.

My original notes also explored Pygame, VPython, collisions, and a fully three-dimensional view. The current app uses Tkinter and a two-dimensional projection of a three-dimensional state. My next priority is to make the existing methods and tests easier to work with, using the specifications as a guide.
