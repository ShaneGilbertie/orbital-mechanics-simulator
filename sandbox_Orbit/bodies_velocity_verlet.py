"""Velocity Verlet extension and Euler comparison for the N-body simulator.

Normal use:
    python bodies_velocity_verlet.py

This opens the same Tkinter window as ``bodies_Implicit_Euler.py`` but replaces its
semi-implicit Euler step with Velocity Verlet.  Importing this module does
not run a benchmark, create a directory, write a CSV, or open a plot.

Optional headless Euler/Velocity-Verlet comparison:
    python bodies_velocity_verlet.py --benchmark

Optional saved CSV and PNG files:
    python bodies_velocity_verlet.py --benchmark --save-results

The comments are deliberately detailed so each part of the numerical method
can be followed without having to compare this file line-by-line with the
original pasted script.
"""

import argparse
import csv
import random
import tkinter as tk
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from bodies_Implicit_Euler import (
    NBodyApp as EulerNBodyApp,
    initial_conditions,
    n as ORBITING_BODY_COUNT,
    run_euler,
)
from nbody_core import (
    DEFAULT_DT,
    DEFAULT_PROGRESS_EVERY,
    DEFAULT_SAMPLE_EVERY,
    DEFAULT_SEED,
    DEFAULT_STEPS,
    G,
    POSITION,
    SAMPLE_FIELDS,
    SOFTENING,
    VELOCITY,
    RunResult,
    accelerations,
    diagnostics,
    run_headless,
)


# ---------------------------------------------------------------------------
# Shared numerical settings
# ---------------------------------------------------------------------------
# These imported defaults preserve the contributed script's intent.  The long
# job only runs with --benchmark; importing this module remains side-effect free.


class VelocityVerletApp(EulerNBodyApp):
    """Use Velocity Verlet while inheriting the original Tkinter interface."""

    def __init__(self, root, seed=DEFAULT_SEED):
        # The accepted acceleration can be reused by the following step.
        # It must be cleared whenever the bodies are reset.
        self.seed = seed
        self.acceleration_evaluations = 0
        self._cached_accelerations = None
        self.initial_kinetic = 0.0
        self.initial_potential = 0.0
        self.initial_total = 0.0
        self.energy_scale = 1.0

        super().__init__(root)
        self.root.title("Velocity Verlet N-Body Simulation")

    def reset(self):
        """Rebuild the same seeded bodies and invalidate cached acceleration."""

        self.acceleration_evaluations = 0
        self._cached_accelerations = None

        # bodies_Implicit_Euler.py intentionally uses Python's global random generator.
        # Save and restore its state so this seeded reset does not alter random
        # behavior in another module that imports this one.
        previous_random_state = random.getstate()
        random.seed(self.seed)
        try:
            super().reset()
        finally:
            random.setstate(previous_random_state)

        # bodies_Implicit_Euler.py has already recorded the t=0 energy during reset.  Keep
        # that value as the conservation reference instead of using step 1.
        self.initial_kinetic = self.latest_kinetic
        self.initial_potential = self.latest_potential
        self.initial_total = self.latest_total
        self.energy_scale = max(
            abs(self.initial_total),
            abs(self.initial_kinetic) + abs(self.initial_potential),
            np.finfo(float).tiny,
        )

    def _evaluate_accelerations(self):
        """Evaluate the inherited force law and count the numerical work."""

        self.acceleration_evaluations += 1
        return super().accelerations()

    def step(self):
        """Advance one fixed step with the kick-drift-kick Verlet map.

        1. Kick velocities by half a step using acceleration at x(t).
        2. Drift positions by a full step using the half-step velocities.
        3. Recalculate acceleration from the new positions x(t + dt).
        4. Finish the velocity kick with that new acceleration.

        The acceleration from step 3 is exactly the acceleration needed at
        the start of the next physics step, so it is cached and reused.
        """

        dt = self.dt.get()

        if self._cached_accelerations is None:
            self._cached_accelerations = self._evaluate_accelerations()

        (
            self.state,
            self._cached_accelerations,
            evaluations_used,
        ) = velocity_verlet_step(
            self.state,
            self.masses,
            dt,
            self._cached_accelerations,
        )
        self.acceleration_evaluations += evaluations_used
        self.time += dt
        self.step_count += 1
        self.sync_bodies_from_state()
        self.record_energy()

        if self.step_count in (1, 100, 1000):
            self.print_energy_report()

    def print_energy_report(self):
        """Report energy drift from t=0, not from the already-advanced step 1."""

        kinetic, potential, total = self.calculate_energy()
        change = total - self.initial_total
        normalized_error = change / self.energy_scale

        print()
        print(f"Velocity Verlet energy report at step {self.step_count}")
        print("-" * 47)
        print(f"Kinetic energy:            {kinetic:.6f}")
        print(f"Gravitational potential:   {potential:.6f}")
        print(f"Total energy:              {total:.6f}")
        print(f"Change from t=0:           {change:.6e}")
        print(f"Normalized signed error:   {normalized_error:.6e}")

    def draw(self):
        """Use the inherited drawing code and identify the active method."""

        super().draw()
        self.status.configure(
            text=(
                f"{self.status.cget('text')} | "
                f"Method: Velocity Verlet | Seed: {self.seed} | "
                f"Acceleration evaluations: {self.acceleration_evaluations}"
            )
        )


def velocity_verlet_step(
    state,
    masses,
    dt,
    current_acceleration,
):
    """Advance canonical state by one kick-drift-kick Verlet step."""

    state[:, VELOCITY] += 0.5 * dt * current_acceleration
    state[:, POSITION] += dt * state[:, VELOCITY]
    current_acceleration = accelerations(state[:, POSITION], masses)
    state[:, VELOCITY] += 0.5 * dt * current_acceleration
    return state, current_acceleration, 1


def run_velocity_verlet(
    *,
    initial_state=None,
    seed=DEFAULT_SEED,
    number=ORBITING_BODY_COUNT,
    steps=DEFAULT_STEPS,
    dt=DEFAULT_DT,
    sample_every=DEFAULT_SAMPLE_EVERY,
    progress_every=DEFAULT_PROGRESS_EVERY,
    show_progress=False,
):
    """Run Velocity Verlet headlessly from a supplied or seeded state."""

    if initial_state is None:
        initial_state = initial_conditions(seed, number)

    return run_headless(
        "Velocity Verlet",
        velocity_verlet_step,
        initial_state=initial_state,
        steps=steps,
        dt=dt,
        sample_every=sample_every,
        progress_every=progress_every,
        show_progress=show_progress,
        uses_cached_acceleration=True,
    )


def run(
    method,
    *,
    initial_state=None,
    seed=DEFAULT_SEED,
    number=ORBITING_BODY_COUNT,
    steps=DEFAULT_STEPS,
    dt=DEFAULT_DT,
    sample_every=DEFAULT_SAMPLE_EVERY,
    progress_every=DEFAULT_PROGRESS_EVERY,
    show_progress=False,
):
    """Backward-compatible Euler/Verlet dispatcher for existing callers."""

    method_names = {
        "Euler": "Semi-implicit Euler",
        "Semi-implicit Euler": "Semi-implicit Euler",
        "Verlet": "Velocity Verlet",
        "Velocity Verlet": "Velocity Verlet",
    }
    if method not in method_names:
        raise ValueError(
            "method must be 'Semi-implicit Euler' or 'Velocity Verlet'"
        )

    settings = {
        "initial_state": initial_state,
        "seed": seed,
        "number": number,
        "steps": steps,
        "dt": dt,
        "sample_every": sample_every,
        "progress_every": progress_every,
        "show_progress": show_progress,
    }
    if method_names[method] == "Semi-implicit Euler":
        return run_euler(**settings)
    return run_velocity_verlet(**settings)


def run_comparison(
    *,
    seed=DEFAULT_SEED,
    number=ORBITING_BODY_COUNT,
    steps=DEFAULT_STEPS,
    dt=DEFAULT_DT,
    sample_every=DEFAULT_SAMPLE_EVERY,
    progress_every=DEFAULT_PROGRESS_EVERY,
    show_progress=False,
):
    """Run both methods from independent copies of one identical state."""

    shared_initial_state = initial_conditions(seed, number)
    results = {}
    for method in ("Semi-implicit Euler", "Velocity Verlet"):
        results[method] = run(
            method,
            initial_state=shared_initial_state,
            steps=steps,
            dt=dt,
            sample_every=sample_every,
            progress_every=progress_every,
            show_progress=show_progress,
        )
    return results


def plot_energy_comparison(results, *, seed, steps, dt):
    """Build and return the energy figure without saving or showing it."""

    figure, axes = plt.subplots(
        2,
        1,
        figsize=(10, 7),
        sharex=True,
    )

    for name, result in results.items():
        data = result.samples
        axes[0].plot(
            data["time"],
            100.0 * data["relative_energy_error"],
            label=name,
        )
        axes[1].plot(
            data["time"],
            data["total"],
            label=name,
        )

    axes[0].set_ylabel("Signed normalized energy error (%)")
    axes[0].axhline(0.0, color="gray", linewidth=0.7)
    axes[1].set_ylabel("Total energy")
    axes[1].set_xlabel("Simulated time")

    for axis in axes:
        axis.legend()
        axis.grid(alpha=0.25)

    figure.suptitle(
        f"N-body comparison: {steps:,} steps, dt={dt:g}, seed={seed}"
    )
    figure.tight_layout()
    return figure


def save_results(results, output_directory, *, seed, steps, dt, figure):
    """Save benchmark CSV/PNG files only after an explicit user request."""

    output_directory = Path(output_directory).resolve()
    output_directory.mkdir(parents=True, exist_ok=True)

    for name, result in results.items():
        slug = name.lower().replace("-", "_").replace(" ", "_")
        path = output_directory / (
            f"{slug}_seed{seed}_dt{dt:g}_steps{steps}.csv"
        )
        with path.open("w", newline="", encoding="utf-8") as stream:
            writer = csv.writer(stream)
            writer.writerow(SAMPLE_FIELDS)
            for row_index in range(len(result.samples["step"])):
                writer.writerow(
                    result.samples[field][row_index]
                    for field in SAMPLE_FIELDS
                )
        print(f"Saved table: {path}")

    plot_path = output_directory / "energy_comparison.png"
    figure.savefig(plot_path, dpi=180)
    print(f"Saved plot:  {plot_path}")


def print_summary(results):
    """Print the final and maximum sampled energy error for each method."""

    print()
    print("Energy comparison summary")
    print("=" * 72)
    for name, result in results.items():
        error = result.samples["relative_energy_error"]
        print(
            f"{name}: final={100.0 * error[-1]:+.6g}% | "
            f"max sampled={100.0 * np.max(np.abs(error)):.6g}% | "
            f"acceleration evaluations={result.acceleration_evaluations:,} | "
            f"runtime={result.elapsed_seconds:.3f}s"
        )


def run_gui(seed=DEFAULT_SEED):
    """Open the inherited Tkinter simulator with Velocity Verlet stepping."""

    root = tk.Tk()
    VelocityVerletApp(root, seed=seed)
    root.mainloop()


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Open the Velocity Verlet GUI or explicitly run the headless "
            "Euler/Velocity-Verlet energy comparison."
        )
    )
    parser.add_argument(
        "--benchmark",
        action="store_true",
        help="run the headless comparison instead of opening Tkinter",
    )
    parser.add_argument("--seed", type=int, default=DEFAULT_SEED)
    parser.add_argument("--steps", type=int, default=DEFAULT_STEPS)
    parser.add_argument("--dt", type=float, default=DEFAULT_DT)
    parser.add_argument(
        "--sample-every",
        type=int,
        default=DEFAULT_SAMPLE_EVERY,
    )
    parser.add_argument(
        "--progress-every",
        type=int,
        default=DEFAULT_PROGRESS_EVERY,
    )
    parser.add_argument(
        "--save-results",
        action="store_true",
        help="save benchmark CSV and PNG files (off by default)",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        help="where to save results; specifying this also enables saving",
    )
    parser.add_argument(
        "--show-plot",
        action="store_true",
        help="show the benchmark plot after the headless run",
    )
    arguments = parser.parse_args()

    if not arguments.benchmark:
        run_gui(arguments.seed)
        return

    results = run_comparison(
        seed=arguments.seed,
        steps=arguments.steps,
        dt=arguments.dt,
        sample_every=arguments.sample_every,
        progress_every=arguments.progress_every,
        show_progress=True,
    )
    print_summary(results)

    save_requested = (
        arguments.save_results or arguments.output_dir is not None
    )
    if save_requested or arguments.show_plot:
        figure = plot_energy_comparison(
            results,
            seed=arguments.seed,
            steps=arguments.steps,
            dt=arguments.dt,
        )

        if save_requested:
            output_directory = (
                arguments.output_dir
                if arguments.output_dir is not None
                else Path(__file__).resolve().parent / "nbody_results"
            )
            save_results(
                results,
                output_directory,
                seed=arguments.seed,
                steps=arguments.steps,
                dt=arguments.dt,
                figure=figure,
            )

        if arguments.show_plot:
            plt.show()
        else:
            plt.close(figure)
    else:
        print("No files were created. Use --save-results to save CSV/PNG output.")


if __name__ == "__main__":
    main()
