import argparse
import csv
import hashlib
import math
import random
import tkinter as tk
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from matplotlib.figure import Figure
from matplotlib.ticker import NullFormatter

from bodies_Implicit_Euler import (
    Body,
    NBodyApp as EulerNBodyApp,
    SUN_MASS,
    create_bodies,
    initial_conditions,
    make_state_vector,
    n as ORBITING_BODY_COUNT,
    semi_implicit_euler_update,
)
from nbody_core import (
    DEFAULT_DT,
    DEFAULT_PROGRESS_EVERY,
    DEFAULT_SAMPLE_EVERY,
    DEFAULT_SEED,
    DEFAULT_STEPS,
    POSITION,
    STATE_WIDTH,
    VELOCITY,
    accelerations,
    run_headless,
    state_derivative as canonical_state_derivative,
)



###
'''
NOTE TO SELF:
The biggest issue for correction in this file is the chaotic system progression. Although generally more accurate than the euler step integration method
it now presents a new issue I am unsure of why it occurs but it is likely that as this simulation is more accurate it is generally more sensitive to initial conditions and yeilds very chatoic
and catastrophic changes in total energy and momentum. In particular visually objects now get stuck in one anothers gravitational wells and are unable to escape.
This is going to need to be corrected either by the later steps, or by adding boundary walls, or by adding collisions into the simulation. If none of these work, then something else will have to be figured out.
'''
###


def rk4_step(state, dt, derivative):
    """Advance any coupled state with one classical fourth-order RK4 step."""

    accepted_state = state.copy()
    k1 = derivative(accepted_state)
    k2 = derivative(accepted_state + 0.5 * dt * k1)
    k3 = derivative(accepted_state + 0.5 * dt * k2)
    k4 = derivative(accepted_state + dt * k3)
    return accepted_state + (dt / 6.0) * (
        k1 + 2.0 * k2 + 2.0 * k3 + k4
    )

class NBodyApp(EulerNBodyApp):
    """Run the state-vector simulator with classical fourth-order RK4."""

    RANDOM_SEED = 202764

    def __init__(self, root):
        self.acceleration_evaluations = 0
        super().__init__(root)
        self.root.title("State-Vector RK4 N-Body Simulation")

    def reset(self):
        """Reset to the same seeded N-body state on every run."""
        self.acceleration_evaluations = 0
        previous_random_state = random.getstate()
        random.seed(self.RANDOM_SEED)
        try:
            super().reset()
        finally:
            random.setstate(previous_random_state)
        self.initial_state_hash = state_hash(self.state, self.masses)

    def state_derivative(self, state):
        """Count and perform one complete N-body right-hand-side evaluation."""
        self.acceleration_evaluations += 1
        return super().state_derivative(state)

    def rk4_step(self, state, dt):
        """Return the state after one classical fourth-order Runge-Kutta step."""
        return rk4_step(state, dt, self.state_derivative)

    def step(self):
        """Advance the accepted state by one RK4 physics step."""
        dt = self.dt.get()

        # Assign only after all four stages have completed successfully.
        self.state = self.rk4_step(self.state, dt)

        self.time += dt
        self.step_count += 1

        self.sync_bodies_from_state()
        self.record_energy()

        if self.step_count in (1, 100, 1000):
            self.print_energy_report()

    def draw(self):
        """Draw through the inherited UI and display RK4 computational work."""
        super().draw()
        self.status.configure(
            text=(
                f"{self.status.cget('text')} | "
                f"Seed: {self.RANDOM_SEED} | "
                f"Acceleration evaluations: {self.acceleration_evaluations}"
            )
        )


def rk4_nbody_step(
    state,
    masses,
    dt,
    _current_acceleration,
):
    """Advance one canonical N-body state by one RK4 step."""

    def derivative(current_state):
        return canonical_state_derivative(current_state, masses)

    next_state = rk4_step(state, dt, derivative)
    return next_state, None, 4


def run_rk4(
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
    """Run classical RK4 headlessly from a supplied or seeded state."""

    if initial_state is None:
        initial_state = initial_conditions(seed, number)

    return run_headless(
        "RK4",
        rk4_nbody_step,
        initial_state=initial_state,
        steps=steps,
        dt=dt,
        sample_every=sample_every,
        progress_every=progress_every,
        show_progress=show_progress,
        uses_cached_acceleration=False,
    )


@dataclass(frozen=True)
class BenchmarkCase:
    """One deterministic initial state and its integration duration."""

    name: str
    initial_rows: np.ndarray
    masses: np.ndarray
    duration: float


def state_hash(state, masses):
    """Return a reproducibility fingerprint for all physical initial data."""
    digest = hashlib.sha256()
    digest.update(np.asarray(state, dtype=np.float64).tobytes())
    digest.update(np.asarray(masses, dtype=np.float64).tobytes())
    return digest.hexdigest()


def seeded_random_snapshot(
    seed=NBodyApp.RANDOM_SEED,
    number=ORBITING_BODY_COUNT,
):
    """Build the GUI's seeded physical state without creating a window."""
    previous_random_state = random.getstate()
    random.seed(seed)
    try:
        sun = Body(
            x=0.0,
            y=0.0,
            z=0.0,
            mass=SUN_MASS,
            radius=10.0,
            vx=0.0,
            vy=0.0,
            vz=0.0,
            color="#ffd166",
        )
        planets = create_bodies(number)
    finally:
        random.setstate(previous_random_state)

    for body in planets:
        distance = math.hypot(body.x, body.y) or 1.0
        speed = math.sqrt(
            EulerNBodyApp.G * sun.mass / distance
        ) * 0.08
        body.vx += -body.y / distance * speed
        body.vy += body.x / distance * speed

    bodies = [sun, *planets]
    state = make_state_vector(bodies)
    masses = np.array([body.mass for body in bodies], dtype=float)
    return state, masses


def benchmark_cases():
    """Return deterministic circular, eccentric, and three-body cases."""
    radius = 10.0
    mass = 1.0

    # Exact angular speed for two equal masses under the softened force law.
    separation_squared = (2.0 * radius) ** 2
    omega = math.sqrt(
        2.0
        * EulerNBodyApp.G
        * mass
        / (separation_squared + EulerNBodyApp.SOFTENING**2) ** 1.5
    )
    period = 2.0 * math.pi / omega

    circular = np.array(
        [
            [-radius, 0.0, 0.0, 0.0, -omega * radius, 0.0],
            [radius, 0.0, 0.0, 0.0, omega * radius, 0.0],
        ],
        dtype=float,
    )

    eccentric = circular.copy()
    eccentric[:, 4] *= 0.65

    # Scale the standard figure-eight state so the existing softening length
    # is small compared with the orbit while retaining the same force model.
    scale = 10.0
    velocity_scale = 1.0 / math.sqrt(scale)
    figure_eight = np.array(
        [
            [
                -0.97000436 * scale,
                0.24308753 * scale,
                0.0,
                0.466203685 * velocity_scale,
                0.43236573 * velocity_scale,
                0.0,
            ],
            [
                0.97000436 * scale,
                -0.24308753 * scale,
                0.0,
                0.466203685 * velocity_scale,
                0.43236573 * velocity_scale,
                0.0,
            ],
            [
                0.0,
                0.0,
                0.0,
                -0.93240737 * velocity_scale,
                -0.86473146 * velocity_scale,
                0.0,
            ],
        ],
        dtype=float,
    )

    return (
        BenchmarkCase(
            "A circular two-body",
            circular,
            np.ones(2),
            period,
        ),
        BenchmarkCase(
            "B eccentric two-body",
            eccentric,
            np.ones(2),
            period,
        ),
        BenchmarkCase(
            "C scaled figure-eight",
            figure_eight,
            np.ones(3),
            6.32591398 * scale**1.5,
        ),
    )


def make_benchmark_solver(case, app_class):
    """Build a non-GUI solver that reuses the simulation's physics code."""
    solver = app_class.__new__(app_class)
    solver.bodies = []

    for row, mass in zip(case.initial_rows, case.masses):
        solver.bodies.append(
            Body(
                x=float(row[0]),
                y=float(row[1]),
                z=float(row[2]),
                mass=float(mass),
                radius=1.0,
                vx=float(row[3]),
                vy=float(row[4]),
                vz=float(row[5]),
                color="white",
            )
        )

    solver.masses = case.masses.astype(float, copy=True)
    solver.state = make_state_vector(solver.bodies)
    solver.acceleration_evaluations = 0
    return solver


def semi_implicit_euler_step(solver, state, dt):
    """Reproduce the previous file's Euler update for comparison."""
    next_state = state.copy()
    derivative = solver.state_derivative(state)
    return semi_implicit_euler_update(
        next_state,
        dt,
        derivative[:, VELOCITY],
    )


def integrate_fixed(case, method, steps):
    """Integrate one case with a fixed number of Euler or RK4 steps."""
    if method == "RK4":
        solver = make_benchmark_solver(case, NBodyApp)
    elif method == "Euler":
        solver = make_benchmark_solver(case, EulerNBodyApp)
    else:
        raise ValueError(f"Unknown integration method: {method}")

    dt = case.duration / steps
    times = np.linspace(0.0, case.duration, steps + 1)
    states = np.empty((steps + 1, *solver.state.shape), dtype=float)
    states[0] = solver.state
    state = solver.state.copy()

    start_time = time.perf_counter()
    for index in range(steps):
        if method == "RK4":
            state = solver.rk4_step(state, dt)
        else:
            state = semi_implicit_euler_step(solver, state, dt)
        states[index + 1] = state
    runtime_seconds = time.perf_counter() - start_time

    evaluations = (
        solver.acceleration_evaluations
        if method == "RK4"
        else steps
    )
    return solver, times, states, evaluations, runtime_seconds


def energy_series(solver, states):
    """Return kinetic, potential, and total energy for every stored state."""
    energies = np.array(
        [solver.calculate_energy(state) for state in states],
        dtype=float,
    )
    return energies[:, 0], energies[:, 1], energies[:, 2]


def momentum_series(states, masses):
    """Return the complete linear-momentum vector at every sample time."""
    velocities = states[:, :, VELOCITY]
    return np.sum(velocities * masses[None, :, None], axis=1)


def angular_momentum_series(states, masses):
    """Return total angular momentum about the origin at every sample."""
    positions = states[:, :, POSITION]
    velocities = states[:, :, VELOCITY]
    body_momenta = velocities * masses[None, :, None]
    return np.sum(np.cross(positions, body_momenta), axis=1)


def invariant_error_series(states, masses):
    """Return dimensionless linear- and angular-momentum errors."""
    initial_positions = states[0, :, POSITION]
    initial_velocities = states[0, :, VELOCITY]

    linear_scale = float(
        np.sum(masses * np.linalg.norm(initial_velocities, axis=1))
    )
    angular_scale = float(
        np.sum(
            masses
            * np.linalg.norm(initial_positions, axis=1)
            * np.linalg.norm(initial_velocities, axis=1)
        )
    )

    momentum = momentum_series(states, masses)
    angular_momentum = angular_momentum_series(states, masses)
    linear_error = np.linalg.norm(
        momentum - momentum[0],
        axis=1,
    ) / max(linear_scale, 1e-30)
    angular_error = np.linalg.norm(
        angular_momentum - angular_momentum[0],
        axis=1,
    ) / max(angular_scale, 1e-30)
    return linear_error, angular_error


def encounter_diagnostics(states, masses):
    """Return minimum separation and maximum acceleration per sample."""
    minimum_separations = np.empty(states.shape[0], dtype=float)
    maximum_accelerations = np.empty(states.shape[0], dtype=float)
    pair_i, pair_j = np.triu_indices(len(masses), 1)

    for sample_index, sample in enumerate(states):
        positions = sample[:, POSITION]
        pair_displacement = positions[pair_j] - positions[pair_i]
        minimum_separations[sample_index] = float(
            np.min(np.linalg.norm(pair_displacement, axis=1))
        )
        sample_acceleration = accelerations(positions, masses)
        maximum_accelerations[sample_index] = float(
            np.max(np.linalg.norm(sample_acceleration, axis=1))
        )

    return minimum_separations, maximum_accelerations


def scaled_phase_space_errors(state, reference_state):
    """Measure dimensionless position and velocity errors separately."""
    position_error = float(
        np.linalg.norm(state[:, POSITION] - reference_state[:, POSITION])
        / max(np.linalg.norm(reference_state[:, POSITION]), 1e-30)
    )
    velocity_error = float(
        np.linalg.norm(state[:, VELOCITY] - reference_state[:, VELOCITY])
        / max(np.linalg.norm(reference_state[:, VELOCITY]), 1e-30)
    )
    combined_error = math.sqrt(
        0.5 * (position_error**2 + velocity_error**2)
    )
    return position_error, velocity_error, combined_error


def create_reference_solution(case):
    """Create a tight independent DOP853 reference trajectory."""
    try:
        from scipy.integrate import solve_ivp
    except ImportError as error:
        raise RuntimeError(
            "Benchmark mode requires SciPy: pip install scipy"
        ) from error

    solver = make_benchmark_solver(case, EulerNBodyApp)
    solution = solve_ivp(
        lambda _time, state: solver.state_derivative(
            state.reshape((-1, STATE_WIDTH))
        ).reshape(-1),
        (0.0, case.duration),
        solver.state.reshape(-1).copy(),
        method="DOP853",
        dense_output=True,
        rtol=1e-12,
        atol=1e-14,
    )

    if not solution.success:
        raise RuntimeError(
            f"Reference integration failed for {case.name}: "
            f"{solution.message}"
        )

    return solver, solution


def calculate_run_metrics(
    case,
    method,
    steps,
    reference_solver,
    reference_solution,
):
    """Run one fixed-step trial and calculate E1 comparison metrics."""
    solver, times, states, evaluations, runtime_seconds = integrate_fixed(
        case,
        method,
        steps,
    )
    reference_states = reference_solution.sol(times).T.reshape(
        (len(times), len(case.masses), STATE_WIDTH)
    )

    (
        final_position_error,
        final_velocity_error,
        scaled_state_error,
    ) = scaled_phase_space_errors(
        states[-1],
        reference_states[-1],
    )

    kinetic, _potential, total = energy_series(solver, states)
    reference_kinetic, _reference_potential, _reference_total = (
        energy_series(reference_solver, reference_states)
    )

    relative_kinetic_error = np.abs(
        kinetic - reference_kinetic
    ) / np.maximum(np.abs(reference_kinetic), 1e-30)

    initial_total = reference_solver.calculate_energy(
        reference_states[0]
    )[2]
    relative_total_energy_drift = np.abs(
        total - initial_total
    ) / max(abs(initial_total), 1e-30)

    (
        relative_linear_momentum_error,
        relative_angular_momentum_error,
    ) = invariant_error_series(states, case.masses)
    (
        minimum_separation,
        maximum_acceleration,
    ) = encounter_diagnostics(states, case.masses)
    (
        reference_minimum_separation,
        reference_maximum_acceleration,
    ) = encounter_diagnostics(reference_states, case.masses)

    return {
        "benchmark": case.name,
        "method": method,
        "steps": steps,
        "dt": case.duration / steps,
        "acceleration_evaluations": evaluations,
        "runtime_seconds": runtime_seconds,
        "final_position_error": final_position_error,
        "final_velocity_error": final_velocity_error,
        "scaled_state_error": scaled_state_error,
        # Retain the old key for compatibility; it now has a rigorous,
        # dimensionless definition rather than mixing physical units.
        "final_state_error": scaled_state_error,
        "max_kinetic_error": float(np.max(relative_kinetic_error)),
        "max_total_energy_drift": float(
            np.max(relative_total_energy_drift)
        ),
        "max_linear_momentum_error": float(
            np.max(relative_linear_momentum_error)
        ),
        "max_angular_momentum_error": float(
            np.max(relative_angular_momentum_error)
        ),
        "minimum_pair_separation": float(np.min(minimum_separation)),
        "maximum_acceleration": float(np.max(maximum_acceleration)),
        "observed_order": None,
        "times": times,
        "states": states,
        "reference_states": reference_states,
        "kinetic": kinetic,
        "reference_kinetic": reference_kinetic,
        "relative_kinetic_error": relative_kinetic_error,
        "relative_total_energy_drift": relative_total_energy_drift,
        "relative_linear_momentum_error": (
            relative_linear_momentum_error
        ),
        "relative_angular_momentum_error": (
            relative_angular_momentum_error
        ),
        "minimum_separation": minimum_separation,
        "maximum_acceleration_series": maximum_acceleration,
        "reference_minimum_separation": (
            reference_minimum_separation
        ),
        "reference_maximum_acceleration": (
            reference_maximum_acceleration
        ),
    }


def add_observed_orders(rows):
    """Estimate convergence order between each pair of halved time steps."""
    groups = {}
    for row in rows:
        key = (row["benchmark"], row["method"])
        groups.setdefault(key, []).append(row)

    for group in groups.values():
        group.sort(key=lambda row: row["dt"], reverse=True)
        for coarse, fine in zip(group, group[1:]):
            coarse_error = coarse["scaled_state_error"]
            fine_error = fine["scaled_state_error"]
            fine["observed_order"] = math.log(
                coarse_error / fine_error
            ) / math.log(coarse["dt"] / fine["dt"])


def write_benchmark_csv(rows, output_path):
    """Write the numerical E1 proof table without the stored trajectories."""
    fieldnames = (
        "benchmark",
        "method",
        "steps",
        "dt",
        "acceleration_evaluations",
        "runtime_seconds",
        "final_position_error",
        "final_velocity_error",
        "scaled_state_error",
        "final_state_error",
        "max_kinetic_error",
        "max_total_energy_drift",
        "max_linear_momentum_error",
        "max_angular_momentum_error",
        "minimum_pair_separation",
        "maximum_acceleration",
        "observed_order",
    )

    with output_path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow({name: row[name] for name in fieldnames})


def plot_convergence_results(rows, cases, output_path):
    """Plot trajectory convergence and accuracy per acceleration evaluation."""
    figure = Figure(figsize=(12, 9), constrained_layout=True)
    axes = figure.subplots(2, 2)
    method_styles = {
        "Euler": ("tab:orange", "o", "--"),
        "RK4": ("tab:blue", "s", "-"),
    }

    for axis, case in zip(axes.flat[:3], cases):
        for method, (color, marker, linestyle) in method_styles.items():
            selected = sorted(
                (
                    row
                    for row in rows
                    if row["benchmark"] == case.name
                    and row["method"] == method
                ),
                key=lambda row: row["dt"],
            )
            axis.loglog(
                [row["dt"] for row in selected],
                [row["scaled_state_error"] for row in selected],
                color=color,
                marker=marker,
                linestyle=linestyle,
                label=method,
            )

        axis.set_title(case.name)
        axis.set_xlabel("Time step dt")
        axis.set_ylabel("Scaled phase-space error")
        axis.xaxis.set_minor_formatter(NullFormatter())
        axis.grid(True, which="both", alpha=0.3)
        axis.legend()

    cost_axis = axes.flat[3]
    case_colors = {
        case.name: color
        for case, color in zip(cases, ("tab:green", "tab:red", "tab:purple"))
    }
    for case in cases:
        for method, (_color, marker, linestyle) in method_styles.items():
            selected = sorted(
                (
                    row
                    for row in rows
                    if row["benchmark"] == case.name
                    and row["method"] == method
                ),
                key=lambda row: row["acceleration_evaluations"],
            )
            cost_axis.loglog(
                [row["acceleration_evaluations"] for row in selected],
                [row["scaled_state_error"] for row in selected],
                color=case_colors[case.name],
                marker=marker,
                linestyle=linestyle,
                label=f"{case.name[0]} {method}",
            )

    cost_axis.set_title("Accuracy versus gravitational work")
    cost_axis.set_xlabel("Acceleration evaluations")
    cost_axis.set_ylabel("Scaled phase-space error")
    cost_axis.grid(True, which="both", alpha=0.3)
    cost_axis.legend(ncol=2, fontsize=8)

    figure.suptitle("Euler and RK4 fixed-step convergence")
    figure.savefig(output_path, dpi=160)


def plot_energy_results(rows, output_path):
    """Plot energy, invariant, and encounter behavior for eccentric motion."""
    selected = {
        row["method"]: row
        for row in rows
        if row["benchmark"] == "B eccentric two-body"
        and row["steps"] == 400
    }
    euler = selected["Euler"]
    rk4 = selected["RK4"]

    figure = Figure(figsize=(12, 13), constrained_layout=True)
    axes = figure.subplots(3, 2)

    kinetic_axis = axes[0, 0]
    kinetic_axis.plot(
        rk4["times"],
        rk4["reference_kinetic"],
        color="black",
        linewidth=2,
        label="DOP853 reference",
    )
    kinetic_axis.plot(
        euler["times"],
        euler["kinetic"],
        color="tab:orange",
        linestyle="--",
        label="Euler",
    )
    kinetic_axis.plot(
        rk4["times"],
        rk4["kinetic"],
        color="tab:blue",
        label="RK4",
    )
    kinetic_axis.set_title("Kinetic energy trajectory")
    kinetic_axis.set_xlabel("Simulation time")
    kinetic_axis.set_ylabel("Kinetic energy")
    kinetic_axis.grid(True, alpha=0.3)
    kinetic_axis.legend()

    kinetic_error_axis = axes[0, 1]
    for row, color, linestyle in (
        (euler, "tab:orange", "--"),
        (rk4, "tab:blue", "-"),
    ):
        kinetic_error_axis.semilogy(
            row["times"],
            np.maximum(row["relative_kinetic_error"], 1e-18),
            color=color,
            linestyle=linestyle,
            label=row["method"],
        )
    kinetic_error_axis.set_title("Kinetic energy error versus reference")
    kinetic_error_axis.set_xlabel("Simulation time")
    kinetic_error_axis.set_ylabel("Relative kinetic energy error")
    kinetic_error_axis.grid(True, which="both", alpha=0.3)
    kinetic_error_axis.legend()

    total_axis = axes[1, 0]
    for row, color, linestyle in (
        (euler, "tab:orange", "--"),
        (rk4, "tab:blue", "-"),
    ):
        total_axis.semilogy(
            row["times"],
            np.maximum(row["relative_total_energy_drift"], 1e-18),
            color=color,
            linestyle=linestyle,
            label=row["method"],
        )
    total_axis.set_title("Total energy conservation error")
    total_axis.set_xlabel("Simulation time")
    total_axis.set_ylabel("Relative total energy drift")
    total_axis.grid(True, which="both", alpha=0.3)
    total_axis.legend()

    linear_axis = axes[1, 1]
    for row, color, linestyle in (
        (euler, "tab:orange", "--"),
        (rk4, "tab:blue", "-"),
    ):
        linear_axis.semilogy(
            row["times"],
            np.maximum(
                row["relative_linear_momentum_error"],
                1e-18,
            ),
            color=color,
            linestyle=linestyle,
            label=row["method"],
        )
    linear_axis.set_title("Scaled linear-momentum error")
    linear_axis.set_xlabel("Simulation time")
    linear_axis.set_ylabel("Relative error")
    linear_axis.grid(True, which="both", alpha=0.3)
    linear_axis.legend()

    angular_axis = axes[2, 0]
    for row, color, linestyle in (
        (euler, "tab:orange", "--"),
        (rk4, "tab:blue", "-"),
    ):
        angular_axis.semilogy(
            row["times"],
            np.maximum(
                row["relative_angular_momentum_error"],
                1e-18,
            ),
            color=color,
            linestyle=linestyle,
            label=row["method"],
        )
    angular_axis.set_title("Scaled angular-momentum error")
    angular_axis.set_xlabel("Simulation time")
    angular_axis.set_ylabel("Relative error")
    angular_axis.grid(True, which="both", alpha=0.3)
    angular_axis.legend()

    encounter_axis = axes[2, 1]
    separation_line = encounter_axis.plot(
        rk4["times"],
        rk4["reference_minimum_separation"],
        color="tab:green",
        label="Minimum pair separation",
    )[0]
    encounter_axis.set_title("Reference encounter severity")
    encounter_axis.set_xlabel("Simulation time")
    encounter_axis.set_ylabel("Minimum pair separation")
    encounter_axis.grid(True, alpha=0.3)

    acceleration_axis = encounter_axis.twinx()
    acceleration_line = acceleration_axis.plot(
        rk4["times"],
        rk4["reference_maximum_acceleration"],
        color="tab:red",
        linestyle="--",
        label="Maximum acceleration",
    )[0]
    acceleration_axis.set_ylabel("Maximum acceleration")
    encounter_axis.legend(
        [separation_line, acceleration_line],
        ["Minimum pair separation", "Maximum acceleration"],
    )

    figure.suptitle("Eccentric two-body invariant comparison, 400 steps")
    figure.savefig(output_path, dpi=160)


def print_benchmark_table(rows):
    """Print a compact convergence table to the terminal."""
    print()
    print("E1 fixed-step benchmark results")
    print("=" * 128)
    print(
        f"{'Case':25s} {'Method':6s} {'Steps':>6s} {'dt':>10s} "
        f"{'Evals':>7s} {'Position':>11s} {'Velocity':>11s} "
        f"{'Scaled':>11s} {'Energy':>11s} {'Order':>7s}"
    )
    print("-" * 128)

    for row in rows:
        order = row["observed_order"]
        order_text = "-" if order is None else f"{order:.3f}"
        print(
            f"{row['benchmark']:25s} {row['method']:6s} "
            f"{row['steps']:6d} {row['dt']:10.4g} "
            f"{row['acceleration_evaluations']:7d} "
            f"{row['final_position_error']:11.3e} "
            f"{row['final_velocity_error']:11.3e} "
            f"{row['scaled_state_error']:11.3e} "
            f"{row['max_total_energy_drift']:11.3e} "
            f"{order_text:>7s}"
        )

    print()
    print("Finest-step invariant and encounter diagnostics")
    print("=" * 120)
    print(
        f"{'Case':25s} {'Method':6s} {'K error':>12s} "
        f"{'Linear P':>12s} {'Angular L':>12s} "
        f"{'Min separation':>15s} {'Max accel':>12s} {'Runtime':>10s}"
    )
    print("-" * 120)

    for case_name in dict.fromkeys(row["benchmark"] for row in rows):
        for method in ("Euler", "RK4"):
            finest = max(
                (
                    row
                    for row in rows
                    if row["benchmark"] == case_name
                    and row["method"] == method
                ),
                key=lambda row: row["steps"],
            )
            print(
                f"{case_name:25s} {method:6s} "
                f"{finest['max_kinetic_error']:12.3e} "
                f"{finest['max_linear_momentum_error']:12.3e} "
                f"{finest['max_angular_momentum_error']:12.3e} "
                f"{finest['minimum_pair_separation']:15.6g} "
                f"{finest['maximum_acceleration']:12.3e} "
                f"{finest['runtime_seconds']:10.4f}"
            )


def run_e0_audit():
    """Run the deterministic and analytic checks registered for E0."""
    cases_first = benchmark_cases()
    cases_second = benchmark_cases()
    benchmark_hashes_match = all(
        state_hash(
            first.initial_rows,
            first.masses,
        )
        == state_hash(
            second.initial_rows,
            second.masses,
        )
        for first, second in zip(cases_first, cases_second)
    )

    seeded_state_1, seeded_masses_1 = seeded_random_snapshot()
    seeded_state_2, seeded_masses_2 = seeded_random_snapshot()
    seeded_hash_1 = state_hash(seeded_state_1, seeded_masses_1)
    seeded_hash_2 = state_hash(seeded_state_2, seeded_masses_2)
    seeded_hashes_match = (
        seeded_hash_1 == seeded_hash_2
        and np.array_equal(seeded_state_1, seeded_state_2)
        and np.array_equal(seeded_masses_1, seeded_masses_2)
    )

    methods_share_initial_states = True
    for case in cases_first:
        euler_solver = make_benchmark_solver(case, EulerNBodyApp)
        rk4_solver = make_benchmark_solver(case, NBodyApp)
        methods_share_initial_states &= np.array_equal(
            euler_solver.state,
            rk4_solver.state,
        ) and np.array_equal(
            euler_solver.masses,
            rk4_solver.masses,
        )

    circular = cases_first[0]
    circular_solver = make_benchmark_solver(
        circular,
        EulerNBodyApp,
    )
    state_rows = circular_solver.state
    mass = circular.masses[0]
    radius = abs(state_rows[0, 0])
    speed = abs(state_rows[0, 4])
    softened_distance = math.sqrt(
        (2.0 * radius) ** 2 + EulerNBodyApp.SOFTENING**2
    )

    analytic_kinetic = mass * speed**2
    analytic_potential = -EulerNBodyApp.G * mass**2 / softened_distance
    analytic_total = analytic_kinetic + analytic_potential
    analytic_angular = 2.0 * mass * radius * speed

    kinetic, potential, total = circular_solver.calculate_energy(
        circular_solver.state
    )
    linear_momentum = momentum_series(
        circular_solver.state[None, :],
        circular.masses,
    )[0]
    angular_momentum = angular_momentum_series(
        circular_solver.state[None, :],
        circular.masses,
    )[0]

    invariant_relative_error = max(
        abs(kinetic - analytic_kinetic)
        / max(abs(analytic_kinetic), 1e-30),
        abs(potential - analytic_potential)
        / max(abs(analytic_potential), 1e-30),
        abs(total - analytic_total)
        / max(abs(analytic_total), 1e-30),
        np.linalg.norm(linear_momentum),
        abs(angular_momentum[2] - analytic_angular)
        / max(abs(analytic_angular), 1e-30),
        abs(angular_momentum[0]),
        abs(angular_momentum[1]),
    )

    derivative_rows = circular_solver.state_derivative(
        circular_solver.state
    )
    center_of_mass_acceleration = np.linalg.norm(
        np.sum(
            circular.masses[:, None]
            * derivative_rows[:, VELOCITY],
            axis=0,
        )
        / np.sum(circular.masses)
    )

    def advance_with_schedule(chunks, sample_diagnostics):
        solver = make_benchmark_solver(circular, NBodyApp)
        state = solver.state.copy()
        dt = circular.duration / 100.0
        for chunk in chunks:
            for _ in range(chunk):
                state = solver.rk4_step(state, dt)
                if sample_diagnostics:
                    solver.calculate_energy(state)
                    encounter_diagnostics(
                        state[None, :],
                        circular.masses,
                    )
        return state

    direct_state = advance_with_schedule((100,), False)
    chunked_state = advance_with_schedule(
        (3, 1, 7, 2, 11, 5, 13, 17, 19, 22),
        True,
    )
    scheduling_is_bitwise_identical = np.array_equal(
        direct_state,
        chunked_state,
    )

    passed = all(
        (
            benchmark_hashes_match,
            seeded_hashes_match,
            methods_share_initial_states,
            invariant_relative_error <= 1e-12,
            center_of_mass_acceleration <= 1e-12,
            scheduling_is_bitwise_identical,
        )
    )

    result = {
        "passed": passed,
        "benchmark_hashes_match": benchmark_hashes_match,
        "seeded_hashes_match": seeded_hashes_match,
        "seeded_state_hash": seeded_hash_1,
        "methods_share_initial_states": methods_share_initial_states,
        "invariant_relative_error": float(invariant_relative_error),
        "center_of_mass_acceleration": float(
            center_of_mass_acceleration
        ),
        "scheduling_is_bitwise_identical": (
            scheduling_is_bitwise_identical
        ),
    }

    print()
    print("E0 reproducibility and invariant audit")
    print("=" * 52)
    print(f"Overall result:                 {'PASS' if passed else 'FAIL'}")
    print(f"A-C repeated hashes match:     {benchmark_hashes_match}")
    print(
        f"Seeded {ORBITING_BODY_COUNT}-body hashes match:   "
        f"{seeded_hashes_match}"
    )
    print(f"Seeded state SHA-256:          {seeded_hash_1}")
    print(f"Euler/RK4 initial states match:{methods_share_initial_states}")
    print(f"Maximum analytic invariant error: {invariant_relative_error:.3e}")
    print(
        "Center-of-mass acceleration:    "
        f"{center_of_mass_acceleration:.3e}"
    )
    print(
        "Frame/sampling schedule match:  "
        f"{scheduling_is_bitwise_identical}"
    )
    return result


def run_benchmarks(output_directory=None, save_outputs=False):
    """Run E0/E1 benchmarks and optionally save their tables and plots."""
    e0_result = run_e0_audit()
    cases = benchmark_cases()
    rows = []

    for case in cases:
        if case.name == "B eccentric two-body":
            step_counts = (50, 100, 200, 400, 800, 1600)
        else:
            step_counts = (50, 100, 200, 400)

        reference_solver, reference_solution = (
            create_reference_solution(case)
        )
        for method in ("Euler", "RK4"):
            for steps in step_counts:
                rows.append(
                    calculate_run_metrics(
                        case,
                        method,
                        steps,
                        reference_solver,
                        reference_solution,
                    )
                )

    add_observed_orders(rows)
    print_benchmark_table(rows)

    finest_rk4_rows = [
        max(
            (
                row
                for row in rows
                if row["benchmark"] == case.name
                and row["method"] == "RK4"
            ),
            key=lambda row: row["steps"],
        )
        for case in cases
    ]
    orders_pass = all(
        3.5 <= row["observed_order"] <= 4.5
        for row in finest_rk4_rows
    )
    four_evaluations_per_step = all(
        row["acceleration_evaluations"] == 4 * row["steps"]
        for row in rows
        if row["method"] == "RK4"
    )

    pareto_cases = []
    for case in cases:
        case_rows = [
            row for row in rows if row["benchmark"] == case.name
        ]
        rk4_is_pareto = any(
            not any(
                other["acceleration_evaluations"]
                <= candidate["acceleration_evaluations"]
                and other["scaled_state_error"]
                <= candidate["scaled_state_error"]
                and (
                    other["acceleration_evaluations"]
                    < candidate["acceleration_evaluations"]
                    or other["scaled_state_error"]
                    < candidate["scaled_state_error"]
                )
                for other in case_rows
                if other is not candidate
            )
            for candidate in case_rows
            if candidate["method"] == "RK4"
        )
        if rk4_is_pareto:
            pareto_cases.append(case.name)

    e1_passed = (
        orders_pass
        and four_evaluations_per_step
        and len(pareto_cases) >= 2
    )
    print()
    print("E1 decision-rule audit")
    print("=" * 52)
    print(f"Overall result:                 {'PASS' if e1_passed else 'FAIL'}")
    print(f"Finest RK4 orders in 3.5-4.5:  {orders_pass}")
    for row in finest_rk4_rows:
        print(
            f"  {row['benchmark']}: "
            f"{row['observed_order']:.6f}"
        )
    print(f"Exactly four evaluations/step: {four_evaluations_per_step}")
    print(f"RK4 Pareto-frontier cases:      {len(pareto_cases)}")
    for case_name in pareto_cases:
        print(f"  {case_name}")
    print(f"Ready to begin E2:              {e0_result['passed'] and e1_passed}")

    if save_outputs:
        if output_directory is None:
            output_directory = Path(__file__).resolve().parent
        else:
            output_directory = Path(output_directory).resolve()
        output_directory.mkdir(parents=True, exist_ok=True)

        csv_path = output_directory / "rk4_benchmark_results.csv"
        convergence_path = output_directory / "rk4_convergence_comparison.png"
        energy_path = output_directory / "rk4_energy_comparison.png"

        write_benchmark_csv(rows, csv_path)
        plot_convergence_results(rows, cases, convergence_path)
        plot_energy_results(rows, energy_path)

        print()
        print(f"Saved table:       {csv_path}")
        print(f"Saved convergence: {convergence_path}")
        print(f"Saved energy:      {energy_path}")
    else:
        print()
        print("Benchmark files were not saved.")
        print("Use --save-benchmark-files to create the CSV and PNG files.")
    return rows


def run_gui():
    """Start the inherited Tkinter simulation with RK4 stepping."""
    root = tk.Tk()
    NBodyApp(root)
    root.mainloop()


def main():
    parser = argparse.ArgumentParser(
        description="Run the RK4 N-body GUI or its E1 benchmark suite."
    )
    parser.add_argument(
        "--benchmark",
        action="store_true",
        help="run deterministic Euler/RK4 comparisons without opening Tkinter",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        help="directory for benchmark CSV and PNG files",
    )
    parser.add_argument(
        "--save-benchmark-files",
        action="store_true",
        help="save the benchmark CSV and PNG plots (off by default)",
    )
    arguments = parser.parse_args()

    if arguments.benchmark:
        save_outputs = (
            arguments.save_benchmark_files
            or arguments.output_dir is not None
        )
        run_benchmarks(arguments.output_dir, save_outputs=save_outputs)
    else:
        run_gui()


if __name__ == "__main__":
    main()
