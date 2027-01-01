
"""Overlay energy errors for Euler, Velocity Verlet, and classical RK4.

This file is the comparison/plotting program.  The individual Tkinter
simulators remain in their own files.

Run the three-method comparison and display the chart:
    python Error.py

Run a shorter test:
    python Error.py --steps 10000 --sample-every 100

Save CSV and PNG output only when explicitly requested:
    python Error.py --save-results

Importing this file from Jupyter does not start a simulation.  In a notebook,
call ``run_energy_comparison(...)`` and ``plot_energy_comparison(...)``.

Run the registered E1.1 fixed-duration timestep experiment:
    python Error.py --e1-1 --seed 22 --no-show

E1.1 runs headlessly in this file from PowerShell/terminal or by importing
``run_e1_1_experiment`` in Jupyter.  It does not run in the Tkinter frame loop.

Run the adaptive Gragg--Bulirsch--Stoer controller shake-down:
    python Error.py --e4-0 --no-show

Run the registered 100-period GBS/RK4 decision:
    python Error.py --e4 --no-show

Run its registered resolution-only refinement:
    python Error.py --e4-refined --no-show

Run the registered 10,000-period structure-preservation comparison:
    python Error.py --e5 --no-show

Run the controlled close-encounter/reference gate:
    python Error.py --e6-0 --no-show

Run the registered close-encounter method comparison:
    python Error.py --e6 --no-show
"""

import argparse
import csv
import hashlib
import math
import time
from dataclasses import dataclass
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from bodies_Implicit_Euler import (
    initial_conditions,
    n as ORBITING_BODY_COUNT,
    run_euler,
    semi_implicit_euler_step,
)
from bodies_gbs import (
    DEFAULT_SUBSTEP_SEQUENCE as GBS_SUBSTEP_SEQUENCE,
    gbs_attempt,
    integrate_gbs,
    modified_midpoint_step,
    polynomial_extrapolation_row,
)
from bodies_rk4 import benchmark_cases, rk4_nbody_step, run_rk4
from bodies_velocity_verlet import (
    run_velocity_verlet,
    velocity_verlet_step,
)
from nbody_core import (
    DEFAULT_DT,
    DEFAULT_PROGRESS_EVERY,
    DEFAULT_SAMPLE_EVERY,
    DEFAULT_SEED,
    DEFAULT_STEPS,
    POSITION,
    SAMPLE_FIELDS,
    SOFTENING,
    VELOCITY,
    accelerations,
    diagnostics,
    state_derivative,
)


# Fixed colors make the same method easy to recognize in every plot.
METHOD_COLORS = {
    "Semi-implicit Euler": "tab:blue",
    "Velocity Verlet": "tab:orange",
    "RK4": "tab:green",
}

METHOD_RUNNERS = {
    "Semi-implicit Euler": run_euler,
    "Velocity Verlet": run_velocity_verlet,
    "RK4": run_rk4,
}

E1_1_TIMESTEPS = (0.02, 0.01, 0.005, 0.0025)
E1_1_DURATION = 100.0
E1_1_SAMPLE_INTERVAL = 1.0
E1_2_STEP_COUNTS = (200, 400, 800, 1600)
E1_2_REFERENCE_STEPS = 12_800
E1_2_WORK_BUDGETS = (400, 800, 1600, 3200)
E1_2_LONG_DURATION_MULTIPLIER = 10
E1_2_REVERSIBILITY_TOLERANCE = 1e-10
E1_2_ENERGY_DRIFT_FRACTION = 0.25
E2_SCALAR_COARSE_STEPS = (20, 40, 80, 160, 320)
E2_NBODY_COARSE_STEPS = (320, 640, 1280, 2560, 5120)
E2_REFERENCE_STEPS = 12_800
E3_SUBSTEP_COUNTS = (2, 4, 6, 8, 10, 12, 14, 16)
E3_REFERENCE_STEPS = 32_768
E4_0_TOLERANCES = (1e-6, 1e-8, 1e-10)
E4_0_REFERENCE_STEPS = 32_768
E4_TOLERANCES = (1e-6, 1e-8, 1e-10, 1e-12)
E4_RK4_STEPS_PER_PERIOD = (50, 100, 200, 400)
E4_1_TOLERANCES = (1e-14,)
E4_1_RK4_STEPS_PER_PERIOD = (800, 1600, 3200)
E4_PERIODS = 100
E4_TRAJECTORY_TARGET = 1e-8
E4_ENERGY_TARGET = 1e-8
E5_PERIODS = 10_000
E5_REVERSIBILITY_PERIODS = 100
E5_GBS_TOLERANCE = 1e-10
E5_RK4_STEPS_PER_PERIOD = 100
E5_VERLET_STEPS_PER_PERIOD = 400
E5_SAMPLE_PERIODS = 10
E5_WORK_RELATIVE_TOLERANCE = 0.10
E5_BOUNDED_DRIFT_FRACTION = 0.25
E5_BOUNDED_ENVELOPE_RATIO = 2.0
E5_SIGNIFICANT_DRIFT_FRACTION = 0.5
E5_SIGNIFICANT_T_STATISTIC = 3.0
E6_0_DURATION = 40.0
E6_0_TOLERANCES = (1e-6, 1e-8, 1e-10)
E6_0_REFERENCE_SAMPLES = 2_001
E6_GBS_TOLERANCE = 1e-10
E6_IAS15_EPSILON = 1e-10
E6_HYBRID_FAR_STEP = 0.5
E6_SWITCH_RADIUS = 5.0 * SOFTENING
E6_TRAJECTORY_TARGET = 1e-8
E6_ANGLE_TARGET = 1e-8
E6_ENERGY_TARGET = 1e-8
E6_REFERENCE_TARGET = 1e-9


@dataclass
class E11Experiment:
    """Results and proof checks produced by the registered E1.1 run."""

    seed: int
    initial_state_hash: str
    duration: float
    reference_dt: float
    runs: dict
    summary_rows: list
    audit: dict


@dataclass
class E12Experiment:
    """Results and proof checks produced by the registered E1.2 run."""

    convergence_rows: list
    equal_work_rows: list
    reversibility_rows: list
    long_runs: dict
    energy_rows: list
    audit: dict


@dataclass
class E2Experiment:
    """Standalone Richardson step-doubling results."""

    scalar_rows: list
    nbody_rows: list
    audit: dict


@dataclass
class E3Experiment:
    """Modified-midpoint base-sequence and extrapolation results."""

    rows: list
    audit: dict


@dataclass
class E40Experiment:
    """Adaptive GBS controller shake-down results."""

    summary_rows: list
    attempt_rows: list
    invariant_rows: list
    runs: dict
    audit: dict


@dataclass
class E4Experiment:
    """Long-duration matched-accuracy GBS/RK4 decision results."""

    summary_rows: list
    attempt_rows: list
    invariant_rows: list
    runs: dict
    audit: dict


@dataclass
class E5Experiment:
    """Equal-work 10,000-period structure-preservation results."""

    summary_rows: list
    invariant_rows: list
    attempt_rows: list
    audit: dict


@dataclass
class E60Experiment:
    """Controlled close-encounter benchmark and reference results."""

    summary_rows: list
    attempt_rows: list
    reference_rows: list
    runs: dict
    audit: dict


@dataclass
class E6Experiment:
    """Pure-adaptive, reference, and hybrid close-encounter results."""

    summary_rows: list
    invariant_rows: list
    hybrid_rows: list
    runs: dict
    audit: dict


def run_energy_comparison(
    *,
    seed=DEFAULT_SEED,
    number=ORBITING_BODY_COUNT,
    steps=DEFAULT_STEPS,
    dt=DEFAULT_DT,
    sample_every=DEFAULT_SAMPLE_EVERY,
    progress_every=DEFAULT_PROGRESS_EVERY,
    show_progress=False,
):
    """Run all three method modules from one identical generated state."""

    shared_initial_state = initial_conditions(seed, number)
    settings = {
        "initial_state": shared_initial_state,
        "steps": steps,
        "dt": dt,
        "sample_every": sample_every,
        "progress_every": progress_every,
        "show_progress": show_progress,
    }
    return {
        method: runner(**settings)
        for method, runner in METHOD_RUNNERS.items()
    }


def initial_state_hash(initial_state):
    """Return a SHA-256 fingerprint of canonical state and masses."""

    digest = hashlib.sha256()
    for values in initial_state:
        digest.update(np.asarray(values, dtype=np.float64).tobytes())
    return digest.hexdigest()


def _steps_for_duration(duration, dt):
    """Return an integer step count only when dt reaches duration exactly."""

    exact_steps = duration / dt
    steps = int(round(exact_steps))
    if not np.isclose(steps * dt, duration, rtol=0.0, atol=1e-12):
        raise ValueError(
            f"duration={duration} is not an integer multiple of dt={dt}"
        )
    return steps


def _sample_every_for_interval(sample_interval, dt):
    """Convert a common physical sampling interval into method steps."""

    exact_steps = sample_interval / dt
    sample_every = int(round(exact_steps))
    if sample_every <= 0 or not np.isclose(
        sample_every * dt,
        sample_interval,
        rtol=0.0,
        atol=1e-12,
    ):
        raise ValueError(
            f"sample_interval={sample_interval} must be divisible by dt={dt}"
        )
    return sample_every


def _run_method(
    method,
    initial_state,
    *,
    steps,
    dt,
    sample_every,
    show_progress=False,
):
    """Dispatch one method while preserving a common result format."""

    try:
        runner = METHOD_RUNNERS[method]
    except KeyError as error:
        raise ValueError(f"Unknown integration method: {method}") from error

    return runner(
        initial_state=initial_state,
        steps=steps,
        dt=dt,
        sample_every=sample_every,
        progress_every=max(1, steps // 10),
        show_progress=show_progress,
    )


def _scaled_final_state_errors(result, reference):
    """Scale position and velocity errors separately by reference RMS size."""

    position_scale = max(
        float(np.sqrt(np.mean(reference.final_positions**2))),
        np.finfo(float).tiny,
    )
    velocity_scale = max(
        float(np.sqrt(np.mean(reference.final_velocities**2))),
        np.finfo(float).tiny,
    )
    position_error = float(
        np.sqrt(
            np.mean(
                (result.final_positions - reference.final_positions) ** 2
            )
        )
        / position_scale
    )
    velocity_error = float(
        np.sqrt(
            np.mean(
                (result.final_velocities - reference.final_velocities) ** 2
            )
        )
        / velocity_scale
    )
    return position_error, velocity_error


def run_e1_1_experiment(
    *,
    seed=22,
    number=ORBITING_BODY_COUNT,
    duration=E1_1_DURATION,
    timesteps=E1_1_TIMESTEPS,
    sample_interval=E1_1_SAMPLE_INTERVAL,
    show_progress=False,
):
    """Run the registered E1.1 experiment entirely outside Tkinter.

    Every method receives an independent copy of one state, all dt trials end
    at the same physical time, and all histories are sampled at the same
    physical times.  A finer RK4 run supplies a common trajectory reference.
    """

    timesteps = tuple(float(dt) for dt in timesteps)
    if not timesteps or any(dt <= 0 for dt in timesteps):
        raise ValueError("E1.1 requires one or more positive timesteps")
    if duration <= 0 or sample_interval <= 0:
        raise ValueError("duration and sample_interval must be positive")

    methods = ("Semi-implicit Euler", "Velocity Verlet", "RK4")
    initial_state = initial_conditions(seed, number)
    repeated_state = initial_conditions(seed, number)
    state_hash = initial_state_hash(initial_state)
    repeated_hash = initial_state_hash(repeated_state)

    method_hashes = {
        method: initial_state_hash(
            tuple(np.array(values, copy=True) for values in initial_state)
        )
        for method in methods
    }

    reference_dt = min(timesteps) / 2.0
    reference_steps = _steps_for_duration(duration, reference_dt)
    print(
        f"E1.1 reference: RK4 dt={reference_dt:g}, "
        f"steps={reference_steps:,}, T={duration:g}"
    )
    reference = run_rk4(
        initial_state=initial_state,
        steps=reference_steps,
        dt=reference_dt,
        sample_every=reference_steps,
        progress_every=max(1, reference_steps // 10),
        show_progress=show_progress,
    )

    runs = {}
    summary_rows = []

    for dt in timesteps:
        steps = _steps_for_duration(duration, dt)
        sample_every = _sample_every_for_interval(sample_interval, dt)

        for method in methods:
            print(
                f"E1.1: {method}, dt={dt:g}, "
                f"steps={steps:,}, T={duration:g}"
            )
            result = _run_method(
                method,
                initial_state,
                steps=steps,
                dt=dt,
                sample_every=sample_every,
                show_progress=show_progress,
            )
            runs[(method, dt)] = result
            position_error, velocity_error = _scaled_final_state_errors(
                result,
                reference,
            )
            energy_error = result.samples["relative_energy_error"]

            summary_rows.append(
                {
                    "seed": seed,
                    "initial_state_hash": state_hash,
                    "method": method,
                    "dt": dt,
                    "steps": steps,
                    "final_time": result.samples["time"][-1],
                    "t0_total_energy": result.samples["total"][0],
                    "final_signed_relative_energy_error": energy_error[-1],
                    "max_abs_relative_energy_error": float(
                        np.max(np.abs(energy_error))
                    ),
                    "scaled_position_error": position_error,
                    "scaled_velocity_error": velocity_error,
                    "observed_position_order": np.nan,
                    "max_momentum_error_norm": float(
                        np.max(result.samples["momentum_error_norm"])
                    ),
                    "max_angular_momentum_error_norm": float(
                        np.max(
                            result.samples["angular_momentum_error_norm"]
                        )
                    ),
                    "minimum_pair_separation": float(
                        np.min(result.samples["minimum_pair_separation"])
                    ),
                    "maximum_acceleration": float(
                        np.max(result.samples["maximum_acceleration"])
                    ),
                    "acceleration_evaluations": (
                        result.acceleration_evaluations
                    ),
                    "runtime_seconds": result.elapsed_seconds,
                }
            )

    # Attach the observed position-error order to each refined row.
    for method in methods:
        method_rows = sorted(
            (
                row for row in summary_rows if row["method"] == method
            ),
            key=lambda row: row["dt"],
            reverse=True,
        )
        for coarse, fine in zip(method_rows, method_rows[1:]):
            if (
                coarse["scaled_position_error"] > 0
                and fine["scaled_position_error"] > 0
            ):
                fine["observed_position_order"] = float(
                    np.log(
                        coarse["scaled_position_error"]
                        / fine["scaled_position_error"]
                    )
                    / np.log(coarse["dt"] / fine["dt"])
                )

    expected_times = np.arange(
        0.0,
        duration + 0.5 * sample_interval,
        sample_interval,
    )
    starts_at_t0 = all(
        result.samples["step"][0] == 0
        and result.samples["time"][0] == 0.0
        for result in runs.values()
    )
    fixed_final_time = all(
        np.isclose(
            result.samples["time"][-1],
            duration,
            rtol=0.0,
            atol=1e-12,
        )
        for result in runs.values()
    )
    common_sample_times = all(
        np.allclose(
            result.samples["time"],
            expected_times,
            rtol=0.0,
            atol=1e-12,
        )
        for result in runs.values()
    )
    t0_energies = np.array(
        [result.samples["total"][0] for result in runs.values()]
    )
    identical_t0_energy = np.all(t0_energies == t0_energies[0])

    # Repeat one dt with ten-times-denser diagnostics.  The accepted state and
    # the energy values at shared sample times must remain bitwise identical.
    schedule_dt = min(timesteps, key=lambda dt: abs(dt - DEFAULT_DT))
    schedule_steps = _steps_for_duration(duration, schedule_dt)
    sparse_every = _sample_every_for_interval(
        sample_interval,
        schedule_dt,
    )
    dense_every = max(1, sparse_every // 10)
    sample_ratio = sparse_every // dense_every
    sampling_checks = {}

    for method in methods:
        sparse = runs[(method, schedule_dt)]
        dense = _run_method(
            method,
            initial_state,
            steps=schedule_steps,
            dt=schedule_dt,
            sample_every=dense_every,
            show_progress=False,
        )
        sampling_checks[method] = all(
            (
                np.array_equal(
                    dense.final_positions,
                    sparse.final_positions,
                ),
                np.array_equal(
                    dense.final_velocities,
                    sparse.final_velocities,
                ),
                np.array_equal(
                    dense.samples["time"][::sample_ratio],
                    sparse.samples["time"],
                ),
                np.array_equal(
                    dense.samples["total"][::sample_ratio],
                    sparse.samples["total"],
                ),
                np.array_equal(
                    dense.samples["relative_energy_error"][::sample_ratio],
                    sparse.samples["relative_energy_error"],
                ),
            )
        )

    audit = {
        "repeated_seed_state_is_bitwise_identical": all(
            np.array_equal(first, second)
            for first, second in zip(initial_state, repeated_state)
        ),
        "repeated_seed_hash_matches": repeated_hash == state_hash,
        "all_method_initial_hashes_match": (
            set(method_hashes.values()) == {state_hash}
        ),
        "all_runs_start_at_t0": starts_at_t0,
        "all_t0_energies_match": bool(identical_t0_energy),
        "all_runs_end_at_fixed_time": fixed_final_time,
        "all_runs_share_physical_sample_times": common_sample_times,
        "sampling_schedule_is_bitwise_independent": all(
            sampling_checks.values()
        ),
        "sampling_checks": sampling_checks,
        "where_it_runs": (
            "Headless in Error.py from PowerShell/terminal, or by importing "
            "run_e1_1_experiment in Jupyter; never in the Tkinter frame loop."
        ),
    }
    audit["passed"] = all(
        value
        for key, value in audit.items()
        if key not in ("sampling_checks", "where_it_runs")
    )

    return E11Experiment(
        seed=seed,
        initial_state_hash=state_hash,
        duration=duration,
        reference_dt=reference_dt,
        runs=runs,
        summary_rows=summary_rows,
        audit=audit,
    )


def _scaled_state_array_errors(state, reference_state, scale_state=None):
    """Return dimensionless position, velocity, and combined RMS errors."""

    if scale_state is None:
        scale_state = reference_state
    position_scale = max(
        float(np.sqrt(np.mean(scale_state[:, POSITION] ** 2))),
        np.finfo(float).tiny,
    )
    velocity_scale = max(
        float(np.sqrt(np.mean(scale_state[:, VELOCITY] ** 2))),
        np.finfo(float).tiny,
    )
    position_error = float(
        np.sqrt(
            np.mean(
                (state[:, POSITION] - reference_state[:, POSITION]) ** 2
            )
        )
        / position_scale
    )
    velocity_error = float(
        np.sqrt(
            np.mean(
                (state[:, VELOCITY] - reference_state[:, VELOCITY]) ** 2
            )
        )
        / velocity_scale
    )
    combined_error = float(np.hypot(position_error, velocity_error))
    return position_error, velocity_error, combined_error


def _attach_observed_orders(rows, group_fields):
    """Attach refinement orders to rows grouped by case and method."""

    groups = {
        tuple(row[field] for field in group_fields)
        for row in rows
    }
    for group in groups:
        group_rows = sorted(
            (
                row
                for row in rows
                if tuple(row[field] for field in group_fields) == group
            ),
            key=lambda row: row["dt"],
            reverse=True,
        )
        for row in group_rows:
            row["observed_trajectory_order"] = np.nan
        for coarse, fine in zip(group_rows, group_rows[1:]):
            if coarse["trajectory_error"] > 0 and fine["trajectory_error"] > 0:
                fine["observed_trajectory_order"] = float(
                    np.log(
                        coarse["trajectory_error"]
                        / fine["trajectory_error"]
                    )
                    / np.log(coarse["dt"] / fine["dt"])
                )


def _round_trip_state(method, initial_state, masses, duration, steps):
    """Advance with +dt and then -dt using the same method map."""

    callbacks = {
        "Semi-implicit Euler": semi_implicit_euler_step,
        "Velocity Verlet": velocity_verlet_step,
        "RK4": rk4_nbody_step,
    }
    callback = callbacks[method]
    state = np.array(initial_state, dtype=float, copy=True)
    masses = np.array(masses, dtype=float, copy=True)
    dt = duration / steps
    current_acceleration = None
    evaluation_count = 0

    if method != "RK4":
        current_acceleration = accelerations(state[:, POSITION], masses)
        evaluation_count = 1

    for _ in range(steps):
        state, current_acceleration, evaluations = callback(
            state,
            masses,
            dt,
            current_acceleration,
        )
        evaluation_count += evaluations

    for _ in range(steps):
        state, current_acceleration, evaluations = callback(
            state,
            masses,
            -dt,
            current_acceleration,
        )
        evaluation_count += evaluations

    return state, evaluation_count


def run_e1_2_experiment(*, show_progress=False):
    """Run E1.2 convergence, reversibility, equal-work, and invariant tests."""

    methods = ("Semi-implicit Euler", "Velocity Verlet", "RK4")
    convergence_rows = []
    equal_work_rows = []
    reversibility_rows = []
    long_runs = {}
    energy_rows = []

    for case in benchmark_cases():
        initial = (
            np.array(case.initial_rows, dtype=float, copy=True),
            np.array(case.masses, dtype=float, copy=True),
        )
        reference_dt = case.duration / E1_2_REFERENCE_STEPS
        print(
            f"E1.2 reference: {case.name}, RK4 steps="
            f"{E1_2_REFERENCE_STEPS:,}, dt={reference_dt:.6g}"
        )
        reference = run_rk4(
            initial_state=initial,
            steps=E1_2_REFERENCE_STEPS,
            dt=reference_dt,
            sample_every=E1_2_REFERENCE_STEPS,
            progress_every=max(1, E1_2_REFERENCE_STEPS // 10),
            show_progress=show_progress,
        )

        for steps in E1_2_STEP_COUNTS:
            dt = case.duration / steps
            sample_every = max(1, steps // 200)
            for method in methods:
                result = _run_method(
                    method,
                    initial,
                    steps=steps,
                    dt=dt,
                    sample_every=sample_every,
                    show_progress=False,
                )
                position_error, velocity_error, trajectory_error = (
                    _scaled_state_array_errors(
                        result.final_state,
                        reference.final_state,
                    )
                )
                energy_error = result.samples["relative_energy_error"]
                convergence_rows.append(
                    {
                        "case": case.name,
                        "method": method,
                        "steps": steps,
                        "dt": dt,
                        "position_error": position_error,
                        "velocity_error": velocity_error,
                        "trajectory_error": trajectory_error,
                        "observed_trajectory_order": np.nan,
                        "max_abs_relative_energy_error": float(
                            np.max(np.abs(energy_error))
                        ),
                        "max_angular_momentum_error_norm": float(
                            np.max(
                                result.samples[
                                    "angular_momentum_error_norm"
                                ]
                            )
                        ),
                        "minimum_pair_separation": float(
                            np.min(
                                result.samples["minimum_pair_separation"]
                            )
                        ),
                        "maximum_acceleration": float(
                            np.max(result.samples["maximum_acceleration"])
                        ),
                        "acceleration_evaluations": (
                            result.acceleration_evaluations
                        ),
                        "runtime_seconds": result.elapsed_seconds,
                    }
                )

            for method in methods:
                returned_state, evaluations = _round_trip_state(
                    method,
                    initial[0],
                    initial[1],
                    case.duration,
                    steps,
                )
                position_error, velocity_error, round_trip_error = (
                    _scaled_state_array_errors(returned_state, initial[0])
                )
                reversibility_rows.append(
                    {
                        "case": case.name,
                        "method": method,
                        "steps_each_direction": steps,
                        "dt": dt,
                        "position_error": position_error,
                        "velocity_error": velocity_error,
                        "round_trip_error": round_trip_error,
                        "acceleration_evaluations": evaluations,
                    }
                )

        for budget in E1_2_WORK_BUDGETS:
            for method in methods:
                steps = budget // 4 if method == "RK4" else budget - 1
                dt = case.duration / steps
                result = _run_method(
                    method,
                    initial,
                    steps=steps,
                    dt=dt,
                    sample_every=max(1, steps // 200),
                    show_progress=False,
                )
                position_error, velocity_error, trajectory_error = (
                    _scaled_state_array_errors(
                        result.final_state,
                        reference.final_state,
                    )
                )
                equal_work_rows.append(
                    {
                        "case": case.name,
                        "method": method,
                        "target_acceleration_evaluations": budget,
                        "actual_acceleration_evaluations": (
                            result.acceleration_evaluations
                        ),
                        "steps": steps,
                        "dt": dt,
                        "position_error": position_error,
                        "velocity_error": velocity_error,
                        "trajectory_error": trajectory_error,
                        "max_abs_relative_energy_error": float(
                            np.max(
                                np.abs(
                                    result.samples["relative_energy_error"]
                                )
                            )
                        ),
                        "runtime_seconds": result.elapsed_seconds,
                    }
                )

        finest_steps = max(E1_2_STEP_COUNTS)
        long_steps = finest_steps * E1_2_LONG_DURATION_MULTIPLIER
        long_dt = case.duration / finest_steps
        long_result = run_velocity_verlet(
            initial_state=initial,
            steps=long_steps,
            dt=long_dt,
            sample_every=max(1, finest_steps // 100),
            progress_every=max(1, long_steps // 10),
            show_progress=show_progress,
        )
        long_runs[case.name] = long_result
        times = long_result.samples["time"]
        energy_error = long_result.samples["relative_energy_error"]
        drift_slope = float(np.polyfit(times, energy_error, 1)[0])
        fitted_change = abs(drift_slope) * float(times[-1] - times[0])
        max_energy_error = float(np.max(np.abs(energy_error)))
        drift_fraction = fitted_change / max(
            max_energy_error,
            np.finfo(float).tiny,
        )
        energy_rows.append(
            {
                "case": case.name,
                "durations": E1_2_LONG_DURATION_MULTIPLIER,
                "steps": long_steps,
                "dt": long_dt,
                "max_abs_relative_energy_error": max_energy_error,
                "fitted_energy_drift_slope": drift_slope,
                "fitted_energy_change": fitted_change,
                "drift_fraction_of_envelope": drift_fraction,
                "max_angular_momentum_error_norm": float(
                    np.max(
                        long_result.samples[
                            "angular_momentum_error_norm"
                        ]
                    )
                ),
                "minimum_pair_separation": float(
                    np.min(long_result.samples["minimum_pair_separation"])
                ),
                "maximum_acceleration": float(
                    np.max(long_result.samples["maximum_acceleration"])
                ),
                "acceleration_evaluations": (
                    long_result.acceleration_evaluations
                ),
            }
        )

    _attach_observed_orders(convergence_rows, ("case", "method"))

    velocity_verlet_finest_orders = {}
    reversibility_checks = {}
    energy_envelope_checks = {}
    for case in benchmark_cases():
        vv_rows = sorted(
            (
                row
                for row in convergence_rows
                if row["case"] == case.name
                and row["method"] == "Velocity Verlet"
            ),
            key=lambda row: row["steps"],
        )
        velocity_verlet_finest_orders[case.name] = vv_rows[-1][
            "observed_trajectory_order"
        ]

        reverse_errors = [
            row["round_trip_error"]
            for row in sorted(
                (
                    row
                    for row in reversibility_rows
                    if row["case"] == case.name
                    and row["method"] == "Velocity Verlet"
                ),
                key=lambda row: row["steps_each_direction"],
            )
        ]
        monotonically_decreases = all(
            fine <= coarse
            for coarse, fine in zip(reverse_errors, reverse_errors[1:])
        )
        at_roundoff_floor = all(
            error <= E1_2_REVERSIBILITY_TOLERANCE
            for error in reverse_errors
        )
        reversibility_checks[case.name] = (
            monotonically_decreases or at_roundoff_floor
        )

        energy_row = next(
            row for row in energy_rows if row["case"] == case.name
        )
        energy_envelope_checks[case.name] = (
            energy_row["drift_fraction_of_envelope"]
            <= E1_2_ENERGY_DRIFT_FRACTION
        )

    audit = {
        "velocity_verlet_orders_in_range": all(
            1.7 <= order <= 2.3
            for order in velocity_verlet_finest_orders.values()
        ),
        "velocity_verlet_finest_orders": velocity_verlet_finest_orders,
        "velocity_verlet_reversibility_passes": all(
            reversibility_checks.values()
        ),
        "reversibility_checks": reversibility_checks,
        "velocity_verlet_energy_envelopes_bounded": all(
            energy_envelope_checks.values()
        ),
        "energy_envelope_checks": energy_envelope_checks,
        "equal_work_budgets_match_exactly": all(
            row["actual_acceleration_evaluations"]
            == row["target_acceleration_evaluations"]
            for row in equal_work_rows
        ),
        "where_it_runs": (
            "Headless in Error.py from PowerShell/terminal with --e1-2, "
            "or by importing run_e1_2_experiment in Jupyter; never in "
            "the Tkinter frame loop."
        ),
    }
    audit["passed"] = all(
        audit[key]
        for key in (
            "velocity_verlet_orders_in_range",
            "velocity_verlet_reversibility_passes",
            "velocity_verlet_energy_envelopes_bounded",
            "equal_work_budgets_match_exactly",
        )
    )

    return E12Experiment(
        convergence_rows=convergence_rows,
        equal_work_rows=equal_work_rows,
        reversibility_rows=reversibility_rows,
        long_runs=long_runs,
        energy_rows=energy_rows,
        audit=audit,
    )


def plot_e1_2_accuracy(experiment):
    """Plot timestep convergence and exact equal-work trajectory errors."""

    case_names = list(experiment.long_runs)
    figure, axes = plt.subplots(2, len(case_names), figsize=(16, 9))

    for column, case_name in enumerate(case_names):
        convergence_axis = axes[0, column]
        work_axis = axes[1, column]
        for method, color in METHOD_COLORS.items():
            convergence_rows = sorted(
                (
                    row
                    for row in experiment.convergence_rows
                    if row["case"] == case_name
                    and row["method"] == method
                ),
                key=lambda row: row["dt"],
            )
            convergence_axis.loglog(
                [row["dt"] for row in convergence_rows],
                [row["trajectory_error"] for row in convergence_rows],
                marker="o",
                color=color,
                label=method,
            )

            work_rows = sorted(
                (
                    row
                    for row in experiment.equal_work_rows
                    if row["case"] == case_name
                    and row["method"] == method
                ),
                key=lambda row: row[
                    "actual_acceleration_evaluations"
                ],
            )
            work_axis.loglog(
                [
                    row["actual_acceleration_evaluations"]
                    for row in work_rows
                ],
                [row["trajectory_error"] for row in work_rows],
                marker="o",
                color=color,
                label=method,
            )

        convergence_axis.set_title(case_name)
        convergence_axis.set_xlabel("dt")
        convergence_axis.set_ylabel("Scaled trajectory error")
        work_axis.set_xlabel("Acceleration evaluations")
        work_axis.set_ylabel("Scaled trajectory error")
        for axis in (convergence_axis, work_axis):
            axis.grid(True, which="both", alpha=0.25)
            axis.legend(fontsize=8)

    figure.suptitle("E1.2 trajectory accuracy and computational work")
    figure.tight_layout()
    return figure


def plot_e1_2_reversibility(experiment):
    """Plot forward/reverse state error against fixed step size."""

    case_names = list(experiment.long_runs)
    figure, axes = plt.subplots(1, len(case_names), figsize=(16, 5))
    for axis, case_name in zip(axes, case_names):
        for method, color in METHOD_COLORS.items():
            rows = sorted(
                (
                    row
                    for row in experiment.reversibility_rows
                    if row["case"] == case_name
                    and row["method"] == method
                ),
                key=lambda row: row["dt"],
            )
            axis.loglog(
                [row["dt"] for row in rows],
                [
                    max(row["round_trip_error"], np.finfo(float).tiny)
                    for row in rows
                ],
                marker="o",
                color=color,
                label=method,
            )
        axis.axhline(
            E1_2_REVERSIBILITY_TOLERANCE,
            color="black",
            linestyle="--",
            linewidth=0.8,
            label="roundoff criterion",
        )
        axis.set_title(case_name)
        axis.set_xlabel("dt")
        axis.set_ylabel("Scaled forward/reverse error")
        axis.grid(True, which="both", alpha=0.25)
        axis.legend(fontsize=8)
    figure.suptitle("E1.2 time-reversibility comparison")
    figure.tight_layout()
    return figure


def plot_e1_2_invariants(experiment):
    """Plot Velocity Verlet energy envelopes and angular-momentum errors."""

    case_names = list(experiment.long_runs)
    figure, axes = plt.subplots(2, len(case_names), figsize=(16, 9))
    for column, case_name in enumerate(case_names):
        result = experiment.long_runs[case_name]
        times = result.samples["time"]
        axes[0, column].plot(
            times,
            result.samples["relative_energy_error"],
            color=METHOD_COLORS["Velocity Verlet"],
        )
        axes[1, column].semilogy(
            times,
            np.maximum(
                result.samples["angular_momentum_error_norm"],
                1e-18,
            ),
            color="tab:purple",
        )
        axes[0, column].axhline(0.0, color="gray", linewidth=0.7)
        axes[0, column].set_title(case_name)
        axes[0, column].set_ylabel("Relative energy error")
        axes[1, column].set_ylabel(
            "Angular-momentum error norm (plot floor 1e-18)"
        )
        axes[1, column].set_xlabel("Simulated time")
        for axis in axes[:, column]:
            axis.grid(True, which="both", alpha=0.25)
    figure.suptitle(
        "E1.2 Velocity Verlet invariants over ten benchmark durations"
    )
    figure.tight_layout()
    return figure


def print_e1_2_summary(experiment):
    """Print E1.2 decision checks and the key measured values."""

    print()
    print("E1.2 Velocity Verlet comparator audit")
    print("=" * 88)
    print(f"Overall result: {'PASS' if experiment.audit['passed'] else 'FAIL'}")
    print(f"Where it runs: {experiment.audit['where_it_runs']}")
    for case_name, order in experiment.audit[
        "velocity_verlet_finest_orders"
    ].items():
        print(f"Velocity Verlet finest order [{case_name}]: {order:.6f}")
    for case_name, passed in experiment.audit[
        "reversibility_checks"
    ].items():
        rows = sorted(
            (
                row
                for row in experiment.reversibility_rows
                if row["case"] == case_name
                and row["method"] == "Velocity Verlet"
            ),
            key=lambda row: row["steps_each_direction"],
        )
        errors = ", ".join(
            f"{row['round_trip_error']:.3e}" for row in rows
        )
        print(f"Reversibility [{case_name}]: {passed} | {errors}")
    for row in experiment.energy_rows:
        passed = experiment.audit["energy_envelope_checks"][row["case"]]
        print(
            f"Energy envelope [{row['case']}]: {passed} | "
            f"max={row['max_abs_relative_energy_error']:.3e}, "
            f"drift/envelope={row['drift_fraction_of_envelope']:.3e}"
        )
    print(
        "Exact equal-work accounting: "
        f"{experiment.audit['equal_work_budgets_match_exactly']}"
    )


def _write_dict_rows(path, rows):
    """Write a non-empty list of consistently keyed dictionaries."""

    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def save_e1_2_results(experiment, output_directory):
    """Save all E1.2 evidence tables, histories, audit, and plots."""

    output_directory = Path(output_directory).resolve()
    output_directory.mkdir(parents=True, exist_ok=True)
    convergence_path = output_directory / "e1_2_convergence.csv"
    equal_work_path = output_directory / "e1_2_equal_work.csv"
    reversibility_path = output_directory / "e1_2_reversibility.csv"
    energy_path = output_directory / "e1_2_long_energy_summary.csv"
    history_path = output_directory / "e1_2_long_invariant_history.csv"
    audit_path = output_directory / "e1_2_audit.txt"

    _write_dict_rows(convergence_path, experiment.convergence_rows)
    _write_dict_rows(equal_work_path, experiment.equal_work_rows)
    _write_dict_rows(reversibility_path, experiment.reversibility_rows)
    _write_dict_rows(energy_path, experiment.energy_rows)

    history_fields = ("case", *SAMPLE_FIELDS)
    with history_path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=history_fields)
        writer.writeheader()
        for case_name, result in experiment.long_runs.items():
            for index in range(len(result.samples["step"])):
                row = {"case": case_name}
                row.update(
                    {
                        field: result.samples[field][index]
                        for field in SAMPLE_FIELDS
                    }
                )
                writer.writerow(row)

    with audit_path.open("w", encoding="utf-8") as stream:
        stream.write(
            f"E1.2 result: {'PASS' if experiment.audit['passed'] else 'FAIL'}\n"
        )
        for key, value in experiment.audit.items():
            stream.write(f"{key}: {value}\n")

    accuracy_figure = plot_e1_2_accuracy(experiment)
    reversibility_figure = plot_e1_2_reversibility(experiment)
    invariant_figure = plot_e1_2_invariants(experiment)
    accuracy_path = output_directory / "e1_2_accuracy_and_work.png"
    reversibility_plot_path = output_directory / "e1_2_reversibility.png"
    invariant_plot_path = output_directory / "e1_2_invariants.png"
    accuracy_figure.savefig(accuracy_path, dpi=180)
    reversibility_figure.savefig(reversibility_plot_path, dpi=180)
    invariant_figure.savefig(invariant_plot_path, dpi=180)

    for path in (
        convergence_path,
        equal_work_path,
        reversibility_path,
        energy_path,
        history_path,
        audit_path,
        accuracy_path,
        reversibility_plot_path,
        invariant_plot_path,
    ):
        print(f"Saved E1.2 output: {path}")

    return {
        "convergence": convergence_path,
        "equal_work": equal_work_path,
        "reversibility": reversibility_path,
        "energy": energy_path,
        "history": history_path,
        "audit": audit_path,
        "accuracy_plot": accuracy_path,
        "reversibility_plot": reversibility_plot_path,
        "invariant_plot": invariant_plot_path,
        "figures": (
            accuracy_figure,
            reversibility_figure,
            invariant_figure,
        ),
    }


def _explicit_euler_scalar(steps):
    """Integrate y' = y from zero to one with explicit Euler."""

    dt = 1.0 / steps
    value = 1.0
    for _ in range(steps):
        value += dt * value
    return value


def _explicit_euler_nbody(initial_state, masses, duration, steps):
    """Integrate one N-body state with ordinary explicit Euler."""

    state = np.array(initial_state, dtype=float, copy=True)
    dt = duration / steps
    for _ in range(steps):
        state = state + dt * state_derivative(state, masses)
    return state


def _attach_error_orders(rows, error_fields):
    """Attach observed orders for several errors in a refinement table."""

    ordered = sorted(rows, key=lambda row: row["coarse_steps"])
    for row in ordered:
        for error_field in error_fields:
            row[f"{error_field}_order"] = np.nan
    for coarse, fine in zip(ordered, ordered[1:]):
        for error_field in error_fields:
            if coarse[error_field] > 0 and fine[error_field] > 0:
                fine[f"{error_field}_order"] = float(
                    np.log(coarse[error_field] / fine[error_field])
                    / np.log(coarse["dt"] / fine["dt"])
                )


def run_e2_experiment():
    """Validate first Richardson extrapolation before modified midpoint."""

    scalar_rows = []
    exact_scalar = math.e
    for coarse_steps in E2_SCALAR_COARSE_STEPS:
        fine_steps = 2 * coarse_steps
        coarse = _explicit_euler_scalar(coarse_steps)
        fine = _explicit_euler_scalar(fine_steps)
        extrapolated = 2.0 * fine - coarse
        fine_error = abs(fine - exact_scalar)
        estimate = abs(fine - coarse)
        scalar_rows.append(
            {
                "system": "y'=y, y(0)=1, T=1",
                "coarse_steps": coarse_steps,
                "fine_steps": fine_steps,
                "dt": 1.0 / coarse_steps,
                "coarse_value": coarse,
                "fine_value": fine,
                "extrapolated_value": extrapolated,
                "coarse_error": abs(coarse - exact_scalar),
                "fine_error": fine_error,
                "extrapolated_error": abs(extrapolated - exact_scalar),
                "fine_error_estimate": estimate,
                "estimate_calibration_ratio": estimate / fine_error,
            }
        )
    _attach_error_orders(
        scalar_rows,
        ("coarse_error", "fine_error", "extrapolated_error"),
    )

    case = benchmark_cases()[0]
    initial_state = np.array(case.initial_rows, dtype=float, copy=True)
    masses = np.array(case.masses, dtype=float, copy=True)
    reference = run_rk4(
        initial_state=(initial_state, masses),
        steps=E2_REFERENCE_STEPS,
        dt=case.duration / E2_REFERENCE_STEPS,
        sample_every=E2_REFERENCE_STEPS,
        progress_every=E2_REFERENCE_STEPS,
        show_progress=False,
    )

    nbody_rows = []
    for coarse_steps in E2_NBODY_COARSE_STEPS:
        fine_steps = 2 * coarse_steps
        coarse = _explicit_euler_nbody(
            initial_state,
            masses,
            case.duration,
            coarse_steps,
        )
        fine = _explicit_euler_nbody(
            initial_state,
            masses,
            case.duration,
            fine_steps,
        )
        extrapolated = 2.0 * fine - coarse
        coarse_error = _scaled_state_array_errors(
            coarse,
            reference.final_state,
        )[2]
        fine_error = _scaled_state_array_errors(
            fine,
            reference.final_state,
        )[2]
        extrapolated_error = _scaled_state_array_errors(
            extrapolated,
            reference.final_state,
        )[2]
        estimate = _scaled_state_array_errors(
            fine,
            coarse,
            scale_state=reference.final_state,
        )[2]
        nbody_rows.append(
            {
                "system": case.name,
                "coarse_steps": coarse_steps,
                "fine_steps": fine_steps,
                "dt": case.duration / coarse_steps,
                "coarse_error": coarse_error,
                "fine_error": fine_error,
                "extrapolated_error": extrapolated_error,
                "fine_error_estimate": estimate,
                "estimate_calibration_ratio": estimate / fine_error,
            }
        )
    _attach_error_orders(
        nbody_rows,
        ("coarse_error", "fine_error", "extrapolated_error"),
    )

    scalar_finest = scalar_rows[-1]
    nbody_finest = nbody_rows[-1]
    audit = {
        "scalar_euler_order_in_range": (
            0.8 <= scalar_finest["fine_error_order"] <= 1.2
        ),
        "scalar_richardson_order_in_range": (
            1.7
            <= scalar_finest["extrapolated_error_order"]
            <= 2.3
        ),
        "scalar_estimate_calibrated": (
            0.5
            <= scalar_finest["estimate_calibration_ratio"]
            <= 2.0
        ),
        "nbody_euler_order_in_range": (
            0.8 <= nbody_finest["fine_error_order"] <= 1.2
        ),
        "nbody_richardson_order_in_range": (
            1.7
            <= nbody_finest["extrapolated_error_order"]
            <= 2.3
        ),
        "nbody_estimate_calibrated": (
            0.5
            <= nbody_finest["estimate_calibration_ratio"]
            <= 2.0
        ),
        "where_it_runs": (
            "Headless in Error.py with --e2, or by importing "
            "run_e2_experiment in Jupyter; never in Tkinter."
        ),
    }
    audit["passed"] = all(
        value
        for key, value in audit.items()
        if key not in ("where_it_runs", "passed")
    )
    return E2Experiment(
        scalar_rows=scalar_rows,
        nbody_rows=nbody_rows,
        audit=audit,
    )


def print_e2_summary(experiment):
    """Print the standalone Richardson decision evidence."""

    print()
    print("E2 standalone Richardson extrapolation audit")
    print("=" * 76)
    print(f"Overall result: {'PASS' if experiment.audit['passed'] else 'FAIL'}")
    for rows in (experiment.scalar_rows, experiment.nbody_rows):
        finest = rows[-1]
        print(f"System: {finest['system']}")
        print(f"  Euler order:       {finest['fine_error_order']:.6f}")
        print(
            "  Richardson order:  "
            f"{finest['extrapolated_error_order']:.6f}"
        )
        print(
            "  Estimate ratio:    "
            f"{finest['estimate_calibration_ratio']:.6f}"
        )


def plot_e2_results(experiment):
    """Plot raw, refined, and extrapolated errors for both E2 systems."""

    figure, axes = plt.subplots(1, 2, figsize=(12, 5))
    for axis, rows in zip(
        axes,
        (experiment.scalar_rows, experiment.nbody_rows),
    ):
        ordered = sorted(rows, key=lambda row: row["dt"])
        for field, label, color in (
            ("coarse_error", "coarse Euler", "tab:blue"),
            ("fine_error", "two half-step Euler", "tab:orange"),
            ("extrapolated_error", "Richardson extrapolate", "tab:green"),
        ):
            axis.loglog(
                [row["dt"] for row in ordered],
                [row[field] for row in ordered],
                marker="o",
                label=label,
                color=color,
            )
        axis.set_title(ordered[0]["system"])
        axis.set_xlabel("Coarse step size H")
        axis.set_ylabel("Absolute/scaled global error")
        axis.grid(True, which="both", alpha=0.25)
        axis.legend()
    figure.suptitle("E2 standalone Richardson step doubling")
    figure.tight_layout()
    return figure


def save_e2_results(experiment, output_directory):
    """Save E2 tables, audit, and convergence plot."""

    output_directory = Path(output_directory).resolve()
    output_directory.mkdir(parents=True, exist_ok=True)
    scalar_path = output_directory / "e2_scalar_richardson.csv"
    nbody_path = output_directory / "e2_nbody_richardson.csv"
    audit_path = output_directory / "e2_audit.txt"
    plot_path = output_directory / "e2_richardson_convergence.png"
    _write_dict_rows(scalar_path, experiment.scalar_rows)
    _write_dict_rows(nbody_path, experiment.nbody_rows)
    with audit_path.open("w", encoding="utf-8") as stream:
        stream.write(
            f"E2 result: {'PASS' if experiment.audit['passed'] else 'FAIL'}\n"
        )
        for key, value in experiment.audit.items():
            stream.write(f"{key}: {value}\n")
    figure = plot_e2_results(experiment)
    figure.savefig(plot_path, dpi=180)
    for path in (scalar_path, nbody_path, audit_path, plot_path):
        print(f"Saved E2 output: {path}")
    return {"figure": figure, "plot": plot_path, "audit": audit_path}


def _midpoint_extrapolation_table(base_results, x_values):
    """Build polynomial extrapolation columns evaluated at x = 0."""

    table = []
    for base_result in base_results:
        polynomial_extrapolation_row(table, x_values, base_result)
    return table


def _attach_e3_orders(rows):
    """Attach local observed orders to each available E3 error column."""

    error_fields = ("base_error", "extrap1_error", "extrap2_error")
    for system in {row["system"] for row in rows}:
        system_rows = sorted(
            (row for row in rows if row["system"] == system),
            key=lambda row: row["substeps"],
        )
        for error_field in error_fields:
            order_field = error_field.replace("_error", "_order")
            previous = None
            for row in system_rows:
                row[order_field] = np.nan
                error = row[error_field]
                if np.isfinite(error) and error > 0:
                    if previous is not None:
                        row[order_field] = float(
                            np.log(previous["error"] / error)
                            / np.log(previous["h"] / row["h"])
                        )
                    previous = {"error": error, "h": row["h"]}


def _run_e3_system(
    name,
    initial_state,
    reference_state,
    macro_step,
    derivative,
    error_function,
):
    """Run one modified-midpoint sequence and return metric rows."""

    base_results = []
    unsmoothed_results = []
    evaluations = []
    x_values = []
    for substeps in E3_SUBSTEP_COUNTS:
        smoothed, unsmoothed, evaluation_count = modified_midpoint_step(
            initial_state,
            macro_step,
            substeps,
            derivative,
        )
        base_results.append(smoothed)
        unsmoothed_results.append(unsmoothed)
        evaluations.append(evaluation_count)
        x_values.append((macro_step / substeps) ** 2)

    table = _midpoint_extrapolation_table(base_results, x_values)
    rows = []
    for index, substeps in enumerate(E3_SUBSTEP_COUNTS):
        extrap1_error = (
            error_function(table[index][1], reference_state)
            if index >= 1
            else np.nan
        )
        extrap2_error = (
            error_function(table[index][2], reference_state)
            if index >= 2
            else np.nan
        )
        all_states = [
            base_results[index],
            unsmoothed_results[index],
            *table[index],
        ]
        rows.append(
            {
                "system": name,
                "macro_step": macro_step,
                "substeps": substeps,
                "h": macro_step / substeps,
                "h_squared": x_values[index],
                "acceleration_or_derivative_evaluations": evaluations[index],
                "all_states_finite": all(
                    np.all(np.isfinite(state)) for state in all_states
                ),
                "unsmoothed_error": error_function(
                    unsmoothed_results[index],
                    reference_state,
                ),
                "base_error": error_function(
                    base_results[index],
                    reference_state,
                ),
                "extrap1_error": extrap1_error,
                "extrap2_error": extrap2_error,
            }
        )
    return rows


def run_e3_experiment():
    """Validate the modified-midpoint sequence required by GBS."""

    scalar_initial = np.array([1.0], dtype=float)
    scalar_reference = np.array([math.e], dtype=float)
    rows = _run_e3_system(
        "y'=y, y(0)=1, H=1",
        scalar_initial,
        scalar_reference,
        1.0,
        lambda value: value,
        lambda value, reference: float(np.linalg.norm(value - reference)),
    )

    for case in benchmark_cases()[:2]:
        state = np.array(case.initial_rows, dtype=float, copy=True)
        masses = np.array(case.masses, dtype=float, copy=True)
        macro_step = case.duration / 20.0
        reference = run_rk4(
            initial_state=(state, masses),
            steps=E3_REFERENCE_STEPS,
            dt=macro_step / E3_REFERENCE_STEPS,
            sample_every=E3_REFERENCE_STEPS,
            progress_every=E3_REFERENCE_STEPS,
            show_progress=False,
        )
        rows.extend(
            _run_e3_system(
                case.name,
                state,
                reference.final_state,
                macro_step,
                lambda current, masses=masses: state_derivative(
                    current,
                    masses,
                ),
                lambda value, reference: _scaled_state_array_errors(
                    value,
                    reference,
                )[2],
            )
        )

    _attach_e3_orders(rows)
    system_checks = {}
    for system in {row["system"] for row in rows}:
        system_rows = sorted(
            (row for row in rows if row["system"] == system),
            key=lambda row: row["substeps"],
        )
        finest = system_rows[-1]
        checks = {
            "base_order_in_range": 1.7 <= finest["base_order"] <= 2.3,
            "extrap1_order_in_range": (
                3.2 <= finest["extrap1_order"] <= 4.8
            ),
            "extrap2_order_in_range": (
                4.5 <= finest["extrap2_order"] <= 7.5
            ),
            "all_states_finite": all(
                row["all_states_finite"] for row in system_rows
            ),
            "endpoint_smoothing_improves_finest": (
                finest["base_error"] < finest["unsmoothed_error"]
            ),
        }
        checks["passed"] = all(checks.values())
        system_checks[system] = checks

    audit = {
        "system_checks": system_checks,
        "all_systems_pass": all(
            checks["passed"] for checks in system_checks.values()
        ),
        "where_it_runs": (
            "Headless in Error.py with --e3, or by importing "
            "run_e3_experiment in Jupyter; never in Tkinter."
        ),
    }
    audit["passed"] = audit["all_systems_pass"]
    return E3Experiment(rows=rows, audit=audit)


def print_e3_summary(experiment):
    """Print the E3 decision evidence for every tested system."""

    print()
    print("E3 modified-midpoint and even-power extrapolation audit")
    print("=" * 82)
    print(f"Overall result: {'PASS' if experiment.audit['passed'] else 'FAIL'}")
    for system, checks in experiment.audit["system_checks"].items():
        finest = max(
            (row for row in experiment.rows if row["system"] == system),
            key=lambda row: row["substeps"],
        )
        print(f"System: {system}")
        print(f"  base order:       {finest['base_order']:.6f}")
        print(f"  extrap-1 order:   {finest['extrap1_order']:.6f}")
        print(f"  extrap-2 order:   {finest['extrap2_order']:.6f}")
        print(
            "  smoothed/unsmoothed finest error: "
            f"{finest['base_error']:.3e} / "
            f"{finest['unsmoothed_error']:.3e}"
        )
        print(f"  checks: {checks}")


def plot_e3_results(experiment):
    """Plot modified-midpoint and extrapolation errors against substep size."""

    systems = list(experiment.audit["system_checks"])
    figure, axes = plt.subplots(1, len(systems), figsize=(16, 5))
    for axis, system in zip(axes, systems):
        rows = sorted(
            (row for row in experiment.rows if row["system"] == system),
            key=lambda row: row["h"],
        )
        for field, label, color in (
            ("unsmoothed_error", "unsmoothed endpoint", "tab:gray"),
            ("base_error", "smoothed base", "tab:blue"),
            ("extrap1_error", "first extrapolation", "tab:orange"),
            ("extrap2_error", "second extrapolation", "tab:green"),
        ):
            valid = [row for row in rows if np.isfinite(row[field])]
            axis.loglog(
                [row["h"] for row in valid],
                [row[field] for row in valid],
                marker="o",
                color=color,
                label=label,
            )
        axis.set_title(system)
        axis.set_xlabel("Substep size h = H/n")
        axis.set_ylabel("Absolute/scaled endpoint error")
        axis.grid(True, which="both", alpha=0.25)
        axis.legend(fontsize=8)
    figure.suptitle("E3 modified-midpoint even-power sequence")
    figure.tight_layout()
    return figure


def save_e3_results(experiment, output_directory):
    """Save the complete E3 table, audit, and convergence plot."""

    output_directory = Path(output_directory).resolve()
    output_directory.mkdir(parents=True, exist_ok=True)
    table_path = output_directory / "e3_modified_midpoint.csv"
    audit_path = output_directory / "e3_audit.txt"
    plot_path = output_directory / "e3_modified_midpoint_convergence.png"
    _write_dict_rows(table_path, experiment.rows)
    with audit_path.open("w", encoding="utf-8") as stream:
        stream.write(
            f"E3 result: {'PASS' if experiment.audit['passed'] else 'FAIL'}\n"
        )
        for key, value in experiment.audit.items():
            stream.write(f"{key}: {value}\n")
    figure = plot_e3_results(experiment)
    figure.savefig(plot_path, dpi=180)
    for path in (table_path, audit_path, plot_path):
        print(f"Saved E3 output: {path}")
    return {"figure": figure, "plot": plot_path, "audit": audit_path}


def _gbs_attempt_rows(system, tolerance, run):
    """Flatten one adaptive controller history for CSV inspection."""

    rows = []
    accepted_time = 0.0
    for attempt_number, attempt in enumerate(run.attempts, start=1):
        start_time = accepted_time
        if attempt.accepted:
            accepted_time += attempt.step_size
        rows.append(
            {
                "system": system,
                "tolerance": tolerance,
                "attempt": attempt_number,
                "start_time": start_time,
                "accepted_end_time": accepted_time,
                "accepted": attempt.accepted,
                "step_size": attempt.step_size,
                "next_step_size": attempt.next_step_size,
                "error_norm": attempt.error_norm,
                "selected_order": attempt.order,
                "selected_levels": attempt.levels_completed,
                "derivative_evaluations": attempt.evaluations,
            }
        )
    return rows


def _gbs_invariant_history(system, tolerance, times, states, masses):
    """Return accepted-state invariant history for one N-body run."""

    values = [diagnostics(state, masses) for state in states]
    initial = values[0]
    energy_scale = max(
        abs(initial[2]),
        abs(initial[0]) + abs(initial[1]),
        np.finfo(float).tiny,
    )
    momentum_scale = max(
        float(
            np.sum(
                masses[:, np.newaxis]
                * np.abs(states[0][:, VELOCITY])
            )
        ),
        np.finfo(float).tiny,
    )
    angular_scale = max(
        float(np.linalg.norm(initial[4])),
        np.finfo(float).tiny,
    )
    rows = []
    for time_value, state, value in zip(times, states, values):
        rows.append(
            {
                "system": system,
                "tolerance": tolerance,
                "time": time_value,
                "kinetic_energy": value[0],
                "potential_energy": value[1],
                "total_energy": value[2],
                "signed_relative_energy_error": (
                    value[2] - initial[2]
                ) / energy_scale,
                "relative_momentum_error": float(
                    np.linalg.norm(value[3] - initial[3])
                ) / momentum_scale,
                "relative_angular_momentum_error": float(
                    np.linalg.norm(value[4] - initial[4])
                ) / angular_scale,
                "minimum_pair_separation": value[5],
                "maximum_acceleration": float(
                    np.max(
                        np.linalg.norm(
                            accelerations(state[:, POSITION], masses),
                            axis=1,
                        )
                    )
                ),
            }
        )
    return rows


def _gbs_invariant_summary(rows):
    """Reduce an accepted-state invariant history to audit maxima."""

    return {
        "max_relative_energy_error": max(
            abs(row["signed_relative_energy_error"]) for row in rows
        ),
        "max_relative_momentum_error": max(
            row["relative_momentum_error"] for row in rows
        ),
        "max_relative_angular_momentum_error": max(
            row["relative_angular_momentum_error"] for row in rows
        ),
        "minimum_pair_separation": min(
            row["minimum_pair_separation"] for row in rows
        ),
        "maximum_acceleration": max(
            row["maximum_acceleration"] for row in rows
        ),
    }


def _errors_nonincreasing(rows):
    """Return whether tighter tolerances never increase endpoint error."""

    ordered = sorted(rows, key=lambda row: row["tolerance"], reverse=True)
    errors = [row["combined_error"] for row in ordered]
    return all(
        later <= earlier * (1.0 + 1e-12) + np.finfo(float).eps
        for earlier, later in zip(errors, errors[1:])
    )


def run_e4_0_experiment():
    """Shake down adaptive GBS acceptance, rejection, and accuracy controls."""

    summary_rows = []
    attempt_rows = []
    invariant_rows = []
    runs = {}

    scalar_initial = np.array([1.0], dtype=float)
    for tolerance in E4_0_TOLERANCES:
        run = integrate_gbs(
            scalar_initial,
            lambda value: value,
            1.0,
            initial_step=1.0,
            atol=tolerance,
            rtol=tolerance,
            substep_sequence=GBS_SUBSTEP_SEQUENCE,
        )
        runs[("scalar", tolerance)] = run
        error = abs(float(run.final_state[0]) - math.e)
        summary_rows.append(
            {
                "system": "scalar y'=y",
                "tolerance": tolerance,
                "position_error": np.nan,
                "velocity_error": np.nan,
                "combined_error": error,
                "accepted_steps": run.accepted_steps,
                "rejected_steps": run.rejected_steps,
                "derivative_evaluations": run.derivative_evaluations,
                "maximum_accepted_error_norm": max(
                    attempt.error_norm
                    for attempt in run.attempts
                    if attempt.accepted
                ),
                "minimum_accepted_order": min(
                    attempt.order
                    for attempt in run.attempts
                    if attempt.accepted
                ),
                "maximum_accepted_order": max(
                    attempt.order
                    for attempt in run.attempts
                    if attempt.accepted
                ),
                "final_time": run.times[-1],
                "max_relative_energy_error": np.nan,
                "max_relative_momentum_error": np.nan,
                "max_relative_angular_momentum_error": np.nan,
                "minimum_pair_separation": np.nan,
                "maximum_acceleration": np.nan,
                "elapsed_seconds": run.elapsed_seconds,
            }
        )
        attempt_rows.extend(
            _gbs_attempt_rows("scalar y'=y", tolerance, run)
        )

    case = benchmark_cases()[0]
    initial_state = np.array(case.initial_rows, dtype=float, copy=True)
    masses = np.array(case.masses, dtype=float, copy=True)
    derivative = lambda current: state_derivative(current, masses)
    reference = run_rk4(
        initial_state=(initial_state, masses),
        steps=E4_0_REFERENCE_STEPS,
        dt=case.duration / E4_0_REFERENCE_STEPS,
        sample_every=E4_0_REFERENCE_STEPS,
        progress_every=E4_0_REFERENCE_STEPS,
        show_progress=False,
    ).final_state

    for tolerance in E4_0_TOLERANCES:
        run = integrate_gbs(
            initial_state,
            derivative,
            case.duration,
            initial_step=case.duration / 4.0,
            atol=tolerance,
            rtol=tolerance,
            substep_sequence=GBS_SUBSTEP_SEQUENCE,
        )
        runs[("nbody", tolerance)] = run
        position_error, velocity_error, combined_error = (
            _scaled_state_array_errors(
                run.final_state,
                reference,
                initial_state,
            )
        )
        run_invariants = _gbs_invariant_history(
            case.name,
            tolerance,
            run.times,
            run.states,
            masses,
        )
        invariant_rows.extend(run_invariants)
        invariants = _gbs_invariant_summary(run_invariants)
        summary_rows.append(
            {
                "system": case.name,
                "tolerance": tolerance,
                "position_error": position_error,
                "velocity_error": velocity_error,
                "combined_error": combined_error,
                "accepted_steps": run.accepted_steps,
                "rejected_steps": run.rejected_steps,
                "derivative_evaluations": run.derivative_evaluations,
                "maximum_accepted_error_norm": max(
                    attempt.error_norm
                    for attempt in run.attempts
                    if attempt.accepted
                ),
                "minimum_accepted_order": min(
                    attempt.order
                    for attempt in run.attempts
                    if attempt.accepted
                ),
                "maximum_accepted_order": max(
                    attempt.order
                    for attempt in run.attempts
                    if attempt.accepted
                ),
                "final_time": run.times[-1],
                **invariants,
                "elapsed_seconds": run.elapsed_seconds,
            }
        )
        attempt_rows.extend(
            _gbs_attempt_rows(case.name, tolerance, run)
        )

    rejection_input = initial_state.copy()
    rejection_before = rejection_input.copy()
    forced_rejection = gbs_attempt(
        rejection_input,
        derivative,
        2.0 * case.duration,
        atol=1e-12,
        rtol=1e-12,
        substep_sequence=(2, 4),
    )
    input_unchanged = np.array_equal(rejection_input, rejection_before)
    returned_state_unchanged = np.array_equal(
        forced_rejection.state,
        rejection_before,
    )
    attempt_rows.append(
        {
            "system": "forced oversized rejection",
            "tolerance": 1e-12,
            "attempt": 1,
            "start_time": 0.0,
            "accepted_end_time": 0.0,
            "accepted": forced_rejection.accepted,
            "step_size": forced_rejection.step_size,
            "next_step_size": forced_rejection.next_step_size,
            "error_norm": forced_rejection.error_norm,
            "selected_order": forced_rejection.order,
            "selected_levels": forced_rejection.levels_completed,
            "derivative_evaluations": forced_rejection.evaluations,
        }
    )

    scalar_rows = [
        row for row in summary_rows if row["system"] == "scalar y'=y"
    ]
    nbody_rows = [
        row for row in summary_rows if row["system"] == case.name
    ]
    all_runs = list(runs.values())
    audit = {
        "forced_oversized_step_rejected": not forced_rejection.accepted,
        "rejected_attempt_input_bitwise_unchanged": input_unchanged,
        "rejected_attempt_returned_state_bitwise_unchanged": (
            returned_state_unchanged
        ),
        "all_accepted_error_norms_at_most_one": all(
            attempt.error_norm <= 1.0
            for run in all_runs
            for attempt in run.attempts
            if attempt.accepted
        ),
        "all_final_times_exact": all(
            abs(run.times[-1] - (1.0 if key[0] == "scalar" else case.duration))
            <= 1e-12
            for key, run in runs.items()
        ),
        "all_states_finite": all(
            np.all(np.isfinite(run.states)) for run in all_runs
        ),
        "scalar_error_nonincreasing": _errors_nonincreasing(scalar_rows),
        "nbody_error_nonincreasing": _errors_nonincreasing(nbody_rows),
        "where_it_runs": (
            "Headless in Error.py with --e4-0, or by importing "
            "run_e4_0_experiment in Jupyter; never in Tkinter."
        ),
    }
    audit["passed"] = all(
        value for key, value in audit.items() if key != "where_it_runs"
    )
    return E40Experiment(
        summary_rows=summary_rows,
        attempt_rows=attempt_rows,
        invariant_rows=invariant_rows,
        runs=runs,
        audit=audit,
    )


def print_e4_0_summary(experiment):
    """Print adaptive-controller evidence in tolerance order."""

    print()
    print("E4.0 adaptive GBS controller shake-down")
    print("=" * 82)
    print(f"Overall result: {'PASS' if experiment.audit['passed'] else 'FAIL'}")
    for row in experiment.summary_rows:
        print(
            f"{row['system']}, tol={row['tolerance']:.0e}: "
            f"error={row['combined_error']:.3e}, "
            f"accepted/rejected={row['accepted_steps']}/"
            f"{row['rejected_steps']}, evals="
            f"{row['derivative_evaluations']}, order="
            f"{row['minimum_accepted_order']}-"
            f"{row['maximum_accepted_order']}, max norm="
            f"{row['maximum_accepted_error_norm']:.3e}"
        )
    print(f"Audit: {experiment.audit}")


def plot_e4_0_results(experiment):
    """Plot tolerance response and the tight-orbit controller history."""

    summary_figure, axes = plt.subplots(1, 2, figsize=(12, 5))
    for system in {row["system"] for row in experiment.summary_rows}:
        rows = sorted(
            (row for row in experiment.summary_rows if row["system"] == system),
            key=lambda row: row["tolerance"],
            reverse=True,
        )
        axes[0].loglog(
            [row["tolerance"] for row in rows],
            [row["combined_error"] for row in rows],
            marker="o",
            label=system,
        )
        axes[1].loglog(
            [row["tolerance"] for row in rows],
            [row["derivative_evaluations"] for row in rows],
            marker="o",
            label=system,
        )
    axes[0].set_xlabel("Requested tolerance")
    axes[0].set_ylabel("Endpoint error")
    axes[1].set_xlabel("Requested tolerance")
    axes[1].set_ylabel("Derivative evaluations")
    for axis in axes:
        axis.invert_xaxis()
        axis.grid(True, which="both", alpha=0.25)
        axis.legend(fontsize=8)
    summary_figure.suptitle("E4.0 adaptive GBS tolerance response")
    summary_figure.tight_layout()

    run = experiment.runs[("nbody", min(E4_0_TOLERANCES))]
    controller_figure, controller_axes = plt.subplots(
        2,
        1,
        figsize=(10, 7),
        sharex=True,
    )
    attempt_numbers = np.arange(1, len(run.attempts) + 1)
    controller_axes[0].semilogy(
        attempt_numbers,
        [attempt.step_size for attempt in run.attempts],
        marker="o",
    )
    controller_axes[0].set_ylabel("Attempted step size")
    controller_axes[1].step(
        attempt_numbers,
        [attempt.order for attempt in run.attempts],
        where="mid",
    )
    controller_axes[1].set_xlabel("Attempt number")
    controller_axes[1].set_ylabel("Selected order")
    for axis in controller_axes:
        axis.grid(True, which="both", alpha=0.25)
    controller_figure.suptitle(
        "E4.0 circular orbit controller history at tolerance 1e-10"
    )
    controller_figure.tight_layout()
    invariant_figure, invariant_axes = plt.subplots(
        2,
        1,
        figsize=(10, 7),
        sharex=True,
    )
    for tolerance in E4_0_TOLERANCES:
        rows = [
            row
            for row in experiment.invariant_rows
            if row["tolerance"] == tolerance
        ]
        invariant_axes[0].semilogy(
            [row["time"] for row in rows],
            [
                max(abs(row["signed_relative_energy_error"]), 1e-18)
                for row in rows
            ],
            marker="o",
            label=f"tol={tolerance:.0e}",
        )
        invariant_axes[1].semilogy(
            [row["time"] for row in rows],
            [
                max(row["relative_angular_momentum_error"], 1e-18)
                for row in rows
            ],
            marker="o",
            label=f"tol={tolerance:.0e}",
        )
    invariant_axes[0].set_ylabel("Absolute relative energy error")
    invariant_axes[1].set_ylabel("Relative angular-momentum error")
    invariant_axes[1].set_xlabel("Simulation time")
    for axis in invariant_axes:
        axis.grid(True, which="both", alpha=0.25)
        axis.legend(fontsize=8)
    invariant_figure.suptitle("E4.0 circular-orbit invariant histories")
    invariant_figure.tight_layout()
    return summary_figure, controller_figure, invariant_figure


def save_e4_0_results(experiment, output_directory):
    """Save E4.0 summary, controller history, audit, and plots."""

    output_directory = Path(output_directory).resolve()
    output_directory.mkdir(parents=True, exist_ok=True)
    summary_path = output_directory / "e4_0_summary.csv"
    attempts_path = output_directory / "e4_0_attempt_history.csv"
    invariants_path = output_directory / "e4_0_invariant_history.csv"
    audit_path = output_directory / "e4_0_audit.txt"
    tolerance_plot_path = output_directory / "e4_0_tolerance_response.png"
    controller_plot_path = output_directory / "e4_0_controller_history.png"
    invariant_plot_path = output_directory / "e4_0_invariant_history.png"
    _write_dict_rows(summary_path, experiment.summary_rows)
    _write_dict_rows(attempts_path, experiment.attempt_rows)
    _write_dict_rows(invariants_path, experiment.invariant_rows)
    with audit_path.open("w", encoding="utf-8") as stream:
        stream.write(
            f"E4.0 result: {'PASS' if experiment.audit['passed'] else 'FAIL'}\n"
        )
        for key, value in experiment.audit.items():
            stream.write(f"{key}: {value}\n")
    figures = plot_e4_0_results(experiment)
    figures[0].savefig(tolerance_plot_path, dpi=180)
    figures[1].savefig(controller_plot_path, dpi=180)
    figures[2].savefig(invariant_plot_path, dpi=180)
    for path in (
        summary_path,
        attempts_path,
        invariants_path,
        audit_path,
        tolerance_plot_path,
        controller_plot_path,
        invariant_plot_path,
    ):
        print(f"Saved E4.0 output: {path}")
    return {
        "figures": figures,
        "tolerance_plot": tolerance_plot_path,
        "controller_plot": controller_plot_path,
        "invariant_plot": invariant_plot_path,
        "audit": audit_path,
    }


def _e4_rk4_invariant_rows(result, steps_per_period, angular_scale, momentum_scale):
    """Convert sampled RK4 diagnostics to the common E4 history schema."""

    samples = result.samples
    return [
        {
            "method": "RK4",
            "control": steps_per_period,
            "time": samples["time"][index],
            "signed_relative_energy_error": samples[
                "relative_energy_error"
            ][index],
            "relative_momentum_error": (
                samples["momentum_error_norm"][index] / momentum_scale
            ),
            "relative_angular_momentum_error": (
                samples["angular_momentum_error_norm"][index]
                / angular_scale
            ),
            "minimum_pair_separation": samples[
                "minimum_pair_separation"
            ][index],
            "maximum_acceleration": samples["maximum_acceleration"][index],
        }
        for index in range(len(samples["time"]))
    ]


def _e4_summary_invariants(rows):
    """Reduce common E4 invariant rows to decision metrics."""

    return {
        "max_relative_energy_error": max(
            abs(row["signed_relative_energy_error"]) for row in rows
        ),
        "max_relative_momentum_error": max(
            row["relative_momentum_error"] for row in rows
        ),
        "max_relative_angular_momentum_error": max(
            row["relative_angular_momentum_error"] for row in rows
        ),
        "minimum_pair_separation": min(
            row["minimum_pair_separation"] for row in rows
        ),
        "maximum_acceleration": max(
            row["maximum_acceleration"] for row in rows
        ),
    }


def _least_work_qualifier(rows, *, require_energy):
    """Return the lowest-evaluation row satisfying registered E4 targets."""

    qualifying = [
        row
        for row in rows
        if row["combined_error"] <= E4_TRAJECTORY_TARGET
        and (
            not require_energy
            or row["max_relative_energy_error"] <= E4_ENERGY_TARGET
        )
    ]
    return min(
        qualifying,
        key=lambda row: row["derivative_evaluations"],
        default=None,
    )


def run_e4_experiment(
    *,
    gbs_tolerances=E4_TOLERANCES,
    rk4_steps_per_period=E4_RK4_STEPS_PER_PERIOD,
    command_name="--e4",
):
    """Run the registered 100-period matched-accuracy GBS/RK4 decision."""

    case = benchmark_cases()[0]
    initial_state = np.array(case.initial_rows, dtype=float, copy=True)
    masses = np.array(case.masses, dtype=float, copy=True)
    duration = E4_PERIODS * case.duration
    derivative = lambda current: state_derivative(current, masses)
    initial_diagnostics = diagnostics(initial_state, masses)
    angular_scale = max(
        float(np.linalg.norm(initial_diagnostics[4])),
        np.finfo(float).tiny,
    )
    momentum_scale = max(
        float(
            np.sum(
                masses[:, np.newaxis]
                * np.abs(initial_state[:, VELOCITY])
            )
        ),
        np.finfo(float).tiny,
    )

    summary_rows = []
    attempt_rows = []
    invariant_rows = []
    runs = {}

    for tolerance in gbs_tolerances:
        run = integrate_gbs(
            initial_state,
            derivative,
            duration,
            initial_step=case.duration / 4.0,
            atol=tolerance,
            rtol=tolerance,
            substep_sequence=GBS_SUBSTEP_SEQUENCE,
        )
        runs[("GBS", tolerance)] = run
        position_error, velocity_error, combined_error = (
            _scaled_state_array_errors(
                run.final_state,
                initial_state,
                initial_state,
            )
        )
        raw_invariants = _gbs_invariant_history(
            case.name,
            tolerance,
            run.times,
            run.states,
            masses,
        )
        common_invariants = [
            {
                "method": "GBS",
                "control": tolerance,
                "time": row["time"],
                "signed_relative_energy_error": row[
                    "signed_relative_energy_error"
                ],
                "relative_momentum_error": row[
                    "relative_momentum_error"
                ],
                "relative_angular_momentum_error": row[
                    "relative_angular_momentum_error"
                ],
                "minimum_pair_separation": row[
                    "minimum_pair_separation"
                ],
                "maximum_acceleration": row["maximum_acceleration"],
            }
            for row in raw_invariants
        ]
        invariant_rows.extend(common_invariants)
        invariant_summary = _e4_summary_invariants(common_invariants)
        summary_rows.append(
            {
                "method": "GBS",
                "control_name": "tolerance",
                "control_value": tolerance,
                "position_error": position_error,
                "velocity_error": velocity_error,
                "combined_error": combined_error,
                "accepted_steps": run.accepted_steps,
                "rejected_steps": run.rejected_steps,
                "derivative_evaluations": run.derivative_evaluations,
                "maximum_accepted_error_norm": max(
                    attempt.error_norm
                    for attempt in run.attempts
                    if attempt.accepted
                ),
                "minimum_accepted_order": min(
                    attempt.order
                    for attempt in run.attempts
                    if attempt.accepted
                ),
                "maximum_accepted_order": max(
                    attempt.order
                    for attempt in run.attempts
                    if attempt.accepted
                ),
                "final_time": run.times[-1],
                **invariant_summary,
                "elapsed_seconds": run.elapsed_seconds,
            }
        )
        for row in _gbs_attempt_rows(case.name, tolerance, run):
            attempt_rows.append(
                {
                    "method": "GBS",
                    "control": tolerance,
                    **{key: value for key, value in row.items() if key not in ("system", "tolerance")},
                }
            )

    for steps_per_period in rk4_steps_per_period:
        steps = E4_PERIODS * steps_per_period
        sample_every = max(1, steps_per_period // 10)
        run = run_rk4(
            initial_state=(initial_state, masses),
            steps=steps,
            dt=duration / steps,
            sample_every=sample_every,
            progress_every=steps,
            show_progress=False,
        )
        runs[("RK4", steps_per_period)] = run
        position_error, velocity_error, combined_error = (
            _scaled_state_array_errors(
                run.final_state,
                initial_state,
                initial_state,
            )
        )
        common_invariants = _e4_rk4_invariant_rows(
            run,
            steps_per_period,
            angular_scale,
            momentum_scale,
        )
        invariant_rows.extend(common_invariants)
        invariant_summary = _e4_summary_invariants(common_invariants)
        summary_rows.append(
            {
                "method": "RK4",
                "control_name": "steps_per_period",
                "control_value": steps_per_period,
                "position_error": position_error,
                "velocity_error": velocity_error,
                "combined_error": combined_error,
                "accepted_steps": steps,
                "rejected_steps": 0,
                "derivative_evaluations": run.acceleration_evaluations,
                "maximum_accepted_error_norm": np.nan,
                "minimum_accepted_order": 4,
                "maximum_accepted_order": 4,
                "final_time": run.samples["time"][-1],
                **invariant_summary,
                "elapsed_seconds": run.elapsed_seconds,
            }
        )

    gbs_rows = [row for row in summary_rows if row["method"] == "GBS"]
    rk4_rows = [row for row in summary_rows if row["method"] == "RK4"]
    best_gbs = _least_work_qualifier(gbs_rows, require_energy=True)
    best_rk4 = _least_work_qualifier(rk4_rows, require_energy=False)
    audit = {
        "all_states_finite": all(
            np.all(np.isfinite(run.states))
            if hasattr(run, "states")
            else np.all(np.isfinite(run.final_state))
            for run in runs.values()
        ),
        "all_final_times_exact": all(
            abs(row["final_time"] - duration) <= 1e-10
            for row in summary_rows
        ),
        "all_gbs_accepted_error_norms_at_most_one": all(
            attempt.error_norm <= 1.0
            for key, run in runs.items()
            if key[0] == "GBS"
            for attempt in run.attempts
            if attempt.accepted
        ),
        "gbs_qualifying_run_exists": best_gbs is not None,
        "rk4_qualifying_run_exists": best_rk4 is not None,
        "gbs_uses_fewer_evaluations_at_target": (
            best_gbs is not None
            and best_rk4 is not None
            and best_gbs["derivative_evaluations"]
            < best_rk4["derivative_evaluations"]
        ),
        "best_gbs_control": (
            None if best_gbs is None else best_gbs["control_value"]
        ),
        "best_gbs_evaluations": (
            None if best_gbs is None else best_gbs["derivative_evaluations"]
        ),
        "best_rk4_control": (
            None if best_rk4 is None else best_rk4["control_value"]
        ),
        "best_rk4_evaluations": (
            None if best_rk4 is None else best_rk4["derivative_evaluations"]
        ),
        "where_it_runs": (
            f"Headless in Error.py with {command_name}, or by importing "
            "run_e4_experiment in Jupyter; never in Tkinter."
        ),
    }
    required_checks = (
        "all_states_finite",
        "all_final_times_exact",
        "all_gbs_accepted_error_norms_at_most_one",
        "gbs_qualifying_run_exists",
        "rk4_qualifying_run_exists",
        "gbs_uses_fewer_evaluations_at_target",
    )
    audit["passed"] = all(audit[key] for key in required_checks)
    return E4Experiment(
        summary_rows=summary_rows,
        attempt_rows=attempt_rows,
        invariant_rows=invariant_rows,
        runs=runs,
        audit=audit,
    )


def print_e4_summary(experiment):
    """Print the registered 100-period accuracy/work decision."""

    print()
    print("E4 100-period GBS versus RK4 decision")
    print("=" * 82)
    print(f"Overall result: {'PASS' if experiment.audit['passed'] else 'FAIL'}")
    for row in experiment.summary_rows:
        print(
            f"{row['method']} {row['control_name']}="
            f"{row['control_value']:g}: error={row['combined_error']:.3e}, "
            f"max |dE|={row['max_relative_energy_error']:.3e}, "
            f"evals={row['derivative_evaluations']}, "
            f"accepted/rejected={row['accepted_steps']}/"
            f"{row['rejected_steps']}"
        )
    print(f"Audit: {experiment.audit}")


def plot_e4_results(experiment):
    """Plot E4 work/accuracy and qualifying-run invariant histories."""

    work_figure, axes = plt.subplots(1, 2, figsize=(12, 5))
    for method, color in (("GBS", "tab:purple"), ("RK4", "tab:green")):
        rows = sorted(
            (row for row in experiment.summary_rows if row["method"] == method),
            key=lambda row: row["derivative_evaluations"],
        )
        axes[0].loglog(
            [row["derivative_evaluations"] for row in rows],
            [row["combined_error"] for row in rows],
            marker="o",
            color=color,
            label=method,
        )
        axes[1].loglog(
            [row["derivative_evaluations"] for row in rows],
            [row["max_relative_energy_error"] for row in rows],
            marker="o",
            color=color,
            label=method,
        )
    axes[0].axhline(E4_TRAJECTORY_TARGET, color="black", linestyle="--")
    axes[1].axhline(E4_ENERGY_TARGET, color="black", linestyle="--")
    axes[0].set_ylabel("Scaled 100-period trajectory error")
    axes[1].set_ylabel("Maximum relative energy error")
    for axis in axes:
        axis.set_xlabel("Derivative/acceleration evaluations")
        axis.grid(True, which="both", alpha=0.25)
        axis.legend()
    work_figure.suptitle("E4 matched-work accuracy over 100 circular periods")
    work_figure.tight_layout()

    best_controls = {
        "GBS": experiment.audit["best_gbs_control"],
        "RK4": experiment.audit["best_rk4_control"],
    }
    invariant_figure, invariant_axes = plt.subplots(
        2,
        1,
        figsize=(10, 7),
        sharex=True,
    )
    for method, control in best_controls.items():
        if control is None:
            method_rows = [
                row
                for row in experiment.summary_rows
                if row["method"] == method
            ]
            control = max(
                method_rows,
                key=lambda row: row["derivative_evaluations"],
            )["control_value"]
        rows = [
            row
            for row in experiment.invariant_rows
            if row["method"] == method
            and float(row["control"]) == float(control)
        ]
        invariant_axes[0].semilogy(
            [row["time"] for row in rows],
            [
                max(abs(row["signed_relative_energy_error"]), 1e-18)
                for row in rows
            ],
            label=method,
        )
        invariant_axes[1].semilogy(
            [row["time"] for row in rows],
            [
                max(row["relative_angular_momentum_error"], 1e-18)
                for row in rows
            ],
            label=method,
        )
    invariant_axes[0].set_ylabel("Absolute relative energy error")
    invariant_axes[1].set_ylabel("Relative angular-momentum error")
    invariant_axes[1].set_xlabel("Simulation time")
    for axis in invariant_axes:
        axis.grid(True, which="both", alpha=0.25)
        axis.legend()
    invariant_figure.suptitle(
        "E4 qualifying or finest-available invariant histories"
    )
    invariant_figure.tight_layout()
    return work_figure, invariant_figure


def save_e4_results(experiment, output_directory):
    """Save E4 decision tables, audit, and figures."""

    output_directory = Path(output_directory).resolve()
    output_directory.mkdir(parents=True, exist_ok=True)
    summary_path = output_directory / "e4_summary.csv"
    attempts_path = output_directory / "e4_gbs_attempt_history.csv"
    invariants_path = output_directory / "e4_invariant_history.csv"
    audit_path = output_directory / "e4_audit.txt"
    work_plot_path = output_directory / "e4_work_accuracy.png"
    invariant_plot_path = output_directory / "e4_qualifying_invariants.png"
    _write_dict_rows(summary_path, experiment.summary_rows)
    _write_dict_rows(attempts_path, experiment.attempt_rows)
    _write_dict_rows(invariants_path, experiment.invariant_rows)
    with audit_path.open("w", encoding="utf-8") as stream:
        stream.write(
            f"E4 result: {'PASS' if experiment.audit['passed'] else 'FAIL'}\n"
        )
        for key, value in experiment.audit.items():
            stream.write(f"{key}: {value}\n")
    figures = plot_e4_results(experiment)
    figures[0].savefig(work_plot_path, dpi=180)
    figures[1].savefig(invariant_plot_path, dpi=180)
    for path in (
        summary_path,
        attempts_path,
        invariants_path,
        audit_path,
        work_plot_path,
        invariant_plot_path,
    ):
        print(f"Saved E4 output: {path}")
    return {
        "figures": figures,
        "work_plot": work_plot_path,
        "invariant_plot": invariant_plot_path,
        "audit": audit_path,
    }


def _e5_drift_metrics(rows):
    """Fit secular energy drift and compare early/late envelopes."""

    times = np.asarray([row["time"] for row in rows], dtype=float)
    errors = np.asarray(
        [row["signed_relative_energy_error"] for row in rows],
        dtype=float,
    )
    slope, intercept = np.polyfit(times, errors, 1)
    fitted = slope * times + intercept
    residuals = errors - fitted
    centered_time = times - np.mean(times)
    sum_squared_time = float(np.sum(centered_time**2))
    if len(times) > 2 and sum_squared_time > 0:
        residual_variance = float(np.sum(residuals**2)) / (len(times) - 2)
        slope_standard_error = math.sqrt(
            residual_variance / sum_squared_time
        )
    else:
        slope_standard_error = math.inf
    slope_t_statistic = (
        float(slope / slope_standard_error)
        if slope_standard_error > 0
        else math.copysign(math.inf, slope)
    )
    duration = float(times[-1] - times[0])
    maximum_error = float(np.max(np.abs(errors)))
    fitted_change = abs(float(slope)) * duration
    drift_fraction = fitted_change / max(
        maximum_error,
        np.finfo(float).tiny,
    )
    quarter = duration / 4.0
    early_envelope = float(
        np.max(np.abs(errors[times <= times[0] + quarter]))
    )
    late_envelope = float(
        np.max(np.abs(errors[times >= times[-1] - quarter]))
    )
    envelope_ratio = late_envelope / max(
        early_envelope,
        np.finfo(float).tiny,
    )
    return {
        "max_relative_energy_error": maximum_error,
        "fitted_energy_drift_slope": float(slope),
        "fitted_energy_intercept": float(intercept),
        "slope_standard_error": slope_standard_error,
        "slope_t_statistic": slope_t_statistic,
        "fitted_energy_change": fitted_change,
        "drift_fraction_of_envelope": drift_fraction,
        "first_quarter_energy_envelope": early_envelope,
        "last_quarter_energy_envelope": late_envelope,
        "late_to_early_envelope_ratio": envelope_ratio,
        "energy_is_bounded": (
            drift_fraction <= E5_BOUNDED_DRIFT_FRACTION
            and envelope_ratio <= E5_BOUNDED_ENVELOPE_RATIO
        ),
        "energy_has_significant_drift": (
            abs(slope_t_statistic) >= E5_SIGNIFICANT_T_STATISTIC
            and drift_fraction >= E5_SIGNIFICANT_DRIFT_FRACTION
        ),
    }


def _e5_fixed_invariant_rows(
    method,
    result,
    angular_scale,
    momentum_scale,
):
    """Convert one fixed-step diagnostic history to the E5 schema."""

    samples = result.samples
    return [
        {
            "method": method,
            "time": samples["time"][index],
            "signed_relative_energy_error": samples[
                "relative_energy_error"
            ][index],
            "relative_momentum_error": (
                samples["momentum_error_norm"][index] / momentum_scale
            ),
            "relative_angular_momentum_error": (
                samples["angular_momentum_error_norm"][index]
                / angular_scale
            ),
            "minimum_pair_separation": samples[
                "minimum_pair_separation"
            ][index],
            "maximum_acceleration": samples["maximum_acceleration"][index],
        }
        for index in range(len(samples["time"]))
    ]


def _wrapped_phase_error(state, reference_state):
    """Return body-zero's shortest terminal planar phase difference."""

    angle = math.atan2(state[0, 1], state[0, 0])
    reference_angle = math.atan2(
        reference_state[0, 1],
        reference_state[0, 0],
    )
    return abs(
        math.atan2(
            math.sin(angle - reference_angle),
            math.cos(angle - reference_angle),
        )
    )


def _velocity_reversal_state(state):
    """Return a copied state with all velocity components reversed."""

    reversed_state = np.array(state, dtype=float, copy=True)
    reversed_state[:, VELOCITY] *= -1.0
    return reversed_state


def _e5_reversibility_errors(case):
    """Run the registered 100-period velocity-reversal companions."""

    initial_state = np.array(case.initial_rows, dtype=float, copy=True)
    masses = np.array(case.masses, dtype=float, copy=True)
    duration = E5_REVERSIBILITY_PERIODS * case.duration
    derivative = lambda current: state_derivative(current, masses)
    errors = {}

    gbs_forward = integrate_gbs(
        initial_state,
        derivative,
        duration,
        initial_step=case.duration / 4.0,
        atol=E5_GBS_TOLERANCE,
        rtol=E5_GBS_TOLERANCE,
        substep_sequence=GBS_SUBSTEP_SEQUENCE,
    )
    gbs_reverse = integrate_gbs(
        _velocity_reversal_state(gbs_forward.final_state),
        derivative,
        duration,
        initial_step=case.duration / 4.0,
        atol=E5_GBS_TOLERANCE,
        rtol=E5_GBS_TOLERANCE,
        substep_sequence=GBS_SUBSTEP_SEQUENCE,
    )
    errors["GBS"] = _scaled_state_array_errors(
        _velocity_reversal_state(gbs_reverse.final_state),
        initial_state,
        initial_state,
    )[2]

    fixed_settings = {
        "RK4": (run_rk4, E5_RK4_STEPS_PER_PERIOD),
        "Velocity Verlet": (
            run_velocity_verlet,
            E5_VERLET_STEPS_PER_PERIOD,
        ),
    }
    for method, (runner, steps_per_period) in fixed_settings.items():
        steps = E5_REVERSIBILITY_PERIODS * steps_per_period
        settings = {
            "steps": steps,
            "dt": duration / steps,
            "sample_every": steps,
            "progress_every": steps,
            "show_progress": False,
        }
        forward = runner(
            initial_state=(initial_state, masses),
            **settings,
        )
        reverse = runner(
            initial_state=(
                _velocity_reversal_state(forward.final_state),
                masses,
            ),
            **settings,
        )
        errors[method] = _scaled_state_array_errors(
            _velocity_reversal_state(reverse.final_state),
            initial_state,
            initial_state,
        )[2]
    return errors


def run_e5_experiment():
    """Run the registered equal-work 10,000-period E5 experiment."""

    case = benchmark_cases()[0]
    initial_state = np.array(case.initial_rows, dtype=float, copy=True)
    masses = np.array(case.masses, dtype=float, copy=True)
    duration = E5_PERIODS * case.duration
    derivative = lambda current: state_derivative(current, masses)
    initial_values = diagnostics(initial_state, masses)
    angular_scale = max(
        float(np.linalg.norm(initial_values[4])),
        np.finfo(float).tiny,
    )
    momentum_scale = max(
        float(
            np.sum(
                masses[:, np.newaxis]
                * np.abs(initial_state[:, VELOCITY])
            )
        ),
        np.finfo(float).tiny,
    )
    summary_rows = []
    invariant_rows = []
    attempt_rows = []

    gbs = integrate_gbs(
        initial_state,
        derivative,
        duration,
        initial_step=case.duration / 4.0,
        atol=E5_GBS_TOLERANCE,
        rtol=E5_GBS_TOLERANCE,
        substep_sequence=GBS_SUBSTEP_SEQUENCE,
    )
    raw_gbs_invariants = _gbs_invariant_history(
        case.name,
        E5_GBS_TOLERANCE,
        gbs.times,
        gbs.states,
        masses,
    )
    gbs_invariants = [
        {
            "method": "GBS",
            **{
                key: value
                for key, value in row.items()
                if key not in ("system", "tolerance")
            },
        }
        for row in raw_gbs_invariants
    ]
    invariant_rows.extend(gbs_invariants)
    for row in _gbs_attempt_rows(
        case.name,
        E5_GBS_TOLERANCE,
        gbs,
    ):
        attempt_rows.append(
            {
                "method": "GBS",
                **{
                    key: value
                    for key, value in row.items()
                    if key not in ("system", "tolerance")
                },
            }
        )
    gbs_errors = _scaled_state_array_errors(
        gbs.final_state,
        initial_state,
        initial_state,
    )
    gbs_invariant_summary = _e4_summary_invariants(gbs_invariants)
    summary_rows.append(
        {
            "method": "GBS",
            "control": f"tolerance={E5_GBS_TOLERANCE:.0e}",
            "position_error": gbs_errors[0],
            "velocity_error": gbs_errors[1],
            "combined_error": gbs_errors[2],
            "wrapped_phase_error_radians": _wrapped_phase_error(
                gbs.final_state,
                initial_state,
            ),
            "accepted_steps": gbs.accepted_steps,
            "rejected_steps": gbs.rejected_steps,
            "derivative_evaluations": gbs.derivative_evaluations,
            "final_time": gbs.times[-1],
            **gbs_invariant_summary,
            **_e5_drift_metrics(gbs_invariants),
            "elapsed_seconds": gbs.elapsed_seconds,
        }
    )

    fixed_settings = {
        "RK4": (run_rk4, E5_RK4_STEPS_PER_PERIOD),
        "Velocity Verlet": (
            run_velocity_verlet,
            E5_VERLET_STEPS_PER_PERIOD,
        ),
    }
    for method, (runner, steps_per_period) in fixed_settings.items():
        steps = E5_PERIODS * steps_per_period
        sample_every = E5_SAMPLE_PERIODS * steps_per_period
        run = runner(
            initial_state=(initial_state, masses),
            steps=steps,
            dt=duration / steps,
            sample_every=sample_every,
            progress_every=steps,
            show_progress=False,
        )
        rows = _e5_fixed_invariant_rows(
            method,
            run,
            angular_scale,
            momentum_scale,
        )
        invariant_rows.extend(rows)
        errors = _scaled_state_array_errors(
            run.final_state,
            initial_state,
            initial_state,
        )
        invariant_summary = _e4_summary_invariants(rows)
        summary_rows.append(
            {
                "method": method,
                "control": f"steps_per_period={steps_per_period}",
                "position_error": errors[0],
                "velocity_error": errors[1],
                "combined_error": errors[2],
                "wrapped_phase_error_radians": _wrapped_phase_error(
                    run.final_state,
                    initial_state,
                ),
                "accepted_steps": steps,
                "rejected_steps": 0,
                "derivative_evaluations": run.acceleration_evaluations,
                "final_time": run.samples["time"][-1],
                **invariant_summary,
                **_e5_drift_metrics(rows),
                "elapsed_seconds": run.elapsed_seconds,
            }
        )

    reversibility_errors = _e5_reversibility_errors(case)
    for row in summary_rows:
        row["reversibility_error_100_periods"] = reversibility_errors[
            row["method"]
        ]

    evaluations = np.asarray(
        [row["derivative_evaluations"] for row in summary_rows],
        dtype=float,
    )
    mean_evaluations = float(np.mean(evaluations))
    work_deviations = np.abs(evaluations - mean_evaluations) / mean_evaluations
    by_method = {row["method"]: row for row in summary_rows}
    verlet_bounded = by_method["Velocity Verlet"]["energy_is_bounded"]
    comparator_drift = (
        by_method["GBS"]["energy_has_significant_drift"]
        or by_method["RK4"]["energy_has_significant_drift"]
    )
    gbs_retains_accuracy = (
        by_method["GBS"]["combined_error"] <= E4_TRAJECTORY_TARGET
        and not by_method["GBS"]["energy_has_significant_drift"]
    )
    if verlet_bounded and comparator_drift:
        outcome = "long-horizon symplectic"
    elif gbs_retains_accuracy:
        outcome = "high-accuracy adaptive"
    else:
        outcome = "close-encounter requirement"

    audit = {
        "all_states_finite": all(
            np.all(np.isfinite(gbs.states))
            and all(
                np.isfinite(value)
                for value in row.values()
                if isinstance(value, (float, np.floating))
            )
            for row in summary_rows
        ),
        "all_final_times_exact": all(
            abs(row["final_time"] - duration) <= 1e-8
            for row in summary_rows
        ),
        "all_gbs_accepted_error_norms_at_most_one": all(
            attempt.error_norm <= 1.0
            for attempt in gbs.attempts
            if attempt.accepted
        ),
        "equal_work_within_ten_percent": bool(
            np.all(work_deviations <= E5_WORK_RELATIVE_TOLERANCE)
        ),
        "maximum_work_deviation": float(np.max(work_deviations)),
        "velocity_verlet_energy_bounded": verlet_bounded,
        "gbs_significant_energy_drift": by_method["GBS"][
            "energy_has_significant_drift"
        ],
        "rk4_significant_energy_drift": by_method["RK4"][
            "energy_has_significant_drift"
        ],
        "outcome": outcome,
        "where_it_runs": (
            "Headless in Error.py with --e5, or by importing "
            "run_e5_experiment in Jupyter; never in Tkinter."
        ),
    }
    audit["passed"] = all(
        audit[key]
        for key in (
            "all_states_finite",
            "all_final_times_exact",
            "all_gbs_accepted_error_norms_at_most_one",
            "equal_work_within_ten_percent",
        )
    )
    return E5Experiment(
        summary_rows=summary_rows,
        invariant_rows=invariant_rows,
        attempt_rows=attempt_rows,
        audit=audit,
    )


def print_e5_summary(experiment):
    """Print E5's long-horizon decision evidence."""

    print()
    print("E5 equal-work 10,000-period structure-preservation decision")
    print("=" * 82)
    print(f"Audit result: {'PASS' if experiment.audit['passed'] else 'FAIL'}")
    print(f"Decision outcome: {experiment.audit['outcome']}")
    for row in experiment.summary_rows:
        print(
            f"{row['method']}: evals={row['derivative_evaluations']}, "
            f"trajectory={row['combined_error']:.3e}, "
            f"max |dE|={row['max_relative_energy_error']:.3e}, "
            f"drift/envelope={row['drift_fraction_of_envelope']:.3e}, "
            f"late/early={row['late_to_early_envelope_ratio']:.3e}, "
            f"t={row['slope_t_statistic']:.3e}, "
            f"reversal={row['reversibility_error_100_periods']:.3e}"
        )
    print(f"Audit: {experiment.audit}")


def plot_e5_results(experiment, period):
    """Plot complete E5 energy histories, fits, and endpoint metrics."""

    colors = {
        "GBS": "tab:purple",
        "RK4": "tab:green",
        "Velocity Verlet": "tab:orange",
    }
    energy_figure, axes = plt.subplots(2, 1, figsize=(11, 8), sharex=True)
    for method in colors:
        rows = [
            row for row in experiment.invariant_rows if row["method"] == method
        ]
        periods = np.asarray([row["time"] for row in rows]) / period
        errors = np.asarray(
            [row["signed_relative_energy_error"] for row in rows]
        )
        summary = next(
            row for row in experiment.summary_rows if row["method"] == method
        )
        fitted = (
            summary["fitted_energy_drift_slope"]
            * np.asarray([row["time"] for row in rows])
            + summary["fitted_energy_intercept"]
        )
        axes[0].plot(
            periods,
            errors,
            color=colors[method],
            linewidth=1.0,
            label=method,
        )
        axes[1].plot(
            periods,
            np.maximum(np.abs(errors), 1e-18),
            color=colors[method],
            linewidth=1.0,
            label=method,
        )
        axes[0].plot(
            periods,
            fitted,
            color=colors[method],
            linestyle="--",
            linewidth=1.0,
        )
    axes[0].set_ylabel("Signed relative energy error")
    axes[0].ticklabel_format(axis="y", style="sci", scilimits=(0, 0))
    axes[1].set_yscale("log")
    axes[1].set_ylabel("Absolute relative energy error")
    axes[1].set_xlabel("Orbital periods")
    for axis in axes:
        axis.grid(True, which="both", alpha=0.25)
        axis.legend()
    energy_figure.suptitle("E5 complete 10,000-period energy histories")
    energy_figure.tight_layout()

    metric_figure, metric_axes = plt.subplots(1, 2, figsize=(12, 5))
    methods = [row["method"] for row in experiment.summary_rows]
    x_values = np.arange(len(methods))
    metric_axes[0].bar(
        x_values,
        [row["derivative_evaluations"] for row in experiment.summary_rows],
        color=[colors[method] for method in methods],
    )
    metric_axes[0].set_ylabel("Derivative/acceleration evaluations")
    metric_axes[1].bar(
        x_values - 0.18,
        [
            max(row["wrapped_phase_error_radians"], 1e-18)
            for row in experiment.summary_rows
        ],
        width=0.36,
        label="wrapped phase error",
    )
    metric_axes[1].bar(
        x_values + 0.18,
        [
            max(row["reversibility_error_100_periods"], 1e-18)
            for row in experiment.summary_rows
        ],
        width=0.36,
        label="100-period reversal error",
    )
    metric_axes[1].set_yscale("log")
    metric_axes[1].set_ylabel("Error")
    metric_axes[1].legend()
    for axis in metric_axes:
        axis.set_xticks(x_values, methods, rotation=15)
        axis.grid(True, axis="y", alpha=0.25)
    metric_figure.suptitle("E5 equal-work phase and reversibility metrics")
    metric_figure.tight_layout()
    return energy_figure, metric_figure


def save_e5_results(experiment, output_directory):
    """Save E5 histories, audit, and plots."""

    output_directory = Path(output_directory).resolve()
    output_directory.mkdir(parents=True, exist_ok=True)
    summary_path = output_directory / "e5_summary.csv"
    invariants_path = output_directory / "e5_invariant_history.csv"
    attempts_path = output_directory / "e5_gbs_attempt_history.csv"
    audit_path = output_directory / "e5_audit.txt"
    energy_plot_path = output_directory / "e5_energy_histories.png"
    metric_plot_path = output_directory / "e5_phase_work_reversibility.png"
    _write_dict_rows(summary_path, experiment.summary_rows)
    _write_dict_rows(invariants_path, experiment.invariant_rows)
    _write_dict_rows(attempts_path, experiment.attempt_rows)
    with audit_path.open("w", encoding="utf-8") as stream:
        stream.write(
            f"E5 result: {'PASS' if experiment.audit['passed'] else 'FAIL'}\n"
        )
        for key, value in experiment.audit.items():
            stream.write(f"{key}: {value}\n")
    figures = plot_e5_results(experiment, benchmark_cases()[0].duration)
    figures[0].savefig(energy_plot_path, dpi=180)
    figures[1].savefig(metric_plot_path, dpi=180)
    for path in (
        summary_path,
        invariants_path,
        attempts_path,
        audit_path,
        energy_plot_path,
        metric_plot_path,
    ):
        print(f"Saved E5 output: {path}")
    return {
        "figures": figures,
        "energy_plot": energy_plot_path,
        "metric_plot": metric_plot_path,
        "audit": audit_path,
    }


def _e6_0_initial_state():
    """Return the pre-registered equal-mass softened flyby."""

    state = np.array(
        [
            [-10.0, -0.25, 0.0, 0.5, 0.0, 0.0],
            [10.0, 0.25, 0.0, -0.5, 0.0, 0.0],
        ],
        dtype=float,
    )
    return state, np.ones(2, dtype=float)


def _e6_0_reference(initial_state, masses, *, rtol, atol):
    """Integrate the flyby independently with SciPy DOP853."""

    from scipy.integrate import solve_ivp

    times = np.linspace(0.0, E6_0_DURATION, E6_0_REFERENCE_SAMPLES)
    solution = solve_ivp(
        lambda _time, flat_state: state_derivative(
            flat_state.reshape((-1, 6)),
            masses,
        ).reshape(-1),
        (0.0, E6_0_DURATION),
        initial_state.reshape(-1),
        method="DOP853",
        t_eval=times,
        rtol=rtol,
        atol=atol,
    )
    if not solution.success:
        raise RuntimeError(f"DOP853 reference failed: {solution.message}")
    states = solution.y.T.reshape((-1, len(masses), 6))
    return times, states, solution.nfev


def _e6_0_relative_velocity_angle(state):
    """Return the planar outgoing relative-velocity direction."""

    relative_velocity = state[1, VELOCITY] - state[0, VELOCITY]
    return math.atan2(relative_velocity[1], relative_velocity[0])


def _angle_difference(first, second):
    """Return the absolute shortest difference between two angles."""

    return abs(
        math.atan2(
            math.sin(first - second),
            math.cos(first - second),
        )
    )


def _e6_0_attempt_history(tolerance, run):
    """Attach accepted-state separation to every GBS attempt."""

    rows = []
    accepted_index = 0
    accepted_time = 0.0
    current_state = run.states[accepted_index]
    for attempt_number, attempt in enumerate(run.attempts, start=1):
        start_separation = float(
            np.linalg.norm(
                current_state[1, POSITION] - current_state[0, POSITION]
            )
        )
        end_separation = start_separation
        if attempt.accepted:
            accepted_index += 1
            current_state = run.states[accepted_index]
            accepted_time = run.times[accepted_index]
            end_separation = float(
                np.linalg.norm(
                    current_state[1, POSITION]
                    - current_state[0, POSITION]
                )
            )
        rows.append(
            {
                "tolerance": tolerance,
                "attempt": attempt_number,
                "accepted_time": accepted_time,
                "accepted": attempt.accepted,
                "step_size": attempt.step_size,
                "next_step_size": attempt.next_step_size,
                "error_norm": attempt.error_norm,
                "selected_order": attempt.order,
                "derivative_evaluations": attempt.evaluations,
                "start_separation": start_separation,
                "end_separation": end_separation,
                "encounter_distance": min(
                    start_separation,
                    end_separation,
                ),
            }
        )
    return rows


def run_e6_0_experiment():
    """Validate the registered close encounter and GBS response."""

    initial_state, masses = _e6_0_initial_state()
    reference_times, reference_states, reference_evaluations = (
        _e6_0_reference(
            initial_state,
            masses,
            rtol=1e-12,
            atol=1e-14,
        )
    )
    tight_times, tight_states, tight_reference_evaluations = (
        _e6_0_reference(
            initial_state,
            masses,
            rtol=2e-13,
            atol=2e-15,
        )
    )
    reference_endpoint_error = _scaled_state_array_errors(
        reference_states[-1],
        tight_states[-1],
        initial_state,
    )[2]
    reference_angle_error = _angle_difference(
        _e6_0_relative_velocity_angle(reference_states[-1]),
        _e6_0_relative_velocity_angle(tight_states[-1]),
    )

    reference_rows = []
    for time_value, state in zip(tight_times, tight_states):
        separation = float(
            np.linalg.norm(state[1, POSITION] - state[0, POSITION])
        )
        maximum_acceleration = float(
            np.max(
                np.linalg.norm(
                    accelerations(state[:, POSITION], masses),
                    axis=1,
                )
            )
        )
        reference_rows.append(
            {
                "time": time_value,
                "pair_separation": separation,
                "maximum_acceleration": maximum_acceleration,
            }
        )

    derivative = lambda current: state_derivative(current, masses)
    summary_rows = []
    attempt_rows = []
    runs = {}
    for tolerance in E6_0_TOLERANCES:
        run = integrate_gbs(
            initial_state,
            derivative,
            E6_0_DURATION,
            initial_step=10.0,
            atol=tolerance,
            rtol=tolerance,
            substep_sequence=GBS_SUBSTEP_SEQUENCE,
        )
        runs[tolerance] = run
        rows = _e6_0_attempt_history(tolerance, run)
        attempt_rows.extend(rows)
        accepted_rows = [row for row in rows if row["accepted"]]
        near_steps = [
            row["step_size"]
            for row in accepted_rows
            if row["encounter_distance"] <= 2.0 * SOFTENING
        ]
        far_steps = [
            row["step_size"]
            for row in accepted_rows
            if row["encounter_distance"] >= 5.0 * SOFTENING
        ]
        minimum_near_step = min(near_steps, default=math.inf)
        median_far_step = (
            float(np.median(far_steps)) if far_steps else math.nan
        )
        contraction_ratio = minimum_near_step / median_far_step
        endpoint_errors = _scaled_state_array_errors(
            run.final_state,
            tight_states[-1],
            initial_state,
        )
        invariant_rows = _gbs_invariant_history(
            "E controlled flyby",
            tolerance,
            run.times,
            run.states,
            masses,
        )
        invariant_summary = _gbs_invariant_summary(invariant_rows)
        summary_rows.append(
            {
                "tolerance": tolerance,
                "position_error": endpoint_errors[0],
                "velocity_error": endpoint_errors[1],
                "combined_error": endpoint_errors[2],
                "outgoing_angle_error": _angle_difference(
                    _e6_0_relative_velocity_angle(run.final_state),
                    _e6_0_relative_velocity_angle(tight_states[-1]),
                ),
                "accepted_steps": run.accepted_steps,
                "rejected_steps": run.rejected_steps,
                "derivative_evaluations": run.derivative_evaluations,
                "maximum_accepted_error_norm": max(
                    attempt.error_norm
                    for attempt in run.attempts
                    if attempt.accepted
                ),
                "minimum_near_step": minimum_near_step,
                "median_far_step": median_far_step,
                "near_to_far_step_ratio": contraction_ratio,
                "final_time": run.times[-1],
                **invariant_summary,
                "elapsed_seconds": run.elapsed_seconds,
            }
        )

    ordered = sorted(
        summary_rows,
        key=lambda row: row["tolerance"],
        reverse=True,
    )
    endpoint_errors = [row["combined_error"] for row in ordered]
    angle_errors = [row["outgoing_angle_error"] for row in ordered]
    tightest = min(summary_rows, key=lambda row: row["tolerance"])
    audit = {
        "reference_times_match": np.array_equal(
            reference_times,
            tight_times,
        ),
        "reference_endpoint_error_at_most_1e_9": (
            reference_endpoint_error <= 1e-9
        ),
        "reference_angle_error_at_most_1e_9": (
            reference_angle_error <= 1e-9
        ),
        "reference_minimum_separation_at_most_2_softening": (
            min(row["pair_separation"] for row in reference_rows)
            <= 2.0 * SOFTENING
        ),
        "reference_maximum_acceleration_at_least_0_1": (
            max(row["maximum_acceleration"] for row in reference_rows)
            >= 0.1
        ),
        "all_gbs_states_finite": all(
            np.all(np.isfinite(run.states)) for run in runs.values()
        ),
        "all_gbs_final_times_exact": all(
            abs(run.times[-1] - E6_0_DURATION) <= 1e-12
            for run in runs.values()
        ),
        "all_gbs_accepted_error_norms_at_most_one": all(
            attempt.error_norm <= 1.0
            for run in runs.values()
            for attempt in run.attempts
            if attempt.accepted
        ),
        "endpoint_error_nonincreasing": all(
            later <= earlier * (1.0 + 1e-12) + np.finfo(float).eps
            for earlier, later in zip(endpoint_errors, endpoint_errors[1:])
        ),
        "angle_error_nonincreasing": all(
            later <= earlier * (1.0 + 1e-12) + np.finfo(float).eps
            for earlier, later in zip(angle_errors, angle_errors[1:])
        ),
        "at_least_one_rejected_attempt": any(
            run.rejected_steps > 0 for run in runs.values()
        ),
        "tightest_step_contraction_at_most_one_quarter": (
            tightest["near_to_far_step_ratio"] <= 0.25
        ),
        "reference_endpoint_error": reference_endpoint_error,
        "reference_angle_error": reference_angle_error,
        "reference_evaluations": reference_evaluations,
        "tight_reference_evaluations": tight_reference_evaluations,
        "where_it_runs": (
            "Headless in Error.py with --e6-0, or by importing "
            "run_e6_0_experiment in Jupyter; never in Tkinter."
        ),
    }
    required = [
        key
        for key in audit
        if key
        not in (
            "reference_endpoint_error",
            "reference_angle_error",
            "reference_evaluations",
            "tight_reference_evaluations",
            "where_it_runs",
        )
    ]
    audit["passed"] = all(audit[key] for key in required)
    return E60Experiment(
        summary_rows=summary_rows,
        attempt_rows=attempt_rows,
        reference_rows=reference_rows,
        runs=runs,
        audit=audit,
    )


def print_e6_0_summary(experiment):
    """Print the close-encounter gate evidence."""

    print()
    print("E6.0 controlled close-encounter and reference gate")
    print("=" * 82)
    print(f"Overall result: {'PASS' if experiment.audit['passed'] else 'FAIL'}")
    print(
        "Reference: endpoint disagreement="
        f"{experiment.audit['reference_endpoint_error']:.3e}, angle="
        f"{experiment.audit['reference_angle_error']:.3e}"
    )
    for row in experiment.summary_rows:
        print(
            f"GBS tol={row['tolerance']:.0e}: "
            f"endpoint={row['combined_error']:.3e}, "
            f"angle={row['outgoing_angle_error']:.3e}, "
            f"accepted/rejected={row['accepted_steps']}/"
            f"{row['rejected_steps']}, evals="
            f"{row['derivative_evaluations']}, contraction="
            f"{row['near_to_far_step_ratio']:.3e}"
        )
    print(f"Audit: {experiment.audit}")


def plot_e6_0_results(experiment):
    """Plot the reference encounter and GBS controller response."""

    reference_figure, axes = plt.subplots(2, 1, figsize=(10, 7), sharex=True)
    axes[0].plot(
        [row["time"] for row in experiment.reference_rows],
        [row["pair_separation"] for row in experiment.reference_rows],
        color="tab:blue",
    )
    axes[0].axhline(2.0 * SOFTENING, color="black", linestyle="--")
    axes[0].set_ylabel("Pair separation")
    axes[1].plot(
        [row["time"] for row in experiment.reference_rows],
        [row["maximum_acceleration"] for row in experiment.reference_rows],
        color="tab:red",
    )
    axes[1].axhline(0.1, color="black", linestyle="--")
    axes[1].set_ylabel("Maximum acceleration")
    axes[1].set_xlabel("Simulation time")
    for axis in axes:
        axis.grid(True, alpha=0.25)
    reference_figure.suptitle("E6.0 controlled softened close encounter")
    reference_figure.tight_layout()

    tightest = min(E6_0_TOLERANCES)
    rows = [
        row
        for row in experiment.attempt_rows
        if row["tolerance"] == tightest
    ]
    controller_figure, controller_axes = plt.subplots(
        2,
        1,
        figsize=(10, 7),
        sharex=True,
    )
    colors = [
        "tab:blue" if row["accepted"] else "tab:red" for row in rows
    ]
    controller_axes[0].scatter(
        [row["accepted_time"] for row in rows],
        [row["step_size"] for row in rows],
        c=colors,
    )
    controller_axes[0].set_yscale("log")
    controller_axes[0].set_ylabel("Attempted macro-step")
    controller_axes[1].plot(
        [row["accepted_time"] for row in rows],
        [row["encounter_distance"] for row in rows],
        marker="o",
    )
    controller_axes[1].axhline(
        2.0 * SOFTENING,
        color="black",
        linestyle="--",
    )
    controller_axes[1].set_ylabel("Encounter distance")
    controller_axes[1].set_xlabel("Accepted simulation time")
    for axis in controller_axes:
        axis.grid(True, which="both", alpha=0.25)
    controller_figure.suptitle("E6.0 tightest-GBS controller response")
    controller_figure.tight_layout()
    return reference_figure, controller_figure


def save_e6_0_results(experiment, output_directory):
    """Save E6.0 tables, audit, and figures."""

    output_directory = Path(output_directory).resolve()
    output_directory.mkdir(parents=True, exist_ok=True)
    summary_path = output_directory / "e6_0_summary.csv"
    attempts_path = output_directory / "e6_0_gbs_attempt_history.csv"
    reference_path = output_directory / "e6_0_reference_timeline.csv"
    audit_path = output_directory / "e6_0_audit.txt"
    encounter_plot_path = output_directory / "e6_0_encounter_timeline.png"
    controller_plot_path = output_directory / "e6_0_controller_response.png"
    _write_dict_rows(summary_path, experiment.summary_rows)
    _write_dict_rows(attempts_path, experiment.attempt_rows)
    _write_dict_rows(reference_path, experiment.reference_rows)
    with audit_path.open("w", encoding="utf-8") as stream:
        stream.write(
            f"E6.0 result: {'PASS' if experiment.audit['passed'] else 'FAIL'}\n"
        )
        for key, value in experiment.audit.items():
            stream.write(f"{key}: {value}\n")
    figures = plot_e6_0_results(experiment)
    figures[0].savefig(encounter_plot_path, dpi=180)
    figures[1].savefig(controller_plot_path, dpi=180)
    for path in (
        summary_path,
        attempts_path,
        reference_path,
        audit_path,
        encounter_plot_path,
        controller_plot_path,
    ):
        print(f"Saved E6.0 output: {path}")
    return {
        "figures": figures,
        "encounter_plot": encounter_plot_path,
        "controller_plot": controller_plot_path,
        "audit": audit_path,
    }


def _pair_separation(state):
    """Return the physical separation in the registered two-body flyby."""

    return float(
        np.linalg.norm(state[1, POSITION] - state[0, POSITION])
    )


def _run_e6_ias15(initial_state, masses, sample_times):
    """Run REBOUND IAS15 with only the project's counted force callback."""

    import rebound

    simulation = rebound.Simulation()
    simulation.G = 1.0
    simulation.gravity = "none"
    simulation.integrator = "ias15"
    simulation.integrator.epsilon = E6_IAS15_EPSILON
    for body_state, mass in zip(initial_state, masses):
        simulation.add(
            m=float(mass),
            x=float(body_state[0]),
            y=float(body_state[1]),
            z=float(body_state[2]),
            vx=float(body_state[3]),
            vy=float(body_state[4]),
            vz=float(body_state[5]),
        )

    force_calls = 0

    def shared_force_callback(rebound_simulation):
        nonlocal force_calls
        particles = rebound_simulation.contents.particles
        positions = np.array(
            [[particle.x, particle.y, particle.z] for particle in particles],
            dtype=float,
        )
        values = accelerations(positions, masses)
        for particle, value in zip(particles, values):
            particle.ax += float(value[0])
            particle.ay += float(value[1])
            particle.az += float(value[2])
        force_calls += 1

    # Keep a Python reference to the callback for the complete integration.
    simulation.additional_forces = shared_force_callback
    states = [np.array(initial_state, copy=True)]
    started = time.perf_counter()
    for target_time in sample_times[1:]:
        simulation.integrate(float(target_time), exact_finish_time=1)
        particles = simulation.particles
        states.append(
            np.array(
                [
                    [
                        particle.x,
                        particle.y,
                        particle.z,
                        particle.vx,
                        particle.vy,
                        particle.vz,
                    ]
                    for particle in particles
                ],
                dtype=float,
            )
        )
    elapsed_seconds = time.perf_counter() - started
    return {
        "times": np.asarray(sample_times, dtype=float),
        "states": np.asarray(states, dtype=float),
        "force_evaluations": force_calls,
        "elapsed_seconds": elapsed_seconds,
    }


def _run_e6_hybrid(initial_state, masses):
    """Alternate fixed Verlet and fixed-outer-interval GBS by separation."""

    state = np.array(initial_state, dtype=float, copy=True)
    derivative = lambda current: state_derivative(current, masses)
    times = [0.0]
    states = [np.array(state, copy=True)]
    mode_rows = []
    force_evaluations = 0
    accepted_steps = 0
    rejected_steps = 0
    mode_switches = 0
    maximum_switch_energy_change = 0.0
    cached_acceleration = None
    previous_mode = None
    initial_values = diagnostics(state, masses)
    energy_scale = max(
        abs(initial_values[2]),
        abs(initial_values[0]) + abs(initial_values[1]),
        np.finfo(float).tiny,
    )
    current_time = 0.0
    started = time.perf_counter()

    while current_time < E6_0_DURATION - 1e-14:
        interval = min(
            E6_HYBRID_FAR_STEP,
            E6_0_DURATION - current_time,
        )
        start_separation = _pair_separation(state)
        energy_before = diagnostics(state, masses)[2]
        if start_separation > E6_SWITCH_RADIUS:
            mode = "Velocity Verlet"
            if cached_acceleration is None:
                cached_acceleration = accelerations(
                    state[:, POSITION],
                    masses,
                )
                force_evaluations += 1
            state, cached_acceleration, evaluations = velocity_verlet_step(
                state,
                masses,
                interval,
                cached_acceleration,
            )
            force_evaluations += evaluations
            interval_accepted = 1
            interval_rejected = 0
        else:
            mode = "GBS"
            adaptive = integrate_gbs(
                state,
                derivative,
                interval,
                initial_step=interval,
                atol=E6_GBS_TOLERANCE,
                rtol=E6_GBS_TOLERANCE,
                substep_sequence=GBS_SUBSTEP_SEQUENCE,
            )
            state = np.array(adaptive.final_state, copy=True)
            force_evaluations += adaptive.derivative_evaluations
            interval_accepted = adaptive.accepted_steps
            interval_rejected = adaptive.rejected_steps
            cached_acceleration = None

        accepted_steps += interval_accepted
        rejected_steps += interval_rejected
        current_time += interval
        if abs(current_time - E6_0_DURATION) <= 1e-12:
            current_time = E6_0_DURATION
        energy_after = diagnostics(state, masses)[2]
        switched = previous_mode is not None and mode != previous_mode
        switch_energy_change = (
            abs(energy_after - energy_before) / energy_scale
            if switched
            else 0.0
        )
        if switched:
            mode_switches += 1
            maximum_switch_energy_change = max(
                maximum_switch_energy_change,
                switch_energy_change,
            )
        mode_rows.append(
            {
                "interval": len(mode_rows) + 1,
                "start_time": times[-1],
                "end_time": current_time,
                "mode": mode,
                "mode_switched": switched,
                "start_separation": start_separation,
                "end_separation": _pair_separation(state),
                "interval_accepted_steps": interval_accepted,
                "interval_rejected_steps": interval_rejected,
                "force_evaluations_so_far": force_evaluations,
                "normalized_energy_change": abs(
                    energy_after - energy_before
                ) / energy_scale,
                "switch_energy_change": switch_energy_change,
            }
        )
        times.append(current_time)
        states.append(np.array(state, copy=True))
        previous_mode = mode

    return {
        "times": np.asarray(times, dtype=float),
        "states": np.asarray(states, dtype=float),
        "force_evaluations": force_evaluations,
        "accepted_steps": accepted_steps,
        "rejected_steps": rejected_steps,
        "mode_switches": mode_switches,
        "maximum_switch_energy_change": maximum_switch_energy_change,
        "mode_rows": mode_rows,
        "elapsed_seconds": time.perf_counter() - started,
    }


def _e6_summary_row(
    method,
    times,
    states,
    masses,
    initial_state,
    reference_state,
    *,
    force_evaluations,
    elapsed_seconds,
    accepted_steps=0,
    rejected_steps=0,
    mode_switches=0,
    maximum_switch_energy_change=0.0,
):
    """Build one common E6 accuracy, invariant, and work record."""

    endpoint_errors = _scaled_state_array_errors(
        states[-1],
        reference_state,
        initial_state,
    )
    invariant_rows = _gbs_invariant_history(
        method,
        "E6",
        times,
        states,
        masses,
    )
    summary = _gbs_invariant_summary(invariant_rows)
    row = {
        "method": method,
        "position_error": endpoint_errors[0],
        "velocity_error": endpoint_errors[1],
        "combined_error": endpoint_errors[2],
        "outgoing_angle_error": _angle_difference(
            _e6_0_relative_velocity_angle(states[-1]),
            _e6_0_relative_velocity_angle(reference_state),
        ),
        "force_evaluations": force_evaluations,
        "accepted_steps": accepted_steps,
        "rejected_steps": rejected_steps,
        "mode_switches": mode_switches,
        "maximum_switch_energy_change": maximum_switch_energy_change,
        "final_time": float(times[-1]),
        "finite_states": bool(np.all(np.isfinite(states))),
        "elapsed_seconds": elapsed_seconds,
        **summary,
    }
    row["physical_thresholds_passed"] = (
        row["combined_error"] <= E6_TRAJECTORY_TARGET
        and row["outgoing_angle_error"] <= E6_ANGLE_TARGET
        and row["max_relative_energy_error"] <= E6_ENERGY_TARGET
        and row["finite_states"]
        and abs(row["final_time"] - E6_0_DURATION) <= 1e-12
    )
    return row, invariant_rows


def run_e6_experiment():
    """Run the registered pure-GBS, IAS15, and hybrid comparison."""

    initial_state, masses = _e6_0_initial_state()
    reference_times, reference_states, reference_evaluations = (
        _e6_0_reference(
            initial_state,
            masses,
            rtol=2e-13,
            atol=2e-15,
        )
    )
    derivative = lambda current: state_derivative(current, masses)

    pure_gbs = integrate_gbs(
        initial_state,
        derivative,
        E6_0_DURATION,
        initial_step=10.0,
        atol=E6_GBS_TOLERANCE,
        rtol=E6_GBS_TOLERANCE,
        substep_sequence=GBS_SUBSTEP_SEQUENCE,
    )
    ias15 = _run_e6_ias15(initial_state, masses, reference_times)
    hybrid = _run_e6_hybrid(initial_state, masses)

    summary_rows = []
    invariant_rows = []
    gbs_row, rows = _e6_summary_row(
        "Pure GBS",
        pure_gbs.times,
        pure_gbs.states,
        masses,
        initial_state,
        reference_states[-1],
        force_evaluations=pure_gbs.derivative_evaluations,
        elapsed_seconds=pure_gbs.elapsed_seconds,
        accepted_steps=pure_gbs.accepted_steps,
        rejected_steps=pure_gbs.rejected_steps,
    )
    summary_rows.append(gbs_row)
    invariant_rows.extend(rows)
    ias15_row, rows = _e6_summary_row(
        "IAS15",
        ias15["times"],
        ias15["states"],
        masses,
        initial_state,
        reference_states[-1],
        force_evaluations=ias15["force_evaluations"],
        elapsed_seconds=ias15["elapsed_seconds"],
    )
    summary_rows.append(ias15_row)
    invariant_rows.extend(rows)
    hybrid_row, rows = _e6_summary_row(
        "Verlet/GBS hybrid",
        hybrid["times"],
        hybrid["states"],
        masses,
        initial_state,
        reference_states[-1],
        force_evaluations=hybrid["force_evaluations"],
        elapsed_seconds=hybrid["elapsed_seconds"],
        accepted_steps=hybrid["accepted_steps"],
        rejected_steps=hybrid["rejected_steps"],
        mode_switches=hybrid["mode_switches"],
        maximum_switch_energy_change=(
            hybrid["maximum_switch_energy_change"]
        ),
    )
    summary_rows.append(hybrid_row)
    invariant_rows.extend(rows)

    pure_passed = gbs_row["physical_thresholds_passed"]
    hybrid_passed = (
        hybrid_row["physical_thresholds_passed"]
        and hybrid_row["maximum_switch_energy_change"]
        <= E6_ENERGY_TARGET
    )
    if pure_passed:
        outcome = "pure adaptive sufficient"
    elif hybrid_passed:
        outcome = "hybrid required"
    else:
        outcome = "unresolved"
    audit = {
        "all_methods_use_shared_force_law": True,
        "all_states_finite": all(
            row["finite_states"] for row in summary_rows
        ),
        "all_final_times_exact": all(
            abs(row["final_time"] - E6_0_DURATION) <= 1e-12
            for row in summary_rows
        ),
        "pure_gbs_accepted_error_norms_at_most_one": all(
            attempt.error_norm <= 1.0
            for attempt in pure_gbs.attempts
            if attempt.accepted
        ),
        "ias15_endpoint_agreement_at_most_1e_9": (
            ias15_row["combined_error"] <= E6_REFERENCE_TARGET
        ),
        "ias15_angle_agreement_at_most_1e_9": (
            ias15_row["outgoing_angle_error"] <= E6_REFERENCE_TARGET
        ),
        "hybrid_has_mode_switch": hybrid_row["mode_switches"] > 0,
        "pure_gbs_meets_physical_thresholds": pure_passed,
        "hybrid_meets_physical_and_switch_thresholds": hybrid_passed,
        "outcome": outcome,
        "reference_evaluations": reference_evaluations,
        "where_it_runs": (
            "Headless in Error.py with --e6, or by importing "
            "run_e6_experiment in Jupyter; never in Tkinter."
        ),
    }
    audit["passed"] = (
        audit["all_methods_use_shared_force_law"]
        and audit["all_states_finite"]
        and audit["all_final_times_exact"]
        and audit["pure_gbs_accepted_error_norms_at_most_one"]
        and audit["ias15_endpoint_agreement_at_most_1e_9"]
        and audit["ias15_angle_agreement_at_most_1e_9"]
        and audit["hybrid_has_mode_switch"]
        and outcome != "unresolved"
    )
    return E6Experiment(
        summary_rows=summary_rows,
        invariant_rows=invariant_rows,
        hybrid_rows=hybrid["mode_rows"],
        runs={
            "Pure GBS": pure_gbs,
            "IAS15": ias15,
            "Verlet/GBS hybrid": hybrid,
        },
        audit=audit,
    )


def print_e6_summary(experiment):
    """Print the registered E6 evidence and branch decision."""

    print()
    print("E6 close-encounter adaptive/hybrid comparison")
    print("=" * 82)
    print(f"Overall result: {'PASS' if experiment.audit['passed'] else 'FAIL'}")
    print(f"Decision outcome: {experiment.audit['outcome']}")
    for row in experiment.summary_rows:
        print(
            f"{row['method']}: endpoint={row['combined_error']:.3e}, "
            f"angle={row['outgoing_angle_error']:.3e}, energy="
            f"{row['max_relative_energy_error']:.3e}, evals="
            f"{row['force_evaluations']}, switches={row['mode_switches']}, "
            f"pass={row['physical_thresholds_passed']}"
        )
    print(f"Audit: {experiment.audit}")


def plot_e6_results(experiment):
    """Plot invariant histories and endpoint error versus force work."""

    colors = {
        "Pure GBS": "tab:blue",
        "IAS15": "tab:green",
        "Verlet/GBS hybrid": "tab:orange",
    }
    invariant_figure, axes = plt.subplots(2, 1, figsize=(10, 7), sharex=True)
    for method, color in colors.items():
        rows = [
            row for row in experiment.invariant_rows
            if row["system"] == method
        ]
        axes[0].plot(
            [row["time"] for row in rows],
            [row["signed_relative_energy_error"] for row in rows],
            color=color,
            marker="." if len(rows) < 100 else None,
            label=method,
        )
        axes[1].plot(
            [row["time"] for row in rows],
            [row["minimum_pair_separation"] for row in rows],
            color=color,
            marker="." if len(rows) < 100 else None,
            label=method,
        )
    axes[0].axhline(0.0, color="black", linewidth=0.7)
    axes[0].set_ylabel("Signed relative energy error")
    axes[0].ticklabel_format(axis="y", style="sci", scilimits=(0, 0))
    axes[1].axhline(E6_SWITCH_RADIUS, color="black", linestyle="--")
    axes[1].set_ylabel("Pair separation")
    axes[1].set_xlabel("Simulation time")
    for axis in axes:
        axis.grid(True, alpha=0.25)
        axis.legend()
    invariant_figure.suptitle("E6 close-encounter invariant histories")
    invariant_figure.tight_layout()

    work_figure, axis = plt.subplots(figsize=(8, 5))
    for row in experiment.summary_rows:
        axis.scatter(
            row["force_evaluations"],
            max(row["combined_error"], np.finfo(float).tiny),
            color=colors[row["method"]],
            s=70,
            label=row["method"],
        )
    axis.axhline(E6_TRAJECTORY_TARGET, color="black", linestyle="--")
    axis.set_yscale("log")
    axis.set_xlabel("Shared-force evaluations")
    axis.set_ylabel("Scaled endpoint trajectory error")
    axis.grid(True, which="both", alpha=0.25)
    axis.legend()
    work_figure.suptitle("E6 post-encounter error versus work")
    work_figure.tight_layout()
    return invariant_figure, work_figure


def save_e6_results(experiment, output_directory):
    """Save E6 tables, decision audit, and proof figures."""

    output_directory = Path(output_directory).resolve()
    output_directory.mkdir(parents=True, exist_ok=True)
    summary_path = output_directory / "e6_summary.csv"
    invariants_path = output_directory / "e6_invariant_history.csv"
    hybrid_path = output_directory / "e6_hybrid_mode_log.csv"
    audit_path = output_directory / "e6_audit.txt"
    invariant_plot_path = output_directory / "e6_invariant_histories.png"
    work_plot_path = output_directory / "e6_error_vs_work.png"
    _write_dict_rows(summary_path, experiment.summary_rows)
    _write_dict_rows(invariants_path, experiment.invariant_rows)
    _write_dict_rows(hybrid_path, experiment.hybrid_rows)
    with audit_path.open("w", encoding="utf-8") as stream:
        stream.write(
            f"E6 result: {'PASS' if experiment.audit['passed'] else 'FAIL'}\n"
        )
        for key, value in experiment.audit.items():
            stream.write(f"{key}: {value}\n")
    figures = plot_e6_results(experiment)
    figures[0].savefig(invariant_plot_path, dpi=180)
    figures[1].savefig(work_plot_path, dpi=180)
    for path in (
        summary_path,
        invariants_path,
        hybrid_path,
        audit_path,
        invariant_plot_path,
        work_plot_path,
    ):
        print(f"Saved E6 output: {path}")
    return {
        "figures": figures,
        "invariant_plot": invariant_plot_path,
        "work_plot": work_plot_path,
        "audit": audit_path,
    }


def plot_energy_comparison(results, *, seed, steps, dt):
    """Create the two energy panels with three colored overlapping lines."""

    figure, axes = plt.subplots(
        2,
        1,
        figsize=(10, 7),
        sharex=True,
    )

    for method, result in results.items():
        data = result.samples
        color = METHOD_COLORS[method]

        axes[0].plot(
            data["time"],
            100.0 * data["relative_energy_error"],
            color=color,
            linewidth=1.5,
            label=method,
        )
        axes[1].plot(
            data["time"],
            data["total"],
            color=color,
            linewidth=1.5,
            label=method,
        )

    axes[0].set_ylabel("Signed normalized energy error (%)")
    axes[0].axhline(0.0, color="gray", linewidth=0.7)
    axes[1].set_ylabel("Total energy")
    axes[1].set_xlabel("Simulated time")

    for axis in axes:
        axis.legend()
        axis.grid(alpha=0.25)

    figure.suptitle(
        f"Euler vs Velocity Verlet vs RK4: "
        f"{steps:,} steps, dt={dt:g}, seed={seed}"
    )
    figure.tight_layout()
    return figure


def plot_e1_1_energy_curves(experiment, *, absolute=False):
    """Plot all methods at each E1.1 dt on common physical-time axes."""

    timesteps = sorted(
        {dt for _method, dt in experiment.runs},
        reverse=True,
    )
    column_count = 2
    row_count = (len(timesteps) + column_count - 1) // column_count
    figure, axes = plt.subplots(
        row_count,
        column_count,
        figsize=(12, 4.5 * row_count),
        sharex=True,
        squeeze=False,
    )

    for axis, dt in zip(axes.flat, timesteps):
        for method, color in METHOD_COLORS.items():
            result = experiment.runs[(method, dt)]
            error = result.samples["relative_energy_error"]
            plotted_error = (
                np.maximum(np.abs(error), np.finfo(float).tiny)
                if absolute
                else 100.0 * error
            )
            axis.plot(
                result.samples["time"],
                plotted_error,
                color=color,
                linewidth=1.2,
                label=method,
            )

        axis.set_title(f"dt = {dt:g}")
        axis.set_xlabel("Simulated time")
        axis.grid(alpha=0.25)
        if absolute:
            axis.set_yscale("log")
            axis.set_ylabel("Absolute normalized energy error")
        else:
            axis.axhline(0.0, color="gray", linewidth=0.7)
            axis.set_ylabel("Signed normalized energy error (%)")
        axis.legend()

    for axis in list(axes.flat)[len(timesteps):]:
        axis.set_visible(False)

    curve_kind = "absolute energy error" if absolute else "signed energy error"
    figure.suptitle(
        f"E1.1 {curve_kind}: seed={experiment.seed}, "
        f"fixed T={experiment.duration:g}"
    )
    figure.tight_layout()
    return figure


def plot_e1_1_cost_vs_error(experiment):
    """Plot energy and trajectory accuracy against force-evaluation cost."""

    figure, axes = plt.subplots(1, 2, figsize=(12, 5))

    for method, color in METHOD_COLORS.items():
        rows = sorted(
            (
                row
                for row in experiment.summary_rows
                if row["method"] == method
            ),
            key=lambda row: row["acceleration_evaluations"],
        )
        evaluations = [row["acceleration_evaluations"] for row in rows]
        max_energy_error = [
            row["max_abs_relative_energy_error"] for row in rows
        ]
        position_error = [row["scaled_position_error"] for row in rows]

        axes[0].loglog(
            evaluations,
            max_energy_error,
            marker="o",
            color=color,
            label=method,
        )
        axes[1].loglog(
            evaluations,
            position_error,
            marker="o",
            color=color,
            label=method,
        )

    axes[0].set_title("Energy accuracy versus work")
    axes[0].set_xlabel("Acceleration evaluations")
    axes[0].set_ylabel("Maximum absolute normalized energy error")
    axes[1].set_title("Trajectory accuracy versus work")
    axes[1].set_xlabel("Acceleration evaluations")
    axes[1].set_ylabel("Scaled final position error")

    for axis in axes:
        axis.grid(True, which="both", alpha=0.25)
        axis.legend()

    figure.suptitle(
        f"E1.1 fixed-duration cost comparison: seed={experiment.seed}, "
        f"T={experiment.duration:g}"
    )
    figure.tight_layout()
    return figure


def print_e1_1_summary(experiment):
    """Print the registered E1.1 decision checks and compact metric table."""

    print()
    print("E1.1 fixed-duration comparison audit")
    print("=" * 88)
    print(f"Overall result: {'PASS' if experiment.audit['passed'] else 'FAIL'}")
    print(f"Seed: {experiment.seed}")
    print(f"Initial state SHA-256: {experiment.initial_state_hash}")
    print(f"Fixed final time: {experiment.duration:g}")
    print(f"Reference RK4 dt: {experiment.reference_dt:g}")
    print(f"Where it runs: {experiment.audit['where_it_runs']}")
    for key, value in experiment.audit.items():
        if key not in ("passed", "sampling_checks", "where_it_runs"):
            print(f"{key}: {value}")
    for method, passed in experiment.audit["sampling_checks"].items():
        print(f"sampling_independence[{method}]: {passed}")

    print()
    print(
        f"{'Method':22s} {'dt':>8s} {'steps':>9s} "
        f"{'max |dE|':>12s} {'pos. error':>12s} "
        f"{'order':>8s} {'evals':>10s}"
    )
    for row in sorted(
        experiment.summary_rows,
        key=lambda item: (item["method"], -item["dt"]),
    ):
        order = row["observed_position_order"]
        order_text = "-" if np.isnan(order) else f"{order:.4f}"
        print(
            f"{row['method']:22s} {row['dt']:8.4g} "
            f"{row['steps']:9d} "
            f"{row['max_abs_relative_energy_error']:12.3e} "
            f"{row['scaled_position_error']:12.3e} "
            f"{order_text:>8s} "
            f"{row['acceleration_evaluations']:10d}"
        )


def save_e1_1_results(experiment, output_directory):
    """Save the complete E1.1 proof table, histories, audit, and figures."""

    output_directory = Path(output_directory).resolve()
    output_directory.mkdir(parents=True, exist_ok=True)
    seed = experiment.seed

    summary_path = output_directory / f"e1_1_summary_seed{seed}.csv"
    with summary_path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(
            stream,
            fieldnames=list(experiment.summary_rows[0]),
        )
        writer.writeheader()
        writer.writerows(experiment.summary_rows)

    history_path = output_directory / f"e1_1_energy_history_seed{seed}.csv"
    history_fields = (
        "seed",
        "initial_state_hash",
        "method",
        "dt",
        "steps",
        *SAMPLE_FIELDS,
    )
    with history_path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=history_fields)
        writer.writeheader()
        for (method, dt), result in experiment.runs.items():
            steps = int(result.samples["step"][-1])
            for index in range(len(result.samples["step"])):
                row = {
                    "seed": seed,
                    "initial_state_hash": experiment.initial_state_hash,
                    "method": method,
                    "dt": dt,
                    "steps": steps,
                }
                row.update(
                    {
                        field: result.samples[field][index]
                        for field in SAMPLE_FIELDS
                    }
                )
                writer.writerow(row)

    audit_path = output_directory / f"e1_1_audit_seed{seed}.txt"
    with audit_path.open("w", encoding="utf-8") as stream:
        stream.write(
            f"E1.1 result: "
            f"{'PASS' if experiment.audit['passed'] else 'FAIL'}\n"
        )
        stream.write(f"seed: {seed}\n")
        stream.write(
            f"initial_state_hash: {experiment.initial_state_hash}\n"
        )
        stream.write(f"fixed_duration: {experiment.duration}\n")
        stream.write(f"reference_dt: {experiment.reference_dt}\n")
        for key, value in experiment.audit.items():
            stream.write(f"{key}: {value}\n")

    signed_figure = plot_e1_1_energy_curves(experiment, absolute=False)
    absolute_figure = plot_e1_1_energy_curves(experiment, absolute=True)
    cost_figure = plot_e1_1_cost_vs_error(experiment)
    signed_path = output_directory / f"e1_1_signed_energy_seed{seed}.png"
    absolute_path = output_directory / f"e1_1_absolute_energy_seed{seed}.png"
    cost_path = output_directory / f"e1_1_cost_vs_error_seed{seed}.png"
    signed_figure.savefig(signed_path, dpi=180)
    absolute_figure.savefig(absolute_path, dpi=180)
    cost_figure.savefig(cost_path, dpi=180)

    print(f"Saved E1.1 summary:  {summary_path}")
    print(f"Saved E1.1 history:  {history_path}")
    print(f"Saved E1.1 audit:    {audit_path}")
    print(f"Saved signed plot:   {signed_path}")
    print(f"Saved absolute plot: {absolute_path}")
    print(f"Saved cost plot:     {cost_path}")

    return {
        "summary": summary_path,
        "history": history_path,
        "audit": audit_path,
        "signed_plot": signed_path,
        "absolute_plot": absolute_path,
        "cost_plot": cost_path,
        "figures": (signed_figure, absolute_figure, cost_figure),
    }


def print_summary(results):
    """Print energy error and computational work for every colored line."""

    print()
    print("Three-method energy comparison")
    print("=" * 76)
    for method, result in results.items():
        error = result.samples["relative_energy_error"]
        print(
            f"{method}: final={100.0 * error[-1]:+.6g}% | "
            f"max sampled={100.0 * np.max(np.abs(error)):.6g}% | "
            f"acceleration evaluations={result.acceleration_evaluations:,} | "
            f"runtime={result.elapsed_seconds:.3f}s"
        )


def save_results(results, output_directory, *, seed, steps, dt, figure):
    """Write CSV and PNG files only when --save-results is supplied."""

    output_directory = Path(output_directory).resolve()
    output_directory.mkdir(parents=True, exist_ok=True)

    for method, result in results.items():
        slug = method.lower().replace("-", "_").replace(" ", "_")
        csv_path = output_directory / (
            f"{slug}_seed{seed}_dt{dt:g}_steps{steps}.csv"
        )
        with csv_path.open("w", newline="", encoding="utf-8") as stream:
            writer = csv.writer(stream)
            writer.writerow(SAMPLE_FIELDS)
            for row_index in range(len(result.samples["step"])):
                writer.writerow(
                    result.samples[field][row_index]
                    for field in SAMPLE_FIELDS
                )
        print(f"Saved table: {csv_path}")

    plot_path = output_directory / "energy_comparison_three_methods.png"
    figure.savefig(plot_path, dpi=180)
    print(f"Saved plot:  {plot_path}")


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Compare energy behavior for semi-implicit Euler, "
            "Velocity Verlet, and RK4."
        )
    )
    parser.add_argument("--seed", type=int, default=DEFAULT_SEED)
    parser.add_argument(
        "--e1-1",
        action="store_true",
        help=(
            "run and save the registered headless E1.1 fixed-duration "
            "timestep experiment"
        ),
    )
    parser.add_argument(
        "--e1-2",
        action="store_true",
        help=(
            "run and save the registered headless E1.2 Velocity Verlet "
            "validation experiment"
        ),
    )
    parser.add_argument(
        "--e2",
        action="store_true",
        help="run and save standalone Richardson extrapolation validation",
    )
    parser.add_argument(
        "--e3",
        action="store_true",
        help="run and save modified-midpoint sequence validation",
    )
    parser.add_argument(
        "--e4-0",
        action="store_true",
        help="run and save the adaptive GBS controller shake-down",
    )
    parser.add_argument(
        "--e4",
        action="store_true",
        help="run and save the 100-period GBS/RK4 decision experiment",
    )
    parser.add_argument(
        "--e4-refined",
        action="store_true",
        help="run the registered E4.1 resolution-only extension",
    )
    parser.add_argument(
        "--e5",
        action="store_true",
        help="run the registered 10,000-period E5 comparison",
    )
    parser.add_argument(
        "--e6-0",
        action="store_true",
        help="run the registered close-encounter/reference gate",
    )
    parser.add_argument(
        "--e6",
        action="store_true",
        help="run the registered close-encounter method comparison",
    )
    parser.add_argument("--steps", type=int, default=DEFAULT_STEPS)
    parser.add_argument("--dt", type=float, default=DEFAULT_DT)
    parser.add_argument(
        "--duration",
        type=float,
        default=E1_1_DURATION,
        help="fixed physical duration used by --e1-1",
    )
    parser.add_argument(
        "--timesteps",
        type=float,
        nargs="+",
        default=E1_1_TIMESTEPS,
        help="dt values used by --e1-1",
    )
    parser.add_argument(
        "--sample-interval",
        type=float,
        default=E1_1_SAMPLE_INTERVAL,
        help="common physical diagnostic interval used by --e1-1",
    )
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
        help="save CSV and PNG files (off by default)",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        help="output directory; specifying it also enables saving",
    )
    parser.add_argument(
        "--no-show",
        action="store_true",
        help="run and print the comparison without opening the plot",
    )
    arguments = parser.parse_args()

    if arguments.e6:
        experiment = run_e6_experiment()
        print_e6_summary(experiment)
        output_directory = (
            arguments.output_dir
            if arguments.output_dir is not None
            else Path(__file__).resolve().parent
            / "nbody_results"
            / "e6"
        )
        outputs = save_e6_results(experiment, output_directory)
        if arguments.no_show:
            for figure in outputs["figures"]:
                plt.close(figure)
        else:
            plt.show()
        if not experiment.audit["passed"]:
            raise SystemExit("E6 decision audit failed")
        return

    if arguments.e6_0:
        experiment = run_e6_0_experiment()
        print_e6_0_summary(experiment)
        output_directory = (
            arguments.output_dir
            if arguments.output_dir is not None
            else Path(__file__).resolve().parent
            / "nbody_results"
            / "e6_0"
        )
        outputs = save_e6_0_results(experiment, output_directory)
        if arguments.no_show:
            for figure in outputs["figures"]:
                plt.close(figure)
        else:
            plt.show()
        if not experiment.audit["passed"]:
            raise SystemExit("E6.0 decision audit failed")
        return

    if arguments.e5:
        experiment = run_e5_experiment()
        print_e5_summary(experiment)
        output_directory = (
            arguments.output_dir
            if arguments.output_dir is not None
            else Path(__file__).resolve().parent
            / "nbody_results"
            / "e5"
        )
        outputs = save_e5_results(experiment, output_directory)
        if arguments.no_show:
            for figure in outputs["figures"]:
                plt.close(figure)
        else:
            plt.show()
        if not experiment.audit["passed"]:
            raise SystemExit("E5 decision audit failed")
        return

    if arguments.e4_refined:
        experiment = run_e4_experiment(
            gbs_tolerances=E4_1_TOLERANCES,
            rk4_steps_per_period=E4_1_RK4_STEPS_PER_PERIOD,
            command_name="--e4-refined",
        )
        print_e4_summary(experiment)
        output_directory = (
            arguments.output_dir
            if arguments.output_dir is not None
            else Path(__file__).resolve().parent
            / "nbody_results"
            / "e4_1_refined"
        )
        outputs = save_e4_results(experiment, output_directory)
        if arguments.no_show:
            for figure in outputs["figures"]:
                plt.close(figure)
        else:
            plt.show()
        if not experiment.audit["passed"]:
            raise SystemExit("E4.1 decision audit failed")
        return

    if arguments.e4:
        experiment = run_e4_experiment()
        print_e4_summary(experiment)
        output_directory = (
            arguments.output_dir
            if arguments.output_dir is not None
            else Path(__file__).resolve().parent
            / "nbody_results"
            / "e4"
        )
        outputs = save_e4_results(experiment, output_directory)
        if arguments.no_show:
            for figure in outputs["figures"]:
                plt.close(figure)
        else:
            plt.show()
        if not experiment.audit["passed"]:
            raise SystemExit("E4 decision audit failed")
        return

    if arguments.e4_0:
        experiment = run_e4_0_experiment()
        print_e4_0_summary(experiment)
        output_directory = (
            arguments.output_dir
            if arguments.output_dir is not None
            else Path(__file__).resolve().parent
            / "nbody_results"
            / "e4_0"
        )
        outputs = save_e4_0_results(experiment, output_directory)
        if arguments.no_show:
            for figure in outputs["figures"]:
                plt.close(figure)
        else:
            plt.show()
        if not experiment.audit["passed"]:
            raise SystemExit("E4.0 decision audit failed")
        return

    if arguments.e3:
        experiment = run_e3_experiment()
        print_e3_summary(experiment)
        output_directory = (
            arguments.output_dir
            if arguments.output_dir is not None
            else Path(__file__).resolve().parent
            / "nbody_results"
            / "e3"
        )
        outputs = save_e3_results(experiment, output_directory)
        if arguments.no_show:
            plt.close(outputs["figure"])
        else:
            plt.show()
        if not experiment.audit["passed"]:
            raise SystemExit("E3 decision audit failed")
        return

    if arguments.e2:
        experiment = run_e2_experiment()
        print_e2_summary(experiment)
        output_directory = (
            arguments.output_dir
            if arguments.output_dir is not None
            else Path(__file__).resolve().parent
            / "nbody_results"
            / "e2_1_refined"
        )
        outputs = save_e2_results(experiment, output_directory)
        if arguments.no_show:
            plt.close(outputs["figure"])
        else:
            plt.show()
        if not experiment.audit["passed"]:
            raise SystemExit("E2 decision audit failed")
        return

    if arguments.e1_2:
        experiment = run_e1_2_experiment(show_progress=True)
        print_e1_2_summary(experiment)
        output_directory = (
            arguments.output_dir
            if arguments.output_dir is not None
            else Path(__file__).resolve().parent
            / "nbody_results"
            / "e1_2"
        )
        outputs = save_e1_2_results(experiment, output_directory)

        if arguments.no_show:
            for figure in outputs["figures"]:
                plt.close(figure)
        else:
            plt.show()

        if not experiment.audit["passed"]:
            raise SystemExit("E1.2 decision audit failed")
        return

    if arguments.e1_1:
        experiment = run_e1_1_experiment(
            seed=arguments.seed,
            duration=arguments.duration,
            timesteps=arguments.timesteps,
            sample_interval=arguments.sample_interval,
            show_progress=True,
        )
        print_e1_1_summary(experiment)
        output_directory = (
            arguments.output_dir
            if arguments.output_dir is not None
            else Path(__file__).resolve().parent
            / "nbody_results"
            / f"e1_1_seed{arguments.seed}"
        )
        outputs = save_e1_1_results(experiment, output_directory)

        if arguments.no_show:
            for figure in outputs["figures"]:
                plt.close(figure)
        else:
            plt.show()

        if not experiment.audit["passed"]:
            raise SystemExit("E1.1 decision audit failed")
        return

    results = run_energy_comparison(
        seed=arguments.seed,
        steps=arguments.steps,
        dt=arguments.dt,
        sample_every=arguments.sample_every,
        progress_every=arguments.progress_every,
        show_progress=True,
    )
    print_summary(results)

    figure = plot_energy_comparison(
        results,
        seed=arguments.seed,
        steps=arguments.steps,
        dt=arguments.dt,
    )

    save_requested = (
        arguments.save_results or arguments.output_dir is not None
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

    if arguments.no_show:
        plt.close(figure)
    else:
        plt.show()


if __name__ == "__main__":
    main()
