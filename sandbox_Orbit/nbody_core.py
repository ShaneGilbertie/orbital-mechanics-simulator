"""Canonical state, diagnostics, and headless execution for N-body methods.

Every numerical method uses one state matrix with shape (N, 6). Each row is
[x, y, z, vx, vy, vz]. Tkinter code may mirror these values into display
objects, but this matrix is the authoritative physical state.
"""

import time
from dataclasses import dataclass

import numpy as np


G = 1.0
SOFTENING = 1.0

STATE_WIDTH = 6
POSITION = slice(0, 3)
VELOCITY = slice(3, 6)

DEFAULT_STEPS = 1_000_000
DEFAULT_DT = 0.01
DEFAULT_SEED = 22
DEFAULT_SAMPLE_EVERY = 1_000
DEFAULT_PROGRESS_EVERY = 10_000


@dataclass
class RunResult:
    """Notebook-friendly output from one headless integration run."""

    method: str
    samples: dict[str, np.ndarray]
    final_state: np.ndarray
    acceleration_evaluations: int
    elapsed_seconds: float

    @property
    def final_positions(self):
        """Return the position columns of the canonical final state."""

        return self.final_state[:, POSITION]

    @property
    def final_velocities(self):
        """Return the velocity columns of the canonical final state."""

        return self.final_state[:, VELOCITY]


SAMPLE_FIELDS = (
    "step",
    "time",
    "kinetic",
    "potential",
    "total",
    "delta_energy",
    "relative_energy_error",
    "momentum_error_norm",
    "angular_momentum_error_norm",
    "minimum_pair_separation",
    "maximum_acceleration",
)


def validate_state(state, masses):
    """Validate and return canonical floating-point state and mass arrays."""

    state = np.asarray(state, dtype=float)
    masses = np.asarray(masses, dtype=float)

    if state.ndim != 2 or state.shape[1:] != (STATE_WIDTH,):
        raise ValueError("state must have shape (N, 6)")
    if masses.shape != (len(state),):
        raise ValueError("masses must contain one value per state row")
    if len(state) < 2:
        raise ValueError("at least two bodies are required")
    return state, masses


def copy_initial_state(initial_state):
    """Copy one canonical (state, masses) initial-state tuple."""

    if not isinstance(initial_state, (tuple, list)) or len(initial_state) != 2:
        raise ValueError("initial_state must be a (state, masses) pair")

    state = np.array(initial_state[0], dtype=float, copy=True)
    masses = np.array(initial_state[1], dtype=float, copy=True)
    state, masses = validate_state(state, masses)
    if not np.all(np.isfinite(state)) or not np.all(np.isfinite(masses)):
        raise ValueError("state and masses must contain only finite values")
    if np.any(masses <= 0):
        raise ValueError("all masses must be positive")
    return state, masses


def accelerations(positions, masses):
    """Calculate every softened gravitational acceleration at once."""

    displacement = (
        positions[np.newaxis, :, :]
        - positions[:, np.newaxis, :]
    )
    distance_squared = np.einsum(
        "ijk,ijk->ij",
        displacement,
        displacement,
    ) + SOFTENING**2

    inverse_distance_cubed = distance_squared**-1.5
    np.fill_diagonal(inverse_distance_cubed, 0.0)

    return G * np.einsum(
        "ij,ijk,j->ik",
        inverse_distance_cubed,
        displacement,
        masses,
    )


def state_derivative(state, masses):
    """Return the complete N-body derivative for a canonical state matrix."""

    derivative = np.zeros_like(state)
    derivative[:, POSITION] = state[:, VELOCITY]
    derivative[:, VELOCITY] = accelerations(state[:, POSITION], masses)
    return derivative


def diagnostics(state, masses, pair_i=None, pair_j=None):
    """Return energy, momenta, and closest physical pair separation."""

    state, masses = validate_state(state, masses)
    positions = state[:, POSITION]
    velocities = state[:, VELOCITY]

    if pair_i is None or pair_j is None:
        pair_i, pair_j = np.triu_indices(len(masses), 1)

    kinetic = 0.5 * np.sum(
        masses[:, np.newaxis] * velocities**2
    )

    pair_displacement = positions[pair_j] - positions[pair_i]
    physical_distance = np.linalg.norm(pair_displacement, axis=1)
    softened_distance = np.sqrt(
        physical_distance**2 + SOFTENING**2
    )
    potential = -G * np.sum(
        masses[pair_i] * masses[pair_j] / softened_distance
    )

    momentum = np.sum(
        masses[:, np.newaxis] * velocities,
        axis=0,
    )
    angular_momentum = np.sum(
        masses[:, np.newaxis]
        * np.cross(positions, velocities),
        axis=0,
    )

    return (
        float(kinetic),
        float(potential),
        float(kinetic + potential),
        momentum,
        angular_momentum,
        float(np.min(physical_distance)),
    )


def run_headless(
    method,
    advance,
    *,
    initial_state,
    steps=DEFAULT_STEPS,
    dt=DEFAULT_DT,
    sample_every=DEFAULT_SAMPLE_EVERY,
    progress_every=DEFAULT_PROGRESS_EVERY,
    show_progress=False,
    uses_cached_acceleration=False,
):
    """Run one integrator on the canonical state and record diagnostics.

    advance receives state, masses, dt, and acceleration. It returns the
    updated state, its reusable acceleration (or None), and the number of
    force evaluations used by the integration step.
    """

    if steps <= 0:
        raise ValueError("steps must be positive")
    if dt <= 0:
        raise ValueError("dt must be positive")
    if sample_every <= 0:
        raise ValueError("sample_every must be positive")
    if progress_every <= 0:
        raise ValueError("progress_every must be positive")

    state, masses = copy_initial_state(initial_state)
    pair_i, pair_j = np.triu_indices(len(masses), 1)

    initial_values = diagnostics(state, masses, pair_i, pair_j)
    initial_kinetic, initial_potential, initial_total = initial_values[:3]
    initial_momentum = initial_values[3]
    initial_angular_momentum = initial_values[4]
    energy_scale = max(
        abs(initial_total),
        abs(initial_kinetic) + abs(initial_potential),
        np.finfo(float).tiny,
    )

    current_acceleration = None
    acceleration_evaluations = 0
    if uses_cached_acceleration:
        current_acceleration = accelerations(state[:, POSITION], masses)
        acceleration_evaluations = 1

    sample_lists = {field: [] for field in SAMPLE_FIELDS}
    started = time.perf_counter()

    def record(step):
        values = diagnostics(state, masses, pair_i, pair_j)
        kinetic, potential, total = values[:3]
        momentum, angular_momentum, minimum_separation = values[3:]

        if not np.isfinite(total):
            raise FloatingPointError(
                f"Non-finite {method} energy at step {step}; reduce dt"
            )

        sampled_acceleration = (
            current_acceleration
            if current_acceleration is not None
            else accelerations(state[:, POSITION], masses)
        )
        delta_energy = total - initial_total
        row = {
            "step": step,
            "time": step * dt,
            "kinetic": kinetic,
            "potential": potential,
            "total": total,
            "delta_energy": delta_energy,
            "relative_energy_error": delta_energy / energy_scale,
            "momentum_error_norm": float(
                np.linalg.norm(momentum - initial_momentum)
            ),
            "angular_momentum_error_norm": float(
                np.linalg.norm(
                    angular_momentum - initial_angular_momentum
                )
            ),
            "minimum_pair_separation": minimum_separation,
            "maximum_acceleration": float(
                np.max(np.linalg.norm(sampled_acceleration, axis=1))
            ),
        }
        for field, value in row.items():
            sample_lists[field].append(value)

    record(0)

    for step in range(1, steps + 1):
        state, current_acceleration, evaluations_used = advance(
            state,
            masses,
            dt,
            current_acceleration,
        )
        acceleration_evaluations += evaluations_used

        if step % sample_every == 0 or step == steps:
            record(step)

        if show_progress and (
            step % progress_every == 0 or step == steps
        ):
            elapsed = time.perf_counter() - started
            estimated_remaining = elapsed * (steps - step) / step
            print(
                f"{method}: {step:,}/{steps:,} steps | "
                f"{elapsed:.1f}s elapsed | about "
                f"{estimated_remaining:.1f}s remaining",
                flush=True,
            )

    return RunResult(
        method=method,
        samples={
            field: np.asarray(values, dtype=float)
            for field, values in sample_lists.items()
        },
        final_state=state,
        acceleration_evaluations=acceleration_evaluations,
        elapsed_seconds=time.perf_counter() - started,
    )
