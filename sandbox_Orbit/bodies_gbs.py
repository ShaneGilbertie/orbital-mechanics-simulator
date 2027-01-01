"""Headless adaptive Gragg--Bulirsch--Stoer integration.

This module owns the modified-midpoint sequence, polynomial extrapolation,
component-scaled error test, transactional macro-step attempt, and adaptive
run loop.  It intentionally contains no Tkinter code.
"""

import time
from dataclasses import dataclass

import numpy as np


DEFAULT_SUBSTEP_SEQUENCE = (2, 4, 6, 8, 10, 12, 14, 16)


@dataclass
class GBSAttempt:
    """Outcome of one transactional adaptive macro-step attempt."""

    accepted: bool
    state: np.ndarray
    error_norm: float
    order: int
    step_size: float
    next_step_size: float
    evaluations: int
    levels_completed: int


@dataclass
class GBSRunResult:
    """Accepted trajectory and controller history from one adaptive run."""

    final_state: np.ndarray
    times: np.ndarray
    states: np.ndarray
    attempts: list
    accepted_steps: int
    rejected_steps: int
    derivative_evaluations: int
    elapsed_seconds: float


def modified_midpoint_step(initial_state, macro_step, substeps, derivative):
    """Advance one macro-step with endpoint-smoothed modified midpoint."""

    if substeps < 2 or substeps % 2:
        raise ValueError("modified midpoint requires an even substep count >= 2")
    h = macro_step / substeps
    z_previous = np.array(initial_state, dtype=float, copy=True)
    z_current = z_previous + h * derivative(z_previous)
    evaluations = 1

    for _ in range(1, substeps):
        z_next = z_previous + 2.0 * h * derivative(z_current)
        evaluations += 1
        z_previous, z_current = z_current, z_next

    endpoint_derivative = derivative(z_current)
    evaluations += 1
    smoothed = 0.5 * (
        z_current + z_previous + h * endpoint_derivative
    )
    return smoothed, z_current, evaluations


def polynomial_extrapolation_row(table, x_values, base_result):
    """Append one polynomial extrapolation row evaluated at x = 0."""

    row_index = len(table)
    row = [np.array(base_result, dtype=float, copy=True)]
    for column in range(1, row_index + 1):
        denominator = (
            x_values[row_index - column] / x_values[row_index] - 1.0
        )
        row.append(
            row[column - 1]
            + (row[column - 1] - table[row_index - 1][column - 1])
            / denominator
        )
    table.append(row)
    return row


def scaled_error_norm(candidate, comparison, start_state, atol, rtol):
    """Return an RMS component-scaled difference between two estimates."""

    candidate = np.asarray(candidate, dtype=float)
    comparison = np.asarray(comparison, dtype=float)
    start_state = np.asarray(start_state, dtype=float)
    scale = np.asarray(atol, dtype=float) + np.asarray(rtol, dtype=float) * np.maximum(
        np.abs(start_state),
        np.abs(candidate),
    )
    if np.any(scale <= 0) or not np.all(np.isfinite(scale)):
        raise ValueError("atol + rtol * state scale must be finite and positive")
    return float(np.sqrt(np.mean(((candidate - comparison) / scale) ** 2)))


def _step_factor(error_norm, order, safety, minimum, maximum):
    """Return a bounded next-step factor from one local error estimate."""

    if error_norm == 0.0:
        return maximum
    factor = safety * error_norm ** (-1.0 / (order + 1.0))
    return float(np.clip(factor, minimum, maximum))


def gbs_attempt(
    state,
    derivative,
    step_size,
    *,
    atol,
    rtol,
    substep_sequence=DEFAULT_SUBSTEP_SEQUENCE,
    safety=0.9,
):
    """Attempt one macro-step without mutating the accepted input state."""

    if step_size <= 0:
        raise ValueError("step_size must be positive")
    accepted_state = np.array(state, dtype=float, copy=True)
    table = []
    x_values = []
    evaluations = 0
    accepted_options = []
    best_failure = None

    for level, substeps in enumerate(substep_sequence):
        base_result, _unsmoothed, used = modified_midpoint_step(
            accepted_state,
            step_size,
            substeps,
            derivative,
        )
        evaluations += used
        x_values.append((step_size / substeps) ** 2)
        row = polynomial_extrapolation_row(table, x_values, base_result)

        if not all(np.all(np.isfinite(value)) for value in row):
            continue
        if level == 0:
            continue

        order = 2 * (level + 1)
        error_norm = scaled_error_norm(
            row[level],
            row[level - 1],
            accepted_state,
            atol,
            rtol,
        )
        rejection_factor = _step_factor(
            error_norm,
            order,
            safety,
            0.1,
            0.5,
        )
        failure = (error_norm, order, rejection_factor, level + 1)
        if best_failure is None or error_norm < best_failure[0]:
            best_failure = failure

        if error_norm <= 1.0:
            growth_factor = _step_factor(
                error_norm,
                order,
                safety,
                0.2,
                5.0,
            )
            projected_work = evaluations / growth_factor
            accepted_options.append(
                {
                    "state": np.array(row[level], copy=True),
                    "error_norm": error_norm,
                    "order": order,
                    "factor": growth_factor,
                    "projected_work": projected_work,
                    "levels": level + 1,
                }
            )

            if len(accepted_options) >= 2:
                best_work = min(
                    option["projected_work"] for option in accepted_options
                )
                if projected_work > 1.2 * best_work:
                    break

    if accepted_options:
        selected = min(
            accepted_options,
            key=lambda option: option["projected_work"],
        )
        return GBSAttempt(
            accepted=True,
            state=selected["state"],
            error_norm=selected["error_norm"],
            order=selected["order"],
            step_size=step_size,
            next_step_size=step_size * selected["factor"],
            evaluations=evaluations,
            levels_completed=selected["levels"],
        )

    if best_failure is None:
        error_norm, order, factor, levels = np.inf, 2, 0.1, len(table)
    else:
        error_norm, order, factor, levels = best_failure
    return GBSAttempt(
        accepted=False,
        state=accepted_state,
        error_norm=error_norm,
        order=order,
        step_size=step_size,
        next_step_size=step_size * factor,
        evaluations=evaluations,
        levels_completed=levels,
    )


def integrate_gbs(
    initial_state,
    derivative,
    final_time,
    *,
    initial_step,
    atol,
    rtol,
    substep_sequence=DEFAULT_SUBSTEP_SEQUENCE,
    minimum_step=None,
    maximum_attempts=1_000_000,
):
    """Integrate adaptively while committing only accepted macro-steps."""

    if final_time <= 0 or initial_step <= 0:
        raise ValueError("final_time and initial_step must be positive")
    state = np.array(initial_state, dtype=float, copy=True)
    if not np.all(np.isfinite(state)):
        raise ValueError("initial_state must be finite")
    if minimum_step is None:
        minimum_step = max(np.finfo(float).eps * final_time, 1e-15)

    time_value = 0.0
    step_size = min(initial_step, final_time)
    times = [0.0]
    states = [state.copy()]
    attempts = []
    accepted_steps = 0
    rejected_steps = 0
    derivative_evaluations = 0
    started = time.perf_counter()

    for _ in range(maximum_attempts):
        if time_value >= final_time:
            break
        attempted_step = min(step_size, final_time - time_value)
        if attempted_step < minimum_step:
            raise FloatingPointError("GBS step size fell below minimum_step")

        attempt = gbs_attempt(
            state,
            derivative,
            attempted_step,
            atol=atol,
            rtol=rtol,
            substep_sequence=substep_sequence,
        )
        attempts.append(attempt)
        derivative_evaluations += attempt.evaluations

        if attempt.accepted:
            state = np.array(attempt.state, copy=True)
            time_value = min(final_time, time_value + attempted_step)
            accepted_steps += 1
            times.append(time_value)
            states.append(state.copy())
        else:
            rejected_steps += 1

        step_size = attempt.next_step_size
    else:
        raise RuntimeError("GBS exceeded maximum_attempts")

    return GBSRunResult(
        final_state=state,
        times=np.asarray(times, dtype=float),
        states=np.asarray(states, dtype=float),
        attempts=attempts,
        accepted_steps=accepted_steps,
        rejected_steps=rejected_steps,
        derivative_evaluations=derivative_evaluations,
        elapsed_seconds=time.perf_counter() - started,
    )
