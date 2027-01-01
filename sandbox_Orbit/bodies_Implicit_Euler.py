import math
import random
import tkinter as tk
from dataclasses import dataclass
from tkinter import ttk

import numpy as np
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.figure import Figure

from nbody_core import (
    DEFAULT_DT,
    DEFAULT_PROGRESS_EVERY,
    DEFAULT_SAMPLE_EVERY,
    DEFAULT_SEED,
    DEFAULT_STEPS,
    G as CORE_G,
    POSITION,
    SOFTENING as CORE_SOFTENING,
    STATE_WIDTH,
    VELOCITY,
    accelerations as array_accelerations,
    diagnostics as state_diagnostics,
    run_headless,
    state_derivative as canonical_state_derivative,
)


# Number of orbiting bodies.
# The sun is added separately.
n = 20
SUN_MASS = 500.0


@dataclass
class Body:
    x: float
    y: float
    z: float
    mass: float
    radius: float
    vx: float
    vy: float
    vz: float
    color: str
    canvas_id: int | None = None


def random_color():
    """Return a random bright color."""

    return "#{:02x}{:02x}{:02x}".format(
        random.randint(80, 255),
        random.randint(80, 255),
        random.randint(80, 255),
    )


def create_bodies(number):
    """Create randomly positioned bodies."""

    bodies = []

    for _ in range(number):
        bodies.append(
            Body(
                x=random.uniform(-100, 100),
                y=random.uniform(-100, 100),
                z=random.uniform(-100, 100),
                mass=random.uniform(1, 10),
                radius=random.uniform(2, 5),
                vx=random.uniform(-0.4, 0.4),
                vy=random.uniform(-0.4, 0.4),
                vz=random.uniform(-0.4, 0.4),
                color=random_color(),
            )
        )

    return bodies


def create_system(
    number,
    *,
    sun_mass=SUN_MASS,
    gravitational_constant=1.0,
):
    """Create the complete Sun-and-planets system used by every solver.

    Keeping this setup in one function prevents Euler and Velocity Verlet
    from silently using different masses, random-draw orders, or initial
    orbital-velocity adjustments.
    """

    sun = Body(
        x=0,
        y=0,
        z=0,
        mass=sun_mass,
        radius=10,
        vx=0,
        vy=0,
        vz=0,
        color="#ffd166",
    )

    planets = create_bodies(number)

    # Add the same approximate tangential orbit used by the original GUI.
    for body in planets:
        distance = math.hypot(body.x, body.y) or 1.0
        speed = math.sqrt(
            gravitational_constant * sun.mass / distance
        ) * 0.08

        body.vx += -body.y / distance * speed
        body.vy += body.x / distance * speed

    return [sun, *planets]


def make_state_vector(bodies):
    """Pack display bodies into the canonical N-by-6 physical state."""

    return np.array(
        [
            [
                body.x,
                body.y,
                body.z,
                body.vx,
                body.vy,
                body.vz,
            ]
            for body in bodies
        ],
        dtype=float,
    )


def initial_conditions(seed=DEFAULT_SEED, number=n):
    """Return the shared seeded system as ``(state, masses)``."""

    previous_random_state = random.getstate()
    random.seed(seed)
    try:
        bodies = create_system(
            number,
            sun_mass=SUN_MASS,
            gravitational_constant=CORE_G,
        )
    finally:
        random.setstate(previous_random_state)

    state = make_state_vector(bodies)
    masses = np.array([body.mass for body in bodies], dtype=float)
    return state, masses


def semi_implicit_euler_update(state, dt, acceleration):
    """Apply the velocity-first Euler formula to a canonical state."""

    state[:, VELOCITY] += dt * acceleration
    state[:, POSITION] += dt * state[:, VELOCITY]
    return state


def semi_implicit_euler_step(
    state,
    masses,
    dt,
    current_acceleration,
):
    """Advance canonical state and prepare acceleration for the next step."""

    semi_implicit_euler_update(state, dt, current_acceleration)
    current_acceleration = array_accelerations(state[:, POSITION], masses)
    return state, current_acceleration, 1


def run_euler(
    *,
    initial_state=None,
    seed=DEFAULT_SEED,
    number=n,
    steps=DEFAULT_STEPS,
    dt=DEFAULT_DT,
    sample_every=DEFAULT_SAMPLE_EVERY,
    progress_every=DEFAULT_PROGRESS_EVERY,
    show_progress=False,
):
    """Run semi-implicit Euler headlessly using the original system setup."""

    if initial_state is None:
        initial_state = initial_conditions(seed, number)

    return run_headless(
        "Semi-implicit Euler",
        semi_implicit_euler_step,
        initial_state=initial_state,
        steps=steps,
        dt=dt,
        sample_every=sample_every,
        progress_every=progress_every,
        show_progress=show_progress,
        uses_cached_acceleration=True,
    )


class NBodyApp:
    G = CORE_G
    SOFTENING = CORE_SOFTENING
    SCALE = 4.0

    PLOT_REFRESH_STEPS = 10

    def __init__(self, root):
        self.root = root
        self.root.title("Euler N-Body Simulation")
        self.root.geometry("1450x760")

        self.running = True
        self.time = 0.0
        self.step_count = 0
        self.energy_at_step_1 = None

        self.dt = tk.DoubleVar(value=0.01)
        self.steps_per_frame = tk.IntVar(value=2)
        self.show_vectors = tk.BooleanVar(value=False)

        self.bodies = []
        self.state = np.empty((0, STATE_WIDTH), dtype=float)
        self.masses = np.empty(0, dtype=float)

        # Energy history used by the graphs.
        self.energy_times = []
        self.kinetic_history = []
        self.potential_history = []
        self.total_history = []

        self.latest_kinetic = 0.0
        self.latest_potential = 0.0
        self.latest_total = 0.0
        self.last_plot_step = 0

        self.build_ui()
        self.reset()

        self.root.after(16, self.update)

    def state_matrix(self, state=None):
        """Return and validate the canonical N-by-6 state matrix."""

        if state is None:
            state = self.state
        state = np.asarray(state, dtype=float)
        if state.shape != (len(self.bodies), STATE_WIDTH):
            raise ValueError(
                f"State has shape {state.shape}; expected "
                f"({len(self.bodies)}, {STATE_WIDTH})."
            )
        return state

    def sync_bodies_from_state(self):
        """Copy authoritative state values into the display-only objects."""

        for body, row in zip(self.bodies, self.state_matrix()):
            body.x, body.y, body.z = row[POSITION]
            body.vx, body.vy, body.vz = row[VELOCITY]

    def state_derivative(self, state):
        """Evaluate the common N-body right-hand side for one state."""

        return canonical_state_derivative(state, self.masses)

    def build_ui(self):
        """Create the controls, canvas, and energy graphs."""

        controls = ttk.Frame(self.root, padding=8)
        controls.pack(fill=tk.X)

        self.pause_button = ttk.Button(
            controls,
            text="Pause",
            command=self.toggle_pause,
        )
        self.pause_button.pack(side=tk.LEFT)

        ttk.Button(
            controls,
            text="Reset",
            command=self.reset,
        ).pack(side=tk.LEFT, padx=6)

        ttk.Label(
            controls,
            text="Time step:",
        ).pack(side=tk.LEFT, padx=(12, 4))

        ttk.Scale(
            controls,
            from_=0.001,
            to=0.05,
            variable=self.dt,
            orient=tk.HORIZONTAL,
            length=140,
        ).pack(side=tk.LEFT)

        self.dt_label = ttk.Label(
            controls,
            width=7,
        )
        self.dt_label.pack(side=tk.LEFT, padx=5)

        ttk.Label(
            controls,
            text="Steps/frame:",
        ).pack(side=tk.LEFT, padx=(10, 4))

        ttk.Spinbox(
            controls,
            from_=1,
            to=20,
            width=4,
            textvariable=self.steps_per_frame,
        ).pack(side=tk.LEFT)

        ttk.Checkbutton(
            controls,
            text="Velocity vectors",
            variable=self.show_vectors,
        ).pack(side=tk.RIGHT)

        self.status = ttk.Label(
            self.root,
            padding=(8, 0, 8, 8),
        )
        self.status.pack(side=tk.BOTTOM, fill=tk.X)

        content = ttk.Frame(self.root)
        content.pack(fill=tk.BOTH, expand=True)

        simulation_frame = ttk.Frame(content)
        simulation_frame.pack(
            side=tk.LEFT,
            fill=tk.BOTH,
            expand=True,
            padx=(8, 4),
            pady=(0, 8),
        )

        graph_frame = ttk.Frame(content)
        graph_frame.pack(
            side=tk.RIGHT,
            fill=tk.BOTH,
            padx=(4, 8),
            pady=(0, 8),
        )

        self.canvas = tk.Canvas(
            simulation_frame,
            width=800,
            background="#07111f",
            highlightthickness=0,
        )
        self.canvas.pack(
            fill=tk.BOTH,
            expand=True,
        )

        self.build_energy_graphs(graph_frame)

    def build_energy_graphs(self, parent):
        """Create separate kinetic, potential, and total energy graphs."""

        self.figure = Figure(
            figsize=(5.5, 7),
            dpi=100,
            constrained_layout=True,
        )

        (
            self.kinetic_axis,
            self.potential_axis,
            self.total_axis,
        ) = self.figure.subplots(
            3,
            1,
            sharex=True,
        )

        self.kinetic_line, = self.kinetic_axis.plot(
            [],
            [],
            color="tab:blue",
            linewidth=1.5,
        )

        self.potential_line, = self.potential_axis.plot(
            [],
            [],
            color="tab:red",
            linewidth=1.5,
        )

        self.total_line, = self.total_axis.plot(
            [],
            [],
            color="tab:green",
            linewidth=1.5,
        )

        self.kinetic_axis.set_title("Kinetic Energy")
        self.potential_axis.set_title("Potential Energy")
        self.total_axis.set_title("Total Energy")

        self.kinetic_axis.set_ylabel("Kinetic")
        self.potential_axis.set_ylabel("Potential")
        self.total_axis.set_ylabel("Total")
        self.total_axis.set_xlabel("Simulation Time")

        for axis in (
            self.kinetic_axis,
            self.potential_axis,
            self.total_axis,
        ):
            axis.grid(True, alpha=0.3)

        self.graph_canvas = FigureCanvasTkAgg(
            self.figure,
            master=parent,
        )

        self.graph_canvas.get_tk_widget().pack(
            fill=tk.BOTH,
            expand=True,
        )

    def reset(self):
        """Create a new sun and n orbiting bodies."""

        self.canvas.delete("all")

        self.time = 0.0
        self.step_count = 0
        self.energy_at_step_1 = None
        self.last_plot_step = 0

        self.energy_times.clear()
        self.kinetic_history.clear()
        self.potential_history.clear()
        self.total_history.clear()

        self.bodies = create_system(
            n,
            sun_mass=SUN_MASS,
            gravitational_constant=self.G,
        )
        self.state = make_state_vector(self.bodies)
        self.masses = np.array(
            [body.mass for body in self.bodies],
            dtype=float,
        )

        # Record the energy at time zero.
        self.record_energy()

        self.draw()
        self.update_energy_plots()

    def accelerations(self):
        """Calculate acceleration from the authoritative state matrix."""

        return array_accelerations(self.state[:, POSITION], self.masses)

    def calculate_energy(self, state=None):
        """Calculate energy from a canonical state matrix."""

        if state is None:
            state = self.state
        return state_diagnostics(state, self.masses)[:3]

    def record_energy(self):
        """Calculate and store energy for the graphs."""

        (
            kinetic,
            potential,
            total,
        ) = self.calculate_energy()

        self.latest_kinetic = kinetic
        self.latest_potential = potential
        self.latest_total = total

        self.energy_times.append(self.time)
        self.kinetic_history.append(kinetic)
        self.potential_history.append(potential)
        self.total_history.append(total)

    def print_energy_report(self):
        """Print energy and energy change from step 1."""

        kinetic, potential, total = (
            self.calculate_energy()
        )

        if self.step_count == 1:
            self.energy_at_step_1 = total

        change_from_step_1 = 0.0

        if self.energy_at_step_1 is not None:
            change_from_step_1 = (
                total
                - self.energy_at_step_1
            )

        percentage_change = 0.0

        if self.energy_at_step_1 not in (
            None,
            0,
        ):
            percentage_change = (
                change_from_step_1
                / abs(self.energy_at_step_1)
                * 100
            )

        print()
        print(
            f"Energy report at step "
            f"{self.step_count}"
        )
        print("-" * 35)
        print(
            f"Kinetic energy:           "
            f"{kinetic:.6f}"
        )
        print(
            f"Gravitational potential:  "
            f"{potential:.6f}"
        )
        print(
            f"Total energy:             "
            f"{total:.6f}"
        )
        print(
            f"Change from step 1:       "
            f"{change_from_step_1:.6f}"
        )
        print(
            f"Percentage change:        "
            f"{percentage_change:.6f}%"
        )

    def step(self):
        """Advance using semi-implicit Euler integration."""

        dt = self.dt.get()
        acceleration = self.accelerations()
        semi_implicit_euler_update(self.state, dt, acceleration)

        self.time += dt
        self.step_count += 1
        self.sync_bodies_from_state()

        # Save this step's energy for the graphs.
        self.record_energy()

        if self.step_count == 1:
            self.print_energy_report()

        elif self.step_count == 100:
            self.print_energy_report()

        elif self.step_count == 1000:
            self.print_energy_report()

    def project(self, body):
        """Convert 3D coordinates into 2D screen coordinates."""

        center_x = (
            self.canvas.winfo_width()
            / 2
        )

        center_y = (
            self.canvas.winfo_height()
            / 2
        )

        depth = max(
            0.35,
            min(
                2.0,
                1 + body.z / 500,
            ),
        )

        x = (
            center_x
            + body.x
            * self.SCALE
            * depth
        )

        y = (
            center_y
            - body.y
            * self.SCALE
            * depth
        )

        radius = max(
            2,
            body.radius * depth,
        )

        return x, y, radius

    def draw(self):
        """Draw the bodies on the canvas."""

        self.canvas.delete(
            "velocity_vector"
        )

        for body in sorted(
            self.bodies,
            key=lambda item: item.z,
        ):
            x, y, radius = self.project(body)

            if body.canvas_id is None:
                body.canvas_id = (
                    self.canvas.create_oval(
                        0,
                        0,
                        0,
                        0,
                        fill=body.color,
                        outline="",
                    )
                )

            self.canvas.coords(
                body.canvas_id,
                x - radius,
                y - radius,
                x + radius,
                y + radius,
            )

            if (
                self.show_vectors.get()
                and body.mass < 500
            ):
                self.canvas.create_line(
                    x,
                    y,
                    x + body.vx * 12,
                    y - body.vy * 12,
                    fill="white",
                    tags="velocity_vector",
                )

        self.dt_label.configure(
            text=f"{self.dt.get():.3f}"
        )

        state = (
            "Running"
            if self.running
            else "Paused"
        )

        self.status.configure(
            text=(
                f"{state} | "
                f"Step: {self.step_count} | "
                f"Time: {self.time:.2f} | "
                f"Bodies: {len(self.bodies)} | "
                f"Kinetic: "
                f"{self.latest_kinetic:.4f} | "
                f"Potential: "
                f"{self.latest_potential:.4f} | "
                f"Total: "
                f"{self.latest_total:.4f}"
            )
        )

    def update_energy_plots(self):
        """Update the three energy curves."""

        self.kinetic_line.set_data(
            self.energy_times,
            self.kinetic_history,
        )

        self.potential_line.set_data(
            self.energy_times,
            self.potential_history,
        )

        self.total_line.set_data(
            self.energy_times,
            self.total_history,
        )

        for axis in (
            self.kinetic_axis,
            self.potential_axis,
            self.total_axis,
        ):
            axis.relim()
            axis.autoscale_view()

        self.graph_canvas.draw_idle()

    def toggle_pause(self):
        """Pause or resume the simulation."""

        self.running = not self.running

        self.pause_button.configure(
            text=(
                "Pause"
                if self.running
                else "Resume"
            )
        )

    def update(self):
        """Update the physics and display."""

        if self.running:
            try:
                steps = max(
                    1,
                    min(
                        20,
                        int(
                            self.steps_per_frame.get()
                        ),
                    ),
                )

            except (
                ValueError,
                tk.TclError,
            ):
                steps = 2
                self.steps_per_frame.set(
                    steps
                )

            for _ in range(steps):
                self.step()

            self.draw()

            if (
                self.step_count
                - self.last_plot_step
                >= self.PLOT_REFRESH_STEPS
            ):
                self.update_energy_plots()
                self.last_plot_step = (
                    self.step_count
                )

        self.root.after(
            16,
            self.update,
        )


def main():
    root = tk.Tk()
    NBodyApp(root)
    root.mainloop()


if __name__ == "__main__":
    main()
