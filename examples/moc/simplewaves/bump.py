"""Gaussian bump as a planar simple wave.

This pure-Python counterpart of ``Caract-02-smooth wall.ipynb`` uses the
analytic :class:`aerokit.moc.PlanarSimpleWave` model.  It is valid only before
the C+ rays focus; the script estimates that limit from the two rays emitted
at the point of maximum wall curvature.

The mass flows printed by the script are per unit span.  With the default
``State2DMach`` reference state (rho=1, p=1), they are nondimensional.
"""

from pathlib import Path
import sys

import matplotlib.pyplot as plt
import numpy as np

repository_root = Path(__file__).resolve().parents[4]
if str(repository_root) not in sys.path:
    sys.path.insert(0, str(repository_root))

from aerokit.aero import degree as deg
from aerokit.aero.model2D import State2DMach
from aerokit.moc import PlanarSimpleWave, Wall
from aerokit.moc.plot import SimpleWaveFlow, plot_simple_wave


MACH0 = 2.0
AMPLITUDE = 0.1
WIDTH = 0.5
X_MIN = -1.0
X_MAX = 0.5
WALL_SAMPLES = 20_001
STREAMLINE_HEIGHTS = (0.1, 0.2, 0.3)


def bump_wall(amplitude=AMPLITUDE, width=WIDTH):
    """Return the Gaussian lower wall and its exact tangent angle."""
    def ordinate(x):
        x = np.asarray(x, dtype=float)
        return amplitude * np.exp(-(x / width) ** 2)

    def tangent_angle(x):
        x = np.asarray(x, dtype=float)
        slope = ordinate(x) * (-2.0 * x / width**2)
        return deg.atan(slope)

    return Wall(ordinate, tangent_angle, name="Gaussian bump")


def wall_curvature(x, amplitude=AMPLITUDE, width=WIDTH):
    """Return the signed curvature of the Gaussian wall."""
    x = np.asarray(x, dtype=float)
    ordinate = amplitude * np.exp(-(x / width) ** 2)
    slope = ordinate * (-2.0 * x / width**2)
    second_derivative = ordinate * (4.0 * x**2 / width**4 - 2.0 / width**2)
    return second_derivative / (1.0 + slope**2) ** 1.5


def build_wave():
    """Build the analytic simple wave sampled densely along the wall."""
    return PlanarSimpleWave(
        bump_wall(),
        np.linspace(X_MIN, X_MAX, WALL_SAMPLES),
        State2DMach(Mach=MACH0),
    )


def adjacent_ray_intersection(wave, index):
    """Return the intersection of C+ rays emitted at ``index`` and ``index+1``."""
    x0, y0, slope0 = (
        wave.wall_x[index], wave.wall_y[index], wave.cplus_slope[index]
    )
    x1, y1, slope1 = (
        wave.wall_x[index + 1], wave.wall_y[index + 1], wave.cplus_slope[index + 1]
    )
    x_intersection = (y1 - y0 + slope0 * x0 - slope1 * x1) / (slope0 - slope1)
    y_intersection = y0 + slope0 * (x_intersection - x0)
    return x_intersection, y_intersection


def curvature_focus(wave):
    """Estimate a C+ envelope point from the maximum wall curvature.

    The two adjacent rays emitted at the point of maximum positive curvature
    are the local construction used in the notebook to anticipate a C+
    envelope.  Its ordinate is the requested interaction height estimate.
    """
    curvature = wall_curvature(wave.wall_x)
    index = np.argmax(curvature)
    return (
        *adjacent_ray_intersection(wave, index),
        wave.wall_x[index],
        curvature[index],
    )


def differential_cplus_focus(wave):
    """Predict the C+ envelope at the maximum-curvature wall point.

    In the wall-tangent frame, a C+ ray has direction
    ``alpha = theta + mu``.  Differentiating
    ``r(s, lambda) = r_wall(s) + lambda * e_alpha(s)`` with respect to wall
    arc length ``s`` gives the envelope distance

    ``lambda = sin(mu) / d(alpha)/ds``.

    This keeps the essential ``d(theta + mu)`` term.  The simpler construction
    based only on ``dmu/ds`` is not the focal distance of this curved simple
    wave, whose invariant is ``theta + omega``.
    """
    curvature = wall_curvature(wave.wall_x)
    index = np.argmax(curvature)
    theta = np.deg2rad(wave.wall_angle)
    mu = np.deg2rad(wave.wall_mu)
    alpha = theta + mu
    mach = wave.wall_mach[index]
    theta_gradient = curvature[index]  # dtheta/ds, in rad per unit length
    alpha_gradient = (
        mach**2 * (wave.gamma + 1.0) / (2.0 * (mach**2 - 1.0))
        * theta_gradient
    )
    ray_distance = np.sin(mu[index]) / alpha_gradient
    if ray_distance <= 0.0:
        raise ValueError("the local C+ envelope is not downstream")
    x_focus = wave.wall_x[index] + ray_distance * np.cos(alpha[index])
    y_focus = wave.wall_y[index] + ray_distance * np.sin(alpha[index])
    return {
        "x": x_focus,
        "y": y_focus,
        "wall_x": wave.wall_x[index],
        "curvature": curvature[index],
        "ray_distance": ray_distance,
        "longitudinal_distance": ray_distance * np.cos(mu[index]),
        "normal_distance": ray_distance * np.sin(mu[index]),
        "theta_gradient": theta_gradient,
        "alpha_gradient": alpha_gradient,
    }


def first_cplus_focus(wave):
    """Return the earliest downstream intersection of adjacent sampled rays."""
    intersections = np.array(
        [
            adjacent_ray_intersection(wave, index)
            for index in range(len(wave.wall_x) - 1)
        ]
    )
    downstream = intersections[:, 0] > wave.wall_x[1:]
    return intersections[downstream][np.argmin(intersections[downstream, 0])]


def streamline_to_plane(wave, inlet_height, x_plane, npoint=4001):
    """Trace an inlet streamline and return its ordinate at ``x_plane``."""
    flow = SimpleWaveFlow(wave, strict=True, branch="lower")
    x_path = np.linspace(X_MIN, x_plane, npoint)
    y_path = np.empty_like(x_path)
    y_path[0] = inlet_height
    # Integrating dy/dx=tan(theta) avoids stepping beyond the requested
    # vertical plane, which is important when that plane sits near focusing.
    for index, (x0, x1) in enumerate(zip(x_path[:-1], x_path[1:])):
        dx = x1 - x0
        angle0 = flow.directions(x0, y_path[index])["streamline"]
        y_mid = y_path[index] + 0.5 * dx * deg.tan(angle0)
        angle_mid = flow.directions(x0 + 0.5 * dx, y_mid)["streamline"]
        y_path[index + 1] = y_path[index] + dx * deg.tan(angle_mid)
    return y_path[-1], (x_path, y_path)


def vertical_slice(wave, x_plane, y_streamline, npoint=801):
    """Return mass flow and geometric mean Mach below one streamline."""
    y_wall = float(wave.wall.ordinate(x_plane))
    y = np.linspace(y_wall, y_streamline, npoint)
    profile = wave.vertical_profile(x_plane, y, strict=True, branch="lower")
    state = wave.inlet.isentropic_deviation(
        profile["angle"] - wave.inlet.angle, direction=1
    ).to_components()
    integrate = np.trapezoid if hasattr(np, "trapezoid") else np.trapz
    massflow = integrate(state.rho * state.u, y)
    mean_mach = integrate(profile["mach"], y) / (y_streamline - y_wall)
    return {"massflow": massflow, "mean_mach": mean_mach}


def tube_diagnostics(wave, inlet_height, x_stations):
    """Compute mass-flow conservation and mean Mach on vertical sections."""
    _, path = streamline_to_plane(wave, inlet_height, X_MAX)
    streamline_y = np.interp(x_stations, path[0], path[1])
    massflow = np.empty_like(x_stations)
    mean_mach = np.empty_like(x_stations)
    for index, (x_station, y_streamline) in enumerate(
        zip(x_stations, streamline_y)
    ):
        section = vertical_slice(wave, x_station, y_streamline)
        massflow[index] = section["massflow"]
        mean_mach[index] = section["mean_mach"]
    relative_massflow_error = massflow / massflow[0] - 1.0
    return {
        "inlet_height": inlet_height,
        "path": path,
        "streamline_y": streamline_y,
        "massflow": massflow,
        "mean_mach": mean_mach,
        "relative_massflow_error": relative_massflow_error,
    }


def wall_extrema(wave):
    """Return the extrema used to annotate the wall-angle and Mach curves."""
    maximum_angle = np.argmax(wave.wall_angle)
    minimum_mach = np.argmin(wave.wall_mach)
    maximum_mach = np.argmax(wave.wall_mach)
    return {
        "maximum_angle": maximum_angle,
        "minimum_mach": minimum_mach,
        "maximum_mach": maximum_mach,
    }


def main():
    wave = build_wave()
    extrema = wall_extrema(wave)
    focus_prediction = differential_cplus_focus(wave)
    x_curvature_focus, y_curvature_focus, x_curvature, curvature = curvature_focus(wave)
    x_focus, y_focus = first_cplus_focus(wave)
    x_plane = X_MAX

    max_angle = extrema["maximum_angle"]
    min_mach = extrema["minimum_mach"]
    max_mach = extrema["maximum_mach"]
    print(
        f"Maximum wall angle: {wave.wall_angle[max_angle]:.8f} deg "
        f"at x={wave.wall_x[max_angle]:.6f}"
    )
    print(
        f"Minimum wall Mach number: {wave.wall_mach[min_mach]:.8f} "
        f"at x={wave.wall_x[min_mach]:.6f}"
    )
    print(
        f"Maximum wall Mach number: {wave.wall_mach[max_mach]:.8f} "
        f"at x={wave.wall_x[max_mach]:.6f}"
    )
    print(
        "Maximum wall curvature: "
        f"{curvature:.8f} at x={x_curvature:.6f}"
    )
    print(
        "Predicted C+ focus from d(theta+mu)/ds: "
        f"x={focus_prediction['x']:.6f}, y={focus_prediction['y']:.6f} "
        f"(l={focus_prediction['longitudinal_distance']:.6f}, "
        f"h={focus_prediction['normal_distance']:.6f}, "
        f"dtheta/ds={focus_prediction['theta_gradient']:.6f})"
    )
    print(
        "Adjacent-ray estimate at the maximum-curvature point: "
        f"x={x_curvature_focus:.6f}, y={y_curvature_focus:.6f}"
    )
    print(
        f"Earliest adjacent C+ intersection: x={x_focus:.6f}, y={y_focus:.6f}"
    )
    x_stations = np.linspace(X_MIN, X_MAX, 151)
    tubes = [
        tube_diagnostics(wave, height, x_stations)
        for height in STREAMLINE_HEIGHTS
    ]
    print(f"Mass-flow plane: x={x_plane:.6f}")
    for tube in tubes:
        massflow = tube["massflow"][-1]
        mean_mach = tube["mean_mach"][-1]
        y_streamline = tube["streamline_y"][-1]
        maximum_error = np.max(np.abs(tube["relative_massflow_error"]))
        print(
            f"Mass flow for inlet streamline height {tube['inlet_height']:.3f}: "
            f"{massflow:.8f} (streamline y={y_streamline:.8f}, "
            f"section-mean Mach={mean_mach:.8f}, "
            f"max relative conservation error={maximum_error:.3e})"
        )

    x_rays = focus_prediction["x"]
    x_display = X_MAX
    x_wall = np.linspace(X_MIN, x_display, 1001)
    plot_wave = PlanarSimpleWave(
        wave.wall, np.linspace(X_MIN, x_rays, 101), wave.inlet
    )

    figure, axis = plt.subplots(figsize=(10, 5))
    plot_simple_wave(axis, plot_wave, x_rays, linewidth=0.6, alpha=0.7)
    axis.plot(x_wall, wave.wall.ordinate(x_wall), "k", linewidth=2, label="wall")
    for tube in tubes:
        axis.plot(
            *tube["path"], linewidth=1.5,
            label=rf"streamline $y_{{in}}={tube['inlet_height']:g}$",
        )
    axis.plot(
        focus_prediction["x"], focus_prediction["y"], "o", color="tab:red",
        label=r"predicted $C^+$ focus",
    )
    axis.plot(
        x_focus, y_focus, "x", color="0.2",
        label=r"earliest adjacent-ray intersection",
    )
    axis.set(
        title="Gaussian bump: planar simple wave",
        xlabel="x", ylabel="y", xlim=(X_MIN, x_display), ylim=(-0.02, 0.75),
    )
    axis.set_aspect("equal", adjustable="box")
    axis.grid(alpha=0.25)
    axis.legend(loc="upper left")
    figure.tight_layout()

    distributions, axes = plt.subplots(3, 1, sharex=True, figsize=(9, 8))
    axes[0].plot(wave.wall_x, wave.wall_angle, color="tab:blue")
    axes[0].plot(
        wave.wall_x[max_angle], wave.wall_angle[max_angle], "o", color="tab:blue",
        label=rf"max $\theta_w$ at $x={wave.wall_x[max_angle]:.3f}$",
    )
    axes[0].set(ylabel=r"wall angle $\theta_w$ (deg)")
    axes[0].grid(alpha=0.3)
    axes[0].legend(loc="best")
    axes[1].plot(wave.wall_x, wave.wall_mach, color="k", label=r"wall $M_w$")
    axes[1].plot(
        wave.wall_x[min_mach], wave.wall_mach[min_mach], "o", color="tab:purple",
        label=rf"min $M_w$ at $x={wave.wall_x[min_mach]:.3f}$",
    )
    axes[1].plot(
        wave.wall_x[max_mach], wave.wall_mach[max_mach], "o", color="tab:red",
        label=rf"max $M_w$ at $x={wave.wall_x[max_mach]:.3f}$",
    )
    for tube in tubes:
        axes[1].plot(
            x_stations, tube["mean_mach"],
            label=rf"section mean, $y_{{in}}={tube['inlet_height']:g}$",
        )
    axes[1].axhline(MACH0, color="0.3", linestyle="--", linewidth=1)
    axes[1].set(ylabel=r"Mach number")
    axes[1].grid(alpha=0.3)
    axes[1].legend(loc="best")
    for tube in tubes:
        axes[2].plot(
            x_stations, 100.0 * tube["relative_massflow_error"],
            label=rf"$y_{{in}}={tube['inlet_height']:g}$",
        )
    axes[2].axhline(0.0, color="0.3", linewidth=1)
    axes[2].set(xlabel="x", ylabel=r"mass-flow error (\%)")
    axes[2].grid(alpha=0.3)
    axes[2].legend(loc="best")
    distributions.suptitle("Wall, section-average Mach, and mass-flow checks")
    distributions.tight_layout()

    output = Path(__file__).with_name("bump-simple-wave.png")
    figure.savefig(output, dpi=160)
    distributions.savefig(
        Path(__file__).with_name("bump-wall-distributions.png"), dpi=160
    )
    plt.show()


if __name__ == "__main__":
    main()
