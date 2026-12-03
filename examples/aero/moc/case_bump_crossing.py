"""Locate and stop at the first C+ crossing over a returned Gaussian bump.

The straight upper wall is shown only to give the geometry of a channel.  The
smooth-wall simple-wave construction is deliberately stopped at the first
same-family C+ intersection: past that point it is multivalued and a shock
model, not continuous MOC marching, is required.
"""

from pathlib import Path
import sys

import matplotlib.pyplot as plt
import numpy as np

repository_root = Path(__file__).resolve().parents[3]
if str(repository_root) not in sys.path:
    sys.path.insert(0, str(repository_root))

from aerokit.aero import degree as deg
from aerokit.aero.model2D import State2DMach
from aerokit.moc import PlanarSimpleWave, SimpleWaveIntersectionError, Wall


MACH = 2.0
AMPLITUDE = 0.10
WIDTH = 0.50
TOP_Y = 0.8
X_MIN = -1.0
X_MAX = 1.0


def gaussian_bump():
    def ordinate(x):
        x = np.asarray(x)
        return AMPLITUDE * np.exp(-(x / WIDTH) ** 2)

    def tangent_angle(x):
        x = np.asarray(x)
        slope = ordinate(x) * (-2.0 * x / WIDTH**2)
        return deg.atan(slope)

    return Wall(ordinate, tangent_angle, name="returned Gaussian bump")


def crossing_point(wave):
    """Return the adjacent rays that give the earliest downstream crossing."""
    slopes = wave.cplus_slope
    x = wave.wall_x
    y = wave.wall_y
    intersection_x = (y[1:] - y[:-1] + slopes[:-1] * x[:-1]
                      - slopes[1:] * x[1:]) / (slopes[:-1] - slopes[1:])
    valid = intersection_x > x[1:]
    index = np.flatnonzero(valid)[np.argmin(intersection_x[valid])]
    x_cross = intersection_x[index]
    y_cross = y[index] + slopes[index] * (x_cross - x[index])
    return index, x_cross, y_cross


def main():
    wall = gaussian_bump()
    wave = PlanarSimpleWave(
        wall, np.linspace(X_MIN, X_MAX, 6001), State2DMach(Mach=MACH)
    )
    index, x_cross, y_cross = crossing_point(wave)
    # This is the explicit stopping check used by a consumer of the wave.
    try:
        wave.vertical_profile(x_cross + 1.0e-3, [y_cross], strict=True)
    except SimpleWaveIntersectionError:
        print(f"Stopped at first C+ crossing: x={x_cross:.6f}, y={y_cross:.6f}")
    else:
        raise RuntimeError("the selected bump no longer produces a C+ crossing")

    figure, ax = plt.subplots(figsize=(8, 4.5))
    ray_end = x_cross + 0.05
    for ray in range(0, index + 2, 40):
        ax.plot((wave.wall_x[ray], ray_end),
                (wave.wall_y[ray], wave.wall_y[ray]
                 + wave.cplus_slope[ray] * (ray_end - wave.wall_x[ray])),
                color="tab:red", linewidth=0.6)
    wall_x = np.linspace(X_MIN, ray_end, 501)
    ax.plot(wall_x, wall.ordinate(wall_x), "k-", linewidth=2, label="lower bump")
    ax.axhline(TOP_Y, color="k", linewidth=2, label="straight upper wall")
    ax.plot(x_cross, y_cross, "o", color="tab:orange", label="stop: first C+ crossing")
    ax.axvline(x_cross, color="tab:orange", linestyle="--")
    ax.set(title="Returned bump: continuous simple wave stops at crossing",
           xlabel="x", ylabel="y", xlim=(X_MIN, ray_end), ylim=(-0.05, TOP_Y + 0.05))
    ax.legend()
    ax.grid(alpha=0.25)
    figure.tight_layout()
    figure.savefig(Path(__file__).with_name("case-bump-crossing.png"), dpi=160)
    plt.show()


if __name__ == "__main__":
    main()
