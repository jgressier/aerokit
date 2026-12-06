import numpy as np
import pytest
from matplotlib import pyplot as plt

from aerokit.aero import MassFlow
from aerokit.aero import Supersonic as sup
from aerokit.aero import degree as deg
from aerokit.moc import (
    CharacNet,
    IsentropicInvariantKernel,
    MOC2D,
    MOC2DAxi,
    NonReflectingBoundary,
    PlanarSimpleWave,
    SimpleWaveIntersectionError,
    Wall,
    VerticalFront,
    characteristic_crossings,
    interpolate_line,
    interpolate_mesh,
)
from aerokit.aero.model2D import State2DMach
from aerokit.moc.plot import (
    CharacteristicFlow,
    SimpleWaveFlow,
    characteristic_paths,
    integrate_path,
    plot_characteristic_mesh,
    plot_path,
    plot_simple_wave,
)


def test_uniform_planar_channel_is_exact():
    x = np.linspace(0.0, 0.5, 51)
    inlet_y = np.linspace(0.0, 1.0, 61)
    result = MOC2D(Wall.line(0.0), Wall.line(1.0)).solve(
        x, inlet_y, State2DMach(Mach=2.0)
    )
    assert result.mach == pytest.approx(2.0, abs=2.0e-11)
    assert result.angle == pytest.approx(0.0, abs=2.0e-11)
    assert result.p == pytest.approx(1.0, abs=2.0e-11)
    assert not result.crossings


def test_vertical_front_is_the_default_marcher():
    solver = MOC2D(Wall.line(0.0), Wall.line(1.0))
    assert isinstance(solver.marcher, VerticalFront)


def test_vertical_front_records_iterative_and_direct_points():
    npoint, nstation = 7, 5
    result = MOC2D(Wall.line(0), Wall.line(1)).solve(
        np.linspace(0, 0.1, nstation), np.linspace(0, 1, npoint),
        State2DMach(Mach=2),
    )
    assert result.iterations.shape == result.mach.shape
    assert np.all(result.iterations[0] == -1)
    assert np.all(result.iterations[1:, 1:-1] == 1)
    assert np.all(result.iterations[1:, [0, -1]] == 0)
    assert result.iteration_statistics() == {
        "count": 20, "direct": 8, "min": 1, "mean": 1.0, "max": 1,
    }


def test_characnet_records_iterations_on_valid_nodes():
    result = MOC2D(Wall.line(0), Wall.line(1), marcher=CharacNet()).solve(
        5, np.linspace(0, 1, 7), State2DMach(Mach=2),
    )
    assert np.all(result.iterations[0] == -1)
    assert np.all(result.iterations[1:][np.isfinite(result.x[1:])] == 1)
    assert np.all(result.iterations[~np.isfinite(result.x)] == -1)
    assert result.iteration_statistics() == {
        "count": 26, "direct": 0, "min": 1, "mean": 1.0, "max": 1,
    }


def test_characnet_iteration_limit_can_accept_and_report_last_iterate():
    inlet_y = np.linspace(0, 1, 11)
    state = State2DMach(Mach=2)
    def solver(policy):
        return MOC2D(Wall.axis(), Wall.line(1, 5), max_iterations=1,
                     marcher=CharacNet(iteration_policy=policy))

    with pytest.raises(RuntimeError, match="iteration did not converge"):
        solver("raise").solve(5, inlet_y, state)
    relaxed = solver("accept")
    result = relaxed.solve(5, inlet_y, state)
    assert result.unconverged
    assert all(point["iterations"] == 1 and point["residual"] > relaxed.tolerance
               for point in result.unconverged)
    # Diagnostics belong to one solve, even if the marcher is reused.
    again = relaxed.solve(5, inlet_y, state)
    assert len(again.unconverged) == len(result.unconverged)
    assert np.isfinite(result.mach[np.isfinite(result.x)]).all()


def test_characnet_iteration_policy_validation():
    with pytest.raises(ValueError, match="iteration_policy"):
        CharacNet(iteration_policy="skip")
    with pytest.raises(ValueError, match="max_iterations"):
        MOC2D(Wall.axis(), Wall.line(1), max_iterations=0)


def test_characnet_accept_policy_does_not_bypass_geometry_checks():
    marcher = CharacNet(iteration_policy="accept")
    solver = MOC2D(Wall.axis(), Wall.line(1), marcher=marcher, max_iterations=1)
    kplus, kminus = solver.kernel.invariants(0.0, 2.0)
    with pytest.raises(ValueError, match="does not advance downstream"):
        marcher._interior_point(solver, (1., 0., 0., 2., kplus),
                                (0., .1, 0., 2., kminus))


def test_characteristic_net_uniform_channel_is_exact():
    inlet_y = np.linspace(0.0, 1.0, 11)
    result = MOC2D(
        Wall.line(0.0), Wall.line(1.0), marcher=CharacNet()
    ).solve(5, inlet_y, State2DMach(Mach=2.0))

    expected_dx = 0.5 * (inlet_y[1] - inlet_y[0]) / deg.tan(deg.asin(0.5))
    assert result.x.shape == result.y.shape == (5, 11)
    for front in range(5):
        nvalid = 11 if front % 2 == 0 else 10
        expected_y = (
            inlet_y if front % 2 == 0
            else 0.5 * (inlet_y[:-1] + inlet_y[1:])
        )
        assert result.x[front, :nvalid] == pytest.approx(front * expected_dx)
        assert result.y[front, :nvalid] == pytest.approx(expected_y)
        assert result.mach[front, :nvalid] == pytest.approx(2.0)
        assert result.angle[front, :nvalid] == pytest.approx(0.0)
    assert np.all(np.isnan(result.x[1::2, -1]))
    assert not result.crossings


def test_characteristic_net_imposes_wall_state():
    turn = -2.0
    result = MOC2D(
        Wall.line(0.0, turn), Wall.line(1.0), marcher=CharacNet()
    ).solve(4, np.linspace(0.0, 1.0, 21), State2DMach(Mach=2.0))
    exact_mach = sup.Mach_PrandtlMeyer(
        sup.PrandtlMeyer_Mach(2.0) + abs(turn)
    )
    assert result.angle[2::2, 0] == pytest.approx(turn)
    assert result.mach[2::2, 0] == pytest.approx(exact_mach)


def test_characteristic_net_result_can_be_interpolated_and_plotted():
    result = MOC2D(
        Wall.line(0.0), Wall.line(1.0), marcher=CharacNet()
    ).solve(5, np.linspace(0.0, 1.0, 11), State2DMach(Mach=2.0))
    values = interpolate_mesh(result, 0.2, 0.5, fields=("mach", "angle"))
    assert values["mach"] == pytest.approx(2.0)
    assert values["angle"] == pytest.approx(0.0)

    figure, ax = plt.subplots()
    plot_characteristic_mesh(ax, result, point_skip=2)
    assert ax.lines
    plt.close(figure)


def test_characteristic_net_requires_a_front_count():
    solver = MOC2D(
        Wall.line(0.0), Wall.line(1.0), marcher=CharacNet()
    )
    with pytest.raises(ValueError, match="nfront"):
        solver.solve(
            np.linspace(0.0, 1.0, 5), np.linspace(0.0, 1.0, 11),
            State2DMach(Mach=2.0),
        )


def test_characteristic_net_can_stop_after_target_coordinate():
    inlet_y = np.linspace(0.0, 1.0, 11)
    result = MOC2D(
        Wall.line(0.0), Wall.line(1.0),
        marcher=CharacNet(x_stop=0.2),
    ).solve(10, inlet_y, State2DMach(Mach=2.0))

    assert result.x.shape == (5, 11)
    assert np.min(result.x[-1]) >= 0.2
    assert np.min(result.x[-3]) < 0.2


def test_characteristic_net_target_has_a_front_safety_limit():
    solver = MOC2D(
        Wall.line(0.0), Wall.line(1.0),
        marcher=CharacNet(x_stop=0.2),
    )
    with pytest.raises(RuntimeError, match="did not reach x_stop"):
        solver.solve(3, np.linspace(0.0, 1.0, 11), State2DMach(Mach=2.0))


def test_centered_expansion_matches_prandtl_meyer_wall_state():
    turn = -5.0
    inlet_mach = 2.0
    result = MOC2D(Wall.line(0.0, turn), Wall.line(1.0)).solve(
        np.linspace(0.0, 0.4, 81),
        np.linspace(0.0, 1.0, 81),
        State2DMach(Mach=inlet_mach),
    )
    exact_mach = sup.Mach_PrandtlMeyer(
        sup.PrandtlMeyer_Mach(inlet_mach) + abs(turn)
    )
    assert result.angle[1:, 0] == pytest.approx(turn, abs=2.0e-11)
    assert result.mach[1:, 0] == pytest.approx(exact_mach, abs=2.0e-11)
    assert not result.crossings


def test_uniform_axisymmetric_channel_is_exact():
    result = MOC2DAxi(Wall.line(1.0)).solve(
        np.linspace(0.0, 0.2, 21),
        np.linspace(0.0, 1.0, 41),
        State2DMach(Mach=2.5),
    )
    assert result.mach == pytest.approx(2.5, abs=2.0e-11)
    assert result.angle == pytest.approx(0.0, abs=2.0e-11)


def test_axis_adjacent_intersection_uses_midpoint_source_and_converges():
    marcher = CharacNet()
    solver = MOC2DAxi(Wall.line(1.0), marcher=marcher, max_iterations=100)
    kernel = solver.kernel
    xp, rp, tp, mp = 1.2489996, 0.0, 0.0, 1.6
    xm, rm, tm, mm = 1.271393465, 0.02415577137, 0.94356155, 1.6783475
    kp = kernel.invariants(tp, mp)[0]
    km = kernel.invariants(tm, mm)[1]
    x, r, theta, mach, iterations = marcher._interior_point(
        solver, (xp, rp, tp, mp, kp), (xm, rm, tm, mm, km)
    )
    assert iterations < 100
    kp_new, km_new = kernel.invariants(theta, mach)
    assert kp_new == pytest.approx(kp + kernel.source_increment(
        xp, x, rp, r, (tp + theta)/2, (mp + mach)/2, "C+"), abs=1.e-9)
    assert km_new == pytest.approx(km + kernel.source_increment(
        xm, x, rm, r, (tm + theta)/2, (mm + mach)/2, "C-"), abs=1.e-9)


def test_same_family_crossing_is_detected():
    starts = np.array(((0.0, 0.0), (0.0, 1.0), (0.0, 2.0)))
    ends = np.array(((1.0, 1.5), (1.0, 0.5), (1.0, 2.0)))
    crossings = characteristic_crossings(starts, ends, "C+")
    assert len(crossings) == 1
    assert crossings[0].family == "C+"
    assert crossings[0].x == pytest.approx(0.5)
    assert crossings[0].y == pytest.approx(0.75)


def test_inlet_must_be_supersonic():
    with pytest.raises(ValueError, match="supersonic"):
        MOC2D(Wall.line(0.0), Wall.line(1.0)).solve(
            np.linspace(0.0, 0.1, 3),
            np.linspace(0.0, 1.0, 5),
            State2DMach(Mach=0.9),
        )


def test_total_uniformity_check_can_be_disabled():
    inlet_y = np.linspace(0.0, 1.0, 11)
    inlet = State2DMach(
        Mach=2.0,
        rho=np.linspace(1.0, 1.1, inlet_y.size),
        p=np.linspace(1.0, 1.2, inlet_y.size),
    )
    solver = MOC2D(Wall.line(0.0), Wall.line(1.0))
    with pytest.raises(ValueError, match="stagnation pressure"):
        solver.solve(np.linspace(0.0, 0.1, 6), inlet_y, inlet)
    result = solver.solve(
        np.linspace(0.0, 0.1, 6), inlet_y, inlet, check=False
    )
    assert result.p[0] == pytest.approx(inlet.p)
    assert result.rho[0] == pytest.approx(inlet.rho)


def test_custom_invariant_kernel_is_used_by_marcher():
    class CountingKernel(IsentropicInvariantKernel):
        def __init__(self):
            super().__init__()
            self.trace_calls = 0

        def characteristic_angle(self, theta, mach, family):
            self.trace_calls += 1
            return super().characteristic_angle(theta, mach, family)

    kernel = CountingKernel()
    MOC2D(Wall.line(0.0), Wall.line(1.0), kernel=kernel).solve(
        np.linspace(0.0, 0.1, 6),
        np.linspace(0.0, 1.0, 11),
        State2DMach(Mach=2.0),
    )
    assert kernel.trace_calls > 0


def test_solve_animation_callback_receives_each_completed_front():
    calls = []

    def capture(station, x, y, cplus_feet, cminus_feet):
        calls.append((station, x.copy(), y.copy(), cplus_feet, cminus_feet))

    x = np.linspace(0.0, 0.1, 6)
    MOC2D(Wall.line(0.0), Wall.line(1.0)).solve(
        x, np.linspace(0.0, 1.0, 11), State2DMach(Mach=2.0),
        animate=capture,
    )
    assert [call[0] for call in calls] == list(range(len(x)))
    for station, x_completed, y_completed, plus_feet, minus_feet in calls:
        assert x_completed.shape == (station + 1,)
        assert y_completed.shape == (station + 1, 11)
        assert plus_feet.shape == y_completed.shape
        assert minus_feet.shape == y_completed.shape


def test_line_and_mesh_interpolation_of_uniform_solution():
    result = MOC2D(Wall.line(0.0), Wall.line(1.0)).solve(
        np.linspace(0.0, 0.3, 31),
        np.linspace(0.0, 1.0, 31),
        State2DMach(Mach=2.0),
    )
    line = interpolate_line(
        result, (0.2, 0.0), (0.2, 1.0), npoint=41,
        fields=("mach", "angle"),
    )
    assert line["mach"] == pytest.approx(2.0)
    assert line["angle"] == pytest.approx(0.0)
    x_query, y_query = np.meshgrid(
        np.linspace(0.0, 0.3, 7), np.linspace(0.0, 1.0, 9), indexing="ij"
    )
    mesh = interpolate_mesh(result, x_query, y_query, fields=("mach",))
    assert mesh["mach"] == pytest.approx(2.0)
    outside = interpolate_mesh(result, 0.2, 1.1, fields=("mach",))
    assert np.isnan(outside["mach"])


def test_slow_nozzle_matches_quasi_one_dimensional_acceleration():
    length = 2.0
    expansion = 0.02

    def height(x):
        coordinate = np.asarray(x) / length
        return 1.0 + expansion * coordinate**2 * (3.0 - 2.0 * coordinate)

    def height_derivative(x):
        coordinate = np.asarray(x) / length
        return expansion * 6.0 * coordinate * (1.0 - coordinate) / length

    bottom = Wall(
        lambda x: -0.5 * height(x),
        lambda x: deg.atan(-0.5 * height_derivative(x)),
    )
    top = Wall(
        lambda x: 0.5 * height(x),
        lambda x: deg.atan(0.5 * height_derivative(x)),
    )
    x = np.linspace(0.0, length, 101)
    result = MOC2D(bottom, top).solve(
        x, np.linspace(-0.5, 0.5, 61), State2DMach(Mach=2.0)
    )
    expected = MassFlow.MachSup_Sigma(
        MassFlow.Sigma_Mach(2.0) * height(x) / height(0.0)
    )
    integral = np.sum(
        0.5 * (result.mach[:, 1:] + result.mach[:, :-1])
        * np.diff(result.y, axis=1),
        axis=1,
    )
    average = integral / (
        result.y[:, -1] - result.y[:, 0]
    )
    assert average == pytest.approx(expected, abs=1.0e-4)


def test_nonreflecting_boundary_preserves_uniform_simple_wave():
    inlet = State2DMach(Mach=2.0)
    invariant = sup.PrandtlMeyer_Mach(inlet.Mach)
    result = MOC2D(
        Wall.line(0.0), NonReflectingBoundary.line(0.4, invariant)
    ).solve(
        np.linspace(0.0, 0.3, 31), np.linspace(0.0, 0.4, 41), inlet
    )
    assert result.mach == pytest.approx(2.0, abs=2.0e-11)
    assert result.angle == pytest.approx(0.0, abs=2.0e-11)


def test_planar_simple_wave_has_constant_invariant_and_straight_cplus():
    wall = Wall(
        lambda x: -0.02 * np.asarray(x) ** 2,
        lambda x: deg.atan(-0.04 * np.asarray(x)),
    )
    simple_wave = PlanarSimpleWave(
        wall, np.linspace(0.0, 0.5, 1001), State2DMach(Mach=2.0)
    )
    assert simple_wave.wall_angle + simple_wave.wall_omega == pytest.approx(
        simple_wave.cminus_invariant
    )
    sample = 400
    x_query = 0.5
    y_query = (
        simple_wave.wall_y[sample]
        + simple_wave.cplus_slope[sample]
        * (x_query - simple_wave.wall_x[sample])
    )
    profile = simple_wave.vertical_profile(x_query, np.array([y_query]))
    assert profile["mach"][0] == pytest.approx(
        simple_wave.wall_mach[sample], rel=2.0e-4
    )


def test_lower_simple_wave_branch_remains_available_below_a_remote_fold():
    amplitude = 0.1
    width = 0.5

    def wall_ordinate(x):
        x = np.asarray(x)
        return amplitude * np.exp(-(x / width) ** 2)

    wall = Wall(
        wall_ordinate,
        lambda x: deg.atan(wall_ordinate(x) * (-2.0 * np.asarray(x) / width**2)),
    )
    wave = PlanarSimpleWave(
        wall, np.linspace(-1.0, 0.5, 10_001), State2DMach(Mach=2.0)
    )
    with pytest.raises(SimpleWaveIntersectionError):
        wave.vertical_profile(0.5, np.array([0.1]), strict=True)
    profile = wave.vertical_profile(
        0.5, np.array([0.1, 0.2, 0.3]), strict=True, branch="lower"
    )
    assert np.all(np.isfinite(profile["mach"]))
    assert np.all(np.isfinite(profile["angle"]))


def test_plot_simple_wave_draws_only_downstream_rays():
    simple_wave = PlanarSimpleWave(
        Wall.line(0.0), np.linspace(0.0, 1.0, 6), State2DMach(Mach=2.0)
    )
    figure, ax = plt.subplots()
    collection = plot_simple_wave(ax, simple_wave, 0.5)
    try:
        assert len(collection.get_segments()) == 3
        assert collection in ax.collections
    finally:
        plt.close(figure)


def test_flow_template_integrates_and_plots_uniform_paths():
    class UniformFlow(CharacteristicFlow):
        def directions(self, x, y):
            return {"streamline": 0.0, "C+": 30.0, "C-": -30.0}

    flow = UniformFlow()
    x, y = integrate_path(flow, (1.0, 2.0), "streamline", (-1.0, 2.0))
    assert x[[0, -1]] == pytest.approx([0.0, 3.0])
    assert y == pytest.approx(2.0)

    figure, ax = plt.subplots()
    try:
        line = plot_path(ax, flow, (0.0, 0.0), "C+", (0.0, 1.0))
        assert line.axes is ax
        assert line.get_ydata()[-1] == pytest.approx(0.5)
    finally:
        plt.close(figure)


def test_simple_wave_flow_provides_all_path_directions():
    wave = PlanarSimpleWave(
        Wall.line(0.0), np.linspace(0.0, 1.0, 11), State2DMach(Mach=2.0)
    )
    directions = SimpleWaveFlow(wave)(0.5, 0.2)
    assert directions["streamline"] == pytest.approx(0.0)
    assert directions["C+"] == pytest.approx(30.0)
    assert directions["C-"] == pytest.approx(-30.0)


def test_reconstructed_uniform_characteristics_have_mach_line_slopes():
    result = MOC2D(Wall.line(0.0), Wall.line(1.0)).solve(
        np.linspace(0.0, 0.4, 41),
        np.linspace(0.0, 1.0, 41),
        State2DMach(Mach=2.0),
    )
    expected_slope = deg.tan(deg.asin(0.5))
    for family, sign in (("C+", 1.0), ("C-", -1.0)):
        paths = characteristic_paths(
            result, family, station_skip=5, point_skip=5
        )
        slopes = np.concatenate([
            np.diff(y_path) / np.diff(x_path)
            for x_path, y_path in paths
        ])
        assert slopes == pytest.approx(sign * expected_slope, abs=2.0e-12)


def test_characteristic_paths_seed_walls_uniformly_in_physical_x():
    x = 0.2 * (1.0 - np.cos(np.linspace(0.0, np.pi, 81)))
    result = MOC2D(Wall.line(0.0), Wall.line(1.0)).solve(
        x, np.linspace(0.0, 1.0, 11), State2DMach(Mach=2.0)
    )
    for family, wall in (("C+", 1.0), ("C-", 0.0)):
        paths = characteristic_paths(result, family, point_skip=5, wall_seed_count=3)
        wall_seeds = sorted(xp[0] for xp, yp in paths if yp[0] == wall and xp[0] < x[-1])
        assert wall_seeds == pytest.approx([0.1, 0.2, 0.3], abs=np.max(np.diff(x)))
    with pytest.raises(ValueError, match="wall_seed_count"):
        characteristic_paths(result, "C+", wall_seed_count=0)
