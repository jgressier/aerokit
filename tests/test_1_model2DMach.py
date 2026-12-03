import aerokit.aero.model2D as M2P
import numpy as np
import pytest


def test_init():
    Q = M2P.State2DMach(Mach=2., angle=20, rho=.1, p=10.)
    assert Q.Mach == 2.
    assert Q.angle == 20.
    assert Q.rho == .1
    assert Q.p == 10.
    Q.rotate(10)
    assert Q.angle == 30.

def test_init_default():
    Q = M2P.State2DMach(Mach=2.)
    assert Q.Mach == 2.
    assert Q.angle == 0.
    assert Q.rho == 1.
    assert Q.p == 1.


def test_velocity_components_follow_state_and_gamma():
    state = M2P.State2DMach(Mach=2.0, angle=-30.0, rho=2.0, p=8.0, gamma=1.3)
    speed = 2.0 * np.sqrt(1.3 * 8.0 / 2.0)
    assert state.ux == pytest.approx(speed * np.sqrt(3.0) / 2.0)
    assert state.uy == pytest.approx(-speed / 2.0)
    state.rotate(30.0)
    assert state.ux == pytest.approx(speed)
    assert state.uy == pytest.approx(0.0)


def test_velocity_components_support_arrays():
    state = M2P.State2DMach(
        Mach=np.array([1.0, 2.0]), angle=np.array([0.0, 90.0]),
        rho=np.array([1.0, 2.0]), p=np.array([1.0, 4.0]), gamma=1.3,
    )
    assert state.ux == pytest.approx([np.sqrt(1.3), 0.0], abs=1.0e-14)
    assert state.uy == pytest.approx([0.0, 2.0 * np.sqrt(2.6)], abs=1.0e-14)
    components = state.to_components()
    assert state.ux == pytest.approx(components.u)
    assert state.uy == pytest.approx(components.v)

def test_normalshock():
    Q0 = M2P.State2DMach(Mach=2.)
    Q1 = Q0.shock_sigma(90.)
    assert Q1.angle == pytest.approx(0.0)
    assert Q1.Mach < 1.

def test_weakshock():
    Q0 = M2P.State2DMach(Mach=2.)
    Q1p = Q0.shock_sigma(35.)
    assert Q1p.angle > 0.
    assert Q1p.Mach > 1.
    Q1m = Q0.shock_sigma(-35.)
    assert Q1m.angle == pytest.approx(-Q1p.angle)
    assert Q1m.Mach > 1.
    Q11p = Q0.weakshock_deviation(Q1p.angle)
    assert Q11p.p > 1
    Q11m = Q0.weakshock_deviation(Q1m.angle)
    assert Q11m.p > 1

def test_weakshock_consistency():
    Q0 = M2P.State2DMach(Mach=2.)
    Q1p = Q0.weakshock_deviation(10.)
    Q1m = Q0.weakshock_deviation(-10., direction=-1)
    assert Q1p.angle == pytest.approx(-Q1m.angle)
    assert Q1p.Mach == pytest.approx(Q1m.Mach)
    assert Q1p.rho == pytest.approx(Q1m.rho)
    assert Q1p.p == pytest.approx(Q1m.p)
    #
    Q1 = Q0.shock_sigma(35.)
    Q2 = Q0.weakshock_deviation(Q1.angle)
    assert Q2.p == pytest.approx(Q1.p)


def test_shock_sigma_uses_state_gamma():
    Q0 = M2P.State2DMach(Mach=2.0, rho=1.0, p=1.0, gamma=1.3)
    Q1 = Q0.shock_sigma(35.0)
    Q2 = Q0.weakshock_deviation(Q1.angle)
    assert Q1.angle == pytest.approx(6.012784094505367)
    assert Q1.Mach == pytest.approx(1.8074064243100176)
    assert Q2.p == pytest.approx(Q1.p)

def test_stronghock():
    Q0 = M2P.State2DMach(Mach=2.)
    Q1p = Q0.shock_sigma(35.)
    assert Q1p.angle > 0.
    assert Q1p.Mach > 1.
    Q1m = Q0.shock_sigma(-35.)
    assert Q1m.angle == pytest.approx(-Q1p.angle)
    assert Q1m.Mach > 1.
    Q11p = Q0.weakshock_deviation(Q1p.angle)
    assert Q11p.p > 1
    Q11m = Q0.weakshock_deviation(Q1m.angle)
    assert Q11m.p > 1
