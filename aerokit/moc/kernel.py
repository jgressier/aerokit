"""Compatibility kernels defining the physics transported by the MOC solver."""

import numpy as np

from aerokit.aero import Isentropic as Is
from aerokit.aero import Supersonic as sup
from aerokit.aero import degree as deg
from aerokit.common import defaultgas as defg


class MOCInvariantKernel:
    """Interface between the MOC marching algorithm and flow physics.

    A replacement kernel defines the compatibility variables transported on
    C+ and C-, how they determine the local flow state, the characteristic
    directions, and the thermodynamic reconstruction.  This separation is
    intended for non-isentropic or alternative axisymmetric formulations.
    """

    def invariants(self, theta, mach):
        """Return arrays ``(K_plus, K_minus)`` for a local flow state."""
        raise NotImplementedError

    def state_from_invariants(self, k_plus, k_minus):
        """Return ``(theta, mach)`` from the two compatibility values."""
        raise NotImplementedError

    def state_from_wall(self, theta, invariant, family):
        """Return ``(theta, mach)`` given wall angle and one invariant."""
        raise NotImplementedError

    def characteristic_angle(self, theta, mach, family):
        """Return the physical angle of a C+ or C- characteristic."""
        raise NotImplementedError

    def source_increment(self, x0, x1, y0, y1, theta, mach, family):
        """Return the source increment using the segment-midpoint flow state."""
        return 0.0

    def thermodynamic_fields(self, mach, pt0, rtt0, eta):
        """Return ``(rho, p)`` over the completed characteristic mesh."""
        raise NotImplementedError


class IsentropicInvariantKernel(MOCInvariantKernel):
    """Perfect-gas isentropic compatibility kernel for planar or axi flow."""

    def __init__(self, geometry="planar", gamma=defg._gamma, tolerance=1.0e-10):
        if geometry not in ("planar", "axisymmetric"):
            raise ValueError("geometry must be 'planar' or 'axisymmetric'")
        self.geometry = geometry
        self.gamma = gamma
        self.tolerance = tolerance

    def invariants(self, theta, mach):
        omega = sup.PrandtlMeyer_Mach(mach, self.gamma)
        return theta - omega, theta + omega

    def state_from_invariants(self, k_plus, k_minus):
        theta = 0.5 * (k_plus + k_minus)
        omega = 0.5 * (k_minus - k_plus)
        return theta, sup.Mach_PrandtlMeyer(omega, self.gamma)

    def state_from_wall(self, theta, invariant, family):
        if family == "C-":
            omega = invariant - theta
        elif family == "C+":
            omega = theta - invariant
        else:
            raise ValueError("family must be 'C+' or 'C-'")
        return theta, sup.Mach_PrandtlMeyer(omega, self.gamma)

    def characteristic_angle(self, theta, mach, family):
        mu = deg.asin(1.0 / mach)
        if family == "C+":
            return theta + mu
        if family == "C-":
            return theta - mu
        raise ValueError("family must be 'C+' or 'C-'")

    def source_increment(self, x0, x1, y0, y1, theta, mach, family):
        if self.geometry == "planar":
            return 0.0
        radius = 0.5 * (y0 + y1)
        if radius <= self.tolerance:
            return 0.0
        mu = deg.asin(1.0 / mach)
        alpha = self.characteristic_angle(theta, mach, family)
        denominator = radius * deg.cos(alpha)
        if abs(denominator) <= self.tolerance:
            return 0.0
        source = np.rad2deg(deg.sin(mu) * deg.sin(theta) / denominator)
        derivative = -source if family == "C+" else source
        return (x1 - x0) * derivative

    def thermodynamic_fields(self, mach, pt0, rtt0, eta):
        # eta labels the transverse mesh lines.  A kernel with a true
        # streamline/entropy equation can replace this frozen-profile model.
        pt = np.broadcast_to(np.asarray(pt0), mach.shape)
        rtt = np.broadcast_to(np.asarray(rtt0), mach.shape)
        p = pt / Is.PtPs_Mach(mach, self.gamma)
        rt = rtt / Is.TtTs_Mach(mach, self.gamma)
        return p / rt, p


__all__ = ["IsentropicInvariantKernel", "MOCInvariantKernel"]
