"""Jacobi geometry and force parameters."""
from dataclasses import dataclass
from functools import cache
from itertools import combinations
import math

import numpy as np
from scipy.linalg import helmert
from scipy.optimize import minimize_scalar

from .physconst import DEFAULT_PHYS_CONST

# kind: (range_fm, strength_mev, spin_mev). separable: g in
# [eq:separable-force]; local: V_c in [eq:local-force]; spin-local:
# (V_c, V_sigma) in [eq:local-force] with sigma_i dot sigma_j.
DEFAULT_FORCES = {
    "separable": (1.77479439, -16.95832788, 0.0),
    "local": (2.06472, -33.801424, 0.0),
    "spin-local": (2.06472, -38.814608, -5.013184),
}


@dataclass(frozen=True)
class Interaction:
    """Pair force with a range in the physical r_ij coordinate.

    Strengths are in MeV. The separable strength multiplies a normalized
    rank-one projector. For the local force, the strengths multiply
    exp(-r_ij^2/R^2) and its sigma_i dot sigma_j term.
    CG_FewBody [eq:separable-force] (separable), [eq:local-force]
    (local, spin-local: V_c = strength_mev, V_sigma = spin_mev);
    r_ij with the pair direction n_ij is in [eq:pair-direction].
    """
    kind: str = "separable"
    range_fm: float | None = None
    strength_mev: float | None = None
    spin_mev: float | None = None

    def __post_init__(self):
        if self.kind not in DEFAULT_FORCES:
            raise ValueError(f"Unknown force: {self.kind}")
        for name, default in zip(
            ("range_fm", "strength_mev", "spin_mev"), DEFAULT_FORCES[self.kind]
        ):
            value = getattr(self, name)
            if value is None:
                value = default
                object.__setattr__(self, name, value)
            if not math.isfinite(value):
                raise ValueError(f"{name} must be finite")
        if self.range_fm <= 0:
            raise ValueError("The range must be positive")
        if self.kind != "spin-local" and self.spin_mev != 0:
            raise ValueError("A spin strength requires the spin-local force")


@cache
def geometry(particles):
    """Return J.T with shape (A,d) and one unit direction per unordered pair.

    Rows of the (A,d) array J.T are the d=A-1 Jacobi vectors: particle
    coordinates R (A,3) give the intrinsic coordinate array X=J@R (d,3).
    Each row of the (A(A-1)/2, d) directions array is the unit pair vector
    n_ij = J(e_i-e_j)/sqrt(2), in itertools.combinations lexicographic
    pair order, so that r_i-r_j = sqrt(2)*X.T@n_ij (CG_FewBody
    [eq:pair-direction]).
    """
    jacobi = helmert(particles).T
    directions = np.array([(jacobi[i] - jacobi[j]) / math.sqrt(2)
                           for i, j in combinations(range(particles), 2)])
    jacobi.setflags(write=False)
    directions.setflags(write=False)
    return jacobi, directions


@cache
def seed_frequency(particles, ell, force, physconst=DEFAULT_PHYS_CONST):
    """Return a variational width expressed as hbar*omega in MeV.

    Dividing by K gives the inverse squared Jacobi oscillator length.
    This auxiliary frequency is independent of the retained hbar*omega0.
    It minimizes the spherical-Gaussian energy of CG_FewBody
    [eq:spherical-energy]: kinetic (3d/4 + N_L/2) h plus the pair energy
    with the vacuum factor f(q), exact for A=2,3,4. For A=5 the factors
    f(q) are configuration estimates with N_L=2 (S) and 1 (P), not exact
    projected expectations. The spin-local kind uses g = V_c - V_sigma
    as its width scale.
    """
    d = particles-1
    pairs = particles*d/2
    radial_quanta = (1 if ell else 2) if particles == 5 else 0
    strength = force.strength_mev-force.spin_mev
    K = physconst.K

    def energy(h):
        b2 = K/h
        if force.kind == "separable":
            q = (4*b2-force.range_fm**2)/(4*b2+force.range_fm**2)
            pair_factor = (1-q*q)**1.5
            if particles == 5:
                pair_factor *= .75 if ell else .625 + .1875*q*q
        else:
            q = 2*b2/(force.range_fm**2+2*b2)
            pair_factor = (1-q)**1.5
            if particles == 5:
                pair_factor *= 1-q/4 if ell else 1-q/2+5*q*q/16
        return (.75*d + .5*radial_quanta)*h + pairs*strength*pair_factor

    grid = np.geomspace(.05, 180., 161)
    values = np.array([energy(h) for h in grid])
    minima = [i for i in range(1,len(grid)-1) if values[i]<values[i-1] and values[i]<values[i+1]]
    if not minima:
        return K/force.range_fm**2
    i = min(minima,key=lambda j: values[j])
    return float(minimize_scalar(energy,bounds=(grid[i-1],grid[i+1]),method="bounded").x)
