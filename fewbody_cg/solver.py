"""Assemble projected operators and solve the intrinsic Rayleigh–Ritz problem.

The SU(4) route projects the spatial basis in C++. The spin-local route
uses explicit spin and isospin in Python. Both convert to orthonormal
kinetic, interaction and hyperradius matrices before scanning the trap.
"""
from dataclasses import dataclass, replace
import math

import numpy as np
from scipy.linalg import eigh, null_space
from threadpoolctl import threadpool_limits

from .backend import load_kernel
from .basis import a6_basis, alpha_subset, cluster_basis, cluster_pair_sources, compact_basis
from .model import Interaction, K, geometry
from .observables import one_body_charge_radius
from .symmetry import spatial_permutations
from . import spin_local

CUTOFF = 1e-11


@dataclass(frozen=True)
class Level:
    """One intrinsic Ritz level in MeV and fm.

    The index is zero-based within each trap and channel. Shapes counts
    Gaussian widths and rank counts retained orthonormal states. Each width
    in the spin-local solver has four internal components.
    """

    system: str
    channel: str
    h0_mev: float
    index: int
    shapes: int
    rank: int
    energy_mev: float
    matter_radius_fm: float
    alpha_energy_mev: float | None = None
    relative_energy_mev: float | None = None
    point_proton_radius_fm: float | None = None
    charge_radius_fm: float | None = None


def spatial_matrices(particles,basis,force):
    """Return eight arrays of shape (n, n) from the SU(4) kernel.

    The basis is (widths[n,d,d], directions[n,d]) with d=A-1. Slot
    groups are L=0 and L=1, with (overlap, T/K, V/g, rho^2) in each.
    Every slot includes the overlap factor. The L=1 group is filled
    only for A=5. Here g is the scalar pair strength for either force.
    """
    jacobi, pairs = geometry(particles)
    widths, directions = basis
    labels, weights = spatial_permutations(particles)
    transforms = jacobi.T @ jacobi[labels]
    # C++ reads a contiguous [shape, permutation, ...] buffer. The first
    # permutation is the identity, used for the unrotated bra in every sum.
    rotated = transforms[None] @ widths[:,None] @ transforms.swapaxes(1,2)[None]
    vectors = (transforms[None] @ directions[:,None,:,None])[...,0]
    # Each frame ends with the unit pair coordinate. Earlier rows are its
    # orthogonal complement for integrating the separable force.
    frames = np.stack([np.concatenate((null_space(n[None]).T,n[None])) for n in pairs])
    count = len(widths)
    result = np.empty((count,count,8))
    load_kernel()(particles-1,count,len(labels),np.ascontiguousarray(rotated),
                  np.ascontiguousarray(vectors),weights,np.ascontiguousarray(frames),
                  force.range_fm,int(force.kind=="separable"),result)
    return np.moveaxis(result,-1,0)


def canonical_matrices(norm, operands, cutoff, *, diagonal_floor=0.):
    """Transform every operand by C_N, with C_N.T @ norm @ C_N = I.

    Filter near-zero projected norms before rescaling. The relative cutoff
    then removes linear dependencies in the unit-diagonal overlap matrix
    D @ norm @ D. If that matrix has eigenvectors U and eigenvalues s,
    C_N = D @ U[:, keep] @ diag(1/sqrt(s[keep])).
    """
    diag = np.diag(norm)
    ids = np.flatnonzero(diag>max(diagonal_floor,np.max(diag)*1e-15))
    if not len(ids):
        raise ArithmeticError("The projected basis is empty")
    subset = np.ix_(ids,ids)
    scale = 1/np.sqrt(diag[ids])
    normalized = scale[:,None]*norm[subset]*scale
    s,u = eigh(normalized,driver="evd")
    keep = s>s[-1]*cutoff
    transform = scale[:,None]*u[:,keep]/np.sqrt(s[keep])
    result = tuple(transform.T@m[subset]@transform for m in operands)
    return tuple((m+m.T)/2 for m in result)


def spatial_operators(data,ell,force,cutoff,*,primitive_widths=None):
    """Restore physical units and orthogonalize the selected L block."""
    norm,kinetic,interaction,rho = data[4*ell:4*ell+4]
    operands = (K*kinetic,force.strength_mev*interaction,rho)
    floor = 0.
    if primitive_widths is not None:
        # Restore unit primitive norms before testing for Pauli-null states.
        # The raw kernel has dropped the common (2*pi)^(3d/2) factor.
        scale = np.linalg.det(2*primitive_widths)**.75
        norm = scale[:,None]*norm*scale
        operands = tuple(scale[:,None]*op*scale for op in operands)
        floor = 1e-8
    return canonical_matrices(norm,operands,cutoff,diagonal_floor=floor)


def spin_operators(particles,force,shapes,seed,cutoff):
    """Orthogonalize the spin-local operators, with proton r^2 for the triton."""
    widths = spin_local.trial_shapes(particles,force,shapes,seed)
    m = spin_local.build_matrices(particles,widths)
    r2 = force.range_fm**2
    potential = force.strength_mev*m["central"]+force.spin_mev*m["spin"]
    # The spin solver uses normalized primitives. Near-Pauli-null projected
    # states have cancellation error before the canonical scaling step.
    operators = (K/r2*m["T"],potential,r2*m["rho2"])
    if particles == 3:
        operators += (r2*m["proton2"],)  # Z=1
    return canonical_matrices(m["S"],operators,cutoff,diagonal_floor=2e-8)


def level_grid(operators,system,channel,particles,traps,count,shapes):
    """Yield levels from fixed orthonormal operators at each requested hbar*omega0."""
    kinetic,potential,rho = operators[:3]
    rank = len(kinetic)
    if count>rank:
        raise ValueError(f"{count} levels requested but the retained rank is {rank}")
    for h0 in traps:
        # The retained trap changes only the coefficient of the intrinsic rho^2.
        h = kinetic+potential+h0*h0/(2*K)*rho
        # Solve the assembled dense Hamiltonian for the requested bottom levels.
        e,c = eigh(h,subset_by_index=(0,count-1))
        r2 = np.sum(c*(rho@c),axis=0)/particles
        # Spatial permutation symmetry (SU(4)), or T=0 (spin-local alpha),
        # equates the point-proton and matter mean squares.
        p2 = np.sum(c*(operators[3]@c),axis=0) if len(operators)==4 else r2
        for i,(energy,radius_squared) in enumerate(zip(e,r2)):
            proton_radius = charge_radius = None
            if particles in (2,3,4):
                proton_radius = math.sqrt(max(0.,float(p2[i])))
                protons = 1 if particles in (2,3) else 2
                charge_radius = one_body_charge_radius(proton_radius,protons,particles-protons)
            yield Level(system,channel,h0,i,shapes,rank,float(energy),
                        math.sqrt(max(0.,float(radius_squared))),
                        point_proton_radius_fm=proton_radius,charge_radius_fm=charge_radius)


def validate(traps, levels, cutoff):
    values=tuple(float(h) for h in traps)
    if not values or any(not math.isfinite(h) or h<0 for h in values):
        raise ValueError("Trap energies must be finite and nonnegative")
    if levels<1 or not 0<cutoff<1:
        raise ValueError("Use a positive level count and a cutoff between zero and one")
    return values


@threadpool_limits.wrap(limits=1,user_api="blas")
def solve_nucleus(particles, traps=(0.,), force=Interaction(), shapes=None,
                  levels=1, cutoff=CUTOFF, seed=None):
    """Return intrinsic L=0 levels for 2H, 3H, or 4He.

    Trap arguments are hbar*omega0 values in MeV. Zero gives the
    free-space Hamiltonian. Point-proton and charge radii are returned.
    For particles=2 the SU(4) forces give one channel "0" degenerate in
    (S,T). The spin-local force gives one row per triplet and singlet
    channel, "3S1" and "1S0", from its central V_c+V_sigma and
    V_c-3*V_sigma combinations on the symmetric spatial path.
    """
    if particles not in (2,3,4):
        raise ValueError("The nucleus solver supports 2H, 3H and 4He")
    traps = validate(traps,levels,cutoff)
    spin = force.kind=="spin-local"
    if shapes is None:
        shapes = 160 if particles==2 else (320 if particles==3 else (420 if spin else 620))
    if seed is None:
        seed = 233 if particles==2 else (38603 if spin else (513 if particles==3 else 817))
    if shapes<1:
        raise ValueError("Use a positive shape count")
    if particles==2:
        if spin:
            channels=(("3S1",force.strength_mev+force.spin_mev),
                      ("1S0",force.strength_mev-3*force.spin_mev))
            result=[]
            for channel,strength in channels:
                central=replace(force,kind="local",strength_mev=strength,spin_mev=0.)
                basis=compact_basis(2,shapes,seed,central)
                ops=spatial_operators(spatial_matrices(2,basis,central),0,central,cutoff)
                result.extend(level_grid(ops,"deuteron",channel,2,traps,levels,shapes))
            return sorted(result,key=lambda x:(x.h0_mev,x.channel!="3S1",x.index))
        basis=compact_basis(2,shapes,seed,force)
        ops=spatial_operators(spatial_matrices(2,basis,force),0,force,cutoff)
        return list(level_grid(ops,"deuteron","0",2,traps,levels,shapes))
    if spin:
        ops=spin_operators(particles,force,shapes,seed,cutoff)
    else:
        basis=compact_basis(particles,shapes,seed,force)
        ops=spatial_operators(spatial_matrices(particles,basis,force),0,force,cutoff)
    return list(level_grid(ops,"triton" if particles==3 else "alpha","0",
                           particles,traps,levels,shapes))


def cluster_core(traps,force,alpha_shapes,core_shapes,cutoff,*,include_trap_widths=False):
    """Select alpha widths for cluster products and solve alpha on the larger basis."""
    alpha_basis = compact_basis(4,alpha_shapes,817,force)
    if include_trap_widths:
        widths, directions = alpha_basis
        h0 = np.unique(traps)
        trap_widths = h0[:,None,None]/K*np.eye(3)
        alpha_basis = (np.concatenate((widths,trap_widths)),
                       np.concatenate((directions,np.repeat(directions[:1],len(h0),axis=0))))
    alpha_data = spatial_matrices(4,alpha_basis,force)
    alpha_ops = spatial_operators(alpha_data,0,force,cutoff)
    grounds = {x.h0_mev:x.energy_mev for x in
               level_grid(alpha_ops,"alpha","0",4,traps,1,len(alpha_basis[0]))}
    return alpha_basis[0][alpha_subset(alpha_data,core_shapes,force)], grounds


def with_alpha_threshold(level, alpha_ground):
    """Use the alpha ground energy at the same hbar*omega0 as this level."""
    threshold = alpha_ground[level.h0_mev]
    return replace(level,alpha_energy_mev=threshold,relative_energy_mev=level.energy_mev-threshold)


@threadpool_limits.wrap(limits=1,user_api="blas")
def solve_nalpha(traps=(.25,.35,.5,1.), force=Interaction(), channel="both", levels=1,
                 cutoff=CUTOFF, alpha_shapes=620, core_shapes=28, compact_shapes=800,
                 relative_widths=26, seed=991):
    """Return SU(4) S/P levels for positive hbar*omega0 values in MeV.

    The relative energy subtracts the four-body alpha ground energy in
    the same trap. Its spectrum uses a larger basis than the alpha shapes
    selected for the five-body cluster products.
    """
    traps = validate(traps,levels,cutoff)
    if any(h==0 for h in traps):
        raise ValueError("The n-alpha spectrum requires a positive trap energy")
    if force.kind=="spin-local":
        raise ValueError("The n-alpha symmetry projection requires the SU(4) force")
    if channel not in ("S","P","both"):
        raise ValueError("Use channel S, P, or both")
    if min(alpha_shapes,core_shapes,compact_shapes,relative_widths)<1 or core_shapes>alpha_shapes:
        raise ValueError("Use positive shape counts and core_shapes <= alpha_shapes")
    core, alpha_ground = cluster_core(traps,force,alpha_shapes,core_shapes,cutoff)
    relative=cluster_basis(core,np.geomspace(min(.005,min(traps)/5),max(60.,2*max(traps)),
                                             relative_widths))
    deformed=cluster_pair_sources(core[:8],(.1,.35,.9,1.8,3.5,7.,14.,26.,48.),force)
    compact=compact_basis(5,compact_shapes,seed,force)
    basis=tuple(np.concatenate(part) for part in zip(relative,deformed,compact))
    data=spatial_matrices(5,basis,force)
    result=[]
    for name in ("S","P") if channel=="both" else (channel,):
        ops=spatial_operators(data,int(name=="P"),force,cutoff)
        for x in level_grid(ops,"n-alpha",name,5,traps,levels,len(basis[0])):
            result.append(with_alpha_threshold(x,alpha_ground))
    return sorted(result,key=lambda x:(x.h0_mev,x.channel=="P",x.index))


@threadpool_limits.wrap(limits=1,user_api="blas")
def solve_a6(traps=(.5,1.,2.,4.), force=Interaction(), levels=1, cutoff=CUTOFF,
             alpha_shapes=620, core_shapes=8, compact_shapes=200,
             relative_widths=5, seed=1669):
    """Return positive-trap A=6 L=0 [42] levels, referenced to the trapped alpha.

    Both SU(4) forces give common levels for the (S,T)=(0,1) and (1,0)
    partners. Trap arguments are hbar*omega0 values in MeV. The
    relative_widths count applies to each of the two cluster coordinates.
    """
    traps = validate(traps,levels,cutoff)
    if any(h==0 for h in traps):
        raise ValueError("The A=6 trapped solver requires positive trap energies")
    if force.kind == "spin-local":
        raise ValueError("The A=6 [42] spatial projection requires an SU(4) force")
    if min(alpha_shapes,core_shapes,relative_widths)<1 or compact_shapes<0 or core_shapes>alpha_shapes:
        raise ValueError("Use positive core and width counts, core_shapes <= alpha_shapes, and compact_shapes >= 0")
    core, alpha_ground = cluster_core(traps,force,alpha_shapes,core_shapes,cutoff,
                                     include_trap_widths=True)
    basis = a6_basis(core,traps,relative_widths,compact_shapes,seed,force)
    data = spatial_matrices(6,basis,force)
    ops = spatial_operators(data,0,force,cutoff,primitive_widths=basis[0])
    return [with_alpha_threshold(x,alpha_ground) for x in
            level_grid(ops,"a6","0+ [42]",6,traps,levels,len(basis[0]))]
