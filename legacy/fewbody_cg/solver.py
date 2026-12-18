"""Assemble projected operators and solve the intrinsic Rayleigh–Ritz problem.

The SU(4) route projects the spatial basis in C++. The spin-local route
uses explicit spin and isospin in Python. Both convert to orthonormal
kinetic, interaction and hyperradius matrices before scanning the trap.
Storage: SU(4) matrices are (n, n) arrays in the primitive basis (the
eight kernel slots of spatial_matrices); spin-local matrices are
(4n, 4n) arrays indexed by 4*width + internal component
(spin_local.build_matrices). canonical_matrices returns them as
(rank, rank) orthonormal operators [eq:ritz].
"""
from dataclasses import dataclass, replace
import math

import numpy as np
from scipy.linalg import eigh, null_space
from threadpoolctl import threadpool_limits

from .backend import load_kernel
from .basis import a6_basis, alpha_subset, cluster_basis, cluster_pair_sources, compact_basis
from .model import Interaction, geometry
from .physconst import DEFAULT_PHYS_CONST
from .observables import one_body_charge_radius
from .symmetry import spatial_permutations
from . import spin_local

OVERLAP_TOLERANCE = 1e-8  # relative overlap eigenvalue tolerance of [eq:canonical-transform]


@dataclass(frozen=True)
class Level:
    """One intrinsic Ritz level in MeV and fm.

    Fields: system (deuteron, triton, alpha, n-alpha, a6); channel
    (0, 3S1, 1S0, S, P, 0+ [42]); h0_mev = hbar*omega0 in MeV; index
    (zero-based within each trap and channel); shapes (Gaussian widths
    supplied, each spin-local width carrying four internal components);
    rank (retained orthonormal states); energy_mev (Ritz level of
    CG_FewBody [eq:H]); matter_radius_fm (sqrt(<rho^2>/A)). The n-alpha
    and a6 rows add alpha_energy_mev (the trapped E_{4,alpha}) and
    relative_energy_mev ([eq:relative-level]). The nucleus solves set
    point_proton_radius_fm ([eq:point-proton]) and charge_radius_fm
    ([eq:charge]).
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


def permutation_lists(particles,widths):
    """Return the ket permutation lists and entry weights of the SU(4) kernel.

    Ket shape j owns the entries offsets[j]..offsets[j+1]-1 of the kernel
    buffers; entries[t] is the flattened index j*nperm + p into the
    rotated (shape, permutation) arrays and ket_weights[t] is the weight
    of that entry (identity permutation first: the unrotated bra).
    CG_FewBody [eq:valence-exchange]: at A=6 shapes invariant under the
    valence exchange tau=(5 6) give the same rotated ket for p and tau p
    with equal weights; one representative is kept with the summed
    weight. All other shapes keep every permutation.
    Index letters follow the kernel: j is a ket shape, p a permutation
    of spatial_permutations, t a stored entry.
    """
    labels, weights = spatial_permutations(particles)
    count, nperm = len(widths), len(labels)
    offsets = np.arange(count+1)*nperm
    entries = np.arange(count*nperm)
    ket_weights = np.tile(weights, count)
    if particles != 6:
        return offsets.astype(np.intc), entries, ket_weights
    jacobi, _ = geometry(particles)
    transforms = jacobi.T @ jacobi[labels]
    index = {tuple(row): p for p, row in enumerate(labels)}
    tau = np.arange(6)
    tau[[4,5]] = tau[[5,4]]
    # Pair p with tau*p (left composition, images swapped). A transversal
    # orders the preimages of 4 and 5, so the identity stays first.
    inverse = np.argsort(labels,axis=1)
    reps = np.flatnonzero(inverse[:,4] < inverse[:,5])
    partners = np.array([index[tuple(tau[labels[p]])] for p in reps])
    exchange = transforms[index[tuple(tau)]]
    scale = np.maximum(np.abs(widths).max(axis=(1,2)), 1e-300)
    invariant = np.all(
        np.abs(exchange[None] @ widths @ exchange.T[None] - widths)
        <= 1e-12*scale[:,None,None], axis=(1,2))
    if not invariant.any():
        return offsets.astype(np.intc), entries, ket_weights
    counts = np.where(invariant, len(reps), nperm)
    take = np.arange(nperm)[None,:] < counts[:,None]
    reps_padded = np.concatenate((reps, partners))
    rep_weights = np.concatenate((weights[reps]+weights[partners],
                                  np.zeros(nperm-len(reps))))
    lists = np.where(invariant[:,None], reps_padded[None,:],
                     np.arange(nperm)[None,:])
    shape_ids = np.repeat(np.arange(count), nperm)[take.ravel()]
    entries = shape_ids*nperm + lists[take]
    roster = np.where(invariant[:,None], rep_weights[None,:], weights[None,:])
    ket_weights = roster[take]
    offsets = np.concatenate(([0], np.cumsum(counts)))
    return offsets.astype(np.intc), entries, ket_weights


def spatial_matrices(particles,basis,force,*,reduce_permutations=True):
    """Return the eight (n, n) kernel slots of the SU(4) path.

    basis is (widths[n,d,d], directions[n,d]) with d=A-1, widths B in
    fm^-2 and directions v of the L=1 primitive v^T X_z ([eq:primitive]).
    Returns data[k] for k = 4*ell + slot:
      0 overlap N, 1 T/K, 2 V/g, 3 rho^2   (L=0)
      4 overlap N, 5 T/K, 6 V/g, 7 rho^2   (L=1, A=5 only)
    Entry data[k, i, j] (k = slot, i = bra shape, j = ket shape) sums
    the permutation weights of the rotated ket (j, p) against the
    unpermuted bra i; every slot includes the overlap
    N, T/K and V/g are factored as in [eq:scalar] and [eq:linear], and
    rho^2 is [eq:H]. The (2*pi)^(3d/2) prefactor is dropped; physical
    units are restored in spatial_operators. g is the scalar pair
    strength for either force ([eq:local-force], [eq:separable-force]).
    With reduce_permutations (A=6) the ket permutation lists of
    permutation_lists are passed to the kernel ([eq:valence-exchange]).
    """
    jacobi, pairs = geometry(particles)
    widths, directions = basis
    labels, weights = spatial_permutations(particles)
    transforms = jacobi.T @ jacobi[labels]
    # transforms[p] = J P_p^T J^T = O_p^T of [eq:permutation-action]:
    # rotated holds the ket rotations O_p^T B O_p with directions O_p^T v.
    rotated = transforms[None] @ widths[:,None] @ transforms.swapaxes(1,2)[None]
    vectors = (transforms[None] @ directions[:,None,:,None])[...,0]
    count, d = len(widths), particles-1
    if reduce_permutations:
        offsets, entries, ket_weights = permutation_lists(particles, widths)
    else:
        offsets = (np.arange(count+1)*len(labels)).astype(np.intc)
        entries = np.arange(count*len(labels))
        ket_weights = np.tile(weights, count)
    rotated = rotated.reshape(count*len(labels), d, d)[entries]
    vectors = vectors.reshape(count*len(labels), d)[entries]
    # Each frame is a d x d matrix whose last row is n_ij^T; the earlier
    # rows span its orthogonal complement for the projection in [eq:pair].
    frames = np.stack([np.concatenate((null_space(n[None]).T,n[None])) for n in pairs])
    result = np.empty((count,count,8))
    # Ket entry weights are already summed over identified permutations.
    load_kernel()(d,count,offsets,np.ascontiguousarray(rotated),
                  np.ascontiguousarray(vectors),np.ascontiguousarray(ket_weights),
                  np.ascontiguousarray(frames),force.range_fm,
                  int(force.kind=="separable"),result)
    return np.moveaxis(result,-1,0)


def canonical_matrices(norm, operands, overlap_tolerance, *, diagonal_floor=0.):
    """Transform every operand by C_N, with C_N.T @ norm @ C_N = I.

    CG_FewBody [eq:generalized-ritz], [eq:canonical-transform],
    [eq:ritz]: drop near-zero projected norms
    (diag <= max(diagonal_floor, 1e-15*max(diag))), form the
    unit-diagonal overlap D @ norm @ D with D_ii = 1/sqrt(N_ii), keep
    its eigenvalues s > overlap_tolerance*s_max, and return transform.T @ m @
    transform for every operand with
    C_N = D @ U[:, keep] @ diag(1/sqrt(s[keep])). Operands are indexed
    by shape; the outputs are (rank, rank) real symmetric operators
    indexed by the retained state.
    """
    diag = np.diag(norm)
    ids = np.flatnonzero(diag>max(diagonal_floor,np.max(diag)*1e-15))
    if not len(ids):
        raise ArithmeticError("The projected basis is empty")
    subset = np.ix_(ids,ids)
    scale = 1/np.sqrt(diag[ids])
    normalized = scale[:,None]*norm[subset]*scale
    s,u = eigh(normalized,driver="evd")
    keep = s>s[-1]*overlap_tolerance
    transform = scale[:,None]*u[:,keep]/np.sqrt(s[keep])
    result = tuple(transform.T@m[subset]@transform for m in operands)
    return tuple((m+m.T)/2 for m in result)


def spatial_operators(data,ell,force,overlap_tolerance,*,primitive_widths=None,
                      physconst=DEFAULT_PHYS_CONST):
    """Restore physical units and orthogonalize the selected L block.

    Selects slots 4*ell..4*ell+3 of spatial_matrices and restores the
    units of [eq:H]: T = K*(T/K) and V = strength*(V/g). With
    primitive_widths (A=6), the raw kernel norms are rescaled to unit
    primitive norms by det(2B)^(3/4) on each side
    (CG_FewBody [eq:primitive-norm]) before the 1e-8 diagonal floor
    discards Pauli-null projected states.
    """
    norm,kinetic,interaction,rho = data[4*ell:4*ell+4]
    operands = (physconst.K*kinetic,force.strength_mev*interaction,rho)
    floor = 0.
    if primitive_widths is not None:
        # Restore unit primitive norms before testing for Pauli-null states.
        # The raw kernel has dropped the common (2*pi)^(3d/2) factor.
        scale = np.linalg.det(2*primitive_widths)**.75
        norm = scale[:,None]*norm*scale
        operands = tuple(scale[:,None]*op*scale for op in operands)
        floor = 1e-8
    return canonical_matrices(norm,operands,overlap_tolerance,diagonal_floor=floor)


def spin_operators(particles,force,shapes,seed,overlap_tolerance,
                   physconst=DEFAULT_PHYS_CONST):
    """Orthogonalize the spin-local operators, with proton r^2 for the triton.

    The spin-local matrices are (4n, 4n), indexed by 4*width + internal
    component (spin_local.build_matrices). Units in X/R are restored
    with K/R^2 for T and R^2 for rho^2 and proton2 (CG_FewBody
    [eq:spin-units]); central and spin carry V_c and V_sigma of
    [eq:local-force]; proton2 is the triton insertion of
    [eq:point-proton].
    """
    widths = spin_local.trial_shapes(particles,force,shapes,seed,physconst)
    m = spin_local.build_matrices(particles,widths)
    r2 = force.range_fm**2
    potential = force.strength_mev*m["central"]+force.spin_mev*m["spin"]
    # The spin solver uses normalized primitives. Near-Pauli-null projected
    # states have cancellation error before the canonical scaling step.
    operators = (physconst.K/r2*m["T"],potential,r2*m["rho2"])
    if particles == 3:
        operators += (r2*m["proton2"],)  # Z=1
    return canonical_matrices(m["S"],operators,overlap_tolerance,diagonal_floor=2e-8)


def level_grid(operators,system,channel,particles,traps,count,shapes,
               physconst=DEFAULT_PHYS_CONST):
    """Yield levels from fixed orthonormal operators at each requested hbar*omega0.

    The Hamiltonian is T + V + h0^2/(2K) rho^2 (CG_FewBody [eq:H]); eigh
    gives the lowest count levels and eigenvectors c ([eq:ritz]). The
    matter radius is sqrt(<rho^2>/A). For the spin-local triton,
    operators[3] supplies the proton expectation ([eq:point-proton]);
    elsewhere p2 = r2 by symmetry; charge_radius_fm uses [eq:charge].
    """
    kinetic,potential,rho = operators[:3]
    rank = len(kinetic)
    if count>rank:
        raise ValueError(f"{count} levels requested but the retained rank is {rank}")
    for h0 in traps:
        # The retained trap changes only the coefficient of the intrinsic rho^2.
        h = kinetic+potential+h0*h0/(2*physconst.K)*rho
        # Solve the assembled dense Hamiltonian for the requested bottom levels.
        e,c = eigh(h,subset_by_index=(0,count-1))
        r2 = np.sum(c*(rho@c),axis=0)/particles  # <rho^2>/A [eq:H]
        # Spatial permutation symmetry (SU(4)), or T=0 (spin-local alpha),
        # equates the point-proton and matter mean squares; only the
        # spin-local triton carries the explicit insertion [eq:point-proton].
        p2 = np.sum(c*(operators[3]@c),axis=0) if len(operators)==4 else r2
        for i,(energy,radius_squared) in enumerate(zip(e,r2)):
            proton_radius = charge_radius = None
            if particles in (2,3,4):
                proton_radius = math.sqrt(max(0.,float(p2[i])))
                protons = 1 if particles in (2,3) else 2
                charge_radius = one_body_charge_radius(proton_radius,protons,particles-protons,physconst)  # [eq:charge]
            yield Level(system,channel,h0,i,shapes,rank,float(energy),
                        math.sqrt(max(0.,float(radius_squared))),
                        point_proton_radius_fm=proton_radius,charge_radius_fm=charge_radius)


def validate(traps, levels, overlap_tolerance):
    values=tuple(float(h) for h in traps)
    if not values or any(not math.isfinite(h) or h<0 for h in values):
        raise ValueError("Trap energies must be finite and nonnegative")
    if levels<1 or not 0<overlap_tolerance<1:
        raise ValueError("Use a positive level count and an overlap tolerance between zero and one")
    return values


@threadpool_limits.wrap(limits=1,user_api="blas")
def solve_nucleus(particles, traps=(0.,), force=Interaction(), shapes=None,
                  levels=1, overlap_tolerance=OVERLAP_TOLERANCE, seed=None,
                  physconst=DEFAULT_PHYS_CONST):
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
    traps = validate(traps,levels,overlap_tolerance)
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
                basis=compact_basis(2,shapes,seed,central,physconst)
                ops=spatial_operators(spatial_matrices(2,basis,central),0,central,overlap_tolerance,physconst=physconst)
                result.extend(level_grid(ops,"deuteron",channel,2,traps,levels,shapes,physconst))
            return sorted(result,key=lambda x:(x.h0_mev,x.channel!="3S1",x.index))
        basis=compact_basis(2,shapes,seed,force,physconst)
        ops=spatial_operators(spatial_matrices(2,basis,force),0,force,overlap_tolerance,physconst=physconst)
        return list(level_grid(ops,"deuteron","0",2,traps,levels,shapes,physconst))
    if spin:
        ops=spin_operators(particles,force,shapes,seed,overlap_tolerance,physconst)
    else:
        basis=compact_basis(particles,shapes,seed,force,physconst)
        ops=spatial_operators(spatial_matrices(particles,basis,force),0,force,overlap_tolerance,physconst=physconst)
    return list(level_grid(ops,"triton" if particles==3 else "alpha","0",
                           particles,traps,levels,shapes,physconst))


def cluster_core(traps,force,alpha_shapes,core_shapes,overlap_tolerance,*,include_trap_widths=False,
                 physconst=DEFAULT_PHYS_CONST):
    """Select alpha widths for cluster products and solve alpha on the larger basis.

    The alpha reference is the ground level E_{4,alpha}(h0) of the full
    alpha basis in the same trap ([eq:relative-level]). With
    include_trap_widths (A=6), oscillator-matched alpha shapes
    B = (h0/K) I are appended for each distinct trap ([eq:six-free]);
    the returned widths are the alpha_subset selected by variational
    energy gain.
    """
    alpha_basis = compact_basis(4,alpha_shapes,817,force,physconst)
    if include_trap_widths:
        widths, directions = alpha_basis
        h0 = np.unique(traps)
        trap_widths = h0[:,None,None]/physconst.K*np.eye(3)
        alpha_basis = (np.concatenate((widths,trap_widths)),
                       np.concatenate((directions,np.repeat(directions[:1],len(h0),axis=0))))
    alpha_data = spatial_matrices(4,alpha_basis,force)
    alpha_ops = spatial_operators(alpha_data,0,force,overlap_tolerance,physconst=physconst)
    grounds = {x.h0_mev:x.energy_mev for x in
               level_grid(alpha_ops,"alpha","0",4,traps,1,len(alpha_basis[0]),physconst)}
    return alpha_basis[0][alpha_subset(alpha_data,core_shapes,force,physconst=physconst)], grounds


def with_alpha_threshold(level, alpha_ground):
    """Use the alpha ground energy at the same hbar*omega0 as this level.

    CG_FewBody [eq:relative-level]: E_6 or E_5 minus E_{4,alpha}(h0).
    """
    threshold = alpha_ground[level.h0_mev]
    return replace(level,alpha_energy_mev=threshold,relative_energy_mev=level.energy_mev-threshold)


@threadpool_limits.wrap(limits=1,user_api="blas")
def solve_nalpha(traps=(.25,.35,.5,1.), force=Interaction(), channel="both", levels=1,
                 overlap_tolerance=OVERLAP_TOLERANCE, alpha_shapes=620, core_shapes=28, compact_shapes=800,
                 relative_widths=26, seed=991, physconst=DEFAULT_PHYS_CONST):
    """Return SU(4) S/P levels for positive hbar*omega0 values in MeV.

    The relative energy subtracts the four-body alpha ground energy in
    the same trap ([eq:relative-level]); its spectrum uses a larger
    alpha basis than the core shapes selected for the cluster products.
    The five-body basis concatenates block-diagonal cluster products
    diag(B_alpha, h_j/K) with directions along x_4 ([eq:cluster-primitive],
    h_j grid from the trap range), pair-deformed sources from [eq:pair],
    and compact shapes. Channels S and P select the L=0 and L=1 slot
    groups of spatial_matrices.
    """
    traps = validate(traps,levels,overlap_tolerance)
    if any(h==0 for h in traps):
        raise ValueError("The n-alpha spectrum requires a positive trap energy")
    if force.kind=="spin-local":
        raise ValueError("The n-alpha symmetry projection requires the SU(4) force")
    if channel not in ("S","P","both"):
        raise ValueError("Use channel S, P, or both")
    if min(alpha_shapes,core_shapes,compact_shapes,relative_widths)<1 or core_shapes>alpha_shapes:
        raise ValueError("Use positive shape counts and core_shapes <= alpha_shapes")
    core, alpha_ground = cluster_core(traps,force,alpha_shapes,core_shapes,overlap_tolerance,physconst=physconst)
    # h_j grid of [eq:cluster-primitive] (trial widths h_j/K, not the trap):
    # cluster products diag(B_alpha, h_j/K) with directions along x_4.
    relative=cluster_basis(core,np.geomspace(min(.005,min(traps)/5),max(60.,2*max(traps)),
                                             relative_widths),physconst)
    # Pair-deformed sources from [eq:pair] (separable Schur complement or
    # local width shift by 4/R^2), then compact correlated Gaussians.
    deformed=cluster_pair_sources(core[:8],(.1,.35,.9,1.8,3.5,7.,14.,26.,48.),force,physconst)
    compact=compact_basis(5,compact_shapes,seed,force,physconst)
    basis=tuple(np.concatenate(part) for part in zip(relative,deformed,compact))
    data=spatial_matrices(5,basis,force)
    result=[]
    for name in ("S","P") if channel=="both" else (channel,):
        ops=spatial_operators(data,int(name=="P"),force,overlap_tolerance,physconst=physconst)
        for x in level_grid(ops,"n-alpha",name,5,traps,levels,len(basis[0]),physconst):
            result.append(with_alpha_threshold(x,alpha_ground))
    return sorted(result,key=lambda x:(x.h0_mev,x.channel=="P",x.index))


@threadpool_limits.wrap(limits=1,user_api="blas")
def solve_a6(traps=(.5,1.,2.,4.), force=Interaction(), levels=1, overlap_tolerance=OVERLAP_TOLERANCE,
             alpha_shapes=620, core_shapes=8, compact_shapes=200,
             relative_widths=5, seed=1669, physconst=DEFAULT_PHYS_CONST):
    """Return positive-trap A=6 L=0 [42] levels, referenced to the trapped alpha.

    Both SU(4) forces give common levels for the (S,T)=(0,1) and (1,0)
    partners. Trap arguments are hbar*omega0 values in MeV. The
    relative_widths count applies to each of the two cluster coordinates.
    The spatial projector uses the [42] weights of [eq:projector-42]
    and [eq:pair-incidence]; the basis combines selected alpha cores
    with valence-pair and alpha-valence relative widths ([eq:six-trap]),
    oscillator width-derivative seeds ([eq:six-free]) and compact
    shapes. primitive_widths sets unit primitive norms
    ([eq:primitive-norm]) before the Pauli-null diagonal floor.
    """
    traps = validate(traps,levels,overlap_tolerance)
    if any(h==0 for h in traps):
        raise ValueError("The A=6 trapped solver requires positive trap energies")
    if force.kind == "spin-local":
        raise ValueError("The A=6 [42] spatial projection requires an SU(4) force")
    if min(alpha_shapes,core_shapes,relative_widths)<1 or compact_shapes<0 or core_shapes>alpha_shapes:
        raise ValueError("Use positive core and width counts, core_shapes <= alpha_shapes, and compact_shapes >= 0")
    core, alpha_ground = cluster_core(traps,force,alpha_shapes,core_shapes,overlap_tolerance,
                                     include_trap_widths=True,physconst=physconst)
    basis = a6_basis(core,traps,relative_widths,compact_shapes,seed,force,physconst)
    data = spatial_matrices(6,basis,force)
    # [42] projection [eq:projector-42]; unit primitive norms for the
    # Pauli-null floor use basis[0] = widths B ([eq:primitive-norm]).
    ops = spatial_operators(data,0,force,overlap_tolerance,primitive_widths=basis[0],physconst=physconst)
    return [with_alpha_threshold(x,alpha_ground) for x in
            level_grid(ops,"a6","0+ [42]",6,traps,levels,len(basis[0]),physconst)]
