"""Unprojected trial Gaussians for the SU(4) solver.

Builders return (widths, directions) with shapes (n,d,d) and (n,d),
d=A-1: widths B are in fm^-2 in exp[-tr(X.T @ B @ X)/2] and the
direction v defines the L=1 polynomial v.T @ X_z (CG_FewBody
[eq:primitive]). Scalar kernels use only B; rows of directions are
ignored for L=0. Pair vectors from model.geometry have norm sqrt(2)
(edges = pairs*sqrt(2) below), so a pair weight w in the unit-vector
convention n_ij = edge/sqrt(2) enters as 2*w*n_ij n_ij^T
([eq:alpha-pair-product]). Axis conventions: the first axis indexes
shapes; pair-projector arrays carry the npair pairs on one axis;
particles enter only through the pair directions n_ij.
"""
from itertools import combinations
import numpy as np
from scipy.linalg import eigh
from .model import geometry, seed_frequency
from .physconst import DEFAULT_PHYS_CONST

def compact_basis(particles, n, seed, force, physconst=DEFAULT_PHYS_CONST):
    """Build a reproducible sequence of oscillator, pair and sampled widths.

    The scalar alpha starts with one isotropic width and eight prescribed
    pair deformations. Larger counts with the same force and seed extend
    the sequence of primitive width matrices. For the two-body deuteron
    the sampled shapes are isotropic log-uniform widths.
    CG_FewBody [eq:spherical-energy]: reference width of the first shape;
    [eq:alpha-pair-deformation]: the eight pair deformations;
    [eq:alpha-pair-product]: sampled pair weights (table in
    Sec. alpha-basis; A=2 isotropic 2*e^u on [-5.5,-0.45]);
    [eq:alpha-basis-function]: projected primitive per shape.
    """
    jacobi, pairs = geometry(particles)
    # edges are the physical pair vectors in Jacobi index space. They
    # have norm sqrt(2), so the sampled w below contributes 2*w*n*n.T
    # in the unit-direction convention used in the note.
    edges = pairs*np.sqrt(2)
    d = particles-1
    identity = np.eye(d)
    shapes = []
    directions = []

    def add(shape, direction=jacobi[-1]):
        shapes.append(shape)
        directions.append(direction)

    # Include compact width scales for both n-alpha sectors. The solver
    # applies the L polynomial and the Pauli projector during assembly.
    sectors = (1, 0) if particles == 5 else (0,)
    for ell in sectors:
        width = seed_frequency(particles,ell,force,physconst)/physconst.K
        reference = identity*width
        add(reference)
        if particles == 5 and ell == 0:
            r = jacobi[-1]/np.linalg.norm(jacobi[-1])
            for offset in (-0.002, 0.002, -0.008, 0.008):
                add(reference + offset*np.outer(r, r))
        # Interpolate one pair width toward 4/R^2 and keep the spectators
        # at the reference width. For an isotropic reference the separable
        # projector gives the endpoint, up to the amplitude. Symmetrization
        # later averages this deformation over the equivalent pairs.
        for fraction in np.geomspace(.03, 1, 8):
            deformation = fraction*(4/force.range_fm**2 - width)
            add(reference + deformation*np.outer(pairs[0],pairs[0]))
            if ell == 1:
                add(reference + deformation*np.outer(pairs[0],pairs[0]), jacobi[0])

    rng = np.random.default_rng(seed)
    last = jacobi[-1]/np.linalg.norm(jacobi[-1])
    along_cluster = np.outer(last,last)
    for i in range(n-len(shapes)):
        if particles == 5 and i % 5 == 0:
            core = rng.uniform(.18, .80)*(identity - along_cluster)
            rel = rng.lognormal(np.log(.23), .85)*along_cluster
            w = np.exp(rng.uniform(-6., -1., 6))
            core_edges = edges[[0, 1, 2, 4, 5, 7]]
            add(core + rel + core_edges.T@(w[:, None]*core_edges))
        elif i % 3 == 0 or particles == 2:
            # All pairs contribute, with independent log-uniform weights.
            w = np.exp(rng.uniform(-5.5, -.45, len(edges)))
            add(edges.T@(w[:,None]*edges))
        else:
            # A positive isotropic baseline permits a subset of pair directions.
            base = rng.uniform(.10, .67)*identity
            indices = rng.choice(len(edges), size=rng.integers(2,len(edges)+1), replace=False)
            active = edges[indices]
            w = np.exp(rng.uniform(-4.5, -.75, len(indices)))
            direction = jacobi[-1] if i % 2 == 0 else jacobi[rng.integers(particles)]
            add(base + active.T@(w[:,None]*active), direction)
    return np.asarray(shapes),np.asarray(directions)


def cluster_basis(alpha_widths, h_grid, physconst=DEFAULT_PHYS_CONST):
    """Form the product of alpha widths and last-Jacobi widths h_grid/K.

    Block-diagonal widths diag(B_alpha, h_j/K) and directions along x_4
    (CG_FewBody [eq:cluster-primitive]); x_4 = -sqrt(4/5)(R_alpha-r_n) is
    the last Jacobi row. The h_grid values are trial-width parameters in
    MeV, independent of the retained trap h0.
    """
    jacobi, _ = geometry(5)
    basis = np.zeros((len(alpha_widths)*len(h_grid),4,4))
    basis[:, :3, :3] = np.repeat(alpha_widths, len(h_grid), axis=0)
    basis[:, 3, 3] = np.tile(np.asarray(h_grid)/physconst.K,len(alpha_widths))
    return basis,np.repeat(jacobi[-1,None], len(basis), axis=0)


def cluster_pair_sources(alpha_widths, h_grid, force, physconst=DEFAULT_PHYS_CONST):
    """Widths induced by one pair interaction between the core and the neutron.

    Applies the pair projection of [eq:pair] to the cluster products:
    the local force shifts the width by (4/R^2) n n^T, the separable force
    returns the spectator Schur complement B' and shifted direction v'
    with the pair normal n between the core and the neutron.
    """
    widths, directions = cluster_basis(alpha_widths, h_grid, physconst)
    jacobi, _ = geometry(5)
    normal = (jacobi[0]-jacobi[-1])/np.sqrt(2)
    along_pair = np.outer(normal, normal)
    form_width = 4/force.range_fm**2
    if force.kind == "local":
        return widths+form_width*along_pair, directions
    # Integrating the separable form factor changes the spectator width by
    # a Schur complement and shifts the linear direction by the pair mean.
    # The overall amplitude is free in a trial basis.
    spectators = np.eye(4)-along_pair
    along = widths @ normal
    inverse_q = 1/(along @ normal + form_width)
    mixed = along @ spectators
    projected = spectators @ widths @ spectators + form_width*along_pair
    projected -= inverse_q[:,None,None]*mixed[:,:,None]*mixed[:,None,:]
    new_directions = directions @ spectators
    new_directions -= (inverse_q*(directions @ normal))[:,None]*mixed
    return projected,new_directions


def alpha_subset(data, n, force, h_samples=(0., 6., 12.), physconst=DEFAULT_PHYS_CONST):
    """Greedily select alpha shapes for cluster products at reference traps.

    Each candidate is orthogonalized to the selected span. Score it by
    how far it lowers the current ground state in a two-state Ritz solve,
    summing gains across h_samples. H(h) = K T + g V + h^2 rho^2/(2K) is
    CG_FewBody [eq:H] in the primitive basis; the two-state gain is
    (splitting - gap)/2 with splitting = hypot(gap, 2|coupling|).
    """
    norm, kinetic, potential, rho = data[:4]
    scale = 1/np.sqrt(np.diag(norm))
    overlap = scale[:, None]*norm*scale
    K = physconst.K
    hamiltonians = np.stack([scale[:,None]*(K*kinetic+force.strength_mev*potential+h*h*rho/(2*K))*scale
                             for h in h_samples])
    selected = [0]
    while len(selected)<n:
        remaining = np.setdiff1d(np.arange(len(norm)),selected)
        idx = np.ix_(selected,selected)
        inv = np.linalg.inv(overlap[idx])
        a = overlap[np.ix_(selected,remaining)]
        along = inv@a
        # Residual norm after subtracting the projection onto the current span.
        new_norms = np.diag(overlap)[remaining] - np.sum(a*along,axis=0)
        keep = new_norms>1e-9
        remaining, along, new_norms = remaining[keep],along[:,keep],new_norms[keep]
        if not len(remaining):
            break
        score = np.zeros(len(remaining))
        for ham in hamiltonians:
            e, v = eigh(ham[idx],overlap[idx],subset_by_index=[0,0])
            # Coupling to the residual candidate is proportional to H-E*S.
            couplings = v[:,0]@(ham[np.ix_(selected,remaining)] - e[0]*overlap[np.ix_(selected,remaining)])
            diagonal = (ham[remaining,remaining] - 2*np.sum(along*ham[np.ix_(selected,remaining)],axis=0)
                        + np.sum(along*(ham[idx]@along),axis=0))/new_norms
            coupling_sq = couplings**2/new_norms
            gap = diagonal-e[0]
            splitting = np.hypot(gap,2*np.sqrt(coupling_sq))
            gain = (splitting-gap)*.5
            above = gap > 0
            # Rationalize the gain for an excited candidate to avoid cancellation.
            gain[above] = 2*coupling_sq[above]/(splitting[above]+gap[above])
            score += gain
        selected.append(remaining[np.argmax(score)])
    return np.array(selected)


def a6_basis(alpha_widths, traps, relative_widths, compact_shapes, seed, force, physconst=DEFAULT_PHYS_CONST):
    """L=0 CG shapes for alpha+NN, including exchange- and pair-deformed widths.

    Widths are block-diagonal in the core and the two relative
    coordinates of CG_FewBody [eq:six-trap]; the two oscillator seed
    shapes per trap approximate the width derivative of [eq:six-free];
    family 0 compact shapes apply the pair projection of [eq:pair].
    Directions are unused for L=0 (returned as zeros).
    """
    jacobi, pairs = geometry(6)
    # CG_FewBody [eq:six-trap]: unit directions for (r_5-r_6)/sqrt(2) and
    # sqrt(4/3)*(R_56-R_alpha), orthogonal to each other and to the three
    # core Jacobi rows.
    nv = (jacobi[4]-jacobi[5])/np.sqrt(2)
    nc = np.sqrt(4/3)*(jacobi[4:].mean(axis=0)-jacobi[:4].mean(axis=0))
    valence_pair = np.outer(nv,nv)
    core_pair = np.outer(nc,nc)
    # Independent widths resolve the pair size and its distance from the core.
    # Frequencies are only width parameters here.
    grid = np.geomspace(min(.2,min(traps)/2),max(56.,2*max(traps)),relative_widths)/physconst.K
    shapes = []
    identity = np.eye(5)
    for h0 in sorted(set(traps)):
        # After [42] projection the HO vacuum vanishes. The leading
        # width derivative is a scalar quadratic in the intrinsic N=2
        # shell. The two nearby widths approximate that derivative.
        for shift in (-.03,.03):
            shapes.append(h0/physconst.K*(identity+shift*valence_pair))

    cores = np.zeros((len(alpha_widths),5,5))
    cores[:, :3,:3] = alpha_widths
    for core in cores:
        for cluster_width in grid:
            for valence_width in grid:
                shapes.append(core+cluster_width*core_pair+valence_width*valence_pair)

    rng = np.random.default_rng(seed)
    # Correlate all six particles. Matrix assembly supplies the [42]
    # projection on both cluster products and general compact primitives.
    pair_projectors = pairs[:,:,None]*pairs[:,None,:]
    form_width = 4/force.range_fm**2
    # Combinations are lexicographic, so these pairs join the first 4
    # nucleons with the last 2.
    intercluster = np.array([k for k,(i,j) in enumerate(combinations(range(6),2))
                             if i<4<=j])
    for index in range(compact_shapes):
        family = index % 4
        core = cores[rng.integers(len(cores))]
        scales = np.exp(rng.uniform(np.log(.12),np.log(1.45),size=2))
        clustered = core+scales[0]*core_pair+scales[1]*valence_pair
        if family == 0:
            # One application of the pair force generates a core-valence correlation.
            k = rng.choice(intercluster)
            toward = pairs[k]
            along = pair_projectors[k]
            normal = identity-along
            mixed = normal @ clustered @ toward
            if force.kind=="separable":
                denom = form_width+toward@clustered@toward
                shape = normal@clustered@normal+form_width*along-np.outer(mixed,mixed)/denom
            else:
                shape = clustered+form_width*along
        elif family == 1:
            active = rng.choice(intercluster,size=rng.integers(1,5),replace=False)
            shape = clustered+np.einsum("p,pij->ij",rng.uniform(.03,.75,len(active)),
                                         pair_projectors[active])
        elif family == 2:
            edges = np.exp(rng.uniform(-5.6,-.25,len(pairs)))
            shape = np.einsum("p,pij->ij",edges,pair_projectors)
        else:
            base = rng.uniform(.08,.75)*identity
            edges = np.exp(rng.uniform(-5.5,-.6,len(pairs)))
            shape = base+np.einsum("p,pij->ij",edges,pair_projectors)
        shapes.append(shape)

    widths = np.asarray(shapes)
    # L=0 uses no vector polynomial. The scalar backend ignores these rows.
    return widths,np.zeros((len(widths),5))
