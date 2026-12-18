"""Local spin-dependent CG matrices from the four-internal-component solver.

Width matrices use dimensionless X/R in this module (CG_FewBody
[eq:spin-units]). The antisymmetrizer [eq:antisymmetrizer] acts on both
the spatial Gaussian and the four-component spin-isospin basis
[eq:internal-basis]. Matrix storage: each build_matrices result is a
(4n, 4n) array indexed by 4*width + internal component, the internal
component running over the columns of INTERNAL.
"""
from math import factorial
import numpy as np
from scipy.stats import qmc
from .internal import all_permutations,geometry,sigmas,spin_basis
from .model import seed_frequency
from .physconst import DEFAULT_PHYS_CONST

# Orthogonal change from the coupled spin ⊗ isospin basis to the internal
# combinations used by each Gaussian. Keep operator factors in this order.
# Rows of the product basis are 2*spin + isospin with spin and isospin
# columns [singlet, triplet] = [s, t]: |ss>, |st>, |ts>, |tt>. Column 0 is
# (|st> - |ts>)/sqrt(2), the antisymmetric internal state of
# CG_FewBody [eq:internal-basis]; columns 1..3 span its complement.
INTERNAL = np.array([[0,0,1,1],[1,1,0,0],[-1,1,0,0],[0,0,-1,1]])/np.sqrt(2)
MATRIX_KEYS = ('S','T','rho2','central','spin')


def inverse_determinant(matrix):
    """Return the inverse and determinant of a batch of 2x2 or 3x3 matrices.

    Cofactor formulas avoid the per-matrix LAPACK call overhead of
    numpy.linalg in the assembly loop. The last two axes are the matrix.
    """
    d = matrix.shape[-1]
    if d == 2:
        a,b,c,e = matrix[...,0,0],matrix[...,0,1],matrix[...,1,0],matrix[...,1,1]
        det = a*e-b*c
        inv = np.empty_like(matrix)
        inv[...,0,0] = e/det
        inv[...,0,1] = -b/det
        inv[...,1,0] = -c/det
        inv[...,1,1] = a/det
        return inv,det
    if d == 3:
        a,b,c = matrix[...,0,0],matrix[...,0,1],matrix[...,0,2]
        p,q,r = matrix[...,1,0],matrix[...,1,1],matrix[...,1,2]
        s,t,u = matrix[...,2,0],matrix[...,2,1],matrix[...,2,2]
        c00 = q*u-r*t
        c01 = r*s-p*u
        c02 = p*t-q*s
        c10 = c*t-b*u
        c11 = a*u-c*s
        c12 = b*s-a*t
        c20 = b*r-c*q
        c21 = c*p-a*r
        c22 = a*q-b*p
        det = a*c00+b*c01+c*c02
        inv = np.empty_like(matrix)
        inv[...,0,0] = c00/det
        inv[...,0,1] = c10/det
        inv[...,0,2] = c20/det
        inv[...,1,0] = c01/det
        inv[...,1,1] = c11/det
        inv[...,1,2] = c21/det
        inv[...,2,0] = c02/det
        inv[...,2,1] = c12/det
        inv[...,2,2] = c22/det
        return inv,det
    raise ValueError("inverse_determinant supports 2x2 and 3x3 matrices")


def trial_shapes(A, force, count, seed, physconst=DEFAULT_PHYS_CONST):
    """Nested deterministic Sobol samples, plus exact reference and radial/pair shapes.

    Widths are dimensionless X/R matrices (CG_FewBody [eq:spin-units]);
    the reference scale is q_ref = R^2 h_ref/K with h_ref from
    [eq:spherical-energy]. Prescribed shapes: 8 isotropic scalings and 24
    pair-deformed shapes (fac, rel) that span the radial pair response;
    the Sobol families add isotropic or tree-rotated widths, two pair
    directions, or general pair sums.
    """
    d = A-1
    _, pairs, roots, _ = geometry(A)
    unit = roots/np.sqrt(2)
    I = np.eye(d)
    qref = force.range_fm**2 * seed_frequency(A,0,force,physconst)/physconst.K
    shapes = [qref*I]
    for scale in (.12,.28,.5,.76,1.22,1.7,2.7,4.5):
        shapes.append(qref*scale*I)
    # At fixed spectator width these span the radial pair response to V|0>.
    for fac in (.55,1.,1.65):
        for rel in (.26,.52,.79,1.19,1.52,2.05,3.1,5.0):
            shapes.append(qref*fac*(I + (rel-1)*np.outer(unit[0],unit[0])))
    streams = qmc.Sobol(1+len(pairs)+d, scramble=True, seed=seed)
    points = streams.random_base2(int(np.ceil(np.log2(max(count,2)))))
    directions = np.einsum('pi,pj->pij', unit,unit)
    htree = I.copy()
    if A==4:
        htree = np.array([unit[0],unit[-1],(geometry(A)[0]@np.array([1,1,-1,-1]))/2])
    for k,u in enumerate(points):
        if len(shapes)>=count:
            break
        kind = k%6
        if kind in (0,1):
            widths = qref*np.exp(np.log(.07)+u[-d:]*np.log(5.5/.07))
            if k%2:
                widths = np.sort(widths)[::-1]
            tree = htree if kind==1 else I
            B = (tree.T*widths)@tree
        elif kind in (2,3):
            # Along two pair directions, sharing a particle or disjoint in the alpha.
            base = qref*np.exp(np.log(.09)+u[0]*np.log(2.3/.09))
            second = -1 if kind==3 and A==4 else 1
            coeff = qref*np.exp(np.log(.055)+u[1:3]*np.log(5.0/.055))
            B = base*I + coeff[0]*directions[0]+coeff[1]*directions[second]
        else:
            base = qref*np.exp(np.log(.04)+u[0]*np.log(1.2/.04))
            coeff = qref*np.exp(np.log(.009)+u[1:1+len(pairs)]*np.log(3.8/.009))
            B = base*I + np.einsum('p,pij->ij',coeff,directions)
        shapes.append(B)
    return np.array(shapes[:count])


def build_matrices(A, shapes, chunk=1800):
    """Return projected (4*n,4*n) matrices for n Gaussian widths.

    Storage: row and column indices run over 4*width + internal component,
    the component ordering the columns of INTERNAL. Entries are
    dimensionless integrals in X/R units (CG_FewBody [eq:spin-units]).
    Keys: 'S' overlap (normalized primitives, [eq:primitive-norm], times
    the antisymmetrizer [eq:antisymmetrizer]); 'T' = T/K; 'rho2' = rho^2
    (both [eq:scalar] in X/R units); 'central' = sum over pairs of the
    local factor exp(-r_ij^2/R^2); 'spin' = the same factor times
    sigma_i.sigma_j ([eq:local-force]); 'proton2' for the triton is the
    proton radius insertion of [eq:point-proton]. The pair factors follow
    [eq:local-pair] for the identity widths edges = roots outer roots.
    Index letters: i, j are shapes (pairs from np.tril_indices); each
    permutation contributes a (4, 4) internal block; the pair axis of
    edges, f and spinP runs over the npair pairs.
    """
    d = A-1
    jacobi, _, roots, _ = geometry(A)
    edges = np.einsum('pi,pj->pij',roots,roots).reshape(len(roots),d*d)
    n = len(shapes)
    dets = np.linalg.det(shapes)
    squares = shapes@shapes
    traces = np.trace(shapes,axis1=1,axis2=2)
    left,right = np.tril_indices(n)
    triton = A == 3
    keys = MATRIX_KEYS + (('proton2',) if triton else ())
    if triton:
        # The T=1/2, T_z basis here has one 0 (proton) and two 1s (neutrons).
        words, isospin = spin_basis(A)
        proton_operators = [
            np.kron(np.eye(2), isospin.T @
                    ((1-np.asarray(words)[:,i,None])*isospin))
            for i in range(A)
        ]
        proton_weights = np.einsum('ip,jp->pij',jacobi,jacobi).reshape(A,d*d)
    mats = {key:np.zeros((n,4,n,4)) for key in keys}
    kernels = []
    # Precompute ket rotations and internal operator products O_int P.
    # all_permutations includes the permutation sign in P.
    for O, P in all_permutations(A):
        spins = [INTERNAL.T@(np.kron(s,np.eye(2))@P)@INTERNAL for s in sigmas(A)]
        protons = [INTERNAL.T@p@P@INTERNAL for p in proton_operators] if triton else []
        kernels.append((O@shapes@O.T, (INTERNAL.T@P@INTERNAL).reshape(16),
                        np.array(spins).reshape(len(roots),16),np.asarray(protons).reshape(-1,16)))
    for start in range(0,len(left),chunk):
        i,j = left[start:start+chunk],right[start:start+chunk]
        left_shapes = shapes[i]
        # CG_FewBody [eq:primitive-norm], [eq:antisymmetrizer]: normalized
        # primitive overlap det(2B_i)^(3/4) det(2B_j)^(3/4) divided by A!,
        # the factorial dividing the signed permutation sum. Chunking
        # bounds the temporary bra-ket arrays of the (width, component) blocks.
        pref = (2**d*np.sqrt(dets[i]*dets[j]))**1.5/factorial(A)
        blocks = {key:np.zeros((len(i),16)) for key in keys}
        for rotated, P, spinP, protonP in kernels:
            total = left_shapes+rotated[j]
            inv,det = inverse_determinant(total)
            ov = pref/det**1.5
            trinv = np.trace(inv,axis1=1,axis2=2)
            # CG_FewBody [eq:scalar] in X/R units: t = 3/2 tr(B_i C B_j).
            mom = 1.5*(traces[i]-np.einsum('nij,nji->n',squares[i],inv))
            # CG_FewBody [eq:local-pair]: determinant lemma for the pair
            # multiplier B_i + B_j + 4 n n^T/R^2, with 2*edges = 4 n n^T/R^2
            # in the roots = sqrt(2) n convention.
            f = ov[:,None]*(1+2*inv.reshape(-1,d*d)@edges.T)**(-1.5)
            blocks['S'] += ov[:,None]*P
            blocks['T'] += (ov*mom)[:,None]*P
            blocks['rho2'] += (3*ov*trinv)[:,None]*P
            blocks['central'] += f.sum(axis=1)[:,None]*P
            blocks['spin'] += f@spinP
            if triton:
                # CG_FewBody [eq:point-proton]: 3 (J e_i)^T C (J e_i).
                distances = 3*inv.reshape(-1,d*d)@proton_weights.T
                blocks['proton2'] += (ov[:,None]*distances)@protonP
        for key in keys:
            b = blocks[key].reshape(-1,4,4)
            mats[key][i,:,j,:] = b
            mats[key][j,:,i,:] = b.transpose(0,2,1)
    # Average the mirrored off-diagonal blocks and reshape to (4n, 4n).
    return {key:0.5*(v.reshape(4*n,4*n)+v.reshape(4*n,4*n).T) for key,v in mats.items()}

