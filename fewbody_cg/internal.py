"""Spin and isospin coupling for the local L=0 triton and alpha solver.

The same two coupled-state columns describe either spin or isospin.
The four-component product basis orders spin first and isospin second.
"""
from functools import lru_cache
from itertools import combinations, permutations, product
from math import sqrt
import numpy as np

@lru_cache(None)
def geometry(A):
    """Return J, pair labels, pair vectors of norm sqrt(2), and their Gram matrix / 2.

    J is the (A-1, A) Helmert Jacobi transformation; pairs are
    combinations(range(A), 2) in lexicographic order; roots @ J.T has
    rows J(e_i - e_j) = sqrt(2) n_ij (CG_FewBody [eq:pair-direction]),
    and (roots @ roots.T) / 2 is their Gram matrix in Jacobi index space.
    """
    J = np.zeros((A-1,A))
    for k in range(1,A):
        J[k-1,:k] = 1/sqrt(k*(k+1))
        J[k-1,k] = -k/sqrt(k*(k+1))
    pairs = list(combinations(range(A), 2))
    roots = np.array([np.eye(A)[i]-np.eye(A)[j] for i,j in pairs])
    return J, pairs, roots@J.T, (roots@roots.T)/2


@lru_cache(None)
def spin_basis(A):
    """Columns are the pair-12 singlet and triplet coupled to S=1/2 or 0.

    CG_FewBody [eq:internal-basis]: the two columns are the pair-12
    singlet |s> and triplet |t> coupled to the remaining particles
    (S=1/2 for A=3, S=0 for A=4); the same table serves as the isospin
    basis. bits holds the (A-bit) words with 1 = spin up.
    """
    bits = list(product((0,1), repeat=A))  # 1 = spin up
    basis = np.zeros((len(bits),2))
    for n, word in enumerate(bits):
        i,j,k = word[:3]
        if A == 3:
            basis[n,0] = (i-j)*k/sqrt(2)
            basis[n,1] = ((2 if i==j else -1)/sqrt(6)) if sum(word)==2 else 0
        else:
            l = word[3]
            basis[n,0] = (i-j)*(k-l)/2
            if sum(word)==2:
                basis[n,1] = (1.0 if i==j else -0.5)/sqrt(3)
    return bits, basis


@lru_cache(None)
def spin_permutation(A, p):
    bits, basis = spin_basis(A)
    # U_p sends old label i to new label p[i].
    lookup = [bits.index(tuple(w[i] for i in p)) for w in bits]
    return basis.T@basis[lookup]


@lru_cache(None)
def sigmas(A):
    """Return each sigma_i dot sigma_j matrix via 2*P_ij^spin - I.

    CG_FewBody [eq:antisymmetrizer]: sigma_i.sigma_j = 2 P_ij^(sigma) - I,
    in the two-column coupled basis of spin_basis.
    """
    matrices = []
    for i,j in geometry(A)[1]:
        p = list(range(A))
        p[i],p[j] = p[j],p[i]
        matrices.append(2*spin_permutation(A,tuple(p))-np.eye(2))
    return np.array(matrices)


def parity(p):
    return (-1)**sum(p[i]>p[j] for i,j in combinations(range(len(p)), 2))


def all_permutations(A):
    """Yield the Jacobi rotation and the signed spin-isospin action for each permutation.

    CG_FewBody [eq:antisymmetrizer], [eq:permutation-action]: each item
    is (J P_p J^T, sgn(p) kron(U_sigma, U_tau)), with J@perm@J.T the
    Jacobi rotation O_p and the parity keeping the antisymmetrizer sign.
    """
    J = geometry(A)[0]
    for p in permutations(range(A)):
        perm = np.eye(A)[:,p]  # perm maps old coordinate i to new p[i]
        spin = spin_permutation(A,p)
        yield J@perm@J.T, parity(p)*np.kron(spin,spin)
