"""Spatial permutation projectors for the SU(4) solver."""
from functools import cache
from itertools import permutations
import math

import numpy as np


@cache
def spatial_permutations(particles):
    """Return the permutation labels and weights in the group-algebra projector.

    labels[p, i] is the image of particle i in the p-th permutation
    (zero-based, identity first); weights[p] multiplies U_p^(x) in the
    spatial projector sum. solver.spatial_matrices forms the rotations
    transforms[p] = J P_p^T J^T = O_p^T from labels; the weights are
    invariant under p -> p^-1, so the inverse convention is immaterial
    (CG_FewBody [eq:permutation-action]).
    A=2,3,4 use the uniform weights 1/A! ([eq:alpha-basis-function]);
    at A=2 this pairs the symmetric space with (S,T)=(1,0) and (0,1).
    A=5 retains the core-symmetric line of [41] ([eq:projector-41]);
    A=6 the S4 x S2 invariant line of [42] ([eq:projector-42],
    [eq:pair-incidence]).
    """
    if particles not in (2,3,4,5,6):
        raise ValueError("The spatial solver supports A=2,3,4,5,6")
    labels = np.array(list(permutations(range(particles))))
    if particles == 5:
        # CG_FewBody [eq:projector-41]: S_4 - S_5 selects [41] from the
        # space symmetric on the alpha core.
        weights = (5.*(labels[:,-1]==4)-1.)/len(labels)
    elif particles == 6:
        # CG_FewBody [eq:projector-42]: for the valence pair b0={4,5} the
        # intersection |b0 ∩ p(b0)| selects w_p = 15 Pi[b0,p(b0)]/720,
        # i.e. (1.5, -2.25, 9)/6! for overlaps 0, 1, 2, where Pi removes
        # the [6] and [51] incidence components [eq:pair-incidence].
        overlap = np.sum(labels[:,4:]>=4,axis=1)
        weights = np.array([1.5,-2.25,9.])[overlap]/math.factorial(6)
    else:
        weights = np.full(len(labels),1./len(labels))
    labels.setflags(write=False)
    weights.setflags(write=False)
    return labels, weights
