"""Spatial permutation projectors for the SU(4) solver."""
from functools import cache
from itertools import permutations
import math

import numpy as np


@cache
def spatial_permutations(particles):
    """Return the permutation labels and weights in the group-algebra projector.

    The first row of labels is the identity and all labels are zero-based.
    The A=2,3,4 weights symmetrize space to pair with the antisymmetric
    internal state; at A=2 this pairs the symmetric space with the
    (S,T)=(1,0) and (0,1) states. At A=5 and 6, retain the core-symmetric
    line of [41] and the S4 x S2 invariant line of [42], respectively.
    """
    if particles not in (2,3,4,5,6):
        raise ValueError("The spatial solver supports A=2,3,4,5,6")
    labels = np.array(list(permutations(range(particles))))
    if particles == 5:
        # S_4 - S_5 selects [41] from the space symmetric on the alpha core.
        weights = (5.*(labels[:,-1]==4)-1.)/len(labels)
    elif particles == 6:
        # For the reference valence pair b0={4,5}, overlap is |b0 ∩ p(b0)|.
        # Table entries are 15 Pi[b0,p(b0)], where Pi removes the [6] and
        # [51] incidence components of the 15-pair representation.
        overlap = np.sum(labels[:,4:]>=4,axis=1)
        weights = np.array([1.5,-2.25,9.])[overlap]/math.factorial(6)
    else:
        weights = np.full(len(labels),1./len(labels))
    labels.setflags(write=False)
    weights.setflags(write=False)
    return labels, weights
