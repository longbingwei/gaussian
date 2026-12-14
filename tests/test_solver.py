import math
import unittest
from itertools import combinations

import numpy as np

from fewbody_cg import Interaction, solve_a6, solve_nucleus, solve_nalpha
from fewbody_cg.model import K, geometry
from fewbody_cg.observables import one_body_charge_radius
from fewbody_cg.solver import spatial_matrices
from fewbody_cg.symmetry import spatial_permutations


class GaussianChecks(unittest.TestCase):
    def test_vacuum_gaussian_pairs(self):
        # A common oscillator vacuum has a known overlap and mean pair energy.
        b = 1.41
        for a in (3,4):
            j,_ = geometry(a)
            basis=(np.eye(a-1)[None]/b**2,j[-1,None])
            for kind in ("local","separable"):
                force=Interaction(kind)
                norm,t,v,rho = spatial_matrices(a,basis,force)[:4,0,0]
                r=force.range_fm
                factor=((4*b*r/(4*b*b+r*r))**3 if kind=="separable"
                        else (1+2*b*b/r**2)**(-1.5))
                self.assertAlmostEqual(v/norm,a*(a-1)/2*factor,places=11)
                self.assertAlmostEqual(t/norm,3*(a-1)/(4*b*b),places=11)
                self.assertAlmostEqual(rho/norm,3*(a-1)*b*b/2,places=11)

    def test_free_trap_gaussian(self):
        h=12.
        for a in (3,4):
            row=solve_nucleus(a,(h,),Interaction(strength_mev=0.),shapes=100)[0]
            self.assertAlmostEqual(row.energy_mev,1.5*(a-1)*h,delta=.02)
            self.assertAlmostEqual(row.matter_radius_fm,math.sqrt(1.5*(a-1)*K/(a*h)),delta=.015)

    def test_five_body_pauli_projection(self):
        b = 1.3
        j,_ = geometry(5)
        basis = (np.eye(4)[None]/b**2,j[-1,None])
        result = spatial_matrices(5,basis,Interaction())[:,0,0]
        norm,kinetic,_,rho = result[4:]
        self.assertGreater(norm,0.)
        self.assertLess(abs(result[0])/norm,1e-12)
        self.assertAlmostEqual(kinetic/norm,7/(2*b*b),places=11)
        self.assertAlmostEqual(rho/norm,7*b*b,places=11)

    def test_nalpha_levels(self):
        rows=solve_nalpha((.25,.5),alpha_shapes=250,core_shapes=16,compact_shapes=250,
                          relative_widths=22)
        for row,expect in zip(rows,(.43252,.49747,.91563,.70929),strict=True):
            self.assertAlmostEqual(row.relative_energy_mev,expect,delta=.007)
            self.assertAlmostEqual(row.energy_mev-row.alpha_energy_mev,row.relative_energy_mev)

    def test_local_spin_benchmarks(self):
        for a,expected in ((3,-8.92153),(4,-31.41982)):
            e=solve_nucleus(a,force=Interaction("spin-local"))[0].energy_mev
            self.assertAlmostEqual(e,expected,delta=.0001)

    def test_charge_radii(self):
        for a,rp in ((3,1.80534835),(4,1.55302914)):
            row = solve_nucleus(a)[0]
            self.assertAlmostEqual(row.point_proton_radius_fm,rp,places=6)
            self.assertAlmostEqual(row.point_proton_radius_fm,row.matter_radius_fm)
            z = 1 if a==3 else 2
            self.assertAlmostEqual(row.charge_radius_fm,one_body_charge_radius(rp,z,a-z),places=7)
        row = solve_nucleus(3,force=Interaction("spin-local"))[0]
        self.assertAlmostEqual(row.point_proton_radius_fm,1.66827026,places=5)
        self.assertAlmostEqual(row.charge_radius_fm,1.81443065,places=5)
        self.assertGreater(row.matter_radius_fm,row.point_proton_radius_fm)

    def test_six_body_projector(self):
        # On the unordered pair permutation representation the projector
        # is the rank-one projector onto the [42] line fixed by S4 x S2.
        pairs = list(combinations(range(6),2))
        indices = {pair:i for i,pair in enumerate(pairs)}
        projector = np.zeros((15,15))
        labels, weights = spatial_permutations(6)
        for label,w in zip(labels,weights):
            image = [indices[tuple(sorted((label[i],label[j])))] for i,j in pairs]
            projector[image,np.arange(15)] += w
        incidence = np.array([[int(i in pair) for i in range(6)] for pair in pairs])
        np.testing.assert_allclose(projector@projector,projector,atol=2e-14)
        np.testing.assert_allclose(projector@incidence,0,atol=2e-14)
        self.assertAlmostEqual(np.trace(projector),1.)

    def test_six_body_oscillator(self):
        row = solve_a6((2.,),Interaction(strength_mev=0.),alpha_shapes=40,
                       core_shapes=2,compact_shapes=0,relative_widths=3)[0]
        self.assertAlmostEqual(row.energy_mev,19.,delta=1e-5)
        self.assertAlmostEqual(row.alpha_energy_mev,9.,places=7)
        self.assertAlmostEqual(row.relative_energy_mev,10.,delta=1e-5)
        self.assertAlmostEqual(row.matter_radius_fm,math.sqrt(9.5*K/(6*2.)),delta=1e-4)

    def test_six_body_pair_kernels(self):
        # Recover the C++ spectator matrix element by integrating in all five
        # Jacobi coordinates after doing the separable insertion on both sides.
        j,pairs = geometry(6)
        labels,weights = spatial_permutations(6)
        b = np.diag([.2,.24,.31,.5,.7])
        rotations = j.T @ j[labels]
        rotated = rotations @ b @ rotations.swapaxes(-1,-2)
        basis = (b[None],np.zeros((1,5)))
        for kind in ("local","separable"):
            force = Interaction(kind)
            kappa = 4/force.range_fm**2
            expected = 0.
            for n in pairs:
                along = np.outer(n,n)
                if kind=="local":
                    matrix = b+rotated+kappa*along
                    amplitude = 1.
                else:
                    d = np.eye(5)-along

                    def project(width):
                        a = kappa+n@width@n
                        mixed = d@width@n
                        width = (d@width@d+kappa*along
                                 -mixed[...,None]*mixed[...,None,:]/a[...,None,None])
                        return width,(2*kappa/a)**1.5

                    left,amp_left = project(b)
                    right,amp_right = project(rotated)
                    matrix = left+right
                    amplitude = amp_left*amp_right
                expected += weights @ (amplitude*np.linalg.det(matrix)**-1.5)
            actual = spatial_matrices(6,basis,force)[2,0,0]
            self.assertAlmostEqual(actual,expected,places=10)

    def test_invalid_inputs(self):
        with self.assertRaises(ValueError):
            Interaction(range_fm=-1.)
        with self.assertRaises(ValueError):
            solve_nalpha((0.,))
        with self.assertRaises(ValueError):
            solve_nalpha((.5,),Interaction("spin-local"))
        with self.assertRaises(ValueError):
            solve_a6((0.,))


if __name__=="__main__":
    unittest.main()
