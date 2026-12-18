import math
import unittest
from itertools import combinations

import numpy as np
from scipy.linalg import eigh, eigh_tridiagonal

from fewbody_cg import Interaction, solve_a6, solve_nucleus, solve_nalpha, spin_local
from fewbody_cg.basis import a6_basis
from fewbody_cg.model import geometry
from fewbody_cg.observables import one_body_charge_radius
from fewbody_cg.physconst import DEFAULT_PHYS_CONST
from fewbody_cg.solver import (OVERLAP_TOLERANCE, canonical_matrices, level_grid,
                               permutation_lists, spatial_matrices)
from fewbody_cg.spin_local import inverse_determinant
from fewbody_cg.symmetry import spatial_permutations


K = DEFAULT_PHYS_CONST.K


def radial_ground(strength, range_fm):
    """Independent s-wave finite-difference reference for a two-body Gaussian well.

    CG_FewBody [eq:two-body-radial]: solves -K/2 u'' - strength
    exp(-2x^2/R^2) u = E u on (0,60) fm and extrapolates the lowest
    energy and point-proton radius from two grids.
    """
    def solve(dx):
        x = np.arange(dx,60.,dx)
        potential = -strength*np.exp(-2*x*x/range_fm**2)
        e,u = eigh_tridiagonal(K/dx**2+potential,np.full(len(x)-1,-K/(2*dx**2)),
                               select="i",select_range=(0,0))
        weights = u[:,0]**2
        return e[0],math.sqrt(np.sum(weights*x*x)/np.sum(weights)/2)
    e1,r1 = solve(.005)
    e2,r2 = solve(.0025)
    return (4*e2-e1)/3,(4*r2-r1)/3


class GaussianChecks(unittest.TestCase):
    def test_vacuum_gaussian_pairs(self):
        # A common oscillator vacuum has a known overlap and mean pair
        # energy: CG_FewBody [eq:scalar], [eq:local-pair],
        # [eq:separable-force]. The pair ratio is A-independent.
        b = 1.41
        for a in (2,3,4):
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
        # CG_FewBody [eq:H]: a free spherical Gaussian in the trap has
        # E = 1.5*(A-1)*h0 and r_m = sqrt(1.5*(A-1)*K/(A*h0)).
        h=12.
        for a in (2,3,4):
            row=solve_nucleus(a,(h,),Interaction(strength_mev=0.),shapes=100)[0]
            self.assertAlmostEqual(row.energy_mev,1.5*(a-1)*h,delta=.02)
            self.assertAlmostEqual(row.matter_radius_fm,math.sqrt(1.5*(a-1)*K/(a*h)),delta=.015)

    def test_five_body_pauli_projection(self):
        # CG_FewBody [eq:projector-41]: the symmetric L=0 Gaussian is Pauli
        # null; the L=1 projected primitive has the [eq:scalar] ratios.
        b = 1.3
        j,_ = geometry(5)
        basis = (np.eye(4)[None]/b**2,j[-1,None])
        result = spatial_matrices(5,basis,Interaction())[:,0,0]
        norm,kinetic,_,rho = result[4:]
        self.assertGreater(norm,0.)
        self.assertLess(abs(result[0])/norm,1e-12)
        self.assertAlmostEqual(kinetic/norm,7/(2*b*b),places=11)
        self.assertAlmostEqual(rho/norm,7*b*b,places=11)

    def test_two_body_kernels(self):
        # CG_FewBody [eq:two-body-kernels]: for d=1 the pair coordinate is
        # the whole space and every slot has a closed form in the widths a,b.
        rng = np.random.default_rng(7)
        widths = np.exp(rng.uniform(-2.,1.,(4,1,1)))
        basis = (widths,np.ones((4,1)))
        for kind in ("local","separable"):
            force = Interaction(kind)
            data = spatial_matrices(2,basis,force)
            a,b = widths[:,0,0][:,None],widths[:,0,0][None,:]
            norm = (a+b)**-1.5
            np.testing.assert_allclose(data[0],norm,rtol=1e-12)
            np.testing.assert_allclose(data[1],norm*1.5*a*b/(a+b),rtol=1e-11)
            np.testing.assert_allclose(data[3],norm*3/(a+b),rtol=1e-12)
            kappa = 4/force.range_fm**2
            expected = ((a+b+kappa)**-1.5 if kind=="local" else
                        (2*kappa)**1.5/((a+kappa)*(b+kappa))**1.5)
            np.testing.assert_allclose(data[2],expected,rtol=1e-11)

    def test_deuteron_benchmarks(self):
        # Local Gaussian versus [eq:two-body-radial] and d=1 slots
        # [eq:two-body-kernels]; separable rank-one versus the resolvent
        # condition [eq:separable-resolvent].
        force = Interaction("local")
        energy,radius = radial_ground(-force.strength_mev,force.range_fm)
        row = solve_nucleus(2,force=force)[0]
        self.assertEqual((row.system,row.channel),("deuteron","0"))
        # The radial reference is the continuum limit; the default
        # overlap tolerance leaves the variational level 4.7e-6 MeV above it.
        self.assertAlmostEqual(row.energy_mev,energy,delta=1e-5)
        # The diffuse deuteron radius is the more tolerance-sensitive
        # observable (1.3e-3 fm from the continuum radial reference).
        self.assertAlmostEqual(row.point_proton_radius_fm,radius,delta=2e-3)
        self.assertAlmostEqual(row.matter_radius_fm,row.point_proton_radius_fm)
        self.assertAlmostEqual(row.charge_radius_fm,
                               one_body_charge_radius(row.point_proton_radius_fm,1,1),
                               places=7)
        # The default separable force gives a weakly bound state; compare
        # the exact rank-one resolvent root 1/g = <phi|(E-T)^-1|phi>.
        separable = solve_nucleus(2)[0]
        self.assertAlmostEqual(separable.energy_mev,-0.57686125,delta=1e-5)
        self.assertAlmostEqual(separable.point_proton_radius_fm,3.545911,delta=1e-3)

    def test_deuteron_spin_channels(self):
        # CG_FewBody sec. two-body: 3S1 is V_c+V_sigma, 1S0 is V_c-3*V_sigma
        # on the symmetric spatial path ([eq:two-body-kernels] slots).
        force = Interaction("spin-local")
        rows = solve_nucleus(2,force=force)
        self.assertEqual([row.channel for row in rows],["3S1","1S0"])
        triplet,singlet = rows
        energy,radius = radial_ground(-(force.strength_mev+force.spin_mev),force.range_fm)
        self.assertAlmostEqual(triplet.energy_mev,energy,delta=2e-5)
        self.assertAlmostEqual(triplet.point_proton_radius_fm,radius,delta=1e-3)
        # The triplet row is the central V_c+V_sigma force on the symmetric path.
        central = Interaction("local",force.range_fm,force.strength_mev+force.spin_mev)
        self.assertAlmostEqual(triplet.energy_mev,
                               solve_nucleus(2,force=central)[0].energy_mev,places=12)
        # The singlet V_c-3*V_sigma well has no bound state.
        self.assertGreater(singlet.energy_mev,0.)

    def test_nalpha_levels(self):
        # Trapped relative levels [eq:relative-level] with the cluster
        # primitive of [eq:cluster-primitive] and all three basis sources.
        rows=solve_nalpha((.25,.5),alpha_shapes=250,core_shapes=16,compact_shapes=250,
                          relative_widths=22)
        for row,expect in zip(rows,(.43252,.49747,.91563,.70929),strict=True):
            self.assertAlmostEqual(row.relative_energy_mev,expect,delta=.007)
            self.assertAlmostEqual(row.energy_mev-row.alpha_energy_mev,row.relative_energy_mev)

    def test_spin_local_inverse(self):
        rng = np.random.default_rng(11)
        for d in (2,3):
            m = rng.standard_normal((50,d,d))
            m = m@m.swapaxes(1,2)+np.eye(d)
            inv,det = inverse_determinant(m)
            np.testing.assert_allclose(inv,np.linalg.inv(m),rtol=1e-12,atol=1e-13)
            np.testing.assert_allclose(det,np.linalg.det(m),rtol=1e-12)

    def test_local_spin_benchmarks(self):
        for a,expected in ((3,-8.923598),(4,-31.424487)):
            e=solve_nucleus(a,force=Interaction("spin-local"))[0].energy_mev
            self.assertAlmostEqual(e,expected,delta=.0001)

    def test_charge_radii(self):
        # CG_FewBody [eq:point-proton] and [eq:charge] for the nucleus rows.
        for a,rp in ((3,1.80521090),(4,1.55296347)):
            row = solve_nucleus(a)[0]
            self.assertAlmostEqual(row.point_proton_radius_fm,rp,places=6)
            self.assertAlmostEqual(row.point_proton_radius_fm,row.matter_radius_fm)
            z = 1 if a==3 else 2
            self.assertAlmostEqual(row.charge_radius_fm,one_body_charge_radius(rp,z,a-z),places=7)
        row = solve_nucleus(3,force=Interaction("spin-local"))[0]
        self.assertAlmostEqual(row.point_proton_radius_fm,1.66812652,places=5)
        self.assertAlmostEqual(row.charge_radius_fm,1.81429850,places=5)
        self.assertGreater(row.matter_radius_fm,row.point_proton_radius_fm)
        for row in solve_nucleus(2,force=Interaction("spin-local")):
            self.assertAlmostEqual(row.point_proton_radius_fm,row.matter_radius_fm)
            self.assertAlmostEqual(row.charge_radius_fm,
                                   one_body_charge_radius(row.point_proton_radius_fm,1,1),
                                   places=7)

    def test_six_body_projector(self):
        # CG_FewBody [eq:pair-incidence], [eq:projector-42]: on the
        # unordered pair permutation representation the projector is the
        # rank-one projector onto the [42] line fixed by S4 x S2.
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
        # CG_FewBody [eq:six-free]: E_6 = 19, E_alpha = 9, relative 10 MeV.
        row = solve_a6((2.,),Interaction(strength_mev=0.),alpha_shapes=40,
                       core_shapes=2,compact_shapes=0,relative_widths=3)[0]
        self.assertAlmostEqual(row.energy_mev,19.,delta=1e-5)
        self.assertAlmostEqual(row.alpha_energy_mev,9.,places=7)
        self.assertAlmostEqual(row.relative_energy_mev,10.,delta=1e-5)
        self.assertAlmostEqual(row.matter_radius_fm,math.sqrt(9.5*K/(6*2.)),delta=1e-4)

    def test_six_body_pair_kernels(self):
        # CG_FewBody [eq:pair]: recover the C++ spectator matrix element by
        # integrating in all five Jacobi coordinates after doing the
        # separable insertion on both sides.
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

    def test_six_body_valence_exchange(self):
        # CG_FewBody [eq:valence-exchange]: reduced permutation lists for
        # A=6 shapes invariant under the valence exchange match the full sum.
        core = np.array([.3*np.eye(3),np.diag([.35,.25,.3])])
        basis = a6_basis(core,(.5,1.),2,4,1669,Interaction())
        offsets, entries, _ = permutation_lists(6,basis[0])
        counts = np.diff(offsets)
        # 4 oscillator seeds + 2*2^2 cluster products are invariant (360);
        # the 4 general compact shapes keep all 720 permutations.
        self.assertEqual(int(np.sum(counts==360)),12)
        self.assertEqual(int(np.sum(counts==720)),4)
        self.assertEqual(len(entries),int(offsets[-1]))
        for force in (Interaction(),Interaction("local")):
            full = spatial_matrices(6,basis,force,reduce_permutations=False)
            reduced = spatial_matrices(6,basis,force)
            # Doubled weights vs. paired terms differ by summation-order
            # rounding only (measured <= 4e-11 relative).
            for a,b in zip(full,reduced,strict=True):
                np.testing.assert_allclose(b,a,rtol=1e-9,atol=1e-12)

    def test_overlap_tolerance_above_noise_floor(self):
        # Uniformly rescaling every trial width is a physical no-op: the
        # normalized overlap spectrum is invariant in exact arithmetic. In
        # floating point the spin-local assembly perturbs it by ~1e-10
        # (amplified by the diagonal floor), so at the default overlap
        # tolerance the smallest retained eigenvalue and the ground state
        # must agree under the no-op rescaling (docs/testing.md).
        force = Interaction("spin-local")
        widths = spin_local.trial_shapes(3, force, 320, 38603)

        def spectrum_and_level(w):
            m = spin_local.build_matrices(3, w)
            diag = np.diag(m["S"])
            ids = np.flatnonzero(diag > max(2e-8, np.max(diag) * 1e-15))
            sub = np.ix_(ids, ids)
            scale = 1 / np.sqrt(diag[ids])
            s = eigh(scale[:, None] * m["S"][sub] * scale, driver="evd", eigvals_only=True)
            r2 = force.range_fm**2
            potential = force.strength_mev * m["central"] + force.spin_mev * m["spin"]
            ops = canonical_matrices(m["S"], (DEFAULT_PHYS_CONST.K / r2 * m["T"], potential, r2 * m["rho2"],
                                              r2 * m["proton2"]),
                                     OVERLAP_TOLERANCE, diagonal_floor=2e-8)
            level = list(level_grid(ops, "triton", "0", 3, (0.,), 1, 320))[0]
            return s, level

        s1, l1 = spectrum_and_level(widths)
        s2, l2 = spectrum_and_level(widths * 1.0001)
        k1 = int(np.sum(s1 > s1[-1] * OVERLAP_TOLERANCE))
        k2 = int(np.sum(s2 > s2[-1] * OVERLAP_TOLERANCE))
        self.assertEqual(k1, l1.rank)
        self.assertEqual(k2, l2.rank)
        self.assertEqual(k1, k2)
        self.assertLess(abs(s1[-k1] - s2[-k2]) / s1[-k1], 1e-2)
        self.assertAlmostEqual(l1.energy_mev, l2.energy_mev, delta=1e-9)

    def test_invalid_inputs(self):
        with self.assertRaises(ValueError):
            Interaction(range_fm=-1.)
        with self.assertRaises(ValueError):
            solve_nucleus(5)
        with self.assertRaises(ValueError):
            solve_nalpha((0.,))
        with self.assertRaises(ValueError):
            solve_nalpha((.5,),Interaction("spin-local"))
        with self.assertRaises(ValueError):
            solve_a6((0.,))


if __name__=="__main__":
    unittest.main()
