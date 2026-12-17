"""One-body charge radii and the weak-trap scattering diagnostic."""
import math
from scipy.special import gamma, rgamma
from .model import K

PROTON_CHARGE_RADIUS_FM = 0.84075  # CODATA 2022
NEUTRON_CHARGE_RADIUS_SQ_FM2 = -0.1155  # PDG 2024
DARWIN_FOLDY_FM2 = 0.75 * (197.3269804 / 938.27208943)**2


def one_body_charge_radius(point_proton_fm, protons, neutrons):
    """Convert a point-proton rms radius to the one-body charge rms radius in fm.

    The finite nucleon sizes and Darwin–Foldy term add to the mean square.
    The neutron contribution is signed and weighted by N/Z.
    CG_FewBody [eq:charge]: one-body charge mean square.
    """
    if not math.isfinite(point_proton_fm) or point_proton_fm < 0:
        raise ValueError("The point-proton radius must be finite and nonnegative")
    if protons < 1 or neutrons < 0:
        raise ValueError("Use a positive proton count and a nonnegative neutron count")
    r2 = (point_proton_fm**2 + PROTON_CHARGE_RADIUS_FM**2
          + neutrons/protons*NEUTRON_CHARGE_RADIUS_SQ_FM2 + DARWIN_FOLDY_FM2)
    if r2 < 0:
        raise ValueError("The one-body charge mean-square radius is negative")
    return math.sqrt(r2)


def trap_function(relative_energy_mev, h0_mev, ell):
    """Evaluate the leading weak-trap k^(2 ell+1) cot(delta_ell) in fm^-(2 ell+1).

    CG_FewBody [eq:trap-function]: b_rel = sqrt((5/4)K/h0) and
    k^2 = 2 epsilon/((5/4)K). For n-alpha use E_5-E_alpha at the same h0
    ([eq:relative-level]), with equal nucleon masses and reduced mass
    4*m_N/5. The CLI evaluates positive relative energies.
    """
    if h0_mev <= 0 or ell not in (0,1):
        raise ValueError("Use a positive trap energy and ell=0 or 1")
    b = math.sqrt(1.25*K/h0_mev)  # Length in the physical n-alpha separation.
    x = relative_energy_mev/(2*h0_mev)
    return float((-1)**(ell+1)*(2/b)**(2*ell+1) *
                 gamma(.75+ell/2-x)*rgamma(.25-ell/2-x))
