"""Physical constants (fdv2-compatible baseline) and the runtime constant set.

The five constants hbarC, massN, massPi, gA and fpi match
../faddeev/fdv2/nn2b/inc/PhysConst.h; massP, proton_charge_radius and
neutron_charge_radius_sq are gausscode-only one-body charge-radius inputs
(CODATA/PDG). PhysConst is passed explicitly to the solvers and the basis
builders; there is no module-level constant.
"""
from dataclasses import dataclass, replace
import math
import sys

HBAR_C = 197.3269804  # MeV fm, == nn2b::kHbarC
MASS_N = 939.0  # MeV, == nn2b::kMassN
MASS_PI = 138.03  # MeV, == nn2b::kMassPi
G_A = 1.29  # == nn2b::kGA
F_PI = 92.4  # MeV, == nn2b::kFpi
MASS_P = 938.27208943  # MeV, proton mass (CODATA), Darwin-Foldy term
PROTON_CHARGE_RADIUS_FM = 0.84075  # CODATA 2022
NEUTRON_CHARGE_RADIUS_SQ_FM2 = -0.1155  # PDG 2024

# Canonical names used by job keys, the fixture physconst line and the record.
_FIELDS = (
    ("hbarC", "hbar_c"),
    ("mN", "mass_n"),
    ("mpi", "mass_pi"),
    ("gA", "g_a"),
    ("fpi", "f_pi"),
    ("massP", "mass_p"),
    ("r_proton", "proton_charge_radius_fm"),
    ("r2_neutron", "neutron_charge_radius_sq_fm2"),
)


@dataclass(frozen=True)
class PhysConst:
    hbar_c: float = HBAR_C
    mass_n: float = MASS_N
    mass_pi: float = MASS_PI
    g_a: float = G_A
    f_pi: float = F_PI
    mass_p: float = MASS_P
    proton_charge_radius_fm: float = PROTON_CHARGE_RADIUS_FM
    neutron_charge_radius_sq_fm2: float = NEUTRON_CHARGE_RADIUS_SQ_FM2

    @property
    def K(self):
        """hbar^2/m_N in MeV fm^2 (CG_FewBody [eq:H])."""
        return self.hbar_c**2 / self.mass_n

    @property
    def darwin_foldy_fm2(self):
        """0.75 (hbar/(m_P c))^2 in fm^2, the Dirac charge-radius term."""
        return 0.75 * (self.hbar_c / self.mass_p) ** 2

    def validate(self):
        """Raise ValueError if any constant is non-physical."""
        positive = (("hbarC", self.hbar_c), ("massN", self.mass_n),
                    ("massPi", self.mass_pi), ("gA", self.g_a),
                    ("fpi", self.f_pi), ("massP", self.mass_p),
                    ("r_proton", self.proton_charge_radius_fm))
        for name, value in positive:
            if not (math.isfinite(value) and value > 0):
                raise ValueError(f"PhysConst: non-physical {name} = {value}")
        if not math.isfinite(self.neutron_charge_radius_sq_fm2):
            raise ValueError("PhysConst: non-physical r2_neutron = "
                             f"{self.neutron_charge_radius_sq_fm2}")
        return self

    def dump(self):
        """Compact record text: key:value,... in canonical order."""
        return ",".join(f"{key}:{getattr(self, field)!r}"
                        for key, field in _FIELDS)

    def fixture_line(self):
        """Fixture physconst line: key=value tokens in canonical order."""
        return "physconst " + " ".join(f"{key}={getattr(self, field)!r}"
                                       for key, field in _FIELDS)


DEFAULT_PHYS_CONST = PhysConst()


def phys_const_from_job(job, default=DEFAULT_PHYS_CONST):
    """Apply the constant keys of a JobFile on top of `default`.

    Keys: hbarC, mN (alias massN), mpi (alias massPi), gA, fpi, massP,
    r_proton, r2_neutron. Both spellings of one constant with different
    values are an error; the result is validated.
    """
    values = {}
    for key, field in _FIELDS:
        values[field] = getattr(default, field)
    for key, field in _FIELDS:
        alias = {"mN": "massN", "mpi": "massPi"}.get(key)
        present = [name for name in (key, alias) if name and job.has(name)]
        if not present:
            continue
        numbers = [job.get_double(name, 0.0) for name in present]
        if len(numbers) == 2 and numbers[0] != numbers[1]:
            raise ValueError(f"job keys '{present[0]}' and '{present[1]}' "
                             f"disagree ({numbers[0]!r} vs {numbers[1]!r})")
        values[field] = numbers[0]
    return replace(default, **values).validate()
