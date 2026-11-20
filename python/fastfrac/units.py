# FastFrac, Copyright (c) 2026 Carsten Dominik. MIT License (see LICENSE).
"""Physical units for the JKR equilibrium overlap (--jkr-d0, --jkr-material).

The Fortran builder is scale-free (lengths in units of the monomer radius). With
``--jkr-d0`` every contact is built at the JKR equilibrium overlap instead of an
exact point touch; d0 is that overlap for an equal pair of unit-radius grains.
It depends on the material and on the physical size of one code unit, a_u:

    d0 = (3/2)^(1/3) (pi gamma / (E* a_u))^(2/3),   E* = E / (2 (1 - nu^2)).

This module maps material data to d0 and back. SI units throughout: a in m,
gamma in J/m^2, E in Pa.

Examples:
    >>> from fastfrac import units
    >>> units.jkr_d0(0.1e-6)                      # ~ 1.06e-3: --jkr-d0 for 0.1 um quartz
    >>> units.jkr_radius(0.004) * 1e6             # ~ 0.014 um: the a_u a d0 was built for
    >>> units.jkr_overlap(0.1e-6)                 # ~ 1.1e-10 m: the physical overlap
"""
import math

# ------------------------------------------------------- JKR equilibrium contacts
# --jkr-d0 folds the adhesion physics into one number: d0 is the JKR equilibrium
# overlap of an equal pair of unit-radius grains (Johnson et al. 1971; CTH93/DT97 conventions: delta_0 = a_0^2/(3R), gamma per
# surface, reduced modulus E*). The builder's geometry stays in code units; d0
# pins only the combination pi gamma / (E* a), so an aggregate is force-free for
# every material-radius pair on that iso-d0 curve. These functions map material
# data to d0 and back; typical moduli: quartz E = 54 GPa, nu = 0.17; water ice
# E = 7 GPa, nu = 0.25.

def estar(E=54e9, nu=0.17):
    """Reduced elastic modulus of two identical materials, E* = E / (2 (1 - nu^2)), in Pa."""
    return E / (2.0 * (1.0 - nu ** 2))


def jkr_d0(a, gamma=0.025, E=54e9, nu=0.17):
    """--jkr-d0 for monomers of radius a (m): (3/2)^(1/3) (pi gamma / (E* a))^(2/3).

    The equilibrium overlap of an equal pair of radius-a grains in units of a;
    ~1e-3 for 0.1 um silicates, falling as a^(-2/3).
    """
    return 1.5 ** (1.0 / 3.0) * (math.pi * gamma / (estar(E, nu) * a)) ** (2.0 / 3.0)


def jkr_radius(d0, gamma=0.025, E=54e9, nu=0.17):
    """The monomer radius (m) a run's jkr_d0 was built for, given the material.

    The inverse of jkr_d0: a = (pi gamma / E*) (3/2)^(1/2) / d0^(3/2). Use it to
    check a run directory against the radius a downstream code is about to
    assume; at another radius a', every contact starts displaced by the factor
    (a'/a)^(2/3) from its equilibrium.
    """
    return math.pi * gamma / estar(E, nu) * 1.5 ** 0.5 / d0 ** 1.5


def jkr_overlap(a, gamma=0.025, E=54e9, nu=0.17):
    """Physical equilibrium overlap delta_0 of an equal pair of radius-a grains, in m.

    delta_0 = a_0^2 / (3R) = jkr_d0 x a, growing as a^(1/3) (about 0.1 nm for
    0.1 um silicates).
    """
    return jkr_d0(a, gamma, E, nu) * a
