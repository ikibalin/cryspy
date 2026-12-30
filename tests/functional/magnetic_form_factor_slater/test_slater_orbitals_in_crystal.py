"""Magnetic form factor of an atom from its loop atom_rho_orbital_radial_slater.

The checks do not rest on the code itself:
- an orbital contracted by zeta -> kappa zeta scatters as the same orbital
  with the form factor expansion kappa of atom_site_scat (an exact identity
  of normalized Slater functions), for paramagnetic atoms, ordered moments
  of a magnetic space group and a helix with a propagation vector (the 3d
  functions of Mn serve every atom there);
- the 3d orbital of Clementi & Roetti gives flip ratios near those of the
  tabulated <j0>, <j2> of Mn2+.
"""
import os

import numpy
import pytest

import cryspy
from cryspy.cif.categories.atom_rho_orbital_radial_slater import AtomRhoOrbitalRadialSlaterL
from cryspy.exceptions import CrysPyWarning, RcifFormatError

F_NAME = os.path.join(os.path.dirname(__file__), "mn_slater.rcif")
ZETA_3D = ("3.7239", "11.1772", "5.6157", "2.4849", "1.3718")
KAPPA = 1.2

def read_text(kappa: float = 1., zeta_scale: float = 1.) -> str:
    with open(F_NAME) as fid:
        text = fid.read()
    for zeta in ZETA_3D:
        text = text.replace(f" {zeta} ", f" {float(zeta) * zeta_scale:.8f} ")
    text = text.replace("Mn1 2.0 1.0", f"Mn1 2.0 {kappa:}")
    return text


def calc_flip_ratios(text: str, flag_slater: bool = True) -> numpy.ndarray:
    obj = cryspy.str_to_globaln(text)
    if not flag_slater:
        crystal = obj.crystal_mnx
        crystal.items[:] = [item for item in crystal.items
                            if not isinstance(item, AtomRhoOrbitalRadialSlaterL)]
    cryspy.rhochi_no_refinement(obj)
    return numpy.array(obj.diffrn_fr.diffrn_refln.fr_calc, dtype=float)


def test_contracted_orbital_is_kappa():
    flip_ratio_zeta = calc_flip_ratios(read_text(zeta_scale=KAPPA))
    flip_ratio_kappa = calc_flip_ratios(read_text(kappa=KAPPA))
    flip_ratio = calc_flip_ratios(read_text())
    assert numpy.allclose(flip_ratio_zeta, flip_ratio_kappa, rtol=1e-10, atol=0.)
    assert not numpy.allclose(flip_ratio_zeta, flip_ratio, rtol=1e-2, atol=0.)


def test_slater_3d_near_tabulated_form_factor():
    flip_ratio_slater = calc_flip_ratios(read_text())
    flip_ratio_table = calc_flip_ratios(read_text(), flag_slater=False)
    assert not numpy.allclose(flip_ratio_slater, flip_ratio_table, rtol=1e-6, atol=0.)
    # the form factors differ by up to 0.015 (other Hartree-Fock functions):
    # compare R - 1, whose relative change is not enhanced near R = 0
    assert numpy.allclose(flip_ratio_slater - 1., flip_ratio_table - 1., rtol=0.15, atol=0.)


@pytest.mark.parametrize("structure", ["commensurate", "incommensurate"])
def test_magnetic_structures_take_slater_orbital(structure):
    l_intensity = []
    for kappa, zeta_scale in ((KAPPA, 1.), (1., KAPPA)):
        obj = cryspy.str_to_globaln("global_\n")
        cryspy.simulation_magnetic_crystal(obj, structure=structure)
        crystal = [item for item in obj.items if isinstance(item, cryspy.Crystal)][0]
        for item in crystal.atom_site_scat.items:
            item.kappa = kappa
            crystal.add_items([AtomRhoOrbitalRadialSlaterL.from_cif("\n".join(
                [f"loop_{item.label}", "_atom_rho_orbital_radial_slater_n0",
                 "_atom_rho_orbital_radial_slater_zeta0", "_atom_rho_orbital_radial_slater_coeff_3d"] +
                [f"3 {float(zeta) * zeta_scale:.8f} {coeff:}" for zeta, coeff in zip(
                    ZETA_3D, ("0.23794", "0.02837", "0.29074", "0.46502", "0.13663"))]))])
        cryspy.simulation_single_crystal(obj)
        diffrn = [item for item in obj.items if isinstance(item, cryspy.Diffrn)][0]
        l_intensity.append(numpy.array(diffrn.diffrn_refln.intensity_calc, dtype=float))
    assert numpy.max(l_intensity[0]) > 0.
    assert numpy.allclose(l_intensity[0], l_intensity[1], rtol=1e-10, atol=1e-10)


def test_orbital_of_the_open_shell_is_chosen():
    # the loop has 3d and 4s: the open shell of Mn2+ is 3d
    obj = cryspy.str_to_globaln(read_text())
    radial_slater = obj.crystal_mnx.get_dictionary()["mag_atom_radial_slater"]
    assert numpy.allclose(radial_slater[1, :, 0], [float(zeta) for zeta in ZETA_3D])


def test_unknown_magnetic_orbital_is_an_error():
    # Mn without a charge: the open shell is not known
    text = read_text().replace("Mn1 Mn2+ 0.0", "Mn1 Mn 0.0")
    obj = cryspy.str_to_globaln(text)
    with pytest.raises(RcifFormatError, match="magnetic orbital"):
        obj.crystal_mnx.get_dictionary()


def test_loop_of_a_non_magnetic_atom_is_reported():
    text = read_text().replace("loop_Mn1", "loop_O1")
    obj = cryspy.str_to_globaln(text)
    with pytest.warns(CrysPyWarning, match="O1 is not a magnetic atom"):
        obj.crystal_mnx.get_dictionary()
