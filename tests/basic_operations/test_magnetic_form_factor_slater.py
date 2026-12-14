"""<j0>, <j2> and the magnetic form factor from radial Slater functions."""
import numpy
import pytest

from cryspy.cif.categories.atom_rho_orbital_radial_slater import AtomRhoOrbitalRadialSlaterL
from cryspy.numerics.scattering.database import DATABASE
from cryspy.numerics.scattering.magnetic_form_factor import (
    calc_form_factor,
    calc_j0,
    calc_j0_j2_by_radial_slater,
    calc_j2,
    get_j0_j2_parameters,
)

na = numpy.newaxis
STHOVL = numpy.linspace(0., 0.8, 17)


def form_radial_slater(l_orbital):
    """(3, n_function, n_atom) of the orbitals (element, orbital) of the
    database; None for an atom with the tabulated <j0>, <j2>."""
    l_radial = [None if orbital is None else numpy.stack(
        DATABASE["Orbitals by radial Slater functions"][orbital], axis=0).astype(float)
        for orbital in l_orbital]
    n_function = max(radial.shape[1] for radial in l_radial if radial is not None)
    radial_slater = numpy.zeros((3, n_function, len(l_orbital)))
    radial_slater[0] = 1.
    for i_atom, radial in enumerate(l_radial):
        if radial is not None:
            radial_slater[:, :radial.shape[1], i_atom] = radial
    return radial_slater


def test_slater_j0_j2_of_mn2_against_tables():
    # Clementi & Roetti 3d of Mn against the <j0>, <j2> of Mn2+ of the
    # International Tables C (from other Hartree-Fock functions): 0.015
    radial_slater = form_radial_slater([("Mn", "3d")])
    j0_j2 = calc_j0_j2_by_radial_slater(STHOVL[:, na], numpy.ones((1, 1)), radial_slater)[0]
    j0_parameters, j2_parameters = get_j0_j2_parameters(numpy.array(["Mn2+"]))
    assert j0_j2[0, 0, 0] == pytest.approx(1., abs=1e-4)  # normalized orbital
    assert j0_j2[1, 0, 0] == 0.
    assert numpy.allclose(j0_j2[0, :, 0], calc_j0(STHOVL, 1., j0_parameters[:, 0])[0], atol=0.015)
    assert numpy.allclose(j0_j2[1, :, 0], calc_j2(STHOVL, 1., j2_parameters[:, 0])[0], atol=0.015)


def test_slater_derivatives_against_differences():
    radial_slater = form_radial_slater([("Mn", "3d"), ("Fe", "3d")])
    sthovl, kappa = STHOVL[:, na], numpy.array([[1.1, 0.9]])
    dder = calc_j0_j2_by_radial_slater(
        sthovl, kappa, radial_slater, flag_sthovl=True, flag_kappa=True)[1]
    step = 1e-6
    der_sthovl = (calc_j0_j2_by_radial_slater(sthovl + step, kappa, radial_slater)[0] -
                  calc_j0_j2_by_radial_slater(sthovl - step, kappa, radial_slater)[0]) / (2. * step)
    der_kappa = (calc_j0_j2_by_radial_slater(sthovl, kappa + step, radial_slater)[0] -
                 calc_j0_j2_by_radial_slater(sthovl, kappa - step, radial_slater)[0]) / (2. * step)
    # central differences: error of the order of step**2 and of the rounding
    assert numpy.allclose(dder["sthovl"], der_sthovl, atol=1e-8)
    assert numpy.allclose(dder["kappa"], der_kappa, atol=1e-8)


def test_form_factor_takes_slater_for_its_atoms_only():
    # Mn1 by Slater functions, Mn2 by the tables
    radial_slater = form_radial_slater([("Mn", "3d"), None])
    j0_parameters, j2_parameters = get_j0_j2_parameters(numpy.array(["Mn2+", "Mn2+"]))
    lande, kappa = numpy.array([[2.0, 2.0]]), numpy.array([[1.0, 1.0]])
    form_factor_slater, dder = calc_form_factor(
        STHOVL[:, na], lande, kappa, j0_parameters[:, na, :], j2_parameters[:, na, :],
        radial_slater=radial_slater, flag_kappa=True, flag_sthovl=True)
    form_factor = calc_form_factor(
        STHOVL[:, na], lande, kappa, j0_parameters[:, na, :], j2_parameters[:, na, :])[0]
    assert numpy.array_equal(form_factor_slater[:, 1], form_factor[:, 1])
    assert not numpy.allclose(form_factor_slater[:, 0], form_factor[:, 0], atol=1e-4, rtol=0.)
    assert numpy.allclose(form_factor_slater[:, 0], form_factor[:, 0], atol=0.02)
    assert numpy.all(numpy.isfinite(dder["kappa"])) and numpy.all(numpy.isfinite(dder["sthovl"]))


def test_loop_takes_coefficients_of_orbitals():
    loop = AtomRhoOrbitalRadialSlaterL.from_cif("\n".join([
        "loop_Mn1",
        "_atom_rho_orbital_radial_slater_n0",
        "_atom_rho_orbital_radial_slater_zeta0",
        "_atom_rho_orbital_radial_slater_coeff_3d",
        "_atom_rho_orbital_radial_slater_coeff_4s",
        "3 3.7 0.6 .",
        "3 1.4 0.5 0.",
        "4 1.0 . 1.0"]))
    assert loop.loop_name == "Mn1"
    assert loop.take_orbitals() == ["4s", "3d"]
    assert numpy.allclose(loop.get_radial_slater("3d"), [[3., 3.], [3.7, 1.4], [0.6, 0.5]])
    assert numpy.allclose(loop.get_radial_slater("4s"), [[4.], [1.], [1.]])
    assert [item.id for item in loop.items] == ["1", "2", "3"]

