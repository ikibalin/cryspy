"""One structure factor for neutrons and X-rays
(structure_factor.calc_f_by_scattering_length, calc_f_nucl, calc_f_charge)."""
import numpy

from cryspy.numerics.scattering.structure_factor import calc_f_charge, calc_f_nucl

# P1: the identity only; one atom at (0.25, 0, 0) in a cubic cell a = 4 Å
D_ARGUMENT = {
    "index_hkl": numpy.array([[1, 2, 0], [0, 0, 1], [0, 0, 1]]),
    "reduced_symm_elems": numpy.array([[0], [0], [0], [1], [1], [0], [0], [0], [1], [0], [0], [0], [1]]),
    "centrosymmetry": False, "centrosymmetry_position": None,
    "translation_elems": numpy.array([[0], [0], [0], [1]]),
    "unit_cell_parameters": numpy.array([4., 4., 4., 0.5 * numpy.pi, 0.5 * numpy.pi, 0.5 * numpy.pi]),
    "atom_fract_xyz": numpy.array([[0.25], [0.], [0.]]), "atom_occupancy": numpy.array([0.5]),
    "atom_b_iso": numpy.array([0.4]), "atom_beta": numpy.zeros((6, 1))}


def expected_f(scattering_length):
    """b occ exp(-B s^2) exp(-2 pi i h x), s = sin(theta)/lambda = |H|/(2a);
    the sign of the phase is the one of CrysPy (calc_pr1)."""
    index_hkl = D_ARGUMENT["index_hkl"]
    sthovl = numpy.sqrt(numpy.square(index_hkl).sum(axis=0)) / 8.
    return scattering_length * 0.5 * numpy.exp(-0.4 * numpy.square(sthovl)) * numpy.exp(
        -2j * numpy.pi * 0.25 * index_hkl[0])


def test_nuclear_structure_factor_of_one_atom():
    f_nucl, dder = calc_f_nucl(scat_length_neutron=numpy.array([0.6]), **D_ARGUMENT)
    assert numpy.allclose(f_nucl, expected_f(0.6)) and dder == {}


def test_xray_structure_factor_with_a_constant_form_factor_and_dispersion():
    """A form factor constant over sin(theta)/lambda plus a dispersion gives
    the structure factor of that complex scattering length; the kept result
    follows a change of the dispersion."""
    dict_in_out = {}
    d_xray = {"table_sthovl": numpy.array([0., 2.]), "table_atom_scattering_amplitude": numpy.array([[3., 3.]])}
    f_charge = calc_f_charge(atom_dispersion=numpy.array([0.1 + 0.2j]), dict_in_out=dict_in_out,
                             **d_xray, **D_ARGUMENT)[0]
    assert numpy.allclose(f_charge, expected_f(3.1 + 0.2j))
    assert dict_in_out["f_charge"] is f_charge
    f_charge = calc_f_charge(atom_dispersion=numpy.array([0.5j]), dict_in_out=dict_in_out,
                             flag_use_precalculated_data=True, flag_atom_dispersion=True, **d_xray, **D_ARGUMENT)[0]
    assert numpy.allclose(f_charge, expected_f(3. + 0.5j))
