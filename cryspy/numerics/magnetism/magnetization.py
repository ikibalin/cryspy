"""Magnetization of a crystal: the sum of the moments of the atoms of its
unit cell per mass, in emu/g."""
import numpy
from scipy import constants

from cryspy.numerics.crystallography.local_susceptibility import calc_m_r_inv_m
from cryspy.numerics.magnetism.induced_moments import (
    calc_axial_rotations,
    calc_induced_moments_by_dictionary,
    take_induced_atom_index,
)
from cryspy.numerics.scattering.charge_form_factor import get_atom_name_ion_charge_shell
from cryspy.numerics.scattering.database import DATABASE
from cryspy.numerics.scattering.structure_factor_magnetic import take_symmetry_elements_by_dictionary

na = numpy.newaxis

# one mole of Bohr magnetons in emu/mol (N_A mu_B, 1 emu = 1e-3 J/T): a
# moment of 1 μB per unit cell of mass M (g/mol) is EMU_PER_MOL_MU_B / M emu/g
EMU_PER_MOL_MU_B = constants.N_A * constants.physical_constants["Bohr magneton"][0] * 1e3


def calc_unit_cell_mass(atom_type_symbol, atom_multiplicity, atom_occupancy) -> float:
    """Mass of the unit cell in g/mol (atomic mass units).

    Parameters
    ----------
    atom_type_symbol : numpy.ndarray
        Types of the atoms (n_atom,) as in atom_site: element with or
        without the charge ("Fe3+").
    atom_multiplicity : numpy.ndarray
        Number of the atoms in the unit cell (n_atom,).
    atom_occupancy : numpy.ndarray
        Occupancies (n_atom,).

    Returns
    -------
    float
        Sum of multiplicity * occupancy * atomic weight.
    """
    d_elements = DATABASE["Elements"]
    atomic_weight = numpy.array([
        float(d_elements[("Atomic weight", get_atom_name_ion_charge_shell(type_symbol)[0].capitalize())])
        for type_symbol in atom_type_symbol], dtype=float)
    return float(numpy.sum(atom_multiplicity * atom_occupancy * atomic_weight))


def calc_moment_of_unit_cell(moments, atom_multiplicity, atom_occupancy):
    """Moment of the unit cell (3, n_field) in μB from the moments of the
    copies of the atoms (3, n_field, n_symm, n_atom): every atom gives
    multiplicity * occupancy times the average moment of its copies (the
    centring translations and the inversion keep the moment)."""
    return (moments.mean(axis=2) * (atom_multiplicity * atom_occupancy)[na, na, :]).sum(axis=-1)


def calc_powder_field_directions(n_theta: int):
    """Directions of the field and their weights for the average of the
    magnetization along the field over the orientations of the grains of a
    powder.

    The polar angles are the n_theta positive nodes of the Gauss-Legendre
    quadrature of 2 n_theta nodes in cos theta, the azimuths 2 n_theta + 1
    evenly spaced ones: the hemisphere z >= 0 is enough, as the
    magnetization along the field does not change when the field changes
    sign (time reversal). The average is exact for the polynomials of the
    direction components up to the degree 2 n_theta (the susceptibility,
    degree 2, with every n_theta).

    Parameters
    ----------
    n_theta : int
        Number of the polar angles, at least 1.

    Returns
    -------
    tuple
        Unit vectors (3, n_theta (2 n_theta + 1)), Cartesian, and their
        weights (n_theta (2 n_theta + 1),), summing to 1.
    """
    cos_theta, weight_theta = numpy.polynomial.legendre.leggauss(2 * n_theta)
    cos_theta, weight_theta = cos_theta[n_theta:], weight_theta[n_theta:]
    sin_theta = numpy.sqrt(1. - numpy.square(cos_theta))
    n_phi = 2 * n_theta + 1
    phi = 2. * numpy.pi * (numpy.arange(n_phi) + 0.5) / n_phi
    direction = numpy.stack([
        sin_theta[:, na] * numpy.cos(phi)[na, :], sin_theta[:, na] * numpy.sin(phi)[na, :],
        numpy.broadcast_to(cos_theta[:, na], (n_theta, n_phi))], axis=0).reshape((3, -1))
    weight = numpy.broadcast_to(weight_theta[:, na] / n_phi, (n_theta, n_phi)).reshape(-1)
    return direction, weight


def calc_magnetization_by_dictionary(dict_crystal: dict, field_ccs, temperature,
                                     flag_atom_cef_parameters: bool = False):
    """Magnetization of a crystal induced by the field, in emu/g.

    Parameters
    ----------
    dict_crystal : dict
        Crystal dictionary with the models of the induced moments
        (susceptibility, g-tensor, table of moments).
    field_ccs : numpy.ndarray
        Magnetic field in T, shape (3, n_field), Cartesian x || a*, z || c.
    temperature : float or numpy.ndarray
        Temperature in K, scalar or (n_field,).
    flag_atom_cef_parameters : bool
        Give the derivatives over the Stevens parameters refined
        (flags_atom_cef_parameters).

    Returns
    -------
    tuple
        Magnetization vectors (3, n_field) in emu/g, Cartesian, and the
        dictionary of the derivatives: "atom_cef_parameters" in emu/g/meV,
        shape (3, n_field, 27, n_atom_cef), when they are asked and refined.
    """
    # the centring translations and the inversion do not change the moments:
    # the rotations of the reduced elements make all of them
    reduced_symm_elems = take_symmetry_elements_by_dictionary(dict_crystal)[0][:13]
    rotations = calc_m_r_inv_m(dict_crystal["unit_cell_parameters"], reduced_symm_elems)[0]
    moments, dder_moments = calc_induced_moments_by_dictionary(
        dict_crystal, field_ccs, temperature, calc_axial_rotations(rotations),
        flag_atom_cef_parameters=flag_atom_cef_parameters)
    atom_index = take_induced_atom_index(dict_crystal)
    atom_number = dict_crystal["atom_multiplicity"] * dict_crystal["atom_occupancy"]
    moment_cell = calc_moment_of_unit_cell(
        moments, dict_crystal["atom_multiplicity"][atom_index], dict_crystal["atom_occupancy"][atom_index])
    mass = calc_unit_cell_mass(
        dict_crystal["atom_type_symbol"], dict_crystal["atom_multiplicity"], dict_crystal["atom_occupancy"])
    dder = {}
    if "atom_cef_parameters" in dder_moments:
        atom_number_cef = atom_number[dict_crystal["atom_cef_index"]]
        dder["atom_cef_parameters"] = EMU_PER_MOL_MU_B / mass * (
            dder_moments["atom_cef_parameters"].mean(axis=2) * atom_number_cef[na, na, na, :])
    return EMU_PER_MOL_MU_B / mass * moment_cell, dder

