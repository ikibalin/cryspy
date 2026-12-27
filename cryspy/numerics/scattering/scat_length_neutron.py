"""
:Constants:


:Functions:



"""

from cryspy.numerics.crystallography.atomic_vibrations import (
    apply_constraint_on_cell_by_type_cell as apply_constraint_on_cell_parameters_by_type_cell,
)
from cryspy.numerics.scattering.charge_form_factor import (
    get_atomic_symbol_ion_charge_isotope_number_by_ion_symbol,
)
from cryspy.numerics.scattering.database import DATABASE

CELL_ATTRIBUTES = ("length_a", "length_b", "length_c", "angle_alpha", "angle_beta", "angle_gamma")


def apply_constraint_on_cell_by_type_cell(cell, type_cell: str, it_coordinate_system_code: str):
    """Constrain the lengths and angles of a cell by its Bravais lattice.

    Undefined lengths become 1 Å and undefined angles 90 degrees; the
    lengths and angles fixed by the lattice are set, marked as
    constrained and not refined (the rules of the class Cell, which uses
    the same function on tuples).

    Parameters
    ----------
    cell : Cell
        The cell; it is changed in place.
    type_cell : str
        The Bravais lattice: "aP", "mP", "oP", "tP", "hP", "hR", "cP", ...
        (the first letter is the crystal family).
    it_coordinate_system_code : str
        For "hR": "h" for hexagonal axes, otherwise rhombohedral axes.
    """
    for name in CELL_ATTRIBUTES:
        if getattr(cell, name) is None:
            setattr(cell, name, 1. if name.startswith("length") else 90.)
    cell_param, cell_sigma, cell_ref, cell_constr = apply_constraint_on_cell_parameters_by_type_cell(
        tuple(getattr(cell, name) for name in CELL_ATTRIBUTES),
        tuple(getattr(cell, f"{name:}_sigma") for name in CELL_ATTRIBUTES),
        tuple(getattr(cell, f"{name:}_refinement") for name in CELL_ATTRIBUTES),
        type_cell, it_coordinate_system_code)
    for name, value, sigma, flag_refinement, flag_constraint in zip(
            CELL_ATTRIBUTES, cell_param, cell_sigma, cell_ref, cell_constr):
        if flag_constraint:
            setattr(cell, name, value)
            setattr(cell, f"{name:}_sigma", sigma)
            setattr(cell, f"{name:}_refinement", flag_refinement)
            setattr(cell, f"{name:}_constraint", True)


def get_scat_length_neutron(type_n: str):
    """Coherent neutron scattering length of an element or an isotope.

    Parameters
    ----------
    type_n : str
        Symbol of the element, of an ion ("Fe3+", the charge is ignored) or of
        an isotope ("57Fe"); the natural mixture of isotopes for an element.

    Returns
    -------
    complex
        Scattering length in 10^-12 cm (0.945 for Fe); the imaginary part
        describes absorption.
    """
    atomic_symbol, ion_charge, isotope_number = get_atomic_symbol_ion_charge_isotope_number_by_ion_symbol(type_n)
    if isotope_number is None:
        s_isotope = atomic_symbol
    else:
        s_isotope = f"{isotope_number:}{atomic_symbol:}"
    res = DATABASE["Isotopes"][("b_scat", s_isotope)]
    return res
