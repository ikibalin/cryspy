import os

import numpy

import cryspy
from cryspy.numerics.scattering.structure_factor import (
    calc_f_m_perp_ordered_by_dictionary,
)


def test_tbte_mcif():
    dir = os.path.dirname(__file__)
    f_name = os.path.join(dir, "TbTe_63_467m.mcif")
    rhochi = cryspy.file_to_globaln(f_name)
    d_rhochi = rhochi.get_dictionary()
    d_crystal = d_rhochi["crystal_tbte"]

    dict_in_out = {}
    dict_in_out["index_hkl"] = numpy.array(
        [
            [
                1,
            ],
            [
                1,
            ],
            [
                0,
            ],
        ],
        dtype=float,
    )
    f_m_perp_o, dder = calc_f_m_perp_ordered_by_dictionary(
        d_crystal, dict_in_out, flag_use_precalculated_data=False
    )
    flag = numpy.any(f_m_perp_o != 0.0)
    assert flag


def test_refine_mcif_2k():
    dir = os.path.dirname(__file__)
    f_name = os.path.join(dir, "2k.rcif")
    rhochi = cryspy.file_to_globaln(f_name)
    cryspy.rhochi_no_refinement(rhochi)
    cell = rhochi.crystal_s2k.cell
    assert cell.type_cell.startswith("o")


def test_refine_mcif_1k():
    dir = os.path.dirname(__file__)
    f_name = os.path.join(dir, "1k.rcif")
    rhochi = cryspy.file_to_globaln(f_name)
    d_out = cryspy.rhochi_no_refinement(rhochi)
    crystal = rhochi.crystal_s1k
    assert numpy.isclose(crystal.atom_site_moment["Gd_2"].crystalaxis_y, 0.0)
    d_out = cryspy.rhochi_rietveld_refinement(rhochi)
    # hexagonal cell: -5.867 before the fix of the ordered moments in oblique
    # cells (the moment components were normalised twice); chi_sq is the same
    # because only the size of the moment changes
    assert numpy.isclose(
        crystal.atom_site_moment["Gd_2"].crystalaxis_x, -6.5478353, rtol=1e-5
    )
    assert d_out["chi_sq"] <= 57741.0
