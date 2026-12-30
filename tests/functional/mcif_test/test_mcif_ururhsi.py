import os

import numpy

import cryspy


def test_f_mag():
    """Magnetic structure factor of the mcif crystal (the value of
    cif.functions.calc_for_magcrystal.calc_f_mag, now deprecated)."""
    dir = os.path.dirname(__file__)
    f_name = os.path.join(dir, "1.0.2_URu0.96Rh0.04Si2.mcif")
    globaln = cryspy.file_to_globaln(f_name)
    mag_cif = globaln.crystal_5yOhtAoR

    index_hkl = numpy.array(
    [[1, 2, 0, 1, 0, 3, 2, 2, 4],
     [0, 0, 0, 1, 1, 0, 0, 1, 0],
     [1, 0, 2, 0, 1, 1, 2, 1, 0]], dtype=int)
    f_mag = mag_cif.calc_f_mag(index_hkl)
    assert abs(f_mag[2][0].real - (-2.22872*0.2695)) < 0.001

def test_refine_mcif():
    dir = os.path.dirname(__file__)
    f_name = os.path.join(dir, "pd_test.rcif")
    rhochi = cryspy.file_to_globaln(f_name)
    d_out = cryspy.rhochi_no_refinement(rhochi)
    chi_sq = d_out["chi_sq"]
    n_points = d_out["n_point"]
    assert chi_sq < 3036.0
    assert int(n_points) == 4901
