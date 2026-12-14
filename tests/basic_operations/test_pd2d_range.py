"""The range of a 2D powder pattern (Pd2d.get_dictionary).

The pattern is measured on a grid of gamma and nu. The range is optional, as
for 1D powder: without it the whole grid is used. A range in 2theta and phi
(the files before the gamma-nu grid) cannot cut the grid, so its points
outside the range are excluded, as the exclusions in 2theta and phi are.
"""
import os

import numpy
import pytest

import cryspy

DIR_FE3O4 = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                         "functional", "Fe3O4_150K_6T_powder_2d_test")

# gamma 10, 20, 30, 40 degrees; nu 0, 10, 20 degrees
GRID = """;
 3 10.0 20.0 30.0 40.0
 0.0 1.0 2.0 3.0 4.0
 10.0 5.0 6.0 7.0 8.0
 20.0 9.0 10.0 11.0 12.0
;"""
GRID_SIGMA = """;
 3 10.0 20.0 30.0 40.0
 0.0 1.0 1.0 1.0 1.0
 10.0 1.0 1.0 1.0 1.0
 20.0 1.0 1.0 1.0 1.0
;"""


def take_pd2d(range_lines: str, meas_lines: str = ""):
    """Pd2d of a 4x3 grid with zero offsets and the given range."""
    # the mandatory categories of Pd2d, with the measured grid
    if meas_lines == "":
        meas_lines = (f"_pd2d_meas_gamma_nu_intensity\n{GRID}\n"
                      f"_pd2d_meas_gamma_nu_intensity_sigma\n{GRID_SIGMA}\n")
    text = f"""data_pnd
_setup_wavelength 0.84
_setup_field 1.0
_setup_offset_gamma 0.0
_setup_offset_nu 0.0
_setup_radiation neutrons

_diffrn_radiation_polarization 0.0
_diffrn_radiation_efficiency 1.0

_pd2d_background_gamma_nu_intensity
;
 2 0.0 50.0
 -10.0 0.0 0.0
 30.0 0.0 0.0
;

_pd2d_instr_resolution_u 0.1
_pd2d_instr_resolution_v 0.0
_pd2d_instr_resolution_w 0.1
_pd2d_instr_resolution_x 0.0
_pd2d_instr_resolution_y 0.0

{range_lines}

loop_
_phase_label
_phase_scale
Fe3O4 1.0

{meas_lines}
"""
    return cryspy.str_to_globaln(text).items[0]


RANGE_GAMMA_NU = ("_range_gamma_min 15.0\n_range_gamma_max 45.0\n"
                  "_range_nu_min -1.0\n_range_nu_max 15.0")


def test_without_range_the_whole_grid_is_used():
    pd2d = take_pd2d(RANGE_GAMMA_NU)
    pd2d.items.remove(pd2d.range)
    d_pd2d = pd2d.get_dictionary()
    assert numpy.allclose(d_pd2d["gamma"] * 180. / numpy.pi, [10., 20., 30., 40.])
    assert numpy.allclose(d_pd2d["nu"] * 180. / numpy.pi, [0., 10., 20.])
    assert d_pd2d["signal_exp"].shape == (2, 4, 3)
    assert not numpy.any(d_pd2d["excluded_points"])


def test_range_in_gamma_and_nu_cuts_the_grid():
    d_pd2d = take_pd2d(RANGE_GAMMA_NU).get_dictionary()
    assert numpy.allclose(d_pd2d["gamma"] * 180. / numpy.pi, [20., 30., 40.])
    assert numpy.allclose(d_pd2d["nu"] * 180. / numpy.pi, [0., 10.])
    assert numpy.allclose(d_pd2d["signal_exp"][0], [[2., 6.], [3., 7.], [4., 8.]])


def test_range_in_2theta_and_phi_excludes_the_points_outside():
    d_pd2d = take_pd2d("_range_2theta_min 15.0\n_range_2theta_max 35.0\n"
                       "_range_phi_min -5.0\n_range_phi_max 5.0").get_dictionary()
    # the grid stays whole
    assert d_pd2d["signal_exp"].shape == (2, 4, 3)
    # with zero offsets nu = 0 gives 2theta = gamma and phi = 0; nu of 10 and
    # 20 degrees give phi above 25 degrees: only gamma of 20 and 30 degrees
    # at nu = 0 are inside
    expected_excluded = numpy.ones((4, 3), dtype=bool)
    expected_excluded[1, 0] = False
    expected_excluded[2, 0] = False
    assert numpy.array_equal(d_pd2d["excluded_points"], expected_excluded)


def test_pattern_in_2theta_and_phi_is_an_error_with_the_way_out():
    meas_lines = (f"_pd2d_meas_2theta_phi_intensity_plus\n{GRID}\n"
                  f"_pd2d_meas_2theta_phi_intensity_plus_sigma\n{GRID_SIGMA}\n"
                  f"_pd2d_meas_2theta_phi_intensity_minus\n{GRID}\n"
                  f"_pd2d_meas_2theta_phi_intensity_minus_sigma\n{GRID_SIGMA}\n")
    pd2d = take_pd2d(RANGE_GAMMA_NU, meas_lines=meas_lines)
    with pytest.raises(cryspy.RcifFormatError, match="_pd2d_meas_gamma_nu_intensity"):
        pd2d.get_dictionary()


def test_file_of_2022_tells_what_to_change():
    """main.rcif (2022) reads its gamma-nu pattern from pnd_data.rcif.

    Its range is in 2theta and phi: the dictionary is formed. Its offset is
    of 2theta and its background is a grid of 2theta and phi, neither is
    used for a gamma-nu grid: a warning names the offsets and the
    calculation names the background to give.
    """
    global_object = cryspy.load_file(os.path.join(DIR_FE3O4, "main.rcif"))
    with pytest.warns(cryspy.CrysPyWarning, match="_setup_offset_gamma"):
        d_pd2d = global_object.get_dictionary()["pd2d_pnd"]
    assert d_pd2d["signal_exp_plus"].shape[1:] == (731, 241)
    assert 0 < numpy.sum(~d_pd2d["excluded_points"]) < 731 * 241
    with pytest.warns(cryspy.CrysPyWarning, match="_setup_offset_gamma"), \
            pytest.raises(cryspy.RcifFormatError, match="_pd2d_background_gamma_nu_intensity"):
        cryspy.rhochi_no_refinement(global_object)


def test_file_without_a_gamma_nu_pattern_tells_what_to_give():
    """test.rcif (2022) has its pattern as _pd2d_meas_2theta_phi_intensity_up,
    a name CrysPy does not read: the experiment has no measured pattern."""
    global_object = cryspy.load_file(os.path.join(DIR_FE3O4, "test.rcif"))
    with pytest.warns(cryspy.CrysPyWarning, match="_setup_offset_gamma"), \
            pytest.raises(cryspy.RcifFormatError, match="_pd2d_meas_gamma_nu_intensity"):
        cryspy.rhochi_no_refinement(global_object)
