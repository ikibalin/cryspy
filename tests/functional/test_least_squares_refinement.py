"""The refinement by the least squares of the residuals (the default
method of rhochi_rietveld_refinement): the residual vector of every kind of
experiment and the independence of the scale of chi_sq."""
import os

import numpy
import pytest

import cryspy
from cryspy.refinement.by_dictionary import form_residual_vector, rhochi_calc_chi_sq_by_dictionary

DIR = os.path.dirname(__file__)
L_FILE = [
    os.path.join(DIR, "PbSO4_unpol_powder_test", "main.rcif"),  # 1D powder
    os.path.join(DIR, "Ho2Ti2O7_5K_1T_powder_1d_test", "main.rcif"),  # polarized: sum and difference
    os.path.join(DIR, "HoTi_single_test", "main.rcif"),  # flip ratios
    os.path.join(DIR, "Fe3O4_150K_6T_powder_2d_test", "Fe3O4_150K_6.0T.rcif"),  # 2D powder (points without data)
    os.path.join(DIR, "moment_models", "magnetization_and_flip_ratios.rcif"),  # magnetization
]


@pytest.mark.parametrize("file_name", L_FILE)
def test_residual_vector_is_the_chi_sq(file_name):
    """The sum of squares of the residuals is chi_sq (with the punishment),
    one residual per point or reflection of chi_sq."""
    rcif = cryspy.load_file(file_name)
    global_dict = rcif.get_dictionary()
    dict_in_out: dict = {}
    result = rhochi_calc_chi_sq_by_dictionary(global_dict, dict_in_out=dict_in_out)
    vector = form_residual_vector(global_dict, dict_in_out)
    assert float(vector @ vector) == pytest.approx(result.chi_sq, rel=1e-9)
    n_residual = sum(dict_exp["residual"].size for dict_exp in dict_in_out.values())
    assert n_residual == vector.size


def load_pbso4_scaled(factor: float):
    rcif = cryspy.load_file(L_FILE[0])
    experiment = [block for block in rcif.items if type(block).__name__ == "Pd"][0]
    experiment.range.ttheta_max = 60.
    meas = experiment.pd_meas
    meas.numpy_intensity_sigma = numpy.array(meas.intensity_sigma, dtype=float) * factor
    meas.numpy_to_items()
    rcif.fix_variables()
    resolution = experiment.pd_instr_resolution
    resolution.u, resolution.v, resolution.w = 0.3, -0.2, 0.2
    for name in ("u", "v", "w"):
        setattr(resolution, f"{name}_refinement", True)
    for point in experiment.pd_background.items:
        point.intensity_refinement = True
    experiment.phase.items[0].scale_refinement = True
    return rcif, experiment


def take_values_and_sigmas(experiment) -> tuple:
    resolution = experiment.pd_instr_resolution
    l_item = [(resolution, name) for name in ("u", "v", "w")] + [(experiment.phase.items[0], "scale")] + \
        [(point, "intensity") for point in experiment.pd_background.items]
    return (numpy.array([getattr(item, name) for item, name in l_item], dtype=float),
            numpy.array([getattr(item, f"{name}_sigma") for item, name in l_item], dtype=float))


def test_refinement_does_not_depend_on_the_scale_of_chi_sq():
    """testRR has sigmas of 0.1 under counts of 100, so chi_sq is 1e9 or
    more. The least squares (the default) refine the parameters to the same
    chi_sq and values (within their sigmas) whatever the scale of the
    sigmas, and the sigmas of the parameters scale with them."""
    l_chi_sq, l_value, l_sigma = [], [], []
    for factor in (1., 0.01):
        rcif, experiment = load_pbso4_scaled(factor)
        result = cryspy.rhochi_rietveld_refinement_with_parameters(rcif, "least_squares")
        l_chi_sq.append(result["chi_sq"] * factor ** 2)
        value, sigma = take_values_and_sigmas(experiment)
        l_value.append(value)
        l_sigma.append(sigma / factor)
    assert l_chi_sq[1] == pytest.approx(l_chi_sq[0], rel=1e-5)
    assert numpy.all(numpy.abs(l_value[1] - l_value[0]) <= l_sigma[0] + 1e-9), l_value
    assert numpy.allclose(l_sigma[1], l_sigma[0], rtol=1e-2, atol=1e-12), l_sigma


def test_mosaicity_refined_alone_from_its_limit():
    """The mosaicity of HoTi from 0, its lower limit: the first trust region
    of scipy is proportional to the start values, and the mosaicity stayed
    at 2e-10 with chi_sq 2627.5; the Gauss-Newton step of its own
    (take_start_off_bounds) gives the minimum of main.rcif."""
    rcif = cryspy.load_file(L_FILE[2])
    rcif.fix_variables()
    extinction = rcif.diffrn_expho2ti2o7.extinction
    extinction.mosaicity = 0.
    extinction.mosaicity_refinement = True
    result = cryspy.rhochi_rietveld_refinement_with_parameters(rcif, "least_squares")
    assert result["chi_sq"] == pytest.approx(1135.53, abs=0.05)
    assert extinction.mosaicity == pytest.approx(2872.7, rel=1e-3)
