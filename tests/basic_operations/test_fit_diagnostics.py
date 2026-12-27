"""Signatures of misfit on synthetic Gaussian powder patterns and reflections
with known errors (shift, width, scale, background, a missing peak,
extinction)."""
import numpy
import pytest

from cryspy.numerics.fit_diagnostics import (
    calc_chi_sq_decrease,
    calc_residual_level,
    diagnose_flip_ratios,
    diagnose_powder_profile,
    diagnose_single_crystal,
    find_unexplained_peaks,
)
from cryspy.numerics.profiles.powder_peaks import find_pattern_peaks

TTHETA = numpy.linspace(10., 120., 5501)
PEAKS = numpy.linspace(15., 115., 21)


def pattern(shift=0., width=0.15, scale=1., cell_strain=0., extra=None, background=100.):
    """Gaussian peaks of equal area on a flat background; cell_strain moves
    the peaks as tan(theta) (a wrong cell)."""
    y_net = numpy.zeros_like(TTHETA)
    for position in PEAKS:
        theta = numpy.radians(position) / 2.
        centre = position + shift + numpy.degrees(2. * cell_strain * numpy.tan(theta))
        y_net += scale * 2000. * numpy.exp(-0.5 * ((TTHETA - centre) / width) ** 2) / width
    if extra is not None:
        y_net += 3000. * numpy.exp(-0.5 * ((TTHETA - extra) / width) ** 2)
    return y_net, y_net + background


def diagnose(y_obs, **kwargs):
    net, y_calc = pattern()
    sigma = numpy.sqrt(numpy.maximum(y_obs, 1.))
    return dict(diagnose_powder_profile(TTHETA, y_obs, sigma, y_calc, net, **kwargs))


def test_perfect_model_has_no_signature():
    _, y_obs = pattern()
    assert set(diagnose(y_obs)) == {"FIT"}


def test_zero_shift():
    _, y_obs = pattern(shift=0.03)
    d_sign = diagnose(y_obs)
    assert "zero shift" in d_sign["SHIFT"] and "+0.03" in d_sign["SHIFT"]


def test_cell_shift_grows_with_tan_theta():
    _, y_obs = pattern(cell_strain=0.0005)
    assert "unit cell" in diagnose(y_obs)["SHIFT"]


def test_broader_peaks():
    _, y_obs = pattern(width=0.18)
    assert "broader" in diagnose(y_obs)["WIDTH"]


def test_scale_and_background():
    _, y_obs = pattern(scale=1.3, background=110.)
    d_sign = diagnose(y_obs)
    assert "1.3 times" in d_sign["SCALE"]
    assert "too low" in d_sign["BACKGROUND"]



def test_intensities_are_not_judged_from_peaks_much_wider_than_observed():
    """Calculated peaks twice as wide as the observed ones, of the same
    areas: the intensity ratio of the linear expansion of the residual is
    biased (0.74), and SCALE was reported after the scale had been refined
    (a session of R&R). The intensities are judged after the width."""
    _, y_obs = pattern(width=0.075)
    d_sign = diagnose(y_obs)
    assert "narrower" in d_sign["WIDTH"] and "judged after the width is fitted" in d_sign["WIDTH"]
    assert not {"SCALE", "INTENSITY_TREND", "INTENSITY_SCATTER"} & set(d_sign)


def test_scale_is_found_with_a_small_misfit_of_the_width():
    _, y_obs = pattern(width=0.14, scale=1.3)
    d_sign = diagnose(y_obs)
    assert "1.3 times" in d_sign["SCALE"]
    assert "judged after" not in d_sign.get("WIDTH", "")

def test_missing_peak():
    _, y_obs = pattern(extra=62.3)
    assert "62.3" in diagnose(y_obs)["UNEXPLAINED_PEAK"]


def test_unexplained_peaks_are_the_peaks_of_the_shared_finder():
    """Only the peaks where the model has no intensity are unexplained, and
    they are found by powder_peaks.find_pattern_peaks (one peak finder for the
    indexing, the k search and the diagnosis)."""
    net, y_calc = pattern()
    # 62.3: no calculated peak there; PEAKS[5] + 0.1 = 40.1: on a calculated peak
    y_obs = y_calc + 3000. * (numpy.exp(-0.5 * ((TTHETA - 62.3) / 0.15) ** 2)
                              + numpy.exp(-0.5 * ((TTHETA - PEAKS[5] - 0.1) / 0.15) ** 2))
    sigma = numpy.sqrt(numpy.maximum(y_obs, 1.))
    l_peak = find_unexplained_peaks(TTHETA, y_obs, sigma, y_calc, net, max_peaks=None)
    y_level = y_calc + calc_residual_level(TTHETA, y_obs, sigma, y_calc, net)
    l_shared = find_pattern_peaks(TTHETA, y_obs, sigma, y_level, min_sigma=5.)
    assert len(l_peak) == 1
    assert l_peak[0] in l_shared
    assert abs(l_peak[0][0] - 62.3) < 0.005
    assert find_unexplained_peaks(TTHETA, y_calc, sigma, y_calc, net) == []


def test_misfit_of_the_background_alone_gives_no_unexplained_peaks():
    """A calculated background 60 counts too low (R&R started a NaCl pattern
    with the background 0): the maxima of the noise between the peaks rose
    above the calculated pattern, and the diagnosis reported unexplained
    peaks there. The peaks are measured from the level of the residual (a
    line under the peaks); a narrow and a broad peak on the same misfit are
    found, the broad one once (not every maximum of the noise on its top)."""
    net, y_calc = pattern()
    y_true = y_calc + 60.
    y_obs = y_true + numpy.random.default_rng(7).normal(size=TTHETA.size) * numpy.sqrt(y_true)
    sigma = numpy.sqrt(y_true)
    assert find_unexplained_peaks(TTHETA, y_obs, sigma, y_calc, net, max_peaks=None) == []
    y_extra = 3000. * numpy.exp(-0.5 * ((TTHETA - 62.3) / 0.15) ** 2)
    # diffuse: about 7 times wider than the calculated peaks, between those at 90 and 95 degrees
    y_broad = 300. * numpy.exp(-0.5 * ((TTHETA - 92.5) / 1.) ** 2)
    l_peak = find_unexplained_peaks(TTHETA, y_obs + y_extra + y_broad, sigma, y_calc, net, max_peaks=None)
    assert len(l_peak) == 2
    (narrow, _), (broad, _) = l_peak  # the strongest first
    assert abs(narrow - 62.3) < 0.02  # a step of the pattern
    assert abs(broad - 92.5) < 0.5


def test_level_of_the_residual_stays_under_dense_unexplained_peaks():
    """Magnetic satellites the model leaves out overlap at large angles so
    densely that no point between them is background (a running median of
    the residual rose there to the satellites): the level of the residual,
    the misfit of the background (60 counts and a slope), stays under them."""
    net, y_calc = pattern()
    y_misfit = 60. + 0.5 * (TTHETA - 10.)
    y_true = y_calc + y_misfit
    y_obs = y_true + numpy.random.default_rng(3).normal(size=TTHETA.size) * numpy.sqrt(y_true)
    y_dense = sum(500. * numpy.exp(-0.5 * ((TTHETA - centre) / 0.3) ** 2) for centre in numpy.arange(100.2, 120., 0.6))
    level = calc_residual_level(TTHETA, y_obs + y_dense, numpy.sqrt(y_true), y_calc, net)
    assert numpy.allclose(level, y_misfit, atol=3.)  # the sigma of the counts: 13 to 17


def test_intensity_trend_points_to_displacement_parameters():
    net, y_calc = pattern()
    # observed intensities fall off faster: exp(-2 B s^2) with B = 1 A^2
    sthovl = numpy.sin(numpy.radians(TTHETA) / 2.) / 1.5
    y_obs = (y_calc - 100.) * numpy.exp(-2. * sthovl ** 2) + 100.
    d_sign = diagnose(y_obs, sthovl=sthovl)
    assert "larger displacement parameters" in d_sign["INTENSITY_TREND"]
    assert "magnetic intensity missing" in d_sign["INTENSITY_TREND"]


def reflections():
    rng = numpy.random.default_rng(1)
    index_hkl = rng.integers(-6, 7, size=(3, 300))
    sthovl = numpy.linalg.norm(index_hkl, axis=0) / 20. + 0.05
    i_calc = rng.uniform(1., 1000., 300)
    return index_hkl, sthovl, i_calc


def test_single_crystal_extinction():
    index_hkl, sthovl, i_calc = reflections()
    i_obs = i_calc / (1. + 0.002 * i_calc)  # secondary extinction
    i_sigma = 0.02 * i_obs + 1.
    d_sign = dict(diagnose_single_crystal(index_hkl, i_obs, i_sigma, i_calc, sthovl, n_parameter=10))
    assert "extinction" in d_sign["EXTINCTION"]
    assert "30 per parameter" in d_sign["DATA"]


def test_single_crystal_worst_reflection():
    index_hkl, sthovl, i_calc = reflections()
    i_obs = i_calc.copy()
    i_obs[7] = 3. * i_obs[7] + 100.
    i_sigma = 0.02 * i_obs + 1.
    d_sign = dict(diagnose_single_crystal(index_hkl, i_obs, i_sigma, i_calc, sthovl))
    hkl = " ".join(str(int(value)) for value in index_hkl[:, 7])
    assert d_sign["WORST"].startswith(f"reflections with the largest (I_obs - I_calc)/sigma: ({hkl})")
    assert "EXTINCTION" not in d_sign and "INTENSITY_TREND" not in d_sign


def test_single_crystal_satellites_without_intensity():
    """Satellites (fractional indices) measured but not calculated: the
    model lacks the magnetic structure; their indices are printed as they are."""
    index_hkl, sthovl, i_calc = reflections()
    index_hkl = index_hkl.astype(float)
    index_hkl[2, :20] += 0.5
    i_calc[:20] = 0.
    i_obs = i_calc.copy()
    i_obs[:20] = 500.
    i_sigma = 0.02 * i_obs + 1.
    d_sign = dict(diagnose_single_crystal(index_hkl, i_obs, i_sigma, i_calc, sthovl))
    assert d_sign["NO_INTENSITY"].startswith("20 of 300 observed reflections have no calculated intensity")
    assert "20 of them have fractional indices" in d_sign["NO_INTENSITY"]
    assert "EXTINCTION" not in d_sign and "SCALE" not in d_sign
    i_calc[:20] = 1e-25  # rounding noise of a vanishing structure factor is no intensity either
    d_sign = dict(diagnose_single_crystal(index_hkl, i_obs, i_sigma, i_calc, sthovl))
    assert "NO_INTENSITY" in d_sign and "EXTINCTION" not in d_sign and "SCALE" not in d_sign
    hkl = " ".join(f"{value:g}" for value in index_hkl[:, 0])
    assert f"({hkl})" in d_sign["NO_INTENSITY"] and ".5)" in d_sign["WORST"]


def test_single_crystal_full_model_has_no_missing_intensity():
    index_hkl, sthovl, i_calc = reflections()
    d_sign = dict(diagnose_single_crystal(index_hkl, i_calc, 0.02 * i_calc + 1., i_calc, sthovl))
    assert "NO_INTENSITY" not in d_sign


def test_flip_ratios_without_magnetic_signal():
    index_hkl = numpy.array([[1, 0, 0], [0, 1, 0], [1, 1, 1]]).transpose()
    d_sign = dict(diagnose_flip_ratios(index_hkl, numpy.array([1.2, 0.9, 1.1]),
                                       numpy.full(3, 0.02), numpy.ones(3), numpy.full(3, 0.2)))
    assert "NO_MAGNETIC_SIGNAL" in d_sign


def test_single_crystal_high_chi_sq_with_low_r_f2_is_sigma():
    """chi_sq/n = 94 with R_F2 = 4 % (TbTe3) is a good fit with sigmas that
    are too small after the data reduction, not a wrong model."""
    index_hkl, sthovl, i_calc = reflections()
    rng = numpy.random.default_rng(7)
    i_obs = i_calc * (1. + 0.04 * rng.standard_normal(i_calc.size))
    i_sigma = 0.004 * i_calc  # sigmas 10 times smaller than the errors
    d_sign = dict(diagnose_single_crystal(index_hkl, i_obs, i_sigma, i_calc, sthovl))
    assert "SIGMA" in d_sign and "not to a wrong model" in d_sign["SIGMA"]
    assert d_sign["FIT"].startswith("chi_sq/n = ") and "R_F2 = 3." in d_sign["FIT"]
    d_sign = dict(diagnose_single_crystal(index_hkl, i_obs, 0.04 * i_calc, i_calc, sthovl))
    assert "SIGMA" not in d_sign


def test_single_crystal_integer_reflections_without_intensity_point_to_k_zero():
    """64 % of the reflections of an R-3m crystal had no calculated intensity
    at integer indices, and NO_INTENSITY gave no hint: magnetic reflections
    with k = (0, 0, 0) (or a wrong space group) are named."""
    index_hkl, sthovl, i_calc = reflections()
    i_calc[:30] = 0.
    i_obs = i_calc.copy()
    i_obs[:30] = 300.
    d_sign = dict(diagnose_single_crystal(index_hkl, i_obs, 0.02 * i_obs + 1., i_calc, sthovl))
    assert "30 of them have integer indices" in d_sign["NO_INTENSITY"]
    assert "k = (0, 0, 0)" in d_sign["NO_INTENSITY"] and "fractional" not in d_sign["NO_INTENSITY"]


def test_centring_forbidden_reflections():
    """C: h + k odd is forbidden; R (hexagonal axes): -h + k + l not 3n."""
    from cryspy.numerics.crystallography.magnetic_k_symmetry import flag_centring_forbidden
    shift_c = [(0., 0., 0.), (0.5, 0.5, 0.)]
    index_hkl = numpy.array([[1, 0, 0], [1, 1, 0], [0, 0, 1], [0.5, 0, 0]]).transpose()
    assert list(flag_centring_forbidden(index_hkl, shift_c)) == [True, False, False, False]
    shift_r = [(0., 0., 0.), (2 / 3, 1 / 3, 1 / 3), (1 / 3, 2 / 3, 2 / 3)]
    index_hkl = numpy.array([[0, 0, l] for l in (2, 3, 8, 9, 10)]).transpose()
    assert list(flag_centring_forbidden(index_hkl, shift_r)) == [True, False, True, False, True]


def test_no_intensity_forbidden_by_the_centring_is_not_k_zero():
    """An R-3m crystal: the reflections without intensity were (0 0 2),
    (0 0 8), (0 0 10), forbidden by the R centring; they were taken for
    k = 0, which keeps the centring and cannot give them."""
    index_hkl, sthovl, i_calc = reflections()
    index_hkl = index_hkl.astype(float)
    index_hkl[:, :10] = numpy.array([[0, 0, 2]] * 10).transpose()
    i_calc[:10] = 0.
    i_obs = i_calc.copy()
    i_obs[:10] = 300.
    shift_r = [(0., 0., 0.), (2 / 3, 1 / 3, 1 / 3), (1 / 3, 2 / 3, 2 / 3)]
    d_sign = dict(diagnose_single_crystal(index_hkl, i_obs, 0.02 * i_obs + 1., i_calc, sthovl,
                                          centring_shift=shift_r))
    assert "10 of them have integer indices forbidden by the centring" in d_sign["NO_INTENSITY"]
    assert "k = (0, 0, 0)" not in d_sign["NO_INTENSITY"]


def test_integer_k_of_the_reflections_forbidden_by_the_centring():
    """R (hexagonal axes): every forbidden reflection belongs to k = (0, 0, 1)
    or -k; C: to (0, 1, 0); fractional and allowed ones give 0."""
    from cryspy.numerics.crystallography.magnetic_k_symmetry import take_centring_k
    shift_r = [(0., 0., 0.), (2 / 3, 1 / 3, 1 / 3), (1 / 3, 2 / 3, 2 / 3)]
    index_hkl = numpy.array([[0, 0, 1], [0, 0, 2], [1, 0, 0], [0, 0, 3], [0, 0, 0.5]]).transpose()
    assert take_centring_k(index_hkl, shift_r).transpose().tolist() == [
        [0, 0, 1], [0, 0, 1], [0, 0, 1], [0, 0, 0], [0, 0, 0]]
    shift_c = [(0., 0., 0.), (0.5, 0.5, 0.)]
    assert take_centring_k(numpy.array([[1, 0, 0], [1, 1, 0]]).transpose(), shift_c).transpose().tolist() == [
        [0, 1, 0], [0, 0, 0]]


def test_chi_sq_decrease_of_parameters_not_refined():
    """A residual that is a step of two parameters along their derivatives
    is removed by refining them: the decrease is the whole chi_sq and the
    step is found; a derivative orthogonal to the residual gives nothing,
    and points without sigma are left out."""
    x = numpy.linspace(-3., 3., 201)
    derivatives = numpy.array([numpy.exp(-x ** 2), x * numpy.exp(-x ** 2)])
    sigma = numpy.full(x.size, 0.1)
    residual = 0.3 * derivatives[0] - 0.2 * derivatives[1]
    decrease, step = calc_chi_sq_decrease(residual, sigma, derivatives)
    assert decrease == pytest.approx(numpy.sum(numpy.square(residual / sigma)), rel=1e-10)
    assert numpy.allclose(step, [0.3, -0.2])
    decrease, _ = calc_chi_sq_decrease(derivatives[0], sigma, derivatives[1:])  # even vs odd
    assert decrease == pytest.approx(0., abs=1e-8)
    sigma[:10] = 0.
    decrease, step = calc_chi_sq_decrease(residual + numpy.where(sigma > 0, 0., 5.), sigma, derivatives)
    assert numpy.allclose(step, [0.3, -0.2])


def test_origin_of_an_asymmetry_decides_the_next_step():
    """An asymmetry of all the peaks is the instrumental one (p1-p4); with
    reflections of some hkl broad too (SELECTIVE_WIDTH) it is first that of
    stacking faults."""
    from cryspy.assistant.diagnostics import form_profile_steps
    text = form_profile_steps({"ASYMMETRY"})
    assert text.startswith("the peak asymmetry") and "pd_instr_reflex_asymmetry p1, p2" in text
    text = form_profile_steps({"ASYMMETRY", "SELECTIVE_WIDTH"})
    assert text.startswith("the asymmetric and broad reflections of some hkl: stacking faults first")
    assert "add_stacking_fault" in text


def test_broad_unexplained_peak_is_named_diffuse():
    """A missing peak of the width of the others is a reflection; one four
    times wider (FWHM ratio of the Gaussians) is diffuse scattering, as of
    stacking faults."""
    _, y_obs = pattern(extra=62.3)
    text = diagnose(y_obs)["UNEXPLAINED_PEAK"]
    assert "times wider" not in text and "diffuse" not in text
    _, y_obs = pattern()
    y_obs = y_obs + 3000. * numpy.exp(-0.5 * ((TTHETA - 62.3) / 0.6) ** 2)
    text = diagnose(y_obs)["UNEXPLAINED_PEAK"]
    ratio = float(text.split("sigma, ")[1].split(" times wider")[0])
    assert ratio == pytest.approx(4., rel=0.05)
    assert "diffuse scattering: the reflections of layers with stacking faults" in text
