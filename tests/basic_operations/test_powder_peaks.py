"""Background with the fewest points and the peaks of a measured powder
pattern (numerics.profiles.powder_peaks)."""
import os

import numpy

import cryspy
from cryspy.cif.categories.pd_background import PdBackgroundL
from cryspy.cif.categories.pd_meas import PdMeas, PdMeasL
from cryspy.numerics.profiles.powder_peaks import (
    MIN_DISTANCE_BACKGROUND,
    calc_background_point_indices,
    calc_peak_widths,
    find_pattern_peaks,
    flag_single_peaks,
)

L_PEAK = (25.3, 47.81, 88.2)  # positions of the peaks (degrees)


def make_pattern(seed: int = 3):
    """A pattern of 0.05 degree steps: a background with a bend at low
    angle (air scattering), three Gaussian peaks and Poisson noise."""
    rng = numpy.random.default_rng(seed)
    ttheta = numpy.arange(10., 120., 0.05)
    background = 200. + 0.5 * ttheta + 400. * numpy.exp(-(ttheta - 10.) / 6.)
    peaks = sum(3000. * numpy.exp(-0.5 * numpy.square((ttheta - position) / 0.15)) for position in L_PEAK)
    intensity = rng.poisson(background + peaks).astype(float)
    return ttheta, intensity, numpy.sqrt(numpy.maximum(intensity, 1.)), background


def test_fewest_background_points_follow_the_background():
    ttheta, _, _, background = make_pattern()
    index = calc_background_point_indices(ttheta, background, tolerance=5.)
    deviation = numpy.abs(background - numpy.interp(ttheta, ttheta[index], background[index]))
    assert 4 <= index.size <= 15 and deviation.max() < 15.
    # about 5 degrees apart: half of it only where the background bends
    assert numpy.diff(ttheta[index]).min() >= 0.5 * MIN_DISTANCE_BACKGROUND
    assert numpy.count_nonzero(numpy.diff(ttheta[index]) < MIN_DISTANCE_BACKGROUND) <= 2
    # a straight background needs the ends only
    assert list(calc_background_point_indices(ttheta, 100. + ttheta, tolerance=1.)) == [0, ttheta.size - 1]


def test_peaks_of_a_measured_pattern():
    ttheta, intensity, sigma, background = make_pattern()
    l_peak = find_pattern_peaks(ttheta, intensity, sigma, background)
    assert len(l_peak) == 3
    for (position, height), expected in zip(l_peak, L_PEAK):
        assert abs(position - expected) < 0.02 and height > 50.


def test_background_points_of_a_measured_pattern():
    ttheta, intensity, sigma, background = make_pattern()
    pd_meas = PdMeasL()
    pd_meas.items = [PdMeas(ttheta=float(x), intensity=float(y), intensity_sigma=float(s))
                     for x, y, s in zip(ttheta, intensity, sigma)]
    pd_background = PdBackgroundL()
    pd_background.define_points(pd_meas, step_ttheta=2.)
    position = numpy.array(pd_background.ttheta, dtype=float)
    assert 3 <= position.size <= 20  # not one point at every measured 2theta
    interpolated = pd_background.interpolate_by_points(ttheta)
    far_from_peaks = numpy.min(numpy.abs(ttheta[:, numpy.newaxis] - numpy.array(L_PEAK)), axis=1) > 2.
    # within a few percent of the true background away from the peaks
    assert numpy.median(numpy.abs(interpolated - background)[far_from_peaks] / background[far_from_peaks]) < 0.05


def test_peak_with_a_flat_top_is_found():
    # a measured peak of polarized data (sum of up and down, Ho2Ti2O7, 0.2
    # degree steps): its top lies on two points, the highest intensity at
    # 7.6 and the highest significance at 7.8 (sigma differs point by point)
    top = numpy.array([2475., 5218., 7691., 7546., 5053., 2627.])
    top_sigma = numpy.array([119.2, 140.8, 162.5, 154., 111.7, 94.])
    ttheta = numpy.round(numpy.arange(5., 10.01, 0.2), 6)
    intensity = numpy.full(ttheta.size, 1500.)
    sigma = numpy.full(ttheta.size, 40.)
    index_top = int(numpy.argmin(numpy.abs(ttheta - 7.2)))
    intensity[index_top:index_top + top.size] = top
    sigma[index_top:index_top + top.size] = top_sigma
    l_peak = find_pattern_peaks(ttheta, intensity, sigma, numpy.full(ttheta.size, 1500.))
    assert len(l_peak) == 1
    assert abs(l_peak[0][0] - 7.69) < 0.05  # parabola through 7.4, 7.6, 7.8


def test_widths_of_single_peaks_and_blends():
    # Gaussian peaks of FWHM 0.3 degrees and a blend of two of them 0.35
    # degrees apart: its width is that of the group
    ttheta = numpy.arange(10., 80., 0.02)
    fwhm = 0.3
    gauss_sigma = fwhm / (2. * numpy.sqrt(2. * numpy.log(2.)))
    l_single = (15., 22., 31., 38., 47., 55., 64., 71.)
    intensity = 100. + sum(1000. * numpy.exp(-0.5 * numpy.square((ttheta - position) / gauss_sigma))
                           for position in l_single + (42., 42.35))
    position = numpy.array(sorted(l_single + (42.175, )))
    widths = calc_peak_widths(ttheta, intensity, numpy.full(ttheta.size, 100.), position)
    flag_blend = position == 42.175
    assert numpy.allclose(widths[~flag_blend], fwhm, atol=0.01)
    assert widths[flag_blend][0] > 2. * fwhm
    assert list(flag_single_peaks(position, widths)) == list(~flag_blend)


def test_width_of_a_peak_next_to_a_neighbour_is_measured_on_its_free_side():
    # two Gaussian peaks of FWHM 0.3 degrees 0.4 degrees apart (as 20.95 and
    # 21.63 degrees of a measured pattern of broader peaks): the valley
    # between them is above half of the weaker one, so its half height is
    # found only on its free side; the width is twice that half width, not
    # the width of the pair
    ttheta = numpy.arange(18., 25., 0.01)
    fwhm = 0.3
    gauss_sigma = fwhm / (2. * numpy.sqrt(2. * numpy.log(2.)))
    intensity = (100. + 1000. * numpy.exp(-0.5 * numpy.square((ttheta - 21.) / gauss_sigma))
                 + 600. * numpy.exp(-0.5 * numpy.square((ttheta - 21.4) / gauss_sigma)))
    widths = calc_peak_widths(ttheta, intensity, numpy.full(ttheta.size, 100.), [21., 21.4])
    assert numpy.allclose(widths, fwhm, atol=0.02)


def test_single_peaks_of_low_angles_are_kept_when_high_angles_are_blends():
    # single peaks of the Caglioti width (FWHM^2 = U tan^2 + V tan + W:
    # flat at low angles, steep at high ones) every 3 degrees; above 70
    # degrees two of three peaks are blends twice as wide. A straight line
    # through the widths, pulled up by the high angles, takes the single
    # peaks below 33 degrees for blends: the indexing would lose its first
    # lines. The 20 lines of the lowest angles, those of the indexing, are
    # all right (at high angles, where most peaks are blends, a blend may
    # pass for a single peak)
    position = numpy.arange(20., 140., 3.)
    tan_theta = numpy.tan(numpy.radians(0.5 * position))
    single = numpy.sqrt(0.5 * tan_theta ** 2 - 0.3 * tan_theta + 0.15)
    flag_blend = (position > 70.) & (numpy.arange(position.size) % 3 != 0)
    widths = numpy.where(flag_blend, 2. * single, single)
    flag_single = flag_single_peaks(position, widths)
    assert list(flag_single[:20]) == list(~flag_blend[:20])


def test_background_points_of_an_experiment_without_background():
    # Pd.define_background_points makes pd_background when there is none
    file_name = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(__file__))), "examples",
                             "rhochi_polarized_powder_1d_Ho2Ti2O7_5K_1T",
                             "rhochi_polarized_powder_1d_Ho2Ti2O7_5K_1T.rcif")
    experiment = cryspy.load_file(file_name).pd_powder1
    experiment.items.remove(experiment.pd_background)
    experiment.define_background_points(step_ttheta=2.)
    assert experiment.is_attribute("pd_background")
    assert len(experiment.pd_background.items) >= 2
