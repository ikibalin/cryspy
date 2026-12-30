"""Loop pd2d_peak of a polarized 2D powder pattern (Fe3O4, 6 T).

The reference values come from an older implementation of CrysPy, which
wrote the coefficients of the intensity of a paramagnetic phase
I(alpha) = |F_N|^2 + f_m_p_sin_sq sin^2(alpha) +- P cross_sin sin^2(alpha)
(alpha is the angle between Q and the field) to the loop pd2d_peak with
two decimals; it differs from the present one by up to 3e-4 relative
(older constants), hence the tolerances.
"""
import os

import numpy
import pytest

import cryspy

F_NAME = os.path.join(
    os.path.dirname(__file__), "Fe3O4_150K_6T_powder_2d_test", "Fe3O4_150K_6.0T.rcif")

# (h, k, l): (|F_N|^2, f_m_p_sin_sq, cross_sin)
D_REFERENCE = {
    (1, 1, 1): (9.77, 180.72, 84.03),
    (2, 2, 0): (58.36, 48.60, -106.52),
    (3, 1, 1): (158.76, 2.94, 43.20),
    (2, 2, 2): (11.09, 148.80, -81.25),
    (4, 0, 0): (674.47, 276.61, 863.87),
    (3, 3, 1): (0.50, 77.15, 12.42),
    (4, 2, 2): (55.97, 21.27, -69.00),
    (5, 1, 1): (225.54, 1.30, 34.30),
    (4, 4, 0): (1675.51, 12.96, 294.66),
    (5, 3, 1): (9.70, 35.41, 37.07),
}


def test_pd2d_peak_against_older_implementation():
    obj = cryspy.load_file(F_NAME)
    cryspy.rhochi_no_refinement(obj)
    experiment = [item for item in obj.items if type(item).__name__ == "Pd2d"][0]
    peaks = [item for item in experiment.items if type(item).__name__ == "Pd2dPeakL"]
    assert len(peaks) == 1
    assert not any(type(item).__name__ == "PdPeakL" for item in experiment.items)
    peak = peaks[0]
    d_index = {(h, k, l): ind for ind, (h, k, l) in enumerate(
        zip(peak.index_h, peak.index_k, peak.index_l))}
    f_nucl_sq = numpy.array(peak.f_nucl_sq, dtype=float)
    i_plus_perp = numpy.array(peak.intensity_plus_perp, dtype=float)
    i_minus_perp = numpy.array(peak.intensity_minus_perp, dtype=float)
    i_plus_par = numpy.array(peak.intensity_plus_par, dtype=float)
    i_minus_par = numpy.array(peak.intensity_minus_par, dtype=float)
    # beam polarization 1, ideal flipper: I+- = |F_N|^2 + f_m_p_sin_sq +- cross_sin at Q
    # perpendicular to the field
    for hkl, (ref_f_nucl_sq, ref_sin_sq, ref_cross) in D_REFERENCE.items():
        ind = d_index[hkl]
        assert f_nucl_sq[ind] == pytest.approx(ref_f_nucl_sq, rel=5e-4, abs=0.006)
        assert 0.5 * (i_plus_perp[ind] + i_minus_perp[ind]) - f_nucl_sq[ind] == \
            pytest.approx(ref_sin_sq, rel=5e-4, abs=0.006)
        assert 0.5 * (i_plus_perp[ind] - i_minus_perp[ind]) == pytest.approx(ref_cross, rel=5e-4, abs=0.006)
    # cubic Fe3O4: the induced moments are parallel to the field, so at Q
    # parallel to the field only the nuclear scattering is left
    assert numpy.allclose(i_plus_par, f_nucl_sq, rtol=1e-10, atol=1e-10)
    assert numpy.allclose(i_minus_par, f_nucl_sq, rtol=1e-10, atol=1e-10)
