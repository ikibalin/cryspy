"""Ho2Ti2O7 single crystal (single_crystal.rcif): nuclear structure factors
and flipping ratios against the values tabulated when the test was written
(April 2022), and the derivatives of the integrated intensities of
flip_ratio.calc_iint against central finite differences."""
import os

import numpy
import pytest

import cryspy
from cryspy.numerics.scattering.flip_ratio import calc_iint

F_NUCL = numpy.array([
        25.32575171+1.71321270e-14j,   6.46451557+4.27787562e-15j,
         6.46451557+7.98266487e-15j, -14.39094569-1.81227764e-16j,
       -14.39094569-4.03490903e-15j,  29.95022452+0.00000000e+00j,
        14.91614642+3.22131211e-17j,  -7.17462107-1.41980682e-15j,
        -7.17462107-1.41980682e-15j,   7.17462107+4.43122378e-15j,
        -7.17462107+1.41980682e-15j,  -4.62228025+1.21406786e-15j,
        -4.62228025+6.98657921e-16j,  -4.62228025+1.21406786e-15j,
        -4.62228025+6.98657921e-16j, -15.79750462-6.99988380e-15j,
       -15.79750462-6.14086724e-15j,  15.79750462+4.13650382e-15j,
       -15.15393358-5.76301755e-15j, -15.15393358-2.93217829e-15j,
       -15.15393358-4.55663063e-15j,  -4.67315933-4.66603941e-15j,
        -4.67315933-6.94249991e-15j,   4.67315933+4.66906284e-15j,
        -8.31404207-8.05624966e-15j,  -8.31404207-2.44528612e-15j,
        20.21441843+4.21584414e-15j,  20.21441843+3.78633586e-15j,
       -20.21441843-2.75676700e-15j, -20.21441843+4.32563285e-16j,
         9.03919406+2.78969243e-15j,  -9.03919406-1.16098813e-14j,
        -9.03919406-1.26704033e-14j,   9.03919406+2.77494127e-15j,
        -3.35703226-1.11994029e-14j,  -3.35703226-6.49347834e-15j,
        -7.12374199-4.60105427e-15j,  -7.12374199-7.42070770e-16j,
         2.13603032+3.85538087e-15j,   2.13603032-2.03208742e-15j,
        -7.81819211-1.45821676e-15j,  -7.81819211-1.86624962e-15j,
       -23.1332461 -9.56680990e-16j, -23.1332461 -5.48695344e-15j,
         6.91800303+3.70447267e-15j,   6.91800303+1.46812268e-15j,
         6.91800303+3.70447267e-15j,   6.91800303+1.90299981e-15j,
         7.3152    +4.11042271e-15j,   7.3152    +3.59501277e-15j,
         7.3152    +1.00363785e-14j,   7.3152    +1.05517884e-14j,
        -1.53362782+1.30733740e-15j,   1.53362782-8.45068121e-16j,
         1.53362782+1.95881123e-15j,  -1.53362782-2.25797731e-15j,
        -9.46005795-8.07420293e-15j,  -9.46005795-3.30378553e-15j,
         7.3152    +5.80321703e-15j,   7.3152    -1.17675512e-15j,
         8.02173273+9.12070402e-15j,   8.02173273+3.46554990e-15j,
        -2.75770727-3.36779658e-15j,  -2.75770727-6.45440904e-16j,
        -2.75770727-2.76648498e-15j,  -2.75770727-4.73637592e-16j,
       -28.19373094-1.37667560e-14j, -28.19373094-9.44588638e-15j,
       -17.71295669-7.55307817e-15j, -17.71295669-3.10884060e-15j,
        13.93293164+3.04145384e-15j,  13.93293164+2.35424059e-15j,
       -13.93293164-4.92013640e-15j, -13.93293164+5.21013060e-15j,
        17.01850657+4.00265911e-15j, -17.01850657-5.25879488e-15j,
       -17.01850657-8.22932241e-15j,  17.01850657+3.83868657e-15j,
         6.53773232+1.67863034e-14j,   6.53773232+1.99646647e-14j,
        -6.53773232-9.65601459e-15j,  15.46397622+7.81458859e-15j,
        15.46397622+6.24106950e-15j,  15.46397622+8.29778541e-15j,
         9.98525868-1.64834779e-15j,   9.98525868-1.61613466e-15j,
       -25.10815601-8.42659440e-15j, -25.10815601-9.62921759e-15j,
        -5.8432822 -5.37104221e-15j,  -5.8432822 -5.69200029e-15j,
        -5.8432822 -7.94809190e-15j,  -5.8432822 -3.71626220e-15j,
         7.3152    +5.01239010e-15j,   7.3152    +6.10763621e-15j], dtype=complex)

FLIP_RATIO = numpy.array([
       0.67769245, 1.7400608 , 1.61654164, 0.92303798, 0.93245852,
       0.73714893, 0.40084516, 0.50707637, 0.50795978, 0.48982221,
       0.50707637, 1.32039548, 0.59300708, 0.5916218 , 1.20424258,
       0.26216475, 0.26492688, 0.82986437, 0.33546764, 0.33383482,
       1.12074955, 0.17855907, 0.17960172, 0.57088846, 0.17511859,
       0.17401576, 0.91998266, 0.92101488, 0.463532  , 0.46219096,
       0.93118655, 1.31636915, 1.2325219 , 0.92126681, 2.02369069,
       2.10804872, 1.2464412 , 1.1946929 , 1.5758018 , 1.57551678,
       1.0475533 , 1.02447433, 0.69226483, 0.69191805, 1.2232208 ,
       0.28342698, 0.28216954, 1.18997359, 0.14681338, 0.14755406,
       0.08987179, 0.09044616, 0.89966622, 1.5618064 , 1.43274175,
       0.91577276, 0.88814321, 0.90020169, 0.07214861, 0.07263155,
       1.06119519, 1.0503256 , 1.27122221, 0.58716649, 0.58641253,
       1.16313051, 0.7322256 , 0.73278371, 0.56721618, 0.56665512,
       0.91421339, 0.92236371, 0.30185899, 0.30081766, 0.96430564,
       1.05840772, 1.04005396, 0.96652207, 0.81260982, 0.83355983,
       0.1146756 , 0.47731122, 0.47819234, 0.51865214, 1.11041753,
       1.07842329, 0.6923462 , 0.69290315, 1.14664124, 0.07892507,
       0.07801952, 1.08325336, 0.0901045 , 0.09113749], dtype=float)


def load_ho2ti2o7():
    obj = cryspy.load_file(os.path.join(os.path.dirname(__file__), "single_crystal.rcif"))
    return obj, obj.crystal_ho2ti2o7, obj.diffrn_ho2ti2o7


def test_nuclear_structure_factors():
    _, crystal, diffrn = load_ho2ti2o7()
    index_hkl = numpy.array([[item.index_h, item.index_k, item.index_l]
                             for item in diffrn.diffrn_refln.items], dtype=int).transpose()
    f_nucl = numpy.asarray(crystal.calc_f_nucl(index_hkl)).ravel()
    # the tabulated values have 8-10 significant digits
    numpy.testing.assert_allclose(f_nucl, F_NUCL, rtol=0., atol=1e-6)


def test_flipping_ratios():
    obj, _, diffrn = load_ho2ti2o7()
    cryspy.rhochi_no_refinement(obj)
    flip_ratio = numpy.array([item.fr_calc for item in diffrn.diffrn_refln.items])
    numpy.testing.assert_allclose(flip_ratio, FLIP_RATIO, rtol=1e-6)


F_NUCL_SMALL = numpy.array([1.0+0.5j, 2.0-0.3j, 0.4+0.0j])
F_M_PERP_SMALL = numpy.array([[0.3+0.1j, 0.2j, -0.5+0.1j],
                              [0.1+0.0j, 0.4+0.2j, 0.3-0.2j],
                              [0.2-0.1j, 0.1+0.0j, 0.6+0.3j]])
AXIS_Z = numpy.array([0.1, 0.2, 0.97])
STEP = 1e-6


def take_iint(f_nucl=F_NUCL_SMALL, f_m_perp=F_M_PERP_SMALL, beam_polarization=0.9, **kwargs):
    return calc_iint(beam_polarization, 0.95, f_nucl, f_m_perp, AXIS_Z, **kwargs)


@pytest.mark.parametrize("i_way", [0, 1])  # intensity up, down
def test_iint_derivatives_by_finite_difference(i_way):
    result = take_iint(flag_f_nucl=True, flag_f_m_perp=True, flag_beam_polarization=True)
    dder = result[2 + i_way]

    def check(analytical, plus, minus):
        numerical = (plus[i_way] - minus[i_way]) / (2. * STEP)
        # central difference of a quadratic form: exact up to round-off
        numpy.testing.assert_allclose(analytical, numerical, rtol=1e-6, atol=1e-8)

    check(dder["beam_polarization"], take_iint(beam_polarization=0.9 + STEP), take_iint(beam_polarization=0.9 - STEP))
    check(dder["f_nucl_real"], take_iint(F_NUCL_SMALL + STEP), take_iint(F_NUCL_SMALL - STEP))
    check(dder["f_nucl_imag"], take_iint(F_NUCL_SMALL + 1j * STEP), take_iint(F_NUCL_SMALL - 1j * STEP))
    for i_xyz in range(3):
        shift = numpy.zeros((3, 1))
        shift[i_xyz] = STEP
        check(dder["f_m_perp_real"][i_xyz], take_iint(f_m_perp=F_M_PERP_SMALL + shift),
              take_iint(f_m_perp=F_M_PERP_SMALL - shift))
        check(dder["f_m_perp_imag"][i_xyz], take_iint(f_m_perp=F_M_PERP_SMALL + 1j * shift),
              take_iint(f_m_perp=F_M_PERP_SMALL - 1j * shift))
