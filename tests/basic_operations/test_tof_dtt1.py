"""dtt1 of the conversion of d to time of flight from the flight path and 2theta."""
import numpy
import pytest
from scipy.constants import h, m_n

from cryspy.numerics.profiles.powder_diffraction_tof import calc_dtt1_by_flight_path


def test_dtt1_by_de_broglie_and_bragg():
    """t = L / v with v = h / (m_n lambda) and lambda = 2 d sin(theta)."""
    flight_path, ttheta, d = 12.8, numpy.radians(145.), 2.
    wavelength = 2. * d * numpy.sin(0.5 * ttheta) * 1e-10  # metres
    time = flight_path / (h / (m_n * wavelength)) * 1e6  # microseconds
    assert calc_dtt1_by_flight_path(flight_path, ttheta) * d == pytest.approx(time, rel=1e-6)


def test_dtt1_of_backscattering_bank():
    """At 2theta = 180 degrees dtt1 = 2 L m_n / h: 505.56 us/A per metre."""
    assert calc_dtt1_by_flight_path(numpy.array([1., 2.]), numpy.pi) == pytest.approx([505.557, 1011.114], abs=1e-3)
