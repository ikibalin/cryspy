"""Propagation vectors that explain the unexplained peaks of a powder
pattern (numerics.profiles.powder_k_search)."""
import numpy

from cryspy.numerics.profiles.powder_k_search import (
    calc_lattice_points,
    calc_satellite_ttheta,
    form_commensurate_k_candidates,
    form_k_text,
    rank_k_candidates,
)

CUBIC = numpy.array([5., 5., 5., 0.5 * numpy.pi, 0.5 * numpy.pi, 0.5 * numpy.pi])
WAVELENGTH = 1.5
RANGE = (10., 100.)


def test_satellites_of_a_simple_cell():
    index = calc_lattice_points(CUBIC, 0.5)
    ttheta = calc_satellite_ttheta(index, (0.5, 0., 0.), CUBIC, WAVELENGTH, (5., 100.))
    # the first satellite (1/2 0 0): d = 10 Å
    assert abs(ttheta[0] - numpy.degrees(2. * numpy.arcsin(WAVELENGTH / 20.))) < 1e-3
    # a body-centred lattice keeps h + k + l even only
    index_i = calc_lattice_points(CUBIC, 0.5, centring_shift=((0., 0., 0.), (0.5, 0.5, 0.5)))
    assert numpy.all(numpy.mod(index_i.sum(axis=0), 2) == 0)


def test_k_of_the_satellites_is_found():
    index = calc_lattice_points(CUBIC, 1.)
    satellite = calc_satellite_ttheta(index, (0.5, 0.5, 0.), CUBIC, WAVELENGTH, RANGE)[:8]
    l_rank = rank_k_candidates(satellite + 0.01, 0.05, CUBIC, WAVELENGTH, RANGE)
    best = l_rank[0]
    # (1/2, 1/2, 0) or a vector of its star in the cubic cell
    assert sorted(numpy.abs(best["k"])) == [0., 0.5, 0.5] and best["matched"].size == 8
    assert form_k_text(best["k"]).count("1/2") == 2


def test_random_peaks_are_not_explained():
    rng = numpy.random.default_rng(7)
    l_rank = rank_k_candidates(rng.uniform(*RANGE, 3), 0.02, CUBIC, WAVELENGTH, RANGE)
    assert all(d_k["matched"].size < 3 for d_k in l_rank)


def test_forbidden_reflections_are_k_zero():
    l_rank = rank_k_candidates([30.0, 45.0, 60.0], 0.05, CUBIC, WAVELENGTH, RANGE,
                               forbidden_ttheta=[30.01, 44.98, 60.02, 80.])
    assert numpy.all(l_rank[0]["k"] == 0.) and l_rank[0]["matched"].size == 3


def test_candidates_are_distinct():
    l_k = form_commensurate_k_candidates()
    l_key = {min(tuple(numpy.round(numpy.mod(s * k, 1.), 6)) for s in (1., -1.)) for k in l_k}
    assert len(l_key) == len(l_k) and not any(numpy.all(k == 0.) for k in l_k)
