"""Indexing of the lines of a powder pattern (numerics.profiles.powder_indexing):
the cells of every lattice system are found from their lines."""
import numpy
import pytest

from cryspy.numerics.profiles.powder_indexing import (
    D_CENTRING_MULTIPLICITY,
    calc_centring_flags,
    calc_lattice_q,
    calc_m20_per_freedom,
    index_powder_lines,
)

WAVELENGTH = 1.54


def take_reciprocal_metric(cell) -> numpy.ndarray:
    a, b, c = cell[:3]
    alpha, beta, gamma = numpy.radians(cell[3:])
    g_direct = numpy.array([[a * a, a * b * numpy.cos(gamma), a * c * numpy.cos(beta)],
                            [a * b * numpy.cos(gamma), b * b, b * c * numpy.cos(alpha)],
                            [a * c * numpy.cos(beta), b * c * numpy.cos(alpha), c * c]])
    return numpy.linalg.inv(g_direct)


@pytest.mark.parametrize("system, cell", [
    ("cubic", (5.43, 5.43, 5.43, 90., 90., 90.)),
    ("tetragonal", (4.0, 4.0, 6.5, 90., 90., 90.)),
    ("hexagonal", (3.2, 3.2, 5.2, 90., 90., 120.)),
    ("orthorhombic", (8.48, 5.40, 6.96, 90., 90., 90.)),
    ("monoclinic", (7.1, 4.9, 8.3, 90., 104.5, 90.))])
def test_cell_of_every_system_is_found(system, cell):
    """The first 20 lines of the primitive lattice with errors of 0.005
    degree give the cell (the axes of the orthorhombic one in any order;
    the monoclinic one reduced: shortest a, c and beta >= 90)."""
    rng = numpy.random.default_rng(1)
    q_value = calc_lattice_q(take_reciprocal_metric(cell), (2. * numpy.sin(numpy.radians(80.)) / WAVELENGTH) ** 2)
    ttheta = numpy.degrees(2. * numpy.arcsin(WAVELENGTH * numpy.sqrt(q_value[:20]) / 2.))
    ttheta += rng.normal(0., 0.005, ttheta.size)
    best = index_powder_lines(ttheta, WAVELENGTH, 0.02)[0]
    assert best["system"] == system and best["n_indexed"] == 20 and best["m20"] > 50.
    assert numpy.allclose(sorted(best["cell"][:3]), sorted(cell[:3]), rtol=2e-3)
    assert numpy.allclose(sorted(best["cell"][3:]), sorted(cell[3:]), atol=0.05)


def test_too_few_lines():
    assert index_powder_lines([20., 30., 40.], WAVELENGTH) == []


@pytest.mark.parametrize("system, centring, cell", [
    ("cubic", "F", (10.27, 10.27, 10.27, 90., 90., 90.)),
    ("cubic", "I", (8.0, 8.0, 8.0, 90., 90., 90.)),
    ("tetragonal", "I", (4.0, 4.0, 9.5, 90., 90., 90.)),
    ("hexagonal", "R", (4.9, 4.9, 13.8, 90., 90., 120.)),
    ("orthorhombic", "C", (5.0, 7.7, 6.1, 90., 90., 90.))])
def test_centred_cell_is_found(system, centring, cell):
    """The lines allowed by a lattice centring give the conventional cell
    with that centring, in the highest symmetry of the lattice: the F cubic
    lattice is not given as the I tetragonal or R hexagonal one."""
    rng = numpy.random.default_rng(2)
    q_max = (2. * numpy.sin(numpy.radians(70.)) / WAVELENGTH) ** 2
    q_value = calc_lattice_q(take_reciprocal_metric(cell), q_max, centring)
    ttheta = numpy.degrees(2. * numpy.arcsin(WAVELENGTH * numpy.sqrt(q_value[:20]) / 2.))
    ttheta += rng.normal(0., 0.005, ttheta.size)
    l_cell = index_powder_lines(ttheta, WAVELENGTH, 0.02)
    best = l_cell[0]
    assert (best["system"], best["centring"]) == (system, centring)
    assert best["n_indexed"] == best["n_line"] and best["m20"] > 20.
    assert numpy.allclose(sorted(best["cell"][:3]), sorted(cell[:3]), rtol=2e-3)
    # the same lattice in a lower symmetry is not given again
    volume_primitive = best["volume"] / D_CENTRING_MULTIPLICITY[centring]
    for d_cell in l_cell[1:]:
        if d_cell["n_indexed"] == d_cell["n_line"]:
            volume = d_cell["volume"] / D_CENTRING_MULTIPLICITY[d_cell["centring"]]
            assert abs(volume - volume_primitive) > 1e-2 * volume_primitive


def test_centring_conditions():
    """Integral reflection conditions (International Tables A, Table 2.2.13.1)."""
    index_hkl = numpy.array([[1, 1, 1], [2, 0, 0], [1, 1, 0], [1, 0, 0], [1, 0, 1]]).transpose()
    assert list(calc_centring_flags("F", index_hkl)) == [True, True, False, False, False]
    assert list(calc_centring_flags("I", index_hkl)) == [False, True, True, False, True]
    assert list(calc_centring_flags("C", index_hkl)) == [True, True, True, False, False]
    # R obverse, hexagonal axes: -h + k + l = 3n
    assert list(calc_centring_flags("R", numpy.array([[1, 0, 1], [0, 1, 2], [0, 0, 3], [0, 0, 1]]).transpose())) \
        == [True, True, True, False]


def test_zero_shift_is_refined_with_the_cell():
    """Lines shifted by a zero shift of 0.2 degrees (a measured pattern of an
    unknown zero shift) give the cell and the zero shift when it is
    refined (Q(2theta - z) = Q - z dQ/d(2theta), as ITO and TREOR); the
    systems of one or two parameters keep the test fast."""
    cell = (4.0, 4.0, 6.5, 90., 90., 90.)
    l_system = ("cubic", "hexagonal", "tetragonal")
    rng = numpy.random.default_rng(3)
    q_value = calc_lattice_q(take_reciprocal_metric(cell), (2. * numpy.sin(numpy.radians(80.)) / WAVELENGTH) ** 2)
    ttheta = numpy.degrees(2. * numpy.arcsin(WAVELENGTH * numpy.sqrt(q_value[:20]) / 2.))
    ttheta += 0.2 + rng.normal(0., 0.005, ttheta.size)
    best = index_powder_lines(ttheta, WAVELENGTH, 0.05, l_system=l_system, flag_zero_shift=True)[0]
    assert best["system"] == "tetragonal" and best["n_indexed"] == 20 and best["m20"] > 30.
    assert best["zero"] == pytest.approx(0.2, abs=0.01)
    assert numpy.allclose(sorted(best["cell"][:3]), sorted(cell[:3]), rtol=2e-3)
    # a known zero shift is kept: the cell of the shifted lines fits worse
    kept = index_powder_lines(ttheta, WAVELENGTH, 0.05, l_system=l_system)
    assert all(d_cell["zero"] == 0. for d_cell in kept)
    assert not kept or kept[0]["m20"] < best["m20"]


def test_broad_lines_refine_a_bounded_number_of_trial_cells(monkeypatch):
    """Broad lines of polarized Ho2Ti2O7 (F d -3 m, a = 10.27 Å, 0.84 Å, u
    near 20) with four lines at high angles: thousands of orthorhombic trial
    cells index the check lines, and refining all of them took minutes per
    lattice system. Only those of the smallest misfit are refined, and the
    cubic F cell is still found."""
    import cryspy.numerics.profiles.powder_indexing as powder_indexing
    ttheta = numpy.array([8.06, 9.34, 13.32, 15.61, 18.84, 20.54, 23.2, 24.55, 26.75, 28.07, 31.26, 34.08,
                          36.58, 43.64, 71.72, 79.6])
    tolerance = numpy.array([0.127, 0.127, 0.135, 0.145, 0.163, 0.175, 0.194, 0.205, 0.223, 0.235, 0.263,
                             0.290, 0.314, 0.387, 0.737, 0.858])
    q_obs = powder_indexing.calc_q_by_ttheta(ttheta, 0.84)
    q_tolerance = powder_indexing.calc_q_tolerance(ttheta, 0.84, tolerance)
    l_call = []
    refine_parameters = powder_indexing.refine_parameters
    monkeypatch.setattr(powder_indexing, "refine_parameters",
                        lambda *args, **kwargs: l_call.append(1) or refine_parameters(*args, **kwargs))
    powder_indexing.search_system("orthorhombic", q_obs, q_tolerance, None)
    assert len(l_call) == powder_indexing.MAX_TRIAL_CELLS  # 17406 before
    d_cubic = powder_indexing.search_system("cubic", q_obs, q_tolerance, None)[0]
    assert d_cubic["centring"] == "F" and d_cubic["n_indexed"] == ttheta.size
    assert 1. / numpy.sqrt(d_cubic["param"][0]) == pytest.approx(10.27, rel=0.01)


def test_cubic_cell_comes_before_monoclinic_of_the_same_lines():
    """The 16 single peaks of polarized Ho2Ti2O7 (F d -3 m, a = 10.27 Å,
    0.84 Å; broad peaks, M20 below 10): a monoclinic P cell of a fourth of
    the primitive volume indexes them all with M20 8.3 by its four
    parameters, the cubic F cell with 8.1, and R&R took the monoclinic
    one. Ranked by M20 per degree of freedom, M20 (n - p)/n, the cubic
    cell comes first."""
    ttheta = numpy.array([8.059, 9.34, 13.318, 15.611, 18.844, 20.544, 23.202, 24.554, 28.073, 31.258, 34.078,
                          36.583, 43.639, 74.502, 75.708, 76.36])
    tolerance = numpy.array([0.1268, 0.1269, 0.1353, 0.1449, 0.1632, 0.1746, 0.1942, 0.2049, 0.2345, 0.2632,
                             0.2898, 0.3143, 0.3871, 0.7783, 0.7967, 0.8068])
    l_cell = index_powder_lines(ttheta, 0.84, tolerance)
    best = l_cell[0]
    assert (best["system"], best["centring"], best["n_indexed"]) == ("cubic", "F", 16)
    assert best["cell"][0] == pytest.approx(10.27, rel=0.002)
    assert best["m20_per_freedom"] == pytest.approx(best["m20"] * 15. / 16.)
    d_monoclinic = next(d_cell for d_cell in l_cell if d_cell["system"] == "monoclinic")
    assert d_monoclinic["m20"] > best["m20"]  # M20 alone ranked the monoclinic cell first


def test_m20_per_freedom():
    assert calc_m20_per_freedom(8., 16, 4) == pytest.approx(6.)
    assert calc_m20_per_freedom(8., 4, 5) == 0.
