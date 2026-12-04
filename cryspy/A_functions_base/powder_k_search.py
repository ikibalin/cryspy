"""Propagation vectors that explain the peaks of a powder pattern the
crystal does not explain (satellites of a magnetic structure or of a
superstructure).

A satellite of the propagation vector k is at H ± k, H a vector of the
reciprocal lattice of the centred cell (the centring allows it; the other
extinctions of the space group do not hold for magnetic scattering). Its
position follows from the cell: sin(theta)/lambda = |H ± k|/2 (``unit_cell``)
and 2theta = 2 arcsin(lambda sin(theta)/lambda).

A candidate k is scored by the number of the unexplained peaks within
``tolerance`` of one of its satellites minus the number expected by
chance: a k with many satellites matches many peaks anyway (the share of the
range covered by the windows of its satellites times the number of peaks).
It is significant when the Poisson probability to match as many peaks by
chance, times the number of candidates tested (many candidates: the best one
matches some peaks anyway), is below SIGNIFICANCE.
k = 0 tests the reflections of the lattice the space group forbids
(magnetic with k = 0, or a lower symmetry).

Coordinates of k are in the conventional reciprocal basis (as the
indices of the reflections); 2theta in degrees, the wavelength in Å.
"""
from fractions import Fraction
from itertools import product

import numpy
from scipy.stats import poisson

from cryspy.A_functions_base.unit_cell import calc_sthovl_by_unit_cell_parameters

L_COMPONENT = (0., 1. / 4., 1. / 3., 1. / 2.)  # commensurate components tested
SIGNIFICANCE = 0.05  # probability of the match by chance among all candidates


def form_commensurate_k_candidates() -> list:
    """k ≠ 0 with components 0, 1/4, 1/3, 1/2 (the second and the third
    also negative: in an oblique cell (1/2, -1/2, 0) is not (1/2, 1/2, 0)),
    k and -k counted once."""
    l_k, l_key = [], set()
    for k_a, k_b, k_c in product(L_COMPONENT, L_COMPONENT, L_COMPONENT):
        for sign_b, sign_c in product((1., -1.), (1., -1.)):
            k_vector = numpy.array([k_a, sign_b * k_b, sign_c * k_c])
            if not numpy.any(k_vector):
                continue
            key = min(tuple(numpy.round(numpy.mod(s * k_vector, 1.), 6)) for s in (1., -1.))
            if key not in l_key:
                l_key.add(key)
                l_k.append(k_vector)
    return l_k


def calc_lattice_points(unit_cell_parameters, sthovl_max: float, centring_shift=((0., 0., 0.),)) -> numpy.ndarray:
    """Integer H (3, n) of the reciprocal lattice of the centred cell
    (H·t integer for every centring translation t) with
    sin(theta)/lambda ≤ sthovl_max + the length of the largest k (0.5 of
    the reciprocal axes), H = 0 included."""
    a, b, c = (float(value) for value in unit_cell_parameters[:3])
    l_max = [int(numpy.ceil(2. * (sthovl_max + 0.5) * length)) + 1 for length in (a, b, c)]
    grid = numpy.array(numpy.meshgrid(*[numpy.arange(-n, n + 1) for n in l_max], indexing="ij")).reshape(3, -1)
    flag = numpy.ones(grid.shape[1], dtype=bool)
    for shift in centring_shift:
        phase = numpy.asarray(shift, dtype=float) @ grid
        flag &= numpy.abs(phase - numpy.round(phase)) < 1e-6
    grid = grid[:, flag]
    sthovl = calc_sthovl_by_unit_cell_parameters(grid.astype(float), unit_cell_parameters)[0]
    return grid[:, sthovl <= sthovl_max + 1.]


def calc_satellite_ttheta(index_lattice, k_vector, unit_cell_parameters, wavelength: float,
                          ttheta_range: tuple) -> numpy.ndarray:
    """Sorted distinct 2theta (degrees) of the satellites H ± k in the range."""
    k_vector = numpy.asarray(k_vector, dtype=float)[:, numpy.newaxis]
    index = numpy.concatenate([index_lattice + k_vector, index_lattice - k_vector], axis=1)
    sthovl = calc_sthovl_by_unit_cell_parameters(index, unit_cell_parameters)[0]
    flag = (sthovl > 0.) & (wavelength * sthovl < 1.)
    ttheta = numpy.degrees(2. * numpy.arcsin(wavelength * sthovl[flag]))
    ttheta = ttheta[(ttheta >= ttheta_range[0]) & (ttheta <= ttheta_range[1])]
    return numpy.unique(numpy.round(ttheta, 4))


def score_k_vector(peak_ttheta, satellite_ttheta, tolerance, ttheta_range: tuple) -> dict:
    """{"matched": indices of the peaks within tolerance (n_peak,) of a
    satellite, "n_chance": peaks expected there by chance, "score"}."""
    peak_ttheta = numpy.asarray(peak_ttheta, dtype=float)
    tolerance = numpy.broadcast_to(numpy.asarray(tolerance, dtype=float), peak_ttheta.shape)
    if satellite_ttheta.size == 0:
        return {"matched": numpy.array([], dtype=int), "n_chance": 0., "score": 0.}
    distance = numpy.min(numpy.abs(peak_ttheta[:, numpy.newaxis] - satellite_ttheta[numpy.newaxis, :]), axis=1)
    matched = numpy.flatnonzero(distance <= tolerance)
    # share of the range within the windows of the satellites (the windows may overlap)
    edges = numpy.stack([satellite_ttheta - numpy.mean(tolerance), satellite_ttheta + numpy.mean(tolerance)], axis=1)
    covered, end = 0., -numpy.inf
    for low, high in edges:
        low = max(low, end)
        if high > low:
            covered += high - low
            end = high
    share = min(covered / max(ttheta_range[1] - ttheta_range[0], 1e-9), 1.)
    n_chance = share * peak_ttheta.size
    return {"matched": matched, "n_chance": float(n_chance), "score": float(matched.size - n_chance)}


def rank_k_candidates(peak_ttheta, tolerance, unit_cell_parameters, wavelength: float, ttheta_range: tuple,
                      centring_shift=((0., 0., 0.),), forbidden_ttheta=None, l_k=None, max_out: int = 5) -> list:
    """The propagation vectors that explain the peaks best.

    Parameters
    ----------
    peak_ttheta : array-like
        (n_peak,) 2theta of the unexplained peaks, degrees.
    tolerance : float or array-like
        Largest distance of a peak from a satellite, degrees.
    unit_cell_parameters : array-like
        a, b, c (Å), alpha, beta, gamma (radians).
    wavelength : float
        Å.
    ttheta_range : (float, float)
        The measured range, degrees.
    centring_shift : sequence of (3,) translations
        Centring of the lattice of the crystal.
    forbidden_ttheta : array-like, optional
        2theta of the reflections of the centred lattice the space group
        forbids: the satellites of k = 0 (tested when given).
    l_k : list of (3,) arrays, optional
        Candidates; form_commensurate_k_candidates by default.

    Returns
    -------
    list of dict
        {"k" (3,), "matched", "n_chance", "score", "n_satellite",
        "probability": of so many matches by chance among all candidates},
        the significant ones (probability < SIGNIFICANCE, at least 2 peaks
        matched), the best first; a k with equal score and fewer satellites
        first (more specific).
    """
    peak_ttheta = numpy.asarray(peak_ttheta, dtype=float)
    if peak_ttheta.size == 0:
        return []
    sthovl_max = numpy.sin(numpy.radians(ttheta_range[1]) / 2.) / wavelength
    index_lattice = calc_lattice_points(unit_cell_parameters, sthovl_max, centring_shift)
    l_out = []
    if forbidden_ttheta is not None and len(forbidden_ttheta) > 0:
        satellite = numpy.unique(numpy.round(numpy.asarray(forbidden_ttheta, dtype=float), 4))
        d_score = score_k_vector(peak_ttheta, satellite, tolerance, ttheta_range)
        l_out.append(dict(d_score, k=numpy.zeros(3), n_satellite=satellite.size))
    for k_vector in (form_commensurate_k_candidates() if l_k is None else l_k):
        satellite = calc_satellite_ttheta(index_lattice, k_vector, unit_cell_parameters, wavelength, ttheta_range)
        d_score = score_k_vector(peak_ttheta, satellite, tolerance, ttheta_range)
        l_out.append(dict(d_score, k=numpy.asarray(k_vector, dtype=float), n_satellite=satellite.size))
    n_candidate = len(l_out)
    for d_k in l_out:
        # P(X >= matched) for X ~ Poisson(n_chance), for the best of n_candidate
        d_k["probability"] = float(min(1., n_candidate * poisson.sf(d_k["matched"].size - 1, d_k["n_chance"])))
    l_out = [d_k for d_k in l_out if d_k["probability"] < SIGNIFICANCE and d_k["matched"].size >= 2]
    l_out.sort(key=lambda d_k: (-round(d_k["score"], 6), d_k["n_satellite"], count_nonzero_k(d_k["k"])))
    return l_out[:max_out]


def count_nonzero_k(k_vector) -> int:
    return int(numpy.count_nonzero(numpy.abs(numpy.asarray(k_vector, dtype=float)) > 1e-6))


def form_k_text(k_vector) -> str:
    """'(1/2, 0, 0)'."""
    return "(" + ", ".join(str(Fraction(float(value)).limit_denominator(12)) for value in k_vector) + ")"
