"""Indexing of a powder pattern: the unit cells that give the positions of
its peaks.

The position of a reflection H = (h, k, l) gives Q = 1/d^2 = H^T G* H,
linear in the reciprocal metric G* (Å^-2): for a lattice system
Q = p · t(h, k, l) with the terms

    cubic        A (h^2 + k^2 + l^2)
    hexagonal    A (h^2 + h k + k^2) + C l^2
    tetragonal   A (h^2 + k^2) + C l^2
    orthorhombic A h^2 + B k^2 + C l^2
    monoclinic   A h^2 + B k^2 + C l^2 + D h l (unique axis b)

As in the trial methods (Werner, Eriksson & Westdahl, J. Appl. Cryst. 18
(1985) 367, TREOR), n_param lines among the first ones get every
assignment of low indices; the parameters solved from them are kept when
they index almost all of the first lines, are refined by least squares on
the lines they index and ranked by the figure of merit of de Wolff
(J. Appl. Cryst. 1 (1968) 108):

    M20 = Q_20 / (2 <|ΔQ|> N_20),

Q_20 of the 20th line, <|ΔQ|> the mean misfit of the 20 lines, N_20 the
number of distinct calculated Q up to Q_20 (M_n with the n < 20 lines
measured). A higher symmetry has fewer distinct Q and wins at the same
misfit. M20 > 10 usually means a right cell. The lattice centrings of
the system (I, F, C, A, B, R) are tried on every cell found: a centring
is taken when it indexes the same lines as the primitive lattice and its
fewer calculated Q (N_20) give a higher M20, as the integral reflection
conditions of International Tables for Crystallography A (2016), Table
2.2.13.1 (R obverse, hexagonal axes). Without it a centred cell (the F
cubic cell of a pyrochlore) has a quarter of the M20 of its lines and
loses to the cells of a lower symmetry that index the same lines by
chance. No other extinction of a space group is taken. Below M20 = 10
(broad or few lines) the cells are ranked by M20 per degree of freedom,
M20 (n - p) / n with p the parameters fitted to the n lines: otherwise a
monoclinic cell fits the errors of the lines of a cubic one by its four
parameters and comes first.

When the zero shift z of 2theta is not known (a measured pattern alone),
it is refined with the parameters of every cell (as in ITO and TREOR): Q
of a line corrected for it is Q(2theta - z) ≈ Q - z dQ/d(2theta), linear
in z; |z| is at most MAX_ZERO_SHIFT, and the figures of merit are those
of the corrected lines. A known zero shift is kept: refined again it
takes up a part of the cell.

2theta and its tolerance in degrees, the wavelength in Å, the cell in Å
and degrees.
"""
from itertools import combinations, product

import numpy

from cryspy.numerics.crystallography.magnetic_k_symmetry import flag_centring_forbidden
from cryspy.numerics.crystallography.space_group import get_shift_by_centring_type
from cryspy.numerics.crystallography.unit_cell import calc_index_hkl_in_box, calc_unit_cell_parameters_by_m_reciprocal_g
from cryspy.numerics.profiles.powder_diffraction_const_wavelength import calc_sthovl_by_ttheta

N_BASE_LINES = 6  # the first lines that get the trial indices
N_CHECK_LINES = 10  # the first lines a trial cell must index (all but one)
N_FIGURE_LINES = 20  # lines of the figure of merit
CHUNK = 4000  # trial cells checked at once
MAX_ZERO_SHIFT = 0.5  # degrees: the largest zero shift of 2theta refined with a cell
# trial cells of one system refined at most, those of the smallest misfit of the check lines: with broad
# peaks (a large tolerance) thousands index them, and each refinement is a loop over its reflections
MAX_TRIAL_CELLS = 300
L_SYSTEM = ("cubic", "hexagonal", "tetragonal", "orthorhombic", "monoclinic")
D_RANK = {"cubic": 0, "hexagonal": 1, "tetragonal": 1, "orthorhombic": 2, "monoclinic": 3}
# the lattice centrings of a system tried on its cells (P first)
D_CENTRINGS = {"cubic": ("P", "I", "F"), "hexagonal": ("P", "R"), "tetragonal": ("P", "I"),
               "orthorhombic": ("P", "C", "A", "B", "I", "F"), "monoclinic": ("P", "C", "A", "I")}
# the axes of an orthorhombic cell centred on the face bc (A) or ac (B) taken in
# the order that centres the face ab (the standard setting C): the new a, b, c
D_TO_C_SETTING = {"A": (1, 2, 0), "B": (2, 0, 1)}
MAX_GRID_POINTS = 2_000_000  # reflections of a cell checked at most: a larger cell indexes nothing
# lattice points in the cell of a centring: its volume over that of the primitive cell
D_CENTRING_MULTIPLICITY = {"P": 1, "I": 2, "C": 2, "A": 2, "B": 2, "F": 4, "R": 3}


def calc_centring_flags(centring: str, index_hkl) -> numpy.ndarray:
    """Whether the reflections (3, n) are allowed by the lattice centring
    (P, I, F, C, A, B, R obverse on hexagonal axes): exp(2 pi i H t) = 1 for
    its translations t (the integral reflection conditions, International
    Tables A, Table 2.2.13.1)."""
    return ~flag_centring_forbidden(numpy.asarray(index_hkl, dtype=float), get_shift_by_centring_type(centring))


def calc_q_by_ttheta(ttheta, wavelength: float) -> numpy.ndarray:
    """Q = 1/d^2 = (2 sin(theta)/lambda)^2 (Å^-2) of 2theta (degrees)."""
    return numpy.square(2. * calc_sthovl_by_ttheta(numpy.radians(ttheta), wavelength))


def calc_q_tolerance(ttheta, wavelength: float, tolerance_ttheta) -> numpy.ndarray:
    """|dQ/d(2theta)| Δ(2theta): the tolerance of Q of the lines."""
    theta = numpy.radians(numpy.asarray(ttheta, dtype=float)) / 2.
    return 4. * numpy.sin(theta) * numpy.cos(theta) / wavelength ** 2 * numpy.radians(tolerance_ttheta)


def form_terms(system: str, index_hkl) -> numpy.ndarray:
    """Terms t (n_param, n) of Q = p · t of the reflections (3, n)."""
    h, k, l = (numpy.asarray(value, dtype=float) for value in index_hkl)
    if system == "cubic":
        return numpy.array([h * h + k * k + l * l])
    if system == "hexagonal":
        return numpy.array([h * h + h * k + k * k, l * l])
    if system == "tetragonal":
        return numpy.array([h * h + k * k, l * l])
    if system == "orthorhombic":
        return numpy.array([h * h, k * k, l * l])
    return numpy.array([h * h, k * k, l * l, h * l])


def form_reciprocal_metric(system: str, param) -> numpy.ndarray:
    """G* (3, 3) of the parameters of Q of the system."""
    p = numpy.asarray(param, dtype=float)
    if system == "cubic":
        return numpy.diag([p[0], p[0], p[0]])
    if system == "hexagonal":
        return numpy.array([[p[0], 0.5 * p[0], 0.], [0.5 * p[0], p[0], 0.], [0., 0., p[1]]])
    if system == "tetragonal":
        return numpy.diag([p[0], p[0], p[1]])
    if system == "orthorhombic":
        return numpy.diag(p[:3])
    return numpy.array([[p[0], 0., 0.5 * p[3]], [0., p[1], 0.], [0.5 * p[3], 0., p[2]]])


def calc_cell_by_reciprocal_metric(g_recip) -> numpy.ndarray:
    """a, b, c (Å), alpha, beta, gamma (degrees) of G* (3, 3)."""
    cell = calc_unit_cell_parameters_by_m_reciprocal_g(g_recip[[0, 1, 2, 0, 0, 1], [0, 1, 2, 1, 2, 2]])
    return numpy.concatenate([cell[:3], numpy.degrees(cell[3:])])


def form_trial_basis(system: str) -> numpy.ndarray:
    """Distinct terms (m, n_param) of the low indices of the first lines."""
    if system == "cubic":
        l_hkl = product(range(4), range(4), range(4))
    elif system in ("hexagonal", "tetragonal"):
        l_hkl = product(range(4), range(4), range(4))
    elif system == "orthorhombic":
        l_hkl = product(range(3), range(3), range(3))
    else:
        l_hkl = product(range(-1, 2), range(2), range(3))
    index = numpy.array(list(l_hkl), dtype=float).transpose()
    terms = form_terms(system, index).transpose()
    terms = terms[numpy.any(terms[:, :-1] != 0., axis=1) if system == "monoclinic" else
                  numpy.any(terms != 0., axis=1)]
    return numpy.unique(terms, axis=0)


def form_check_grid(system: str, n_max: int = 5) -> numpy.ndarray:
    """Terms (n_param, n) of the reflections of indices up to n_max for the
    quick check of the trial cells."""
    if system == "monoclinic":
        ranges = (range(-n_max, n_max + 1), range(n_max + 1), range(n_max + 1))
    else:
        ranges = (range(n_max + 1), range(n_max + 1), range(n_max + 1))
    index = numpy.array(list(product(*ranges)), dtype=float).transpose()
    index = index[:, numpy.any(index != 0., axis=0)]
    return numpy.unique(form_terms(system, index), axis=1)


def form_index_grid(g_recip, q_max: float) -> numpy.ndarray:
    """Indices (3, n) of the box of the reflections up to q_max; empty when
    it has more than MAX_GRID_POINTS (an absurd trial cell)."""
    cell = calc_cell_by_reciprocal_metric(g_recip)
    sthovl_max = 0.5 * numpy.sqrt(q_max)
    l_max = [numpy.ceil(2. * length * sthovl_max) if numpy.isfinite(length) else -1. for length in cell[:3]]
    if min(l_max) < 0 or numpy.prod([2. * n + 1. for n in l_max]) > MAX_GRID_POINTS:
        return numpy.zeros((3, 0))
    return calc_index_hkl_in_box(cell[:3], sthovl_max).astype(float)


def calc_lattice_q(g_recip, q_max: float, centring: str = "P") -> numpy.ndarray:
    """Sorted distinct Q (0, q_max] of the reflections of the lattice
    allowed by its centring."""
    grid = form_index_grid(g_recip, q_max)
    grid = grid[:, calc_centring_flags(centring, grid)]
    q_value = numpy.einsum("in,ij,jn->n", grid, g_recip, grid)
    q_value = q_value[(q_value > 1e-12) & (q_value <= q_max * (1. + 1e-9))]
    return numpy.unique(numpy.round(q_value, 9))


def index_lines(system: str, param, q_obs, q_tolerance, centring: str = "P") -> tuple:
    """(hkl (3, n_line) of the nearest reflection allowed by the centring,
    flag of the lines within the tolerance, |ΔQ| (n_line,))."""
    g_recip = form_reciprocal_metric(system, param)
    q_max = float(q_obs.max()) * 1.01
    grid = form_index_grid(g_recip, q_max)
    q_value = numpy.einsum("in,ij,jn->n", grid, g_recip, grid)
    flag = (q_value > 1e-12) & (q_value <= q_max) & calc_centring_flags(centring, grid)
    grid, q_value = grid[:, flag], q_value[flag]
    if q_value.size == 0:
        return numpy.zeros((3, q_obs.size)), numpy.zeros(q_obs.shape, dtype=bool), numpy.full(q_obs.shape, numpy.inf)
    i_near = numpy.argmin(numpy.abs(q_obs[:, numpy.newaxis] - q_value[numpy.newaxis, :]), axis=1)
    delta = numpy.abs(q_obs - q_value[i_near])
    return grid[:, i_near], delta <= q_tolerance, delta


def refine_parameters(system: str, param, q_obs, q_tolerance, q_derivative, n_cycle: int = 3) -> tuple:
    """(parameters, zero shift of 2theta in degrees): least squares on the
    lines they index. q_derivative (n_line,) is dQ/d(2theta) of the lines
    (Å^-2 per degree), None for a known zero shift; the zero shift is
    refined when there are lines enough and it stays within
    MAX_ZERO_SHIFT, otherwise it is 0."""
    param, zero = numpy.asarray(param, dtype=float), 0.
    flag_zero = q_derivative is not None
    for _ in range(n_cycle):
        q_corrected = q_obs - zero * q_derivative if flag_zero else q_obs
        index_hkl, flag, _ = index_lines(system, param, q_corrected, q_tolerance)
        n_flag = numpy.count_nonzero(flag)
        if n_flag < len(param) + 1:
            break
        terms = form_terms(system, index_hkl[:, flag]).transpose()
        weight = 1. / q_tolerance[flag]
        param_new, zero_new = None, 0.
        if flag_zero and n_flag >= len(param) + 3:  # Q(2theta - z) = terms . p -> terms . p + z dQ = Q(2theta)
            matrix = numpy.column_stack([terms, q_derivative[flag]])
            solution = numpy.linalg.lstsq(matrix * weight[:, numpy.newaxis], q_obs[flag] * weight, rcond=None)[0]
            if abs(solution[-1]) <= MAX_ZERO_SHIFT:
                param_new, zero_new = solution[:-1], float(solution[-1])
        if param_new is None:
            param_new = numpy.linalg.lstsq(terms * weight[:, numpy.newaxis], q_obs[flag] * weight, rcond=None)[0]
        if not is_positive_metric(system, param_new):
            break
        param, zero = param_new, zero_new
    return numpy.asarray(param, dtype=float), zero


def reduce_monoclinic(param) -> numpy.ndarray:
    """The parameters of the reduced monoclinic cell of the same lattice:
    Gauss reduction of the vectors a and c (the shortest a and c, |a.c| at
    most a^2/2) and beta >= 90 degrees."""
    g_direct = numpy.linalg.inv(form_reciprocal_metric("monoclinic", param))
    g_ac = numpy.array([[g_direct[0, 0], g_direct[0, 2]], [g_direct[0, 2], g_direct[2, 2]]])
    for _ in range(50):
        if g_ac[1, 1] < g_ac[0, 0]:  # the shorter vector first
            g_ac = g_ac[::-1, ::-1]
        n_shift = numpy.round(g_ac[0, 1] / g_ac[0, 0])
        if n_shift == 0.:
            break
        transform = numpy.array([[1., 0.], [-n_shift, 1.]])  # c' = c - n a
        g_ac = transform @ g_ac @ transform.transpose()
    if g_ac[0, 1] > 0.:  # beta obtuse
        g_ac[0, 1] = g_ac[1, 0] = -g_ac[0, 1]
    g_direct = numpy.array([[g_ac[0, 0], 0., g_ac[0, 1]], [0., g_direct[1, 1], 0.], [g_ac[0, 1], 0., g_ac[1, 1]]])
    g_recip = numpy.linalg.inv(g_direct)
    return numpy.array([g_recip[0, 0], g_recip[1, 1], g_recip[2, 2], 2. * g_recip[0, 2]])


def is_positive_metric(system: str, param) -> bool:
    p = numpy.asarray(param, dtype=float)
    if not numpy.all(numpy.isfinite(p)) or numpy.any(p[:3 if system == "monoclinic" else len(p)] <= 0.):
        return False
    return system != "monoclinic" or p[0] * p[2] > 0.25 * p[3] ** 2


def calc_figures_of_merit(system: str, param, q_obs, q_tolerance, l_centring) -> list[tuple]:
    """(M_n of the first n ≤ 20 lines, number of them indexed) of the
    lattice with every centring of l_centring; the reflections are formed
    once for all of them."""
    n_line = min(N_FIGURE_LINES, q_obs.size)
    q_first, tolerance = q_obs[:n_line], q_tolerance[:n_line]
    q_last = float(q_first[-1])
    g_recip = form_reciprocal_metric(system, param)
    q_max = float(q_first.max()) * 1.01
    grid = form_index_grid(g_recip, q_max)
    q_value = numpy.einsum("in,ij,jn->n", grid, g_recip, grid)
    flag_range = (q_value > 1e-12) & (q_value <= q_max)
    grid, q_value = grid[:, flag_range], q_value[flag_range]
    l_out = []
    for centring in l_centring:
        q_allowed = q_value[calc_centring_flags(centring, grid)]
        if q_allowed.size == 0:
            l_out.append((0., 0))
            continue
        delta = numpy.min(numpy.abs(q_first[:, numpy.newaxis] - q_allowed[numpy.newaxis, :]), axis=1)
        n_calc = numpy.unique(numpy.round(q_allowed[q_allowed <= q_last * (1. + 1e-9)], 9)).size
        mean_delta = max(float(numpy.mean(delta)), 1e-12)
        l_out.append((float(q_last / (2. * mean_delta * max(n_calc, 1))),
                      int(numpy.count_nonzero(delta <= tolerance))))
    return l_out


def choose_centring(system: str, param, q_obs, q_tolerance) -> tuple:
    """(centring, M_n, number of lines indexed): the centring of the system
    with the highest M_n among those that index all the lines the
    primitive lattice indexes."""
    l_centring = D_CENTRINGS[system]
    l_figure = calc_figures_of_merit(system, param, q_obs, q_tolerance, l_centring)
    centring, (m20, n_indexed) = l_centring[0], l_figure[0]
    for centring_new, (m20_new, n_indexed_new) in zip(l_centring[1:], l_figure[1:]):
        if n_indexed_new == n_indexed and m20_new > m20:
            centring, m20 = centring_new, m20_new
    return centring, m20, n_indexed


def search_system(system: str, q_obs, q_tolerance, q_derivative, max_out: int = 5) -> list:
    """Trial cells of one lattice system: [{"system", "param", "centring",
    "zero", "m20", "n_indexed", "n_free"}]; q_derivative: dQ/d(2theta) of the lines,
    Å^-2 per degree, to refine the zero shift (None: kept). Of the trial
    cells that index the check lines, the MAX_TRIAL_CELLS of the smallest
    misfit are refined."""
    basis = form_trial_basis(system)
    n_param = basis.shape[1]
    n_free = n_param + (q_derivative is not None)  # the parameters fitted to the lines, with the zero shift
    n_check = min(N_CHECK_LINES, q_obs.size)
    grid = form_check_grid(system)
    l_param: list[tuple[float, numpy.ndarray]] = []
    for l_line in combinations(range(min(N_BASE_LINES, q_obs.size)), n_param):
        assignment = numpy.array(list(product(range(basis.shape[0]), repeat=n_param)))
        for start in range(0, assignment.shape[0], CHUNK):
            matrix = basis[assignment[start:start + CHUNK]]  # (n, n_param lines, n_param)
            determinant = numpy.linalg.det(matrix)
            flag = numpy.abs(determinant) > 1e-9
            if not numpy.any(flag):
                continue
            param = numpy.linalg.solve(matrix[flag], numpy.broadcast_to(
                q_obs[list(l_line)], (int(numpy.count_nonzero(flag)), n_param))[..., numpy.newaxis])[..., 0]
            positive = numpy.all(param[:, :min(n_param, 3)] > 0., axis=1)
            if system == "monoclinic":
                positive &= param[:, 0] * param[:, 2] > 0.25 * numpy.square(param[:, 3])
            param = param[positive]
            if param.size == 0:
                continue
            q_calc = param @ grid  # (n_trial, n_grid)
            distance = numpy.min(numpy.abs(q_obs[:n_check, numpy.newaxis, numpy.newaxis]
                                           - q_calc[numpy.newaxis, :, :]), axis=2)
            n_indexed = numpy.count_nonzero(distance <= q_tolerance[:n_check, numpy.newaxis], axis=0)
            flag_good = n_indexed >= n_check - 1
            # misfit of the check lines in tolerances, a line not indexed counts as one tolerance
            misfit = numpy.minimum(distance / q_tolerance[:n_check, numpy.newaxis], 1.).sum(axis=0)
            l_param.extend(zip(misfit[flag_good], param[flag_good]))
    l_param.sort(key=lambda misfit_param: misfit_param[0])
    l_out: list[dict] = []
    l_key: set[tuple] = set()
    for _, param in l_param:
        if len(l_key) >= MAX_TRIAL_CELLS:
            break
        key = tuple(numpy.round(numpy.log(numpy.abs(param) + 1e-12), 2))
        if key in l_key:
            continue
        l_key.add(key)
        param, zero = refine_parameters(system, param, q_obs, q_tolerance, q_derivative)
        if not is_positive_metric(system, param):
            continue
        if system == "monoclinic":
            param = reduce_monoclinic(param)
        q_corrected = q_obs - zero * q_derivative if q_derivative is not None else q_obs
        centring, m20, n_indexed = choose_centring(system, param, q_corrected, q_tolerance)
        if system == "orthorhombic" and centring in D_TO_C_SETTING:
            param, centring = param[list(D_TO_C_SETTING[centring])], "C"
        l_out.append({"system": system, "param": param, "centring": centring, "zero": zero, "m20": m20,
                      "n_indexed": n_indexed, "n_free": n_free})
    l_out.sort(key=lambda d_cell: -d_cell["m20"])
    return l_out[:max_out]


def index_powder_lines(ttheta, wavelength: float, tolerance_ttheta=0.03, l_system=L_SYSTEM,
                       min_m20_to_stop: float = 10., max_out: int = 5, flag_zero_shift: bool = False) -> list:
    """The unit cells that index the lines of a powder pattern.

    Parameters
    ----------
    ttheta : array-like
        2theta of the lines (degrees, corrected for the zero shift); the
        first N_FIGURE_LINES are used.
    wavelength : float
        Å.
    tolerance_ttheta : float or array-like
        Largest misfit of a line, degrees.
    l_system : sequence of str
        The lattice systems tried, from the highest symmetry.
    min_m20_to_stop : float
        The lower symmetries (monoclinic) are not tried when a higher one
        has a figure of merit above it; the cells that index all lines
        with a figure of merit above it come first, the highest symmetry
        first.
    flag_zero_shift : bool
        Refine the zero shift of 2theta with every cell: for a pattern
        whose zero shift is not known.

    Returns
    -------
    list of dict
        {"system", "centring" (P, I, F, C, A, B, R), "cell" (a, b, c in Å,
        alpha, beta, gamma in degrees), "volume" (Å^3), "zero" (zero shift
        of 2theta found with the cell, degrees: the true 2theta of a line
        is its 2theta minus zero), "m20", "m20_per_freedom" (calc_m20_per_freedom), "n_indexed",
        "n_line"}: the good cells (all lines indexed, M20 above min_m20_to_stop) from the highest
        symmetry, then the others by M20 per degree of freedom; a lattice found in several systems is
        given once, in the highest.
    """
    ttheta = numpy.sort(numpy.asarray(ttheta, dtype=float))[:N_FIGURE_LINES]
    if ttheta.size < 4:
        return []
    tolerance_ttheta = numpy.broadcast_to(numpy.asarray(tolerance_ttheta, dtype=float), ttheta.shape)
    q_obs = calc_q_by_ttheta(ttheta, wavelength)
    q_tolerance = calc_q_tolerance(ttheta, wavelength, tolerance_ttheta)
    l_cell = []
    for zero_start in take_zero_starts(tolerance_ttheta, flag_zero_shift):
        l_cell.extend(search_systems(ttheta - zero_start, wavelength, tolerance_ttheta, l_system, min_m20_to_stop,
                                     flag_zero_shift, zero_start))
    relative_tolerance = 2. * float(numpy.median(q_tolerance / q_obs))
    n_line = min(ttheta.size, N_FIGURE_LINES)
    l_kept: list = []
    # the highest symmetry first: the same lattice found in a lower symmetry
    # (the F cubic one as I tetragonal or R hexagonal) fits the errors of
    # the lines a little better with more parameters, but is the same
    for d_cell in sorted(l_cell, key=lambda d_cell: (D_RANK[d_cell["system"]], -d_cell["m20"])):
        d_out = form_cell_description(d_cell, float(q_obs[-1]), relative_tolerance)
        if not any(is_same_lattice(d_out, other, relative_tolerance) for other in l_kept):
            d_out["n_line"] = n_line
            d_out["m20_per_freedom"] = calc_m20_per_freedom(d_out["m20"], n_line, d_out.pop("n_free"))
            l_kept.append(d_out)
    # as DICVOL and TREOR, the highest symmetry that indexes all lines with a
    # good figure of merit first: with few lines a lower symmetry or a
    # sub-cell indexes them as well and gets a higher M20 by its freedom,
    # so the others go by M20 per degree of freedom
    l_out = sorted(l_kept, key=lambda d_cell: (
        (0, D_RANK[d_cell["system"]]) if is_good_cell(d_cell, min_m20_to_stop) else (1, 0),
        -round(d_cell["m20_per_freedom"], 1), D_RANK[d_cell["system"]]))
    for d_out in l_out:
        del d_out["q_calc"], d_out["q_max"], d_out["volume_primitive"]
    return l_out[:max_out]


def take_zero_starts(tolerance_ttheta, flag_zero_shift: bool) -> numpy.ndarray:
    """Starting zero shifts (degrees) of the search: 0 for a known zero
    shift; otherwise from -MAX_ZERO_SHIFT to MAX_ZERO_SHIFT two tolerances
    apart (the trial cells are checked within one tolerance of a start,
    the least squares find the zero shift near it)."""
    if not flag_zero_shift:
        return numpy.zeros(1)
    step = 2. * max(float(numpy.min(tolerance_ttheta)), 0.01)
    n_step = int(MAX_ZERO_SHIFT / step)
    return step * numpy.arange(-n_step, n_step + 1)


def search_systems(ttheta, wavelength: float, tolerance_ttheta, l_system, min_m20_to_stop: float,
                   flag_zero_shift: bool, zero_start: float) -> list:
    """Trial cells of the lattice systems for lines shifted by zero_start;
    the zero shift of a cell is zero_start and that refined with it."""
    q_obs = calc_q_by_ttheta(ttheta, wavelength)
    q_tolerance = calc_q_tolerance(ttheta, wavelength, tolerance_ttheta)
    # dQ/d(2theta), Å^-2 per degree: the zero shift is refined
    q_derivative = calc_q_tolerance(ttheta, wavelength, 1.) if flag_zero_shift else None
    l_cell: list = []
    for system in l_system:
        if system == "monoclinic" and any(d_cell["m20"] > min_m20_to_stop for d_cell in l_cell):
            continue
        l_cell.extend(search_system(system, q_obs, q_tolerance, q_derivative))
    for d_cell in l_cell:
        d_cell["zero"] += zero_start
    return l_cell


def calc_m20_per_freedom(m20: float, n_line: int, n_free: int) -> float:
    """M20 (n - p) / n: the figure of merit with the mean misfit of the n
    lines per degree of freedom, p the parameters fitted to them (the cell
    and the zero shift). A least-squares fit of p parameters takes up p of
    the n errors (the sum of squared misfits is (n - p) sigma^2 on
    average), so a monoclinic cell (4 parameters) fits the lines of a cubic
    one (1 parameter) with a smaller misfit by its freedom alone; M20
    counts the calculated lines (N_20) but not this. 0 when p >= n."""
    return m20 * max(n_line - n_free, 0) / max(n_line, 1)


def is_good_cell(d_cell: dict, min_m20: float) -> bool:
    """The cell indexes all lines with the figure of merit above min_m20."""
    return d_cell["n_indexed"] == d_cell["n_line"] and d_cell["m20"] > min_m20


def form_cell_description(d_cell: dict, q_max: float, relative_tolerance: float) -> dict:
    """The cell of a trial: its parameters, volume (Å^3), the volume of the
    primitive cell and the calculated Q (Å^-2) up to q_max (and a little
    beyond, so that a reflection at q_max is found in the other
    descriptions of the lattice too)."""
    g_recip = form_reciprocal_metric(d_cell["system"], d_cell["param"])
    volume = float(numpy.sqrt(numpy.linalg.det(numpy.linalg.inv(g_recip))))
    return {"system": d_cell["system"], "centring": d_cell["centring"], "zero": d_cell["zero"],
            "cell": calc_cell_by_reciprocal_metric(g_recip), "volume": volume,
            "volume_primitive": volume / D_CENTRING_MULTIPLICITY[d_cell["centring"]],
            "q_calc": calc_lattice_q(g_recip, q_max * (1. + 2. * relative_tolerance), d_cell["centring"]),
            "q_max": q_max, "m20": d_cell["m20"], "n_indexed": d_cell["n_indexed"], "n_free": d_cell["n_free"]}


def is_same_lattice(d_cell_1: dict, d_cell_2: dict, relative_tolerance: float) -> bool:
    """Whether two cells (form_cell_description) describe one lattice: the
    same volume of the primitive cell and the same calculated Q, within
    the relative tolerance of Q of the lines."""
    volume_1, volume_2 = d_cell_1["volume_primitive"], d_cell_2["volume_primitive"]
    if abs(volume_1 - volume_2) > 1.5 * relative_tolerance * max(volume_1, volume_2):
        return False
    q_1, q_2 = d_cell_1["q_calc"], d_cell_2["q_calc"]
    q_max = min(d_cell_1["q_max"], d_cell_2["q_max"])
    if q_1.size == 0 or q_2.size == 0:
        return q_1.size == q_2.size

    def is_covered(q_value, q_other):
        q_value = q_value[q_value <= q_max]
        if q_value.size == 0:
            return True
        distance = numpy.min(numpy.abs(q_value[:, numpy.newaxis] - q_other[numpy.newaxis, :]), axis=1)
        return bool(numpy.all(distance <= relative_tolerance * q_value))
    return is_covered(q_1, q_2) and is_covered(q_2, q_1)
