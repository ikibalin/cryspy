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
misfit. M20 > 10 usually means a right cell. The lattice is primitive and
no extinction of a space group is taken: a centred cell is found as a
primitive one with a smaller M20 or as a sub-cell.

2theta and its tolerance in degrees, the wavelength in Å, the cell in Å
and degrees.
"""
from itertools import combinations, product

import numpy

N_BASE_LINES = 6  # the first lines that get the trial indices
N_CHECK_LINES = 10  # the first lines a trial cell must index (all but one)
N_FIGURE_LINES = 20  # lines of the figure of merit
CHUNK = 4000  # trial cells checked at once
L_SYSTEM = ("cubic", "hexagonal", "tetragonal", "orthorhombic", "monoclinic")
D_RANK = {"cubic": 0, "hexagonal": 1, "tetragonal": 1, "orthorhombic": 2, "monoclinic": 3}


def calc_q_by_ttheta(ttheta, wavelength: float) -> numpy.ndarray:
    """Q = 1/d^2 (Å^-2) of 2theta (degrees)."""
    return numpy.square(2. * numpy.sin(numpy.radians(numpy.asarray(ttheta, dtype=float)) / 2.) / wavelength)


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
    """a, b, c (Å), alpha, beta, gamma (degrees) of G*."""
    g_direct = numpy.linalg.inv(g_recip)
    length = numpy.sqrt(numpy.diag(g_direct))
    cos_angle = [g_direct[1, 2] / (length[1] * length[2]), g_direct[0, 2] / (length[0] * length[2]),
                 g_direct[0, 1] / (length[0] * length[1])]
    return numpy.concatenate([length, numpy.degrees(numpy.arccos(numpy.clip(cos_angle, -1., 1.)))])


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


def calc_lattice_q(g_recip, q_max: float) -> numpy.ndarray:
    """Sorted distinct Q (0, q_max] of all reflections of the lattice."""
    cell = calc_cell_by_reciprocal_metric(g_recip)
    l_max = [int(numpy.ceil(length * numpy.sqrt(q_max))) for length in cell[:3]]
    grid = numpy.array(numpy.meshgrid(*[numpy.arange(-n, n + 1) for n in l_max], indexing="ij"),
                       dtype=float).reshape(3, -1)
    q_value = numpy.einsum("in,ij,jn->n", grid, g_recip, grid)
    q_value = q_value[(q_value > 1e-12) & (q_value <= q_max * (1. + 1e-9))]
    return numpy.unique(numpy.round(q_value, 9))


def index_lines(system: str, param, q_obs, q_tolerance) -> tuple:
    """(hkl (3, n_line) of the nearest reflection, flag of the lines within
    the tolerance, |ΔQ| (n_line,))."""
    g_recip = form_reciprocal_metric(system, param)
    cell = calc_cell_by_reciprocal_metric(g_recip)
    q_max = float(q_obs.max()) * 1.01
    l_max = [int(numpy.ceil(length * numpy.sqrt(q_max))) for length in cell[:3]]
    grid = numpy.array(numpy.meshgrid(*[numpy.arange(-n, n + 1) for n in l_max], indexing="ij"),
                       dtype=float).reshape(3, -1)
    q_value = numpy.einsum("in,ij,jn->n", grid, g_recip, grid)
    flag = (q_value > 1e-12) & (q_value <= q_max)
    grid, q_value = grid[:, flag], q_value[flag]
    i_near = numpy.argmin(numpy.abs(q_obs[:, numpy.newaxis] - q_value[numpy.newaxis, :]), axis=1)
    delta = numpy.abs(q_obs - q_value[i_near])
    return grid[:, i_near], delta <= q_tolerance, delta


def refine_parameters(system: str, param, q_obs, q_tolerance, n_cycle: int = 3) -> numpy.ndarray:
    """Least squares of the parameters on the lines they index."""
    for _ in range(n_cycle):
        index_hkl, flag, _ = index_lines(system, param, q_obs, q_tolerance)
        if numpy.count_nonzero(flag) < len(param) + 1:
            break
        terms = form_terms(system, index_hkl[:, flag]).transpose()
        weight = 1. / q_tolerance[flag]
        param_new = numpy.linalg.lstsq(terms * weight[:, numpy.newaxis], q_obs[flag] * weight, rcond=None)[0]
        if not is_positive_metric(system, param_new):
            break
        param = param_new
    return numpy.asarray(param, dtype=float)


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


def calc_figure_of_merit(system: str, param, q_obs, q_tolerance) -> tuple:
    """(M_n of the first n ≤ 20 lines, number of them indexed)."""
    n_line = min(N_FIGURE_LINES, q_obs.size)
    q_first, tolerance = q_obs[:n_line], q_tolerance[:n_line]
    _, flag, delta = index_lines(system, param, q_first, tolerance)
    n_calc = calc_lattice_q(form_reciprocal_metric(system, param), float(q_first[-1])).size
    mean_delta = max(float(numpy.mean(delta)), 1e-12)
    return float(q_first[-1] / (2. * mean_delta * max(n_calc, 1))), int(numpy.count_nonzero(flag))


def search_system(system: str, q_obs, q_tolerance, max_out: int = 5) -> list:
    """Trial cells of one lattice system: [{"param", "m20", "n_indexed"}]."""
    basis = form_trial_basis(system)
    n_param = basis.shape[1]
    n_check = min(N_CHECK_LINES, q_obs.size)
    grid = form_check_grid(system)
    l_param = []
    for l_line in combinations(range(min(N_BASE_LINES, q_obs.size)), n_param):
        assignment = numpy.array(list(product(range(basis.shape[0]), repeat=n_param)))
        for start in range(0, assignment.shape[0], CHUNK):
            matrix = basis[assignment[start:start + CHUNK]]  # (n, n_param lines, n_param)
            determinant = numpy.linalg.det(matrix)
            flag = numpy.abs(determinant) > 1e-9
            if not numpy.any(flag):
                continue
            param = numpy.linalg.solve(matrix[flag], numpy.broadcast_to(
                q_obs[list(l_line)], (numpy.count_nonzero(flag), n_param))[..., numpy.newaxis])[..., 0]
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
            l_param.extend(param[n_indexed >= n_check - 1])
    l_out, l_key = [], set()
    for param in l_param:
        key = tuple(numpy.round(numpy.log(numpy.abs(param) + 1e-12), 2))
        if key in l_key:
            continue
        l_key.add(key)
        param = refine_parameters(system, param, q_obs, q_tolerance)
        if not is_positive_metric(system, param):
            continue
        if system == "monoclinic":
            param = reduce_monoclinic(param)
        m20, n_indexed = calc_figure_of_merit(system, param, q_obs, q_tolerance)
        l_out.append({"system": system, "param": param, "m20": m20, "n_indexed": n_indexed})
    l_out.sort(key=lambda d_cell: -d_cell["m20"])
    return l_out[:max_out]


def index_powder_lines(ttheta, wavelength: float, tolerance_ttheta=0.03, l_system=L_SYSTEM,
                       min_m20_to_stop: float = 10., max_out: int = 5) -> list:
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
        has a figure of merit above it.

    Returns
    -------
    list of dict
        {"system", "cell" (a, b, c in Å, alpha, beta, gamma in degrees),
        "volume" (Å^3), "m20", "n_indexed", "n_line"}, the best figure of
        merit first; equal cells are given once, with the highest symmetry.
    """
    ttheta = numpy.sort(numpy.asarray(ttheta, dtype=float))[:N_FIGURE_LINES]
    if ttheta.size < 4:
        return []
    q_obs = calc_q_by_ttheta(ttheta, wavelength)
    q_tolerance = calc_q_tolerance(ttheta, wavelength, numpy.broadcast_to(tolerance_ttheta, ttheta.shape))
    l_cell = []
    for system in l_system:
        if system == "monoclinic" and any(d_cell["m20"] > min_m20_to_stop for d_cell in l_cell):
            continue
        l_cell.extend(search_system(system, q_obs, q_tolerance))
    l_out = []
    for d_cell in sorted(l_cell, key=lambda d_cell: (-round(d_cell["m20"], 1), D_RANK[d_cell["system"]])):
        cell = calc_cell_by_reciprocal_metric(form_reciprocal_metric(d_cell["system"], d_cell["param"]))
        volume = float(numpy.sqrt(numpy.linalg.det(numpy.linalg.inv(
            form_reciprocal_metric(d_cell["system"], d_cell["param"])))))
        if any(abs(volume - other["volume"]) < 2e-3 * volume and numpy.allclose(
                sorted(cell[:3]), sorted(other["cell"][:3]), rtol=2e-3) for other in l_out):
            continue  # the same cell found in a lower symmetry
        l_out.append({"system": d_cell["system"], "cell": cell, "volume": volume, "m20": d_cell["m20"],
                      "n_indexed": d_cell["n_indexed"], "n_line": min(ttheta.size, N_FIGURE_LINES)})
    return l_out[:max_out]
