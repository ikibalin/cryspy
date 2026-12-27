"""
Functions:
    - gammanu_to_tthphi
    - tthphi_to_gammanu
    - recal_int_to_tthphi_grid
    - recal_int_to_gammanu_grid
    - app_grid
    - app_2d

"""
import math


def gammanu_to_tthphi(gamma, nu):
    """Scattering angle 2theta and polar angle phi from the angles gamma and nu.

    The detector angles of a 2d (lifting counter) diffractometer:
    cos(2theta) = cos(gamma) cos(nu), tan(phi) = sin(nu) / (cos(nu) sin(gamma)).

    Parameters
    ----------
    gamma : float
        Angle in the equatorial plane, in radians.
    nu : float
        Angle between the equatorial plane and the scattered beam, in radians,
        from -pi/2 to pi/2.

    Returns
    -------
    ttheta : float
        Scattering angle 2theta, in radians.
    phi : float
        Polar angle of the scattered beam around the incident beam, in
        radians (0 in the equatorial plane).
    """
    ttheta = math.acos(math.cos(gamma)*math.cos(nu))
    phi = math.atan2(math.sin(nu), math.cos(nu)*math.sin(gamma))
    return ttheta, phi


def tthphi_to_gammanu(tth, phi):
    """Angles gamma and nu from the scattering angle 2theta and polar angle phi.

    The inverse of gammanu_to_tthphi.

    Parameters
    ----------
    tth : float
        Scattering angle 2theta, in radians.
    phi : float
        Polar angle of the scattered beam around the incident beam, in
        radians (0 in the equatorial plane).

    Returns
    -------
    gamma : float
        Angle in the equatorial plane, in radians.
    nu : float
        Angle between the equatorial plane and the scattered beam, in radians.
    """
    gamma = math.atan2(math.cos(phi)*math.sin(tth), math.cos(tth))
    nu = math.asin(math.sin(tth)*math.sin(phi))
    return gamma, nu


def recal_int_to_tthphi_grid(l_gamma_grid, l_nu_grid, ll_int_grid,
                             l_ttheta_grid, l_phi_grid):
    """Intensity on a (gamma, nu) grid interpolated onto a (2theta, phi) grid.

    Every point of the (2theta, phi) grid is converted to (gamma, nu)
    (tthphi_to_gammanu) and the intensity is interpolated bilinearly between
    the four nodes of the (gamma, nu) grid around it.

    Parameters
    ----------
    l_gamma_grid : list of float
        Equidistant gamma values of the input grid, in radians, increasing.
    l_nu_grid : list of float
        Equidistant nu values of the input grid, in radians, increasing.
    ll_int_grid : list of list
        Intensity ``ll_int_grid[i_nu][i_gamma]`` at (l_gamma_grid[i_gamma],
        l_nu_grid[i_nu]); None for a node without a value.
    l_ttheta_grid : list of float
        2theta values of the output grid, in radians.
    l_phi_grid : list of float
        phi values of the output grid, in radians.

    Returns
    -------
    list of list
        Intensity ``[i_phi][i_tth]`` on the output grid; None outside the input
        grid or next to a node without a value.
    """
    l_point = []
    for phi in l_phi_grid:
        for tth in l_ttheta_grid:
            point = tthphi_to_gammanu(tth, phi)
            l_point.append(point)

    l_int_dang_grid = app_grid(ll_int_grid, l_gamma_grid, l_nu_grid, l_point)

    n_tth = len(l_ttheta_grid)
    lint_out = [[l_int_dang_grid[ind_tth+ind_phi*n_tth]
                 for ind_tth, tth in enumerate(l_ttheta_grid)]
                for ind_phi, phi in enumerate(l_phi_grid)]
    return lint_out


def recal_int_to_gammanu_grid(ltth_grid, l_phi_grid, ll_int_grid,
                              l_gamma_grid, l_nu_grid):
    """Intensity on a (2theta, phi) grid interpolated onto a (gamma, nu) grid.

    Every point of the (gamma, nu) grid is converted to (2theta, phi)
    (gammanu_to_tthphi) and the intensity is interpolated bilinearly between
    the four nodes of the (2theta, phi) grid around it.

    Parameters
    ----------
    ltth_grid : list of float
        Equidistant 2theta values of the input grid, in radians, increasing.
    l_phi_grid : list of float
        Equidistant phi values of the input grid, in radians, increasing.
    ll_int_grid : list of list
        Intensity ``ll_int_grid[i_phi][i_tth]`` at (ltth_grid[i_tth],
        l_phi_grid[i_phi]); None for a node without a value.
    l_gamma_grid : list of float
        gamma values of the output grid, in radians.
    l_nu_grid : list of float
        nu values of the output grid, in radians.

    Returns
    -------
    list of list
        Intensity ``[i_nu][i_gamma]`` on the output grid; None outside the input
        grid or next to a node without a value.
    """
    l_point = []
    for nu in l_nu_grid:
        for gamma in l_gamma_grid:
            point = gammanu_to_tthphi(gamma, nu)
            l_point.append(point)

    l_int_dang_grid = app_grid(ll_int_grid, ltth_grid, l_phi_grid, l_point)

    n_gamma = len(l_gamma_grid)
    lint_out = [[l_int_dang_grid[ind_gamma+ind_nu*n_gamma]
                 for ind_gamma, gamma in enumerate(l_gamma_grid)]
                for ind_nu, nu in enumerate(l_nu_grid)]
    return lint_out


def app_grid(mat_xy, x_grid, y_grid, l_point):
    l_res = []
    min_x, max_x = float(x_grid[0]), float(x_grid[-1])
    min_y, max_y = float(y_grid[0]), float(y_grid[-1])
    n_x, n_y = len(x_grid), len(y_grid)
    step_x = (max_x - min_x)/float(n_x-1)
    step_y = (max_y - min_y)/float(n_y-1)
    for _ipoint, point in enumerate(l_point):
        try:
            val_x = point[0]
            val_y = point[1]
        except (TypeError, IndexError):  # not a point (x, y)
            return []

        n_tot_x = (val_x - min_x)/step_x
        n_tot_y = (val_y - min_y)/step_y
        if all([(n_tot_x >= 0.), (n_tot_x < float(n_x-1)),
                (n_tot_y >= 0.), (n_tot_y < float(n_y-1))]):
            nx = n_tot_x % 1.
            ny = n_tot_y % 1.
            ind_x = int(n_tot_x//1.)
            ind_y = int(n_tot_y//1.)
            res = app_2d(mat_xy[ind_y][ind_x], mat_xy[ind_y][ind_x+1],
                         mat_xy[ind_y+1][ind_x], mat_xy[ind_y+1][ind_x+1],
                         nx, ny)
        else:
            res = None
        l_res.append(res)
    return l_res


def app_2d(f11, f12, f21, f22, nx, ny):
    try:
        res2 = f21 - nx*(f21-f22)
        res1 = f11 - nx*(f11-f12)
        res = res1 - ny*(res1-res2)
    except TypeError:  # a node of the grid without a value (None)
        res = None
    return res
