"""Inverse Hessian matrix of chi^2 and the standard deviations of the
parameters from it.

Functions
---------
    - calc_hessian_steps
    - estimate_inversed_hessian_matrix
    - is_positive_definite
    - calc_sigma_by_inversed_hessian
"""
import copy

import numpy
from numpy.linalg import LinAlgError


def calc_hessian_steps(param_0, steps=None) -> numpy.ndarray:
    """Steps of the finite differences of estimate_inversed_hessian_matrix:
    1 % of each parameter (at least 1e-5), or the given step where it is
    positive and smaller.

    Parameters
    ----------
    param_0 : numpy.ndarray
        Parameters, shape (n_parameter,).
    steps : numpy.ndarray, optional
        The largest steps, shape (n_parameter,), in the units of the
        parameters; 0 for a parameter without one.

    Returns
    -------
    numpy.ndarray
        Steps, shape (n_parameter,).
    """
    step_default = numpy.maximum(0.01 * numpy.abs(numpy.asarray(param_0, dtype=float)), 1e-5)
    if steps is None:
        return step_default
    steps = numpy.asarray(steps, dtype=float)
    return numpy.where(steps > 0., numpy.minimum(steps, step_default), step_default)


def estimate_inversed_hessian_matrix(func, param_0, steps=None):
    """Inverse of the Hessian matrix of a function by finite differences.

    The second derivatives are central differences with the step 1 % of
    each parameter (at least 1e-5), or the given step where it is smaller
    (calc_hessian_steps). The sigmas of the parameters are the best steps:
    chi^2 is nearly quadratic over them, while 1 % of a cell length (0.06 Å
    of 5.6 Å) gives a wrong curvature and correlations above 1. func is
    called once more with param_0 at the end, so that an object it changes
    keeps the values of param_0.

    A parameter the function does not depend on (a second derivative of
    exactly zero: a background point outside the measured range) gets a zero
    row and column, and the others are inverted without it. Left in, it made
    the Hessian singular, and whether numpy.linalg.inv refused it or gave
    values of 1e19 depended on the BLAS library.

    Parameters
    ----------
    func : callable
        The function (chi^2) of the parameters; takes a numpy array like
        param_0 and returns a float.
    param_0 : numpy.ndarray
        Parameters at the minimum, shape (n_parameter,).
    steps : numpy.ndarray, optional
        The largest steps, shape (n_parameter,), in the units of the
        parameters (the sigmas of a least-squares refinement); 0 for a
        parameter without one.

    Returns
    -------
    hessian_inv : numpy.ndarray or None
        Inverse of the Hessian matrix, shape (n_parameter, n_parameter),
        zero in the rows and columns of the parameters the function does not
        depend on; None when the Hessian of the other parameters is singular.
    first_der : numpy.ndarray
        Zeros of shape (n_parameter,): the first derivatives are not
        calculated.
    """
    n_param = len(param_0)
    np_hessian = numpy.zeros(shape=(n_param, n_param), dtype=float)
    np_first_der = numpy.zeros(shape=(n_param,), dtype=float)
    np_step = calc_hessian_steps(param_0, steps)
    func(param_0)

    for i_p_1 in range(n_param):
        delta_p_1 = np_step[i_p_1]
        param_pp = copy.deepcopy(param_0)
        param_pm = copy.deepcopy(param_0)
        param_mp = copy.deepcopy(param_0)
        param_mm = copy.deepcopy(param_0)

        param_pp[i_p_1] += delta_p_1
        param_pm[i_p_1] += delta_p_1
        param_mp[i_p_1] -= delta_p_1
        param_mm[i_p_1] -= delta_p_1
        for i_p_2 in range(i_p_1 + 1):
            delta_p_2 = np_step[i_p_2]
            param_pp[i_p_2] += delta_p_2
            param_pm[i_p_2] -= delta_p_2
            param_mp[i_p_2] += delta_p_2
            param_mm[i_p_2] -= delta_p_2

            chi_sq_pp = func(param_pp)
            chi_sq_pm = func(param_pm)
            chi_sq_mp = func(param_mp)
            chi_sq_mm = func(param_mm)

            der_second = (chi_sq_pp + chi_sq_mm - chi_sq_pm - chi_sq_mp) / (
                4. * delta_p_1 * delta_p_2)
            np_hessian[i_p_1, i_p_2] = der_second
            np_hessian[i_p_2, i_p_1] = der_second

            param_pp[i_p_2] -= delta_p_2
            param_pm[i_p_2] += delta_p_2
            param_mp[i_p_2] -= delta_p_2
            param_mm[i_p_2] += delta_p_2

    flag_dependent = numpy.diagonal(np_hessian) != 0.
    np_hessian_inv = numpy.zeros_like(np_hessian)
    try:
        np_hessian_inv[numpy.ix_(flag_dependent, flag_dependent)] = numpy.linalg.inv(
            np_hessian[numpy.ix_(flag_dependent, flag_dependent)])
    except LinAlgError:
        np_hessian_inv = None
    func(param_0)
    return np_hessian_inv, np_first_der


def is_positive_definite(hessian_inv: numpy.ndarray) -> bool:
    """The inverse Hessian of chi^2 is positive definite in the rows and
    columns of the parameters chi^2 depends on (a nonzero diagonal), as
    half a covariance is. A numerical estimate with too large steps may
    not be: its correlations exceed 1 and its sigmas are of negative
    variances.

    Parameters
    ----------
    hessian_inv : numpy.ndarray
        Inverse of the Hessian matrix of chi^2, shape (n_parameter,
        n_parameter).

    Returns
    -------
    bool
        False also when chi^2 depends on no parameter.
    """
    flag_dependent = numpy.diagonal(hessian_inv) != 0.
    if not numpy.any(flag_dependent):
        return False
    try:
        numpy.linalg.cholesky(hessian_inv[numpy.ix_(flag_dependent, flag_dependent)])
    except LinAlgError:
        return False
    return True


def calc_sigma_by_inversed_hessian(hessian_inv: numpy.ndarray) -> numpy.ndarray:
    """Standard deviations of the parameters from the inverse Hessian of chi^2.

    chi^2 = sum((y - f(p))/sigma_y)^2 has the Hessian H = 2 J^T J near the
    minimum (J = d((y - f)/sigma_y)/dp), and the covariance of the
    parameters is (J^T J)^-1 = 2 H^-1 (Press et al., Numerical Recipes,
    3rd ed., section 15.5: the curvature matrix is half the Hessian), so
    sigma = sqrt(2 diag(H^-1)). The absolute value is taken: a negative
    diagonal element of a numerical estimate gives its magnitude.

    Parameters
    ----------
    hessian_inv : numpy.ndarray
        Inverse of the Hessian matrix of chi^2 (not divided by the number
        of points), shape (n_parameter, n_parameter); element (i, j) is in
        the units of parameter i times those of parameter j (chi^2 has
        no unit).

    Returns
    -------
    numpy.ndarray
        Standard deviations, shape (n_parameter,), in the units of the
        parameters.
    """
    return numpy.sqrt(2. * numpy.abs(numpy.diagonal(hessian_inv)))
