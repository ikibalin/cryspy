"""Sigmas of the parameters from the inverse Hessian of chi^2.

The covariance of a least-squares fit is (A^T W A)^-1 for a linear model
y = A p with the weights W = 1/sigma_y^2 (Press et al., Numerical Recipes,
section 15.4); the Hessian of chi^2 is twice A^T W A. The sigmas were the
square roots of the diagonal of the inverse Hessian, sqrt(2) too small.
"""
import numpy
import pytest

from cryspy.cif.categories.inversed_hessian import InversedHessian, inversed_hessian_to_correlation
from cryspy.numerics.inversed_hessian import (
    calc_hessian_steps,
    calc_sigma_by_inversed_hessian,
    estimate_inversed_hessian_matrix,
    is_positive_definite,
)

# a straight line y = a + b x measured at 7 points with different errors
X = numpy.linspace(-1., 2., 7)
SIGMA_Y = numpy.array([0.1, 0.2, 0.15, 0.3, 0.1, 0.25, 0.2])
MATRIX_A = numpy.stack([numpy.ones_like(X), X], axis=1)
Y = MATRIX_A @ numpy.array([1., 0.5]) + SIGMA_Y * numpy.array([0.3, -1.2, 0.7, 0.1, -0.4, 1.5, -0.8])


def calc_chi_sq(param):
    return float(numpy.sum(numpy.square((Y - MATRIX_A @ param) / SIGMA_Y)))


def calc_covariance():
    matrix_a_w = MATRIX_A / SIGMA_Y[:, numpy.newaxis]
    return numpy.linalg.inv(matrix_a_w.T @ matrix_a_w)


def calc_inversed_hessian():
    # chi^2 is quadratic: its central differences are exact
    param_0 = numpy.linalg.lstsq(MATRIX_A / SIGMA_Y[:, numpy.newaxis], Y / SIGMA_Y, rcond=None)[0]
    return estimate_inversed_hessian_matrix(calc_chi_sq, param_0)[0]


def test_sigma_of_a_linear_fit():
    covariance = calc_covariance()
    sigma = calc_sigma_by_inversed_hessian(calc_inversed_hessian())
    assert sigma == pytest.approx(numpy.sqrt(numpy.diag(covariance)), rel=1e-6)


def test_correlation_of_a_linear_fit():
    covariance = calc_covariance()
    sigma_expected = numpy.sqrt(numpy.diag(covariance))
    correlation, sigma = inversed_hessian_to_correlation(calc_inversed_hessian())
    assert sigma == pytest.approx(sigma_expected, rel=1e-6)
    assert correlation == pytest.approx(covariance / numpy.outer(sigma_expected, sigma_expected), rel=1e-6)
    assert numpy.diag(correlation) == pytest.approx(1., rel=1e-9)


def test_inversed_hessian_from_correlation_and_sigmas():
    """The item made from the correlation matrix and the sigmas gives back
    the inverse Hessian, and the sigmas from its text are the same."""
    hessian_inv = calc_inversed_hessian()
    correlation, sigma = inversed_hessian_to_correlation(hessian_inv)
    item = InversedHessian()
    item.set_labels(["a", "b"])
    item.set_correlation_matrix(correlation)
    item.set_sigmas(sigma)
    item.form_inversed_hessian()
    assert item.matrix == pytest.approx(hessian_inv, rel=1e-9)

    item_2 = InversedHessian(with_labels=item.with_labels)
    item_2.form_object()
    assert item_2.sigma == pytest.approx(sigma, rel=1e-9)


def test_parameter_without_effect_gets_zero_row():
    """A third parameter chi^2 does not depend on (a background point out of
    the measured range) made the Hessian singular: numpy.linalg.inv refused
    it or, with another BLAS, gave sigmas of 1e19 and 0 to such parameters. It
    gets a zero row and column, and the line keeps its covariance."""
    param_0 = numpy.linalg.lstsq(MATRIX_A / SIGMA_Y[:, numpy.newaxis], Y / SIGMA_Y, rcond=None)[0]
    hessian_inv = estimate_inversed_hessian_matrix(lambda param: calc_chi_sq(param[:2]),
                                                   numpy.append(param_0, 5.))[0]
    assert hessian_inv is not None
    assert numpy.all(hessian_inv[2, :] == 0.) and numpy.all(hessian_inv[:, 2] == 0.)
    sigma = calc_sigma_by_inversed_hessian(hessian_inv)
    assert sigma[:2] == pytest.approx(numpy.sqrt(numpy.diag(calc_covariance())), rel=1e-6)
    assert sigma[2] == 0.


# a narrow peak at 50 (FWHM 0.33) measured from 49 to 51: steps of 1 % of its
# position (0.5) are wider than the peak, its sigmas are far smaller
X_PEAK = numpy.linspace(49., 51., 201)
SIGMA_PEAK = 0.02


def calc_peak(param):
    position, height = param
    return height * numpy.exp(-numpy.square((X_PEAK - position) / 0.2))


def calc_chi_sq_of_peak(param):
    return float(numpy.sum(numpy.square((calc_peak(numpy.array([50., 1.])) - calc_peak(param)) / SIGMA_PEAK)))


def calc_covariance_of_peak():
    """(J^T J)^-1 with the analytical derivatives of the peak at (50, 1)."""
    gauss = numpy.exp(-numpy.square((X_PEAK - 50.) / 0.2))
    jacobian = numpy.stack([gauss * 2. * (X_PEAK - 50.) / 0.2 ** 2, gauss], axis=1) / SIGMA_PEAK
    return numpy.linalg.inv(jacobian.T @ jacobian)


def test_steps_of_the_sigmas_give_the_covariance_of_a_narrow_peak():
    """The steps of 1 % (0.5 for the position 50) gave a wrong covariance,
    as for a cell length 5.64 Å (0.056 Å, while its sigma is 2e-4 Å); the
    sigmas as steps give the analytical one, its correlations too."""
    covariance = calc_covariance_of_peak()
    sigma_expected = numpy.sqrt(numpy.diag(covariance))
    param_0 = numpy.array([50., 1.])
    sigma_1_percent = calc_sigma_by_inversed_hessian(estimate_inversed_hessian_matrix(calc_chi_sq_of_peak, param_0)[0])
    assert abs(sigma_1_percent[0] / sigma_expected[0] - 1.) > 0.5
    hessian_inv = estimate_inversed_hessian_matrix(calc_chi_sq_of_peak, param_0, steps=sigma_expected)[0]
    correlation, sigma = inversed_hessian_to_correlation(hessian_inv)
    assert sigma == pytest.approx(sigma_expected, rel=1e-3)
    assert correlation == pytest.approx(covariance / numpy.outer(sigma_expected, sigma_expected), abs=1e-3)


def test_steps_are_the_smaller_of_the_sigmas_and_1_percent():
    """A sigma larger than 1 % of the value (a step out of the physical
    range of a poorly defined parameter) and a sigma 0 (no sigma) give 1 %,
    at least 1e-5."""
    steps = calc_hessian_steps(numpy.array([5.64, 0.3, 2., 0.]), numpy.array([2e-4, 0.5, 0., 0.]))
    assert steps == pytest.approx([2e-4, 0.003, 0.02, 1e-5])
    assert calc_hessian_steps(numpy.array([5.64, 0.])) == pytest.approx([0.0564, 1e-5])


def test_positive_definite_inverse_hessian():
    assert is_positive_definite(calc_inversed_hessian())
    # a correlation above 1: not a covariance
    assert not is_positive_definite(numpy.array([[1., 1.2], [1.2, 1.]]))
    assert not is_positive_definite(numpy.array([[-1., 0.], [0., 1.]]))
    # a parameter chi^2 does not depend on (zero row and column) is left out
    assert is_positive_definite(numpy.array([[1., 0., 0.2], [0., 0., 0.], [0.2, 0., 1.]]))
    assert not is_positive_definite(numpy.zeros((2, 2)))


def test_second_pass_with_the_sigmas_of_the_first():
    """Without the sigmas of a least-squares refinement (another method, the
    procedure rhochi_inversed_hessian) the steps of 1 % give the sigmas, which
    are the steps of a second estimate; a covariance that is not positive
    definite is replaced by the one of the least squares."""
    from cryspy.refinement.rhochi import estimate_free_inversed_hessian
    covariance = calc_covariance_of_peak()
    sigma = calc_sigma_by_inversed_hessian(estimate_free_inversed_hessian(calc_chi_sq_of_peak, numpy.array([50., 1.])))
    assert sigma == pytest.approx(numpy.sqrt(numpy.diag(covariance)), rel=1e-3)
    hess_inv_ls = 0.5 * covariance
    hess_inv = estimate_free_inversed_hessian(lambda param: -calc_chi_sq_of_peak(param), numpy.array([50., 1.]),
                                              hess_inv_ls)
    assert hess_inv is hess_inv_ls
