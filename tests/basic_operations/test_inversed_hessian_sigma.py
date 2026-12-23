"""Sigmas of the parameters from the inverse Hessian of chi^2.

The covariance of a least-squares fit is (A^T W A)^-1 for a linear model
y = A p with the weights W = 1/sigma_y^2 (Press et al., Numerical Recipes,
section 15.4); the Hessian of chi^2 is twice A^T W A. The sigmas were the
square roots of the diagonal of the inverse Hessian, sqrt(2) too small.
"""
import numpy
import pytest

from cryspy.cif.categories.inversed_hessian import InversedHessian, inversed_hessian_to_correlation
from cryspy.numerics.inversed_hessian import calc_sigma_by_inversed_hessian, estimate_inversed_hessian_matrix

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
