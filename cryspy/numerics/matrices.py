"""Mactices functions.

Functions
---------
    - calc_chi_sq
    - transform_string_to_r_b
    - transform_string_to_digits
    - transform_fraction_with_label_to_string
    - transform_digits_to_string
    - transform_r_b_to_string
    - calc_mRmCmRT
    - calc_rotation_matrix_ij_by_euler_angles
    - calc_euler_angles_by_rotation_matrix_ij
    - calc_determinant_matrix_ij
    - calc_inverse_matrix_ij
    - calc_rotation_matrix_ij_around_axis
    - calc_product_matrices
    - calc_product_matrix_vector
    - calc_vector_angle
    - calc_vector_product
    - scalar_product
    - calc_rotation_matrix_by_two_vectors
    - calc_bilinear_interpolation_on_grid
    - ortogonalize_matrix
"""
import numpy
import scipy.interpolate

from cryspy.numerics.agreement_factors import calc_chi_sq_by_signal

# the transformations of symmetry strings live in numerics/strings.py; their
# names stay importable from here (old module function_1_matrices)
from cryspy.numerics.strings import (  # noqa: F401
    transform_digits_to_string,
    transform_fraction_with_label_to_string,
    transform_r_b_to_string,
    transform_string_to_digits,
    transform_string_to_r_b,
)


def calc_chi_sq(y_exp, y_error, y_model, der_y=None):
    """Chi-square sum(((y_exp - y_model)/y_error)^2) and its gradient.

    Parameters
    ----------
    y_exp : numpy.ndarray
        Experimental values, shape (n_point,).
    y_error : numpy.ndarray
        Their sigmas, shape (n_point,).
    y_model : numpy.ndarray
        Model values, shape (n_point,).
    der_y : numpy.ndarray, optional
        Derivatives of y_model over the parameters, shape (n_point,
        n_parameter).

    Returns
    -------
    chi_sq : float
    der_chi_sq : numpy.ndarray or None
        Derivatives of chi_sq over the parameters, shape (n_parameter,);
        None without der_y.
    """
    chi_sq, dder = calc_chi_sq_by_signal(
        y_exp, y_error, y_model, flag_signal_model=der_y is not None)
    if der_y is not None:
        der_chi_sq = (dder["signal_model"][:, numpy.newaxis]*der_y).sum(axis=0)
    else:
        der_chi_sq = None
    return chi_sq, der_chi_sq


def calc_mRmCmRT(r_ij, c_ij):
    """Matrix product R C R^T (transformation of a tensor by a rotation).

    Parameters
    ----------
    r_ij : tuple
        Components r11, r12, r13, r21, r22, r23, r31, r32, r33 of R; numbers
        or numpy arrays of the same shape.
    c_ij : tuple
        Components c11, ..., c33 of C, in the same order.

    Returns
    -------
    tuple
        The 9 components of R C R^T, in the same order.
    """
    r11, r12, r13, r21, r22, r23, r31, r32, r33 = r_ij
    rt_ij = r11, r21, r31, r12, r22, r32, r13, r23, r33
    rcrt_ij = calc_product_matrices(r_ij, c_ij, rt_ij)
    rcrt_11, rcrt_12, rcrt_13, rcrt_21, rcrt_22, rcrt_23, rcrt_31, rcrt_32, \
        rcrt_33 = rcrt_ij
    return rcrt_11, rcrt_12, rcrt_13, rcrt_21, rcrt_22, rcrt_23, rcrt_31, \
        rcrt_32, rcrt_33


def calc_rotation_matrix_ij_by_euler_angles(alpha, beta, gamma):
    """Rotation matrix from Tait-Bryan angles: R = Rz(gamma) Ry(beta) Rx(alpha).

    Parameters
    ----------
    alpha : float or numpy.ndarray
        Rotation angle psi around the x axis, in radians (0 to 2 pi).
    beta : float or numpy.ndarray
        Rotation angle theta around the y axis, in radians (-pi/2 to pi/2).
    gamma : float or numpy.ndarray
        Rotation angle phi around the z axis, in radians (0 to 2 pi).

    Returns
    -------
    tuple
        Components rm_11, rm_12, rm_13, rm_21, ..., rm_33 of the matrix.
    """
    psi, theta, phi = alpha, beta, gamma
    rm_11 = numpy.cos(theta)*numpy.cos(phi)
    rm_21 = numpy.cos(theta)*numpy.sin(phi)
    rm_31 = -numpy.sin(theta)
    rm_12 = numpy.sin(psi)*numpy.sin(theta)*numpy.cos(phi) - \
        numpy.cos(psi)*numpy.sin(phi)
    rm_22 = numpy.sin(psi)*numpy.sin(theta)*numpy.sin(phi) + \
        numpy.cos(psi)*numpy.cos(phi)
    rm_32 = numpy.sin(psi)*numpy.cos(theta)
    rm_13 = numpy.cos(psi)*numpy.sin(theta)*numpy.cos(phi) + \
        numpy.sin(psi)*numpy.sin(phi)
    rm_23 = numpy.cos(psi)*numpy.sin(theta)*numpy.sin(phi) - \
        numpy.sin(psi)*numpy.cos(phi)
    rm_33 = numpy.cos(psi)*numpy.cos(theta)
    return rm_11, rm_12, rm_13, rm_21, rm_22, rm_23, rm_31, rm_32, rm_33


def calc_euler_angles_by_rotation_matrix_ij(rm_ij):
    """Tait-Bryan angles of a rotation matrix R = Rz(phi) Ry(theta) Rx(psi).

    The inverse of calc_rotation_matrix_ij_by_euler_angles.

    Parameters
    ----------
    rm_ij : tuple
        Components rm_11, rm_12, rm_13, rm_21, ..., rm_33 of one rotation
        matrix (numbers).

    Returns
    -------
    list
        The two solutions [[psi1, theta1, phi1], [psi2, theta2, phi2]] in
        radians; for theta = +-pi/2 (rm_31 = -+1) the single solution
        [psi, theta, 0].
    """
    rm_11, rm_12, rm_13, rm_21, rm_22, rm_23, rm_31, rm_32, rm_33 = rm_ij
    if (abs(rm_31) != 1.):
        theta1 = -1*numpy.arcsin(rm_31)
        theta2 = numpy.pi-theta1
        psi1 = numpy.arctan2((rm_32)/numpy.cos(theta1),
                             (rm_33)/numpy.cos(theta1))
        psi2 = numpy.arctan2((rm_32)/numpy.cos(theta2),
                             (rm_33)/numpy.cos(theta2))
        phi1 = numpy.arctan2((rm_21)/numpy.cos(theta1),
                             (rm_11)/numpy.cos(theta1))
        phi2 = numpy.arctan2((rm_21)/numpy.cos(theta2),
                             (rm_11)/numpy.cos(theta2))
        res = [[psi1, theta1, phi1], [psi2, theta2, phi2]]
    else:
        phi = 0
        if (rm_31 == -1):
            theta = numpy.pi/2
            psi = phi+numpy.arctan2(rm_12, rm_13)
            res = [psi, theta, phi]
        else:
            theta = -1*numpy.pi/2
            psi = -1*phi+numpy.arctan2(-1*rm_12, -1*rm_13)
            res = [psi, theta, phi]
    return res


def calc_determinant_matrix_ij(m_ij):
    """Calculate determinant of the matrix / matrices.

    Parameters
    ----------
    m_ij : TYPE
        m_ij = m_11, m_12, m_13, m_21, m_22, m_23, m_31, m_32, m_33

    Returns
    -------
    det : TYPE
        DESCRIPTION.

    """
    m_11, m_12, m_13, m_21, m_22, m_23, m_31, m_32, m_33 = m_ij
    det = m_11*m_22*m_33 - m_11*m_23*m_32  \
        - m_12*m_21*m_33 + m_12*m_23*m_31  \
        + m_13*m_21*m_32 - m_13*m_22*m_31
    return det


def calc_inverse_matrix_ij(m_ij):
    """Calculate inverse matrix / matrices.

    Parameters
    ----------
    m_ij : TYPE
        m_ij = m_11, m_12, m_13, m_21, m_22, m_23, m_31, m_32, m_33

    Returns
    -------
    m_i_11 : TYPE
        DESCRIPTION.
    m_i_12 : TYPE
        DESCRIPTION.
    m_i_13 : TYPE
        DESCRIPTION.
    m_i_21 : TYPE
        DESCRIPTION.
    m_i_22 : TYPE
        DESCRIPTION.
    m_i_23 : TYPE
        DESCRIPTION.
    m_i_31 : TYPE
        DESCRIPTION.
    m_i_32 : TYPE
        DESCRIPTION.
    m_i_33 : TYPE
        DESCRIPTION.

    """
    eps = 1.0e-12
    det = calc_determinant_matrix_ij(m_ij)
    m_11, m_12, m_13, m_21, m_22, m_23, m_31, m_32, m_33 = m_ij
    inv_det = numpy.where(det < eps, 0., 1./det)
    m_i_11 = +(m_22*m_33-m_23*m_32) * inv_det
    m_i_21 = -(m_21*m_33-m_23*m_31) * inv_det
    m_i_31 = +(m_21*m_32-m_22*m_31) * inv_det
    m_i_12 = -(m_12*m_33-m_13*m_32) * inv_det
    m_i_22 = +(m_11*m_33-m_13*m_31) * inv_det
    m_i_32 = -(m_11*m_32-m_12*m_31) * inv_det
    m_i_13 = +(m_12*m_23-m_13*m_22) * inv_det
    m_i_23 = -(m_11*m_23-m_13*m_21) * inv_det
    m_i_33 = +(m_11*m_22-m_12*m_21) * inv_det
    return m_i_11, m_i_12, m_i_13, m_i_21, m_i_22, m_i_23, m_i_31, m_i_32, \
        m_i_33


def calc_rotation_matrix_ij_around_axis(angle, axis="x"):
    """Calculate rotation matrix around given axis.

    Parameters
    ----------
    angle : TYPE
        DESCRIPTION.
    axis : TYPE, optional
        DESCRIPTION. The default is "x".

    Returns
    -------
    r_m_11 : TYPE
        DESCRIPTION.
    r_m_12 : TYPE
        DESCRIPTION.
    r_m_13 : TYPE
        DESCRIPTION.
    r_m_21 : TYPE
        DESCRIPTION.
    r_m_22 : TYPE
        DESCRIPTION.
    r_m_23 : TYPE
        DESCRIPTION.
    r_m_31 : TYPE
        DESCRIPTION.
    r_m_32 : TYPE
        DESCRIPTION.
    r_m_33 : TYPE
        DESCRIPTION.

    """
    np_zero = 0.*angle
    np_one = 1. + np_zero
    if axis.lower() == "y":
        r_m_11 = numpy.cos(angle)
        r_m_12 = np_zero
        r_m_13 = numpy.sin(angle)
        r_m_21 = np_zero
        r_m_22 = np_one
        r_m_23 = np_zero
        r_m_31 = -numpy.sin(angle)
        r_m_32 = np_zero
        r_m_33 = numpy.cos(angle)
    elif axis.lower() == "z":
        r_m_11 = numpy.cos(angle)
        r_m_12 = numpy.sin(angle)
        r_m_13 = np_zero
        r_m_21 = -numpy.sin(angle)
        r_m_22 = numpy.cos(angle)
        r_m_23 = np_zero
        r_m_31 = np_zero
        r_m_32 = np_zero
        r_m_33 = np_one
    else:
        # by default "x"
        r_m_11 = np_one
        r_m_12 = np_zero
        r_m_13 = np_zero
        r_m_21 = np_zero
        r_m_22 = numpy.cos(angle)
        r_m_23 = numpy.sin(angle)
        r_m_31 = np_zero
        r_m_32 = -numpy.sin(angle)
        r_m_33 = numpy.cos(angle)
    return r_m_11, r_m_12, r_m_13, r_m_21, r_m_22, r_m_23, r_m_31, r_m_32, \
        r_m_33


def calc_product_matrices(m_1_ij, m_2_ij, *argv):
    """Product of two or more 3x3 matrices, m_1 m_2 ... (left to right).

    Parameters
    ----------
    m_1_ij : tuple
        Components m_11, m_12, m_13, m_21, ..., m_33 of the first matrix;
        numbers or numpy arrays of the same shape.
    m_2_ij : tuple
        Components of the second matrix; further matrices may follow.

    Returns
    -------
    tuple
        The 9 components of the product.
    """
    if len(argv) == 0:
        m_1_11, m_1_12, m_1_13, m_1_21, m_1_22, m_1_23, m_1_31, m_1_32, \
            m_1_33 = m_1_ij
        m_2_11, m_2_12, m_2_13, m_2_21, m_2_22, m_2_23, m_2_31, m_2_32, \
            m_2_33 = m_2_ij

        m_3_11 = m_1_11*m_2_11 + m_1_12*m_2_21 + m_1_13*m_2_31
        m_3_12 = m_1_11*m_2_12 + m_1_12*m_2_22 + m_1_13*m_2_32
        m_3_13 = m_1_11*m_2_13 + m_1_12*m_2_23 + m_1_13*m_2_33

        m_3_21 = m_1_21*m_2_11 + m_1_22*m_2_21 + m_1_23*m_2_31
        m_3_22 = m_1_21*m_2_12 + m_1_22*m_2_22 + m_1_23*m_2_32
        m_3_23 = m_1_21*m_2_13 + m_1_22*m_2_23 + m_1_23*m_2_33

        m_3_31 = m_1_31*m_2_11 + m_1_32*m_2_21 + m_1_33*m_2_31
        m_3_32 = m_1_31*m_2_12 + m_1_32*m_2_22 + m_1_33*m_2_32
        m_3_33 = m_1_31*m_2_13 + m_1_32*m_2_23 + m_1_33*m_2_33
    else:
        m_h_ij = calc_product_matrices(m_1_ij, m_2_ij)
        m_3_11, m_3_12, m_3_13, m_3_21, m_3_22, m_3_23, m_3_31, m_3_32, \
            m_3_33 = calc_product_matrices(m_h_ij, *argv)
    return m_3_11, m_3_12, m_3_13, m_3_21, m_3_22, m_3_23, m_3_31, m_3_32, \
        m_3_33


def calc_product_matrix_vector(m_ij, v_j):
    """Product m v of a 3x3 matrix and a vector.

    Parameters
    ----------
    m_ij : tuple
        Components m_11, m_12, m_13, m_21, ..., m_33 of the matrix; numbers
        or numpy arrays of the same shape.
    v_j : tuple
        Components v_1, v_2, v_3 of the vector.

    Returns
    -------
    tuple
        The 3 components of the product.
    """
    m_11, m_12, m_13, m_21, m_22, m_23, m_31, m_32, m_33 = m_ij
    v_1, v_2, v_3 = v_j
    o_1 = m_11*v_1 + m_12*v_2 + m_13*v_3
    o_2 = m_21*v_1 + m_22*v_2 + m_23*v_3
    o_3 = m_31*v_1 + m_32*v_2 + m_33*v_3
    return o_1, o_2, o_3


def calc_vector_angle(v_1_i, v_2_i):
    """Angle between two vectors, in radians.

    Parameters
    ----------
    v_1_i : tuple
        Components of the first vector in a Cartesian coordinate system;
        numbers or numpy arrays of the same shape.
    v_2_i : tuple
        Components of the second vector, in the same system.

    Returns
    -------
    float or numpy.ndarray
        The angle from 0 to pi; arccos(0.99999) when both vectors are zero.
    """
    eps = 1e-12
    v_1_1, v_1_2, v_1_3 = v_1_i
    v_2_1, v_2_2, v_2_3 = v_2_i
    prod_v_12 = v_1_1*v_2_1 + v_1_2*v_2_2 + v_1_3*v_2_3
    norm_v_1 = numpy.sqrt(numpy.square(v_1_1) + numpy.square(v_1_2) +
                          numpy.square(v_1_3))
    norm_v_2 = numpy.sqrt(numpy.square(v_2_1) + numpy.square(v_2_2) +
                          numpy.square(v_2_3))
    flag_12 = numpy.logical_or((norm_v_1 > eps), (norm_v_2 > eps))

    angle = numpy.arccos(numpy.where(flag_12, prod_v_12 / (norm_v_1*norm_v_2),
                                     0.99999))
    return angle


def calc_vector_product(v_1_i, v_2_i):
    """Vector (cross) product v_1 x v_2 in a right-handed Cartesian system.

    Parameters
    ----------
    v_1_i : tuple
        Components of the first vector; numbers or numpy arrays of the same
        shape.
    v_2_i : tuple
        Components of the second vector.

    Returns
    -------
    tuple
        The 3 components of the product.
    """
    v_1_1, v_1_2, v_1_3 = v_1_i
    v_2_1, v_2_2, v_2_3 = v_2_i
    o_1 = v_1_2 * v_2_3 - v_1_3 * v_2_2
    o_2 = v_1_3 * v_2_1 - v_1_1 * v_2_3
    o_3 = v_1_1 * v_2_2 - v_1_2 * v_2_1
    return o_1, o_2, o_3


def scalar_product(v_1_i, v_2_i):
    """Scalar product v_1 . v_2 of two vectors in a Cartesian coordinate system.

    Parameters
    ----------
    v_1_i : tuple
        Components of the first vector; numbers or numpy arrays of the same
        shape.
    v_2_i : tuple
        Components of the second vector.

    Returns
    -------
    float or numpy.ndarray
        The scalar product.
    """
    v_1_1, v_1_2, v_1_3 = v_1_i
    v_2_1, v_2_2, v_2_3 = v_2_i
    return v_1_1*v_2_1 + v_1_2*v_2_2 + v_1_3*v_2_3


def calc_rotation_matrix_by_two_vectors(v_1_i, v_2_i, ax_1="x", ax_2="y"):
    """Rotation matrix whose columns are the axes defined by two vectors.

    The first column e_x is v_1 normalized, the third e_z is along
    v_1 x v_2, the second is e_y = e_z x e_x: v_2 lies in the (e_x, e_y)
    plane.

    Parameters
    ----------
    v_1_i : tuple
        Components of the first vector in a Cartesian coordinate system.
    v_2_i : tuple
        Components of the second vector, not parallel to the first.
    ax_1 : str
        Not used: the first vector always gives the x axis.
    ax_2 : str
        Not used: the second vector always lies in the xy plane.

    Returns
    -------
    tuple
        Components rm_11, rm_12, rm_13, rm_21, ..., rm_33 of the matrix.
    """
    norm_v_1 = numpy.sqrt(numpy.square(v_1_i[0]) + numpy.square(v_1_i[1]) +
                          numpy.square(v_1_i[2]))
    norm_v_2 = numpy.sqrt(numpy.square(v_2_i[0]) + numpy.square(v_2_i[1]) +
                          numpy.square(v_2_i[2]))
    e_x = (v_1_i[0]/norm_v_1, v_1_i[1]/norm_v_1, v_1_i[2]/norm_v_1)
    e_12 = (v_2_i[0]/norm_v_2, v_2_i[1]/norm_v_2, v_2_i[2]/norm_v_2)
    v_z = calc_vector_product(e_x, e_12)
    norm_v_z = numpy.sqrt(numpy.square(v_z[0]) + numpy.square(v_z[1]) +
                          numpy.square(v_z[2]))
    e_z = (v_z[0]/norm_v_z, v_z[1]/norm_v_z, v_z[2]/norm_v_z)
    e_y = calc_vector_product(e_z, e_x)
    rm_11, rm_12, rm_13 = e_x[0], e_y[0], e_z[0]
    rm_21, rm_22, rm_23 = e_x[1], e_y[1], e_z[1]
    rm_31, rm_32, rm_33 = e_x[2], e_y[2], e_z[2]
    return rm_11, rm_12, rm_13, rm_21, rm_22, rm_23, rm_31, rm_32, rm_33


def calc_bilinear_interpolation_on_grid(
        x_grid: numpy.ndarray, y_grid: numpy.ndarray, z_grid: numpy.ndarray,
        x: numpy.ndarray, y: numpy.ndarray) -> numpy.ndarray:
    """Bilinear interpolation of values given on a rectangular grid.

    Replaces ``scipy.interpolate.interp2d`` (removed in scipy 1.14) for the
    2D powder background and the offsets of 2D powder patterns. Outside the
    grid the value of the nearest edge is taken, as in the background of the
    RhoChi refinement (rhochi_pd2d.calc_background).

    Parameters
    ----------
    x_grid, y_grid : numpy.ndarray
        Grid points along x and y, shapes (n_x_grid,) and (n_y_grid,), any order.
    z_grid : numpy.ndarray
        Values on the grid, shape (n_x_grid, n_y_grid).
    x, y : numpy.ndarray
        Points along x and y, shapes (n_x,) and (n_y,), the same units as the grid.

    Returns
    -------
    numpy.ndarray
        Values at the points (x_i, y_j), shape (n_x, n_y).
    """
    x_grid = numpy.asarray(x_grid, dtype=float)
    y_grid = numpy.asarray(y_grid, dtype=float)
    z_grid = numpy.asarray(z_grid, dtype=float)
    order_x, order_y = numpy.argsort(x_grid), numpy.argsort(y_grid)
    x_grid, y_grid = x_grid[order_x], y_grid[order_y]
    z_grid = z_grid[order_x][:, order_y]
    x_2d, y_2d = numpy.meshgrid(
        numpy.clip(x, x_grid[0], x_grid[-1]), numpy.clip(y, y_grid[0], y_grid[-1]),
        indexing="ij")
    if x_grid.size == 1 or y_grid.size == 1:
        # one grid line: linear interpolation along the other axis only
        if x_grid.size == 1 and y_grid.size == 1:
            return numpy.full(x_2d.shape, z_grid[0, 0])
        if x_grid.size == 1:
            return numpy.interp(y_2d, y_grid, z_grid[0, :])
        return numpy.interp(x_2d, x_grid, z_grid[:, 0])
    func = scipy.interpolate.RegularGridInterpolator((x_grid, y_grid), z_grid, method="linear")
    return func(numpy.stack([x_2d, y_2d], axis=-1))


def ortogonalize_matrix(m_ij, m_norm_ij):
    """Tensor of the normalized direct system turned to the Cartesian system: M m M^T.

    The matrix m_norm takes the coordinates in the system (a/|a|, b/|b|, c/|c|)
    to the Cartesian system x || a*, z || c, y = [z x] (right-handed):
    x_cart = m_norm x_direct, with

    m_norm = [[(1 - cos^2 alpha1 - cos^2 alpha2 - cos^2 alpha3
               + 2 cos alpha1 cos alpha2 cos alpha3)^0.5 / sin alpha1, 0, 0],
              [(cos alpha3 - cos alpha1 cos alpha2) / sin alpha1, sin alpha1, 0],
              [cos alpha2, cos alpha1, 1]].

    Parameters
    ----------
    m_ij : tuple
        Components m_11, m_12, ..., m_33 of the tensor in the normalized direct
        system; numbers or numpy arrays of the same shape.
    m_norm_ij : tuple
        Components of m_norm, in the same order.

    Returns
    -------
    tuple
        The 9 components of the tensor in the Cartesian system.
    """
    s_11, s_12, s_13, s_21, s_22, s_23, s_31, s_32, s_33 = calc_mRmCmRT(
        m_norm_ij, m_ij)
    return s_11, s_12, s_13, s_21, s_22, s_23, s_31, s_32, s_33

