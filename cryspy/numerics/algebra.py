"""Module realized some mathematical functions.

Functions
---------
    - calc_scalar_product_by_vectors
    - calc_scalar_product_by_complex_vectors
    - calc_modulus_sq_by_complex_vector

"""


def calc_scalar_product_by_vectors(vector_1, vector_2, flag_vector_1=False,
                                   flag_vector_2=False):
    """Products of the components of two vectors, with derivatives.

    The products are not summed: the result is the tuple
    (v1_x*v2_x, v1_y*v2_y, v1_z*v2_z); sum it for the scalar product.

    Parameters
    ----------
    vector_1 : tuple
        Components of the first vector in a Cartesian coordinate system; each
        component is a number or a numpy array (the same shape for all).
    vector_2 : tuple
        Components of the second vector, in the same system.
    flag_vector_1 : bool
        Calculate the derivatives over the components of vector_1.
    flag_vector_2 : bool
        Calculate the derivatives over the components of vector_2.

    Returns
    -------
    product : tuple
        Products of the components.
    dder : dict
        With a flag set: "der__vector_1" and "der__vector_2", the tuples of the
        derivatives of the products over the components of each vector.
    """
    product = tuple([v_1*v_2 for v_1, v_2 in zip(vector_1, vector_2)])
    flag_derivatives = any([flag_vector_1, flag_vector_2])
    if flag_derivatives:
        der_vector_1, der_vector_2 = [], []
        for v_1, v_2 in zip(vector_1, vector_2):
            der_vector_1.append((v_1*0.+1.)*v_2)
            der_vector_2.append(v_1*(v_2*0.+1.))
        dder = {"der__vector_1": tuple(der_vector_1),
                "der__vector_2": tuple(der_vector_2)}
    else:
        dder = {}
    return product, dder


def calc_scalar_product_by_complex_vectors(
        vector_1, vector_2, flag_vector_1=False, flag_vector_2=False):
    """Scalar product of two complex vectors (without complex conjugation).

    Returns v1_x*v2_x + v1_y*v2_y + v1_z*v2_z.

    Parameters
    ----------
    vector_1 : tuple
        Three components of the first vector in a Cartesian coordinate system,
        complex numbers or numpy arrays of the same shape.
    vector_2 : tuple
        Three components of the second vector, in the same system.
    flag_vector_1 : bool
        Calculate the derivatives over the real and imaginary parts of the
        components of vector_1.
    flag_vector_2 : bool
        Calculate the derivatives over the real and imaginary parts of the
        components of vector_2.

    Returns
    -------
    product : complex or numpy.ndarray
        The scalar product.
    dder : dict
        Tuples of derivatives "der__vector_1_re", "der__vector_1_im",
        "der__vector_2_re", "der__vector_2_im" for the flags set.
    """
    product_comp = tuple([v_1*v_2 for v_1, v_2 in zip(vector_1, vector_2)])
    product = product_comp[0] + product_comp[1] + product_comp[2]
    flag_derivatives = any([flag_vector_1, flag_vector_2])
    dder = {}
    if flag_derivatives:
        der_vector_1_re, der_vector_1_im = [], []
        der_vector_2_re, der_vector_2_im = [], []
        for v_1, v_2 in zip(vector_1, vector_2):
            der_vector_1_re.append((v_1*0.+1.)*v_2)
            der_vector_1_im.append((v_1*0.+1.)*v_2)
            der_vector_2_re.append(v_1*(v_2*0.+1.))
            der_vector_2_im.append(v_1*(v_2*0.+1.))
        if flag_vector_1:
            dder["der__vector_1_re"] = tuple(der_vector_1_re)
            dder["der__vector_1_im"] = tuple(der_vector_1_im)
        if flag_vector_2:
            dder["der__vector_2_re"] = tuple(der_vector_2_re)
            dder["der__vector_2_im"] = tuple(der_vector_2_im)
    return product, dder


def calc_modulus_sq_by_complex_vector(vector_1, flag_vector_1=False):
    """Squared modulus |v|^2 = sum of |v_i|^2 of a complex vector.

    Parameters
    ----------
    vector_1 : tuple
        Three components of the vector in a Cartesian coordinate system,
        complex numbers or numpy arrays of the same shape.
    flag_vector_1 : bool
        Calculate the derivatives over the real and imaginary parts of the
        components.

    Returns
    -------
    modulus : float or numpy.ndarray
        The squared modulus.
    dder : dict
        With flag_vector_1: "der__vector_1_re" and "der__vector_1_im", the
        tuples 2*Re(v_i) and 2*Im(v_i).
    """
    modulus_comp = tuple([(v_1*v_1.conjugate()).real for v_1 in vector_1])
    modulus = modulus_comp[0]+modulus_comp[1]+modulus_comp[2]
    flag_derivatives = any([flag_vector_1])
    if flag_derivatives:
        der_vector_1_re, der_vector_1_im = [], []
        for v_1 in vector_1:
            der_vector_1_re.append(2.*v_1.real)
            der_vector_1_im.append(2.*v_1.imag)
        dder = {"der__vector_1_re": tuple(der_vector_1_re),
                "der__vector_1_im": tuple(der_vector_1_im)}
    else:
        dder = {}
    return modulus, dder
