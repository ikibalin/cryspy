"""Moments induced by a magnetic field on the atoms of a crystal and on
their copies made by the symmetry elements.

The model of an atom (susceptibility, g-tensor, table of moments, crystal
field) is given
for the atom of atom_site in the Cartesian system x || a*, z || c. A
symmetry element with the rotation R (Cartesian, R = M r M^-1 of the
fractional r) moves the atom and turns its axial vectors with
R' = det(R) R: the copy in the field H has the moment
R' m(R'^-1 H), where m is the model of the atom. A linear model gives the
known R chi R^-1 H.
"""
import numpy

from cryspy.numerics.magnetism.crystal_field import calc_moment_by_crystal_field
from cryspy.numerics.magnetism.moment_models import (
    calc_moment_by_g_tensor,
    calc_moment_by_g_tensor_exchange,
    calc_moment_by_table,
)
from cryspy.numerics.matrix_operations import calc_det_m, calc_m_by_q, calc_m_v, transpose_m

na = numpy.newaxis

# models of the induced moments: the keys of the crystal dictionary of the
# atoms (index in atom_label) of every model
MODEL_INDEX_KEYS = ("atom_para_index", "atom_g_index", "atom_table_index", "atom_cef_index")


def calc_axial_rotations(rotations_ccs):
    """R' = det(R) R of the Cartesian rotations (9, n_symm) of the symmetry
    elements: the rotation of an axial vector (moment, field)."""
    return rotations_ccs * calc_det_m(rotations_ccs)[0][na]


def calc_local_fields(field_ccs, axial_rotations):
    """Field in the system of the atom for every copy: R'^-1 H = R'^T H.

    field_ccs (3, ...) and axial_rotations (9, n_symm) give (3, ..., n_symm).
    """
    rotations_t = transpose_m(axial_rotations)[0]
    shape_field = field_ccs.shape[1:]
    rotations_t = numpy.expand_dims(rotations_t, axis=tuple(range(1, 1 + len(shape_field))))
    return calc_m_v(rotations_t, field_ccs[..., na])[0]


def rotate_local_moments(moment_local, axial_rotations):
    """Moments R' m of the copies from the moments m in the system of the
    atom, shape (3, ..., n_symm, n_atom); axial_rotations (9, n_symm)."""
    n_axis = moment_local.ndim - 3
    rotations = numpy.expand_dims(axial_rotations, axis=tuple(range(1, 1 + n_axis)))[..., na]
    return calc_m_v(rotations, moment_local)[0]


def has_induced_moments(dict_crystal: dict, flag_susceptibility: bool = True) -> bool:
    """The crystal has atoms with a moment induced by the field: with the
    g-tensor, the table of moments or the crystal field, and
    (flag_susceptibility) with the susceptibility."""
    keys = MODEL_INDEX_KEYS if flag_susceptibility else MODEL_INDEX_KEYS[1:]
    return any(key in dict_crystal for key in keys)


def has_nonlinear_moments(dict_crystal: dict) -> bool:
    """The crystal has atoms whose moment is not linear in the field (the
    g-tensor, a table of moments or the crystal field): the analytical
    averaging over the powder, linear in the susceptibility, does not apply
    to them."""
    return has_induced_moments(dict_crystal, flag_susceptibility=False)


def take_model_tensors(dict_crystal: dict, key_tensor: str, key_sc: str):
    """Tensors (6, n_atom) of a model with the symmetry constraints of their
    sites applied (sc (6, 6, n_atom) times the independent values)."""
    return (dict_crystal[key_sc] * dict_crystal[key_tensor][na, :, :]).sum(axis=1)


def take_induced_atom_index(dict_crystal: dict, flag_susceptibility: bool = True):
    """Indices (in atom_label) of the atoms with induced moments, in the
    order of calc_induced_moments_by_dictionary."""
    keys = MODEL_INDEX_KEYS if flag_susceptibility else MODEL_INDEX_KEYS[1:]
    l_index = [dict_crystal[key] for key in keys if key in dict_crystal]
    if len(l_index) == 0:
        return numpy.zeros((0,), dtype=int)
    return numpy.concatenate(l_index)


def calc_induced_moments_by_dictionary(
        dict_crystal: dict, field_ccs, temperature, axial_rotations,
        flag_susceptibility: bool = True):
    """Moments of the copies of the atoms with induced moments.

    Parameters
    ----------
    dict_crystal : dict
        Crystal dictionary with the models: susceptibility (atom_para_*),
        g-tensor (atom_g_*), the table of moments (atom_table_*) and the
        crystal field (atom_cef_*).
    field_ccs : numpy.ndarray
        Magnetic field in T, shape (3, n_field), Cartesian x || a*, z || c.
    temperature : float or numpy.ndarray
        Temperature in K, scalar or (n_field,); needed by the g-tensor and
        the crystal field.
    axial_rotations : numpy.ndarray
        R' = det(R) R (9, n_symm) of the symmetry elements
        (calc_axial_rotations).
    flag_susceptibility : bool
        Take the atoms with the susceptibility too (linear moments).

    Returns
    -------
    numpy.ndarray
        Moments in μB, shape (3, n_field, n_symm, n_atom_induced): copy s
        of atom a (take_induced_atom_index) in field f.
    """
    field_local = calc_local_fields(field_ccs, axial_rotations)
    l_moment = []
    if flag_susceptibility and "atom_para_index" in dict_crystal:
        chi = calc_m_by_q(take_model_tensors(dict_crystal, "atom_para_susceptibility", "atom_para_sc_chi"))
        l_moment.append(calc_m_v(chi[:, na, na, :], field_local[..., na])[0])
    if "atom_g_index" in dict_crystal:
        temperature_field = take_temperature_of_fields(temperature, "g-tensor")
        g_tensor = take_model_tensors(dict_crystal, "atom_g_tensor", "atom_sc_g_tensor")
        exchange_tensor = take_g_atom_exchange_tensors(dict_crystal)
        if exchange_tensor is None:
            l_moment.append(calc_moment_by_g_tensor(
                field_local[..., na], g_tensor[:, na, na, :], temperature_field)[0])
        else:
            l_moment.append(calc_moment_by_g_tensor_exchange(
                field_local[..., na], g_tensor[:, na, na, :], exchange_tensor[:, na, na, :],
                temperature_field))
    if "atom_table_index" in dict_crystal:
        l_moment.append(calc_moments_by_table_by_dictionary(dict_crystal, field_local))
    if "atom_cef_index" in dict_crystal:
        l_moment.append(calc_moments_by_crystal_field_by_dictionary(
            dict_crystal, field_local, take_temperature_of_fields(temperature, "crystal field")))
    if len(l_moment) == 0:
        return numpy.zeros(field_local.shape + (0,), dtype=float)
    return rotate_local_moments(numpy.concatenate(l_moment, axis=-1), axial_rotations)


def take_temperature_of_fields(temperature, model_name: str):
    """Temperature (K) of the fields (3, n_field, n_symm) of a model that
    needs it: a scalar, or (n_field, 1, 1) of the points of an experiment."""
    # NaN: a point without a temperature
    if temperature is None or not numpy.all(numpy.asarray(temperature, dtype=float) > 0.):
        raise ValueError(
            f"The moments of the {model_name:} need the temperature (K, > 0) of the experiment: "
            "give _setup_temperature.")
    temperature_field = numpy.asarray(temperature, dtype=float)
    if temperature_field.ndim == 1:
        temperature_field = temperature_field[:, na, na]
    return temperature_field


def calc_moments_by_crystal_field_by_dictionary(dict_crystal: dict, field_local, temperature_field):
    """Moments (3, n_field, n_symm, n_atom_cef) of the atoms with a crystal
    field (atom_cef_*) in the local fields (3, n_field, n_symm): the field
    is turned into the axes of the Stevens parameters (rows of
    atom_cef_axes) and the moment back."""
    # the temperature is shaped for an axis of the atoms after the fields
    temperature_atom = numpy.broadcast_to(temperature_field, field_local[..., na].shape[1:])[..., 0]
    l_moment = []
    for i_atom in range(dict_crystal["atom_cef_index"].size):
        axes = dict_crystal["atom_cef_axes"][:, i_atom].reshape((3, 3))
        field_axes = numpy.tensordot(axes, field_local, axes=(1, 0))
        moment_axes = calc_moment_by_crystal_field(
            field_axes, dict_crystal["atom_cef_j"][i_atom], dict_crystal["atom_cef_g"][i_atom],
            dict_crystal["atom_cef_parameters"][:, i_atom], temperature_atom)
        l_moment.append(numpy.tensordot(axes.transpose(), moment_axes, axes=(1, 0)))
    return numpy.stack(l_moment, axis=-1)


def take_g_atom_exchange_tensors(dict_crystal: dict):
    """Tensors (6, n_atom_g) of the molecular field of the atoms with the
    g-tensor (zero for an atom without atom_site_exchange), or None
    without exchange. The exchange is a part of the g-tensor model only."""
    if "atom_exchange_index" not in dict_crystal:
        return None
    atom_g_index = dict_crystal["atom_g_index"]
    exchange_index = dict_crystal["atom_exchange_index"]
    flag_2d = exchange_index[:, na] == atom_g_index[na, :]
    flag_without_g = numpy.logical_not(numpy.any(flag_2d, axis=1))
    if numpy.any(flag_without_g):
        labels = ", ".join(dict_crystal["atom_exchange_label"][flag_without_g])
        raise ValueError(
            f"The exchange (atom_site_exchange) of {labels:} is a part of the g-tensor model: "
            "give their g-tensors (atom_site_g_tensor).")
    exchange_tensor = take_model_tensors(dict_crystal, "atom_exchange_tensor", "atom_sc_exchange")
    return (exchange_tensor[:, :, na] * flag_2d[na, :, :]).sum(axis=1)


def calc_moments_by_table_by_dictionary(dict_crystal: dict, field_local):
    """Moments (3, n_field, n_symm, n_atom_table) of the atoms with a table
    of moments (atom_table_*) times their scales, in the local fields
    (3, n_field, n_symm)."""
    table_scale = dict_crystal["atom_table_scale"]
    row_atom = dict_crystal["atom_table_row_atom"]
    shape = field_local.shape
    field_flat = field_local.reshape((3, -1))
    l_moment = []
    for i_atom, scale in enumerate(table_scale):
        flag_row = row_atom == i_atom
        moment = calc_moment_by_table(
            field_flat, dict_crystal["atom_table_field_direction"][:, flag_row],
            dict_crystal["atom_table_moment"][:, flag_row])
        l_moment.append(scale * moment.reshape(shape))
    return numpy.stack(l_moment, axis=-1)
