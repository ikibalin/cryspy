import numpy

from .extinction import calc_extinction_sphere
from .flip_ratio import (
    calc_asymmetry_by_iint,
    calc_flip_ratio_by_iint,
    calc_iint,
)
from .local_susceptibility import (
    calc_m_r_inv_m,
)
from .matrix_operations import (
    calc_det_m,
    calc_m1_m2_inv_m1,
    calc_m_q_inv_m,
    calc_m_v,
    calc_mm_as_m1_m2_inv_m1,
    calc_mm_as_m_q_inv_m,
    calc_vector_product_v1_v2_v1,
    calc_vv_as_v1_v2_v1,
)
from .symmetry_constraints import calc_sc_chi_full, calc_sc_ordered
from .symmetry_elements import (
    apply_symm_elems_to_index_xyz,
    calc_multiplicity_by_atom_symm_elems,
    calc_symm_flags,
)
from .unit_cell import (
    calc_eq_ccs_by_unit_cell_parameters,
    calc_m_m_by_unit_cell_parameters,
    calc_m_m_norm_by_unit_cell_parameters,
    calc_sthovl_by_unit_cell_parameters,
    calc_volume_uc_by_unit_cell_parameters,
)

na = numpy.newaxis


def calc_symm_elem_points_by_index_points(index_point, n_abc):
    common_denominator = numpy.lcm.reduce(n_abc)
    coeff = numpy.floor_divide(numpy.lcm.reduce(n_abc), n_abc)
    denom = common_denominator * numpy.ones_like(index_point[0])
    symm_elem_points = numpy.stack(
        [
            index_point[0] * coeff[0],
            index_point[1] * coeff[1],
            index_point[2] * coeff[2],
            denom,
        ],
        axis=0,
    )
    return symm_elem_points


def calc_mem_col(  # noqa: PLR0912, PLR0913
    index_hkl,
    unit_cell_parameters,
    eh_ccs,
    full_symm_elems,
    symm_elem_points,
    volume_unit_cell,
    number_unit_cell,
    full_symm_theta=None,
    point_multiplicity=None,
    dict_in_out: dict = None,
    flag_use_precalculated_data: bool = False,
):
    dict_in_out_keys = dict_in_out.keys()
    if ("index_hkl" in dict_in_out_keys) and flag_use_precalculated_data:
        if numpy.any(dict_in_out["index_hkl"] != index_hkl):
            flag_use_precalculated_data = False
            dict_in_out["index_hkl"] = index_hkl
    else:
        dict_in_out["index_hkl"] = index_hkl

    if ("eq_ccs" in dict_in_out_keys) and flag_use_precalculated_data:
        eq_ccs = dict_in_out["eq_ccs"]
    else:
        eq_ccs = calc_eq_ccs_by_unit_cell_parameters(
            index_hkl, unit_cell_parameters, flag_unit_cell_parameters=False
        )[0]
        dict_in_out["eq_ccs"] = eq_ccs

    if point_multiplicity is None:
        if (
            "point_multiplicity" in dict_in_out_keys
        ) and flag_use_precalculated_data:
            point_multiplicity = dict_in_out["point_multiplicity"]
        else:
            point_multiplicity = calc_multiplicity_by_atom_symm_elems(
                full_symm_elems, symm_elem_points
            )
            dict_in_out["point_multiplicity"] = point_multiplicity
    else:
        dict_in_out["point_multiplicity"] = point_multiplicity

    fract_points = symm_elem_points[:3] / numpy.expand_dims(
        symm_elem_points[3], axis=0
    )

    rr = calc_m_v(
        numpy.expand_dims(full_symm_elems[4:13], axis=1),
        numpy.expand_dims(fract_points, axis=2),
        flag_m=False,
        flag_v=False,
    )[0]

    fract_b = full_symm_elems[:3] / numpy.expand_dims(
        full_symm_elems[3], axis=0
    )
    hh = numpy.expand_dims(rr + numpy.expand_dims(fract_b, axis=1), axis=1)
    index_hkl_3d = numpy.expand_dims(
        numpy.expand_dims(index_hkl, axis=2), axis=3
    )
    # [hkl, points, symm]
    r_direct = full_symm_elems[4:]
    m_m = calc_m_m_by_unit_cell_parameters(
        unit_cell_parameters, flag_unit_cell_parameters=False
    )[0]
    r_ccs = calc_m1_m2_inv_m1(m_m, r_direct)[0]

    det_r = calc_det_m(r_ccs)[0]
    if full_symm_theta is None:
        coeff = 1.0
    else:
        theta_s = full_symm_theta
        coeff = numpy.expand_dims(det_r * theta_s, axis=(0, 1))

    # [hkl,points,symm]
    phase_3d = (
        numpy.exp(
            -2.0
            * numpy.pi
            * 1j
            * (
                hh[0] * index_hkl_3d[0]
                + hh[1] * index_hkl_3d[1]
                + hh[2] * index_hkl_3d[2]
            )
        )
        * coeff
    )

    if (
        full_symm_theta is None
    ):  # clasical two channel MEM, moment is along or opposite to field
        # [3, hkl, symm]
        # eh_ccs is (3,) or (3, hkl) for twin domains (a field per domain)
        eh_ccs_symm = numpy.expand_dims(eh_ccs.reshape(3, -1), axis=2)
    # two channel MEM where moment in one channel can along (M+) or opposite (M-) to the field in asymetric unit cell
    # when outside of a.u.c. it is reproduced by
    else:
        # [3, hkl, symm]
        eh_ccs_symm = calc_m_v(
            numpy.expand_dims(r_ccs, axis=1),
            numpy.expand_dims(eh_ccs.reshape(3, -1), axis=2),
            flag_m=False,
            flag_v=False,
        )[0]
    # [3, hkl, symm]
    eh_perp_ccs = calc_vector_product_v1_v2_v1(
        numpy.expand_dims(eq_ccs, axis=2),
        eh_ccs_symm,
        flag_v1=False,
        flag_v2=False,
    )[0]

    # [3, hkl, pointss]
    m_phase_2d = (
        numpy.expand_dims(phase_3d, axis=0)
        * numpy.expand_dims(eh_perp_ccs, axis=2)
    ).sum(axis=3)

    # [3, hkl, points]
    mem_col = (
        0.2695
        * (
            m_phase_2d
            * numpy.expand_dims(
                numpy.expand_dims(point_multiplicity, axis=0), axis=0
            )
        )
        / full_symm_elems.shape[1]
        * volume_unit_cell
        / number_unit_cell
    )
    return mem_col


def calc_mem_m(
    index_hkl,
    unit_cell_parameters,
    full_mag_symm_elems,
    symm_elem_points,
    point_moment,
    volume_unit_cell,
    number_unit_cell,
    point_multiplicity=None,
    dict_in_out: dict = None,
    flag_use_precalculated_data: bool = False,
):
    """
    Docstring for calc_mem_m

    :param index_hkl: Description
    :param unit_cell_parameters: Description
    :param eh_ccs: Description
    :param full_mag_symm_elems: Description
    :param symm_elem_points: Description
    :param point_moment: Given in XYZ coordinate system (not direct normalised unit cell)
    :param volume_unit_cell: Description
    :param number_unit_cell: Description
    :param point_multiplicity: Description
    :param dict_in_out: Description
    :type dict_in_out: dict
    :param flag_use_precalculated_data: Description
    :type flag_use_precalculated_data: bool
    """
    dict_in_out_keys = dict_in_out.keys()
    if ("index_hkl" in dict_in_out_keys) and flag_use_precalculated_data:
        if numpy.any(dict_in_out["index_hkl"] != index_hkl):
            flag_use_precalculated_data = False
            dict_in_out["index_hkl"] = index_hkl
    else:
        dict_in_out["index_hkl"] = index_hkl

    if ("eq_ccs" in dict_in_out_keys) and flag_use_precalculated_data:
        eq_ccs = dict_in_out["eq_ccs"]
    else:
        eq_ccs = calc_eq_ccs_by_unit_cell_parameters(
            index_hkl, unit_cell_parameters, flag_unit_cell_parameters=False
        )[0]
        dict_in_out["eq_ccs"] = eq_ccs

    full_symm_elems = full_mag_symm_elems[:13, :]
    if point_multiplicity is None:
        if (
            "point_multiplicity" in dict_in_out_keys
        ) and flag_use_precalculated_data:
            point_multiplicity = dict_in_out["point_multiplicity"]
        else:
            point_multiplicity = calc_multiplicity_by_atom_symm_elems(
                full_symm_elems, symm_elem_points
            )
            dict_in_out["point_multiplicity"] = point_multiplicity
    else:
        dict_in_out["point_multiplicity"] = point_multiplicity

    fract_points = symm_elem_points[:3] / numpy.expand_dims(
        symm_elem_points[3], axis=0
    )

    r_direct = full_symm_elems[4:13, :]
    rr = calc_m_v(
        numpy.expand_dims(r_direct, axis=1),
        numpy.expand_dims(fract_points, axis=2),
        flag_m=False,
        flag_v=False,
    )[0]

    fract_b = full_symm_elems[:3, :] / numpy.expand_dims(
        full_symm_elems[3, :], axis=0
    )
    # hh is [3,1,Npoints, Nsymm]
    hh = numpy.expand_dims(rr + numpy.expand_dims(fract_b, axis=1), axis=1)
    index_hkl_3d = numpy.expand_dims(index_hkl, axis=(2, 3))

    # [hkl, points, symm]
    phase_3d = numpy.exp(
        -2.0
        * numpy.pi
        * 1j
        * (
            hh[0] * index_hkl_3d[0]
            + hh[1] * index_hkl_3d[1]
            + hh[2] * index_hkl_3d[2]
        )
    )

    # [hkl, points, symm]
    m_m = calc_m_m_by_unit_cell_parameters(
        unit_cell_parameters, flag_unit_cell_parameters=False
    )[0]
    r_ccs = calc_m1_m2_inv_m1(m_m, r_direct)[0]

    # [N_symm, ]
    det_r = calc_det_m(r_ccs)[0]
    # [N_symm, ]
    theta_s = full_mag_symm_elems[13, :]
    # [1, 1, N_symm, ]
    coeff2 = numpy.expand_dims(det_r * theta_s, axis=(0, 1))

    # [3, points, Natom, symm]
    m_ccs_s = (
        coeff2
        * calc_m_v(
            numpy.expand_dims(r_ccs, axis=(1, 2)),
            numpy.expand_dims(point_moment, axis=3),
            flag_m=False,
            flag_v=False,
        )[0]
    )

    # sum over the symmetry elements before the projection e x m x e,
    # which is linear in m: the arrays [3, hkl, points, Natom, symm] took
    # several GB for large grids
    # [3, hkl, points, Natom]
    m_sum = numpy.einsum("hps,jpns->jhpn", phase_3d, m_ccs_s)
    # [3, 3, hkl]
    vv = calc_vv_as_v1_v2_v1(eq_ccs)[0]

    # [3, hkl, points, Natom]
    coeff = (
        0.2695
        * volume_unit_cell
        / (full_symm_elems.shape[1] * number_unit_cell)
    )
    mem_ani = (
        coeff
        * numpy.einsum("ijh,jhpn->ihpn", vv, m_sum)
        * numpy.expand_dims(point_multiplicity, axis=(0, 1, 3))
    )

    return mem_ani


def calc_mem_chi(  # noqa: PLR0913
    index_hkl,
    unit_cell_parameters,
    h_ccs,
    full_symm_elems,
    symm_elem_points,
    point_susceptibility,
    volume_unit_cell,
    number_unit_cell,
    point_multiplicity=None,
    dict_in_out: dict = None,
    flag_use_precalculated_data: bool = False,
):
    """
    Docstring for calc_mem_chi

    :param index_hkl: Description
    :param unit_cell_parameters: Description
    :param h_ccs: Description
    :param full_symm_elems: Description
    :param symm_elem_points: It is calculated by calc_symm_elem_points_by_index_points (position of points in asymmetric
    unit cell) [4, n_points_auc]
    :param point_susceptibility: given in XYZ coordinate system
    :param volume_unit_cell: Description
    :param number_unit_cell: Description
    :param point_multiplicity: Description
    :param dict_in_out: Description
    :type dict_in_out: dict
    :param flag_use_precalculated_data: Description
    :type flag_use_precalculated_data: bool
    """
    dict_in_out_keys = dict_in_out.keys()
    if ("index_hkl" in dict_in_out_keys) and flag_use_precalculated_data:
        if numpy.any(dict_in_out["index_hkl"] != index_hkl):
            flag_use_precalculated_data = False
            dict_in_out["index_hkl"] = index_hkl
    else:
        dict_in_out["index_hkl"] = index_hkl

    if ("eq_ccs" in dict_in_out_keys) and flag_use_precalculated_data:
        eq_ccs = dict_in_out["eq_ccs"]
    else:
        eq_ccs = calc_eq_ccs_by_unit_cell_parameters(
            index_hkl, unit_cell_parameters, flag_unit_cell_parameters=False
        )[0]
        dict_in_out["eq_ccs"] = eq_ccs

    if point_multiplicity is None:
        if (
            "point_multiplicity" in dict_in_out_keys
        ) and flag_use_precalculated_data:
            point_multiplicity = dict_in_out["point_multiplicity"]
        else:
            point_multiplicity = calc_multiplicity_by_atom_symm_elems(
                full_symm_elems, symm_elem_points
            )
            dict_in_out["point_multiplicity"] = point_multiplicity
    else:
        dict_in_out["point_multiplicity"] = point_multiplicity

    rs_xyz = calc_m_r_inv_m(
        unit_cell_parameters, full_symm_elems, flag_unit_cell_parameters=False
    )[0]
    # [9, points, Nmag, Nsymm]
    point_susceptibility_2d_ccs = calc_m1_m2_inv_m1(
        numpy.expand_dims(rs_xyz, axis=(1, 2)),
        numpy.expand_dims(point_susceptibility, axis=3),
        flag_m1=False,
        flag_m2=False,
    )[0]

    # [3, points, Nmag, symm]
    m_ccs = calc_m_v(
        point_susceptibility_2d_ccs,
        numpy.expand_dims(h_ccs, axis=(1, 2, 3)),
        flag_m=False,
        flag_v=False,
    )[0]

    # [symm]
    fract_points = symm_elem_points[:3] / numpy.expand_dims(
        symm_elem_points[3], axis=0
    )
    rr = calc_m_v(
        numpy.expand_dims(full_symm_elems[4:13], axis=1),
        numpy.expand_dims(fract_points, axis=2),
        flag_m=False,
        flag_v=False,
    )[0]

    fract_b = full_symm_elems[:3] / numpy.expand_dims(
        full_symm_elems[3], axis=0
    )
    # [3, points, symm]
    hh = rr + numpy.expand_dims(fract_b, axis=1)

    # sum over the symmetry elements one by one: the arrays
    # [3, hkl, points, Nmag, symm] took several GB for large grids
    # [3, hkl, points, Nmag]
    m_sum = numpy.zeros(
        (3, index_hkl.shape[1]) + m_ccs.shape[1:3], dtype=complex
    )
    for i_symm in range(hh.shape[2]):
        # [hkl, points]
        phase = numpy.exp(
            -2.0 * numpy.pi * 1j * numpy.tensordot(index_hkl, hh[:, :, i_symm], axes=(0, 0))
        )
        m_sum += numpy.expand_dims(phase, axis=(0, 3)) * numpy.expand_dims(
            m_ccs[:, :, :, i_symm], axis=1
        )
    # the projection normal to the scattering vector, e x m x e, is linear
    # in m: it is applied to the sum
    # [3, 3, hkl]
    vv = calc_vv_as_v1_v2_v1(eq_ccs)[0]

    # [3, hkl, points, Natom]
    coeff = (
        0.2695
        * volume_unit_cell
        / (full_symm_elems.shape[1] * number_unit_cell)
    )
    mem_ani = (
        coeff
        * numpy.einsum("ijh,jhpn->ihpn", vv, m_sum)
        * numpy.expand_dims(point_multiplicity, axis=(0, 1, 3))
    )
    return mem_ani


def calc_mem_nucl(
    index_hkl,
    unit_cell_parameters,
    full_symm_elems,
    symm_elem_points,
    volume_unit_cell,
    number_unit_cell,
    scattering_amplitude,
    point_multiplicity=None,
    dict_in_out: dict = None,
    flag_use_precalculated_data: bool = False,
):
    dict_in_out_keys = dict_in_out.keys()
    if ("index_hkl" in dict_in_out_keys) and flag_use_precalculated_data:
        if numpy.any(dict_in_out["index_hkl"] != index_hkl):
            flag_use_precalculated_data = False
            dict_in_out["index_hkl"] = index_hkl
    else:
        dict_in_out["index_hkl"] = index_hkl

    if ("eq_ccs" in dict_in_out_keys) and flag_use_precalculated_data:
        eq_ccs = dict_in_out["eq_ccs"]
    else:
        eq_ccs = calc_eq_ccs_by_unit_cell_parameters(
            index_hkl, unit_cell_parameters, flag_unit_cell_parameters=False
        )[0]
        dict_in_out["eq_ccs"] = eq_ccs

    if point_multiplicity is None:
        if (
            "point_multiplicity" in dict_in_out_keys
        ) and flag_use_precalculated_data:
            point_multiplicity = dict_in_out["point_multiplicity"]
        else:
            point_multiplicity = calc_multiplicity_by_atom_symm_elems(
                full_symm_elems, symm_elem_points
            )
            dict_in_out["point_multiplicity"] = point_multiplicity
    else:
        dict_in_out["point_multiplicity"] = point_multiplicity

    fract_points = symm_elem_points[:3] / numpy.expand_dims(
        symm_elem_points[3], axis=0
    )

    rr = calc_m_v(
        numpy.expand_dims(full_symm_elems[4:13], axis=1),
        numpy.expand_dims(fract_points, axis=2),
        flag_m=False,
        flag_v=False,
    )[0]

    fract_b = full_symm_elems[:3] / numpy.expand_dims(
        full_symm_elems[3], axis=0
    )
    hh = numpy.expand_dims(rr + numpy.expand_dims(fract_b, axis=1), axis=1)
    # [3, hkl, points, symm]
    index_hkl_3d = numpy.expand_dims(
        numpy.expand_dims(index_hkl, axis=2), axis=3
    )

    # [hkl,points,symm]
    phase_3d = numpy.exp(
        -2.0
        * numpy.pi
        * 1j
        * (
            hh[0] * index_hkl_3d[0]
            + hh[1] * index_hkl_3d[1]
            + hh[2] * index_hkl_3d[2]
        )
    )

    # [hkl, pointss]
    m_phase_2d = phase_3d.sum(axis=2)

    # [hkl, points, natoms]
    mem_nucl = (
        numpy.expand_dims(scattering_amplitude, axis=(0, 1))
        * numpy.expand_dims(
            (m_phase_2d * numpy.expand_dims(point_multiplicity, axis=0)),
            axis=2,
        )
        / full_symm_elems.shape[1]
        * volume_unit_cell
        / number_unit_cell
    )
    return mem_nucl


def renormailize_density_col(
    density_col, point_multiplicity, volume_unit_cell, points_unit_cell
):
    coeff = float(points_unit_cell) / volume_unit_cell
    prod_den_mult = density_col * point_multiplicity
    norm_density_col = (
        coeff
        * density_col
        / numpy.expand_dims(prod_den_mult.sum(axis=1), axis=1)
    )
    return norm_density_col


def get_uniform_density_col(
    point_multiplicity, volume_unit_cell, points_unit_cell
):
    density_col = numpy.ones((2,) + point_multiplicity.shape, dtype=float)
    norm_density_col = renormailize_density_col(
        density_col, point_multiplicity, volume_unit_cell, points_unit_cell
    )
    return norm_density_col


def get_uniform_density_ani_2(
    point_multiplicity, atom_multiplicity, volume_unit_cell, points_unit_cell
):
    # density_ani is [Npoint, Natom]
    density_ani = numpy.ones(
        point_multiplicity.shape + atom_multiplicity.shape, dtype=float
    )
    norm_density_ani = renormailize_density_ani_2(
        density_ani,
        point_multiplicity,
        atom_multiplicity,
        volume_unit_cell,
        points_unit_cell,
    )
    return norm_density_ani


# exp(300) = 2e130: larger factors of one step of MEM make the sum of the
# density overflow (inf, then NaN after the renormalization)
MAX_MEM_STEP_EXPONENT = 300.


def calc_mem_step_factor(exponent):
    """exp(exponent) of the multiplicative step of MEM, with the exponent
    limited to MAX_MEM_STEP_EXPONENT.

    The step is density * exp(-lambda dC/drho) (Sakata & Sato, Acta Cryst.
    A46, 263 (1990)); a strong gradient, e.g. intensities scaled by a strong
    absorption, may give exp(800) = inf. Factors below the limit are
    unchanged.
    """
    return numpy.exp(numpy.minimum(exponent, MAX_MEM_STEP_EXPONENT))


def renormailize_density_ani_2(
    point_density,
    point_multiplicity,
    atom_multiplicity,
    volume_unit_cell,
    points_unit_cell,
):
    coeff = float(points_unit_cell) / volume_unit_cell
    point_norm_density = numpy.copy(point_density)
    prod_den_mult = (
        point_density
        * numpy.expand_dims(point_multiplicity, axis=1)
        / numpy.expand_dims(atom_multiplicity, axis=0)
    )
    # m_at is [Natom]
    m_at = numpy.abs(
        prod_den_mult
    ).sum(
        axis=0
    # FIXME: it is done for multipolar model. In other cases density should be only positive and therefore the
    # expression is as before.
    )
    point_norm_density *= coeff / numpy.expand_dims(m_at, axis=0)
    return point_norm_density


def transform_to_spin_density_for_mcif(
    index_auc,
    multiplicity_auc,
    spin_density_auc,
    n_abc,
    full_mcif_elems,
    e_h_ccs,
):

    n_a, n_b, n_c = n_abc[0], n_abc[1], n_abc[2]

    point_index = numpy.stack(
        numpy.meshgrid(
            numpy.arange(n_a),
            numpy.arange(n_b),
            numpy.arange(n_c),
            indexing="ij",
        ),
        axis=0,
    )
    spin_density_3d = numpy.zeros(point_index.shape[1:], dtype=float)

    elem_r = full_mcif_elems[4:13]
    symm_elems = full_mcif_elems[:13]
    theta_s = full_mcif_elems[13]
    det_r = calc_det_m(elem_r)[0]
    sign_s = det_r * theta_s
    for index_xyz, _mult, den_plus_minus in zip(
        index_auc.transpose(), multiplicity_auc, spin_density_auc.transpose()
    ):
        projection_h_s = sign_s * (
            calc_m_v(elem_r, e_h_ccs)[0] * numpy.expand_dims(e_h_ccs, axis=1)
        ).sum(axis=0)
        index_xyz_s = apply_symm_elems_to_index_xyz(
            symm_elems, index_xyz, n_abc
        )
        for ind_xys, coeff in zip(index_xyz_s.transpose(), projection_h_s):
            spin_density_3d[ind_xys[0], ind_xys[1], ind_xys[2]] = coeff * (
                den_plus_minus[0] + den_plus_minus[1]
            )
    spin_density = spin_density_3d.reshape(numpy.prod(spin_density_3d.shape))
    spin_density_out = numpy.stack(
        [spin_density, numpy.zeros_like(spin_density)], axis=0
    )
    point_index = point_index.reshape(
        point_index.shape[0], numpy.prod(point_index.shape[1:])
    )
    return point_index, spin_density_out


def transform_to_density_auc_to_moments(
    index_auc,
    point_atom_symm_elems_auc,
    multiplicity_auc,
    density_auc,
    n_abc,
    full_mcif_elems,
    atom_moment,
    unit_cell_parameters,
):
    """
    density_auc: [Npoints_auc, NMagAtom]  electron density for each magnetic atom in asymmetric unit cell
    atom_moment: [3, NMagAtom]  magnetic moment direction for each magnetic atom
    index_auc: [3, Npoints_auc]  index of points in asymmetric unit cell
    multiplicity_auc: [Npoints_auc] multiplicity of points in asymmetric unit cell
    n_abc: [3] number of points along a,b,c in full unit cell
    full_mcif_elems: [14, Nsymm] symmetry elements for magnetic atoms
    0-3: translation part (b1,b2,b3,den)
    4-12: rotation part (r11,r21,r31,r12,r22,r32,r13,r23,r33)
    13: theta_s
    """
    atom_symm_elems_auc = numpy.swapaxes(point_atom_symm_elems_auc, 0, 1)
    n_a, n_b, n_c = n_abc[0], n_abc[1], n_abc[2]
    point_index = numpy.stack(
        numpy.meshgrid(
            numpy.arange(n_a),
            numpy.arange(n_b),
            numpy.arange(n_c),
            indexing="ij",
        ),
        axis=0,
    )
    # [3, n_a, n_b, n_c, NMagAtom]
    moment_3d = numpy.zeros(point_index.shape, dtype=float)
    elem_r = full_mcif_elems[4:13]
    symm_elems = full_mcif_elems[:13]
    theta_s = full_mcif_elems[13]
    m_m = calc_m_m_by_unit_cell_parameters(unit_cell_parameters)[0]
    r_xyz = calc_m1_m2_inv_m1(m_m, elem_r)[0]
    det_r = calc_det_m(r_xyz)[0]
    sign_s = det_r * theta_s

    for index_xyz, atom_symm_elems, _mult, den_auc in zip(
        index_auc.transpose(),
        atom_symm_elems_auc,
        multiplicity_auc,
        density_auc,
    ):
        # [3, Nsymm]
        index_xyz_s = apply_symm_elems_to_index_xyz(
            symm_elems, index_xyz, n_abc
        )
        r_at = atom_symm_elems[4:13]
        theta_s_at = atom_symm_elems[13]
        r_xyz_at = calc_m1_m2_inv_m1(m_m, r_at)[0]
        det_r_at = calc_det_m(r_xyz_at)[0]
        sign_s_at = det_r_at * theta_s_at
        atom_moment_in_auc = sign_s_at * calc_m_v(r_at, atom_moment)[0]
        moment_s = (
            numpy.expand_dims(sign_s, axis=(0, 2))
            * calc_m_v(
                numpy.expand_dims(elem_r, axis=2),
                numpy.expand_dims(atom_moment_in_auc, axis=1),
            )[0]
        )
        moment_s = moment_s.swapaxes(0, 1)
        for ind_xys, m_s in zip(index_xyz_s.transpose(), moment_s):
            moment_3d[:, ind_xys[0], ind_xys[1], ind_xys[2]] = (
                numpy.expand_dims(den_auc, axis=0) * m_s
            ).sum(axis=1)

    moment = moment_3d.reshape(
        moment_3d.shape[0], numpy.prod(moment_3d.shape[1:])
    )
    point_index = point_index.reshape(
        point_index.shape[0], numpy.prod(point_index.shape[1:])
    )
    return point_index, moment


def save_spin_density_into_file(
    f_name: str,
    index_auc,
    spin_density,
    n_abc,
    unit_cell_parameters,
    reduced_symm_elems,
    translation_elems,
    centrosymmetry: bool,
    centrosymmetry_position,
):
    """Save to file.
    if centrosymmetry is False then centrosymmetry_position can be None
    """
    ls_out = []
    ls_out.append("Collinear density (created by CrysPy)")
    ls_out.append(f"{index_auc.shape[1]:}")

    for ind_xyz, sd in zip(index_auc.transpose(), spin_density.transpose()):
        ls_out.append(
            f"{ind_xyz[0]:4} {ind_xyz[1]:4} {ind_xyz[2]:4} {sd[0]+sd[1]:15.7f} {sd[0]:15.7f} {sd[1]:15.7f}"
        )

    irad = 180.0 / numpy.pi
    a, b = unit_cell_parameters[0], unit_cell_parameters[1]
    c, al = unit_cell_parameters[2], unit_cell_parameters[3] * irad
    be, ga = unit_cell_parameters[4] * irad, unit_cell_parameters[5] * irad

    ls_out.append(f"{a:10.5f}{b:10.5f}{c:10.5f}{al:10.5f}{be:10.5f}{ga:10.5f}")

    n_rs = reduced_symm_elems.shape[1]
    n_transl = translation_elems.shape[1]
    centr = int(centrosymmetry)
    ls_out.append(
        f"{n_abc[0]:5}{n_abc[1]:5}{n_abc[2]:5}{n_rs:5}{centr:5}{n_transl:5}"
    )

    for s_e in reduced_symm_elems.transpose():
        r_11, r_12, r_13 = s_e[4], s_e[5], s_e[6]
        r_21, r_22, r_23 = s_e[7], s_e[8], s_e[9]
        r_31, r_32, r_33 = s_e[10], s_e[11], s_e[12]
        b_1, b_2, b_3 = s_e[0] / s_e[3], s_e[1] / s_e[3], s_e[2] / s_e[3]

        ls_out.append(f"{r_11:4}{r_21:4}{r_31:4}  {r_12:4}{r_22:4}{r_32:4}  \
{r_13:4}{r_23:4}{r_33:4}    {b_1:8.5f}{b_2:8.5f}{b_3:8.5f}")

    for orig in translation_elems.transpose():
        ls_out.append(
            f"{float(orig[0]/orig[3]):8.4f}{float(orig[1]/orig[3]):8.4f}\
{float(orig[2]/orig[3]):8.4f}"
        )

    with open(f_name, "w") as fid:
        fid.write("\n".join(ls_out))

    return


def calc_index_atom_symmetry_closest_to_fract_xyz(
    fract_xyz, fract_atom_xyz, full_symm_elems, unit_cell_parameters
):
    """
    Calculate index of atoms and applied symmetry to have closest atoms.

    Basins are defined as closest points to atom

    fract_xyz = [3, n_points]
    fract_atom_xyz = [3, n_atoms]

    Output:
        - n_atom_index = [n_points]: integers from 0 until n_atoms
        - n_symmetry = [n_points]: integers from 0 until n_symmetry
    """

    fract_xyz = numpy.mod(fract_xyz, 1.0)
    fract_atom_xyz = fract_atom_xyz

    elem_r = full_symm_elems[4:13]
    fract_b = full_symm_elems[:3] / numpy.expand_dims(
        full_symm_elems[3], axis=0
    )
    rr_atom = calc_m_v(
        numpy.expand_dims(elem_r, axis=1),
        numpy.expand_dims(fract_atom_xyz, axis=2),
        flag_m=False,
        flag_v=False,
    )[0]

    fract_atom_s = numpy.mod(rr_atom + numpy.expand_dims(fract_b, axis=1), 1.0)

    diff_fract = numpy.expand_dims(
        numpy.expand_dims(fract_xyz, axis=2), axis=3
    ) - numpy.expand_dims(fract_atom_s, axis=1)

    flag_g_half = numpy.abs(diff_fract) > 0.5
    flag_sign = numpy.where(diff_fract >= 0.0, -1.0, 1.0)
    diff_fract_1 = numpy.where(flag_g_half, diff_fract + flag_sign, diff_fract)

    m_m = calc_m_m_by_unit_cell_parameters(
        unit_cell_parameters, flag_unit_cell_parameters=False
    )[0]
    diff_position_1 = calc_m_v(m_m, diff_fract_1, flag_m=False, flag_v=False)[
        0
    ]

    dist_sq_3d = numpy.square(diff_position_1).sum(axis=0)
    dist_sq_2d_over_sym = numpy.min(dist_sq_3d, axis=2)
    dist_sq_2d_over_at = numpy.min(dist_sq_3d, axis=1)

    ind_at = numpy.argmin(dist_sq_2d_over_sym, axis=1)
    ind_sym = numpy.argmin(dist_sq_2d_over_at, axis=1)
    dist_sq = numpy.min(dist_sq_2d_over_sym, axis=1)
    distance = numpy.sqrt(dist_sq)

    return ind_at, ind_sym, distance


def calc_index_atom_symmetry_closest_to_fract_xyz_2(
    fract_xyz, fract_atom_xyz, full_symm_elems, unit_cell_parameters
):
    """
    Calculate index of atoms and applied symmetry to have closest atoms.

    Basins are defined as closest points to atom

    fract_xyz = [3, n_points]
    fract_atom_xyz = [3, n_atoms]

    Output:
        - n_atom_index = [n_points]: integers from 0 until n_atoms
        - n_symmetry = [n_points]: integers from 0 until n_symmetry
    """

    fract_xyz = numpy.mod(fract_xyz, 1.0)
    fract_atom_xyz = fract_atom_xyz

    elem_r = full_symm_elems[4:13]
    fract_b = full_symm_elems[:3] / numpy.expand_dims(
        full_symm_elems[3], axis=0
    )
    rr_atom = calc_m_v(
        numpy.expand_dims(elem_r, axis=1),
        numpy.expand_dims(fract_atom_xyz, axis=2),
        flag_m=False,
        flag_v=False,
    )[0]

    fract_atom_s = numpy.mod(rr_atom + numpy.expand_dims(fract_b, axis=1), 1.0)

    diff_fract = numpy.expand_dims(
        numpy.expand_dims(fract_xyz, axis=2), axis=3
    ) - numpy.expand_dims(fract_atom_s, axis=1)

    flag_g_half = numpy.abs(diff_fract) > 0.5
    flag_sign = numpy.where(diff_fract >= 0.0, -1.0, 1.0)
    diff_fract_1 = numpy.where(flag_g_half, diff_fract + flag_sign, diff_fract)

    m_m = calc_m_m_by_unit_cell_parameters(
        unit_cell_parameters, flag_unit_cell_parameters=False
    )[0]
    diff_position_1 = calc_m_v(m_m, diff_fract_1, flag_m=False, flag_v=False)[
        0
    ]
    # [Npoints, Natom, Nsym]
    dist_sq_3d = numpy.square(diff_position_1).sum(axis=0)
    # [Npoints, Natom] index of symetry giving a minimal distance
    ind_sym = numpy.argmin(dist_sq_3d, axis=2)
    # [Npoints, Natom] distance squared
    dist_sq_2d = numpy.take_along_axis(
        dist_sq_3d, numpy.expand_dims(ind_sym, axis=2), axis=2
    ).squeeze(axis=2)
    distance = numpy.sqrt(dist_sq_2d)

    return ind_sym, distance


def form_basins_2(
    symm_elem_auc, full_symm_elems, unit_cell_parameters, mag_atom_fract_xyz
):
    """ "
    Output:
    atom_multiplicity_auc_ani is [Npoint, ]
    atom_distance_auc_ani is [Nmag_atom, Npoint, ]
    atom_symm_elems_auc_m is [14, Nmag_atom, Npoint,]
    fractions in asymmetric unit cell
    """

    point_fract_xyz_auc = symm_elem_auc[:3, :] / numpy.expand_dims(
        symm_elem_auc[3, :], axis=0
    )

    # separate on basins
    # ind_sym is [Npoint, Natom]
    # point_atom_distance is [Npoint, Natom]
    ind_sym, point_atom_distance = (
        calc_index_atom_symmetry_closest_to_fract_xyz_2(
            point_fract_xyz_auc,
            mag_atom_fract_xyz,
            full_symm_elems,
            unit_cell_parameters,
        )
    )

    point_atom_symm_elems = full_symm_elems[:, ind_sym]

    return point_atom_distance, point_atom_symm_elems


def calc_point_ordered(
    unit_cell_parameters,
    atom_symm_elems_m,
    atom_ordered_m,
    atom_ordered_sc_m,
    full_mag_symm_elems,
    point_symm_elem,
):
    """
    atom_symm_elems_auc_m is given for all magnetic atoms [14, Npoint, Nmag_atom]
    atom_label_auc_ani is not needed
    atom_ordered_label is [Natom,]
    atom_ordered_m is [3, Nmag_atom]
    atom_ordered_sc_m is [9, Nmag_atom]
    symm_elem_auc_ani is common for all magnetic atoms as it just position
    point_ordered is [3, Npoint, Nmag_atom]
    """
    full_symm_elems = full_mag_symm_elems[:13, :]
    # in dn
    atom_ordered_m_averaged = calc_m_v(
        atom_ordered_sc_m, atom_ordered_m, flag_m=False, flag_v=False
    )[
        0
    ]  # SC_a * m_a

    r_xyz = calc_m_r_inv_m(
        unit_cell_parameters,
        atom_symm_elems_m,
        flag_unit_cell_parameters=False,
    )[0]
    m_m_norm = calc_m_m_norm_by_unit_cell_parameters(
        unit_cell_parameters, flag_unit_cell_parameters=False
    )[0]

    point_ordered_m_a = atom_ordered_m_averaged
    point_ordered_m_xyz = calc_m_v(m_m_norm, point_ordered_m_a)[0]
    det_r_s = calc_det_m(r_xyz)[0]
    rm_xyz = calc_m_v(r_xyz, point_ordered_m_xyz)[0]
    atom_theta_s = atom_symm_elems_m[13, :]
    point_ordered_m_s = (
        numpy.expand_dims(atom_theta_s * det_r_s, axis=0) * rm_xyz
    )
    # flag_2d is [Nsymm, Npoint] it is bool matrix that for every point shows which symm elemets should be applied to
    # transorm point to point
    flag_2d = calc_symm_flags(
        numpy.expand_dims(full_symm_elems, axis=2),
        numpy.expand_dims(point_symm_elem, axis=1),
    )

    l_scv_m = []
    for ind in range(flag_2d.shape[1]):
        mag_symm_elem_direct = full_mag_symm_elems[:, flag_2d[:, ind]]
        # [9,]
        scv_m = calc_sc_ordered(
            mag_symm_elem_direct,
            unit_cell_parameters,
            flag_unit_cell_parameters=False,
        )[0]
        l_scv_m.append(scv_m)
    # point scv_m is [9, Natom] symmetry constraint for every point it is not dependent on atom
    point_scv_m = numpy.stack(l_scv_m, axis=-1)
    # in dn
    point_m_aver = calc_m_v(
        numpy.expand_dims(point_scv_m, axis=2), point_ordered_m_s
    )[0]
    return point_m_aver


def calc_point_susceptibility(
    unit_cell_parameters,
    atom_symm_elems_chi,
    atom_para_susceptibility,
    atom_para_sc_chi,
    full_symm_elems,
    point_symm_elem,
):
    atom_para_susceptibility_averaged = (
        atom_para_sc_chi * numpy.expand_dims(atom_para_susceptibility, axis=0)
    ).sum(
        axis=1
    )  # SC_a * chi_a
    m_r_inv_m = calc_m_r_inv_m(
        unit_cell_parameters,
        atom_symm_elems_chi,
        flag_unit_cell_parameters=False,
    )[
        0
    ]  # R_(a,s, XYZ) = M R_(a,s) M^-1
    point_susceptibility_a = atom_para_susceptibility_averaged
    point_susceptibility = calc_m_q_inv_m(
        m_r_inv_m, point_susceptibility_a, flag_m=False, flag_q=False
    )[
        0
    ]  # chi_i

    flag_2d = calc_symm_flags(
        numpy.expand_dims(full_symm_elems, axis=2),
        numpy.expand_dims(point_symm_elem, axis=1),
    )

    l_scm_chi = []
    for ind in range(flag_2d.shape[1]):
        symm_elem_direct = full_symm_elems[:, flag_2d[:, ind]]
        # [9, 9]
        scm_chi = calc_sc_chi_full(
            symm_elem_direct,
            unit_cell_parameters,
            flag_unit_cell_parameters=False,
        )[
            0
        ]  # SC_i
        l_scm_chi.append(scm_chi)
    # [9, 9, Natom]
    point_scm_chi = numpy.stack(l_scm_chi, axis=-1)

    point_susceptibility_aver = (
        numpy.expand_dims(point_scm_chi, axis=3)
        * numpy.expand_dims(point_susceptibility, axis=0)
    ).sum(
        axis=1
    )  # SC_i * chi_(i,s)
    return point_susceptibility_aver


def calc_chi_atoms(
    unit_cell_parameters,
    number_points,
    full_symm_elems,
    index_hkl,
    atom_para_fract_xyz,
    atom_para_sc_chi,
    symm_elem_channel_ani,
    point_multiplicity_channel_ani,
    density_channel_ani,
):

    m_r_inv_m, dder = calc_m_r_inv_m(unit_cell_parameters, full_symm_elems)
    mim_1, dder = calc_mm_as_m1_m2_inv_m1(m_r_inv_m)
    m_m, dder = calc_m_m_by_unit_cell_parameters(unit_cell_parameters)

    # for SCM
    flag_2d = calc_symm_flags(
        numpy.expand_dims(full_symm_elems, axis=2),
        numpy.expand_dims(symm_elem_channel_ani, axis=1),
    )

    l_scm_chi = []
    for ind in range(flag_2d.shape[1]):
        symm_elem_direct = full_symm_elems[:, flag_2d[:, ind]]
        scm_chi = calc_sc_chi_full(
            symm_elem_direct,
            unit_cell_parameters,
            flag_unit_cell_parameters=False,
        )[0]
        l_scm_chi.append(scm_chi)
    point_scm_chi = numpy.stack(l_scm_chi, axis=-1)

    point_fract_xyz_auc = symm_elem_channel_ani[:3, :] / numpy.expand_dims(
        symm_elem_channel_ani[3, :], axis=0
    )
    ind_at, ind_sym, point_atom_distance = (
        calc_index_atom_symmetry_closest_to_fract_xyz(
            point_fract_xyz_auc,
            atom_para_fract_xyz,
            full_symm_elems,
            unit_cell_parameters,
        )
    )

    symm_elems_ai = full_symm_elems[:, ind_sym]

    m_r_ai_inv_m, dder = calc_m_r_inv_m(unit_cell_parameters, symm_elems_ai)
    mim_2, dder = calc_mm_as_m_q_inv_m(m_r_ai_inv_m)

    rr = calc_m_v(
        numpy.expand_dims(full_symm_elems[4:13], axis=1),
        numpy.expand_dims(point_fract_xyz_auc, axis=2),
        flag_m=False,
        flag_v=False,
    )[0]

    fract_b = full_symm_elems[:3] / numpy.expand_dims(
        full_symm_elems[3], axis=0
    )
    hh = numpy.expand_dims(rr + numpy.expand_dims(fract_b, axis=1), axis=1)
    index_hkl_3d = numpy.expand_dims(
        numpy.expand_dims(index_hkl, axis=2), axis=3
    )
    # [hkl, points, symm]
    phase_3d = numpy.exp(
        -2.0
        * numpy.pi
        * 1j
        * (
            hh[0] * index_hkl_3d[0]
            + hh[1] * index_hkl_3d[1]
            + hh[2] * index_hkl_3d[2]
        )
    )

    # sum over symmetry
    l_hhh = [
        (
            numpy.expand_dims(phase_3d[ind : (ind + 1), :, :], axis=(0, 1))
            * numpy.expand_dims(mim_1, axis=(2, 3))
        ).sum(axis=4)
        for ind in range(phase_3d.shape[0])
    ]

    hhh = numpy.concatenate(l_hhh, axis=2)

    hhh2 = (
        numpy.expand_dims(
            point_multiplicity_channel_ani * density_channel_ani,
            axis=(0, 1, 2),
        )
        * hhh
    )

    hh1 = (
        numpy.expand_dims(mim_2, axis=(2, 3))
        * numpy.expand_dims(atom_para_sc_chi, axis=(0, 4))
    ).sum(axis=1)
    hh2 = (
        numpy.expand_dims(point_scm_chi, axis=(2, 3))
        * numpy.expand_dims(hh1, axis=0)
    ).sum(axis=1)

    # sum over nu
    l_flag_at = [ind_at == i_at for i_at in range(ind_at.max() + 1)]
    l_hhh3 = []
    for ind in range(hhh2.shape[2]):
        hhhh3 = (

                numpy.expand_dims(hhh2[:, :, ind : (ind + 1), :], axis=(3, 4))
                * numpy.expand_dims(hh2, axis=(0, 2))

        ).sum(axis=1)
        l_hhh4 = [
            (
                hhhh3[:, :, :, ind_at, :]
                * numpy.expand_dims(flag_at, axis=(0, 1, 2))
            ).sum(axis=3)
            for ind_at, flag_at in enumerate(l_flag_at)
        ]
        hhh3 = numpy.stack(l_hhh4, axis=3)
        l_hhh3.append(hhh3)
    hhh3 = numpy.concatenate(l_hhh3, axis=1)

    volume_uc, dder = calc_volume_uc_by_unit_cell_parameters(
        unit_cell_parameters
    )
    coeff = 0.2695 * volume_uc / (full_symm_elems.shape[1] * number_points)
    chi_atoms = coeff * hhh3
    return chi_atoms


def calc_f_m_perp_ccs_by_chi_atoms(
    chi_atoms, magnetic_field, vp, atom_para_susceptibility
):
    m_chi = (
        chi_atoms * numpy.expand_dims(atom_para_susceptibility, axis=(0, 1))
    ).sum(axis=(2, 3))
    mv, dder = calc_m_v(m_chi, magnetic_field)
    f_m_perp_chi = (vp * numpy.expand_dims(mv, axis=0)).sum(axis=1)
    return f_m_perp_chi


def calc_model_value_by_precalculated_data(
    atom_para_susceptibility,
    unit_cell_parameters,
    flag_asymmetry,
    dict_in_out,
    l_dict_diffrn,
):
    flag_use_precalculated_data = False
    volume_unit_cell, dder = calc_volume_uc_by_unit_cell_parameters(
        unit_cell_parameters
    )
    l_model_value = []
    for dict_diffrn in l_dict_diffrn:
        diffrn_dict_in_out = dict_in_out[
            "dict_in_out_" + dict_diffrn["type_name"]
        ]
        vp = diffrn_dict_in_out["vp"]
        chi_atoms = diffrn_dict_in_out["chi_atoms"]

        f_nucl = diffrn_dict_in_out["f_nucl"]

        index_hkl = dict_diffrn["index_hkl"]
        magnetic_field = dict_diffrn["magnetic_field"]

        beam_polarization = dict_diffrn["beam_polarization"]
        flipper_efficiency = dict_diffrn["flipper_efficiency"]
        matrix_u = dict_diffrn["matrix_u"]

        f_m_perp_plus_minus = numpy.zeros(index_hkl.shape, dtype=complex)

        f_m_perp_chi = calc_f_m_perp_ccs_by_chi_atoms(
            chi_atoms, magnetic_field, vp, atom_para_susceptibility
        )

        f_m_perp = f_m_perp_chi + f_m_perp_plus_minus

        wavelength = dict_diffrn["wavelength"]
        sthovl = calc_sthovl_by_unit_cell_parameters(
            index_hkl, unit_cell_parameters, flag_unit_cell_parameters=False
        )[0]
        cos_2theta = numpy.cos(2 * numpy.arcsin(sthovl * wavelength))

        extinction_model = dict_diffrn["extinction_model"]
        extinction_radius = dict_diffrn["extinction_radius"]
        extinction_mosaicity = dict_diffrn["extinction_mosaicity"]

        def func_extinction(f_sq, flag_f_sq):
            return calc_extinction_sphere(
                f_sq,
                extinction_radius,
                extinction_mosaicity,
                volume_unit_cell,
                cos_2theta,
                wavelength,
                extinction_model,
                flag_f_sq=False,
                flag_radius=False,
                flag_mosaicity=False,
                flag_volume_unit_cell=False,
                flag_cos_2theta=False,
                flag_wavelength=False,
            )

        axis_z = matrix_u[6:9]
        iint_plus, iint_minus, dder_plus, dder_minus = calc_iint(
            beam_polarization,
            flipper_efficiency,
            f_nucl,
            f_m_perp,
            axis_z,
            func_extinction=func_extinction,
            flag_beam_polarization=False,
            flag_flipper_efficiency=False,
            flag_f_nucl=False,
            flag_f_m_perp=True,
            dict_in_out=dict_in_out,
            flag_use_precalculated_data=flag_use_precalculated_data,
        )

        if flag_asymmetry:
            model_exp, dder_model_exp = calc_asymmetry_by_iint(
                iint_plus,
                iint_minus,
                c_lambda2=None,
                iint_2hkl=None,
                flag_iint_plus=True,
                flag_iint_minus=True,
                flag_c_lambda2=False,
                flag_iint_2hkl=False,
            )
        else:
            model_exp, dder_model_exp = calc_flip_ratio_by_iint(
                iint_plus,
                iint_minus,
                c_lambda2=None,
                iint_2hkl=None,
                flag_iint_plus=True,
                flag_iint_minus=True,
                flag_c_lambda2=False,
                flag_iint_2hkl=False,
            )
        l_model_value.append(model_exp)
    model_value = numpy.concatenate(l_model_value, axis=0)
    return model_value


def calc_full_grid_auc_index(index_auc, n_abc, full_symm_elems):
    """Index of the point of the asymmetric unit for every point of the grid.

    Parameters
    ----------
    index_auc : numpy.ndarray
        (3, n_auc) integer grid indices of the asymmetric unit.
    n_abc : numpy.ndarray
        (3,) number of points along a, b, c.
    full_symm_elems : numpy.ndarray
        (13, n_s) integer symmetry elements (translation numerators,
        denominator, rotation).

    Returns
    -------
    numpy.ndarray
        (n_a n_b n_c,) int; the grid point (i, j, k) has the flat index
        (i n_b + j) n_c + k.
    """
    n_abc = numpy.asarray(n_abc, dtype=int)
    elem_r = full_symm_elems[4:13].reshape(3, 3, -1)
    elem_b = full_symm_elems[:4]
    shift = (n_abc[:, na] // elem_b[3][na, :]) * elem_b[:3]
    index_s = numpy.mod(
        (elem_r[:, :, na, :] * index_auc[na, :, :, na]).sum(axis=1) + shift[:, na, :],
        n_abc[:, na, na])
    flat = (index_s[0] * n_abc[1] + index_s[1]) * n_abc[2] + index_s[2]
    auc_index = numpy.full(int(numpy.prod(n_abc)), -1, dtype=int)
    auc_index[flat] = numpy.repeat(numpy.arange(index_auc.shape[1])[:, na], flat.shape[1], axis=1)
    if numpy.any(auc_index < 0):
        raise ValueError("The symmetry images of the asymmetric unit do not cover the grid.")
    return auc_index


def calc_point_amplitude_k(fract_xyz, unit_cell_parameters, copy_fract_xyz, copy_amplitude,
                           k_vector):
    """Complex amplitude of the moment of the nearest atom for every point.

    The magnetic atoms (copies of one atom of atom_site_moment_Fourier in
    the cell [0, 1), with amplitudes A: moment ``Re(A exp(-2 pi i k.L))``
    in the cell L) are searched in the cell and its neighbours; a point
    near the copy ``p + L0`` gets ``A exp(-2 pi i k.L0)`` (its moment
    in the cell L is then ``Re(A_point exp(-2 pi i k.L))``).

    Parameters
    ----------
    fract_xyz : numpy.ndarray
        (3, n_point) fractional coordinates of the points in [0, 1).
    unit_cell_parameters : numpy.ndarray
        (6,) a, b, c (Å), alpha, beta, gamma (radians).
    copy_fract_xyz : numpy.ndarray
        (3, n_copy) positions of the copies in [0, 1).
    copy_amplitude : numpy.ndarray
        (3, n_copy) complex amplitudes along a/|a|, b/|b|, c/|c| (μB).
    k_vector : numpy.ndarray
        (3,) propagation vector (reciprocal lattice units).

    Returns
    -------
    numpy.ndarray
        (3, n_point) complex.
    """
    m_m = calc_m_m_by_unit_cell_parameters(unit_cell_parameters, flag_unit_cell_parameters=False)[0]
    m_m = m_m.reshape(3, 3)
    shifts = numpy.stack(numpy.meshgrid(*[numpy.arange(-1, 2)] * 3, indexing="ij"),
                         axis=0).reshape(3, -1)
    # (3, n_copy, n_shift) positions of the copies around the cell
    position = copy_fract_xyz[:, :, na] + shifts[:, na, :]
    best_distance = numpy.full(fract_xyz.shape[1], numpy.inf)
    best_copy = numpy.zeros(fract_xyz.shape[1], dtype=int)
    best_shift = numpy.zeros(fract_xyz.shape[1], dtype=int)
    for i_copy in range(position.shape[1]):
        for i_shift in range(position.shape[2]):
            difference = m_m @ (fract_xyz - position[:, i_copy, i_shift][:, na])
            distance = (difference ** 2).sum(axis=0)
            flag = distance < best_distance - 1e-12
            best_distance[flag] = distance[flag]
            best_copy[flag] = i_copy
            best_shift[flag] = i_shift
    shift = shifts[:, best_shift]
    return copy_amplitude[:, best_copy] * numpy.exp(
        -2j * numpy.pi * (numpy.asarray(k_vector, dtype=float) @ shift))[na, :]


def calc_mem_m_k(
        index_hkl, unit_cell_parameters, n_abc, auc_index, l_atom_amplitude,
        volume_unit_cell, n_auc, hkl_chunk: int = 16):
    """Linear map from the MEM densities to F_M_perp of a structure with k.

    Every magnetic atom j has a scalar density rho_j on the grid of the
    cell, the same in every cell (it is the shape of the moment); the
    moment density in the cell L is ``rho_j(r) Re(A_j(r) exp(-2 pi i
    k.L))`` with the amplitude A_j(r) of the nearest copy of the atom
    (``calc_point_amplitude_k``). With the MEM convention ``F(H) = sum_r
    m(r) exp(-2 pi i H.r)`` per cell, the satellites are
    ``F(H) = sum_r rho(r) exp(-2 pi i H.r) (A(r) d(H + k) + A*(r) d(H - k)) / 2``,
    d(Q) = 1 when Q is a reciprocal lattice vector; integer H (no k)
    get no magnetic part. For k = 1/2 both terms add up. The density is
    symmetric under the operations of the group (the moments are given
    by the amplitudes), so the points of the grid are summed into the
    points of the asymmetric unit.

    Parameters
    ----------
    index_hkl : numpy.ndarray
        (3, n_hkl) Miller indices (fractional for satellites).
    unit_cell_parameters : numpy.ndarray
        (6,) a, b, c (Å), angles (radians).
    n_abc : numpy.ndarray
        (3,) points along a, b, c.
    auc_index : numpy.ndarray
        (n_grid,) index of the asymmetric-unit point of every grid point
        (``calc_full_grid_auc_index``).
    l_atom_amplitude : list
        For every magnetic atom a list of ``(k_vector (3,), amplitude (3,
        n_grid) complex)``, amplitudes along a/|a|, b/|b|, c/|c| (μB).
    volume_unit_cell : float
        Å³.
    n_auc : int
        Number of points of the asymmetric unit.
    hkl_chunk : int
        Reflections calculated at once (memory).

    Returns
    -------
    numpy.ndarray
        (3, n_hkl, n_auc, n_atom) complex, Cartesian (x || a*, z || c),
        in units of 10^-12 cm (0.2695 per μB) as ``calc_mem_m``.
    """
    n_abc = numpy.asarray(n_abc, dtype=int)
    index_grid = numpy.stack(numpy.meshgrid(
        *[numpy.arange(n) for n in n_abc], indexing="ij"), axis=0).reshape(3, -1)
    fract_grid = index_grid / n_abc[:, na]
    eq_ccs = calc_eq_ccs_by_unit_cell_parameters(
        index_hkl, unit_cell_parameters, flag_unit_cell_parameters=False)[0]
    m_m_norm = calc_m_m_norm_by_unit_cell_parameters(
        unit_cell_parameters, flag_unit_cell_parameters=False)[0].reshape(3, 3)
    order = numpy.argsort(auc_index, kind="stable")
    auc_sorted = auc_index[order]
    starts = numpy.flatnonzero(numpy.r_[True, auc_sorted[1:] != auc_sorted[:-1]])
    if starts.size != n_auc:
        raise ValueError("Not every point of the asymmetric unit is on the grid.")
    coeff = 0.2695 * volume_unit_cell / fract_grid.shape[1]
    n_hkl = index_hkl.shape[1]
    mem = numpy.zeros((3, n_hkl, n_auc, len(l_atom_amplitude)), dtype=complex)
    for i_atom, l_k_amplitude in enumerate(l_atom_amplitude):
        for k_vector, amplitude in l_k_amplitude:
            k_vector = numpy.asarray(k_vector, dtype=float)
            amplitude_xyz = (m_m_norm @ amplitude)[:, order]
            index_plus = index_hkl + k_vector[:, na]
            index_minus = index_hkl - k_vector[:, na]
            flag_plus = numpy.all(numpy.abs(index_plus - numpy.round(index_plus)) < 1e-4, axis=0)
            flag_minus = numpy.all(numpy.abs(index_minus - numpy.round(index_minus)) < 1e-4, axis=0)
            for i_start in range(0, n_hkl, hkl_chunk):
                sl = slice(i_start, min(i_start + hkl_chunk, n_hkl))
                if not numpy.any(flag_plus[sl] | flag_minus[sl]):
                    continue
                phase = numpy.exp(-2j * numpy.pi * (index_hkl[:, sl].transpose() @ fract_grid[:, order]))
                # (3, h, point)
                vector = 0.5 * (
                    flag_plus[sl][na, :, na] * amplitude_xyz[:, na, :]
                    + flag_minus[sl][na, :, na] * numpy.conjugate(amplitude_xyz)[:, na, :])
                eq = eq_ccs[:, sl][:, :, na]
                vector_perp = vector - eq * (eq * vector).sum(axis=0)[na, :, :]
                mem[:, sl, :, i_atom] = coeff * numpy.add.reduceat(
                    vector_perp * phase[na, :, :], starts, axis=2)
    return mem
