import numpy

import cryspy
from cryspy.numerics.scattering.structure_factor import (
    calc_index_hkl_multiplicity_in_range,
)


def test_calc_index_hkl_multiplicity_in_range():
    sthovl_min = 0.001
    sthovl_max = 0.5
    unit_cell_parameters = numpy.array(
        [5.0, 5.0, 5.0, numpy.pi / 2, numpy.pi / 2, numpy.pi / 2], dtype=float
    )
    flag_only_nuclear = False
    spgr = cryspy.SpaceGroup(name_hm_alt="F d -3 m")
    rsgs = spgr.reduced_space_group_symop
    np_rsgs = rsgs.get_symm_elems()
    shift = spgr.shift

    l_vals = []
    for ind in range(len(shift)):
        lcm = numpy.lcm.reduce([fr.denominator for fr in shift[ind]])
        vals = [int(fr.numerator * lcm / fr.denominator) for fr in shift[ind]]
        vals.append(lcm)
        l_vals.append(vals)
    translation_elems = numpy.array(l_vals, dtype=int).transpose()  # (4, n_centring)
    centrosymmetry = spgr.centrosymmetry
    hkl_1, _ = calc_index_hkl_multiplicity_in_range(
        sthovl_min,
        sthovl_max,
        unit_cell_parameters,
        np_rsgs,
        translation_elems,
        centrosymmetry,
        flag_only_nuclear=flag_only_nuclear,
    )
    flag_only_nuclear = True
    hkl_2, _ = calc_index_hkl_multiplicity_in_range(
        sthovl_min,
        sthovl_max,
        unit_cell_parameters,
        np_rsgs,
        translation_elems,
        centrosymmetry,
        flag_only_nuclear=flag_only_nuclear,
    )

    assert hkl_1.shape[1] != hkl_2.shape[1]


def test_hkl_range_for_p21():

    sthovl_min = 0.0001
    sthovl_max = 0.1
    unit_cell_parameters = numpy.array(
        [10.26861, 10.26861, 10.26861, 1.57079633, 1.57079633, 1.57079633],
        dtype=float,
    )
    reduced_symm_elems = numpy.array(
        [
            [0, 0],
            [0, 1],
            [0, 0],
            [1, 2],
            [1, -1],
            [0, 0],
            [0, 0],
            [0, 0],
            [1, 1],
            [0, 0],
            [0, 0],
            [0, 0],
            [1, -1],
        ],
        dtype=int,
    )
    translation_elems = numpy.array([[0], [0], [0], [1]], dtype=int)
    centrosymmetry = False

    flag_only_nuclear = True

    res = calc_index_hkl_multiplicity_in_range(
        sthovl_min,
        sthovl_max,
        unit_cell_parameters,
        reduced_symm_elems,
        translation_elems,
        centrosymmetry,
        flag_only_nuclear,
    )

    assert numpy.all(
        numpy.array(((1,), (1,), (0,)), dtype=int) == res[0], axis=0
    ).any()

    assert not numpy.all(
        numpy.array(((0,), (1,), (0,)), dtype=int) == res[0], axis=0
    ).any()
