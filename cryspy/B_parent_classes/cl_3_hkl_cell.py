# calculate d, sthovl based on hkl and cell for objects that supprot it

import numpy

from cryspy.A_functions_base.unit_cell import (
    calc_inv_d_by_unit_cell_parameters,
    calc_sthovl_by_unit_cell_parameters,
)
from cryspy.B_parent_classes.cl_1_item import ItemN
from cryspy.B_parent_classes.cl_2_loop import LoopN


def calc_d_sthovl_for_hkl(cell:ItemN, obj_hkl:LoopN | ItemN):
    """Write d and sin(theta)/lambda of reflections into their item or loop.

    The attributes d_spacing (Å) and sintlambda (Å^-1) are set from the
    Miller indices index_h, index_k, index_l and the unit cell; nothing is
    done for objects without them.

    Parameters
    ----------
    cell : ItemN
        The unit cell, with the method get_unit_cell_parameters (Cell).
    obj_hkl : LoopN or ItemN
        Reflections with the attributes index_h, index_k, index_l, changed in
        place.

    Returns
    -------
    None
    """
    try:
        index_hkl = numpy.array([obj_hkl.index_h,obj_hkl.index_k,obj_hkl.index_l], dtype=float)
    except AttributeError:
        # Handle the case where the object doesn't have these attributes
        return
    try:
        unit_cell_parameters=cell.get_unit_cell_parameters()
    except AttributeError:
        # Handle the case where the object doesn't have the required method
        return
    inv_d = calc_inv_d_by_unit_cell_parameters(index_hkl=index_hkl, unit_cell_parameters=unit_cell_parameters)[0]
    sthovl = calc_sthovl_by_unit_cell_parameters(index_hkl=index_hkl, unit_cell_parameters=unit_cell_parameters)[0]
    d =1 / inv_d
    flag_loop = isinstance(obj_hkl, LoopN)
    try:
        if flag_loop:
            obj_hkl.numpy_d_spacing = d
        else:
            obj_hkl.d_spacing = d
    except AttributeError:
        # Handle the case where the object doesn't have these attributes
        pass
    try:
        if flag_loop:
            obj_hkl.numpy_sintlambda = sthovl
        else:
            obj_hkl.sintlambda = sthovl
    except AttributeError:
        # Handle the case where the object doesn't have these attributes
        pass
    if flag_loop:
        obj_hkl.numpy_to_items()
    return
