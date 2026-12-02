import logging
import warnings

import numpy

from cryspy.B_parent_classes.cl_4_global import GlobalN
from cryspy.C_item_loop_classes.cl_1_channel_ani import ChannelAniL
from cryspy.C_item_loop_classes.cl_1_channel_col import ChannelColL
from cryspy.C_item_loop_classes.cl_1_mem_parameters import MEMParameters
from cryspy.C_item_loop_classes.cl_1_refine_ls import RefineLs
from cryspy.E_data_classes.cl_2_diffrn import Diffrn
from cryspy.exceptions import CrysPyWarning, RefinementError
from cryspy.procedure_mempy.mempy_by_dictionary import (
    form_mem_crystal_dictionary,
    mempy_cycle_density_parameters,
    mempy_reconstruction_by_dictionary,
)

logger = logging.getLogger(__name__)


def mempy_spin_density_reconstruction(obj: GlobalN):
    """Reconstruct the spin density by the maximum entropy method.

    Collinear channel; MEM parameters 48x48x48 are added when the object has none.

    Parameters
    ----------
    obj : GlobalN
        The object with the crystal, the MEM parameters and the polarized
        neutron single crystal experiments.

    Returns
    -------
    dict
        Result of the reconstruction with "chi_sq"; the spin density is
        added to the object (loop channel_col) and written to the .den file.
    """
    if not (obj.is_attribute("mem_parameters")):
        mem_parameters = MEMParameters(
            points_a=48,
            points_b=48,
            points_c=48,
            channel_col=True,
            magnetization_plus=4,
            magnetization_minus=-1,
        )
        obj.add_items(
            [
                mem_parameters,
            ]
        )
    obj.mem_parameters.channel_col = True
    obj.mem_parameters.channel_ani = False

    res = mempy_reconstruction_with_parameters(obj)
    return res


def mempy_magnetization_density_reconstruction(obj: GlobalN):
    """Reconstruct the magnetization density by the maximum entropy method.

    Anisotropic (susceptibility) channel; MEM parameters 48x48x48 are
    added when the object has none.

    Parameters
    ----------
    obj : GlobalN
        The object with the crystal, the MEM parameters and the polarized
        neutron single crystal experiments.

    Returns
    -------
    dict
        Result of the reconstruction with "chi_sq"; the magnetization
        density is written to the .den file.
    """
    if not (obj.is_attribute("mem_parameters")):
        mem_parameters = MEMParameters(
            points_a=48, points_b=48, points_c=48, channel_ani=True
        )
        obj.add_items(
            [
                mem_parameters,
            ]
        )
    obj.mem_parameters.channel_col = False
    obj.mem_parameters.channel_ani = True

    res = mempy_reconstruction_with_parameters(obj)
    return res


def mempy_nuclear_density_reconstruction(obj: GlobalN):
    """Reconstruct the nuclear density by the maximum entropy method.

    Nuclear channel; MEM parameters 48x48x48 are added when the object has
    none.

    Parameters
    ----------
    obj : GlobalN
        The object with the crystal, the MEM parameters and the polarized
        neutron single crystal experiments.

    Returns
    -------
    dict
        Result of the reconstruction with "chi_sq"; the nuclear density
        is written to the .den file.
    """
    if not (obj.is_attribute("mem_parameters")):
        mem_parameters = MEMParameters(
            points_a=48, points_b=48, points_c=48, channel_nucl=True
        )
        obj.add_items(
            [
                mem_parameters,
            ]
        )
    obj.mem_parameters.channel_col = False
    obj.mem_parameters.channel_ani = False
    obj.mem_parameters.channel_nucl = True

    res = mempy_reconstruction_with_parameters(obj)
    return res


def mempy_reconstruction_with_parameters(  # noqa: PLR0915
    obj: GlobalN,
    parameter_lambda: float = 1.0e-5,
    iteration_max: int = 1000,
    parameter_lambda_min: float = 1.0e-9,
    delta_density: float = 1.0e-5,
):
    """Reconstruct the density by the maximum entropy method with the given
    parameters of the iterations.

    Parameters
    ----------
    obj : GlobalN
        The object with the crystal, the MEM parameters and the polarized
        neutron single crystal experiments.
    parameter_lambda : float, optional
        Starting value of the parameter lambda of MEM (step of the
        iterations); it is halved when chi-square grows.
    iteration_max : int, optional
        Maximal number of iterations.
    parameter_lambda_min : float, optional
        Minimal value of lambda: the iterations stop when it is reached.
    delta_density : float, optional
        Small density added to keep the density positive in the
        exponential update.

    Returns
    -------
    dict
        Result of the reconstruction with "chi_sq". The calculated flip
        ratios are put into the experiments, the density of the channel
        plus/minus is added to the object (loop channel_col); the
        densities of all channels are written to the .den files.
    """
    l_diffrn = [item for item in obj.items if isinstance(item, Diffrn)]

    dict_obj = obj.get_dictionary()
    l_dict_crystal = [
        value
        for name, value in dict_obj.items()
        if name.startswith("crystal_")
    ]
    l_dict_mem_parameters = [
        value
        for name, value in dict_obj.items()
        if name.startswith("mem_parameters")
    ]
    l_dict_diffrn = [
        value for name, value in dict_obj.items() if name.startswith("diffrn_")
    ]

    if len(l_dict_crystal) == 0:
        raise RefinementError("The crystal is not found")

    elif len(l_dict_crystal) > 1:
        warnings.warn(
            "The first crystal will be used for MEM reconstruction procedure",
            CrysPyWarning, stacklevel=2)

    if len(l_dict_diffrn) == 0:
        raise RefinementError(
            "The single crystall polarized experiments are not found"
        )

    dict_crystal = form_mem_crystal_dictionary(l_dict_crystal[0])
    dict_mem_parameters = l_dict_mem_parameters[0]
    dict_in_out = {}
    res = mempy_reconstruction_by_dictionary(
        dict_crystal,
        dict_mem_parameters,
        l_dict_diffrn,
        dict_in_out,
        parameter_lambda=parameter_lambda,
        iteration_max=iteration_max,
        parameter_lambda_min=parameter_lambda_min,
        delta_density=delta_density,
    )

    dict_in_out_keys = dict_in_out.keys()

    for diffrn in l_diffrn:
        flag_pol = (
            "flip_ratio"
            in dict_in_out["dict_in_out_" + diffrn.get_name()].keys()
        )
        diffrn_refln = diffrn.diffrn_refln
        if flag_pol:
            flip_ratio = dict_in_out["dict_in_out_" + diffrn.get_name()][
                "flip_ratio"
            ]
            diffrn_refln.numpy_fr_calc = flip_ratio
        else:
            intensity = dict_in_out["dict_in_out_" + diffrn.get_name()][
                "intensity"
            ]
            diffrn_refln.numpy_intensity_calc = intensity
        diffrn_refln.numpy_to_items()
        refine_ls = getattr(diffrn, "refine_ls", None)
        if refine_ls is None:
            diffrn.refine_ls = RefineLs()
            refine_ls = diffrn.refine_ls

        refine_ls.goodness_of_fit_all = res["chi_sq"]
        refine_ls.number_reflns = numpy.logical_not(
            diffrn_refln.excluded
        ).sum()
    if (
        ("symm_elem_channel_ani" in dict_in_out_keys)
        and ("density_channel_ani" in dict_in_out_keys)
        and (
            ("susceptibility_channel_ani" in dict_in_out_keys)
            or ("moment_channel_ani" in dict_in_out_keys)
        )
        and ("atom_multiplicity_channel_ani" in dict_in_out_keys)
        and ("point_multiplicity_channel_ani" in dict_in_out_keys)
    ):

        symm_elem_channel_ani = dict_in_out["symm_elem_channel_ani"]
        density_channel_ani = dict_in_out["density_channel_ani"]

        atom_multiplicity_channel_ani = dict_in_out[
            "atom_multiplicity_channel_ani"
        ]
        point_multiplicity_channel_ani = dict_in_out[
            "point_multiplicity_channel_ani"
        ]

        channel_ani = ChannelAniL(loop_name=dict_crystal["name"])

        channel_ani.numpy_numerator_x = symm_elem_channel_ani[0]
        channel_ani.numpy_numerator_y = symm_elem_channel_ani[1]
        channel_ani.numpy_numerator_z = symm_elem_channel_ani[2]
        channel_ani.numpy_denominator_xyz = symm_elem_channel_ani[3]
        channel_ani.numpy_density = density_channel_ani
        channel_ani.numpy_atom_multiplicity = atom_multiplicity_channel_ani
        channel_ani.numpy_point_multiplicity = point_multiplicity_channel_ani

        if "susceptibility_channel_ani" in dict_in_out_keys:
            susceptibility_channel_ani = dict_in_out[
                "susceptibility_channel_ani"
            ]
            channel_ani.numpy_chi_11 = susceptibility_channel_ani[0]
            channel_ani.numpy_chi_21 = susceptibility_channel_ani[1]
            channel_ani.numpy_chi_31 = susceptibility_channel_ani[2]
            channel_ani.numpy_chi_12 = susceptibility_channel_ani[3]
            channel_ani.numpy_chi_22 = susceptibility_channel_ani[4]
            channel_ani.numpy_chi_32 = susceptibility_channel_ani[5]
            channel_ani.numpy_chi_13 = susceptibility_channel_ani[6]
            channel_ani.numpy_chi_23 = susceptibility_channel_ani[7]
            channel_ani.numpy_chi_33 = susceptibility_channel_ani[8]

        if "moment_channel_ani" in dict_in_out_keys:
            moment_channel_ani = dict_in_out["moment_channel_ani"]
            channel_ani.numpy_m_x = moment_channel_ani[0]
            channel_ani.numpy_m_y = moment_channel_ani[1]
            channel_ani.numpy_m_z = moment_channel_ani[2]

        channel_ani.numpy_to_items()
        obj.add_items(
            [
                channel_ani,
            ]
        )

    if (
        ("symm_elem_auc" in dict_in_out_keys)
        and ("density_channel_col" in dict_in_out_keys)
        and ("point_multiplicity" in dict_in_out_keys)
    ):
        # the channel plus/minus is given on the points of the asymmetric unit cell
        symm_elem_channel_col = dict_in_out["symm_elem_auc"]
        density_channel_col = dict_in_out["density_channel_col"]
        point_multiplicity_channel_col = dict_in_out["point_multiplicity"]

        channel_col = ChannelColL(loop_name=dict_crystal["name"])

        channel_col.numpy_numerator_x = symm_elem_channel_col[0]
        channel_col.numpy_numerator_y = symm_elem_channel_col[1]
        channel_col.numpy_numerator_z = symm_elem_channel_col[2]
        channel_col.numpy_denominator_xyz = symm_elem_channel_col[3]
        channel_col.numpy_density_plus = density_channel_col[0]
        channel_col.numpy_density_minus = density_channel_col[1]
        channel_col.numpy_point_multiplicity = point_multiplicity_channel_col
        channel_col.numpy_to_items()
        obj.add_items(
            [
                channel_col,
            ]
        )
    return res


def mempy_cycle_with_parameters(  # noqa: PLR0915
    obj: GlobalN,
    parameter_lambda: float = 1.0e-5,
    iteration_max: int = 1000,
    parameter_lambda_min: float = 1.0e-9,
    delta_density: float = 1.0e-5,
    n_cycle: int = 10,
):
    """Reconstruct the magnetization density by the maximum entropy method
    and refine the atomic susceptibilities, in cycles.

    Parameters
    ----------
    obj : GlobalN
        The object with the crystal, the MEM parameters and the polarized
        neutron single crystal experiments.
    parameter_lambda : float, optional
        Starting value of the parameter lambda of MEM (step of the
        iterations); it is halved when chi-square grows.
    iteration_max : int, optional
        Maximal number of iterations.
    parameter_lambda_min : float, optional
        Minimal value of lambda: the iterations stop when it is reached.
    delta_density : float, optional
        Small density added to keep the density positive in the
        exponential update.
    n_cycle : int, optional
        Number of cycles of density reconstruction and refinement of the
        susceptibilities.

    Returns
    -------
    None
        The density channels and the refined susceptibilities are put into
        the object.
    """

    l_diffrn = [item for item in obj.items if isinstance(item, Diffrn)]

    dict_obj = obj.get_dictionary()
    l_dict_crystal = [
        value
        for name, value in dict_obj.items()
        if name.startswith("crystal_")
    ]
    l_dict_mem_parameters = [
        value
        for name, value in dict_obj.items()
        if name.startswith("mem_parameters")
    ]
    l_dict_diffrn = [
        value for name, value in dict_obj.items() if name.startswith("diffrn_")
    ]

    if len(l_dict_crystal) == 0:
        raise RefinementError("The crystal is not found")

    elif len(l_dict_crystal) > 1:
        warnings.warn(
            "The first crystal will be used for MEM reconstruction procedure",
            CrysPyWarning, stacklevel=2)

    if len(l_dict_diffrn) == 0:
        raise RefinementError(
            "The single crystall polarized experiments are not found"
        )

    dict_crystal = form_mem_crystal_dictionary(l_dict_crystal[0])
    dict_mem_parameters = l_dict_mem_parameters[0]

    dict_in_out = {}
    mempy_cycle_density_parameters(
        dict_crystal,
        dict_mem_parameters,
        l_dict_diffrn,
        dict_in_out,
        parameter_lambda=parameter_lambda,
        iteration_max=iteration_max,
        parameter_lambda_min=parameter_lambda_min,
        delta_density=delta_density,
        n_cycle=n_cycle,
    )

    dict_in_out_den = dict_in_out["dict_in_out_den"]
    dict_in_out_susc = dict_in_out["dict_in_out_susc"]

    if "atom_para_susceptibility_sigma" in dict_in_out_susc.keys():
        atom_para_susceptibility_sigma = dict_in_out_susc[
            "atom_para_susceptibility_sigma"
        ]
        atom_para_susceptibility = dict_crystal["atom_para_susceptibility"]
        flags_atom_para_susceptibility = dict_crystal[
            "flags_atom_para_susceptibility"
        ]
        # obj.take_parameters_from_dictionary(dict_obj, l_parameter_name = parameter_name, l_sigma=sigma_p)
        # FIXME: temporary solution
        obj_crystal = getattr(obj, f"crystal_{dict_crystal['name']:}")
        atom_site_susceptibility = obj_crystal.atom_site_susceptibility
        l_attr = ["chi_11", "chi_22", "chi_33", "chi_12", "chi_13", "chi_23"]
        for i_item, item in enumerate(atom_site_susceptibility.items):
            for i_attr, attr in enumerate(l_attr):
                setattr(item, attr, atom_para_susceptibility[i_attr, i_item])
                if flags_atom_para_susceptibility[i_attr, i_item]:
                    setattr(
                        item,
                        f"{attr:}_sigma",
                        atom_para_susceptibility_sigma[i_attr, i_item],
                    )

    dict_in_out_den_keys = dict_in_out_den.keys()

    for diffrn in l_diffrn:
        flip_ratio = dict_in_out_den["dict_in_out_" + diffrn.get_name()][
            "flip_ratio"
        ]
        diffrn_refln = diffrn.diffrn_refln
        diffrn_refln.numpy_fr_calc = flip_ratio
        diffrn_refln.numpy_to_items()

    if (
        ("symm_elem_channel_ani" in dict_in_out_den_keys)
        and ("density_channel_ani" in dict_in_out_den_keys)
        and (
            ("susceptibility_channel_ani" in dict_in_out_den_keys)
            or ("moment_channel_ani" in dict_in_out_den_keys)
        )
        and ("atom_multiplicity_channel_ani" in dict_in_out_den_keys)
        and ("point_multiplicity_channel_ani" in dict_in_out_den_keys)
    ):

        symm_elem_channel_ani = dict_in_out_den["symm_elem_channel_ani"]
        density_channel_ani = dict_in_out_den["density_channel_ani"]
        susceptibility_channel_ani = dict_in_out_den[
            "susceptibility_channel_ani"
        ]
        atom_multiplicity_channel_ani = dict_in_out_den[
            "atom_multiplicity_channel_ani"
        ]
        point_multiplicity_channel_ani = dict_in_out_den[
            "point_multiplicity_channel_ani"
        ]

        channel_ani = ChannelAniL(loop_name=dict_crystal["name"])

        channel_ani.numpy_numerator_x = symm_elem_channel_ani[0]
        channel_ani.numpy_numerator_y = symm_elem_channel_ani[1]
        channel_ani.numpy_numerator_z = symm_elem_channel_ani[2]
        channel_ani.numpy_denominator_xyz = symm_elem_channel_ani[3]
        channel_ani.numpy_density = density_channel_ani

        if "moment_channel_ani" in dict_in_out_den_keys:
            moment_channel_ani = dict_in_out_den["moment_channel_ani"]
            channel_ani.numpy_m_x = moment_channel_ani[0]
            channel_ani.numpy_m_y = moment_channel_ani[1]
            channel_ani.numpy_m_z = moment_channel_ani[2]

        if "susceptibility_channel_ani" in dict_in_out_den_keys:
            susceptibility_channel_ani = dict_in_out_den[
                "susceptibility_channel_ani"
            ]
            channel_ani.numpy_chi_11 = susceptibility_channel_ani[0]
            channel_ani.numpy_chi_21 = susceptibility_channel_ani[1]
            channel_ani.numpy_chi_31 = susceptibility_channel_ani[2]
            channel_ani.numpy_chi_12 = susceptibility_channel_ani[3]
            channel_ani.numpy_chi_22 = susceptibility_channel_ani[4]
            channel_ani.numpy_chi_32 = susceptibility_channel_ani[5]
            channel_ani.numpy_chi_13 = susceptibility_channel_ani[6]
            channel_ani.numpy_chi_23 = susceptibility_channel_ani[7]
            channel_ani.numpy_chi_33 = susceptibility_channel_ani[8]

        channel_ani.numpy_atom_multiplicity = atom_multiplicity_channel_ani
        channel_ani.numpy_point_multiplicity = point_multiplicity_channel_ani
        channel_ani.numpy_to_items()
        obj.add_items(
            [
                channel_ani,
            ]
        )

    if (
        ("symm_elem_auc" in dict_in_out_den_keys)
        and ("density_channel_col" in dict_in_out_den_keys)
        and ("point_multiplicity" in dict_in_out_den_keys)
    ):
        # the channel plus/minus is given on the points of the asymmetric unit cell
        symm_elem_channel_col = dict_in_out_den["symm_elem_auc"]
        density_channel_col = dict_in_out_den["density_channel_col"]
        point_multiplicity_channel_col = dict_in_out_den["point_multiplicity"]

        channel_col = ChannelColL(loop_name=dict_crystal["name"])

        channel_col.numpy_numerator_x = symm_elem_channel_col[0]
        channel_col.numpy_numerator_y = symm_elem_channel_col[1]
        channel_col.numpy_numerator_z = symm_elem_channel_col[2]
        channel_col.numpy_denominator_xyz = symm_elem_channel_col[3]
        channel_col.numpy_density_plus = density_channel_col[0]
        channel_col.numpy_density_minus = density_channel_col[1]
        channel_col.numpy_point_multiplicity = point_multiplicity_channel_col
        channel_col.numpy_to_items()
        obj.add_items(
            [
                channel_col,
            ]
        )
    logger.info(70 * "*")
    logger.info("End of cycle procedure (MEMPy module)")
    logger.info(70 * "*")
