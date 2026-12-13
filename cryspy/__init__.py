#!/usr/bin/env python
"""Crystallographic library for neutron and X-ray diffraction data analysis.

CrysPy is a crystallographic library for neutron data analysis. It allows to
refine polarized neutron diffraction experiments performed with single crystals
as well as with powder magnetic compounds. The program has been mainly
developed for Rietveld analysis of polarized neutron powder diffraction data.
The program can be also used as a MEM tool to reconstruct magnetization
(or spin) density. Time-of-flight (TOF) neutron data analysis is also
available.

The functions and the classes are listed by:
    >>> cryspy.functions()
    >>> cryspy.classes()

To search the specific function or the class key words should be used:
    >>> cryspy.functions("flip ratio")
    >>> cryspy.classes("tof")

and their descriptions are given by:
    >>> print(cryspy.describe_functions("flip ratio"))
    >>> print(cryspy.describe_classes("tof"))

Programs that run the AI assistant take its interface from cryspy.assistant.

Help on rcif categories and on how to describe a model:
    >>> print(cryspy.get_help("thermal vibrations"))

To load data from ".cif" file use the function:
    >>> data = cryspy.load_file(file_name)

where `file_name` is the address of the file.


Features
  - Analysis of the polarized neutron scattering on crystals;
  - Diffraction data refinement for single crystals or powder by RhoChi class;
  - MEM for reconstruction of magnetization density by MEM class;
  - Powder refinement of magnetic space groups.
  - TOF neutron data analysis

For more information please see the site: https://www.cryspy.fr/
"""

__author__ = "Iurii KIBALIN"
__copyright__ = "Copyright 2026, "
__credits__ = ["Iurii KIBALIN", "Andrew SAZONOV", "Arsen GOUKASSOV"]
__license__ = "MIT"
from importlib.metadata import PackageNotFoundError
from importlib.metadata import version as _version

try:
    __version__ = _version("cryspy")
except PackageNotFoundError:
    __version__ = "0.0.0"
__maintainer__ = "Iurii KIBALIN"
__email__ = "iurii.kibalin@ess.eu"
__status__ = "Development"
__date__ = "27.04.2026"
name = "cryspy"

import logging as _logging
import warnings as _warnings

# The library reports progress and problems through the "cryspy" logger and
# never prints by itself. The application decides where messages go, e.g.
# logging.basicConfig(level=logging.INFO, format="%(message)s") in a script.
_logging.getLogger("cryspy").addHandler(_logging.NullHandler())
# Progress lines (one per iteration) carry progress=True, so that a program
# can replace the previous one: logger.info(text, extra=PROGRESS).
from cryspy import assistant
from cryspy.A_functions_base.function_1_agreement_factors import calc_chi_sq_by_signal
from cryspy.A_functions_base.function_1_algebra import (
    calc_modulus_sq_by_complex_vector,
    calc_scalar_product_by_complex_vectors,
    calc_scalar_product_by_vectors,
)
from cryspy.A_functions_base.function_1_atomic_vibrations import (
    calc_beta_by_u,
    vibration_constraints,
)
from cryspy.A_functions_base.function_1_error_simplex import (
    error_estimation_simplex,
)
from cryspy.A_functions_base.function_1_gamma_nu import (
    gammanu_to_tthphi,
    recal_int_to_gammanu_grid,
    recal_int_to_tthphi_grid,
    tthphi_to_gammanu,
)
from cryspy.A_functions_base.function_1_inversed_hessian import (
    estimate_inversed_hessian_matrix,
)
from cryspy.A_functions_base.function_1_magnetic import get_j0_j2_by_symbol
from cryspy.A_functions_base.function_1_markdown import md_to_html
from cryspy.A_functions_base.function_1_matrices import (
    calc_chi_sq,
    calc_determinant_matrix_ij,
    calc_euler_angles_by_rotation_matrix_ij,
    calc_inverse_matrix_ij,
    calc_mRmCmRT,
    calc_product_matrices,
    calc_product_matrix_vector,
    calc_rotation_matrix_by_two_vectors,
    calc_rotation_matrix_ij_around_axis,
    calc_rotation_matrix_ij_by_euler_angles,
    calc_vector_angle,
    calc_vector_product,
    scalar_product,
    tri_linear_interpolation,
)
from cryspy.A_functions_base.function_1_objects import (
    change_variable_name,
    get_functions_of_objet,
    get_table_html_for_variables,
    variable_name_to_string,
)
from cryspy.A_functions_base.function_1_roots import calc_roots
from cryspy.A_functions_base.function_1_scat_length_neutron import (
    apply_constraint_on_cell_by_type_cell,
    get_scat_length_neutron,
)
from cryspy.A_functions_base.function_1_strings import (
    ciftext_to_html,
    common_string,
    find_prefix,
    string_to_value_error_mark,
    transform_digits_to_string,
    transform_fraction_with_label_to_string,
    transform_r_b_to_string,
    transform_string_to_digits,
    transform_string_to_r_b,
    value_error_mark_to_string,
)
from cryspy.A_functions_base.function_2_crystallography_base import (
    calc_inverse_d_by_hkl_abc_angles,
    calc_inverse_d_by_hkl_abc_cosines,
    calc_moment_2d_by_susceptibility,
    calc_phase_3d,
    calc_sthovl_by_hkl_abc_angles,
    calc_sthovl_by_hkl_abc_cosines,
    calc_volume_uc_by_abc_angles,
    calc_volume_uc_by_abc_cosines,
    ortogonalize_matrix,
)
from cryspy.A_functions_base.function_2_mem import (
    calc_factor_in_front_of_density_for_fm,
    calc_index_atom_symmetry_closest_to_fract_xyz,
    calc_moment_perp,
    transfer_to_chi_3d,
    transfer_to_density_3d,
)
from cryspy.A_functions_base.function_2_space_group import (
    get_crystal_system_by_it_number,
    get_name_hall_by_it_number,
    get_name_hm_extended_by_it_number_it_coordinate_system_code,
    get_name_hm_full_by_it_number,
    get_name_hm_short_by_it_number,
    get_name_schoenflies_by_it_number,
)
from cryspy.A_functions_base.function_2_sym_elems import (
    form_symm_elems_by_b_i_r_ij,
    get_string_by_symm_elem,
    transform_to_p1,
)
from cryspy.A_functions_base.function_3_den_file import (
    read_den_file,
    read_den_file_grid,
    save_to_den_file,
)
from cryspy.A_functions_base.function_3_extinction import (
    calc_extinction,
    calc_extinction_2,
)
from cryspy.A_functions_base.function_3_mcif import (
    calc_fract_by_sym_elem,
    calc_moment_by_sym_elem,
)
from cryspy.A_functions_base.function_4_flip_ratio import (
    calc_f_minus_sq,
    calc_f_plus_sq,
    calc_flip_ratio,
)
from cryspy.A_functions_base.linear_constraints import parse_linear_constraint
from cryspy.A_functions_base.powder_diffraction_tof import (
    tof_Jorgensen,
    tof_Jorgensen_VonDreele,
    tof_non_convoluted_pseudo_voigt,
)
from cryspy.A_functions_base.progress import PROGRESS, is_progress_record
from cryspy.A_functions_base.structure_factor import (
    calc_index_hkl_multiplicity_in_range,
)
from cryspy.A_functions_base.symmetry_elements import (
    calc_asymmetric_unit_cell_indexes,
    calc_equivalent_reflections,
)
from cryspy.A_functions_base.unit_cell import calc_sthovl_by_unit_cell_parameters
from cryspy.B_parent_classes.attributes import (
    describe_attributes,
    next_value_choice,
    take_refinable_cif_tags,
    take_value_choices,
)
from cryspy.B_parent_classes.cl_1_item import ItemN
from cryspy.B_parent_classes.cl_2_loop import LoopN, get_prefix_of_loop
from cryspy.B_parent_classes.cl_3_data import DataN
from cryspy.B_parent_classes.cl_3_hkl_cell import calc_d_sthovl_for_hkl
from cryspy.B_parent_classes.cl_4_global import GlobalN
from cryspy.D_functions_item_loop.function_1_report_magnetization_ellipsoid import (
    magnetization_ellipsoid_by_u_ij,
    report_main_axes_of_magnetization_ellipsoids,
)
from cryspy.D_functions_item_loop.function_1_section_from_density_point import (
    calc_section_from_density_point,
)
from cryspy.D_functions_item_loop.function_1_view_structure import (
    StructureViewSettings,
)
from cryspy.exceptions import (
    CrysPyError,
    CrysPyWarning,
    RcifFileNotFoundError,
    RcifFormatError,
    RefinementError,
)
from cryspy.H_functions_global.cod import (
    add_crystal_from_cod,
    cif_to_crystal,
    load_cif_from_cod,
)
from cryspy.H_functions_global.fullprof import (
    FullProfFormatError,
    add_fullprof_files,
    load_fullprof,
    save_fullprof_files,
)
from cryspy.H_functions_global.function_1_cryspy_objects import (
    L_DATA_CLASS,
    L_FUNCTION_ADD,
    L_GLOBAL_CLASS,
    L_ITEM_CLASS,
    L_LOOP_CLASS,
    add_package,
    delete_package,
    file_to_globaln,
    load_packages,
    packages,
    str_to_globaln,
    str_to_items,
)
from cryspy.H_functions_global.function_1_cryspy_objects import (
    file_to_globaln as load_file,
)
from cryspy.H_functions_global.powder_experiments import (
    report_powder_experiments,
)
from cryspy.procedure_assistant.constraints import (
    add_constraint,
    propose_mark,
    remove_constraint,
    set_parameter_marks,
    take_constraints,
    take_marked_parameters,
)
from cryspy.procedure_assistant.documents import (
    search_documents,
    set_document_embedding,
    set_document_folder,
    update_document_index,
)
from cryspy.procedure_assistant.help import (
    get_help,
    help_topics,
)
from cryspy.procedure_assistant.knowledge import search_knowledge
from cryspy.procedure_assistant.menus import (
    group_methods_for_menu,
    group_procedures_for_menu,
)
from cryspy.procedure_assistant.procedures import (
    describe_procedure,
    describe_procedures,
)
from cryspy.procedure_assistant.recipes import run_recipe, set_user_recipe_folder
from cryspy.procedure_assistant.tools import (
    ArgumentsNeeded,
    assistant_tools,
    assistant_tools_as_text,
    call_assistant_tool,
    convert_assistant_answer,
    suggest_assistant_requests,
)
from cryspy.procedure_mempy.mempy import (
    mempy_cycle_with_parameters,
    mempy_magnetization_density_reconstruction,
    mempy_nuclear_density_reconstruction,
    mempy_reconstruction_with_parameters,
    mempy_spin_density_reconstruction,
)
from cryspy.procedure_rhochi.rhochi import (
    report_refined_parameters,
    rhochi_inversed_hessian,
    rhochi_no_refinement,
    rhochi_profile_matching,
    rhochi_rietveld_refinement,
    rhochi_rietveld_refinement_with_parameters,
)
from cryspy.procedure_rhochi.rhochi_absorption import (
    apply_absorption_correction,
    calc_absorption_coefficient,
    estimate_absorption_correction,
)
from cryspy.procedure_rhochi.rhochi_magnetic_broadening import (
    add_magnetic_broadening,
    report_magnetic_broadening,
)
from cryspy.procedure_rhochi.rhochi_magnetic_irreps import (
    find_propagation_vectors,
    rhochi_keep_ranked_magnetic_model,
    rhochi_rank_magnetic_representations,
)
from cryspy.procedure_rhochi.rhochi_powder_indexing import (
    add_indexed_phase,
    index_powder_pattern,
)
from cryspy.procedure_rhochi.rhochi_stacking_fault import (
    add_stacking_fault,
    diagnose_peak_widths,
    report_stacking_fault,
)
from cryspy.procedure_rhochi.rhochi_texture import (
    add_texture_spherical_harmonics,
    report_texture_spherical_harmonics,
)
from cryspy.procedure_simulation.simulation import (
    simulation_current_experiments,
    simulation_fliping_ratio,
    simulation_magnetic_crystal,
    simulation_paramagnetic_crystal,
    simulation_polarized_neutron_powder_diffraction,
    simulation_single_crystal,
    simulation_unpolarized_neutron_powder_diffraction,
)

# The public names of cryspy; the classes of the categories, loops and data
# blocks (cryspy.Cell, cryspy.Crystal, ...) are added after their lists below.
__all__ = [
    "ArgumentsNeeded",
    "CrysPyError",
    "CrysPyWarning",
    "DataN",
    "FullProfFormatError",
    "GlobalN",
    "ItemN",
    "L_DATA_CLASS",
    "L_FUNCTION",
    "L_FUNCTION_ADD",
    "L_GLOBAL_CLASS",
    "L_ITEM_CLASS",
    "L_LOOP_CLASS",
    "LoopN",
    "PROGRESS",
    "RcifFileNotFoundError",
    "RcifFormatError",
    "RefinementError",
    "StructureViewSettings",
    "add_constraint",
    "add_crystal_from_cod",
    "add_fullprof_files",
    "add_indexed_phase",
    "add_magnetic_broadening",
    "add_package",
    "add_stacking_fault",
    "add_texture_spherical_harmonics",
    "apply_absorption_correction",
    "apply_constraint_on_cell_by_type_cell",
    "assistant",
    "assistant_tools",
    "assistant_tools_as_text",
    "calc_absorption_coefficient",
    "calc_asymmetric_unit_cell_indexes",
    "calc_beta_by_u",
    "calc_chi_sq",
    "calc_chi_sq_by_signal",
    "calc_d_sthovl_for_hkl",
    "calc_determinant_matrix_ij",
    "calc_equivalent_reflections",
    "calc_euler_angles_by_rotation_matrix_ij",
    "calc_extinction",
    "calc_extinction_2",
    "calc_f_minus_sq",
    "calc_f_plus_sq",
    "calc_factor_in_front_of_density_for_fm",
    "calc_flip_ratio",
    "calc_fract_by_sym_elem",
    "calc_index_atom_symmetry_closest_to_fract_xyz",
    "calc_index_hkl_multiplicity_in_range",
    "calc_inverse_d_by_hkl_abc_angles",
    "calc_inverse_d_by_hkl_abc_cosines",
    "calc_inverse_matrix_ij",
    "calc_mRmCmRT",
    "calc_modulus_sq_by_complex_vector",
    "calc_moment_2d_by_susceptibility",
    "calc_moment_by_sym_elem",
    "calc_moment_perp",
    "calc_phase_3d",
    "calc_product_matrices",
    "calc_product_matrix_vector",
    "calc_roots",
    "calc_rotation_matrix_by_two_vectors",
    "calc_rotation_matrix_ij_around_axis",
    "calc_rotation_matrix_ij_by_euler_angles",
    "calc_scalar_product_by_complex_vectors",
    "calc_scalar_product_by_vectors",
    "calc_section_from_density_point",
    "calc_sthovl_by_hkl_abc_angles",
    "calc_sthovl_by_hkl_abc_cosines",
    "calc_sthovl_by_unit_cell_parameters",
    "calc_vector_angle",
    "calc_vector_product",
    "calc_volume_uc_by_abc_angles",
    "calc_volume_uc_by_abc_cosines",
    "call_assistant_tool",
    "change_variable_name",
    "cif_to_crystal",
    "ciftext_to_html",
    "classes",
    "common_string",
    "convert_assistant_answer",
    "delete_package",
    "describe_attributes",
    "describe_classes",
    "describe_functions",
    "describe_procedure",
    "describe_procedures",
    "diagnose_peak_widths",
    "error_estimation_simplex",
    "estimate_absorption_correction",
    "estimate_inversed_hessian_matrix",
    "file_to_globaln",
    "find_prefix",
    "find_propagation_vectors",
    "form_symm_elems_by_b_i_r_ij",
    "functions",
    "gammanu_to_tthphi",
    "get_crystal_system_by_it_number",
    "get_functions_of_objet",
    "get_help",
    "get_j0_j2_by_symbol",
    "get_name_hall_by_it_number",
    "get_name_hm_extended_by_it_number_it_coordinate_system_code",
    "get_name_hm_full_by_it_number",
    "get_name_hm_short_by_it_number",
    "get_name_schoenflies_by_it_number",
    "get_prefix_of_loop",
    "get_scat_length_neutron",
    "get_string_by_symm_elem",
    "get_table_html_for_variables",
    "group_methods_for_menu",
    "group_procedures_for_menu",
    "help_topics",
    "index_powder_pattern",
    "is_progress_record",
    "load_cif_from_cod",
    "load_file",
    "load_fullprof",
    "load_packages",
    "magnetization_ellipsoid_by_u_ij",
    "md_to_html",
    "mempy_cycle_with_parameters",
    "mempy_magnetization_density_reconstruction",
    "mempy_nuclear_density_reconstruction",
    "mempy_reconstruction_with_parameters",
    "mempy_spin_density_reconstruction",
    "next_value_choice",
    "ortogonalize_matrix",
    "packages",
    "parse_linear_constraint",
    "propose_mark",
    "read_den_file",
    "read_den_file_grid",
    "recal_int_to_gammanu_grid",
    "recal_int_to_tthphi_grid",
    "remove_constraint",
    "report_magnetic_broadening",
    "report_main_axes_of_magnetization_ellipsoids",
    "report_powder_experiments",
    "report_refined_parameters",
    "report_stacking_fault",
    "report_texture_spherical_harmonics",
    "repr_class",
    "repr_function",
    "rhochi_inversed_hessian",
    "rhochi_keep_ranked_magnetic_model",
    "rhochi_no_refinement",
    "rhochi_profile_matching",
    "rhochi_rank_magnetic_representations",
    "rhochi_rietveld_refinement",
    "rhochi_rietveld_refinement_with_parameters",
    "run_recipe",
    "save_fullprof_files",
    "save_to_den_file",
    "scalar_product",
    "search_documents",
    "search_knowledge",
    "set_document_embedding",
    "set_document_folder",
    "set_parameter_marks",
    "set_user_recipe_folder",
    "simulation_current_experiments",
    "simulation_fliping_ratio",
    "simulation_magnetic_crystal",
    "simulation_paramagnetic_crystal",
    "simulation_polarized_neutron_powder_diffraction",
    "simulation_single_crystal",
    "simulation_unpolarized_neutron_powder_diffraction",
    "str_to_globaln",
    "str_to_items",
    "string_to_value_error_mark",
    "suggest_assistant_requests",
    "take_constraints",
    "take_marked_parameters",
    "take_refinable_cif_tags",
    "take_value_choices",
    "tof_Jorgensen",
    "tof_Jorgensen_VonDreele",
    "tof_non_convoluted_pseudo_voigt",
    "transfer_to_chi_3d",
    "transfer_to_density_3d",
    "transform_digits_to_string",
    "transform_fraction_with_label_to_string",
    "transform_r_b_to_string",
    "transform_string_to_digits",
    "transform_string_to_r_b",
    "transform_to_p1",
    "tri_linear_interpolation",
    "tthphi_to_gammanu",
    "update_document_index",
    "value_error_mark_to_string",
    "variable_name_to_string",
    "vibration_constraints",
]


def repr_function(function, flag_long: bool = False):  # noqa: PLR0912
    """Give the call of a function with the default values and its docstring.

    Parameters
    ----------
    function : Callable
        A CrysPy function.
    flag_long : bool
        Give the whole docstring, not only its first line.
    """
    ls_out = []
    name = function.__name__
    code = function.__code__
    defaults_val = function.__defaults__
    if defaults_val is None:
        len_defaults_val = 0
    else:
        len_defaults_val = len(defaults_val)
    argcount = code.co_argcount
    varnames_in = code.co_varnames[:argcount]
    if len_defaults_val == 0:
        s_in_1 = ", ".join([name for name in varnames_in])
    else:
        s_in_1 = ", ".join([name for name in varnames_in[:-len_defaults_val]])

    if len_defaults_val == 0:
        s_in_2 = ""
    else:
        s_in_2 = ", ".join(
            [f"{name:}=..." for name in varnames_in[-len_defaults_val:]]
        )

    if (s_in_1 == "") & (s_in_2 == ""):
        ls_out.append(f"Function: {name:}()")
    elif (s_in_1 == "") & (s_in_2 != ""):
        ls_out.append(f"Function: {name:}({s_in_2:})")
    elif (s_in_1 != "") & (s_in_2 == ""):
        ls_out.append(f"Function: {name:}({s_in_1:})")
    else:
        ls_out.append(f"Function: {name:}({s_in_1:}, {s_in_2:})")
    doc = function.__doc__
    if doc is not None:
        if flag_long:
            ls_out.exted([f"    {line:}" for line in doc.split("\n")])
        else:

            ls_out.append("    " + doc.strip().split("\n")[0])
    return "\n".join(ls_out)


L_FUNCTION = [
    calc_scalar_product_by_vectors,
    calc_scalar_product_by_complex_vectors,
    calc_modulus_sq_by_complex_vector,
    calc_beta_by_u,
    vibration_constraints,
    apply_constraint_on_cell_by_type_cell,
    error_estimation_simplex,
    gammanu_to_tthphi,
    tthphi_to_gammanu,
    recal_int_to_tthphi_grid,
    recal_int_to_gammanu_grid,
    estimate_inversed_hessian_matrix,
    get_j0_j2_by_symbol,
    md_to_html,
    calc_chi_sq,
    tri_linear_interpolation,
    transform_string_to_r_b,
    transform_string_to_digits,
    transform_fraction_with_label_to_string,
    transform_digits_to_string,
    transform_r_b_to_string,
    calc_mRmCmRT,
    calc_rotation_matrix_ij_by_euler_angles,
    calc_euler_angles_by_rotation_matrix_ij,
    calc_determinant_matrix_ij,
    calc_inverse_matrix_ij,
    calc_rotation_matrix_ij_around_axis,
    calc_product_matrices,
    calc_product_matrix_vector,
    calc_vector_angle,
    calc_vector_product,
    scalar_product,
    calc_rotation_matrix_by_two_vectors,
    ortogonalize_matrix,
    calc_moment_2d_by_susceptibility,
    calc_phase_3d,
    get_functions_of_objet,
    variable_name_to_string,
    change_variable_name,
    get_table_html_for_variables,
    calc_roots,
    apply_constraint_on_cell_by_type_cell,
    get_scat_length_neutron,
    value_error_mark_to_string,
    ciftext_to_html,
    find_prefix,
    common_string,
    string_to_value_error_mark,
    transform_string_to_r_b,
    transform_string_to_digits,
    transform_fraction_with_label_to_string,
    transform_digits_to_string,
    transform_r_b_to_string,
    tof_Jorgensen,
    tof_Jorgensen_VonDreele,
    tof_non_convoluted_pseudo_voigt,
    calc_d_sthovl_for_hkl,
    calc_volume_uc_by_abc_cosines,
    calc_volume_uc_by_abc_angles,
    calc_inverse_d_by_hkl_abc_cosines,
    calc_inverse_d_by_hkl_abc_angles,
    calc_sthovl_by_hkl_abc_cosines,
    calc_sthovl_by_hkl_abc_angles,
    calc_phase_3d,
    calc_moment_2d_by_susceptibility,
    ortogonalize_matrix,
    calc_asymmetric_unit_cell_indexes,
    calc_index_atom_symmetry_closest_to_fract_xyz,
    calc_factor_in_front_of_density_for_fm,
    calc_moment_perp,
    transfer_to_density_3d,
    transfer_to_chi_3d,
    get_crystal_system_by_it_number,
    get_name_hm_short_by_it_number,
    get_name_schoenflies_by_it_number,
    get_name_hall_by_it_number,
    get_name_hm_extended_by_it_number_it_coordinate_system_code,
    get_name_hm_full_by_it_number,
    form_symm_elems_by_b_i_r_ij,
    transform_to_p1,
    get_string_by_symm_elem,
    read_den_file,
    read_den_file_grid,
    save_to_den_file,
    calc_extinction,
    calc_extinction_2,
    calc_fract_by_sym_elem,
    calc_moment_by_sym_elem,
    calc_f_plus_sq,
    calc_f_minus_sq,
    calc_flip_ratio,
    calc_section_from_density_point,
    str_to_globaln,
    file_to_globaln,
    str_to_items,
    load_file,
    load_packages,
    add_package,
    packages,
    delete_package,
    repr_function,
    magnetization_ellipsoid_by_u_ij,
    report_main_axes_of_magnetization_ellipsoids,
    report_powder_experiments,
    add_fullprof_files,
    save_fullprof_files,
    estimate_absorption_correction,
    apply_absorption_correction,
    calc_absorption_coefficient,
    find_propagation_vectors,
    rhochi_rank_magnetic_representations,
    rhochi_keep_ranked_magnetic_model,
    index_powder_pattern,
    add_indexed_phase,
    add_texture_spherical_harmonics,
    report_texture_spherical_harmonics,
    add_magnetic_broadening,
    report_magnetic_broadening,
    add_stacking_fault,
    report_stacking_fault,
    diagnose_peak_widths,
    rhochi_rietveld_refinement,
    rhochi_rietveld_refinement_with_parameters,
    rhochi_profile_matching,
    rhochi_no_refinement,
    rhochi_inversed_hessian,
    mempy_nuclear_density_reconstruction,
    mempy_magnetization_density_reconstruction,
    mempy_spin_density_reconstruction,
    mempy_reconstruction_with_parameters,
    mempy_cycle_with_parameters,
    get_prefix_of_loop,
    simulation_paramagnetic_crystal,
    simulation_magnetic_crystal,
    simulation_single_crystal,
    simulation_fliping_ratio,
    simulation_unpolarized_neutron_powder_diffraction,
    simulation_polarized_neutron_powder_diffraction,
    simulation_current_experiments,
    get_help,
    help_topics,
    assistant_tools,
    assistant_tools_as_text,
    call_assistant_tool,
    convert_assistant_answer,
    suggest_assistant_requests,
    describe_procedure,
    describe_procedures,
    run_recipe,
    set_user_recipe_folder,
    load_cif_from_cod,
    cif_to_crystal,
]


def functions(s_name: str = "", flag_long: bool = False) -> list:
    """Give the CrysPy functions whose name or docstring contains s_name.

    Their descriptions are given by describe_functions.

    Parameters
    ----------
    s_name : str
        Part of the name or of the docstring; "" gives all functions.
    flag_long : bool
        Not used: functions() returned None and printed the descriptions
        before; print(describe_functions(s_name, flag_long=True)) does it now.
    """
    if flag_long:
        _warnings.warn("cryspy.functions returns the functions now; print(cryspy.describe_functions("
                      "s_name, flag_long=True)) prints their whole docstrings.", DeprecationWarning, stacklevel=2)
    s_lower = s_name.lower()
    return [function for function in L_FUNCTION + L_FUNCTION_ADD
            if s_lower in function.__name__.lower() or s_lower in (function.__doc__ or "").lower()]


def describe_functions(s_name: str = "", flag_long: bool = False) -> str:
    """Give the calls of the CrysPy functions with their docstrings.

    The functions are those whose name or docstring contains s_name.

    Parameters
    ----------
    s_name : str
        Part of the name or of the docstring; "" gives all functions.
    flag_long : bool
        Give the whole docstrings, not only their first lines.
    """
    return "\n\n".join(repr_function(function, flag_long=flag_long) for function in functions(s_name))


def repr_class(obj_class):
    """Give the row of the Markdown table of classes for one class.

    The row has the name and the first line of the docstring of the class.

    Parameters
    ----------
    obj_class : type
        A CrysPy class.
    """
    s_name = obj_class.__name__
    doc = obj_class.__doc__
    if doc is None:
        s_doc = ""
    else:
        s_doc = doc.strip().split("\n")[0]
    return f"|{s_name:30}|{s_doc:70}|"


def classes(s_name: str = "") -> list:
    """Give the CrysPy classes whose name contains s_name.

    The classes are those of the categories, loops and data blocks; their
    table is given by describe_classes.

    Parameters
    ----------
    s_name : str
        Part of the class name; "" gives all classes.
    """
    s_lower = s_name.lower()
    return [class_ for class_ in L_GLOBAL_CLASS + L_DATA_CLASS + L_LOOP_CLASS + L_ITEM_CLASS
            if s_lower in class_.__name__.lower()]


def describe_classes(s_name: str = "") -> str:
    """Give the Markdown table of the CrysPy classes whose name contains s_name.

    The table has the names and the first lines of the docstrings.

    Parameters
    ----------
    s_name : str
        Part of the class name; "" gives all classes.
    """
    ls_out = [
        "|class                         |description                                                           |",
        "|------------------------------|----------------------------------------------------------------------|",
    ]
    ls_out.extend(repr_class(class_) for class_ in classes(s_name))
    return "\n".join(ls_out)


__all__ += [class_.__name__ for class_ in L_GLOBAL_CLASS + L_DATA_CLASS + L_LOOP_CLASS + L_ITEM_CLASS]


def __getattr__(name):
    for obj_class in (
        L_ITEM_CLASS
        + L_LOOP_CLASS
        + L_DATA_CLASS
        + L_GLOBAL_CLASS
        + L_FUNCTION_ADD
    ):
        if name == obj_class.__name__:
            return obj_class
    raise AttributeError(f"module 'cryspy' has no attribute '{name:}'")
