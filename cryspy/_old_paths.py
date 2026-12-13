"""Old module paths of CrysPy (before 0.22) lead to the new modules.

CrysPy 0.22 moved its modules to subpackages named by what they hold
(numerics, cif, model, io, refinement, mem, simulation, assistant). An
import of an old path, such as ``cryspy.A_functions_base.unit_cell``, gives a
DeprecationWarning and the module of the new path itself (the same object,
so classes and monkeypatches are shared). The old paths are removed in
CrysPy 0.23.
"""
import importlib
import importlib.abc
import importlib.machinery
import sys
import types
import warnings

# old module -> new module
D_OLD_MODULE = {
    "cryspy.A_functions_base.absorption": "cryspy.numerics.scattering.absorption",
    "cryspy.A_functions_base.charge_form_factor": "cryspy.numerics.scattering.charge_form_factor",
    "cryspy.A_functions_base.database": "cryspy.numerics.scattering.database",
    "cryspy.A_functions_base.debye_waller_factor":
        "cryspy.numerics.crystallography.debye_waller_factor",
    "cryspy.A_functions_base.extinction": "cryspy.numerics.scattering.extinction",
    "cryspy.A_functions_base.fit_diagnostics": "cryspy.numerics.fit_diagnostics",
    "cryspy.A_functions_base.flip_ratio": "cryspy.numerics.scattering.flip_ratio",
    "cryspy.A_functions_base.function_1_agreement_factors": "cryspy.numerics.agreement_factors",
    "cryspy.A_functions_base.function_1_algebra": "cryspy.numerics.algebra",
    "cryspy.A_functions_base.function_1_atomic_vibrations":
        "cryspy.numerics.crystallography.atomic_vibrations",
    "cryspy.A_functions_base.function_1_deprecation": "cryspy.numerics.deprecation",
    "cryspy.A_functions_base.function_1_error_simplex": "cryspy.numerics.error_simplex",
    "cryspy.A_functions_base.function_1_gamma_nu": "cryspy.numerics.profiles.gamma_nu",
    "cryspy.A_functions_base.function_1_inversed_hessian": "cryspy.numerics.inversed_hessian",
    "cryspy.A_functions_base.function_1_magnetic": "cryspy.numerics.scattering.j0_j2_tables",
    "cryspy.A_functions_base.function_1_markdown": "cryspy.numerics.markdown",
    "cryspy.A_functions_base.function_1_matrices": "cryspy.numerics.matrices",
    "cryspy.A_functions_base.function_1_objects": "cryspy.numerics.objects",
    "cryspy.A_functions_base.function_1_roots": "cryspy.numerics.roots",
    "cryspy.A_functions_base.function_1_scat_length_neutron":
        "cryspy.numerics.scattering.scat_length_neutron",
    "cryspy.A_functions_base.function_1_strings": "cryspy.numerics.strings",
    "cryspy.A_functions_base.function_2_crystallography_base":
        "cryspy.numerics.crystallography.crystallography_base",
    "cryspy.A_functions_base.function_2_mem": "cryspy.numerics.mem.mem_common",
    "cryspy.A_functions_base.function_2_space_group": "cryspy.numerics.crystallography.space_group",
    "cryspy.A_functions_base.function_2_sym_elems": "cryspy.numerics.crystallography.sym_elems",
    "cryspy.A_functions_base.function_3_den_file": "cryspy.numerics.mem.den_file",
    "cryspy.A_functions_base.function_3_extinction":
        "cryspy.numerics.scattering.extinction_isotropic",
    "cryspy.A_functions_base.function_3_mcif": "cryspy.numerics.crystallography.mcif",
    "cryspy.A_functions_base.function_4_flip_ratio":
        "cryspy.numerics.scattering.flip_ratio_with_extinction",
    "cryspy.A_functions_base.integrated_intensity_powder_diffraction":
        "cryspy.numerics.profiles.integrated_intensity_powder_diffraction",
    "cryspy.A_functions_base.knowledge_tables": "cryspy.numerics.knowledge_tables",
    "cryspy.A_functions_base.linear_constraints": "cryspy.numerics.linear_constraints",
    "cryspy.A_functions_base.local_susceptibility":
        "cryspy.numerics.crystallography.local_susceptibility",
    "cryspy.A_functions_base.magnetic_broadening": "cryspy.numerics.profiles.magnetic_broadening",
    "cryspy.A_functions_base.magnetic_form_factor":
        "cryspy.numerics.scattering.magnetic_form_factor",
    "cryspy.A_functions_base.magnetic_k_symmetry":
        "cryspy.numerics.crystallography.magnetic_k_symmetry",
    "cryspy.A_functions_base.matrix_operations": "cryspy.numerics.matrix_operations",
    "cryspy.A_functions_base.mempy": "cryspy.numerics.mem.mempy",
    "cryspy.A_functions_base.multipoles": "cryspy.numerics.scattering.multipoles",
    "cryspy.A_functions_base.optional_import": "cryspy.numerics.optional_import",
    "cryspy.A_functions_base.orbital_functions": "cryspy.numerics.scattering.orbital_functions",
    "cryspy.A_functions_base.peak_width_diagnostics":
        "cryspy.numerics.profiles.peak_width_diagnostics",
    "cryspy.A_functions_base.plot_peak_labels": "cryspy.numerics.plot_peak_labels",
    "cryspy.A_functions_base.powder_diffraction_axial_divergence":
        "cryspy.numerics.profiles.powder_diffraction_axial_divergence",
    "cryspy.A_functions_base.powder_diffraction_const_wavelength":
        "cryspy.numerics.profiles.powder_diffraction_const_wavelength",
    "cryspy.A_functions_base.powder_diffraction_cutoff":
        "cryspy.numerics.profiles.powder_diffraction_cutoff",
    "cryspy.A_functions_base.powder_diffraction_tof":
        "cryspy.numerics.profiles.powder_diffraction_tof",
    "cryspy.A_functions_base.powder_diffraction_tof_ikeda_carpenter":
        "cryspy.numerics.profiles.powder_diffraction_tof_ikeda_carpenter",
    "cryspy.A_functions_base.powder_diffraction_tof_zcode":
        "cryspy.numerics.profiles.powder_diffraction_tof_zcode",
    "cryspy.A_functions_base.powder_indexing": "cryspy.numerics.profiles.powder_indexing",
    "cryspy.A_functions_base.powder_k_search": "cryspy.numerics.profiles.powder_k_search",
    "cryspy.A_functions_base.powder_peaks": "cryspy.numerics.profiles.powder_peaks",
    "cryspy.A_functions_base.preferred_orientation":
        "cryspy.numerics.profiles.preferred_orientation",
    "cryspy.A_functions_base.progress": "cryspy.numerics.progress",
    "cryspy.A_functions_base.significance_test": "cryspy.numerics.significance_test",
    "cryspy.A_functions_base.spherical_harmonics": "cryspy.numerics.scattering.spherical_harmonics",
    "cryspy.A_functions_base.stacking_faults": "cryspy.numerics.profiles.stacking_faults",
    "cryspy.A_functions_base.structure_factor": "cryspy.numerics.scattering.structure_factor",
    "cryspy.A_functions_base.structure_factor_magnetic":
        "cryspy.numerics.scattering.structure_factor_magnetic",
    "cryspy.A_functions_base.structure_factor_magnetic_k":
        "cryspy.numerics.scattering.structure_factor_magnetic_k",
    "cryspy.A_functions_base.structure_geometry":
        "cryspy.numerics.crystallography.structure_geometry",
    "cryspy.A_functions_base.structure_scene": "cryspy.numerics.crystallography.structure_scene",
    "cryspy.A_functions_base.symmetry_constraints":
        "cryspy.numerics.crystallography.symmetry_constraints",
    "cryspy.A_functions_base.symmetry_elements":
        "cryspy.numerics.crystallography.symmetry_elements",
    "cryspy.A_functions_base.texture_spherical_harmonics":
        "cryspy.numerics.profiles.texture_spherical_harmonics",
    "cryspy.A_functions_base.twin_domains": "cryspy.numerics.crystallography.twin_domains",
    "cryspy.A_functions_base.unit_cell": "cryspy.numerics.crystallography.unit_cell",
    "cryspy.B_parent_classes.attributes": "cryspy.cif.base.attributes",
    "cryspy.B_parent_classes.cif_attributes": "cryspy.cif.base.cif_attributes",
    "cryspy.B_parent_classes.cl_1_item": "cryspy.cif.base.itemn",
    "cryspy.B_parent_classes.cl_2_loop": "cryspy.cif.base.loopn",
    "cryspy.B_parent_classes.cl_3_data": "cryspy.cif.base.datan",
    "cryspy.B_parent_classes.cl_3_hkl_cell": "cryspy.cif.base.hkl_cell",
    "cryspy.B_parent_classes.cl_4_global": "cryspy.cif.base.globaln",
    "cryspy.B_parent_classes.parameter_paths": "cryspy.cif.base.parameter_paths",
    "cryspy.B_parent_classes.preocedures": "cryspy.cif.base.datan",
    "cryspy.C_item_loop_classes.background_points": "cryspy.cif.categories.background_points",
    "cryspy.C_item_loop_classes.cl_1_atom_electron_configuration":
        "cryspy.cif.categories.atom_electron_configuration",
    "cryspy.C_item_loop_classes.cl_1_atom_local_axes": "cryspy.cif.categories.atom_local_axes",
    "cryspy.C_item_loop_classes.cl_1_atom_rho_multipole":
        "cryspy.cif.categories.atom_rho_multipole",
    "cryspy.C_item_loop_classes.cl_1_atom_site": "cryspy.cif.categories.atom_site",
    "cryspy.C_item_loop_classes.cl_1_atom_site_aniso": "cryspy.cif.categories.atom_site_aniso",
    "cryspy.C_item_loop_classes.cl_1_atom_site_exchange":
        "cryspy.cif.categories.atom_site_exchange",
    "cryspy.C_item_loop_classes.cl_1_atom_site_fourier_wave_vector":
        "cryspy.cif.categories.atom_site_fourier_wave_vector",
    "cryspy.C_item_loop_classes.cl_1_atom_site_moment": "cryspy.cif.categories.atom_site_moment",
    "cryspy.C_item_loop_classes.cl_1_atom_site_moment_fourier":
        "cryspy.cif.categories.atom_site_moment_fourier",
    "cryspy.C_item_loop_classes.cl_1_atom_site_susceptibility":
        "cryspy.cif.categories.atom_site_susceptibility",
    "cryspy.C_item_loop_classes.cl_1_atom_type": "cryspy.cif.categories.atom_type",
    "cryspy.C_item_loop_classes.cl_1_atom_type_scat": "cryspy.cif.categories.atom_type_scat",
    "cryspy.C_item_loop_classes.cl_1_cell": "cryspy.cif.categories.cell",
    "cryspy.C_item_loop_classes.cl_1_cell_wave_vector": "cryspy.cif.categories.cell_wave_vector",
    "cryspy.C_item_loop_classes.cl_1_channel_ani": "cryspy.cif.categories.channel_ani",
    "cryspy.C_item_loop_classes.cl_1_channel_col": "cryspy.cif.categories.channel_col",
    "cryspy.C_item_loop_classes.cl_1_chi2": "cryspy.cif.categories.chi2",
    "cryspy.C_item_loop_classes.cl_1_constraint": "cryspy.cif.categories.constraint",
    "cryspy.C_item_loop_classes.cl_1_diffrn_radiation": "cryspy.cif.categories.diffrn_radiation",
    "cryspy.C_item_loop_classes.cl_1_diffrn_refln": "cryspy.cif.categories.diffrn_refln",
    "cryspy.C_item_loop_classes.cl_1_exclude": "cryspy.cif.categories.exclude",
    "cryspy.C_item_loop_classes.cl_1_exptl_absorpt": "cryspy.cif.categories.exptl_absorpt",
    "cryspy.C_item_loop_classes.cl_1_extinction": "cryspy.cif.categories.extinction",
    "cryspy.C_item_loop_classes.cl_1_geom": "cryspy.cif.categories.geom",
    "cryspy.C_item_loop_classes.cl_1_inversed_hessian": "cryspy.cif.categories.inversed_hessian",
    "cryspy.C_item_loop_classes.cl_1_jana_twin": "cryspy.cif.categories.jana_twin",
    "cryspy.C_item_loop_classes.cl_1_magnetic_broadening":
        "cryspy.cif.categories.magnetic_broadening",
    "cryspy.C_item_loop_classes.cl_1_magnetic_domain": "cryspy.cif.categories.magnetic_domain",
    "cryspy.C_item_loop_classes.cl_1_mem_parameters": "cryspy.cif.categories.mem_parameters",
    "cryspy.C_item_loop_classes.cl_1_parent_space_group":
        "cryspy.cif.categories.parent_space_group",
    "cryspy.C_item_loop_classes.cl_1_pd2d_background": "cryspy.cif.categories.pd2d_background",
    "cryspy.C_item_loop_classes.cl_1_pd2d_instr_reflex_asymmetry":
        "cryspy.cif.categories.pd2d_instr_reflex_asymmetry",
    "cryspy.C_item_loop_classes.cl_1_pd2d_instr_resolution":
        "cryspy.cif.categories.pd2d_instr_resolution",
    "cryspy.C_item_loop_classes.cl_1_pd2d_meas": "cryspy.cif.categories.pd2d_meas",
    "cryspy.C_item_loop_classes.cl_1_pd2d_peak": "cryspy.cif.categories.pd2d_peak",
    "cryspy.C_item_loop_classes.cl_1_pd2d_proc": "cryspy.cif.categories.pd2d_proc",
    "cryspy.C_item_loop_classes.cl_1_pd_background": "cryspy.cif.categories.pd_background",
    "cryspy.C_item_loop_classes.cl_1_pd_instr_axial_divergence":
        "cryspy.cif.categories.pd_instr_axial_divergence",
    "cryspy.C_item_loop_classes.cl_1_pd_instr_reflex_asymmetry":
        "cryspy.cif.categories.pd_instr_reflex_asymmetry",
    "cryspy.C_item_loop_classes.cl_1_pd_instr_resolution":
        "cryspy.cif.categories.pd_instr_resolution",
    "cryspy.C_item_loop_classes.cl_1_pd_meas": "cryspy.cif.categories.pd_meas",
    "cryspy.C_item_loop_classes.cl_1_pd_peak": "cryspy.cif.categories.pd_peak",
    "cryspy.C_item_loop_classes.cl_1_pd_peak_magnetic_k":
        "cryspy.cif.categories.pd_peak_magnetic_k",
    "cryspy.C_item_loop_classes.cl_1_pd_proc": "cryspy.cif.categories.pd_proc",
    "cryspy.C_item_loop_classes.cl_1_phase": "cryspy.cif.categories.phase",
    "cryspy.C_item_loop_classes.cl_1_range": "cryspy.cif.categories.range",
    "cryspy.C_item_loop_classes.cl_1_refine_ls": "cryspy.cif.categories.refine_ls",
    "cryspy.C_item_loop_classes.cl_1_refln": "cryspy.cif.categories.refln",
    "cryspy.C_item_loop_classes.cl_1_refln_susceptibility":
        "cryspy.cif.categories.refln_susceptibility",
    "cryspy.C_item_loop_classes.cl_1_report_md": "cryspy.cif.categories.report_md",
    "cryspy.C_item_loop_classes.cl_1_restr": "cryspy.cif.categories.restr",
    "cryspy.C_item_loop_classes.cl_1_setup": "cryspy.cif.categories.setup",
    "cryspy.C_item_loop_classes.cl_1_space_group_symop": "cryspy.cif.categories.space_group_symop",
    "cryspy.C_item_loop_classes.cl_1_space_group_symop_magn_centering":
        "cryspy.cif.categories.space_group_symop_magn_centering",
    "cryspy.C_item_loop_classes.cl_1_space_group_symop_magn_ssg_centering":
        "cryspy.cif.categories.space_group_symop_magn_ssg_centering",
    "cryspy.C_item_loop_classes.cl_1_space_group_symop_magn_ssg_operation":
        "cryspy.cif.categories.space_group_symop_magn_ssg_operation",
    "cryspy.C_item_loop_classes.cl_1_space_group_wyckoff":
        "cryspy.cif.categories.space_group_wyckoff",
    "cryspy.C_item_loop_classes.cl_1_stacking_fault": "cryspy.cif.categories.stacking_fault",
    "cryspy.C_item_loop_classes.cl_1_texture": "cryspy.cif.categories.texture",
    "cryspy.C_item_loop_classes.cl_1_texture_sh": "cryspy.cif.categories.texture_sh",
    "cryspy.C_item_loop_classes.cl_1_tof_background": "cryspy.cif.categories.tof_background",
    "cryspy.C_item_loop_classes.cl_1_tof_background_by_points":
        "cryspy.cif.categories.tof_background_by_points",
    "cryspy.C_item_loop_classes.cl_1_tof_intensity_incident":
        "cryspy.cif.categories.tof_intensity_incident",
    "cryspy.C_item_loop_classes.cl_1_tof_meas": "cryspy.cif.categories.tof_meas",
    "cryspy.C_item_loop_classes.cl_1_tof_parameters": "cryspy.cif.categories.tof_parameters",
    "cryspy.C_item_loop_classes.cl_1_tof_peak": "cryspy.cif.categories.tof_peak",
    "cryspy.C_item_loop_classes.cl_1_tof_proc": "cryspy.cif.categories.tof_proc",
    "cryspy.C_item_loop_classes.cl_1_tof_profile": "cryspy.cif.categories.tof_profile",
    "cryspy.C_item_loop_classes.cl_2_atom_rho_orbital_radial_slater":
        "cryspy.cif.categories.atom_rho_orbital_radial_slater",
    "cryspy.C_item_loop_classes.cl_2_atom_site_scat": "cryspy.cif.categories.atom_site_scat",
    "cryspy.C_item_loop_classes.cl_2_diffrn_orient_matrix":
        "cryspy.cif.categories.diffrn_orient_matrix",
    "cryspy.C_item_loop_classes.cl_2_section": "cryspy.cif.categories.section",
    "cryspy.C_item_loop_classes.cl_2_space_group": "cryspy.cif.categories.space_group",
    "cryspy.C_item_loop_classes.cl_2_space_group_symop_magn_operation":
        "cryspy.cif.categories.space_group_symop_magn_operation",
    "cryspy.C_item_loop_classes.cl_3_density_point": "cryspy.cif.categories.density_point",
    "cryspy.C_item_loop_classes.intensity_points": "cryspy.cif.categories.intensity_points",
    "cryspy.C_item_loop_classes.measured_intensity": "cryspy.cif.categories.measured_intensity",
    "cryspy.C_item_loop_classes.processed_intensity": "cryspy.cif.categories.processed_intensity",
    "cryspy.C_item_loop_classes.reflex_asymmetry": "cryspy.cif.categories.reflex_asymmetry",
    "cryspy.D_functions_item_loop.debye_waller": "cryspy.cif.functions.debye_waller",
    "cryspy.D_functions_item_loop.function_1_calc_for_magcrystal":
        "cryspy.cif.functions.calc_for_magcrystal",
    "cryspy.D_functions_item_loop.function_1_flip_ratio": "cryspy.cif.functions.flip_ratio",
    "cryspy.D_functions_item_loop.function_1_magnetic_ions": "cryspy.cif.functions.magnetic_ions",
    "cryspy.D_functions_item_loop.function_1_magnetic_k": "cryspy.cif.functions.magnetic_k",
    "cryspy.D_functions_item_loop.function_1_multipoles": "cryspy.cif.functions.multipoles",
    "cryspy.D_functions_item_loop.function_1_report_magnetization_ellipsoid":
        "cryspy.cif.functions.report_magnetization_ellipsoid",
    "cryspy.D_functions_item_loop.function_1_report_powder": "cryspy.cif.functions.report_powder",
    "cryspy.D_functions_item_loop.function_1_section_from_density_point":
        "cryspy.cif.functions.section_from_density_point",
    "cryspy.D_functions_item_loop.function_1_structure_geometry":
        "cryspy.cif.functions.structure_geometry",
    "cryspy.D_functions_item_loop.function_1_view_structure": "cryspy.cif.functions.view_structure",
    "cryspy.E_data_classes.cl_1_crystal": "cryspy.model.crystal",
    "cryspy.E_data_classes.cl_1_crystal_dictionary": "cryspy.model.crystal_dictionary",
    "cryspy.E_data_classes.cl_2_diffrn": "cryspy.model.diffrn",
    "cryspy.E_data_classes.cl_2_pd": "cryspy.model.pd",
    "cryspy.E_data_classes.cl_2_pd2d": "cryspy.model.pd2d",
    "cryspy.E_data_classes.cl_2_tof": "cryspy.model.tof",
    "cryspy.E_data_classes.experiment_classes": "cryspy.model.experiment_classes",
    "cryspy.H_functions_global.cod": "cryspy.io.cod",
    "cryspy.H_functions_global.form_dictionary": "cryspy.io.form_dictionary",
    "cryspy.H_functions_global.fullprof": "cryspy.io.fullprof",
    "cryspy.H_functions_global.fullprof_multi_pattern": "cryspy.io.fullprof_multi_pattern",
    "cryspy.H_functions_global.fullprof_single_crystal": "cryspy.io.fullprof_single_crystal",
    "cryspy.H_functions_global.function_1_cryspy_objects": "cryspy.io.cryspy_objects",
    "cryspy.H_functions_global.powder_experiments": "cryspy.io.powder_experiments",
    "cryspy.procedure_assistant.attributes": "cryspy.assistant.attributes",
    "cryspy.procedure_assistant.constraints": "cryspy.assistant.constraints",
    "cryspy.procedure_assistant.dependencies": "cryspy.assistant.dependencies",
    "cryspy.procedure_assistant.diagnostics": "cryspy.assistant.diagnostics",
    "cryspy.procedure_assistant.documents": "cryspy.assistant.documents",
    "cryspy.procedure_assistant.experiments": "cryspy.assistant.experiments",
    "cryspy.procedure_assistant.help": "cryspy.assistant.help",
    "cryspy.procedure_assistant.history": "cryspy.assistant.history",
    "cryspy.procedure_assistant.items": "cryspy.assistant.items",
    "cryspy.procedure_assistant.knowledge": "cryspy.assistant.knowledge",
    "cryspy.procedure_assistant.menus": "cryspy.assistant.menus",
    "cryspy.procedure_assistant.methods": "cryspy.assistant.methods",
    "cryspy.procedure_assistant.parameters": "cryspy.assistant.parameters",
    "cryspy.procedure_assistant.procedures": "cryspy.assistant.procedures",
    "cryspy.procedure_assistant.proposals": "cryspy.assistant.proposals",
    "cryspy.procedure_assistant.recipes": "cryspy.assistant.recipes",
    "cryspy.procedure_assistant.refinement": "cryspy.assistant.refinement",
    "cryspy.procedure_assistant.requirements": "cryspy.assistant.requirements",
    "cryspy.procedure_assistant.tool_base": "cryspy.assistant.tool_base",
    "cryspy.procedure_assistant.tools": "cryspy.assistant.tools",
    "cryspy.procedure_assistant.tools_documents": "cryspy.assistant.tools_documents",
    "cryspy.procedure_assistant.tools_model": "cryspy.assistant.tools_model",
    "cryspy.procedure_mempy.mempy": "cryspy.mem.mempy",
    "cryspy.procedure_mempy.mempy_by_dictionary": "cryspy.mem.by_dictionary",
    "cryspy.procedure_mempy.mempy_den_file": "cryspy.mem.den_file",
    "cryspy.procedure_rhochi.rhochi": "cryspy.refinement.rhochi",
    "cryspy.procedure_rhochi.rhochi_absorption": "cryspy.refinement.absorption",
    "cryspy.procedure_rhochi.rhochi_by_dictionary": "cryspy.refinement.by_dictionary",
    "cryspy.procedure_rhochi.rhochi_diffrn": "cryspy.refinement.experiments.diffrn",
    "cryspy.procedure_rhochi.rhochi_magnetic_broadening": "cryspy.refinement.magnetic_broadening",
    "cryspy.procedure_rhochi.rhochi_magnetic_irreps": "cryspy.refinement.magnetic_irreps",
    "cryspy.procedure_rhochi.rhochi_parameters": "cryspy.refinement.stages.chi_sq",
    "cryspy.procedure_rhochi.rhochi_pd": "cryspy.refinement.experiments.pd",
    "cryspy.procedure_rhochi.rhochi_pd2d": "cryspy.refinement.experiments.pd2d",
    "cryspy.procedure_rhochi.rhochi_pd_matching": "cryspy.refinement.experiments.pd_matching",
    "cryspy.procedure_rhochi.rhochi_powder_indexing": "cryspy.refinement.powder_indexing",
    "cryspy.procedure_rhochi.rhochi_powder_phase": "cryspy.refinement.stages.phase",
    "cryspy.procedure_rhochi.rhochi_powder_profile": "cryspy.refinement.stages.profile",
    "cryspy.procedure_rhochi.rhochi_stacking_fault": "cryspy.refinement.stacking_fault",
    "cryspy.procedure_rhochi.rhochi_texture": "cryspy.refinement.texture",
    "cryspy.procedure_rhochi.rhochi_tof": "cryspy.refinement.experiments.tof",
    "cryspy.procedure_simulation.simulation": "cryspy.simulation.simulation",
}

# old package -> new package (None: its modules went to several packages)
D_OLD_PACKAGE = {
    "cryspy.A_functions_base": None,
    "cryspy.B_parent_classes": 'cryspy.cif.base',
    "cryspy.C_item_loop_classes": 'cryspy.cif.categories',
    "cryspy.D_functions_item_loop": 'cryspy.cif.functions',
    "cryspy.E_data_classes": 'cryspy.model',
    "cryspy.F_functions_data": None,
    "cryspy.H_functions_global": 'cryspy.io',
    "cryspy.procedure_assistant": 'cryspy.assistant',
    "cryspy.procedure_mempy": 'cryspy.mem',
    "cryspy.procedure_rhochi": 'cryspy.refinement',
    "cryspy.procedure_simulation": 'cryspy.simulation',
}

REMOVAL = "CrysPy 0.23"
# stacklevel=2 names the line of the import: warnings.warn skips the frames
# of the import machinery (importlib._bootstrap) by itself


class OldPathFinder(importlib.abc.MetaPathFinder, importlib.abc.Loader):
    """Finder and loader of the old module paths of CrysPy."""

    def find_spec(self, fullname, path=None, target=None):
        if fullname in D_OLD_MODULE:
            return importlib.machinery.ModuleSpec(fullname, self)
        if fullname in D_OLD_PACKAGE:
            return importlib.machinery.ModuleSpec(fullname, self, is_package=True)
        return None

    def create_module(self, spec):
        name = spec.name
        if name in D_OLD_MODULE:
            new_name = D_OLD_MODULE[name]
            warnings.warn(f"The module {name} is deprecated and is removed in {REMOVAL}: "
                          f"import {new_name}.", DeprecationWarning, stacklevel=2)
            module = importlib.import_module(new_name)
            # the import machinery sets __spec__ of the module it gets
            self.d_spec = getattr(self, "d_spec", {})
            self.d_spec[name] = module.__spec__
            return module
        new_name = D_OLD_PACKAGE[name]
        where = new_name if new_name is not None else "the subpackages of cryspy.numerics"
        warnings.warn(f"The package {name} is deprecated and is removed in {REMOVAL}: "
                      f"its modules are in {where}.", DeprecationWarning,
                      stacklevel=2)
        package = types.ModuleType(name, f"Deprecated: the modules of {name} are in {where}.")
        package.__path__ = []
        package.__getattr__ = lambda attribute: take_old_submodule(name, attribute)
        return package

    def exec_module(self, module):
        d_spec = getattr(self, "d_spec", {})
        if module.__spec__ is not None and module.__spec__.name in d_spec:
            module.__spec__ = d_spec.pop(module.__spec__.name)


def take_old_submodule(package: str, attribute: str):
    """Attribute of an old package: its old module of this name."""
    name = f"{package}.{attribute}"
    if name in D_OLD_MODULE:
        return importlib.import_module(name)
    raise AttributeError(f"module '{package}' has no attribute '{attribute}'")


def install():
    """Put the finder of the old paths in sys.meta_path (once)."""
    if not any(isinstance(finder, OldPathFinder) for finder in sys.meta_path):
        sys.meta_path.insert(0, OldPathFinder())
