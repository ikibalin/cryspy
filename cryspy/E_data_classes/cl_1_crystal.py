"""Description of Crystal class."""

__author__ = "ikibalin"
__version__ = "2020_08_19"
import dataclasses
import logging
import warnings
from typing import NoReturn

import numpy

from cryspy.A_functions_base.magnetic_k_symmetry import (
    calc_supercell_magnetic_space_group,
    form_operation_xyz,
    form_symmform_constraint,
    snap_k_vector,
)
from cryspy.A_functions_base.matrix_operations import (
    calc_m_v,
)
from cryspy.A_functions_base.structure_factor import (
    calc_f_m_perp_ordered_by_dictionary,
    calc_f_nucl_by_dictionary,
    calc_sft_ccs_by_dictionary,
)
from cryspy.A_functions_base.structure_geometry import calc_restraint_difference
from cryspy.A_functions_base.structure_scene import (
    calc_atoms_in_unit_cell,
    calc_flags_non_positive_definite,
    calc_structure_scene,
    calc_tensors_xyz_by_symmetry,
    calc_xyz_by_fract,
)
from cryspy.A_functions_base.symmetry_elements import (
    calc_full_mag_elems,
)
from cryspy.A_functions_base.unit_cell import (
    calc_m_m_by_unit_cell_parameters,
    calc_reciprocal_by_unit_cell_parameters,
)
from cryspy.B_parent_classes.cl_3_data import DataN
from cryspy.C_item_loop_classes.cl_1_atom_electron_configuration import (
    AtomElectronConfigurationL,
)
from cryspy.C_item_loop_classes.cl_1_atom_local_axes import AtomLocalAxesL
from cryspy.C_item_loop_classes.cl_1_atom_rho_multipole import (
    AtomRhoMultipoleL,
)
from cryspy.C_item_loop_classes.cl_1_atom_site import AtomSite, AtomSiteL
from cryspy.C_item_loop_classes.cl_1_atom_site_aniso import AtomSiteAnisoL
from cryspy.C_item_loop_classes.cl_1_atom_site_exchange import (
    AtomSiteExchangeL,
)
from cryspy.C_item_loop_classes.cl_1_atom_site_fourier_wave_vector import (
    AtomSiteFourierWaveVectorL,
)
from cryspy.C_item_loop_classes.cl_1_atom_site_moment import (
    AtomSiteMoment,
    AtomSiteMomentL,
)
from cryspy.C_item_loop_classes.cl_1_atom_site_moment_fourier import (
    AtomSiteMomentFourierL,
)
from cryspy.C_item_loop_classes.cl_1_atom_site_susceptibility import (
    AtomSiteSusceptibilityL,
)
from cryspy.C_item_loop_classes.cl_1_atom_type import AtomTypeL
from cryspy.C_item_loop_classes.cl_1_atom_type_scat import AtomTypeScatL
from cryspy.C_item_loop_classes.cl_1_cell import Cell
from cryspy.C_item_loop_classes.cl_1_cell_wave_vector import CellWaveVectorL
from cryspy.C_item_loop_classes.cl_1_geom import (
    GeomAngleL,
    GeomBondL,
    GeomHbondL,
    GeomTorsionL,
)
from cryspy.C_item_loop_classes.cl_1_parent_space_group import ParentSpaceGroup
from cryspy.C_item_loop_classes.cl_1_refln import ReflnL
from cryspy.C_item_loop_classes.cl_1_refln_susceptibility import (
    ReflnSusceptibilityL,
)
from cryspy.C_item_loop_classes.cl_1_restr import (
    RestrAngleL,
    RestrDistanceL,
    RestrTorsionL,
    RestrWeight,
)
from cryspy.C_item_loop_classes.cl_1_space_group_symop_magn_centering import (
    SpaceGroupSymopMagnCenteringL,
)
from cryspy.C_item_loop_classes.cl_1_space_group_symop_magn_ssg_centering import (
    SpaceGroupSymopMagnSsgCenteringL,
)
from cryspy.C_item_loop_classes.cl_1_space_group_symop_magn_ssg_operation import (
    SpaceGroupSymopMagnSsgOperationL,
)
from cryspy.C_item_loop_classes.cl_2_atom_site_scat import AtomSiteScatL
from cryspy.C_item_loop_classes.cl_2_space_group import SpaceGroup
from cryspy.C_item_loop_classes.cl_2_space_group_symop_magn_operation import (
    SpaceGroupSymopMagnOperationL,
)
from cryspy.D_functions_item_loop.function_1_magnetic_k import (
    add_magnetic_scattering,
    calc_magnetic_domain_matrices,
    calc_magnetic_domain_operations,
    calc_site_symmform,
    convert_magnetic_space_group,
    form_fourier_items,
    form_irrep_name,
    form_magnetic_domain_operations,
    form_parent_space_group,
    form_start_fourier,
    form_superspace_by_irrep,
    form_superspace_items,
    format_symmform,
    report_irreps,
    report_magnetic_models,
    report_moment_modulation,
    split_atoms,
    split_labels,
    take_atom_positions,
    take_irrep_numbers,
    take_k_group,
    take_magnetic_models,
    take_model_candidates,
    take_number_of_irreps,
    take_parent_space_group,
)
from cryspy.D_functions_item_loop.function_1_multipoles import add_multipole_form_factor
from cryspy.D_functions_item_loop.function_1_report_magnetization_ellipsoid import (
    magnetization_ellipsoid_by_u_ij,
    report_main_axes_of_magnetization_ellipsoids,
)
from cryspy.D_functions_item_loop.function_1_structure_geometry import (
    GEOMETRY_KINDS,
    RESTRAINT_CLASSES,
    GeometryInput,
    calc_bonds_and_angles,
    calc_geometry,
    calc_restraint_item_value,
    find_hbonds,
    form_chain_cif,
    form_geometry_loops,
    form_restraint_item,
    report_bonds_and_angles,
    report_chain,
    report_hbonds,
    report_restraints,
    take_restraint_arrays,
)
from cryspy.D_functions_item_loop.function_1_view_structure import (
    ATOM_DISPLAY_ADP,
    ATOM_DISPLAY_SUSCEPTIBILITY,
    StructureViewSettings,
    ipywidgets,
    make_settings_widgets,
    make_structure_view,
    make_structure_view_html,
    take_element,
)
from cryspy.E_data_classes.cl_1_crystal_dictionary import (
    calc_sc_v_unit_cell_parameters,  # noqa: F401 (kept importable from here)
    form_crystal_dictionary,
    save_crystal_multipole_density_to_den,
    save_crystal_multipole_magnetization_density_to_den,
    take_crystal_parameters_from_dictionary,
)
from cryspy.exceptions import CrysPyError

logger = logging.getLogger(__name__)

na = numpy.newaxis


# the Fourier components added with moment 0: why the satellites stay without intensity
ZERO_MOMENTS = ("zero: the satellites of this k have no intensity and a refinement cannot move zero "
                "components (no gradient); give moment (μB) or a start value (set_parameter) before "
                "refining")


class Crystal(DataN):
    """The block ‘Crystal’ describes the crystal structure.

    - The atom_site loop provides the positions of atoms within the unit cell.
    - The cell defines the unit cell.

    The space group can be specified using:
    - space_group for crystal structures.
    - space_group_symop_magn_operation and space_group_symop_magn_centering for magnetic structures (MCIF format).

    The atom_site_susceptibility loop describes the paramagnetic properties of the crystal and can be defined in both
    nuclear and magnetic space groups.

    The atom_site_moment loop describes the ordered magnetic moments of the crystal and is only required if the magnetic
    space group (MCIF format) is defined.

    To define the magnetic form factor in the dipolar approximation, use the atom_site_scat loop.

    A magnetic structure with a propagation vector k is given as in msCIF
    (Bilbao MAGNDATA, Jana2006): the cell_wave_vector loop (k), the magnetic
    superspace group (space_group_symop_magn_ssg_operation and
    space_group_symop_magn_ssg_centering loops), the atom_site_moment_fourier
    loop (cos and sin components of the moments with their symmforms) and,
    optionally, parent_space_group. The superspace group replaces
    space_group: one set of symmetry elements describes the nuclear and the
    magnetic structure together. A magnetic space group with atom_site_moment
    is the special case k = 0 (see convert_to_superspace).

    The anisotropic magnetic form factor can be defined using the multipole model.
     In this case, use the atom_rho_multipole loop and the atom_local_axes loop.
     The latter is necessary to define the local coordinate system in which the multipole functions are defined.

    Please note that the programme currently does not check the symmetry constraint on multipole parameters. Therefore,
    the user should verify this themselves.
    """

    CLASSES_MANDATORY = (
        Cell,
        AtomSiteL,
    )
    CLASSES_OPTIONAL = (
        SpaceGroup,
        AtomTypeL,
        AtomSiteAnisoL,
        AtomSiteSusceptibilityL,
        AtomSiteExchangeL,
        AtomSiteScatL,
        AtomTypeScatL,
        AtomLocalAxesL,
        AtomElectronConfigurationL,
        AtomSiteMomentL,
        SpaceGroupSymopMagnOperationL,
        SpaceGroupSymopMagnCenteringL,
        AtomRhoMultipoleL,
        CellWaveVectorL,
        AtomSiteMomentFourierL,
        AtomSiteFourierWaveVectorL,
        SpaceGroupSymopMagnSsgOperationL,
        SpaceGroupSymopMagnSsgCenteringL,
        ParentSpaceGroup,
        GeomBondL,
        GeomAngleL,
        GeomTorsionL,
        GeomHbondL,
        RestrDistanceL,
        RestrAngleL,
        RestrTorsionL,
        RestrWeight,
    )

    CLASSES = CLASSES_MANDATORY + CLASSES_OPTIONAL

    PREFIX = "crystal"

    # default values for the parameters
    D_DEFAULT = {}

    def __init__(self, data_name=None, **kwargs) -> NoReturn:
        super().__init__()

        self.__dict__["items"] = []
        self.__dict__["data_name"] = data_name

        for key, attr in self.D_DEFAULT.items():
            setattr(self, key, attr)
        for key, attr in kwargs.items():
            setattr(self, key, attr)

    def form_object(self) -> NoReturn:
        """Redefined method of DataN."""
        self.apply_constraints()

    def apply_constraints(self) -> NoReturn:
        """
        Symmetry constraints on parameters.

        Returns
        -------
        NoReturn
            DESCRIPTION.

        """
        self.apply_fourier_constraints()
        if self.is_attribute("space_group"):
            space_group = self.space_group
            space_group_wyckoff = space_group.space_group_wyckoff

            cell = self.cell
            cell.type_cell = space_group.bravais_type
            cell.it_coordinate_system_code = (
                space_group.it_coordinate_system_code
            )
            cell.apply_constraints()

            atom_site = self.atom_site
            atom_site.apply_constraints(space_group_wyckoff)

            if self.is_attribute("atom_site_aniso"):
                atom_site_aniso = self.atom_site_aniso
                atom_site_aniso.apply_space_group_constraint(
                    atom_site, space_group
                )

            if self.is_attribute("atom_site_susceptibility"):
                atom_site_susceptibility = self.atom_site_susceptibility
                atom_site_susceptibility.apply_chi_iso_constraint(cell)
                atom_site_susceptibility.apply_space_group_constraint(
                    atom_site, space_group, cell
                )
            if self.is_attribute("atom_site_exchange"):
                atom_site_exchange = self.atom_site_exchange
                atom_site_exchange.apply_j_iso_constraint()
                atom_site_exchange.apply_space_group_constraint(
                    atom_site, space_group, cell
                )

    def apply_fourier_constraints(self):
        """Mark the Fourier components of the moments fixed by the symmetry
        of the superspace group (symmform 0 or a symbol defined by another
        component of the atom) as constrained, so that they are not marked
        for refinement (as fract_x of a special position)."""
        if not self.is_attribute("atom_site_moment_fourier"):
            return
        l_item = self.atom_site_moment_fourier.items
        l_symmform = [getattr(item, f"{part}_symmform") if item.is_attribute(f"{part}_symmform") else None
                      for part in ("cos", "sin") for item in l_item]
        l_label = [str(item.atom_site_label) for item in l_item]
        scope = numpy.array([l_label.index(label) for label in l_label] * 2, dtype=int)
        flag_free = form_symmform_constraint(l_symmform, scope)[1]
        for i_part, part in enumerate(("cos", "sin")):
            for i_item, item in enumerate(l_item):
                flag_fixed = not bool(flag_free[i_part * len(l_item) + i_item])
                setattr(item, f"{part}_constraint", flag_fixed)
                if flag_fixed:
                    setattr(item, f"{part}_refinement", False)

    def calc_b_iso_beta(self):
        """
        Calculate b_iso and beta_ij based on atom_site and atom_sites.

        For each atom defined in atom_site.
        """
        a_s = self.atom_site
        try:
            a_s_a = self.atom_site_aniso
        except AttributeError:
            a_s_a = None
        l_b_iso, l_beta = [], []
        coeff = float(8.0 * numpy.pi**2)
        cell = self.cell
        for item_a_s in a_s.items:
            label_atom = item_a_s.label
            adp_type = item_a_s.get_adp_type()
            b_iso = 0.0
            beta = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
            if adp_type == "Uiso":
                u_iso = float(item_a_s.u_iso_or_equiv)
                b_iso = float(8.0 * numpy.pi**2 * u_iso)
            elif adp_type == "Biso":
                b_iso = float(item_a_s.b_iso_or_equiv)
            elif adp_type == "Uovl":
                # FIXME: correct it
                u_iso = float(item_a_s.u_iso_or_equiv)
                b_iso = coeff * u_iso
            elif adp_type == "Umpe":
                # FIXME: correct it
                u_iso = float(item_a_s.u_iso_or_equiv)
                b_iso = float(8.0 * numpy.pi**2 * u_iso)
            elif adp_type == "Uani":
                item_a_s_a = a_s_a[label_atom]
                beta = item_a_s_a.calc_beta(cell)
            elif adp_type == "Bovl":
                # FIXME: correct it
                b_iso = float(item_a_s.b_iso_or_equiv)
            elif adp_type == "Bani":
                item_a_s_a = a_s_a[label_atom]
                beta = (
                    float(item_a_s_a.b_11),
                    float(item_a_s_a.b_22),
                    float(item_a_s_a.b_33),
                    float(item_a_s_a.b_12),
                    float(item_a_s_a.b_13),
                    float(item_a_s_a.b_23),
                )
            l_b_iso.append(b_iso)
            l_beta.append(beta)
        np_b_iso = numpy.array(l_b_iso, dtype=float)
        np_beta = numpy.array(l_beta, dtype=float)
        return np_b_iso, np_beta

    def calc_f_nucl(self, index_hkl):
        dict_crystal = self.get_dictionary()
        dict_in_out = {"index_hkl": index_hkl}
        f_nucl, dder = calc_f_nucl_by_dictionary(
            dict_crystal, dict_in_out, flag_use_precalculated_data=False
        )
        return f_nucl

    def calc_f_mag(
        self,
        index_hkl,
        magnetic_field_ccs: numpy.ndarray = None,
    ):
        if magnetic_field_ccs is None:
            magnetic_field_ccs = numpy.zeros(3, dtype=float)
        flag_use_precalculated_data = False
        dict_crystal = self.get_dictionary()
        dict_crystal_keys = dict_crystal.keys()
        dict_in_out = {"index_hkl": index_hkl, "flag_only_orbital": False}

        f_mag = numpy.zeros(index_hkl.shape, dtype=numpy.complex128)
        if "atom_para_index" in dict_crystal_keys:
            sft_ccs = calc_sft_ccs_by_dictionary(
                dict_crystal,
                dict_in_out,
                flag_use_precalculated_data=flag_use_precalculated_data,
            )[0]
            f_mag_para = calc_m_v(
                sft_ccs, magnetic_field_ccs, flag_m=False, flag_v=False
            )[0]
            f_mag += f_mag_para
        if "atom_ordered_index" in dict_crystal_keys:
            calc_f_m_perp_ordered_by_dictionary(
                dict_crystal,
                dict_in_out,
                flag_use_precalculated_data=flag_use_precalculated_data,
            )
            if "f_m_o" in dict_in_out.keys():
                f_m_o = dict_in_out["f_m_o"]
                f_mag += f_m_o
        return f_mag

    def calc_refln(self, index_hkl, flag_internal: bool = True):
        """
        Calculate Refln cryspy object where nuclear structure factor is stored.

        Keyword Arguments:
        -----------------
            h, k, l: 1D numpy array of Miller indexes
            flag_internal: a flag to calculate or to use internal objects.
                           It should be True if user call the function.
                           It's True by default.

        Output:
        -------
            refln: object cryspy.Refln

        Example:
        -------
            >>> import numpy as np
            >>> h, k, l = np.array([1,2],dtype=int), np.array([1,0],dtype=int),
                          np.array([1,0],dtype=int)
            >>> refln = crystal.calc_refln(h, k, l)
            >>> print(refln.to_cif())
        """

        f_nucl = self.calc_f_nucl(index_hkl)
        res = ReflnL(loop_name=self.data_name)
        res.numpy_index_h = index_hkl[0]
        res.numpy_index_k = index_hkl[1]
        res.numpy_index_l = index_hkl[2]
        res.numpy_f_calc = f_nucl
        if flag_internal:
            res.numpy_to_items()
        return res

    def calc_structure_factor_tensor_ccs(
        self,
        index_hkl,
        flag_only_orbital: bool = False,
        dict_in_out: dict = None,
    ):
        """Calculate structure factor tensor in CCS coordinate (X||a*, Z||c)."""

        dict_crystal = self.get_dictionary()
        if dict_in_out is None:
            dict_in_out = {
                "index_hkl": index_hkl,
                "flag_only_orbital": flag_only_orbital,
            }
        else:
            dict_in_out["index_hkl"] = index_hkl
            dict_in_out["flag_only_orbital"] = flag_only_orbital

        sft_ccs, dder = calc_sft_ccs_by_dictionary(
            dict_crystal, dict_in_out, flag_use_precalculated_data=False
        )
        return sft_ccs, dder

    def calc_refln_susceptibility(
        self,
        index_hkl,
        flag_internal: bool = True,
        flag_only_orbital: bool = False,
    ):
        """
        Calculate susceptibility tensor and moment tensor.

        They are given in Cartesian orthogonal system (x||a*, z||c).

        Keyword Arguments:
        -----------------
            h, k, l: 1D numpy array of Miller indexes

        Output:
        -------
            ReflnSusceptibilityL object of cryspy

        Example:
        -------
            >>> import numpy as np
            >>> h, k, l = np.array([1,2],dtype=int), np.array([1,0],dtype=int),
                          np.array([1,0],dtype=int)
            >>> refln_suscept = crystal.calc_refln_susceptibility(h, k, l)
        """

        sft_ccs, dder = self.calc_structure_factor_tensor_ccs(
            index_hkl, flag_only_orbital=flag_only_orbital
        )

        res = ReflnSusceptibilityL(loop_name=self.data_name)
        res.numpy_index_h = index_hkl[0, :]
        res.numpy_index_k = index_hkl[1, :]
        res.numpy_index_l = index_hkl[2, :]
        res.numpy_chi_11_calc = sft_ccs[0, :]
        res.numpy_chi_12_calc = sft_ccs[1, :]
        res.numpy_chi_13_calc = sft_ccs[2, :]
        res.numpy_chi_21_calc = sft_ccs[3, :]
        res.numpy_chi_22_calc = sft_ccs[4, :]
        res.numpy_chi_23_calc = sft_ccs[5, :]
        res.numpy_chi_31_calc = sft_ccs[6, :]
        res.numpy_chi_32_calc = sft_ccs[7, :]
        res.numpy_chi_33_calc = sft_ccs[8, :]
        if flag_internal:
            res.numpy_to_items()
        return res

    def calc_hkl(self, sthol_min: float = 0.0, sthovl_max: float = 1.0):
        """
        Calculate hkl and multiplicity taking into account the symmetry
        constraints.

        Parameters
        ----------
        sthol_min : float
            minimal sin(theta)/wavelength in inversed angstrems.
        sthovl_max : float
            maximal sin(theta)/wavelength in inversed angstrems.

        Returns
        -------
        h, k, l, mult : numpy.array[float]
            The Miller indeces: h, k, l, and its multiplicity: mult.

        """
        cell = self.cell
        space_group = self.space_group
        res = cell.calc_hkl(space_group, sthol_min, sthovl_max)
        return res

    def calc_hkl_in_range(
        self, sthol_min: float = 0.0, sthovl_max: float = 1.0
    ):
        """
        Give hkl without taking symmetry into account.

        Parameters
        ----------
        sthol_min : float
            DESCRIPTION.
        sthovl_max : float
            DESCRIPTION.

        Returns
        -------
        res : TYPE
            DESCRIPTION.

        """
        cell = self.cell
        res = cell.calc_hkl_in_range(sthol_min, sthovl_max)
        return res

    def calc_magnetization_ellipsoid(self):
        """
        Magnetization ellipsoids.

        The same coordinate system as U_ij (anisotropic Debye-Waller factor)

        Negtive eigenvalues of ellipsoid are replaced by positive.
        """
        try:
            cell = self.cell
            a_s_m_a = self.atom_site_susceptibility
        except AttributeError:
            return []

        l_res = []
        for item in a_s_m_a.items:
            chi_as_u_loc = magnetization_ellipsoid_by_u_ij(cell, item)
            l_res.append(chi_as_u_loc)
        return l_res

    def calc_main_axes_of_magnetization_ellipsoids(self):
        """Susceptibility along the main axes of magnetization ellipsoid.

        Output
        ------
            - l_moments is main axes of ellipsoid in mu_B/T for each atom
            - l_moments_sigma is sigmas for main axes of ellipsoid for each
              atom
            - l_rot_matrix is directions for moments
                for moments[0] direction is rot_matrix[:, 0]
                for moments[1] direction is rot_matrix[:, 1]
                for moments[2] direction is rot_matrix[:, 2]

        The main axes are given in Cartezian coordinate system (x||a*, z||c).
        """
        ll_moments = []
        ll_directions = []
        try:
            cell = self.cell
            a_s_s = self.atom_site_susceptibility
        except AttributeError:
            return ll_moments, ll_directions

        l_moments, l_moments_sigma, l_rot_matrix = (
            a_s_s.calc_main_axes_of_magnetization_ellipsoid(cell)
        )
        return l_moments, l_moments_sigma, l_rot_matrix

    def report_main_axes_of_magnetization_ellipsoids(self):
        """
        Report about main axes of magnetization ellipsoids.

        Make a report about magnetization ellipsoids in string format.
        Calculations are performed by
        get_main_axes_of_magnetization_ellipsoids method
        and calc_magnetization_ellipsoid method of the crystal object.
        """
        # crystal is defined object of cryspy library;
        # type(crystal) is Crystal
        if self.is_attribute("atom_site_susceptibility"):
            a_s_m_a = self.atom_site_susceptibility
        else:
            return ""

        cell = self.cell
        s_out = report_main_axes_of_magnetization_ellipsoids(cell, a_s_m_a)

        return s_out

    def calc_magnetic_moments_with_field_loc(self, field_abc):
        """Orientation of magetic moment for atoms at applied magnetic field.

        The input magnetic field should be given in normalized unit cell
        (a/|a|, b/|b|, c/|c|)
        The output magnetic moment are given in normalized unit cell
        (a/|a|, b/|b|, c/|c|)

        Output
        ------
        l_lab_out - label of atoms
        l_xyz_out - position of atoms
        l_moment_out - moment of atoms

        """
        np_field = numpy.array(field_abc, dtype=float)

        try:
            spgr = (
                self.space_group
            )  # FIXME: it should be also the case of magnetic space group
            cell = self.cell
            a_s = self.atom_site
            a_s_m_a = self.atom_site_susceptibility
        except AttributeError:
            return None

        m_m_norm = cell.m_m_norm
        np_field_xyz = numpy.matmul(m_m_norm, np_field)
        norm_field = numpy.sqrt(numpy.square(np_field_xyz).sum())
        if norm_field == 0.0:
            norm_field = 1.0
        np_field = np_field / norm_field
        l_lab_out, l_xyz_out, l_moment_out = [], [], []

        m_mt_norm_m_norm_field = numpy.matmul(
            numpy.matmul(m_m_norm.transpose(), m_m_norm), np_field
        )

        as_p1 = []
        asm_p1 = []
        for _l, _11, _22, _33, _12, _13, _23 in zip(
            a_s_m_a.label,
            a_s_m_a.chi_11,
            a_s_m_a.chi_22,
            a_s_m_a.chi_33,
            a_s_m_a.chi_12,
            a_s_m_a.chi_13,
            a_s_m_a.chi_23,
        ):
            m_chi = numpy.array(
                [[_11, _12, _13], [_12, _22, _23], [_13, _23, _33]],
                dtype=float,
            )
            x, y, z = a_s[_l].fract_x, a_s[_l].fract_y, a_s[_l].fract_z
            l_out = spgr.calc_rotated_matrix_for_position(m_chi, x, y, z)
            for _i_out, _out in enumerate(l_out):
                _xyz = _out[0]
                _chi = _out[1]
                _moment = numpy.matmul(_chi, m_mt_norm_m_norm_field)
                label_p1 = f"{_l:}_{_i_out+1:}"
                l_lab_out.append(label_p1)
                l_xyz_out.append(_xyz)
                l_moment_out.append(_moment)
                as_p1.append(
                    AtomSite(
                        label=label_p1,
                        fract_x=_xyz[0],
                        fract_y=_xyz[1],
                        fract_z=_xyz[2],
                    )
                )
                asm_p1.append(
                    AtomSiteMoment(
                        label=label_p1,
                        crystalaxis_x=numpy.round(_moment[0], 5),
                        crystalaxis_y=numpy.round(_moment[1], 5),
                        crystalaxis_z=numpy.round(_moment[2], 5),
                    )
                )

        spgr_p1 = SpaceGroup(it_number=1)
        spgr_p1.form_object()
        atom_site_p1 = AtomSiteL()
        atom_site_p1.items = as_p1
        atom_site_moment_p1 = AtomSiteMomentL()
        atom_site_moment_p1.items = asm_p1

        cryspy_p1 = Crystal(
            space_group=spgr_p1,
            cell=cell,
            atom_site=atom_site_p1,
            atom_site_moment=atom_site_moment_p1,
        )

        return cryspy_p1

    def report(self):
        return self.report_main_axes_of_magnetization_ellipsoids()

    def plots(self):
        return []

    def get_structure_scene(self, settings=None):
        """Atoms, magnetic moments and cell edges for a 3D view.

        Symmetry comes from the magnetic space group (mcif operations and
        centrings, with time reversal) or from the space group; moments
        from ``atom_site_moment`` (μB along a/|a|, b/|b|, c/|c|).

        Parameters
        ----------
        settings : StructureViewSettings
            Number of cells and what to show; the defaults if None.

        Returns
        -------
        scene : dict
            See ``structure_scene.calc_structure_scene``; also
            ``atom_element`` and ``atom_label`` of the shown atoms of the
            asymmetric unit (``atom_index`` refers to them).
        """
        if settings is None:
            settings = StructureViewSettings()
        atom_site = self.atom_site
        unit_cell_parameters = self.cell.get_unit_cell_parameters()
        full_symm_elems = self.get_full_symm_elems()
        atom_label = numpy.array(atom_site.label, dtype=str)
        atom_fract_xyz = numpy.array(
            [atom_site.fract_x, atom_site.fract_y, atom_site.fract_z],
            dtype=float)
        atom_moment = self.calc_moments_crystalaxis()
        atom_tensor = None
        if settings.atom_display == ATOM_DISPLAY_ADP:
            atom_tensor = self.calc_adp_tensors_xyz()
            npd_labels = self.take_non_positive_adp_labels(atom_tensor)
            if npd_labels:
                warnings.warn(
                    "Non-positive definite displacement parameters of "
                    f"{', '.join(npd_labels)}: drawn with |U| as "
                    f"{settings.npd_display}.", stacklevel=2)
        elif settings.atom_display == ATOM_DISPLAY_SUSCEPTIBILITY:
            atom_tensor = self.calc_susceptibility_tensors_xyz()
        if atom_site.is_attribute("type_symbol"):
            symbols = numpy.array(atom_site.type_symbol, dtype=str)
        else:
            symbols = atom_label
        # dummy atoms (type_symbol 'Dummy', e.g. for local axes) are hidden
        flags = numpy.ones(atom_label.size, dtype=bool)
        if settings.hide_dummy_atoms:
            flags = numpy.char.lower(symbols) != "dummy"
            if not numpy.any(flags):
                flags[:] = True
        scene = calc_structure_scene(
            unit_cell_parameters, full_symm_elems, atom_fract_xyz[:, flags],
            atom_moment_crystalaxis=(
                None if atom_moment is None else atom_moment[:, flags]),
            atom_tensor_xyz=(
                None if atom_tensor is None else atom_tensor[:, :, flags]),
            n_cells=settings.n_cells,
            flag_boundary=settings.show_boundary_atoms,
            flag_inner_edges=settings.show_inner_cells)
        if atom_moment is None and self.is_attribute("atom_site_moment_fourier"):
            scene["moment_xyz"] = self.take_scene_moments_xyz(scene["atom_fract_xyz"])
        scene["atom_element"] = [take_element(symbol) for symbol in symbols[flags]]
        scene["atom_label"] = list(atom_label[flags])
        return scene

    def take_scene_moments_xyz(self, fract_xyz):
        """Moments of a structure with a propagation vector at the shown
        atom positions (fractional, any cell): Cartesian, μB, NaN for
        non-magnetic atoms. The moment differs from cell to cell."""
        from cryspy.A_functions_base.structure_factor_magnetic_k import (
            calc_moment_modulation_by_dictionary,
            calc_moments_at_positions,
        )
        dict_crystal = self.get_dictionary()
        modulation = calc_moment_modulation_by_dictionary(dict_crystal)
        moment = calc_moments_at_positions(
            fract_xyz, modulation["fract_xyz"], modulation["amplitude"],
            modulation["k_vector"])
        unit_cell_parameters = self.cell.get_unit_cell_parameters()
        return calc_xyz_by_fract(unit_cell_parameters,
                                 moment / numpy.asarray(unit_cell_parameters[:3])[:, numpy.newaxis])

    def get_full_symm_elems(self):
        """Symmetry elements with centring for the atoms of the cell.

        From the magnetic superspace group (the x1, x2, x3 part of the
        operations times the centrings, 14 rows), else from the magnetic
        space group (mcif operations and centrings, 14 rows with time
        reversal), else from the space group (13 rows), else the identity.
        """
        if self.is_attribute("space_group_symop_magn_ssg_operation"):
            from cryspy.A_functions_base.structure_factor_magnetic_k import (
                calc_full_symm_elems_by_k_operations,
                calc_superspace_operation_arrays,
            )
            l_centring = [
                item.algebraic for item in
                self.space_group_symop_magn_ssg_centering.items] \
                if self.is_attribute("space_group_symop_magn_ssg_centering") else []
            from cryspy.D_functions_item_loop.function_1_magnetic_k import (
                take_wave_vectors,
            )
            arrays = calc_superspace_operation_arrays(
                [item.algebraic for item in
                 self.space_group_symop_magn_ssg_operation.items],
                l_centring, take_wave_vectors(self))
            return calc_full_symm_elems_by_k_operations(
                arrays["rotation"], arrays["translation"], numpy.zeros((3, 1)))
        if (self.is_attribute("space_group_symop_magn_operation") and
                self.is_attribute("space_group_symop_magn_centering")):
            return calc_full_mag_elems(
                self.space_group_symop_magn_operation.get_sym_elems(),
                self.space_group_symop_magn_centering.get_sym_elems())
        if self.is_attribute("space_group"):
            return self.space_group.full_space_group_symop.get_symm_elems()
        return numpy.array(
            [[0], [0], [0], [1], [1], [0], [0], [0], [1], [0], [0], [0], [1]],
            dtype=int)

    def calc_moments_crystalaxis(self):
        """Ordered moments of the atoms from ``atom_site_moment``.

        Returns
        -------
        numpy.ndarray, shape (3, n_atom), or None without atom_site_moment
            μB along a/|a|, b/|b|, c/|c|; NaN for atoms without a moment.
        """
        if not self.is_attribute("atom_site_moment"):
            return None
        atom_label = numpy.array(self.atom_site.label, dtype=str)
        res = numpy.full((3, atom_label.size), numpy.nan)
        for moment in self.atom_site_moment.items:
            res[:, atom_label == moment.label] = numpy.array([
                moment.crystalaxis_x, moment.crystalaxis_y,
                moment.crystalaxis_z], dtype=float)[:, numpy.newaxis]
        return res

    def calc_atoms_in_unit_cell(self) -> dict:
        """All atoms of the unit cell, made by the symmetry elements.

        Positions, ordered moments (axial vectors, with time reversal of
        the magnetic space group), displacement tensors and susceptibility
        tensors of the atoms equivalent to every atom of ``atom_site``.

        Returns
        -------
        dict
            ``label`` (n,) new labels 'Fe1_1', 'Fe1_2', ...;
            ``atom_index`` (n,) index in ``atom_site``;
            ``fract_xyz`` (3, n) in [0, 1);
            ``moment_crystalaxis`` (3, n) μB along a/|a|, b/|b|, c/|c| or None;
            ``u_xyz`` (3, 3, n) U in Å², Cartesian (x || a*, z || c);
            ``chi_xyz`` (3, 3, n) χ in μB/T, Cartesian;
            NaN where the atom has no such value.
        """
        ucp = self.cell.get_unit_cell_parameters()
        full_symm_elems = self.get_full_symm_elems()
        atom_site = self.atom_site
        atom_fract_xyz = numpy.array(
            [atom_site.fract_x, atom_site.fract_y, atom_site.fract_z],
            dtype=float)
        moment = self.calc_moments_crystalaxis()
        moment_fract = None if moment is None else moment / ucp[:3, numpy.newaxis]
        fract_xyz, atom_index, moment_cell, symm_index = calc_atoms_in_unit_cell(
            full_symm_elems, atom_fract_xyz, moment_fract)
        l_label, d_count = [], {}
        for i_atom in atom_index:
            label = atom_site.label[i_atom]
            d_count[label] = d_count.get(label, 0) + 1
            l_label.append(f"{label}_{d_count[label]}")
        tensors = {}
        for key, tensor in (("u_xyz", self.calc_adp_tensors_xyz()),
                            ("chi_xyz", self.calc_susceptibility_tensors_xyz())):
            tensors[key] = calc_tensors_xyz_by_symmetry(
                ucp, full_symm_elems, symm_index, tensor[:, :, atom_index])
        return {
            "label": l_label,
            "atom_index": atom_index,
            "fract_xyz": fract_xyz,
            "moment_crystalaxis": (None if moment_cell is None else
                                   moment_cell * ucp[:3, numpy.newaxis]),
            **tensors}

    def to_p1(self, data_name: str = None):
        """The crystal with all atoms of the unit cell in space group P1.

        The atoms equivalent by symmetry become separate atoms 'Fe1_1',
        'Fe1_2', ... with their positions, occupancies, displacement
        parameters (anisotropic ones rotated), ordered moments (a magnetic
        crystal gets the magnetic group P1 with x,y,z,+1), susceptibility
        tensors (rotated, type Cani) and ``atom_site_scat``. Multipoles and
        local axes are not converted.

        Parameters
        ----------
        data_name : str
            Data name of the new crystal; the old one with '_p1' if None.

        Returns
        -------
        Crystal
        """
        if data_name is None:
            data_name = f"{self.data_name}_p1"
        return self.form_p1_crystal(
            data_name, self.calc_atoms_in_unit_cell(),
            self.cell.get_unit_cell_parameters(), self.cell.to_cif())

    def form_p1_crystal(self, data_name: str, atoms: dict, ucp, cell_text: str,  # noqa: C901, PLR0912, PLR0915
                        operations: list = None):
        """Crystal in the (magnetic) group P1 with the given atoms.

        ``atoms`` has the keys of :meth:`calc_atoms_in_unit_cell`
        (positions in the new cell, Cartesian tensors, moments along the
        unit vectors of a, b, c); ``ucp`` are the parameters of the new
        cell (Å, radians) and ``cell_text`` its cell item in CIF.
        ``operations`` ('x,y,z,+1', ...) replace P1 for a magnetic crystal;
        the atoms are then its asymmetric unit.
        """
        atom_site = self.atom_site
        index, labels = atoms["atom_index"], atoms["label"]
        m_m = calc_m_m_by_unit_cell_parameters(ucp)[0].reshape(3, 3)
        inv_m = numpy.linalg.inv(m_m)
        rec = calc_reciprocal_by_unit_cell_parameters(ucp)[0][:3]

        ls_out = [f"data_{data_name}", "", cell_text, ""]
        magnetic = atoms["moment_crystalaxis"] is not None
        if magnetic:
            ls_out += ["loop_", "_space_group_symop_magn_operation.xyz",
                       "_space_group_symop_magn_operation.id"] + [
                f"{text} {i_op + 1}" for i_op, text in enumerate(operations or ["x,y,z,+1"])] + ["",
                       "loop_", "_space_group_symop_magn_centering.xyz",
                       "_space_group_symop_magn_centering.id", "x,y,z,+1 1", ""]
        else:
            ls_out += ['_space_group_name_H-M_alt "P 1"', ""]

        ls_site = ["loop_", "_atom_site_label", "_atom_site_type_symbol",
                   "_atom_site_fract_x", "_atom_site_fract_y",
                   "_atom_site_fract_z", "_atom_site_occupancy",
                   "_atom_site_adp_type", "_atom_site_B_iso_or_equiv"]
        ls_aniso = ["loop_", "_atom_site_aniso_label"] + [
            f"_atom_site_aniso_U_{ij}" for ij in ("11", "22", "33", "12", "13", "23")]
        b_iso = self.calc_b_iso_beta()[0]
        for label, i_atom, xyz, u_xyz in zip(
                labels, index, atoms["fract_xyz"].transpose(),
                numpy.moveaxis(atoms["u_xyz"], 2, 0)):
            item = atom_site.items[i_atom]
            occupancy = item.occupancy if item.is_attribute("occupancy") else 1.
            type_symbol = item.type_symbol if item.is_attribute("type_symbol") else item.label
            adp_type = item.get_adp_type()
            if adp_type in ("Uani", "Bani") and not numpy.any(numpy.isnan(u_xyz)):
                sigma = inv_m @ u_xyz @ inv_m.transpose()
                u_cif = sigma / (rec[:, numpy.newaxis] * rec[numpy.newaxis, :])
                ls_aniso.append(f"{label} " + " ".join(
                    f"{u_cif[i, j]:.6f}" for i, j in
                    ((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2))))
                adp_type, b_value = "Uani", 0.
            else:
                adp_type, b_value = "Biso", b_iso[i_atom]
            ls_site.append(
                f"{label} {type_symbol} {xyz[0]:.6f} {xyz[1]:.6f} {xyz[2]:.6f} "
                f"{occupancy:.6f} {adp_type} {b_value:.6f}")
        ls_out += ls_site + [""]
        if len(ls_aniso) > 8:
            ls_out += ls_aniso + [""]
        if magnetic:
            ls_moment = ["loop_", "_atom_site_moment_label",
                         "_atom_site_moment_crystalaxis_x",
                         "_atom_site_moment_crystalaxis_y",
                         "_atom_site_moment_crystalaxis_z"]
            for label, moment in zip(labels, atoms["moment_crystalaxis"].transpose()):
                if not numpy.any(numpy.isnan(moment)):
                    ls_moment.append(f"{label} " + " ".join(f"{m:.6f}" for m in moment))
            if len(ls_moment) > 5:
                ls_out += ls_moment + [""]
        ls_chi = ["loop_", "_atom_site_susceptibility_label",
                  "_atom_site_susceptibility_chi_type"] + [
            f"_atom_site_susceptibility_chi_{ij}" for ij in ("11", "22", "33", "12", "13", "23")]
        for label, chi in zip(labels, numpy.moveaxis(atoms["chi_xyz"], 2, 0)):
            if not numpy.any(numpy.isnan(chi)):
                ls_chi.append(f"{label} Cani " + " ".join(
                    f"{chi[i, j]:.6f}" for i, j in
                    ((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2))))
        if len(ls_chi) > 9:
            ls_out += ls_chi + [""]
        if self.is_attribute("atom_electron_configuration"):
            conf_items = self.atom_electron_configuration.items
            d_conf = {item.label: item for item in conf_items}
            names = [name for name in ("core", "valence")
                     if any(item.is_attribute(name) for item in conf_items)]
            l_conf = []
            for label, i_atom in zip(labels, index):
                item = d_conf.get(atom_site.items[i_atom].label)
                if item is not None:
                    l_conf.append(f"{label} " + " ".join(
                        f"'{getattr(item, name)}'" if item.is_attribute(name) else "."
                        for name in names))
            if len(l_conf) > 0 and len(names) > 0:
                ls_out += ["loop_", "_atom_electron_configuration_label"] + [
                    f"_atom_electron_configuration_{name}" for name in names] + l_conf + [""]
        if self.is_attribute("atom_site_scat"):
            scat = self.atom_site_scat
            d_scat = {item.label: item for item in scat.items}
            l_item = []
            for label, i_atom in zip(labels, index):
                item = d_scat.get(atom_site.items[i_atom].label)
                if item is not None:
                    l_item.append(f"{label} " + " ".join(
                        str(getattr(item, name)) for name in item.ATTR_NAMES[1:]
                        if item.is_attribute(name)))
            if len(l_item) > 0:
                names = [name for name in scat.items[0].ATTR_NAMES[1:]
                         if scat.items[0].is_attribute(name)]
                ls_out += ["loop_", "_atom_site_scat_label"] + [
                    f"_atom_site_scat_{scat.items[0].ATTR_CIF[scat.items[0].ATTR_NAMES.index(name)]}"
                    for name in names] + l_item + [""]
        return type(self).from_cif("\n".join(ls_out))

    def make_magnetic_supercell(self, data_name: str = None, use_symmetry: bool = False):
        """A new crystal: the commensurate structure with k written in its magnetic supercell.

        Every atom of the supercell (the cell multiplied by the
        denominators of k along a, b, c) gets its ordered moment
        ``Re(A exp(-2 pi i k.L))`` (atom_site_moment, μB along a, b, c),
        its position, occupancy, displacement parameters (anisotropic ones
        rotated), atom_site_scat and atom_electron_configuration. In the
        magnetic group P1 (x,y,z,+1) every atom is written, as in mcif
        files of other programs; with ``use_symmetry`` the crystal gets the
        magnetic space group of the supercell (the operations of the
        superspace group combined with the parent lattice translations
        which keep the structure, see
        ``calc_supercell_magnetic_space_group``) and only the atoms of its
        asymmetric unit (the first copy of an atom keeps its label). The
        crystal itself is not changed. Use it for the procedures which need
        a structure periodic in the cell, such as MEM.

        Parameters
        ----------
        data_name : str
            Data name of the new crystal; the old one with '_supercell' if None.
        use_symmetry : bool
            Write the magnetic space group of the supercell instead of P1.

        Returns
        -------
        Crystal
        """
        from cryspy.A_functions_base.structure_factor_magnetic_k import (
            calc_moment_modulation_by_dictionary,
            calc_moments_at_positions,
        )
        from cryspy.D_functions_item_loop.function_1_magnetic_k import (
            take_supercell_multipliers,
        )
        if not self.is_attribute("atom_site_moment_fourier"):
            raise CrysPyError(
                "The crystal has no atom_site_moment_Fourier: there is no "
                "structure with a propagation vector to write in a supercell.")
        if data_name is None:
            data_name = f"{self.data_name}_supercell"
        modulation = calc_moment_modulation_by_dictionary(self.get_dictionary())
        n_cell = take_supercell_multipliers(modulation["k_vector"])
        atoms = self.calc_atoms_in_unit_cell()
        lattice = numpy.stack(numpy.meshgrid(
            *[numpy.arange(n) for n in n_cell], indexing="ij"), axis=0).reshape(3, -1)
        n_lattice = lattice.shape[1]
        # atom i of cell L is column L * n_atom + i
        fract_xyz = (atoms["fract_xyz"][:, na, :] + lattice[:, :, na]).reshape(3, -1)
        moment = calc_moments_at_positions(
            fract_xyz, modulation["fract_xyz"], modulation["amplitude"],
            modulation["k_vector"])
        label = [f"{name}_{i_lattice + 1}" if n_lattice > 1 else name
                 for i_lattice in range(n_lattice) for name in atoms["label"]]
        atoms_super = {
            "label": label,
            "atom_index": numpy.tile(atoms["atom_index"], n_lattice),
            "fract_xyz": fract_xyz / n_cell[:, na],
            "moment_crystalaxis": moment,
            "u_xyz": numpy.tile(atoms["u_xyz"], (1, 1, n_lattice)),
            "chi_xyz": numpy.tile(atoms["chi_xyz"], (1, 1, n_lattice))}
        ucp = numpy.array(self.cell.get_unit_cell_parameters(), dtype=float)
        ucp[:3] = ucp[:3] * n_cell
        angles = numpy.degrees(ucp[3:])
        cell_text = "\n".join(
            [f"_cell_length_{axis} {value:.6f}" for axis, value in zip("abc", ucp[:3])]
            + [f"_cell_angle_{axis} {value:.5f}" for axis, value in
               zip(("alpha", "beta", "gamma"), angles)])
        if not use_symmetry:
            return self.form_p1_crystal(data_name, atoms_super, ucp, cell_text)
        dict_crystal = self.get_dictionary()
        group = calc_supercell_magnetic_space_group(
            dict_crystal["magnetic_k_op_rotation"],
            dict_crystal["magnetic_k_op_translation"], n_cell,
            atoms_super["fract_xyz"], atoms_super["atom_index"],
            atoms_super["moment_crystalaxis"], ucp[:3])
        flag = group["representative"]
        l_label, d_count = [], {}
        for i_atom in atoms_super["atom_index"][flag]:
            name = self.atom_site.items[i_atom].label
            d_count[name] = d_count.get(name, 0) + 1
            l_label.append(name if d_count[name] == 1 else f"{name}_{d_count[name]}")
        atoms_unique = {
            "label": l_label,
            "atom_index": atoms_super["atom_index"][flag],
            "fract_xyz": atoms_super["fract_xyz"][:, flag],
            "moment_crystalaxis": atoms_super["moment_crystalaxis"][:, flag],
            "u_xyz": atoms_super["u_xyz"][:, :, flag],
            "chi_xyz": atoms_super["chi_xyz"][:, :, flag]}
        operations = [
            f"{form_operation_xyz(rotation, translation)},{theta:+d}" for rotation, translation, theta in
            zip(group["rotation"].transpose(), group["translation"].transpose(), group["theta"])]
        return self.form_p1_crystal(data_name, atoms_unique, ucp, cell_text, operations=operations)

    def report_irreps_of_k(self, k_1: float, k_2: float, k_3: float,
                           magnetic_atoms: str = "",
                           use_minus_k_operations: bool = True) -> str:
        """Group of the propagation vector k, its representations and their
        magnetic superspace groups.

        Lists the operations of the space group which keep k, the
        characters of the irreducible small representations (Γ1, Γ2, ...;
        the one-dimensional ones first) and, for every one-dimensional
        representation and every isotropy subgroup (mode) of a
        multidimensional one, the superspace group and the Fourier
        components of every magnetic atom allowed by it (symmforms, as in
        MAGNDATA). Use it to choose ``irrep`` and ``mode`` of
        :meth:`add_propagation_vector`; the crystal is not changed. For a
        crystal that has a propagation vector already, the operations are
        those of its superspace group (a second k). A
        component of k within 0.001 of a fraction with a denominator up to
        12 is taken as that fraction (0.3333 as 1/3).

        Parameters
        ----------
        k_1 : float
            First component of the propagation vector (reciprocal lattice units).
        k_2 : float
            Second component of the propagation vector (reciprocal lattice units).
        k_3 : float
            Third component of the propagation vector (reciprocal lattice units).
        magnetic_atoms : str
            Labels of the magnetic atoms: separated by commas, as Fe1, Fe2.
        use_minus_k_operations : bool
            Add the operations mapping k to -k when the representation allows it.

        Returns
        -------
        str
            Markdown report.
        """
        k_vector, l_note = snap_k_vector([k_1, k_2, k_3])
        k_group = self.take_group_of_k(k_vector)
        atoms = take_atom_positions(self, split_labels(magnetic_atoms))
        report = report_irreps(k_group, k_vector, atoms, use_minus_k_operations)
        if l_note:
            report = ("k is taken as commensurate: " + ", ".join(l_note) + ".\n\n"
                      + report)
        return report

    def report_magnetic_models(self, k_1: float, k_2: float, k_3: float,
                               magnetic_atoms: str = "",
                               use_minus_k_operations: bool = True,
                               try_superpositions: bool = True) -> str:
        """List every magnetic model of a propagation vector, without data.

        The models are the one-dimensional representations of the group of
        k, the modes (isotropy subgroups) of the multidimensional ones and,
        with try_superpositions, the sums of two one-dimensional ones,
        numbered as in rhochi_rank_magnetic_representations. For every model
        the table gives its superspace group, the number of free Fourier
        parameters of every magnetic atom and the magnetic domains
        (operations "x,y,z,+1" of the paramagnetic group that are not in the
        magnetic group). The crystal is not changed; add_magnetic_model
        gives it the chosen model.

        Parameters
        ----------
        k_1 : float
            First component of the propagation vector (reciprocal lattice units).
        k_2 : float
            Second component of the propagation vector (reciprocal lattice units).
        k_3 : float
            Third component of the propagation vector (reciprocal lattice units).
        magnetic_atoms : str
            Labels of the magnetic atoms: separated by commas, as Fe1, Fe2;
            empty: the atoms of atom_site_scat, else those of the magnetic
            elements.
        use_minus_k_operations : bool
            Add the operations mapping k to -k when the representation allows it.
        try_superpositions : bool
            List the sums of two one-dimensional representations too.

        Returns
        -------
        str
            Markdown table of the models.
        """
        k_vector, l_note = snap_k_vector([k_1, k_2, k_3])
        l_model = take_magnetic_models(self, k_vector, magnetic_atoms,
                                       use_minus_k_operations, try_superpositions)
        report = report_magnetic_models(l_model, k_vector)
        if l_note:
            report = "k is taken as commensurate: " + ", ".join(l_note) + ".\n\n" + report
        return report

    def add_magnetic_model(self, k_1: float, k_2: float, k_3: float,
                           magnetic_atoms: str, model: int = 1,
                           moment: float = 0.0,
                           use_minus_k_operations: bool = True,
                           magnetic_ion: str = "", lande: float = 0.0) -> str:
        """Give the crystal the magnetic model number ``model`` of
        report_magnetic_models (the same numbers as in
        rhochi_rank_magnetic_representations).

        The model is converted by add_propagation_vector with its
        representation and mode. Diffrn.define_magnetic_domains then writes
        its magnetic domains in a single-crystal experiment.

        Parameters
        ----------
        k_1 : float
            First component of the propagation vector (reciprocal lattice units).
        k_2 : float
            Second component of the propagation vector (reciprocal lattice units).
        k_3 : float
            Third component of the propagation vector (reciprocal lattice units).
        magnetic_atoms : str
            Labels of the magnetic atoms: separated by commas, as Fe1, Fe2.
        model : int
            Number of the model in report_magnetic_models.
        moment : float
            Start amplitude of the Fourier components in μB (0 keeps them zero).
        use_minus_k_operations : bool
            Add the operations mapping k to -k when the representation allows it.
        magnetic_ion : str
            Magnetic ion of the form factor (as Tb3+), used for the magnetic
            atoms without atom_site_scat; empty takes the type_symbol of the
            atom when it has a charge.
        lande : float
            Lande factor of the added atom_site_scat rows; 0 takes g_J of
            Hund's rules for a 4f ion and 2 otherwise.

        Returns
        -------
        str
            Markdown report of the conversion.

        Needs
        -----
        atom_site : label = magnetic_atoms
            The magnetic atoms.

        Adds
        ----
        cell_wave_vector
            The propagation vector k (a second one when the crystal has one).
        space_group_symop_magn_ssg_operation
            The operations of the magnetic superspace group.
        atom_site_moment_fourier
            The Fourier components of the moments of the magnetic atoms.
        """
        k_vector = snap_k_vector([k_1, k_2, k_3])[0]
        l_candidate = take_model_candidates(self.take_group_of_k(k_vector), k_vector, True)
        model = int(model)
        if not 1 <= model <= len(l_candidate):
            raise CrysPyError(f"model must be from 1 to {len(l_candidate)} "
                              "(the rows of report_magnetic_models).")
        irrep, mode = l_candidate[model - 1]
        report = self.add_propagation_vector(
            k_1, k_2, k_3, magnetic_atoms, irrep, moment, use_minus_k_operations,
            mode or 1, magnetic_ion, lande)
        name = form_irrep_name(irrep.split(","), mode)
        return f"Model {model} ({name}).\n\n" + report

    def take_group_of_k(self, k_vector) -> dict:
        """Group of k (take_k_group) of the paramagnetic space group or, for
        a crystal that has a propagation vector already, of the x1, x2, x3
        part of its superspace group (a further propagation vector)."""
        if not self.is_attribute("space_group_symop_magn_ssg_operation"):
            return take_k_group(take_parent_space_group(self), k_vector)
        from cryspy.D_functions_item_loop.function_1_magnetic_k import (
            take_k_group_by_operations,
            take_operations_of_superspace,
            take_wave_vectors,
        )
        l_centring = [item.algebraic for item in
                      self.space_group_symop_magn_ssg_centering.items] \
            if self.is_attribute("space_group_symop_magn_ssg_centering") else []
        return take_k_group_by_operations(*take_operations_of_superspace(
            [item.algebraic for item in self.space_group_symop_magn_ssg_operation.items],
            l_centring, take_wave_vectors(self)), k_vector)

    def add_propagation_vector(self, k_1: float, k_2: float, k_3: float,
                               magnetic_atoms: str, irrep: str = "1",
                               moment: float = 0.0,
                               use_minus_k_operations: bool = True,
                               mode: int = 1, magnetic_ion: str = "",
                               lande: float = 0.0) -> str:
        """Describe the magnetic structure by a propagation vector k.

        The space group is replaced by the magnetic superspace group of the
        chosen representation (for a multidimensional one, of its isotropy
        subgroup ``mode``; mCIF/MAGNDATA categories
        ``cell_wave_vector``, ``space_group_symop_magn_ssg_operation`` and
        ``_centering``); it describes the nuclear and the magnetic structure
        together, so the atoms whose orbit splits become several atoms
        ('O1', 'O1_2', ...; anisotropic ADP rotated). The space group stays
        as ``parent_space_group`` (cell metric, domains). The magnetic
        atoms, which need ``atom_site_scat`` (form factor), get
        ``atom_site_moment_fourier`` rows ``M = cos cos(2 pi k.r) + sin
        sin(2 pi k.r)`` with the symmetry constraints (symmform). The report
        lists the representations (see :meth:`report_irreps_of_k`). A
        component of k within 0.001 of a fraction with a denominator up to
        12 is taken as that fraction (0.3333 as 1/3). A crystal that has
        a propagation vector already gets a second one (3+2 superspace
        group): the operations of its superspace group that keep the new k
        with the phases of the chosen representation; the moments are the
        sum of the waves of both vectors.

        Parameters
        ----------
        k_1 : float
            First component of the propagation vector (reciprocal lattice units).
        k_2 : float
            Second component of the propagation vector (reciprocal lattice units).
        k_3 : float
            Third component of the propagation vector (reciprocal lattice units).
        magnetic_atoms : str
            Labels of the magnetic atoms: separated by commas, as Fe1, Fe2.
        irrep : str
            Number of the irreducible representation (1 for Γ1; the
            one-dimensional ones come first), or several numbers of
            one-dimensional ones separated by commas (1,2 for Γ1 ⊕ Γ2:
            cycloids and helices made of two modes).
        moment : float
            Start amplitude of the Fourier components in μB (0 keeps them zero).
        use_minus_k_operations : bool
            Add the operations mapping k to -k when the representation
            allows it (the highest superspace group: the phases of different
            orbits are then fixed); False keeps the group of k only.
        mode : int
            Isotropy subgroup (order-parameter direction) of a
            multidimensional representation, numbered as in
            report_irreps_of_k (1: the most symmetric); ignored for
            one-dimensional ones.
        magnetic_ion : str
            Magnetic ion of the form factor (as Tb3+), used for the magnetic
            atoms without atom_site_scat; empty takes the type_symbol of the
            atom when it has a charge.
        lande : float
            Lande factor of the added atom_site_scat rows; 0 takes g_J of
            Hund's rules for a 4f ion and 2 otherwise.

        Returns
        -------
        str
            Markdown report of the conversion.

        Needs
        -----
        atom_site : label = magnetic_atoms
            The magnetic atoms.

        Adds
        ----
        cell_wave_vector
            The propagation vector k (a second one when the crystal has one).
        space_group_symop_magn_ssg_operation
            The operations of the magnetic superspace group.
        atom_site_moment_fourier
            The Fourier components of the moments of the magnetic atoms.
        """
        if self.is_attribute("space_group_symop_magn_ssg_operation"):
            return self._add_second_propagation_vector(
                [k_1, k_2, k_3], magnetic_atoms, irrep, moment,
                use_minus_k_operations, mode, magnetic_ion, lande)
        if self.is_attribute("space_group_symop_magn_operation"):
            raise CrysPyError(
                "The crystal is described by a magnetic space group (mcif); "
                "start from the paramagnetic crystal with space_group.")
        if not self.is_attribute("space_group"):
            raise CrysPyError("The crystal needs space_group (the paramagnetic group).")
        k_vector, l_note = snap_k_vector([k_1, k_2, k_3])
        l_magnetic = split_labels(magnetic_atoms)
        l_scat_added = add_magnetic_scattering(self, l_magnetic, magnetic_ion, lande)
        space_group = self.space_group
        k_group = take_k_group(space_group, k_vector)
        try:
            numbers = take_irrep_numbers(irrep, take_number_of_irreps(k_group),
                                         len(k_group["irreps"]))
            irrep_name = form_irrep_name(
                numbers, mode if numbers[0] > len(k_group["irreps"]) else None)
        except CrysPyError as error:
            raise CrysPyError(
                f"{error}\n\n"
                + report_irreps(k_group, k_vector, {}, use_minus_k_operations)) from None
        atoms = take_atom_positions(self, l_magnetic)
        report = report_irreps(k_group, k_vector, atoms, use_minus_k_operations)
        try:
            ssg = form_superspace_by_irrep(k_group, k_vector, irrep, use_minus_k_operations, mode)
        except CrysPyError as error:
            raise CrysPyError(f"{error}\n\n{report}") from None
        arrays = ssg["arrays"]
        # the orbits are split by the positions part of the superspace group
        d_split = split_atoms(self, dict(
            k_group, rotation=arrays["rotation"], translation=arrays["translation"]))

        rows, l_text = [], []
        new_atom_site = d_split["atom_site"]
        for label in l_magnetic:
            for new_label in d_split["labels"][label]:
                item = new_atom_site[new_label]
                xyz = numpy.array([item.fract_x, item.fract_y, item.fract_z], dtype=float)
                symmform, projector = calc_site_symmform(xyz, k_vector, arrays)
                cell_angles = (self.cell.angle_alpha, self.cell.angle_beta,
                               self.cell.angle_gamma)
                rows.append((new_label, form_start_fourier(projector, moment, cell_angles),
                             symmform))
                l_text.append(f"{new_label}: {format_symmform(symmform)}")
        l_new = form_superspace_items(k_vector, ssg)
        l_new.append(form_fourier_items(rows))
        l_new.append(form_parent_space_group(space_group))

        self.items[:] = [item for item in self.items
                         if not isinstance(item, SpaceGroup)]
        for loop_name in ("atom_site", "atom_site_aniso", "atom_site_scat"):
            if loop_name in d_split:
                l_new.append(d_split[loop_name])
        self.add_items(l_new)
        self.apply_fourier_constraints()

        l_split = [f"{label} → {', '.join(labels)}"
                   for label, labels in d_split["labels"].items() if len(labels) > 1]
        n_domain = calc_magnetic_domain_matrices(self).shape[1]
        if l_note:
            report = "k is taken as commensurate: " + ", ".join(l_note) + ".\n\n" + report
        ls_out = [report, "", f"# Conversion ({irrep_name})", "",
                  f"space_group {space_group.name_hm_alt} replaced by the "
                  f"superspace group of {irrep_name} ({len(ssg['operations'])} "
                  f"operations, {len(ssg['centrings'])} centrings"
                  + (", with the operations mapping k to -k" if ssg["minus_k"] else "")
                  + "; the space group is kept as parent_space_group).",
                  "Atoms split by the superspace group: "
                  + ("; ".join(l_split) if l_split else "none") + ".",
                  "Fourier components (atom_site_moment_fourier, "
                  f"{'start ' + str(moment) + ' μB' if moment else ZERO_MOMENTS}; "
                  "refine cos and sin): " + "; ".join(l_text) + ".",
                  f"Magnetic domains (Friedel pairs merged): {n_domain}; "
                  "Diffrn.define_magnetic_domains adds them to a single-crystal experiment."]
        if l_scat_added:
            ls_out.append("atom_site_scat added (magnetic form factor): "
                          + "; ".join(l_scat_added) + ".")
        return "\n".join(ls_out)

    def _add_second_propagation_vector(self, k_vector, magnetic_atoms, irrep, moment,
                                       use_minus_k_operations, mode, magnetic_ion="",
                                       lande=0.) -> str:
        """add_propagation_vector for a crystal that has a superspace group:
        a (3+d+1) group with the waves of all propagation vectors."""
        from cryspy.D_functions_item_loop.function_1_magnetic_k import (
            add_wave_to_superspace,
        )
        k_vector, l_note = snap_k_vector(k_vector)
        l_magnetic = split_labels(magnetic_atoms)
        l_scat_added = add_magnetic_scattering(self, l_magnetic, magnetic_ion, lande)
        n_old = len(self.cell_wave_vector.items)
        n_operation_old = len(self.space_group_symop_magn_ssg_operation.items)
        l_new, d_labels, report, irrep_name, ssg, text_new = add_wave_to_superspace(
            self, k_vector, l_magnetic, irrep, moment, use_minus_k_operations, mode)
        for loop_name in ("atom_site_fourier_wave_vector", "atom_site_moment_fourier"):
            if self.is_attribute(loop_name):
                self.items.remove(getattr(self, loop_name))
        self.add_items(l_new)
        self.apply_fourier_constraints()
        l_split = [f"{label} → {', '.join(labels)}"
                   for label, labels in d_labels.items() if len(labels) > 1]
        if l_note:
            report = "k is taken as commensurate: " + ", ".join(l_note) + ".\n\n" + report
        return "\n".join([
            report, "", f"# Conversion: propagation vector k{n_old + 1} ({irrep_name})", "",
            f"The superspace group (3+{n_old}, {n_operation_old} operations) becomes "
            f"a (3+{n_old + 1}) group with {len(ssg['operations'])} operations and "
            f"{len(ssg['centrings'])} centrings: the operations of the present group "
            f"that keep k{n_old + 1} (or map it to -k) with the phases of {irrep_name}. "
            f"The moments are the sum of the waves of all propagation vectors.",
            "Atoms split by the superspace group: "
            + ("; ".join(l_split) if l_split else "none") + ".",
            f"Fourier components of k{n_old + 1} (wave_vector_seq_id {n_old + 1}, "
            f"{'start ' + str(moment) + ' μB' if moment else ZERO_MOMENTS}): {text_new}."]
            + (["atom_site_scat added (magnetic form factor): "
                + "; ".join(l_scat_added) + "."] if l_scat_added else []))

    def report_magnetic_moments(self) -> str:
        """Real-space magnetic moments of a structure with a propagation vector.

        Every magnetic atom of the cell (generated by the superspace group)
        is listed with its complex amplitude A along a, b, c, the smallest
        and the largest moment over all cells (μB) and the kind of the
        modulation: collinear amplitude-modulated, helix (rotation plane
        perpendicular to k), cycloid (k in the rotation plane), elliptic or
        circular, commensurate with its period. The moment in the cell L is
        ``Re(A exp(-2 pi i k.L))``.

        Returns
        -------
        str
            Markdown table.
        """
        if not self.is_attribute("atom_site_moment_fourier"):
            raise CrysPyError(
                "The crystal has no atom_site_moment_Fourier: add a propagation "
                "vector first (add_propagation_vector) or convert a magnetic "
                "space group (convert_to_superspace).")
        from cryspy.A_functions_base.structure_factor_magnetic_k import (
            calc_moment_modulation_by_dictionary,
        )
        dict_crystal = self.get_dictionary()
        return report_moment_modulation(
            calc_moment_modulation_by_dictionary(dict_crystal),
            dict_crystal["unit_cell_parameters"])

    def convert_to_superspace(self) -> str:
        """Write the symmetry operations as a magnetic superspace group (ssg).

        The commensurate description (space_group_symop_magn_operation,
        _centering and atom_site_moment) is a special case of the
        superspace description with k = 0: the operations ``x,y,z,+1``
        become ``x1,x2,x3,x4,+1`` and the moments become the cos components
        of atom_site_moment_fourier (sin = 0). A crystal with only
        space_group gets its symmetry operations as superspace operations
        (k = 0) and keeps the space group as parent_space_group. The old
        loops are removed. Use it to continue with the tools for
        propagation vectors; flip ratios and MEM give the same results as
        with the magnetic space group.

        Returns
        -------
        str
            Markdown report of the conversion.
        """
        self.get_dictionary()  # checks the input and fixes the cell type
        l_new, report = convert_magnetic_space_group(self)
        self.items[:] = [item for item in self.items if not isinstance(item, (
            SpaceGroupSymopMagnOperationL, SpaceGroupSymopMagnCenteringL,
            AtomSiteMomentL, SpaceGroup))]
        self.add_items(l_new)
        return report

    def report_magnetic_domains(self) -> str:
        """Magnetic domains of a magnetic structure (k = 0 or a propagation
        vector).

        The domains are the cosets of the magnetic group in the paramagnetic
        grey group (``space_group`` or ``parent_space_group`` with time
        reversal); a domain "R, theta" gives at H the intensity of the first
        domain at M·H, M = R^T, with the moments multiplied by theta. Domains
        related by the inversion give the same unpolarized intensities
        (Friedel's law) and are merged. ``Diffrn.define_magnetic_domains``
        writes them as the loop ``magnetic_domain``.

        Returns
        -------
        str
            Markdown table of the magnetic operations and the matrices M.
        """
        rotation, translation, time_reversal = calc_magnetic_domain_operations(self)
        l_operation = form_magnetic_domain_operations(self)
        ls_out = [f"# Magnetic domains: {rotation.shape[1]}", "",
                  "| Domain | Operation | M (rows) |", "|---|---|---|"]
        for i_domain in range(rotation.shape[1]):
            matrix = rotation[:, i_domain].reshape(3, 3).transpose().flatten()
            rows = "; ".join(" ".join(f"{int(value):d}" for value in matrix[3 * i:3 * i + 3])
                             for i in range(3))
            ls_out.append(f"| {i_domain + 1} | {l_operation[i_domain]} | {rows} |")
        return "\n".join(ls_out)

    def report_ellipsoids(self, kind: str = "ADP", flag_unit_cell: bool = False,  # noqa: PLR0912
                          field: float = 1.) -> str:
        """Principal axes of the atomic ellipsoids in markdown.

        Parameters
        ----------
        kind : str
            'ADP': displacement ellipsoids (U_i in Å², rms displacements);
            'susceptibility': magnetization ellipsoids (|χ_i| in μB/T and
            the moments induced by ``field``).
        flag_unit_cell : bool
            For every atom of the unit cell (orientations of the equivalent
            atoms) instead of the atoms of ``atom_site``.
        field : float
            Magnetic field, T, for the induced moments.

        Returns
        -------
        str
            Directions are unit vectors in Cartesian axes (x || a*, z || c)
            and in the crystal axes [u v w] (fractions of a, b, c). Atoms
            with non-positive definite U (negative Biso, Uiso or U_i) are
            named with the usual causes.
        """
        kind_low = kind.strip().lower()
        if kind_low.startswith("adp") or kind_low.startswith("u") or kind_low.startswith("therm"):
            flag_adp = True
        elif kind_low.startswith("sus") or kind_low.startswith("chi") or kind_low.startswith("magn"):
            flag_adp = False
        else:
            raise ValueError(f"kind is '{kind}', not 'ADP' or 'susceptibility'.")
        if flag_unit_cell:
            atoms = self.calc_atoms_in_unit_cell()
            labels = atoms["label"]
            tensors = atoms["u_xyz"] if flag_adp else atoms["chi_xyz"]
        else:
            labels = list(self.atom_site.label)
            tensors = (self.calc_adp_tensors_xyz() if flag_adp else
                       self.calc_susceptibility_tensors_xyz())
        m_m = calc_m_m_by_unit_cell_parameters(
            self.cell.get_unit_cell_parameters())[0].reshape(3, 3)
        inv_m = numpy.linalg.inv(m_m)
        if flag_adp:
            ls_out = ["Displacement ellipsoids: U_i (Å²) and rms displacement "
                      "sqrt(U_i) (Å) along the principal axes.", "",
                      "| atom | U_eq, Å² | U_i, Å² | rms, Å | axis xyz (x||a*, z||c) | axis [u v w] |",
                      "|---|---|---|---|---|---|"]
        else:
            ls_out = ["Magnetization ellipsoids: |χ_i| (μB/T) along the principal "
                      f"axes and the induced moment at {field:g} T (μB).", "",
                      "| atom | |χ_i|, μB/T | M_i, μB | axis xyz (x||a*, z||c) | axis [u v w] |",
                      "|---|---|---|---|---|"]
        n_atom = 0
        for label, tensor in zip(labels, numpy.moveaxis(tensors, 2, 0)):
            if numpy.any(numpy.isnan(tensor)):
                continue
            n_atom += 1
            if flag_adp:
                val, vec = numpy.linalg.eigh(0.5 * (tensor + tensor.transpose()))
            else:
                val, vec = numpy.linalg.eigh(tensor.transpose() @ tensor)
                val = numpy.sqrt(numpy.clip(val, 0., None))
            for i_axis in range(3):
                axis = vec[:, i_axis]
                uvw = inv_m @ axis
                uvw = uvw / numpy.abs(uvw).max()
                s_xyz = " ".join(f"{v:.3f}" for v in axis)
                s_uvw = " ".join(f"{v:.3f}" for v in uvw)
                s_label = label if i_axis == 0 else ""
                if flag_adp:
                    s_eq = f"{numpy.trace(tensor) / 3.:.5f}" if i_axis == 0 else ""
                    rms = numpy.sqrt(max(val[i_axis], 0.))
                    ls_out.append(f"| {s_label} | {s_eq} | {val[i_axis]:.5f} | "
                                  f"{rms:.4f} | {s_xyz} | {s_uvw} |")
                else:
                    ls_out.append(f"| {s_label} | {val[i_axis]:.4f} | "
                                  f"{val[i_axis] * field:.4f} | {s_xyz} | {s_uvw} |")
        if n_atom == 0:
            if flag_adp:
                return "No atom has displacement parameters."
            return "No atom has a susceptibility tensor (atom_site_susceptibility)."
        if flag_adp:
            ls_out.append("")
            ls_out.append("A negative U_i means non-positive definite displacement parameters.")
            npd_labels = self.take_non_positive_adp_labels()
            if npd_labels:
                ls_out.append(
                    f"Non-positive definite: {', '.join(npd_labels)}. Usual causes: "
                    "wrong atom type or occupancy, no absorption or extinction "
                    "correction, wrong scale or background, correlations with "
                    "other parameters, too few high-angle reflections. Check them, "
                    "or fix a small positive Biso and refine again. The 3D view "
                    "draws these atoms with |U| as cubes or ellipsoids with bars "
                    "(npd_display).")
        return "\n".join(ls_out)

    def take_non_positive_adp_labels(self, u_xyz=None) -> list:
        """Labels of atoms with non-positive definite displacement tensors."""
        if u_xyz is None:
            u_xyz = self.calc_adp_tensors_xyz()
        finite = numpy.all(numpy.isfinite(u_xyz), axis=(0, 1))
        flags = numpy.zeros(finite.size, dtype=bool)
        if numpy.any(finite):
            flags[finite] = calc_flags_non_positive_definite(u_xyz[:, :, finite])
        return [label for label, flag in zip(self.atom_site.label, flags) if flag]

    def take_geometry_input(self) -> GeometryInput:
        return GeometryInput(self.cell, self.atom_site, self.get_full_symm_elems())

    def calc_distance_or_angle(self, atoms: str) -> dict:
        """Calculate the distance, bond angle or torsion angle of atoms of atom_site.

        Two atoms give the distance, three the angle at the middle atom,
        four the torsion angle (IUPAC sign). The first atom (the middle one
        for an angle) stays where atom_site puts it; every other atom is
        its equivalent position (symmetry element and lattice translation)
        closest to the previous atom of the chain. The standard
        uncertainty comes from the sigmas of the coordinates and of the
        cell, taken as independent.

        Parameters
        ----------
        atoms : str
            Labels of 2, 3 or 4 atoms of atom_site, e.g. 'N1 C1' or
            'O1 Fe1 O2'.

        Returns
        -------
        dict
            ``kind`` ('distance', 'angle', 'torsion angle'), ``value`` and
            ``sigma`` (Å or degrees), ``unit``, ``labels``, ``symmetry``
            (operation of every atom, '-x+1,y,z') and ``cif_symmetry``
            (codes 'n_klm' of the core CIF dictionary).
        """
        return calc_geometry(self.take_geometry_input(), atoms)

    def report_distances_and_angles(self, atoms: str = "", max_distance: float = 3.,
                                    flag_angles: bool = True, flag_cif: bool = False) -> str:
        """Calculate interatomic distances, bond angles and torsion angles (Markdown or CIF).

        With 2, 3 or 4 atoms: their distance (and all other distances
        between these two atoms up to max_distance), angle at the middle
        atom or torsion angle, with standard uncertainties and the symmetry
        operations of the atoms (see :meth:`calc_distance_or_angle`). With one
        atom: all its bonds (neighbours up to max_distance) and the angles
        between them. Without atoms: the bonds and angles of all atoms of
        atom_site, every bond once, as the geometry tables of a
        publication CIF. Nothing in the crystal is changed (add_distances_and_angles
        stores them).

        Parameters
        ----------
        atoms : str
            Labels of the atoms of atom_site ('N1 C1' gives the distance,
            'N1 C1 C2' the angle at C1, 'Fe1' the neighbours of Fe1);
            empty for all atoms.
        max_distance : float
            Largest bond length, Å.
        flag_angles : bool
            Give the angles between the bonds of an atom.
        flag_cif : bool
            Give CIF loops _geom_bond, _geom_angle, _geom_torsion with the
            loop _space_group_symop they refer to, instead of Markdown.

        Returns
        -------
        str
        """
        geometry = self.take_geometry_input()
        l_label = geometry.split_labels(atoms)
        if len(l_label) in (2, 3, 4):
            if flag_cif:
                return form_chain_cif(geometry, calc_geometry(geometry, l_label))
            return report_chain(geometry, l_label, max_distance)
        if len(l_label) == 0:
            l_center = list(range(len(geometry.labels)))
        else:
            l_center = [geometry.take_atom_index(label) for label in l_label]
        return report_bonds_and_angles(geometry, l_center, max_distance,
                                       flag_angles=flag_angles, flag_cif=flag_cif)

    def report_hydrogen_bonds(self, acceptors: str = "N O F Cl S", max_distance_dh: float = 1.2,
                              max_distance_ha: float = 2.6, min_angle_dha: float = 120.) -> str:
        """Hydrogen bonds D–H···A of the hydrogen (deuterium) atoms in Markdown.

        For every H or D atom of atom_site (by type_symbol) the donor D is
        the closest other atom within max_distance_dh, the acceptors A are
        the atoms of the given elements within max_distance_ha of H with
        the angle D–H···A not smaller than min_angle_dha. Distances D–H,
        H···A, D···A and the angle with standard uncertainties and the
        symmetry operations of D and A, as in the CIF loop _geom_hbond.

        Parameters
        ----------
        acceptors : str
            Elements of the acceptor atoms, separated by spaces.
        max_distance_dh : float
            Largest donor–hydrogen distance, Å.
        max_distance_ha : float
            Largest hydrogen–acceptor distance, Å.
        min_angle_dha : float
            Smallest angle D–H···A, degrees.

        Returns
        -------
        str
        """
        geometry = self.take_geometry_input()
        return report_hbonds(geometry, find_hbonds(
            geometry, [item.type_symbol for item in self.atom_site.items], acceptors,
            max_distance_dh, max_distance_ha, min_angle_dha))

    def add_distances_and_angles(self, max_distance: float = 3., flag_angles: bool = True,
                                 torsions: str = "", flag_hbonds: bool = True) -> str:
        """Store the interatomic distances, angles, torsion angles and hydrogen bonds in the crystal.

        Makes the CIF loops geom_bond (all bonds up to max_distance,
        every bond once), geom_angle (bond angles at every
        atom), geom_torsion (the given chains of four atoms) and geom_hbond
        (hydrogen bonds with the criteria of report_hydrogen_bonds) and puts them
        into the crystal, replacing the old ones, so that they are saved
        in the rcif file and can be copied into a publication CIF. The
        values carry standard uncertainties; call it again after a
        refinement. They are not parameters of the refinement.

        Parameters
        ----------
        max_distance : float
            Largest bond length, Å.
        flag_angles : bool
            Calculate the bond angles at every atom.
        torsions : str
            Torsion angles to calculate: chains of four atom labels
            separated by ';'; empty for none.
        flag_hbonds : bool
            Calculate the hydrogen bonds (when the crystal has H or D atoms).

        Returns
        -------
        str
            What was stored.
        """
        geometry = self.take_geometry_input()
        l_bond, l_angle = calc_bonds_and_angles(
            geometry, list(range(len(geometry.labels))), max_distance, flag_angles)
        l_torsion = [calc_geometry(geometry, chain) for chain in torsions.split(";")
                     if chain.strip()]
        l_hbond = (find_hbonds(geometry, [item.type_symbol for item in self.atom_site.items])
                   if flag_hbonds else [])
        d_loop = form_geometry_loops(geometry, l_bond, l_angle, l_torsion, l_hbond)
        for name in ("geom_bond", "geom_angle", "geom_torsion", "geom_hbond"):
            if name not in d_loop and self.is_attribute(name):
                self.items.remove(getattr(self, name))
        self.add_items(list(d_loop.values()))
        return (f"Crystal {self.data_name:}: {len(l_bond):} distances (up to "
                f"{max_distance:g} Å), {len(l_angle):} angles, {len(l_torsion):} "
                f"torsion angles, {len(l_hbond):} hydrogen bonds are stored "
                "(loops geom_bond, geom_angle, geom_torsion, geom_hbond).")

    def get_restraints(self) -> list:
        """Restraints for the dictionary of the refinement: (block name,
        atom indices, rotations, offsets, target, sigma) of every item of
        restr_distance, restr_angle and restr_torsion."""
        l_loop = [getattr(self, name) for name in ("restr_distance", "restr_angle", "restr_torsion")
                  if self.is_attribute(name)]
        if len(l_loop) == 0:
            return []
        geometry = self.take_geometry_input()
        factor, flag_scale = 1., False
        if self.is_attribute("restr_weight"):
            factor = float(self.restr_weight.factor)
            flag_scale = self.restr_weight.scale == "chi_sq_per_n"
        l_out = []
        for loop in l_loop:
            for item in loop.items:
                l_out.append((self.get_name(), *take_restraint_arrays(geometry, item),
                              float(item.target), float(item.target_weight_param),
                              factor, flag_scale))
        return l_out

    def define_restraint_weight(self, factor: float = 1., scale: str = "none") -> str:
        """Weight of all restraints of the crystal relative to the data in the refinement.

        The refinement adds factor * ((value - target) / sigma)^2 of every
        restraint to chi_sq. With scale 'chi_sq_per_n' the sum is also
        multiplied by chi_sq/n of the data at the start of the refinement:
        use it when chi_sq/n of the data is much larger than 1, so that the
        restraints get the weight they would have with the data sigmas
        scaled to chi_sq/n = 1. Stored in the item restr_weight.

        Parameters
        ----------
        factor : float
            Multiplier of the restraint terms; 1 keeps their own sigmas.
        scale : str
            'none' or 'chi_sq_per_n'.

        Returns
        -------
        str
        """
        if scale not in ("none", "chi_sq_per_n"):
            raise ValueError(f"scale is '{scale:}', not 'none' or 'chi_sq_per_n'.")
        if not factor >= 0.:
            raise ValueError("factor must not be negative.")
        self.add_items([RestrWeight(factor=float(factor), scale=scale)])
        s_scale = " times chi_sq/n of the data" if scale == "chi_sq_per_n" else ""
        return (f"Crystal {self.data_name:}: the restraints are weighted by "
                f"{factor:g}{s_scale:} in the refinement.")

    def add_restraint(self, atoms: str, target: str = "", sigma: float = 0.) -> str:
        """Restrain a distance, bond angle or torsion angle in the refinement (soft constraint).

        Adds a row to the loop restr_distance (2 atoms), restr_angle (3
        atoms, the vertex in the middle) or restr_torsion (4 atoms). The
        atoms are the equivalent positions closest to each other, as in
        calc_distance_or_angle. The refinement adds
        ((value - target) / sigma)^2 to chi_sq (as DFIX and DANG of SHELX);
        the target and sigma are kept as given, only diff is updated.

        Parameters
        ----------
        atoms : str
            Labels of 2, 3 or 4 atoms of atom_site, e.g. 'N1 C3'.
        target : str
            Target value, Å or degrees; empty for the present value.
        sigma : float
            Standard uncertainty of the target, Å or degrees; 0 gives
            0.01 Å for a distance, 1° for an angle, 2° for a torsion angle.

        Returns
        -------
        str
        """
        geometry = self.take_geometry_input()
        item = form_restraint_item(geometry, atoms,
                                   None if str(target).strip() == "" else float(target), sigma)
        n_atom = len(item.get_labels())
        _, loop_class, name = RESTRAINT_CLASSES[n_atom]
        if self.is_attribute(name):
            loop = getattr(self, name)
            loop.items = [old for old in loop.items
                          if old.get_labels() != item.get_labels()
                          or old.get_site_symmetry() != item.get_site_symmetry()] + [item]
        else:
            loop = loop_class()
            loop.items = [item]
            self.add_items([loop])
        unit = GEOMETRY_KINDS[n_atom][1]
        return (f"Restraint {'–'.join(item.get_labels()):} = {item.target:.4f} {unit:} "
                f"(sigma {item.target_weight_param:g} {unit:}) is in {name:}; the present "
                f"value differs by {item.diff:.4f} {unit:}.")

    def update_restraints(self) -> str:
        """Present values of the restrained distances and angles: update diff and report them.

        Writes diff = value - target into restr_distance, restr_angle and
        restr_torsion (the refinement does it at its end too) and gives a
        table with the targets, sigmas, values and their contribution
        ((value - target) / sigma)^2 to chi_sq.

        Returns
        -------
        str
        """
        l_loop = [getattr(self, name) for name in ("restr_distance", "restr_angle", "restr_torsion")
                  if self.is_attribute(name)]
        if len(l_loop) == 0:
            return (f"Crystal {self.data_name:} has no restraints (add_restraint "
                    "adds one).")
        geometry = self.take_geometry_input()
        for loop in l_loop:
            for item in loop.items:
                item.diff = calc_restraint_difference(
                    calc_restraint_item_value(geometry, item), item.target,
                    len(item.get_labels()))
        text = report_restraints(geometry, l_loop)
        if self.is_attribute("restr_weight"):
            s_scale = (" times chi_sq/n of the data" if self.restr_weight.scale == "chi_sq_per_n"
                       else "")
            text += (f"\nThe sum is weighted by {self.restr_weight.factor:g}{s_scale:} "
                     "(restr_weight).")
        return text

    def calc_adp_tensors_xyz(self):
        """Atomic displacement tensors U of the atoms in Cartesian axes.

        From ``adp_type`` of ``atom_site`` (Uiso, Biso, Uani, Bani, ...)
        and ``atom_site_aniso``, as the structure factor uses them.

        Returns
        -------
        numpy.ndarray, shape (3, 3, n_atom)
            U in Å², x || a*, z || c; NaN for atoms without displacement
            parameters (B = 0). Non-positive definite U (negative Biso,
            Uiso or a negative eigenvalue of Uani) is kept as it is.
        """
        b_iso, beta = self.calc_b_iso_beta()
        m_m = calc_m_m_by_unit_cell_parameters(
            self.cell.get_unit_cell_parameters())[0].reshape(3, 3)
        res = numpy.full((3, 3, b_iso.size), numpy.nan)
        for i_atom, (b, bb) in enumerate(zip(b_iso, beta)):
            if numpy.any(bb != 0.):
                beta_m = numpy.array([[bb[0], bb[3], bb[4]],
                                      [bb[3], bb[1], bb[5]],
                                      [bb[4], bb[5], bb[2]]], dtype=float)
                # exp(-h^T beta h): beta = 2 pi^2 Sigma_fract
                res[:, :, i_atom] = m_m @ beta_m @ m_m.transpose() / (2. * numpy.pi**2)
            elif b != 0.:
                # a negative B stays: the view and the reports mark it
                res[:, :, i_atom] = numpy.eye(3) * b / (8. * numpy.pi**2)
        return res

    def calc_susceptibility_tensors_xyz(self):
        """Susceptibility tensors of the atoms in Cartesian axes.

        From ``atom_site_susceptibility`` (given in x || a*, z || c).

        Returns
        -------
        numpy.ndarray, shape (3, 3, n_atom)
            χ in μB/T; NaN for atoms without susceptibility.
        """
        atom_label = numpy.array(self.atom_site.label, dtype=str)
        res = numpy.full((3, 3, atom_label.size), numpy.nan)
        if not self.is_attribute("atom_site_susceptibility"):
            return res
        for item in self.atom_site_susceptibility.items:
            if (item.is_attribute("chi_type") and
                    item.chi_type.lower().startswith("ciso")):
                chi = numpy.eye(3) * float(item.chi_11)
            else:
                chi = numpy.array([
                    [item.chi_11, item.chi_12, item.chi_13],
                    [item.chi_12, item.chi_22, item.chi_23],
                    [item.chi_13, item.chi_23, item.chi_33]], dtype=float)
            res[:, :, atom_label == item.label] = chi[:, :, numpy.newaxis]
        return res

    def view_structure(
            self, settings=None, interactive: bool = False, js: str = None,
            **kwargs):
        """Interactive 3D view of the crystal structure (py3Dmol).

        Needs the optional extra ``pip install cryspy[view3d]``. In a
        Jupyter notebook the returned view shows itself; with
        ``interactive=True`` sliders and check boxes for the settings are
        shown above it.

        Parameters
        ----------
        settings : StructureViewSettings
            Settings of the view; the defaults if None.
        interactive : bool
            Show widgets to change the settings (Jupyter, ipywidgets).
        js : str
            URL of 3Dmol-min.js; the py3Dmol default (CDN) if None.
        **kwargs
            Fields of ``StructureViewSettings`` to change, e.g.
            ``n_cells_a=2, show_labels=True``.

        Returns
        -------
        py3Dmol.view, or ipywidgets.VBox when ``interactive`` is True.
        """
        if settings is None:
            settings = StructureViewSettings()
        settings = dataclasses.replace(settings, **kwargs)
        if not interactive:
            scene = self.get_structure_scene(settings)
            return make_structure_view(
                scene, scene["atom_element"], scene["atom_label"],
                settings=settings, js=js)

        widgets = make_settings_widgets(settings)
        output = ipywidgets.Output()

        def redraw(change=None):
            new = StructureViewSettings(
                **{name: widget.value for name, widget in widgets.items()})
            output.clear_output(wait=True)
            with output:
                self.view_structure(settings=new, js=js).show()

        for widget in widgets.values():
            widget.observe(redraw, names="value")
        redraw()
        return ipywidgets.VBox([
            ipywidgets.HBox(list(widgets.values()),
                            layout=ipywidgets.Layout(flex_flow="row wrap")),
            output])

    def get_structure_view_html(self, settings=None, js: str = None) -> str:
        """HTML page with the 3D view of the structure (for a web view).

        Parameters
        ----------
        settings : StructureViewSettings
            Settings of the view; the defaults if None.
        js : str
            URL of 3Dmol-min.js, e.g. a local file for work offline; the
            py3Dmol default (CDN) if None.
        """
        view = self.view_structure(settings=settings, js=js)
        return make_structure_view_html(view)

    def get_flags_atom_beta(self):
        atom_site = self.atom_site
        if self.is_attribute("atom_site_aniso"):
            atom_site_aniso = self.atom_site_aniso
            l_f = []
            for item_as in atom_site.items:
                if item_as.adp_type == "Bani":
                    item_asa = atom_site_aniso[item_as.label]
                    l_f.append(
                        numpy.array(
                            [
                                item_asa.b_11_refinement,
                                item_asa.b_22_refinement,
                                item_asa.b_33_refinement,
                                item_asa.b_12_refinement,
                                item_asa.b_13_refinement,
                                item_asa.b_23_refinement,
                            ],
                            dtype=bool,
                        )
                    )
                elif item_as.adp_type == "Uani":
                    item_asa = atom_site_aniso[item_as.label]
                    l_f.append(
                        numpy.array(
                            [
                                item_asa.u_11_refinement,
                                item_asa.u_22_refinement,
                                item_asa.u_33_refinement,
                                item_asa.u_12_refinement,
                                item_asa.u_13_refinement,
                                item_asa.u_23_refinement,
                            ],
                            dtype=bool,
                        )
                    )
                else:
                    l_f.append(numpy.zeros((6,), dtype=bool))
            res = numpy.stack(l_f, axis=0).transpose()
        else:
            res = numpy.zeros((6, len(atom_site.items)), dtype=bool)
        return res

    def get_dictionary(self):
        """Form dictionary. See documentation moduel CrysPy using Jupyter notebook."""
        self.form_object()
        ddict = super().get_dictionary()
        return form_crystal_dictionary(self, ddict)

    def take_parameters_from_dictionary(
        self,
        ddict_crystal,
        l_parameter_name: list = None,
        l_sigma: list = None,
    ):
        return take_crystal_parameters_from_dictionary(
            self, ddict_crystal=ddict_crystal, l_parameter_name=l_parameter_name, l_sigma=l_sigma)

    def add_multipole_form_factor(self, atom_label: str, magnetic_ion: str = "",
                                  orbital: str = "", coefficients: str = "",
                                  kappa: float = 1.0) -> str:
        """Describe the magnetic form factor of atoms by multipoles.

        Adds a row of ``atom_rho_multipole`` for every atom (Hansen-Coppens
        model: Slater radial function of the orbital, kappa, coefficients
        P_lm of the real spherical harmonics up to l = 4; P00 = 1) and,
        when the atom has none, a row of ``atom_local_axes``: a dummy atom
        of atom_site near the atom (put there before) gives one axis, new
        dummy atoms the others (z || c, x || a*). Atoms with multipoles
        already are not changed. The multipoles replace the dipole form
        factor (atom_site_scat) of a magnetic atom, for magnetic space
        groups and for propagation vectors (magnetic superspace groups)
        alike: the form factor of every generated atom is rotated by its
        symmetry operation. The ion is ``magnetic_ion``, else the ion of
        atom_site_scat, else the type_symbol of the atom (Cu2+); the
        orbital is the open shell of the ion in the knowledge base (3d,
        4f). When the ion of atom_site_scat is of another element than
        the atom, or the ion is not magnetic (spin transferred to O2-,
        F1-: 2p), the ion or the orbital is asked from the user with the
        possible values. Give only the coefficients allowed by the site
        symmetry: they are not checked.

        Parameters
        ----------
        atom_label : str
            Labels of the magnetic atoms (atom_site), one or several separated by commas.
        magnetic_ion : str
            Ion (as Cu2+), or ions of the atoms as "Mn: Mn2+, F: F1-"; empty takes it from atom_site_scat or atom_site.
        orbital : str
            Orbital of the radial function (as 3d or 4f), or orbitals of the atoms as "Mn: 3d, F: 2p"; empty takes the
            open shell of the ion.
        coefficients : str
            Multipole coefficients besides P00 = 1, as "P20 0.1, P22 -0.05"; empty gives a spherical density.
        kappa : float
            Expansion-contraction coefficient of the radial function.

        Returns
        -------
        str
            Markdown report of the rows added.

        Adds
        ----
        atom_rho_multipole : atom_label = atom_label
            The radial function and the multipole coefficients of the atom.
        atom_local_axes : atom_label = atom_label
            The local axes of the multipoles, when the atom has none (dummy atoms in atom_site).
        """
        return add_multipole_form_factor(
            self, atom_label, magnetic_ion=magnetic_ion, orbital=orbital,
            coefficients=coefficients, kappa=kappa)

    def save_atom_rho_multipole_density_to_den(
        self,
        file_den: str = "file.den",
        Na: int = 48,
        Nb: int = 48,
        Nc: int = 48,
    ):
        """Save the multipole electron density of the atoms to a .den file.

        The density is calculated on a grid of the unit cell in the
        Cartesian coordinate system with Z along the axis c and X along the
        reciprocal axis a*.

        Parameters
        ----------
        file_den : str, optional
            The file to write.
        Na, Nb, Nc : int, optional
            Numbers of points along the axes a, b, c.
        """
        return save_crystal_multipole_density_to_den(
            self, file_den=file_den, Na=Na, Nb=Nb, Nc=Nc)

    def save_atom_rho_multipole_magnetization_density_to_den(
        self,
        file_den: str = "file.den",
        Na: int = 48,
        Nb: int = 48,
        Nc: int = 48,
    ):
        """Save the multipole magnetization density (mx, my, mz) to a .den file.

        The density is calculated on a grid of the unit cell in the
        Cartesian coordinate system with Z along the axis c and X along the
        reciprocal axis a*, from the ordered moments of the atoms.

        Parameters
        ----------
        file_den : str, optional
            The file to write.
        Na, Nb, Nc : int, optional
            Numbers of points along the axes a, b, c.
        """
        return save_crystal_multipole_magnetization_density_to_den(
            self, file_den=file_den, Na=Na, Nb=Nb, Nc=Nc)
