"""Description of Diffrn class."""


from typing import NoReturn

import numpy

from cryspy.A_functions_base.extinction import (
    calc_extinction_sphere,
)
from cryspy.A_functions_base.flip_ratio import (
    calc_flip_ratio_by_structure_factors,
)
from cryspy.A_functions_base.function_1_roots import calc_roots
from cryspy.A_functions_base.matrix_operations import (
    calc_vector_product_v1_v2_v1,
)
from cryspy.A_functions_base.optional_import import optional_module
from cryspy.A_functions_base.structure_factor import calc_f_m_perp_by_sft
from cryspy.A_functions_base.unit_cell import (
    calc_eq_ccs_by_unit_cell_parameters,
    calc_volume_uc_by_unit_cell_parameters,
)
from cryspy.B_parent_classes.cl_2_loop import LoopN
from cryspy.B_parent_classes.cl_3_data import DataN
from cryspy.C_item_loop_classes.cl_1_chi2 import Chi2
from cryspy.C_item_loop_classes.cl_1_diffrn_radiation import DiffrnRadiation
from cryspy.C_item_loop_classes.cl_1_diffrn_refln import DiffrnReflnL
from cryspy.C_item_loop_classes.cl_1_exptl_absorpt import ExptlAbsorpt, ExptlCrystal
from cryspy.C_item_loop_classes.cl_1_extinction import Extinction
from cryspy.C_item_loop_classes.cl_1_jana_twin import JanaTwinL
from cryspy.C_item_loop_classes.cl_1_magnetic_domain import (
    MagneticDomain,
    MagneticDomainL,
)
from cryspy.C_item_loop_classes.cl_1_phase import Phase
from cryspy.C_item_loop_classes.cl_1_refine_ls import RefineLs
from cryspy.C_item_loop_classes.cl_1_refln import ReflnL
from cryspy.C_item_loop_classes.cl_1_refln_susceptibility import (
    ReflnSusceptibilityL,
)
from cryspy.C_item_loop_classes.cl_1_setup import Setup
from cryspy.C_item_loop_classes.cl_2_diffrn_orient_matrix import (
    DiffrnOrientMatrix,
)
from cryspy.D_functions_item_loop.function_1_magnetic_k import (
    calc_magnetic_domain_matrices,
    form_magnetic_domain_operations,
)
from cryspy.E_data_classes.cl_1_crystal import Crystal

__author__ = "ikibalin"
__version__ = "2020_08_19"
plt = optional_module("matplotlib.pyplot")


def derivative(f, x, dx=1e-6, n=1):
    if n == 1:
        return (f(x + dx) - f(x - dx)) / (2 * dx)
    elif n == 2:
        return (f(x + dx) - 2 * f(x) + f(x - dx)) / (dx**2)
    else:
        raise NotImplementedError("Only n=1 or n=2 supported")


class Diffrn(DataN):
    """
    Single diffraction experiment with polarized neutrons.

    Data items in the DIFFRN category record details about
    single diffraction measurements.

    Methods
    -------
        - estimate_FM
        - plots
        - plot_circles_fm
        - report


    Attributes
    ----------
        - setup (mandatory)
        - diffrn_radiation (mandatory)
        - diffrn_orient_matrix (mandatory)
        - diffrn_refln (mandatory)
        - extinction
        - exptl_absorpt, exptl_crystal (absorption correction)
        - phase
        - refln_#phase_name
        - refln_susceptibility_#phase_name
        - refine_ls
    """

    CLASSES_MANDATORY = (Setup, DiffrnOrientMatrix, DiffrnReflnL)
    CLASSES_OPTIONAL = (
        DiffrnRadiation,
        Extinction,
        Phase,
        ReflnL,
        ReflnSusceptibilityL,
        RefineLs,
        Chi2,
        JanaTwinL,
        MagneticDomainL,
        ExptlAbsorpt,
        ExptlCrystal,
    )

    CLASSES = CLASSES_MANDATORY + CLASSES_OPTIONAL

    PREFIX = "diffrn"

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

    def estimate_FM(  # noqa: C901, PLR0912, PLR0915
        self,
        crystal: Crystal,
        max_abs_f_mag: float = 5,
        delta_f_mag: float = 0.001,
        flag_lambdaover2_correction: bool = False,
        flag_isotropic_moment: bool = True,
    ):
        """
        Estimate magnetic structure factor.

        The method calculates magnetic structure factors (only real part) from
        flipping ratios based on given crystal structure.
        The crystal structure should be centrosymmetric
        """
        setup = self.setup
        field_norm = setup.field

        diffrn_refln = self.diffrn_refln
        index_h = diffrn_refln.numpy_index_h
        index_k = diffrn_refln.numpy_index_k
        index_l = diffrn_refln.numpy_index_l
        index_hkl = numpy.stack([index_h, index_k, index_l], axis=0)
        fr_exp = diffrn_refln.numpy_fr
        fr_sigma = diffrn_refln.numpy_fr_sigma

        diffrn_radiation = self.diffrn_radiation
        polarization = diffrn_radiation.polarization
        flipper_efficiency = diffrn_radiation.efficiency

        diffrn_orient_matrix = self.diffrn_orient_matrix
        u_matrix = diffrn_orient_matrix.u
        magnetic_field = field_norm * u_matrix[2, :]

        refln = crystal.calc_refln(index_hkl)
        f_nucl = numpy.array(refln.f_calc, dtype=complex)

        cell = crystal.cell
        unit_cell_parameters = cell.get_unit_cell_parameters()
        sthovl = cell.calc_sthovl(index_hkl[0], index_hkl[1], index_hkl[2])
        eq_ccs, dder_eq_ccs = calc_eq_ccs_by_unit_cell_parameters(
            index_hkl, unit_cell_parameters, flag_unit_cell_parameters=False
        )

        if (
            setup.is_attribute("ratio_lambdaover2")
            & flag_lambdaover2_correction
        ):
            ratio_lambdaover2 = setup.ratio_lambdaover2
            flag_lambdaover2 = True
        else:
            ratio_lambdaover2 = None
            flag_lambdaover2 = False

        if flag_lambdaover2 & flag_lambdaover2_correction:
            index_2hkl = 2 * index_hkl
            f_nucl_2hkl = crystal.calc_f_nucl(index_2hkl)
        else:
            f_nucl_2hkl = None

        if flag_lambdaover2 & flag_lambdaover2_correction:
            sft_2hkl, dder_sft_2hkl = crystal.calc_structure_factor_tensor_ccs(
                index_2hkl
            )

            fm_perp_loc_2hkl, dder_f_m_perp = calc_f_m_perp_by_sft(
                sft_2hkl,
                magnetic_field,
                eq_ccs,
                flag_sft_ccs=False,
                flag_magnetic_field=False,
                flag_eq_ccs=False,
            )

        else:
            fm_perp_loc_2hkl = None

        def func_extinction(ind_hkl, f_sq, flag_f_sq: bool = False):
            model = self.extinction.model
            radius = self.extinction.radius
            mosaicity = self.extinction.mosaicity
            volume_unit_cell = calc_volume_uc_by_unit_cell_parameters(
                unit_cell_parameters
            )[0]
            wavelength = self.setup.wavelength
            cos_2theta = 1.0 - 2 * numpy.square(sthovl[ind_hkl] * wavelength)
            flag_radius = True
            flag_mosaicity = True
            flag_volume_unit_cell = True
            flag_cos_2theta = True
            flag_wavelength = True
            return calc_extinction_sphere(
                f_sq,
                radius,
                mosaicity,
                volume_unit_cell,
                cos_2theta,
                wavelength,
                model,
                flag_f_sq=flag_f_sq,
                flag_radius=flag_radius,
                flag_mosaicity=flag_mosaicity,
                flag_volume_unit_cell=flag_volume_unit_cell,
                flag_cos_2theta=flag_cos_2theta,
                flag_wavelength=flag_wavelength,
            )

        f_mag_model = crystal.calc_f_mag(index_hkl, magnetic_field)
        if flag_isotropic_moment:
            eq_mag_model = numpy.expand_dims(
                u_matrix[2, :], axis=1
            ) * numpy.ones(index_hkl.shape, dtype=float)
        else:
            norm_f_mag_model = numpy.sqrt(
                ((f_mag_model * f_mag_model.conjugate()).real).sum(axis=0)
            )
            flag_zero = norm_f_mag_model < 0.0001
            norm_f_mag_model[flag_zero] = 1.0
            eq_mag_model = f_mag_model / norm_f_mag_model
            eq_mag_model[0][flag_zero] = u_matrix[2, 0]
            eq_mag_model[1][flag_zero] = u_matrix[2, 1]
            eq_mag_model[2][flag_zero] = u_matrix[2, 2]

        def function_to_find_fm(f_mag, i_hkl):
            """Calc flip ratio.

            Parameters
            ----------
            f_mag : float
                in muB.

            Returns
            -------
            flip_ratio : float
                flip ratio.
            """
            mag_loc_1 = eq_mag_model[0, i_hkl] * f_mag * 0.2695
            mag_loc_2 = eq_mag_model[1, i_hkl] * f_mag * 0.2695
            mag_loc_3 = eq_mag_model[2, i_hkl] * f_mag * 0.2695

            mag_loc = numpy.stack([mag_loc_1, mag_loc_2, mag_loc_3], axis=0)

            f_m_perp, dder_fm_perp_loc = calc_vector_product_v1_v2_v1(
                eq_ccs[:, i_hkl], mag_loc, flag_v1=False, flag_v2=False
            )

            def func_ext_2(f_sq, flag_f_sq: bool = False):
                return func_extinction(i_hkl, f_sq, flag_f_sq=flag_f_sq)

            axis_z = u_matrix[2, :]
            f_r, dder_f_r = calc_flip_ratio_by_structure_factors(
                polarization,
                flipper_efficiency,
                f_nucl[i_hkl],
                f_m_perp,
                axis_z,
                func_extinction=func_ext_2,
                c_lambda2=ratio_lambdaover2,
                f_nucl_2hkl=f_nucl_2hkl,
                f_m_perp_2hkl=fm_perp_loc_2hkl,
                flag_beam_polarization=False,
                flag_flipper_efficiency=False,
                flag_f_nucl=False,
                flag_f_m_perp=False,
                flag_c_lambda2=False,
                flag_f_nucl_2hkl=False,
                flag_f_m_perp_2hkl=False,
            )

            return f_r

        lFMans, lFMansMin = [], []
        lFMansMin_sigma = []
        for _ind in range(fr_exp.size):

            def f(x, _ind=_ind):
                return function_to_find_fm(x, _ind) - fr_exp[_ind]

            FMans = calc_roots(
                f,
                -1 * max_abs_f_mag - delta_f_mag,
                max_abs_f_mag + delta_f_mag,
            )
            lFMans.append(FMans)
            if len(FMans) == 0:
                lFMansMin.append(None)
                lFMansMin_sigma.append(None)
            else:
                FMans_min = min(FMans)
                lFMansMin.append(FMans_min)
                der1 = float(derivative(f, FMans_min, 0.1, 1).squeeze())
                f_mag_sigma = abs(fr_sigma[_ind] / der1)
                lFMansMin_sigma.append(f_mag_sigma)

        ls_out = [f"loop_{crystal.data_name:}"]
        ls_out.append("_estimate_index_h\n_estimate_index_k")
        ls_out.append("_estimate_index_l")
        if flag_isotropic_moment:
            ls_out.append("_estimate_F_M\n_estimate_F_M_sigma")
            ls_out.append("_estimate_aFz_model\n_estimate_bFz_model")
            ls_out.append("_estimate_aF_M_diff")
        else:
            ls_out.append("_estimate_aFx_M\n_estimate_bFx_M")
            ls_out.append("_estimate_aFy_M\n_estimate_bFy_M")
            ls_out.append(
                "_estimate_aFz_M\n_estimate_bFz_M\n_estimate_F_M_sigma"
            )
            ls_out.append("_estimate_aFx_model\n_estimate_bFx_model")
            ls_out.append("_estimate_aFy_model\n_estimate_bFy_model")
            ls_out.append("_estimate_aFz_model\n_estimate_bFz_model")
        inv_u = numpy.linalg.inv(u_matrix)
        if flag_isotropic_moment:
            for ind_h, ind_k, ind_l, f_mag, f_sig, f_mag_m in zip(
                index_h,
                index_k,
                index_l,
                lFMansMin,
                lFMansMin_sigma,
                f_mag_model.transpose(),
            ):
                f_mm = numpy.matmul(inv_u, f_mag_m) / 0.2695
                try:
                    ls_out.append(
                        f"{ind_h:} {ind_k:} {ind_l:} {f_mag:.3f}  {f_sig:.3f} {f_mm[2].real:.3f} {f_mm[2].imag:.3f} "
                        f"{f_mm[2].real - f_mag:.3f}"
                    )
                except (TypeError, ValueError):  # a reflection without an estimate (None)
                    ls_out.append(f"{ind_h:} {ind_k:} {ind_l:} . . . . .")
        else:
            for ind_h, ind_k, ind_l, f_mag, f_sig, eq_mag_m, f_mag_m in zip(
                index_h,
                index_k,
                index_l,
                lFMansMin,
                lFMansMin_sigma,
                eq_mag_model.transpose(),
                f_mag_model.transpose(),
            ):
                try:
                    f_vm = f_mag * numpy.matmul(inv_u, eq_mag_m)
                    f_mm = numpy.matmul(inv_u, f_mag_m) / 0.2695
                    ls_out.append(
                        f"{ind_h:} {ind_k:} {ind_l:} {f_vm[0].real:.3f} {f_vm[0].imag:.3f} {f_vm[1].real:.3f} "
                        f"{f_vm[1].imag:.3f} "
                        f"{f_vm[2].real:.3f} {f_vm[2].imag:.3f}  {f_sig:.3f} {f_mm[0].real:.3f} {f_mm[0].imag:.3f} "
                        f"{f_mm[1].real:.3f} {f_mm[1].imag:.3f} {f_mm[2].real:.3f} {f_mm[2].imag:.3f}"
                    )
                except (TypeError, ValueError):  # a reflection without an estimate (None)
                    ls_out.append(
                        f"{ind_h:} {ind_k:} {ind_l:} . . . . . . . . . . . . ."
                    )
        res = LoopN.from_cif("\n".join(ls_out))
        return res

    def apply_constraints(self):
        """Apply constraints."""
        pass

    def define_magnetic_domains(self, crystal: Crystal,
                                flag_refine: bool = False) -> str:
        """Add the magnetic domains of a magnetic crystal.

        The domains are the cosets of the magnetic group in the
        paramagnetic grey group (``parent_space_group`` or ``space_group``
        with time reversal; Friedel pairs merged, see
        ``Crystal.report_magnetic_domains``). They are written as the loop
        ``magnetic_domain``: one magnetic operation ("x,y,z,-1") per domain
        except the first one, equal fractions. The structural twins of
        ``jana_twin`` are kept: the intensity is summed over every twin
        with every magnetic domain. The nuclear intensities do not change,
        since every domain operation is a symmetry of the paramagnetic
        crystal.

        Parameters
        ----------
        crystal : Crystal
            Magnetic crystal: a superspace group (propagation vector) or a
            magnetic space group (k = 0).
        flag_refine : bool
            Refine the domain fractions?

        Returns
        -------
        str
            Short report.

        Adds
        ----
        magnetic_domain
            The operations of the magnetic domains (they follow from the
            magnetic group of the crystal) with equal fractions.
        """
        l_operation = form_magnetic_domain_operations(crystal)
        n_domain = len(l_operation)
        self.items[:] = [item for item in self.items if not isinstance(item, MagneticDomainL)]
        text_removed = self._remove_domains_from_jana_twin(crystal)
        if n_domain == 1:
            return "One magnetic domain: no magnetic_domain loop is needed." + text_removed
        l_domain = []
        for i_domain, operation_xyz in enumerate(l_operation[1:]):
            domain = MagneticDomain(id=str(i_domain + 2), operation_xyz=operation_xyz,
                                    fraction=round(1. / n_domain, 6))
            domain.fraction_refinement = bool(flag_refine)
            l_domain.append(domain)
        loop_domain = MagneticDomainL()
        loop_domain.items = l_domain
        self.add_items([loop_domain])
        n_twin = len(self.jana_twin.items) + 1 if self.is_attribute("jana_twin") else 1
        text_twins = (f" They are combined with {n_twin - 1} structural twins of jana_twin "
                      f"({n_twin * n_domain} domains in total)." if n_twin > 1 else "")
        return (f"{n_domain} magnetic domains of {crystal.data_name} added as magnetic_domain "
                f"({', '.join(l_operation[1:])}; equal fractions"
                + (", refined)." if flag_refine else ").") + text_twins + text_removed)

    def _remove_domains_from_jana_twin(self, crystal: Crystal) -> str:
        """Remove from jana_twin the twins that are magnetic domains (written
        there by older versions); the text for the report."""
        if not self.is_attribute("jana_twin"):
            return ""
        matrices = calc_magnetic_domain_matrices(crystal)[:, 1:]
        l_kept = []
        for item in self.jana_twin.items:
            matrix = numpy.array([[getattr(item, f"matrix_{i}{j}") for j in (1, 2, 3)]
                                  for i in (1, 2, 3)], dtype=float).flatten()
            if not numpy.any(numpy.all(numpy.isclose(
                    matrices, matrix[:, numpy.newaxis], atol=1e-6), axis=0)):
                l_kept.append(item)
        n_removed = len(self.jana_twin.items) - len(l_kept)
        if n_removed == 0:
            return ""
        if l_kept:
            self.jana_twin.items[:] = l_kept
        else:
            self.items[:] = [item for item in self.items if not isinstance(item, JanaTwinL)]
        return (f" {n_removed} twins of jana_twin equal to magnetic domains were removed "
                "(magnetic domains are now in magnetic_domain).")

    def plots(self):
        l_res = []
        if self.is_attribute("diffrn_refln"):
            diffrn_refln = self.diffrn_refln
            flag_asymmetry = False
            if self.is_attribute("chi2"):
                chi2 = self.chi2
                if chi2.is_attribute("asymmetry"):
                    # IK: Asymetry parameter only for FR and not for Intensity
                    # probably later it can be changed and instead of intensity use square root of intensity
                    # but there are potential problem with negative intensities
                    flag_asymmetry = chi2.asymmetry and diffrn_refln.is_attribute("fr")

            if flag_asymmetry:
                fig_ax = diffrn_refln.plot_asymmetry_vs_asymmetry_calc()
            elif diffrn_refln.is_attribute("fr"):
                fig_ax = diffrn_refln.plot_fr_vs_fr_calc()
            else:
                fig_ax = diffrn_refln.plot_intensity_vs_intensity_calc()

            if fig_ax is not None:
                fig, ax = fig_ax
                ax.set_title(self.data_name + " - " + ax.title.get_text())
                l_res.append((fig, ax))
            fig_ax = self.plot_circles_fm()
            if fig_ax is not None:
                l_res.append(fig_ax)
        return l_res

    def plot_circles_fm(self):  # noqa: PLR0915
        flag = self.is_attribute("diffrn_refln")
        if not flag:
            return None
        # The plot is built from flip ratios; unpolarised data (intensity) have no fr.
        diffrn_refln = self.diffrn_refln
        if not (diffrn_refln.is_attribute("fr") and diffrn_refln.is_attribute("fr_calc")):
            return None
        flag = self.is_attribute("phase")
        if not flag:
            return None
        refln_name = f'refln_{self.phase.label:}'
        flag = self.is_attribute(refln_name)
        if not flag:
            return None

        l_data = []
        for item_fr, item_n in zip(self.diffrn_refln.items, getattr(self, refln_name).items):
            if item_fr.index_h != item_n.index_h:
                continue
            elif item_fr.index_k != item_n.index_k:
                continue
            elif item_fr.index_l != item_n.index_l:
                continue
            l_data.append(
                (
                    item_fr.index_h,
                    item_fr.index_k,
                    item_fr.index_l,
                    item_fr.fr,
                    item_fr.fr_calc,
                    item_n.a_calc,
                    item_n.b_calc,
                )
            )
        np_data = numpy.array(
            l_data,
            dtype=[
                ("h", int),
                ("k", int),
                ("l", int),
                ("fr", float),
                ("fr_calc", float),
                ("a_calc", float),
                ("b_calc", float),
            ],
        )
        asym = (np_data['fr'] - 1)/(np_data['fr'] + 1)
        asym_calc = (np_data['fr_calc'] - 1)/(np_data['fr_calc'] + 1)
        y = asym * np_data['a_calc']
        y_calc = asym_calc * np_data['a_calc']
        fig, ax = plt.subplots(figsize=(6, 6))
        ax = fig.add_subplot(projection='3d')
        ax.set_proj_type('ortho')
        max_size = 700
        sizes = max_size * (numpy.abs(y) / numpy.max(y))
        sizes_model = max_size * (numpy.abs(y_calc) / numpy.max(y))
        ax.set_aspect('equal')

        flag_plus = y>0
        flag_model_plus = y_calc > 0
        diff_h = np_data['h'].max()-np_data['h'].min()
        diff_k = np_data['k'].max()-np_data['k'].min()
        diff_l = np_data['l'].max()-np_data['l'].min()
        x,y,z=np_data['h'],np_data['k'],np_data['l']
        x_label, y_label, z_label = "Index H", "Index K", "Index L"

        if diff_l <= min([diff_h, diff_k]):
            ax.view_init(elev=-90, azim=0)
        elif diff_h <= min([diff_k, diff_l]):
            ax.view_init(elev=0, azim=0)
        else:
            ax.view_init(elev=0, azim=-90)

        # Predefined ticks
        xticks = numpy.arange(x.min(), x.max()+1, 1)
        yticks = numpy.arange(y.min(), y.max()+1, 1)
        zticks = numpy.arange(z.min(), z.max()+1, 1)

        ax.set_xticks(xticks)
        ax.set_yticks(yticks)
        ax.set_zticks(zticks)

        # # Draw 3D grid lines manually
        # for x0 in xticks:
        #     ax.plot([x0, x0], [yticks[0], yticks[-1]], [zticks[0], zticks[0]],
        #             color='gray', alpha=0.4)
        #     ax.plot([x0, x0], [yticks[0], yticks[0]], [zticks[0], zticks[-1]],
        #             color='gray', alpha=0.4)

        # for y0 in yticks:
        #     ax.plot([xticks[0], xticks[-1]], [y0, y0], [zticks[0], zticks[0]],
        #             color='gray', alpha=0.4)
        #     ax.plot([xticks[0], xticks[0]], [y0, y0], [zticks[0], zticks[-1]],
        #             color='gray', alpha=0.4)

        # for z0 in zticks:
        #     ax.plot([xticks[0], xticks[-1]], [yticks[0], yticks[0]], [z0, z0],
        #             color='gray', alpha=0.4)
        #     ax.plot([xticks[0], xticks[0]], [yticks[0], yticks[-1]], [z0, z0],
        #             color='gray', alpha=0.4)

        ax.scatter(x[flag_plus], y[flag_plus], z[flag_plus], s=sizes[flag_plus], c="salmon", alpha=1, edgecolor=None)
        ax.scatter(
            x[~flag_plus], y[~flag_plus], z[~flag_plus], s=sizes[~flag_plus], c="lightskyblue", alpha=1, edgecolor=None
        )

        ax.scatter(
            x[flag_model_plus],
            y[flag_model_plus],
            z[flag_model_plus],
            s=sizes_model[flag_model_plus],
            facecolors="none",
            edgecolor="crimson",
            marker="o",
            alpha=1.0,
            linewidths=2,
        )
        ax.scatter(
            x[~flag_model_plus],
            y[~flag_model_plus],
            z[~flag_model_plus],
            s=sizes_model[~flag_model_plus],
            facecolors="none",
            edgecolor="blue",
            marker="o",
            alpha=0.5,
            linewidths=2,
        )
        ax.grid(True, which='both', linestyle='--', linewidth=0.7)
        ax.set_xlabel(x_label)
        ax.set_ylabel(y_label)
        ax.set_zlabel(z_label)
        ax.set_title(r"$\Re (F_M) \sim \Re (F_N) \cdot (R-1)/(R+1)$")
        fig.tight_layout()
        return (fig, ax)

    def report(self):
        if self.is_attribute("diffrn_refln"):
            diffrn_refln = self.diffrn_refln
            rep_1 = diffrn_refln.report_agreement_factor_exp()
            rep_2 = ""
            if self.is_attribute("diffrn_orient_matrix"):
                ub_matrix = self.diffrn_orient_matrix
                if ub_matrix.is_defined():
                    cell = ub_matrix.cell
                    rep_2 = diffrn_refln.report_chi_sq_exp(cell=cell)
            if rep_2 == "":
                rep_2 = diffrn_refln.report_chi_sq_exp()
            ls_out = [rep for rep in (rep_1, rep_2) if rep != ""]
            if self.is_attribute("refine_ls"):
                ls_out.append(self.refine_ls.report())
            return "\n\n".join(ls_out)
        return ""

    def get_dictionary(self):
        """Form dictionary. See documentation moduel CrysPy using Jupyter notebook."""
        ddict = super().get_dictionary()

        keys = ddict.keys()
        if ("magnetic_field" in keys) and ("matrix_u" in keys):
            ddict["magnetic_field"] = (
                ddict["magnetic_field"] * ddict["matrix_u"][6:]
            )

        return ddict

    def take_parameters_from_dictionary(  # noqa: C901, PLR0912, PLR0915
        self, ddict_diffrn, l_parameter_name: list = None, l_sigma: list = None
    ):
        keys = ddict_diffrn.keys()
        if l_parameter_name is not None:
            parameter_label = [hh[0] for hh in l_parameter_name]
        else:
            parameter_label = []
        if "beam_polarization" in keys:
            self.diffrn_radiation.polarization = ddict_diffrn[
                "beam_polarization"
            ]
        if "flipper_efficiency" in keys:
            self.diffrn_radiation.efficiency = ddict_diffrn[
                "flipper_efficiency"
            ]
        if "extinction_mosaicity" in keys:
            self.extinction.mosaicity = ddict_diffrn["extinction_mosaicity"]
        if "extinction_q_hh" in keys:
            self.extinction.q_hh = ddict_diffrn["extinction_q_hh"]
        if "extinction_q_kk" in keys:
            self.extinction.q_kk = ddict_diffrn["extinction_q_kk"]
        if "extinction_q_ll" in keys:
            self.extinction.q_ll = ddict_diffrn["extinction_q_ll"]
        if "extinction_q_hk" in keys:
            self.extinction.q_hk = ddict_diffrn["extinction_q_hk"]
        if "extinction_q_hl" in keys:
            self.extinction.q_hl = ddict_diffrn["extinction_q_hl"]
        if "extinction_q_kl" in keys:
            self.extinction.q_kl = ddict_diffrn["extinction_q_kl"]
        if "extinction_radius" in keys:
            self.extinction.radius = ddict_diffrn["extinction_radius"]
        if "phase_scale" in keys:
            self.phase.scale = ddict_diffrn["phase_scale"]
        if "c_lambda2" in keys and self.is_attribute("setup"):
            ratio_lambdaover2 = float(numpy.atleast_1d(ddict_diffrn["c_lambda2"])[0])
            # NaN stands for a ratio not given in the setup ("."): keep it undefined
            if not numpy.isnan(ratio_lambdaover2):
                self.setup.ratio_lambdaover2 = ratio_lambdaover2

        if len(parameter_label) > 0:
            for name, sigma in zip(l_parameter_name, l_sigma):
                if name[0] == "wavelength":
                    self.setup.wavelength_sigma = float(sigma)
                if name[0] == "beam_polarization":
                    self.diffrn_radiation.polarization_sigma = float(sigma)
                if name[0] == "flipper_efficiency":
                    self.diffrn_radiation.efficiency_sigma = float(sigma)
                if name[0] == "extinction_mosaicity":
                    self.extinction.mosaicity_sigma = float(sigma)
                if name[0] == "extinction_radius":
                    self.extinction.radius_sigma = float(sigma)
                if name[0] == "extinction_q_hh":
                    self.extinction.q_hh_sigma = float(sigma)
                if name[0] == "extinction_q_kk":
                    self.extinction.q_kk_sigma = float(sigma)
                if name[0] == "extinction_q_ll":
                    self.extinction.q_ll_sigma = float(sigma)
                if name[0] == "extinction_q_hk":
                    self.extinction.q_hk_sigma = float(sigma)
                if name[0] == "extinction_q_hl":
                    self.extinction.q_hl_sigma = float(sigma)
                if name[0] == "extinction_q_kl":
                    self.extinction.q_kl_sigma = float(sigma)
                if name[0] == "phase_scale":
                    self.phase.scale_sigma = float(sigma)
                if name[0] == "c_lambda2":
                    self.setup.ratio_lambdaover2_sigma = float(sigma)
                if name[0] == "twin_fraction":
                    self.jana_twin.items[name[1][0]].fraction_sigma = float(
                        sigma
                    )
                    self.jana_twin.items[name[1][0]].fraction = float(
                        ddict_diffrn["twin_fraction"][name[1][0]]
                    )
                if name[0] == "magnetic_domain_fraction":
                    item = self.magnetic_domain.items[name[1][0]]
                    item.fraction_sigma = float(sigma)
                    item.fraction = float(
                        ddict_diffrn["magnetic_domain_fraction"][name[1][0]])

        for name in ("exptl_absorpt", "exptl_crystal"):
            if self.is_attribute(name):
                getattr(self, name).take_parameters_from_dictionary(
                    ddict_diffrn, l_parameter_name=list(l_parameter_name or []),
                    l_sigma=list(l_sigma) if l_sigma is not None else [])

        if ("iint_plus" in keys) and ("iint_minus" in keys):
            diffrn_refln = self.diffrn_refln
            if diffrn_refln.is_attribute("fr"):
                diffrn_refln.numpy_fr_calc = (
                    ddict_diffrn["iint_plus"] / ddict_diffrn["iint_minus"]
                )
            else:
                diffrn_refln.numpy_intensity_calc = ddict_diffrn[
                    "intensity_calc"
                ]
            diffrn_refln.numpy_to_items()

        l_dict_diffrn_out_keys = [
            hh for hh in keys if hh.startswith("dict_in_out_hkl_")
        ]
        for dict_diffrn_out_keys in l_dict_diffrn_out_keys:
            phase_name = dict_diffrn_out_keys[len("dict_in_out_hkl_") :]
            dict_in_out_hkl = ddict_diffrn[dict_diffrn_out_keys]
            dict_in_out_hkl_keys = dict_in_out_hkl.keys()
            l_refln = []
            if ("f_nucl" in dict_in_out_hkl_keys) and (
                "index_hkl" in dict_in_out_hkl_keys
            ):
                index_hkl = dict_in_out_hkl["index_hkl"]
                refln = ReflnL(loop_name=phase_name)
                refln.numpy_index_h = index_hkl[0]
                refln.numpy_index_k = index_hkl[1]
                refln.numpy_index_l = index_hkl[2]
                refln.numpy_a_calc = dict_in_out_hkl["f_nucl"].real
                refln.numpy_b_calc = dict_in_out_hkl["f_nucl"].imag
                refln.numpy_sintlambda = dict_in_out_hkl["sthovl"]
                refln.numpy_to_items()
                l_refln.append(refln)
            self.add_items(l_refln)
