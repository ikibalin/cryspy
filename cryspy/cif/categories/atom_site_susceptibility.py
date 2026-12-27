"""Susceptibility of the atom sites: AtomSiteSusceptibility, AtomSiteSusceptibilityL."""

import numpy

import cryspy.numerics.crystallography.local_susceptibility as local_susceptibility
from cryspy.cif.base.itemn import ItemN
from cryspy.cif.base.loopn import LoopN
from cryspy.cif.categories.site_tensor import SiteTensorItem, SiteTensorLoop

na = numpy.newaxis


class AtomSiteSusceptibility(SiteTensorItem, ItemN):
    """Magnetic susceptibility of the atoms (paramagnetic ions) in μB/T:
the moment induced by the field is linear in it, m = chi H.

One row per atom of atom_site (the same label). The tensor is given in
the Cartesian system x || a*, z || c: isotropic (type Ciso, the value
chi_11) or anisotropic (type Cani, the components allowed by the symmetry
of the site).
    """

    TENSOR_NAME = "chi"
    TENSOR_CIF = "chi"
    TYPE_VALUES = ("Ciso", "Cani")
    D_KEYS = {"label": "atom_para_label", "index": "atom_para_index",
              "tensor": "atom_para_susceptibility", "flags": "flags_atom_para_susceptibility",
              "sc": "atom_para_sc_chi"}
    PREFIX = "atom_site_susceptibility"
    REQUIRED_CATEGORIES = ("atom_site_scat", )

    def calc_main_axes_of_magnetization_ellipsoid(self, cell):
        """Susceptibility along the main axes of magnetization ellipsoid.

        Arguments
        ---------
            - cell

        Output
        ------
            - moments is main axes of ellipsoid in mu_B/T
            - moments_sigma is sigmas for main axes of ellipsoid
            - eig_fields is directions of the field along the main axes:
                for moments[0] direction is eig_fields[:, 0], ...
            - eig_moments is the moments induced by a field of 1 T along
              them (columns), in mu_B

        The main axes are given in Cartezian coordinate system (x||a*, z||c).
        """

        ucp = numpy.array([
            cell.length_a, cell.length_b, cell.length_c,
            cell.angle_alpha*numpy.pi/180., cell.angle_beta*numpy.pi/180.,
            cell.angle_gamma*numpy.pi/180.], dtype=float)

        q_rn = numpy.array([
            self.chi_11, self.chi_22, self.chi_33,
            self.chi_12, self.chi_13, self.chi_23], dtype=float)

        # FIXME: add errorbars calculations

        moments, eig_fields, eig_moments = local_susceptibility.calc_magnetization_ellipsoid_axes(
            q_rn, ucp)

        moments_sigma = numpy.zeros_like(moments)
        return moments, moments_sigma, eig_fields, eig_moments


class AtomSiteSusceptibilityL(SiteTensorLoop, LoopN):
    """Magnetic susceptibility of the atoms (paramagnetic ions) in μB/T:
the moment induced by the field is linear in it, m = chi H.

One row per atom of atom_site (the same label). The tensor is given in
the Cartesian system x || a*, z || c: isotropic (type Ciso, the value
chi_11) or anisotropic (type Cani, the components allowed by the symmetry
of the site).
    """

    ITEM_CLASS = AtomSiteSusceptibility

    def calc_main_axes_of_magnetization_ellipsoid(self, cell):
        """Susceptibility along the main axes of magnetization ellipsoid.

        Arguments
        ---------
            - cell

        Output
        ------
            - l_moments is main axes of ellipsoid in mu_B/T for each atom
            - l_moments_sigma is sigmas for main axes of ellipsoid for each
              atom
            - l_eig_fields is directions of the field along the main axes
              for each atom: for moments[0] direction is eig_fields[:, 0], ...
            - l_eig_moments is the moments induced by a field of 1 T along
              them (columns) for each atom, in mu_B

        The main axes are given in Cartezian coordinate system (x||a*, z||c).
        """
        l_moments, l_moments_sigma, l_eig_fields, l_eig_moments = [], [], [], []
        for item in self.items:
            moments, moments_sigma, eig_fields, eig_moments = \
                item.calc_main_axes_of_magnetization_ellipsoid(cell)
            l_moments.append(moments)
            l_moments_sigma.append(moments_sigma)
            l_eig_fields.append(eig_fields)
            l_eig_moments.append(eig_moments)
        return l_moments, l_moments_sigma, l_eig_fields, l_eig_moments
