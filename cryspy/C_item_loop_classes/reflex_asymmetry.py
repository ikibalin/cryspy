"""Asymmetry of the Bragg reflections of a powder diffractometer (p1, p2,
p3, p4 of FullProf), shared by pd_instr_reflex_asymmetry and
pd2d_instr_reflex_asymmetry. The classes here are mixins: the categories
(ItemN, LoopN) take them as first base classes.
"""
import numpy

from cryspy.A_functions_base.function_1_objects import form_items_by_dictionary
from cryspy.A_functions_base.powder_diffraction_const_wavelength import calc_asymmetry_factor


class ReflexAsymmetryItem:
    """Parameters p1, p2, p3, p4 of the asymmetry."""

    def __init__(self, **kwargs):
        super().__init__()
        self.__dict__["D_MIN"] = {"ttheta": 0}
        self.__dict__["D_MAX"] = {}
        for key, attr in self.D_DEFAULT.items():
            setattr(self, key, attr)
        for key, attr in kwargs.items():
            setattr(self, key, attr)

    def calc_asymmetry(self, tth, tth_hkl, fwhm):
        """Asymmetry factor of the reflections at tth_hkl (n_hkl,) with
        the widths fwhm (n_hkl,) at the points tth (n_point,), all in
        degrees; shape (n_point, n_hkl).

        1 + (p1 F_a(z) + p2 F_b(z)) / tan(theta) + (p3 F_a(z) + p4 F_b(z))
        / tan(2 theta), z = (tth - tth_hkl) / fwhm (FullProf Manual, the
        Berar-Baldinozzi function).
        """
        z_hkl = (numpy.asarray(tth, dtype=float)[numpy.newaxis, :] -
                 numpy.asarray(tth_hkl, dtype=float)[:, numpy.newaxis]) / numpy.asarray(fwhm)[:, numpy.newaxis]
        asymmetry = calc_asymmetry_factor(
            z_hkl, numpy.radians(tth_hkl), float(self.p1), float(self.p2), float(self.p3), float(self.p4))[0]
        return asymmetry.transpose()

    def get_dictionary(self):
        res = {}
        res["asymmetry_parameters"] = numpy.array([
            self.p1, self.p2, self.p3,
            self.p4], dtype=float)

        res["flags_asymmetry_parameters"] = numpy.array([
            self.p1_refinement, self.p2_refinement, self.p3_refinement,
            self.p4_refinement], dtype=bool)
        return res


class ReflexAsymmetryLoop:
    """Asymmetries of several diffractometers."""

    def __init__(self, loop_name: str = None, **kwargs):
        super().__init__()
        self.__dict__["items"] = form_items_by_dictionary(self.ITEM_CLASS, kwargs)
        self.__dict__["loop_name"] = loop_name
