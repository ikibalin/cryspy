"""Measured magnetization of a single crystal: MagnetizationMeas, MagnetizationMeasL."""
import numpy

from cryspy.cif.base.itemn import ItemN
from cryspy.cif.base.loopn import LoopN
from cryspy.numerics.objects import form_items_by_dictionary
from cryspy.numerics.optional_import import optional_module

plt = optional_module("matplotlib.pyplot")


class MagnetizationMeas(ItemN):
    """Magnetization of a single crystal along the magnetic field, measured
in a field of a given size and direction: a point of a curve M(H) or of a
rotation M(theta, phi).

The field is given in T, its direction by the polar angle field_theta from
z || c and the azimuth field_phi from x || a* (Cartesian system of the
crystal, degrees); the magnetization along the field m_parallel in emu/g.
The temperature in K, when it is not given, is the one of the experiment
(_setup_temperature).
    """

    ATTR_MANDATORY_NAMES = ("field", "field_theta", "field_phi", "m_parallel", "m_parallel_sigma")
    ATTR_MANDATORY_TYPES = (float, float, float, float, float)
    ATTR_MANDATORY_CIF = ("field", "field_theta", "field_phi", "m_parallel", "m_parallel_sigma")

    ATTR_OPTIONAL_NAMES = ("id", "temperature", "m_parallel_calc", "excluded")
    ATTR_OPTIONAL_TYPES = (str, float, float, bool)
    ATTR_OPTIONAL_CIF = ("id", "temperature", "m_parallel_calc", "excluded")

    ATTR_NAMES = ATTR_MANDATORY_NAMES + ATTR_OPTIONAL_NAMES
    ATTR_TYPES = ATTR_MANDATORY_TYPES + ATTR_OPTIONAL_TYPES
    ATTR_CIF = ATTR_MANDATORY_CIF + ATTR_OPTIONAL_CIF

    ATTR_INT_NAMES = ()
    ATTR_INT_PROTECTED_NAMES = ()

    ATTR_REF = ()
    ATTR_SIGMA = ()
    ATTR_CONSTR_FLAG = ()
    ATTR_REF_FLAG = ()
    ATTR_CONSTR_MARK = ()

    D_FORMATS = {"field": "{:.5f}", "field_theta": "{:.3f}", "field_phi": "{:.3f}",
                 "m_parallel": "{:.5f}", "m_parallel_sigma": "{:.5f}", "m_parallel_calc": "{:.5f}",
                 "temperature": "{:.3f}"}
    D_CONSTRAINTS: dict = {}
    D_DEFAULT = {"excluded": False}

    PREFIX = "magnetization_meas"

    def __init__(self, **kwargs) -> None:
        super().__init__()
        self.__dict__["D_MIN"] = {"field_theta": 0., "m_parallel_sigma": 0., "temperature": 0.}
        self.__dict__["D_MAX"] = {"field_theta": 180.}
        for key, attr in self.D_DEFAULT.items():
            setattr(self, key, attr)
        for key, attr in kwargs.items():
            setattr(self, key, attr)


class MagnetizationMeasL(LoopN):
    """Measured magnetization of a single crystal along the field (emu/g)
by the size (T) and the direction (field_theta, field_phi in degrees,
Cartesian x || a*, z || c) of the field: curves M(H) and rotations."""

    ITEM_CLASS = MagnetizationMeas
    ATTR_INDEX = "id"
    FLAG_GIVE_MISSING_IDS = True

    def __init__(self, loop_name: str | None = None, **kwargs) -> None:
        super().__init__()
        self.__dict__["items"] = form_items_by_dictionary(self.ITEM_CLASS, kwargs)
        self.__dict__["loop_name"] = loop_name

    def get_dictionary(self) -> dict:
        """Field vectors (3, n_point, T, Cartesian x || a*, z || c), the
        measured magnetization with its sigma (2, n_point, emu/g), the
        excluded points and the temperatures of the points (K, NaN when
        not given)."""
        field = numpy.array(self.field, dtype=float)
        theta = numpy.radians(numpy.array(self.field_theta, dtype=float))
        phi = numpy.radians(numpy.array(self.field_phi, dtype=float))
        d_out = {
            "magnetization_field": field[numpy.newaxis, :] * numpy.stack(
                [numpy.sin(theta) * numpy.cos(phi), numpy.sin(theta) * numpy.sin(phi), numpy.cos(theta)],
                axis=0),
            "m_parallel_exp": numpy.array([self.m_parallel, self.m_parallel_sigma], dtype=float),
            "excluded_points": numpy.array(self.excluded, dtype=bool),
        }
        if self.is_attribute("temperature"):
            d_out["magnetization_temperature"] = numpy.array(
                [numpy.nan if value is None else value for value in self.temperature], dtype=float)
        return d_out

    def take_abscissa(self) -> tuple:
        """Values and name of the quantity that changes along the
        measurement: the field (T), field_theta or field_phi (degrees), or
        the number of the point."""
        for name, label in (("field", "Field (T)"), ("field_theta", "Field theta (deg.)"),
                            ("field_phi", "Field phi (deg.)")):
            values = numpy.array(getattr(self, name), dtype=float)
            if numpy.ptp(values) > 0.:
                return values, label
        return numpy.arange(len(self.items), dtype=float), "Point"

    def plots(self) -> list:
        """Measured and calculated magnetization along the field."""
        return [self.plot_m_parallel()]

    def plot_m_parallel(self):
        """Plot the measured magnetization along the field and the
        calculated one (m_parallel_calc) versus the changing quantity."""
        abscissa, label = self.take_abscissa()
        fig, ax = plt.subplots()
        ax.set_title("Magnetization along the field")
        ax.set_xlabel(label)
        ax.set_ylabel("M (emu/g)")
        ax.errorbar(abscissa, numpy.array(self.m_parallel, dtype=float),
                    yerr=numpy.array(self.m_parallel_sigma, dtype=float), fmt="o", label="measured")
        if self.is_attribute("m_parallel_calc"):
            order = numpy.argsort(abscissa)
            ax.plot(abscissa[order], numpy.array(self.m_parallel_calc, dtype=float)[order], "-",
                    label="calculated")
        ax.legend()
        return fig, ax
