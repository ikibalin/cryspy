"""Measured magnetization of a single crystal or a powder: MagnetizationMeas, MagnetizationMeasL."""
import numpy

from cryspy.cif.base.itemn import ItemN
from cryspy.cif.base.loopn import LoopN
from cryspy.numerics.objects import form_items_by_dictionary
from cryspy.numerics.optional_import import optional_module

plt = optional_module("matplotlib.pyplot")


class MagnetizationMeas(ItemN):
    """Magnetization of a single crystal or a powder along the magnetic
field, measured in a field of a given size and direction at a temperature:
a point of a curve M(H), M(T), a map M(H, T) or a rotation M(theta, phi).

The field is given in T, its direction by the polar angle field_theta from
z || c and the azimuth field_phi from x || a* (Cartesian system of the
crystal, degrees; not needed for a powder); the magnetization along the
field m_parallel in emu/g. The temperature in K, when it is not given, is
the one of the experiment (_setup_temperature). The angle of the rotation
of the crystal rotation_angle (degrees) is used only to plot rotations.
    """

    ATTR_MANDATORY_NAMES = ("field", "m_parallel", "m_parallel_sigma")
    ATTR_MANDATORY_TYPES = (float, float, float)
    ATTR_MANDATORY_CIF = ("field", "m_parallel", "m_parallel_sigma")

    ATTR_OPTIONAL_NAMES = ("id", "field_theta", "field_phi", "temperature", "rotation_angle", "m_parallel_calc",
                           "excluded")
    ATTR_OPTIONAL_TYPES = (str, float, float, float, float, float, bool)
    ATTR_OPTIONAL_CIF = ("id", "field_theta", "field_phi", "temperature", "rotation_angle", "m_parallel_calc",
                         "excluded")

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
                 "temperature": "{:.3f}", "rotation_angle": "{:.3f}"}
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
    """Measured magnetization of a single crystal or a powder along the
field (emu/g) by the size (T) and the direction (field_theta, field_phi in
degrees, Cartesian x || a*, z || c) of the field and the temperature (K):
curves M(H), M(T), maps M(H, T) and rotations."""

    ITEM_CLASS = MagnetizationMeas
    ATTR_INDEX = "id"
    FLAG_GIVE_MISSING_IDS = True

    def __init__(self, loop_name: str | None = None, **kwargs) -> None:
        super().__init__()
        self.__dict__["items"] = form_items_by_dictionary(self.ITEM_CLASS, kwargs)
        self.__dict__["loop_name"] = loop_name

    def get_dictionary(self) -> dict:
        """Field vectors (3, n_point, T, Cartesian x || a*, z || c; along z
        when the direction is not given, as for a powder), the measured
        magnetization with its sigma (2, n_point, emu/g), the excluded
        points and the temperatures of the points (K, NaN when not
        given)."""
        field = numpy.array(self.field, dtype=float)
        theta = numpy.radians(self.take_values("field_theta", 0.))
        phi = numpy.radians(self.take_values("field_phi", 0.))
        d_out = {
            "magnetization_field": field[numpy.newaxis, :] * numpy.stack(
                [numpy.sin(theta) * numpy.cos(phi), numpy.sin(theta) * numpy.sin(phi), numpy.cos(theta)],
                axis=0),
            "m_parallel_exp": numpy.array([self.m_parallel, self.m_parallel_sigma], dtype=float),
            "excluded_points": numpy.array(self.excluded, dtype=bool),
        }
        if self.is_attribute("temperature"):
            d_out["magnetization_temperature"] = self.take_values("temperature", numpy.nan)
        return d_out

    def take_values(self, name: str, default: float):
        """Values (n_point,) of an attribute of the points, default where
        it is not given."""
        return numpy.array([getattr(item, name) if item.is_attribute(name) else default
                            for item in self.items], dtype=float)

    def take_abscissa(self) -> tuple:
        """Values and name of the quantity that changes along the
        measurement: the angle of a rotation (degrees), the field (T),
        field_theta, field_phi (degrees) or the temperature (K), or the
        number of the point; and the labels (n_point,) of the curves by the
        other quantities that change ("B = 1 T, T = 2 K"), None when only
        one changes."""
        l_quantity = [("rotation_angle", "Rotation angle (deg.)", "angle", "deg."), ("field", "Field (T)", "B", "T"),
                      ("field_theta", "Field theta (deg.)", "theta", "deg."),
                      ("field_phi", "Field phi (deg.)", "phi", "deg."), ("temperature", "Temperature (K)", "T", "K")]
        l_changing = []
        for name, label, symbol, unit in l_quantity:
            values = self.take_values(name, numpy.nan)
            if numpy.all(numpy.isfinite(values)) and numpy.ptp(values) > 0.:
                l_changing.append((name, values, label, symbol, unit))
        if any(name == "rotation_angle" for name, *_ in l_changing):
            # the direction of the field follows the angle
            l_changing = [item for item in l_changing if item[0] not in ("field_theta", "field_phi")]
        if len(l_changing) == 0:
            return numpy.arange(len(self.items), dtype=float), "Point", None
        abscissa, label = l_changing[0][1:3]
        if len(l_changing) == 1:
            return abscissa, label, None
        curve_labels = [", ".join(f"{symbol:} = {values[i_point]:g} {unit:}" for _, values, _, symbol, unit
                                  in l_changing[1:]) for i_point in range(abscissa.size)]
        return abscissa, label, curve_labels

    def plots(self) -> list:
        """Measured and calculated magnetization along the field."""
        return [self.plot_m_parallel()]

    def plot_m_parallel(self):
        """Plot the measured magnetization along the field and the
        calculated one (m_parallel_calc) versus the changing quantity: one
        curve for every value of the other changing quantities (M(H) at
        every temperature of a map M(H, T), a rotation at every field and
        temperature)."""
        abscissa, label, curve_labels = self.take_abscissa()
        m_parallel = numpy.array(self.m_parallel, dtype=float)
        m_parallel_sigma = numpy.array(self.m_parallel_sigma, dtype=float)
        flag_calc = self.is_attribute("m_parallel_calc")
        if flag_calc:
            m_parallel_calc = self.take_values("m_parallel_calc", numpy.nan)
        if curve_labels is None:
            l_curve = [(numpy.ones(abscissa.shape, dtype=bool), "")]
        else:
            np_label = numpy.array(curve_labels)
            l_curve = [(np_label == text, text) for text in dict.fromkeys(curve_labels)]
        fig, ax = plt.subplots()
        ax.set_title("Magnetization along the field")
        ax.set_xlabel(label)
        ax.set_ylabel("M (emu/g)")
        # one curve: measured and calculated in the legend; several: the
        # values of every curve, the points measured and the lines calculated
        flag_one = len(l_curve) == 1
        for i_curve, (flags, text) in enumerate(l_curve):
            color = f"C{i_curve % 10:}"
            ax.errorbar(abscissa[flags], m_parallel[flags], yerr=m_parallel_sigma[flags], fmt="o",
                        color=color, label="measured" if flag_one else text)
            if flag_calc:
                order = numpy.argsort(abscissa[flags])
                ax.plot(abscissa[flags][order], m_parallel_calc[flags][order], "-", color=color,
                        label="calculated" if flag_one else None)
        ax.legend(fontsize="small")
        return fig, ax
