"""chi_sq of the magnetization of a single crystal measured in fields of
given sizes and directions (magnetization_* blocks)."""
import numpy

from cryspy.numerics.agreement_factors import calc_chi_sq_by_signal
from cryspy.numerics.magnetism.magnetization import calc_magnetization_by_dictionary
from cryspy.refinement.results import ChiSqResult
from cryspy.refinement.stages.chi_sq import form_unknown_derivatives
from cryspy.refinement.stages.phase import take_crystal_of_phase

na = numpy.newaxis


def take_point_temperatures(dict_magnetization: dict):
    """Temperatures (n_point,) in K of the points: their own, or the one of
    the experiment (setup); NaN where neither is given."""
    n_point = dict_magnetization["magnetization_field"].shape[1]
    temperature = numpy.full((n_point, ), numpy.nan, dtype=float)
    if "temperature" in dict_magnetization:
        temperature[:] = dict_magnetization["temperature"][0]
    if "magnetization_temperature" in dict_magnetization:
        temperature_point = dict_magnetization["magnetization_temperature"]
        flag_given = numpy.logical_not(numpy.isnan(temperature_point))
        temperature[flag_given] = temperature_point[flag_given]
    return temperature


def calc_chi_sq_for_magnetization_by_dictionary(
        dict_magnetization: dict, dict_crystals: list, dict_in_out: dict | None = None,
        flag_use_precalculated_data: bool = False,
        flag_calc_analytical_derivatives: bool = False) -> ChiSqResult:
    """chi_sq of the magnetization along the field of a single crystal.

    The magnetization (emu/g) of every phase is the sum of the moments of
    its atoms induced by the field (susceptibility, g-tensor, table of
    moments; numerics/magnetism) per mass of the unit cell; the phases add
    with their scales. dict_in_out keeps the calculated magnetization along
    the field (m_parallel_calc) and the vectors of the phases.

    Returns (chi_sq, n_point, der_chi_sq, dder_chi_sq, parameter names);
    the analytical derivatives are not implemented (NaN).
    """
    if dict_in_out is None:
        dict_in_out = {}
    field = dict_magnetization["magnetization_field"]
    temperature = take_point_temperatures(dict_magnetization)
    magnetization = numpy.zeros_like(field)
    for p_name, p_scale in zip(dict_magnetization["phase_name"], dict_magnetization["phase_scale"]):
        dict_crystal = take_crystal_of_phase(dict_crystals, p_name)
        magnetization_phase = calc_magnetization_by_dictionary(dict_crystal, field, temperature)
        dict_in_out.setdefault("phases", {}).setdefault(p_name.lower(), {})["magnetization"] = magnetization_phase
        magnetization += p_scale * magnetization_phase
    norm_field = numpy.sqrt(numpy.square(field).sum(axis=0))
    direction = field / numpy.where(norm_field > 0., norm_field, 1.)[na, :]
    m_parallel = (magnetization * direction).sum(axis=0)
    dict_in_out["magnetization"] = magnetization
    dict_in_out["m_parallel_calc"] = m_parallel

    m_parallel_exp = dict_magnetization["m_parallel_exp"]
    included_points = numpy.logical_not(dict_magnetization["excluded_points"])
    chi_sq = calc_chi_sq_by_signal(
        m_parallel_exp[0], m_parallel_exp[1], m_parallel, included_points=included_points)[0]
    if numpy.isnan(chi_sq):
        chi_sq = 1e30
    dict_in_out["chi_sq"] = chi_sq
    der_chi_sq, dder_chi_sq, l_parameter_name = form_unknown_derivatives(
        [dict_magnetization, *dict_crystals], flag_calc_analytical_derivatives)
    return ChiSqResult(chi_sq, int(numpy.sum(included_points)), der_chi_sq, dder_chi_sq, l_parameter_name)
