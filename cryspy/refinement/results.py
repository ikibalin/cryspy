"""Results of the calculation of chi_sq and of the refinement by dictionaries.

They are named tuples: the fields are read by name (``result.chi_sq``),
and the code that unpacks the tuples (``chi_sq, n_point, ... = ...``)
keeps working.
"""
from typing import NamedTuple

import numpy
import scipy.optimize


class ChiSqResult(NamedTuple):
    """chi_sq of experiments and its derivatives by the refined parameters."""

    chi_sq: float
    """Sum of the squared weighted differences of the measured and calculated values."""
    n_point: int
    """Number of the measured values in chi_sq (points or reflections)."""
    der_chi_sq: numpy.ndarray
    """First derivatives of chi_sq, shape (n_parameter,): zeros when they are not asked
    (flag_calc_analytical_derivatives), NaN when they are asked but not calculated."""
    dder_chi_sq: numpy.ndarray
    """Second derivatives of chi_sq, shape (n_parameter, n_parameter)."""
    parameter_names: list
    """Refined parameters: (block name, key, index) of their dictionaries."""


class RefinementResult(NamedTuple):
    """Result of a refinement by dictionaries (rhochi_rietveld_refinement_by_dictionary)."""

    chi_sq: float
    """chi_sq at the end of the refinement."""
    parameter_names: list
    """Refined parameters: (block name, key, index) of their dictionaries."""
    dict_in_out: dict
    """What the calculation keeps of every experiment, by block name."""
    optimize_result: scipy.optimize.OptimizeResult | dict
    """Result of the minimizer: the parameters x, the number of evaluations, the message
    (an empty dictionary when nothing is refined)."""
