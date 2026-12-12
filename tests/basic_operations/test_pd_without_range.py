"""A powder experiment without its optional category range uses the whole
measured pattern (Pd.get_dictionary)."""
import os
import warnings

import cryspy

FILE_POLARIZED = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(__file__))), "examples",
                              "rhochi_polarized_powder_1d_Ho2Ti2O7_5K_1T",
                              "rhochi_polarized_powder_1d_Ho2Ti2O7_5K_1T.rcif")


def test_pd_without_range_takes_the_whole_pattern():
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        obj = cryspy.load_file(FILE_POLARIZED)
    experiment = obj.pd_powder1
    experiment.items.remove(experiment.range)
    d_experiment = experiment.get_dictionary()
    assert d_experiment["ttheta"].size == len(experiment.pd_meas.items)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        cryspy.rhochi_no_refinement(obj)
    assert len(experiment.pd_proc.items) == len(experiment.pd_meas.items)
