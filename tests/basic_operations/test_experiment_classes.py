"""One list of the kinds of experiments (E_data_classes/experiment_classes.py)."""
from cryspy.E_data_classes.experiment_classes import EXPERIMENT_CLASSES
from cryspy.procedure_rhochi.rhochi_by_dictionary import EXPERIMENTS


def test_refinement_takes_every_kind_of_experiment():
    """The refinement takes the experiments from the global dictionary by the
    prefixes of the data blocks of the experiment classes, and only them."""
    assert [prefix for prefix, _ in EXPERIMENTS] == [
        f"{cls.PREFIX:}_" for cls in EXPERIMENT_CLASSES]
