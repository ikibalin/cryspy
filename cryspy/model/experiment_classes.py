"""Classes of the data blocks of experiments: measured data and the phases
(crystals) calculated for them.

The refinement takes the experiments from the global dictionary by the
prefix of their data blocks (``PREFIX`` of the class followed by ``_``,
refinement/by_dictionary.py, ``EXPERIMENTS``); a new kind of
experiment is added here and there.
"""
from cryspy.model.diffrn import Diffrn
from cryspy.model.magnetization import Magnetization
from cryspy.model.pd import Pd
from cryspy.model.pd2d import Pd2d
from cryspy.model.tof import TOF

# powder diffraction: 1D, 2D (with the gamma angle) and time of flight
POWDER_CLASSES = (Pd, Pd2d, TOF)
EXPERIMENT_CLASSES = (Diffrn, ) + POWDER_CLASSES + (Magnetization, )
