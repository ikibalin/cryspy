"""Classes of the data blocks of experiments: measured data and the phases
(crystals) calculated for them.

The refinement takes the experiments from the global dictionary by the
prefix of their data blocks (``PREFIX`` of the class followed by ``_``,
procedure_rhochi/rhochi_by_dictionary.py, ``EXPERIMENTS``); a new kind of
experiment is added here and there.
"""
from cryspy.E_data_classes.cl_2_diffrn import Diffrn
from cryspy.E_data_classes.cl_2_pd import Pd
from cryspy.E_data_classes.cl_2_pd2d import Pd2d
from cryspy.E_data_classes.cl_2_tof import TOF

# powder diffraction: 1D, 2D (with the gamma angle) and time of flight
POWDER_CLASSES = (Pd, Pd2d, TOF)
EXPERIMENT_CLASSES = (Diffrn, ) + POWDER_CLASSES
