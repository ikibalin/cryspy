import os

import cryspy

f_name = os.path.join(os.path.dirname(os.path.abspath(__file__)), "rhochi_single_susceptibility_Ho2Ti2O7.rcif")
rcif = cryspy.file_to_globaln(f_name)
res = cryspy.rhochi_rietveld_refinement(rcif)
