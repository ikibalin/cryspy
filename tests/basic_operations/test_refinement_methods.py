"""A refinement by a method of scipy.optimize.minimize other than the
least squares ends with the sigmas of the refined parameters."""
import pytest

import cryspy

RCIF_CRYSTAL = """global_
data_fe
_cell_length_a 4.0
_cell_length_b 4.0
_cell_length_c 4.0
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_space_group_name_H-M_alt "F m -3 m"
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
_atom_site_adp_type
_atom_site_B_iso_or_equiv
  Fe  Fe  0.0  0.0  0.0  1.0  Biso  0.3
"""


def test_refinement_by_l_bfgs_b_gives_sigmas():
    """L-BFGS-B gives its inverse Hessian as a linear operator: the
    refinement failed after the minimization with "diag requires an array
    of at least two dimensions"."""
    obj = cryspy.str_to_globaln(RCIF_CRYSTAL)
    cryspy.simulation_unpolarized_neutron_powder_diffraction(
        obj, wavelength=2.4, ttheta_min=20., ttheta_max=100., ttheta_step=0.5)
    phase = obj.pd_unpd.phase.items[0]
    phase.scale, phase.scale_refinement = 0.9, True  # the pattern is simulated with the scale 1
    obj.crystal_fe.cell.length_a_refinement = True
    cryspy.rhochi_rietveld_refinement_with_parameters(obj, "L-BFGS-B")
    assert phase.scale == pytest.approx(1., rel=1e-3)
    assert phase.scale_sigma > 0.
    assert obj.crystal_fe.cell.length_a_sigma > 0.
