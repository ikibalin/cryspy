"""The flags of refined parameters in the dictionaries are boolean arrays."""
import numpy
import pytest

import cryspy


@pytest.mark.parametrize("peak_shape, keys", [
    ("pseudo-Voigt", ("flags_profile_sigmas", "flags_profile_gammas",
                      "flags_profile_alphas", "flags_profile_betas")),
    ("Gauss", ("flags_profile_sigmas", "flags_profile_alphas", "flags_profile_betas")),
])
def test_tof_profile_flags_are_booleans(peak_shape, keys):
    profile = cryspy.TOFProfile(
        peak_shape=peak_shape, sigma0=0.1, sigma1=0.2, sigma2=0.3,
        gamma0=0.1, gamma1=0.2, gamma2=0.3, alpha0=0.1, alpha1=0.2, beta0=0.1, beta1=0.2)
    profile.sigma1_refinement = True
    ddict = profile.get_dictionary()
    for key in keys:
        assert ddict[key].dtype == bool, key
    assert list(ddict["flags_profile_sigmas"]) == [False, True, False]


def test_pd2d_phi_flag_is_boolean():
    resolution = cryspy.Pd2dInstrResolution(u=0.1, v=-0.1, w=0.1, x=0., y=0., phi=0.)
    resolution.phi_refinement = True
    ddict = resolution.get_dictionary()
    assert ddict["flags_resolution_phi_parameter"].dtype == bool
    assert numpy.array_equal(ddict["flags_resolution_phi_parameter"], [True])
