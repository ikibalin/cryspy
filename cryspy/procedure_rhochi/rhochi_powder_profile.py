"""Peak profiles of the powder experiments, one function per kind of
pattern, so that the steps around them (positions of the reflections,
intensities, the sum over the reflections) are the same:

- constant wavelength (pd, 2theta in radians): take_cw_profile gives the
  parameters of the pseudo-Voigt profile of a phase once, calc_cw_profile
  the profile of any reflections with them (also with an extra Lorentzian
  width of every reflection, magnetic_broadening);
- time of flight (tof, microseconds): calc_tof_profile by the peak shape
  of the experiment.

The 2D pattern (pd2d) takes the parameters of take_cw_profile and its own
profile in 2theta and phi (calc_profile_pseudo_voight_2d).
"""
import numpy

from cryspy.A_functions_base.powder_diffraction_axial_divergence import take_axial_divergence_by_dictionary
from cryspy.A_functions_base.powder_diffraction_const_wavelength import (
    calc_profile_pseudo_voight,
    calc_profile_pseudo_voight_extra_lorentz,
)
from cryspy.A_functions_base.powder_diffraction_tof import calc_peak_shape_function
from cryspy.A_functions_base.powder_diffraction_tof_zcode import calc_profile_by_zcode_parameters


def calc_ttheta_shift(dict_pd: dict, ttheta):
    """Shift of 2theta (radians) by the zero of the detector and the
    displacement and transparency of the sample (offset_ttheta in radians,
    offset_sycos and offset_sysin in degrees, as in FullProf SyCos and
    SySin) at 2theta (radians): the measured 2theta of a reflection is
    2theta + shift, the corrected 2theta of a point 2theta - shift."""
    return (dict_pd["offset_ttheta"] + numpy.radians(dict_pd.get("offset_sycos", 0.)) * numpy.cos(ttheta) +
            numpy.radians(dict_pd.get("offset_sysin", 0.)) * numpy.sin(ttheta))


def take_cw_profile(dict_pd: dict, p_resolution=0., p_ig=0.) -> dict:
    """Parameters of the pseudo-Voigt profile of a phase in a
    constant-wavelength powder pattern.

    Parameters
    ----------
    dict_pd : dict
        Dictionary of the experiment: ``resolution_parameters`` (U, V, W,
        X, Y; degrees^2 and degrees), optional ``asymmetry_parameters`` (p1,
        p2, p3, p4), ``profile_cutoff_fwhm`` and the axial divergence.
    p_resolution : numpy.ndarray or float
        (5,) U, V, W, X, Y of the phase, added to the ones of the experiment.
    p_ig : float
        Size broadening I_G of the phase (degrees^2).

    Returns
    -------
    dict
        "u", "v", "w", "x", "y", "i_g", "p_1", "p_2", "p_3", "p_4",
        "cutoff_fwhm" (a profile is zero beyond cutoff_fwhm times its FWHM;
        0 for none) and "axial_divergence" (S/L, H/L, 2theta_max or None).
    """
    u, v, w, x, y = dict_pd["resolution_parameters"] + p_resolution
    p_1, p_2, p_3, p_4 = dict_pd.get("asymmetry_parameters", (0., 0., 0., 0.))[:4]
    return {"u": u, "v": v, "w": w, "x": x, "y": y, "i_g": p_ig, "p_1": p_1, "p_2": p_2, "p_3": p_3, "p_4": p_4,
            "cutoff_fwhm": dict_pd.get("profile_cutoff_fwhm", 0.),
            "axial_divergence": take_axial_divergence_by_dictionary(dict_pd)}


def form_cw_profile_parameters(profile: dict) -> tuple:
    """(u, v, w, i_g, x, y, p_1, p_2, p_3, p_4): the positional parameters of
    calc_profile_pseudo_voight."""
    return tuple(profile[name] for name in ("u", "v", "w", "i_g", "x", "y", "p_1", "p_2", "p_3", "p_4"))


def calc_cw_profile(profile: dict, ttheta, ttheta_hkl, y_hkl=None):
    """Normalized pseudo-Voigt profile (n_point, n_hkl) of the
    reflections at ttheta_hkl at the points ttheta (both 2theta in radians).

    Parameters
    ----------
    profile : dict
        Parameters of the profile (take_cw_profile).
    ttheta, ttheta_hkl : numpy.ndarray
        (n_point,) and (n_hkl,) 2theta in radians.
    y_hkl : numpy.ndarray, optional
        (n_hkl,) extra Lorentzian width of every reflection (degrees, as Y;
        calc_profile_pseudo_voight_extra_lorentz); None for none.
    """
    if y_hkl is None:
        return calc_profile_pseudo_voight(
            ttheta, ttheta_hkl, *form_cw_profile_parameters(profile), cutoff_fwhm=profile["cutoff_fwhm"],
            axial_divergence=profile["axial_divergence"])[0]
    u, v, w, i_g, x, y, p_1, p_2, p_3, p_4 = form_cw_profile_parameters(profile)
    return calc_profile_pseudo_voight_extra_lorentz(
        ttheta, ttheta_hkl, u, v, w, i_g, x, y, y_hkl, p_1, p_2, p_3, p_4, cutoff_fwhm=profile["cutoff_fwhm"],
        axial_divergence=profile["axial_divergence"])[0]


def calc_tof_profile(dict_tof: dict, d, time_hkl, d_hkl):
    """Profile of the peaks (n_point, n_hkl) of the reflections at time_hkl
    (microseconds, d-spacing d_hkl in Å) at the points of the pattern (time
    and d), by the peak shape of the experiment."""
    time = dict_tof["time"]
    peak_shape = dict_tof["profile_peak_shape"]
    if peak_shape == "type0m":
        delta_t_2d = numpy.expand_dims(time, axis=1) - numpy.expand_dims(time_hkl, axis=0)
        sigmas_sq = numpy.square(dict_tof["profile_sigmas"])
        gammas, rs = dict_tof["profile_gammas"], dict_tof["profile_rs"]
        alphas, betas = dict_tof["profile_alphas"], dict_tof["profile_betas"]
        return calc_profile_by_zcode_parameters(
            delta_t_2d, numpy.expand_dims(d_hkl, axis=0),
            sigmas_sq[0], sigmas_sq[1], sigmas_sq[2], gammas[0], gammas[1], gammas[2], rs[0], rs[1], rs[2],
            alphas[0], alphas[1], betas[0], betas[1], betas[2])
    d_option = {"peak_shape": peak_shape, "cutoff_fwhm": dict_tof.get("profile_cutoff_fwhm", 0.)}
    if peak_shape == "non-conv-pseudo-Voigt":
        return calc_peak_shape_function(
            None, None, dict_tof["profile_sigmas"], d, time, time_hkl, gammas=dict_tof["profile_gammas"],
            **d_option)
    if peak_shape not in ("pseudo-Voigt", "Gauss", "Ikeda-Carpenter"):
        raise ValueError(f"Unknown peak shape of a time-of-flight pattern: '{peak_shape:}'.")
    for name in ("size_g", "size_l", "strain_g", "strain_l"):
        d_option[name] = dict_tof.get(f"profile_{name:}", 0.)
    if peak_shape == "Ikeda-Carpenter":
        d_option["kappa"] = float(dict_tof["profile_kappa"][0])
        d_option["ttheta_bank"] = dict_tof["ttheta_bank"]
    gammas = None if peak_shape == "Gauss" else dict_tof["profile_gammas"]
    return calc_peak_shape_function(
        dict_tof["profile_alphas"], dict_tof["profile_betas"], dict_tof["profile_sigmas"], d, time, time_hkl,
        gammas=gammas, **d_option)
