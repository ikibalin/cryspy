import os

import numpy

from cryspy.cif.base.globaln import GlobalN
from cryspy.cif.categories.atom_site_susceptibility import AtomSiteSusceptibilityL
from cryspy.cif.categories.diffrn_refln import DiffrnRefln, DiffrnReflnL
from cryspy.cif.categories.pd2d_meas import Pd2dMeas
from cryspy.cif.categories.pd_background import PdBackground, PdBackgroundL
from cryspy.cif.categories.pd_meas import PdMeas, PdMeasL
from cryspy.cif.categories.phase import Phase, PhaseL
from cryspy.cif.categories.tof_background_by_points import TOFBackgroundPoint, TOFBackgroundPointL
from cryspy.cif.categories.tof_meas import TOFMeas, TOFMeasL
from cryspy.exceptions import CrysPyError
from cryspy.io.cryspy_objects import file_to_globaln, str_to_globaln, str_to_items
from cryspy.model.crystal import Crystal
from cryspy.model.diffrn import Diffrn
from cryspy.model.magnetization import Magnetization
from cryspy.model.pd import Pd
from cryspy.model.pd2d import Pd2d
from cryspy.model.tof import TOF
from cryspy.numerics.crystallography.magnetic_k_symmetry import snap_k_vector
from cryspy.numerics.crystallography.unit_cell import (
    calc_m_b_by_unit_cell_parameters,
    calc_m_m_by_unit_cell_parameters,
)
from cryspy.numerics.profiles.powder_diffraction_const_wavelength import calc_sthovl_by_ttheta
from cryspy.numerics.profiles.powder_diffraction_tof import calc_dtt1_by_flight_path
from cryspy.numerics.scattering.structure_factor import (
    calc_index_hkl_multiplicity_in_range,
)
from cryspy.numerics.scattering.structure_factor_magnetic_k import (
    calc_unique_satellite_index_hkl_by_dictionary,
)
from cryspy.refinement.by_dictionary import (
    rhochi_calc_chi_sq_by_dictionary,
)
from cryspy.refinement.rhochi import rhochi_no_refinement

na = numpy.newaxis

DIR = os.path.dirname(__file__)
# more profile points make the simulation slow and the rcif file huge
N_POINT_MAX = 100000
# sigma of the simulated intensities: the calculated values are exact
SIGMA_SIMULATED = 0.1
# relative sigma of the simulated magnetization and its smallest value (emu/g)
SIGMA_MAGNETIZATION_RELATIVE = 0.01
SIGMA_MAGNETIZATION_MIN = 0.001

# models of the moments of Ho in the example paramagnetic crystal: the files
# of their loops (None: the susceptibility of crystal_Ho2Ti2O7.rcif)
PARAMAGNETIC_MODEL_FILES = {
    "susceptibility": None,
    "g_tensor": "model_g_tensor_Ho2Ti2O7.rcif",
    "crystal_field": "model_crystal_field_Ho2Ti2O7.rcif",
}

# example crystals of simulation_magnetic_crystal by their magnetic structure
MAGNETIC_CRYSTAL_FILES = {
    "commensurate": "crystal_URu0.96Rh0.04Si2.rcif",
    "incommensurate": "crystal_helix.rcif",
}


def add_calculated_experiments(cryspy_object: GlobalN, l_experiment: list, calculate=rhochi_no_refinement):
    """Add the simulated experiments to the object and calculate it by
    calculate(cryspy_object). Experiments that cannot be calculated (a model
    of the crystal they do not support) are taken out again before the
    error is raised, so that the object stays calculable."""
    cryspy_object.add_items(l_experiment)
    try:
        calculate(cryspy_object)
    except Exception:
        for experiment in l_experiment:
            cryspy_object.items.remove(experiment)
        raise


def find_example_file(file_name: str) -> str:
    """Full name of an example rcif file of CrysPy.

    The files are the crystals and experiments the simulation starts from
    (crystal_Ho2Ti2O7.rcif, diffrn_sc.rcif, ...); programs take them by this
    function, not by the folders of the package, which may change.

    Parameters
    ----------
    file_name : str
        Name of the file, such as "crystal_Ho2Ti2O7.rcif".

    Returns
    -------
    str
        The full name of the file.

    Raises
    ------
    FileNotFoundError
        There is no example file of this name; the message lists them.
    """
    f_name = os.path.join(DIR, os.path.basename(file_name))
    if not os.path.isfile(f_name):
        l_file = sorted(name for name in os.listdir(DIR) if name.endswith(".rcif"))
        raise FileNotFoundError(
            f"CrysPy has no example file '{file_name:}': {', '.join(l_file):}.")
    return f_name


def simulation_paramagnetic_crystal(cryspy_object: GlobalN, model: str = "susceptibility", exchange: float = 0.):
    """Add example of paramagnetic crystal to the cryspy object

    The crystal is Ho2Ti2O7. The moments of Ho induced by the magnetic
    field are given by its susceptibility, by the g-tensor of its Ising
    ground doublet or by its crystal field (spin Hamiltonian with
    illustrative Stevens parameters); the last two may take the exchange
    with the neighbours in the mean field. The experiments of the g-tensor
    and the crystal field need the temperature (_setup_temperature), which
    the simulated experiments give.

    Parameters
    ----------
    cryspy_object : GlobalN
        The object to add the crystal to.
    model : str
        Model of the moments of Ho: susceptibility, g_tensor or
        crystal_field.
    exchange : float
        Isotropic exchange of Ho with its neighbours in K (g_tensor and
        crystal_field), on the effective spin 1/2 or on J; positive is
        antiferromagnetic, 0 is none.
    """
    if model not in PARAMAGNETIC_MODEL_FILES:
        raise CrysPyError(
            f"The model of the paramagnetic crystal is one of {', '.join(PARAMAGNETIC_MODEL_FILES):}, not {model:}.")
    if exchange != 0. and model == "susceptibility":
        raise CrysPyError("The exchange is a part of the g_tensor and crystal_field models, not of the susceptibility.")
    f_crystal_para = os.path.join(DIR, "crystal_Ho2Ti2O7.rcif")
    rcif_crystal = file_to_globaln(f_crystal_para).crystal_ho2Ti2o7
    file_model = PARAMAGNETIC_MODEL_FILES[model]
    if file_model is not None:
        for item in [item for item in rcif_crystal.items if isinstance(item, AtomSiteSusceptibilityL)]:
            rcif_crystal.items.remove(item)
        with open(os.path.join(DIR, file_model), encoding="utf-8") as fid:
            rcif_crystal.add_items(str_to_items(fid.read()))
    if exchange != 0.:
        rcif_crystal.add_items(str_to_items(
            "loop_\n_atom_site_exchange_label\n_atom_site_exchange_J_type\n_atom_site_exchange_J_11\n"
            f"  Ho   Jiso   {float(exchange):.5f}\n"))
    cryspy_object.add_items([rcif_crystal, ])


def simulation_magnetic_crystal(cryspy_object: GlobalN, structure: str = "commensurate"):
    """Add example of magnetic crystal to the cryspy object

    The commensurate structure is URu0.96Rh0.04Si2 with ordered moments of
    U (magnetic space group). The incommensurate one is an invented
    example, not a real compound: a helix of the moments of Mn2+ in the ab
    plane with the propagation vector k = (0, 0, 0.2817) (superspace group);
    the simulated single crystal and powders get its magnetic satellites.

    Parameters
    ----------
    cryspy_object : GlobalN
        The object to add the crystal to.
    structure : str
        Magnetic structure: commensurate or incommensurate.
    """
    if structure not in MAGNETIC_CRYSTAL_FILES:
        raise CrysPyError(
            f"The magnetic structure is one of {', '.join(MAGNETIC_CRYSTAL_FILES):}, not {structure:}.")
    rcif_crystal = file_to_globaln(os.path.join(DIR, MAGNETIC_CRYSTAL_FILES[structure])).items[0]
    cryspy_object.add_items([rcif_crystal, ])


def check_simulation_range(wavelength: float, ttheta_min: float, ttheta_max: float):
    """Raise CrysPyError for a wavelength or a 2theta range that cannot be
    measured."""
    if not wavelength > 0.:
        raise CrysPyError(f"The wavelength must be positive, not {wavelength:}.")
    if not 0. <= ttheta_min < ttheta_max <= 180.:
        raise CrysPyError(
            f"The 2theta range must be within 0..180 degrees and its minimum below "
            f"its maximum, not {ttheta_min:}..{ttheta_max:}.")


def take_crystal_names(cryspy_object: GlobalN) -> list:
    """Names of the crystals (Crystal and MagCrystal) of the object."""
    l_name = [item.data_name for item in cryspy_object.items if isinstance(item, Crystal)]
    if len(l_name) == 0:
        raise CrysPyError("The object has no crystal to simulate the experiment for.")
    return l_name


def simulate_powder(
        cryspy_object: GlobalN, file_name: str, wavelength: float, ttheta_min: float,
        ttheta_max: float, ttheta_step: float, flag_polarized: bool):
    """Add a powder experiment of the template file with the measured
    profile replaced by the calculated one at the given 2theta points
    (degrees) and wavelength (Angstrom); the flat background is kept."""
    check_simulation_range(wavelength, ttheta_min, ttheta_max)
    if not ttheta_step > 0.:
        raise CrysPyError(f"The 2theta step must be positive, not {ttheta_step:}.")
    n_point = int(numpy.floor((ttheta_max - ttheta_min) / ttheta_step + 1e-6)) + 1
    if n_point > N_POINT_MAX:
        raise CrysPyError(
            f"{n_point:} points of the profile: too many, increase the 2theta step.")
    l_name = take_crystal_names(cryspy_object)

    rcif_pd = file_to_globaln(os.path.join(DIR, file_name)).items[0]
    rcif_pd.setup.wavelength = float(wavelength)
    rcif_pd.range.ttheta_min = float(ttheta_min)
    rcif_pd.range.ttheta_max = float(ttheta_max)
    background = float(numpy.mean(rcif_pd.pd_background.intensity))
    loop_background = PdBackgroundL()
    loop_background.items = [PdBackground(id=str(number + 1), ttheta=float(ttheta), intensity=background)
                             for number, ttheta in enumerate((ttheta_min, ttheta_max))]
    rcif_pd.pd_background = loop_background
    loop_phase = PhaseL()
    loop_phase.items = [Phase(label=name, scale=1.) for name in l_name]
    rcif_pd.phase = loop_phase
    np_tth = numpy.round(ttheta_min + ttheta_step * numpy.arange(n_point), 6)
    # placeholder values, replaced by the calculated profile below
    if flag_polarized:
        l_item_meas = [PdMeas(ttheta=float(tth), intensity_plus=1., intensity_plus_sigma=1.,
                              intensity_minus=1., intensity_minus_sigma=1.) for tth in np_tth]
    else:
        l_item_meas = [PdMeas(ttheta=float(tth), intensity=1., intensity_sigma=1.)
                       for tth in np_tth]
    loop_meas = PdMeasL()
    loop_meas.items = l_item_meas
    rcif_pd.pd_meas = loop_meas
    add_calculated_experiments(cryspy_object, [rcif_pd, ])
    set_calculated_pd(rcif_pd, flag_polarized)
    rhochi_no_refinement(cryspy_object)


def set_calculated_pd(rcif_pd: Pd, flag_polarized: bool):
    """Replace the measured profile of a 1D powder experiment by the
    calculated one (pd_proc), half of the background in each polarization."""
    np_tth = rcif_pd.pd_proc.numpy_ttheta
    np_plus = rcif_pd.pd_proc.numpy_intensity_plus_net
    np_minus = rcif_pd.pd_proc.numpy_intensity_minus_net
    np_bkg = rcif_pd.pd_proc.numpy_intensity_bkg_calc
    if flag_polarized:
        l_item_meas = [PdMeas(ttheta=tth, intensity_plus=plus + 0.5*bkg, intensity_plus_sigma=SIGMA_SIMULATED,
                              intensity_minus=minus + 0.5*bkg, intensity_minus_sigma=SIGMA_SIMULATED)
                       for tth, plus, minus, bkg in zip(np_tth, np_plus, np_minus, np_bkg)]
    else:
        l_item_meas = [PdMeas(ttheta=tth, intensity=plus + minus + bkg, intensity_sigma=SIGMA_SIMULATED)
                       for tth, plus, minus, bkg in zip(np_tth, np_plus, np_minus, np_bkg)]
    loop_meas = PdMeasL()
    loop_meas.items = l_item_meas
    rcif_pd.pd_meas = loop_meas


def simulation_polarized_neutron_powder_diffraction(
        cryspy_object: GlobalN, wavelength: float = 1.1, ttheta_min: float = 4.,
        ttheta_max: float = 80., ttheta_step: float = 0.2):
    """Simulate a polarized neutron powder diffraction experiment.

    A polarized powder experiment ``pd_pnpd`` (a data block) with all
    crystals of the object as phases is added: the patterns of up and
    down polarization at a constant wavelength in a 2theta range,
    calculated from the crystals and taken as measured, on a flat
    background, in a magnetic field of 1 T with the polarization 0.9 and
    the flipping efficiency 1 of the beam. Magnetic satellites of crystals
    with a propagation vector are included.

    Parameters
    ----------
    cryspy_object : GlobalN
        Object with the crystals.
    wavelength : float
        Neutron wavelength in Angstrom.
    ttheta_min : float
        Minimal 2theta of the profile in degrees.
    ttheta_max : float
        Maximal 2theta of the profile in degrees.
    ttheta_step : float
        Step of the profile in 2theta in degrees.
    """
    simulate_powder(cryspy_object, "pd_pnpd.rcif", wavelength, ttheta_min, ttheta_max,
                    ttheta_step, True)


def simulation_unpolarized_neutron_powder_diffraction(
        cryspy_object: GlobalN, wavelength: float = 1.56, ttheta_min: float = 2.,
        ttheta_max: float = 100., ttheta_step: float = 0.05):
    """Simulate an unpolarized neutron powder diffraction experiment.

    A powder experiment ``pd_unpd`` (a data block) with all crystals of
    the object as phases is added: the pattern at a constant wavelength
    from ttheta_min to ttheta_max in 2theta, calculated from the crystals
    and taken as measured, on a flat background. Magnetic satellites of
    crystals with a propagation vector are included.

    Parameters
    ----------
    cryspy_object : GlobalN
        Object with the crystals.
    wavelength : float
        Neutron wavelength in Angstrom.
    ttheta_min : float
        Minimal 2theta of the profile in degrees.
    ttheta_max : float
        Maximal 2theta of the profile in degrees.
    ttheta_step : float
        Step of the profile in 2theta in degrees.
    """
    simulate_powder(cryspy_object, "pd_unpd.rcif", wavelength, ttheta_min, ttheta_max,
                    ttheta_step, False)


def check_grid(name: str, value_min: float, value_max: float, step: float, limit: float) -> int:
    """Number of the points of a grid from value_min to value_max (degrees);
    CrysPyError for limits beyond -limit..limit or a step that is not positive."""
    if not -limit <= value_min < value_max <= limit:
        raise CrysPyError(
            f"The {name:} range must be within -{limit:g}..{limit:g} degrees and its minimum "
            f"below its maximum, not {value_min:}..{value_max:}.")
    if not step > 0.:
        raise CrysPyError(f"The {name:} step must be positive, not {step:}.")
    return int(numpy.floor((value_max - value_min) / step + 1e-6)) + 1


def simulation_polarized_neutron_powder_diffraction_2d(
        cryspy_object: GlobalN, wavelength: float = 1.4, magnetic_field: float = 1.,
        gamma_min: float = 5., gamma_max: float = 60., gamma_step: float = 0.5,
        nu_min: float = -5., nu_max: float = 15., nu_step: float = 0.5):
    """Simulate a 2D polarized neutron powder diffraction experiment.

    A data block ``pd2d_pnpd2d`` with all crystals of the object as phases
    is added: a powder pattern measured with polarized neutrons (up and
    down) by a 2D detector, on a grid of gamma (in the horizontal plane)
    and nu (out of it), with the magnetic field vertical. Its measured
    patterns are the calculated ones on a flat background.

    Parameters
    ----------
    cryspy_object : GlobalN
        Object with the crystals.
    wavelength : float
        Neutron wavelength in Angstrom.
    magnetic_field : float
        Magnetic field at the sample in Tesla.
    gamma_min : float
        Minimal gamma of the detector in degrees.
    gamma_max : float
        Maximal gamma of the detector in degrees.
    gamma_step : float
        Step of the grid in gamma in degrees.
    nu_min : float
        Minimal nu of the detector in degrees.
    nu_max : float
        Maximal nu of the detector in degrees.
    nu_step : float
        Step of the grid in nu in degrees.
    """
    if not wavelength > 0.:
        raise CrysPyError(f"The wavelength must be positive, not {wavelength:}.")
    n_gamma = check_grid("gamma", gamma_min, gamma_max, gamma_step, 180.)
    n_nu = check_grid("nu", nu_min, nu_max, nu_step, 90.)
    if n_gamma * n_nu > N_POINT_MAX:
        raise CrysPyError(
            f"{n_gamma * n_nu:} points of the pattern ({n_gamma:} x {n_nu:}): too many, "
            "increase the steps in gamma and nu.")
    l_name = take_crystal_names(cryspy_object)

    rcif_pd2d = file_to_globaln(os.path.join(DIR, "pd2d_pnpd.rcif")).items[0]
    rcif_pd2d.setup.wavelength = float(wavelength)
    rcif_pd2d.setup.field = float(magnetic_field)
    rcif_pd2d.range.gamma_min, rcif_pd2d.range.gamma_max = float(gamma_min), float(gamma_max)
    rcif_pd2d.range.nu_min, rcif_pd2d.range.nu_max = float(nu_min), float(nu_max)
    loop_phase = PhaseL()
    loop_phase.items = [Phase(label=name, scale=1.) for name in l_name]
    rcif_pd2d.phase = loop_phase
    np_gamma = numpy.round(gamma_min + gamma_step * numpy.arange(n_gamma), 6)
    np_nu = numpy.round(nu_min + nu_step * numpy.arange(n_nu), 6)
    # placeholder values, replaced by the calculated patterns below
    np_ones = numpy.ones((n_gamma, n_nu), dtype=float)
    rcif_pd2d.pd2d_meas = form_pd2d_meas(np_gamma, np_nu, np_ones, np_ones)
    add_calculated_experiments(cryspy_object, [rcif_pd2d, ])
    set_calculated_pd2d(rcif_pd2d, True)
    rhochi_no_refinement(cryspy_object)


def form_pd2d_meas(np_gamma, np_nu, np_plus, np_minus, flag_polarized: bool = True) -> Pd2dMeas:
    """2D pattern on a grid of gamma (n_gamma) and nu (n_nu) in degrees with
    the simulated sigma: the intensities up and down (n_gamma, n_nu), or
    their sum for unpolarized neutrons."""
    np_sigma = numpy.full(np_plus.shape, SIGMA_SIMULATED)
    pd2d_meas = Pd2dMeas()
    pd2d_meas.gamma = np_gamma
    pd2d_meas.nu = np_nu
    if flag_polarized:
        pd2d_meas.gn_intensity_plus = numpy.round(np_plus, 5)
        pd2d_meas.gn_intensity_plus_sigma = np_sigma
        pd2d_meas.gn_intensity_minus = numpy.round(np_minus, 5)
        pd2d_meas.gn_intensity_minus_sigma = np_sigma
    else:
        pd2d_meas.gn_intensity = numpy.round(np_plus + np_minus, 5)
        pd2d_meas.gn_intensity_sigma = np_sigma
    pd2d_meas.form_grid_texts()
    return pd2d_meas


def set_calculated_pd2d(rcif_pd2d: Pd2d, flag_polarized: bool):
    """Replace the measured pattern of a 2D powder experiment by the
    calculated one (pd2d_proc), half of the background in each polarization."""
    pd2d_proc = rcif_pd2d.pd2d_proc
    np_bkg = numpy.asarray(pd2d_proc.intensity_bkg_calc, dtype=float)
    np_plus = numpy.asarray(pd2d_proc.intensity_plus_net, dtype=float) + 0.5 * np_bkg
    np_minus = numpy.asarray(pd2d_proc.intensity_minus_net, dtype=float) + 0.5 * np_bkg
    rcif_pd2d.pd2d_meas = form_pd2d_meas(
        numpy.asarray(pd2d_proc.gamma, dtype=float), numpy.asarray(pd2d_proc.nu, dtype=float),
        np_plus, np_minus, flag_polarized)


def simulation_unpolarized_tof_powder_diffraction(
        cryspy_object: GlobalN, ttheta_bank: float = 145., flight_path: float = 12.8,
        time_min: float = 3000., time_max: float = 19000., time_step: float = 2.):
    """Simulate an unpolarized time-of-flight neutron powder diffraction experiment.

    A data block ``tof_untof`` with all crystals of the object as phases is
    added: a powder pattern of one detector bank at a fixed 2theta against
    the time of flight. Its measured pattern is the calculated one on a
    flat background; the time of flight is t = dtt1 d with
    dtt1 = 2 L sin(theta) m_n / h.

    Parameters
    ----------
    cryspy_object : GlobalN
        Object with the crystals.
    ttheta_bank : float
        Scattering angle 2theta of the detector bank in degrees.
    flight_path : float
        Total flight path from the moderator through the sample to the
        detector in metres.
    time_min : float
        Minimal time of flight of the pattern in microseconds.
    time_max : float
        Maximal time of flight of the pattern in microseconds.
    time_step : float
        Step of the pattern in time of flight in microseconds.
    """
    if not 0. < ttheta_bank <= 180.:
        raise CrysPyError(f"2theta of the bank must be within 0..180 degrees, not {ttheta_bank:}.")
    if not flight_path > 0.:
        raise CrysPyError(f"The flight path must be positive, not {flight_path:}.")
    if not 0. < time_min < time_max:
        raise CrysPyError(
            f"The time range must be positive and its minimum below its maximum, not {time_min:}..{time_max:}.")
    if not time_step > 0.:
        raise CrysPyError(f"The time step must be positive, not {time_step:}.")
    n_point = int(numpy.floor((time_max - time_min) / time_step + 1e-6)) + 1
    if n_point > N_POINT_MAX:
        raise CrysPyError(f"{n_point:} points of the pattern: too many, increase the time step.")
    l_name = take_crystal_names(cryspy_object)

    rcif_tof = file_to_globaln(os.path.join(DIR, "tof_unpd.rcif")).items[0]
    rcif_tof.tof_parameters.ttheta_bank = float(ttheta_bank)
    rcif_tof.tof_parameters.dtt1 = float(numpy.round(
        calc_dtt1_by_flight_path(flight_path, numpy.radians(ttheta_bank)), 3))
    rcif_tof.range.time_min, rcif_tof.range.time_max = float(time_min), float(time_max)
    background = float(numpy.mean(rcif_tof.tof_backgroundpoint.intensity))
    loop_background = TOFBackgroundPointL()
    loop_background.items = [TOFBackgroundPoint(id=str(number + 1), time=float(time), intensity=background)
                             for number, time in enumerate((time_min, time_max))]
    rcif_tof.tof_backgroundpoint = loop_background
    loop_phase = PhaseL()
    loop_phase.items = [Phase(label=name, scale=1.) for name in l_name]
    rcif_tof.phase = loop_phase
    np_time = numpy.round(time_min + time_step * numpy.arange(n_point), 6)
    # placeholder values, replaced by the calculated pattern below
    loop_meas = TOFMeasL()
    loop_meas.items = [TOFMeas(time=float(time), intensity=1., intensity_sigma=1.) for time in np_time]
    rcif_tof.tof_meas = loop_meas
    add_calculated_experiments(cryspy_object, [rcif_tof, ])
    set_calculated_tof(rcif_tof, False)
    rhochi_no_refinement(cryspy_object)


def set_calculated_tof(rcif_tof: TOF, flag_polarized: bool):
    """Replace the measured pattern of a TOF experiment by the calculated
    one (tof_proc), half of the background in each polarization."""
    np_time = rcif_tof.tof_proc.numpy_time
    np_plus = rcif_tof.tof_proc.numpy_intensity_plus_net
    np_minus = rcif_tof.tof_proc.numpy_intensity_minus_net
    np_bkg = rcif_tof.tof_proc.numpy_intensity_bkg_calc
    if flag_polarized:
        l_item_meas = [TOFMeas(time=time, intensity_plus=plus + 0.5*bkg, intensity_plus_sigma=SIGMA_SIMULATED,
                               intensity_minus=minus + 0.5*bkg, intensity_minus_sigma=SIGMA_SIMULATED)
                       for time, plus, minus, bkg in zip(np_time, np_plus, np_minus, np_bkg)]
    else:
        l_item_meas = [TOFMeas(time=time, intensity=plus + minus + bkg, intensity_sigma=SIGMA_SIMULATED)
                       for time, plus, minus, bkg in zip(np_time, np_plus, np_minus, np_bkg)]
    loop_meas = TOFMeasL()
    loop_meas.items = l_item_meas
    rcif_tof.tof_meas = loop_meas


def has_k_vector(d_crystal: dict, k_vector) -> bool:
    """True when the crystal dictionary has the propagation vector k (or
    -k, or k shifted by a reciprocal lattice vector)."""
    if "magnetic_k_vector" not in d_crystal:
        return False
    for vector in numpy.asarray(d_crystal["magnetic_k_vector"], dtype=float).transpose():
        for sign in (1., -1.):
            difference = sign * vector - numpy.asarray(k_vector, dtype=float)
            if numpy.allclose(difference, numpy.round(difference), atol=1e-4):
                return True
    return False


def calc_satellites_of_k(crystal, k_vector, sthovl_min: float, sthovl_max: float,
                         unit_cell_parameters) -> numpy.ndarray:
    """Satellites h ± k (3, n_hkl) in the range, one per orbit of the group
    of k of the crystal (and Friedel's law), for a k that is not in the
    crystal."""
    k_group = crystal.take_group_of_k(k_vector)
    d_k = {"magnetic_k_op_rotation": numpy.asarray(k_group["rotation"]),
           "magnetic_k_centring": numpy.asarray(k_group["centring"], dtype=float),
           "magnetic_k_vector": numpy.asarray(k_vector, dtype=float)[:, numpy.newaxis]}
    return calc_unique_satellite_index_hkl_by_dictionary(
        d_k, sthovl_min, sthovl_max, unit_cell_parameters)


def simulation_single_crystal(  # noqa: PLR0912, PLR0915
        cryspy_object: GlobalN, wavelength: float = 1.4, ttheta_min: float = 1.,
        ttheta_max: float = 116., satellites_only: bool = False, k_1: float = 0.,
        k_2: float = 0., k_3: float = 0.):
    """Simulate an unpolarized single crystal experiment.

    For every crystal a data block ``diffrn_sc`` with unpolarized
    intensities of the reflections in the 2theta range is added; a crystal
    with a propagation vector also gets its magnetic satellites h ± k
    (fractional indices, one per symmetry orbit). A propagation vector
    k_1, k_2, k_3 (not zero) adds its satellites too, also to a
    paramagnetic crystal or to a crystal without this k: their intensities
    are then zero, but the list of the satellites in the range (indices,
    angles) is ready for planning an experiment or for the measured data.

    Parameters
    ----------
    cryspy_object : GlobalN
        Object with the crystals.
    wavelength : float
        Neutron wavelength in Angstrom.
    ttheta_min : float
        Minimal 2theta of the reflections in degrees.
    ttheta_max : float
        Maximal 2theta of the reflections in degrees.
    satellites_only : bool
        The magnetic satellites only, without the nuclear reflections; for
        crystals with a propagation vector or with k given.
    k_1 : float
        First component of a propagation vector whose satellites are added
        (reciprocal lattice units); 0, 0, 0 adds none.
    k_2 : float
        Second component of the propagation vector (reciprocal lattice units).
    k_3 : float
        Third component of the propagation vector (reciprocal lattice units).

    Returns
    -------
    str
        Numbers of the simulated reflections and satellites per crystal.
    """
    check_simulation_range(wavelength, ttheta_min, ttheta_max)
    k_extra = None
    if any(abs(float(value)) > 1e-6 for value in (k_1, k_2, k_3)):
        k_extra = snap_k_vector([float(k_1), float(k_2), float(k_3)])[0]
    take_crystal_names(cryspy_object)
    f_diffrn_sc = os.path.join(DIR, "diffrn_sc.rcif")

    l_diffrn, ls_out = [], []
    i_crystal = 0
    for item in cryspy_object.items:
        if isinstance(item, Crystal):
            i_crystal += 1
            d_crystal = item.get_dictionary()

            rcif_diffrn = file_to_globaln(f_diffrn_sc).diffrn_sc
            if i_crystal == 1:
                rcif_diffrn.data_name = "sc"
            else:
                rcif_diffrn.data_name = f"sc{i_crystal}"
            rcif_diffrn.phase.label = item.data_name
            rcif_diffrn.setup.wavelength = float(wavelength)

            unit_cell_parameters = d_crystal["unit_cell_parameters"]

            m_b = calc_m_b_by_unit_cell_parameters(unit_cell_parameters)[0]
            reduced_symm_elems = d_crystal.get("reduced_symm_elems", numpy.array([0,0,0,1,1,0,0,0,1,0,0,0,1],dtype=int))
            translation_elems = d_crystal.get("translation_elems", numpy.array([0,0,0,1],dtype=int))
            centrosymmetry = d_crystal.get("centrosymmetry", True)
            sthovl_min = calc_sthovl_by_ttheta(numpy.radians(ttheta_min), wavelength)
            sthovl_max = calc_sthovl_by_ttheta(numpy.radians(ttheta_max), wavelength)
            flag_k = "magnetic_k_vector" in d_crystal
            flag_extra = k_extra is not None and not has_k_vector(d_crystal, k_extra)
            if satellites_only and not (flag_k or flag_extra):
                raise CrysPyError(
                    f"The crystal '{item.data_name:}' has no propagation vector, "
                    "so it has no magnetic satellites.")
            np_hkl = numpy.zeros((3, 0), dtype=float)
            if not satellites_only:
                np_hkl = calc_index_hkl_multiplicity_in_range(
                    sthovl_min=sthovl_min,
                    sthovl_max=sthovl_max, unit_cell_parameters=unit_cell_parameters,
                    reduced_symm_elems=reduced_symm_elems, translation_elems=translation_elems,
                    centrosymmetry=centrosymmetry)[0].astype(float)
            if flag_k:
                # magnetic satellites h ± k of a structure with a propagation vector
                np_hkl = numpy.concatenate([
                    np_hkl,
                    calc_unique_satellite_index_hkl_by_dictionary(
                        d_crystal, sthovl_min, sthovl_max, unit_cell_parameters)],
                    axis=1)
            if flag_extra:
                # satellites of a k the crystal does not have: zero intensities
                np_hkl = numpy.concatenate([
                    np_hkl, calc_satellites_of_k(item, k_extra, sthovl_min, sthovl_max,
                                                 unit_cell_parameters)], axis=1)

            rcif_diffrn.diffrn_orient_matrix.ub_11 = float(numpy.round(m_b[0],6))
            rcif_diffrn.diffrn_orient_matrix.ub_12 = float(numpy.round(m_b[1],6))
            rcif_diffrn.diffrn_orient_matrix.ub_13 = float(numpy.round(m_b[2],6))
            rcif_diffrn.diffrn_orient_matrix.ub_21 = float(numpy.round(m_b[3],6))
            rcif_diffrn.diffrn_orient_matrix.ub_22 = float(numpy.round(m_b[4],6))
            rcif_diffrn.diffrn_orient_matrix.ub_23 = float(numpy.round(m_b[5],6))
            rcif_diffrn.diffrn_orient_matrix.ub_31 = float(numpy.round(m_b[6],6))
            rcif_diffrn.diffrn_orient_matrix.ub_32 = float(numpy.round(m_b[7],6))
            rcif_diffrn.diffrn_orient_matrix.ub_33 = float(numpy.round(m_b[8],6))

            n_fractional = int(numpy.any(numpy.abs(np_hkl - numpy.round(np_hkl)) > 1e-4,
                                         axis=0).sum())
            text = (f"{rcif_diffrn.data_name}: {np_hkl.shape[1] - n_fractional} reflections with "
                    f"integer indices and {n_fractional} satellites of crystal {item.data_name} "
                    f"(wavelength {float(wavelength):g} Å, 2theta {ttheta_min:g}–{ttheta_max:g}°).")
            if flag_extra:
                text += (f" k = ({', '.join(f'{float(value):g}' for value in k_extra)}) is not a "
                         "propagation vector of the crystal: its satellites have zero "
                         "intensity (a list for planning the experiment); add_propagation_vector "
                         "gives them a magnetic structure.")
            ls_out.append(text)
            l_item_diffrn_refln = []
            for hkl in np_hkl.T:
                item_diffrn_refln = DiffrnRefln(
                    index_h=hkl[0], index_k=hkl[1], index_l=hkl[2],
                    intensity=1., intensity_sigma=0.01,
                    )
                l_item_diffrn_refln.append(item_diffrn_refln)
            loop_diffrn_refln = DiffrnReflnL()
            loop_diffrn_refln.items = l_item_diffrn_refln
            rcif_diffrn.diffrn_refln = loop_diffrn_refln
            l_diffrn.append(rcif_diffrn)

    add_calculated_experiments(cryspy_object, l_diffrn)
    for rcif_diffrn in l_diffrn:
        for item in rcif_diffrn.diffrn_refln.items:
            item.intensity = float(numpy.round(item.intensity_calc, 5))
    rhochi_no_refinement(cryspy_object)
    return "\n".join(ls_out)


def simulation_fliping_ratio(cryspy_object: GlobalN):
    """Simulate FR experiment with default parameters

    A flipping ratio experiment (diffrn) is added for every crystal of
    the object, with the reflections up to sin(theta)/lambda = 0.85/λ
    that are not extinct; their calculated flipping ratios become the
    measured ones.

    Parameters
    ----------
    cryspy_object : GlobalN
        The object with the crystals.
    """
    f_diffrn_fr = os.path.join(DIR, "diffrn_fr.rcif")

    l_diffrn = []
    i_crystal = 0
    for item in cryspy_object.items:
        if isinstance(item, Crystal):
            i_crystal += 1
            d_crystal = item.get_dictionary()

            rcif_diffrn = file_to_globaln(f_diffrn_fr).diffrn_fr
            if i_crystal == 1:
                rcif_diffrn.data_name = "fr"
            else:
                rcif_diffrn.data_name = f"fr{i_crystal}"
            rcif_diffrn.phase.label = item.data_name
            wavelength = rcif_diffrn.setup.wavelength

            unit_cell_parameters = d_crystal["unit_cell_parameters"]

            m_b = calc_m_b_by_unit_cell_parameters(unit_cell_parameters)[0]

            reduced_symm_elems = d_crystal.get("reduced_symm_elems", numpy.array([0,0,0,1,1,0,0,0,1,0,0,0,1],dtype=int))
            translation_elems = d_crystal.get("translation_elems", numpy.array([0,0,0,1],dtype=int))
            centrosymmetry = d_crystal.get("centrosymmetry", True)
            sthovl_min = 0.01/wavelength
            sthovl_max = 0.85/wavelength
            np_hkl = calc_index_hkl_multiplicity_in_range(
                sthovl_min=sthovl_min,
                sthovl_max=sthovl_max, unit_cell_parameters=unit_cell_parameters,
                reduced_symm_elems=reduced_symm_elems, translation_elems=translation_elems,
                centrosymmetry=centrosymmetry)[0]

            rcif_diffrn.diffrn_orient_matrix.ub_11 = float(numpy.round(m_b[0],6))
            rcif_diffrn.diffrn_orient_matrix.ub_12 = float(numpy.round(m_b[1],6))
            rcif_diffrn.diffrn_orient_matrix.ub_13 = float(numpy.round(m_b[2],6))
            rcif_diffrn.diffrn_orient_matrix.ub_21 = float(numpy.round(m_b[3],6))
            rcif_diffrn.diffrn_orient_matrix.ub_22 = float(numpy.round(m_b[4],6))
            rcif_diffrn.diffrn_orient_matrix.ub_23 = float(numpy.round(m_b[5],6))
            rcif_diffrn.diffrn_orient_matrix.ub_31 = float(numpy.round(m_b[6],6))
            rcif_diffrn.diffrn_orient_matrix.ub_32 = float(numpy.round(m_b[7],6))
            rcif_diffrn.diffrn_orient_matrix.ub_33 = float(numpy.round(m_b[8],6))

            l_item_diffrn_refln = []
            for hkl in np_hkl.T:
                item_diffrn_refln = DiffrnRefln(
                    index_h=hkl[0], index_k=hkl[1], index_l=hkl[2],
                    fr=1., fr_sigma=0.01,
                    )
                l_item_diffrn_refln.append(item_diffrn_refln)
            loop_diffrn_refln = DiffrnReflnL()
            loop_diffrn_refln.items = l_item_diffrn_refln
            rcif_diffrn.diffrn_refln = loop_diffrn_refln
            l_diffrn.append(rcif_diffrn)

    def calculate_measurable(cryspy_object: GlobalN):
        remove_extinct_reflections(cryspy_object, l_diffrn)
        rhochi_no_refinement(cryspy_object)

    add_calculated_experiments(cryspy_object, l_diffrn, calculate=calculate_measurable)

    for rcif_diffrn in l_diffrn:
        for item in rcif_diffrn.diffrn_refln.items:
            item.fr = float(numpy.round(item.fr_calc, 5))
    rhochi_no_refinement(cryspy_object)


# Relative intensity below which a reflection is extinct: the intensities of
# systematic absences are round-off, about 1e-30 of the strongest reflection.
EXTINCT_INTENSITY = 1e-10


def remove_extinct_reflections(cryspy_object: GlobalN, l_diffrn: list):
    """Remove the reflections without nuclear and magnetic scattering from the
    simulated flipping ratio experiments.

    Their flipping ratio is the ratio of two round-off values: it changes with
    the last bits of the moments from one calculation to the next and cannot
    be measured.
    """
    dict_in_out = {}
    rhochi_calc_chi_sq_by_dictionary(
        cryspy_object.get_dictionary(), dict_in_out=dict_in_out,
        flag_use_precalculated_data=False, flag_calc_analytical_derivatives=False)
    for rcif_diffrn in l_diffrn:
        dict_in_out_diffrn = dict_in_out[rcif_diffrn.get_dictionary()["type_name"]]
        items = rcif_diffrn.diffrn_refln.items
        n_hkl = len(items)
        # twin domains are blocks of n_hkl reflections
        iint = (dict_in_out_diffrn["iint_plus"] + dict_in_out_diffrn["iint_minus"]).reshape(-1, n_hkl).sum(axis=0)
        flags_measurable = iint > EXTINCT_INTENSITY * iint.max()
        loop_diffrn_refln = DiffrnReflnL()
        loop_diffrn_refln.items = [item for item, flag in zip(items, flags_measurable) if flag]
        rcif_diffrn.diffrn_refln = loop_diffrn_refln


def simulation_magnetization_single_crystal(  # noqa: PLR0913
        cryspy_object: GlobalN, field_theta: float = 0., field_phi: float = 0., field_min: float = 0.5,
        field_max: float = 7., field_step: float = 0.5, temperature_min: float = 5., temperature_max: float = 5.,
        temperature_step: float = 5.):
    """Simulate the magnetization of a single crystal in a field of a given direction: M(H), M(T) or a map M(H, T).

    A data block ``magnetization_magn_single_crystal`` (``_2``, ... when
    it exists) with all crystals of the object as phases is added: the
    magnetization along the field in emu/g for the field in the direction
    field_theta, field_phi of the crystal, in every field from field_min to
    field_max at every temperature from temperature_min to
    temperature_max. Equal minimal and maximal fields give a curve M(T) at
    this field, equal temperatures a curve M(H) at this temperature; every
    direction is a call of its own. Its measured values are the calculated
    ones, with sigmas of 1 %. The moments are those induced by the field
    (susceptibility, g-tensor, crystal field, table of moments).

    Parameters
    ----------
    cryspy_object : GlobalN
        Object with the crystals.
    field_theta : float
        Polar angle of the field from z || c in degrees, 0 to 180.
    field_phi : float
        Azimuth of the field from x || a* in degrees (Cartesian x || a*,
        z || c).
    field_min : float
        Minimal magnetic field in T.
    field_max : float
        Maximal magnetic field in T.
    field_step : float
        Step of the magnetic field in T.
    temperature_min : float
        Minimal temperature of the sample in K.
    temperature_max : float
        Maximal temperature of the sample in K.
    temperature_step : float
        Step of the temperature in K.
    """
    if not 0. <= field_theta <= 180.:
        raise CrysPyError(f"The polar angle of the field must be from 0 to 180 degrees, not {field_theta:}.")
    d_column = form_field_temperature_grid(
        field_min, field_max, field_step, temperature_min, temperature_max, temperature_step)
    d_column["field_theta"] = numpy.full(d_column["field"].shape, float(field_theta))
    d_column["field_phi"] = numpy.full(d_column["field"].shape, float(field_phi) % 360.)
    add_simulated_magnetization(cryspy_object, "magn_single_crystal", d_column, [])


def simulation_magnetization_crystal_rotation(  # noqa: PLR0913
        cryspy_object: GlobalN, axis_u: float = 0., axis_v: float = 0., axis_w: float = 1.,
        angle_step: float = 10., field_min: float = 1., field_max: float = 1., field_step: float = 1.,
        temperature_min: float = 5., temperature_max: float = 5., temperature_step: float = 5.):
    """Simulate the angle-resolved magnetization of a single crystal turned in the field around a crystal axis.

    A data block ``magnetization_magn_crystal_rotation`` (``_2``, ...
    when it exists) with all crystals of the object as phases is added:
    the magnetization along the field in emu/g for the field turned by
    angle_step from 0 to 360 degrees in the plane perpendicular to the
    direction [u v w] of the crystal lattice (of the first crystal), a
    rotation for every field from field_min to field_max at every
    temperature from temperature_min to temperature_max. The angle 0 is
    the direction of x || a* in this plane (of y when [u v w] is along
    x). Every point keeps the direction of its field (field_theta,
    field_phi from z || c and x || a*) and its angle of rotation
    (rotation_angle, for the plot). Its measured values are the
    calculated ones, with sigmas of 1 %. The moments are those induced by
    the field (susceptibility, g-tensor, crystal field, table of moments).

    Parameters
    ----------
    cryspy_object : GlobalN
        Object with the crystals.
    axis_u : float
        Index u of the rotation axis [u v w], along the lattice vector a.
    axis_v : float
        Index v of the rotation axis, along b.
    axis_w : float
        Index w of the rotation axis, along c.
    angle_step : float
        Step of the rotation angle in degrees.
    field_min : float
        Minimal magnetic field in T.
    field_max : float
        Maximal magnetic field in T.
    field_step : float
        Step of the magnetic field in T.
    temperature_min : float
        Minimal temperature of the sample in K.
    temperature_max : float
        Maximal temperature of the sample in K.
    temperature_step : float
        Step of the temperature in K.
    """
    if not field_min > 0.:
        raise CrysPyError(f"The field must be positive, not {field_min:} T.")
    if not 0. < angle_step <= 180.:
        raise CrysPyError(f"The angle step must be positive and not above 180 degrees, not {angle_step:}.")
    crystal = [item for item in cryspy_object.items if isinstance(item, Crystal)]
    if len(crystal) == 0:
        raise CrysPyError("The object has no crystal to simulate the experiment for.")
    d_grid = form_field_temperature_grid(
        field_min, field_max, field_step, temperature_min, temperature_max, temperature_step)
    matrix_m = calc_m_m_by_unit_cell_parameters(crystal[0].cell.get_unit_cell_parameters())[0].reshape((3, 3))
    angle = angle_step * numpy.arange(int(numpy.floor(360. / angle_step - 1e-6)) + 1)
    direction = calc_directions_around_axis(
        matrix_m @ numpy.array([axis_u, axis_v, axis_w], dtype=float), numpy.radians(angle))
    theta = numpy.degrees(numpy.arccos(numpy.clip(direction[2], -1., 1.)))
    phi = numpy.degrees(numpy.arctan2(direction[1], direction[0])) % 360.
    # a whole rotation for every field and temperature, one after another
    n_rotation = d_grid["field"].size
    d_column = {"field": numpy.repeat(d_grid["field"], angle.size),
                "field_theta": numpy.tile(theta, n_rotation), "field_phi": numpy.tile(phi, n_rotation),
                "temperature": numpy.repeat(d_grid["temperature"], angle.size),
                "rotation_angle": numpy.tile(angle, n_rotation)}
    add_simulated_magnetization(cryspy_object, "magn_crystal_rotation", d_column, [])


def simulation_magnetization_powder(  # noqa: PLR0913
        cryspy_object: GlobalN, field_min: float = 0.5, field_max: float = 7., field_step: float = 0.5,
        temperature_min: float = 5., temperature_max: float = 5., temperature_step: float = 5., n_theta: int = 6):
    """Simulate the magnetization of a powder: curves M(H), M(T) or a map M(H, T).

    A data block ``magnetization_magn_powder`` (``_2``, ... when it
    exists) with all crystals of the object as phases is added: the powder magnetization along the field in
    emu/g, averaged over the orientations of the grains, in every field
    from field_min to field_max at every temperature from temperature_min
    to temperature_max. Equal minimal and maximal fields give a curve M(T)
    at this field, equal temperatures a curve M(H) at this temperature.
    Its measured values are the calculated ones, with sigmas of 1 %. The
    moments are those induced by the field (susceptibility, g-tensor,
    crystal field, table of moments).

    Parameters
    ----------
    cryspy_object : GlobalN
        Object with the crystals.
    field_min : float
        Minimal magnetic field in T.
    field_max : float
        Maximal magnetic field in T.
    field_step : float
        Step of the magnetic field in T.
    temperature_min : float
        Minimal temperature of the sample in K.
    temperature_max : float
        Maximal temperature of the sample in K.
    temperature_step : float
        Step of the temperature in K.
    n_theta : int
        Number of the polar angles of the field in the average over the
        orientations of the grains (n_theta (2 n_theta + 1) directions).
    """
    if not n_theta >= 1:
        raise CrysPyError(f"The number of the polar angles must be at least 1, not {n_theta:}.")
    d_column = form_field_temperature_grid(
        field_min, field_max, field_step, temperature_min, temperature_max, temperature_step)
    l_line_block = [f"_magnetization_powder_n_theta {int(n_theta):}"]
    add_simulated_magnetization(cryspy_object, "magn_powder", d_column, l_line_block)

def calc_directions_around_axis(axis, angle):
    """Unit vectors (3, n_angle) turned by the angles (radians) around the
    axis (3,), Cartesian, in the plane perpendicular to it: the angle 0 is
    the part of x perpendicular to the axis (of y when the axis is along
    x), the angle 90 degrees is axis x (angle 0)."""
    norm = numpy.linalg.norm(axis)
    if not norm > 0.:
        raise CrysPyError("The rotation axis [u v w] must not be zero.")
    axis = axis / norm
    for start in numpy.eye(3)[:2]:
        direction_0 = start - (start @ axis) * axis
        if numpy.linalg.norm(direction_0) > 1e-6:
            break
    direction_0 = direction_0 / numpy.linalg.norm(direction_0)
    direction_90 = numpy.cross(axis, direction_0)
    return numpy.cos(angle)[na] * direction_0[:, na] + numpy.sin(angle)[na] * direction_90[:, na]


def add_simulated_magnetization(cryspy_object: GlobalN, name: str, d_column: dict, l_line_block: list):
    """Add the magnetization block magnetization_<name> (_2, ... when it
    exists) with all crystals as phases, the lines l_line_block (setup, powder) and the points given
    by their columns (field in T, field_theta, field_phi in degrees,
    temperature in K: arrays of the same size), calculate it and take the
    calculated values as the measured ones."""
    n_point = numpy.size(d_column["field"])
    if n_point > N_POINT_MAX:
        raise CrysPyError(f"{n_point:} points of the magnetization: too many, increase the step.")
    l_name = take_crystal_names(cryspy_object)
    name = take_free_block_name(cryspy_object, name)
    l_line = [f"data_{name:}", "", *l_line_block, "", "loop_", "_phase_label", "_phase_scale"]
    l_line.extend(f"  {crystal_name:}  1.0" for crystal_name in l_name)
    l_line.extend(["", "loop_"])
    l_line.extend(f"_magnetization_meas_{column:}" for column in d_column)
    l_line.extend(["_magnetization_meas_m_parallel", "_magnetization_meas_m_parallel_sigma"])
    # placeholder values, replaced by the calculated magnetization below
    l_line.extend("  " + "  ".join(f"{value:.4f}" for value in values) + "  0.0  1.0"
                  for values in zip(*d_column.values()))
    rcif_magnetization = str_to_globaln("\n".join(l_line) + "\n").items[0]
    add_calculated_experiments(cryspy_object, [rcif_magnetization, ])
    set_calculated_magnetization(rcif_magnetization)
    rhochi_no_refinement(cryspy_object)


def form_field_temperature_grid(  # noqa: PLR0913
        field_min: float, field_max: float, field_step: float, temperature_min: float, temperature_max: float,
        temperature_step: float) -> dict:
    """Columns field (T) and temperature (K) of the points of a simulated
    magnetization, checked: curves M(H) one after another, one for every
    temperature."""
    if field_min < 0.:
        raise CrysPyError(f"The field must not be negative, not {field_min:} T.")
    if not temperature_min > 0.:
        raise CrysPyError(f"The temperature must be positive, not {temperature_min:} K.")
    np_field = form_values_by_range("field", field_min, field_max, field_step, "T")
    np_temperature = form_values_by_range("temperature", temperature_min, temperature_max, temperature_step, "K")
    return {"field": numpy.tile(np_field, np_temperature.size),
            "temperature": numpy.repeat(np_temperature, np_field.size)}


def take_free_block_name(cryspy_object: GlobalN, name: str) -> str:
    """name, or name_2, name_3, ... when a data block of the object has it:
    a simulation repeated with other parameters adds a block."""
    l_name = [str(item.data_name).lower() for item in cryspy_object.items if hasattr(item, "data_name")]
    free_name, number = name, 1
    while free_name.lower() in l_name:
        number += 1
        free_name = f"{name:}_{number:}"
    return free_name


def form_values_by_range(name: str, value_min: float, value_max: float, value_step: float, unit: str):
    """Values from value_min to value_max with the step value_step (one
    value when they are equal)."""
    if value_max < value_min:
        raise CrysPyError(f"The maximal {name:} must not be below the minimal one, not {value_max:} {unit:}.")
    if value_max == value_min:
        return numpy.array([value_min], dtype=float)
    if not value_step > 0.:
        raise CrysPyError(f"The step of the {name:} must be positive, not {value_step:} {unit:}.")
    n_step = int(numpy.floor((value_max - value_min) / value_step + 1e-6))
    return numpy.round(value_min + value_step * numpy.arange(n_step + 1), 6)

def set_calculated_magnetization(rcif_magnetization: Magnetization):
    """Replace the measured magnetization by the calculated one, with
    sigmas of SIGMA_MAGNETIZATION_RELATIVE of the value."""
    for item in rcif_magnetization.magnetization_meas.items:
        item.m_parallel = float(item.m_parallel_calc)
        item.m_parallel_sigma = float(numpy.round(max(
            SIGMA_MAGNETIZATION_RELATIVE * abs(item.m_parallel_calc), SIGMA_MAGNETIZATION_MIN), 5))


def simulation_current_experiments(cryspy_object: GlobalN):
    """Simulate existing experiments

    The experiments of the object are calculated and the calculated
    values become the measured ones (flipping ratios, intensities, 1D and
    2D powder patterns, time-of-flight patterns, magnetization), so that a
    refinement can be tried on them.

    Parameters
    ----------
    cryspy_object : GlobalN
        The object with the crystals and the experiments.
    """
    rhochi_no_refinement(cryspy_object)
    for experiment in cryspy_object.items:
        if isinstance(experiment, Diffrn):
            for item in experiment.diffrn_refln.items:
                if item.is_attribute('fr_calc'):
                    item.fr = float(numpy.round(item.fr_calc, 5))
                elif item.is_attribute('intensity_calc'):
                    item.intensity = float(numpy.round(item.intensity_calc, 5))
        elif isinstance(experiment, Pd):
            set_calculated_pd(experiment, experiment.pd_meas.items[0].is_attribute("intensity_plus"))
        elif isinstance(experiment, Pd2d):
            set_calculated_pd2d(experiment, experiment.pd2d_meas.is_attribute("gamma_nu_intensity_plus"))
        elif isinstance(experiment, TOF):
            set_calculated_tof(experiment, experiment.tof_meas.items[0].is_attribute("intensity_plus"))
        elif isinstance(experiment, Magnetization):
            set_calculated_magnetization(experiment)
    rhochi_no_refinement(cryspy_object)
