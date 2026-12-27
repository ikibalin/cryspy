"""Kinds of the experiments of a CrysPy object and checks of their models.

The kinds are words that recipes refer to in their 'For:' line, so that
the recipes for the experiments of an object are found by code:

    single_crystal, powder, powder_1d, powder_2d, tof  - the experiment
    polarized, unpolarized, flip_ratio                  - the measured data
    nuclear, magnetic                                   - the crystals of it
    satellites                                          - single-crystal reflections
                                                          with fractional indices

A crystal is 'magnetic' when it is described by a magnetic space group
(space_group_symop_magn_operation, MCIF) or a magnetic superspace group
with a propagation vector (space_group_symop_magn_ssg_operation or
atom_site_moment_Fourier), otherwise 'nuclear'. A single-crystal experiment
with 'satellites' measured magnetic satellites H = h ± k: the magnetic
structure with k is still to be found when its crystal is 'nuclear'.
"""

from typing import Any

import numpy

from cryspy.cif.base.datan import DataN
from cryspy.cif.base.loopn import LoopN
from cryspy.cif.categories.atom_site_scat import AtomSiteScat, AtomSiteScatL
from cryspy.cif.categories.atom_site_susceptibility import (
    AtomSiteSusceptibility,
    AtomSiteSusceptibilityL,
)
from cryspy.cif.categories.diffrn_radiation import DiffrnRadiation
from cryspy.model.crystal import Crystal
from cryspy.model.diffrn import Diffrn
from cryspy.model.experiment_classes import EXPERIMENT_CLASSES
from cryspy.model.pd import Pd
from cryspy.model.pd2d import Pd2d
from cryspy.model.tof import TOF
from cryspy.numerics.crystallography.magnetic_k_symmetry import flag_fractional_indices

KINDS = ("single_crystal", "powder", "powder_1d", "powder_2d", "tof",
         "polarized", "unpolarized", "flip_ratio", "nuclear", "magnetic", "satellites")
FLIP_RATIO_TOLERANCE = 1e-6  # |FR_calc - 1| below it: no magnetic scattering
CHI_START = 0.1  # mu_B/T, a start value of a new susceptibility: zero gives no derivative step
# start values of chi_11 (mu_B/T) tried for new magnetic atoms: the flip ratios
# have several minima of chi_sq in chi, the refinement goes to the nearest one
L_CHI_START = (0.01, 0.03, 0.1, 0.3, 1., 3., 10., 30.)


def take_crystals(cryspy_object) -> list[Crystal]:
    return [item for item in getattr(cryspy_object, "items", []) if isinstance(item, Crystal)]


def take_experiments(cryspy_object) -> list[DataN]:
    return [item for item in getattr(cryspy_object, "items", [])
            if isinstance(item, EXPERIMENT_CLASSES)]


def take_phase_labels(experiment: DataN) -> list[str]:
    if not experiment.is_attribute("phase"):
        return []
    phase = experiment.phase
    if isinstance(phase, LoopN):
        return [str(item.label) for item in phase.items]
    return [str(phase.label)]


def take_experiment_crystals(cryspy_object, experiment: DataN) -> list[Crystal]:
    l_label = [label.lower() for label in take_phase_labels(experiment)]
    return [crystal for crystal in take_crystals(cryspy_object)
            if str(crystal.data_name).lower() in l_label]


def take_phases_without_crystal(cryspy_object, experiment: DataN) -> list[str]:
    """Labels of the phases of the experiment that name no crystal of the
    object (no data block crystal_<label>): the experiment cannot be
    calculated."""
    l_name = [str(crystal.data_name).lower() for crystal in take_crystals(cryspy_object)]
    return [label for label in take_phase_labels(experiment)
            if label.lower() not in l_name and (label != "" or not l_name)]


def flag_experiment_without_crystal(cryspy_object, experiment: DataN) -> bool:
    """Whether no crystal can calculate the experiment: a phase names no
    crystal, or a powder pattern has no phase at all."""
    return bool(take_phases_without_crystal(cryspy_object, experiment)) or (
        isinstance(experiment, Pd) and not experiment.is_attribute("phase"))


def flag_scattering_crystal(crystal: Crystal) -> bool:
    """Whether the crystal has an atom of nonzero occupancy: a crystal of a
    known cell only (the placeholder atom X1 of zero occupancy, for the
    profile matching) gives no calculated peaks."""
    if not crystal.is_attribute("atom_site"):
        return False
    return any(not atom.is_attribute("occupancy") or float(atom.occupancy) != 0.
               for atom in crystal.atom_site.items)


def take_powder_experiments(cryspy_object) -> list[DataN]:
    """The powder experiments (pd, pd2d, tof): those a profile matching fits."""
    return [experiment for experiment in take_experiments(cryspy_object)
            if isinstance(experiment, (Pd, Pd2d, TOF))]


def is_background_guess(experiment: DataN) -> bool:
    """The background of a 1D powder pattern is a guess: no points, one
    intensity at all points (a constant), or two points at most neither
    marked for refinement nor refined (sigma 0). Two points placed by
    adapt_background_points (marked) or refined are a fitted background."""
    if not experiment.is_attribute("pd_background"):
        return True
    l_point = experiment.pd_background.items
    intensity = numpy.asarray([point.intensity for point in l_point], dtype=float)
    if intensity.size == 0 or bool(numpy.ptp(intensity) <= 1e-6 * max(float(numpy.abs(intensity).max()), 1.)):
        return True
    flag_fitted = any(bool(getattr(point, "intensity_refinement", False))
                      or float(getattr(point, "intensity_sigma", 0.) or 0.) > 0. for point in l_point)
    return intensity.size <= 2 and not flag_fitted


def define_guessed_backgrounds(cryspy_object) -> list[str]:
    """Define from the measured pattern (define_background_points) the
    background of every 1D powder pattern whose background is a guess
    (is_background_guess); the lines that say what changed. A profile
    matching cannot make up for a guessed background with free intensities."""
    ls_out = []
    for experiment in take_powder_experiments(cryspy_object):
        if isinstance(experiment, Pd) and experiment.is_attribute("pd_meas") and is_background_guess(experiment):
            experiment.define_background_points()
            ls_out.append(f"{experiment.get_name():}: the background was a guess (a constant or two points at "
                          f"most, never fitted): {len(experiment.pd_background.intensity):} points defined from the "
                          "measured pattern.")
    return ls_out


def take_experiments_without_peaks(cryspy_object) -> list[str]:
    """Names of the experiments whose phases have crystals, none of which
    scatters (flag_scattering_crystal): their calculated pattern is the
    background alone, only the profile matching describes their peaks."""
    return [experiment.get_name() for experiment in take_experiments(cryspy_object)
            if (l_crystal := take_experiment_crystals(cryspy_object, experiment))
            and not any(flag_scattering_crystal(crystal) for crystal in l_crystal)]


NO_PEAKS_TEXT = ("its phases have a cell but no atoms yet (only the placeholder X1 of zero occupancy), as "
                 "before the structure is solved: nothing is missing from the file. Its intensities cannot be "
                 "calculated, so calculate and diagnose_fit fit them to the pattern (profile matching): chi_sq/n and "
                 "the findings are of the profile alone. The zero shift, the cell, the background, the peak width "
                 "and the peak asymmetry are refined by the profile matching (run_procedure rhochi_profile_matching, "
                 "recipe profile_matching) until diagnose_fit finds nothing more in the profile; a Rietveld "
                 "refinement needs atoms. A cell not known yet is found by index_powder_pattern after the "
                 "background is defined (call_method adapt_background_points).")


NEXT_INDEX_PHASE = ("define the background from the measured pattern (call_method adapt_background_points), "
                    "find the cell from the peaks (index_powder_pattern) and add the cell of the best figure of "
                    "merit (add_indexed_phase), then profile matching.")


def describe_phases_without_crystal(cryspy_object, experiment: DataN) -> str:
    """What the phases without a crystal of the experiment mean and what to
    do; "" when every phase has a crystal."""
    l_label = take_phases_without_crystal(cryspy_object, experiment)
    if isinstance(experiment, Pd) and not experiment.is_attribute("phase"):
        return ("NO_PHASE: the powder pattern has no phase, no crystal describes it yet: its model cannot be "
                f"calculated or refined, by Rietveld or by profile matching.\n- NEXT: {NEXT_INDEX_PHASE:}")
    if not l_label:
        return ""
    s_label = ", ".join(f"'{label:}'" for label in l_label)
    s_block = ", ".join(f"crystal_{label.lower():}" for label in l_label)
    text = (f"PHASE_WITHOUT_CRYSTAL: the phase {s_label:} names no crystal (no data block {s_block:}): "
            "the model of this experiment cannot be calculated or refined, by Rietveld or by profile "
            "matching.\n- NEXT: ")
    if isinstance(experiment, Pd):
        text += NEXT_INDEX_PHASE.replace("(add_indexed_phase)", "(add_indexed_phase: it becomes the crystal of "
                                         "this phase)")
    else:
        text += "add the crystal of this phase (its cell, space group and atoms)."
    return text


def flag_magnetic_crystal(crystal: Crystal) -> bool:
    return any(crystal.is_attribute(name) for name in (
        "space_group_symop_magn_operation", "space_group_symop_magn_ssg_operation",
        "atom_site_moment_fourier"))


def flag_satellites(refln) -> bool:
    """Reflections with fractional indices (satellites H = h ± k)."""
    try:
        index_hkl = numpy.array([refln.index_h, refln.index_k, refln.index_l], dtype=float)
    except (AttributeError, TypeError, ValueError):
        return False
    return bool(numpy.any(flag_fractional_indices(index_hkl)))


def flag_only_satellites(refln) -> bool:
    """All reflections have fractional indices: magnetic satellites only,
    no nuclear reflection to set the scale."""
    try:
        index_hkl = numpy.array([refln.index_h, refln.index_k, refln.index_l], dtype=float)
    except (AttributeError, TypeError, ValueError):
        return False
    return index_hkl.size > 0 and bool(numpy.all(flag_fractional_indices(index_hkl)))


def find_scales_of_satellites_only(cryspy_object) -> list[str]:
    """Names of the single-crystal experiments with satellites only whose
    scale is refined without being the scale of an experiment with nuclear
    reflections (the same mark, as 40.5()s): the scale and the magnetic
    moments of such an experiment are fully correlated (I ~ scale M^2)."""
    l_diffrn = [item for item in take_experiments(cryspy_object)
                if isinstance(item, Diffrn) and item.is_attribute("phase") and item.is_attribute("diffrn_refln")]
    l_nuclear_mark = []
    for diffrn in l_diffrn:
        if not flag_only_satellites(diffrn.diffrn_refln):
            for phase in (diffrn.phase.items if isinstance(diffrn.phase, LoopN) else [diffrn.phase]):
                if str(getattr(phase, "scale_mark", "")).strip():
                    l_nuclear_mark.append(str(phase.scale_mark).strip())
    l_name = []
    for diffrn in l_diffrn:
        if not flag_only_satellites(diffrn.diffrn_refln):
            continue
        for phase in (diffrn.phase.items if isinstance(diffrn.phase, LoopN) else [diffrn.phase]):
            if bool(getattr(phase, "scale_refinement", False)) and \
                    str(getattr(phase, "scale_mark", "")).strip() not in l_nuclear_mark:
                l_name.append(str(diffrn.data_name))
    return l_name


def flag_polarized_data(block) -> bool:
    """Measured data with intensities for the two polarizations of the beam."""
    l_item = block.items if isinstance(block, LoopN) else [block]
    if len(l_item) == 0:
        return False
    item = l_item[0]
    return any(item.is_attribute(name) for name in item.ATTR_NAMES if "intensity_plus" in name)


def take_experiment_kinds(cryspy_object, experiment: DataN) -> list[str]:
    """Words of KINDS describing the experiment and its crystals."""
    l_kind = []
    if isinstance(experiment, Diffrn):
        l_kind.append("single_crystal")
        refln = experiment.diffrn_refln
        if len(refln.items) > 0 and refln.items[0].is_attribute("fr"):
            l_kind.extend(["polarized", "flip_ratio"])
        else:
            l_kind.append("unpolarized")
        if len(refln.items) > 0 and flag_satellites(refln):
            l_kind.append("satellites")
    else:
        if isinstance(experiment, Pd):
            l_kind.extend(["powder", "powder_1d"])
            s_meas = "pd_meas"
        elif isinstance(experiment, Pd2d):
            l_kind.extend(["powder", "powder_2d"])
            s_meas = "pd2d_meas"
        else:
            l_kind.append("tof")
            s_meas = "tof_meas"
        flag_polarized = experiment.is_attribute(s_meas) and flag_polarized_data(
            getattr(experiment, s_meas))
        l_kind.append("polarized" if flag_polarized else "unpolarized")
    for crystal in take_experiment_crystals(cryspy_object, experiment):
        kind = "magnetic" if flag_magnetic_crystal(crystal) else "nuclear"
        if kind not in l_kind:
            l_kind.append(kind)
    return l_kind


def take_object_kinds(cryspy_object) -> dict[str, list[str]]:
    """{name of the experiment: its kinds}."""
    return {str(experiment.data_name): take_experiment_kinds(cryspy_object, experiment)
            for experiment in take_experiments(cryspy_object)}


def take_flip_ratio_experiments(cryspy_object, name: str = "") -> list[Diffrn]:
    l_experiment = [experiment for experiment in take_experiments(cryspy_object)
                    if isinstance(experiment, Diffrn) and
                    "flip_ratio" in take_experiment_kinds(cryspy_object, experiment)]
    if name.strip() != "":
        l_experiment = [experiment for experiment in l_experiment
                        if str(experiment.data_name).lower() == name.strip().lower()]
    return l_experiment


def calc_flip_ratio_deviation(experiment: Diffrn) -> float | None:
    """max |FR_calc - 1| of the reflections which are not excluded; None
    before a calculation."""
    l_deviation = []
    for item in experiment.diffrn_refln.items:
        if not item.is_attribute("fr_calc"):
            continue
        if item.is_attribute("excluded") and bool(item.excluded):
            continue
        l_deviation.append(abs(float(item.fr_calc) - 1.))
    if len(l_deviation) == 0:
        return None
    return float(numpy.max(l_deviation))


def take_field(experiment: DataN) -> float:
    setup = experiment.setup
    return float(setup.field) if setup.is_attribute("field") else 0.


def take_polarization(experiment: DataN) -> float:
    if not experiment.is_attribute("diffrn_radiation"):
        return 0.
    return float(experiment.diffrn_radiation.polarization)


def take_susceptible_atoms(crystal: Crystal) -> list[str]:
    """Labels of the atoms with a susceptibility tensor and a magnetic form
    factor (atom_site_scat): both are needed for the magnetic scattering."""
    if not (crystal.is_attribute("atom_site_susceptibility") and crystal.is_attribute("atom_site_scat")):
        return []
    l_scat = [str(item.label) for item in crystal.atom_site_scat.items]
    return [str(item.label) for item in crystal.atom_site_susceptibility.items
            if str(item.label) in l_scat]


def find_flip_ratio_problems(cryspy_object, experiment: Diffrn) -> list[str]:
    """Reasons why the model gives no magnetic scattering (FR_calc = 1)."""
    l_problem = []
    name = experiment.data_name
    if take_field(experiment) == 0.:
        l_problem.append(f"the magnetic field of {name:} (setup.field) is zero")
    if take_polarization(experiment) == 0.:
        l_problem.append(f"the polarization of the beam of {name:} (diffrn_radiation) is zero")
    for crystal in take_experiment_crystals(cryspy_object, experiment):
        if len(take_susceptible_atoms(crystal)) == 0:
            l_problem.append(f"no atom of the crystal {crystal.data_name:} has a susceptibility "
                             "tensor with a magnetic form factor (atom_site_susceptibility and "
                             "atom_site_scat)")
    return l_problem


# categories of the models of the moments induced by a field (one model per atom)
MOMENT_MODEL_CATEGORIES = ("atom_site_susceptibility", "atom_site_g_tensor", "atom_site_moment_table",
                           "atom_site_crystal_field")
POLARIZED_DIFFERENCE_TOLERANCE = 1e-6  # max |I_up - I_down| / max (I_up + I_down) below it: no magnetic scattering


def take_induced_moment_atoms(crystal: Crystal) -> list[str]:
    """Labels of the atoms with a model of the moment induced by the field
    (susceptibility, g-tensor, table of moments or crystal field) and a
    magnetic form factor (atom_site_scat)."""
    if not crystal.is_attribute("atom_site_scat"):
        return []
    l_scat = [str(item.label) for item in crystal.atom_site_scat.items]
    l_label: list[str] = []
    for name in MOMENT_MODEL_CATEGORIES:
        if crystal.is_attribute(name):
            l_label.extend(str(item.label) for item in getattr(crystal, name).items
                           if str(item.label) in l_scat and str(item.label) not in l_label)
    return l_label


def take_polarized_powder_experiments(cryspy_object, name: str = "") -> list[DataN]:
    """The 1D and 2D powder experiments with intensities for the two
    polarizations of the beam (all of them, or the one named)."""
    l_experiment: list[DataN] = [experiment for experiment in take_experiments(cryspy_object)
                                 if isinstance(experiment, (Pd, Pd2d)) and
                                 "polarized" in take_experiment_kinds(cryspy_object, experiment)]
    if name.strip() != "":
        l_experiment = [experiment for experiment in l_experiment
                        if str(experiment.data_name).lower() == name.strip().lower()]
    return l_experiment


def take_temperature(experiment: DataN) -> float | None:
    setup = experiment.setup
    return float(setup.temperature) if setup.is_attribute("temperature") else None


def take_field_conditions(cryspy_object, crystal: Crystal) -> list[tuple]:
    """The distinct (field in T, temperature in K or None) of the polarized
    experiments (flip ratios, polarized powders) of the crystal: several of
    them call for a model of the moments that is not linear in the field."""
    l_condition: list[tuple] = []
    for experiment in take_flip_ratio_experiments(cryspy_object) + take_polarized_powder_experiments(cryspy_object):
        if crystal not in take_experiment_crystals(cryspy_object, experiment):
            continue
        temperature = take_temperature(experiment)
        condition = (round(take_field(experiment), 4), None if temperature is None else round(temperature, 3))
        if condition not in l_condition:
            l_condition.append(condition)
    return l_condition


def calc_polarized_difference(experiment: DataN) -> float | None:
    """max |I_up - I_down| / max (I_up + I_down) of the calculated net
    intensities of a 1D powder pattern; None before a calculation or for
    another experiment."""
    if not (isinstance(experiment, Pd) and experiment.is_attribute("pd_proc")):
        return None
    pd_proc: Any = experiment.pd_proc  # its columns are set by the calculation
    if not (pd_proc.is_attribute("intensity_plus_net") and pd_proc.is_attribute("intensity_minus_net")):
        return None
    intensity_plus = numpy.asarray(pd_proc.intensity_plus_net, dtype=numpy.float64)
    intensity_minus = numpy.asarray(pd_proc.intensity_minus_net, dtype=numpy.float64)
    total = float(numpy.max(numpy.abs(intensity_plus + intensity_minus))) if intensity_plus.size else 0.
    if total == 0.:
        return 0.
    return float(numpy.max(numpy.abs(intensity_plus - intensity_minus))) / total


def take_lande_of_atom(crystal: Crystal, label: str) -> float:
    """Lande factor of the ion of the atom from the knowledge base (the ion
    of its type_symbol, otherwise the guess of the ion of its element); 2
    (spin only) when it is not known."""
    from cryspy.cif.functions.magnetic_ions import guess_magnetic_ion
    from cryspy.numerics.knowledge_tables import take_magnetic_ions
    from cryspy.numerics.strings import take_element
    type_symbol = str(crystal.atom_site[label].type_symbol)
    d_ion = take_magnetic_ions().get(type_symbol)
    if d_ion is None or d_ion["moment"] == 0.:
        d_ion = guess_magnetic_ion(crystal, take_element(type_symbol))["ion_data"]
    if d_ion is None or d_ion["lande"] is None:
        return 2.
    return float(d_ion["lande"])


def set_field(experiment: DataN, field: float):
    experiment.setup.field = field


def set_polarization(experiment: DataN, polarization: float):
    if experiment.is_attribute("diffrn_radiation"):
        experiment.diffrn_radiation.polarization = polarization
    else:
        experiment.add_items([DiffrnRadiation(polarization=polarization, efficiency=1.)])


def add_susceptibility(crystal: Crystal, label: str, lande: float) -> str:
    """Make the atom paramagnetic: isotropic susceptibility (Ciso) and the
    magnetic form factor of its type with the Lande factor. chi_11 is
    CHI_START until the caller sets the start value (scan_chi_start) and
    names it: the text gives no value."""
    if label not in [str(item.label) for item in crystal.atom_site.items]:
        raise ValueError(f"atom '{label:}' is not in the crystal {crystal.data_name:}.")
    ls_out: list = []
    if not crystal.is_attribute("atom_site_susceptibility"):
        crystal.add_items([AtomSiteSusceptibilityL()])
    l_chi = crystal.atom_site_susceptibility.items
    if label not in [str(item.label) for item in l_chi]:
        l_chi.append(AtomSiteSusceptibility(
            label=label, chi_type="Ciso", chi_11=CHI_START, chi_22=CHI_START, chi_33=CHI_START,
            chi_12=0., chi_13=0., chi_23=0.))
        ls_out.append("susceptibility Ciso")
    if not crystal.is_attribute("atom_site_scat"):
        crystal.add_items([AtomSiteScatL()])
    l_scat = crystal.atom_site_scat.items
    if label not in [str(item.label) for item in l_scat]:
        l_scat.append(AtomSiteScat(label=label, lande=lande, kappa=1.))
        ls_out.append(f"magnetic form factor with Lande factor {lande:} and kappa 1")
    crystal.apply_constraints()
    if len(ls_out) == 0:
        return f"{crystal.data_name:}: atom {label:} is magnetic already."
    return f"{crystal.data_name:}: atom {label:} gets " + " and ".join(ls_out) + "."


def set_chi_type(cryspy_object, chi_type: str, atoms: str = "") -> list[str]:
    """Set the type of the susceptibility tensor ('Ciso' or 'Cani') of the
    atoms (all atoms with a susceptibility when empty, else labels separated
    by ',' or spaces); returns 'crystal: atom' for each changed atom."""
    l_label = [label.lower() for label in atoms.replace(",", " ").split()]
    l_changed = []
    for crystal in take_crystals(cryspy_object):
        if not crystal.is_attribute("atom_site_susceptibility"):
            continue
        for item in crystal.atom_site_susceptibility.items:
            if len(l_label) > 0 and str(item.label).lower() not in l_label:
                continue
            if not (item.is_attribute("chi_type") and item.chi_type == chi_type):
                item.chi_type = chi_type
                l_changed.append(f"{crystal.data_name:}: {item.label:}")
        crystal.apply_constraints()
    return l_changed


def take_free_susceptibility_components(crystal: Crystal, label: str) -> list[str]:
    """Components of the susceptibility tensor of the atom left free by the
    symmetry of its site in an anisotropic tensor (Cani): 'chi_11' alone
    when the site allows only an isotropic one."""
    from cryspy.cif.categories.site_tensor import TENSOR_COMPONENTS, calc_constr_matrix, calc_independent_lines
    sc_tensor = calc_constr_matrix(crystal.atom_site[label].calc_sc_chi(crystal.space_group, crystal.cell))
    return [f"chi_{TENSOR_COMPONENTS[index]:}" for index in calc_independent_lines(sc_tensor)]


def take_isotropic_anisotropic_sites(crystal: Crystal) -> dict[str, list[str]]:
    """{label: free components} of the atoms with an isotropic susceptibility
    (Ciso) whose site allows an anisotropic one (more than one component
    free in Cani)."""
    if not crystal.is_attribute("atom_site_susceptibility"):
        return {}
    d_out = {}
    for item in crystal.atom_site_susceptibility.items:
        if item.is_isotropic():
            l_component = take_free_susceptibility_components(crystal, str(item.label))
            if len(l_component) > 1:
                d_out[str(item.label)] = l_component
    return d_out


ANISOTROPY_TEXT = ("the sites of {atoms} allow an anisotropic susceptibility (Cani, its free components "
                   "in brackets) but their tensors are isotropic (Ciso): after chi_11 is refined, set_chi_type Cani "
                   "for {labels}, refine the susceptibility and keep Cani when chi_sq/n gets clearly better "
                   "(step chi_aniso of the recipe {recipe}). A local anisotropy (an Ising ion) is not "
                   "described by Ciso, whatever chi_11, kappa or the Lande factor.")
ANISOTROPY_MIN_CHI_SQ_PER_N = 2.  # a good fit needs no other model


def describe_anisotropy_allowed(cryspy_object, experiment: DataN) -> str:
    """ANISOTROPY_ALLOWED text of the polarized experiment (flip ratios or
    polarized powder) whose crystals have Ciso atoms on sites that allow
    Cani; "" otherwise."""
    l_kind = take_experiment_kinds(cryspy_object, experiment)
    if "polarized" not in l_kind:
        return ""
    d_atom = {label: l_component for crystal in take_experiment_crystals(cryspy_object, experiment)
              for label, l_component in take_isotropic_anisotropic_sites(crystal).items()}
    if not d_atom:
        return ""
    s_atom = ", ".join(f"{label:} ({', '.join(l_component):})" for label, l_component in d_atom.items())
    recipe = "refine_flip_ratio_nuclear" if "flip_ratio" in l_kind else "refine_polarized_powder"
    return ANISOTROPY_TEXT.format(atoms=s_atom, labels=" ".join(d_atom), recipe=recipe)


def scan_chi_start(cryspy_object, l_item: list[AtomSiteSusceptibility]) -> float:
    """Set chi_11 of the isotropic tensors l_item (all to the same value)
    to the start value of L_CHI_START with the smallest chi_sq; returns it."""
    from cryspy.refinement.rhochi import rhochi_no_refinement
    l_chi_sq = []
    for chi in L_CHI_START:
        for item in l_item:
            item.chi_11 = chi
        for crystal in take_crystals(cryspy_object):
            crystal.apply_constraints()
        chi_sq = float(rhochi_no_refinement(cryspy_object)["chi_sq"])
        l_chi_sq.append(chi_sq if numpy.isfinite(chi_sq) else numpy.inf)
    chi_best = L_CHI_START[int(numpy.argmin(l_chi_sq))]
    for item in l_item:
        item.chi_11 = chi_best
    for crystal in take_crystals(cryspy_object):
        crystal.apply_constraints()
    return chi_best


def scan_twin_time_reversal(cryspy_object, name: str = "", flag_apply: bool = True) -> list[dict]:
    """Choose the time reversal (+1 or -1) of every twin domain (jana_twin) of
    the flip ratio experiments by chi_sq.

    A twin law is a magnetic operation (T, theta): theta = -1 reverses the
    ordered moments of the domain. In a field the ferromagnetic component
    selects theta; for an antiferromagnet the net moment says nothing, so
    the data decide. The domains are tried one after the other with the
    choices made before them.

    Returns one row per domain: experiment, twin id, previous theta,
    chi_sq for +1 and -1, the chosen theta (the better one; the previous
    one when both give the same chi_sq, flag_equal: the domain does not
    depend on it).
    """
    import warnings

    from cryspy.refinement.rhochi import rhochi_no_refinement
    l_row = []
    for diffrn in take_flip_ratio_experiments(cryspy_object, name):
        if not diffrn.is_attribute("jana_twin"):
            continue
        for item in diffrn.jana_twin.items:
            previous = -1 if (item.is_attribute("time_reversal") and int(item.time_reversal) < 0) else 1
            d_chi_sq = {}
            for theta in (1, -1):
                item.time_reversal = theta
                with warnings.catch_warnings():
                    # the warning about the net moment is the question checked here
                    warnings.simplefilter("ignore")
                    d_chi_sq[theta] = float(rhochi_no_refinement(cryspy_object)["chi_sq"])
            # 1e-9 relative: equal up to rounding (zero fraction, symmetric domain)
            flag_equal = abs(d_chi_sq[1] - d_chi_sq[-1]) <= 1e-9 * max(abs(d_chi_sq[1]), 1.)
            if flag_equal:
                chosen = previous
            else:
                chosen = 1 if d_chi_sq[1] < d_chi_sq[-1] else -1
            item.time_reversal = chosen if flag_apply else previous
            l_row.append({"experiment": str(diffrn.data_name), "id": item.id, "previous": previous,
                          "chi_sq_plus": d_chi_sq[1], "chi_sq_minus": d_chi_sq[-1],
                          "chosen": chosen, "flag_equal": flag_equal})
    return l_row
