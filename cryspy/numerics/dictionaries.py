"""Dictionaries of the refinement: their keys, types, axes and units.

The objects (``Crystal``, ``Pd``, ``Diffrn``, ...) are converted to plain
dictionaries by ``get_dictionary`` and the numerical core works on them
(``refinement/by_dictionary.py``); the calculation keeps what it can reuse
in the dictionaries ``dict_in_out`` of the experiments and of their phases.
The classes below declare every key of these dictionaries: its type, the
axes of an array (``Axes``, the component axis first) and the unit
(``Unit``; no unit is a dimensionless value or an index). A new key is
declared here; ``check_dictionary`` compares a dictionary with its
declaration (``tests/functional/test_dictionary_declarations.py`` does it
for every example file).

Coordinate systems: fractional coordinates are along a, b, c; the
Cartesian system of the crystal is x || a*, z || c (CLAUDE.md). Angles
are in radians in the dictionaries, although the rcif files give degrees.

Axes are named by what they count; an axis named twice in one dictionary
has one length. Some axes:

- ``n_symm``: symmetry elements (columns of ``full_symm_elems``), 13
  components ``b_1, b_2, b_3, b_d, r_11, r_12, ..., r_33`` (translation
  ``b/b_d`` and rotation matrix);
- ``n_symm_magnetic``: elements of the magnetic space group (columns of
  ``full_mcif_elems``), the 13 components and the time reversal ``theta``;
- ``n_symm_site``: the elements in use for the sites, those of
  ``full_mcif_elems`` if given, else of ``full_symm_elems``;
- ``n_symm_sf``: the elements summed in the structure factor of a phase.

The global dictionary of an object (``GlobalN.get_dictionary``) is not
declared: its keys are the names of the data blocks (``crystal_fe``,
``pd_powder1``, ...), with the constraints and restraints of the object
(``linear_constraints``, ``restraints``, ...).
"""
import dataclasses
import typing
from typing import Annotated, Any, TypedDict

import numpy
from numpy.typing import NDArray

FloatArray = NDArray[numpy.float64]
IntArray = NDArray[numpy.int_]
BoolArray = NDArray[numpy.bool_]
ComplexArray = NDArray[numpy.complex128]
StrArray = NDArray[numpy.str_]


@dataclasses.dataclass(frozen=True)
class Axes:
    """Axes of an array: their names (str) or fixed lengths (int)."""

    names: tuple

    def __init__(self, *names) -> None:
        object.__setattr__(self, "names", names)


@dataclasses.dataclass(frozen=True)
class Unit:
    """Unit of the values of a key."""

    text: str


class DictBlock(TypedDict):
    """Keys of every data block."""

    name: str
    """Data name of the block (``fe`` of ``data_fe``)."""
    type_name: str
    """Name of the block with the prefix of its class (``crystal_fe``)."""


class DictShell(TypedDict, total=False):
    """Core electrons of an atom (atom_electron_configuration)."""

    core_population: list
    """Population of every core orbital."""
    core_n: list
    """Principal quantum numbers of the Slater functions of the orbitals."""
    core_zeta: list
    """Exponents of the Slater functions."""
    core_coeff: list
    """Coefficients of the Slater functions."""


class DictCrystal(DictBlock, total=False):
    """Crystal or MagCrystal (``model/crystal_dictionary.py``)."""

    # unit cell
    unit_cell_parameters: Annotated[FloatArray, Axes(6), Unit("Å, radians")]
    """a, b, c (Å), alpha, beta, gamma (radians), constrained by the Bravais lattice."""
    flags_unit_cell_parameters: Annotated[BoolArray, Axes(6)]
    """Refined cell parameters."""
    sc_uc: Annotated[FloatArray, Axes(6, 6)]
    """Constraint of the cell by the Bravais lattice: parameters = sc_uc @ parameters + v_uc."""
    v_uc: Annotated[FloatArray, Axes(6), Unit("Å, radians")]
    """Constant part of the constraint of the cell (sc_uc)."""

    # symmetry
    full_symm_elems: Annotated[IntArray, Axes(13, "n_symm")]
    """Elements of the space group: b_1, b_2, b_3, b_d (translation b/b_d), r_11 ... r_33."""
    reduced_symm_elems: Annotated[IntArray, Axes(13, "n_symm_reduced")]
    """Elements of the space group without the centring translations and the inversion."""
    centrosymmetry: bool
    """The space group has the inversion."""
    centrosymmetry_position: Annotated[IntArray, Axes(4)]
    """Position of the inversion centre p_1, p_2, p_3, p_d (fractional p/p_d)."""
    translation_elems: Annotated[IntArray, Axes(4, "n_translation")]
    """Centring translations t_1, t_2, t_3, t_d (fractional t/t_d)."""
    full_mcif_elems: Annotated[IntArray, Axes(14, "n_symm_magnetic")]
    """Elements of the magnetic space group: as full_symm_elems and the time reversal theta (+1, -1)."""

    # atoms
    atom_label: Annotated[StrArray, Axes("n_atom")]
    """Labels of the atoms (atom_site)."""
    atom_type_symbol: Annotated[StrArray, Axes("n_atom")]
    """Type symbols of the atoms (Fe3+)."""
    atom_fract_xyz: Annotated[FloatArray, Axes(3, "n_atom"), Unit("fractional")]
    """Coordinates of the atoms, reduced to [0, 1)."""
    flags_atom_fract_xyz: Annotated[BoolArray, Axes(3, "n_atom")]
    """Refined coordinates, free by the site symmetry."""
    atom_occupancy: Annotated[FloatArray, Axes("n_atom")]
    """Occupancies of the sites."""
    flags_atom_occupancy: Annotated[BoolArray, Axes("n_atom")]
    """Refined occupancies."""
    atom_multiplicity: Annotated[IntArray, Axes("n_atom")]
    """Multiplicities of the sites in the unit cell."""
    atom_b_iso: Annotated[FloatArray, Axes("n_atom"), Unit("Å²")]
    """Isotropic displacement parameters B (8 pi² U)."""
    flags_atom_b_iso: Annotated[BoolArray, Axes("n_atom")]
    """Refined B."""
    atom_beta: Annotated[FloatArray, Axes(6, "n_atom")]
    """Anisotropic displacement parameters beta_11, beta_22, beta_33, beta_12, beta_13, beta_23."""
    flags_atom_beta: Annotated[BoolArray, Axes(6, "n_atom")]
    """Refined beta."""
    atom_scat_length_neutron: Annotated[ComplexArray, Axes("n_atom"), Unit("10⁻¹² cm")]
    """Neutron scattering lengths (the imaginary part is the absorption)."""
    atom_symm_elems_flag: Annotated[BoolArray, Axes("n_symm_site", "n_atom")]
    """Elements of the site symmetry of every atom."""
    atom_site_sc_fract: Annotated[FloatArray, Axes(9, "n_atom")]
    """Constraint of the coordinates by the site symmetry: fract = sc_fract @ fract + sc_b."""
    atom_site_sc_b: Annotated[FloatArray, Axes(3, "n_atom"), Unit("fractional")]
    """Constant part of the constraint of the coordinates (atom_site_sc_fract)."""
    atom_site_aniso_index: Annotated[IntArray, Axes("n_aniso")]
    """Atoms (index of atom_label) with anisotropic displacement parameters."""
    atom_site_aniso_sc_beta: Annotated[FloatArray, Axes(6, 6, "n_aniso")]
    """Constraint of beta by the site symmetry."""
    table_sthovl: Annotated[FloatArray, Axes("n_sthovl_table"), Unit("Å⁻¹")]
    """sin(theta)/lambda of the table of the X-ray scattering amplitudes."""
    table_atom_scattering_amplitude: Annotated[FloatArray, Axes("n_atom", "n_sthovl_table"), Unit("electrons")]
    """X-ray atomic scattering amplitudes of the atoms at table_sthovl."""
    table_wavelength: Annotated[FloatArray, Axes("n_wavelength_table"), Unit("Å")]
    """Wavelengths of the table of the anomalous dispersion."""
    table_atom_dispersion: Annotated[ComplexArray, Axes("n_atom", "n_wavelength_table"), Unit("electrons")]
    """Anomalous dispersion f' + i f'' of the atoms at table_wavelength."""
    shells: dict[str, DictShell]
    """Core electrons of the atoms by label (atom_electron_configuration)."""

    # paramagnetic atoms
    atom_para_label: Annotated[StrArray, Axes("n_atom_para")]
    """Labels of the atoms with a susceptibility (atom_site_susceptibility)."""
    atom_para_index: Annotated[IntArray, Axes("n_atom_para")]
    """Index of the paramagnetic atoms in atom_label."""
    atom_para_susceptibility: Annotated[FloatArray, Axes(6, "n_atom_para"), Unit("μB/T")]
    """chi_11, chi_22, chi_33, chi_12, chi_13, chi_23, Cartesian x || a*, z || c."""
    flags_atom_para_susceptibility: Annotated[BoolArray, Axes(6, "n_atom_para")]
    """Refined susceptibilities."""
    atom_para_sc_chi: Annotated[FloatArray, Axes(6, 6, "n_atom_para")]
    """Constraint of the susceptibility by the site symmetry."""

    # ordered moments
    atom_ordered_label: Annotated[StrArray, Axes("n_atom_ordered")]
    """Labels of the atoms with a magnetic moment (atom_site_moment)."""
    atom_ordered_index: Annotated[IntArray, Axes("n_atom_ordered")]
    """Index of the magnetic atoms in atom_label."""
    atom_ordered_moment_crystalaxis_dn: Annotated[FloatArray, Axes(3, "n_atom_ordered"), Unit("μB")]
    """Moments along the unit vectors of a, b, c, constrained by the site symmetry."""
    flags_atom_ordered_moment_crystalaxis_dn: Annotated[BoolArray, Axes(3, "n_atom_ordered")]
    """Refined moments."""
    atom_ordered_sc_m: Annotated[FloatArray, Axes(9, "n_atom_ordered")]
    """Constraint of the moments by the site symmetry."""

    # exchange
    atom_exchange_label: Annotated[StrArray, Axes("n_exchange")]
    """Labels of the atoms with an exchange tensor (atom_site_exchange)."""
    atom_exchange_index: Annotated[IntArray, Axes("n_exchange")]
    """Index of the atoms in atom_label."""
    atom_exchange_tensor: Annotated[FloatArray, Axes(6, "n_exchange"), Unit("K")]
    """J_11, J_22, J_33, J_12, J_13, J_23 of the molecular field, Cartesian x || a*, z || c."""
    flags_atom_exchange_tensor: Annotated[BoolArray, Axes(6, "n_exchange")]
    """Refined exchange tensors."""
    atom_sc_exchange: Annotated[FloatArray, Axes(6, 6, "n_exchange")]
    """Constraint of the exchange tensors by the site symmetry."""

    # g-tensor of an effective spin 1/2
    atom_g_label: Annotated[StrArray, Axes("n_atom_g")]
    """Labels of the atoms with a g-tensor (atom_site_g_tensor)."""
    atom_g_index: Annotated[IntArray, Axes("n_atom_g")]
    """Index of the atoms with a g-tensor in atom_label."""
    atom_g_tensor: Annotated[FloatArray, Axes(6, "n_atom_g")]
    """g_11, g_22, g_33, g_12, g_13, g_23, Cartesian x || a*, z || c."""
    flags_atom_g_tensor: Annotated[BoolArray, Axes(6, "n_atom_g")]
    """Refined g-tensors."""
    atom_sc_g_tensor: Annotated[FloatArray, Axes(6, 6, "n_atom_g")]
    """Constraint of the g-tensors by the site symmetry."""

    # moments by a table of moments by the direction of the field
    atom_table_label: Annotated[StrArray, Axes("n_atom_table")]
    """Labels of the atoms with a table of moments (atom_site_moment_table_scale)."""
    atom_table_index: Annotated[IntArray, Axes("n_atom_table")]
    """Index of the atoms with a table of moments in atom_label."""
    atom_table_scale: Annotated[FloatArray, Axes("n_atom_table")]
    """Scales of the moments of the tables."""
    flags_atom_table_scale: Annotated[BoolArray, Axes("n_atom_table")]
    """Refined scales."""
    atom_table_row_label: Annotated[StrArray, Axes("n_table_row")]
    """Atom of every row of the table (atom_site_moment_table)."""
    atom_table_row_atom: Annotated[IntArray, Axes("n_table_row")]
    """Index of the atom of every row in atom_table_label."""
    atom_table_field_direction: Annotated[FloatArray, Axes(3, "n_table_row")]
    """Unit vectors of the field directions of the rows, Cartesian x || a*, z || c."""
    atom_table_moment: Annotated[FloatArray, Axes(3, "n_table_row"), Unit("μB")]
    """Moments of the rows, Cartesian x || a*, z || c."""

    # moments by the spin Hamiltonian: crystal field by Stevens parameters
    atom_cef_label: Annotated[StrArray, Axes("n_atom_cef")]
    """Labels of the atoms with a crystal field (atom_site_crystal_field)."""
    atom_cef_index: Annotated[IntArray, Axes("n_atom_cef")]
    """Index of the atoms with a crystal field in atom_label."""
    atom_cef_ion: Annotated[StrArray, Axes("n_atom_cef")]
    """Ions of the atoms (Ho3+), which give J and g."""
    atom_cef_j: Annotated[FloatArray, Axes("n_atom_cef")]
    """Angular momentum J of the multiplet of the ion (S of a 3d ion)."""
    atom_cef_g: Annotated[FloatArray, Axes("n_atom_cef")]
    """Lande factor of the multiplet of the ion."""
    atom_cef_parameters: Annotated[FloatArray, Axes(27, "n_atom_cef"), Unit("meV")]
    """Stevens parameters B_n^m in the order of crystal_field.STEVENS_INDICES."""
    flags_atom_cef_parameters: Annotated[BoolArray, Axes(27, "n_atom_cef")]
    """Refined Stevens parameters."""
    atom_cef_axes: Annotated[FloatArray, Axes(9, "n_atom_cef")]
    """Axes of the Stevens parameters: rows x, y, z in the Cartesian system x || a*, z || c."""

    # magnetic form factors
    mag_atom_label: Annotated[StrArray, Axes("n_mag_atom")]
    """Labels of the magnetic atoms (atom_site_scat)."""
    mag_atom_index: Annotated[IntArray, Axes("n_mag_atom")]
    """Index of the magnetic atoms in atom_label."""
    mag_atom_lande_factor: Annotated[FloatArray, Axes("n_mag_atom")]
    """Landé factors."""
    flags_mag_atom_lande_factor: Annotated[BoolArray, Axes("n_mag_atom")]
    """Refined Landé factors."""
    mag_atom_kappa: Annotated[FloatArray, Axes("n_mag_atom")]
    """Expansion coefficients kappa of the magnetic form factors."""
    flags_mag_atom_kappa: Annotated[BoolArray, Axes("n_mag_atom")]
    """Refined kappa."""
    mag_atom_j0_parameters: Annotated[FloatArray, Axes(7, "n_mag_atom")]
    """A, a, B, b, C, c, D of <j0> (International Tables C, 4.4.5)."""
    mag_atom_j2_parameters: Annotated[FloatArray, Axes(7, "n_mag_atom")]
    """A, a, B, b, C, c, D of <j2> (International Tables C, 4.4.5)."""
    mag_atom_radial_slater: Annotated[FloatArray, Axes(3, "n_slater_function", "n_mag_atom")]
    """n, zeta (Bohr⁻¹) and coefficients of the Slater functions of the magnetic
    orbitals (atom_rho_orbital_radial_slater); zero coefficients for the atoms
    with the tabulated <j0>, <j2>."""
    mag_atom_para_index: Annotated[IntArray, Axes("n_atom_para")]
    """Index of the paramagnetic atoms in mag_atom_label."""
    mag_atom_ordered_index: Annotated[IntArray, Axes("n_atom_ordered")]
    """Index of the atoms with a moment in mag_atom_label."""

    # magnetic structures with propagation vectors
    magnetic_k_vector: Annotated[FloatArray, Axes(3, "n_k"), Unit("reciprocal lattice units")]
    """Propagation vectors."""
    magnetic_k_op_rotation: Annotated[FloatArray, Axes(9, "n_k_op")]
    """Rotations R of the superspace operations."""
    magnetic_k_op_translation: Annotated[FloatArray, Axes(3, "n_k_op"), Unit("fractional")]
    """Translations t of the superspace operations."""
    magnetic_k_op_moment: Annotated[FloatArray, Axes(9, "n_k_op")]
    """Matrices theta det(R) R acting on the moments."""
    magnetic_k_op_phase: Annotated[FloatArray, Axes("n_k", "n_k_op")]
    """Phases phi_n = k_n.t - tau_n of the operations for every propagation vector."""
    magnetic_k_op_conjugate: Annotated[BoolArray, Axes("n_k", "n_k_op")]
    """Operations that turn k_n into -k_n."""
    magnetic_k_centring: Annotated[FloatArray, Axes(3, "n_k_centring"), Unit("fractional")]
    """Centring translations of the superspace group."""
    atom_fourier_label: Annotated[StrArray, Axes("n_fourier")]
    """Labels of the Fourier entries: one per atom and propagation vector."""
    atom_fourier_index: Annotated[IntArray, Axes("n_fourier")]
    """Index of the Fourier entries in atom_label."""
    mag_atom_fourier_index: Annotated[IntArray, Axes("n_fourier")]
    """Index of the Fourier entries in mag_atom_label."""
    atom_fourier_k_index: Annotated[IntArray, Axes("n_fourier")]
    """Index of the propagation vector (column of magnetic_k_vector) of the entries."""
    atom_fourier_row_atom: Annotated[IntArray, Axes("n_fourier_row")]
    """Fourier entry of every row of atom_site_moment_Fourier."""
    atom_fourier_row_axis: Annotated[IntArray, Axes("n_fourier_row")]
    """Axis of every row: 0, 1, 2 for a, b, c."""
    atom_fourier_cos: Annotated[FloatArray, Axes("n_fourier_row"), Unit("μB")]
    """Cosine Fourier components of the moments along the unit vector of the axis."""
    flags_atom_fourier_cos: Annotated[BoolArray, Axes("n_fourier_row")]
    """Refined cosine components, free by the symmetry."""
    atom_fourier_sin: Annotated[FloatArray, Axes("n_fourier_row"), Unit("μB")]
    """Sine Fourier components of the moments along the unit vector of the axis."""
    flags_atom_fourier_sin: Annotated[BoolArray, Axes("n_fourier_row")]
    """Refined sine components, free by the symmetry."""
    atom_fourier_constraint: Annotated[FloatArray, Axes("n_fourier_value", "n_fourier_value")]
    """Constraint of the cosine and sine components (2 n_fourier_row values) by the symmetry."""

    # multipoles
    atom_rho_multipole_label: Annotated[StrArray, Axes("n_multipole")]
    """Labels of the atoms with a multipole density (atom_rho_multipole)."""
    atom_rho_multipole_type_symbol: Annotated[StrArray, Axes("n_multipole")]
    """Type symbols of these atoms."""
    atom_rho_multipole_orbital: Annotated[StrArray, Axes("n_multipole")]
    """Orbitals of the radial functions."""
    atom_rho_multipole_kappa: Annotated[FloatArray, Axes("n_multipole")]
    """Expansion coefficients kappa of the radial functions."""
    flags_atom_rho_multipole_kappa: Annotated[BoolArray, Axes("n_multipole")]
    """Refined kappa."""
    atom_rho_multipole_lm: Annotated[IntArray, Axes("n_lm", "n_multipole")]
    """Indices (l, m) of the populations, coded by atom_rho_multipole.py."""
    atom_rho_multipole_plm: Annotated[FloatArray, Axes("n_lm", "n_multipole")]
    """Populations P_lm of the spherical harmonics."""
    flags_atom_rho_multipole_plm: Annotated[BoolArray, Axes("n_lm", "n_multipole")]
    """Refined populations."""
    atom_rho_multipole_n_zeta_coeff: tuple
    """Principal numbers, exponents and coefficients of the Slater radial functions."""
    atom_local_axes_label: Annotated[StrArray, Axes("n_local_axes")]
    """Labels of the atoms with local axes (atom_local_axes)."""
    atom_local_axes_matrix: Annotated[FloatArray, Axes(9, "n_local_axes")]
    """Rotation matrices from the local axes to the Cartesian system of the crystal."""


class DictExperiment(DictBlock, total=False):
    """Keys shared by the experiments: radiation, phases and setup."""

    phase_name: Annotated[StrArray, Axes("n_phase")]
    """Labels of the phases (names of the crystals)."""
    matching_mode: str
    """Profile matching of a powder pattern: off, free or fixed integrated intensities (rhochi_profile_matching)."""
    matching_peaks: dict
    """Integrated intensities of the profile matching by phase."""
    phase_scale: Annotated[FloatArray, Axes("n_phase")]
    """Scale factors of the phases."""
    flags_phase_scale: Annotated[BoolArray, Axes("n_phase")]
    """Refined scale factors."""
    phase_ig: Annotated[FloatArray, Axes("n_phase"), Unit("deg²")]
    """Isotropic Gaussian size broadening IG of the phases."""
    flags_phase_ig: Annotated[BoolArray, Axes("n_phase")]
    """Refined IG."""
    phase_resolution_parameters: Annotated[FloatArray, Axes(5, "n_phase"), Unit("deg², deg")]
    """U, V, W (deg²), X, Y (deg) added to the resolution for every phase."""
    flags_phase_resolution_parameters: Annotated[BoolArray, Axes(5, "n_phase")]
    """Refined resolution parameters of the phases."""
    radiation: Annotated[StrArray, Axes(1)]
    """Radiation: neutrons or X-rays."""
    wavelength: Annotated[FloatArray, Axes(1), Unit("Å")]
    """Wavelength."""
    flags_wavelength: Annotated[BoolArray, Axes(1)]
    """Refined wavelength."""
    c_lambda2: Annotated[FloatArray, Axes(1)]
    """Ratio of the intensity of lambda/2 in the beam."""
    flags_c_lambda2: Annotated[BoolArray, Axes(1)]
    """Refined ratio of lambda/2."""
    magnetic_field: Annotated[FloatArray, Axes(1), Unit("T")]
    """Magnetic field."""
    temperature: Annotated[FloatArray, Axes(1), Unit("K")]
    """Temperature."""
    field_averaging_method: Annotated[StrArray, Axes(1)]
    """Averaging of a 1D powder over the directions of the field: analytical or numerical."""
    field_averaging_n_directions: Annotated[IntArray, Axes(1)]
    """Number of the directions of the field of the numerical averaging."""
    k: Annotated[FloatArray, Axes(1)]
    """Polarization factor of the radiation K."""
    cthm: Annotated[FloatArray, Axes(1)]
    """cos²(2theta_M) of the monochromator."""
    beam_polarization: Annotated[FloatArray, Axes(1)]
    """Polarization of the neutron beam."""
    flags_beam_polarization: Annotated[BoolArray, Axes(1)]
    """Refined polarization."""
    flipper_efficiency: Annotated[FloatArray, Axes(1)]
    """Efficiency of the flipper."""
    flags_flipper_efficiency: Annotated[BoolArray, Axes(1)]
    """Refined efficiency."""
    offset_sycos: Annotated[FloatArray, Axes(1)]
    """Sample displacement, the term in cos(theta) of the zero shift."""
    flags_offset_sycos: Annotated[BoolArray, Axes(1)]
    """Refined sycos."""
    offset_sysin: Annotated[FloatArray, Axes(1)]
    """Sample transparency, the term in sin(2 theta) of the zero shift."""
    flags_offset_sysin: Annotated[BoolArray, Axes(1)]
    """Refined sysin."""
    extinction_model: str
    """Model of the extinction: gauss, lorentz or qani."""
    extinction_radius: Annotated[FloatArray, Axes(1), Unit("μm")]
    """Radius of the mosaic blocks."""
    flags_extinction_radius: Annotated[BoolArray, Axes(1)]
    """Refined radius."""
    extinction_mosaicity: Annotated[FloatArray, Axes(1), Unit("minutes of arc")]
    """Mosaicity."""
    flags_extinction_mosaicity: Annotated[BoolArray, Axes(1)]
    """Refined mosaicity."""
    extinction_q_hh: Annotated[FloatArray, Axes(1)]
    """Component hh of the anisotropic extinction (model qani)."""
    flags_extinction_q_hh: Annotated[BoolArray, Axes(1)]
    """Refined q_hh."""
    extinction_q_kk: Annotated[FloatArray, Axes(1)]
    """Component kk of the anisotropic extinction."""
    flags_extinction_q_kk: Annotated[BoolArray, Axes(1)]
    """Refined q_kk."""
    extinction_q_ll: Annotated[FloatArray, Axes(1)]
    """Component ll of the anisotropic extinction."""
    flags_extinction_q_ll: Annotated[BoolArray, Axes(1)]
    """Refined q_ll."""
    extinction_q_hk: Annotated[FloatArray, Axes(1)]
    """Component hk of the anisotropic extinction."""
    flags_extinction_q_hk: Annotated[BoolArray, Axes(1)]
    """Refined q_hk."""
    extinction_q_hl: Annotated[FloatArray, Axes(1)]
    """Component hl of the anisotropic extinction."""
    flags_extinction_q_hl: Annotated[BoolArray, Axes(1)]
    """Refined q_hl."""
    extinction_q_kl: Annotated[FloatArray, Axes(1)]
    """Component kl of the anisotropic extinction."""
    flags_extinction_q_kl: Annotated[BoolArray, Axes(1)]
    """Refined q_kl."""
    flag_asymmetry: bool | None
    """chi_sq of the asymmetry of polarized neutrons (chi2_asymmetry)."""


class DictPowder(DictExperiment, total=False):
    """Keys shared by the powder experiments at constant wavelength."""

    resolution_parameters: Annotated[FloatArray, Axes(5), Unit("deg², deg")]
    """U, V, W (deg²) of the Gaussian and X, Y (deg) of the Lorentzian width (FullProf)."""
    flags_resolution_parameters: Annotated[BoolArray, Axes(5)]
    """Refined resolution parameters."""
    asymmetry_parameters: Annotated[FloatArray, Axes(4)]
    """Asymmetry p1, p2, p3, p4 of the peaks."""
    flags_asymmetry_parameters: Annotated[BoolArray, Axes(4)]
    """Refined asymmetry."""
    offset_ttheta: Annotated[FloatArray, Axes(1), Unit("radians")]
    """Zero shift of 2theta."""
    flags_offset_ttheta: Annotated[BoolArray, Axes(1)]
    """Refined zero shift."""
    flag_chi_sq_sum: bool
    """chi_sq of the sum of up and down (unpolarized: of the profile)."""
    flag_chi_sq_difference: bool
    """chi_sq of the difference of up and down."""
    texture_name: Annotated[StrArray, Axes("n_texture")]
    """Phases with the March-Dollase texture."""
    texture_g1: Annotated[FloatArray, Axes("n_texture")]
    """Parameter G1 of the texture."""
    flags_texture_g1: Annotated[BoolArray, Axes("n_texture")]
    """Refined G1."""
    texture_g2: Annotated[FloatArray, Axes("n_texture")]
    """Parameter G2 of the texture."""
    flags_texture_g2: Annotated[BoolArray, Axes("n_texture")]
    """Refined G2."""
    texture_axis: Annotated[FloatArray, Axes(3, "n_texture")]
    """Axis of the texture (reciprocal lattice units)."""
    flags_texture_axis: Annotated[BoolArray, Axes(3, "n_texture")]
    """Refined axis."""


class DictPd(DictPowder, total=False):
    """1D powder experiment at constant wavelength (``model/pd.py``)."""

    ttheta: Annotated[FloatArray, Axes("n_point"), Unit("radians")]
    """2theta of the points in the range."""
    signal_exp: Annotated[FloatArray, Axes(2, "n_point"), Unit("counts")]
    """Measured intensity and its sigma (unpolarized)."""
    signal_exp_plus: Annotated[FloatArray, Axes(2, "n_point"), Unit("counts")]
    """Measured intensity and sigma, polarization up."""
    signal_exp_minus: Annotated[FloatArray, Axes(2, "n_point"), Unit("counts")]
    """Measured intensity and sigma, polarization down."""
    excluded_points: Annotated[BoolArray, Axes("n_point")]
    """Points left out of chi_sq."""
    background_ttheta: Annotated[FloatArray, Axes("n_background"), Unit("radians")]
    """2theta of the points of the background."""
    background_intensity: Annotated[FloatArray, Axes("n_background"), Unit("counts")]
    """Intensities of the points of the background."""
    flags_background_intensity: Annotated[BoolArray, Axes("n_background")]
    """Refined intensities of the background."""


class DictPd2d(DictPowder, total=False):
    """2D powder experiment on a gamma-nu grid (``model/pd2d.py``)."""

    gamma: Annotated[FloatArray, Axes("n_gamma"), Unit("radians")]
    """Gamma of the grid in the range."""
    nu: Annotated[FloatArray, Axes("n_nu"), Unit("radians")]
    """Nu of the grid in the range."""
    signal_exp: Annotated[FloatArray, Axes(2, "n_gamma", "n_nu"), Unit("counts")]
    """Measured intensity and its sigma (unpolarized)."""
    signal_exp_plus: Annotated[FloatArray, Axes(2, "n_gamma", "n_nu"), Unit("counts")]
    """Measured intensity and sigma, polarization up."""
    signal_exp_minus: Annotated[FloatArray, Axes(2, "n_gamma", "n_nu"), Unit("counts")]
    """Measured intensity and sigma, polarization down."""
    excluded_points: Annotated[BoolArray, Axes("n_gamma", "n_nu")]
    """Points left out of chi_sq."""
    offset_gamma: Annotated[FloatArray, Axes(1), Unit("radians")]
    """Zero shift of gamma."""
    flags_offset_gamma: Annotated[BoolArray, Axes(1)]
    """Refined zero shift of gamma."""
    offset_nu: Annotated[FloatArray, Axes(1), Unit("radians")]
    """Zero shift of nu."""
    flags_offset_nu: Annotated[BoolArray, Axes(1)]
    """Refined zero shift of nu."""
    resolution_phi_parameter: Annotated[FloatArray, Axes(1)]
    """Dependence of the resolution on phi."""
    flags_resolution_phi_parameter: Annotated[BoolArray, Axes(1)]
    """Refined dependence on phi."""
    background_gamma: Annotated[FloatArray, Axes("n_background_gamma"), Unit("radians")]
    """Gamma of the grid of the background."""
    background_nu: Annotated[FloatArray, Axes("n_background_nu"), Unit("radians")]
    """Nu of the grid of the background."""
    background_intensity: Annotated[FloatArray, Axes("n_background_gamma", "n_background_nu"), Unit("counts")]
    """Intensities of the grid of the background."""
    flags_background_intensity: Annotated[BoolArray, Axes("n_background_gamma", "n_background_nu")]
    """Refined intensities of the background."""


class DictTof(DictExperiment, total=False):
    """Time-of-flight powder experiment (``model/tof.py``)."""

    time: Annotated[FloatArray, Axes("n_point"), Unit("μs")]
    """Time of flight of the points in the range."""
    time_min: float
    """Minimal time of flight of the range, μs."""
    time_max: float
    """Maximal time of flight of the range, μs."""
    signal_exp: Annotated[FloatArray, Axes(2, "n_point"), Unit("counts")]
    """Measured intensity and its sigma (unpolarized)."""
    signal_exp_plus: Annotated[FloatArray, Axes(2, "n_point"), Unit("counts")]
    """Measured intensity and sigma, polarization up."""
    signal_exp_minus: Annotated[FloatArray, Axes(2, "n_point"), Unit("counts")]
    """Measured intensity and sigma, polarization down."""
    excluded_points: Annotated[BoolArray, Axes("n_point")]
    """Points left out of chi_sq."""
    ttheta_bank: float
    """2theta of the detector bank, radians."""
    neutron_type: str
    """Neutrons: thermal or epithermal (the conversion of d to time)."""
    zero: Annotated[FloatArray, Axes(1), Unit("μs")]
    """Zero of the conversion t = zero + dtt1 d + dtt2 d²."""
    flags_zero: Annotated[BoolArray, Axes(1)]
    """Refined zero."""
    dtt1: Annotated[FloatArray, Axes(1), Unit("μs/Å")]
    """Linear term of the conversion of d to time."""
    flags_dtt1: Annotated[BoolArray, Axes(1)]
    """Refined dtt1."""
    dtt2: Annotated[FloatArray, Axes(1), Unit("μs/Å²")]
    """Quadratic term of the conversion of d to time."""
    flags_dtt2: Annotated[BoolArray, Axes(1)]
    """Refined dtt2."""
    zerot: Annotated[FloatArray, Axes(1), Unit("μs")]
    """Zero of the thermal part of the conversion (epithermal neutrons)."""
    flags_zerot: Annotated[BoolArray, Axes(1)]
    """Refined zerot."""
    dtt1t: Annotated[FloatArray, Axes(1), Unit("μs/Å")]
    """Linear term of the thermal part of the conversion."""
    flags_dtt1t: Annotated[BoolArray, Axes(1)]
    """Refined dtt1t."""
    dtt2t: Annotated[FloatArray, Axes(1), Unit("μs/Å²")]
    """Quadratic term of the thermal part of the conversion."""
    flags_dtt2t: Annotated[BoolArray, Axes(1)]
    """Refined dtt2t."""
    profile_peak_shape: str
    """Shape of the peaks: pseudo-Voigt, Gauss or type0m (tof_profile)."""
    profile_alphas: Annotated[FloatArray, Axes("n_alpha")]
    """alpha0, alpha1 of the rise of the peaks."""
    flags_profile_alphas: Annotated[BoolArray, Axes("n_alpha")]
    """Refined alphas."""
    profile_betas: Annotated[FloatArray, Axes("n_beta")]
    """beta0, beta1 of the decay of the peaks."""
    flags_profile_betas: Annotated[BoolArray, Axes("n_beta")]
    """Refined betas."""
    profile_sigmas: Annotated[FloatArray, Axes(3)]
    """sigma0, sigma1, sigma2 of the Gaussian width."""
    flags_profile_sigmas: Annotated[BoolArray, Axes(3)]
    """Refined sigmas."""
    profile_gammas: Annotated[FloatArray, Axes(3)]
    """gamma0, gamma1, gamma2 of the Lorentzian width."""
    flags_profile_gammas: Annotated[BoolArray, Axes(3)]
    """Refined gammas."""
    profile_rs: Annotated[FloatArray, Axes(1)]
    """Switch of the decay rs of the type0m profile."""
    flags_profile_rs: Annotated[BoolArray, Axes(1)]
    """Refined rs."""
    profile_size_g: Annotated[FloatArray, Axes(1)]
    """Gaussian size broadening."""
    flags_profile_size_g: Annotated[BoolArray, Axes(1)]
    """Refined Gaussian size broadening."""
    profile_size_l: Annotated[FloatArray, Axes(1)]
    """Lorentzian size broadening."""
    flags_profile_size_l: Annotated[BoolArray, Axes(1)]
    """Refined Lorentzian size broadening."""
    profile_strain_g: Annotated[FloatArray, Axes(1)]
    """Gaussian strain broadening."""
    flags_profile_strain_g: Annotated[BoolArray, Axes(1)]
    """Refined Gaussian strain broadening."""
    profile_strain_l: Annotated[FloatArray, Axes(1)]
    """Lorentzian strain broadening."""
    flags_profile_strain_l: Annotated[BoolArray, Axes(1)]
    """Refined Lorentzian strain broadening."""
    background_time_max: float
    """Time of flight that scales the polynomial background, μs."""
    background_coefficients: Annotated[FloatArray, Axes("n_coefficient")]
    """Coefficients of the polynomial background."""
    flags_background_coefficients: Annotated[BoolArray, Axes("n_coefficient")]
    """Refined coefficients of the background."""
    background_time: Annotated[FloatArray, Axes("n_background"), Unit("μs")]
    """Times of the points of the background."""
    background_intensity: Annotated[FloatArray, Axes("n_background"), Unit("counts")]
    """Intensities of the points of the background."""
    flags_background_intensity: Annotated[BoolArray, Axes("n_background")]
    """Refined intensities of the background."""
    spectrum_incident_type: str
    """Function of the incident spectrum (tof_intensity_incident)."""
    spectrum_incident_coefficients: Annotated[FloatArray, Axes("n_spectrum_coefficient")]
    """Coefficients of the incident spectrum."""
    flags_spectrum_incident_coefficients: Annotated[BoolArray, Axes("n_spectrum_coefficient")]
    """Refined coefficients of the incident spectrum."""


class DictDiffrn(DictExperiment, total=False):
    """Single crystal experiment: flipping ratios or intensities (``model/diffrn.py``)."""

    index_hkl: Annotated[FloatArray, Axes(3, "n_hkl")]
    """Miller indices of the reflections (fractional for satellites)."""
    flip_ratio_es: Annotated[FloatArray, Axes(2, "n_hkl")]
    """Measured flipping ratios and their sigma."""
    intensity_es: Annotated[FloatArray, Axes(2, "n_hkl")]
    """Measured intensities and their sigma."""
    flip_ratio_excluded: Annotated[BoolArray, Axes("n_hkl")]
    """Reflections left out of chi_sq."""
    wavelength_hkl: Annotated[FloatArray, Axes("n_hkl"), Unit("Å")]
    """Wavelength of every reflection (Laue)."""
    angle_omega_chi_phi: Annotated[FloatArray, Axes(3, "n_hkl"), Unit("degrees")]
    """omega, chi, phi of the peak of a four-circle measurement (Busing & Levy)."""
    matrix_u: Annotated[FloatArray, Axes(9)]
    """Orientation matrix U (u_11, u_12, ..., u_33)."""
    matrix_ub: Annotated[FloatArray, Axes(9), Unit("Å⁻¹")]
    """Matrix UB."""
    magnetic_field: Annotated[FloatArray, Axes(3), Unit("T")]  # type: ignore[misc]
    """Field vector in the Cartesian system of the crystal: B times the third row of U."""
    twin_fraction: Annotated[FloatArray, Axes("n_twin")]
    """Volume fractions of the twin domains."""
    flags_twin_fraction: Annotated[BoolArray, Axes("n_twin")]
    """Refined twin fractions."""
    twin_matrices: Annotated[FloatArray, Axes(9, "n_twin")]
    """Matrices of the twin domains."""
    twin_time_reversal: Annotated[FloatArray, Axes("n_twin")]
    """Time reversal of the twin domains (+1, -1)."""
    magnetic_domain_fraction: Annotated[FloatArray, Axes("n_domain")]
    """Volume fractions of the magnetic domains."""
    flags_magnetic_domain_fraction: Annotated[BoolArray, Axes("n_domain")]
    """Refined fractions of the magnetic domains."""
    magnetic_domain_matrices: Annotated[FloatArray, Axes(9, "n_domain")]
    """Matrices of the magnetic domains."""
    magnetic_domain_time_reversal: Annotated[FloatArray, Axes("n_domain")]
    """Time reversal of the magnetic domains (+1, -1)."""
    absorption_mu: Annotated[FloatArray, Axes(1), Unit("mm⁻¹")]
    """Linear absorption coefficient (exptl_absorpt)."""
    flags_absorption_mu: Annotated[BoolArray, Axes(1)]
    """Refined mu."""
    absorption_radius: Annotated[FloatArray, Axes(1), Unit("mm")]
    """Radius of a spherical or cylindrical sample."""
    flags_absorption_radius: Annotated[BoolArray, Axes(1)]
    """Refined radius."""
    absorption_size: Annotated[FloatArray, Axes(3), Unit("mm")]
    """Sizes of a sample of the shape of a box."""
    flags_absorption_size: Annotated[BoolArray, Axes(3)]
    """Refined sizes."""
    absorption_euler: Annotated[FloatArray, Axes(3), Unit("radians")]
    """Euler angles of the sample in the frame of the diffractometer."""
    flags_absorption_euler: Annotated[BoolArray, Axes(3)]
    """Refined Euler angles."""
    absorption_diffracted_beam: str
    """Direction of the diffracted beam in the absorption correction."""


class DictMem(TypedDict, total=False):
    """Parameters of the maximum entropy method (block mem_parameters, no name)."""

    points_abc: Annotated[IntArray, Axes(3)]
    """Number of points along a, b, c."""
    channel_nucl: bool
    """Nuclear channel."""
    channel_col: bool
    """Collinear magnetic channel."""
    channel_ani: bool
    """Anisotropic (paramagnetic) magnetic channel."""
    magnetization_plus: float
    """Total positive magnetization of the unit cell, μB."""
    magnetization_minus: float
    """Total negative magnetization of the unit cell, μB."""
    flag_uniform_prior_density: bool
    """Uniform prior density instead of the one of the model."""
    flag_asymmetry: bool
    """Asymmetry instead of flipping ratios."""
    gof_desired: float
    """Goodness of fit at which the reconstruction stops."""
    file_spin_density: str | None
    """File of the reconstructed spin density."""
    file_magnetization_density: str | None
    """File of the reconstructed magnetization density."""
    file_nuclear_density: str | None
    """File of the reconstructed nuclear density."""


# what the calculation keeps (dict_in_out) for a phase of an experiment

class DictInOutPhase(TypedDict, total=False):
    """Keys of the cache of a phase shared by the experiments."""

    index_hkl: Annotated[IntArray, Axes(3, "n_hkl")]
    """Miller indices of the reflections."""
    sthovl: Annotated[FloatArray, Axes("n_hkl"), Unit("Å⁻¹")]
    """sin(theta)/lambda of the reflections."""
    full_symm_elems: Annotated[IntArray, Axes(13, "n_symm")]
    """Symmetry elements of the structure factor."""
    atom_multiplicity: Annotated[IntArray, Axes("n_atom")]
    """Multiplicities of the sites."""
    debye_waller_factor: Annotated[FloatArray, Axes("n_hkl", "n_symm_sf", "n_atom")]
    """Debye-Waller factors of the atoms."""
    f_asym: Annotated[ComplexArray, Axes("n_hkl", "n_atom"), Unit("10⁻¹² cm")]
    """Contributions of the asymmetric atoms to the nuclear structure factor."""
    f_nucl: Annotated[ComplexArray, Axes("n_hkl"), Unit("10⁻¹² cm")]
    """Nuclear structure factors."""
    f_charge: Annotated[ComplexArray, Axes("n_hkl"), Unit("electrons")]
    """X-ray structure factors."""
    pr_1: Annotated[ComplexArray, Axes("n_hkl", "n_symm_sf", "n_atom")]
    """Phase factors exp(2 pi i h (R x + b)) of the atoms (calc_f_nucl_by_dictionary)."""
    pr_2: Annotated[ComplexArray, Axes("n_hkl", "n_symm_sf")]
    """Phase factors of the symmetry elements."""
    pr_3: Annotated[ComplexArray, Axes("n_hkl")]
    """Factor of the centring translations."""
    pr_4: Annotated[ComplexArray, Axes("n_hkl")]
    """Factor of the inversion centre."""
    pr_5: Annotated[FloatArray, Axes(9, "n_symm_sf")]
    """Rotations of the symmetry elements of the magnetic structure factor."""
    atom_para_debye_waller_factor: Annotated[FloatArray, Axes("n_hkl", "n_symm_sf", "n_atom_para")]
    """Debye-Waller factors of the paramagnetic atoms."""
    atom_para_form_factor: Annotated[FloatArray, Axes("n_hkl", "n_atom_para")]
    """Magnetic form factors of the paramagnetic atoms."""
    atom_para_multiplicity: Annotated[IntArray, Axes("n_atom_para")]
    """Multiplicities of the paramagnetic atoms."""
    pr_1_atom_para: Annotated[ComplexArray, Axes("n_hkl", "n_symm_sf", "n_atom_para")]
    """Phase factors of the paramagnetic atoms."""
    sft_ccs: Annotated[ComplexArray, Axes(9, "n_hkl"), Unit("10⁻¹² cm/T")]
    """Structure factor tensors of the susceptibility in the Cartesian system."""
    sft_ccs_asym: Annotated[ComplexArray, Axes(9, "n_hkl", "n_atom_para"), Unit("10⁻¹² cm/T")]
    """Contributions of the paramagnetic atoms to the structure factor tensors."""
    atom_ordered_debye_waller_factor: Annotated[FloatArray, Axes("n_hkl", "n_symm_sf", "n_atom_ordered")]
    """Debye-Waller factors of the atoms with a moment."""
    atom_ordered_form_factor: Annotated[FloatArray, Axes("n_hkl", "n_atom_ordered")]
    """Magnetic form factors of the atoms with a moment."""
    atom_ordered_multiplicity: Annotated[IntArray, Axes("n_atom_ordered")]
    """Multiplicities of the atoms with a moment."""
    pr_1_atom_ordered: Annotated[ComplexArray, Axes("n_hkl", "n_symm_sf", "n_atom_ordered")]
    """Phase factors of the atoms with a moment."""
    f_m_o: Annotated[ComplexArray, Axes(3, "n_hkl"), Unit("μB")]
    """Magnetic structure factors of the ordered moments in the Cartesian system."""
    f_m_perp_o: Annotated[ComplexArray, Axes(3, "n_hkl"), Unit("μB")]
    """Their components perpendicular to the scattering vector."""
    eq_ccs: Annotated[FloatArray, Axes(3, "n_hkl")]
    """Unit scattering vectors in the Cartesian system."""
    flag_only_orbital: bool
    """Magnetic atoms with an orbital moment only (multipoles)."""
    multiplicity_hkl: Annotated[IntArray, Axes("n_hkl")]
    """Multiplicities of the powder reflections."""
    iint_plus: Any
    """Integrated intensities, polarization up (axes by experiment)."""
    iint_minus: Any
    """Integrated intensities, polarization down (axes by experiment)."""
    signal_plus: Any
    """Calculated signal of the phase, polarization up."""
    signal_minus: Any
    """Calculated signal of the phase, polarization down."""
    texture_sh_correction: Any
    """Correction of the intensities by the texture of spherical harmonics."""
    texture_sh_harmonics: Any
    """Spherical harmonics of the texture at the reflections."""
    texture_sh_laue_class: str
    """Laue class of the texture of spherical harmonics."""
    induced_factors: "DictInOutPhase"
    """Factors of the structure factor of the atoms with moments induced by
    the field (calc_f_m_by_induced_moments_by_dictionary), under the keys of
    the paramagnetic atoms (atom_para_*) for these atoms."""


class DictInOutPhasePd(DictInOutPhase, total=False):
    """Cache of a phase of a 1D powder experiment."""

    ttheta_hkl: Annotated[FloatArray, Axes("n_hkl"), Unit("radians")]
    """2theta of the reflections."""
    profile_pv: Annotated[FloatArray, Axes("n_point", "n_hkl")]
    """Normalized pseudo-Voigt profiles of the reflections at the points."""
    iint_plus_with_factors: Annotated[FloatArray, Axes("n_hkl")]
    """Integrated intensities up with the Lorentz and the other factors."""
    iint_minus_with_factors: Annotated[FloatArray, Axes("n_hkl")]
    """Integrated intensities down with the Lorentz and the other factors."""
    atom_dispersion: Annotated[ComplexArray, Axes("n_atom"), Unit("electrons")]
    """Anomalous dispersion of the atoms at the wavelength."""
    index_hkl_magnetic_k: Annotated[FloatArray, Axes(3, "n_hkl_k")]
    """Magnetic satellites h ± k."""
    k_index_magnetic_k: Annotated[IntArray, Axes("n_hkl_k")]
    """Propagation vector of every satellite."""
    ttheta_hkl_magnetic_k: Annotated[FloatArray, Axes("n_hkl_k"), Unit("radians")]
    """2theta of the satellites."""
    iint_magnetic_k: Annotated[FloatArray, Axes("n_hkl_k")]
    """Integrated intensities of the satellites."""
    iint_magnetic_k_with_factors: Annotated[FloatArray, Axes("n_hkl_k")]
    """Integrated intensities of the satellites with the factors."""
    y_magnetic_hkl: Any
    """Magnetic broadening of the reflections."""
    magnetic_broadening_rotations: Any
    """Rotations of the magnetic broadening."""
    magnetic_broadening_y: Any
    """Widths of the magnetic broadening."""
    stacking_fault_flag_hkl: Any
    """Reflections broadened by the stacking faults."""


class DictInOutPhasePd2d(DictInOutPhase, total=False):
    """Cache of a phase of a 2D powder experiment."""

    ttheta_hkl: Annotated[FloatArray, Axes("n_hkl"), Unit("radians")]
    """2theta of the reflections."""
    gamma_hkl: Annotated[FloatArray, Axes("n_hkl"), Unit("radians")]
    """Gamma of the reflections at nu = 0."""
    nu_hkl: Annotated[FloatArray, Axes("n_hkl"), Unit("radians")]
    """Nu of the reflections."""
    iint_plus_perp: Annotated[FloatArray, Axes("n_hkl")]
    """Integrated intensities, polarization up, Q perpendicular to the field."""
    iint_minus_perp: Annotated[FloatArray, Axes("n_hkl")]
    """Integrated intensities, polarization down, Q perpendicular to the field."""
    iint_plus_par: Annotated[FloatArray, Axes("n_hkl")]
    """Integrated intensities, polarization up, Q parallel to the field."""
    iint_minus_par: Annotated[FloatArray, Axes("n_hkl")]
    """Integrated intensities, polarization down, Q parallel to the field."""
    p_1: Annotated[FloatArray, Axes("n_hkl")]
    """Terms of the polarized intensities (calc_iint_2d)."""
    p_2: Annotated[FloatArray, Axes("n_hkl")]
    """Terms of the polarized intensities."""
    p_3: Annotated[FloatArray, Axes("n_hkl")]
    """Terms of the polarized intensities."""
    p_4: Annotated[FloatArray, Axes("n_hkl")]
    """Terms of the polarized intensities."""
    p_5: Annotated[FloatArray, Axes("n_hkl")]
    """Terms of the polarized intensities."""
    profile_pv: Annotated[FloatArray, Axes("n_gamma", "n_nu", "n_hkl")]
    """Normalized pseudo-Voigt profiles of the reflections on the grid."""
    preferred_orientation: Annotated[FloatArray, Axes("n_gamma", "n_nu", "n_hkl")]
    """Preferred orientation of the reflections on the grid."""


class DictInOutPhaseTof(DictInOutPhase, total=False):
    """Cache of a phase of a time-of-flight experiment."""

    d_hkl: Annotated[FloatArray, Axes("n_hkl"), Unit("Å")]
    """Interplanar distances of the reflections."""
    time_hkl: Annotated[FloatArray, Axes("n_hkl"), Unit("μs")]
    """Times of flight of the reflections."""
    profile_tof: Annotated[FloatArray, Axes("n_point", "n_hkl")]
    """Normalized profiles of the reflections at the points."""
    iint_plus_with_factors: Annotated[FloatArray, Axes("n_hkl")]
    """Integrated intensities up with the factors."""
    iint_minus_with_factors: Annotated[FloatArray, Axes("n_hkl")]
    """Integrated intensities down with the factors."""


class DictInOutPhaseDiffrn(DictInOutPhase, total=False):
    """Cache of a phase (crystal) of a single crystal experiment."""

    index_hkl: Annotated[FloatArray, Axes(3, "n_hkl")]  # type: ignore[misc]
    """Miller indices of the reflections (fractional for satellites)."""
    f_nucl_2hkl: Annotated[ComplexArray, Axes("n_hkl"), Unit("10⁻¹² cm")]
    """Nuclear structure factors of 2h, 2k, 2l (lambda/2)."""
    sft_ccs_2hkl: Annotated[ComplexArray, Axes(9, "n_hkl"), Unit("10⁻¹² cm/T")]
    """Structure factor tensors of 2h, 2k, 2l."""
    f_m_perp_2hkl: Annotated[ComplexArray, Axes(3, "n_hkl"), Unit("μB")]
    """Perpendicular magnetic structure factors of 2h, 2k, 2l."""
    f_m_perp_o_ccs_2hkl: Annotated[ComplexArray, Axes(3, "n_hkl"), Unit("μB")]
    """Perpendicular magnetic structure factors of the moments of 2h, 2k, 2l."""
    flag_f_m_perp_o: bool
    """The phase has ordered moments."""
    flag_ordered: bool
    """The phase has ordered moments."""
    flag_para: bool
    """The phase has paramagnetic atoms."""
    flag_tensor_sigma: bool
    """The structure factor tensors are calculated."""
    tensor_sigma: Any
    """Structure factor tensors in the frame of the field."""


# what the calculation keeps (dict_in_out) for an experiment

class DictInOutExperiment(TypedDict, total=False):
    """What the calculation keeps for every experiment."""

    chi_sq: float
    """chi_sq of the experiment at the last calculation (its weighting: sum, difference, up, down)."""
    n_point: int
    """Number of the points (or reflections) in chi_sq."""
    residual: Annotated[FloatArray, Axes("n_residual")]
    """Residuals (exp - model)/sigma of chi_sq, its sum of squares: the
    vector of the least squares (form_residual_vector)."""


class DictInOutPd(DictInOutExperiment, total=False):
    """Cache of a 1D powder experiment."""

    ttheta: Annotated[FloatArray, Axes("n_point"), Unit("radians")]
    """2theta of the points."""
    ttheta_corrected: Annotated[FloatArray, Axes("n_point"), Unit("radians")]
    """2theta corrected by the zero shift, sycos and sysin."""
    lorentz_factor: Annotated[FloatArray, Axes("n_point")]
    """Lorentz factor at the points."""
    excluded_points: Annotated[BoolArray, Axes("n_point")]
    """Points left out of chi_sq."""
    signal_exp: Annotated[FloatArray, Axes(2, "n_point"), Unit("counts")]
    """Measured intensity and sigma."""
    signal_exp_plus: Annotated[FloatArray, Axes(2, "n_point"), Unit("counts")]
    """Measured intensity and sigma, up."""
    signal_exp_minus: Annotated[FloatArray, Axes(2, "n_point"), Unit("counts")]
    """Measured intensity and sigma, down."""
    signal_plus: Annotated[FloatArray, Axes("n_point"), Unit("counts")]
    """Calculated signal of the phases, up."""
    signal_minus: Annotated[FloatArray, Axes("n_point"), Unit("counts")]
    """Calculated signal of the phases, down."""
    signal_background: Annotated[FloatArray, Axes("n_point"), Unit("counts")]
    """Calculated background."""
    phases: dict[str, DictInOutPhasePd]
    """Caches of the phases by their lower-case labels."""


class DictInOutPd2d(DictInOutExperiment, total=False):
    """Cache of a 2D powder experiment."""

    gamma: Annotated[FloatArray, Axes("n_gamma"), Unit("radians")]
    """Gamma corrected by the zero shift."""
    nu: Annotated[FloatArray, Axes("n_nu"), Unit("radians")]
    """Nu corrected by the zero shift."""
    alpha_detector: Annotated[FloatArray, Axes("n_gamma", "n_nu")]
    """Angle of the detector at the points of the grid."""
    lorentz_factor: Annotated[FloatArray, Axes("n_gamma", "n_nu")]
    """Lorentz factor on the grid."""
    excluded_points: Annotated[BoolArray, Axes("n_gamma", "n_nu")]
    """Points left out of chi_sq."""
    signal_exp: Annotated[FloatArray, Axes(2, "n_gamma", "n_nu"), Unit("counts")]
    """Measured intensity and sigma."""
    signal_exp_plus: Annotated[FloatArray, Axes(2, "n_gamma", "n_nu"), Unit("counts")]
    """Measured intensity and sigma, up."""
    signal_exp_minus: Annotated[FloatArray, Axes(2, "n_gamma", "n_nu"), Unit("counts")]
    """Measured intensity and sigma, down."""
    signal_plus: Annotated[FloatArray, Axes("n_gamma", "n_nu"), Unit("counts")]
    """Calculated signal of the phases, up."""
    signal_minus: Annotated[FloatArray, Axes("n_gamma", "n_nu"), Unit("counts")]
    """Calculated signal of the phases, down."""
    signal_background: Annotated[FloatArray, Axes("n_gamma", "n_nu"), Unit("counts")]
    """Calculated background."""
    phases: dict[str, DictInOutPhasePd2d]
    """Caches of the phases by their lower-case labels."""


class DictInOutTof(DictInOutExperiment, total=False):
    """Cache of a time-of-flight experiment."""

    time: Annotated[FloatArray, Axes("n_point"), Unit("μs")]
    """Times of flight of the points."""
    d: Annotated[FloatArray, Axes("n_point"), Unit("Å")]
    """Interplanar distances of the points."""
    excluded_points: Annotated[BoolArray, Axes("n_point")]
    """Points left out of chi_sq."""
    spectrum_incident: Annotated[FloatArray, Axes("n_point")]
    """Incident spectrum at the points."""
    signal_exp: Annotated[FloatArray, Axes(2, "n_point"), Unit("counts")]
    """Measured intensity and sigma."""
    signal_exp_plus: Annotated[FloatArray, Axes(2, "n_point"), Unit("counts")]
    """Measured intensity and sigma, up."""
    signal_exp_minus: Annotated[FloatArray, Axes(2, "n_point"), Unit("counts")]
    """Measured intensity and sigma, down."""
    signal_plus: Annotated[FloatArray, Axes("n_point"), Unit("counts")]
    """Calculated signal of the phases, up."""
    signal_minus: Annotated[FloatArray, Axes("n_point"), Unit("counts")]
    """Calculated signal of the phases, down."""
    signal_background: Annotated[FloatArray, Axes("n_point"), Unit("counts")]
    """Calculated background."""
    phases: dict[str, DictInOutPhaseTof]
    """Caches of the phases by their lower-case labels."""


class DictInOutDiffrn(DictInOutExperiment, total=False):
    """Cache of a single crystal experiment.

    With twins or magnetic domains the structure factors are calculated
    for the reflections of every domain, ``n_hkl_domain = n_domain n_hkl``
    (the domains one after another); the intensities are summed over the
    domains for the ``n_hkl`` measured reflections.
    """

    index_hkl: Annotated[FloatArray, Axes(3, "n_hkl_domain")]
    """Miller indices of the reflections of all domains."""
    n_hkl: int
    """Number of the measured reflections."""
    sthovl: Annotated[FloatArray, Axes("n_hkl_domain"), Unit("Å⁻¹")]
    """sin(theta)/lambda of the reflections."""
    cos_2theta: Annotated[FloatArray, Axes("n_hkl_domain")]
    """cos(2 theta) of the reflections."""
    eq_ccs: Annotated[FloatArray, Axes(3, "n_hkl_domain")]
    """Unit scattering vectors in the Cartesian system."""
    f_m_perp: Annotated[ComplexArray, Axes(3, "n_hkl_domain"), Unit("μB")]
    """Magnetic structure factors perpendicular to the scattering vector."""
    f_m_perp_2hkl: Annotated[ComplexArray, Axes(3, "n_hkl_domain"), Unit("μB")]
    """The same of 2h, 2k, 2l (lambda/2)."""
    f_m_o: Annotated[ComplexArray, Axes(3, "n_hkl_domain"), Unit("μB")]
    """Magnetic structure factors of the ordered moments."""
    f_m_perp_o: Annotated[ComplexArray, Axes(3, "n_hkl_domain"), Unit("μB")]
    """Their components perpendicular to the scattering vector."""
    f_nucl_2hkl: Annotated[ComplexArray, Axes("n_hkl_domain"), Unit("10⁻¹² cm")]
    """Nuclear structure factors of 2h, 2k, 2l."""
    sft_ccs_2hkl: Annotated[ComplexArray, Axes(9, "n_hkl_domain"), Unit("10⁻¹² cm/T")]
    """Structure factor tensors of 2h, 2k, 2l."""
    f_m_perp_o_ccs_2hkl: Annotated[ComplexArray, Axes(3, "n_hkl_domain"), Unit("μB")]
    """Perpendicular magnetic structure factors of the moments of 2h, 2k, 2l."""
    f_m_perp_xy_sq: Annotated[FloatArray, Axes("n_hkl_domain"), Unit("μB²")]
    """|F_M,perp|² in the plane perpendicular to the field."""
    f_plus_sq: Annotated[FloatArray, Axes("n_hkl_domain")]
    """|F+|²."""
    f_minus_sq: Annotated[FloatArray, Axes("n_hkl_domain")]
    """|F-|²."""
    chiral_term: Annotated[FloatArray, Axes("n_hkl_domain")]
    """Chiral term of the polarized intensities."""
    y_plus: Annotated[FloatArray, Axes("n_hkl_domain")]
    """Extinction of the intensity up."""
    y_minus: Annotated[FloatArray, Axes("n_hkl_domain")]
    """Extinction of the intensity down."""
    y_m_perp_xy: Annotated[FloatArray, Axes("n_hkl_domain")]
    """Extinction of the magnetic intensity in the plane."""
    iint_plus: Annotated[FloatArray, Axes("n_hkl")]
    """Integrated intensities up."""
    iint_minus: Annotated[FloatArray, Axes("n_hkl")]
    """Integrated intensities down."""
    intensity_calc: Annotated[FloatArray, Axes("n_hkl")]
    """Calculated intensities (unpolarized)."""
    transmission: Annotated[FloatArray, Axes("n_hkl")]
    """Transmission of the sample (absorption)."""
    transmission_half: Annotated[FloatArray, Axes("n_hkl")]
    """Transmission at lambda/2."""
    chi_sq: float
    """chi_sq of the experiment."""
    flag_only_orbital: bool
    """Magnetic atoms with an orbital moment only."""
    atom_ordered_debye_waller_factor: Annotated[FloatArray, Axes("n_hkl_domain", "n_symm_sf", "n_atom_ordered")]
    """Debye-Waller factors of the atoms with a moment."""
    atom_ordered_form_factor: Annotated[FloatArray, Axes("n_hkl_domain", "n_atom_ordered")]
    """Magnetic form factors of the atoms with a moment."""
    atom_ordered_multiplicity: Annotated[IntArray, Axes("n_atom_ordered")]
    """Multiplicities of the atoms with a moment."""
    pr_1_atom_ordered: Annotated[ComplexArray, Axes("n_hkl_domain", "n_symm_sf", "n_atom_ordered")]
    """Phase factors of the atoms with a moment."""
    pr_2: Annotated[ComplexArray, Axes("n_hkl_domain", "n_symm_sf")]
    """Phase factors of the symmetry elements."""
    phases: dict[str, DictInOutPhaseDiffrn]
    """Caches of the crystals by their names."""
    phases_2hkl: dict[str, DictInOutPhaseDiffrn]
    """Caches of the crystals for 2h, 2k, 2l (lambda/2) by their names."""


DECLARATIONS = (
    ("crystal_", DictCrystal),
    ("mag_crystal_", DictCrystal),
    ("diffrn_", DictDiffrn),
    ("pd2d_", DictPd2d),
    ("pd_", DictPd),
    ("tof_", DictTof),
    ("mem_", DictMem),
)
"""Declaration of the dictionary of a data block by the prefix of its type_name."""

DECLARATIONS_IN_OUT = (
    ("diffrn_", DictInOutDiffrn),
    ("pd2d_", DictInOutPd2d),
    ("pd_", DictInOutPd),
    ("tof_", DictInOutTof),
)
"""Declaration of the cache of an experiment by the prefix of its type_name."""


def take_declaration(type_name: str, in_out: bool = False):
    """Declaration of the dictionary of a data block.

    Parameters
    ----------
    type_name : str
        Name of the block with the prefix of its class (``pd_powder1``).
    in_out : bool
        True for the cache (dict_in_out) of an experiment.

    Returns
    -------
    type or None
        The TypedDict of the dictionary, None for a block not declared.
    """
    for prefix, declaration in (DECLARATIONS_IN_OUT if in_out else DECLARATIONS):
        if type_name.startswith(prefix):
            return declaration
    return None


ARRAY_KINDS = ((FloatArray, "f"), (IntArray, "i"), (BoolArray, "b"), (ComplexArray, "c"), (StrArray, "U"))
"""Kind of the dtype of every declared array type."""

# kinds of the dtypes that a declared array accepts: a complex quantity
# may come out real (no absorption, centrosymmetric phase)
D_ACCEPTED_KINDS = {"f": "f", "i": "iu", "b": "b", "c": "cfi", "U": "U"}


def check_array(value, hint, where: str, sizes: dict) -> list:
    """Problems of an array: its type, dtype and axes.

    Parameters
    ----------
    value : object
        The value of the key.
    hint : object
        The declared type (``Annotated[FloatArray, Axes(...), Unit(...)]``).
    where : str
        Name of the key for the messages.
    sizes : dict
        Lengths of the named axes found so far in the dictionary; the
        axes of this array are added.

    Returns
    -------
    list
        Messages of the problems (empty when the array agrees).
    """
    base, *metadata = typing.get_args(hint)
    if not isinstance(value, numpy.ndarray):
        return [f"{where}: {type(value).__name__} instead of an array"]
    dtype_kind = next(kind for array, kind in ARRAY_KINDS if array == base)
    problems = []
    if value.dtype.kind not in D_ACCEPTED_KINDS[dtype_kind]:
        problems.append(f"{where}: dtype {value.dtype} instead of kind '{dtype_kind}'")
    axes = next((item for item in metadata if isinstance(item, Axes)), None)
    if axes is None:
        return problems
    if value.ndim != len(axes.names):
        return problems + [f"{where}: shape {value.shape} instead of {axes.names}"]
    for name, length in zip(axes.names, value.shape):
        if isinstance(name, int):
            if length != name:
                problems.append(f"{where}: shape {value.shape} instead of {axes.names}")
        elif sizes.setdefault(name, length) != length:
            problems.append(f"{where}: {name} = {length}, but {sizes[name]} in another key")
    return problems


def check_value(value, hint, where: str, sizes: dict) -> list:
    """Problems of the value of a key against its declared type.

    Parameters
    ----------
    value : object
        The value of the key.
    hint : object
        The declared type.
    where : str
        Name of the key for the messages.
    sizes : dict
        Lengths of the named axes of the dictionary.

    Returns
    -------
    list
        Messages of the problems.
    """
    origin = typing.get_origin(hint)
    if hint is Any:
        return []
    if typing.is_typeddict(hint):
        if not isinstance(value, dict):
            return [f"{where}: {type(value).__name__} instead of a dictionary"]
        return check_dictionary(value, hint, f"{where}.")
    if origin is Annotated:
        return check_array(value, hint, where, sizes)
    if origin is dict:
        if not isinstance(value, dict):
            return [f"{where}: {type(value).__name__} instead of a dictionary"]
        item_hint = typing.get_args(hint)[1] if typing.get_args(hint) else Any
        if not typing.is_typeddict(item_hint):
            return []
        return [problem for name, item in value.items()
                for problem in check_dictionary(item, item_hint, f"{where}[{name}].")]
    if origin is not None and type(None) in typing.get_args(hint):
        if value is None:
            return []
        hint = next(arg for arg in typing.get_args(hint) if arg is not type(None))
    l_type = {bool: (bool, numpy.bool_), float: (float, int, numpy.floating, numpy.integer),
              int: (int, numpy.integer)}.get(hint, (hint,))
    if not isinstance(value, l_type) or (hint is not bool and isinstance(value, bool)):
        return [f"{where}: {type(value).__name__} instead of {getattr(hint, '__name__', hint)}"]
    return []


def check_dictionary(ddict: dict, declaration, where: str = "") -> list:
    """Problems of a dictionary against its declaration.

    Every key must be declared, with the declared type, dtype and axes; an
    axis named in several keys has one length; ``flags_x`` has the shape of
    ``x``.

    Parameters
    ----------
    ddict : dict
        Dictionary of a data block or a cache.
    declaration : type
        Its TypedDict (``DictPd``, ``DictInOutPd``, ...).
    where : str
        Prefix of the names of the keys in the messages.

    Returns
    -------
    list
        Messages of the problems (empty when the dictionary agrees).
    """
    hints = typing.get_type_hints(declaration, include_extras=True)
    problems = [f"{where}{key}: missing" for key in sorted(declaration.__required_keys__ - ddict.keys())]
    sizes: dict = {}
    for key, value in ddict.items():
        if key not in hints:
            problems.append(f"{where}{key}: not declared in {declaration.__name__}")
            continue
        problems.extend(check_value(value, hints[key], f"{where}{key}", sizes))
        if key.startswith("flags_") and key[len("flags_"):] in ddict:
            shape_value = numpy.shape(ddict[key[len("flags_"):]])
            if numpy.shape(value) != shape_value:
                problems.append(f"{where}{key}: shape {numpy.shape(value)} instead of {shape_value}")
    return problems
