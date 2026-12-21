"""Conversion between projects of Mag2Pol and rcif on invented projects:
the conventions of the magnetic structure and of the domains, checked by
reflections where the magnetic intensity vanishes; the susceptibility of
a paramagnet; anisotropic ADPs; round trips through save_mag2pol_files.

The conventions were found with the tutorials of Mag2Pol (not in the
repository): CrysPy gives their R factors without a refinement."""
import warnings

import numpy
import pytest

import cryspy
from cryspy.io.mag2pol import Mag2PolFormatError, load_mag2pol, read_mag2pol_xml, save_mag2pol_files

TEMPLATE = """<?xml version="1.0" encoding="UTF-8"?>
<mag2polSampleFile>
    <general source="neutron"/>
    <sample>
        <symmetry spaceGroup="{space_group}">
            <magneticSymmetry numberOfIrreps="1" numberOfOperators="1" useBasisVectors="false"
                              useIrrepsBasisVectors="false">
                <propagationVector inBrillouinZone="false" qx="{k[0]}" qy="{k[1]}" qz="{k[2]}"/>
                <operators>
                    <operator irrep="1" symmX="x" symmY="y" symmZ="z" symmU="u" symmV="v" symmW="w" phase="0"/>
                </operators>
            </magneticSymmetry>
        </symmetry>
        <cellParameters a="{cell[0]}" b="{cell[1]}" c="{cell[2]}" alpha="{cell[3]}" beta="{cell[4]}"
                        gamma="{cell[5]}"/>
        <atoms sites="{n_atom}">
{atoms}
        </atoms>
        <scaleAndExtinction scale="{scale}" x11="0.4" x22="0.4" x33="0.06" x12="0" x23="0" x13="0"/>
        <twins number="1" tolerance="0.01">
            <twin R11="1" R12="0" R13="0" R21="0" R22="1" R23="0" R31="0" R32="0" R33="1" population="1"/>
        </twins>
        <magneticDomains number="{n_domain}">
{domains}
        </magneticDomains>
    </sample>
    <instrument name="test" wavelength="{wavelength}" polarization="{polarization}" cellEfficiency="1">
        <orientationMatrix {ub}/>
    </instrument>
    <fitParameters refineNuclear="true" purelyMagnetic="false" refineFlippingRatios="false">
        <dataSets>
            <fliFile path="{fli}"/>
            <intFile path="{int}"/>
        </dataSets>
    </fitParameters>
</mag2polSampleFile>
"""

ATOM = """            <atom label="{label}" userDefined="false">
                <position x="{xyz[0]}" y="{xyz[1]}" z="{xyz[2]}"/>
                <occupation occ="1"/>
                <DW aniso="{aniso}" B="0.4" B11="{beta[0]}" B22="{beta[1]}" B33="{beta[2]}" B12="0" B13="0" B23="0"/>
                <magneticMoment Rx="{m[0]}" Ry="{m[1]}" Rz="{m[2]}" Ix="0" Iy="0" Iz="0" phase="0"/>
            </atom>"""

DOMAIN = ('            <magneticDomain symmX="{op[0]}" symmY="{op[1]}" symmZ="{op[2]}" timeInversion="false" '
          'chiral="false" kDomain="1" population="{population}"/>')

# satellites hkl + k of k = (1/2, 1/2, 0): H = (1/2, -1/2, 0), (-1/2, -1/2, 0), (1/2, -1/2, 1), (-1/2, -1/2, 1)
INT_SATELLITES = """TITLE invented satellites
(3i4,i5,2F14.4,i5,4f8.2)
  0.83000   0   0
     1  ! Number of Propagation vectors (star_k)
   1    0.5000    0.5000    0.0000
   0  -1   0    1       10.0000        0.5000    1    0.00    0.00    0.00    0.00
  -1  -1   0    1       10.0000        0.5000    1    0.00    0.00    0.00    0.00
   0  -1   1    1        5.0000        0.3000    1    0.00    0.00    0.00    0.00
  -1  -1   1    1        5.0000        0.3000    1    0.00    0.00    0.00    0.00
   1   0   2    1        4.0000        0.3000    1    0.00    0.00    0.00    0.00
"""

UB_ZERO = " ".join(f'UB{i}{j}="0"' for i in (1, 2, 3) for j in (1, 2, 3))


def write_project(tmp_path, name: str, atoms: list, domains: list, data: dict, space_group: str = "P1",
                  cell=(4.0, 4.0, 12.0, 90, 90, 90), k=(0.5, 0.5, 0.), ub: str = UB_ZERO,
                  polarization: float = 1.) -> str:
    """atoms: [(label, xyz, moment, beta or None)]; domains: [(operation, population)];
    data: {"int": text} or {"fli": text}."""
    paths = {}
    for kind, text in data.items():
        path = tmp_path / f"{name}.{kind}"
        path.write_text(text)
        paths[kind] = str(path)
    text_atoms = "\n".join(ATOM.format(label=label, xyz=xyz, m=moment, aniso="false" if beta is None else "true",
                                       beta=(0., 0., 0.) if beta is None else beta)
                           for label, xyz, moment, beta in atoms)
    text_domains = "\n".join(DOMAIN.format(op=operation.split(","), population=population)
                             for operation, population in domains)
    file_xml = tmp_path / f"{name}.xml"
    file_xml.write_text(TEMPLATE.format(
        space_group=space_group, k=k, cell=cell, n_atom=len(atoms), atoms=text_atoms, scale=6.,
        n_domain=len(domains), domains=text_domains, wavelength=0.83, polarization=polarization, ub=ub,
        fli=paths.get("fli", ""), int=paths.get("int", "")))
    return str(file_xml)


def take_diffrn(rcif_object):
    return [item for item in rcif_object.items if isinstance(item, cryspy.Diffrn)][0]


def calc_intensities(rcif_object) -> numpy.ndarray:
    cryspy.rhochi_no_refinement(rcif_object)
    return numpy.array(take_diffrn(rcif_object).diffrn_refln.intensity_calc, dtype=float)


def load_antiferromagnet(tmp_path, name: str, l_domain: list):
    """Two Fe3+ at (0, 0, 0) and (1/2, 1/2, 1/2) with the same Fourier
    component (2, 2, 0) μB, k = (1/2, 1/2, 0)."""
    atoms = [("MFE3", (0., 0., 0.), (2., 2., 0.), None), ("MFE3", (0.5, 0.5, 0.5), (2., 2., 0.), None)]
    file_xml = write_project(tmp_path, name, atoms, l_domain, {"int": INT_SATELLITES})
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return load_mag2pol(file_xml)


def test_magnetic_structure_and_domains(tmp_path):
    """Mag2Pol: F(H) = sum_j S_j exp(2 pi i H.r_j) with H = G + k, a domain is
    the structure turned by its operation. With the moments along [110]
    the first domain gives nothing at H || [110], (-1/2, -1/2, 0), and the two
    atoms cancel at H.r_2 = 1/2, (1/2, -1/2, 1); the domain -y, x, z turns
    them to (1/2, -1/2, 0) and (-1/2, -1/2, 1)."""
    obj_1 = load_antiferromagnet(tmp_path, "domain_1", [("x,y,z", 1.)])
    crystal = obj_1.items[0]
    assert numpy.allclose([crystal.cell_wave_vector.items[0].x, crystal.cell_wave_vector.items[0].y], 0.5)
    d_cos = {(item.atom_site_label, item.axis): item.cos for item in crystal.atom_site_moment_fourier.items}
    # Mcos - i Msin = S exp(-2 pi i k.r): the atom at (1/2, 1/2, 1/2) gets -S
    assert d_cos[("Fe1_1", "x")] == pytest.approx(2.)
    assert d_cos[("Fe2_1", "x")] == pytest.approx(-2.)
    intensity_1 = calc_intensities(obj_1)
    obj_2 = load_antiferromagnet(tmp_path, "domain_2", [("x,y,z", 0.), ("-y,x,z", 1.)])
    intensity_2 = calc_intensities(obj_2)
    top = intensity_1.max()
    assert intensity_1[0] > 0.1 * top and intensity_1[3] > 0.1 * top
    assert intensity_1[1] < 1e-6 * top and intensity_1[2] < 1e-6 * top
    assert intensity_2[0] < 1e-6 * top and intensity_2[3] < 1e-6 * top
    assert intensity_2[1] == pytest.approx(intensity_1[0], rel=1e-6)
    obj_mix = load_antiferromagnet(tmp_path, "domains_mix", [("x,y,z", 0.3), ("-y,x,z", 0.7)])
    diffrn = take_diffrn(obj_mix)
    assert diffrn.magnetic_domain.items[0].fraction == pytest.approx(0.7)
    assert diffrn.phase.scale == pytest.approx(3.)  # half the scale of Mag2Pol
    assert diffrn.extinction.q_hh == pytest.approx(0.2) and diffrn.extinction.q_ll == pytest.approx(0.03)
    # extinction makes the mixture not exactly linear: compare without it
    for obj in (obj_1, obj_2, obj_mix):
        take_diffrn(obj).extinction.q_hh, take_diffrn(obj).extinction.q_kk = 0., 0.
        take_diffrn(obj).extinction.q_ll = 0.
    intensity_1, intensity_2 = calc_intensities(obj_1), calc_intensities(obj_2)
    assert numpy.allclose(calc_intensities(obj_mix), 0.3 * intensity_1 + 0.7 * intensity_2, rtol=1e-6)


def test_magnetic_round_trip(tmp_path):
    obj = load_antiferromagnet(tmp_path, "afm", [("x,y,z", 0.4), ("-y,x,z", 0.6)])
    intensity = calc_intensities(obj)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        l_file = save_mag2pol_files(obj, str(tmp_path / "afm_copy.xml"))
        obj_copy = load_mag2pol(l_file[0])
    assert l_file[0].endswith("afm_copy.xml") and l_file[1].endswith(".int")
    assert numpy.allclose(calc_intensities(obj_copy), intensity, rtol=1e-4)


def test_moments_of_an_incommensurate_complex_component(tmp_path, monkeypatch):
    """Mag2Pol: mu(R) = 1/2 sum (S exp(2 pi i k.R) + c.c.) with S = (R + i I)
    exp(2 pi i phase). With k = (0.3, 0, 0), a complex S and a phase the
    moments of the converted crystal at r_0 + L are Re(S exp(2 pi i k.L)):
    a wrong sign of the phase of Mcos - i Msin would give other moments
    (with k = (1/2, 1/2, 0) and a real S they are the same)."""
    int_k = INT_SATELLITES.replace("0.5000    0.5000    0.0000", "0.3000    0.0000    0.0000")
    monkeypatch.setitem(globals(), "ATOM", ATOM.replace('Ix="0" Iy="0"', 'Ix="0" Iy="1.5"').replace(
        'phase="0"', 'phase="0.1"'))
    atoms = [("MFE3", (0.2, 0.1, 0.3), (2., 0., 0.), None)]
    file_xml = write_project(tmp_path, "incommensurate", atoms, [("x,y,z", 1.)], {"int": int_k}, k=(0.3, 0., 0.))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        crystal = load_mag2pol(file_xml).items[0]
    s_complex = numpy.array([2., 1.5j, 0.]) * numpy.exp(2j * numpy.pi * 0.1)
    k_vector, fract_0 = numpy.array([0.3, 0., 0.]), numpy.array([0.2, 0.1, 0.3])
    l_translation = numpy.array([[0, 0, 0], [1, 0, 0], [2, 0, 0], [3, 0, 0], [0, 1, 0]], dtype=float)
    fract_xyz = fract_0[:, numpy.newaxis] + l_translation.transpose()
    moment = numpy.asarray(crystal.take_scene_moments_xyz(fract_xyz), dtype=float)
    phase_lattice = numpy.exp(2j * numpy.pi * k_vector @ l_translation.transpose())
    moment_mag2pol = (s_complex[:, numpy.newaxis] * phase_lattice).real
    assert moment.shape == (3, 5)
    assert numpy.allclose(moment, moment_mag2pol, atol=1e-6)  # the tetragonal axes are the Cartesian ones


def test_satellites_of_all_arms_are_exported(tmp_path):
    """k = (1/2, 0, 0) with the domain -y, x, z (arm (0, 1/2, 0)): the .int
    file written keeps the satellites of both arms with the numbers of the
    arms of the xml (kDomain); before, those of the second arm were lost."""
    int_arms = """TITLE two arms
(3i4,i5,2F14.4,i5,4f8.2)
  0.83000   0   0
     2  ! Number of Propagation vectors (star_k)
   1    0.5000    0.0000    0.0000
   2    0.0000    0.5000    0.0000
   0   0   1    1       10.0000        0.5000    1    0.00    0.00    0.00    0.00
   0   0   1    2       10.0000        0.5000    1    0.00    0.00    0.00    0.00
   1   0   1    2        5.0000        0.3000    1    0.00    0.00    0.00    0.00
"""
    atoms = [("MFE3", (0., 0., 0.), (0., 0., 2.), None)]
    file_xml = write_project(tmp_path, "arms", atoms, [("x,y,z", 0.5), ("-y,x,z", 0.5)], {"int": int_arms},
                             k=(0.5, 0., 0.))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        obj = load_mag2pol(file_xml)
        intensity = calc_intensities(obj)
        l_file = save_mag2pol_files(obj, str(tmp_path / "arms_copy.xml"))
        obj_copy = load_mag2pol(l_file[0])
    with open(l_file[1]) as fid:
        l_line = fid.read().splitlines()
    assert l_line[3].split()[0] == "2"
    assert [float(value) for value in l_line[5].split()[1:]] == pytest.approx([0., 0.5, 0.])
    assert len(take_diffrn(obj_copy).diffrn_refln.items) == 3
    assert numpy.allclose(calc_intensities(obj_copy), intensity, rtol=1e-4)


def calc_ub_rows_monoclinic(cell) -> str:
    """Orientation matrix of Mag2Pol (rows a*, b*, c*, z vertical) with b*
    vertical for a monoclinic cell (b unique)."""
    a, b, c, _, beta, _ = cell
    beta_rad = numpy.radians(beta)
    length_a, length_b, length_c = 1. / (a * numpy.sin(beta_rad)), 1. / b, 1. / (c * numpy.sin(beta_rad))
    beta_reciprocal = numpy.pi - beta_rad
    rows = numpy.array([[length_a, 0., 0.], [0., 0., length_b],
                        [length_c * numpy.cos(beta_reciprocal), -length_c * numpy.sin(beta_reciprocal), 0.]])
    return " ".join(f'UB{i + 1}{j + 1}="{rows[i, j]:.8f}"' for i in range(3) for j in range(3))


FLI = """   0   1   0   1   0   0    0     0.8000     0.0100   0   0   0   0   0   0   0
   0   1   1   0   0   0    0     1.2000     0.0100   0   0   0   0   0   0   0
   0   2   1  -1   0   0    0     1.1000     0.0100   0   0   0   0   0   0   0
   0   0   2   1   0   0    0     0.9000     0.0100   0   0   0   0   0   0   0
"""


def test_flipping_ratios_of_paramagnet(tmp_path):
    """A moment of 0.65 μB along b in the field along b (monoclinic cell):
    the susceptibility chi_22 = 0.65 μB/T (Cartesian y || b), whatever the
    length of b."""
    cell = (10.0, 9.0, 13.0, 90, 106.0, 90)
    atoms = [("MCU2", (0.65, 0.11, 0.16), (0., 0.65, 0.), None), ("O", (0.70, 0.20, 0.30), (0., 0., 0.), None)]
    file_xml = write_project(tmp_path, "cu", atoms, [("x,y,z", 1.)], {"fli": FLI}, space_group="P121/n1",
                             cell=cell, k=(0., 0., 0.), ub=calc_ub_rows_monoclinic(cell), polarization=-0.95)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        obj = load_mag2pol(file_xml)
    chi = obj.items[0].atom_site_susceptibility.items[0]
    assert chi.chi_22 == pytest.approx(0.65, abs=1e-5)
    assert numpy.allclose([chi.chi_11, chi.chi_33, chi.chi_12, chi.chi_13, chi.chi_23], 0., atol=1e-5)
    diffrn = take_diffrn(obj)
    assert diffrn.diffrn_radiation.polarization == pytest.approx(-0.95)
    cryspy.rhochi_no_refinement(obj)
    flip_ratio = numpy.array(diffrn.diffrn_refln.fr_calc, dtype=float)
    assert numpy.all(numpy.isfinite(flip_ratio)) and numpy.any(numpy.abs(flip_ratio - 1.) > 1e-3)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        obj_copy = load_mag2pol(save_mag2pol_files(obj, str(tmp_path / "cu_copy.xml"))[0])
    cryspy.rhochi_no_refinement(obj_copy)
    assert numpy.allclose(take_diffrn(obj_copy).diffrn_refln.fr_calc, flip_ratio, rtol=1e-5)
    # the flipper efficiency of CrysPy is not the cellEfficiency (3He filter) of Mag2Pol
    diffrn.diffrn_radiation.efficiency = 0.9
    with warnings.catch_warnings(record=True) as l_warning:
        warnings.simplefilter("always")
        save_mag2pol_files(obj, str(tmp_path / "cu_efficiency.xml"))
    assert any("flipper efficiency 0.9" in str(warning.message) for warning in l_warning)
    assert 'cellEfficiency="1"' in (tmp_path / "cu_efficiency.xml").read_text()


INT_NUCLEAR = """TITLE invented moduli of F
(3i4,2F14.4,i5)
  1.20000   1   0
   1   0   0        3.0000        0.1000    1
   1   1   0        2.0000        0.1000    1
   0   0   1        1.5000        0.1000    1
"""


def test_anisotropic_adp_with_constraints(tmp_path):
    """beta_ij become U_ij (the space group constrains them), |F| of an .int
    file with ityp 1 become F^2, the wavelength of the .int file is taken
    when the project names none for it."""
    beta = (0.004, 0.004, 0.001)
    atoms = [("FE", (0., 0., 0.), (0., 0., 0.), beta), ("O", (0.5, 0.5, 0.), (0., 0., 0.), None)]
    file_xml = write_project(tmp_path, "nuclear", atoms, [("x,y,z", 1.)], {"int": INT_NUCLEAR},
                             space_group="P4/mmm", k=(0., 0., 0.))
    obj = load_mag2pol(file_xml)
    aniso = obj.items[0].atom_site_aniso.items[0]
    assert aniso.u_11 == pytest.approx(0.004 * 16. / (2. * numpy.pi**2), rel=1e-5)
    assert aniso.u_22 == pytest.approx(aniso.u_11)
    diffrn = take_diffrn(obj)
    assert numpy.allclose(diffrn.diffrn_refln.intensity, [9., 4., 2.25])
    assert diffrn.setup.wavelength == pytest.approx(1.2)
    assert numpy.all(numpy.isfinite(calc_intensities(obj)))
    # ordered moments of k = 0 are not written, and it is said
    crystal = obj.items[0]
    crystal.add_items([cryspy.str_to_globaln("""global_
data_m
loop_
_atom_site_moment_label
_atom_site_moment_crystalaxis_x
_atom_site_moment_crystalaxis_y
_atom_site_moment_crystalaxis_z
Fe1 0.0 0.0 3.0
""").items[0].atom_site_moment])
    with warnings.catch_warnings(record=True) as l_warning:
        warnings.simplefilter("always")
        save_mag2pol_files(obj, str(tmp_path / "nuclear_copy.xml"))
    assert any("ordered moments (k = 0)" in str(warning.message) for warning in l_warning)


def test_results_with_a_text_and_one_extinction_of_intensities(tmp_path):
    """A text attribute of the results of the last fit is left out (it
    stopped the import); the export takes the scale and the extinction of
    the experiment with integrated intensities, not of the flipping ratios."""
    atoms = [("MFE3", (0., 0., 0.), (0., 0., 0.), None), ("O", (0.5, 0.5, 0.), (0., 0., 0.), None)]
    file_xml = write_project(tmp_path, "both", atoms, [("x,y,z", 1.)], {"int": INT_NUCLEAR, "fli": FLI},
                             space_group="P4/mmm", k=(0., 0., 0.), polarization=0.9)
    path_xml = tmp_path / "both.xml"
    path_xml.write_text(path_xml.read_text().replace(
        "</fitParameters>", '<results chiSquare="12.5" reducedChiSquare="1.25" date="Monday"/></fitParameters>'))
    assert read_mag2pol_xml(file_xml)["results"] == {"chiSquare": 12.5, "reducedChiSquare": 1.25}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        obj = load_mag2pol(file_xml)
    l_diffrn = [item for item in obj.items if isinstance(item, cryspy.Diffrn)]
    diffrn_int = next(diffrn for diffrn in l_diffrn if not diffrn.diffrn_refln.is_attribute("fr"))
    diffrn_fr = next(diffrn for diffrn in l_diffrn if diffrn.diffrn_refln.is_attribute("fr"))
    obj.items.remove(diffrn_int)
    obj.items.append(diffrn_int)  # the flipping ratios first
    diffrn_fr.extinction.q_hh = 0.
    with warnings.catch_warnings(record=True) as l_warning:
        warnings.simplefilter("always")
        save_mag2pol_files(obj, str(tmp_path / "both_copy.xml"))
    assert any("one extinction for all the data" in str(warning.message) for warning in l_warning)
    assert 'x11="0.4"' in (tmp_path / "both_copy.xml").read_text()


def test_user_defined_element_is_refused(tmp_path):
    atoms = [("MX1", (0., 0., 0.), (1., 0., 0.), None)]
    file_xml = write_project(tmp_path, "user", atoms, [("x,y,z", 1.)], {"int": INT_SATELLITES})
    with pytest.raises(Mag2PolFormatError, match="user-defined elements"):
        load_mag2pol(file_xml)
