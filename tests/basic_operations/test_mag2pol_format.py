"""Small parts of the Mag2Pol conversion: atom labels, ADPs, the
susceptibility of a moment, data files and propagation vectors of domains
(invented numbers)."""
import numpy
import pytest

from cryspy.io.mag2pol import (
    Mag2PolFormatError,
    calc_susceptibility_of_moment,
    calc_u_by_beta,
    form_mag2pol_label,
    is_k_domain_of_rotation,
    parse_atom_label,
    read_fli_file,
    read_int_file,
    read_mag2pol_xml,
)


@pytest.mark.parametrize("label, element, ion, form_factor", [
    ("MFE3", "Fe", "Fe3+", "M"), ("JHO3", "Ho", "Ho3+", "J"), ("MCu2", "Cu", "Cu2+", "M"),
    ("O", "O", "O", ""), ("CO2", "Co", "Co", ""), ("LI", "Li", "Li", "")])
def test_parse_atom_label(label, element, ion, form_factor):
    d_atom = parse_atom_label(label)
    assert (d_atom["element"], d_atom["ion"], d_atom["form_factor"]) == (element, ion, form_factor)


def test_parse_atom_label_refuses_other_text():
    with pytest.raises(Mag2PolFormatError):
        parse_atom_label("Fe-1a")


@pytest.mark.filterwarnings("ignore:Mag2Pol")
@pytest.mark.parametrize("type_symbol, lande, label", [
    ("Fe3+", 2., "MFE3"), ("Ho3+", 1.25, "JHO3"), ("O2-", None, "O"), ("Co", None, "CO"),
    ("Fe", 2., "FE")])
def test_form_mag2pol_label(type_symbol, lande, label):
    assert form_mag2pol_label(type_symbol, lande) == label
    if lande is not None and label[0] in "MJ":
        assert parse_atom_label(label)["ion"] == type_symbol


def test_calc_u_by_beta_cubic():
    # exp(-beta h^2) = exp(-2 pi^2 U h^2 a*^2): U = beta a^2 / (2 pi^2)
    u_ij = calc_u_by_beta([0.01, 0.02, 0.03, 0.001, 0., 0.], [4., 4., 4., 90., 90., 90.])
    assert numpy.allclose(u_ij, numpy.array([0.01, 0.02, 0.03, 0.001, 0., 0.]) * 16. / (2. * numpy.pi**2))


def test_calc_susceptibility_of_moment():
    moment = numpy.array([0.3, -0.5, 1.2])
    direction = numpy.array([1., 2., 2.])
    chi = calc_susceptibility_of_moment(moment, direction)
    assert numpy.allclose(chi, chi.transpose())
    assert numpy.allclose(chi @ (direction / 3.), moment)


def test_read_int_file_with_satellites_of_moduli(tmp_path):
    """ityp 1: the values are |F|; the reflections are hkl + k_n."""
    file_int = tmp_path / "mag.int"
    file_int.write_text("\n".join([
        "TITLE invented", "(3i4,i5,2F14.4,i5,4f8.2)", "  0.83000   1   0",
        "     2  ! Number of Propagation vectors (star_k)",
        "   1    0.5000    0.5000    0.0000", "   2   -0.5000   -0.5000    0.0000",
        "   0  -1   0    1        3.0000        0.1000    1    8.65    0.00    0.00    0.00",
        "   1   1   2    2        2.0000        0.0500    1    9.42    0.00    0.00    0.00"]) + "\n")
    table = read_int_file(str(file_int))
    assert numpy.allclose(table["index_hkl"], [[0.5, 0.5], [-0.5, 0.5], [0., 2.]])
    assert numpy.allclose(table["intensity"], [9., 4.])
    assert numpy.allclose(table["sigma"], [0.6, 0.2])
    assert table["wavelength"] == pytest.approx(0.83)


def test_short_int_file_is_refused(tmp_path):
    file_int = tmp_path / "short.int"
    file_int.write_text("TITLE cut\n(3i4,2F14.4,i5)\n")
    with pytest.raises(Mag2PolFormatError, match="not an .int file"):
        read_int_file(str(file_int))


def test_read_fli_file(tmp_path):
    file_fli = tmp_path / "fr.fli"
    file_fli.write_text("   0   0   0  -1   0   0    0     0.8863     0.0091   0   0   0\n"
                        "   0   1   2   0   0   0    0     1.2506     0.0068   0   0   0\n")
    table = read_fli_file(str(file_fli))
    assert numpy.allclose(table["index_hkl"], [[0., 1.], [0., 2.], [-1., 0.]])
    assert numpy.allclose(table["fr"], [0.8863, 1.2506])


def test_read_fli_file_refuses_polarimetry(tmp_path):
    file_fli = tmp_path / "snp.fli"
    file_fli.write_text("   0   1   0   0 +x +y   0.5   0.01\n")
    with pytest.raises(Mag2PolFormatError, match="polarimetry"):
        read_fli_file(str(file_fli))


def test_is_k_domain_of_rotation():
    rotation_4z = numpy.array([[0., -1., 0.], [1., 0., 0.], [0., 0., 1.]])  # -y, x, z
    # k_1 R^-1 = (-1/4, 1/4, 0) = k_2
    l_k = [[0.25, 0.25, 0.], [-0.25, 0.25, 0.]]
    assert is_k_domain_of_rotation(l_k, (rotation_4z, False, 0.5, False, 2))
    assert is_k_domain_of_rotation(l_k, (numpy.eye(3), False, 0.5, False, 1))
    assert not is_k_domain_of_rotation(l_k, (numpy.eye(3), False, 0.5, False, 2))
    # (1/2, 1/2, 0) and (1/2, -1/2, 0) differ by a reciprocal lattice vector
    assert is_k_domain_of_rotation([[0.5, 0.5, 0.], [0.5, -0.5, 0.]], (numpy.eye(3), False, 0.5, False, 2))


@pytest.mark.parametrize("text, message", [
    ('<!DOCTYPE x [<!ENTITY a "b">]><mag2polSampleFile/>', "DOCTYPE"),
    ("<other/>", "not a project"),
    ('<mag2polSampleFile><sample><symmetry spaceGroup="P2_1\'/c" parentSpaceGroup="Pnma"/></sample>'
     "</mag2polSampleFile>", "magnetic space group")])
def test_read_mag2pol_xml_refuses(tmp_path, text, message):
    file_xml = tmp_path / "project.xml"
    file_xml.write_text(text)
    with pytest.raises(Mag2PolFormatError, match=message):
        read_mag2pol_xml(str(file_xml))
