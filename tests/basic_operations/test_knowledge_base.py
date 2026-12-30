"""Knowledge base of CrysPy (cryspy/knowledge/*.md): the tables read by
CrysPy (magnetic ions, charges), the guess of the magnetic ion of a crystal
and the search of the knowledge base."""
import pytest

import cryspy
from cryspy.assistant.knowledge import split_knowledge_chunks
from cryspy.assistant.proposals import propose_magnetic_atoms
from cryspy.cif.functions.magnetic_ions import (
    calc_balance_valence,
    guess_magnetic_atoms,
    guess_magnetic_ion,
    has_form_factor,
    is_nonmagnetic_by_balance,
)
from cryspy.numerics.knowledge_tables import (
    take_ion_charges,
    take_lande_factor,
    take_magnetic_elements,
    take_magnetic_ions,
    take_usual_ion,
)

LANTHANIDES = ("Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb")


def calc_hund_4f(n_f: int):
    """(g_J, g_J·J) of the Hund's rules ground multiplet of n_f 4f
    electrons, (None, 0) for J = 0: an independent check of the table."""
    m_l = [3, 2, 1, 0, -1, -2, -3]
    n_up = min(n_f, 7)
    spin = 0.5 * (n_up - (n_f - n_up))
    orbital = abs(sum(m_l[:n_up]) + sum(m_l[:n_f - n_up]))
    total = abs(orbital - spin) if n_f < 7 else orbital + spin
    if total == 0.:
        return None, 0.
    j_sq = total * (total + 1.)
    lande = 1. + (j_sq + spin * (spin + 1.) - orbital * (orbital + 1.)) / (2. * j_sq)
    return lande, lande * total


def test_4f_table_follows_hunds_rules():
    for d_ion in take_magnetic_ions().values():
        if d_ion["element"] not in LANTHANIDES:
            continue
        n_f = LANTHANIDES.index(d_ion["element"]) + 4 - d_ion["charge"]
        assert d_ion["configuration"] == f"4f{n_f}", d_ion["ion"]
        lande, moment = calc_hund_4f(n_f)
        if lande is None:
            assert d_ion["lande"] is None and d_ion["moment"] == 0., d_ion["ion"]
            continue
        assert d_ion["lande"] == pytest.approx(lande, abs=1e-6), d_ion["ion"]
        assert d_ion["moment"] == pytest.approx(moment, abs=0.006), d_ion["ion"]


def test_3d_moments_are_spin_only():
    for d_ion in take_magnetic_ions().values():
        if d_ion["file"] != "magnetic_ions_3d.md" or d_ion["moment"] == 0.:
            continue
        assert d_ion["lande"] == 2., d_ion["ion"]


def test_every_element_has_one_usual_ion():
    for element in take_magnetic_elements():
        l_usual = [d_ion for d_ion in take_magnetic_ions().values()
                   if d_ion["element"] == element and d_ion["usual"]]
        assert len(l_usual) == 1, element


def test_missing_form_factors_are_noted():
    """An ion without a CrysPy form factor says so in its notes (the
    usual ions of the 4d, 5d metals and Ce3+), so the knowledge base does
    not promise what CrysPy cannot calculate."""
    for d_ion in take_magnetic_ions().values():
        if d_ion["usual"] and d_ion["moment"] > 0. and not has_form_factor(d_ion["ion"]):
            assert "No" in d_ion["notes"] and "form factor" in d_ion["notes"], d_ion["ion"]


def test_lande_factor_from_the_table():
    assert take_lande_factor("Tb3+") == pytest.approx(1.5)
    assert take_lande_factor("Ce3+") == pytest.approx(6. / 7.)
    assert take_lande_factor("Fe3+") == 2.
    assert take_lande_factor("Eu3+") == 2.  # J = 0: no g_J, spin only as before
    assert take_lande_factor("Xx5+") == 2.
    assert take_usual_ion("Tb")["ion"] == "Tb3+"
    assert take_ion_charges()["O"] == -2


def form_p1_crystal(atoms: str) -> object:
    return cryspy.str_to_globaln(f"""global_
data_test
_space_group_name_H-M_alt 'P 1'
_cell_length_a 5.0
_cell_length_b 5.0
_cell_length_c 5.0
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
{atoms}
""").crystal_test


@pytest.mark.parametrize("atoms, element, ion, word", [
    ("Fe1 Fe 0 0 0 1\nFe2 Fe 0.5 0 0 1\nO1 O 0 0.3 0 1\nO2 O 0 0.6 0 1\nO3 O 0 0 0.5 1",
     "Fe", "Fe3+", "charge balance"),
    ("Mn1 Mn 0 0 0 1\nO1 O 0.5 0.5 0.5 1", "Mn", "Mn2+", "charge balance"),
    ("La1 La 0 0 0 1\nMn1 Mn 0.5 0.5 0.5 1\nO1 O 0.5 0 0 1\nO2 O 0 0.5 0 1\nO3 O 0 0 0.5 1",
     "Mn", "Mn3+", "charge balance"),
    ("Tb1 Tb 0 0 0 1\nTe1 Te 0.5 0 0 1\nTe2 Te 0 0.5 0 1\nTe3 Te 0 0 0.5 1",
     "Tb", "Tb3+", "usual ion"),
    ("Fe1 Fe 0 0 0 1\nFe2 Fe 0.5 0 0 1\nFe3 Fe 0 0.5 0 1\nO1 O 0 0 0.5 1\nO2 O 0.5 0.5 0 1"
     "\nO3 O 0.5 0 0.5 1\nO4 O 0 0.5 0.5 1", "Fe", "Fe3+", "mixed valence"),
])
def test_guess_magnetic_ion(atoms, element, ion, word):
    crystal = form_p1_crystal(atoms)
    d_guess = guess_magnetic_ion(crystal, element)
    assert d_guess["ion"] == ion
    assert word in d_guess["reason"]
    assert d_guess["form_factor"]


def test_guess_magnetic_atoms():
    crystal = form_p1_crystal("Tb1 Tb 0 0 0 1\nTe1 Te 0.5 0 0 1\nO1 O 0 0.5 0 1")
    assert guess_magnetic_atoms(crystal) == ["Tb1"]


@pytest.mark.parametrize("atoms, l_label", [
    # Ti4+ (3d0) given in the file, as in the examples of Ho2Ti2O7: Ti was proposed as magnetic
    ("Ho1 Ho3+ 0 0 0 1\nTi1 Ti4+ 0.5 0 0 1\nO1 O2- 0 0.5 0 1", ["Ho1"]),
    ("Cu1 Cu1+ 0 0 0 1\nCr1 Cr3+ 0.5 0 0 1\nO1 O2- 0 0.5 0 1", ["Cr1"]),  # Cu1+: 3d10
    # Co3+ has no moment in the table (low spin), but a high spin in some compounds
    ("La1 La3+ 0 0 0 1\nCo1 Co3+ 0.5 0.5 0.5 1\nO1 O2- 0.5 0.5 0 1", ["Co1"]),
    ("Eu1 Eu3+ 0 0 0 1\nO1 O2- 0.5 0.5 0 1", ["Eu1"]),  # J = 0: a Van Vleck paramagnet
])
def test_atoms_of_closed_shell_ions_are_not_guessed_magnetic(atoms, l_label):
    assert guess_magnetic_atoms(form_p1_crystal(atoms)) == l_label


def test_atoms_without_moment_by_the_charge_balance_are_doubted():
    """Ti of Ho2Ti2O7 got a negative susceptibility in a run of R&R: with
    Ho3+ the charge balance gives Ti4+ (3d0). Ti is still proposed (the
    comparison of the models with and without it decides), with the doubt.
    Ti of Ti2O3 is not doubted (Ti3+)."""
    l_atom = ["Ho1 Ho 0 0 0 1", "Ho2 Ho 0.5 0 0 1", "Ti1 Ti 0 0.5 0 1", "Ti2 Ti 0 0 0.5 1"]
    l_atom += [f"O{i:} O 0.{i:} 0.{i:} 0.{i:} 1" for i in range(1, 8)]
    crystal = form_p1_crystal("\n".join(l_atom))
    assert calc_balance_valence(crystal, "Ti") == pytest.approx(4.)
    assert guess_magnetic_atoms(crystal) == ["Ho1", "Ho2", "Ti1", "Ti2"]
    assert is_nonmagnetic_by_balance(crystal, "Ti") and not is_nonmagnetic_by_balance(crystal, "Ho")
    d_proposal = propose_magnetic_atoms(crystal, {})
    assert "charge balance gives Ti an ion without a moment" in d_proposal["s_proposal"]
    crystal = form_p1_crystal("Ti1 Ti 0 0 0 1\nTi2 Ti 0.5 0 0 1\nO1 O 0 0.5 0 1\nO2 O 0 0 0.5 1\nO3 O 0.5 0.5 0 1")
    assert not is_nonmagnetic_by_balance(crystal, "Ti")
    assert "without a moment" not in propose_magnetic_atoms(crystal, {})["s_proposal"]


def test_table_rows_are_fragments():
    content = "---\ntitle: Ions\n---\nText before.\n\n| Ion | Usual |\n|---|---|\n| Tb3+ | yes |\n"
    l_chunk = split_knowledge_chunks(content)
    assert (8, "Ions: Ion Tb3+ (Tb); Usual yes") in l_chunk
    assert any("Text before." in text for _, text in l_chunk)


@pytest.mark.parametrize("query, text", [
    ("usual ion of Tb", "Ion Tb3+ (Tb); Usual yes"),
    ("Lande factor Ho3+", "Ion Ho3+ (Ho)"),
    ("moment of Co2+", "Ion Co2+ (Co)"),
])
def test_search_knowledge(query, text):
    l_found = cryspy.search_knowledge(query, n_results=2)
    assert text in l_found[0]["text"]
    result = cryspy.call_assistant_tool(None, "search_knowledge", {"query": query})
    assert text in result["text"] and "knowledge/" in result["text"]


def test_lande_written_with_its_source():
    """lande 0: the value of the knowledge base is written to atom_site_scat
    and the report says where it comes from."""
    from cryspy.cif.functions.magnetic_k import (
        add_magnetic_scattering,
    )
    crystal = form_p1_crystal("U1 U 0 0 0 1\nFe1 Fe 0.5 0.5 0.5 1")
    l_text = add_magnetic_scattering(crystal, ["U1"], "U4+", 0.)
    assert crystal.atom_site_scat["U1"].lande == pytest.approx(0.8)
    assert "Lande 0.8: g_J of Hund's rules for U4+" in l_text[0]
    l_text = add_magnetic_scattering(crystal, ["Fe1"], "Fe3+", 0.)
    assert "Lande 2: spin-only value of Fe3+" in l_text[0]
    crystal_given = form_p1_crystal("Fe1 Fe 0 0 0 1")
    assert "Lande 2.1: given" in add_magnetic_scattering(crystal_given, ["Fe1"], "Fe3+", 2.1)[0]


def test_absorbers_agree_with_the_database():
    """The cross sections of neutron_absorbers.md are those of the CrysPy
    database (one source of numbers for people and for the calculations)."""
    import os
    import re

    from cryspy.numerics.knowledge_tables import (
        DIR_KNOWLEDGE,
        read_markdown_tables,
    )
    from cryspy.numerics.scattering.database import DATABASE
    d_isotope = DATABASE["Isotopes"]
    key = "absorption cross section for 2200 m/s neutrons (barn)"

    def take_value(name):
        return float(re.match(r"[-+]?[0-9.]+", str(d_isotope[(key, name)])).group())
    l_row = read_markdown_tables(os.path.join(DIR_KNOWLEDGE, "neutron_absorbers.md"))[0]
    assert len(l_row) > 20
    for row in l_row:
        assert float(row["σ_abs natural (barn)"]) == pytest.approx(
            take_value(row["Element"]), rel=1e-3), row["Element"]
        if row["Isotope"]:
            assert float(row["σ_abs of the isotope (barn)"]) == pytest.approx(
                take_value(row["Isotope"]), rel=1e-3), row["Isotope"]


def form_cubic_crystal(name_hm: str, gamma: float = 90., c: float = 4.) -> object:
    return cryspy.str_to_globaln(f"""global_
data_x
_space_group_name_H-M_alt '{name_hm}'
_cell_length_a 4.0
_cell_length_b 4.0
_cell_length_c {c}
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma {gamma}
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
Fe Fe 0 0 0
""").crystal_x


@pytest.mark.parametrize("name_hm, gamma, c, k_vector, label", [
    ("F m -3 m", 90., 4., (0.5, -0.5, 0.5), "L"),  # another arm of the star
    ("F m -3 m", 90., 4., (1., 0., 0.), "X"),  # not Γ: (1, 0, 0) is no F reflection
    ("F m -3 m", 90., 4., (1., 1., 1.), ""),  # Γ: a reciprocal lattice vector
    ("I m -3 m", 90., 4., (1., 0., 0.), "H"),
    ("I m -3 m", 90., 4., (-0.5, 0.5, -0.5), "P"),
    ("I 4/m m m", 90., 6., (1., 0., 0.), "Z"),  # = (0, 0, 1) + (1, 0, -1)
    ("I 4/m m m", 90., 6., (0.5, 0., 0.5), "N"),
    ("P 6/m m m", 120., 6., (0., 0.5, 0.), "M"),
    ("P 6/m m m", 120., 6., (-1. / 3., 2. / 3., 0.), "K"),
    ("P m -3 m", 90., 4., (0.3, 0., 0.), ""),  # a line, not a point
])
def test_special_k_points(name_hm, gamma, c, k_vector, label):
    from cryspy.refinement.magnetic_irreps import name_special_k_point
    assert name_special_k_point(form_cubic_crystal(name_hm, gamma, c), k_vector) == label


def test_knowledge_keywords_english_only():
    """Keywords of the knowledge base are English only, as those of the
    help: requests in other languages are translated to English by the
    program before the search."""
    import glob
    import os

    from cryspy.numerics.knowledge_tables import DIR_KNOWLEDGE
    l_file = glob.glob(os.path.join(DIR_KNOWLEDGE, "*.md"))
    assert len(l_file) > 0
    for file_name in l_file:
        with open(file_name, encoding="utf-8") as fid:
            for line in fid.read().split("\n---", 1)[0].splitlines():
                if line.startswith("keywords:"):
                    assert line.isascii(), (os.path.basename(file_name), line)
