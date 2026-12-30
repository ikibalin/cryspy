"""Methods of the data blocks, loops and items for AI assistants: found in
the class definitions, described from docstrings and type hints."""
import os
import warnings

import pytest

import cryspy
from cryspy.assistant import recipes
from cryspy.assistant.methods import take_methods
from cryspy.assistant.procedures import parse_docstring
from cryspy.numerics.deprecation import deprecated

DIR_EXAMPLE = os.path.join(os.path.dirname(__file__), "..", "..", "examples",
                           "rhochi_polarized_powder_1d_Ho2Ti2O7_5K_1T")
FILE_RCIF = os.path.join(DIR_EXAMPLE, "rhochi_polarized_powder_1d_Ho2Ti2O7_5K_1T.rcif")


@pytest.fixture
def powder():
    return cryspy.load_file(FILE_RCIF)


def call(obj, name, arguments=None):
    return cryspy.call_assistant_tool(obj, name, arguments)


def test_methods_from_classes_without_internal_and_deprecated(monkeypatch):
    d_method = take_methods(cryspy.Pd)
    assert "define_background_points" in d_method and "estimate_background" in d_method
    assert not any(name.startswith(("plot", "get_", "_", "to_")) for name in d_method)
    assert "add_items" not in d_method  # a method of DataN
    def calc_twice(self, h: int = 1):
        """Deprecated method: not offered to assistants."""
        return 2 * h

    monkeypatch.setattr(cryspy.Cell, "calc_twice", deprecated(calc_twice), raising=False)
    assert "calc_twice" not in take_methods(cryspy.Cell)
    assert "calc_sthovl" in take_methods(cryspy.Cell)


def test_list_methods_short_and_with_pattern(powder):
    result = call(powder, "list_methods")
    assert not result["flag_error"]
    # all methods, one line each: the model chooses by their meaning
    assert ("path pd_powder1 (class Pd):\n  adapt_background_points: Place the background points between "
            "the peaks, at least the given distance apart, and fit their intensities.\n  define_background_points: "
            "Define the background points from the measured profile.") in result["text"]
    assert "path pd_powder1.pd_background (class PdBackgroundL):\n  define_points: " in result["text"]
    result = call(powder, "list_methods", {"pattern": "background"})
    assert ("define_background_points(step_ttheta: number=1.0): Define the background points "
            "from the measured profile.") in result["text"]
    assert "define_points(pd_meas: PdMeasL, step_ttheta: number=10.0)" in result["text"]
    assert call(powder, "list_methods", {"path": "nothing_like_this"})["flag_error"]


def assert_background_points_cover_the_pattern(experiment):
    """The method ran: a few background points (the fewest, not one per
    measured 2theta) from the first to the last measured point."""
    ttheta_meas = [float(value) for value in experiment.pd_meas.ttheta]
    ttheta_bkg = [float(value) for value in experiment.pd_background.ttheta]
    assert 2 <= len(ttheta_bkg) < len(ttheta_meas) / 5
    assert ttheta_bkg[0] == min(ttheta_meas) and ttheta_bkg[-1] == max(ttheta_meas)


def test_call_method_of_data_block_by_its_class(powder):
    with warnings.catch_warnings():
        warnings.simplefilter("error", DeprecationWarning)
        result = call(powder, "call_method", {"method": "define_background_points", "step_ttheta": 3})
    assert not result["flag_error"] and result["flag_object_changed"]
    assert result["text"] == "pd_powder1.define_background_points finished."
    assert_background_points_cover_the_pattern(powder.pd_powder1)


def test_call_method_finds_items_of_the_object(powder):
    # pd_meas of define_points is taken from the same data block
    result = call(powder, "call_method", {"path": "pd_powder1.pd_background", "method": "define_points",
                                          "arguments": {"step_ttheta": 5}})
    assert not result["flag_error"], result["text"]
    assert_background_points_cover_the_pattern(powder.pd_powder1)


def test_call_method_asks_values_without_default():
    cell = cryspy.Cell(length_a=2., length_b=2., length_c=2.,
                       angle_alpha=90., angle_beta=90., angle_gamma=90.)
    result = call(cell, "call_method", {"method": "calc_sthovl", "index_h": 1})
    assert [d_missing["name"] for d_missing in result["missing"]] == ["index_k", "index_l"]
    result = call(cell, "call_method", {"method": "calc_sthovl", "index_h": 1, "index_k": 0, "index_l": 0})
    assert not result["flag_error"] and "0.25" in result["text"]


def test_call_unknown_method_names_where_it_is(powder):
    result = call(powder, "call_method", {"path": "pd_powder1.pd_background",
                                          "method": "define_background_points"})
    assert result["flag_error"] and "it is a method of pd_powder1" in result["text"]


def test_docstring_with_several_parameters_in_one_line():
    d_doc = parse_docstring("""Save.

    Parameters
    ----------
    Na, Nb, Nc : int, optional
        Numbers of points along the axes a, b, c.
    """)
    assert d_doc["parameters"]["Nb"]["description"] == "Numbers of points along the axes a, b, c."


def test_recipe_step_name_in_several_words_and_method_as_action():
    text = """Recipe polarized_powder: Polarized powder 1d
Requests: refine polarized powder data
For: powder, polarized
1. Define background points: describe the background
   Actions: call_method {"method": "define_background_points", "step_ttheta": 2}
2. scale: Scale factor.
   Actions: refine_parameters {"pattern": "scale"}; refine
"""
    result = recipes.check_recipe_text(text)
    assert "is correct: 2 steps (define_background_points, scale)" in result
    result = recipes.check_recipe_text(text.replace(
        'call_method {"method": "define_background_points", "step_ttheta": 2}', "define_background_points"))
    # the method of every powder experiment (pd, pd2d, tof)
    assert "it is a method of Pd, Pd2d, TOF: write call_method" in result
    result = recipes.check_recipe_text(text.replace("define_background_points\", ", "no_such_method\", "))
    assert "no CrysPy class has the method 'no_such_method'" in result


def test_list_methods_never_empty_and_asks_when_unsure(powder):
    """Without a matching word all methods are still listed (the model
    chooses by their descriptions); equal candidates suggest ask_user."""
    text = call(powder, "list_methods", {"pattern": "zebra giraffe"})["text"]
    assert "No method has the words" in text and "ask_user" in text
    assert "define_background_points: Define the background points" in text
    text = call(powder, "list_methods", {"pattern": "ellipsoids of zebra"})["text"]
    assert text.startswith("Methods with only some words of the request")
    text = call(powder, "list_methods", {"pattern": "atoms ellipsoids"})["text"]
    assert text.startswith("Best matching methods:")
    assert "report_ellipsoids(" in text and "Other methods:" in text


def test_methods_matching_a_request_are_found(powder):
    """A small model answered "cannot convert to superspace" without
    looking at the methods; they are given with the request."""
    from cryspy.assistant.methods import form_matching_methods_text
    text = form_matching_methods_text(powder, "Define the background points")
    assert "define_background_points" in text
    assert "call_method" in text
    crystal = cryspy.str_to_globaln("""global_
data_mn
_space_group_name_H-M_alt 'P n m a'
_cell_length_a 5.5
_cell_length_b 7.6
_cell_length_c 5.4
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
Mn Mn 0 0 0.5
""")
    text = form_matching_methods_text(crystal, "Convert the structure to superspace")
    assert text.split("\n")[1].startswith("- convert_to_superspace of crystal_mn")
    assert form_matching_methods_text(crystal, "hello") == ""
    assert form_matching_methods_text(crystal, "what is the chi square") == ""


def test_procedures_matching_a_request_are_found(powder):
    """'Add spherical texture description into powder experiment' gave only
    add_propagation_vector (by 'add' and 'description'), and the model
    answered that texture cannot be added: the procedure must be given and
    a generic verb of a name must not select a method."""
    from cryspy.assistant.methods import form_matching_methods_text
    text = form_matching_methods_text(
        powder, "Add spherical texture description into powder experiment")
    assert text.startswith("Procedures that may do this (action run_procedure):")
    assert "- add_texture_spherical_harmonics:" in text
    assert '[run_procedure {"name": "add_texture_spherical_harmonics"' in text
    assert "add_propagation_vector" not in text
    # the method stays first when its name fits better
    text = form_matching_methods_text(powder, "Add the propagation vector")
    assert "- add_propagation_vector of " in text.split("\n")[1]


def test_defaults_of_a_method_are_given_with_it(powder):
    """Asked to define the background by adapt_background_points, a model
    asked the user for the least distance (it has a default, 5 degrees)
    and the user cancelled: the default is given with the method, and the
    model is told to ask only for values without a default."""
    from cryspy.assistant.methods import form_matching_methods_text
    text = form_matching_methods_text(powder, "Define the background using adapt_background_points.")
    line = next(line for line in text.split("\n") if line.startswith("- adapt_background_points of "))
    assert line.endswith('[call_method {"method": "adapt_background_points", "least_distance": 5.0}] '
                         '(values by default: give those of the request)')
    assert "have no default" in text and "(calling it again writes it anew)" in text


def test_values_by_default_are_the_arguments_of_the_call(powder):
    """Asked for a powder pattern at 2.4 A from 10 to 120 degrees, a small
    model read "(wavelength=1.56, ttheta_min=2.0, ... by default)" after
    the call of simulation_unpolarized_neutron_powder_diffraction as fixed
    values: it simulated at 1.56 A and changed the wavelength of the
    simulated pattern afterwards. The values by default are written as the
    arguments of the call, in their places."""
    from cryspy.assistant.methods import form_matching_methods_text
    text = form_matching_methods_text(
        powder, "Add a neutron powder experiment for this crystal: wavelength 2.4 A, 2theta from 10 to 120 degrees.")
    line = next(line for line in text.split("\n")
                if line.startswith("- simulation_unpolarized_neutron_powder_diffraction:"))
    assert line.endswith(
        '[run_procedure {"name": "simulation_unpolarized_neutron_powder_diffraction", "wavelength": 1.56, '
        '"ttheta_min": 2.0, "ttheta_max": 100.0, "ttheta_step": 0.05}] (values by default: give those of the request)')


LA2CUO4 = """global_
data_cula2o4
_space_group_name_H-M_alt 'B m a b'
_cell_length_a 5.35
_cell_length_b 5.40
_cell_length_c 13.15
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
Cu Cu2+ 0 0 0 1
La La 0 0 0.36 1
O1 O 0.25 0.25 0 1
O2 O 0 0 0.18 1
"""


def test_category_of_a_request_is_found():
    """'Add description of magnetic form factor through multipoles for Cu
    atom' gave only add_magnetic_model (by 'add', 'magnetic' and 'form
    factor' of its argument magnetic_ion) and add_atom, and the model
    asked for the propagation vector: the category atom_rho_multipole
    (action add_item) must be given, and common words ('add', 'magnetic',
    'atom') or the Parameters section must not select a method."""
    from cryspy.assistant.methods import form_matching_methods_text
    from cryspy.assistant.tools import form_matching_tools_text
    crystal = cryspy.str_to_globaln(LA2CUO4)
    request = "Add description of magnetic form factor through multipoles for Cu atom in cula2o4 crystal"
    text = form_matching_methods_text(crystal, request)
    l_line = text.split("\n")
    # the method of #198 adds the row with its local axes; it comes first
    assert l_line[1].startswith("- add_multipole_form_factor of crystal_cula2o4:")
    assert "add_magnetic_model" not in text and "rhochi_rank" not in text
    assert "add_atom" not in form_matching_tools_text(request)
    text = form_matching_methods_text(crystal, "Add multipoles for Cu")
    assert '[add_item {"category": "atom_rho_multipole"}]' in text
    # a short category name: the words are in the summary of its class
    text = form_matching_methods_text(crystal, "Define the magnetic form factor of Cu by Lande factor")
    assert '[add_item {"category": "atom_site_scat"}]' in text
    assert form_matching_methods_text(crystal, "Refine the structure") == ""


def test_request_with_a_data_block_of_no_known_type():
    """A data block of no known type (only a cell) is a plain DataN that
    keeps its classes on the object, not on the class: the categories of a
    request were taken from the class and failed with AttributeError
    (CrysPy Editor tests with cryspy 0.21.0)."""
    from cryspy.assistant.methods import (
        form_matching_methods_text,
        take_block_categories,
    )
    obj = cryspy.str_to_globaln(
        "global_\n\ndata_cell\n_cell_length_a 5.0\n_cell_length_b 5.0\n"
        "_cell_length_c 5.0\n_cell_angle_alpha 90\n_cell_angle_beta 90\n"
        "_cell_angle_gamma 90\n")
    block = obj.items[0]
    assert type(block) is cryspy.DataN
    assert [cls.PREFIX for cls in take_block_categories(block)] == ["cell"]
    assert take_block_categories(cryspy.DataN) == []
    assert isinstance(form_matching_methods_text(obj, "what is loaded?"), str)
    assert isinstance(form_matching_methods_text(obj, "change the cell length"), str)


def test_description_without_numpydoc_sections():
    from cryspy.assistant.methods import take_description

    def function(magnetic_ion: str = ""):
        """Give the crystal a magnetic model.

        Details.

        Parameters
        ----------
        magnetic_ion : str
            Magnetic ion of the form factor.
        """
    assert take_description(function) == "Give the crystal a magnetic model.\n\nDetails."


def test_report_for_a_question_operation_for_an_order():
    from cryspy.assistant.methods import (
        asks_for_report,
        find_matching_procedures,
    )
    assert asks_for_report("What is the magnetic broadening?")
    assert asks_for_report("Show the magnetic broadening")
    assert not asks_for_report("Set magnetic domain size")
    names = [item["name"] for item in find_matching_procedures("Show the magnetic broadening")]
    assert names[0] == "report_magnetic_broadening"
    names = [item["name"] for item in find_matching_procedures("Set magnetic domain size")]
    assert names[0] == "add_magnetic_broadening"


def test_simulation_of_a_powder_pattern_is_found_by_the_words_of_a_user():
    """The words of the request (experiment, wavelength, 2theta, pattern)
    are in the description of the simulation at a constant wavelength, not
    only in its Parameters (not searched); without the word polarized the
    unpolarized one comes first."""
    from cryspy.assistant.methods import find_matching_procedures
    request = ("Add a neutron powder experiment for this crystal: wavelength 2.4 A, 2theta from 10 to "
               "120 degrees. Then calculate the pattern.")
    names = [item["name"] for item in find_matching_procedures(request)]
    # among the first ones (other descriptions change the weights of the words), before the polarized one
    unpolarized, polarized = ("simulation_unpolarized_neutron_powder_diffraction",
                              "simulation_polarized_neutron_powder_diffraction")
    assert unpolarized in names[:3]
    assert polarized not in names or names.index(unpolarized) < names.index(polarized)


def test_annotation_types_of_both_union_notations():
    """Optional[float] and float | None, List[str] and list[str] give the
    same classes: the procedures may use the notation of Python 3.10."""
    from typing import Optional, Union

    from cryspy.assistant.procedures import take_annotation_types
    assert take_annotation_types(Optional[float]) == (float, type(None))  # noqa: UP045 (the old notation is tested)
    assert take_annotation_types(float | None) == (float, type(None))
    assert take_annotation_types(Union[int, str]) == take_annotation_types(int | str) == (int, str)  # noqa: UP007 (the old notation is tested)
    assert take_annotation_types(list[str]) == take_annotation_types(list[str]) == (str, )
    assert take_annotation_types(float) == (float, )
