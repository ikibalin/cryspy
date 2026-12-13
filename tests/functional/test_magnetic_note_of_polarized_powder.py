"""The advice of the fit diagnosis for a polarized powder pattern.

form_magnetic_note gave the experiment (a data block) to
flag_polarized_data, which takes its measured points, and failed with
AttributeError; tool_diagnose_fit failed with it on every powder pattern
with potentially magnetic atoms.
"""
import os

import cryspy
from cryspy.procedure_assistant import diagnostics

DIR = os.path.dirname(os.path.abspath(__file__))


def take_powder(f_name: str):
    obj = cryspy.file_to_globaln(f_name)
    experiment = [item for item in obj.items if isinstance(item, cryspy.Pd)][0]
    return obj, experiment


def test_polarized_powder_asks_for_the_susceptibility():
    obj, experiment = take_powder(os.path.join(DIR, "Ho2Ti2O7_5K_1T_powder_1d_test", "main.rcif"))
    note = diagnostics.form_magnetic_note(obj, experiment)
    assert "Ho" in note
    assert "susceptibility" in note


def test_unpolarized_powder_asks_for_a_magnetic_phase():
    obj, experiment = take_powder(os.path.join(DIR, "mcif_test", "pd_test.rcif"))
    note = diagnostics.form_magnetic_note(obj, experiment)
    assert "find_propagation_vectors" in note
