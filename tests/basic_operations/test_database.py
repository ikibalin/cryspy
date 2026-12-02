"""Tables of cryspy (database.json.gz, magnetic_data.txt): values against
published tables, and reading at the first use instead of the import."""
import subprocess
import sys

import numpy

from cryspy.A_functions_base import function_3_mcif
from cryspy.A_functions_base.database import DATABASE


def test_values_of_published_tables():
    assert DATABASE["Elements"][("Atomic number", "Fe")] == 26
    # coherent scattering length of H, 1e-12 cm (V. F. Sears, Neutron News 3, 26 (1992))
    b_scat = DATABASE["Isotopes"][("b_scat", "H")]
    assert numpy.iscomplexobj(b_scat) and numpy.isclose(b_scat, -0.3739)
    # X-ray form factor of Fe: a1, b1, ..., a4, b4, c (International Tables C, 6.1.1.4)
    numpy.testing.assert_allclose(
        DATABASE["Scattering amplitude"]["Fe"],
        [11.7695, 4.7611, 7.3573, 0.3072, 3.5222, 15.3535, 2.3045, 76.8805, 1.0369])
    n, zeta, coeff = DATABASE["Orbitals by radial Slater functions"][("Fe", "3d")]
    assert n.dtype.kind == "i" and zeta.dtype == float and len(n) == len(zeta) == len(coeff)


def test_magnetic_space_groups_are_read_at_first_use():
    function_3_mcif.take_magnetic_data()
    assert function_3_mcif.spacegroup_label_bns[0] == "P1"
    assert function_3_mcif.spacegroup_label_bns[1] == "P11'"
    assert numpy.all(function_3_mcif.ops_count > 0)  # all 1651 groups


def test_import_reads_no_table():
    code = ("import cryspy\n"
            "from cryspy.A_functions_base.database import DATABASE\n"
            "from cryspy.A_functions_base.function_3_mcif import D_MAGNETIC_DATA_STATE\n"
            "assert DATABASE._tables is None, 'database read at import'\n"
            "assert not D_MAGNETIC_DATA_STATE['read'], 'magnetic data read at import'\n")
    result = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
