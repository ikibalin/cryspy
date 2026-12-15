import os

import numpy
import pytest

import cryspy
from cryspy.numerics.mem.den_file import calc_density_grid_by_den_data, read_den_file

F_NAME = os.path.join(os.path.dirname(__file__), "mempy_spin_density_YTiO3.rcif")


def test_mem_with_parameters_writes_spin_density(tmp_path, monkeypatch):
    # the .den file is written to the working directory
    monkeypatch.chdir(tmp_path)
    rcif_obj = cryspy.load_file(F_NAME)
    rcif_obj.mem_parameters.spin_density_to_den_file = "mem_sd.den"

    res_short = cryspy.mempy_reconstruction_with_parameters(rcif_obj, iteration_max=2)
    res_long = cryspy.mempy_reconstruction_with_parameters(rcif_obj, iteration_max=40)
    assert res_long["chi_sq"] < res_short["chi_sq"]

    # the file keeps the channels plus and minus multiplied by the
    # magnetizations of the channels (4 and -1 muB in the rcif)
    points_abc, cell_parameters, sym_elems, indexes_xyz, densities, centrosymmetry, shift = \
        read_den_file(str(tmp_path / "mem_sd.den"))
    density_plus = calc_density_grid_by_den_data(
        points_abc, sym_elems, indexes_xyz, densities[1], centrosymmetry, shift) / 4.
    density_minus = calc_density_grid_by_den_data(
        points_abc, sym_elems, indexes_xyz, densities[2], centrosymmetry, shift) / (-1.)
    assert not numpy.any(numpy.isnan(density_plus))
    assert numpy.all(density_plus >= 0.) and numpy.all(density_minus >= 0.)
    # both channels keep the same normalization over the unit cell
    # (relative tolerance for the rounding of the written densities)
    assert density_plus.sum() == pytest.approx(density_minus.sum(), rel=1e-4)
    assert not numpy.allclose(density_plus, density_minus)

    for diffrn in [item for item in rcif_obj.items if isinstance(item, cryspy.Diffrn)]:
        assert numpy.all(numpy.isfinite(diffrn.diffrn_refln.numpy_fr_calc))
        assert diffrn.refine_ls.number_reflns > 0
