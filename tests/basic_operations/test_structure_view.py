"""3D view of crystal structures: the scene (pure numpy) and the py3Dmol view."""
import dataclasses
import os

import numpy
import pytest

import cryspy
from cryspy.numerics.crystallography.structure_scene import (
    calc_adp_probability_factor,
    calc_atoms_in_cells,
    calc_atoms_in_unit_cell,
    calc_box_mesh,
    calc_cell_edges,
    calc_ellipsoid_matrix_by_adp,
    calc_ellipsoid_matrix_by_susceptibility,
    calc_ellipsoid_mesh,
    calc_flags_non_positive_definite,
    calc_structure_scene,
)

DIR_EXAMPLES = os.path.join(
    os.path.dirname(__file__), os.pardir, os.pardir, "examples")
F_MCIF = os.path.join(
    DIR_EXAMPLES, "rhochi_unpolarized_powder_1d_mcif_URu0.96Rh0.04Si2",
    "rhochi_unpolarized_powder_1d_mcif_URu0.96Rh0.04Si2.rcif")
F_PBSO4 = os.path.join(
    DIR_EXAMPLES, "rhochi_unpolarized_powder_1d_PbSO4",
    "rhochi_unpolarized_powder_1d_PbSO4.rcif")

IDENTITY = [0, 0, 0, 1, 1, 0, 0, 0, 1, 0, 0, 0, 1]
INVERSION = [0, 0, 0, 1, -1, 0, 0, 0, -1, 0, 0, 0, -1]
BODY_CENTRING = [1, 1, 1, 2, 1, 0, 0, 0, 1, 0, 0, 0, 1]


def take_crystal(f_name):
    rcif = cryspy.load_file(f_name)
    return [item for item in rcif.items if type(item).__name__ == "Crystal"][0]


def test_atoms_in_unit_cell_merges_special_positions():
    symm = numpy.array([IDENTITY, INVERSION, BODY_CENTRING]).transpose()
    fract = numpy.array([[0., 0.1], [0., 0.2], [0., 0.3]])
    xyz, index, moment, symm_index = calc_atoms_in_unit_cell(symm, fract)
    # (0,0,0): identity and inversion give one site; centring a second one
    assert numpy.sum(index == 0) == 2
    assert numpy.sum(index == 1) == 3
    assert moment is None


def test_moments_are_axial_vectors_with_time_reversal():
    inversion_tr = INVERSION + [-1]
    symm = numpy.array([IDENTITY + [1], inversion_tr]).transpose()
    fract = numpy.array([[0.1], [0.2], [0.3]])
    moment = numpy.array([[1.], [2.], [3.]])
    xyz, index, moment_out, symm_index = calc_atoms_in_unit_cell(symm, fract, moment)
    # inversion keeps an axial vector, time reversal flips it
    numpy.testing.assert_allclose(moment_out[:, 1], [-1., -2., -3.])
    numpy.testing.assert_allclose(xyz[:, 1], [0.9, 0.8, 0.7])


def test_atoms_in_cells_with_boundary():
    fract = numpy.array([[0.], [0.], [0.]])
    xyz, index = calc_atoms_in_cells(fract, (2, 1, 1), flag_boundary=True)
    assert xyz.shape[1] == 3 * 2 * 2   # corners of a 2x1x1 block
    xyz, index = calc_atoms_in_cells(fract, (2, 1, 1), flag_boundary=False)
    assert xyz.shape[1] == 2


def test_cell_edges():
    assert calc_cell_edges((1, 1, 1)).shape == (2, 3, 12)
    assert calc_cell_edges((2, 1, 1), flag_inner=True).shape == (2, 3, 4 + 6 + 6)


def test_scene_cartesian_cubic():
    ucp = numpy.array([4., 4., 4., numpy.pi/2, numpy.pi/2, numpy.pi/2])
    symm = numpy.array([IDENTITY]).transpose()
    scene = calc_structure_scene(
        ucp, symm, numpy.array([[0.5], [0.5], [0.5]]),
        atom_moment_crystalaxis=numpy.array([[0.], [0.], [5.]]))
    numpy.testing.assert_allclose(scene["atom_xyz"][:, 0], [2., 2., 2.])
    numpy.testing.assert_allclose(scene["moment_xyz"][:, 0], [0., 0., 5.],
                                  atol=1e-12)


def test_crystal_scene_from_space_group():
    crystal = take_crystal(F_PBSO4)
    scene = crystal.get_structure_scene(
        cryspy.StructureViewSettings(show_boundary_atoms=False))
    multiplicity = crystal.get_dictionary()["atom_multiplicity"]
    assert scene["atom_index"].size == multiplicity.sum()
    assert scene["moment_xyz"] is None
    assert set(scene["atom_element"]) == {"Pb", "S", "O"}


def test_crystal_scene_from_mcif():
    crystal = take_crystal(F_MCIF)
    scene = crystal.get_structure_scene(
        cryspy.StructureViewSettings(show_boundary_atoms=False))
    moment = scene["moment_xyz"]
    magnetic = ~numpy.isnan(moment[0])
    # U1_1 at the corner and the body centre (moment -0.63 along c),
    # U1_2 at x = 1/6, 1/3, 2/3, 5/6 (+0.505 along c)
    assert magnetic.sum() == 6
    numpy.testing.assert_allclose(numpy.sort(moment[2, magnetic]),
                                  [-0.63, -0.63] + [0.505] * 4)
    numpy.testing.assert_allclose(moment[:2, magnetic], 0., atol=1e-12)


def test_view_structure_html():
    pytest.importorskip("py3Dmol")
    crystal = take_crystal(F_MCIF)
    html = crystal.get_structure_view_html(
        cryspy.StructureViewSettings(n_cells_a=2, show_labels=True),
        js="3Dmol-min.js")
    assert "3Dmol-min.js" in html
    assert html.count("addArrow") >= 3 + 6 * 2  # axes + moments
    assert "U1_1" in html


def test_settings_describe_every_field():
    for field in dataclasses.fields(cryspy.StructureViewSettings):
        assert field.metadata["description"].endswith(".")


F_EMSO = os.path.join(DIR_EXAMPLES, "only_for_test", "emso.rcif")


def test_tensors_rotate_with_symmetry():
    # a fourfold axis along z turns U_xx into U_yy
    ucp = numpy.array([4., 4., 5., numpy.pi/2, numpy.pi/2, numpy.pi/2])
    four = [0, 0, 0, 1, 0, -1, 0, 1, 0, 0, 0, 0, 1]
    symm = numpy.array([IDENTITY, four]).transpose()
    u = numpy.diag([0.01, 0.02, 0.03])[:, :, numpy.newaxis]
    scene = calc_structure_scene(
        ucp, symm, numpy.array([[0.1], [0.2], [0.3]]), atom_tensor_xyz=u,
        flag_boundary=False)
    tensors = numpy.moveaxis(scene["tensor_xyz"], 2, 0)
    numpy.testing.assert_allclose(numpy.diag(tensors[0]), [0.01, 0.02, 0.03])
    numpy.testing.assert_allclose(numpy.diag(tensors[1]), [0.02, 0.01, 0.03])


def test_adp_probability_factor():
    assert calc_adp_probability_factor(0.5) == pytest.approx(1.5382, abs=1e-4)
    assert calc_adp_probability_factor(0.99) == pytest.approx(3.3682, abs=1e-3)


def test_ellipsoid_matrices():
    u = numpy.diag([0.04, 0.01, 0.09])[:, :, numpy.newaxis]
    matrix = calc_ellipsoid_matrix_by_adp(u, 0.5)[:, :, 0]
    numpy.testing.assert_allclose(
        numpy.diag(matrix), 1.53817 * numpy.array([0.2, 0.1, 0.3]), rtol=1e-4)
    chi = numpy.array([[0., 2., 0.], [2., 0., 0.], [0., 0., -1.]])[:, :, numpy.newaxis]
    matrix = calc_ellipsoid_matrix_by_susceptibility(chi, 3.)[:, :, 0]
    # the image of the sphere |B| = 3 T: semi-axes 6, 6, 3 μB
    numpy.testing.assert_allclose(numpy.linalg.eigvalsh(matrix), [3., 6., 6.])
    vertices, normals, faces = calc_ellipsoid_mesh(numpy.zeros(3), matrix)
    assert faces.max() < vertices.shape[1]
    numpy.testing.assert_allclose(numpy.sqrt(numpy.square(normals).sum(axis=0)), 1.)


def test_susceptibility_ellipsoids_view():
    pytest.importorskip("py3Dmol")
    crystal = take_crystal(F_EMSO)
    settings = cryspy.StructureViewSettings(
        atom_display="susceptibility ellipsoids", show_boundary_atoms=False)
    scene = crystal.get_structure_scene(settings)
    magnetic = ~numpy.isnan(scene["tensor_xyz"][0, 0])
    assert magnetic.sum() == 9  # Er1 at 9d of R-3m
    html = crystal.get_structure_view_html(settings, js="3Dmol-min.js")
    assert html.count("addCustom") == 9
    with pytest.raises(ValueError):
        cryspy.StructureViewSettings(atom_display="cubes")


@pytest.mark.filterwarnings("ignore:Non-positive definite")
def test_adp_ellipsoids_and_dummy_atoms():
    crystal = take_crystal(F_PBSO4)
    settings = cryspy.StructureViewSettings(
        atom_display="ADP ellipsoids", show_boundary_atoms=False)
    with pytest.warns(UserWarning, match="Non-positive definite .* of S"):
        scene = crystal.get_structure_scene(settings)
    u = scene["tensor_xyz"]
    # Uiso: isotropic tensors U * 1; S keeps its negative Uiso (drawn as |U|)
    assert numpy.all(numpy.isfinite(u))
    numpy.testing.assert_allclose(u[0, 1], 0., atol=1e-12)
    numpy.testing.assert_allclose(u[0, 0], u[2, 2])
    npd = numpy.array(scene["atom_element"])[scene["atom_index"]] == "S"
    assert npd.sum() == 4
    assert numpy.all(u[0, 0, npd] < 0.) and numpy.all(u[0, 0, ~npd] > 0.)
    crystal.atom_site.items[1].type_symbol = "Dummy"
    n_all = scene["atom_index"].size
    scene = crystal.get_structure_scene(settings)
    assert "S" not in scene["atom_element"]
    assert scene["atom_index"].size == n_all - 4
    scene = crystal.get_structure_scene(
        dataclasses.replace(settings, hide_dummy_atoms=False))
    assert scene["atom_index"].size == n_all


def test_to_p1_keeps_structure_factors():
    crystal = take_crystal(F_PBSO4)
    crystal_p1 = crystal.to_p1()
    assert len(crystal_p1.atom_site.items) == crystal.get_dictionary()["atom_multiplicity"].sum()
    index_hkl = numpy.array([[1, 0, 2, 3], [0, 1, 1, 2], [1, 2, 5, 1]], dtype=float)
    numpy.testing.assert_allclose(numpy.abs(crystal_p1.calc_f_nucl(index_hkl)),
                                  numpy.abs(crystal.calc_f_nucl(index_hkl)), rtol=1e-4, atol=1e-8)


def test_to_p1_magnetic():
    crystal = take_crystal(F_MCIF)
    crystal_p1 = crystal.to_p1()
    moments = [(item.label, item.crystalaxis_z) for item in crystal_p1.atom_site_moment.items]
    assert len(moments) == 6
    assert crystal_p1.is_attribute("space_group_symop_magn_operation")


def test_assistant_tools_unit_cell_and_ellipsoids():
    rcif = cryspy.load_file(F_EMSO)
    text = cryspy.call_assistant_tool(rcif, "report_ellipsoids",
                                      {"kind": "susceptibility", "unit_cell": True})["text"]
    assert "Er1_9" in text and "3.8939" in text
    text = cryspy.call_assistant_tool(rcif, "list_atoms_in_unit_cell", {})["text"]
    assert "66 atoms" in text
    result = cryspy.call_assistant_tool(rcif, "convert_to_p1", {})
    assert result["flag_object_changed"]
    assert any(item.data_name == "EMSO_p1" for item in rcif.items)


def test_non_positive_definite_flags_and_absolute_ellipsoid():
    u = numpy.stack([numpy.diag([0.01, 0.02, 0.03]),      # physical
                     numpy.eye(3) * -0.01,                 # negative Uiso
                     numpy.diag([0.02, -0.005, 0.01]),     # one negative U_i
                     numpy.zeros((3, 3))], axis=2)         # no ADP
    flags = calc_flags_non_positive_definite(u)
    assert flags.tolist() == [False, True, True, False]
    # |U|: semi-axes c sqrt(|U_i|), not a collapsed (zero) ellipsoid
    matrix = calc_ellipsoid_matrix_by_adp(u[:, :, 1:3], 0.5, flag_absolute=True)
    c = calc_adp_probability_factor(0.5)
    numpy.testing.assert_allclose(numpy.diag(matrix[:, :, 0]), c * 0.1, rtol=1e-6)
    numpy.testing.assert_allclose(
        numpy.diag(matrix[:, :, 1]),
        c * numpy.sqrt([0.02, 0.005, 0.01]), rtol=1e-6)
    clipped = calc_ellipsoid_matrix_by_adp(u[:, :, 1:2], 0.5)
    numpy.testing.assert_allclose(clipped, 0., atol=1e-12)


@pytest.mark.parametrize("handedness", [1., -1.])
def test_box_mesh_faces_point_outwards(handedness):
    center = numpy.array([1., 2., 3.])
    rot = numpy.array([[0.6, -0.8, 0.], [0.8, 0.6, 0.], [0., 0., 1.]])
    # eigenvectors may form a left-handed frame (det = -1)
    axes = rot @ numpy.diag([0.2, 0.3, 0.5 * handedness])
    vertices, normals, faces = calc_box_mesh(center, axes)
    assert vertices.shape == (3, 24) and faces.shape == (12, 3)
    numpy.testing.assert_allclose(numpy.sqrt(numpy.square(normals).sum(axis=0)), 1.)
    # corners at center ± the half edges along the rotated axes
    local = numpy.linalg.solve(axes, vertices - center[:, numpy.newaxis])
    numpy.testing.assert_allclose(numpy.abs(local), 1., atol=1e-12)
    for face in faces:
        p_0, p_1, p_2 = vertices[:, face].transpose()
        geometric = numpy.cross(p_1 - p_0, p_2 - p_0)
        outward = p_0 + p_1 + p_2 - 3. * center
        # counter-clockwise seen from outside, and the normal agrees
        assert geometric @ outward > 0.
        assert geometric @ normals[:, face[0]] > 0.


@pytest.mark.parametrize("npd_display, n_custom, n_bar", [
    ("cubes", 24, 0), ("ellipsoids with bars", 24, 4 * 3)])
def test_view_draws_non_positive_adp(npd_display, n_custom, n_bar):
    pytest.importorskip("py3Dmol")
    crystal = take_crystal(F_PBSO4)
    settings = cryspy.StructureViewSettings(
        atom_display="ADP ellipsoids", show_boundary_atoms=False,
        show_cell=False, npd_display=npd_display)
    with pytest.warns(UserWarning, match=npd_display):
        html = crystal.get_structure_view_html(settings, js="3Dmol-min.js")
    # every atom is drawn, the 4 S with a negative Uiso too
    assert html.count("addCustom") == n_custom
    assert html.count("addCylinder") == n_bar
    assert html.count('"opacity"') == (4 if n_bar else 0)
    with pytest.raises(ValueError):
        cryspy.StructureViewSettings(npd_display="spheres")


def test_report_ellipsoids_names_non_positive_adp():
    crystal = take_crystal(F_PBSO4)
    assert crystal.take_non_positive_adp_labels() == ["S"]
    report = crystal.report_ellipsoids("ADP")
    # S with a negative Uiso is in the table now, and named with the causes
    assert "| S |" in report
    assert "Non-positive definite: S. Usual causes" in report
    item = [it for it in crystal.atom_site.items if it.label == "S"][0]
    item.u_iso_or_equiv = 0.004
    assert "Non-positive definite:" not in crystal.report_ellipsoids("ADP")

@pytest.mark.parametrize("handedness", [1., -1.])
def test_ellipsoid_mesh_faces_point_outwards(handedness):
    axes = numpy.diag([0.2, 0.3, 0.5 * handedness])
    vertices, normals, faces = calc_ellipsoid_mesh(numpy.zeros(3), axes, 6, 8)
    for face in faces:
        p_0, p_1, p_2 = vertices[:, face].transpose()
        assert numpy.cross(p_1 - p_0, p_2 - p_0) @ (p_0 + p_1 + p_2) > 0.


F_YTIO3_DEN = os.path.join(DIR_EXAMPLES, "mempy_spin_density_YTiO3", "mem_spin_density.den")


def take_density_function(fract):
    # invariant under -x, y+1/2, -z, the inversion and the C centring
    x, y, z = fract
    return (numpy.cos(4. * numpy.pi * x) + 0.5 * numpy.cos(4. * numpy.pi * y) +
            0.3 * numpy.cos(2. * numpy.pi * z) +
            0.2 * numpy.cos(4. * numpy.pi * x) * numpy.cos(2. * numpy.pi * z))


def test_density_grid_from_asymmetric_points():
    from cryspy.numerics.mem.den_file import (
        calc_density_grid_by_den_data,
    )
    n_abc = numpy.array([8, 6, 4])
    sym_elems = numpy.array([IDENTITY, [0, 1, 0, 2, -1, 0, 0, 0, 1, 0, 0, 0, -1]]).transpose()
    shift = numpy.array([[0, 0, 0, 1], [1, 1, 0, 2]]).transpose()
    # one point of every orbit of the group
    images = [(1, 1, 1, 0., 0., 0.), (-1, 1, -1, 0., 0.5, 0.)]
    images = images + [(-sx, -sy, -sz, -tx, -ty, -tz) for sx, sy, sz, tx, ty, tz in images]
    images = images + [(sx, sy, sz, tx + 0.5, ty + 0.5, tz) for sx, sy, sz, tx, ty, tz in images]
    covered, points = set(), []
    for index in numpy.ndindex(*n_abc):
        if index in covered:
            continue
        points.append(index)
        for sx, sy, sz, tx, ty, tz in images:
            covered.add(tuple(int(round((s * i / n + t) * n)) % n for s, i, n, t in zip(
                (sx, sy, sz), index, n_abc, (tx, ty, tz))))
    indexes_xyz = numpy.array(points).transpose()
    assert indexes_xyz.shape[1] < numpy.prod(n_abc) / 4
    density = take_density_function(indexes_xyz / n_abc[:, numpy.newaxis])

    grid = calc_density_grid_by_den_data(n_abc, sym_elems, indexes_xyz, density, True, shift)

    fract = numpy.stack(numpy.meshgrid(*[numpy.arange(n) / n for n in n_abc], indexing="ij"))
    numpy.testing.assert_allclose(grid, take_density_function(fract), atol=1e-12)
    # the image of a point under the inversion given with another density
    point = indexes_xyz[:, 1]
    image = numpy.mod(-point, n_abc)
    assert not numpy.all(image == point)
    with pytest.warns(UserWarning, match="does not fit"):
        calc_density_grid_by_den_data(
            n_abc, sym_elems, numpy.concatenate([indexes_xyz, image[:, numpy.newaxis]], axis=1),
            numpy.append(density, density[1] + 1.), True, shift)


def test_cube_text_of_density():
    from cryspy.numerics.crystallography.structure_scene import BOHR_IN_ANGSTROM, form_cube_text
    grid = numpy.arange(24, dtype=float).reshape(4, 3, 2)
    text = form_cube_text(numpy.diag([4., 3., 2.]), grid, n_cells=(2, 1, 1))
    lines = text.splitlines()
    assert lines[3].split()[0] == "9" and lines[4].split()[0] == "4" and lines[5].split()[0] == "3"
    assert float(lines[3].split()[1]) == pytest.approx(1. / BOHR_IN_ANGSTROM, rel=1e-5)
    values = numpy.array(" ".join(lines[6:]).split(), dtype=float).reshape(9, 4, 3)
    numpy.testing.assert_allclose(values[:8, :3, :2], numpy.tile(grid, (2, 1, 1)))
    numpy.testing.assert_allclose(values[8], values[0])  # the far face repeats the first one


def test_mem_density_isosurfaces_in_view():
    pytest.importorskip("py3Dmol")
    cell_parameters, grid = cryspy.read_den_file_grid(F_YTIO3_DEN)
    assert grid.shape == (24, 24, 24)
    assert not numpy.any(numpy.isnan(grid))
    assert grid.min() < 0. < grid.max()

    crystal = take_crystal(os.path.join(DIR_EXAMPLES, "mempy_spin_density_YTiO3", "mempy_spin_density_YTiO3.rcif"))
    settings = cryspy.StructureViewSettings(density_file=F_YTIO3_DEN, density_level=0.02)
    html = crystal.get_structure_view_html(settings, js="3Dmol-min.js")
    assert html.count("addVolumetricData") == 2  # positive and negative density
    # a deformation density: the file minus itself is zero, nothing is drawn
    html = crystal.get_structure_view_html(
        dataclasses.replace(settings, density_file_subtracted=F_YTIO3_DEN), js="3Dmol-min.js")
    assert "addVolumetricData" not in html


def test_view_cells_show_the_magnetic_period():
    from cryspy.cif.functions.view_structure import calc_view_cells
    k_vectors = numpy.array([[1. / 3., 0.], [0., 0.25], [0., 0.]])
    assert calc_view_cells((1, 1, 1), k_vectors) == (3, 4, 1)
    assert calc_view_cells((5, 2, 2), k_vectors) == (5, 4, 2)  # the user's larger numbers are kept
    assert calc_view_cells((1, 1, 1), numpy.array([[0.5], [0.], [1. / 8.]])) == (2, 1, 6)  # at most 6
    assert calc_view_cells((1, 1, 1), numpy.array([[0.2817], [0.], [0.]])) == (4, 1, 1)  # incommensurate
    assert calc_view_cells((1, 1, 1), numpy.array([[0.3333], [0.], [0.]])) == (3, 1, 1)  # typed for 1/3


def test_uniform_moments_and_waves_add():
    from cryspy.model.crystal import add_moments_xyz
    uniform = numpy.array([[1., numpy.nan, numpy.nan], [0., numpy.nan, numpy.nan], [0., numpy.nan, numpy.nan]])
    waves = numpy.array([[0.5, 2., numpy.nan], [0., 0., numpy.nan], [1., 0., numpy.nan]])
    total = add_moments_xyz(uniform, waves)
    numpy.testing.assert_allclose(total[:, :2], [[1.5, 2.], [0., 0.], [1., 0.]])
    assert numpy.all(numpy.isnan(total[:, 2]))
    assert add_moments_xyz(None, waves) is waves
