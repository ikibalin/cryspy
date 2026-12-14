---
title: Moments induced by the field (g-tensor, exchange, crystal field, table of moments) and magnetization
keywords: g-tensor, g tensor, effective spin, Kramers doublet, spin Hamiltonian, crystal field, CEF, Stevens parameters, Stevens operators, PyCrystalField, saturation, exchange, mean field, molecular field, Curie-Weiss, table of moments, magnetization, M(H), rotation, emu/g, powder averaging, numerical averaging
categories: atom_site_g_tensor, atom_site_exchange, atom_site_crystal_field, atom_local_axes, atom_site_moment_table, atom_site_moment_table_scale, magnetization_meas, magnetization_powder, field_averaging, setup
---
The moment of a paramagnetic ion in a field H is given by one model per atom
of `atom_site` (all in the Cartesian system x ∥ a*, z ∥ c of the site; the
copies of the atom made by the symmetry turn them as axial vectors):

- `atom_site_susceptibility`: linear, m = χ H (μB/T);
- `atom_site_g_tensor`: an effective spin 1/2 (Kramers doublet),
  m = ½ tanh(x) g (g B)/|g B|, x = μB |g B| / (2 kB T); Curie law in a weak
  field, saturation |g e|/2. Type `Giso` (only `g_11`) or `Gani` (symmetry
  constraints of the site). Needs the temperature, `_setup_temperature`;
- `atom_site_exchange` (with the g-tensor or the crystal field): the
  molecular field J ⟨S⟩·S of the neighbours in K on the operator of the
  model (the effective spin 1/2 of the g-tensor, J of the crystal field),
  taken with the same averaged ⟨S⟩ and solved self-consistently (mean
  field); positive J lowers the moment (Curie-Weiss temperature −J/4 for
  the g-tensor, −J J(J+1)/3 for a free multiplet). Type `Jiso` or `Jani`;
- `atom_site_crystal_field`: the spin Hamiltonian of the ion, its multiplet
  J split by the crystal field and the Zeeman term,
  H = Σ B_n^m O_n^m + g μB J·B, with the Stevens parameters B_n^m in meV
  (`b_2_0`, `b_2_m2` for m = −2, ..., `b_6_6`; the ones not given are zero)
  and the moment m = −g ⟨J⟩ averaged over all the levels at the temperature
  of the experiment. The `ion` (Ho3+, Ni2+) gives J and g from the tables of
  magnetic ions: the ground term of a rare-earth ion, the spin of a 3d ion.
  The parameters are in the local axes of the atom (`atom_local_axes`) or,
  without them, in x ∥ a*, z ∥ c; give only those allowed by the symmetry
  of the site. Needs the temperature. The magnetization alone fixes the
  B_2^m well and the higher ones poorly (inelastic neutron scattering
  measures the levels);
- `atom_site_moment_table` and `atom_site_moment_table_scale`: moments
  calculated outside CrysPy for a set of field directions (`field_theta`
  from c, `field_phi` from a*, degrees; `moment_x/y/z` in μB). The atom
  takes the row of the nearest direction times the refinable `scale`; the
  size of the field is not used.

The models are used by the single-crystal flip ratios (`diffrn`), the
polarized powders (`pd`, `tof`) and the magnetization of a single crystal or
a powder, the data block `magnetization` with the loop `magnetization_meas`
(`field` in T, `field_theta`, `field_phi` of every point, so curves M(H) and
rotations alike, optional `temperature` of every point, so curves M(T) and
maps M(H, T), optional `rotation_angle` in degrees to plot rotations,
`m_parallel` and `m_parallel_sigma` in emu/g) and the `phase`
loop (scales of the phases). With `_magnetization_powder_n_theta` the sample
is a powder: the magnetization along the field is averaged over the
orientations of the grains (n_theta (2 n_theta + 1) directions of the field,
default n_theta 6), and `field_theta`, `field_phi` are not needed.

In a powder the intensities are averaged over the directions of the field
around the scattering vector. `_field_averaging_method analytical` (default)
is exact for the susceptibility; `numerical` averages over
`_field_averaging_n_directions` directions (default 36) and is taken for the
g-tensor, the crystal field and the tables, which are not linear in the
field. For the susceptibility both give the same intensities (n ≥ 3). 2D
powders do not support the g-tensor, the crystal field and the tables yet.

The crystal field model follows PyCrystalField (A. Scheie, J. Appl. Cryst.
54 (2021) 356, https://github.com/asche1/PyCrystalField): the same Stevens
operators, units and conventions, so the parameters of one program are
those of the other. CrysPy builds the operators itself (Stevens 1952,
Hutchings 1964) instead of calling PyCrystalField, for the speed of a
refinement: it diagonalizes the Hamiltonians of all the fields of an
experiment together (a field for every reflection, direction of the field
in a powder and copy of the atom), 12 (Ho3+) to 28 (Yb3+) times faster than
PyCrystalField field by field, and it needs no other package.

To try a model before measuring, `simulation_paramagnetic_crystal` adds the
example paramagnet Ho2Ti2O7 with the moments of Ho given by its
susceptibility (`model` susceptibility), the g-tensor of its Ising doublet
(g_tensor) or a crystal field (crystal_field), the last two with an optional
isotropic `exchange` in K. `simulation_magnetization_single_crystal` (the
field in the direction `field_theta`, `field_phi` of the crystal over a
range of fields and a range of temperatures: M(H), M(T) or a map M(H, T);
a call for every direction),
`simulation_magnetization_crystal_rotation` (the crystal turned in the field
around an axis [u v w]: angle-resolved magnetization, a rotation for every
field and temperature of the ranges),
`simulation_magnetization_powder` (a powder over a range of fields and a
range of temperatures: M(H), M(T) or a map M(H, T)),
`simulation_fliping_ratio`, `simulation_single_crystal` and the 1D powder
simulations then calculate its experiments, whose measured values are the
calculated ones.
