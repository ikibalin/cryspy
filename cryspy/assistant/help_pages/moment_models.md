---
title: Moments induced by the field (g-tensor, exchange, table of moments) and magnetization
keywords: g-tensor, g tensor, effective spin, Kramers doublet, saturation, exchange, mean field, molecular field, Curie-Weiss, table of moments, magnetization, M(H), rotation, emu/g, powder averaging, numerical averaging
categories: atom_site_g_tensor, atom_site_exchange, atom_site_moment_table, atom_site_moment_table_scale, magnetization_meas, field_averaging, setup
---
The moment of a paramagnetic ion in a field H is given by one model per atom
of `atom_site` (all in the Cartesian system x ∥ a*, z ∥ c of the site; the
copies of the atom made by the symmetry turn them as axial vectors):

- `atom_site_susceptibility`: linear, m = χ H (μB/T);
- `atom_site_g_tensor`: an effective spin 1/2 (Kramers doublet),
  m = ½ tanh(x) g (g B)/|g B|, x = μB |g B| / (2 kB T); Curie law in a weak
  field, saturation |g e|/2. Type `Giso` (only `g_11`) or `Gani` (symmetry
  constraints of the site). Needs the temperature, `_setup_temperature`;
- `atom_site_exchange` (with the g-tensor only): the molecular field J ⟨S⟩ of
  the neighbours in K, taken with the same averaged spin; positive J lowers
  the moment (Curie-Weiss temperature −J/4). Type `Jiso` or `Jani`;
- `atom_site_moment_table` and `atom_site_moment_table_scale`: moments
  calculated outside CrysPy for a set of field directions (`field_theta`
  from c, `field_phi` from a*, degrees; `moment_x/y/z` in μB). The atom
  takes the row of the nearest direction times the refinable `scale`; the
  size of the field is not used.

The models are used by the single-crystal flip ratios (`diffrn`), the
polarized powders (`pd`, `tof`) and the magnetization of a single crystal,
the data block `magnetization` with the loop `magnetization_meas` (`field`
in T, `field_theta`, `field_phi`, optional `temperature`, `m_parallel` and
`m_parallel_sigma` in emu/g) and the `phase` loop (scales of the phases).

In a powder the intensities are averaged over the directions of the field
around the scattering vector. `_field_averaging_method analytical` (default)
is exact for the susceptibility; `numerical` averages over
`_field_averaging_n_directions` directions (default 36) and is taken for the
g-tensor and the tables, which are not linear in the field. For the
susceptibility both give the same intensities (n ≥ 3). 2D powders do not
support the g-tensor and the tables yet.
