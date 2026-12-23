---
title: Conversion between Mag2Pol projects (.xml) and rcif
keywords: mag2pol, xml, fli, int, flipping ratios, integrated intensities, single crystal, magnetic domains, twins, convert, conversion, import, export, cross-check, compare, check in mag2pol, qureshi
categories: diffrn, crystal, atom_site_moment_fourier, atom_site_susceptibility, magnetic_domain, jana_twin, extinction, phase
---
A single crystal project of Mag2Pol (N. Qureshi, J. Appl. Cryst. 52 (2019) 175) can be checked in CrysPy
and a CrysPy model in Mag2Pol:

```
obj = cryspy.load_mag2pol("lasrfeo4.xml")            # the data files named in the project
cryspy.add_mag2pol_files(rcif, "lasrfeo4.xml")        # into an existing object
cryspy.save_mag2pol_files(rcif, "m2p/lasrfeo4.xml")   # writes the .xml and a .fli or .int per experiment
```

The assistant tools are `add_mag2pol_files` and `save_mag2pol_files`; CrysPy
Editor has them in File > Import > Mag2Pol and File > Export > Mag2Pol.

Converted (both directions):

- the crystal: space group (origin choice 2), cell, atoms with occupancies,
  isotropic B and the anisotropic beta_ij of Mag2Pol (`Uani` in CrysPy);
  a magnetic ion is the label M (MFE3 = Fe3+, form factor <j0>) or J (JHO3
  = Ho3+, <j0> + c2 <j2>, a Lande factor other than 2);
- a magnetic structure with a propagation vector given by Fourier
  components (not by basis vectors): a crystal with the superspace group
  P1(abg)0 (`cell_wave_vector`, `atom_site_moment_fourier`) with every atom
  of the cell;
- the moments of a paramagnet measured by flipping ratios (k = 0): the
  susceptibility (`atom_site_susceptibility`, Cani) that gives them in the
  field of 1 T along the vertical axis;
- the magnetic domains (`magnetic_domain` of the experiment) and the twins
  (`jana_twin`) with their populations;
- one experiment `diffrn` per data file: flipping ratios (.fli of D3) or
  integrated intensities (.int of FullProf: F², or |F| for ityp = 1), the
  wavelength (of the project, else of the .int file), the polarization,
  the orientation matrix, the scale and the extinction.

Conventions:

- The scale of CrysPy is half the scale of Mag2Pol (CrysPy adds the
  intensities of both spin states).
- Extinction of Mag2Pol is the model `qani`: q_hh = x11/2, q_kk = x22/2,
  q_ll = x33/2, q_hk = x12, q_hl = x13, q_kl = x23.
- The orientation matrix of Mag2Pol has a*, b*, c* as rows (Busing and
  Levy, z vertical): its transpose is UB of the type `BusingLevy`.
- Mag2Pol: µ(R) = ½ Σ (S exp(i q·R) + c.c.) with R the lattice translation;
  CrysPy: Mcos − i Msin = S exp(−2πi k·r) for the atom at r.
- A magnetic domain of Mag2Pol is the whole structure (positions, moments
  and k) turned by its operation, as `magnetic_domain` of CrysPy.

Refused with a message: polarimetry (spherical neutron polarimetry .fli),
powder patterns, X-rays, magnetic space groups (MSG) and user-defined
elements (give the atoms an element in Mag2Pol). Not converted, with a
warning: magnetic structures given by basis vectors of irreducible
representations, multipoles, absorption, user-defined form factors of known
elements; on export: other extinction models, ordered moments of k = 0
(`atom_site_moment`), g-tensors, crystal fields, tables of moments,
multipoles, the flipper efficiency (`cellEfficiency` of Mag2Pol is the ³He
spin filter of spherical polarimetry, its flipping ratios have the beam
polarization only).

Checked with the tutorials of Mag2Pol: CrysPy reproduces their R factors
without a refinement (two nuclear wavelengths; an antiferromagnet with
k = (½, ½, 0) in two magnetic domains or as two twins), and a round trip
through `save_mag2pol_files` keeps the calculated values.
