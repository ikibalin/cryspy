---
title: Strategy of a powder refinement (the route from the profile to the structure)
keywords: powder strategy, route, order of refinement, refine the powder pattern, rietveld strategy, profile first, matching mode, le bail, background, peak shape, peak width, peak asymmetry, asymmetric peaks, stacking faults, resolution known, instrumental resolution, unexplained peaks, unindexed peaks, superstructure, propagation vector powder, impurity, exclude peaks, indexing, unknown cell, no crystal, find the cell, magnetic phase, susceptibility powder
categories: pd, pd_background, pd_instr_resolution, phase, exclude
---
A powder pattern holds two kinds of information: the profile (the
background, the positions of the peaks and their shape) and the integrated
intensities of the reflections (the structure). The parameters of one kind
correlate with those of the other: atoms refined on a pattern whose peaks
are shifted or too narrow take up the misfit of the profile. So the
profile is described first, without the structure, and the structure
afterwards with the profile fixed. `diagnose_fit` of a 1D powder pattern
names the next step of this route (line NEXT). The steps are the
building blocks: the recipes `profile_matching`, `refine_powder` and
`refine_atoms`, the procedures and the methods named below.

## 1. A pattern without a crystal

When the experiment has no crystal (no phase, or phases without crystals,
or a crystal without atoms that gives no peaks), its cell is found from
the peaks. A measured pattern alone (a data block with `pd_meas` only, as
a file of measured data, unpolarized or polarized) becomes a powder
experiment first: `define_powder_experiment` (its wavelength and radiation;
a resolution of 0.5 degrees to refine later, no background points).

0. The background, before the indexing and independently of it: the
   method `adapt_background_points` of the experiment without calculated
   peaks cuts the peaks of the measured pattern out and places the points
   between them, at least 5 degrees apart (`least_distance`). The points
   do not depend on the phases: the indexing and `add_indexed_phase` do
   not change them; later the profile matching refines them (and
   `adapt_background_points` again, after a calculation, moves them off
   the calculated peaks). `index_powder_pattern` stops when the
   experiment has no background points or when they sit on peaks (above
   the measured pattern at a tenth of its points).
1. `index_powder_pattern`: the single peaks of the pattern in its range
   and outside its excluded regions, above the background points
   (polarized data: the sum of up and down; broad blends of reflections
   left out) and the unit cells that index them, cubic to
   monoclinic with their lattice centrings (P, I, F, C, R), ranked by the
   figure of merit M20 of de Wolff: the highest symmetry that indexes all
   lines with M20 above 10 first (usually right; a cell with the same
   lines and a much larger volume is a super-cell), then the others by
   M20 per degree of freedom (a lower symmetry fits the errors of the
   lines by its parameters alone). The space group comes
   later. When the best M20 is below 10 no cell is reliable: ask the
   person for the cell or the compound (`add_crystal_by_cell`) instead of
   adding a row of the table.
2. `add_indexed_phase` (rank): the cell becomes a new crystal and a phase
   of the experiment, with the space group of its lattice without other
   extinctions (F m -3 m for an F cubic one), for the profile matching. A
   phase without a crystal gets it instead of a new phase. When no cell
   is reliable with the zero shift of the experiment (a default, no model
   has fixed it), the indexing refines it with each cell, and
   `add_indexed_phase` adds it to that of the experiment.
3. Step 2 (the profile).

## 2. The profile, without the structure (profile matching)

When `diagnose_fit` reports SHIFT, WIDTH or BACKGROUND, the profile is
described by profile matching (recipe `profile_matching`;
`rhochi_profile_matching`): the integrated intensities of all reflections
are free (≥ 0), so only the profile is refined. `diagnose_fit` with
`profile_matching` true diagnoses this fit.

- Zero shift and cell: SHIFT nearly constant is the zero shift
  (`offset_ttheta`), growing with 2theta the cell. A shift larger than the
  peak width: `scan_parameter` first.
- Background: the method `adapt_background_points` of the experiment, after
  a calculation (profile matching or Rietveld), places the points between
  the peaks of the measured pattern minus the calculated peaks, at least
  `least_distance` apart (5 degrees; not closer than three peak widths:
  closer points correlate and cannot be refined), fits their intensities and
  removes the points that are not needed; then their intensities are
  refined with the profile. Do it again when the profile has changed much.
  Points that describe the pattern are kept. `define_background_points`
  (from the measured pattern alone, its peaks cut off) gives the start of a
  profile matching: the points of a file are often a guess (two points, a
  constant) far from the pattern, and the free intensities cannot make up
  for them (recipe `profile_matching`, step `start`).
- Peak width: the resolution of the instrument (`U, V, W` of
  `pd_instr_resolution`, Gauss; `X, Y`, Lorentz) is often not known. Ask
  the person whether it is known from a standard (a measurement of a
  sample with narrow peaks, as Si or LaB6, on the same instrument):
  - not known: refine the resolution first (`W`, then `U` and `V`; they
    correlate: keep `W` alone when they do);
  - known: keep it and refine only the broadening of the phase (`igsize` of
    `phase`: size, Gauss; `x`, `y` of `phase`: strain and size, Lorentz).
  The magnetic broadening is not refined here (and for unpolarized data it
  is hardly ever needed at all).
- Asymmetry (`p1 ... p4` of `pd_instr_reflex_asymmetry`, Bérar-Baldinozzi:
  `p1`, `p2` act on the peaks below 90°, `p3`, `p4` above) when
  `diagnose_fit` of the profile matching reports ASYMMETRY: it estimates
  from the derivatives how much refining them would lower chi_sq, and
  reports it when more than 2 %. Its origin decides how it is described:
  - the axial divergence of the instrument: all the peaks are asymmetric,
    most at low angles and the other way above 90°: `p1 ... p4`, refined
    after the zero shift and the peak width, which they correlate with;
  - stacking faults: only the reflections of some hkl are asymmetric and
    broad, at any angle (`diagnose_fit` reports SELECTIVE_WIDTH too): the
    procedure `diagnose_peak_widths` finds the layers and the fault vector,
    `add_stacking_fault` describes them (in the profile matching too);
    `p1 ... p4` only for what is left.

The profile is described when `diagnose_fit` of the profile matching
reports neither SHIFT, WIDTH, ASYMMETRY nor BACKGROUND. While the crystal
has no atoms yet, `calculate` and `diagnose_fit` fit the intensities by
themselves (a profile matching): their chi_sq/n is that of the profile.

## 3. The peaks the model does not explain

`diagnose_fit` reports UNEXPLAINED_PEAK: measured peaks where the model has
none. Before the structure is refined, find what they are:

- `find_propagation_vectors`: for a powder pattern it tests whether the
  peaks are at the reflections of the lattice the space group forbids
  (k = 0: magnetic, or a lower symmetry) or at the satellites H ± k of a
  commensurate propagation vector (components 0, 1/4, 1/3, 1/2), against
  the matches expected by chance. With potentially magnetic atoms a k is a
  magnetic structure (step 5); without them a superstructure (the cell
  multiplied along the axes where k is not 0).
- `index_powder_pattern` on a pattern with a crystal indexes the
  unexplained peaks: the cell of an impurity phase (`add_indexed_phase`).
- Nothing explains them and the person proposes no change of the model:
  exclude them from chi_sq (method `exclude_unexplained_peaks` of the
  experiment: rows of `exclude`), finish the profile matching and keep its
  parameters (in Rock and Roll: in the report).

## 4. The structure: the Rietveld refinement with the profile fixed

The background, the zero shift, the cell and the peak shape of the
profile matching are kept fixed (`fix_parameters`, then refine only the
parameters named here; recipe `refine_powder` from its step scale):

1. the scale factor of every phase;
2. the atomic positions, then the displacement parameters B_iso (recipe
   `refine_atoms`);
3. texture and occupancy only when they really improve the fit (an
   occupancy correlates with B_iso and the scale; a texture with the
   intensities of one direction).

## 5. Magnetism

Magnetic parameters are refined only when the crystal has potentially
magnetic atoms (the magnetic ions of the knowledge base, or the atoms of
`atom_site_scat`); otherwise none.

- Polarized data: the difference of the patterns for the two polarizations
  is first described by the susceptibility of the magnetic atoms (help
  `susceptibility`), and only then by an ordered magnetic structure.
- Unpolarized data: when the susceptibility does not describe the peaks
  (or there is no field), a magnetic phase: the unexplained peaks give its
  propagation vector (`find_propagation_vectors`), then
  `add_propagation_vector` and `rhochi_rank_magnetic_representations`
  (help `magnetic_structure`); keep the k that improves the fit.
