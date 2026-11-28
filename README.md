# ChemLab: 3D molecular sandbox

An interactive 3D editor for building molecules from all 118 elements, with chemical
validation and physically plausible geometries.

```bash
npm install
npm run dev      # http://localhost:5173
npm test         # force-field tests and RDKit/OpenChemLib integration tests
npm run build
```

## What it does

- **Building:** click empty space to create an atom. Click an atom to bond a new atom at the
  position VSEPR predicts (tetrahedral, trigonal, linear…). Click a bond to change its order.
- **Chemical validation (RDKit):** impossible valences are flagged in red on the atom and open
  valences in orange. It also reports the molecular formula, molar and exact mass, canonical
  SMILES, InChI/InChIKey and aromaticity.
- **Geometry:**
  - *Optimize geometry* uses **MMFF94s+** (OpenChemLib) for organic molecules and the
    **Universal Force Field (UFF)** for everything else up to lawrencium; both report energies
    in kcal/mol. The *Force field* selector can force one of the two.
  - Only elements beyond lawrencium (Rf–Og), which have no UFF parameters, fall back to a
    simplified VSEPR force field.
  - *Regenerate conformer* builds new 3D coordinates from the topology alone (torsions from a
    statistical database).
  - *Real-time physics* (UFF): while you drag an atom, the rest of the molecule adapts.
- **Rendering:** atoms are drawn as *impostors*: one quad per atom, with a ray-sphere
  intersection in the fragment shader and correct depth. Bonds are instanced cylinders. Three
  styles: ball and stick, sticks, van der Waals.
- **Bond detection:** *Detect bonds* bonds every pair of atoms closer than the sum of their
  covalent radii + 0.4 Å. When the structure has explicit hydrogens, double and triple bonds
  are perceived from the remaining open valences (benzene, CO₂, sulfones, phosphates…).
- **Import/export:** SMILES, `.xyz` (bonds perceived from distances) and `.mol`/`.sdf` in,
  via the *Import file…* button or by dropping the file on the 3D view; V3000 Molfile and XYZ
  out. With *Add to scene* a new molecule is placed next to the ones already there instead of
  replacing them. The *Examples* menu has about 40 well-known molecules (drugs, hormones,
  nucleobases, amino acids, inorganic compounds).
- **Moving molecules:** with the *Move* tool, Shift+drag moves a whole molecule and Alt+drag
  rotates it, so it can be pushed against another one.
- **Bond on contact:** two atoms of different molecules bond when they touch if they can:
  two radicals (2 CH₃· → ethane, H· + Cl· → HCl), or a proton and a lone pair
  (H₂O + H⁺ → H₃O⁺, OH⁻ + H⁺ → H₂O). Saturated molecules never react. The *Reactive species*
  examples are there to try it.
- **Molecular dynamics** (*Simulation* panel, Space to run/pause): atoms move with real masses
  and velocities under the force field, at the temperature set by a Langevin thermostat
  (10–3000 K). A closed *container* with soft walls fixes the volume; the pressure is measured
  from the force the molecules exert on the walls and shown next to the ideal-gas value.
  *Fill the container* adds many copies of a molecule at random positions. Combined with bond
  on contact, molecules react by themselves: a container of methyl radicals turns into
  ethane, protons in water become hydronium, and the energy released by each new bond shows
  up as a jump in temperature that the thermostat then removes.

### Shortcuts

| Key | Action |
|---|---|
| `A` / `B` / `V` / `E` | Add / Bond / Move / Erase |
| `H C N O F S P I` | Current element |
| `1` `2` `3` | Bond order (on the bond under the mouse, otherwise the default order) |
| `Alt`+click on an atom | Replace it with the current element |
| `Shift`+click | Multiple selection (Move) / keep building the chain (Bond) |
| `Shift`+drag / `Alt`+drag | Move / rotate a whole molecule (Move tool) |
| `Space` | Run / pause the molecular dynamics |
| `Delete` / `Backspace` | Delete the selection |
| `⌘/Ctrl+Z`, `⌘/Ctrl+Shift+Z` | Undo / Redo |
| `X` | Fit the molecule in view |

## Architecture

```
src/
  chem/
    elements.ts     data for the 118 elements (src/data/elements.json)
    model.ts        molecular graph (atoms with coordinates in Å, bonds)
    rdkit.ts        RDKit WASM: validation, implicit H, SMILES, InChI, descriptors
    ocl.ts          OpenChemLib: 3D conformers, MMFF94s+ optimization
    minimizer.ts    shared FIRE minimizer for the force fields
    dynamics.ts     Langevin molecular dynamics, container walls, pressure
    reactivity.ts   bond on contact
    uff.ts          Universal Force Field: atom typing and energy terms (src/data/uff-params.json)
    forcefield.ts   simplified VSEPR force field (fallback for Rf–Og)
    geometry.ts     VSEPR placement of new atoms
    molfile.ts      V3000 Molfile, XYZ, Hill formula
    perception.ts   bond detection from distances, bond-order perception, XYZ parser
  render/
    impostor.ts     impostor spheres (GLSL)
    viewer.ts       Three.js scene, analytic picking, dragging
  store/sandbox.ts  app state, undo/redo, simulation, actions
  components/       Vue 3 UI
```

RDKit's `.wasm` file and the OpenChemLib resources are copied to `public/vendor/` by
`scripts/copy-assets.mjs`, which runs automatically before `dev` and `build`.

With `?debug` in the URL, the app state and the viewer are available in the console as
`chemlab` and `chemlabViewer`.

## Data sources

- General properties, CPK colors, electronegativity and van der Waals radii: PubChem Periodic Table.
- Covalent radii: Cordero et al., *Dalton Trans.* 2008, 2832. For Bk–Og: Pyykkö & Atsumi 2009
  (marked as estimates).
- Missing values (vdW radii from Fm onward, some colors) are estimates and are marked as such
  in the UI.
- UFF parameters: Rappé et al., *J. Am. Chem. Soc.* 1992, 114, 10024, as distributed with
  RDKit (BSD license). The implementation follows RDKit's: on 42 test molecules the energies
  match RDKit's UFF to within 0.001 kcal/mol, before and after minimization.

## Limitations

- **This is not a quantum simulation.** MMFF94 is an empirical force field: very good for organic
  and drug-like molecules, but it does not describe bond breaking or formation, excited states,
  or reactions.
- **UFF** is a generic force field: geometries are reasonable across the periodic table, but
  less accurate than MMFF94 for organic molecules, and it has no electrostatics.
- **Hypervalent main-group centers** (SF₄, XeF₄, PF₅…) have no proper UFF angle types, so
  their angles come from idealized VSEPR polyhedra: SF₄ comes out at 120°/180° instead of the
  experimental 102°/173°.
- **Metals:** the UFF atom type, and therefore the geometry (tetrahedral, square planar,
  octahedral…), is chosen from the coordination number, not from the d-electron count. For
  example, every 4-coordinate Pt is square planar and every 4-coordinate Fe is tetrahedral.
- The **simplified VSEPR force field** (only for Rf–Og) gives idealized geometries and its
  energy has no physical meaning.
- **Bond-order perception** is a greedy heuristic: it handles neutral organic molecules and
  common hypervalent S/P/halogen compounds, but not charge-separated groups (nitro, N-oxides)
  or metal complexes, whose bonds stay single.
- **Bond on contact is not a full reaction model.** It is a rule on top of the force field:
  no activation barriers, no transition states, no bond breaking. While two reactive atoms
  approach, their van der Waals repulsion is replaced by a Morse attraction about as deep as
  a real single bond, which is also the energy the dynamics releases as heat.
- **Molecular dynamics** reaches a few picoseconds of simulated time per second, so only
  reactions without a barrier (radicals, protons) happen while you watch. The systems are
  small (tens to hundreds of molecules), so readings fluctuate: the pressure shown is the
  average since the conditions last changed. Real gases deviate from the ideal-gas value
  (e.g. dense argon sits ~10% below it, as the van der Waals equation predicts). There are no
  electrostatics, so ions and polar molecules do not attract each other.
