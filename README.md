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
  - *Optimize geometry* uses **MMFF94s+** (OpenChemLib), a parameterized force field that
    reports energy in kcal/mol.
  - For elements without MMFF parameters (noble gases, most metals, lanthanides…) it falls back
    to a simplified VSEPR force field.
  - *Regenerate conformer* builds new 3D coordinates from the topology alone (torsions from a
    statistical database).
  - *Real-time physics*: while you drag an atom, the rest of the molecule adapts.
- **Rendering:** atoms are drawn as *impostors*: one quad per atom, with a ray-sphere
  intersection in the fragment shader and correct depth. Bonds are instanced cylinders. Three
  styles: ball and stick, sticks, van der Waals.
- **Bond detection:** *Detect bonds* bonds every pair of atoms closer than the sum of their
  covalent radii + 0.4 Å. When the structure has explicit hydrogens, double and triple bonds
  are perceived from the remaining open valences (benzene, CO₂, sulfones, phosphates…).
- **Import/export:** SMILES, `.xyz` (bonds perceived from distances) and `.mol`/`.sdf` in,
  via the *Import file…* button or by dropping the file on the 3D view; V3000 Molfile and XYZ
  out.

### Shortcuts

| Key | Action |
|---|---|
| `A` / `B` / `V` / `E` | Add / Bond / Move / Erase |
| `H C N O F S P I` | Current element |
| `1` `2` `3` | Bond order (on the bond under the mouse, otherwise the default order) |
| `Alt`+click on an atom | Replace it with the current element |
| `Shift`+click | Multiple selection (Move) / keep building the chain (Bond) |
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
    forcefield.ts   simplified force field for every element (real time)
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

## Limitations

- **This is not a quantum simulation.** MMFF94 is an empirical force field: very good for organic
  and drug-like molecules, but it does not describe bond breaking or formation, excited states,
  or reactions.
- The **simplified force field** (used for real-time physics and for elements MMFF doesn't
  cover) produces idealized VSEPR geometries. For example, SF₄ comes out at 120°/180° instead of
  the experimental 102°/173°, and the energy it reports has no physical meaning.
- **Transition metals:** geometry is estimated from ligand repulsion, so 4 ligands give a
  tetrahedron. Square planar geometries (Pt(II), Ni(II)…), which depend on the d-electron
  configuration, are not reproduced.
- **Conjugation:** apart from aromaticity, the simplified force field ignores it. For example,
  amide planarity only comes from *Optimize geometry* (MMFF94).
- **Bond-order perception** is a greedy heuristic: it handles neutral organic molecules and
  common hypervalent S/P/halogen compounds, but not charge-separated groups (nitro, N-oxides)
  or metal complexes, whose bonds stay single.
