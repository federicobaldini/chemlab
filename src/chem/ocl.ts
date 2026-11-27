/**
 * OpenChemLib: 3D conformer generation (torsions from a statistical database)
 * and geometry optimization with the MMFF94s+ force field.
 */
import * as OCL from 'openchemlib';
import type { Molecule } from 'openchemlib';
import { emptyModel, type BondOrder, type MoleculeModel } from './model';
import { toMolfileV3000 } from './molfile';
import { MMFF_ELEMENTS } from './elements';

let ready: Promise<typeof OCL> | null = null;
let resourceLoader = async (): Promise<string> => {
  const r = await fetch(`${import.meta.env.BASE_URL}vendor/ocl-resources.json`);
  if (!r.ok) throw new Error(`Could not download the OpenChemLib resources (${r.status})`);
  return r.text();
};

/** Overrides how the resources are loaded (used by the Node tests). */
export function setOCLResourceLoader(fn: () => Promise<string>): void {
  resourceLoader = fn;
}

export function loadOCL(): Promise<typeof OCL> {
  if (!ready) {
    ready = resourceLoader().then((text) => {
      OCL.Resources.register(text);
      return OCL;
    });
  }
  return ready;
}

/**
 * Atom position in Molfile/model coordinates. OpenChemLib stores Y and Z negated with
 * respect to Molfiles (it flips them when reading and writing), so every coordinate
 * that crosses the boundary goes through this function.
 */
function position(mol: Molecule, i: number): [number, number, number] {
  return [mol.getAtomX(i), -mol.getAtomY(i), -mol.getAtomZ(i)];
}

function oclToModel(mol: Molecule): MoleculeModel {
  const m = emptyModel();
  const ids: number[] = [];
  for (let i = 0; i < mol.getAllAtoms(); i++) {
    const id = m.nextId++;
    ids.push(id);
    const [x, y, z] = position(mol, i);
    m.atoms.push({ id, symbol: mol.getAtomLabel(i), x, y, z, charge: mol.getAtomCharge(i) });
  }
  for (let b = 0; b < mol.getAllBonds(); b++) {
    const order = Math.min(3, Math.max(1, mol.getBondOrder(b))) as BondOrder;
    m.bonds.push({ id: m.nextId++, a: ids[mol.getBondAtom(0, b)], b: ids[mol.getBondAtom(1, b)], order });
  }
  return m;
}

/** Builds a 3D molecule (with hydrogens) from SMILES. */
export async function modelFromSmiles(smiles: string): Promise<MoleculeModel> {
  const lib = await loadOCL();
  let mol: Molecule;
  try {
    mol = lib.Molecule.fromSmiles(smiles);
  } catch (e) {
    throw new Error(`Invalid SMILES: ${(e as Error).message ?? e}`);
  }
  if (!mol.getAllAtoms()) throw new Error('Empty SMILES');
  return embed(mol);
}

/**
 * Reads a Molfile (V2000/V3000) or the first record of an SD file. Coordinates are kept
 * when the file is 3D; flat 2D drawings get a fresh 3D conformer.
 */
export async function modelFromMolfile(text: string): Promise<MoleculeModel> {
  const lib = await loadOCL();
  const record = text.split(/^\$\$\$\$/m)[0];
  let mol: Molecule;
  try {
    mol = lib.Molecule.fromMolfile(record);
  } catch (e) {
    throw new Error(`Invalid Molfile: ${(e as Error).message ?? e}`);
  }
  if (!mol.getAllAtoms()) throw new Error('The Molfile contains no atoms');
  let is3D = false;
  for (let i = 0; i < mol.getAllAtoms(); i++) if (Math.abs(mol.getAtomZ(i)) > 1e-3) is3D = true;
  return is3D ? oclToModel(mol) : embed(mol);
}

/** Regenerates 3D coordinates from the model topology alone. */
export async function regenerate3D(m: MoleculeModel): Promise<MoleculeModel> {
  const lib = await loadOCL();
  const mol = lib.Molecule.fromMolfile(toMolfileV3000(m));
  return embed(mol);
}

async function embed(mol: Molecule): Promise<MoleculeModel> {
  const lib = await loadOCL();
  const gen = new lib.ConformerGenerator(Math.floor(Math.random() * 1e6));
  const conf = gen.getOneConformerAsMolecule(mol);
  if (!conf) throw new Error('Could not generate a 3D conformer for this structure');
  const model = oclToModel(conf);
  if (canUseMMFF(model).ok) {
    try {
      const ff = new lib.ForceFieldMMFF94(conf, 'MMFF94s+');
      ff.minimise({ maxIts: 2000 });
      return oclToModel(conf);
    } catch {
      /* the raw conformer is still usable */
    }
  }
  return model;
}

export function canUseMMFF(m: MoleculeModel): { ok: true } | { ok: false; reason: string } {
  const bad = [...new Set(m.atoms.map((a) => a.symbol).filter((s) => !MMFF_ELEMENTS.has(s)))];
  if (bad.length) return { ok: false, reason: `MMFF94 has no parameters for: ${bad.join(', ')}` };
  return { ok: true };
}

export interface MMFFResult {
  /** New coordinates by atom id. */
  coords: Map<number, [number, number, number]>;
  energyBefore: number;
  energyAfter: number;
}

/**
 * Optimizes the geometry with MMFF94s+ keeping the model topology.
 * The model must have all hydrogens explicit.
 */
export async function optimizeMMFF(m: MoleculeModel, maxIts = 4000): Promise<MMFFResult> {
  const lib = await loadOCL();
  const check = canUseMMFF(m);
  if (!check.ok) throw new Error(check.reason);
  const mol = lib.Molecule.fromMolfile(toMolfileV3000(m));
  // OpenChemLib may reorder atoms (hydrogens are moved to the end), so the
  // mapping back to the model is rebuilt from the initial coordinates.
  mol.ensureHelperArrays(lib.Molecule.cHelperNeighbours);
  const map = matchByPosition(m, mol);
  let ff;
  try {
    ff = new lib.ForceFieldMMFF94(mol, 'MMFF94s+');
  } catch (e) {
    const msg = String((e as Error).message ?? e).replace(/^.*?:\s*/, '');
    throw new Error(`MMFF94: ${msg}`);
  }
  const energyBefore = ff.getTotalEnergy();
  ff.minimise({ maxIts });
  const energyAfter = ff.getTotalEnergy();
  const coords = new Map<number, [number, number, number]>();
  map.forEach((atomId, oclIndex) => {
    coords.set(atomId, position(mol, oclIndex));
  });
  return { coords, energyBefore, energyAfter };
}

function matchByPosition(m: MoleculeModel, mol: Molecule): number[] {
  const n = mol.getAllAtoms();
  if (n !== m.atoms.length) throw new Error('Atom count mismatch between the model and OpenChemLib');
  const used = new Set<number>();
  const map: number[] = [];
  for (let i = 0; i < n; i++) {
    const [x, y, z] = position(mol, i);
    let best = -1, bestD = Infinity;
    for (let j = 0; j < m.atoms.length; j++) {
      if (used.has(j)) continue;
      const a = m.atoms[j];
      const d = (a.x - x) ** 2 + (a.y - y) ** 2 + (a.z - z) ** 2;
      if (d < bestD) {
        bestD = d;
        best = j;
      }
    }
    used.add(best);
    map.push(m.atoms[best].id);
  }
  return map;
}
