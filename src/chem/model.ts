/**
 * Molecule model used by the editor: a graph of atoms (with 3D coordinates in Å)
 * and bonds. Ids are stable while editing; array indices are only used when
 * exchanging data with RDKit/OpenChemLib.
 */

export interface Atom {
  id: number;
  symbol: string;
  x: number;
  y: number;
  z: number;
  charge: number;
}

export type BondOrder = 1 | 2 | 3;

export interface Bond {
  id: number;
  a: number; // atom id
  b: number; // atom id
  order: BondOrder;
}

export interface MoleculeModel {
  atoms: Atom[];
  bonds: Bond[];
  nextId: number;
}

export function emptyModel(): MoleculeModel {
  return { atoms: [], bonds: [], nextId: 1 };
}

export function cloneModel(m: MoleculeModel): MoleculeModel {
  return {
    atoms: m.atoms.map((a) => ({ ...a })),
    bonds: m.bonds.map((b) => ({ ...b })),
    nextId: m.nextId,
  };
}

export function addAtom(
  m: MoleculeModel,
  symbol: string,
  pos: { x: number; y: number; z: number },
  charge = 0,
): Atom {
  const atom: Atom = { id: m.nextId++, symbol, x: pos.x, y: pos.y, z: pos.z, charge };
  m.atoms.push(atom);
  return atom;
}

export function findBond(m: MoleculeModel, a: number, b: number): Bond | undefined {
  return m.bonds.find((bd) => (bd.a === a && bd.b === b) || (bd.a === b && bd.b === a));
}

export function addBond(m: MoleculeModel, a: number, b: number, order: BondOrder = 1): Bond | null {
  if (a === b) return null;
  const existing = findBond(m, a, b);
  if (existing) return existing;
  const bond: Bond = { id: m.nextId++, a, b, order };
  m.bonds.push(bond);
  return bond;
}

export function removeAtom(m: MoleculeModel, id: number): void {
  m.atoms = m.atoms.filter((a) => a.id !== id);
  m.bonds = m.bonds.filter((b) => b.a !== id && b.b !== id);
}

export function removeBond(m: MoleculeModel, id: number): void {
  m.bonds = m.bonds.filter((b) => b.id !== id);
}

export function neighbors(m: MoleculeModel, id: number): { atom: Atom; bond: Bond }[] {
  const out: { atom: Atom; bond: Bond }[] = [];
  for (const b of m.bonds) {
    const other = b.a === id ? b.b : b.b === id ? b.a : null;
    if (other == null) continue;
    const atom = m.atoms.find((a) => a.id === other);
    if (atom) out.push({ atom, bond: b });
  }
  return out;
}

export function atomById(m: MoleculeModel, id: number): Atom | undefined {
  return m.atoms.find((a) => a.id === id);
}

/** Map of id → index in the atoms array. */
export function indexMap(m: MoleculeModel): Map<number, number> {
  return new Map(m.atoms.map((a, i) => [a.id, i]));
}

/** Atom ids belonging to the same connected fragment as `id`. */
export function fragmentOf(m: MoleculeModel, id: number): Set<number> {
  const adj = new Map<number, number[]>();
  for (const b of m.bonds) {
    (adj.get(b.a) ?? adj.set(b.a, []).get(b.a)!).push(b.b);
    (adj.get(b.b) ?? adj.set(b.b, []).get(b.b)!).push(b.a);
  }
  const seen = new Set([id]);
  const stack = [id];
  while (stack.length) {
    const cur = stack.pop()!;
    for (const n of adj.get(cur) ?? []) {
      if (!seen.has(n)) {
        seen.add(n);
        stack.push(n);
      }
    }
  }
  return seen;
}

/** Centroid of the atoms. */
export function centroid(m: MoleculeModel): { x: number; y: number; z: number } {
  if (!m.atoms.length) return { x: 0, y: 0, z: 0 };
  let x = 0, y = 0, z = 0;
  for (const a of m.atoms) {
    x += a.x;
    y += a.y;
    z += a.z;
  }
  const n = m.atoms.length;
  return { x: x / n, y: y / n, z: z / n };
}

/** Appends a copy of `source` to `target` (new ids). Returns the ids of the added atoms. */
export function appendModel(target: MoleculeModel, source: MoleculeModel): number[] {
  const idMap = new Map<number, number>();
  const added: number[] = [];
  for (const a of source.atoms) {
    const id = target.nextId++;
    idMap.set(a.id, id);
    target.atoms.push({ ...a, id });
    added.push(id);
  }
  for (const b of source.bonds) {
    target.bonds.push({ id: target.nextId++, a: idMap.get(b.a)!, b: idMap.get(b.b)!, order: b.order });
  }
  return added;
}

/** A new model containing copies of both molecules. */
export function mergeModels(a: MoleculeModel, b: MoleculeModel): MoleculeModel {
  const m = cloneModel(a);
  appendModel(m, b);
  return m;
}

/**
 * Translates `source` (in place) so that it sits next to `target` along +x, `gap` Å from
 * the target's bounding box and centered on it in y and z.
 */
export function placeBeside(target: MoleculeModel, source: MoleculeModel, gap = 3): void {
  if (!target.atoms.length || !source.atoms.length) return;
  const maxX = Math.max(...target.atoms.map((a) => a.x));
  const minX = Math.min(...source.atoms.map((a) => a.x));
  const ct = centroid(target), cs = centroid(source);
  const dx = maxX + gap - minX, dy = ct.y - cs.y, dz = ct.z - cs.z;
  for (const a of source.atoms) {
    a.x += dx;
    a.y += dy;
    a.z += dz;
  }
}
