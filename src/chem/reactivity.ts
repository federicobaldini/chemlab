/**
 * "Bond on contact": a deliberately simple reactivity model for the sandbox. Force fields
 * cannot make or break bonds, so this rule adds a bond when two atoms that *can* bond
 * are brought within bonding distance:
 *
 *  - radical + radical: two atoms that both have an open valence (e.g. 2 CH3· → ethane,
 *    H· + Cl· → HCl). Barrierless in reality too.
 *  - proton + lone pair: a bare H⁺ and a neutral or negative N/O/S/P with a lone pair form
 *    a dative bond and the positive charge moves to the donor (H2O + H⁺ → H3O⁺,
 *    NH3 + H⁺ → NH4⁺, OH⁻ + H⁺ → H2O).
 *
 * Only atoms of *different* molecules react (bonds inside a molecule are drawn by the
 * user), and saturated molecules never react, which is what happens for real at room
 * temperature without a catalyst. This is not a reaction simulation: there are no barriers, no
 * transition states and no bond breaking.
 */
import { idealBondLength, lonePairCount } from './geometry';
import { addBond, fragmentOf, neighbors, type MoleculeModel } from './model';

export const RADICAL = 1;
export const PROTON = 2;
export const DONOR = 4;

/** Contact distance as a multiple of the ideal bond length. */
export const CONTACT_REACH = { radical: 1.35, proton: 1.35 };

const DONOR_ELEMENTS = new Set(['N', 'O', 'S', 'P']);

/**
 * Reactivity flags by atom id. `openValence` holds the open valences (implicit hydrogens
 * as computed by RDKit) of each atom.
 */
export function reactiveFlags(m: MoleculeModel, openValence: Map<number, number>): Map<number, number> {
  const flags = new Map<number, number>();
  for (const a of m.atoms) {
    let f = 0;
    if ((openValence.get(a.id) ?? 0) > 0) f |= RADICAL;
    const nb = neighbors(m, a.id).length;
    if (a.symbol === 'H' && a.charge === 1 && nb === 0) f |= PROTON;
    if (DONOR_ELEMENTS.has(a.symbol) && a.charge <= 0 && lonePairCount(m, a.id) > 0) f |= DONOR;
    if (f) flags.set(a.id, f);
  }
  return flags;
}

/** The kind of bond two atoms would form on contact, if any. */
function pairKind(fa: number, fb: number): 'radical' | 'proton' | null {
  if (fa & RADICAL && fb & RADICAL) return 'radical';
  if ((fa & PROTON && fb & DONOR) || (fa & DONOR && fb & PROTON)) return 'proton';
  return null;
}

/** Fragment (molecule) index of every atom id. */
function fragments(m: MoleculeModel): Map<number, number> {
  const out = new Map<number, number>();
  let k = 0;
  for (const a of m.atoms) {
    if (out.has(a.id)) continue;
    for (const id of fragmentOf(m, a.id)) out.set(id, k);
    k++;
  }
  return out;
}

export interface ReactivePair {
  a: number;
  b: number;
  kind: 'radical' | 'proton';
}

/**
 * Every pair of atoms, in different molecules, that would bond on contact. The force field
 * uses them to drop the van der Waals repulsion and add a Morse attraction between them.
 */
export function reactivePairs(m: MoleculeModel, flags: Map<number, number>): ReactivePair[] {
  const frag = fragments(m);
  const reactive = m.atoms.filter((a) => flags.has(a.id));
  const out: ReactivePair[] = [];
  for (let x = 0; x < reactive.length; x++) {
    for (let y = x + 1; y < reactive.length; y++) {
      const A = reactive[x], B = reactive[y];
      if (frag.get(A.id) === frag.get(B.id)) continue;
      const kind = pairKind(flags.get(A.id)!, flags.get(B.id)!);
      if (kind) out.push({ a: A.id, b: B.id, kind });
    }
  }
  return out;
}

/** Ids of bare protons (no van der Waals interactions at all). */
export function protonIds(m: MoleculeModel, flags: Map<number, number>): number[] {
  return m.atoms.filter((a) => (flags.get(a.id) ?? 0) & PROTON).map((a) => a.id);
}

export interface Contact {
  a: number;
  b: number;
  kind: 'radical' | 'proton';
  distance: number;
}

/**
 * Finds the closest pair of atoms that would bond on contact, if any. `reach` scales the
 * contact distance (multiple of the ideal bond length).
 */
export function findContact(
  m: MoleculeModel,
  flags: Map<number, number>,
  reach: { radical: number; proton: number } = CONTACT_REACH,
): Contact | null {
  const byId = new Map(m.atoms.map((a) => [a.id, a]));
  let best: Contact | null = null;
  for (const { a, b, kind } of reactivePairs(m, flags)) {
    const A = byId.get(a)!, B = byId.get(b)!;
    const d = Math.hypot(A.x - B.x, A.y - B.y, A.z - B.z);
    const limit = (kind === 'radical' ? reach.radical : reach.proton) * idealBondLength(A.symbol, B.symbol);
    if (d < limit && (!best || d < best.distance)) best = { a, b, kind, distance: d };
  }
  return best;
}

/** Applies a contact: adds the bond and, for a proton, moves the charge to the donor. */
export function applyContact(m: MoleculeModel, c: Contact, openValence: Map<number, number>): void {
  addBond(m, c.a, c.b, 1);
  if (c.kind === 'radical') {
    for (const id of [c.a, c.b]) openValence.set(id, Math.max(0, (openValence.get(id) ?? 0) - 1));
    return;
  }
  const A = m.atoms.find((a) => a.id === c.a)!, B = m.atoms.find((a) => a.id === c.b)!;
  const [proton, donor] = A.symbol === 'H' && A.charge === 1 && neighbors(m, A.id).length === 1 ? [A, B] : [B, A];
  proton.charge = 0;
  donor.charge += 1;
}
