/**
 * Bond perception from 3D coordinates:
 *  1. connectivity: two atoms are bonded when their distance is below the sum of their
 *     covalent radii plus a tolerance (the criterion used by Open Babel and Jmol);
 *  2. bond orders: open valences are paired up greedily along the new bonds, so that
 *     e.g. benzene gets alternating double bonds and CO2 two double bonds.
 */
import { element, elementByZ } from './elements';
import { addBond, type Bond, type BondOrder, type MoleculeModel } from './model';

export interface DetectOptions {
  /** Added to the sum of covalent radii (Å). */
  tolerance?: number;
  /** Pairs closer than this (Å) are treated as overlapping, not bonded. */
  minDistance?: number;
}

/** Maximum number of neighbors used to avoid over-bonding crowded atoms. */
function maxNeighbors(symbol: string): number {
  switch (symbol) {
    case 'H':
    case 'F':
      return 1;
    case 'O':
      return 2;
    case 'B':
    case 'C':
    case 'N':
      return 4;
    case 'He':
    case 'Ne':
    case 'Ar':
      return 0;
    default:
      return 12;
  }
}

/**
 * Adds a single bond between every pair of atoms within bonding distance. Existing
 * bonds are kept. Returns the new bonds.
 */
export function detectBonds(m: MoleculeModel, opts: DetectOptions = {}): Bond[] {
  const tol = opts.tolerance ?? 0.4;
  const minD = opts.minDistance ?? 0.4;
  const atoms = m.atoms;
  const radius = atoms.map((a) => element(a.symbol).covalentRadius);
  const maxR = Math.max(0, ...radius);
  const cell = 2 * maxR + tol || 1;
  const grid = new Map<string, number[]>();
  const keyOf = (x: number, y: number, z: number) => `${Math.floor(x / cell)},${Math.floor(y / cell)},${Math.floor(z / cell)}`;
  atoms.forEach((a, i) => {
    const k = keyOf(a.x, a.y, a.z);
    (grid.get(k) ?? grid.set(k, []).get(k)!).push(i);
  });

  const degree = new Map<number, number>();
  for (const b of m.bonds) {
    degree.set(b.a, (degree.get(b.a) ?? 0) + 1);
    degree.set(b.b, (degree.get(b.b) ?? 0) + 1);
  }
  const bonded = new Set(m.bonds.map((b) => (b.a < b.b ? `${b.a}-${b.b}` : `${b.b}-${b.a}`)));

  // Candidate pairs, best (relatively shortest) first
  const candidates: { i: number; j: number; score: number }[] = [];
  atoms.forEach((a, i) => {
    const cx = Math.floor(a.x / cell), cy = Math.floor(a.y / cell), cz = Math.floor(a.z / cell);
    for (let dx = -1; dx <= 1; dx++)
      for (let dy = -1; dy <= 1; dy++)
        for (let dz = -1; dz <= 1; dz++) {
          for (const j of grid.get(`${cx + dx},${cy + dy},${cz + dz}`) ?? []) {
            if (j <= i) continue;
            const b = atoms[j];
            const d = Math.hypot(a.x - b.x, a.y - b.y, a.z - b.z);
            const limit = radius[i] + radius[j] + tol;
            if (d < minD || d > limit) continue;
            candidates.push({ i, j, score: d / (radius[i] + radius[j]) });
          }
        }
  });
  candidates.sort((p, q) => p.score - q.score);

  const added: Bond[] = [];
  for (const { i, j } of candidates) {
    const a = atoms[i], b = atoms[j];
    const key = a.id < b.id ? `${a.id}-${b.id}` : `${b.id}-${a.id}`;
    if (bonded.has(key)) continue;
    if ((degree.get(a.id) ?? 0) >= maxNeighbors(a.symbol)) continue;
    if ((degree.get(b.id) ?? 0) >= maxNeighbors(b.symbol)) continue;
    const bond = addBond(m, a.id, b.id, 1);
    if (!bond) continue;
    bonded.add(key);
    degree.set(a.id, (degree.get(a.id) ?? 0) + 1);
    degree.set(b.id, (degree.get(b.id) ?? 0) + 1);
    added.push(bond);
  }
  return added;
}

/** Common valences of main-group elements, by symbol (charge 0). */
const VALENCES: Record<string, number[]> = {
  H: [1], B: [3], C: [4], N: [3], O: [2], F: [1],
  Si: [4], P: [3, 5], S: [2, 4, 6], Cl: [1, 3, 5, 7],
  Ge: [4], As: [3, 5], Se: [2, 4, 6], Br: [1, 3, 5], Te: [2, 4, 6], I: [1, 3, 5, 7],
};

function allowedValences(symbol: string, charge: number): number[] {
  const base = VALENCES[symbol];
  if (!base) return [];
  if (!charge) return base;
  // Isoelectronic shift: N+ behaves like C (4), O+ like N (3), O- like F (1), C- like N (3), B- like C (4)
  const group = { B: 13, C: 14, N: 15, O: 16, F: 17, P: 15, S: 16, As: 15, Se: 16 }[symbol];
  if (!group) return base;
  const electrons = group - 10 - charge;
  const v = electrons <= 4 ? electrons : 8 - electrons;
  return v > 0 ? [v] : [];
}

/**
 * Raises bond orders so that atoms reach a standard valence. Only bonds in `scope`
 * (default: all bonds) can change, and only atoms whose element has known valences
 * take part. Returns the number of bonds whose order changed.
 */
export function assignBondOrders(m: MoleculeModel, scope?: Set<number>): number {
  const byId = new Map(m.atoms.map((a) => [a.id, a]));
  const bondsOf = new Map<number, Bond[]>();
  for (const b of m.bonds) {
    (bondsOf.get(b.a) ?? bondsOf.set(b.a, []).get(b.a)!).push(b);
    (bondsOf.get(b.b) ?? bondsOf.set(b.b, []).get(b.b)!).push(b);
  }
  const used = (id: number) => (bondsOf.get(id) ?? []).reduce((s, b) => s + b.order, 0);
  const valenceLevel = new Map<number, number>();
  const target = (id: number) => {
    const a = byId.get(id)!;
    const vals = allowedValences(a.symbol, a.charge);
    if (!vals.length) return used(id);
    const cur = used(id);
    const fitting = vals.filter((v) => v >= cur);
    const level = Math.min(valenceLevel.get(id) ?? 0, fitting.length - 1);
    return fitting.length ? fitting[Math.max(0, level)] : cur;
  };
  const length = (b: Bond) => {
    const A = byId.get(b.a)!, B = byId.get(b.b)!;
    const d = Math.hypot(A.x - B.x, A.y - B.y, A.z - B.z);
    return d / (element(A.symbol).covalentRadius + element(B.symbol).covalentRadius);
  };
  const original = new Map(m.bonds.map((b) => [b.id, b.order]));
  const inScope = (b: Bond) => !scope || scope.has(b.id);

  const pair = () => {
    for (;;) {
      const deficit = new Map<number, number>();
      for (const a of m.atoms) deficit.set(a.id, target(a.id) - used(a.id));
      const open = m.bonds.filter((b) => inScope(b) && b.order < 3 && deficit.get(b.a)! > 0 && deficit.get(b.b)! > 0);
      if (!open.length) return deficit;
      const options = new Map<number, number>();
      for (const b of open) {
        options.set(b.a, (options.get(b.a) ?? 0) + 1);
        options.set(b.b, (options.get(b.b) ?? 0) + 1);
      }
      // Most constrained atoms first, then the relatively shortest bond
      open.sort((p, q) => {
        const cp = Math.min(options.get(p.a)!, options.get(p.b)!);
        const cq = Math.min(options.get(q.a)!, options.get(q.b)!);
        return cp - cq || length(p) - length(q);
      });
      open[0].order = (open[0].order + 1) as BondOrder;
    }
  };

  // Hypervalent atoms (S, P, halogens…) move to the next valence level when a neighbor
  // still has an open valence (e.g. the S in a sulfone needs valence 6, not 4).
  for (let round = 0; round < 4; round++) {
    const deficit = pair();
    let bumped = false;
    for (const a of m.atoms) {
      if ((deficit.get(a.id) ?? 0) > 0) {
        for (const b of bondsOf.get(a.id) ?? []) {
          const other = b.a === a.id ? b.b : b.a;
          const vals = allowedValences(byId.get(other)!.symbol, byId.get(other)!.charge);
          if (vals.length > 1 && inScope(b) && (valenceLevel.get(other) ?? 0) < vals.length - 1) {
            valenceLevel.set(other, (valenceLevel.get(other) ?? 0) + 1);
            bumped = true;
          }
        }
      }
    }
    if (!bumped) break;
  }
  return m.bonds.filter((b) => original.get(b.id) !== b.order).length;
}

/** Full perception: connectivity, then bond orders on the newly created bonds. */
export function perceiveBonds(m: MoleculeModel, opts: DetectOptions = {}): { added: number; promoted: number } {
  const added = detectBonds(m, opts);
  const promoted = assignBondOrders(m, new Set(added.map((b) => b.id)));
  return { added: added.length, promoted };
}

/** Parses an XYZ file (atom count, comment line, then "symbol x y z" lines). */
export function parseXYZ(text: string): { symbol: string; x: number; y: number; z: number }[] {
  const lines = text.split(/\r?\n/);
  const n = parseInt(lines[0], 10);
  if (!Number.isFinite(n) || n <= 0) throw new Error('XYZ: the first line must be the atom count');
  const out: { symbol: string; x: number; y: number; z: number }[] = [];
  for (let i = 2; i < lines.length && out.length < n; i++) {
    const parts = lines[i].trim().split(/\s+/);
    if (parts.length < 4) continue;
    let sym = parts[0];
    if (/^\d+$/.test(sym)) sym = elementByZ(Number(sym)).symbol;
    sym = sym.replace(/[^A-Za-z]/g, '');
    sym = sym.charAt(0).toUpperCase() + sym.slice(1).toLowerCase();
    element(sym); // throws on unknown symbols
    const [x, y, z] = parts.slice(1, 4).map(Number);
    if (![x, y, z].every(Number.isFinite)) throw new Error(`XYZ: invalid coordinates on line ${i + 1}`);
    out.push({ symbol: sym, x, y, z });
  }
  if (out.length !== n) throw new Error(`XYZ: expected ${n} atoms, found ${out.length}`);
  return out;
}

