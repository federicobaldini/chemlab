/**
 * Geometric placement of new atoms around a center, following VSEPR: free
 * directions are chosen by maximizing the angular distance from existing bonds
 * and lone pairs (points on a sphere that repel each other).
 */
import { element, valenceElectrons } from './elements';
import { atomById, neighbors, type MoleculeModel } from './model';

export type Vec3 = [number, number, number];

const sub = (a: Vec3, b: Vec3): Vec3 => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
const add = (a: Vec3, b: Vec3): Vec3 => [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
const scale = (a: Vec3, s: number): Vec3 => [a[0] * s, a[1] * s, a[2] * s];
const dot = (a: Vec3, b: Vec3) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
const cross = (a: Vec3, b: Vec3): Vec3 => [
  a[1] * b[2] - a[2] * b[1],
  a[2] * b[0] - a[0] * b[2],
  a[0] * b[1] - a[1] * b[0],
];
const norm = (a: Vec3): Vec3 => {
  const l = Math.hypot(a[0], a[1], a[2]) || 1;
  return [a[0] / l, a[1] / l, a[2] / l];
};

function anyPerpendicular(v: Vec3): Vec3 {
  const t: Vec3 = Math.abs(v[0]) < 0.9 ? [1, 0, 0] : [0, 1, 0];
  return norm(cross(v, t));
}

function rotate(v: Vec3, axis: Vec3, angle: number): Vec3 {
  // Rodrigues
  const c = Math.cos(angle), s = Math.sin(angle);
  return add(add(scale(v, c), scale(cross(axis, v), s)), scale(axis, dot(axis, v) * (1 - c)));
}

/** Ideal bond length (Å) from covalent radii, corrected for bond order. */
export function idealBondLength(a: string, b: string, order = 1): number {
  const f = order === 3 ? 0.78 : order === 2 ? 0.87 : 1;
  return (element(a).covalentRadius + element(b).covalentRadius) * f;
}

/** Estimated lone pairs of a main-group atom. */
export function lonePairCount(m: MoleculeModel, atomId: number, extraBondOrder = 0): number {
  const atom = atomById(m, atomId);
  if (!atom || atom.symbol === 'H') return 0;
  const ve = valenceElectrons(element(atom.symbol));
  if (ve == null) return 0;
  const bo = neighbors(m, atomId).reduce((s, n) => s + n.bond.order, 0) + extraBondOrder;
  return Math.max(0, Math.floor((ve - atom.charge - bo) / 2));
}

/**
 * Computes `count` free unit directions around atom `centerId`, accounting for
 * existing bonds and for the lone pairs that will remain after the addition.
 */
export function freeDirections(
  m: MoleculeModel,
  centerId: number,
  count: number,
  newBondOrder = 1,
): Vec3[] {
  const center = atomById(m, centerId)!;
  const c: Vec3 = [center.x, center.y, center.z];
  const nbs = neighbors(m, centerId);
  const fixedDirs = nbs.map((n) => norm(sub([n.atom.x, n.atom.y, n.atom.z], c)));
  const lp = lonePairCount(m, centerId, newBondOrder * count);
  const hasMultiple = nbs.some((n) => n.bond.order > 1) || newBondOrder > 1;
  const nbOrders = nbs.map((n) => n.bond.order);

  // Canonical cases with exact geometry
  const steric = nbs.length + count + lp;
  if (fixedDirs.length === 0) {
    return idealSet(steric).slice(lp, lp + count);
  }

  if (fixedDirs.length === 1 && count + lp <= 3) {
    const u = fixedDirs[0];
    const theta = idealAngle(steric, lp, hasMultiple || nbOrders[0] > 1);
    // Reference plane: use a neighbor of the neighbor to get a trans (zig-zag) conformation.
    const nb = nbs[0].atom;
    const nb2 = neighbors(m, nb.id).find((n) => n.atom.id !== centerId);
    let perp: Vec3;
    if (nb2) {
      const w = sub([nb2.atom.x, nb2.atom.y, nb2.atom.z], [nb.x, nb.y, nb.z]);
      perp = cross(u, w);
      if (Math.hypot(...perp) < 1e-6) perp = anyPerpendicular(u);
      else perp = norm(perp);
    } else {
      perp = anyPerpendicular(u);
    }
    const first = rotate(u, perp, theta);
    const out: Vec3[] = [first];
    const total = count + lp;
    // The others are spread around the u axis
    for (let k = 1; k < total; k++) out.push(rotate(first, u, (2 * Math.PI * k) / total));
    // Lone pairs take the last positions
    return out.slice(0, count);
  }

  // General case: relax points on a sphere
  const free: Vec3[] = [];
  const total = count + lp;
  let seed: Vec3 = scale(fixedDirs.reduce((s, d) => add(s, d), [0, 0, 0] as Vec3), -1);
  if (Math.hypot(...seed) < 1e-3) seed = anyPerpendicular(fixedDirs[0]);
  seed = norm(seed);
  const perp = anyPerpendicular(seed);
  for (let k = 0; k < total; k++) {
    const tilt = total > 1 ? 0.6 : 0;
    free.push(norm(rotate(rotate(seed, perp, tilt), seed, (2 * Math.PI * k) / total)));
  }
  for (let it = 0; it < 300; it++) {
    for (let a = 0; a < free.length; a++) {
      let f: Vec3 = [0, 0, 0];
      const others = [...fixedDirs, ...free.filter((_, b) => b !== a)];
      for (const o of others) {
        const d = sub(free[a], o);
        const r = Math.max(Math.hypot(...d), 1e-3);
        f = add(f, scale(d, 1 / (r * r * r)));
      }
      free[a] = norm(add(free[a], scale(f, 0.05)));
    }
  }
  // Bulkier lone pairs are left in the positions farthest from the bonds
  return free.slice(0, count);
}

function idealAngle(steric: number, lp: number, multiple: boolean): number {
  if (steric <= 2) return Math.PI;
  if (steric === 3 || (multiple && steric <= 3)) return (120 * Math.PI) / 180;
  if (steric === 4) return ((109.47 - 2.5 * lp) * Math.PI) / 180;
  return (90 * Math.PI) / 180;
}

/** Ideal directions of a coordination polyhedron (lone pairs take the first slots). */
function idealSet(steric: number): Vec3[] {
  const t = Math.acos(-1 / 3);
  switch (steric) {
    case 0:
    case 1:
      return [[1, 0, 0]];
    case 2:
      return [[1, 0, 0], [-1, 0, 0]];
    case 3:
      return [0, 1, 2].map((k) => [Math.cos((2 * Math.PI * k) / 3), Math.sin((2 * Math.PI * k) / 3), 0] as Vec3);
    case 4:
      return [
        [0, 0, 1],
        ...[0, 1, 2].map(
          (k) => [Math.sin(t) * Math.cos((2 * Math.PI * k) / 3), Math.sin(t) * Math.sin((2 * Math.PI * k) / 3), Math.cos(t)] as Vec3,
        ),
      ];
    case 5:
      // trigonal bipyramid: lone pairs in equatorial positions
      return [
        ...[0, 1, 2].map((k) => [Math.cos((2 * Math.PI * k) / 3), Math.sin((2 * Math.PI * k) / 3), 0] as Vec3),
        [0, 0, 1],
        [0, 0, -1],
      ];
    case 6:
      // octahedron: lone pairs trans to each other
      return [[0, 0, 1], [0, 0, -1], [1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0]];
    default: {
      // Fibonacci spiral for high coordination numbers
      const out: Vec3[] = [];
      for (let k = 0; k < steric; k++) {
        const y = 1 - (2 * (k + 0.5)) / steric;
        const r = Math.sqrt(1 - y * y);
        const phi = k * Math.PI * (3 - Math.sqrt(5));
        out.push([Math.cos(phi) * r, y, Math.sin(phi) * r]);
      }
      return out;
    }
  }
}

/** Ideal position for a new atom bonded to `centerId`. */
export function placeNewAtom(m: MoleculeModel, centerId: number, symbol: string, order = 1): Vec3 {
  const center = atomById(m, centerId)!;
  const dir = freeDirections(m, centerId, 1, order)[0];
  const len = idealBondLength(center.symbol, symbol, order);
  return [center.x + dir[0] * len, center.y + dir[1] * len, center.z + dir[2] * len];
}
