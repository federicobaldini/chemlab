/**
 * Simplified force field that works for every element, designed for real-time
 * interactive relaxation. It is NOT a parameterized force field (MMFF94 is used for
 * that): it reproduces bond lengths from covalent radii, angles from VSEPR,
 * planarity/hindered rotation of double bonds, and steric bulk.
 *
 * Terms:
 *  - bonds:       k_b (r - r0)²,             r0 = rcov_i + rcov_j corrected for bond order
 *  - angles:      k_θ (cos θ - cos θ0)²,     θ0 from VSEPR (steric number ≤ 4)
 *  - polyhedra:   for steric numbers 5-7 (e.g. SF4, XeF4, IF7) ligands are assigned to
 *                 the positions of an ideal polyhedron (trigonal bipyramid, octahedron,
 *                 pentagonal bipyramid) with lone pairs where VSEPR puts them;
 *                 target angles are the polyhedron angles
 *  - metals:      repulsion between ligand directions (points on a sphere) for
 *                 transition metals and centers with steric number > 7
 *  - torsions:    double bonds k (1 - cos 2φ); sp3-sp3 single bonds k (1 + cos 3φ)
 *  - steric:      harmonic repulsion between non-bonded atoms (beyond 1-3)
 */
import { element, valenceElectrons } from './elements';
import type { MoleculeModel } from './model';

const K_BOND = 350;
const K_ANGLE = 60;
const K_VSEPR = 40;
const K_TORSION_DOUBLE = 12;
const K_TORSION_SINGLE = 0.6;
const K_STERIC = 25;
const STERIC_SCALE = 0.72;

const ORDER_FACTOR = [1, 1, 0.87, 0.78];

export interface ForceFieldOptions {
  /** Atom count above which steric terms are skipped. */
  stericLimit?: number;
  /** Ids of aromatic bonds: treated as order 1.5 and planar. */
  aromaticBonds?: Set<number>;
}

const AROMATIC_FACTOR = 0.915;

type Vec3 = [number, number, number];

const S3 = Math.sqrt(3) / 2;
/** Ideal polyhedra: positions and the preferred order for lone pairs. */
const POLYHEDRA: Record<number, { slots: Vec3[]; lpOrder: number[] }> = {
  // trigonal bipyramid: lone pairs go equatorial
  5: { slots: [[1, 0, 0], [-0.5, S3, 0], [-0.5, -S3, 0], [0, 0, 1], [0, 0, -1]], lpOrder: [0, 1, 2, 3, 4] },
  // octahedron: the second lone pair goes trans to the first
  6: { slots: [[0, 0, 1], [0, 0, -1], [1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0]], lpOrder: [0, 1, 2, 3, 4, 5] },
  // pentagonal bipyramid: lone pairs go axial
  7: {
    slots: [
      [0, 0, 1],
      [0, 0, -1],
      ...[0, 1, 2, 3, 4].map((k) => [Math.cos((2 * Math.PI * k) / 5), Math.sin((2 * Math.PI * k) / 5), 0] as Vec3),
    ],
    lpOrder: [0, 1, 2, 3, 4, 5, 6],
  },
};

function vnorm(v: Vec3): Vec3 {
  const l = Math.hypot(v[0], v[1], v[2]) || 1;
  return [v[0] / l, v[1] / l, v[2] / l];
}
function vdot(a: Vec3, b: Vec3) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}
function vcross(a: Vec3, b: Vec3): Vec3 {
  return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
}
function frame(a: Vec3, b: Vec3): [Vec3, Vec3, Vec3] | null {
  const e1 = vnorm(a);
  const d = vdot(e1, b);
  const t: Vec3 = [b[0] - e1[0] * d, b[1] - e1[1] * d, b[2] - e1[2] * d];
  if (Math.hypot(...t) < 1e-4) return null;
  const e2 = vnorm(t);
  return [e1, e2, vcross(e1, e2)];
}

/**
 * Assigns each bond direction to a position of the ideal polyhedron (after the rigid
 * rotation that aligns them best). Returns the slot index for each ligand.
 */
export function assignToPolyhedron(dirs: Vec3[], slots: Vec3[]): number[] {
  let best: number[] = dirs.map((_, i) => i);
  let bestScore = Infinity;
  const n = dirs.length;
  if (n === 0) return [];
  // Reference pairs: ligand 0 with every other ligand, mapped onto every pair of slots
  const refs = n === 1 ? [[0, -1]] : dirs.slice(1).map((_, k) => [0, k + 1]);
  for (const [i, j] of refs) {
    for (let a = 0; a < slots.length; a++) {
      for (let b = 0; b < slots.length; b++) {
        if (a === b && j >= 0) continue;
        let R: ((v: Vec3) => Vec3) | null;
        if (j < 0) {
          // single ligand: any rotation that brings slot a onto its direction
          const ref: Vec3 = Math.abs(dirs[0][0]) < 0.9 ? [1, 0, 0] : [0, 1, 0];
          const sref: Vec3 = Math.abs(slots[a][0]) < 0.9 ? [1, 0, 0] : [0, 1, 0];
          const fd = frame(dirs[0], ref), fs = frame(slots[a], sref);
          R = fd && fs ? rotationFromFrames(fs, fd) : null;
        } else {
          const fd = frame(dirs[i], dirs[j]), fs = frame(slots[a], slots[b]);
          R = fd && fs ? rotationFromFrames(fs, fd) : null;
        }
        if (!R) continue;
        const rotated = slots.map(R);
        // greedy assignment of (ligand, slot) pairs by largest dot product
        const pairs: [number, number, number][] = [];
        for (let p = 0; p < n; p++) for (let q = 0; q < slots.length; q++) pairs.push([vdot(dirs[p], rotated[q]), p, q]);
        pairs.sort((x, y) => y[0] - x[0]);
        const map = new Array(n).fill(-1);
        const used = new Set<number>();
        let score = 0, assigned = 0;
        for (const [d, p, q] of pairs) {
          if (map[p] >= 0 || used.has(q)) continue;
          map[p] = q;
          used.add(q);
          score += 1 - d;
          if (++assigned === n) break;
        }
        if (score < bestScore) {
          bestScore = score;
          best = map;
        }
      }
    }
    if (n === 1) break;
  }
  return best;
}

function rotationFromFrames(from: [Vec3, Vec3, Vec3], to: [Vec3, Vec3, Vec3]): (v: Vec3) => Vec3 {
  // R = T · Fᵀ  (frame vectors as columns)
  return (v: Vec3) => {
    const c: Vec3 = [vdot(from[0], v), vdot(from[1], v), vdot(from[2], v)];
    return [
      to[0][0] * c[0] + to[1][0] * c[1] + to[2][0] * c[2],
      to[0][1] * c[0] + to[1][1] * c[1] + to[2][1] * c[2],
      to[0][2] * c[0] + to[1][2] * c[1] + to[2][2] * c[2],
    ];
  };
}

export class ForceField {
  readonly nAtoms: number;
  /** Number of particles (equal to the number of atoms). */
  readonly n: number;
  readonly ids: number[];
  private index: Map<number, number>;
  pos: Float64Array;
  private vel: Float64Array;
  private grad: Float64Array;
  private fixed: Uint8Array;

  private bonds: number[] = []; // i, j
  private bondR0: number[] = [];
  private angles: number[] = []; // i, j(center), k
  private angleCos0: number[] = [];
  /** Hypervalent centers (steric number 5-7) with their polyhedron. */
  private polyCenters: { c: number; ligands: number[]; slots: Vec3[] }[] = [];
  private polyAngles: number[] = [];
  private polyCos0: number[] = [];
  private repulsion: number[] = []; // i, c(center), k
  private torsions: number[] = []; // i, j, k, l
  private torsionN: number[] = [];
  private torsionK: number[] = [];
  private stericR: Float64Array;
  private excluded: Set<number>;
  private stericEnabled: boolean;

  // FIRE state
  private dt = 0.02;
  private alpha = 0.1;
  private nPositive = 0;

  constructor(model: MoleculeModel, opts: ForceFieldOptions = {}) {
    const atoms = model.atoms;
    this.nAtoms = this.n = atoms.length;
    this.ids = atoms.map((a) => a.id);
    const index = (this.index = new Map(atoms.map((a, i) => [a.id, i])));
    const aromatic = opts.aromaticBonds ?? new Set<number>();

    const adj: { j: number; order: number }[][] = atoms.map(() => []);
    for (const b of model.bonds) {
      const i = index.get(b.a), j = index.get(b.b);
      if (i == null || j == null) continue;
      adj[i].push({ j, order: b.order });
      adj[j].push({ j: i, order: b.order });
    }

    const els = atoms.map((a) => element(a.symbol));
    const lonePairs = atoms.map((a, i) => {
      const ve = valenceElectrons(els[i]);
      if (ve == null || a.symbol === 'H') return 0;
      const bo = adj[i].reduce((s, n) => s + n.order, 0);
      return Math.max(0, Math.floor((ve - a.charge - bo) / 2));
    });

    this.pos = new Float64Array(this.n * 3);
    this.vel = new Float64Array(this.n * 3);
    this.grad = new Float64Array(this.n * 3);
    this.fixed = new Uint8Array(this.n);
    atoms.forEach((a, i) => {
      this.pos[3 * i] = a.x;
      this.pos[3 * i + 1] = a.y;
      this.pos[3 * i + 2] = a.z;
    });

    // Bonds
    for (const b of model.bonds) {
      const i = index.get(b.a), j = index.get(b.b);
      if (i == null || j == null) continue;
      this.bonds.push(i, j);
      const f = aromatic.has(b.id) ? AROMATIC_FACTOR : ORDER_FACTOR[b.order];
      this.bondR0.push((els[i].covalentRadius + els[j].covalentRadius) * f);
    }

    // Angles
    atoms.forEach((_, j) => {
      const nb = adj[j];
      if (nb.length < 2) return;
      const lp = lonePairs[j];
      const steric = nb.length + lp;
      const isMainGroup = valenceElectrons(els[j]) != null;
      if (isMainGroup && steric <= 4) {
        let theta0: number;
        if (steric <= 2) theta0 = 180;
        else if (steric === 3) theta0 = lp > 0 ? 117 : 120;
        else theta0 = 109.47 - 2.5 * lp;
        const cos0 = Math.cos((theta0 * Math.PI) / 180);
        for (let a = 0; a < nb.length; a++) {
          for (let b = a + 1; b < nb.length; b++) {
            this.angles.push(nb[a].j, j, nb[b].j);
            this.angleCos0.push(cos0);
          }
        }
      } else if (isMainGroup && POLYHEDRA[steric]) {
        const poly = POLYHEDRA[steric];
        const lpSlots = new Set(poly.lpOrder.slice(0, lp));
        this.polyCenters.push({ c: j, ligands: nb.map((n) => n.j), slots: poly.slots.filter((_, k) => !lpSlots.has(k)) });
      } else {
        for (let a = 0; a < nb.length; a++) {
          for (let b = a + 1; b < nb.length; b++) this.repulsion.push(nb[a].j, j, nb[b].j);
        }
      }
    });
    this.reassignPolyhedra();

    // Torsions
    const isSp3 = (i: number) =>
      valenceElectrons(els[i]) != null && adj[i].every((n) => n.order === 1) && adj[i].length + lonePairs[i] === 4;
    for (const b of model.bonds) {
      const j = index.get(b.a), k = index.get(b.b);
      if (j == null || k == null) continue;
      let n = 0, kt = 0;
      if (b.order === 2 || aromatic.has(b.id)) {
        n = 2;
        kt = K_TORSION_DOUBLE;
      } else if (b.order === 1 && isSp3(j) && isSp3(k)) {
        n = 3;
        kt = K_TORSION_SINGLE;
      } else continue;
      for (const ni of adj[j]) {
        if (ni.j === k) continue;
        for (const nl of adj[k]) {
          if (nl.j === j || nl.j === ni.j) continue;
          this.torsions.push(ni.j, j, k, nl.j);
          this.torsionN.push(n);
          this.torsionK.push(kt / (adj[j].length - 1) / (adj[k].length - 1));
        }
      }
    }

    // Steric exclusions (1-2 and 1-3)
    this.excluded = new Set();
    const key = (a: number, b: number) => (a < b ? a * this.n + b : b * this.n + a);
    for (let i = 0; i < this.nAtoms; i++) {
      for (const a of adj[i]) {
        this.excluded.add(key(i, a.j));
        for (const b of adj[a.j]) if (b.j !== i) this.excluded.add(key(i, b.j));
      }
    }
    this.stericR = new Float64Array(this.nAtoms);
    els.forEach((e, i) => (this.stericR[i] = e.vdwRadius * STERIC_SCALE));
    this.stericEnabled = this.nAtoms <= (opts.stericLimit ?? 5000);
  }

  /**
   * Reassigns the ligands of hypervalent centers to the ideal polyhedron positions based
   * on the current geometry (assignments can change after large moves).
   */
  reassignPolyhedra(): void {
    this.polyAngles = [];
    this.polyCos0 = [];
    const p = this.pos;
    for (const { c, ligands, slots } of this.polyCenters) {
      const dirs = ligands.map((l) =>
        vnorm([p[3 * l] - p[3 * c], p[3 * l + 1] - p[3 * c + 1], p[3 * l + 2] - p[3 * c + 2]]),
      );
      const map = assignToPolyhedron(dirs, slots);
      for (let a = 0; a < ligands.length; a++) {
        for (let b = a + 1; b < ligands.length; b++) {
          this.polyAngles.push(ligands[a], c, ligands[b]);
          this.polyCos0.push(vdot(slots[map[a]], slots[map[b]]));
        }
      }
    }
  }

  setFixed(atomId: number, fixed: boolean): void {
    const i = this.index.get(atomId);
    if (i != null) this.fixed[i] = fixed ? 1 : 0;
  }

  setPosition(atomId: number, x: number, y: number, z: number): void {
    const i = this.index.get(atomId);
    if (i == null) return;
    this.pos[3 * i] = x;
    this.pos[3 * i + 1] = y;
    this.pos[3 * i + 2] = z;
  }

  /** Copies the atom positions back into the model. */
  writeBack(model: MoleculeModel): void {
    const index = new Map(this.ids.map((id, i) => [id, i]));
    for (const a of model.atoms) {
      const i = index.get(a.id);
      if (i == null) continue;
      a.x = this.pos[3 * i];
      a.y = this.pos[3 * i + 1];
      a.z = this.pos[3 * i + 2];
    }
  }

  /** Energy and gradient (into this.grad) at the current positions. */
  computeEnergy(withGradient = true): number {
    const p = this.pos;
    const g = this.grad;
    if (withGradient) g.fill(0);
    let E = 0;

    // Bonds
    for (let t = 0, nb = this.bondR0.length; t < nb; t++) {
      const i = this.bonds[2 * t], j = this.bonds[2 * t + 1];
      const dx = p[3 * i] - p[3 * j], dy = p[3 * i + 1] - p[3 * j + 1], dz = p[3 * i + 2] - p[3 * j + 2];
      const r = Math.hypot(dx, dy, dz) || 1e-9;
      const dr = r - this.bondR0[t];
      E += K_BOND * dr * dr;
      if (withGradient) {
        const f = (2 * K_BOND * dr) / r;
        g[3 * i] += f * dx; g[3 * i + 1] += f * dy; g[3 * i + 2] += f * dz;
        g[3 * j] -= f * dx; g[3 * j + 1] -= f * dy; g[3 * j + 2] -= f * dz;
      }
    }

    E += this.angleTerms(this.angles, this.angleCos0, withGradient);
    E += this.angleTerms(this.polyAngles, this.polyCos0, withGradient);

    // Metals: repulsion between ligand directions (points on the unit sphere),
    // E = k / |u_i - u_k|, with u = (p - c) / |p - c|
    for (let t = 0, nr = this.repulsion.length / 3; t < nr; t++) {
      const i = this.repulsion[3 * t], c = this.repulsion[3 * t + 1], k = this.repulsion[3 * t + 2];
      const ax = p[3 * i] - p[3 * c], ay = p[3 * i + 1] - p[3 * c + 1], az = p[3 * i + 2] - p[3 * c + 2];
      const bx = p[3 * k] - p[3 * c], by = p[3 * k + 1] - p[3 * c + 1], bz = p[3 * k + 2] - p[3 * c + 2];
      const ra = Math.hypot(ax, ay, az) || 1e-9, rb = Math.hypot(bx, by, bz) || 1e-9;
      const uix = ax / ra, uiy = ay / ra, uiz = az / ra;
      const ukx = bx / rb, uky = by / rb, ukz = bz / rb;
      const dx = uix - ukx, dy = uiy - uky, dz = uiz - ukz;
      const d = Math.max(Math.hypot(dx, dy, dz), 1e-3);
      const w = K_VSEPR;
      E += w / d;
      if (withGradient) {
        // dE/du_i = -w d⃗ / |d|³ ; dE/du_k = -dE/du_i
        const f = -w / (d * d * d);
        const gx = f * dx, gy = f * dy, gz = f * dz;
        // projection onto the tangent plane: dE/dp = (g - u (u·g)) / r
        const pi = gx * uix + gy * uiy + gz * uiz;
        const pk = -(gx * ukx + gy * uky + gz * ukz);
        const gix = (gx - uix * pi) / ra, giy = (gy - uiy * pi) / ra, giz = (gz - uiz * pi) / ra;
        const gkx = (-gx - ukx * pk) / rb, gky = (-gy - uky * pk) / rb, gkz = (-gz - ukz * pk) / rb;
        g[3 * i] += gix; g[3 * i + 1] += giy; g[3 * i + 2] += giz;
        g[3 * k] += gkx; g[3 * k + 1] += gky; g[3 * k + 2] += gkz;
        g[3 * c] -= gix + gkx; g[3 * c + 1] -= giy + gky; g[3 * c + 2] -= giz + gkz;
      }
    }

    // Torsions
    for (let t = 0, nt = this.torsionK.length; t < nt; t++) {
      E += this.torsion(t, withGradient);
    }

    if (this.stericEnabled) E += this.steric(withGradient);
    return E;
  }

  private angleTerms(list: number[], cos0: number[], withGradient: boolean): number {
    const p = this.pos, g = this.grad;
    let E = 0;
    for (let t = 0, na = cos0.length; t < na; t++) {
      const i = list[3 * t], j = list[3 * t + 1], k = list[3 * t + 2];
      const ax = p[3 * i] - p[3 * j], ay = p[3 * i + 1] - p[3 * j + 1], az = p[3 * i + 2] - p[3 * j + 2];
      const bx = p[3 * k] - p[3 * j], by = p[3 * k + 1] - p[3 * j + 1], bz = p[3 * k + 2] - p[3 * j + 2];
      const ra = Math.hypot(ax, ay, az) || 1e-9, rb = Math.hypot(bx, by, bz) || 1e-9;
      const c = (ax * bx + ay * by + az * bz) / (ra * rb);
      const d = c - cos0[t];
      E += K_ANGLE * d * d;
      if (withGradient) {
        const f = 2 * K_ANGLE * d;
        // dc/da = b/(ra rb) - c a/ra²
        const gix = f * (bx / (ra * rb) - (c * ax) / (ra * ra));
        const giy = f * (by / (ra * rb) - (c * ay) / (ra * ra));
        const giz = f * (bz / (ra * rb) - (c * az) / (ra * ra));
        const gkx = f * (ax / (ra * rb) - (c * bx) / (rb * rb));
        const gky = f * (ay / (ra * rb) - (c * by) / (rb * rb));
        const gkz = f * (az / (ra * rb) - (c * bz) / (rb * rb));
        g[3 * i] += gix; g[3 * i + 1] += giy; g[3 * i + 2] += giz;
        g[3 * k] += gkx; g[3 * k + 1] += gky; g[3 * k + 2] += gkz;
        g[3 * j] -= gix + gkx; g[3 * j + 1] -= giy + gky; g[3 * j + 2] -= giz + gkz;
      }
    }
    return E;
  }

  private torsion(t: number, withGradient: boolean): number {
    const p = this.pos, g = this.grad;
    const i = this.torsions[4 * t], j = this.torsions[4 * t + 1], k = this.torsions[4 * t + 2], l = this.torsions[4 * t + 3];
    // Blondel & Karplus formulation (J. Comput. Chem. 1996)
    const Fx = p[3 * i] - p[3 * j], Fy = p[3 * i + 1] - p[3 * j + 1], Fz = p[3 * i + 2] - p[3 * j + 2];
    const Gx = p[3 * j] - p[3 * k], Gy = p[3 * j + 1] - p[3 * k + 1], Gz = p[3 * j + 2] - p[3 * k + 2];
    const Hx = p[3 * l] - p[3 * k], Hy = p[3 * l + 1] - p[3 * k + 1], Hz = p[3 * l + 2] - p[3 * k + 2];
    const Ax = Fy * Gz - Fz * Gy, Ay = Fz * Gx - Fx * Gz, Az = Fx * Gy - Fy * Gx;
    const Bx = Hy * Gz - Hz * Gy, By = Hz * Gx - Hx * Gz, Bz = Hx * Gy - Hy * Gx;
    const A2 = Ax * Ax + Ay * Ay + Az * Az, B2 = Bx * Bx + By * By + Bz * Bz;
    const Gn = Math.hypot(Gx, Gy, Gz);
    if (A2 < 1e-8 || B2 < 1e-8 || Gn < 1e-8) return 0;
    const cosPhi = (Ax * Bx + Ay * By + Az * Bz) / Math.sqrt(A2 * B2);
    const BAx = By * Az - Bz * Ay, BAy = Bz * Ax - Bx * Az, BAz = Bx * Ay - By * Ax;
    const sinPhi = (BAx * Gx + BAy * Gy + BAz * Gz) / (Gn * Math.sqrt(A2 * B2));
    const phi = Math.atan2(sinPhi, cosPhi);
    const n = this.torsionN[t], kt = this.torsionK[t];
    let E: number, dE: number;
    if (n === 2) {
      E = kt * (1 - Math.cos(2 * phi));
      dE = 2 * kt * Math.sin(2 * phi);
    } else {
      E = kt * (1 + Math.cos(3 * phi));
      dE = -3 * kt * Math.sin(3 * phi);
    }
    if (withGradient) {
      const FG = Fx * Gx + Fy * Gy + Fz * Gz, HG = Hx * Gx + Hy * Gy + Hz * Gz;
      const a = -Gn / A2, d = Gn / B2;
      const b = FG / (A2 * Gn), c = HG / (B2 * Gn);
      // dφ/dri = a·A ; dφ/drl = d·B
      // dφ/drj = -a·A + b·A - c·B ; dφ/drk = -d·B - b·A + c·B
      const add = (idx: number, x: number, y: number, z: number) => {
        g[3 * idx] += dE * x; g[3 * idx + 1] += dE * y; g[3 * idx + 2] += dE * z;
      };
      add(i, a * Ax, a * Ay, a * Az);
      add(l, d * Bx, d * By, d * Bz);
      add(j, (-a + b) * Ax - c * Bx, (-a + b) * Ay - c * By, (-a + b) * Az - c * Bz);
      add(k, (-d + c) * Bx - b * Ax, (-d + c) * By - b * Ay, (-d + c) * Bz - b * Az);
    }
    return E;
  }

  private steric(withGradient: boolean): number {
    const p = this.pos, g = this.grad, R = this.stericR;
    const n = this.nAtoms;
    let maxR = 0;
    for (let i = 0; i < n; i++) maxR = Math.max(maxR, R[i]);
    const cell = 2 * maxR || 1;
    const grid = new Map<string, number[]>();
    const cellOf = (i: number) =>
      [Math.floor(p[3 * i] / cell), Math.floor(p[3 * i + 1] / cell), Math.floor(p[3 * i + 2] / cell)];
    for (let i = 0; i < n; i++) {
      const [cx, cy, cz] = cellOf(i);
      const key = `${cx},${cy},${cz}`;
      (grid.get(key) ?? grid.set(key, []).get(key)!).push(i);
    }
    let E = 0;
    for (let i = 0; i < n; i++) {
      const [cx, cy, cz] = cellOf(i);
      for (let ox = -1; ox <= 1; ox++)
        for (let oy = -1; oy <= 1; oy++)
          for (let oz = -1; oz <= 1; oz++) {
            const list = grid.get(`${cx + ox},${cy + oy},${cz + oz}`);
            if (!list) continue;
            for (const j of list) {
              if (j <= i) continue;
              if (this.excluded.has(i * this.n + j)) continue;
              const s = R[i] + R[j];
              const dx = p[3 * i] - p[3 * j], dy = p[3 * i + 1] - p[3 * j + 1], dz = p[3 * i + 2] - p[3 * j + 2];
              const r2 = dx * dx + dy * dy + dz * dz;
              if (r2 >= s * s) continue;
              const r = Math.sqrt(r2) || 1e-6;
              const d = s - r;
              E += K_STERIC * d * d;
              if (withGradient) {
                const f = (-2 * K_STERIC * d) / r;
                g[3 * i] += f * dx; g[3 * i + 1] += f * dy; g[3 * i + 2] += f * dz;
                g[3 * j] -= f * dx; g[3 * j + 1] -= f * dy; g[3 * j + 2] -= f * dz;
              }
            }
          }
    }
    return E;
  }

  /** Resets the minimizer "memory" (call after changing the geometry from outside). */
  resetDynamics(): void {
    this.vel.fill(0);
    this.dt = 0.02;
    this.alpha = 0.1;
    this.nPositive = 0;
  }

  /**
   * FIRE minimization (Bitzek et al., PRL 2006). Returns the final energy and the
   * largest gradient component.
   */
  minimize(maxSteps = 200, gradTol = 0.05): { energy: number; maxGrad: number; steps: number } {
    const DT_MAX = 0.08, F_INC = 1.1, F_DEC = 0.5, ALPHA0 = 0.1, F_ALPHA = 0.99, N_MIN = 5, MAX_MOVE = 0.15;
    const p = this.pos, v = this.vel, g = this.grad, n = this.n;
    let E = 0, maxGrad = 0, step = 0;
    for (; step < maxSteps; step++) {
      E = this.computeEnergy(true);
      for (let i = 0; i < n; i++) if (this.fixed[i]) g[3 * i] = g[3 * i + 1] = g[3 * i + 2] = 0;
      maxGrad = 0;
      let P = 0, vn = 0, fn = 0;
      for (let q = 0; q < 3 * n; q++) {
        const f = -g[q];
        maxGrad = Math.max(maxGrad, Math.abs(f));
        P += f * v[q];
        vn += v[q] * v[q];
        fn += f * f;
      }
      if (maxGrad < gradTol) break;
      vn = Math.sqrt(vn);
      fn = Math.sqrt(fn) || 1;
      for (let q = 0; q < 3 * n; q++) v[q] = (1 - this.alpha) * v[q] + (this.alpha * vn * -g[q]) / fn;
      if (P > 0) {
        if (++this.nPositive > N_MIN) {
          this.dt = Math.min(this.dt * F_INC, DT_MAX);
          this.alpha *= F_ALPHA;
        }
      } else {
        this.nPositive = 0;
        this.dt *= F_DEC;
        this.alpha = ALPHA0;
        v.fill(0);
      }
      for (let i = 0; i < n; i++) {
        if (this.fixed[i]) continue;
        let dx = 0, dy = 0, dz = 0;
        // semi-implicit Euler (unit mass)
        v[3 * i] -= this.dt * g[3 * i];
        v[3 * i + 1] -= this.dt * g[3 * i + 1];
        v[3 * i + 2] -= this.dt * g[3 * i + 2];
        dx = this.dt * v[3 * i]; dy = this.dt * v[3 * i + 1]; dz = this.dt * v[3 * i + 2];
        const len = Math.hypot(dx, dy, dz);
        if (len > MAX_MOVE) {
          const s = MAX_MOVE / len;
          dx *= s; dy *= s; dz *= s;
        }
        p[3 * i] += dx; p[3 * i + 1] += dy; p[3 * i + 2] += dz;
      }
    }
    return { energy: E, maxGrad, steps: step };
  }

  /**
   * Full relaxation: minimize, reassign the polyhedra of hypervalent centers based on
   * the new geometry, then minimize again.
   */
  relaxFully(rounds = 3): void {
    for (let r = 0; r < rounds; r++) {
      this.resetDynamics();
      for (let k = 0; k < 8; k++) if (this.minimize(500, 1e-4).maxGrad < 1e-4) break;
      if (!this.polyCenters.length) break;
      this.reassignPolyhedra();
    }
    this.resetDynamics();
  }

  /** Gradient accessor (for tests). */
  gradient(): Float64Array {
    return this.grad;
  }
}
