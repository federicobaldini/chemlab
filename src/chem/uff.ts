/**
 * Universal Force Field (Rappé et al., J. Am. Chem. Soc. 1992, 114, 10024), covering
 * the periodic table up to lawrencium. The functional forms and the special cases
 * follow RDKit's implementation:
 *
 *  - bond stretch:  ½ k (r - r0)²,  r0 = ri + rj + rBO - rEN,  k = 2·332.06 Zi Zj / r0³
 *  - angle bend:    K [C0 + C1 cos θ + C2 cos 2θ], or K/n² [1 - cos nθ] for linear (n=1),
 *                   trigonal planar (n=3) and square planar/octahedral (n=4) centers
 *  - torsion:       ½ V [1 - cos(n φ0) cos(n φ)] with the sp3/sp2/group-16 rules
 *  - inversion:     K [C0 + C1 sin Y + C2 cos 2W] on sp2 C/N/O and group-15 centers
 *  - van der Waals: Lennard-Jones 12-6 between atoms more than two bonds apart
 *
 * Electrostatics are not included (as in RDKit). Deliberate deviations from RDKit:
 *  - main-group centers with steric number 5-7 (SF4, SF6, XeF4, PF5, IF5…) have no
 *    suitable UFF angle types, so their angles come from the ideal VSEPR polyhedra;
 *  - metal types are chosen from the coordination number (e.g. Fe6+2 for octahedral
 *    iron), since there is no hybridization to read them from;
 *  - square planar, trigonal bipyramidal and octahedral metal centers are fitted to the
 *    ideal polyhedron, because UFF's cos(4θ) term gives zero energy to any arrangement
 *    of 90°/180° angles (e.g. a 'sawhorse' instead of a square).
 */
import raw from '../data/uff-params.json';
import { element, valenceElectrons } from './elements';
import { assignToPolyhedron, POLYHEDRA } from './forcefield';
import { Minimizer } from './minimizer';
import type { MoleculeModel } from './model';
import type { ReactivePair } from './reactivity';

type Vec3 = [number, number, number];

export interface UffParams {
  r1: number;
  /** Natural angle in radians. */
  theta0: number;
  x1: number;
  D1: number;
  Z1: number;
  Vi: number;
  Uj: number;
  Xi: number;
}

interface UffType {
  label: string;
  /** Hybridization character: '1', '2', '3', 'R', '4', '5', '6' or '' (none). */
  hyb: string;
  /** Formal oxidation state encoded in the label ("+2"), if any. */
  ox: number | null;
  params: UffParams;
}

const G = 332.06;
const LAMBDA = 0.1332;
const K_POLYHEDRON = 150;
/** Cap on the exponent of RDKit's small-angle penalty (e^8 ≈ 3000 kcal/mol). */
const ANGLE_PENALTY_MAX_EXP = 8;
/**
 * Morse attraction between atoms about to bond on contact. The depth is close to a real
 * single-bond energy (C–C ≈ 85 kcal/mol): weaker wells cannot pay for the pyramidalization
 * a radical needs to bond, and the two partners get stuck at ~2.4 Å.
 */
const MORSE_DEPTH = 80;
const MORSE_WIDTH = 1.2;

/** Coordination polyhedra for metal types: square planar ('4'), TBP ('5'), octahedral ('6'). */
const METAL_POLYHEDRA: Record<string, Vec3[]> = {
  '4': [[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0]],
  '5': POLYHEDRA[5].slots,
  '6': POLYHEDRA[6].slots,
};

/** UFF types grouped by element symbol. */
const TYPES = new Map<string, UffType[]>();
for (const [label, p] of Object.entries(raw.types as Record<string, Record<string, number>>)) {
  if (label.endsWith('_z')) continue; // zeolite-specific oxygen
  const two = /^[A-Z][a-z]/.test(label);
  let symbol = label.slice(0, two ? 2 : 1);
  if (symbol === 'Lw') symbol = 'Lr';
  const rest = label.slice(two ? 2 : 1).replace(/^_/, '');
  const hyb = /^[1-6R]/.test(rest) ? rest[0] : '';
  const ox = /\+(\d)/.exec(rest);
  const type: UffType = {
    label,
    hyb,
    ox: ox ? Number(ox[1]) : null,
    params: { r1: p.r1, theta0: (p.theta0 * Math.PI) / 180, x1: p.x1, D1: p.D1, Z1: p.Z1, Vi: p.Vi, Uj: p.Uj, Xi: p.Xi },
  };
  (TYPES.get(symbol) ?? TYPES.set(symbol, []).get(symbol)!).push(type);
}

/** Whether UFF has parameters for an element. */
export function uffSupports(symbol: string): boolean {
  return TYPES.has(symbol);
}

/** Whether UFF has parameters for every atom of the model. */
export function canUseUFF(m: MoleculeModel): { ok: true } | { ok: false; reason: string } {
  const missing = [...new Set(m.atoms.map((a) => a.symbol).filter((s) => !TYPES.has(s)))];
  if (missing.length) return { ok: false, reason: `UFF has no parameters for: ${missing.join(', ')}` };
  return { ok: true };
}

export interface UffOptions {
  /** Ids of aromatic bonds (bond order 1.5, sp2 "R" atom types). */
  aromaticBonds?: Set<number>;
  /** van der Waals cutoff as a multiple of the pair's x_ij (Infinity = no cutoff). */
  vdwCutoff?: number;
  /**
   * Pairs of atoms (in different molecules) that would bond on contact, see
   * reactivity.ts. Their van der Waals repulsion is replaced by a Morse attraction that
   * models the bond about to form.
   */
  reactivePairs?: ReactivePair[];
  /** Bare protons: no electron cloud, so no van der Waals interactions at all. */
  protons?: number[];
  /**
   * Bonds formed by a reaction during the dynamics, as atom-id pairs: they keep the Morse
   * potential that brought the atoms together (same depth, rest length from UFF) instead
   * of the harmonic UFF stretch, so the switch to the new topology conserves energy and
   * the heat released is the bond energy.
   */
  morseBonds?: [number, number][];
}

interface Neighbor {
  j: number;
  /** Bond order used by UFF (1.5 for aromatic bonds). */
  order: number;
}

/**
 * Assigns a UFF atom type to every atom. Returns the labels (in atom order) and the
 * hybridization used for torsions ('sp', 'sp2', 'sp3' or '').
 */
export function assignUffTypes(m: MoleculeModel, aromaticBonds: Set<number> = new Set()) {
  const index = new Map(m.atoms.map((a, i) => [a.id, i]));
  const adj: Neighbor[][] = m.atoms.map(() => []);
  const kekule: number[] = m.atoms.map(() => 0);
  const aromaticAtom = m.atoms.map(() => false);
  for (const b of m.bonds) {
    const i = index.get(b.a), j = index.get(b.b);
    if (i == null || j == null) continue;
    const arom = aromaticBonds.has(b.id);
    const order = arom ? 1.5 : b.order;
    adj[i].push({ j, order });
    adj[j].push({ j: i, order });
    kekule[i] += b.order;
    kekule[j] += b.order;
    if (arom) aromaticAtom[i] = aromaticAtom[j] = true;
  }
  const els = m.atoms.map((a) => element(a.symbol));
  const lonePairs = m.atoms.map((a, i) => {
    const ve = valenceElectrons(els[i]);
    if (ve == null || a.symbol === 'H') return 0;
    return Math.max(0, Math.floor((ve - a.charge - kekule[i]) / 2));
  });

  // Conjugation, following RDKit's notion closely enough for atom typing
  const unsaturated = (i: number) => adj[i].some((n) => n.order > 1);
  const donor = (i: number) => ['N', 'O', 'S'].includes(m.atoms[i].symbol) && lonePairs[i] > 0;
  // Hypervalent centers (sulfone S, phosphate P…) do not take part in conjugation
  const hypervalent = (i: number) => adj[i].length + lonePairs[i] >= 4 && unsaturated(i);
  const conjugated = (i: number, n: Neighbor) => {
    const j = n.j;
    if (n.order === 1.5) return true;
    if (hypervalent(i) || hypervalent(j)) return false;
    if (n.order > 1) {
      return (
        adj[i].some((x) => x.j !== j && (unsaturated(x.j) || donor(x.j))) ||
        adj[j].some((x) => x.j !== i && (unsaturated(x.j) || donor(x.j)))
      );
    }
    return (unsaturated(i) && (unsaturated(j) || donor(j))) || (unsaturated(j) && donor(i));
  };

  const labels: (string | null)[] = [];
  const hybridization: ('sp' | 'sp2' | 'sp3' | '')[] = [];
  const params: (UffParams | null)[] = [];
  m.atoms.forEach((atom, i) => {
    const candidates = TYPES.get(atom.symbol);
    if (!candidates) {
      labels.push(null);
      hybridization.push('');
      params.push(null);
      return;
    }
    const nb = adj[i].length;
    const mainGroup = valenceElectrons(els[i]) != null;
    let wantHyb = '';
    let ox = kekule[i];
    if (atom.symbol === 'H') {
      wantHyb = '';
    } else if (mainGroup) {
      const steric = nb + lonePairs[i];
      const hasConjugated = adj[i].some((n) => conjugated(i, n));
      const resonant = ['C', 'N', 'O', 'S'].includes(atom.symbol);
      if (aromaticAtom[i]) wantHyb = resonant ? 'R' : '2';
      else if (steric <= 2) wantHyb = '1';
      else if (steric === 3) wantHyb = resonant && hasConjugated ? 'R' : '2';
      else if (steric === 4 && donor(i) && hasConjugated) wantHyb = 'R';
      else wantHyb = '3';
    } else {
      // metals: geometry from the coordination number
      wantHyb = ({ 1: '1', 2: '1', 3: '2', 4: '3', 5: '5', 6: '6' } as Record<number, string>)[nb] ?? '6';
      if (atom.charge > 0) ox = atom.charge;
    }
    let best = candidates[0];
    let bestScore = Infinity;
    for (const c of candidates) {
      if (c.label === 'H_b' && nb !== 2) continue;
      if (c.label === 'H_' && nb === 2 && candidates.some((x) => x.label === 'H_b')) continue;
      let score = 0;
      if (wantHyb && c.hyb !== wantHyb) {
        const close = (wantHyb === 'R' && c.hyb === '2') || (wantHyb === '2' && c.hyb === 'R') || (wantHyb === '3' && c.hyb === '4');
        score += close ? 3 : 10;
      }
      if (c.ox != null) score += Math.abs(c.ox - ox);
      if (score < bestScore) {
        bestScore = score;
        best = c;
      }
    }
    labels.push(best.label);
    hybridization.push(best.hyb === '1' ? 'sp' : best.hyb === '2' || best.hyb === 'R' ? 'sp2' : best.hyb === '3' ? 'sp3' : '');
    params.push(best.params);
  });
  return { labels, hybridization, params, adj, lonePairs, kekule };
}

function bondRestLength(order: number, a: UffParams, b: UffParams): number {
  const rBO = -LAMBDA * (a.r1 + b.r1) * Math.log(order);
  const s = Math.sqrt(a.Xi) - Math.sqrt(b.Xi);
  const rEN = (a.r1 * b.r1 * s * s) / (a.Xi * a.r1 + b.Xi * b.r1);
  return a.r1 + b.r1 + rBO - rEN;
}

const GROUP16 = new Set(['O', 'S', 'Se', 'Te', 'Po']);
const INVERSION_W0: Record<string, number> = { P: 84.4339, As: 86.9735, Sb: 87.7047, Bi: 90.0 };

export class UFF extends Minimizer {
  readonly labels: (string | null)[];
  private bonds: number[] = []; // i, j
  private bondR0: number[] = [];
  private bondK: number[] = [];
  private angles: number[] = []; // i, j(center), k
  /** Per angle: K, order n (0 = general Fourier), C0, C1, C2, theta0 */
  private angleP: number[] = [];
  private torsions: number[] = []; // i, j, k, l
  /** Per torsion: V/2 (already divided by the torsions about the bond), n, cos(n φ0) */
  private torsionP: number[] = [];
  private inversions: number[] = []; // i, j(center), k, l
  /** Per inversion: K, C0, C1, C2 */
  private inversionP: number[] = [];
  private polyCenters: { c: number; ligands: number[]; slots: Vec3[] }[] = [];
  private polyAngles: number[] = [];
  private polyCos0: number[] = [];
  private vdwX: Float64Array;
  private vdwD: Float64Array;
  private excluded = new Set<number>();
  private vdwCutoff: number;
  private noVdw: Uint8Array;
  private noVdwPairs = new Set<number>();
  /** Morse attraction: i, j, r0 */
  private morse: number[] = [];

  constructor(model: MoleculeModel, opts: UffOptions = {}) {
    super(model);
    const check = canUseUFF(model);
    if (!check.ok) throw new Error(check.reason);
    const typing = assignUffTypes(model, opts.aromaticBonds);
    this.labels = typing.labels;
    const P = typing.params as UffParams[];
    const { adj, hybridization: hyb, lonePairs } = typing;
    const sym = model.atoms.map((a) => a.symbol);
    const n = this.n;
    this.vdwCutoff = opts.vdwCutoff ?? 2.5;
    this.noVdw = new Uint8Array(n);
    for (const id of opts.protons ?? []) {
      const i = this.index.get(id);
      if (i != null) this.noVdw[i] = 1;
    }

    // Bond stretch (harmonic, or Morse for bonds formed by a reaction)
    const morseBond = new Set<number>();
    for (const [a, b] of opts.morseBonds ?? []) {
      const i = this.index.get(a), j = this.index.get(b);
      if (i != null && j != null) morseBond.add(i < j ? i * n + j : j * n + i);
    }
    for (let i = 0; i < n; i++) {
      for (const { j, order } of adj[i]) {
        if (j < i) continue;
        const r0 = bondRestLength(order, P[i], P[j]);
        if (morseBond.has(i * n + j)) {
          this.morse.push(i, j, r0);
          continue;
        }
        this.bonds.push(i, j);
        this.bondR0.push(r0);
        this.bondK.push((2 * G * P[i].Z1 * P[j].Z1) / (r0 * r0 * r0));
      }
    }
    const orderOf = (i: number, j: number) => adj[i].find((x) => x.j === j)!.order;
    const bondedTo = (i: number, j: number) => adj[i].some((x) => x.j === j);
    // ring membership (sizes 3 and 4 only, needed for RDKit's small-ring angle correction)
    const inRingOf3 = (j: number) => adj[j].some((a) => adj[j].some((b) => b.j !== a.j && bondedTo(a.j, b.j)));
    const inRingOf4 = (j: number) =>
      adj[j].some((a) =>
        adj[j].some((b) => b.j !== a.j && !bondedTo(a.j, b.j) && adj[a.j].some((x) => x.j !== j && x.j !== b.j && bondedTo(x.j, b.j))),
      );

    // Angle bend
    for (let j = 0; j < n; j++) {
      const nb = adj[j];
      if (nb.length < 2) continue;
      const label = this.labels[j]!;
      const mainGroup = valenceElectrons(element(sym[j])) != null;
      const steric = nb.length + lonePairs[j];
      if (mainGroup && sym[j] !== 'H' && POLYHEDRA[steric] && steric >= 5) {
        const poly = POLYHEDRA[steric];
        const lpSlots = new Set(poly.lpOrder.slice(0, lonePairs[j]));
        this.polyCenters.push({ c: j, ligands: nb.map((x) => x.j), slots: poly.slots.filter((_, k) => !lpSlots.has(k)) });
        continue;
      }
      const h = TYPES.get(sym[j])!.find((t) => t.label === label)!.hyb;
      // Metal centers: the UFF cos(4θ) term cannot tell square planar from other sets of
      // 90°/180° angles, so the ligands are fitted to the ideal coordination polyhedron.
      if (!mainGroup && METAL_POLYHEDRA[h] && nb.length >= 3 && nb.length <= METAL_POLYHEDRA[h].length) {
        this.polyCenters.push({ c: j, ligands: nb.map((x) => x.j), slots: METAL_POLYHEDRA[h] });
        continue;
      }
      if (h === '5' && nb.length === 5) continue; // as in RDKit: no angle terms on TBP centers
      for (let a = 0; a < nb.length; a++) {
        for (let b = a + 1; b < nb.length; b++) {
          const i = nb[a].j, k = nb[b].j;
          let order = h === '1' ? 1 : h === '2' || h === 'R' ? 3 : h === '4' || h === '6' ? 4 : 0;
          let theta0 = P[j].theta0;
          if (order === 3) {
            // RDKit's correction for sp2 atoms in 3- and 4-membered rings
            if (inRingOf3(j)) {
              if (inRingOf3(i) !== inRingOf3(k)) [order, theta0] = [0, (150 * Math.PI) / 180];
              else if (inRingOf3(i) && inRingOf3(k)) [order, theta0] = [0, Math.PI / 3];
            } else if (inRingOf4(j)) {
              if (inRingOf4(i) !== inRingOf4(k)) [order, theta0] = [0, (135 * Math.PI) / 180];
              else if (inRingOf4(i) && inRingOf4(k)) [order, theta0] = [0, Math.PI / 2];
            }
          }
          const r12 = bondRestLength(orderOf(i, j), P[i], P[j]);
          const r23 = bondRestLength(orderOf(k, j), P[k], P[j]);
          const c0 = Math.cos(theta0);
          const r13 = Math.sqrt(r12 * r12 + r23 * r23 - 2 * r12 * r23 * c0);
          const beta = (2 * G) / (r12 * r23);
          const K = ((beta * P[i].Z1 * P[k].Z1) / r13 ** 5) * r12 * r23 * (3 * r12 * r23 * (1 - c0 * c0) - r13 * r13 * c0);
          let C0 = 0, C1 = 0, C2 = 0;
          if (order === 0) {
            const s0 = Math.sin(theta0);
            C2 = 1 / (4 * Math.max(s0 * s0, 1e-8));
            C1 = -4 * C2 * c0;
            C0 = C2 * (2 * c0 * c0 + 1);
          }
          this.angles.push(i, j, k);
          this.angleP.push(K, order, C0, C1, C2, theta0);
        }
      }
    }
    this.reassignPolyhedra();

    // Torsions about bonds between non-terminal atoms not involved in triple bonds
    const inTriple = (i: number) => adj[i].some((x) => x.order === 3);
    const allBonds: [number, number][] = [];
    for (let i = 0; i < n; i++) for (const { j } of adj[i]) if (j > i) allBonds.push([i, j]);
    for (const [j, k] of allBonds) {
      if (adj[j].length < 2 || adj[k].length < 2 || inTriple(j) || inTriple(k)) continue;
      const hj = hyb[j], hk = hyb[k];
      if (!(hj === 'sp2' || hj === 'sp3') || !(hk === 'sp2' || hk === 'sp3')) continue;
      const bo = orderOf(j, k);
      const here: number[] = [];
      for (const a of adj[j]) {
        if (a.j === k) continue;
        for (const b of adj[k]) {
          if (b.j === j || b.j === a.j) continue;
          let V: number, nn: number, cosTerm: number;
          const g16j = GROUP16.has(sym[j]), g16k = GROUP16.has(sym[k]);
          if (hj === 'sp3' && hk === 'sp3') {
            V = Math.sqrt(P[j].Vi * P[k].Vi);
            nn = 3;
            cosTerm = -1;
            if (bo === 1 && g16j && g16k) {
              V = Math.sqrt((sym[j] === 'O' ? 2 : 6.8) * (sym[k] === 'O' ? 2 : 6.8));
              nn = 2;
              cosTerm = -1;
            }
          } else if (hj === 'sp2' && hk === 'sp2') {
            V = 5 * Math.sqrt(P[j].Uj * P[k].Uj) * (1 + 4.18 * Math.log(bo));
            nn = 2;
            cosTerm = 1;
          } else {
            V = 1;
            nn = 6;
            cosTerm = 1;
            if (bo === 1) {
              if ((hj === 'sp3' && g16j && !g16k) || (hk === 'sp3' && g16k && !g16j)) {
                V = 5 * Math.sqrt(P[j].Uj * P[k].Uj) * (1 + 4.18 * Math.log(bo));
                nn = 2;
                cosTerm = -1;
              } else if (hyb[a.j] === 'sp2' || hyb[b.j] === 'sp2') {
                V = 2;
                nn = 3;
                cosTerm = -1;
              }
            }
          }
          this.torsions.push(a.j, j, k, b.j);
          here.push(this.torsionP.length);
          this.torsionP.push(V / 2, nn, cosTerm);
        }
      }
      for (const p of here) this.torsionP[p] /= here.length;
    }

    // Inversions
    for (let j = 0; j < n; j++) {
      if (adj[j].length !== 3) continue;
      const s = sym[j];
      const isCNO = s === 'C' || s === 'N' || s === 'O';
      if (isCNO && hyb[j] !== 'sp2') continue;
      if (!isCNO && !(s in INVERSION_W0)) continue;
      let K: number, C0: number, C1: number, C2: number;
      if (isCNO) {
        const boundToO = s === 'C' && adj[j].some((x) => sym[x.j] === 'O' && hyb[x.j] === 'sp2');
        [K, C0, C1, C2] = [boundToO ? 50 : 6, 1, -1, 0];
      } else {
        const w0 = (INVERSION_W0[s] * Math.PI) / 180;
        C2 = 1;
        C1 = -4 * Math.cos(w0);
        C0 = -(C1 * Math.cos(w0) + C2 * Math.cos(2 * w0));
        K = 22 / (C0 + C1 + C2);
      }
      K /= 3;
      const [a, b, c] = adj[j].map((x) => x.j);
      for (const [i, k, l] of [[a, b, c], [a, c, b], [b, c, a]]) {
        this.inversions.push(i, j, k, l);
        this.inversionP.push(K, C0, C1, C2);
      }
    }

    // van der Waals exclusions (1-2 and 1-3)
    for (let i = 0; i < n; i++) {
      for (const a of adj[i]) {
        this.excluded.add(i < a.j ? i * n + a.j : a.j * n + i);
        for (const b of adj[a.j]) if (b.j !== i) this.excluded.add(i < b.j ? i * n + b.j : b.j * n + i);
      }
    }
    for (const pr of opts.reactivePairs ?? []) {
      const i = this.index.get(pr.a), j = this.index.get(pr.b);
      if (i == null || j == null) continue;
      this.noVdwPairs.add(i < j ? i * n + j : j * n + i);
      this.morse.push(i, j, bondRestLength(1, P[i], P[j]));
    }
    this.vdwX = Float64Array.from(P.map((p) => p.x1));
    this.vdwD = Float64Array.from(P.map((p) => p.D1));
  }

  /** Reassigns the ligands of hypervalent centers to the ideal polyhedron positions. */
  reassignPolyhedra(): void {
    this.polyAngles = [];
    this.polyCos0 = [];
    const p = this.pos;
    for (const { c, ligands, slots } of this.polyCenters) {
      const dirs = ligands.map((l) => {
        const v: Vec3 = [p[3 * l] - p[3 * c], p[3 * l + 1] - p[3 * c + 1], p[3 * l + 2] - p[3 * c + 2]];
        const len = Math.hypot(...v) || 1;
        return [v[0] / len, v[1] / len, v[2] / len] as Vec3;
      });
      const map = assignToPolyhedron(dirs, slots);
      for (let a = 0; a < ligands.length; a++) {
        for (let b = a + 1; b < ligands.length; b++) {
          const sa = slots[map[a]], sb = slots[map[b]];
          this.polyAngles.push(ligands[a], c, ligands[b]);
          this.polyCos0.push(sa[0] * sb[0] + sa[1] * sb[1] + sa[2] * sb[2]);
        }
      }
    }
  }

  override relaxFully(rounds = 3): void {
    for (let r = 0; r < rounds; r++) {
      super.relaxFully();
      if (!this.polyCenters.length) break;
      this.reassignPolyhedra();
    }
    this.resetDynamics();
  }

  computeEnergy(withGradient = true): number {
    if (withGradient) this.grad.fill(0);
    return (
      this.bondEnergy(withGradient) +
      this.angleEnergy(withGradient) +
      this.polyhedronEnergy(withGradient) +
      this.torsionEnergy(withGradient) +
      this.inversionEnergy(withGradient) +
      this.vdwEnergy(withGradient) +
      this.morseEnergy(withGradient)
    );
  }

  /** Energy split by term (kcal/mol), for diagnostics and tests. */
  energyTerms(): Record<string, number> {
    return {
      bond: this.bondEnergy(false),
      angle: this.angleEnergy(false),
      polyhedron: this.polyhedronEnergy(false),
      torsion: this.torsionEnergy(false),
      inversion: this.inversionEnergy(false),
      vdw: this.vdwEnergy(false),
      reactive: this.morseEnergy(false),
    };
  }

  private bondEnergy(withGradient: boolean): number {
    const p = this.pos, g = this.grad;
    let E = 0;
    for (let t = 0, nb = this.bondR0.length; t < nb; t++) {
      const i = this.bonds[2 * t], j = this.bonds[2 * t + 1];
      const dx = p[3 * i] - p[3 * j], dy = p[3 * i + 1] - p[3 * j + 1], dz = p[3 * i + 2] - p[3 * j + 2];
      const r = Math.hypot(dx, dy, dz) || 1e-9;
      const dr = r - this.bondR0[t];
      E += 0.5 * this.bondK[t] * dr * dr;
      if (withGradient) {
        const f = (this.bondK[t] * dr) / r;
        g[3 * i] += f * dx; g[3 * i + 1] += f * dy; g[3 * i + 2] += f * dz;
        g[3 * j] -= f * dx; g[3 * j + 1] -= f * dy; g[3 * j + 2] -= f * dz;
      }
    }
    return E;
  }

  /** Adds dE/dcos · dcos/dx for the angle i-j-k. */
  private addCosGradient(i: number, j: number, k: number, dEdc: number): void {
    const p = this.pos, g = this.grad;
    const ax = p[3 * i] - p[3 * j], ay = p[3 * i + 1] - p[3 * j + 1], az = p[3 * i + 2] - p[3 * j + 2];
    const bx = p[3 * k] - p[3 * j], by = p[3 * k + 1] - p[3 * j + 1], bz = p[3 * k + 2] - p[3 * j + 2];
    const ra = Math.hypot(ax, ay, az) || 1e-9, rb = Math.hypot(bx, by, bz) || 1e-9;
    const c = (ax * bx + ay * by + az * bz) / (ra * rb);
    const gix = dEdc * (bx / (ra * rb) - (c * ax) / (ra * ra));
    const giy = dEdc * (by / (ra * rb) - (c * ay) / (ra * ra));
    const giz = dEdc * (bz / (ra * rb) - (c * az) / (ra * ra));
    const gkx = dEdc * (ax / (ra * rb) - (c * bx) / (rb * rb));
    const gky = dEdc * (ay / (ra * rb) - (c * by) / (rb * rb));
    const gkz = dEdc * (az / (ra * rb) - (c * bz) / (rb * rb));
    g[3 * i] += gix; g[3 * i + 1] += giy; g[3 * i + 2] += giz;
    g[3 * k] += gkx; g[3 * k + 1] += gky; g[3 * k + 2] += gkz;
    g[3 * j] -= gix + gkx; g[3 * j + 1] -= giy + gky; g[3 * j + 2] -= giz + gkz;
  }

  private cosAngle(i: number, j: number, k: number): number {
    const p = this.pos;
    const ax = p[3 * i] - p[3 * j], ay = p[3 * i + 1] - p[3 * j + 1], az = p[3 * i + 2] - p[3 * j + 2];
    const bx = p[3 * k] - p[3 * j], by = p[3 * k + 1] - p[3 * j + 1], bz = p[3 * k + 2] - p[3 * j + 2];
    const c = (ax * bx + ay * by + az * bz) / ((Math.hypot(ax, ay, az) || 1e-9) * (Math.hypot(bx, by, bz) || 1e-9));
    return Math.max(-1, Math.min(1, c));
  }

  private angleEnergy(withGradient: boolean): number {
    let E = 0;
    for (let t = 0, na = this.angles.length / 3; t < na; t++) {
      const i = this.angles[3 * t], j = this.angles[3 * t + 1], k = this.angles[3 * t + 2];
      const [K, order, C0, C1, C2, theta0] = this.angleP.slice(6 * t, 6 * t + 6);
      const c = this.cosAngle(i, j, k);
      let e: number, dEdc: number;
      switch (order) {
        case 0: // K [C0 + C1 c + C2 (2c² - 1)]
          e = K * (C0 + C1 * c + C2 * (2 * c * c - 1));
          dEdc = K * (C1 + 4 * C2 * c);
          break;
        case 1: // K (1 + c)
          e = K * (1 + c);
          dEdc = K;
          break;
        case 3: // K/9 (1 - cos 3θ),  cos 3θ = 4c³ - 3c
          e = (K / 9) * (1 - (4 * c * c * c - 3 * c));
          dEdc = (K / 9) * (3 - 12 * c * c);
          break;
        default: // 4: K/16 (1 - cos 4θ),  cos 4θ = 8c⁴ - 8c² + 1
          e = (K / 16) * (8 * c * c - 8 * c * c * c * c);
          dEdc = (K / 16) * (16 * c - 32 * c * c * c);
      }
      // RDKit's penalty against collapsing angles (only for the special orders). The exponent
      // is capped: uncapped, an sp2 angle at 29° costs ~1e11 kcal/mol, which minimization
      // never meets but molecular dynamics can, and the resulting force blows the system up.
      if (order > 0 && c > 0.866) {
        const theta = Math.acos(c);
        const pen = Math.exp(Math.min(-20 * (theta - theta0 + 0.25), ANGLE_PENALTY_MAX_EXP));
        e += pen;
        if (-20 * (theta - theta0 + 0.25) < ANGLE_PENALTY_MAX_EXP) dEdc += (20 * pen) / Math.max(Math.sqrt(1 - c * c), 1e-3);
      }
      E += e;
      if (withGradient) this.addCosGradient(i, j, k, dEdc);
    }
    return E;
  }

  private polyhedronEnergy(withGradient: boolean): number {
    let E = 0;
    for (let t = 0, na = this.polyCos0.length; t < na; t++) {
      const i = this.polyAngles[3 * t], j = this.polyAngles[3 * t + 1], k = this.polyAngles[3 * t + 2];
      const d = this.cosAngle(i, j, k) - this.polyCos0[t];
      E += K_POLYHEDRON * d * d;
      if (withGradient) this.addCosGradient(i, j, k, 2 * K_POLYHEDRON * d);
    }
    return E;
  }

  private torsionEnergy(withGradient: boolean): number {
    const p = this.pos, g = this.grad;
    let E = 0;
    for (let t = 0, nt = this.torsions.length / 4; t < nt; t++) {
      const i = this.torsions[4 * t], j = this.torsions[4 * t + 1], k = this.torsions[4 * t + 2], l = this.torsions[4 * t + 3];
      const halfV = this.torsionP[3 * t], nn = this.torsionP[3 * t + 1], cosTerm = this.torsionP[3 * t + 2];
      // Dihedral angle and its gradient (Blondel & Karplus, J. Comput. Chem. 1996)
      const Fx = p[3 * i] - p[3 * j], Fy = p[3 * i + 1] - p[3 * j + 1], Fz = p[3 * i + 2] - p[3 * j + 2];
      const Gx = p[3 * j] - p[3 * k], Gy = p[3 * j + 1] - p[3 * k + 1], Gz = p[3 * j + 2] - p[3 * k + 2];
      const Hx = p[3 * l] - p[3 * k], Hy = p[3 * l + 1] - p[3 * k + 1], Hz = p[3 * l + 2] - p[3 * k + 2];
      const Ax = Fy * Gz - Fz * Gy, Ay = Fz * Gx - Fx * Gz, Az = Fx * Gy - Fy * Gx;
      const Bx = Hy * Gz - Hz * Gy, By = Hz * Gx - Hx * Gz, Bz = Hx * Gy - Hy * Gx;
      const A2 = Ax * Ax + Ay * Ay + Az * Az, B2 = Bx * Bx + By * By + Bz * Bz;
      const Gn = Math.hypot(Gx, Gy, Gz);
      if (A2 < 1e-10 || B2 < 1e-10 || Gn < 1e-10) {
        E += halfV * (1 - cosTerm); // cos φ taken as 0, as in RDKit
        continue;
      }
      const cosPhi = (Ax * Bx + Ay * By + Az * Bz) / Math.sqrt(A2 * B2);
      const BAx = By * Az - Bz * Ay, BAy = Bz * Ax - Bx * Az, BAz = Bx * Ay - By * Ax;
      const sinPhi = (BAx * Gx + BAy * Gy + BAz * Gz) / (Gn * Math.sqrt(A2 * B2));
      const phi = Math.atan2(sinPhi, cosPhi);
      E += halfV * (1 - cosTerm * Math.cos(nn * phi));
      if (withGradient) {
        const dE = halfV * cosTerm * nn * Math.sin(nn * phi);
        const FG = Fx * Gx + Fy * Gy + Fz * Gz, HG = Hx * Gx + Hy * Gy + Hz * Gz;
        const a = -Gn / A2, d = Gn / B2, b = FG / (A2 * Gn), c = HG / (B2 * Gn);
        const add = (idx: number, x: number, y: number, z: number) => {
          g[3 * idx] += dE * x; g[3 * idx + 1] += dE * y; g[3 * idx + 2] += dE * z;
        };
        add(i, a * Ax, a * Ay, a * Az);
        add(l, d * Bx, d * By, d * Bz);
        add(j, (-a + b) * Ax - c * Bx, (-a + b) * Ay - c * By, (-a + b) * Az - c * Bz);
        add(k, (-d + c) * Bx - b * Ax, (-d + c) * By - b * Ay, (-d + c) * Bz - b * Az);
      }
    }
    return E;
  }

  private inversionEnergy(withGradient: boolean): number {
    const p = this.pos, g = this.grad;
    let E = 0;
    for (let t = 0, ni = this.inversions.length / 4; t < ni; t++) {
      const i = this.inversions[4 * t], j = this.inversions[4 * t + 1], k = this.inversions[4 * t + 2], l = this.inversions[4 * t + 3];
      const [K, C0, C1, C2] = this.inversionP.slice(4 * t, 4 * t + 4);
      // A = rJI, B = rJK, m = A × B, n = m/|m|, u = rJL/|rJL|, cos Y = n·u
      const Ax = p[3 * i] - p[3 * j], Ay = p[3 * i + 1] - p[3 * j + 1], Az = p[3 * i + 2] - p[3 * j + 2];
      const Bx = p[3 * k] - p[3 * j], By = p[3 * k + 1] - p[3 * j + 1], Bz = p[3 * k + 2] - p[3 * j + 2];
      const Lx = p[3 * l] - p[3 * j], Ly = p[3 * l + 1] - p[3 * j + 1], Lz = p[3 * l + 2] - p[3 * j + 2];
      const mx = Ay * Bz - Az * By, my = Az * Bx - Ax * Bz, mz = Ax * By - Ay * Bx;
      const mn = Math.hypot(mx, my, mz), ln = Math.hypot(Lx, Ly, Lz);
      if (mn < 1e-10 || ln < 1e-10) {
        E += K * (C0 + C1 + C2 * -1); // sin Y = 1 when the plane is undefined
        continue;
      }
      const nx = mx / mn, ny = my / mn, nz = mz / mn;
      const ux = Lx / ln, uy = Ly / ln, uz = Lz / ln;
      const cosY = Math.max(-1, Math.min(1, nx * ux + ny * uy + nz * uz));
      const sinY = Math.sqrt(Math.max(0, 1 - cosY * cosY));
      // cos 2W = 2 sin²Y - 1
      E += K * (C0 + C1 * sinY + C2 * (2 * sinY * sinY - 1));
      if (withGradient) {
        // dE/dcosY = K (C1 dsinY/dcosY + 4 C2 sinY dsinY/dcosY), dsinY/dcosY = -cosY/sinY
        const dE = -K * cosY * (C1 / Math.max(sinY, 1e-8) + 4 * C2);
        // d(cosY)/du = n → gradient on L via (I - u uᵀ) n / |L|
        const nu = cosY;
        const gLx = ((nx - ux * nu) / ln) * dE, gLy = ((ny - uy * nu) / ln) * dE, gLz = ((nz - uz * nu) / ln) * dE;
        // d(cosY)/dm = (u - n (n·u)) / |m| = q ; gradient on A: B × q, on B: q × A
        const qx = ((ux - nx * nu) / mn) * dE, qy = ((uy - ny * nu) / mn) * dE, qz = ((uz - nz * nu) / mn) * dE;
        const gAx = By * qz - Bz * qy, gAy = Bz * qx - Bx * qz, gAz = Bx * qy - By * qx;
        const gBx = qy * Az - qz * Ay, gBy = qz * Ax - qx * Az, gBz = qx * Ay - qy * Ax;
        g[3 * i] += gAx; g[3 * i + 1] += gAy; g[3 * i + 2] += gAz;
        g[3 * k] += gBx; g[3 * k + 1] += gBy; g[3 * k + 2] += gBz;
        g[3 * l] += gLx; g[3 * l + 1] += gLy; g[3 * l + 2] += gLz;
        g[3 * j] -= gAx + gBx + gLx; g[3 * j + 1] -= gAy + gBy + gLy; g[3 * j + 2] -= gAz + gBz + gLz;
      }
    }
    return E;
  }

  /** Morse attraction between atoms about to bond: D [(1 - e^(-a(r - r0)))² - 1]. */
  private morseEnergy(withGradient: boolean): number {
    const p = this.pos, g = this.grad;
    const D = MORSE_DEPTH, A = MORSE_WIDTH;
    let E = 0;
    for (let t = 0, nm = this.morse.length / 3; t < nm; t++) {
      const i = this.morse[3 * t], j = this.morse[3 * t + 1], r0 = this.morse[3 * t + 2];
      const dx = p[3 * i] - p[3 * j], dy = p[3 * i + 1] - p[3 * j + 1], dz = p[3 * i + 2] - p[3 * j + 2];
      const r = Math.hypot(dx, dy, dz) || 1e-9;
      const e = Math.exp(-A * (r - r0));
      E += D * ((1 - e) * (1 - e) - 1);
      if (withGradient) {
        const f = (2 * D * A * (1 - e) * e) / r;
        g[3 * i] += f * dx; g[3 * i + 1] += f * dy; g[3 * i + 2] += f * dz;
        g[3 * j] -= f * dx; g[3 * j + 1] -= f * dy; g[3 * j + 2] -= f * dz;
      }
    }
    return E;
  }

  private vdwEnergy(withGradient: boolean): number {
    const p = this.pos, g = this.grad, n = this.n, X = this.vdwX, D = this.vdwD;
    const cutMul = this.vdwCutoff;
    let E = 0;
    const pair = (i: number, j: number) => {
      if (this.excluded.has(i * n + j)) return;
      if (this.noVdw[i] || this.noVdw[j] || this.noVdwPairs.has(i * n + j)) return;
      const xij = Math.sqrt(X[i] * X[j]);
      const dx = p[3 * i] - p[3 * j], dy = p[3 * i + 1] - p[3 * j + 1], dz = p[3 * i + 2] - p[3 * j + 2];
      const r2 = dx * dx + dy * dy + dz * dz;
      if (r2 > cutMul * cutMul * xij * xij) return;
      const r = Math.sqrt(r2) || 1e-6;
      const dij = Math.sqrt(D[i] * D[j]);
      const s = xij / r, s6 = s ** 6, s12 = s6 * s6;
      E += dij * (s12 - 2 * s6);
      if (withGradient) {
        // dE/dr = 12 D/r (s6 - s12)
        const f = ((12 * dij) / r) * (s6 - s12) / r;
        g[3 * i] += f * dx; g[3 * i + 1] += f * dy; g[3 * i + 2] += f * dz;
        g[3 * j] -= f * dx; g[3 * j + 1] -= f * dy; g[3 * j + 2] -= f * dz;
      }
    };
    if (!Number.isFinite(cutMul) || n < 200) {
      for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) pair(i, j);
      return E;
    }
    // Cell list for large systems
    let maxX = 0;
    for (let i = 0; i < n; i++) maxX = Math.max(maxX, X[i]);
    const cell = cutMul * maxX;
    const grid = new Map<string, number[]>();
    const cellOf = (i: number) => [Math.floor(p[3 * i] / cell), Math.floor(p[3 * i + 1] / cell), Math.floor(p[3 * i + 2] / cell)];
    for (let i = 0; i < n; i++) {
      const key = cellOf(i).join(',');
      (grid.get(key) ?? grid.set(key, []).get(key)!).push(i);
    }
    for (let i = 0; i < n; i++) {
      const [cx, cy, cz] = cellOf(i);
      for (let ox = -1; ox <= 1; ox++)
        for (let oy = -1; oy <= 1; oy++)
          for (let oz = -1; oz <= 1; oz++)
            for (const j of grid.get(`${cx + ox},${cy + oy},${cz + oz}`) ?? []) if (j > i) pair(i, j);
    }
    return E;
  }
}
