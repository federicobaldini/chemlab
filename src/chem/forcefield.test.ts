import { describe, expect, it } from 'vitest';
import { ForceField } from './forcefield';
import { addAtom, addBond, emptyModel, type BondOrder, type MoleculeModel } from './model';
import { freeDirections, placeNewAtom } from './geometry';

/** Builds a molecule with random coordinates: atoms [symbol], bonds [i, j, order]. */
function build(atoms: string[], bonds: [number, number, BondOrder?][], seed = 1): MoleculeModel {
  let s = seed;
  const rnd = () => ((s = (s * 16807) % 2147483647) / 2147483647 - 0.5) * 3;
  const m = emptyModel();
  const ids = atoms.map((sym) => addAtom(m, sym, { x: rnd(), y: rnd(), z: rnd() }).id);
  for (const [i, j, o] of bonds) addBond(m, ids[i], ids[j], o ?? 1);
  return m;
}

function angle(m: MoleculeModel, i: number, j: number, k: number): number {
  const a = m.atoms[i], b = m.atoms[j], c = m.atoms[k];
  const u = [a.x - b.x, a.y - b.y, a.z - b.z], v = [c.x - b.x, c.y - b.y, c.z - b.z];
  const d = u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
  return (Math.acos(d / (Math.hypot(...u) * Math.hypot(...v))) * 180) / Math.PI;
}

function dist(m: MoleculeModel, i: number, j: number): number {
  const a = m.atoms[i], b = m.atoms[j];
  return Math.hypot(a.x - b.x, a.y - b.y, a.z - b.z);
}

function relax(m: MoleculeModel): MoleculeModel {
  const ff = new ForceField(m);
  ff.relaxFully();
  ff.writeBack(m);
  return m;
}

describe('ForceField', () => {
  it('has an analytic gradient matching finite differences', () => {
    // Propene + SF4 (covers bonds, angles, torsions, hypervalent polyhedra, sterics)
    const m = build(
      ['C', 'C', 'C', 'H', 'H', 'H', 'H', 'H', 'H', 'S', 'F', 'F', 'F', 'F'],
      [[0, 1, 2], [1, 2], [0, 3], [0, 4], [1, 5], [2, 6], [2, 7], [2, 8], [9, 10], [9, 11], [9, 12], [9, 13]],
      7,
    );
    const ff = new ForceField(m);
    ff.computeEnergy(true);
    const g = Float64Array.from(ff.gradient());
    const h = 1e-6;
    for (let q = 0; q < ff.n * 3; q++) {
      const x0 = ff.pos[q];
      ff.pos[q] = x0 + h;
      const ep = ff.computeEnergy(false);
      ff.pos[q] = x0 - h;
      const em = ff.computeEnergy(false);
      ff.pos[q] = x0;
      const num = (ep - em) / (2 * h);
      expect(Math.abs(num - g[q])).toBeLessThan(1e-3 * Math.max(1, Math.abs(num)));
    }
  });

  it('methane: tetrahedral', () => {
    const m = relax(build(['C', 'H', 'H', 'H', 'H'], [[0, 1], [0, 2], [0, 3], [0, 4]]));
    expect(angle(m, 1, 0, 2)).toBeCloseTo(109.47, 0);
    expect(dist(m, 0, 1)).toBeCloseTo(1.07, 1);
  });

  it('water: bent (~104.5°)', () => {
    const m = relax(build(['O', 'H', 'H'], [[0, 1], [0, 2]]));
    expect(Math.abs(angle(m, 1, 0, 2) - 104.5)).toBeLessThan(1.5);
  });

  it('CO2: linear', () => {
    const m = relax(build(['C', 'O', 'O'], [[0, 1, 2], [0, 2, 2]]));
    expect(angle(m, 1, 0, 2)).toBeGreaterThan(178);
  });

  it('ethylene: planar', () => {
    const m = relax(build(['C', 'C', 'H', 'H', 'H', 'H'], [[0, 1, 2], [0, 2], [0, 3], [1, 4], [1, 5]], 3));
    expect(angle(m, 2, 0, 3)).toBeCloseTo(120, 0);
    // The four H must be coplanar: check via the tetrahedron volume
    const p = (i: number) => [m.atoms[i].x, m.atoms[i].y, m.atoms[i].z];
    const [a, b, c, d] = [p(2), p(3), p(4), p(5)];
    const u = a.map((x, i) => x - d[i]), v = b.map((x, i) => x - d[i]), w = c.map((x, i) => x - d[i]);
    const vol = u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0]) + u[2] * (v[0] * w[1] - v[1] * w[0]);
    expect(Math.abs(vol)).toBeLessThan(0.05);
  });

  it('SF6: octahedral', () => {
    const m = relax(build(['S', 'F', 'F', 'F', 'F', 'F', 'F'], [1, 2, 3, 4, 5, 6].map((i) => [0, i] as [number, number])));
    const angles: number[] = [];
    for (let i = 1; i <= 6; i++) for (let j = i + 1; j <= 6; j++) angles.push(angle(m, i, 0, j));
    angles.sort((x, y) => x - y);
    expect(angles.filter((a) => Math.abs(a - 90) < 2).length).toBe(12);
    expect(angles.filter((a) => Math.abs(a - 180) < 2).length).toBe(3);
  });

  it.each([1, 2, 3, 5, 9])('XeF4: square planar (2 lone pairs trans), seed %i', (seed) => {
    const m = relax(build(['Xe', 'F', 'F', 'F', 'F'], [[0, 1], [0, 2], [0, 3], [0, 4]], seed));
    const angles: number[] = [];
    for (let i = 1; i <= 4; i++) for (let j = i + 1; j <= 4; j++) angles.push(angle(m, i, 0, j));
    expect(angles.filter((a) => Math.abs(a - 90) < 3).length).toBe(4);
    expect(angles.filter((a) => Math.abs(a - 180) < 3).length).toBe(2);
  });
});

describe('geometry', () => {
  it('places water substituents at ~104.5°', () => {
    const m = emptyModel();
    const o = addAtom(m, 'O', { x: 0, y: 0, z: 0 });
    const h1 = addAtom(m, 'H', { x: 0.97, y: 0, z: 0 });
    addBond(m, o.id, h1.id);
    const [x, y, z] = placeNewAtom(m, o.id, 'H');
    const h2 = addAtom(m, 'H', { x, y, z });
    addBond(m, o.id, h2.id);
    expect(Math.abs(angle(m, 1, 0, 2) - 104.5)).toBeLessThan(1);
  });

  it('fills methane with 3 tetrahedral directions', () => {
    const m = emptyModel();
    const c = addAtom(m, 'C', { x: 0, y: 0, z: 0 });
    const h = addAtom(m, 'H', { x: 1.09, y: 0, z: 0 });
    addBond(m, c.id, h.id);
    const dirs = freeDirections(m, c.id, 3);
    for (const d of dirs) {
      const a = (Math.acos(d[0]) * 180) / Math.PI;
      expect(a).toBeCloseTo(109.47, 0);
    }
  });
});
