// Integration tests with RDKit (WASM) and OpenChemLib, run in Node.
import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { beforeAll, describe, expect, it } from 'vitest';
import { analyze, setRDKitWasmLocation } from './rdkit';
import { modelFromSmiles, optimizeMMFF, setOCLResourceLoader } from './ocl';
import { addAtom, addBond, emptyModel } from './model';

beforeAll(() => {
  setRDKitWasmLocation(() => resolve('node_modules/@rdkit/rdkit/dist/RDKit_minimal.wasm'));
  setOCLResourceLoader(async () => readFileSync(resolve('node_modules/openchemlib/dist/resources.json'), 'utf8'));
});

describe('RDKit', () => {
  it('detects open valences and computes SMILES/formula', async () => {
    const m = emptyModel();
    const c = addAtom(m, 'C', { x: 0, y: 0, z: 0 });
    const o = addAtom(m, 'O', { x: 1.2, y: 0, z: 0 });
    addBond(m, c.id, o.id, 2);
    const r = await analyze(m);
    expect(r.valid).toBe(true);
    expect(r.implicitH.get(c.id)).toBe(2);
    expect(r.smiles).toBe('C=O');
    expect(r.mw).toBeCloseTo(30.03, 1);
    expect(r.formula).toBe('CH₂O');
    expect(r.inchiKey).toBe('WSFSSNUMVMOOMR-UHFFFAOYSA-N');
  });

  it('flags pentavalent carbon', async () => {
    const m = emptyModel();
    const c = addAtom(m, 'C', { x: 0, y: 0, z: 0 });
    for (let i = 0; i < 5; i++) {
      const x = addAtom(m, 'C', { x: Math.cos(i), y: Math.sin(i), z: i * 0.3 });
      addBond(m, c.id, x.id);
    }
    const r = await analyze(m);
    expect(r.valid).toBe(false);
    expect(r.issues[0].atomId).toBe(c.id);
  });
});

describe('OpenChemLib', () => {
  it('generates 3D from SMILES and optimizes with MMFF94', async () => {
    const m = await modelFromSmiles('CC(=O)Oc1ccccc1C(=O)O');
    expect(m.atoms.length).toBe(21);
    expect(m.atoms.some((a) => Math.abs(a.z) > 0.1)).toBe(true);
    // Perturb and re-optimize: the atom mapping must stay consistent.
    for (const a of m.atoms) a.x += (Math.random() - 0.5) * 0.2;
    const res = await optimizeMMFF(m);
    expect(res.energyAfter).toBeLessThan(res.energyBefore);
    for (const a of m.atoms) {
      const [x, y, z] = res.coords.get(a.id)!;
      Object.assign(a, { x, y, z });
    }
    const r = await analyze(m);
    expect(r.valid).toBe(true);
    expect(r.implicitH.size).toBe(0);
    expect(r.smiles).toBe('CC(=O)Oc1ccccc1C(=O)O');
    // The optimized coordinates must land on the right atoms: every bond stays realistic
    const byId = new Map(m.atoms.map((a) => [a.id, a]));
    for (const b of m.bonds) {
      const A = byId.get(b.a)!, B = byId.get(b.b)!;
      const d = Math.hypot(A.x - B.x, A.y - B.y, A.z - B.z);
      expect(d).toBeGreaterThan(0.95);
      expect(d).toBeLessThan(1.6);
    }
  });

  it('rejects MMFF94 for unparameterized elements', async () => {
    const m = emptyModel();
    const xe = addAtom(m, 'Xe', { x: 0, y: 0, z: 0 });
    const f = addAtom(m, 'F', { x: 2, y: 0, z: 0 });
    addBond(m, xe.id, f.id);
    await expect(optimizeMMFF(m)).rejects.toThrow(/Xe/);
  });

  it('accepts all 118 elements in RDKit', async () => {
    const { ELEMENTS } = await import('./elements');
    const failed: string[] = [];
    for (const e of ELEMENTS) {
      const m = emptyModel();
      addAtom(m, e.symbol, { x: 0, y: 0, z: 0 });
      const r = await analyze(m);
      if (!r.valid) failed.push(e.symbol);
    }
    expect(failed).toEqual([]);
  });
});

describe('VSEPR (OpenChemLib 3D + simplified force field)', async () => {
  const { ForceField } = await import('./forcefield');
  const cases: [string, string, number[]][] = [
    ['XeF2 linear', 'F[Xe]F', [180]],
    ['ClF3 T-shaped', 'FCl(F)F', [90, 90, 180]],
    ['SF4 seesaw', 'FS(F)(F)F', [90, 90, 90, 90, 120, 180]],
    ['XeF4 square planar', 'F[Xe](F)(F)F', [90, 90, 90, 90, 180, 180]],
    ['PF5 trigonal bipyramidal', 'FP(F)(F)(F)F', [90, 90, 90, 90, 90, 90, 120, 120, 120, 180]],
    ['IF5 square pyramidal', 'F[I](F)(F)(F)F', [90, 90, 90, 90, 90, 90, 90, 90, 180, 180]],
    ['SF6 octahedral', 'FS(F)(F)(F)(F)F', [...Array(12).fill(90), 180, 180, 180]],
    ['FeCl4 tetrahedral', 'Cl[Fe](Cl)(Cl)Cl', Array(6).fill(109.47)],
  ];
  it.each(cases)('%s', async (_name, smiles, expected) => {
    const m = await modelFromSmiles(smiles);
    const center = m.atoms.find((a) => !['F', 'Cl'].includes(a.symbol) || (a.symbol === 'Cl' && smiles === 'FCl(F)F'))!;
    const ff = new ForceField(m);
    ff.relaxFully();
    ff.writeBack(m);
    const ligands = m.atoms.filter((a) => a !== center);
    const angles: number[] = [];
    for (let i = 0; i < ligands.length; i++) {
      for (let j = i + 1; j < ligands.length; j++) {
        const u = [ligands[i].x - center.x, ligands[i].y - center.y, ligands[i].z - center.z];
        const v = [ligands[j].x - center.x, ligands[j].y - center.y, ligands[j].z - center.z];
        const c = (u[0] * v[0] + u[1] * v[1] + u[2] * v[2]) / (Math.hypot(...u) * Math.hypot(...v));
        angles.push((Math.acos(Math.max(-1, Math.min(1, c))) * 180) / Math.PI);
      }
    }
    angles.sort((a, b) => a - b);
    expected.forEach((e, k) => expect(Math.abs(angles[k] - e)).toBeLessThan(2.5));
  });
});

describe('smilesProblem', async () => {
  const { smilesProblem } = await import('./rdkit');
  it('accepts valid SMILES and explains invalid ones', async () => {
    expect(await smilesProblem('CCO')).toBeNull();
    expect(await smilesProblem('C(C)(C)(C)(C)C')).toMatch(/too many bonds/);
    expect(await smilesProblem('C1CC')).toBeTruthy();
  });
});

describe('aromaticity', async () => {
  const { ForceField } = await import('./forcefield');
  it('relaxed benzene has 6 equal C–C bonds (~1.39 Å)', async () => {
    const m = await modelFromSmiles('c1ccccc1');
    const r = await analyze(m);
    expect(r.aromaticBonds.size).toBe(6);
    for (const a of m.atoms) a.z += (Math.random() - 0.5) * 0.3;
    const ff = new ForceField(m, { aromaticBonds: r.aromaticBonds });
    ff.relaxFully();
    ff.writeBack(m);
    const byId = new Map(m.atoms.map((a) => [a.id, a]));
    for (const b of m.bonds) {
      const A = byId.get(b.a)!, B = byId.get(b.b)!;
      if (A.symbol === 'C' && B.symbol === 'C') {
        expect(Math.hypot(A.x - B.x, A.y - B.y, A.z - B.z)).toBeCloseTo(1.39, 1);
      }
    }
    // planarity: every atom within 0.05 Å of the ring plane
    const c = m.atoms.filter((a) => a.symbol === 'C');
    const n = [0, 0, 0];
    const v1 = [c[1].x - c[0].x, c[1].y - c[0].y, c[1].z - c[0].z], v2 = [c[2].x - c[0].x, c[2].y - c[0].y, c[2].z - c[0].z];
    n[0] = v1[1] * v2[2] - v1[2] * v2[1]; n[1] = v1[2] * v2[0] - v1[0] * v2[2]; n[2] = v1[0] * v2[1] - v1[1] * v2[0];
    const ln = Math.hypot(...n);
    for (const a of m.atoms) {
      const d = ((a.x - c[0].x) * n[0] + (a.y - c[0].y) * n[1] + (a.z - c[0].z) * n[2]) / ln;
      expect(Math.abs(d)).toBeLessThan(0.05);
    }
  });
});

describe('aromatic rings', () => {
  it('reports the aromatic rings of naphthalene as atom-id lists', async () => {
    const m = await modelFromSmiles('c1ccc2ccccc2c1');
    const r = await analyze(m);
    expect(r.aromaticRings.length).toBe(2);
    expect(r.aromaticRings.every((ring) => ring.length === 6)).toBe(true);
    const ids = new Set(m.atoms.map((a) => a.id));
    expect(r.aromaticRings.flat().every((id) => ids.has(id))).toBe(true);
    expect(r.aromaticBonds.size).toBe(11);
  });
});
