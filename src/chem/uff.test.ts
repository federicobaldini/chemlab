import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { beforeAll, describe, expect, it } from 'vitest';
import { analyze, setRDKitWasmLocation } from './rdkit';
import { modelFromSmiles, setOCLResourceLoader } from './ocl';
import { assignUffTypes, canUseUFF, UFF } from './uff';
import { reactiveFlags, reactivePairs } from './reactivity';
import { mergeModels } from './model';
import { addAtom, addBond, emptyModel } from './model';

beforeAll(() => {
  setRDKitWasmLocation(() => resolve('node_modules/@rdkit/rdkit/dist/RDKit_minimal.wasm'));
  setOCLResourceLoader(async () => readFileSync(resolve('node_modules/openchemlib/dist/resources.json'), 'utf8'));
});

async function uffFor(smiles: string, opts: { vdwCutoff?: number } = {}) {
  const m = await modelFromSmiles(smiles);
  const r = await analyze(m);
  return { m, ff: new UFF(m, { aromaticBonds: r.aromaticBonds, ...opts }) };
}

describe('UFF', () => {
  // Minimized UFF energies (kcal/mol) computed with RDKit 2026.09 (UFFGetMoleculeForceField,
  // no vdW cutoff) for rigid molecules, so that every start geometry reaches the same minimum.
  it.each([
    ['CC', 0.1413],
    ['C=C', 0.1446],
    ['c1ccccc1', 10.5447],
    ['c1ccncc1', 10.4299],
    ['C1CC1', 267.2356],
    ['C1=CCC1', 41.0156],
    ['c1ccsc1', 32.9345],
    ['c1cc[nH]c1', 32.9461],
    ['CS(C)=O', -0.3841],
    ['CS(C)(=O)=O', -0.8801],
    ['C[Si](C)(C)C', -2.9992],
    ['c1ccc2ccccc2c1', 21.6975],
  ])('%s minimizes to the RDKit energy', async (smiles, expected) => {
    const { ff } = await uffFor(smiles, { vdwCutoff: Infinity });
    ff.relaxFully();
    expect(ff.computeEnergy(false)).toBeCloseTo(expected, 2);
  });

  it.each(['CC(N)=O', 'CP(C)C', 'CC(=O)Oc1ccccc1C(=O)O', 'FS(F)(F)F', 'Cl[Fe](Cl)(Cl)Cl', 'C1=CC1', 'OO'])(
    '%s: analytic gradient matches finite differences',
    async (smiles) => {
      const { ff } = await uffFor(smiles, { vdwCutoff: Infinity });
      // move away from the minimum so that every term contributes
      for (let q = 0; q < ff.pos.length; q++) ff.pos[q] += Math.sin(q * 1.3) * 0.1;
      ff.computeEnergy(true);
      const g = Float64Array.from(ff.gradient());
      const h = 1e-6;
      for (let q = 0; q < ff.pos.length; q++) {
        const x0 = ff.pos[q];
        ff.pos[q] = x0 + h;
        const ep = ff.computeEnergy(false);
        ff.pos[q] = x0 - h;
        const em = ff.computeEnergy(false);
        ff.pos[q] = x0;
        const num = (ep - em) / (2 * h);
        expect(Math.abs(num - g[q])).toBeLessThan(1e-3 * Math.max(1, Math.abs(num)));
      }
    },
  );

  it('Morse attraction between reactive pairs: gradient matches finite differences', async () => {
    const a = await modelFromSmiles('[CH3]');
    const b = await modelFromSmiles('[CH3]');
    for (const x of b.atoms) x.x += 3;
    const m = mergeModels(a, b);
    const r = await analyze(m);
    const pairs = reactivePairs(m, reactiveFlags(m, new Map(r.implicitH)));
    expect(pairs).toHaveLength(1);
    const ff = new UFF(m, { reactivePairs: pairs, vdwCutoff: Infinity });
    expect(ff.energyTerms().reactive).toBeLessThan(0);
    ff.computeEnergy(true);
    const g = Float64Array.from(ff.gradient());
    const h = 1e-6;
    for (let q = 0; q < ff.pos.length; q++) {
      const x0 = ff.pos[q];
      ff.pos[q] = x0 + h;
      const ep = ff.computeEnergy(false);
      ff.pos[q] = x0 - h;
      const em = ff.computeEnergy(false);
      ff.pos[q] = x0;
      expect(Math.abs((ep - em) / (2 * h) - g[q])).toBeLessThan(1e-3 * Math.max(1, Math.abs(g[q])));
    }
  });

  it('assigns the expected atom types', async () => {
    const m = await modelFromSmiles('CC(N)=O');
    const r = await analyze(m);
    const { labels } = assignUffTypes(m, r.aromaticBonds);
    const bySymbol = (s: string) => labels.filter((_, i) => m.atoms[i].symbol === s).sort();
    expect(bySymbol('C')).toEqual(['C_3', 'C_R']);
    expect(bySymbol('N')).toEqual(['N_R']);
    expect(bySymbol('O')).toEqual(['O_R']);
    expect(bySymbol('H').every((l) => l === 'H_')).toBe(true);
  });

  it('picks metal types from the coordination number', () => {
    const m = emptyModel();
    const fe = addAtom(m, 'Fe', { x: 0, y: 0, z: 0 });
    const dirs = [[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]];
    for (const [x, y, z] of dirs) addBond(m, fe.id, addAtom(m, 'F', { x: 2 * x, y: 2 * y, z: 2 * z }).id);
    expect(assignUffTypes(m).labels[0]).toBe('Fe6+2');
  });

  it('makes four-coordinate platinum square planar', async () => {
    const { m, ff } = await uffFor('Cl[Pt-2](Cl)(Cl)Cl');
    expect(ff.labels[m.atoms.findIndex((a) => a.symbol === 'Pt')]).toBe('Pt4+2');
    ff.relaxFully();
    ff.writeBack(m);
    const pt = m.atoms.find((a) => a.symbol === 'Pt')!;
    const cl = m.atoms.filter((a) => a.symbol === 'Cl');
    const angles: number[] = [];
    for (let i = 0; i < 4; i++)
      for (let j = i + 1; j < 4; j++) {
        const u = [cl[i].x - pt.x, cl[i].y - pt.y, cl[i].z - pt.z], v = [cl[j].x - pt.x, cl[j].y - pt.y, cl[j].z - pt.z];
        angles.push((Math.acos((u[0] * v[0] + u[1] * v[1] + u[2] * v[2]) / (Math.hypot(...u) * Math.hypot(...v))) * 180) / Math.PI);
      }
    expect(angles.filter((a) => Math.abs(a - 90) < 3)).toHaveLength(4);
    expect(angles.filter((a) => Math.abs(a - 180) < 3)).toHaveLength(2);
  });

  it('keeps the VSEPR shape of hypervalent centers (XeF4 square planar)', async () => {
    const { m, ff } = await uffFor('F[Xe](F)(F)F');
    ff.relaxFully();
    ff.writeBack(m);
    const xe = m.atoms.find((a) => a.symbol === 'Xe')!;
    const f = m.atoms.filter((a) => a.symbol === 'F');
    const angles: number[] = [];
    for (let i = 0; i < 4; i++)
      for (let j = i + 1; j < 4; j++) {
        const u = [f[i].x - xe.x, f[i].y - xe.y, f[i].z - xe.z], v = [f[j].x - xe.x, f[j].y - xe.y, f[j].z - xe.z];
        angles.push((Math.acos((u[0] * v[0] + u[1] * v[1] + u[2] * v[2]) / (Math.hypot(...u) * Math.hypot(...v))) * 180) / Math.PI);
      }
    expect(angles.filter((a) => Math.abs(a - 90) < 3)).toHaveLength(4);
    expect(angles.filter((a) => Math.abs(a - 180) < 3)).toHaveLength(2);
  });

  it('covers the periodic table up to lawrencium', () => {
    const m = emptyModel();
    addAtom(m, 'Lr', { x: 0, y: 0, z: 0 });
    expect(canUseUFF(m).ok).toBe(true);
    addAtom(m, 'Og', { x: 3, y: 0, z: 0 });
    expect(canUseUFF(m)).toEqual({ ok: false, reason: 'UFF has no parameters for: Og' });
  });
});
