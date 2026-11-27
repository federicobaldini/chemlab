import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { beforeAll, describe, expect, it } from 'vitest';
import { analyze, setRDKitWasmLocation } from './rdkit';
import { modelFromSmiles, setOCLResourceLoader } from './ocl';
import { assignBondOrders, detectBonds, parseXYZ, perceiveBonds } from './perception';
import { addAtom, emptyModel } from './model';
import { toXYZ } from './molfile';

beforeAll(() => {
  setRDKitWasmLocation(() => resolve('node_modules/@rdkit/rdkit/dist/RDKit_minimal.wasm'));
  setOCLResourceLoader(async () => readFileSync(resolve('node_modules/openchemlib/dist/resources.json'), 'utf8'));
});

describe('bond perception from coordinates', () => {
  // Round trip: SMILES → 3D → XYZ (coordinates only) → perceived bonds → same canonical SMILES
  it.each([
    'O', 'CCO', 'O=C=O', 'C#C', 'CC#N', 'CC(=O)O', 'c1ccccc1', 'c1ccncc1', 'c1ccc2ccccc2c1',
    'CS(C)=O', 'CS(C)(=O)=O', 'OP(O)(O)=O', 'Cn1cnc2c1c(=O)n(C)c(=O)n2C', 'C=CC=C', 'FS(F)(F)(F)(F)F',
  ])('%s', async (smiles) => {
    const original = await modelFromSmiles(smiles);
    const expected = (await analyze(original)).smiles;
    const m = emptyModel();
    for (const a of parseXYZ(toXYZ(original))) addAtom(m, a.symbol, a);
    const res = perceiveBonds(m);
    expect(res.added).toBe(original.bonds.length);
    const r = await analyze(m);
    expect(r.valid).toBe(true);
    expect(r.implicitH.size).toBe(0);
    expect(r.smiles).toBe(expected);
  });

  it('does not bond atoms that are far apart', () => {
    const m = emptyModel();
    addAtom(m, 'C', { x: 0, y: 0, z: 0 });
    addAtom(m, 'C', { x: 2.2, y: 0, z: 0 });
    expect(detectBonds(m)).toHaveLength(0);
  });

  it('gives hydrogen a single neighbor', () => {
    const m = emptyModel();
    addAtom(m, 'H', { x: 0, y: 0, z: 0 });
    addAtom(m, 'C', { x: 1.05, y: 0, z: 0 });
    addAtom(m, 'C', { x: -1.1, y: 0, z: 0 });
    expect(detectBonds(m)).toHaveLength(1);
  });

  it('keeps existing bonds and their orders', () => {
    const m = emptyModel();
    const a = addAtom(m, 'C', { x: 0, y: 0, z: 0 });
    const b = addAtom(m, 'O', { x: 1.2, y: 0, z: 0 });
    m.bonds.push({ id: m.nextId++, a: a.id, b: b.id, order: 2 });
    expect(detectBonds(m)).toHaveLength(0);
    expect(assignBondOrders(m)).toBe(0);
  });

  it('parses XYZ with atomic numbers and lowercase symbols', () => {
    const atoms = parseXYZ('3\nwater\n8 0 0 0\nh 0.96 0 0\nH -0.24 0.93 0\n');
    expect(atoms.map((a) => a.symbol)).toEqual(['O', 'H', 'H']);
    expect(() => parseXYZ('2\nbad\nC 0 0 0\n')).toThrow(/expected 2 atoms/);
  });
});

describe('Molfile import', () => {
  it('keeps 3D coordinates from a V3000 Molfile', async () => {
    const { modelFromMolfile } = await import('./ocl');
    const { toMolfileV3000 } = await import('./molfile');
    const original = await modelFromSmiles('CC(=O)Oc1ccccc1C(=O)O');
    const m = await modelFromMolfile(toMolfileV3000(original));
    expect(m.atoms.length).toBe(original.atoms.length);
    // every imported atom sits on an original atom of the same element (OCL may reorder atoms)
    for (const a of m.atoms) {
      const nearest = Math.min(
        ...original.atoms.filter((o) => o.symbol === a.symbol).map((o) => Math.hypot(o.x - a.x, o.y - a.y, o.z - a.z)),
      );
      expect(nearest).toBeLessThan(1e-3);
    }
    expect((await analyze(m)).smiles).toBe((await analyze(original)).smiles);
  });
});
