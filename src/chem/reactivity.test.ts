import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { beforeAll, describe, expect, it } from 'vitest';
import { analyze, setRDKitWasmLocation } from './rdkit';
import { modelFromSmiles, setOCLResourceLoader } from './ocl';
import { applyContact, findContact, reactiveFlags } from './reactivity';
import { addAtom, addBond, emptyModel, mergeModels } from './model';

beforeAll(() => {
  setRDKitWasmLocation(() => resolve('node_modules/@rdkit/rdkit/dist/RDKit_minimal.wasm'));
  setOCLResourceLoader(async () => readFileSync(resolve('node_modules/openchemlib/dist/resources.json'), 'utf8'));
});

/** Puts molecule B so that its atom `bSymbol` sits `gap` Å from atom `aSymbol` of A. */
async function pair(a: string, aSymbol: string, b: string, bSymbol: string, gap: number) {
  const A = await modelFromSmiles(a);
  const B = await modelFromSmiles(b);
  const pa = A.atoms.find((x) => x.symbol === aSymbol)!;
  const pb = B.atoms.find((x) => x.symbol === bSymbol)!;
  // move B so that pb lands on pa + gap along +x
  const dx = pa.x + gap - pb.x, dy = pa.y - pb.y, dz = pa.z - pb.z;
  for (const x of B.atoms) {
    x.x += dx; x.y += dy; x.z += dz;
  }
  const m = mergeModels(A, B);
  const r = await analyze(m);
  return { m, open: new Map(r.implicitH) };
}

describe('bond on contact', () => {
  it('joins two methyl radicals into ethane', async () => {
    const { m, open } = await pair('[CH3]', 'C', '[CH3]', 'C', 1.7);
    const c = findContact(m, reactiveFlags(m, open));
    expect(c?.kind).toBe('radical');
    applyContact(m, c!, open);
    const r = await analyze(m);
    expect(r.smiles).toBe('CC');
    expect(r.implicitH.size).toBe(0);
  });

  it('protonates water to hydronium', async () => {
    const { m, open } = await pair('O', 'O', '[H+]', 'H', 1.2);
    const c = findContact(m, reactiveFlags(m, open));
    expect(c?.kind).toBe('proton');
    applyContact(m, c!, open);
    expect((await analyze(m)).smiles).toBe('[OH3+]');
  });

  it('neutralizes hydroxide with a proton', async () => {
    const { m, open } = await pair('[OH-]', 'O', '[H+]', 'H', 1.2);
    applyContact(m, findContact(m, reactiveFlags(m, open))!, open);
    expect((await analyze(m)).smiles).toBe('O');
  });

  it('leaves saturated molecules alone, even when touching', async () => {
    const { m, open } = await pair('CCO', 'O', 'CC(=O)O', 'O', 1.5);
    expect(findContact(m, reactiveFlags(m, open))).toBeNull();
  });

  it('never bonds two atoms of the same molecule (no accidental ring closure)', async () => {
    // a bent C4 skeleton without hydrogens: the chain ends are 1.6 Å apart
    const m = emptyModel();
    const pts = [[0, 0, 0], [1.5, 0, 0], [1.5, 1.5, 0], [0, 1.6, 0]];
    const ids = pts.map(([x, y, z]) => addAtom(m, 'C', { x, y, z }).id);
    for (let i = 0; i < 3; i++) addBond(m, ids[i], ids[i + 1]);
    const r = await analyze(m);
    expect(findContact(m, reactiveFlags(m, new Map(r.implicitH)))).toBeNull();
  });

  it('does nothing when the radicals are still far apart', async () => {
    const { m, open } = await pair('[CH3]', 'C', '[OH]', 'O', 3.5);
    expect(findContact(m, reactiveFlags(m, open))).toBeNull();
  });
});
