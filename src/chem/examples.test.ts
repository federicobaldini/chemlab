import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { beforeAll, expect, it } from 'vitest';
import { analyze, setRDKitWasmLocation, smilesProblem } from './rdkit';
import { modelFromSmiles, setOCLResourceLoader } from './ocl';
import { EXAMPLE_GROUPS } from './examples';

beforeAll(() => {
  setRDKitWasmLocation(() => resolve('node_modules/@rdkit/rdkit/dist/RDKit_minimal.wasm'));
  setOCLResourceLoader(async () => readFileSync(resolve('node_modules/openchemlib/dist/resources.json'), 'utf8'));
});

const all = EXAMPLE_GROUPS.flatMap((g) => g.items.map((e) => [g.label, e.name, e.smiles] as const));

it.each(all)('%s › %s builds a valid 3D molecule', { timeout: 20000 }, async (group, _name, smiles) => {
  expect(await smilesProblem(smiles)).toBeNull();
  const m = await modelFromSmiles(smiles);
  const r = await analyze(m);
  expect(r.valid).toBe(true);
  // only the reactive species are allowed to have open valences
  if (!group.startsWith('Reactive')) expect(r.implicitH.size).toBe(0);
});
