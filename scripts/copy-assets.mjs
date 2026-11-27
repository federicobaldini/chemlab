// Copies into public/ the binary/data files of the chemistry libraries
// that the browser downloads at runtime.
import { copyFileSync, mkdirSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';

const root = join(dirname(fileURLToPath(import.meta.url)), '..');
const out = join(root, 'public', 'vendor');
mkdirSync(out, { recursive: true });

const files = [
  ['node_modules/@rdkit/rdkit/dist/RDKit_minimal.wasm', 'RDKit_minimal.wasm'],
  ['node_modules/openchemlib/dist/resources.json', 'ocl-resources.json'],
];
for (const [src, dst] of files) {
  copyFileSync(join(root, src), join(out, dst));
}
console.log('chemlab: assets copied to public/vendor');
