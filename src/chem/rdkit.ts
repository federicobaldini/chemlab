/**
 * RDKit (WebAssembly): chemical validation, implicit hydrogens, canonical SMILES,
 * InChI and descriptors.
 */
import initRDKitModule from '@rdkit/rdkit';
import type { MainModule as RDKitModule } from '@rdkit/rdkit';
import type { MoleculeModel } from './model';
import { hillFormula, toMolfileV3000 } from './molfile';

let modulePromise: Promise<RDKitModule> | null = null;
let wasmLocation = () => `${import.meta.env.BASE_URL}vendor/RDKit_minimal.wasm`;

/** Overrides the location of the .wasm file (used by the Node tests). */
export function setRDKitWasmLocation(fn: () => string): void {
  wasmLocation = fn;
}

export function loadRDKit(): Promise<RDKitModule> {
  if (!modulePromise) {
    modulePromise = initRDKitModule({
      locateFile: () => wasmLocation(),
    });
  }
  return modulePromise;
}

export interface AtomIssue {
  atomId: number;
  message: string;
  severity: 'error' | 'warning';
}

export interface Analysis {
  /** The molecule is chemically valid according to RDKit (sanitization succeeded). */
  valid: boolean;
  /** Implicit hydrogens (open valences) by atom id. */
  implicitH: Map<number, number>;
  /** Ids of aromatic bonds (RDKit aromaticity perception). */
  aromaticBonds: Set<number>;
  /** Aromatic rings as lists of atom ids (rings whose atoms are all aromatic). */
  aromaticRings: number[][];
  issues: AtomIssue[];
  /** Global errors (e.g. kekulization failed). */
  errors: string[];
  smiles: string | null;
  inchi: string | null;
  inchiKey: string | null;
  formula: string | null;
  /** Average molecular weight (g/mol), including implicit H. */
  mw: number | null;
  exactMass: number | null;
  fragments: number;
}

const VALENCE_RE = /Explicit valence for atom # ?(\d+) (\w+),? ?(\d+)?/i;

export async function analyze(m: MoleculeModel): Promise<Analysis> {
  const RDKit = await loadRDKit();
  const result: Analysis = {
    valid: false,
    implicitH: new Map(),
    aromaticBonds: new Set(),
    aromaticRings: [],
    issues: [],
    errors: [],
    smiles: null,
    inchi: null,
    inchiKey: null,
    formula: null,
    mw: null,
    exactMass: null,
    fragments: 0,
  };
  if (!m.atoms.length) {
    result.valid = true;
    return result;
  }
  const mb = toMolfileV3000(m);
  const logger = RDKit.set_log_capture('rdApp.*');
  let mol = RDKit.get_mol(mb, JSON.stringify({ removeHs: false }));
  const log = logger?.get_buffer() ?? '';
  logger?.delete();

  if (!mol || !mol.is_valid()) {
    mol?.delete();
    // Parse the log to find the offending atom.
    for (const line of log.split('\n')) {
      const vm = VALENCE_RE.exec(line);
      if (vm) {
        const i = Number(vm[1]);
        const atom = m.atoms[i];
        if (atom) {
          result.issues.push({
            atomId: atom.id,
            severity: 'error',
            message: `${atom.symbol}: too many bonds (valence ${vm[3] ?? '?'} not allowed)`,
          });
        }
      } else if (/kekulize/i.test(line)) {
        result.errors.push('Aromatic system cannot be kekulized');
      } else if (line.trim() && !/^\s*$/.test(line) && result.errors.length < 3) {
        const msg = line.replace(/^\[[^\]]*\]\s*/, '').trim();
        if (msg && !VALENCE_RE.test(msg)) result.errors.push(msg);
      }
    }
    if (!result.issues.length && !result.errors.length) {
      result.errors.push('Structure rejected by RDKit');
    }
    return result;
  }

  result.valid = true;
  try {
    const json = JSON.parse(mol.get_json());
    const atoms: { impHs?: number; z?: number }[] = json.molecules[0].atoms;
    const ext = (json.molecules[0].extensions ?? []).find((e: { name: string }) => e.name === 'rdkitRepresentation');
    for (const bi of (ext?.aromaticBonds ?? []) as number[]) {
      const id = m.bonds[bi]?.id;
      if (id != null) result.aromaticBonds.add(id);
    }
    const aromaticAtoms = new Set<number>((ext?.aromaticAtoms ?? []) as number[]);
    for (const ring of (ext?.atomRings ?? []) as number[][]) {
      if (ring.every((i) => aromaticAtoms.has(i))) result.aromaticRings.push(ring.map((i) => m.atoms[i].id));
    }
    atoms.forEach((a, i) => {
      const id = m.atoms[i]?.id;
      if (id != null && a.impHs) result.implicitH.set(id, a.impHs);
    });
    for (const [id, n] of result.implicitH) {
      const atom = m.atoms.find((a) => a.id === id)!;
      result.issues.push({
        atomId: id,
        severity: 'warning',
        message: `${atom.symbol}: ${n} open valence${n === 1 ? '' : 's'} (missing H or radical)`,
      });
    }
    // Canonical SMILES without explicit H
    const noH = RDKit.get_mol(mb, JSON.stringify({ removeHs: true }));
    result.smiles = noH?.get_smiles() ?? mol.get_smiles();
    try {
      result.inchi = noH?.get_inchi() || null;
      result.inchiKey = result.inchi ? RDKit.get_inchikey_for_inchi(result.inchi) : null;
    } catch {
      /* InChI is not available for some elements */
    }
    noH?.delete();
    const desc = JSON.parse(mol.get_descriptors());
    result.formula = hillFormula(m, result.implicitH);
    result.mw = desc.amw ?? null;
    result.exactMass = desc.exactmw ?? null;
    result.fragments = result.smiles ? result.smiles.split('.').length : 1;
  } finally {
    mol.delete();
  }
  return result;
}

/** Returns a description of the problem if the SMILES is invalid, otherwise null. */
export async function smilesProblem(smiles: string): Promise<string | null> {
  const RDKit = await loadRDKit();
  const logger = RDKit.set_log_capture('rdApp.*');
  const mol = RDKit.get_mol(smiles);
  const log = logger?.get_buffer() ?? '';
  logger?.delete();
  if (mol) {
    mol.delete();
    return null;
  }
  const vm = VALENCE_RE.exec(log);
  if (vm) return `atom ${vm[2]} #${Number(vm[1]) + 1} has too many bonds (valence ${vm[3] ?? '?'})`;
  if (/kekulize/i.test(log)) return 'aromatic system cannot be kekulized';
  const line = log.split('\n').map((l) => l.replace(/^\[[^\]]*\]\s*/, '').trim()).find(Boolean);
  return line || 'unrecognized syntax';
}
