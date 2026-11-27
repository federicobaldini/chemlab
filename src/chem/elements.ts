import raw from '../data/elements.json';

export interface ElementData {
  z: number;
  symbol: string;
  name: string;
  /** Standard atomic weight (u). */
  mass: number;
  /** CPK color (#RRGGBB). */
  color: string;
  /** Pauling electronegativity (null when undefined). */
  electronegativity: number | null;
  /** Single-bond covalent radius (Å). */
  covalentRadius: number;
  /** Van der Waals radius (Å). */
  vdwRadius: number;
  /** Chemical family (e.g. "Transition metal"). */
  block: string;
  config: string;
  oxidationStates: number[];
  state: string;
  period: number;
  /** IUPAC group 1-18; null for lanthanides and actinides. */
  group: number | null;
  /** Position in the periodic table grid (1-based). */
  x: number;
  y: number;
  /** Fields whose value is an estimate (no experimental data). */
  estimated: string[];
}

export const ELEMENT_SOURCES: Record<string, string> = raw.sources;
export const ELEMENTS: ElementData[] = raw.elements as ElementData[];

const bySymbol = new Map(ELEMENTS.map((e) => [e.symbol, e]));
const byZ = new Map(ELEMENTS.map((e) => [e.z, e]));

export function element(symbol: string): ElementData {
  const e = bySymbol.get(symbol);
  if (!e) throw new Error(`Unknown element: ${symbol}`);
  return e;
}

export function elementByZ(z: number): ElementData {
  const e = byZ.get(z);
  if (!e) throw new Error(`Invalid atomic number: ${z}`);
  return e;
}

export const FAMILY_LABELS: Record<string, string> = {
  'Alkali metal': 'Alkali metals',
  'Alkaline earth metal': 'Alkaline earth metals',
  'Transition metal': 'Transition metals',
  'Post-transition metal': 'Post-transition metals',
  Metalloid: 'Metalloids',
  Nonmetal: 'Nonmetals',
  Halogen: 'Halogens',
  'Noble gas': 'Noble gases',
  Lanthanide: 'Lanthanides',
  Actinide: 'Actinides',
};

/** Valence electrons of main-group elements (null for d/f metals). */
export function valenceElectrons(e: ElementData): number | null {
  if (e.z === 1) return 1;
  if (e.z === 2) return 2;
  if (e.group == null) return null;
  if (e.group <= 2) return e.group;
  if (e.group >= 13) return e.group - 10;
  return null;
}

/** Elements parameterized by the MMFF94 force field (organic / medicinal chemistry). */
export const MMFF_ELEMENTS = new Set([
  'H', 'C', 'N', 'O', 'F', 'Si', 'P', 'S', 'Cl', 'Br', 'I',
  'Li', 'Na', 'K', 'Mg', 'Ca', 'Fe', 'Cu', 'Zn',
]);
