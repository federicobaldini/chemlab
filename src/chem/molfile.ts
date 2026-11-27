import type { MoleculeModel } from './model';

/**
 * Serializes the model as a V3000 Molfile (no 999-atom limit).
 * Atoms appear in the same order as `m.atoms`.
 */
export function toMolfileV3000(m: MoleculeModel, title = 'chemlab'): string {
  const idx = new Map(m.atoms.map((a, i) => [a.id, i + 1]));
  const f = (v: number) => v.toFixed(4);
  const lines: string[] = [
    title,
    '  chemlab 00000000003D',
    '',
    '  0  0  0     0  0            999 V3000',
    'M  V30 BEGIN CTAB',
    `M  V30 COUNTS ${m.atoms.length} ${m.bonds.length} 0 0 0`,
    'M  V30 BEGIN ATOM',
  ];
  m.atoms.forEach((a, i) => {
    const chg = a.charge ? ` CHG=${a.charge}` : '';
    lines.push(`M  V30 ${i + 1} ${a.symbol} ${f(a.x)} ${f(a.y)} ${f(a.z)} 0${chg}`);
  });
  lines.push('M  V30 END ATOM');
  if (m.bonds.length) {
    lines.push('M  V30 BEGIN BOND');
    m.bonds.forEach((b, i) => {
      lines.push(`M  V30 ${i + 1} ${b.order} ${idx.get(b.a)} ${idx.get(b.b)}`);
    });
    lines.push('M  V30 END BOND');
  }
  lines.push('M  V30 END CTAB', 'M  END');
  return lines.join('\n') + '\n';
}

/** XYZ format (coordinates only), handy for exporting to quantum chemistry programs. */
export function toXYZ(m: MoleculeModel, comment = 'chemlab'): string {
  const lines = [String(m.atoms.length), comment];
  for (const a of m.atoms) {
    lines.push(`${a.symbol.padEnd(3)} ${a.x.toFixed(5).padStart(12)} ${a.y.toFixed(5).padStart(12)} ${a.z.toFixed(5).padStart(12)}`);
  }
  return lines.join('\n') + '\n';
}

/** Molecular formula in Hill notation (C, H, then alphabetical), with net charge. */
export function hillFormula(m: MoleculeModel, implicitH: Map<number, number> = new Map()): string {
  const counts = new Map<string, number>();
  let charge = 0;
  for (const a of m.atoms) {
    counts.set(a.symbol, (counts.get(a.symbol) ?? 0) + 1);
    charge += a.charge;
  }
  for (const n of implicitH.values()) counts.set('H', (counts.get('H') ?? 0) + n);
  const keys = [...counts.keys()].sort();
  const order = counts.has('C') ? ['C', ...(counts.has('H') ? ['H'] : []), ...keys.filter((k) => k !== 'C' && k !== 'H')] : keys;
  const sub = (n: number) => (n === 1 ? '' : String(n).replace(/\d/g, (d) => '₀₁₂₃₄₅₆₇₈₉'[Number(d)]));
  let f = order.map((k) => k + sub(counts.get(k)!)).join('');
  if (charge) f += (Math.abs(charge) === 1 ? '' : Math.abs(charge)) + (charge > 0 ? '⁺' : '⁻');
  return f;
}
