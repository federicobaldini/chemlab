import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { beforeAll, describe, expect, it } from 'vitest';
import { analyze, setRDKitWasmLocation } from './rdkit';
import { modelFromSmiles, setOCLResourceLoader } from './ocl';
import { UFF } from './uff';
import { Dynamics, KB, KCAL_A3_TO_ATM } from './dynamics';
import { emptyModel, fragmentOf, mergeModels, packCopies, type MoleculeModel } from './model';
import { applyContact, findContact, protonIds, reactiveFlags, reactivePairs } from './reactivity';

beforeAll(() => {
  setRDKitWasmLocation(() => resolve('node_modules/@rdkit/rdkit/dist/RDKit_minimal.wasm'));
  setOCLResourceLoader(async () => readFileSync(resolve('node_modules/openchemlib/dist/resources.json'), 'utf8'));
});

const box = (size: number) => ({ center: [0, 0, 0] as [number, number, number], size });

async function gas(smiles: string, count: number, size: number): Promise<MoleculeModel> {
  const m = emptyModel();
  const one = await modelFromSmiles(smiles);
  expect(packCopies(m, one, count, box(size))).toBe(count);
  return m;
}

describe('molecular dynamics', () => {
  it('conserves energy without thermostat (NVE)', async () => {
    const m = await modelFromSmiles('CCO');
    const ff = new UFF(m, { vdwCutoff: Infinity });
    ff.relaxFully();
    const md = new Dynamics(ff, m, { friction: 0, timestep: 0.25 });
    md.randomizeVelocities(300);
    md.step(1);
    const e0 = md.kinetic() + md.potential;
    let maxDev = 0;
    for (let k = 0; k < 40; k++) {
      md.step(100);
      maxDev = Math.max(maxDev, Math.abs(md.kinetic() + md.potential - e0));
    }
    expect(maxDev).toBeLessThan(0.3);
  });

  it('holds the thermostat temperature', async () => {
    const m = await gas('O', 12, 16);
    const ff = new UFF(m);
    const md = new Dynamics(ff, m, { temperature: 400, box: box(16) });
    md.randomizeVelocities(400);
    md.step(4000);
    let sum = 0;
    for (let k = 0; k < 200; k++) {
      md.step(20);
      sum += md.kineticTemperature();
    }
    expect(Math.abs(sum / 200 - 400)).toBeLessThan(40);
  }, 30000);

  it('keeps every atom inside the container', async () => {
    const m = await gas('O', 8, 12);
    const ff = new UFF(m);
    const md = new Dynamics(ff, m, { temperature: 1500, box: box(12) });
    md.randomizeVelocities();
    md.step(3000);
    // soft walls: at 1500 K atoms may enter them by a few tenths of an Å
    for (let q = 0; q < ff.pos.length; q++) expect(Math.abs(ff.pos[q])).toBeLessThan(7);
  }, 30000);

  it('measures the pressure of argon on the walls (van der Waals equation)', async () => {
    const N = 60, L = 37, T = 300;
    const m = await gas('[Ar]', N, L);
    const ff = new UFF(m);
    const md = new Dynamics(ff, m, { temperature: T, box: box(L), timestep: 2, friction: 0.002 });
    md.randomizeVelocities();
    md.step(2000);
    md.takePressure();
    md.step(80000);
    const measured = md.takePressure()!;
    // At ~1.8 mol/L argon is not ideal: compare with the van der Waals equation
    // (a = 1.355 L²·bar/mol², b = 0.0320 L/mol), which the ideal-gas value exceeds by ~6%
    const rho = N / (6.02214e23 * L ** 3 * 1e-27); // mol/L
    const R = 0.083145; // L·bar/(mol·K)
    const vdw = ((rho * R * T) / (1 - rho * 0.032) - 1.355 * rho * rho) / 1.01325; // atm
    const ideal = ((N * KB * T) / L ** 3) * KCAL_A3_TO_ATM;
    expect(Math.abs(ideal - (rho * R * T) / 1.01325) / ideal).toBeLessThan(0.01); // unit sanity check
    expect(Math.abs(measured - vdw) / vdw).toBeLessThan(0.15);
  }, 60000);

  it('conserves energy through a reaction (no thermostat)', async () => {
    // two methyl radicals 4.5 Å apart, constant-energy dynamics: they attract, bond, and
    // the switch to the new topology must not create or destroy energy
    const a = await modelFromSmiles('[CH3]');
    const b = await modelFromSmiles('[CH3]');
    const ca = a.atoms.find((x) => x.symbol === 'C')!, cb = b.atoms.find((x) => x.symbol === 'C')!;
    const [dx, dy, dz] = [ca.x + 4.5 - cb.x, ca.y - cb.y, ca.z - cb.z];
    for (const x of b.atoms) {
      x.x += dx; x.y += dy; x.z += dz;
    }
    const m = mergeModels(a, b);
    let open = new Map((await analyze(m)).implicitH);
    const formed: [number, number][] = [];
    const build = () => {
      const flags = reactiveFlags(m, open);
      return new UFF(m, { reactivePairs: reactivePairs(m, flags), protons: protonIds(m, flags), morseBonds: formed, vdwCutoff: Infinity });
    };
    let ff = build();
    ff.relaxFully(); // relax each radical (they are too far apart to react yet)
    ff = build();
    const md = new Dynamics(ff, m, { friction: 0, timestep: 0.25 });
    md.randomizeVelocities(300);
    md.step(1);
    const e0 = md.kinetic() + md.potential;
    let contact: ReturnType<typeof findContact> = null;
    for (let k = 0; k < 400 && !contact; k++) {
      md.step(20, () => {
        ff.writeBack(m);
        contact = findContact(m, reactiveFlags(m, open));
        return contact != null;
      });
    }
    expect(contact).not.toBeNull();
    const c = contact!;
    ff.writeBack(m);
    applyContact(m, c, open);
    formed.push([c.a, c.b]);
    open = new Map((await analyze(m)).implicitH);
    ff = build();
    md.attach(ff, m, fragmentOf(m, c.a));
    expect(Math.abs(md.kinetic() + md.potential - e0)).toBeLessThan(0.05);
    md.step(2000);
    expect(Math.abs(md.kinetic() + md.potential - e0)).toBeLessThan(1);
    expect((await analyze(m)).smiles).toBe('CC');
  });

  it('lets methyl radicals react by themselves (no dragging)', async () => {
    const m = await gas('[CH3]', 6, 11);
    let open = new Map((await analyze(m)).implicitH);
    const formed: [number, number][] = [];
    const build = () => {
      const flags = reactiveFlags(m, open);
      return new UFF(m, { reactivePairs: reactivePairs(m, flags), protons: protonIds(m, flags), morseBonds: formed });
    };
    let ff = build();
    const md = new Dynamics(ff, m, { temperature: 300, box: box(11) });
    md.randomizeVelocities();
    let reactions = 0;
    for (let k = 0; k < 2000 && reactions < 3; k++) {
      let c: ReturnType<typeof findContact> = null;
      md.step(25, () => {
        ff.writeBack(m);
        c = findContact(m, reactiveFlags(m, open));
        return c != null;
      });
      ff.writeBack(m);
      if (!c) continue;
      applyContact(m, c, open);
      formed.push([c.a, c.b]);
      reactions++;
      open = new Map((await analyze(m)).implicitH);
      ff = build();
      md.attach(ff, m, fragmentOf(m, c.a));
    }
    expect(reactions).toBe(3);
    const r = await analyze(m);
    expect(r.smiles).toBe('CC.CC.CC');
  }, 60000);
});
