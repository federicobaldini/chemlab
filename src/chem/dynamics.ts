/**
 * Molecular dynamics on top of any force field (UFF, VSEPR): atoms move under the forces
 * with real masses and velocities, a Langevin thermostat holds the temperature, and an
 * optional cubic container with soft walls fixes the volume. The pressure is measured from
 * the force the atoms exert on the walls, as in a real gas.
 *
 * Units: Å, fs, amu, kcal/mol, K. Integrator: BAOAB Langevin splitting (Leimkuhler &
 * Matthews, 2013), which reduces to velocity Verlet when the friction is zero.
 */
import { element } from './elements';
import type { Minimizer } from './minimizer';
import type { MoleculeModel } from './model';

/** Boltzmann constant (kcal/mol/K). */
export const KB = 0.0019872041;
/** (kcal/mol/Å) / amu → Å/fs². */
const ACC = 4.184e-4;
/** kcal/mol/Å³ → atm. */
export const KCAL_A3_TO_ATM = 68568.4;
/**
 * Safety cap on the displacement of an atom in one step (Å). Thermal motion stays far
 * below it (≈0.005 Å per 0.5 fs at 300 K); it only stops a rare blow-up from spreading.
 */
const MAX_STEP = 0.2;

export interface Box {
  center: [number, number, number];
  /** Edge length (Å). */
  size: number;
}

export interface DynamicsOptions {
  /** Time step (fs). 0.5 fs resolves X–H vibrations. */
  timestep?: number;
  /** Langevin friction (1/fs); 0 gives constant-energy (NVE) dynamics. */
  friction?: number;
  /** Thermostat temperature (K). */
  temperature?: number;
  box?: Box | null;
  /** Wall stiffness (kcal/mol/Å²). */
  wallK?: number;
}

export class Dynamics {
  timestep: number;
  friction: number;
  temperature: number;
  box: Box | null;
  wallK: number;
  /** Simulated time (fs). */
  time = 0;
  /** Potential energy of the last step, force field + walls (kcal/mol). */
  potential = 0;

  private ff!: Minimizer;
  private ids: number[] = [];
  private mass = new Float64Array(0);
  private vel = new Float64Array(0);
  private force = new Float64Array(0);
  /** Sum over steps of the total force on the walls (kcal/mol/Å), for the pressure. */
  private wallForceSum = 0;
  private wallSteps = 0;

  constructor(ff: Minimizer, model: MoleculeModel, opts: DynamicsOptions = {}) {
    this.timestep = opts.timestep ?? 0.5;
    this.friction = opts.friction ?? 0.01;
    this.temperature = opts.temperature ?? 300;
    this.box = opts.box ?? null;
    this.wallK = opts.wallK ?? 20;
    this.attach(ff, model);
  }

  /**
   * Switches to a new force field (e.g. after a bond formed), keeping the velocity of
   * every atom that still exists. New atoms start at rest.
   *
   * With `conserve`, the switch is made energy-conserving: the change in potential energy
   * at the current positions is taken from (or given to) the kinetic energy of those
   * atoms, e.g. the molecule that just formed. Without it, switching from the Morse
   * attraction to a UFF bond 0.5 Å from its rest length would inject ~100 kcal/mol.
   */
  attach(ff: Minimizer, model: MoleculeModel, conserve?: Iterable<number>): void {
    const before = this.potential;
    const old = new Map<number, [number, number, number]>();
    this.ids.forEach((id, i) => old.set(id, [this.vel[3 * i], this.vel[3 * i + 1], this.vel[3 * i + 2]]));
    this.ff = ff;
    this.ids = ff.ids;
    const n = ff.n;
    const symbol = new Map(model.atoms.map((a) => [a.id, a.symbol]));
    this.mass = Float64Array.from(this.ids.map((id) => element(symbol.get(id) ?? 'C').mass));
    this.vel = new Float64Array(3 * n);
    this.force = new Float64Array(3 * n);
    this.ids.forEach((id, i) => {
      const v = old.get(id);
      if (v && !ff.isFixed(i)) this.vel.set(v, 3 * i);
    });
    this.potential = this.computeForces();
    if (conserve && this.mass.length) this.transferEnergy(this.potential - before, new Set(conserve));
  }

  /** Removes `dE` (kcal/mol) of kinetic energy from the given atoms by rescaling them. */
  private transferEnergy(dE: number, ids: Set<number>): void {
    if (!Number.isFinite(dE) || dE === 0) return;
    let ke = 0;
    const idx: number[] = [];
    this.ids.forEach((id, i) => {
      if (!ids.has(id) || this.ff.isFixed(i)) return;
      idx.push(i);
      const v2 = this.vel[3 * i] ** 2 + this.vel[3 * i + 1] ** 2 + this.vel[3 * i + 2] ** 2;
      ke += (0.5 * this.mass[i] * v2) / ACC;
    });
    if (ke <= 0) return;
    // never below zero: if the switch costs more than they have, they simply stop
    const s = Math.sqrt(Math.max(0, (ke - dE) / ke));
    for (const i of idx) for (let k = 0; k < 3; k++) this.vel[3 * i + k] *= s;
  }

  /** Draws velocities from the Maxwell–Boltzmann distribution at temperature T. */
  randomizeVelocities(T = this.temperature): void {
    for (let i = 0; i < this.ids.length; i++) {
      if (this.ff.isFixed(i)) continue;
      const s = Math.sqrt((KB * T * ACC) / this.mass[i]);
      for (let k = 0; k < 3; k++) this.vel[3 * i + k] = s * gaussian();
    }
  }

  /** Forces (−∇E) from the force field and the walls; returns the potential energy. */
  private computeForces(): number {
    let E = this.ff.computeEnergy(true);
    const g = this.ff.gradient(), f = this.force, p = this.ff.pos;
    for (let q = 0; q < f.length; q++) f[q] = -g[q];
    if (this.box) {
      const half = this.box.size / 2, K = this.wallK;
      let wall = 0;
      for (let i = 0; i < this.ids.length; i++) {
        for (let k = 0; k < 3; k++) {
          const x = p[3 * i + k] - this.box.center[k];
          const over = x > half ? x - half : x < -half ? x + half : 0;
          if (!over) continue;
          E += 0.5 * K * over * over;
          f[3 * i + k] -= K * over;
          wall += Math.abs(K * over);
        }
      }
      this.wallForceSum += wall;
      this.wallSteps++;
    }
    return E;
  }

  /**
   * Advances up to `steps` time steps (BAOAB). When `stop` is given it is called every
   * `checkEvery` steps, and the integration ends early if it returns true (e.g. two atoms
   * reached bonding distance and the topology must change). Returns the steps done.
   */
  step(steps = 1, stop?: () => boolean, checkEvery = 2): number {
    const n = this.ids.length, dt = this.timestep, p = this.ff.pos, v = this.vel, f = this.force, m = this.mass;
    const c1 = Math.exp(-this.friction * dt), c2 = Math.sqrt(1 - c1 * c1);
    for (let s = 0; s < steps; s++) {
      for (let i = 0; i < n; i++) {
        if (this.ff.isFixed(i)) {
          v[3 * i] = v[3 * i + 1] = v[3 * i + 2] = 0;
          continue;
        }
        const a = (ACC / m[i]) * (dt / 2);
        const sigma = Math.sqrt((KB * this.temperature * ACC) / m[i]) * c2;
        const q = 3 * i;
        for (let k = 0; k < 3; k++) v[q + k] += a * f[q + k]; // B
        const speed = Math.hypot(v[q], v[q + 1], v[q + 2]) * dt;
        if (speed > MAX_STEP) for (let k = 0; k < 3; k++) v[q + k] *= MAX_STEP / speed;
        for (let k = 0; k < 3; k++) {
          p[q + k] += (dt / 2) * v[q + k]; // A
          v[q + k] = c1 * v[q + k] + sigma * gaussian(); // O
          p[q + k] += (dt / 2) * v[q + k]; // A
        }
      }
      this.potential = this.computeForces();
      for (let i = 0; i < n; i++) {
        if (this.ff.isFixed(i)) continue;
        const a = (ACC / m[i]) * (dt / 2);
        for (let k = 0; k < 3; k++) v[3 * i + k] += a * f[3 * i + k]; // B
      }
      this.time += dt;
      if (stop && (s + 1) % checkEvery === 0 && stop()) {
        steps = s + 1;
        break;
      }
    }
    // Safety net: a blow-up (e.g. two atoms dropped on top of each other) restarts the
    // velocities instead of propagating NaNs.
    if (!Number.isFinite(this.potential) || !v.every(Number.isFinite)) {
      v.fill(0);
      this.potential = this.computeForces();
    }
    return steps;
  }

  /** Kinetic energy (kcal/mol). */
  kinetic(): number {
    let ke = 0;
    for (let i = 0; i < this.ids.length; i++) {
      const vx = this.vel[3 * i], vy = this.vel[3 * i + 1], vz = this.vel[3 * i + 2];
      ke += 0.5 * this.mass[i] * (vx * vx + vy * vy + vz * vz);
    }
    return ke / ACC;
  }

  /** Instantaneous kinetic temperature (K). */
  kineticTemperature(): number {
    let free = 0;
    for (let i = 0; i < this.ids.length; i++) if (!this.ff.isFixed(i)) free++;
    return free ? (2 * this.kinetic()) / (3 * free * KB) : 0;
  }

  /**
   * Pressure on the walls (atm), averaged since the last call, or null without a box.
   * P = <total wall force> / wall area.
   */
  takePressure(): number | null {
    if (!this.box || !this.wallSteps) return null;
    const area = 6 * this.box.size * this.box.size;
    const p = (this.wallForceSum / this.wallSteps / area) * KCAL_A3_TO_ATM;
    this.wallForceSum = 0;
    this.wallSteps = 0;
    return p;
  }

  /** The force field the dynamics currently runs on. */
  get forceField(): Minimizer {
    return this.ff;
  }

  /** Velocity of an atom (Å/fs), for tests. */
  velocityOf(atomId: number): [number, number, number] | null {
    const i = this.ids.indexOf(atomId);
    return i < 0 ? null : [this.vel[3 * i], this.vel[3 * i + 1], this.vel[3 * i + 2]];
  }
}

let spare: number | null = null;
/** Standard normal random number (Box–Muller). */
function gaussian(): number {
  if (spare != null) {
    const s = spare;
    spare = null;
    return s;
  }
  let u = 0, w = 0;
  while (u === 0) u = Math.random();
  while (w === 0) w = Math.random();
  const r = Math.sqrt(-2 * Math.log(u));
  spare = r * Math.sin(2 * Math.PI * w);
  return r * Math.cos(2 * Math.PI * w);
}
