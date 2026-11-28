/**
 * Shared machinery for the force fields: particle bookkeeping (one particle per atom,
 * addressed by atom id), fixed atoms, and FIRE minimization.
 */
import type { MoleculeModel } from './model';

export abstract class Minimizer {
  /** Number of particles (equal to the number of atoms). */
  readonly n: number;
  readonly ids: number[];
  protected index: Map<number, number>;
  pos: Float64Array;
  protected vel: Float64Array;
  protected grad: Float64Array;
  protected fixed: Uint8Array;

  // FIRE state
  private dt = 0.02;
  private alpha = 0.1;
  private nPositive = 0;

  constructor(model: MoleculeModel) {
    const atoms = model.atoms;
    this.n = atoms.length;
    this.ids = atoms.map((a) => a.id);
    this.index = new Map(atoms.map((a, i) => [a.id, i]));
    this.pos = new Float64Array(this.n * 3);
    this.vel = new Float64Array(this.n * 3);
    this.grad = new Float64Array(this.n * 3);
    this.fixed = new Uint8Array(this.n);
    atoms.forEach((a, i) => {
      this.pos[3 * i] = a.x;
      this.pos[3 * i + 1] = a.y;
      this.pos[3 * i + 2] = a.z;
    });
  }

  /** Energy and gradient (into this.grad) at the current positions. */
  abstract computeEnergy(withGradient?: boolean): number;

  setFixed(atomId: number, fixed: boolean): void {
    const i = this.index.get(atomId);
    if (i != null) this.fixed[i] = fixed ? 1 : 0;
  }

  setPosition(atomId: number, x: number, y: number, z: number): void {
    const i = this.index.get(atomId);
    if (i == null) return;
    this.pos[3 * i] = x;
    this.pos[3 * i + 1] = y;
    this.pos[3 * i + 2] = z;
  }

  /** Copies the atom positions back into the model. */
  writeBack(model: MoleculeModel): void {
    for (const a of model.atoms) {
      const i = this.index.get(a.id);
      if (i == null) continue;
      a.x = this.pos[3 * i];
      a.y = this.pos[3 * i + 1];
      a.z = this.pos[3 * i + 2];
    }
  }

  /** Positions by atom id. */
  coordinates(): Map<number, [number, number, number]> {
    const out = new Map<number, [number, number, number]>();
    this.ids.forEach((id, i) => out.set(id, [this.pos[3 * i], this.pos[3 * i + 1], this.pos[3 * i + 2]]));
    return out;
  }

  /** Resets the minimizer "memory" (call after changing the geometry from outside). */
  resetDynamics(): void {
    this.vel.fill(0);
    this.dt = 0.02;
    this.alpha = 0.1;
    this.nPositive = 0;
  }

  /**
   * FIRE minimization (Bitzek et al., PRL 2006). Returns the final energy and the
   * largest gradient component.
   */
  minimize(maxSteps = 200, gradTol = 0.05): { energy: number; maxGrad: number; steps: number } {
    const DT_MAX = 0.08, F_INC = 1.1, F_DEC = 0.5, ALPHA0 = 0.1, F_ALPHA = 0.99, N_MIN = 5, MAX_MOVE = 0.15;
    const p = this.pos, v = this.vel, g = this.grad, n = this.n;
    let E = 0, maxGrad = 0, step = 0;
    for (; step < maxSteps; step++) {
      E = this.computeEnergy(true);
      for (let i = 0; i < n; i++) if (this.fixed[i]) g[3 * i] = g[3 * i + 1] = g[3 * i + 2] = 0;
      maxGrad = 0;
      let P = 0, vn = 0, fn = 0;
      for (let q = 0; q < 3 * n; q++) {
        const f = -g[q];
        maxGrad = Math.max(maxGrad, Math.abs(f));
        P += f * v[q];
        vn += v[q] * v[q];
        fn += f * f;
      }
      if (maxGrad < gradTol) break;
      vn = Math.sqrt(vn);
      fn = Math.sqrt(fn) || 1;
      for (let q = 0; q < 3 * n; q++) v[q] = (1 - this.alpha) * v[q] + (this.alpha * vn * -g[q]) / fn;
      if (P > 0) {
        if (++this.nPositive > N_MIN) {
          this.dt = Math.min(this.dt * F_INC, DT_MAX);
          this.alpha *= F_ALPHA;
        }
      } else {
        this.nPositive = 0;
        this.dt *= F_DEC;
        this.alpha = ALPHA0;
        v.fill(0);
      }
      for (let i = 0; i < n; i++) {
        if (this.fixed[i]) continue;
        // semi-implicit Euler (unit mass), with a cap on the displacement per step
        v[3 * i] -= this.dt * g[3 * i];
        v[3 * i + 1] -= this.dt * g[3 * i + 1];
        v[3 * i + 2] -= this.dt * g[3 * i + 2];
        let dx = this.dt * v[3 * i], dy = this.dt * v[3 * i + 1], dz = this.dt * v[3 * i + 2];
        const len = Math.hypot(dx, dy, dz);
        if (len > MAX_MOVE) {
          const s = MAX_MOVE / len;
          dx *= s; dy *= s; dz *= s;
        }
        p[3 * i] += dx; p[3 * i + 1] += dy; p[3 * i + 2] += dz;
      }
    }
    return { energy: E, maxGrad, steps: step };
  }

  /** Minimizes until converged (or until the step budget runs out). */
  relaxFully(): void {
    this.resetDynamics();
    for (let k = 0; k < 10; k++) if (this.minimize(500, 1e-4).maxGrad < 1e-4) break;
    this.resetDynamics();
  }

  /** Whether the particle at index `i` is held fixed. */
  isFixed(i: number): boolean {
    return this.fixed[i] === 1;
  }

  /** Gradient computed by the last computeEnergy(true). */
  gradient(): Float64Array {
    return this.grad;
  }
}
