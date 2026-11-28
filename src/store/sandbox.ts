import { computed, reactive, ref, shallowRef, watch } from 'vue';
import {
  addAtom,
  appendModel,
  placeBeside,
  type Atom,
  addBond,
  atomById,
  cloneModel,
  emptyModel,
  centroid,
  packCopies,
  findBond,
  fragmentOf,
  neighbors,
  removeAtom,
  removeBond,
  type BondOrder,
  type MoleculeModel,
} from '../chem/model';
import { ForceField } from '../chem/forcefield';
import type { Minimizer } from '../chem/minimizer';
import { canUseUFF, UFF } from '../chem/uff';
import { freeDirections, idealBondLength, placeNewAtom } from '../chem/geometry';
import { analyze, smilesProblem, type Analysis } from '../chem/rdkit';
import { canUseMMFF, modelFromMolfile, modelFromSmiles, optimizeMMFF, regenerate3D } from '../chem/ocl';
import { assignBondOrders, detectBonds, parseXYZ, perceiveBonds } from '../chem/perception';
import { applyContact, CONTACT_REACH, findContact, protonIds, reactiveFlags, reactivePairs, type Contact } from '../chem/reactivity';
import { Dynamics, KB, KCAL_A3_TO_ATM } from '../chem/dynamics';
import { toMolfileV3000, toXYZ } from '../chem/molfile';
import type { DisplayStyle } from '../render/viewer';

export type Tool = 'move' | 'add' | 'bond' | 'erase';

/** Force field for "Optimize geometry": 'auto' tries MMFF94s+, then UFF. */
export type Optimizer = 'auto' | 'mmff' | 'uff';

/** What loading a molecule does: replace the scene or add the molecule next to it. */
export type LoadMode = 'replace' | 'add';

/** Dragging an atom: the atom alone, its whole molecule (translate) or a rotation of it. */
export type DragMode = 'atom' | 'translate' | 'rotate';

export interface Toast {
  id: number;
  text: string;
  kind: 'info' | 'success' | 'warning' | 'error';
}

const MAX_UNDO = 100;

function createSandbox() {
  /** The model is mutated in place; `geometryVersion`/`topologyVersion` signal changes. */
  const model = shallowRef<MoleculeModel>(emptyModel());
  const topologyVersion = ref(0);
  const geometryVersion = ref(0);

  const ui = reactive({
    tool: 'add' as Tool,
    element: 'C',
    bondOrder: 1 as BondOrder,
    style: 'ballstick' as DisplayStyle,
    livePhysics: true,
    optimizer: 'auto' as Optimizer,
    loadMode: 'replace' as LoadMode,
    bondOnContact: true,
    showGrid: true,
    busy: '' as string,
  });

  const selection = reactive({
    atoms: new Set<number>(),
    bonds: new Set<number>(),
    /** First atom picked with the "bond" tool. */
    bondStart: null as number | null,
  });

  const hover = reactive({
    atom: null as number | null,
    bond: null as number | null,
    x: 0,
    y: 0,
  });

  const analysis = shallowRef<Analysis | null>(null);
  const energy = ref<{ method: string; value: number | null; note?: string } | null>(null);
  const toasts = ref<Toast[]>([]);
  /** Incremented to ask the viewer to frame the whole scene. */
  const fitRequest = ref(0);

  /** Molecular dynamics settings. */
  const sim = reactive({
    running: false,
    /** Thermostat temperature (K). */
    temperature: 300,
    /** Closed cubic container (fixed volume); off = open space. */
    box: true,
    /** Container edge (Å). */
    boxSize: 24,
    center: [0, 0, 0] as [number, number, number],
    /** The container is shown once the simulation has been used. */
    used: false,
  });
  /** Live readings of the simulation. */
  const simStats = reactive({
    /** Simulated time (ps). */
    time: 0,
    temperature: 0,
    /**
     * Pressure on the walls (atm), averaged since the conditions (temperature, volume,
     * number of molecules) last changed: in a small system it fluctuates a lot.
     */
    pressure: null as number | null,
    /** Ideal-gas pressure N k T / V for the same molecules (atm). */
    idealPressure: null as number | null,
    molecules: 0,
    reactions: 0,
  });
  /** Time series for the charts: simulated time (ps), temperature (K), pressure (atm). */
  const simHistory = shallowRef<{ t: number; T: number; P: number | null }[]>([]);
  /** Open valences by atom id (from RDKit), kept up to date between analyses. */
  let openValence = new Map<number, number>();
  /**
   * Bonds formed by bond-on-contact (atom-id pairs). UFF keeps them as Morse bonds, so the
   * reaction conserves energy and releases the bond energy as heat.
   */
  let reactedBonds: [number, number][] = [];
  let toastId = 0;

  function toast(text: string, kind: Toast['kind'] = 'info', ms = 3500) {
    const id = ++toastId;
    toasts.value = [...toasts.value, { id, text, kind }];
    setTimeout(() => (toasts.value = toasts.value.filter((t) => t.id !== id)), ms);
  }

  // ------------------------------------------------------------ undo/redo
  const undoStack: MoleculeModel[] = [];
  const redoStack: MoleculeModel[] = [];
  const canUndo = ref(false);
  const canRedo = ref(false);

  function snapshot() {
    undoStack.push(cloneModel(model.value));
    if (undoStack.length > MAX_UNDO) undoStack.shift();
    redoStack.length = 0;
    canUndo.value = true;
    canRedo.value = false;
  }

  function undo() {
    const prev = undoStack.pop();
    if (!prev) return;
    redoStack.push(cloneModel(model.value));
    replaceModel(prev, false);
    canUndo.value = undoStack.length > 0;
    canRedo.value = true;
  }

  function redo() {
    const next = redoStack.pop();
    if (!next) return;
    undoStack.push(cloneModel(model.value));
    replaceModel(next, false);
    canUndo.value = true;
    canRedo.value = redoStack.length > 0;
  }

  // ------------------------------------------------------------ change tracking
  let analysisTimer: ReturnType<typeof setTimeout> | null = null;
  let analysisSeq = 0;

  function scheduleAnalysis() {
    if (analysisTimer) clearTimeout(analysisTimer);
    analysisTimer = setTimeout(async () => {
      const seq = ++analysisSeq;
      try {
        const r = await analyze(model.value);
        if (seq === analysisSeq) {
          analysis.value = r;
          openValence = new Map(r.implicitH);
          // aromaticity and reactivity flags are part of the force field: rebuild it
          ff = null;
        }
      } catch (e) {
        console.error(e);
      }
    }, 120);
  }

  /** Call after every topology change (atoms/bonds/charges). */
  function topologyChanged() {
    ff = null;
    energy.value = null;
    // prune the selection
    const ids = new Set(model.value.atoms.map((a) => a.id));
    for (const id of [...selection.atoms]) if (!ids.has(id)) selection.atoms.delete(id);
    const bids = new Set(model.value.bonds.map((b) => b.id));
    for (const id of [...selection.bonds]) if (!bids.has(id)) selection.bonds.delete(id);
    if (selection.bondStart != null && !ids.has(selection.bondStart)) selection.bondStart = null;
    if (hover.atom != null && !ids.has(hover.atom)) hover.atom = null;
    if (hover.bond != null && !bids.has(hover.bond)) hover.bond = null;
    topologyVersion.value++;
    geometryVersion.value++;
    scheduleAnalysis();
  }

  function geometryChanged() {
    geometryVersion.value++;
  }

  function replaceModel(m: MoleculeModel, recordUndo = true) {
    if (recordUndo) snapshot();
    selection.atoms.clear();
    selection.bonds.clear();
    selection.bondStart = null;
    model.value = m;
    topologyChanged();
  }

  // reactivity flags are baked into the force field
  watch(
    () => ui.bondOnContact,
    () => (ff = null),
  );

  // ------------------------------------------------------------ live physics
  /** Live-physics engine: UFF when it covers every element, else the VSEPR model. */
  let ff: Minimizer | null = null;
  /** Relaxation frames left after an edit. */
  let settleFrames = 0;
  let dragAtom: number | null = null;
  /** Atoms moved by the drag (one atom, or a whole molecule). */
  let dragSet = new Set<number>();
  /**
   * Atoms held fixed by the physics while dragging. When translating a molecule only the
   * grabbed atom is held, so the rest can turn freely (e.g. a radical facing its partner).
   */
  let dragFixed = new Set<number>();
  let dragMode: DragMode = 'atom';
  let animation: { from: Map<number, [number, number, number]>; to: Map<number, [number, number, number]>; t: number; dur: number } | null = null;

  function buildForceField(): { engine: Minimizer; name: 'UFF' | 'VSEPR' } {
    const aromaticBonds = analysis.value?.aromaticBonds;
    if (canUseUFF(model.value).ok) {
      try {
        const flags = ui.bondOnContact ? reactiveFlags(model.value, openValence) : new Map<number, number>();
        const exists = (a: number, b: number) => !!findBond(model.value, a, b);
        reactedBonds = reactedBonds.filter(([a, b]) => exists(a, b));
        const opts = {
          aromaticBonds,
          reactivePairs: reactivePairs(model.value, flags),
          protons: protonIds(model.value, flags),
          morseBonds: reactedBonds,
        };
        return { engine: new UFF(model.value, opts), name: 'UFF' };
      } catch (e) {
        console.warn('UFF setup failed, using the VSEPR force field', e);
      }
    }
    return { engine: new ForceField(model.value, { aromaticBonds }), name: 'VSEPR' };
  }

  function getFF(): Minimizer {
    if (!ff) {
      ff = buildForceField().engine;
      // the force field can be rebuilt mid-drag (e.g. after a bond forms): keep the grip
      for (const id of dragFixed) ff.setFixed(id, true);
    }
    return ff;
  }

  function settle(frames = 45) {
    if (!ui.livePhysics) return;
    const f = getFF();
    // sync the force field positions with the model
    for (const a of model.value.atoms) f.setPosition(a.id, a.x, a.y, a.z);
    f.resetDynamics();
    settleFrames = Math.max(settleFrames, frames);
  }

  /** Advances the simulation: called every frame by the viewer. */
  function tick(dt: number) {
    if (sim.running && !animation) {
      simTick();
      return;
    }
    if (animation) {
      animation.t += dt;
      const k = Math.min(1, animation.t / animation.dur);
      const e = k < 0.5 ? 4 * k * k * k : 1 - Math.pow(-2 * k + 2, 3) / 2;
      for (const a of model.value.atoms) {
        const p0 = animation.from.get(a.id), p1 = animation.to.get(a.id);
        if (!p0 || !p1) continue;
        a.x = p0[0] + (p1[0] - p0[0]) * e;
        a.y = p0[1] + (p1[1] - p0[1]) * e;
        a.z = p0[2] + (p1[2] - p0[2]) * e;
      }
      if (k >= 1) animation = null;
      geometryChanged();
      return;
    }
    if (!ui.livePhysics || !model.value.atoms.length) return;
    if (dragAtom == null && settleFrames <= 0) return;
    const f = getFF();
    const budget = model.value.atoms.length > 1500 ? 4 : model.value.atoms.length > 300 ? 10 : 25;
    const res = f.minimize(budget, 0.02);
    f.writeBack(model.value);
    geometryChanged();
    checkContacts();
    if (dragAtom == null) {
      settleFrames--;
      if (res.maxGrad < 0.02) settleFrames = 0;
    }
  }

  // ------------------------------------------------------------ molecular dynamics
  let md: Dynamics | null = null;
  let randomizeOnStart = true;
  let lastHistory = 0;
  /** Running pressure average and the conditions it belongs to. */
  let pressureAvg = { key: '', sum: 0, n: 0, smooth: null as number | null };

  function simBox() {
    return sim.box ? { center: sim.center, size: sim.boxSize } : null;
  }

  /** Puts the container around the molecules (and enlarges it if they don't fit). */
  function fitBoxToScene() {
    const m = model.value;
    if (!m.atoms.length) return;
    const c = centroid(m);
    sim.center = [c.x, c.y, c.z];
    let extent = 0;
    for (const a of m.atoms) extent = Math.max(extent, Math.abs(a.x - c.x), Math.abs(a.y - c.y), Math.abs(a.z - c.z));
    sim.boxSize = Math.max(sim.boxSize, Math.ceil(2 * extent + 6));
  }

  function startSim() {
    if (!model.value.atoms.length) {
      toast('Add some molecules first', 'info');
      return;
    }
    snapshot();
    if (!sim.used) fitBoxToScene();
    sim.used = true;
    sim.running = true;
    animation = null;
  }

  function stopSim() {
    sim.running = false;
    settleFrames = 0;
  }

  function resetSimReadings() {
    md = null;
    randomizeOnStart = true;
    Object.assign(simStats, { time: 0, temperature: 0, pressure: null, idealPressure: null, reactions: 0 });
    pressureAvg = { key: '', sum: 0, n: 0, smooth: null };
    simHistory.value = [];
  }

  function countMolecules(m: MoleculeModel): number {
    const parent = new Map(m.atoms.map((a) => [a.id, a.id]));
    const find = (x: number): number => {
      while (parent.get(x) !== x) x = parent.get(x)!;
      return x;
    };
    for (const b of m.bonds) parent.set(find(b.a), find(b.b));
    return new Set(m.atoms.map((a) => find(a.id))).size;
  }

  /** One frame of molecular dynamics: as many steps as fit in ~10 ms. */
  function simTick() {
    const m = model.value;
    if (!m.atoms.length) return;
    const f = getFF();
    if (!md) {
      md = new Dynamics(f, m, { temperature: sim.temperature, box: simBox() });
      if (randomizeOnStart) md.randomizeVelocities(sim.temperature);
      randomizeOnStart = false;
    } else if (md.forceField !== f) {
      md.attach(f, m);
    }
    md.temperature = sim.temperature;
    md.box = simBox();

    // Contact watch on precomputed reactive pairs (cheap enough to run every 2 steps)
    const index = new Map(f.ids.map((id, i) => [id, i]));
    const watch = ui.bondOnContact
      ? reactivePairs(m, reactiveFlags(m, openValence)).map((p) => {
          const A = atomById(m, p.a)!, B = atomById(m, p.b)!;
          const reach = (p.kind === 'radical' ? CONTACT_REACH.radical : CONTACT_REACH.proton) * idealBondLength(A.symbol, B.symbol);
          return { ...p, i: index.get(p.a)!, j: index.get(p.b)!, reach2: reach * reach };
        })
      : [];
    let contact: Contact | null = null;
    const stop = watch.length
      ? () => {
          const p = f.pos;
          for (const w of watch) {
            const dx = p[3 * w.i] - p[3 * w.j], dy = p[3 * w.i + 1] - p[3 * w.j + 1], dz = p[3 * w.i + 2] - p[3 * w.j + 2];
            const d2 = dx * dx + dy * dy + dz * dz;
            if (d2 < w.reach2) {
              contact = { a: w.a, b: w.b, kind: w.kind, distance: Math.sqrt(d2) };
              return true;
            }
          }
          return false;
        }
      : undefined;
    const t0 = performance.now();
    while (!contact && performance.now() - t0 < 10) md.step(10, stop, 2);
    f.writeBack(m);
    geometryChanged();

    if (contact) {
      const c = contact as Contact;
      applyContact(m, c, openValence);
      reactedBonds.push([c.a, c.b]);
      const A = atomById(m, c.a)!, B = atomById(m, c.b)!;
      simStats.reactions++;
      topologyChanged();
      // energy-conserving switch to the new force field: the bond energy becomes heat of
      // the molecule that just formed
      md.attach(getFF(), m, fragmentOf(m, c.a));
      toast(`Reaction at ${(md.time / 1000).toFixed(2)} ps: ${A.symbol}–${B.symbol} bond formed`, 'success', 2000);
    }

    // Readings (exponentially smoothed: instantaneous values fluctuate a lot in a small system)
    const T = md.kineticTemperature();
    simStats.temperature = simStats.temperature ? simStats.temperature * 0.9 + T * 0.1 : T;
    simStats.time = md.time / 1000;
    simStats.molecules = countMolecules(m);
    const P = md.takePressure();
    const key = `${sim.temperature}|${sim.box}|${sim.boxSize}|${simStats.molecules}`;
    if (key !== pressureAvg.key) pressureAvg = { key, sum: 0, n: 0, smooth: null };
    if (P != null) {
      pressureAvg.sum += P;
      pressureAvg.n++;
      pressureAvg.smooth = pressureAvg.smooth == null ? P : pressureAvg.smooth * 0.9 + P * 0.1;
    }
    simStats.pressure = P != null && pressureAvg.n ? pressureAvg.sum / pressureAvg.n : null;
    simStats.idealPressure = sim.box ? ((simStats.molecules * KB * simStats.temperature) / sim.boxSize ** 3) * KCAL_A3_TO_ATM : null;
    const now = performance.now();
    if (now - lastHistory > 100) {
      lastHistory = now;
      const h = simHistory.value.length >= 300 ? simHistory.value.slice(1) : simHistory.value.slice();
      h.push({ t: simStats.time, T: simStats.temperature, P: pressureAvg.smooth });
      simHistory.value = h;
    }
  }

  /** Adds `count` copies of a molecule at random positions inside the container. */
  async function fillBox(smiles: string, name: string, count: number) {
    await withBusy(`Adding ${count} × ${name}…`, async () => {
      const problem = await smilesProblem(smiles);
      if (problem) throw new Error(`Invalid SMILES: ${problem}`);
      const one = await modelFromSmiles(smiles);
      if (!sim.used) {
        if (model.value.atoms.length) fitBoxToScene();
        else sim.center = [0, 0, 0];
        sim.used = true;
      }
      snapshot();
      const placed = packCopies(model.value, one, count, { center: sim.center, size: sim.boxSize });
      topologyChanged();
      fitRequest.value++;
      if (placed < count) toast(`Only ${placed} of ${count} fit: enlarge the container`, 'warning', 5000);
      else toast(`Added ${placed} × ${name}`, 'success');
    });
  }

  /** Bond on contact: forms at most one bond per call (see reactivity.ts). */
  function checkContacts() {
    if (!ui.bondOnContact || animation) return;
    const m = model.value;
    const contact = findContact(m, reactiveFlags(m, openValence));
    if (!contact) return;
    if (dragAtom == null) snapshot();
    applyContact(m, contact, openValence);
    reactedBonds.push([contact.a, contact.b]);
    const A = atomById(m, contact.a)!, B = atomById(m, contact.b)!;
    topologyChanged();
    settle(90);
    toast(contact.kind === 'radical' ? `Bond formed: ${A.symbol}–${B.symbol}` : `Proton transfer: ${A.symbol}–${B.symbol} bond, charge moved`, 'success', 2500);
  }

  function animateTo(coords: Map<number, [number, number, number]>, dur = 0.6) {
    const from = new Map(model.value.atoms.map((a) => [a.id, [a.x, a.y, a.z] as [number, number, number]]));
    animation = { from, to: coords, t: 0, dur };
    settleFrames = 0;
  }

  // ------------------------------------------------------------ editing operations
  function addAtomAt(symbol: string, p: { x: number; y: number; z: number }) {
    snapshot();
    const a = addAtom(model.value, symbol, p);
    topologyChanged();
    return a;
  }

  /** Adds an atom bonded to `centerId` at the geometrically ideal position. */
  function growFrom(centerId: number, symbol: string, order: BondOrder) {
    snapshot();
    const m = model.value;
    const [x, y, z] = placeNewAtom(m, centerId, symbol, order);
    const a = addAtom(m, symbol, { x, y, z });
    addBond(m, centerId, a.id, order);
    topologyChanged();
    settle();
    return a;
  }

  function connect(a: number, b: number, order: BondOrder) {
    const m = model.value;
    const existing = findBond(m, a, b);
    snapshot();
    if (existing) existing.order = order;
    else addBond(m, a, b, order);
    topologyChanged();
    settle();
  }

  function cycleBondOrder(bondId: number) {
    const b = model.value.bonds.find((x) => x.id === bondId);
    if (!b) return;
    snapshot();
    b.order = ((b.order % 3) + 1) as BondOrder;
    topologyChanged();
    settle();
  }

  function setBondOrder(bondId: number, order: BondOrder) {
    const b = model.value.bonds.find((x) => x.id === bondId);
    if (!b || b.order === order) return;
    snapshot();
    b.order = order;
    topologyChanged();
    settle();
  }

  function erase(kind: 'atom' | 'bond', id: number) {
    snapshot();
    if (kind === 'atom') {
      // deleting a heavy atom also deletes its terminal hydrogens
      const m = model.value;
      const hs = neighbors(m, id)
        .filter((n) => n.atom.symbol === 'H' && neighbors(m, n.atom.id).length === 1)
        .map((n) => n.atom.id);
      const atom = atomById(m, id);
      removeAtom(m, id);
      if (atom && atom.symbol !== 'H') hs.forEach((h) => removeAtom(m, h));
    } else removeBond(model.value, id);
    topologyChanged();
    settle(20);
  }

  function eraseSelection() {
    if (!selection.atoms.size && !selection.bonds.size) return;
    snapshot();
    for (const id of selection.bonds) removeBond(model.value, id);
    for (const id of selection.atoms) removeAtom(model.value, id);
    topologyChanged();
  }

  function setCharge(atomId: number, delta: number) {
    const a = atomById(model.value, atomId);
    if (!a) return;
    snapshot();
    a.charge = Math.max(-4, Math.min(4, a.charge + delta));
    topologyChanged();
  }

  function changeElement(atomId: number, symbol: string) {
    const a = atomById(model.value, atomId);
    if (!a || a.symbol === symbol) return;
    snapshot();
    a.symbol = symbol;
    topologyChanged();
    settle();
  }

  function clearAll() {
    replaceModel(emptyModel());
    newScene();
  }

  /** A new scene: the container is placed again around it and the readings restart. */
  function newScene() {
    reactedBonds = [];
    sim.used = false;
    resetSimReadings();
  }

  // ------------------------------------------------------------ dragging
  /**
   * Starts a drag. 'atom' moves one atom (with physics the rest follows through the bonds;
   * without physics the whole molecule moves); 'translate' and 'rotate' move the whole
   * molecule rigidly, so it can be pushed against another one.
   */
  function dragStart(atomId: number, mode: DragMode = 'atom') {
    snapshot();
    dragAtom = atomId;
    dragMode = mode === 'atom' && !ui.livePhysics ? 'translate' : mode;
    dragSet = dragMode === 'atom' ? new Set([atomId]) : fragmentOf(model.value, atomId);
    dragFixed = dragMode === 'rotate' ? new Set(dragSet) : new Set([atomId]);
    if (ui.livePhysics) {
      const f = getFF();
      for (const a of model.value.atoms) f.setPosition(a.id, a.x, a.y, a.z);
      f.resetDynamics();
      for (const id of dragFixed) f.setFixed(id, true);
    }
  }

  function moveDragged(update: (a: Atom) => void) {
    const f = ui.livePhysics ? getFF() : null;
    for (const id of dragSet) {
      const a = atomById(model.value, id);
      if (!a) continue;
      update(a);
      f?.setPosition(id, a.x, a.y, a.z);
    }
    geometryChanged();
    if (!ui.livePhysics) checkContacts();
  }

  function dragMove(atomId: number, p: { x: number; y: number; z: number }) {
    const a = atomById(model.value, atomId);
    if (!a) return;
    const dx = p.x - a.x, dy = p.y - a.y, dz = p.z - a.z;
    moveDragged((b) => {
      b.x += dx; b.y += dy; b.z += dz;
    });
  }

  /** Rotates the dragged molecule about its centroid (axis: unit vector, angle in radians). */
  function dragRotate(axis: { x: number; y: number; z: number }, angle: number) {
    if (dragMode !== 'rotate' || !dragSet.size) return;
    let cx = 0, cy = 0, cz = 0;
    const atoms = [...dragSet].map((id) => atomById(model.value, id)!).filter(Boolean);
    for (const a of atoms) {
      cx += a.x; cy += a.y; cz += a.z;
    }
    cx /= atoms.length; cy /= atoms.length; cz /= atoms.length;
    const c = Math.cos(angle), s = Math.sin(angle), { x: ux, y: uy, z: uz } = axis;
    moveDragged((a) => {
      // Rodrigues' rotation of (a - centroid)
      const vx = a.x - cx, vy = a.y - cy, vz = a.z - cz;
      const d = ux * vx + uy * vy + uz * vz;
      const wx = uy * vz - uz * vy, wy = uz * vx - ux * vz, wz = ux * vy - uy * vx;
      a.x = cx + vx * c + wx * s + ux * d * (1 - c);
      a.y = cy + vy * c + wy * s + uy * d * (1 - c);
      a.z = cz + vz * c + wz * s + uz * d * (1 - c);
    });
  }

  function dragEnd() {
    dragAtom = null;
    if (ff) for (const id of dragFixed) ff.setFixed(id, false);
    dragSet = new Set();
    dragFixed = new Set();
    settle(60);
  }

  // ------------------------------------------------------------ chemistry
  async function withBusy<T>(label: string, fn: () => Promise<T>): Promise<T | undefined> {
    ui.busy = label;
    try {
      return await fn();
    } catch (e) {
      toast((e as Error).message ?? String(e), 'error', 6000);
      console.error(e);
      return undefined;
    } finally {
      ui.busy = '';
    }
  }

  /** Fills every open valence with hydrogens placed according to VSEPR. */
  async function addHydrogens(record = true): Promise<number> {
    const r = await analyze(model.value);
    analysis.value = r;
    if (!r.valid) {
      toast('Fix the valence errors first', 'warning');
      return 0;
    }
    if (!r.implicitH.size) return 0;
    if (record) snapshot();
    const m = model.value;
    let added = 0;
    for (const [id, n] of r.implicitH) {
      const center = atomById(m, id)!;
      const dirs = freeDirections(m, id, n);
      const len = idealBondLength(center.symbol, 'H');
      for (const d of dirs) {
        const h = addAtom(m, 'H', { x: center.x + d[0] * len, y: center.y + d[1] * len, z: center.z + d[2] * len });
        addBond(m, id, h.id);
        added++;
      }
    }
    topologyChanged();
    settle(80);
    return added;
  }

  async function addHydrogensAction() {
    await withBusy('Adding hydrogens…', async () => {
      const n = await addHydrogens();
      toast(n ? `Added ${n} hydrogen${n === 1 ? '' : 's'}` : 'No open valences', n ? 'success' : 'info');
    });
  }

  function removeHydrogens() {
    const m = model.value;
    const hs = m.atoms.filter((a) => a.symbol === 'H' && a.charge === 0 && neighbors(m, a.id).length === 1);
    if (!hs.length) return;
    snapshot();
    hs.forEach((h) => removeAtom(m, h.id));
    topologyChanged();
    toast(`Removed ${hs.length} hydrogen${hs.length === 1 ? '' : 's'}`, 'info');
  }

  /** Geometry optimization: MMFF94s+ when possible, otherwise the VSEPR force field. */
  async function optimize() {
    if (!model.value.atoms.length) return;
    await withBusy('Optimizing geometry…', async () => {
      snapshot();
      const added = await addHydrogens(false);
      if (added) toast(`Added ${added} missing hydrogen${added === 1 ? '' : 's'}`, 'info');
      const r = analysis.value;
      if (r && !r.valid) throw new Error('The structure has valence errors: cannot optimize');
      const check = canUseMMFF(model.value);
      if (ui.optimizer !== 'uff' && check.ok) {
        try {
          const res = await optimizeMMFF(model.value);
          animateTo(res.coords);
          energy.value = { method: 'MMFF94s+', value: res.energyAfter };
          toast(`MMFF94s+: energy ${res.energyBefore.toFixed(1)} → ${res.energyAfter.toFixed(1)} kcal/mol`, 'success', 5000);
          return;
        } catch (e) {
          toast(`${(e as Error).message}. Falling back to UFF.`, 'warning', 6000);
        }
      } else if (ui.optimizer === 'mmff' && !check.ok) {
        toast(`${check.reason}: falling back to UFF`, 'warning', 6000);
      }
      const { engine, name } = buildForceField();
      const before = engine.computeEnergy(false);
      engine.relaxFully();
      animateTo(engine.coordinates());
      ff = null;
      if (name === 'UFF') {
        const after = engine.computeEnergy(false);
        energy.value = { method: 'UFF', value: after };
        toast(`UFF: energy ${before.toFixed(1)} → ${after.toFixed(1)} kcal/mol`, 'success', 5000);
      } else {
        const uff = canUseUFF(model.value);
        toast(`${uff.ok ? 'UFF setup failed' : uff.reason}: using the simplified VSEPR force field`, 'warning', 6000);
        energy.value = { method: 'VSEPR (simplified)', value: null, note: 'Not a physical energy: geometry only' };
      }
    });
  }

  async function regenerate() {
    if (!model.value.atoms.length) return;
    await withBusy('Generating 3D conformer…', async () => {
      const r = await analyze(model.value);
      if (!r.valid) throw new Error('The structure has valence errors');
      const m = await regenerate3D(model.value);
      replaceModel(m);
      toast('New 3D conformer generated', 'success');
      return true;
    });
  }

  /**
   * Puts a molecule in the scene: replaces it, or (`add`) places the molecule next to the
   * existing ones. `name` is shown instead of the SMILES when given.
   */
  function putInScene(m: MoleculeModel, label: string, mode: LoadMode = ui.loadMode) {
    if (mode === 'add' && model.value.atoms.length) {
      snapshot();
      placeBeside(model.value, m);
      appendModel(model.value, m);
      topologyChanged();
      fitRequest.value++;
      toast(`Added: ${label}`, 'success');
    } else {
      replaceModel(m);
      newScene();
      toast(`Loaded: ${label}`, 'success');
    }
  }

  async function loadSmiles(smiles: string, name?: string, mode: LoadMode = ui.loadMode) {
    const s = smiles.trim();
    if (!s) return false;
    return (
      (await withBusy('Reading SMILES…', async () => {
        const problem = await smilesProblem(s);
        if (problem) throw new Error(`Invalid SMILES: ${problem}`);
        putInScene(await modelFromSmiles(s), name ?? s, mode);
        return true;
      })) ?? false
    );
  }

  /**
   * Bonds every pair of atoms within bonding distance. Bond orders are perceived too,
   * but only when the structure has explicit hydrogens: otherwise open valences are
   * missing H atoms, not multiple bonds.
   */
  function detectBondsAction() {
    const m = model.value;
    if (m.atoms.length < 2) return;
    snapshot();
    const added = detectBonds(m);
    const promoted = m.atoms.some((a) => a.symbol === 'H') ? assignBondOrders(m, new Set(added.map((b) => b.id))) : 0;
    if (!added.length) {
      undoStack.pop();
      canUndo.value = undoStack.length > 0;
      toast('No new bonds within bonding distance', 'info');
      return;
    }
    topologyChanged();
    settle();
    toast(`Added ${added.length} bond${added.length === 1 ? '' : 's'}${promoted ? `, ${promoted} set to double/triple` : ''}`, 'success');
  }

  /** Imports an .xyz (bonds perceived from distances) or .mol/.sdf file. */
  async function importFile(file: File) {
    await withBusy(`Reading ${file.name}…`, async () => {
      const text = await file.text();
      const ext = file.name.split('.').pop()?.toLowerCase();
      let m: MoleculeModel;
      if (ext === 'xyz') {
        m = emptyModel();
        for (const a of parseXYZ(text)) addAtom(m, a.symbol, a);
        const res = perceiveBonds(m);
        putInScene(m, `${file.name} (${m.atoms.length} atoms, ${res.added} bonds perceived from distances)`);
      } else if (ext === 'mol' || ext === 'sdf' || ext === 'mdl') {
        m = await modelFromMolfile(text);
        putInScene(m, `${file.name} (${m.atoms.length} atoms)`);
      } else {
        throw new Error(`Unsupported file type: .${ext} (use .xyz, .mol or .sdf)`);
      }
    });
  }

  function exportFile(kind: 'mol' | 'xyz') {
    const m = model.value;
    if (!m.atoms.length) return;
    const name = analysis.value?.formula?.replace(/[^\w]/g, '') || 'molecule';
    const text = kind === 'mol' ? toMolfileV3000(m, name) : toXYZ(m, analysis.value?.smiles ?? name);
    const blob = new Blob([text], { type: 'chemical/x-mdl-molfile' });
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url;
    a.download = `${name}.${kind}`;
    a.click();
    URL.revokeObjectURL(url);
  }

  // ------------------------------------------------------------ derived state
  const atomFlags = computed(() => {
    const map = new Map<number, 3 | 4>();
    for (const i of analysis.value?.issues ?? []) map.set(i.atomId, i.severity === 'error' ? 3 : 4);
    return map;
  });

  const selectedAtom = computed(() => {
    void topologyVersion.value;
    if (selection.atoms.size !== 1) return null;
    return atomById(model.value, [...selection.atoms][0]) ?? null;
  });

  const selectedBond = computed(() => {
    void topologyVersion.value;
    if (selection.bonds.size !== 1) return null;
    return model.value.bonds.find((b) => b.id === [...selection.bonds][0]) ?? null;
  });

  return {
    model,
    topologyVersion,
    geometryVersion,
    ui,
    selection,
    hover,
    analysis,
    energy,
    toasts,
    toast,
    canUndo,
    canRedo,
    undo,
    redo,
    atomFlags,
    selectedAtom,
    selectedBond,
    tick,
    settle,
    addAtomAt,
    growFrom,
    connect,
    cycleBondOrder,
    setBondOrder,
    erase,
    eraseSelection,
    setCharge,
    changeElement,
    clearAll,
    dragStart,
    dragMove,
    dragRotate,
    dragEnd,
    fitRequest,
    sim,
    simStats,
    simHistory,
    startSim,
    stopSim,
    fillBox,
    fitBoxToScene,
    addHydrogensAction,
    removeHydrogens,
    optimize,
    regenerate,
    loadSmiles,
    detectBondsAction,
    importFile,
    exportFile,
    snapshot,
    topologyChanged,
  };
}

export type Sandbox = ReturnType<typeof createSandbox>;

let instance: Sandbox | null = null;
export function useSandbox(): Sandbox {
  if (!instance) instance = createSandbox();
  return instance;
}
