/**
 * 3D viewer: Three.js scene with atoms (impostors), bonds (instanced cylinders),
 * analytic picking (ray-sphere / ray-segment) and atom dragging.
 */
import * as THREE from 'three';
import { OrbitControls } from 'three/examples/jsm/controls/OrbitControls.js';
import { element } from '../chem/elements';
import type { MoleculeModel } from '../chem/model';
import { ImpostorSpheres } from './impostor';

export type DisplayStyle = 'ballstick' | 'spacefill' | 'stick';
export type DragMode = 'atom' | 'translate' | 'rotate';

export type Pick =
  | { kind: 'atom'; id: number; point: THREE.Vector3 }
  | { kind: 'bond'; id: number; point: THREE.Vector3 }
  | { kind: 'empty'; point: THREE.Vector3 };

export interface ViewerEvents {
  /** Click (without dragging) on an atom, a bond or empty space. */
  onClick(pick: Pick, ev: PointerEvent): void;
  onHover(pick: Pick | null, screen: { x: number; y: number }): void;
  /** Returns true if the atom can be dragged with the current tool. */
  canDrag(atomId: number): boolean;
  /** mode: 'atom' (plain drag), 'translate' (Shift: whole molecule), 'rotate' (Alt: whole molecule). */
  onDragStart(atomId: number, mode: DragMode): void;
  /** New position of the grabbed atom ('atom' and 'translate' modes). */
  onDrag(atomId: number, pos: THREE.Vector3): void;
  /** Incremental rotation in world space ('rotate' mode). */
  onRotate(axis: THREE.Vector3, angle: number): void;
  onDragEnd(atomId: number): void;
  onFrame(dt: number): void;
}

export interface RenderState {
  style: DisplayStyle;
  selectedAtoms: Set<number>;
  selectedBonds: Set<number>;
  hoverAtom: number | null;
  hoverBond: number | null;
  /** Atoms with an error (3) or a warning (4). */
  atomFlags: Map<number, 3 | 4>;
  /** Aromatic bond ids, drawn as a solid line plus a dashed inner line. */
  aromaticBonds: Set<number>;
  /** Aromatic rings (atom ids), used to put the dashed line inside the ring. */
  aromaticRings: number[][];
}

const BOND_RADIUS: Record<DisplayStyle, number> = { ballstick: 0.11, stick: 0.17, spacefill: 0 };
const MULTI_OFFSET = 0.17;
/** Length of one dash plus its gap (Å) for aromatic bonds. */
const DASH_PERIOD = 0.26;
/** Fraction of the bond length covered by the dashed line (trimmed at both ends). */
const DASH_SPAN = [0.18, 0.82] as const;

export class Viewer {
  readonly renderer: THREE.WebGLRenderer;
  readonly scene = new THREE.Scene();
  readonly camera: THREE.PerspectiveCamera;
  readonly controls: OrbitControls;
  private spheres = new ImpostorSpheres();
  private bondMesh: THREE.InstancedMesh;
  private bondCapacity = 0;
  private bondMaterial: THREE.MeshPhongMaterial;
  private bondGeometry: THREE.CylinderGeometry;
  private raycaster = new THREE.Raycaster();
  private model: MoleculeModel | null = null;
  private state: RenderState = {
    style: 'ballstick',
    selectedAtoms: new Set(),
    selectedBonds: new Set(),
    hoverAtom: null,
    hoverBond: null,
    atomFlags: new Map(),
    aromaticBonds: new Set(),
    aromaticRings: [],
  };
  /** Bond segments for picking: [bondId, ax, ay, az, bx, by, bz, radius]. */
  private bondSegments: number[][] = [];
  private atomRadius = new Map<number, number>();
  private resizeObserver: ResizeObserver;
  private frameHandle = 0;
  private lastTime = performance.now();
  private pointerDown: { x: number; y: number; t: number; pick: Pick; button: number } | null = null;
  private dragging: {
    atomId: number;
    plane: THREE.Plane;
    offset: THREE.Vector3;
    mode: DragMode;
    last: { x: number; y: number };
  } | null = null;
  private grid: THREE.GridHelper;
  /** Wireframe of the simulation container, if any. */
  private container3d: THREE.LineSegments | null = null;
  private containerBox: { center: [number, number, number]; size: number } | null = null;

  private container: HTMLElement;
  private events: ViewerEvents;

  constructor(container: HTMLElement, events: ViewerEvents) {
    this.container = container;
    this.events = events;
    this.renderer = new THREE.WebGLRenderer({ antialias: true, alpha: false });
    this.renderer.setPixelRatio(Math.min(window.devicePixelRatio, 2));
    this.renderer.setClearColor(new THREE.Color('#0e1117'));
    container.appendChild(this.renderer.domElement);
    this.renderer.domElement.style.display = 'block';
    this.renderer.domElement.style.touchAction = 'none';

    this.camera = new THREE.PerspectiveCamera(40, 1, 0.1, 2000);
    this.camera.position.set(0, 0, 14);

    // Editor handlers must be registered BEFORE OrbitControls so they can disable it.
    const el = this.renderer.domElement;
    el.addEventListener('pointerdown', this.handlePointerDown, { capture: true });
    el.addEventListener('pointermove', this.handlePointerMove);
    el.addEventListener('pointerup', this.handlePointerUp);
    el.addEventListener('pointerleave', () => this.events.onHover(null, { x: 0, y: 0 }));
    el.addEventListener('contextmenu', (e) => e.preventDefault());

    this.controls = new OrbitControls(this.camera, el);
    this.controls.enableDamping = true;
    this.controls.dampingFactor = 0.12;
    this.controls.rotateSpeed = 0.8;
    this.controls.zoomToCursor = true;

    this.scene.add(new THREE.AmbientLight(0xffffff, 0.55));
    const key = new THREE.DirectionalLight(0xffffff, 2.2);
    key.position.set(0.4, 0.6, 1.0);
    this.camera.add(key);
    this.scene.add(this.camera);

    this.scene.add(this.spheres.mesh);

    this.bondGeometry = new THREE.CylinderGeometry(1, 1, 1, 18, 1, true);
    this.bondMaterial = new THREE.MeshPhongMaterial({ shininess: 50, specular: 0x333333 });
    this.bondMesh = new THREE.InstancedMesh(this.bondGeometry, this.bondMaterial, 1);
    this.bondMesh.count = 0;
    this.bondMesh.frustumCulled = false;
    this.scene.add(this.bondMesh);

    this.grid = new THREE.GridHelper(40, 40, 0x2a3140, 0x1b212c);
    this.grid.position.y = -6;
    (this.grid.material as THREE.Material).transparent = true;
    (this.grid.material as THREE.Material).opacity = 0.6;
    this.scene.add(this.grid);

    this.resizeObserver = new ResizeObserver(() => this.resize());
    this.resizeObserver.observe(container);
    this.resize();
    this.loop();
  }

  private resize(): void {
    const w = this.container.clientWidth || 1, h = this.container.clientHeight || 1;
    this.renderer.setSize(w, h, false);
    this.renderer.domElement.style.width = `${w}px`;
    this.renderer.domElement.style.height = `${h}px`;
    this.camera.aspect = w / h;
    this.camera.updateProjectionMatrix();
  }

  private loop = (): void => {
    this.frameHandle = requestAnimationFrame(this.loop);
    const now = performance.now();
    const dt = Math.min(0.1, (now - this.lastTime) / 1000);
    this.lastTime = now;
    this.events.onFrame(dt);
    this.controls.update();
    this.renderer.render(this.scene, this.camera);
  };

  // ---------------------------------------------------------------- rendering

  atomDisplayRadius(symbol: string, style: DisplayStyle = this.state.style): number {
    const e = element(symbol);
    if (style === 'spacefill') return e.vdwRadius;
    if (style === 'stick') return BOND_RADIUS.stick;
    return 0.16 + 0.17 * e.vdwRadius;
  }

  setModel(model: MoleculeModel, state: Partial<RenderState> = {}): void {
    this.model = model;
    Object.assign(this.state, state);
    this.rebuild();
  }

  setState(state: Partial<RenderState>): void {
    Object.assign(this.state, state);
    this.rebuild();
  }

  /** Fast update of the coordinates only (same topology). */
  updatePositions(): void {
    this.rebuild();
  }

  private rebuild(): void {
    const m = this.model;
    if (!m) return;
    const s = this.state;
    const color = new THREE.Color();
    this.atomRadius.clear();
    this.spheres.set(m.atoms.length, (i, out) => {
      const a = m.atoms[i];
      out.pos[0] = a.x; out.pos[1] = a.y; out.pos[2] = a.z;
      out.radius = this.atomDisplayRadius(a.symbol);
      this.atomRadius.set(a.id, out.radius);
      out.color.set(element(a.symbol).color);
      out.flag = s.selectedAtoms.has(a.id) ? 1 : s.hoverAtom === a.id ? 2 : s.atomFlags.get(a.id) ?? 0;
    });

    // Bonds
    this.bondSegments = [];
    const br = BOND_RADIUS[s.style];
    if (br === 0) {
      this.bondMesh.count = 0;
      return;
    }
    const byId = new Map(m.atoms.map((a) => [a.id, a]));
    const adj = new Map<number, number[]>();
    for (const b of m.bonds) {
      (adj.get(b.a) ?? adj.set(b.a, []).get(b.a)!).push(b.b);
      (adj.get(b.b) ?? adj.set(b.b, []).get(b.b)!).push(b.a);
    }
    const aromatic = (id: number) => s.style !== 'stick' && s.aromaticBonds.has(id);
    const dashCount = (len: number) => Math.max(2, Math.round((len * (DASH_SPAN[1] - DASH_SPAN[0])) / DASH_PERIOD));
    let needed = 0;
    for (const b of m.bonds) {
      if (aromatic(b.id)) {
        const A = byId.get(b.a), B = byId.get(b.b);
        needed += 2 + (A && B ? dashCount(Math.hypot(A.x - B.x, A.y - B.y, A.z - B.z)) : 0);
      } else needed += 2 * (s.style === 'stick' ? 1 : b.order);
    }
    this.ensureBondCapacity(needed);
    // Centroid of the aromatic ring that contains each aromatic bond
    const ringCenter = new Map<number, THREE.Vector3>();
    if (s.style !== 'stick') {
      const centers = s.aromaticRings.map((ring) => {
        const c = new THREE.Vector3();
        for (const id of ring) {
          const a = byId.get(id);
          if (a) c.add(new THREE.Vector3(a.x, a.y, a.z));
        }
        return c.divideScalar(ring.length || 1);
      });
      const ringSets = s.aromaticRings.map((r) => new Set(r));
      for (const b of m.bonds) {
        if (!aromatic(b.id)) continue;
        const r = ringSets.findIndex((set) => set.has(b.a) && set.has(b.b));
        if (r >= 0) ringCenter.set(b.id, centers[r]);
      }
    }
    const mat = new THREE.Matrix4();
    const quat = new THREE.Quaternion();
    const up = new THREE.Vector3(0, 1, 0);
    const pa = new THREE.Vector3(), pb = new THREE.Vector3(), dir = new THREE.Vector3();
    const side = new THREE.Vector3(), mid = new THREE.Vector3(), scl = new THREE.Vector3();
    const tint = new THREE.Color('#ffd54a');
    const hoverTint = new THREE.Color('#7fd3ff');
    let k = 0;
    for (const b of m.bonds) {
      const A = byId.get(b.a), B = byId.get(b.b);
      if (!A || !B) continue;
      pa.set(A.x, A.y, A.z);
      pb.set(B.x, B.y, B.z);
      dir.subVectors(pb, pa);
      const len = dir.length();
      if (len < 1e-4) continue;
      dir.divideScalar(len);
      // Side direction for multiple bonds: towards the ring center for aromatic bonds,
      // otherwise in the plane of a neighboring atom.
      side.set(0, 0, 0);
      const center = ringCenter.get(b.id);
      const ref = (adj.get(b.a) ?? []).find((n) => n !== b.b) ?? (adj.get(b.b) ?? []).find((n) => n !== b.a);
      if (center) {
        side.set(center.x - (A.x + B.x) / 2, center.y - (A.y + B.y) / 2, center.z - (A.z + B.z) / 2);
      } else if (ref != null) {
        const R = byId.get(ref)!;
        side.set(R.x - A.x, R.y - A.y, R.z - A.z);
      }
      side.sub(dir.clone().multiplyScalar(side.dot(dir)));
      if (side.lengthSq() < 1e-6) {
        side.set(0, 0, 1).cross(dir);
        if (side.lengthSq() < 1e-6) side.set(1, 0, 0).cross(dir);
      }
      side.normalize();
      const isAromatic = aromatic(b.id);
      const order = s.style === 'stick' ? 1 : isAromatic ? 2 : b.order;
      const radius = order === 1 ? br : br * 0.62;
      const offsets = isAromatic ? [0] : order === 1 ? [0] : order === 2 ? [-0.5, 0.5] : [-1, 0, 1];
      const selected = s.selectedBonds.has(b.id);
      const hovered = s.hoverBond === b.id;
      const tinted = (sym: string) => {
        color.set(element(sym).color);
        if (selected) color.lerp(tint, 0.6);
        else if (hovered) color.lerp(hoverTint, 0.45);
        return color;
      };
      if (isAromatic) {
        // Dashed inner line, split into short cylinders colored by the closer atom
        const off = side.clone().multiplyScalar(MULTI_OFFSET * 1.5);
        const n = dashCount(len);
        const step = (DASH_SPAN[1] - DASH_SPAN[0]) / n;
        for (let d = 0; d < n; d++) {
          const t = DASH_SPAN[0] + step * (d + 0.5);
          mid.copy(pa).addScaledVector(dir, len * t).add(off);
          quat.setFromUnitVectors(up, dir);
          scl.set(radius * 0.8, len * step * 0.55, radius * 0.8);
          mat.compose(mid, quat, scl);
          this.bondMesh.setMatrixAt(k, mat);
          this.bondMesh.setColorAt(k, tinted(t < 0.5 ? A.symbol : B.symbol));
          k++;
        }
      }
      for (const o of offsets) {
        const off = side.clone().multiplyScalar(o * MULTI_OFFSET * (order === 3 ? 1.15 : 1.3));
        // two halves, each colored like its own atom
        for (const [sym, t] of [[A.symbol, 0.25], [B.symbol, 0.75]] as const) {
          mid.copy(pa).addScaledVector(dir, len * t).add(off);
          quat.setFromUnitVectors(up, dir);
          scl.set(isAromatic ? br * 0.85 : radius, len * 0.5, isAromatic ? br * 0.85 : radius);
          mat.compose(mid, quat, scl);
          this.bondMesh.setMatrixAt(k, mat);
          this.bondMesh.setColorAt(k, tinted(sym));
          k++;
        }
      }
      this.bondSegments.push([b.id, A.x, A.y, A.z, B.x, B.y, B.z, Math.max(br, 0.14) * (order === 1 ? 1.4 : 2.2)]);
    }
    this.bondMesh.count = k;
    this.bondMesh.instanceMatrix.needsUpdate = true;
    if (this.bondMesh.instanceColor) this.bondMesh.instanceColor.needsUpdate = true;
  }

  private ensureBondCapacity(n: number): void {
    if (n <= this.bondCapacity) return;
    const cap = Math.max(n, this.bondCapacity * 2, 128);
    this.scene.remove(this.bondMesh);
    this.bondMesh.dispose();
    this.bondMesh = new THREE.InstancedMesh(this.bondGeometry, this.bondMaterial, cap);
    this.bondMesh.instanceMatrix.setUsage(THREE.DynamicDrawUsage);
    this.bondMesh.setColorAt(0, new THREE.Color());
    this.bondMesh.frustumCulled = false;
    this.bondMesh.count = 0;
    this.scene.add(this.bondMesh);
    this.bondCapacity = cap;
  }

  // ---------------------------------------------------------------- camera

  /** Frames the molecule. */
  fitView(animate = true): void {
    const m = this.model;
    if (!m || !m.atoms.length) return;
    const box = new THREE.Box3();
    for (const a of m.atoms) box.expandByPoint(new THREE.Vector3(a.x, a.y, a.z));
    if (this.containerBox) {
      const { center: c, size } = this.containerBox;
      box.expandByPoint(new THREE.Vector3(c[0] - size / 2, c[1] - size / 2, c[2] - size / 2));
      box.expandByPoint(new THREE.Vector3(c[0] + size / 2, c[1] + size / 2, c[2] + size / 2));
    }
    const center = box.getCenter(new THREE.Vector3());
    const size = box.getSize(new THREE.Vector3()).length() + 3;
    const dist = size / (2 * Math.tan((this.camera.fov * Math.PI) / 360)) * 1.1;
    const dir = this.camera.position.clone().sub(this.controls.target).normalize();
    const endPos = center.clone().addScaledVector(dir, Math.max(dist, 6));
    this.grid.position.set(center.x, box.min.y - 2.5, center.z);
    if (!animate) {
      this.controls.target.copy(center);
      this.camera.position.copy(endPos);
      return;
    }
    const startPos = this.camera.position.clone(), startTarget = this.controls.target.clone();
    const t0 = performance.now();
    const step = () => {
      const t = Math.min(1, (performance.now() - t0) / 450);
      const e = 1 - Math.pow(1 - t, 3);
      this.camera.position.lerpVectors(startPos, endPos, e);
      this.controls.target.lerpVectors(startTarget, center, e);
      if (t < 1) requestAnimationFrame(step);
    };
    step();
  }

  /** Shows the simulation container (cube edges), or hides it with null. */
  setContainer(box: { center: [number, number, number]; size: number } | null): void {
    const same =
      box && this.containerBox && box.size === this.containerBox.size && box.center.every((v, k) => v === this.containerBox!.center[k]);
    if (same || (!box && !this.containerBox)) return;
    if (this.container3d) {
      this.scene.remove(this.container3d);
      this.container3d.geometry.dispose();
      (this.container3d.material as THREE.Material).dispose();
      this.container3d = null;
    }
    this.containerBox = box ? { center: [...box.center] as [number, number, number], size: box.size } : null;
    if (!box) return;
    const geometry = new THREE.EdgesGeometry(new THREE.BoxGeometry(box.size, box.size, box.size));
    const material = new THREE.LineBasicMaterial({ color: 0x5f7396, transparent: true, opacity: 0.7 });
    this.container3d = new THREE.LineSegments(geometry, material);
    this.container3d.position.set(...box.center);
    this.scene.add(this.container3d);
  }

  setGridVisible(v: boolean): void {
    this.grid.visible = v;
  }

  // ---------------------------------------------------------------- picking

  private ndc(ev: PointerEvent): THREE.Vector2 {
    const r = this.renderer.domElement.getBoundingClientRect();
    return new THREE.Vector2(((ev.clientX - r.left) / r.width) * 2 - 1, -((ev.clientY - r.top) / r.height) * 2 + 1);
  }

  pick(ev: PointerEvent): Pick {
    this.raycaster.setFromCamera(this.ndc(ev), this.camera);
    const ray = this.raycaster.ray;
    const m = this.model;
    let best: Pick | null = null;
    let bestT = Infinity;
    if (m) {
      const oc = new THREE.Vector3();
      for (const a of m.atoms) {
        const r = this.atomRadius.get(a.id) ?? 0.4;
        oc.set(a.x, a.y, a.z).sub(ray.origin);
        const b = oc.dot(ray.direction);
        const c = oc.lengthSq() - r * r;
        const disc = b * b - c;
        if (disc < 0) continue;
        const t = b - Math.sqrt(disc);
        if (t > 0 && t < bestT) {
          bestT = t;
          best = { kind: 'atom', id: a.id, point: ray.at(t, new THREE.Vector3()) };
        }
      }
      const pa = new THREE.Vector3(), pb = new THREE.Vector3(), onRay = new THREE.Vector3(), onSeg = new THREE.Vector3();
      for (const [id, ax, ay, az, bx, by, bz, rad] of this.bondSegments) {
        pa.set(ax, ay, az);
        pb.set(bx, by, bz);
        const d2 = ray.distanceSqToSegment(pa, pb, onRay, onSeg);
        if (d2 > rad * rad) continue;
        const t = onRay.clone().sub(ray.origin).dot(ray.direction);
        // atoms win when the point is near the bond ends
        if (t > 0 && t < bestT - 0.05) {
          bestT = t;
          best = { kind: 'bond', id, point: onSeg.clone() };
        }
      }
    }
    if (best) return best;
    // Empty space: point on the plane through the camera target
    const normal = this.camera.getWorldDirection(new THREE.Vector3());
    const plane = new THREE.Plane().setFromNormalAndCoplanarPoint(normal, this.controls.target);
    const p = new THREE.Vector3();
    ray.intersectPlane(plane, p) ?? p.copy(this.controls.target);
    return { kind: 'empty', point: p };
  }

  // ---------------------------------------------------------------- input

  private handlePointerDown = (ev: PointerEvent): void => {
    const pick = this.pick(ev);
    this.pointerDown = { x: ev.clientX, y: ev.clientY, t: performance.now(), pick, button: ev.button };
    if (ev.button === 0 && pick.kind === 'atom' && this.events.canDrag(pick.id)) {
      const atom = this.model!.atoms.find((a) => a.id === pick.id)!;
      const center = new THREE.Vector3(atom.x, atom.y, atom.z);
      const normal = this.camera.getWorldDirection(new THREE.Vector3());
      const plane = new THREE.Plane().setFromNormalAndCoplanarPoint(normal, center);
      this.raycaster.setFromCamera(this.ndc(ev), this.camera);
      const hit = new THREE.Vector3();
      this.raycaster.ray.intersectPlane(plane, hit);
      const mode: DragMode = ev.altKey ? 'rotate' : ev.shiftKey ? 'translate' : 'atom';
      this.dragging = { atomId: pick.id, plane, offset: center.clone().sub(hit), mode, last: { x: ev.clientX, y: ev.clientY } };
      this.controls.enabled = false;
      this.renderer.domElement.setPointerCapture(ev.pointerId);
    }
  };

  private dragStarted = false;

  private handlePointerMove = (ev: PointerEvent): void => {
    const r = this.renderer.domElement.getBoundingClientRect();
    if (this.dragging) {
      const moved = this.pointerDown && Math.hypot(ev.clientX - this.pointerDown.x, ev.clientY - this.pointerDown.y) > 3;
      if (!moved && !this.dragStarted) return;
      if (!this.dragStarted) {
        this.dragStarted = true;
        this.events.onDragStart(this.dragging.atomId, this.dragging.mode);
      }
      if (this.dragging.mode === 'rotate') {
        // Trackball-like: horizontal motion turns about the camera's up axis,
        // vertical motion about its right axis
        const dx = ev.clientX - this.dragging.last.x, dy = ev.clientY - this.dragging.last.y;
        this.dragging.last = { x: ev.clientX, y: ev.clientY };
        const len = Math.hypot(dx, dy);
        if (len < 1e-3) return;
        const up = new THREE.Vector3(0, 1, 0).applyQuaternion(this.camera.quaternion);
        const right = new THREE.Vector3(1, 0, 0).applyQuaternion(this.camera.quaternion);
        const axis = up.multiplyScalar(dx).add(right.multiplyScalar(dy)).normalize();
        this.events.onRotate(axis, len * 0.01);
        return;
      }
      this.raycaster.setFromCamera(this.ndc(ev), this.camera);
      const hit = new THREE.Vector3();
      if (this.raycaster.ray.intersectPlane(this.dragging.plane, hit)) {
        this.events.onDrag(this.dragging.atomId, hit.add(this.dragging.offset));
      }
      return;
    }
    if (ev.buttons) return;
    const pick = this.pick(ev);
    this.events.onHover(pick.kind === 'empty' ? null : pick, { x: ev.clientX - r.left, y: ev.clientY - r.top });
  };

  private handlePointerUp = (ev: PointerEvent): void => {
    const down = this.pointerDown;
    this.pointerDown = null;
    if (this.dragging) {
      const id = this.dragging.atomId;
      this.dragging = null;
      this.controls.enabled = true;
      this.renderer.domElement.releasePointerCapture(ev.pointerId);
      if (this.dragStarted) {
        this.dragStarted = false;
        this.events.onDragEnd(id);
        return;
      }
    }
    if (!down) return;
    const dist = Math.hypot(ev.clientX - down.x, ev.clientY - down.y);
    if (dist < 5 && performance.now() - down.t < 600) this.events.onClick(down.pick, ev);
  };

  dispose(): void {
    cancelAnimationFrame(this.frameHandle);
    this.resizeObserver.disconnect();
    this.controls.dispose();
    this.spheres.dispose();
    this.bondGeometry.dispose();
    this.bondMaterial.dispose();
    this.bondMesh.dispose();
    this.renderer.dispose();
    this.renderer.domElement.remove();
  }
}
