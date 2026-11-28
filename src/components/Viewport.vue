<script setup lang="ts">
import { computed, onBeforeUnmount, onMounted, ref, watch } from 'vue';
import { Viewer, type Pick } from '../render/viewer';
import { useSandbox } from '../store/sandbox';
import { atomById } from '../chem/model';
import { element } from '../chem/elements';
import SimStats from './SimStats.vue';

const sb = useSandbox();
const host = ref<HTMLDivElement>();
let viewer: Viewer | null = null;

defineExpose({ fitView: () => viewer?.fitView() });

function onClick(pick: Pick, ev: PointerEvent) {
  const { ui, selection } = sb;
  const order = ui.bondOrder;
  switch (ui.tool) {
    case 'add':
      if (pick.kind === 'atom') {
        if (ev.altKey) sb.changeElement(pick.id, ui.element);
        else sb.growFrom(pick.id, ui.element, order);
      } else if (pick.kind === 'bond') sb.cycleBondOrder(pick.id);
      else {
        const a = sb.addAtomAt(ui.element, pick.point);
        selection.atoms.clear();
        selection.bonds.clear();
        selection.atoms.add(a.id);
      }
      break;
    case 'bond':
      if (pick.kind === 'atom') {
        if (selection.bondStart == null) selection.bondStart = pick.id;
        else if (selection.bondStart === pick.id) selection.bondStart = null;
        else {
          sb.connect(selection.bondStart, pick.id, order);
          selection.bondStart = ev.shiftKey ? pick.id : null;
        }
      } else if (pick.kind === 'bond') sb.cycleBondOrder(pick.id);
      else selection.bondStart = null;
      break;
    case 'erase':
      if (pick.kind === 'atom') sb.erase('atom', pick.id);
      else if (pick.kind === 'bond') sb.erase('bond', pick.id);
      break;
    case 'move':
      if (!ev.shiftKey) {
        selection.atoms.clear();
        selection.bonds.clear();
      }
      if (pick.kind === 'atom') {
        if (selection.atoms.has(pick.id)) selection.atoms.delete(pick.id);
        else selection.atoms.add(pick.id);
      } else if (pick.kind === 'bond') {
        if (selection.bonds.has(pick.id)) selection.bonds.delete(pick.id);
        else selection.bonds.add(pick.id);
      }
      break;
  }
  // In "add" mode, clicking an atom clears the selection
  if (ui.tool === 'add' && pick.kind === 'atom' && !ev.altKey) {
    selection.atoms.clear();
    selection.bonds.clear();
  }
  pushState();
}

function onHover(pick: Pick | null, screen: { x: number; y: number }) {
  const h = sb.hover;
  const atom = pick?.kind === 'atom' ? pick.id : null;
  const bond = pick?.kind === 'bond' ? pick.id : null;
  h.x = screen.x;
  h.y = screen.y;
  if (atom !== h.atom || bond !== h.bond) {
    h.atom = atom;
    h.bond = bond;
    pushState();
  }
}

function pushState() {
  if (!viewer) return;
  const atoms = new Set(sb.selection.atoms);
  if (sb.selection.bondStart != null) atoms.add(sb.selection.bondStart);
  viewer.setState({
    style: sb.ui.style,
    selectedAtoms: atoms,
    selectedBonds: new Set(sb.selection.bonds),
    hoverAtom: sb.hover.atom,
    hoverBond: sb.hover.bond,
    atomFlags: sb.atomFlags.value,
    aromaticBonds: sb.analysis.value?.aromaticBonds ?? new Set(),
    aromaticRings: sb.analysis.value?.aromaticRings ?? [],
  });
}

onMounted(() => {
  viewer = new Viewer(host.value!, {
    onClick,
    onHover,
    canDrag: () => sb.ui.tool === 'move',
    onDragStart: (id, mode) => {
      sb.hover.atom = sb.hover.bond = null;
      sb.dragStart(id, mode);
    },
    onDrag: (id, p) => sb.dragMove(id, p),
    onRotate: (axis, angle) => sb.dragRotate(axis, angle),
    onDragEnd: () => sb.dragEnd(),
    onFrame: (dt) => sb.tick(dt),
  });
  viewer.setModel(sb.model.value);
  pushState();
  if (import.meta.env.DEV || new URLSearchParams(location.search).has('debug')) {
    (window as unknown as { chemlabViewer: Viewer }).chemlabViewer = viewer;
  }
});

onBeforeUnmount(() => viewer?.dispose());

// Model replaced (new object) → reframe
watch(sb.model, (m) => {
  viewer?.setModel(m);
  pushState();
  requestAnimationFrame(() => viewer?.fitView());
});
watch(sb.topologyVersion, pushState);
watch(sb.geometryVersion, () => viewer?.updatePositions());
watch(sb.fitRequest, () => requestAnimationFrame(() => viewer?.fitView()));
watch(
  () => [sb.sim.used, sb.sim.box, sb.sim.boxSize, ...sb.sim.center],
  () => viewer?.setContainer(sb.sim.used && sb.sim.box ? { center: sb.sim.center, size: sb.sim.boxSize } : null),
  { immediate: true },
);
watch(
  () => [sb.ui.style, sb.analysis.value, sb.atomFlags.value, sb.selection.atoms.size, sb.selection.bonds.size, sb.selection.bondStart],
  pushState,
);
watch(
  () => sb.ui.showGrid,
  (v) => viewer?.setGridVisible(v),
);

const tooltip = computed(() => {
  void sb.topologyVersion.value;
  const m = sb.model.value;
  if (sb.hover.atom != null) {
    const a = atomById(m, sb.hover.atom);
    if (!a) return null;
    const e = element(a.symbol);
    const issue = sb.analysis.value?.issues.find((i) => i.atomId === a.id);
    const chg = a.charge ? ` (${a.charge > 0 ? '+' : ''}${a.charge})` : '';
    return { title: `${e.name} · ${a.symbol}${chg}`, sub: issue?.message ?? `Z = ${e.z}`, kind: issue?.severity };
  }
  if (sb.hover.bond != null) {
    const b = m.bonds.find((x) => x.id === sb.hover.bond);
    if (!b) return null;
    const A = atomById(m, b.a)!, B = atomById(m, b.b)!;
    const len = Math.hypot(A.x - B.x, A.y - B.y, A.z - B.z);
    const sym = ['', '–', '=', '≡'][b.order];
    return { title: `${A.symbol}${sym}${B.symbol}`, sub: `${len.toFixed(3)} Å`, kind: undefined };
  }
  return null;
});

function onDrop(ev: DragEvent) {
  const file = ev.dataTransfer?.files?.[0];
  if (file) sb.importFile(file);
}

const hint = computed(() => {
  switch (sb.ui.tool) {
    case 'add':
      return `Click empty space: new ${sb.ui.element} · click an atom: bond a ${sb.ui.element} · Alt+click: replace element · click a bond: change order`;
    case 'bond':
      return sb.selection.bondStart == null
        ? 'Click an atom, then another to bond them (Shift: keep building the chain)'
        : 'Now click the second atom';
    case 'erase':
      return 'Click an atom or a bond to delete it';
    case 'move':
      return 'Drag an atom to move it · Shift+drag: move the whole molecule · Alt+drag: rotate it · click to select (Shift: multiple)';
  }
  return '';
});
</script>

<template>
  <div class="viewport">
    <div
      ref="host"
      class="canvas-host"
      :class="`tool-${sb.ui.tool}`"
      @dragover.prevent
      @drop.prevent="onDrop"
    />
    <div
      v-if="tooltip"
      class="tooltip"
      :class="tooltip.kind"
      :style="{ left: `${sb.hover.x + 14}px`, top: `${sb.hover.y + 14}px` }"
    >
      <strong>{{ tooltip.title }}</strong>
      <span>{{ tooltip.sub }}</span>
    </div>
    <div class="hint">{{ hint }}</div>
    <SimStats v-if="sb.sim.used" />
    <div v-if="!sb.model.value.atoms.length" class="empty-state">
      <p>Pick an element from the periodic table and click here to start,</p>
      <p>load a molecule from SMILES, or drop an .xyz / .mol file here.</p>
    </div>
    <div v-if="sb.ui.busy" class="busy"><span class="spinner" />{{ sb.ui.busy }}</div>
  </div>
</template>

<style scoped>
.viewport {
  position: relative;
  width: 100%;
  height: 100%;
  overflow: hidden;
  background: var(--canvas);
}
.canvas-host {
  position: absolute;
  inset: 0;
}
.canvas-host.tool-add,
.canvas-host.tool-bond {
  cursor: crosshair;
}
.canvas-host.tool-erase {
  cursor: not-allowed;
}
.canvas-host.tool-move {
  cursor: grab;
}
.tooltip {
  position: absolute;
  pointer-events: none;
  background: var(--panel-raised);
  border: 1px solid var(--border);
  border-radius: 6px;
  padding: 6px 9px;
  display: flex;
  flex-direction: column;
  gap: 2px;
  font-size: 12px;
  box-shadow: 0 6px 20px rgba(0, 0, 0, 0.35);
  white-space: nowrap;
}
.tooltip span {
  color: var(--text-dim);
}
.tooltip.error {
  border-color: var(--error);
}
.tooltip.error span {
  color: var(--error);
}
.tooltip.warning span {
  color: var(--warning);
}
.hint {
  position: absolute;
  left: 50%;
  bottom: 10px;
  transform: translateX(-50%);
  font-size: 12px;
  color: var(--text-dim);
  background: rgba(14, 17, 23, 0.75);
  padding: 5px 10px;
  border-radius: 6px;
  pointer-events: none;
  max-width: 90%;
  text-align: center;
}
.empty-state {
  position: absolute;
  inset: 0;
  display: grid;
  place-content: center;
  text-align: center;
  color: var(--text-dim);
  pointer-events: none;
  font-size: 14px;
}
.empty-state p {
  margin: 2px 0;
}
.busy {
  position: absolute;
  top: 12px;
  left: 50%;
  transform: translateX(-50%);
  background: var(--panel-raised);
  border: 1px solid var(--border);
  padding: 6px 12px;
  border-radius: 999px;
  font-size: 12px;
  display: flex;
  gap: 8px;
  align-items: center;
}
.spinner {
  width: 12px;
  height: 12px;
  border: 2px solid var(--border);
  border-top-color: var(--accent);
  border-radius: 50%;
  animation: spin 0.8s linear infinite;
}
@keyframes spin {
  to {
    transform: rotate(360deg);
  }
}
</style>
