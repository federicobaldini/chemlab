<script setup lang="ts">
import { onBeforeUnmount, onMounted, ref } from 'vue';
import Toolbar from './components/Toolbar.vue';
import Viewport from './components/Viewport.vue';
import InfoPanel from './components/InfoPanel.vue';
import PeriodicTable from './components/PeriodicTable.vue';
import { useSandbox } from './store/sandbox';
import { loadRDKit } from './chem/rdkit';
import { loadOCL } from './chem/ocl';
import type { BondOrder } from './chem/model';

const sb = useSandbox();
const viewport = ref<InstanceType<typeof Viewport>>();
const showTable = ref(true);
const loading = ref(true);
const loadError = ref('');

const ELEMENT_KEYS: Record<string, string> = { h: 'H', c: 'C', n: 'N', o: 'O', f: 'F', s: 'S', p: 'P', i: 'I' };

function onKey(ev: KeyboardEvent) {
  const t = ev.target as HTMLElement;
  if (t && (t.tagName === 'INPUT' || t.tagName === 'SELECT' || t.tagName === 'TEXTAREA')) return;
  const mod = ev.metaKey || ev.ctrlKey;
  if (mod && ev.key.toLowerCase() === 'z') {
    ev.preventDefault();
    if (ev.shiftKey) sb.redo();
    else sb.undo();
    return;
  }
  if (mod && ev.key.toLowerCase() === 'y') {
    ev.preventDefault();
    sb.redo();
    return;
  }
  if (mod) return;
  const k = ev.key.toLowerCase();
  if (ev.key === ' ') {
    if (t?.tagName === 'BUTTON') return; // the focused button handles Space itself
    ev.preventDefault();
    if (sb.sim.running) sb.stopSim();
    else sb.startSim();
  } else if (ev.key === 'Delete' || ev.key === 'Backspace') sb.eraseSelection();
  else if (ev.key === 'Escape') {
    sb.selection.atoms.clear();
    sb.selection.bonds.clear();
    sb.selection.bondStart = null;
  } else if (k === 'a') sb.ui.tool = 'add';
  else if (k === 'b') sb.ui.tool = 'bond';
  else if (k === 'v') sb.ui.tool = 'move';
  else if (k === 'e') sb.ui.tool = 'erase';
  else if (k === 'x') viewport.value?.fitView();
  else if (k === 'g') sb.ui.showGrid = !sb.ui.showGrid;
  else if (ev.key === 'F' || (k === 'f' && ev.shiftKey)) viewport.value?.fitView();
  else if (k in ELEMENT_KEYS) sb.ui.element = ELEMENT_KEYS[k];
  else if (['1', '2', '3'].includes(k)) {
    const order = Number(k) as BondOrder;
    if (sb.hover.bond != null) sb.setBondOrder(sb.hover.bond, order);
    else sb.ui.bondOrder = order;
  }
}

onMounted(async () => {
  window.addEventListener('keydown', onKey);
  try {
    await Promise.all([loadRDKit(), loadOCL()]);
    await sb.loadSmiles('Cn1cnc2c1c(=O)n(C)c(=O)n2C', 'Caffeine', 'replace');
  } catch (e) {
    loadError.value = (e as Error).message ?? String(e);
  } finally {
    loading.value = false;
  }
});
onBeforeUnmount(() => window.removeEventListener('keydown', onKey));
</script>

<template>
  <div class="app" :class="{ 'no-table': !showTable }">
    <header>
      <div class="brand">
        <span class="logo">⚛</span>
        <strong>ChemLab</strong>
        <span class="tag">3D molecular sandbox</span>
      </div>
      <div class="engines">
        <span title="Chemical validation, SMILES, InChI">RDKit</span>
        <span title="3D conformers and the MMFF94s+ force field">OpenChemLib · MMFF94</span>
        <span title="Rendering with impostor spheres">Three.js</span>
      </div>
      <button class="ghost" @click="showTable = !showTable">
        {{ showTable ? 'Hide' : 'Show' }} periodic table
      </button>
    </header>
    <Toolbar class="left panel" @fit="viewport?.fitView()" />
    <main class="center">
      <Viewport ref="viewport" />
    </main>
    <InfoPanel class="right panel" />
    <footer v-show="showTable" class="bottom panel">
      <PeriodicTable />
    </footer>

    <div class="toasts">
      <div v-for="t in sb.toasts.value" :key="t.id" class="toast" :class="t.kind">{{ t.text }}</div>
    </div>

    <div v-if="loading || loadError" class="splash">
      <div v-if="!loadError" class="splash-box">
        <span class="spinner" />
        <p>Loading the chemistry engines (RDKit WebAssembly, OpenChemLib)…</p>
      </div>
      <div v-else class="splash-box error">
        <p>Loading failed: {{ loadError }}</p>
      </div>
    </div>
  </div>
</template>

<style scoped>
.app {
  display: grid;
  grid-template-columns: 220px 1fr 280px;
  grid-template-rows: 44px 1fr auto;
  grid-template-areas:
    'header header header'
    'left center right'
    'bottom bottom bottom';
  height: 100vh;
  height: 100dvh;
}
header {
  grid-area: header;
  display: flex;
  align-items: center;
  gap: 16px;
  padding: 0 14px;
  border-bottom: 1px solid var(--border);
  background: var(--panel);
}
.brand {
  display: flex;
  align-items: baseline;
  gap: 8px;
}
.logo {
  color: var(--accent);
  font-size: 18px;
}
.tag {
  color: var(--text-dim);
  font-size: 12px;
}
.engines {
  display: flex;
  gap: 6px;
  margin-left: auto;
}
.engines span {
  font-size: 10px;
  color: var(--text-dim);
  border: 1px solid var(--border);
  padding: 2px 7px;
  border-radius: 999px;
}
.left {
  grid-area: left;
  border-right: 1px solid var(--border);
}
.right {
  grid-area: right;
  border-left: 1px solid var(--border);
}
.center {
  grid-area: center;
  min-width: 0;
  min-height: 0;
}
.bottom {
  grid-area: bottom;
  border-top: 1px solid var(--border);
}
.panel {
  background: var(--panel);
  min-height: 0;
}
.toasts {
  position: fixed;
  top: 54px;
  right: 296px;
  display: flex;
  flex-direction: column;
  gap: 6px;
  z-index: 20;
  pointer-events: none;
}
.toast {
  background: var(--panel-raised);
  border: 1px solid var(--border);
  border-left: 3px solid var(--accent);
  padding: 8px 12px;
  border-radius: 6px;
  font-size: 12px;
  max-width: 380px;
  overflow-wrap: anywhere;
  box-shadow: 0 8px 24px rgba(0, 0, 0, 0.4);
  animation: slide 0.2s ease-out;
}
.toast.success {
  border-left-color: var(--ok);
}
.toast.warning {
  border-left-color: var(--warning);
}
.toast.error {
  border-left-color: var(--error);
}
@keyframes slide {
  from {
    transform: translateX(20px);
    opacity: 0;
  }
}
.splash {
  position: fixed;
  inset: 0;
  background: rgba(10, 12, 16, 0.85);
  display: grid;
  place-items: center;
  z-index: 50;
}
.splash-box {
  display: flex;
  align-items: center;
  gap: 12px;
  background: var(--panel);
  border: 1px solid var(--border);
  padding: 18px 22px;
  border-radius: 10px;
}
.splash-box.error {
  color: var(--error);
}
.spinner {
  width: 18px;
  height: 18px;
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
@media (max-width: 900px) {
  .app {
    grid-template-columns: 180px 1fr;
    grid-template-areas:
      'header header'
      'left center'
      'bottom bottom';
  }
  .right {
    display: none;
  }
  .engines {
    display: none;
  }
}
</style>
