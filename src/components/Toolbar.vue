<script setup lang="ts">
import { ref } from 'vue';
import { useSandbox, type Tool } from '../store/sandbox';
import type { BondOrder } from '../chem/model';
import type { DisplayStyle } from '../render/viewer';

const emit = defineEmits<{ fit: [] }>();
const sb = useSandbox();
const smiles = ref('');
const fileInput = ref<HTMLInputElement>();

function onFile(ev: Event) {
  const input = ev.target as HTMLInputElement;
  const file = input.files?.[0];
  if (file) sb.importFile(file);
  input.value = '';
}

const tools: { id: Tool; label: string; key: string; icon: string }[] = [
  { id: 'add', label: 'Add', key: 'A', icon: '＋' },
  { id: 'bond', label: 'Bond', key: 'B', icon: '⟋' },
  { id: 'move', label: 'Move', key: 'V', icon: '✥' },
  { id: 'erase', label: 'Erase', key: 'E', icon: '⌫' },
];

const orders: { v: BondOrder; label: string }[] = [
  { v: 1, label: '–' },
  { v: 2, label: '=' },
  { v: 3, label: '≡' },
];

const styles: { v: DisplayStyle; label: string }[] = [
  { v: 'ballstick', label: 'Ball and stick' },
  { v: 'stick', label: 'Sticks' },
  { v: 'spacefill', label: 'Van der Waals' },
];

const examples: { name: string; smiles: string }[] = [
  { name: 'Water', smiles: 'O' },
  { name: 'Methane', smiles: 'C' },
  { name: 'Ethanol', smiles: 'CCO' },
  { name: 'Benzene', smiles: 'c1ccccc1' },
  { name: 'Cyclohexane', smiles: 'C1CCCCC1' },
  { name: 'Glucose', smiles: 'OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O' },
  { name: 'Aspirin', smiles: 'CC(=O)Oc1ccccc1C(=O)O' },
  { name: 'Caffeine', smiles: 'Cn1cnc2c1c(=O)n(C)c(=O)n2C' },
  { name: 'Paracetamol', smiles: 'CC(=O)Nc1ccc(O)cc1' },
  { name: 'Ibuprofen', smiles: 'CC(C)Cc1ccc(cc1)C(C)C(=O)O' },
  { name: 'Alanine', smiles: 'C[C@@H](C(=O)O)N' },
  { name: 'Cholesterol', smiles: 'C[C@H](CCCC(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@@H](C4)O)C)C' },
  { name: 'Sulfur hexafluoride', smiles: 'FS(F)(F)(F)(F)F' },
  { name: 'Xenon tetrafluoride', smiles: 'F[Xe](F)(F)F' },
];

async function load() {
  if (await sb.loadSmiles(smiles.value)) smiles.value = '';
}

function loadExample(ev: Event) {
  const sel = ev.target as HTMLSelectElement;
  if (sel.value) sb.loadSmiles(sel.value);
  sel.value = '';
}
</script>

<template>
  <aside class="toolbar">
    <section>
      <h3>Tools</h3>
      <div class="tool-grid">
        <button
          v-for="t in tools"
          :key="t.id"
          class="tool"
          :class="{ active: sb.ui.tool === t.id }"
          :title="`${t.label} (${t.key})`"
          @click="sb.ui.tool = t.id"
        >
          <span class="icon">{{ t.icon }}</span>
          <span>{{ t.label }}</span>
        </button>
      </div>
      <div class="row">
        <label>Bond</label>
        <div class="segmented">
          <button
            v-for="o in orders"
            :key="o.v"
            :class="{ active: sb.ui.bondOrder === o.v }"
            :title="`Order ${o.v} (key ${o.v})`"
            @click="sb.ui.bondOrder = o.v"
          >
            {{ o.label }}
          </button>
        </div>
      </div>
      <div class="row">
        <label>Element</label>
        <span class="current-el">{{ sb.ui.element }}</span>
      </div>
    </section>

    <section>
      <h3>Chemistry</h3>
      <div class="row">
        <label>Force field</label>
        <select v-model="sb.ui.optimizer" class="ff-select" title="Used by Optimize geometry. Real-time physics always uses UFF.">
          <option value="auto">Auto</option>
          <option value="mmff">MMFF94s+</option>
          <option value="uff">UFF</option>
        </select>
      </div>
      <button class="action primary" :disabled="!!sb.ui.busy" title="Auto: MMFF94s+ for organic molecules, UFF for everything else up to Lr" @click="sb.optimize()">
        Optimize geometry
      </button>
      <button class="action" :disabled="!!sb.ui.busy" title="Fill open valences with hydrogens (H)" @click="sb.addHydrogensAction()">Add hydrogens</button>
      <button class="action" :disabled="!!sb.ui.busy" @click="sb.removeHydrogens()">Remove hydrogens</button>
      <button class="action" :disabled="!!sb.ui.busy" title="New 3D conformer from the topology alone (OpenChemLib)" @click="sb.regenerate()">
        Regenerate conformer
      </button>
      <button class="action" :disabled="!!sb.ui.busy" title="Bond every pair of atoms closer than the sum of their covalent radii + 0.4 Å" @click="sb.detectBondsAction()">
        Detect bonds
      </button>
      <label class="toggle">
        <input v-model="sb.ui.livePhysics" type="checkbox" />
        <span>Real-time physics</span>
      </label>
    </section>

    <section>
      <h3>Load molecule</h3>
      <form class="smiles" @submit.prevent="load">
        <input v-model="smiles" placeholder="SMILES, e.g. CC(=O)O" spellcheck="false" />
        <button type="submit" :disabled="!smiles.trim()">Load</button>
      </form>
      <select class="examples" @change="loadExample">
        <option value="">Examples…</option>
        <option v-for="e in examples" :key="e.name" :value="e.smiles">{{ e.name }}</option>
      </select>
      <button class="action" :disabled="!!sb.ui.busy" title="Open an .xyz, .mol or .sdf file (or drop it on the 3D view)" @click="fileInput?.click()">
        Import file…
      </button>
      <input ref="fileInput" type="file" accept=".xyz,.mol,.sdf,.mdl" hidden @change="onFile" />
    </section>

    <section>
      <h3>View</h3>
      <select v-model="sb.ui.style">
        <option v-for="s in styles" :key="s.v" :value="s.v">{{ s.label }}</option>
      </select>
      <label class="toggle">
        <input v-model="sb.ui.showGrid" type="checkbox" />
        <span>Grid</span>
      </label>
      <button class="action" @click="emit('fit')">Fit view (X)</button>
    </section>

    <section>
      <h3>Edit</h3>
      <div class="two">
        <button class="action" :disabled="!sb.canUndo.value" title="Ctrl/⌘+Z" @click="sb.undo()">Undo</button>
        <button class="action" :disabled="!sb.canRedo.value" title="Ctrl/⌘+Shift+Z" @click="sb.redo()">Redo</button>
      </div>
      <div class="two">
        <button class="action" @click="sb.exportFile('mol')">Export .mol</button>
        <button class="action" @click="sb.exportFile('xyz')">Export .xyz</button>
      </div>
      <button class="action danger" @click="sb.clearAll()">Clear all</button>
    </section>
  </aside>
</template>

<style scoped>
.toolbar {
  display: flex;
  flex-direction: column;
  gap: 14px;
  padding: 12px;
  overflow-y: auto;
}
section {
  display: flex;
  flex-direction: column;
  gap: 6px;
}
h3 {
  margin: 0 0 2px;
  font-size: 11px;
  text-transform: uppercase;
  letter-spacing: 0.06em;
  color: var(--text-dim);
  font-weight: 600;
}
.tool-grid {
  display: grid;
  grid-template-columns: 1fr 1fr;
  gap: 4px;
}
.tool {
  display: flex;
  flex-direction: column;
  align-items: center;
  gap: 2px;
  padding: 7px 4px;
  font-size: 11px;
}
.tool .icon {
  font-size: 16px;
  line-height: 1;
}
.tool.active,
.segmented button.active {
  background: var(--accent-bg);
  border-color: var(--accent);
  color: var(--text);
}
.row {
  display: flex;
  align-items: center;
  justify-content: space-between;
  font-size: 12px;
  color: var(--text-dim);
}
.segmented {
  display: flex;
}
.segmented button {
  width: 32px;
  border-radius: 0;
  font-size: 14px;
  padding: 3px 0;
}
.segmented button:first-child {
  border-radius: 5px 0 0 5px;
}
.segmented button:last-child {
  border-radius: 0 5px 5px 0;
}
.current-el {
  font-weight: 700;
  color: var(--text);
  font-size: 15px;
  background: var(--panel-raised);
  border: 1px solid var(--border);
  border-radius: 5px;
  padding: 1px 8px;
}
.action {
  text-align: left;
}
.action.primary {
  background: var(--accent-bg);
  border-color: var(--accent);
}
.action.danger:hover {
  border-color: var(--error);
  color: var(--error);
}
.two {
  display: grid;
  grid-template-columns: 1fr 1fr;
  gap: 4px;
}
.two .action {
  text-align: center;
}
.toggle {
  display: flex;
  align-items: center;
  gap: 6px;
  font-size: 12px;
  cursor: pointer;
}
.ff-select {
  padding: 2px 6px;
  font-size: 12px;
}
.smiles {
  display: flex;
  gap: 4px;
}
.smiles input {
  flex: 1;
  min-width: 0;
}
</style>
