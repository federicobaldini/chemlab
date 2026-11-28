<script setup lang="ts">
/** Sidebar controls for the molecular dynamics: run/pause, temperature, container, filling. */
import { ref } from 'vue';
import { useSandbox } from '../store/sandbox';
import { EXAMPLE_GROUPS } from '../chem/examples';

const sb = useSandbox();
const fillChoice = ref('3:4'); // Reactive species › Methyl radical
const fillCount = ref(10);

function fill() {
  const [g, i] = fillChoice.value.split(':').map(Number);
  const e = EXAMPLE_GROUPS[g]?.items[i];
  if (e) sb.fillBox(e.smiles, e.name, Math.max(1, Math.min(200, Math.round(fillCount.value))));
}
</script>

<template>
  <section class="sim">
    <h3>Simulation</h3>
    <button class="action primary run" :disabled="!!sb.ui.busy" @click="sb.sim.running ? sb.stopSim() : sb.startSim()">
      {{ sb.sim.running ? '❚❚ Pause' : '▶ Run dynamics' }}
    </button>
    <label class="slider">
      <span>Temperature <strong>{{ sb.sim.temperature }} K</strong></span>
      <input v-model.number="sb.sim.temperature" type="range" min="10" max="3000" step="10" />
    </label>
    <label class="toggle" title="Closed container with soft walls: fixed volume, pressure measured on the walls">
      <input v-model="sb.sim.box" type="checkbox" />
      <span>Container</span>
    </label>
    <label v-if="sb.sim.box" class="slider">
      <span>Edge <strong>{{ sb.sim.boxSize }} Å</strong> <small>({{ (sb.sim.boxSize ** 3 / 1000).toFixed(1) }} nm³)</small></span>
      <input v-model.number="sb.sim.boxSize" type="range" min="8" max="80" step="1" />
    </label>
    <div class="fill">
      <span class="label">Fill the container with</span>
      <div class="fill-row">
        <input v-model.number="fillCount" type="number" min="1" max="200" class="count" aria-label="Number of molecules" />
        <span>×</span>
        <select v-model="fillChoice" aria-label="Molecule">
          <optgroup v-for="(g, gi) in EXAMPLE_GROUPS" :key="g.label" :label="g.label">
            <option v-for="(e, ei) in g.items" :key="e.name" :value="`${gi}:${ei}`">{{ e.name }}</option>
          </optgroup>
        </select>
      </div>
      <button class="action" :disabled="!!sb.ui.busy" @click="fill">Add to container</button>
    </div>
  </section>
</template>

<style scoped>
.sim {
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
.run {
  text-align: center;
  background: var(--accent-bg);
  border-color: var(--accent);
}
.slider {
  display: flex;
  flex-direction: column;
  gap: 2px;
  font-size: 12px;
  color: var(--text-dim);
}
.slider strong {
  color: var(--text);
  font-weight: 600;
  font-variant-numeric: tabular-nums;
}
.slider input {
  width: 100%;
  padding: 0;
  accent-color: var(--accent);
}
.toggle {
  display: flex;
  align-items: center;
  gap: 6px;
  font-size: 12px;
  cursor: pointer;
}
.fill {
  display: flex;
  flex-direction: column;
  gap: 4px;
  font-size: 12px;
}
.label {
  color: var(--text-dim);
}
.fill-row {
  display: flex;
  gap: 4px;
  align-items: center;
}
.count {
  width: 52px;
  padding: 4px 6px;
}
.fill-row select {
  flex: 1;
  min-width: 0;
  padding: 4px 6px;
}
small {
  font-size: 10px;
}
</style>
