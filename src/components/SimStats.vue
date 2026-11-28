<script setup lang="ts">
/** Live readings of the molecular dynamics, shown over the 3D view. */
import { computed } from 'vue';
import { useSandbox } from '../store/sandbox';
import Sparkline from './Sparkline.vue';

const sb = useSandbox();
const s = sb.simStats;

const temperatures = computed(() => sb.simHistory.value.map((h) => ({ t: h.t, v: h.T })));
const pressures = computed(() => sb.simHistory.value.filter((h) => h.P != null).map((h) => ({ t: h.t, v: h.P as number })));
const volume = computed(() => (sb.sim.box ? sb.sim.boxSize ** 3 / 1000 : null));
const fmtP = (p: number | null) => (p == null ? '—' : p >= 100 ? p.toFixed(0) : p.toFixed(1));
</script>

<template>
  <section class="sim-stats" aria-label="Simulation readings">
    <header>
      <span class="dot" :class="{ on: sb.sim.running }" />
      <strong>{{ sb.sim.running ? 'Running' : 'Paused' }}</strong>
      <span class="time">t = {{ s.time.toFixed(2) }} ps</span>
    </header>
    <dl>
      <dt>Temperature</dt>
      <dd>{{ s.temperature.toFixed(0) }} K <small>target {{ sb.sim.temperature }} K</small></dd>
      <dt>Pressure</dt>
      <dd>
        {{ sb.sim.box ? `${fmtP(s.pressure)} atm` : 'open space' }}
        <small v-if="s.idealPressure != null">average · ideal gas {{ fmtP(s.idealPressure) }} atm</small>
      </dd>
      <dt>Volume</dt>
      <dd>{{ volume == null ? '—' : `${volume.toFixed(volume < 10 ? 2 : 1)} nm³` }}</dd>
      <dt>Molecules</dt>
      <dd>{{ s.molecules }}</dd>
      <dt>Reactions</dt>
      <dd>{{ s.reactions }}</dd>
    </dl>
    <Sparkline title="Temperature" unit="K" :points="temperatures" :reference="sb.sim.temperature" reference-label="thermostat target" />
    <Sparkline v-if="sb.sim.box" title="Pressure on the walls" unit="atm" :points="pressures" :digits="1" />
  </section>
</template>

<style scoped>
.sim-stats {
  position: absolute;
  top: 12px;
  left: 12px;
  width: 260px;
  background: rgba(20, 25, 34, 0.92);
  border: 1px solid var(--border);
  border-radius: 8px;
  padding: 10px 12px;
  display: flex;
  flex-direction: column;
  gap: 8px;
  font-size: 12px;
  box-shadow: 0 8px 24px rgba(0, 0, 0, 0.35);
}
header {
  display: flex;
  align-items: center;
  gap: 6px;
}
.time {
  margin-left: auto;
  color: var(--text-dim);
  font-variant-numeric: tabular-nums;
}
.dot {
  width: 8px;
  height: 8px;
  border-radius: 50%;
  background: var(--text-dim);
}
.dot.on {
  background: var(--ok);
}
dl {
  display: grid;
  grid-template-columns: auto 1fr;
  gap: 3px 10px;
  margin: 0;
}
dt {
  color: var(--text-dim);
}
dd {
  margin: 0;
  text-align: right;
  font-variant-numeric: tabular-nums;
}
small {
  display: block;
  color: var(--text-dim);
  font-size: 10px;
}
</style>
