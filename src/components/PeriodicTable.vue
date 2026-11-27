<script setup lang="ts">
import { computed } from 'vue';
import { ELEMENTS, FAMILY_LABELS, MMFF_ELEMENTS, type ElementData } from '../chem/elements';
import { uffSupports } from '../chem/uff';
import { useSandbox } from '../store/sandbox';

const sb = useSandbox();

const FAMILY_COLORS: Record<string, string> = {
  'Alkali metal': '#c2554b',
  'Alkaline earth metal': '#c98a3f',
  'Transition metal': '#a3874d',
  'Post-transition metal': '#5f8a8b',
  Metalloid: '#5c9a6b',
  Nonmetal: '#4c86b8',
  Halogen: '#3fa3a0',
  'Noble gas': '#8467b5',
  Lanthanide: '#b0607f',
  Actinide: '#9a5aa0',
};

const families = Object.keys(FAMILY_COLORS);

function tileStyle(e: ElementData) {
  return {
    gridColumn: String(e.x),
    gridRow: String(e.y),
    '--family': FAMILY_COLORS[e.block] ?? '#666',
    '--cpk': e.color,
  };
}

function title(e: ElementData) {
  const lines = [
    `${e.name} (${e.symbol}), Z = ${e.z}`,
    `Mass: ${e.mass} u`,
    `Electronegativity: ${e.electronegativity ?? 'n/a'}`,
    `Covalent radius: ${e.covalentRadius} Å${e.estimated.includes('covalentRadius') ? ' (estimate)' : ''}`,
    `Van der Waals radius: ${e.vdwRadius} Å${e.estimated.includes('vdwRadius') ? ' (estimate)' : ''}`,
    `Configuration: ${e.config}`,
    MMFF_ELEMENTS.has(e.symbol)
      ? 'Force field: MMFF94 and UFF'
      : uffSupports(e.symbol)
        ? 'Force field: UFF'
        : 'Force field: simplified VSEPR model (no UFF parameters)',
  ];
  return lines.join('\n');
}

const selected = computed(() => sb.ui.element);

function pick(e: ElementData) {
  sb.ui.element = e.symbol;
  if (sb.ui.tool !== 'add') sb.ui.tool = 'add';
}
</script>

<template>
  <div class="ptable-wrap">
    <div class="ptable">
      <button
        v-for="e in ELEMENTS"
        :key="e.z"
        class="tile"
        :class="{ active: selected === e.symbol, mmff: MMFF_ELEMENTS.has(e.symbol) }"
        :style="tileStyle(e)"
        :title="title(e)"
        @click="pick(e)"
      >
        <span class="z">{{ e.z }}</span>
        <span class="sym">{{ e.symbol }}</span>
        <span class="dot" />
      </button>
      <div class="spacer" />
      <div class="legend">
        <span v-for="f in families" :key="f" class="chip" :style="{ '--family': FAMILY_COLORS[f] }">
          {{ FAMILY_LABELS[f] }}
        </span>
        <span class="chip mmff-chip">● = MMFF94 parameters</span>
      </div>
    </div>
  </div>
</template>

<style scoped>
.ptable-wrap {
  padding: 6px 12px 8px;
  overflow-x: auto;
}
.ptable {
  display: grid;
  grid-template-columns: repeat(18, minmax(30px, 1fr));
  grid-template-rows: repeat(7, 30px) 6px repeat(2, 30px);
  gap: 2px;
  min-width: 640px;
  max-width: 980px;
  margin: 0 auto;
  position: relative;
}
.spacer {
  grid-row: 8;
  grid-column: 1 / -1;
}
.tile {
  position: relative;
  height: 30px;
  border: 1px solid transparent;
  border-radius: 4px;
  background: color-mix(in srgb, var(--family) 28%, #151a22);
  color: var(--text);
  display: flex;
  flex-direction: column;
  align-items: center;
  justify-content: center;
  padding: 0;
  cursor: pointer;
  transition: transform 0.08s, background 0.1s;
  min-height: 0;
}
.tile:hover {
  background: color-mix(in srgb, var(--family) 50%, #151a22);
  transform: translateY(-1px);
}
.tile.active {
  border-color: var(--accent);
  background: color-mix(in srgb, var(--family) 65%, #151a22);
  box-shadow: 0 0 0 1px var(--accent);
}
.z {
  position: absolute;
  top: 1px;
  left: 3px;
  font-size: 8px;
  color: var(--text-dim);
}
.sym {
  font-weight: 600;
  font-size: 12px;
}
.dot {
  position: absolute;
  bottom: 3px;
  right: 3px;
  width: 6px;
  height: 6px;
  border-radius: 50%;
  background: var(--cpk);
  box-shadow: 0 0 0 1px rgba(0, 0, 0, 0.5);
}
.tile.mmff::after {
  content: '●';
  position: absolute;
  top: 0;
  right: 3px;
  font-size: 7px;
  color: var(--accent);
}
.legend {
  grid-column: 3 / 13;
  grid-row: 1 / 4;
  display: flex;
  flex-wrap: wrap;
  gap: 4px;
  align-content: center;
  padding: 0 8px;
}
.chip {
  font-size: 10px;
  padding: 2px 6px;
  border-radius: 999px;
  background: color-mix(in srgb, var(--family) 35%, #151a22);
  color: var(--text);
}
.mmff-chip {
  background: transparent;
  color: var(--accent);
}
</style>
