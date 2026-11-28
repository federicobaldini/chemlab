<script setup lang="ts">
/**
 * Small time-series line chart (one series, one axis) with a hover crosshair and tooltip.
 * The title names the series, so no legend is needed.
 */
import { computed, ref } from 'vue';

const props = defineProps<{
  title: string;
  unit: string;
  points: { t: number; v: number }[];
  /** Optional dashed reference value (e.g. the thermostat target). */
  reference?: number | null;
  referenceLabel?: string;
  digits?: number;
}>();

const W = 236, H = 64, PAD_X = 2, PAD_TOP = 6, PAD_BOTTOM = 4;
const hover = ref<number | null>(null);

const range = computed(() => {
  const vs = props.points.map((p) => p.v);
  if (props.reference != null) vs.push(props.reference);
  if (!vs.length) return { min: 0, max: 1 };
  let min = Math.min(...vs), max = Math.max(...vs);
  if (max - min < 1e-9) {
    min -= 1;
    max += 1;
  }
  const pad = (max - min) * 0.1;
  return { min: Math.max(0, min - pad), max: max + pad };
});

const x = (i: number) => PAD_X + (i / Math.max(1, props.points.length - 1)) * (W - 2 * PAD_X);
const y = (v: number) => PAD_TOP + (1 - (v - range.value.min) / (range.value.max - range.value.min)) * (H - PAD_TOP - PAD_BOTTOM);

const path = computed(() => props.points.map((p, i) => `${i ? 'L' : 'M'}${x(i).toFixed(1)},${y(p.v).toFixed(1)}`).join(''));
const fmt = (v: number) => v.toFixed(props.digits ?? 0);
const current = computed(() => (props.points.length ? props.points[props.points.length - 1].v : null));

function onMove(ev: PointerEvent) {
  const rect = (ev.currentTarget as SVGElement).getBoundingClientRect();
  const frac = (ev.clientX - rect.left) / rect.width;
  const n = props.points.length;
  hover.value = n ? Math.max(0, Math.min(n - 1, Math.round(frac * (n - 1)))) : null;
}
</script>

<template>
  <figure class="spark">
    <figcaption>
      <span class="title">{{ title }}</span>
      <span class="value">{{ current == null ? '—' : `${fmt(current)} ${unit}` }}</span>
    </figcaption>
    <div class="plot">
      <svg :viewBox="`0 0 ${W} ${H}`" :width="W" :height="H" role="img" :aria-label="`${title} over time`" @pointermove="onMove" @pointerleave="hover = null">
        <line :x1="0" :x2="W" :y1="H - PAD_BOTTOM" :y2="H - PAD_BOTTOM" class="baseline" />
        <line v-if="reference != null" :x1="0" :x2="W" :y1="y(reference)" :y2="y(reference)" class="reference" />
        <path :d="path" class="series" />
        <template v-if="hover != null && points[hover]">
          <line :x1="x(hover)" :x2="x(hover)" :y1="0" :y2="H" class="crosshair" />
          <circle :cx="x(hover)" :cy="y(points[hover].v)" r="4" class="marker" />
        </template>
        <!-- wide transparent hit area -->
        <rect x="0" y="0" :width="W" :height="H" fill="transparent" />
      </svg>
      <div
        v-if="hover != null && points[hover]"
        class="tip"
        :style="x(hover) > W / 2 ? { right: `${W - x(hover) + 8}px` } : { left: `${x(hover) + 8}px` }"
      >
        <strong>{{ fmt(points[hover].v) }} {{ unit }}</strong>
        <span>t = {{ points[hover].t.toFixed(2) }} ps</span>
      </div>
    </div>
    <div v-if="reference != null && referenceLabel" class="ref-label">- - {{ referenceLabel }}</div>
  </figure>
</template>

<style scoped>
.spark {
  margin: 0;
}
figcaption {
  display: flex;
  justify-content: space-between;
  font-size: 11px;
  margin-bottom: 2px;
}
.title {
  color: var(--text-dim);
}
.value {
  color: var(--text);
  font-variant-numeric: tabular-nums;
}
.plot {
  position: relative;
}
svg {
  display: block;
  max-width: 100%;
  height: auto;
  cursor: crosshair;
}
.series {
  fill: none;
  stroke: var(--accent);
  stroke-width: 2;
  stroke-linejoin: round;
  stroke-linecap: round;
}
.baseline {
  stroke: var(--border);
  stroke-width: 1;
}
.reference {
  stroke: var(--text-dim);
  stroke-width: 1;
  stroke-dasharray: 3 3;
  opacity: 0.7;
}
.crosshair {
  stroke: var(--text-dim);
  stroke-width: 1;
}
.marker {
  fill: var(--accent);
  stroke: var(--panel);
  stroke-width: 2;
}
.tip {
  position: absolute;
  top: 2px;
  background: var(--panel-raised);
  border: 1px solid var(--border);
  border-radius: 5px;
  padding: 3px 7px;
  font-size: 11px;
  display: flex;
  flex-direction: column;
  white-space: nowrap;
  pointer-events: none;
  font-variant-numeric: tabular-nums;
}
.tip span {
  color: var(--text-dim);
}
.ref-label {
  font-size: 10px;
  color: var(--text-dim);
}
</style>
