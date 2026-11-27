<script setup lang="ts">
import { computed } from 'vue';
import { useSandbox } from '../store/sandbox';
import { element, FAMILY_LABELS, MMFF_ELEMENTS } from '../chem/elements';
import { uffSupports } from '../chem/uff';
import { atomById, neighbors } from '../chem/model';
import { idealBondLength, lonePairCount } from '../chem/geometry';
import type { BondOrder } from '../chem/model';

const sb = useSandbox();

const a = computed(() => sb.analysis.value);

const counts = computed(() => {
  void sb.topologyVersion.value;
  const m = sb.model.value;
  return { atoms: m.atoms.length, bonds: m.bonds.length };
});

const status = computed(() => {
  const r = a.value;
  if (!counts.value.atoms) return { cls: 'neutral', text: 'Empty' };
  if (!r) return { cls: 'neutral', text: 'Analyzing…' };
  if (!r.valid) return { cls: 'error', text: 'Invalid structure' };
  if (r.implicitH.size) return { cls: 'warning', text: 'Open valences' };
  return { cls: 'ok', text: 'Chemically valid' };
});

const atomInfo = computed(() => {
  void sb.geometryVersion.value;
  const atom = sb.selectedAtom.value;
  if (!atom) return null;
  const m = sb.model.value;
  const e = element(atom.symbol);
  const nbs = neighbors(m, atom.id);
  const valence = nbs.reduce((s, n) => s + n.bond.order, 0);
  const lp = lonePairCount(m, atom.id);
  const steric = nbs.length + lp;
  const geom = ['—', '—', 'linear', 'trigonal planar', 'tetrahedral', 'trigonal bipyramidal', 'octahedral'][steric] ?? `${steric}-coordinate`;
  return { atom, e, nbs: nbs.length, valence, lp, steric, geom, implicitH: a.value?.implicitH.get(atom.id) ?? 0 };
});

const bondInfo = computed(() => {
  void sb.geometryVersion.value;
  const b = sb.selectedBond.value;
  if (!b) return null;
  const m = sb.model.value;
  const A = atomById(m, b.a)!, B = atomById(m, b.b)!;
  const len = Math.hypot(A.x - B.x, A.y - B.y, A.z - B.z);
  return { b, A, B, len, ideal: idealBondLength(A.symbol, B.symbol, b.order) };
});

const currentEl = computed(() => element(sb.ui.element));

function selectAtom(id: number) {
  sb.selection.atoms.clear();
  sb.selection.bonds.clear();
  sb.selection.atoms.add(id);
}

async function copy(text: string | null | undefined) {
  if (!text) return;
  await navigator.clipboard.writeText(text);
  sb.toast('Copied to clipboard', 'success', 1500);
}

const fmt = (v: number | null | undefined, d = 3) => (v == null ? '—' : v.toFixed(d));
</script>

<template>
  <aside class="info">
    <section>
      <h3>Molecule</h3>
      <div class="status" :class="status.cls">{{ status.text }}</div>
      <dl>
        <dt>Formula</dt>
        <dd class="formula">{{ a?.formula || '—' }}</dd>
        <dt>Molar mass</dt>
        <dd>{{ fmt(a?.mw) }} g/mol</dd>
        <dt>Exact mass</dt>
        <dd>{{ fmt(a?.exactMass, 4) }} u</dd>
        <dt>Atoms / bonds</dt>
        <dd>{{ counts.atoms }} / {{ counts.bonds }}</dd>
        <template v-if="a?.fragments && a.fragments > 1">
          <dt>Fragments</dt>
          <dd>{{ a.fragments }} separate molecules</dd>
        </template>
        <template v-if="sb.energy.value">
          <dt>Energy</dt>
          <dd>
            <template v-if="sb.energy.value.value != null">{{ sb.energy.value.value.toFixed(2) }} kcal/mol</template>
            <template v-else>n/a</template>
            <small>{{ sb.energy.value.method }}{{ sb.energy.value.note ? ' · ' + sb.energy.value.note : '' }}</small>
          </dd>
        </template>
      </dl>
      <div v-if="a?.smiles" class="code" title="Click to copy" @click="copy(a?.smiles)">
        <label>SMILES</label>
        <code>{{ a.smiles }}</code>
      </div>
      <div v-if="a?.inchiKey" class="code" title="Click to copy" @click="copy(a?.inchi)">
        <label>InChIKey</label>
        <code>{{ a.inchiKey }}</code>
      </div>
    </section>

    <section v-if="a && (a.issues.length || a.errors.length)">
      <h3>Issues ({{ a.issues.length + a.errors.length }})</h3>
      <ul class="issues">
        <li v-for="(e, i) in a.errors" :key="'e' + i" class="error">{{ e }}</li>
        <li
          v-for="i in a.issues.slice(0, 30)"
          :key="i.atomId"
          :class="i.severity"
          @click="selectAtom(i.atomId)"
        >
          {{ i.message }}
        </li>
      </ul>
      <button v-if="a.valid && a.implicitH.size" class="action" @click="sb.addHydrogensAction()">Add the missing hydrogens</button>
    </section>

    <section v-if="atomInfo">
      <h3>Selected atom</h3>
      <div class="el-head">
        <span class="swatch" :style="{ background: atomInfo.e.color }" />
        <strong>{{ atomInfo.e.name }}</strong>
        <span class="dim">Z = {{ atomInfo.e.z }}</span>
      </div>
      <dl>
        <dt>Formal charge</dt>
        <dd class="charge">
          <button @click="sb.setCharge(atomInfo.atom.id, -1)">−</button>
          <span>{{ atomInfo.atom.charge > 0 ? '+' : '' }}{{ atomInfo.atom.charge }}</span>
          <button @click="sb.setCharge(atomInfo.atom.id, 1)">+</button>
        </dd>
        <dt>Bonds / valence</dt>
        <dd>{{ atomInfo.nbs }} / {{ atomInfo.valence }}<span v-if="atomInfo.implicitH" class="warn"> (+{{ atomInfo.implicitH }} open)</span></dd>
        <dt>Lone pairs</dt>
        <dd>{{ atomInfo.lp }}</dd>
        <dt>VSEPR geometry</dt>
        <dd>{{ atomInfo.geom }}</dd>
        <dt>Position (Å)</dt>
        <dd class="mono">{{ atomInfo.atom.x.toFixed(2) }}, {{ atomInfo.atom.y.toFixed(2) }}, {{ atomInfo.atom.z.toFixed(2) }}</dd>
      </dl>
      <div class="two">
        <button class="action" :disabled="atomInfo.atom.symbol === sb.ui.element" @click="sb.changeElement(atomInfo.atom.id, sb.ui.element)">
          Change to {{ sb.ui.element }}
        </button>
        <button class="action" @click="sb.erase('atom', atomInfo.atom.id)">Delete</button>
      </div>
    </section>

    <section v-if="bondInfo">
      <h3>Selected bond</h3>
      <dl>
        <dt>Atoms</dt>
        <dd>{{ bondInfo.A.symbol }} – {{ bondInfo.B.symbol }}</dd>
        <dt>Length</dt>
        <dd>{{ bondInfo.len.toFixed(3) }} Å <small>(reference ≈ {{ bondInfo.ideal.toFixed(2) }} Å)</small></dd>
        <dt>Order</dt>
        <dd class="charge">
          <button
            v-for="o in [1, 2, 3]"
            :key="o"
            :class="{ active: bondInfo.b.order === o }"
            @click="sb.setBondOrder(bondInfo.b.id, o as BondOrder)"
          >
            {{ ['', '–', '=', '≡'][o] }}
          </button>
        </dd>
      </dl>
      <button class="action" @click="sb.erase('bond', bondInfo.b.id)">Delete bond</button>
    </section>

    <section>
      <h3>Current element</h3>
      <div class="el-head">
        <span class="swatch" :style="{ background: currentEl.color }" />
        <strong>{{ currentEl.name }} ({{ currentEl.symbol }})</strong>
        <span class="dim">Z = {{ currentEl.z }}</span>
      </div>
      <dl>
        <dt>Family</dt>
        <dd>{{ FAMILY_LABELS[currentEl.block] ?? currentEl.block }}</dd>
        <dt>Atomic mass</dt>
        <dd>{{ currentEl.mass }} u</dd>
        <dt>Configuration</dt>
        <dd class="mono">{{ currentEl.config }}</dd>
        <dt>Electronegativity</dt>
        <dd>{{ currentEl.electronegativity ?? 'n/a' }}</dd>
        <dt>Covalent radius</dt>
        <dd>{{ currentEl.covalentRadius }} Å<small v-if="currentEl.estimated.includes('covalentRadius')"> estimate</small></dd>
        <dt>vdW radius</dt>
        <dd>{{ currentEl.vdwRadius }} Å<small v-if="currentEl.estimated.includes('vdwRadius')"> estimate</small></dd>
        <dt>Oxidation states</dt>
        <dd>{{ currentEl.oxidationStates.map((o) => (o > 0 ? '+' + o : o)).join(', ') || '—' }}</dd>
        <dt>State (STP)</dt>
        <dd>{{ currentEl.state ? currentEl.state.toLowerCase() : 'n/a' }}</dd>
        <dt>Force field</dt>
        <dd>{{ MMFF_ELEMENTS.has(currentEl.symbol) ? 'MMFF94, UFF' : uffSupports(currentEl.symbol) ? 'UFF' : 'VSEPR (simplified)' }}</dd>
      </dl>
    </section>
  </aside>
</template>

<style scoped>
.info {
  padding: 12px;
  overflow-y: auto;
  display: flex;
  flex-direction: column;
  gap: 16px;
  font-size: 12px;
}
section {
  display: flex;
  flex-direction: column;
  gap: 6px;
}
h3 {
  margin: 0;
  font-size: 11px;
  text-transform: uppercase;
  letter-spacing: 0.06em;
  color: var(--text-dim);
  font-weight: 600;
}
dl {
  display: grid;
  grid-template-columns: auto 1fr;
  gap: 4px 10px;
  margin: 0;
}
dt {
  color: var(--text-dim);
}
dd {
  margin: 0;
  text-align: right;
  display: flex;
  flex-direction: column;
  align-items: flex-end;
}
dd small,
small {
  color: var(--text-dim);
  font-size: 10px;
}
.formula {
  font-size: 15px;
  font-weight: 600;
}
.status {
  font-size: 12px;
  font-weight: 600;
  padding: 4px 8px;
  border-radius: 5px;
  border: 1px solid var(--border);
}
.status.ok {
  color: var(--ok);
  border-color: color-mix(in srgb, var(--ok) 50%, transparent);
  background: color-mix(in srgb, var(--ok) 10%, transparent);
}
.status.warning {
  color: var(--warning);
  border-color: color-mix(in srgb, var(--warning) 50%, transparent);
  background: color-mix(in srgb, var(--warning) 10%, transparent);
}
.status.error {
  color: var(--error);
  border-color: color-mix(in srgb, var(--error) 50%, transparent);
  background: color-mix(in srgb, var(--error) 10%, transparent);
}
.status.neutral {
  color: var(--text-dim);
}
.code {
  background: var(--panel-raised);
  border: 1px solid var(--border);
  border-radius: 5px;
  padding: 5px 7px;
  cursor: copy;
}
.code label {
  display: block;
  font-size: 10px;
  color: var(--text-dim);
  cursor: inherit;
}
.code code {
  word-break: break-all;
  font-size: 11px;
}
.issues {
  list-style: none;
  margin: 0;
  padding: 0;
  display: flex;
  flex-direction: column;
  gap: 3px;
  max-height: 160px;
  overflow-y: auto;
}
.issues li {
  padding: 3px 6px;
  border-radius: 4px;
  cursor: pointer;
  border-left: 3px solid;
}
.issues li.error {
  border-color: var(--error);
  background: color-mix(in srgb, var(--error) 10%, transparent);
}
.issues li.warning {
  border-color: var(--warning);
  background: color-mix(in srgb, var(--warning) 8%, transparent);
}
.el-head {
  display: flex;
  align-items: center;
  gap: 8px;
  font-size: 13px;
}
.swatch {
  width: 14px;
  height: 14px;
  border-radius: 50%;
  box-shadow: 0 0 0 1px rgba(255, 255, 255, 0.2);
}
.dim {
  color: var(--text-dim);
  margin-left: auto;
}
.mono {
  font-family: var(--mono);
  font-size: 11px;
}
.charge {
  flex-direction: row;
  justify-content: flex-end;
  align-items: center;
  gap: 6px;
}
.charge button {
  padding: 0 8px;
  min-width: 26px;
}
.charge button.active {
  background: var(--accent-bg);
  border-color: var(--accent);
}
.warn {
  color: var(--warning);
}
.two {
  display: grid;
  grid-template-columns: 1fr 1fr;
  gap: 4px;
}
</style>
