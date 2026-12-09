<script setup lang="ts">
// "Columns" of a tabular -outfmt value (6, 7, 10, 20; WUX-3 design §5.4, DESIGN-A1 §6.6): the format specifiers chosen, in
// order, each removable and movable up or down, an "Add" select with the others (blast_formatter's list and its meaning
// of each, `outfmtSpecifiers`), and "std" back to the format's default. No column chosen is the default, whose columns
// show as they are written.
import { computed } from 'vue';
import type { OutfmtSpecifier } from '../domain/tools';

const props = defineProps<{
  /** The columns chosen; none for the default (`std`). */
  columns: readonly string[];
  /** The columns of the default. */
  std: readonly string[];
  /** The columns that can be added. */
  specifiers: readonly OutfmtSpecifier[];
  /** The id of the label that names the picker. */
  labelledby: string;
}>();
const emit = defineEmits<{ 'update:columns': [columns: readonly string[]] }>();

/** The columns shown: those chosen, else the default's (its keyword while blast_formatter's list is not read). */
const shown = computed(() => (props.columns.length > 0 ? props.columns : props.std.length > 0 ? props.std : ['std']));
const meaning = (name: string) => props.specifiers.find((specifier) => specifier.name === name)?.help;
const addable = computed(() => props.specifiers.filter((specifier) => !shown.value.includes(specifier.name)));

function set(columns: readonly string[]): void {
  emit('update:columns', columns);
}
function move(at: number, by: -1 | 1): void {
  const columns = [...shown.value];
  [columns[at], columns[at + by]] = [columns[at + by]!, columns[at]!];
  set(columns);
}
function add(event: Event): void {
  const select = event.target as HTMLSelectElement;
  if (select.value !== '') set([...shown.value, select.value]);
  select.value = '';
}
</script>

<template>
  <div class="column-picker" role="group" :aria-labelledby="labelledby" data-testid="column-picker">
    <ol class="column-list" data-testid="column-list">
      <li v-for="(name, at) in shown" :key="`${at}:${name}`" class="column-item" :data-testid="`column-${name}`">
        <code :title="meaning(name)">{{ name }}</code>
        <button type="button" class="link" :aria-label="`Move ${name} up`" :disabled="at === 0" @click="move(at, -1)">↑</button>
        <button type="button" class="link" :aria-label="`Move ${name} down`" :disabled="at === shown.length - 1" @click="move(at, 1)">↓</button>
        <button type="button" class="link" :aria-label="`Remove ${name}`" :disabled="shown.length === 1" @click="set(shown.filter((other) => other !== name))">×</button>
      </li>
    </ol>
    <div class="column-actions">
      <span class="select-clip">
        <select aria-label="Add a column" data-testid="column-add" :disabled="addable.length === 0" @change="add">
          <option value="">Add…</option>
          <option v-for="specifier in addable" :key="specifier.name" :value="specifier.name" :title="specifier.help">{{ specifier.name }} ({{ specifier.help }})</option>
        </select>
      </span>
      <button type="button" class="link" data-testid="column-std" :disabled="columns.length === 0" @click="set([])">std</button>
    </div>
  </div>
</template>
