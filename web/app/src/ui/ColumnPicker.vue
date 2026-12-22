<script setup lang="ts">
// "Columns" of a tabular -outfmt value (6, 7, 10, 20; WUX-3 design §5.4, DESIGN-A1 §6.6): the format specifiers chosen, in
// order, each removable and movable up or down, an "Add" select with the others (the engine's columns and the name of
// each on outfmt 7's `# Fields:` line, from its *describe* of the program, `ProgramOutfmts.fields`), and "std" back to the
// format's default. No column chosen is the default, shown as the engine's keyword `std` (line WUX's D-W1b-3: the describe
// gives no list of std's columns, and the page keeps no copy of the engine's).
import { computed } from 'vue';
import { movedColumn, removedColumn, type OutfmtFields } from '../domain/output-format';

const props = defineProps<{
  /** The columns chosen; none for the default (`std`). */
  columns: readonly string[];
  /** The columns that can be added: the engine's, each with its name on outfmt 7's `# Fields:` line. */
  fields: OutfmtFields;
  /** The id of the label that names the picker. */
  labelledby: string;
}>();
const emit = defineEmits<{ 'update:columns': [columns: readonly string[]] }>();

/** The columns shown: those chosen, else the default's keyword. */
const shown = computed(() => (props.columns.length > 0 ? props.columns : ['std']));
const meaning = (name: string) => props.fields.find(([field]) => field === name)?.[1];
const addable = computed(() => props.fields.filter(([name]) => !shown.value.includes(name)));

function set(columns: readonly string[]): void {
  emit('update:columns', columns);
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
        <button type="button" class="link" :aria-label="`Move ${name} up`" :disabled="at === 0" @click="set(movedColumn(shown, at, -1))">↑</button>
        <button type="button" class="link" :aria-label="`Move ${name} down`" :disabled="at === shown.length - 1" @click="set(movedColumn(shown, at, 1))">↓</button>
        <button type="button" class="link" :aria-label="`Remove ${name}`" :disabled="shown.length === 1" @click="set(removedColumn(shown, at))">×</button>
      </li>
    </ol>
    <div class="column-actions">
      <span class="select-clip">
        <select aria-label="Add a column" data-testid="column-add" :disabled="addable.length === 0" @change="add">
          <option value="">Add…</option>
          <option v-for="[name, header] in addable" :key="name" :value="name" :title="header">{{ name }} ({{ header }})</option>
        </select>
      </span>
      <button type="button" class="link" data-testid="column-std" :disabled="columns.length === 0" @click="set([])">std</button>
    </div>
  </div>
</template>
