<script setup lang="ts">
// Confirmation dialog before replacing an existing saved WindowMasker counts copy for a taxonomy ID
// (WW3b DESIGN §3): Escape cancels, and closing returns focus to the Save button in ToolRunView.
import { computed } from 'vue';
import { COUNTS_HOST } from '../domain/counts';
import { dateOf } from '../domain/download-sentences';
import type { CountsCopy } from '../ports/counts';
import { formatBytes } from './format';
import ReplaceDialog from './ReplaceDialog.vue';

const props = defineProps<{
  open: boolean;
  taxid: number;
  existing: CountsCopy | undefined;
  newFileName: string;
  runNumber: number;
}>();

const emit = defineEmits<{
  confirm: [];
  cancel: [];
}>();

const question = computed(() => {
  const copy = props.existing;
  if (copy === undefined) return '';
  let source: string;
  let date: string;
  if (copy.made !== undefined) {
    source = `made in this browser by run ${copy.made.run}`;
    date = new Date(copy.made.madeAt).toISOString().slice(0, 10);
  } else {
    try {
      source = copy.url === '' ? COUNTS_HOST : new URL(copy.url).host;
    } catch {
      source = COUNTS_HOST;
    }
    date = dateOf(copy.lastModified) ?? new Date(copy.savedAt).toISOString().slice(0, 10);
  }
  const size = copy.complete ? formatBytes(copy.size) : `${formatBytes(copy.savedBytes)} of ${formatBytes(copy.size)}`;
  return `Counts for ${props.taxid} are saved (${source}, ${date}, ${size}). Replace them with ${props.newFileName} of run ${props.runNumber}?`;
});
</script>

<template>
  <ReplaceDialog name="replace-counts" :open="open" title="Replace saved counts?" :question="question" @confirm="emit('confirm')" @cancel="emit('cancel')" />
</template>
