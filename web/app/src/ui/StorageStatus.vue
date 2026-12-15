<script lang="ts">
import type { StorageInfo } from '../ports/data';

/** The notes that the storage has to show: results kept in memory, and temporary data that is not removed. */
function notesOf(storage: StorageInfo | undefined) {
  const cleanup = storage?.cleanup.state === 'unavailable' ? storage.cleanup : undefined;
  return { memory: Boolean(storage?.fallbackReason), cleanup };
}

/** Whether the storage has a note to show (AppView then gives it the Storage notices landmark). */
export function hasStorageNotice(storage: StorageInfo | undefined): boolean {
  const notes = notesOf(storage);
  return notes.memory || notes.cleanup !== undefined;
}
</script>

<script setup lang="ts">
import { computed } from 'vue';
import { MEMORY_RESULTS_CAPACITY } from '../ports/data';

const props = defineProps<{ storage: StorageInfo | undefined }>();

const notes = computed(() => notesOf(props.storage));
const removed = computed(() =>
  props.storage?.cleanup.state === 'done' ? props.storage.cleanup.removedSessions : undefined,
);
</script>

<template>
  <section
    v-if="storage"
    class="storage"
    data-testid="storage-status"
    :data-backend="storage.backend"
    :data-cleanup="storage.cleanup.state"
    :data-removed-sessions="removed"
  >
    <!-- Nothing in the normal case (stop-describing-ui rule 4): the warnings only. -->
    <!-- One sentence in LOSAT's words; the browser's error, for developers, is in data-error (line WQA's sweep, D5). It says
         what differs from a tab that stores files: memory, and its budget. A reload loses results there too, since LOSAT
         Web keeps nothing for the next visit (REQ-20), so that is no consequence of the reason (review of D5, M1). -->
    <p v-if="notes.memory" class="warning" data-testid="storage-memory-note" :data-error="storage.fallbackError">
      Results are kept in this tab's memory (at most {{ MEMORY_RESULTS_CAPACITY }}), because {{ storage.fallbackReason }}.
    </p>
    <p v-if="notes.cleanup" class="note" data-testid="storage-cleanup-note" :data-error="notes.cleanup.error">
      Temporary data of closed tabs is not removed: {{ notes.cleanup.reason }}.
    </p>
  </section>
</template>
