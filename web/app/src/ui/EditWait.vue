<script setup lang="ts">
// "Edit Search" while it reads the files of the form (SearchSettingsFiles.edit), under the button that was pressed, once it has
// waited 0.4 s: a disk or a share can take long to answer. Cancel leaves the form as it is.
import { ref, watch } from 'vue';
import { announce } from './announcer';
import LosatLoader from './LosatLoader.vue';
import { useKeepFocus } from './useKeepFocus';
import { useWaited } from './useWaited';

const props = defineProps<{ reading: boolean }>();
const emit = defineEmits<{ cancel: []; 'focus-lost': [] }>();
const READING = 'Reading the files…';
const waited = useWaited(() => props.reading);
watch(waited, (comes) => {
  if (comes) announce(READING);
});
/** Cancel leaves with the line. */
const root = ref<HTMLElement>();
useKeepFocus(root, () => emit('focus-lost'));
</script>

<template>
  <p v-if="waited" ref="root" class="run-status-line format-progress" data-testid="results-edit-wait">
    <span class="phase"><LosatLoader />{{ READING }}</span>
    <span class="run-status-actions">
      <button type="button" data-testid="results-edit-cancel" @click="emit('cancel')">Cancel</button>
    </span>
  </p>
</template>
