<script setup lang="ts">
// "Edit Search" while it reads the files of the form, and "Load settings…" until it fills the form (SearchSettingsFiles), once
// that has lasted 0.4 s: a disk or a share can take long to answer. Cancel leaves the form as it is. A line of its own under the
// button that was pressed: beside it, Cancel would move the buttons of the row, and a press meant for one would meet another.
import { ref, watch } from 'vue';
import { announce } from './announcer';
import LosatLoader from './LosatLoader.vue';
import { useKeepFocus } from './useKeepFocus';
import { useWaited } from './useWaited';

const props = defineProps<{ reading: boolean; says: string; testid: string }>();
const emit = defineEmits<{ cancel: []; 'focus-lost': [] }>();
const waited = useWaited(() => props.reading);
watch(waited, (comes) => {
  if (comes) announce(props.says);
});
/** Cancel leaves with the line. */
const root = ref<HTMLElement | null>(null);
useKeepFocus(root, () => emit('focus-lost'));
</script>

<template>
  <p v-if="waited" ref="root" class="run-status-line format-progress" :data-testid="`${testid}-wait`">
    <span class="phase"><LosatLoader />{{ says }}</span>
    <span class="run-status-actions">
      <button type="button" :data-testid="`${testid}-cancel`" @click="emit('cancel')">Cancel</button>
    </span>
  </p>
</template>
