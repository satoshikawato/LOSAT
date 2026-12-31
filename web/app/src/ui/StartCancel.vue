<script setup lang="ts">
// Cancel beside a "Run LOSAT" that says "Starting…" (SearchDraft.submit), once that has lasted 0.4 s: an engine file, or a file
// on a share that does not answer, can keep the start waiting. No run is made, and the form is as it was.
import { ref } from 'vue';
import { useKeepFocus } from './useKeepFocus';
import { useWaited } from './useWaited';

const props = defineProps<{ starting: boolean }>();
const emit = defineEmits<{ cancel: []; 'focus-lost': [] }>();
const waited = useWaited(() => props.starting);
/** The button leaves with the wait. */
const button = ref<HTMLButtonElement>();
useKeepFocus(button, () => emit('focus-lost'));
</script>

<template>
  <button v-if="waited" ref="button" type="button" data-testid="start-cancel" @click="emit('cancel')">Cancel</button>
</template>
