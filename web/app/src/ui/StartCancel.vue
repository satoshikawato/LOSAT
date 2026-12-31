<script setup lang="ts">
// Cancel beside a "Run LOSAT" that says "Starting…" (SearchDraft.submit), once that has lasted 0.4 s: an engine file, or a file
// on a share that does not answer, can keep the start waiting. No run is made, and the form is as it was. A screen reader is told
// the button's words again when Cancel comes. "Load settings…" has one too, with words of its own (`says`), until the form is filled.
import { ref, watch } from 'vue';
import { announce } from './announcer';
import { useKeepFocus } from './useKeepFocus';
import { useWaited } from './useWaited';

const props = withDefaults(defineProps<{ starting: boolean; says?: string }>(), { says: 'Starting…' });
const emit = defineEmits<{ cancel: []; 'focus-lost': [] }>();
const waited = useWaited(() => props.starting);
watch(waited, (comes) => {
  if (comes) announce(props.says);
});
/** The button leaves with the wait. */
const button = ref<HTMLButtonElement>();
useKeepFocus(button, () => emit('focus-lost'));
</script>

<template>
  <button v-if="waited" ref="button" type="button" data-testid="start-cancel" @click="emit('cancel')">Cancel</button>
</template>
