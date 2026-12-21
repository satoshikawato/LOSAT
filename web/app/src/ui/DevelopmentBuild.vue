<script setup lang="ts">
// The mark of a run of the development build, whose outputs the fake engine wrote (`developmentBuildNote`): next to the
// run in the results (compact; it opens the run's details), and in the details with the note. Nothing for other runs.
import { computed } from 'vue';
import type { AnyRunView } from '../application/coordinator';
import { developmentBuildNote } from '../application/results';

const props = defineProps<{ run: AnyRunView; compact?: boolean }>();
defineEmits<{ details: [] }>();
const note = computed(() => developmentBuildNote(props.run));
</script>

<template>
  <button v-if="note && compact" type="button" class="development-build" data-testid="development-build" :title="note" @click="$emit('details')">
    Development build
  </button>
  <p v-else-if="note" data-testid="development-build-note"><span class="development-build">Development build</span> {{ note }}</p>
</template>
