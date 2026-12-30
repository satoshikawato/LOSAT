<script setup lang="ts">
// What a form waits for of the engine, beside its Run LOSAT (useEngineWait.ts, which also tells it to a screen reader: the
// line is no status region, as its bytes change four times a second).
import LosatLoader from './LosatLoader.vue';

defineProps<{ words: string | undefined }>();
</script>

<template>
  <p v-if="words" class="muted elapsed" data-testid="engine-loading"><LosatLoader />{{ words }}</p>
</template>
