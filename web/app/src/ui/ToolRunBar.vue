<script setup lang="ts">
// Primary Run button + live command preview row of a tool tab (shown above and below options).
import CommandText from './CommandText.vue';
import EngineWait from './EngineWait.vue';
import LosatLoader from './LosatLoader.vue';

defineProps<{
  submitting: boolean;
  buttonLabel: string;
  buttonTestId: string;
  commandWords: readonly string[];
  takesValue: (flag: string) => boolean;
  commandTestId?: string;
  /** What the form waits for of the engine (useEngineWait.ts), in the one of the two rows that says it. */
  engineWait?: string | undefined;
}>();

const emit = defineEmits<{ run: [] }>();
</script>

<template>
  <div class="blast-row">
    <button
      type="button"
      class="primary-action"
      :data-testid="buttonTestId"
      :aria-disabled="submitting || undefined"
      @click="emit('run')"
    >
      <LosatLoader v-if="submitting" />{{ buttonLabel }}
    </button>
    <p class="wm-command-line" :data-testid="commandTestId">
      <code><CommandText :words="commandWords" :takes-value="takesValue" /></code>
    </p>
    <EngineWait :words="engineWait" />
  </div>
</template>
