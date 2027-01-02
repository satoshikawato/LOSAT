<script setup lang="ts">
// An output being made from a run's archive (WUX-3 design §5.4; `Coordinator.format`): `Formatting outfmt 5…` with the
// elapsed time while it has the engine, else what it waits for (`Waiting for run N`), and its Cancel, which ends it as a
// run's Cancel does. The Outputs show it under Download, "Download All" in the place of its list's messages.
// The line leaves as Cancel is pressed or as the output is made: the focus on its Cancel goes where the parent says
// (`focus-lost`: the button that made the output), and not to the page's body (WA2-AX-04).
import { computed, onUnmounted, ref, watchEffect } from 'vue';
import type { Coordinator, FormatJobView } from '../application/coordinator';
import { formatDuration } from './format';
import LosatLoader from './LosatLoader.vue';
import { waitingFor } from './run-phase';
import { useKeepFocus } from './useKeepFocus';
import { useStore } from './useStore';

const props = defineProps<{ coordinator: Coordinator; job: FormatJobView }>();
const emit = defineEmits<{ 'focus-lost': [] }>();
const app = useStore(props.coordinator.state);
const root = ref<HTMLElement | null>(null);
useKeepFocus(root, () => emit('focus-lost'), { unmount: true });

const now = ref(Date.now());
let timer: ReturnType<typeof setInterval> | undefined;
watchEffect(() => {
  if (props.job.startedAt !== undefined && timer === undefined) {
    now.value = Date.now();
    timer = setInterval(() => (now.value = Date.now()), 1000);
  } else if (props.job.startedAt === undefined && timer !== undefined) {
    clearInterval(timer);
    timer = undefined;
  }
});
onUnmounted(() => clearInterval(timer));

const phase = computed(() =>
  props.job.startedAt !== undefined ? `Formatting outfmt ${props.job.value}…` : (waitingFor(app.value.runs, app.value.formats, app.value.letters, app.value.selfTest) ?? 'Waiting'),
);
const elapsed = computed(() => (props.job.startedAt === undefined ? undefined : formatDuration(now.value - props.job.startedAt)));
</script>

<template>
  <p ref="root" class="run-status-line format-progress" data-testid="format-progress" :data-value="job.value">
    <span class="phase" role="status" data-testid="format-progress-phase"><LosatLoader />{{ phase }}</span>
    <span v-if="elapsed" class="elapsed muted" data-testid="format-progress-elapsed">{{ elapsed }}</span>
    <span class="run-status-actions">
      <button type="button" data-testid="format-progress-cancel" @click="coordinator.cancelFormat(job)">Cancel</button>
    </span>
  </p>
</template>
