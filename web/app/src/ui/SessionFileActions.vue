<script setup lang="ts">
// "Save session" and "Open session…" on the line of the heading "Results" (S15E), since a session is every run and not the one
// shown; under them how far a file is, with Cancel, or what was saved or opened and what the file does not have.
import { computed, ref } from 'vue';
import type { AnyRunView } from '../application/coordinator';
import { isToolRun } from '../application/run-kept';
import type { SessionFile } from '../application/session-file';
import { announceMessages } from './announcer';
import { formatBytes } from './format';
import LosatLoader from './LosatLoader.vue';
import { useKeepFocus } from './useKeepFocus';
import { useStore } from './useStore';

const props = defineProps<{ session: SessionFile; runs: readonly AnyRunView[] }>();
const state = useStore(props.session.state);
const busy = computed(() => state.value.work !== undefined);
const savable = computed(() => props.runs.some((run) => !isToolRun(run) && run.status === 'completed'));
const CLASSES = { info: 'note', partial: 'notice', error: 'error' } as const;

const openButton = ref<HTMLButtonElement>();
const progress = ref<HTMLElement>();
const field = ref<HTMLInputElement>();
// Cancel leaves with the line that it is on.
useKeepFocus(progress, () => openButton.value?.focus());
announceMessages(() => {
  const { message } = state.value;
  if (message === undefined) return undefined;
  const { kind, text, without } = message;
  return { kind: kind === 'error' ? 'error' : 'info', text: without.length === 0 ? text : `${text} Not in the file: ${without.join('; ')}` };
});

function onFile(): void {
  const file = field.value?.files?.[0];
  if (file !== undefined) void props.session.open(file);
  // The same file can be chosen again.
  if (field.value !== undefined) field.value.value = '';
}
</script>

<template>
  <span class="session-actions">
    <button v-if="savable" type="button" data-testid="session-save" :aria-disabled="busy || undefined" @click="busy || session.save()">Save session</button>
    <button ref="openButton" type="button" data-testid="session-open" :aria-disabled="busy || undefined" @click="busy || field?.click()">Open session…</button>
    <!-- Opened by the button: out of the accessibility tree, as the inputs' file field (WA2-AX-13). -->
    <input ref="field" class="visually-hidden" type="file" accept=".gz,application/gzip" tabindex="-1" aria-hidden="true" aria-label="A session file" data-testid="session-file" @change="onFile" />
  </span>
  <p v-if="state.work" ref="progress" class="run-status-line session-progress" data-testid="session-progress">
    <!-- The words alone are a status: the per cent would be read at each step. -->
    <span class="phase" role="status"><LosatLoader />{{ state.work.text }}…</span>
    <span class="elapsed muted" data-testid="session-percent">{{ state.work.percent }} %<template v-if="state.work.size"> of {{ formatBytes(state.work.size) }}</template></span>
    <span class="run-status-actions"><button type="button" data-testid="session-cancel" @click="session.cancel()">Cancel</button></span>
  </p>
  <div v-else-if="state.message" class="settings-message" :class="CLASSES[state.message.kind]" data-testid="session-message" :data-kind="state.message.kind">
    <p>{{ state.message.text }}</p>
    <template v-if="state.message.without.length > 0">
      <p>Not in the file:</p>
      <ul>
        <li v-for="(item, index) in state.message.without" :key="index">{{ item }}</li>
      </ul>
    </template>
  </div>
</template>
