<script setup lang="ts">
// "Save session" and "Open session…" on the line of the heading "Results" (S15E), since a session is every run and not the one
// shown; under them how far a file is, with Cancel, or what was saved or opened and what the file does not have.
import { computed, ref } from 'vue';
import type { AnyRunView } from '../application/coordinator';
import { isToolRun } from '../application/run-kept';
import type { SessionFile } from '../application/session-file';
import { formatBytes } from './format';
import LosatLoader from './LosatLoader.vue';
import { useKeepFocus } from './useKeepFocus';
import { useStore } from './useStore';

const props = defineProps<{ session: SessionFile; runs: readonly AnyRunView[] }>();
const state = useStore(props.session.state);
const busy = computed(() => state.value.work !== undefined);
const savable = computed(() => props.runs.some((run) => !isToolRun(run) && run.status === 'completed'));
const CLASSES = { info: 'note', partial: 'notice', error: 'error' } as const;

const buttons = ref<HTMLElement>();
const field = ref<HTMLInputElement>();
// Cancel and Close leave with the line that they are on: the button that started the work has the focus again.
const started = ref('session-open');
useKeepFocus(
  (focus) => (focus.closest('[data-session-line]') === null ? undefined : true),
  () => (buttons.value?.querySelector<HTMLElement>(`[data-testid="${started.value}"]`) ?? buttons.value?.querySelector('button'))?.focus(),
);

function onSave(): void {
  if (busy.value) return;
  started.value = 'session-save';
  void props.session.save();
}

function onOpen(): void {
  if (busy.value) return;
  started.value = 'session-open';
  field.value?.click();
}

function onFile(): void {
  const file = field.value?.files?.[0];
  if (file !== undefined) void props.session.open(file);
  // The same file can be chosen again.
  if (field.value !== undefined) field.value.value = '';
}
</script>

<template>
  <span ref="buttons" class="session-actions">
    <button v-if="savable" type="button" data-testid="session-save" :aria-disabled="busy || undefined" @click="onSave">Save session</button>
    <button type="button" data-testid="session-open" :aria-disabled="busy || undefined" @click="onOpen">Open session…</button>
    <!-- Opened by the button: out of the accessibility tree, as the inputs' file field (WA2-AX-13). -->
    <input ref="field" class="visually-hidden" type="file" accept=".gz,application/gzip" tabindex="-1" aria-hidden="true" aria-label="A session file" data-testid="session-file" @change="onFile" />
  </span>
  <p v-if="state.work" class="run-status-line session-progress" data-session-line data-testid="session-progress">
    <span class="phase"><LosatLoader />{{ state.work.text }}…</span>
    <span class="elapsed muted" data-testid="session-percent">{{ state.work.percent }} %<template v-if="state.work.size"> of {{ formatBytes(state.work.size) }}</template></span>
    <span class="run-status-actions"><button type="button" data-testid="session-cancel" @click="session.cancel()">Cancel</button></span>
  </p>
  <div v-else-if="state.message" class="settings-message" :class="CLASSES[state.message.kind]" data-session-line data-testid="session-message" :data-kind="state.message.kind">
    <p>{{ state.message.text }}</p>
    <template v-for="list in state.message.lists" :key="list.title">
      <p>{{ list.title }}</p>
      <ul>
        <li v-for="(item, index) in list.items" :key="index">{{ item }}</li>
      </ul>
    </template>
    <button type="button" class="link" data-testid="session-message-close" @click="session.dismiss()">Close</button>
  </div>
</template>
