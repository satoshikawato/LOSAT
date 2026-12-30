<script setup lang="ts">
// A new version of LOSAT, in the System notices (requirement REQ-17): nothing is downloaded, and nothing reloads, without
// a press of the user. A screen reader is told each step once, not the download's progress.
import { computed, ref, watch } from 'vue';
import type { AttentionState } from '../application/attention';
import type { UpdateState } from '../application/release';
import { announce } from './announcer';
import { formatBytes } from './format';
import { updateText } from './release-text';
import { useKeepFocus } from './useKeepFocus';

const props = defineProps<{ update: UpdateState; work: Pick<AttentionState, 'busy' | 'selfTest' | 'workOpen'> }>();
defineEmits<{ update: []; cancel: []; reload: []; later: [] }>();

const text = computed(() => updateText(props.update, props.work));
const offered = computed(() => (props.update.kind === 'available' || props.update.kind === 'failed' ? props.update : undefined));
watch(
  () => props.update.kind,
  (kind) => announce(text.value, kind === 'failed' ? 'alert' : 'status'),
  { immediate: true },
);
/**
 * A step of the update replaces the button that held the focus (Update by Cancel; Cancel, as it is pressed or as the
 * download ends or fails, by Update or Reload): the focus goes to the notice's next button (WA2-AX-04). When none comes
 * (Reload pressed) or the notice goes (Later), the System notices give it to the main tabs (AppView).
 */
const root = ref<HTMLElement | null>(null);
useKeepFocus(root, () => root.value?.querySelector('button')?.focus());
</script>

<template>
  <div ref="root" class="update-notice" :class="update.kind === 'failed' ? 'warning' : 'notice'" data-testid="update-notice">
    <span class="update-text">{{ text }}</span>
    <template v-if="offered">
      <button type="button" data-testid="update" @click="$emit('update')">Update</button>
      <span v-if="offered.bytes > 0">Downloads {{ formatBytes(offered.bytes) }}</span>
    </template>
    <button v-else-if="update.kind === 'downloading'" type="button" data-testid="update-cancel" @click="$emit('cancel')">Cancel</button>
    <template v-else-if="update.kind === 'downloaded'">
      <button type="button" data-testid="update-reload" @click="$emit('reload')">Reload</button>
      <button type="button" data-testid="update-later" @click="$emit('later')">Later</button>
    </template>
  </div>
</template>
