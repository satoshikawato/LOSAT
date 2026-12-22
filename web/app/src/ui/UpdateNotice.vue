<script setup lang="ts">
// A new version of LOSAT, in the System notices (requirement REQ-17): nothing is downloaded, and nothing reloads, without
// a press of the user. A screen reader is told each step once, not the download's progress.
import { computed, watch } from 'vue';
import type { AttentionState } from '../application/attention';
import type { UpdateState } from '../application/release';
import { announce } from './announcer';
import { formatBytes } from './format';
import { updateText } from './release-text';

const props = defineProps<{ update: UpdateState; work: Pick<AttentionState, 'busy' | 'selfTest' | 'workOpen'> }>();
defineEmits<{ update: []; cancel: []; reload: []; later: [] }>();

const text = computed(() => updateText(props.update, props.work));
const offered = computed(() => (props.update.kind === 'available' || props.update.kind === 'failed' ? props.update : undefined));
watch(
  () => props.update.kind,
  (kind) => announce(text.value, kind === 'failed' ? 'alert' : 'status'),
  { immediate: true },
);
</script>

<template>
  <div class="update-notice" :class="update.kind === 'failed' ? 'warning' : 'notice'" data-testid="update-notice">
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
