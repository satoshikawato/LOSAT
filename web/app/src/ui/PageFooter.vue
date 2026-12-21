<script setup lang="ts">
// The page's footer: the version of LOSAT that this tab runs, its use without a network (requirement REQ-17), the licenses,
// and on a site that counts visits that it does. The release's id is cut to 8 digits; a press shows it whole, as touch screens show no title.
import { computed, nextTick, ref, watch } from 'vue';
import type { OfflineState } from '../application/release';
import { announce } from './announcer';
import { LICENSE_LINKS } from './licenses';
import { offlineText } from './release-text';

const props = defineProps<{
  version: string;
  /** Undefined in a page of no release (`vite dev`). */
  release: string | undefined;
  offline: OfflineState;
  /** Google Analytics counts the visits of this build. */
  countsVisits: boolean;
}>();
const emit = defineEmits<{ 'try-again': [] }>();

const text = computed(() => offlineText(props.offline));
/** From a press of "Try again" until its outcome; the button stays meanwhile, and keeps the focus (WA2-AX-04). */
const trying = ref(false);
const canTry = computed(() => props.offline.kind === 'unavailable' && props.offline.retry);
const state = ref<HTMLElement>();
const button = ref<HTMLElement>();

function tryAgain(): void {
  if (!canTry.value) return;
  trying.value = true;
  emit('try-again');
}

watch(
  () => props.offline,
  async (now, before) => {
    if (now.kind === 'preparing') return;
    // What a first visit saves, and what the user asked for; at any other page start the footer only shows it.
    if (before.kind === 'preparing' && (now.kind === 'ready' || trying.value)) announce(text.value);
    trying.value = false;
    const focused = button.value !== undefined && button.value === document.activeElement;
    await nextTick();
    // Vue makes the ref null when the button leaves the page.
    if (focused && !button.value) state.value?.focus();
  },
);
</script>

<template>
  <footer class="page-footer">
    <details v-if="release !== undefined" data-testid="release">
      <summary>LOSAT {{ version }} ({{ release.slice(0, 8) }})</summary>
      Release {{ release }}
    </details>
    <p v-else>LOSAT {{ version }}</p>
    <!-- What else the page has here ("Test this browser"), before the line that comes late and would move it under a press. -->
    <slot />
    <p v-if="text !== ''" ref="state" class="offline-state" tabindex="-1" data-testid="offline-state">
      {{ text }}
      <button v-if="canTry || (trying && offline.kind === 'preparing')" ref="button" type="button" class="link" :aria-disabled="!canTry" data-testid="offline-try-again" @click="tryAgain">
        Try again
      </button>
    </p>
    <details data-testid="licenses">
      <summary>Licenses</summary>
      <ul>
        <li v-for="link in LICENSE_LINKS" :key="link.path"><a :href="link.path" target="_blank" rel="noopener">{{ link.label }}</a></li>
      </ul>
    </details>
    <p v-if="countsVisits" data-testid="analytics">
      This site uses Google Analytics to count visits (<a href="https://www.google.com/policies/privacy/partners/" target="_blank" rel="noopener">how Google uses the data</a>).
    </p>
  </footer>
</template>
