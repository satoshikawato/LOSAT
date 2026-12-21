<script setup lang="ts">
// What "Load settings…" or "Edit Search" says (application/search-settings.ts): what was loaded, what the user has to choose
// again, and each option that the form did not take, with the reason. SearchPanel tells it to screen readers.
import type { SettingsMessage } from '../application/search-settings';

defineProps<{ message: SettingsMessage }>();
const CLASSES = { info: 'note', partial: 'notice', error: 'error' } as const;
</script>

<template>
  <div class="settings-message" :class="CLASSES[message.kind]" data-testid="settings-message" :data-kind="message.kind" :data-from="message.from">
    <p>{{ message.text }}</p>
    <template v-if="message.notApplied.length > 0">
      <p>Not applied:</p>
      <ul data-testid="settings-not-applied">
        <li v-for="(item, index) in message.notApplied" :key="index">{{ item }}</li>
      </ul>
    </template>
  </div>
</template>
