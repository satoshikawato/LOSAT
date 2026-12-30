<script setup lang="ts">
// What "Save settings", "Load settings…" or "Edit Search" says (application/search-settings.ts): what was saved or loaded, what
// the user has to choose again, and each option that was left out, with the reason. SearchPanel tells it to screen readers.
import { leftOutWords, type SettingsMessage } from '../application/search-settings';

defineProps<{ message: SettingsMessage }>();
const CLASSES = { info: 'note', partial: 'notice', error: 'error' } as const;
</script>

<template>
  <div class="settings-message" :class="CLASSES[message.kind]" data-testid="settings-message" :data-kind="message.kind" :data-from="message.from">
    <p>{{ message.text }}</p>
    <template v-if="message.notApplied.length > 0">
      <p>{{ leftOutWords(message) }}</p>
      <ul data-testid="settings-not-applied">
        <li v-for="(item, index) in message.notApplied" :key="index">{{ item }}</li>
      </ul>
    </template>
  </div>
</template>
