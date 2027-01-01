<script setup lang="ts">
// The file that an option of "Additional options" names (`-conffile`, `-import_search_strategy`), chosen as the counts file
// of a row is (ParameterField): the search reads it under that name.
import { computed, ref } from 'vue';
import { formatBytes } from './format';
import type { NamedFileField } from './form-model';
import HelpTip from './HelpTip.vue';
import { useKeepFocus } from './useKeepFocus';

const props = defineProps<{ field: NamedFileField; prefix: string }>();
const id = computed(() => `${props.prefix}-${props.field.key}`);
const filePick = ref<HTMLElement | null>(null);
const fileInput = ref<HTMLInputElement | null>(null);
/** The file's Remove goes as it is pressed: the focus on it goes to Choose file…, and not to the page's body (WA2-AX-04). */
useKeepFocus(filePick, () => filePick.value?.querySelector('button')?.focus());

function onFile(event: Event): void {
  const input = event.target as HTMLInputElement;
  const file = input.files?.[0];
  if (file !== undefined) props.field.setFile(file);
  // The same file can be chosen again after it is removed.
  input.value = '';
}
</script>

<template>
  <div class="param-row" :class="{ changed: field.file !== undefined }" :data-kind="field.key" :data-testid="id">
    <span :id="`${id}-label`" class="param-label">
      <span v-if="field.file" class="changed-mark" aria-hidden="true">♦</span>
      <span class="flag">{{ field.flag }}</span> <span :data-testid="`${id}-argv`">{{ field.name }}</span>
    </span>
    <div class="param-control">
      <span ref="filePick" class="file-pick">
        <button type="button" :aria-describedby="`${id}-label`" :data-testid="`${id}-choose`" @click="fileInput?.click()">
          {{ field.file ? 'Change file…' : 'Choose file…' }}
        </button>
        <!-- Opened by the button: out of the accessibility tree, as the inputs' file field (WA2-AX-13). -->
        <input
          ref="fileInput"
          class="visually-hidden"
          type="file"
          tabindex="-1"
          aria-hidden="true"
          :aria-label="`The file of ${field.flag}`"
          :data-testid="`${id}-file`"
          @change="onFile"
        />
        <span class="hint-line">
          <template v-if="field.file">
            <span class="file-name" :data-testid="`${id}-name`">{{ field.file.name }} ({{ formatBytes(field.file.size) }})</span><wbr />
            <button type="button" class="link" :data-testid="`${id}-remove`" @click="field.setFile(undefined)">Remove</button>
          </template>
          <span v-else class="file-missing" role="status" :data-testid="`${id}-missing`">Choose the file that the search reads as {{ field.name }}.</span>
          <HelpTip :id="id" :label="`About ${field.flag}`" :text="field.help" />
        </span>
      </span>
      <p v-if="field.file && field.note" class="param-hint" :data-testid="`${id}-note`">{{ field.note }}</p>
    </div>
  </div>
</template>
