<script setup lang="ts">
// The question before something that cannot be got back is replaced or removed: native <dialog> opened with showModal(), the focus on
// Cancel, which Escape is too. The parent gives the focus back to the button that asked, after `confirm` or `cancel`.
import { nextTick, onMounted, ref, useId, watch } from 'vue';

const props = withDefaults(
  defineProps<{
    open: boolean;
    title: string;
    question: string;
    /** What the button that goes on says. */
    action?: string;
    /** What the test IDs start with. */
    name: string;
  }>(),
  { action: 'Replace' },
);

const emit = defineEmits<{
  confirm: [];
  cancel: [];
}>();

const dialog = ref<HTMLDialogElement | null>(null);
const titleId = useId();
const descId = useId();

function syncOpen(open: boolean): void {
  const el = dialog.value;
  if (el === null) return;
  if (open) {
    if (!el.open) el.showModal();
  } else if (el.open) {
    el.close();
  }
}

watch(
  () => props.open,
  (open) => {
    if (!open) {
      // Close synchronously so the page is no longer inert before the parent restores focus.
      syncOpen(false);
    } else {
      void nextTick(() => syncOpen(props.open));
    }
  },
  { flush: 'sync' },
);

onMounted(() => syncOpen(props.open));

function onCancel(event: Event): void {
  event.preventDefault();
  emit('cancel');
}
</script>

<template>
  <dialog
    ref="dialog"
    class="replace-dialog"
    :aria-labelledby="titleId"
    :aria-describedby="descId"
    :data-testid="`${name}-dialog`"
    @cancel="onCancel"
  >
    <h3 :id="titleId">{{ title }}</h3>
    <p :id="descId" :data-testid="`${name}-message`">{{ question }}</p>
    <div class="replace-dialog-actions">
      <button type="button" class="primary-action" :data-testid="`${name}-confirm`" @click="emit('confirm')">
        {{ action }}
      </button>
      <button type="button" autofocus :data-testid="`${name}-cancel`" @click="emit('cancel')">
        Cancel
      </button>
    </div>
  </dialog>
</template>
