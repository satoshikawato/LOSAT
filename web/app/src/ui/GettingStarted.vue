<script setup lang="ts">
// "Getting started" (REQ-19), the shortest tutorial: what the button of the same name in the header opens, under the header. It
// is closed at every visit, so nothing is kept of who has read it. Its words: application/tutorial-words.ts.
import { ref, useId } from 'vue';
import { stepParts, TUTORIAL_STEPS, TUTORIAL_TITLE } from '../application/tutorial-words';
import { holdFocus } from './useKeepFocus';

defineEmits<{ close: [] }>();
const titleId = useId();
const title = ref<HTMLElement>();
/** The heading takes the focus as the panel opens, only while it holds it (holdFocus): a click on it focuses nothing. */
defineExpose({
  showHeading: () => {
    if (title.value === undefined) return;
    title.value.scrollIntoView({ block: 'nearest' });
    holdFocus(title.value);
  },
});
</script>

<template>
  <section class="page-part" :aria-labelledby="titleId" data-testid="getting-started-panel">
    <div class="page-part-head">
      <h2 :id="titleId" ref="title">{{ TUTORIAL_TITLE }}</h2>
      <button type="button" class="link" data-testid="getting-started-close" @click="$emit('close')">Close</button>
    </div>
    <ol>
      <li v-for="step in TUTORIAL_STEPS" :key="step" data-testid="getting-started-step">
        <template v-for="(part, index) in stepParts(step)" :key="index"><strong v-if="part.named">{{ part.text }}</strong><template v-else>{{ part.text }}</template></template>
      </li>
    </ol>
  </section>
</template>
