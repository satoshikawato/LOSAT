<script setup lang="ts">
// The question about usage statistics with its two answers, neither of which stands out: in the notice of a page without an
// answer (AnalyticsConsent.vue), and in the footer after it (AnalyticsSetting.vue).
import { useId } from 'vue';
import type { Analytics } from '../application/analytics';
import { ANALYTICS_ALLOW, ANALYTICS_DENY, ANALYTICS_NEVER_SENT, ANALYTICS_QUESTION, ANALYTICS_SENT, analyticsText } from './analytics-text';
import { announce } from './announcer';

const props = defineProps<{ analytics: Analytics }>();
const emit = defineEmits<{ answered: [] }>();
const question = useId();

function answer(allowed: boolean): void {
  if (allowed) props.analytics.allow();
  else props.analytics.deny();
  announce(analyticsText(props.analytics.state.get()));
  emit('answered');
}
</script>

<template>
  <div class="analytics-choice">
    <p><strong :id="question">{{ ANALYTICS_QUESTION }}</strong> {{ ANALYTICS_SENT }}</p>
    <p>{{ ANALYTICS_NEVER_SENT }} <slot /></p>
    <div class="analytics-answers" role="group" :aria-labelledby="question">
      <button type="button" data-testid="analytics-allow" @click="answer(true)">{{ ANALYTICS_ALLOW }}</button>
      <button type="button" data-testid="analytics-deny" @click="answer(false)">{{ ANALYTICS_DENY }}</button>
    </div>
  </div>
</template>
