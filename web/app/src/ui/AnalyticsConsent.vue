<script setup lang="ts">
// Asks for consent to usage statistics (docs/web/analytics.md) until the user has answered. It stands in the page's flow,
// so it covers nothing, and it takes no focus.
import { useId } from 'vue';
import type { Analytics } from '../application/analytics';
import { ANALYTICS_CHANGE, ANALYTICS_TITLE } from './analytics-text';
import AnalyticsChoice from './AnalyticsChoice.vue';
import { useStore } from './useStore';

const props = defineProps<{ analytics: Analytics }>();
/** The notice has left the page with the button that was pressed. */
defineEmits<{ answered: [] }>();
const state = useStore(props.analytics.state);
const title = useId();
</script>

<template>
  <section v-if="state.asking" class="notice analytics-consent" :aria-labelledby="title" data-testid="analytics-consent">
    <h2 :id="title">{{ ANALYTICS_TITLE }}</h2>
    <AnalyticsChoice :analytics="analytics" @answered="$emit('answered')" />
    <p>{{ ANALYTICS_CHANGE }}</p>
  </section>
</template>
