<script setup lang="ts">
// The footer's line of usage statistics (docs/web/analytics.md): the answer in effect, and the same question again. Absent in
// a build that does not measure, and until the notice has its answer.
import type { Analytics } from '../application/analytics';
import { analyticsText } from './analytics-text';
import AnalyticsChoice from './AnalyticsChoice.vue';
import { useStore } from './useStore';

const props = defineProps<{ analytics: Analytics }>();
const state = useStore(props.analytics.state);
</script>

<template>
  <details v-if="state.available && !state.asking" data-testid="analytics-setting">
    <summary>{{ analyticsText(state) }}</summary>
    <AnalyticsChoice :analytics="analytics" />
  </details>
</template>
