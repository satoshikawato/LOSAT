// The page's CSS, here only and in this order: styles.css comes last, so it wins a tie of equal specificity with
// plots.css (the Dot Plot's tool band, its popup's heading). The parts that load after the first paint (AppView's
// lazyPanel) carry no CSS of their own, so the order does not depend on when they arrive.
import './ui/plots.css';
import './ui/styles.css';
import { createApp as createVueApp } from 'vue';
import AppView from './ui/AppView.vue';
import { createApp } from './composition';

const { coordinator, draft, toolDraft, maskingDraft, blastFormatterDraft, makeblastdbDraft, examples, counts, subjectDatabase, results, attention, availability, releases, analytics, usesFakeEngine } =
  createApp();
// Before the page is drawn, so that its notice is there from the first paint and moves nothing.
analytics.start();
createVueApp(AppView, {
  coordinator,
  draft,
  toolDraft,
  maskingDraft,
  blastFormatterDraft,
  makeblastdbDraft,
  examples,
  counts,
  subjectDatabase,
  results,
  attention,
  availability,
  releases,
  analytics,
  version: __LOSAT_VERSION__,
  usesFakeEngine,
}).mount('#app');
releases.start();
