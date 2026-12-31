// The page's CSS, here only and in this order: styles.css comes last, so it wins a tie of equal specificity with
// plots.css (the Dot Plot's tool band, its popup's heading). The parts that load after the first paint (AppView's
// lazyPanel) carry no CSS of their own, so the order does not depend on when they arrive.
import './ui/plots.css';
import './ui/styles.css';
import { createApp as createVueApp } from 'vue';
import AppView from './ui/AppView.vue';
import { createApp } from './composition';
import { pageMeasurementId, startGoogleTag } from './infra/browser/analytics';
import { askAgainForLostParts } from './infra/browser/lost-parts';

/** Not an `await` of the module: the build would then split this script, and index.html would need more files (web/tools/check_web_dist.mjs). */
function start(): void {
  const { coordinator, draft, searchSettings, sessionFile, toolDraft, maskingDraft, blastFormatterDraft, makeblastdbDraft, examples, counts, subjectDatabase, engineDownloads, results, sequenceFiles, attention, availability, selfTest, releases, usesFakeEngine } =
    createApp();
  const measurementId = pageMeasurementId();
  createVueApp(AppView, {
    coordinator,
    draft,
    searchSettings,
    sessionFile,
    toolDraft,
    maskingDraft,
    blastFormatterDraft,
    makeblastdbDraft,
    examples,
    counts,
    subjectDatabase,
    engineDownloads,
    results,
    sequenceFiles,
    attention,
    availability,
    selfTest,
    releases,
    version: __LOSAT_VERSION__,
    usesFakeEngine,
    countsVisits: measurementId !== undefined,
  }).mount('#app');
  releases.start();
  if (measurementId !== undefined) startGoogleTag(measurementId);
}

void askAgainForLostParts().then(start);
