<script setup lang="ts">
// `Make database` on the Subject FASTA (line WUX, WUX-1b): the button, the run while it waits or makes the database, and why
// the last one was not made. One place for the subject's card (one input) and for the line under the cards (several inputs in
// Combined). The job shows only beside the subject it is for (sameSubject).
import { computed, nextTick, onBeforeUpdate, onUpdated, ref, watch } from 'vue';
import { sameSubject, type SubjectForDatabase } from '../application/draft';
import type { SubjectDatabase } from '../application/subject-database';
import { announce } from './announcer';
import { focusSubjectDatabase } from './focus';
import HelpTip from './HelpTip.vue';
import LosatLoader from './LosatLoader.vue';
import { useStore } from './useStore';

const props = defineProps<{ subjectDatabase: SubjectDatabase; offer: SubjectForDatabase; testid: string }>();
const state = useStore(props.subjectDatabase.state);
const job = computed(() => {
  const now = state.value;
  return now.status !== 'idle' && sameSubject(now.subject, props.offer) ? now : undefined;
});
const failure = computed(() => (job.value?.status === 'failed' ? `Database not made: ${job.value.message}` : undefined));
watch(failure, (text) => {
  if (text !== undefined) announce(text, 'alert');
});

/** The button, Cancel and the "?" come and go with the job: a focused one that leaves hands the focus to the first button. */
const root = ref<HTMLElement | null>(null);
let focusedInside = false;
onBeforeUpdate(() => {
  focusedInside = root.value !== null && root.value.contains(document.activeElement);
});
onUpdated(() => {
  const active = document.activeElement;
  if (focusedInside && (active === null || active === document.body)) root.value?.querySelector<HTMLElement>('button')?.focus();
  focusedInside = false;
});

/** The card leaves with the switch: a focus that fell with it goes to the Database radio, as after "Use as Database (-db)". */
async function make(): Promise<void> {
  if (!(await props.subjectDatabase.make())) return;
  await nextTick();
  const active = document.activeElement;
  if (active === null || active === document.body) focusSubjectDatabase();
}
</script>

<template>
  <div ref="root" class="make-db" :data-testid="testid">
    <p v-if="failure !== undefined" class="error" :data-testid="`${testid}-error`">{{ failure }}</p>
    <div v-if="job?.status === 'making'" class="make-db-line">
      <span v-if="job.waitingFor !== undefined" class="muted" :data-testid="`${testid}-status`" data-make-db="queued">
        Waiting for run {{ job.waitingFor }}…
      </span>
      <span v-else class="muted" :data-testid="`${testid}-status`" data-make-db="making"><LosatLoader />Making the database…</span>
      <button type="button" class="link" :data-testid="`${testid}-cancel`" @click="subjectDatabase.cancel()">Cancel</button>
    </div>
    <div v-else class="make-db-line">
      <button type="button" :data-testid="`${testid}-button`" @click="make">Make database</button>
      <HelpTip
        :id="testid"
        label="About Make database"
        text="Searches a BLAST database of these sequences (-db). E-values then use the database size, as on the command line."
      />
    </div>
  </div>
</template>
