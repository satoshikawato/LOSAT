<script setup lang="ts">
// The details of a run (plan §5.2, §5.8): the approved difference from NCBI BLAST+ of a local subject's genetic code, if
// the search has one, what was fixed when it was queued (RunSnapshot), what happened when it ran (RunRecord), the CLI
// command of its own output with NCBI BLAST+'s command for the same output under it, and any warnings (or where they went
// when -logfile took them).
import { computed } from 'vue';
import { CUSTOM_OUTPUT, WINDOW_MASKER_TAXID_FLAG } from 'losat/domain';
import { runCommandEnv, runCommandInputs, type RunView } from '../application/coordinator';
import { developmentBuildNote, searchTakesValue, type LoadedRun } from '../application/results';
import { commandWords, ncbiCommandWords, optionValue, shellWords, userArgv } from '../domain/argv';
import { COUNTS_FILE, countsPath, parseTaxid } from '../domain/counts';
import { dateOf } from '../domain/download-sentences';
import { fromText, readDifferenceText, worthSaying } from '../domain/input-parts';
import { approvedDifference, commandInputsNote, refusedByNcbi } from '../domain/ncbi-difference';
import { ownRunOutput } from '../domain/output-format';
import { inputSize, runInputRecords } from '../domain/run';
import { rangeText } from './strategy-input';
import CommandText from './CommandText.vue';
import DevelopmentBuild from './DevelopmentBuild.vue';
import { formatBytes, formatCount, formatDateTime, formatDuration, formatThreadsDetail } from './format';
import { NO_WARNINGS, sentenceParts, warningsPlaceParts } from './message-place-text';
import PlaceWords from './PlaceWords.vue';
import { runProgramText } from './run-phase';
import { vScrollFocus } from './scroll-focus';

const props = defineProps<{ run: RunView; loaded: LoadedRun }>();
const snapshot = computed(() => props.run.snapshot);
const record = computed(() => props.run.record);
/**
 * Whether the run searched: a run that printed the command line's help or version (`RunSnapshot.prints`, line WQA's D14)
 * wrote no output and used no engine memory for a search, so Run details says nothing of those (line WQA's D20, S3-1,
 * 2026-11-23).
 */
const searched = computed(() => props.run.snapshot.prints === undefined);
/**
 * The approved difference from NCBI BLAST+ of a local subject's genetic code, in parts with its option names
 * (`sentenceParts`); none for outputs that no engine wrote.
 */
const difference = computed(() => {
  const text = searched.value && developmentBuildNote(props.run) === undefined ? approvedDifference(snapshot.value.program, snapshot.value.argv) : undefined;
  return text === undefined ? undefined : sentenceParts(text);
});
const takesValue = computed(() => searchTakesValue(props.loaded.description));
const commandEnv = computed(() => runCommandEnv(snapshot.value));
/** The run's own output for the single command line. */
const ownOutput = computed(() => ownRunOutput(snapshot.value.argv));
const ownOutputTestId = computed(() => (ownOutput.value === CUSTOM_OUTPUT ? 'run-command-custom' : `run-command-${ownOutput.value}`));
/** The run's inputs as its commands know them: the names of compressed ones once decompressed, and what each holds. */
const commandInputs = computed(() => runCommandInputs(snapshot.value));
/** LOSAT's command for that output. */
const losatCommand = computed(() => commandWords(snapshot.value.argv, ownOutput.value, commandEnv.value, commandInputs.value));
/** NCBI BLAST+'s command for that output; none for a search that BLAST+ refuses. */
const ncbiCommand = computed(() => {
  const { program, argv } = snapshot.value;
  if (refusedByNcbi(program, argv)) return undefined;
  return ncbiCommandWords(argv, ownOutput.value, commandEnv.value, commandInputs.value);
});
/** Where both commands read the counts of a taxonomy ID, which the page keeps in the browser. */
const commandCounts = computed(() => {
  const taxid = parseTaxid(optionValue(snapshot.value.argv, WINDOW_MASKER_TAXID_FLAG) ?? '');
  return taxid === undefined ? undefined : countsPath(taxid);
});
/** What to do before either command where it reads an input under a name of its own. */
const inputsNote = computed(() => commandInputsNote(snapshot.value.argv, commandInputs.value, losatCommand.value, ncbiCommand.value));
const threadsText = computed(() => formatThreadsDetail(snapshot.value.requestedThreads, record.value.threads));
/** A time in ISO 8601 form, local time (S13 screen review L5: "09/10/2026" read either way). */
const time = (ms: number | undefined) => (ms === undefined ? '' : formatDateTime(ms));
const duration = computed(() =>
  record.value.startedAt !== undefined && record.value.endedAt !== undefined ? formatDuration(record.value.endedAt - record.value.startedAt) : '',
);
/** The counts of a taxonomy ID: the file's name, its origin and date (downloaded or made in this browser). */
const countsFile = COUNTS_FILE;
const countsHost = computed(() => {
  const origin = record.value.windowMasker?.origin;
  return origin?.kind === 'downloaded' ? new URL(origin.url).host : '';
});
const countsDate = computed(() => {
  const origin = record.value.windowMasker?.origin;
  if (origin === undefined) return undefined;
  return origin.kind === 'made' ? new Date(origin.made.madeAt).toISOString().slice(0, 10) : dateOf(origin.lastModified);
});
/**
 * What Warnings says besides the diagnostics: where the run's warnings are when they went to the file of its -logfile or
 * nowhere, or that the engine wrote none (line WQA's sweep, D7, 2026-11-20).
 */
const warningsPlace = computed(() => warningsPlaceParts(props.loaded.messages, props.loaded.diagnostics, props.run));
/** Whether those words say that the engine wrote no warnings (its place holds none). */
const noWarnings = computed(() => warningsPlace.value?.[0]?.text === NO_WARNINGS);
/** Whether Warnings has anything to show: diagnostics, or a non-empty external place (-logfile / nowhere). */
const showWarnings = computed(
  () => props.loaded.diagnostics !== '' || (warningsPlace.value !== undefined && !noWarnings.value),
);
const inputs = computed(() => {
  const roles: ReadonlyArray<{ readonly key: 'query' | 'subject'; readonly label: string }> = [
    ...(snapshot.value.queryFile === undefined ? [{ key: 'query' as const, label: 'Query' }] : []),
    ...(snapshot.value.database === undefined ? [{ key: 'subject' as const, label: 'Subject' }] : []),
  ];
  return roles.map(({ key, label }) => {
    const input = snapshot.value[key];
    const records = runInputRecords(props.run, key);
    const readDiff = readDifferenceText(input.records, record.value.readRecords?.[key], input.from?.length ?? 1, snapshot.value.strategy === undefined ? undefined : runProgramText(props.run));
    return { key, role: label, input, records, readDiff };
  });
});
</script>

<template>
  <div class="run-details" data-testid="run-details">
    <DevelopmentBuild :run="run" />
    <p v-if="difference" class="notice" data-testid="approved-difference"><PlaceWords :parts="difference" /></p>

    <div class="details-grid">
      <!-- A printed run is a command, not a search (line WQA's D20, 2026-11-23). -->
      <h3>{{ searched ? 'Search' : 'Command' }}</h3>
      <dl class="details-list" data-testid="run-snapshot">
        <template v-if="run.opened">
          <dt>Opened from</dt>
          <dd data-testid="run-opened"><span class="as-typed">{{ run.opened.name }}</span>, saved {{ time(run.opened.savedAt) }}</dd>
        </template>
        <dt>Run</dt>
        <dd>
          {{ snapshot.number }}<template v-if="snapshot.group">, group run {{ snapshot.group.position }} of {{ snapshot.group.size }}</template>
        </dd>
        <dt>Mode</dt>
        <dd><span data-testid="run-program">{{ runProgramText(run) }}</span></dd>
        <dt>Arguments</dt>
        <dd><code data-testid="run-argv"><CommandText :words="userArgv(snapshot)" :takes-value="takesValue" /></code></dd>
        <template v-if="searched && snapshot.queryFile">
          <dt>Query file</dt>
          <!-- The option and the file's name as the command row writes them (quoted where a shell needs it: line WQA's D33, R2 L-d). -->
          <dd data-testid="run-query-file">
            <code class="as-typed">{{ shellWords([snapshot.queryFile.flag, snapshot.queryFile.name]) }}</code> ({{ formatBytes(snapshot.queryFile.size) }})
          </dd>
        </template>
        <template v-for="{ key, role, input, records, readDiff } in searched ? inputs : []" :key="key">
          <dt>{{ role }}</dt>
          <dd :data-testid="`run-input-${key}`">
            <span class="as-typed">{{ input.name }}</span>: {{ formatCount(records.count) }} {{ records.count === 1 ? 'record' : 'records' }},
            {{ formatBytes(inputSize(input)) }}{{ key === 'query' ? rangeText(snapshot.supplied?.queryRange, records.count) : '' }}
            <!-- The file of the command is not the user's as given: what it is made of, and which records it leaves out (line WQA's D22, 2026-11-23). -->
            <template v-if="worthSaying(input.from)"><br /><span class="as-typed" :data-testid="`run-input-${key}-from`">From {{ fromText(input.from) }}</span></template>
            <!-- Reading an assembled input as one file differed from the per-file tables (line WQA's D17). -->
            <template v-if="readDiff !== undefined"><br /><span :data-testid="`run-input-${key}-read-diff`">{{ readDiff }}</span></template>
          </dd>
        </template>
        <template v-if="searched && snapshot.database">
          <dt>Database</dt>
          <dd data-testid="run-database">
            <code class="as-typed">{{ snapshot.database.name }}</code> ({{ snapshot.database.kind }}, {{ formatCount(snapshot.database.fileCount) }}
            {{ snapshot.database.fileCount === 1 ? 'file' : 'files' }}, {{ formatBytes(snapshot.database.totalBytes) }}<template
              v-if="snapshot.database.taxdb || snapshot.database.sqlite"
            >,
              {{ [snapshot.database.taxdb ? 'taxdb' : '', snapshot.database.sqlite ? 'taxonomy4blast.sqlite3' : ''].filter(Boolean).join(' + ') }}</template
            ><template v-if="snapshot.database.madeBy !== undefined">, made by run {{ snapshot.database.madeBy }}</template
            ><template v-if="snapshot.database.notHeld">, not in the session file</template>)
            <template v-if="snapshot.database.filterFiles && snapshot.database.filterFiles.length > 0">
              <br />
              <span class="muted small" data-testid="run-database-filters">
                Filter lists:
                <span class="as-typed">{{ snapshot.database.filterFiles.map((f) => `${shellWords([f.flag, f.name])} (${formatBytes(f.size)})`).join(', ') }}</span>
              </span>
            </template>
          </dd>
        </template>
        <template v-if="searched && snapshot.filteringDb">
          <dt>Repeats database</dt>
          <dd data-testid="run-filtering-db">
            <code class="as-typed">{{ snapshot.filteringDb.name }}</code> ({{ formatCount(snapshot.filteringDb.fileCount) }}
            {{ snapshot.filteringDb.fileCount === 1 ? 'file' : 'files' }}, {{ formatBytes(snapshot.filteringDb.totalBytes) }}<template
              v-if="snapshot.filteringDb.madeBy !== undefined"
            >, made by run {{ snapshot.filteringDb.madeBy }}</template
            ><template v-if="snapshot.filteringDb.notHeld">, not in the session file</template
            >)
          </dd>
        </template>
        <template v-if="snapshot.conffile">
          <!-- The registry file of -conffile (line RG E1w-3b): the name that the argv gives, and the file read under it. -->
          <dt>-conffile</dt>
          <dd>
            <span class="as-typed" data-testid="run-conffile">{{ snapshot.conffile.name }}: {{ snapshot.conffile.fileName }}, {{ formatBytes(snapshot.conffile.size) }}</span>
          </dd>
        </template>
        <template v-if="snapshot.strategy">
          <!-- The search strategy file of -import_search_strategy, in the same way: the search's options are the file's. -->
          <dt>-import_search_strategy</dt>
          <dd>
            <span class="as-typed" data-testid="run-strategy">{{ snapshot.strategy.name }}: {{ snapshot.strategy.fileName }}, {{ formatBytes(snapshot.strategy.size) }}</span>
          </dd>
        </template>
        <template v-if="snapshot.dryRun">
          <dt>-dryrun</dt>
          <dd data-testid="run-dry-run">a dry run: no search</dd>
        </template>
        <template v-if="snapshot.prints">
          <!-- The command line's help or version, which the run printed in place of a search (line WQA's D14, 2026-11-20). -->
          <dt>Printed</dt>
          <dd data-testid="run-printed">the command line's {{ snapshot.prints }}: no search</dd>
        </template>
        <dt>Submitted</dt>
        <dd data-detail="queued">{{ time(snapshot.queuedAt) }}</dd>
      </dl>

      <h3>Run</h3>
      <dl
        class="details-list"
        data-testid="run-record"
        :data-path="record.runtimePath"
        :data-threads="record.threads"
        :data-memory="record.memory?.linearBytesAfter"
        :data-subject-retained="record.subjectRetained === undefined ? undefined : String(record.subjectRetained)"
        :data-generation="record.runtimeGeneration"
      >
        <dt>Threads</dt>
        <dd data-detail="threads" :data-path="record.runtimePath" :data-threads="record.threads">{{ threadsText }}</dd>
        <template v-if="record.fallbackReason">
          <dt>Serial because</dt>
          <dd>{{ record.fallbackReason }}</dd>
        </template>
        <dt>Build</dt>
        <dd data-detail="build">{{ record.engineBuild }}</dd>
        <template v-if="record.windowMasker">
          <dt>WindowMasker counts</dt>
          <dd
            data-testid="run-window-masker"
            :data-retained="String(record.windowMasker.retained)"
            :data-load-ms="record.windowMasker.loadMs"
            :data-sha256="record.windowMasker.sha256"
          >
            <!-- The counts of a taxonomy ID: the ID, the file and where it came from (downloaded or made in this browser). -->
            <template v-if="record.windowMasker.origin?.kind === 'downloaded'">
              {{ record.windowMasker.origin.taxid }}: {{ countsFile }} from {{ countsHost }}<template v-if="countsDate"> ({{ countsDate }})</template>,
            </template>
            <template v-else-if="record.windowMasker.origin?.kind === 'made'">
              {{ record.windowMasker.origin.taxid }}: {{ countsFile }} made in {{ run.opened ? 'the browser that ran the search' : 'this browser' }} by run {{ record.windowMasker.origin.made.run }} ({{ countsDate }}),
            </template>
            <template v-else><span class="as-typed">{{ record.windowMasker.name }}</span>,</template>
            {{ formatBytes(record.windowMasker.size) }}
            <template v-if="record.windowMasker.origin?.kind === 'downloaded'"><br /><span class="muted small" data-testid="run-window-masker-url">{{ record.windowMasker.origin.url }}</span></template>
          </dd>
        </template>
        <dt>Started</dt>
        <dd data-detail="started">{{ time(record.startedAt) }}</dd>
        <dt>Time</dt>
        <dd>{{ duration }}</dd>
      </dl>
    </div>

    <template v-if="searched">
      <h3>Command line</h3>
      <p class="command-line">
        <code :data-testid="ownOutputTestId"><CommandText :words="losatCommand" :takes-value="takesValue" /></code>
      </p>
      <p v-if="ncbiCommand" class="command-line">
        NCBI BLAST+: <code data-testid="run-command-ncbi"><CommandText :words="ncbiCommand" :takes-value="takesValue" /></code>
      </p>
      <p v-if="inputsNote" class="muted small as-typed" data-testid="run-command-inputs">{{ inputsNote }}</p>
      <p v-if="snapshot.database?.blastdbEnv" class="muted small" data-testid="run-database-blastdb">
        {{ ncbiCommand ? 'Run either command' : 'Run it' }} in the folder that holds
        <template v-if="snapshot.database.folder !== undefined"><code class="as-typed">{{ snapshot.database.folder }}/</code></template
        ><template v-else>the database's folders</template>.
      </p>
      <p v-if="commandCounts" class="muted small" data-testid="run-command-counts">
        Both commands read the WindowMasker counts from <code>{{ commandCounts }}</code> in the folder where you run them, or in WINDOW_MASKER_PATH
        if it is set.
      </p>
    </template>

    <template v-if="showWarnings">
      <h3>Warnings</h3>
      <pre v-if="loaded.diagnostics !== ''" v-scroll-focus="'Warnings'" class="output" data-testid="run-diagnostics">{{ loaded.diagnostics }}</pre>
      <p v-if="warningsPlace !== undefined && !noWarnings" class="muted" data-testid="run-diagnostics-place">
        <PlaceWords :parts="warningsPlace" />
      </p>
    </template>
  </div>
</template>
