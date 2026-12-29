// The line beside Run LOSAT while a form waits for the engine (EngineWait.vue): the Search form's and the tool tabs'.
import { computed, onUnmounted, ref, watch, type ComputedRef } from 'vue';
import type { EngineDownloads } from '../application/engine-downloads';
import type { Store } from '../application/store';
import { announce } from './announcer';
import { DOWNLOADING_ENGINE, engineDownloadWords } from './run-phase';
import { useStore } from './useStore';

/** What a panel is given for the line. A panel stays in the page, hidden, while another tab is shown (AppView). */
interface EngineWaitProps {
  readonly shown?: boolean;
  readonly engineDownloads?: Store<EngineDownloads> | undefined;
}

const LOADING_ENGINE = 'Loading the engine…';
/** A describe that the engine answers at once shows nothing (DW-43); the first one of the page waits for the engine's file. */
const DESCRIBE_WAIT_MS = 400;

/**
 * The words of the line: how much came of the engine file that the form waits for, while it downloads, else that the engine
 * loads once the form's describe (`describing`) has waited 0.4 s; undefined when there is nothing to say, and while the
 * panel is hidden. A screen reader is told when the line comes, and not of its changes.
 */
export function useEngineWait(form: 'search' | 'tool', props: EngineWaitProps, describing: () => boolean): ComputedRef<string | undefined> {
  const downloads = props.engineDownloads === undefined ? undefined : useStore(props.engineDownloads);
  const progress = computed(() => {
    const { data, engine } = downloads?.value ?? {};
    return form === 'tool' ? (data ?? engine) : data;
  });
  const waited = ref(false);
  let timer: ReturnType<typeof setTimeout> | undefined;
  watch(
    () => props.shown === true && describing(),
    (waits) => {
      clearTimeout(timer);
      waited.value = false;
      if (waits) timer = setTimeout(() => (waited.value = true), DESCRIBE_WAIT_MS);
    },
    { immediate: true },
  );
  onUnmounted(() => clearTimeout(timer));
  const words = computed(() => {
    if (props.shown !== true) return undefined;
    if (progress.value !== undefined) return engineDownloadWords(progress.value);
    return waited.value ? LOADING_ENGINE : undefined;
  });
  watch(
    () => words.value !== undefined,
    (comes) => {
      if (comes) announce(progress.value === undefined ? LOADING_ENGINE : DOWNLOADING_ENGINE);
    },
    { immediate: true },
  );
  return words;
}
