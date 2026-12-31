// A line for a wait that has lasted a moment: one that ends at once shows nothing (DW-43).
import { onUnmounted, ref, watch, type Ref } from 'vue';

const WAIT_MS = 400;

/** Whether `waits` has been true for 0.4 s without a break. */
export function useWaited(waits: () => boolean): Readonly<Ref<boolean>> {
  const waited = ref(false);
  let timer: ReturnType<typeof setTimeout> | undefined;
  watch(
    waits,
    (now) => {
      clearTimeout(timer);
      waited.value = false;
      if (now) timer = setTimeout(() => (waited.value = true), WAIT_MS);
    },
    { immediate: true },
  );
  onUnmounted(() => clearTimeout(timer));
  return waited;
}
