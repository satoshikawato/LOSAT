// Whether the window is as narrow as styles.css's layout for phones (its `max-width: 800px`), kept up to date: a list
// that draws only the rows in view gives its rows more lines there, and needs their height in px.
import { onMounted, onUnmounted, ref, type Ref } from 'vue';

const NARROW = '(max-width: 800px)';

export function useNarrow(): Readonly<Ref<boolean>> {
  const query = window.matchMedia(NARROW);
  const narrow = ref(query.matches);
  const update = (event: MediaQueryListEvent) => (narrow.value = event.matches);
  onMounted(() => {
    narrow.value = query.matches;
    query.addEventListener('change', update);
  });
  onUnmounted(() => query.removeEventListener('change', update));
  return narrow;
}
