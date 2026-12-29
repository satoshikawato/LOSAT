// Whether the window is as narrow as one of styles.css's layouts, kept up to date: a list that draws only the rows in view
// gives its rows more lines there, and needs their height in px.
import { onMounted, onUnmounted, ref, type Ref } from 'vue';

/** The width of the layout for phones. */
const NARROW = 800;

/** `maxWidth`: the px that a `max-width` of styles.css names. */
export function useNarrow(maxWidth = NARROW): Readonly<Ref<boolean>> {
  const query = window.matchMedia(`(max-width: ${maxWidth}px)`);
  const narrow = ref(query.matches);
  const update = (event: MediaQueryListEvent) => (narrow.value = event.matches);
  onMounted(() => {
    narrow.value = query.matches;
    query.addEventListener('change', update);
  });
  onUnmounted(() => query.removeEventListener('change', update));
  return narrow;
}
