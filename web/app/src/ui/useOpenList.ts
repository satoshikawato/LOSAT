// A list that a button opens and closes (`.download-list`), in the page's flow under the button: Escape closes it, and
// the focus goes back to its button (Safari does not focus a clicked button); so does a press outside the list and its
// button, which leaves the focus to the press.
import { onMounted, onUnmounted, ref, type Ref } from 'vue';

export function useOpenList(button: Ref<HTMLElement | undefined>, list: Ref<HTMLElement | undefined>): Ref<boolean> {
  const open = ref(false);
  function onKey(event: KeyboardEvent): void {
    if (event.key !== 'Escape' || !open.value || event.defaultPrevented) return;
    event.preventDefault();
    open.value = false;
    button.value?.focus();
  }
  function onPointerDown(event: PointerEvent): void {
    const target = event.target as Node | null;
    if (!open.value || list.value?.contains(target) || button.value?.contains(target)) return;
    open.value = false;
  }
  onMounted(() => {
    document.addEventListener('pointerdown', onPointerDown);
    document.addEventListener('keydown', onKey);
  });
  onUnmounted(() => {
    document.removeEventListener('pointerdown', onPointerDown);
    document.removeEventListener('keydown', onKey);
  });
  return open;
}
