// What a screen reader is told (WA2-AX-03): the new text of each live region (aria-live, role
// status, alert or log) that was in the page before its text changed, and is rendered. A region
// inserted together with its text is not counted: screen readers usually do not read it. The same
// text in a new node (the announcer's way to tell a text again) counts as told again.
import { expect, type Page } from '@playwright/test';
import { RUN_END_TIMEOUT } from './search';
import { withStepTime } from './test';

export interface Spoken {
  /** "alert" for role=alert and aria-live=assertive, else "status". */
  readonly kind: 'alert' | 'status';
  readonly text: string;
}

declare global {
  interface Window {
    __spoken?: Spoken[];
  }
}

/** Starts recording; call it before the page opens (an init script). */
export async function listen(page: Page): Promise<void> {
  await page.addInitScript(() => {
    const spoken: Spoken[] = [];
    window.__spoken = spoken;
    const selector = '[aria-live], [role="status"], [role="alert"], [role="log"]';
    const last = new WeakMap<Element, { text: string; node: Node | null }>();
    const textOf = (element: Element) => (element.textContent ?? '').replace(/\s+/g, ' ').trim();
    const scan = () => {
      for (const region of document.querySelectorAll(selector)) {
        const live = region.getAttribute('aria-live');
        if (live === 'off') continue;
        const text = textOf(region);
        const node = region.firstChild;
        const before = last.get(region);
        last.set(region, { text, node });
        if (before === undefined || text === '' || (before.text === text && before.node === node)) continue;
        if (region.closest('[aria-hidden="true"]') !== null || region.getClientRects().length === 0) continue;
        const kind = region.getAttribute('role') === 'alert' || live === 'assertive' ? 'alert' : 'status';
        spoken.push({ kind, text });
      }
    };
    new MutationObserver(scan).observe(document, { subtree: true, childList: true, characterData: true });
  });
}

/** What was told since the page opened (or since the last `forget`). */
export async function spoken(page: Page): Promise<Spoken[]> {
  return page.evaluate(() => window.__spoken ?? []);
}

/** The texts told, of one kind or of both. */
export async function told(page: Page, kind?: Spoken['kind']): Promise<string[]> {
  return (await spoken(page)).filter((entry) => kind === undefined || entry.kind === kind).map((entry) => entry.text);
}

export async function forget(page: Page): Promise<void> {
  await page.evaluate(() => window.__spoken?.splice(0));
}

/**
 * Waits until the results' notice has told how the text made from the run's archive ended. Where the run's outfmt 0 holds
 * only some of a query's subjects (the FakeEngine's: 2), the others' are made by blast_formatter when their rows come into
 * view, after the run is told completed, and the notice tells that job as it goes (data-made: none, making, then ready or
 * failed). A `forget` before then would count those tellings as told by the step after it. The job is a run in the queue
 * of the runs: it is given the time of a run (RUN_END_TIMEOUT).
 */
export async function madeTextTold(page: Page): Promise<void> {
  const goingOn = () =>
    page
      .getByTestId('results-notice')
      .evaluateAll((notices) => notices.map((notice) => notice.getAttribute('data-made')).filter((made) => made === 'none' || made === 'making'));
  await withStepTime(RUN_END_TIMEOUT, () => expect.poll(goingOn, { timeout: RUN_END_TIMEOUT }).toEqual([]));
}

/** The test ID of the element with the focus (its tag name when it has none). */
export async function focused(page: Page): Promise<string> {
  return page.evaluate(() => {
    const element = document.activeElement as HTMLElement | null;
    return element?.dataset['testid'] ?? element?.tagName ?? '';
  });
}

/** Whether the element with the focus shows the keyboard's ring (`:focus-visible`). */
export async function ringed(page: Page): Promise<boolean> {
  return page.evaluate(() => document.activeElement?.matches(':focus-visible') === true);
}

/**
 * The test ID of the element with the focus once the page has rendered what came before (two frames: the second
 * callback runs after the first frame's rendering). As it renders, the browser moves the focus of a control that can no
 * longer have it, such as a button made disabled, to the page's body (HTML's focus fixup rule): Chromium, Firefox and
 * WebKit each had by the second frame, and none at once (line WPUB-COLTITLE's step CLEAR6, 2026-12-25).
 */
export async function focusedOnceRendered(page: Page): Promise<string> {
  await page.evaluate(() => new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve))));
  return focused(page);
}
