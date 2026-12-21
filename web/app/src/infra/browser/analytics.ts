// Usage statistics in the browser (ports/analytics.ts): what index.html says of its build, the choice in localStorage and
// the event posted to the site. Every storage access may throw (storage disabled, a private window, a full quota): the page
// then asks again next visit and sends nothing.
import { ANALYTICS_META, parseAnalyticsChoice, serializeAnalyticsChoice } from '../../domain/analytics';
import { RELEASE_META } from '../../domain/release';
import type { AnalyticsPort } from '../../ports/analytics';

export const ANALYTICS_STORAGE_KEY = 'losat-web:analytics';

/** What the `<meta>` of index.html named `name` holds. */
function pageMeta(name: string): string | undefined {
  return document.querySelector<HTMLMetaElement>(`meta[name="${name}"]`)?.content;
}

export function browserAnalytics(): AnalyticsPort {
  return {
    endpoint: pageMeta(ANALYTICS_META),
    release: pageMeta(RELEASE_META),

    readChoice() {
      try {
        return parseAnalyticsChoice(localStorage.getItem(ANALYTICS_STORAGE_KEY));
      } catch {
        return undefined;
      }
    },

    writeChoice(choice) {
      try {
        if (choice === undefined) localStorage.removeItem(ANALYTICS_STORAGE_KEY);
        else localStorage.setItem(ANALYTICS_STORAGE_KEY, serializeAnalyticsChoice(choice));
        return true;
      } catch {
        return false;
      }
    },

    watchChoice(changed) {
      // Only the other tabs get this event; its key is null when the whole storage was cleared.
      window.addEventListener('storage', ({ key }) => {
        if (key === ANALYTICS_STORAGE_KEY || key === null) changed();
      });
    },

    async sendVisit(endpoint, body) {
      try {
        await fetch(endpoint, {
          method: 'POST',
          headers: { 'Content-Type': 'application/json' },
          body,
          // Sent even when the page is closed right after it opens.
          keepalive: true,
          credentials: 'omit',
          cache: 'no-store',
          referrerPolicy: 'no-referrer',
        });
      } catch {
        // Blocked, offline or refused: nothing is retried or reported.
      }
    },
  };
}
