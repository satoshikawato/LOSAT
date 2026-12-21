// Google Analytics 4 with Google's own tag and its default settings (docs/web/analytics.md). It is the snippet that Google
// gives for a page ("Google tag", gtag.js), as a module: the site's CSP allows no inline script.
import { ANALYTICS_META, MEASUREMENT_ID } from '../../domain/analytics';

/** The measurement ID in index.html; undefined in a page of a build that does not count visits. */
export function pageMeasurementId(): string | undefined {
  const id = document.querySelector<HTMLMetaElement>(`meta[name="${ANALYTICS_META}"]`)?.content;
  return id !== undefined && MEASUREMENT_ID.test(id) ? id : undefined;
}

/**
 * Loads Google's tag, which counts the visit. LOSAT hands it nothing but the ID, and waits for nothing: without a network,
 * or where the tag is blocked, the script does not load and the page works the same. The script is asked for once the page
 * itself has loaded (`main.ts` runs before that), so that the browser does not show the page as loading until Google answers.
 */
export function startGoogleTag(id: string): void {
  const dataLayer = ((window as Window & { dataLayer?: unknown[] }).dataLayer ??= []);
  // gtag.js takes a command only as an `arguments` object, not as an array.
  const gtag: (...command: readonly unknown[]) => void = function () {
    // eslint-disable-next-line prefer-rest-params
    dataLayer.push(arguments);
  };
  gtag('js', new Date());
  gtag('config', id);
  const script = document.createElement('script');
  script.async = true;
  script.src = `https://www.googletagmanager.com/gtag/js?id=${id}`;
  window.addEventListener('load', () => document.head.append(script), { once: true });
}
