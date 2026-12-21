// Usage statistics (docs/web/analytics.md). Measurement exists only when the page names the path of the event, which a build
// made for it does; then the page asks until it has an answer, and only with a stored consent does it post the one event:
// once per page load, and once at the moment of consent. Before consent nothing is sent, and withdrawing removes the client
// ID. A failure of the request or of storage is silent and changes nothing else in the application.
import { VISIT_PATH, visitBody, type AnalyticsChoice } from '../domain/analytics';
import { RELEASE_ID_PATTERN } from '../domain/release';
import type { AnalyticsPort } from '../ports/analytics';
import { Store } from './store';

export interface AnalyticsState {
  /** The build measures usage: only then is anything shown. */
  readonly available: boolean;
  /** The event is sent: a consent is stored. */
  readonly on: boolean;
  /** No choice is stored yet: the notice asks. After it the footer holds the same choice. */
  readonly asking: boolean;
  /** The last choice could not be stored: nothing is sent, and the next visit asks again. */
  readonly unsaved: boolean;
}

export interface AnalyticsDeps {
  readonly port: AnalyticsPort;
  /** A new random client ID (`crypto.randomUUID()`), made at consent. */
  readonly newClientId: () => string;
}

const OFF: AnalyticsState = Object.freeze({ available: false, on: false, asking: false, unsaved: false });

export class Analytics {
  readonly state = new Store<AnalyticsState>(OFF);

  constructor(private readonly deps: AnalyticsDeps) {}

  /** Reads the stored choice, when the build measures; sends the event of this page load when a consent is stored. */
  start(): void {
    const { endpoint, release } = this.deps.port;
    if (endpoint !== VISIT_PATH || release === undefined || !RELEASE_ID_PATTERN.test(release)) return;
    const stored = this.showStored();
    if (stored?.consent === 'granted') this.send(stored.client);
    // An answer given in another tab holds in this one; that tab has sent the event of its consent.
    this.deps.port.watchChoice(() => void this.showStored());
  }

  private showStored(): AnalyticsChoice | undefined {
    const stored = this.deps.port.readChoice();
    this.state.set({ available: true, on: stored?.consent === 'granted', asking: stored === undefined, unsaved: false });
    return stored;
  }

  /** "Allow": stores a consent with a new client ID and sends the event; nothing is sent when storage fails. */
  allow(): void {
    const { available, on } = this.state.get();
    if (!available || on) return;
    const client = this.deps.newClientId();
    const stored = this.deps.port.writeChoice({ consent: 'granted', client });
    this.state.set({ available: true, on: stored, asking: false, unsaved: !stored });
    if (stored) this.send(client);
  }

  /** "Do not allow", also to withdraw: nothing more is sent, and the stored client ID is removed. */
  deny(): void {
    if (!this.state.get().available) return;
    const stored = this.deps.port.writeChoice({ consent: 'denied' });
    // When the refusal cannot be stored, at least the consent and its client ID go.
    if (!stored) this.deps.port.writeChoice(undefined);
    this.state.set({ available: true, on: false, asking: false, unsaved: !stored });
  }

  private send(client: string): void {
    const { release } = this.deps.port;
    if (release !== undefined) void this.deps.port.sendVisit(VISIT_PATH, visitBody(release, client));
  }
}
