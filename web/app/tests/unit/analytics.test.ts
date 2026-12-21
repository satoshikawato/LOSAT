// Usage statistics: the event, the stored choice (domain/analytics.ts), when the application sends and asks
// (application/analytics.ts), and what the page shows (ui/AnalyticsConsent.vue, ui/AnalyticsSetting.vue).
import { describe, expect, it, vi } from 'vitest';
import { Analytics } from '../../src/application/analytics';
import {
  clientIdOf,
  parseAnalyticsChoice,
  parseVisitBody,
  serializeAnalyticsChoice,
  visitBody,
  type AnalyticsChoice,
} from '../../src/domain/analytics';
import type { AnalyticsPort } from '../../src/ports/analytics';
import AnalyticsConsent from '../../src/ui/AnalyticsConsent.vue';
import AnalyticsSetting from '../../src/ui/AnalyticsSetting.vue';
import { renderHtml } from './support/ssr';

const RELEASE = '0123456789abcdef';
const CLIENT = '1503238553.92';

describe('the visit event', () => {
  it('is exactly the version, the release ID and the client ID', () => {
    expect(visitBody(RELEASE, CLIENT)).toBe(`{"v":1,"release":"${RELEASE}","client":"${CLIENT}"}`);
    expect(parseVisitBody(visitBody(RELEASE, CLIENT))).toEqual({ v: 1, release: RELEASE, client: CLIENT });
  });

  it('refuses IDs that do not match their patterns', () => {
    expect(() => visitBody('Release', CLIENT)).toThrow(/release/);
    for (const client of ['3f2b8c1e-5d4a-4b7c-9e1f-0a2b3c4d5e6f', '0.92', '92.0', '092.1', '-92.1', '92', '92.1.1', '92,1', ' 92.1', '92.1\n', '92.12345678901']) {
      expect(() => visitBody(RELEASE, client), client).toThrow(/client/);
    }
  });

  it('has a client ID of two positive numbers, whatever the random numbers are', () => {
    expect(clientIdOf(Uint32Array.of(0, 0xffff_ffff))).toBe('1.2147483648');
    expect(clientIdOf(Uint32Array.of(3006477105, 183))).toBe('1503238553.92');
    for (const client of ['1.2147483648', '2147483648.1']) {
      expect(parseVisitBody(visitBody(RELEASE, client))?.client).toBe(client);
      expect(parseAnalyticsChoice(serializeAnalyticsChoice({ consent: 'granted', client }))).toEqual({ consent: 'granted', client });
    }
  });

  it('is read only in the exact form that the page writes', () => {
    const exact = visitBody(RELEASE, CLIENT);
    for (const text of [
      `{"v":1,"release":"${RELEASE}","client":"${CLIENT}","query":"ACGT"}`,
      `{"v":2,"release":"${RELEASE}","client":"${CLIENT}"}`,
      `{"client":"${CLIENT}","release":"${RELEASE}","v":1}`,
      `{"v":1,"release":"${RELEASE}","client":"${CLIENT}","client":"${CLIENT}"}`,
      `{"v": 1,"release":"${RELEASE}","client":"${CLIENT}"}`,
      `${exact}\n`,
      `[${exact}]`,
      'null',
      '',
      '{',
    ]) {
      expect(parseVisitBody(text), text).toBeUndefined();
    }
  });
});

describe('the stored choice', () => {
  it('keeps a consent with its client ID, or a refusal without one', () => {
    for (const choice of [{ consent: 'granted', client: CLIENT }, { consent: 'denied' }] as AnalyticsChoice[]) {
      expect(parseAnalyticsChoice(serializeAnalyticsChoice(choice))).toEqual(choice);
    }
    expect(serializeAnalyticsChoice({ consent: 'denied' })).not.toContain('client');
  });

  it('reads anything else as no choice, so the page asks again', () => {
    for (const text of [null, '', 'granted', '{"v":1,"consent":"granted"}', '{"v":1,"consent":"granted","client":"x"}', '{"v":2,"consent":"denied"}', '[]']) {
      expect(parseAnalyticsChoice(text), String(text)).toBeUndefined();
    }
  });
});

interface FakePort extends AnalyticsPort {
  endpoint: string | undefined;
  release: string | undefined;
  stored: AnalyticsChoice | undefined;
  /** Makes every write fail, as a storage that throws. */
  failWrites: boolean;
  /** What another tab does: stores its answer, or removes the stored one. */
  answerElsewhere(choice: AnalyticsChoice | undefined): void;
  readonly sent: { endpoint: string; body: string }[];
}

/** The port of a page that measures; it keeps the choice in memory and records the requests. */
function fakePort(initial?: AnalyticsChoice): FakePort {
  let changed = (): void => undefined;
  const port: FakePort = {
    endpoint: '/api/visit',
    release: RELEASE,
    stored: initial,
    failWrites: false,
    sent: [],
    readChoice: () => port.stored,
    writeChoice: (choice) => {
      if (port.failWrites) return false;
      port.stored = choice;
      return true;
    },
    watchChoice: (listener) => (changed = listener),
    answerElsewhere: (choice) => {
      port.stored = choice;
      changed();
    },
    sendVisit: async (endpoint, body) => {
      port.sent.push({ endpoint, body });
    },
  };
  return port;
}

/** The application of a page, whose consent makes the client ID `client`. */
function analytics(port: AnalyticsPort, client = CLIENT) {
  return new Analytics({ port, newClientId: () => client });
}

describe('Analytics', () => {
  it('measures nothing, shows nothing and reads no storage in a page that does not name the path of the event', () => {
    for (const endpoint of [undefined, '', '/api/other', 'https://www.google-analytics.com/mp/collect']) {
      const port = fakePort({ consent: 'granted', client: CLIENT });
      port.endpoint = endpoint;
      const readChoice = vi.spyOn(port, 'readChoice');
      const a = analytics(port);
      a.start();
      a.allow();
      port.answerElsewhere({ consent: 'granted', client: CLIENT });
      expect(a.state.get()).toEqual({ available: false, on: false, asking: false, unsaved: false });
      expect(readChoice).not.toHaveBeenCalled();
      expect(port.sent).toEqual([]);
      a.deny();
      expect(port.stored).toEqual({ consent: 'granted', client: CLIENT });
    }
  });

  it('measures nothing in a page of no release', () => {
    for (const release of [undefined, '', 'Not valid']) {
      const port = fakePort({ consent: 'granted', client: CLIENT });
      port.release = release;
      const a = analytics(port);
      a.start();
      expect(a.state.get().available).toBe(false);
      expect(port.sent).toEqual([]);
    }
  });

  it('asks before anything is sent, and sends nothing after "Do not allow"', () => {
    const port = fakePort();
    const a = analytics(port);
    a.start();
    expect(a.state.get()).toEqual({ available: true, on: false, asking: true, unsaved: false });
    expect(port.sent).toEqual([]);
    a.deny();
    expect(a.state.get()).toEqual({ available: true, on: false, asking: false, unsaved: false });
    expect(port.stored).toEqual({ consent: 'denied' });
    // The next page load: no notice, nothing sent.
    const next = analytics(port);
    next.start();
    expect(next.state.get()).toEqual({ available: true, on: false, asking: false, unsaved: false });
    expect(port.sent).toEqual([]);
  });

  it('sends one event at consent and one per page load after it, with the client ID made at consent', () => {
    const port = fakePort();
    const a = analytics(port);
    a.start();
    a.allow();
    expect(a.state.get()).toEqual({ available: true, on: true, asking: false, unsaved: false });
    expect(port.stored).toEqual({ consent: 'granted', client: CLIENT });
    expect(port.sent).toEqual([{ endpoint: '/api/visit', body: visitBody(RELEASE, CLIENT) }]);
    // "Allow" again, in the footer, sends nothing more and keeps the client ID.
    a.allow();
    expect(port.stored).toEqual({ consent: 'granted', client: CLIENT });
    expect(port.sent).toHaveLength(1);
    const next = analytics(port);
    next.start();
    expect(next.state.get()).toEqual({ available: true, on: true, asking: false, unsaved: false });
    expect(port.sent).toEqual([
      { endpoint: '/api/visit', body: visitBody(RELEASE, CLIENT) },
      { endpoint: '/api/visit', body: visitBody(RELEASE, CLIENT) },
    ]);
  });

  it('withdrawing removes the client ID and sends nothing more; a new consent makes a new client ID', () => {
    const port = fakePort({ consent: 'granted', client: CLIENT });
    const a = analytics(port);
    a.start();
    expect(port.sent).toHaveLength(1);
    a.deny();
    expect(port.stored).toEqual({ consent: 'denied' });
    expect(a.state.get()).toEqual({ available: true, on: false, asking: false, unsaved: false });
    const second = '78.2040502017';
    const next = analytics(port, second);
    next.start();
    expect(port.sent).toHaveLength(1);
    next.allow();
    expect(port.stored).toEqual({ consent: 'granted', client: second });
    expect(port.sent).toHaveLength(2);
    expect(port.sent[1]!.body).toBe(visitBody(RELEASE, second));
  });

  it('follows the answer given in another tab, and sends nothing for it', () => {
    const port = fakePort();
    const a = analytics(port, '78.2040502017');
    a.start();
    port.answerElsewhere({ consent: 'granted', client: CLIENT });
    expect(a.state.get()).toEqual({ available: true, on: true, asking: false, unsaved: false });
    // The visitor stays one: no second client ID.
    a.allow();
    expect(port.stored).toEqual({ consent: 'granted', client: CLIENT });
    port.answerElsewhere({ consent: 'denied' });
    expect(a.state.get()).toEqual({ available: true, on: false, asking: false, unsaved: false });
    // The site's data was cleared.
    port.answerElsewhere(undefined);
    expect(a.state.get().asking).toBe(true);
    expect(port.sent).toEqual([]);
  });

  it('when storage fails, sends nothing, says so, and asks again next visit', () => {
    const port = fakePort();
    port.failWrites = true;
    const a = analytics(port);
    a.start();
    a.allow();
    expect(a.state.get()).toEqual({ available: true, on: false, asking: false, unsaved: true });
    expect(port.sent).toEqual([]);
    a.deny();
    expect(a.state.get()).toEqual({ available: true, on: false, asking: false, unsaved: true });
    const next = analytics(port);
    next.start();
    expect(next.state.get().asking).toBe(true);
    expect(port.sent).toEqual([]);
  });
});

describe('the page', () => {
  /** The words of the notice and of the footer's line, one after the other, without tags. */
  async function shown(a: Analytics): Promise<{ notice: string; setting: string }> {
    const words = async (component: typeof AnalyticsConsent | typeof AnalyticsSetting) =>
      (await renderHtml(component, { analytics: a })).replace(/<!--.*?-->/gs, '').replace(/<[^>]*>/g, ' ').replace(/&quot;/g, '"').replace(/\s+/g, ' ').trim();
    return { notice: await words(AnalyticsConsent), setting: await words(AnalyticsSetting) };
  }

  it('shows nothing in a build that does not measure', async () => {
    const port = fakePort({ consent: 'granted', client: CLIENT });
    port.endpoint = undefined;
    const a = analytics(port);
    a.start();
    expect(await shown(a)).toEqual({ notice: '', setting: '' });
  });

  it('asks in the notice until there is an answer, and then in the footer, which says it', async () => {
    const port = fakePort();
    const a = analytics(port);
    a.start();
    const question =
      'May LOSAT count your visits? If you allow it, each time you open this page it sends three things through this site to Google Analytics: that the page was opened, its version, and a random number that this browser keeps, so that your visits count as those of one visitor. Your inputs, your results and the names of your files are never sent with them.';
    const answers = 'Allow Do not allow';
    expect(await shown(a)).toEqual({
      notice: `${question} You can change your answer at any time under "Usage statistics" at the bottom of this page. ${answers}`,
      setting: '',
    });
    a.allow();
    expect(await shown(a)).toEqual({ notice: '', setting: `Usage statistics: on ${question} ${answers}` });
    a.deny();
    expect(await shown(a)).toEqual({ notice: '', setting: `Usage statistics: off ${question} ${answers}` });
    port.failWrites = true;
    a.allow();
    expect(await shown(a)).toEqual({
      notice: '',
      setting: `Usage statistics: off. This browser could not keep your answer, so LOSAT will ask again at your next visit. ${question} ${answers}`,
    });
  });
});
