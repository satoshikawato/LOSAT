// The steps of the random walk (walk/plan.ts names their kinds) and what every step must leave
// true. Each step acts as a user does, through the page's controls, and draws its arguments
// (which field, which value, which record) as numbers in [0, 1) that it records, so a replay
// repeats them: a number picks among what the page shows at that moment, never by an ID that
// changes from one page load to the next (the lesson of gbdraw's walk, whose replays keyed steps
// by per-load IDs).
//
// After every step: no page error, console error, dialog, CSP refusal or request to another origin
// (web/AGENTS.md rule 4: research data never leaves the page), no script of the inputs ran
// (window.__walkXss), the page is no wider than its window, axe finds nothing, the form shows the
// mode and the inputs that the walk gave.
// After every press of Run LOSAT: the runs it starts are as many as the inputs the walk gave make
// (one, or one per input of a role searched apart), or it starts none and says why, and a reason
// that the walk can judge (no input, every record left out) agrees with the inputs it gave.
// After every run: it ends, and not as failed (a search that the form let through must run); a
// completed run's stored outfmt 0, 6 and 7 (and its own -outfmt) are the bytes that its command
// line, as the run's details show it, writes when the native CLI of the same commit runs it on the
// inputs the walk gave (LOSAT_WEB_NATIVE); the options of its argv are the fields marked changed,
// Additional options and the subranges, and a changed text box's or select's value is its option's
// value; two runs of the same form give the same bytes. A walk of the engine's build completes
// runs, and compares them with the native CLI when it is given (runner.ts).
import { spawnSync } from 'node:child_process';
import { mkdirSync, readFileSync, rmSync, writeFileSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { expect, type Page } from '@playwright/test';
import { uploadableName } from '../support/artifact-names';
import { axeViolations } from '../support/axe';
import { REPOSITORY } from '../support/harness-server';
import { NATIVE, nativeFolder, readableName, withName } from '../support/native';
import { navigate, reload } from '../support/navigate';
import { described, showDotPlot, storedOutputs } from '../support/search';
import { alphabetOf, pickFor, type FixtureLibrary } from './fixtures';
import { accessionLines } from '../../../src/domain/accession';
import {
  emptyModel,
  expectedInputs,
  parseShellWords,
  withFiles,
  withIncluded,
  withMode,
  withoutSource,
  withPaste,
  type ExpectedInput,
  type InputModel,
  type Role,
} from './model';
import type { Random, WalkKind } from './plan';

export const PROGRAMS = Object.freeze(['blastn', 'blastp', 'blastx', 'tblastn', 'tblastx'] as const);
const ROLES: readonly Role[] = ['query', 'subject'];
const WIDTHS = Object.freeze([320, 390, 768, 1024, 1280, 1920]);
const FORMATS = Object.freeze([0, 6, 7] as const);
const RUN_TIMEOUT = 120_000;
const SETTLE_TIMEOUT = 30_000;
/** The form's pause before it checks an edit (300 ms in draft.ts), and time for the check to begin. */
const FORM_PAUSE_MS = 900;

/** A step as a walk ran it: its kind, the draws it made, and what it did. */
export interface RecordedStep {
  readonly kind: WalkKind;
  readonly args: readonly number[];
  readonly note?: string;
}

/** A step's failure: `signature` names the kind of defect, so a replay reproduces the same one. */
export class StepFailure extends Error {
  constructor(
    readonly signature: string,
    message: string,
  ) {
    super(message);
  }
}

/** The draws of a step: those recorded (a replay), then new ones from the walk's generator. */
export class Draws {
  readonly taken: number[] = [];
  constructor(
    private readonly recorded: readonly number[] | undefined,
    private readonly random: Random,
  ) {}
  next(): number {
    const index = this.taken.length;
    const value = this.recorded !== undefined && index < this.recorded.length ? this.recorded[index]! : this.random.next();
    this.taken.push(value);
    return value;
  }
  /** An index in [0, count). */
  index(count: number): number {
    if (count <= 0) throw new Error('no item to pick');
    return Math.min(count - 1, Math.floor(this.next() * count));
  }
  pick<T>(items: readonly T[]): T {
    return items[this.index(items.length)]!;
  }
}

/** What the page has met since it opened, and the walk's view of it. */
export interface Walker {
  readonly page: Page;
  readonly fixtures: FixtureLibrary;
  /** Where a failed comparison with the native CLI keeps its files (keepEvidence); the CLI itself runs in a temporary folder. */
  readonly outDir: string;
  model: InputModel;
  program: string;
  /** The runs that this page started. */
  runs: number;
  /** Problems the page's events reported since the last step's check. */
  readonly problems: string[];
  notes: string[];
  /** The outputs compared with the native CLI, the runs that ended each way, and the completed runs whose inputs the walk could not tell apart. */
  readonly counts: { compared: number; completed: number; failed: number; cancelled: number; refused: number; unmatched: number; offered: number; offeredLeftOut: number };
  /** Sweep 2: runs started by 'start' and not yet checked, with the form they were started from. */
  readonly pending: Array<{ runs: number[]; before: Submitted }>;
  /** Sweep 2: the accessions that a 'fetch' step may send (its own and the race's records), while it runs. */
  fetching: Set<string> | undefined;
  /** Sweep 2: the stubbed sources' records, by accession. */
  readonly fetchRecords: Map<string, string>;
  /** Sweep 2: the requests that the stubbed sources answered. */
  readonly fetchLog: string[];
}

/** Sweep 2: the fetch sources, stubbed at their real addresses (fetch.spec.ts). */
const FETCH_SOURCES = /^https:\/\/(?:eutils\.ncbi\.nlm\.nih\.gov|www\.ebi\.ac\.uk|rest\.uniprot\.org|ngdc\.cncb\.ac\.cn)\//;
const RACE = new Map([
  ['MH011443.1', '>MH011443.1 Homo sapiens TP53 (TP53) gene, exon 5 and partial cds\nTGGGTTGATTCCACACCCCCGCCCGGCACCCGCGTCCGCGCCGTGGCCATCTAC\n'],
  ['NP_414542.1', '>NP_414542.1 thr operon leader peptide\nMKRISTTITTTITITTGNGAG\n'],
  ['P0AD86', '>sp|P0AD86|LPT_ECOLI thr operon leader peptide\nMKRISTTITTTITITTGNGAG\n'],
]);
const FETCH_ACCESSIONS = Object.freeze({ nucleotide: ['NM_000001.1', 'AB123456.1', 'MN000003.2'], protein: ['NP_000001.1', 'P12345', 'WP_000004.1'] });
const FETCH_MISSING = Object.freeze({ nucleotide: 'XM_999999.9', protein: 'XP_999999.9' });

function fetchRecords(fixtures: FixtureLibrary): Map<string, string> {
  const records = new Map<string, string>();
  for (const alphabet of ['nucleotide', 'protein'] as const) {
    const texts = fixtures.texts.filter((text) => text.alphabet === alphabet);
    FETCH_ACCESSIONS[alphabet].forEach((accession, i) => {
      const text = texts[i % texts.length]!.text;
      const next = text.indexOf('\n>', 1);
      const first = next < 0 ? text : text.slice(0, next + 1);
      records.set(accession, first.replace(/^>(\S*)/, `>${accession} $1`));
    });
  }
  return records;
}

/** WebKit's report of a <select>'s own inline style (see `watch`). */
const WEBKIT_SELECT_CSP =
  "Refused to apply a stylesheet because its hash, its nonce, or 'unsafe-inline' appears in neither the style-src directive nor the default-src directive of the Content Security Policy.";

/** Starts watching a page: call before it opens. */
export async function watch(page: Page, fixtures: FixtureLibrary, outDir: string): Promise<Walker> {
  const walker: Walker = {
    page,
    fixtures,
    outDir,
    model: emptyModel(),
    program: 'blastn',
    runs: 0,
    problems: [],
    notes: [],
    counts: { compared: 0, completed: 0, failed: 0, cancelled: 0, refused: 0, unmatched: 0, offered: 0, offeredLeftOut: 0 },
    pending: [],
    fetching: undefined,
    fetchRecords: fetchRecords(fixtures),
    fetchLog: [],
  };
  await page.context().route(FETCH_SOURCES, async (route) => {
    const url = new URL(route.request().url());
    const id = url.searchParams.get('id') ?? url.searchParams.get('acc') ?? decodeURIComponent(url.pathname.split('/').pop()!).replace(/\.fasta$/, '');
    walker.fetchLog.push(route.request().url());
    if (walker.fetching === undefined) walker.problems.push(`fetch-unasked: a request to ${route.request().url()} outside a Fetch`);
    else if (!walker.fetching.has(id)) walker.problems.push(`fetch-leak: a request for ${id} (${route.request().url()}); the Fetch was for ${[...walker.fetching].join(' ')}`);
    const body = walker.fetchRecords.get(id) ?? RACE.get(id);
    await route.fulfill({
      status: body === undefined ? 404 : 200,
      contentType: 'text/plain',
      headers: { 'Access-Control-Allow-Origin': '*' },
      body: body ?? 'not found',
    });
  });
  await page.addInitScript(() => {
    let visibility: DocumentVisibilityState = 'visible';
    Object.defineProperty(document, 'visibilityState', { get: () => visibility, configurable: true });
    Object.defineProperty(document, 'hidden', { get: () => visibility === 'hidden', configurable: true });
    (window as unknown as { __walkSetVisible: (visible: boolean) => void }).__walkSetVisible = (visible) => {
      visibility = visible ? 'visible' : 'hidden';
      document.dispatchEvent(new Event('visibilitychange'));
    };
  });
  const engine = page.context().browser()?.browserType().name();
  page.on('pageerror', (error) => walker.problems.push(`page-error: ${error.message}`));
  page.on('console', (message) => {
    if (message.type() !== 'error') return;
    // Playwright's WebKit (WPE, GTK) reports this for every <select> that a script makes: the select's
    // own shadow tree has inline style that the page's CSP (no 'unsafe-inline') refuses. A page of
    // the site's CSP with only `document.body.append(document.createElement('select'))` gives it,
    // Chromium and Firefox do not (losat-baselines/web-qa-20261119/probe/csp8.mjs, 2026-11-19).
    // The walk's Chromium and Firefox runs still catch a style that the application itself adds,
    // and the violations below are checked in every engine.
    if (engine === 'webkit' && message.text() === WEBKIT_SELECT_CSP) return;
    // Sweep 2: the browser's own line for a source's 404 (an accession it has not), which a page cannot keep quiet.
    if (/^Failed to load resource: the server responded with a status of 404/.test(message.text()) && FETCH_SOURCES.test(message.location().url)) return;
    walker.problems.push(`console-error: ${message.text()}`);
  });
  await page.addInitScript(() => {
    const seen: string[] = [];
    (window as unknown as { __walkCsp: string[] }).__walkCsp = seen;
    document.addEventListener('securitypolicyviolation', (event) =>
      seen.push(`${event.effectiveDirective} ${event.blockedURI} ${event.sourceFile}:${event.lineNumber}:${event.columnNumber}`),
    );
  });
  page.on('crash', () => walker.problems.push('crash: the page crashed'));
  page.on('dialog', (dialog) => {
    if (dialog.type() === 'beforeunload') {
      void dialog.accept();
      return;
    }
    walker.problems.push(`dialog: ${dialog.type()} ${dialog.message()}`);
    void dialog.dismiss();
  });
  // The context's requests: those of the page's workers (Data, Engine) as well as the page's own.
  page.context().on('request', (request) => {
    const url = new URL(request.url());
    if (url.protocol !== 'http:' && url.protocol !== 'https:') return;
    const own = new URL(page.url() === 'about:blank' ? request.url() : page.url()).origin;
    if (url.origin !== own && !(FETCH_SOURCES.test(request.url()) && walker.fetching !== undefined)) walker.problems.push(`other-origin: a request to ${request.url()}`);
  });
  return walker;
}

/**
 * Opens the application, reads its mode, and pastes a query and a subject of that mode, so that a
 * walk's first runs search (its steps change them).
 */
export async function open(walker: Walker): Promise<void> {
  await navigate(walker.page, '/');
  await start(walker);
}

/** The start of a walk and of the page after a reload: the mode's query and subject pasted. */
async function start(walker: Walker): Promise<void> {
  const { page, fixtures } = walker;
  await described(page);
  walker.model = emptyModel();
  walker.program = await checkedProgram(page);
  walker.runs = 0;
  for (const role of ROLES) {
    const text = pickFor(fixtures.texts, [], alphabetOf(walker.program, role), 0, role === 'query' ? 0 : 0.99).text;
    await page.getByTestId(`${role}-input`).fill(text);
    walker.model = withPaste(walker.model, role, text);
    await expect.poll(async () => (await sourceCards(page, role)).length, { timeout: SETTLE_TIMEOUT }).toBe(1);
  }
  await settle(page);
}

async function checkedProgram(page: Page): Promise<string> {
  for (const id of PROGRAMS) {
    if (await page.getByTestId(`program-${id}`).isChecked()) {
      if (id === 'blastp') {
        const psiblast = page.getByTestId('param-task-psiblast');
        if ((await psiblast.count()) > 0 && (await psiblast.isChecked())) return 'psiblast';
      }
      return id;
    }
  }
  throw new StepFailure('model', 'no mode is chosen');
}

// --- waits ----------------------------------------------------------------------------------

async function tabShown(page: Page, tab: 'search' | 'results'): Promise<boolean> {
  return (await page.getByTestId(`tab-${tab}`).getAttribute('aria-selected')) === 'true';
}

async function showTab(page: Page, tab: 'search' | 'results'): Promise<void> {
  if (!(await tabShown(page, tab))) await page.getByTestId(`tab-${tab}`).click();
  await expect(page.getByTestId(`tab-${tab}`)).toHaveAttribute('aria-selected', 'true');
}

/** The form's state once nothing in it is still being read or checked. */
async function settle(page: Page): Promise<void> {
  try {
    await expect
      .poll(
        () =>
          page.evaluate(() => {
            const busy: string[] = [];
            const panel = document.querySelector('[data-testid="search-panel"]');
            const describe = panel?.getAttribute('data-describe');
            if (describe === 'loading') busy.push('describe');
            for (const element of document.querySelectorAll('[data-testid][data-status]')) {
              const id = element.getAttribute('data-testid') ?? '';
              if (/^(query|subject)-source-\d+$/.test(id) && element.getAttribute('data-status') === 'indexing') busy.push(id);
            }
            for (const element of document.querySelectorAll('[data-check="pending"]')) busy.push(element.getAttribute('data-testid') ?? 'check');
            if (document.querySelector('[data-testid="argv-validation"]')?.getAttribute('data-state') === 'checking') busy.push('validation');
            return busy.join(' ');
          }),
        { timeout: SETTLE_TIMEOUT },
      )
      .toBe('');
  } catch {
    throw new StepFailure('stuck', 'the form was still reading or checking after 30 s');
  }
}

/**
 * The form's state once it has checked the latest edit: the form checks the words, and asks the engine what they print, 300 ms
 * after the last edit (draft.ts `debounce`), and until then the line under Additional options and Run LOSAT show the check of
 * the words before (Run LOSAT checks again when it is pressed). A step that reads that check waits past the pause.
 */
async function formChecked(page: Page): Promise<void> {
  await page.waitForTimeout(FORM_PAUSE_MS);
  await settle(page);
}

/** The sources of a role that the page shows, in order, with their status. */
async function sourceCards(page: Page, role: Role): Promise<Array<{ status: string; check: string | null }>> {
  return page.evaluate((role) => {
    const cards: Array<{ index: number; status: string; check: string | null }> = [];
    for (const element of document.querySelectorAll(`[data-testid^="${role}-source-"][data-status]`)) {
      const match = new RegExp(`^${role}-source-(\\d+)$`).exec(element.getAttribute('data-testid') ?? '');
      if (match === null) continue;
      const check = element.querySelector(`[data-testid="${role}-source-${match[1]}-check"]`);
      cards.push({ index: Number(match[1]), status: element.getAttribute('data-status') ?? '', check: check?.getAttribute('data-check') ?? null });
    }
    return cards.sort((a, b) => a.index - b.index).map(({ status, check }) => ({ status, check }));
  }, role);
}

async function openParameters(page: Page): Promise<void> {
  const toggle = page.getByTestId('algorithm-parameters-toggle');
  if ((await toggle.getAttribute('aria-expanded')) !== 'true') await toggle.click();
  await expect(page.getByTestId('parameter-form')).toBeVisible();
}

// --- the checks after every step ------------------------------------------------------------

/** What must hold after every step; throws a StepFailure naming the first broken rule. */
export async function check(walker: Walker): Promise<void> {
  const { page } = walker;
  const problems = walker.problems.splice(0);
  if (problems.length > 0) throw new StepFailure(problems[0]!.split(':', 1)[0]!, problems.join('\n'));
  // The page's CSP refused nothing, but WebKit's own style of a <select> (see `watch`).
  const engine = page.context().browser()?.browserType().name();
  const refused = (await page.evaluate(() => (window as unknown as { __walkCsp?: string[] }).__walkCsp?.splice(0) ?? [])).filter(
    (line) => !(engine === 'webkit' && line.startsWith('style-src-attr inline ')),
  );
  if (refused.length > 0) throw new StepFailure('csp', `the page's CSP refused: ${refused.join('; ')}`);
  const xss = await page.evaluate(() => (window as unknown as { __walkXss?: number }).__walkXss);
  if (xss !== undefined) throw new StepFailure('xss', `a script of the inputs ran (${xss} times)`);
  const overflow = await page.evaluate(() => ({ scroll: document.documentElement.scrollWidth, client: document.documentElement.clientWidth }));
  if (overflow.scroll > overflow.client + 1) {
    // The elements that reach past the window (and that no box of theirs scrolls or clips), for the report.
    const wide = await page.evaluate(() => {
      const vw = document.documentElement.clientWidth;
      const out: string[] = [];
      for (const el of document.querySelectorAll('body *')) {
        const r = el.getBoundingClientRect();
        if (r.width === 0 || r.right <= vw + 0.5) continue;
        let clipped = false;
        for (let a = el.parentElement; a !== null && a !== document.body; a = a.parentElement) {
          if (/(auto|scroll|hidden|clip)/.test(getComputedStyle(a).overflowX)) clipped = true;
        }
        if (!clipped) out.push(`${el.tagName.toLowerCase()}[${el.getAttribute('data-testid') ?? ''}.${String(el.className).slice(0, 40)}] ${Math.round(r.left)}..${Math.round(r.right)} "${(el.textContent ?? '').trim().slice(0, 40)}"`);
      }
      return out.slice(-12);
    });
    throw new StepFailure('overflow', `the page is ${overflow.scroll} px wide in a window of ${overflow.client} px; past the window: ${wide.join(' | ')}`);
  }
  // axe's rules hold in the page as the step left it, once the colours of a tab just chosen have
  // ended their transition (as announce.spec.ts checks the pages it touches). The FakeEngine's
  // banner is outside the page's landmarks.
  // A transition that another change cancels never finishes (its promise rejects): 2 s at most.
  await page.evaluate(() =>
    Promise.race([
      Promise.allSettled(document.getAnimations().filter((animation) => animation instanceof CSSTransition).map((animation) => animation.finished)),
      new Promise((resolve) => setTimeout(resolve, 2000)),
    ]),
  );
  const violations = await axeViolations(page, ['body'], ['[data-testid="fake-engine-banner"]']);
  if (violations.length > 0) {
    throw new StepFailure(
      `axe:${violations.map((violation) => violation.id).join(',')}`,
      `axe: ${violations.map((violation) => `${violation.id} (${violation.impact}) at ${violation.targets.slice(0, 3).join(', ')}`).join('; ')}`,
    );
  }
  // The form shows the walk's mode and inputs (the search panel stays mounted under the results).
  const program = await checkedProgram(page);
  if (program !== walker.program) throw new StepFailure('model', `the form shows mode ${program}; the walk chose ${walker.program}`);
  for (const role of ROLES) {
    const cards = await sourceCards(page, role);
    const want = walker.model[role].sources.length;
    if (cards.length !== want) throw new StepFailure('model', `the ${role} has ${cards.length} inputs; the walk gave ${want}`);
  }
}

// --- the steps ------------------------------------------------------------------------------

type StepBody = (walker: Walker, draws: Draws) => Promise<string>;

const mode: StepBody = async (walker, draws) => {
  const { page } = walker;
  await showTab(page, 'search');
  const id = draws.pick(PROGRAMS);
  await page.getByTestId(`program-${id}`).check();
  await described(page);
  await settle(page);
  walker.program = await checkedProgram(page);
  return walker.program;
};

const task: StepBody = async (walker, draws) => {
  const { page } = walker;
  await showTab(page, 'search');
  await settle(page);
  const radios = page.locator('[data-testid="program-selection"] input[type="radio"]');
  const count = await radios.count();
  if (count === 0) return 'no task';
  const radio = radios.nth(draws.index(count));
  const id = (await radio.getAttribute('data-testid')) ?? '';
  await radio.check();
  await described(page);
  await settle(page);
  walker.program = await checkedProgram(page);
  return id;
};

/** Values typed into a field: valid ones mostly, and some that the engine refuses. */
const VALUES: Readonly<Record<string, readonly string[]>> = Object.freeze({
  numeric: ['0', '1', '2', '3', '5', '7', '11', '28', '100', '-1', 'abc', ''],
  decimal: ['10', '1', '0.001', '1e-5', '1e-30', '0', '2.5', '-2', 'abc', ''],
  text: ['', 'yes', 'no', '1', 'abc', '20 64 1', '12 2.2 2.5', 'm L; R -d rodents.lib'],
});

function valueFor(inputMode: string | null, draws: Draws): string {
  return draws.pick(VALUES[inputMode ?? 'text'] ?? VALUES['text']!);
}

const field: StepBody = async (walker, draws) => {
  const { page } = walker;
  await showTab(page, 'search');
  await settle(page);
  await openParameters(page);
  // Every field of the form that the page shows, but the task (its own step) and the files of
  // WindowMasker (which ask for a download). A row of two fields is one by its select; without one
  // (its pair is outside NCBI's lists: ParameterPair) its two fields are the fields.
  const ids = await page.evaluate(() =>
    [...document.querySelectorAll('[data-testid="search-panel"] [data-testid$="-field"]')]
      .filter((element) => (element as HTMLElement).offsetParent !== null)
      .filter((element) => element.getAttribute('data-kind') !== 'file' && element.getAttribute('data-testid') !== 'param-task-field')
      .map((element) => ({ id: element.getAttribute('data-testid')!.replace(/-field$/, ''), kind: element.getAttribute('data-kind') ?? '' }))
      .filter(({ id }) => document.querySelector(`[data-testid="${id}"]`) !== null),
  );
  if (ids.length === 0) return 'no field';
  const { id, kind } = draws.pick(ids);
  const note = await setField(page, id, kind, draws);
  await settle(page);
  return note;
};

/** Sets one field as a user does: a radio, a value of its select (and what the select's "Other" shows), its checkbox, or a value typed. */
async function setField(page: Page, id: string, kind: string, draws: Draws): Promise<string> {
  const control = page.getByTestId(id);
  let note = `${id} (${kind})`;
  if (kind === 'radio') {
    const radios = control.locator('input[type="radio"]');
    const radio = radios.nth(draws.index(await radios.count()));
    note += ` = ${await radio.getAttribute('value')}`;
    await radio.check();
  } else if ((await control.evaluate((element) => element.tagName)) === 'SELECT') {
    const options = await control.locator('option').evaluateAll((list) => list.map((option) => (option as HTMLOptionElement).value));
    const value = draws.pick(options);
    await control.selectOption(value);
    note += ` = ${value}`;
    if (value === 'other') note += await fillOther(page, id, draws);
  } else if ((await control.getAttribute('type')) === 'checkbox') {
    await control.click();
    note += ` ${(await control.isChecked()) ? 'on' : 'off'}`;
    const value = page.getByTestId(`${id}-value`);
    if (kind === 'filter' && (await value.count()) > 0 && draws.next() < 0.5) {
      const typed = valueFor('text', draws);
      await value.fill(typed);
      note += ` ${JSON.stringify(typed)}`;
    }
  } else {
    const typed = valueFor(await control.getAttribute('inputmode'), draws);
    await control.fill(typed);
    note += ` = ${JSON.stringify(typed)}`;
  }
  return note;
}

/**
 * Fills what a select's "Other" shows in its row: the field's own text box (ParameterField, `<id>-other`), or the two
 * fields of a row with NCBI's select of their pairs (ParameterPair: Gap Costs shows the fields of -gapopen and
 * -gapextend, Match/Mismatch Scores those of -reward and -penalty), each set as the field it is. The walk expected a
 * text box of its own for every select and waited for `param-gapcosts-other` (line WQA's sweep 2, W-1, 2026-11-20). A
 * field that is gone when its turn comes (a row of two goes back to its select once both values are emptied) is left.
 */
async function fillOther(page: Page, id: string, draws: Draws): Promise<string> {
  const own = page.getByTestId(`${id}-other`);
  const fields = page.getByTestId(`${id}-field`).locator('[data-testid$="-field"]');
  await expect(own.or(fields).first()).toBeVisible({ timeout: SETTLE_TIMEOUT });
  if ((await own.count()) > 0) {
    const typed = valueFor(await own.getAttribute('inputmode'), draws);
    await own.fill(typed);
    return ` ${JSON.stringify(typed)}`;
  }
  const shown = await fields.evaluateAll((list) =>
    list.map((element) => ({ id: element.getAttribute('data-testid')!.replace(/-field$/, ''), kind: element.getAttribute('data-kind') ?? '' })),
  );
  const notes: string[] = [];
  for (const { id: inner, kind } of shown) notes.push((await page.getByTestId(inner).isVisible()) ? await setField(page, inner, kind, draws) : `${inner} gone`);
  return `: ${notes.join(', ')}`;
}

/** Additional options: options of the CLI that the form has no field for, a few it has, and words it refuses. */
const EXTRAS = Object.freeze([
  '',
  '-max_hsps 1',
  '-max_hsps 2 -culling_limit 1',
  '-outfmt "6 qseqid sseqid pident length evalue bitscore"',
  '-outfmt 10',
  '-outfmt \'7 std qlen slen\'',
  '-qcov_hsp_perc 50',
  '-num_descriptions 5 -num_alignments 3',
  '-subject_besthit',
  '-parse_deflines',
  '-evalue 1e-3',
  '-not_an_option',
  '-max_target_seqs',
  '"unclosed',
  // Sweep 3: options that reached the Web after sweep 2 (each runs in some modes and is refused in others).
  '-best_hit_overhang 0.1 -best_hit_score_edge 0.1',
  '-best_hit_overhang 0.2',
  '-best_hit_score_edge 0.05 -culling_limit 2',
  '-best_hit_overhang 0.6',
  '-best_hit_overhang abc',
  '-use_sw_tback',
  '-max_intron_length 500',
  '-max_intron_length 0',
  '-sum_stats true',
  '-sum_stats false',
  '-strand plus',
  '-strand minus',
  '-task rmblastn',
  '-reward 0 -penalty 0',
  '-ungapped',
  '-xdrop_ungap 10 -xdrop_gap 20',
  '-xdrop_gap_final 30',
  '-db nr',
  '-seqidlist ids.txt',
  '-taxids 9606',
  '-filtering_db x',
  '-db_hard_mask 1',
  '-save_search_strategy ss.txt',
  '-no_greedy',
  '-comp_based_stats 2',
  '-use_sw_tback -best_hit_overhang 0.1',
]);

const extra: StepBody = async (walker, draws) => {
  const { page } = walker;
  await showTab(page, 'search');
  await settle(page);
  await openParameters(page);
  const text = draws.pick(EXTRAS);
  await page.getByTestId('param-extra').fill(text);
  await settle(page);
  return JSON.stringify(text);
};

const restore: StepBody = async (walker) => {
  const { page } = walker;
  await showTab(page, 'search');
  await settle(page);
  await openParameters(page);
  await page.getByTestId('restore-defaults').click();
  await settle(page);
  return '';
};

const TITLES = Object.freeze(['', 'walk', 'walk <b>bold</b> & "quotes"', `<img src=x onerror="window.__walkXss=1">`, 'タイトル', 'x'.repeat(300)]);

const title: StepBody = async (walker, draws) => {
  const { page } = walker;
  await showTab(page, 'search');
  const text = draws.pick(TITLES);
  await page.getByTestId('job-title').fill(text);
  return JSON.stringify(text.length > 40 ? `${text.slice(0, 40)}…` : text);
};

const threads: StepBody = async (walker, draws) => {
  const { page } = walker;
  await showTab(page, 'search');
  await openParameters(page);
  const select = page.getByTestId('threads');
  const options = await select.locator('option').evaluateAll((list) => list.map((option) => (option as HTMLOptionElement).value));
  const value = draws.pick(options);
  await select.selectOption(value);
  return value;
};

const paste: StepBody = async (walker, draws) => {
  const { page, fixtures } = walker;
  await showTab(page, 'search');
  const role = draws.pick(ROLES);
  const kind = draws.next();
  const which = draws.next();
  // Sometimes the box is emptied.
  const text = draws.next() < 0.1 ? '' : pickFor(fixtures.texts, fixtures.odd, alphabetOf(walker.program, role), kind, which).text;
  await page.getByTestId(`${role}-input`).fill(text);
  walker.model = withPaste(walker.model, role, text);
  // The text is read after a pause: wait until its source is there (or gone) and read.
  await expect
    .poll(async () => (await sourceCards(page, role)).length, { timeout: SETTLE_TIMEOUT })
    .toBe(walker.model[role].sources.length);
  await settle(page);
  return `${role} ${text === '' ? 'emptied' : JSON.stringify(text.split('\n', 1)[0]!.slice(0, 50))}`;
};

const openFiles: StepBody = async (walker, draws) => {
  const { page, fixtures } = walker;
  await showTab(page, 'search');
  const role = draws.pick(ROLES);
  const alphabet = alphabetOf(walker.program, role);
  const count = draws.next() < 0.7 ? 1 : 2;
  const files = [];
  for (let i = 0; i < count; i++) files.push(pickFor(fixtures.files, [], alphabet, draws.next(), draws.next()));
  await page.getByTestId(`${role}-files`).setInputFiles(files.map((file) => ({ name: file.name, mimeType: 'text/plain', buffer: Buffer.from(file.text) })));
  walker.model = withFiles(
    walker.model,
    role,
    files.map((file) => ({ name: file.name, bytes: new TextEncoder().encode(file.text) })),
  );
  await expect
    .poll(async () => (await sourceCards(page, role)).length, { timeout: SETTLE_TIMEOUT })
    .toBe(walker.model[role].sources.length);
  await settle(page);
  return `${role} ${files.map((file) => JSON.stringify(file.name)).join(' ')}`;
};

const remove: StepBody = async (walker, draws) => {
  const { page } = walker;
  await showTab(page, 'search');
  await settle(page);
  const role = draws.pick(ROLES);
  const count = walker.model[role].sources.length;
  if (count === 0) return `${role}: no input`;
  const index = draws.index(count);
  await page.getByTestId(`${role}-source-${index}-remove`).click();
  walker.model = withoutSource(walker.model, role, index);
  // A removed pasted text empties the box.
  await settle(page);
  return `${role} input ${index}`;
};

const records: StepBody = async (walker, draws) => {
  const { page } = walker;
  await showTab(page, 'search');
  await settle(page);
  const role = draws.pick(ROLES);
  const cards = await sourceCards(page, role);
  const ready = cards.flatMap((card, index) => (card.status === 'ready' ? [index] : []));
  if (ready.length === 0) return `${role}: no input read`;
  const index = draws.pick(ready);
  const details = page.getByTestId(`${role}-source-${index}`).locator('details.records');
  if ((await details.count()) === 0) return `${role} input ${index}: no record list`;
  await details.evaluate((element) => ((element as HTMLDetailsElement).open = true));
  const boxes = page.locator(`[data-testid^="${role}-source-${index}-record-"]`);
  const shown = await boxes.count();
  if (shown === 0) return `${role} input ${index}: no record shown`;
  const box = boxes.nth(draws.index(shown));
  const record = Number(/-record-(\d+)$/.exec((await box.getAttribute('data-testid')) ?? '')?.[1]);
  const wasIncluded = await box.isChecked();
  await box.click();
  walker.model = withIncluded(walker.model, role, index, record, !wasIncluded);
  await settle(page);
  return `${role} input ${index} record ${record} ${wasIncluded ? 'left out' : 'included'}`;
};

const combine: StepBody = async (walker, draws) => {
  const { page, fixtures } = walker;
  await showTab(page, 'search');
  await settle(page);
  const role = draws.pick(ROLES);
  let note = '';
  if ((await page.getByTestId(`${role}-mode`).count()) === 0) {
    // Two inputs read: open files of the role's alphabet.
    const read = (await sourceCards(page, role)).filter((card) => card.status === 'ready').length;
    const files = Array.from({ length: Math.max(1, 2 - read) }, () => pickFor(fixtures.files, [], alphabetOf(walker.program, role), 0, draws.next()));
    await page.getByTestId(`${role}-files`).setInputFiles(files.map((file) => ({ name: file.name, mimeType: 'text/plain', buffer: Buffer.from(file.text) })));
    walker.model = withFiles(
      walker.model,
      role,
      files.map((file) => ({ name: file.name, bytes: new TextEncoder().encode(file.text) })),
    );
    await expect.poll(async () => (await sourceCards(page, role)).length, { timeout: SETTLE_TIMEOUT }).toBe(walker.model[role].sources.length);
    await settle(page);
    note = `opened ${files.map((file) => JSON.stringify(file.name)).join(' ')}, `;
    if ((await page.getByTestId(`${role}-mode`).count()) === 0) return `${note}${role}: fewer than two inputs read`;
  }
  const next = walker.model[role].mode === 'combined' ? 'separate' : 'combined';
  await page.getByTestId(`${role}-mode-${next}`).check();
  walker.model = withMode(walker.model, role, next);
  await settle(page);
  return `${note}${role} ${next}`;
};

const region: StepBody = async (walker, draws) => {
  const { page } = walker;
  await showTab(page, 'search');
  await settle(page);
  const role = draws.pick(ROLES);
  const picker = page.getByTestId(`${role}-region`);
  if ((await picker.count()) === 0) return `${role}: no single record`;
  const length = Number(((await picker.locator('.region-scale span').last().textContent()) ?? '').replace(/[^0-9]/g, ''));
  const action = draws.next();
  if (action < 0.15 && (await page.getByTestId(`${role}-region-clear`).count()) > 0) {
    await page.getByTestId(`${role}-region-clear`).click();
    await settle(page);
    return `${role} cleared`;
  }
  // Mostly a range in the record; sometimes one past its end or the wrong way round.
  let start = 1 + Math.floor(draws.next() * Math.max(1, length - 1));
  let stop = start + Math.floor(draws.next() * (length - start + 1));
  const odd = draws.next();
  if (odd < 0.1) stop = length + 5;
  else if (odd < 0.2) [start, stop] = [stop, start];
  await page.getByTestId(`${role}-region-start`).fill(String(start));
  await page.getByTestId(`${role}-region-stop`).fill(String(stop));
  await settle(page);
  return `${role} ${start}-${stop} of ${length}`;
};

// --- runs -----------------------------------------------------------------------------------

/** What a run must have used, fixed when Run LOSAT is pressed. */
interface Submitted {
  readonly inputs: Readonly<Record<Role, readonly ExpectedInput[]>>;
  /** The flags of each field marked changed (♦): a field of two options (scores, gap costs) has two. */
  readonly changed: ReadonlyArray<readonly string[]>;
  /** The flags of Additional options' words. */
  readonly extraFlags: readonly string[];
  /** The value that a changed field of one option shows in its text box or select (its "other" box). */
  readonly values: ReadonlyMap<string, string>;
  /** The runs that the inputs make: one per input of each role searched apart. */
  readonly expectedRuns: number;
  /** Sweep 4: the mode the runs were started in (a run verified after a later mode change keeps its own). */
  readonly program?: string;
}

async function submitted(walker: Walker): Promise<Submitted> {
  const { page } = walker;
  await openParameters(page);
  const fields = await page.evaluate(() =>
    [...document.querySelectorAll('[data-testid="search-panel"] .changed[data-testid$="-field"]')].map((field) => {
      const flags = [...field.querySelectorAll('.flag')].flatMap((element) => (element.textContent ?? '').split(/\s+/).filter((word) => word.startsWith('-')));
      const id = (field.getAttribute('data-testid') ?? '').replace(/-field$/, '');
      const control = document.querySelector(`[data-testid="${id}"]`);
      let value: string | undefined;
      if (control instanceof HTMLSelectElement) {
        value = control.value === 'other' ? (document.querySelector<HTMLInputElement>(`[data-testid="${id}-other"]`)?.value ?? undefined) : control.value;
      } else if (control instanceof HTMLInputElement && (control.type === 'text' || control.type === 'number')) {
        value = control.value;
      }
      return { flags, value };
    }),
  );
  // A field with no option of its own (Job Title, Additional options) is no flag of the argv.
  const changed = fields.map((field) => field.flags).filter((flags) => flags.length > 0);
  const values = new Map(fields.flatMap((field) => (field.flags.length === 1 && field.value !== undefined ? [[field.flags[0]!, field.value.trim()] as const] : [])));
  const extraText = await page.getByTestId('param-extra').inputValue();
  let extraFlags: string[] = [];
  try {
    extraFlags = parseOptions(extraText).filter((word) => word.startsWith('-') && !/^-\d/.test(word)).map((word) => word.split('=', 1)[0]!);
  } catch {
    extraFlags = [];
  }
  const inputs = {} as Record<Role, readonly ExpectedInput[]>;
  for (const role of ROLES) {
    const cards = await sourceCards(page, role);
    const ready = cards.flatMap((card, index) => (card.status === 'ready' ? [index] : []));
    inputs[role] = expectedInputs(walker.model[role], ready);
  }
  const expectedRuns = ROLES.reduce((product, role) => product * Math.max(1, inputs[role].length), 1);
  return { inputs, changed, extraFlags, values, expectedRuns, program: walker.program };
}

/** The words of Additional options as a POSIX shell reads them (single and double quotes). */
function parseOptions(text: string): string[] {
  const words: string[] = [];
  let word: string | undefined;
  for (let i = 0; i < text.length; i++) {
    const c = text[i]!;
    if (/\s/.test(c)) {
      if (word !== undefined) words.push(word);
      word = undefined;
    } else if (c === "'" || c === '"') {
      const end = text.indexOf(c, i + 1);
      if (end < 0) throw new Error('unclosed quote');
      word = (word ?? '') + text.slice(i + 1, end);
      i = end;
    } else word = (word ?? '') + c;
  }
  if (word !== undefined) words.push(word);
  return words;
}

/**
 * Presses Run LOSAT: the runs it starts (their numbers), or none with the reason the page gives.
 * A press that starts nothing must say why.
 */
async function pressRun(walker: Walker, before: Submitted, allowNoInput = false): Promise<{ runs: number[]; refused?: string }> {
  const { page } = walker;
  await showTab(page, 'search');
  const label = (await page.getByTestId('run-losat').textContent()) ?? '';
  const count = Number(/\((\d+) runs\)/.exec(label)?.[1] ?? '1');
  if (count !== before.expectedRuns) {
    throw new StepFailure('run-count', `Run LOSAT says ${count} runs ("${label.trim()}"); the inputs the walk gave make ${before.expectedRuns}`);
  }
  await page.getByTestId('run-losat').click();
  const outcome = await expect
    .poll(
      async () => {
        if (await tabShown(page, 'results')) return 'started';
        const message = page.getByTestId('search-message');
        if ((await message.count()) > 0 && (await message.isVisible())) return 'refused';
        return 'waiting';
      },
      { timeout: 15_000 },
    )
    .not.toBe('waiting')
    .then(
      () => undefined,
      () => 'none',
    );
  if (outcome === 'none' && !(await tabShown(page, 'results'))) {
    const message = page.getByTestId('search-message');
    if ((await message.count()) === 0) throw new StepFailure('silent-refusal', 'Run LOSAT started no run and said nothing');
  }
  if (await tabShown(page, 'results')) {
    for (const role of ROLES) {
      if (!allowNoInput && before.inputs[role].every((input) => input.bytes.length === 0)) {
        throw new StepFailure('run-without-input', `Run LOSAT started a search, but the walk gave the ${role} no record to search`);
      }
    }
    const runs = Array.from({ length: count }, (_, i) => walker.runs + 1 + i);
    walker.runs += count;
    return { runs };
  }
  const refused = ((await page.getByTestId('search-message').textContent()) ?? '').trim();
  if (refused === '') throw new StepFailure('silent-refusal', 'Run LOSAT started no run and its message is empty');
  judgeRefusal(walker, refused);
  walker.counts.refused += 1;
  return { runs: [], refused };
}

/** A refusal whose reason the walk knows the truth of must agree with the inputs that it gave. */
function judgeRefusal(walker: Walker, message: string): void {
  for (const role of ROLES) {
    const title = role === 'query' ? 'query' : 'subject';
    const sources = walker.model[role].sources;
    if (message.startsWith(`Add the ${title} sequences`) && sources.length > 0) {
      throw new StepFailure('refusal-wrong', `Run LOSAT asked for the ${role} ("${message}"), but the walk gave it ${sources.length} inputs`);
    }
    if (message === `Every ${title} record is excluded.`) {
      const left = sources.filter((source) => source.excluded.size === 0);
      if (left.length > 0) {
        throw new StepFailure('refusal-wrong', `Run LOSAT said every ${role} record is excluded, but the walk left out none of ${left.map((source) => source.name).join(', ')}`);
      }
    }
  }
}

async function runStatus(page: Page, run: number, timeout = RUN_TIMEOUT): Promise<string> {
  await showTab(page, 'results');
  const option = page.getByTestId(`run-${run}-option`);
  try {
    await expect(option).toHaveAttribute('data-status', /^(completed|cancelled|failed)$/, { timeout });
  } catch {
    throw new StepFailure('run-hang', `run ${run} did not end in ${timeout / 1000} s (${await option.getAttribute('data-status')})`);
  }
  return (await option.getAttribute('data-status'))!;
}

async function pickRun(page: Page, run: number): Promise<void> {
  await showTab(page, 'results');
  const value = await page.getByTestId(`run-${run}-option`).getAttribute('value');
  await page.getByTestId('results-run').selectOption(value!);
}

/** What the run's details show: its inputs (name), its argv's option names, and the command line of each output. */
async function runDetails(page: Page, run: number): Promise<{ inputs: Record<Role, string>; options: string[]; commands: Map<string, string[]> }> {
  await pickRun(page, run);
  await expect(page.getByTestId('results-hits')).toHaveAttribute('data-run', String(run), { timeout: SETTLE_TIMEOUT });
  await page.getByTestId('results-view-details').click();
  const inputs = {} as Record<Role, string>;
  for (const role of ROLES) inputs[role] = ((await page.getByTestId(`run-input-${role}`).textContent()) ?? '').trim();
  const options = await page.getByTestId('run-argv').locator('.option-name').allTextContents();
  const detailsCommands = new Map<string, string[]>();
  for (const format of [...FORMATS.map(String), 'custom']) {
    const command = page.getByTestId(`run-command-${format}`);
    if ((await command.count()) > 0) detailsCommands.set(format, parseShellWords(((await command.textContent()) ?? '').trim()));
  }
  const commands = new Map<string, string[]>();
  await page.getByTestId('results-view-outputs').click();
  for (const format of [...FORMATS.map(String), 'custom']) {
    const tab = page.getByTestId(`format-${format}`);
    if ((await tab.count()) === 0) continue;
    await tab.click();
    await expect(tab).toHaveAttribute('aria-selected', 'true');
    const words = parseShellWords(((await page.getByTestId('result-command').textContent()) ?? '').trim());
    commands.set(format, words);
  }
  for (const [format, words] of detailsCommands) {
    const fromOutputs = commands.get(format);
    if (fromOutputs !== undefined && words.join('\0') !== fromOutputs.join('\0')) {
      throw new StepFailure('command', `run ${run}: Run details command for ${format} differs from Outputs`);
    }
    if (fromOutputs === undefined) commands.set(format, words);
  }
  await page.getByTestId('results-view-details').click();
  return { inputs, options, commands };
}

/** The bytes of the run's own -outfmt, saved from Download All. */
async function customOutput(page: Page): Promise<Buffer | undefined> {
  await page.getByTestId('results-download-all').click();
  const item = page.getByTestId('results-download-menu').getByTestId('results-download-custom');
  if ((await item.count()) === 0) {
    await page.keyboard.press('Escape');
    return undefined;
  }
  const [download] = await Promise.all([page.waitForEvent('download'), item.click()]);
  return readFileSync((await download.path())!);
}

/**
 * The file that the page offers for a role of the run chosen (Download All: the query or subject that is a file of LOSAT's, line
 * WQA's D22), saved as the user gets it: its name and bytes. Undefined where the input is the user's file as given.
 */
async function offeredInput(page: Page, role: Role): Promise<{ name: string; bytes: Buffer } | undefined> {
  await page.getByTestId('results-download-all').click();
  const item = page.getByTestId('results-download-menu').getByTestId(`results-download-${role}`);
  if ((await item.count()) === 0) {
    await page.keyboard.press('Escape');
    return undefined;
  }
  const [download] = await Promise.all([page.waitForEvent('download'), item.click()]);
  return { name: download.suggestedFilename(), bytes: readFileSync((await download.path())!) };
}

/**
 * The walk's own account of the name that run `run` gives a file that it makes (line WQA's D22, DECISIONS 44): `losat-run<N>-<program>
 * [-<task>]-<UTC time>.<role>.fa`. The number is the run's (the walk counts its runs) and the program the one it chose; the task and
 * the time of "Run LOSAT" cannot be known beforehand, so they are read from the name that the page gives the run's outfmt 6 file
 * (which has the number and program too: they must be the walk's). Not the app's function.
 */
async function madeNameOf(walker: Walker, run: number, role: Role, program: string = walker.program): Promise<string> {
  const { page } = walker;
  await page.getByTestId('results-download-all').click();
  const [download] = await Promise.all([page.waitForEvent('download'), page.getByTestId('results-download-menu').getByTestId('results-download-6').click()]);
  const saved = download.suggestedFilename();
  const parts = /^losat-run(\d+)-([a-z]+)(?:-(.+?))?-(\d{8}T\d{6}Z)\.outfmt6\.txt$/.exec(saved);
  if (parts === null || Number(parts[1]) !== run || parts[2] !== program) {
    throw new StepFailure('output-prefix', `run ${run} of ${program}: the page names its outfmt 6 file ${saved}`);
  }
  return `losat-run${run}-${program}${parts[3] === undefined ? '' : `-${parts[3]}`}-${parts[4]}.${role}.fa`;
}

/** A file that the native CLI is given: its name, its bytes, and whether the page made it. */
interface CliFile {
  readonly name: string;
  readonly bytes: Uint8Array;
  readonly made: boolean;
}

/**
 * The file of each role that the command line names, for the native CLI, for run number `at` of the press's group (the draft makes
 * the group with the query outer and the subject inner: src/application/draft.ts `prepareAndEnqueue`). The walk's model says, from what
 * the walk gave, what the run's input is (`expectedInputs`) and whether it is made or the user's file as given. The page must offer a
 * file exactly for a made input (Download All), under the run's own name (`madeNameOf`), which is none of the user's file names (it would name other bytes) and that
 * Run details shows, holding exactly the run's own expected bytes; it must offer none for a file as given, which the CLI gets by its
 * own name. The CLI then runs the command that the page shows on the files that the page offers, as the user would. The name of a made
 * file is the run's prefix and the role (`madeNameOf`), built here from the walk's own record of the run.
 */
async function filesOf(walker: Walker, run: number, before: Submitted, at: number, shown: Record<Role, string>): Promise<Record<Role, CliFile> | undefined> {
  const subjects = Math.max(1, before.inputs.subject.length);
  const expected: Record<Role, ExpectedInput | undefined> = {
    query: before.inputs.query[Math.floor(at / subjects)],
    subject: before.inputs.subject[at % subjects],
  };
  const userNames = new Set(ROLES.flatMap((role) => walker.model[role].sources.filter((source) => source.origin === 'file').map((source) => source.name)));
  const files = {} as Record<Role, CliFile>;
  for (const role of ROLES) {
    const input = expected[role];
    if (input === undefined) throw new StepFailure('input-missing', `run ${run} (place ${at} of its group) has no ${role} among the walk's inputs`);
    const offered = await offeredInput(walker.page, role);
    if (!input.made) {
      if (offered !== undefined) throw new StepFailure('given-offered', `run ${run}: the ${role} is the user's file ${input.name}, but the page offers a file ${offered.name} for it`);
      if (!shown[role].startsWith(`${input.name}: `)) {
        throw new StepFailure('input-unmatched', `run ${run}: the ${role} the walk gave is the file ${input.name}; Run details say "${shown[role]}"`);
      }
      files[role] = { name: input.name!, bytes: input.bytes, made: false };
      continue;
    }
    if (offered === undefined) {
      throw new StepFailure('made-not-offered', `run ${run}: the ${role} is not the user's file as given (pasted, several files, or records left out), but the page offers no file for it ("${shown[role]}")`);
    }
    // The name that Run details give the input is the command line's name, and the browser saves the file under exactly that name,
    // which is the run's own prefix and the role: the same for the file of the run's other inputs of the same kind of no other run.
    const shownName = /^(.*): [\d,]+ records?, /.exec(shown[role])?.[1];
    if (shownName === undefined || shownName !== offered.name) {
      throw new StepFailure('offered-name', `run ${run}: the page offers ${offered.name} as the ${role} file, but the run's details say "${shown[role]}"`);
    }
    if (userNames.has(shownName)) {
      throw new StepFailure('offered-user-name', `run ${run}: the page offers ${shownName} as the ${role} file, a name that one of the user's files has`);
    }
    const expectedName = await madeNameOf(walker, run, role, before.program);
    if (shownName !== expectedName) {
      throw new StepFailure('offered-name', `run ${run}: the page offers ${shownName} as the ${role} file; the walk expects ${expectedName}`);
    }
    // A file with records left out is that file's own: Run details say From that file, without those records, and the count.
    if (input.from !== undefined) {
      const fromText = ((await walker.page.getByTestId(`run-input-${role}-from`).textContent().catch(() => null)) ?? '').trim();
      const { file, leftOutIds, included, total } = input.from;
      const count = (n: number): string => n.toLocaleString('en-US');
      if (
        !fromText.startsWith(`From ${file} without `) ||
        !leftOutIds.every((id) => fromText.includes(id)) ||
        !fromText.includes(`(${count(included)} of ${count(total)} records)`)
      ) {
        throw new StepFailure('offered-from', `run ${run}: the ${role} is ${file} without ${leftOutIds.join(', ')} (${included} of ${total} records); Run details say "${fromText}"`);
      }
    }
    if (Buffer.compare(Buffer.from(input.bytes), offered.bytes) !== 0) {
      throw new StepFailure('offered-bytes', `run ${run}: the ${role} file ${offered.name} that the page offers (${offered.bytes.length} bytes) is not what the walk gave this run (${input.bytes.length} bytes)`);
    }
    walker.counts.offered += 1;
    // Of those, the files with records left out (Run details says "without").
    if (((await walker.page.getByTestId(`run-input-${role}-from`).textContent().catch(() => null)) ?? '').includes(' without ')) walker.counts.offeredLeftOut += 1;
    files[role] = { name: shownName, bytes: offered.bytes, made: true };
  }
  if (!files.query.made && !files.subject.made && files.query.name === files.subject.name && Buffer.compare(Buffer.from(files.query.bytes), Buffer.from(files.subject.bytes)) !== 0) {
    // Two of the user's own files of one name with different records: the command names both by one name (the user's own naming, D21).
    walker.notes.push(`run ${run}: the user's files ${files.query.name} differ and are named alike; native check skipped`);
    walker.counts.unmatched += 1;
    return undefined;
  }
  return files;
}

/**
 * Checks a run that ended: a completed one against the native CLI and the form; a failed one must
 * be one that the native CLI refuses too. Returns its outputs (format → bytes) when it completed.
 */
async function verifyRun(walker: Walker, run: number, before: Submitted, at: number): Promise<Map<string, Buffer> | undefined> {
  const { page } = walker;
  const status = await runStatus(page, run);
  walker.counts[status as 'completed' | 'failed' | 'cancelled'] += 1;
  if (status === 'cancelled') return undefined;
  if (status === 'failed') {
    // The form checks its options and inputs with the engine before a search starts: a search that
    // it let through and that then fails is a defect (or a check the form lacks).
    await pickRun(page, run);
    const text = ((await page.getByTestId('results-status').textContent()) ?? '').trim();
    // Sweep 3 (D10, D13): the CLI reads a byte order mark as a line that is not FASTA, and a run of such an input ends with its error.
    const bom = ROLES.some((role) => before.inputs[role].some((input) => input.bytes[0] === 0xef && input.bytes[1] === 0xbb && input.bytes[2] === 0xbf));
    if (bom && /CFastaReader: Near line \d+, there's a line that doesn't look like plausible data/.test(text)) {
      walker.notes.push(`run ${run}: failed with the reader's error on an input that starts with a byte order mark (as the CLI does)`);
      return undefined;
    }
    throw new StepFailure('run-failed', `run ${run} failed: ${text}`);
  }
  const details = await runDetails(page, run);
  // The options of the argv: the changed fields, the words of Additional options and the subranges.
  // A changed field of two options needs one of them: the other may keep its default (scores
  // "1,-3": -penalty only).
  const options = new Set(details.options.filter((flag) => flag !== '-query' && flag !== '-subject'));
  const allowed = new Set([...before.changed.flat(), ...before.extraFlags, '-query_loc', '-subject_loc']);
  const unexpected = [...options].filter((flag) => !allowed.has(flag));
  const missing = before.changed.filter((flags) => !flags.some((flag) => options.has(flag))).map((flags) => flags.join('/'));
  if (unexpected.length > 0 || missing.length > 0) {
    throw new StepFailure(
      'form-argv',
      `run ${run}: the argv's options ${[...options].join(' ')} differ from the fields marked changed (${before.changed.map((flags) => flags.join('/')).join(' ')})` +
        ` and Additional options (${before.extraFlags.join(' ')}): unexpected ${unexpected.join(' ') || 'none'}, missing ${missing.join(' ') || 'none'}`,
    );
  }
  // A changed field's value, as its box or select shows it, is its option's value in the argv.
  const argv = parseShellWords(((await page.getByTestId('run-argv').textContent()) ?? '').trim());
  for (const [flag, value] of before.values) {
    const at = argv.indexOf(flag);
    if (at < 0 || argv[at + 1] !== value) {
      throw new StepFailure('form-argv-value', `run ${run}: the form shows ${flag} ${JSON.stringify(value)}; its argv has ${at < 0 ? 'no such option' : JSON.stringify(argv[at + 1])}`);
    }
  }
  const { outputs } = await storedOutputs(page, run);
  const stored = new Map<string, Buffer>(FORMATS.map((format) => [String(format), outputs[format]]));
  if (details.commands.has('custom')) {
    const custom = await customOutput(page);
    if (custom === undefined) throw new StepFailure('outputs', `run ${run}: its own -outfmt has a command but no download`);
    stored.set('custom', custom);
  }
  if (NATIVE === undefined) return stored;
  const files = await filesOf(walker, run, before, at, details.inputs);
  if (files === undefined) return stored;
  const { query, subject } = files;
  if (query.name === subject.name && Buffer.compare(Buffer.from(query.bytes), Buffer.from(subject.bytes)) !== 0) {
    throw new StepFailure('command-names', `run ${run}: the command line names ${query.name} for both inputs, which differ`);
  }
  // The CLI reads the inputs under the names the command gives, which may hold characters CI's artifact
  // upload refuses (a fixture's `<svg …>.fa`): it runs in a folder outside the test's output directory, and
  // a failed comparison copies what it read and wrote there under names the upload keeps (keepEvidence).
  // Windows holds no file of such a name: there the CLI reads it under its readableName.
  const directory = nativeFolder(`losat-walk-run-${run}-`);
  try {
    for (const file of [query, subject]) writeFileSync(join(directory, readableName(file.name)), file.bytes);
    for (const [format, words] of details.commands) {
      if (words[0] !== 'losat') throw new StepFailure('command', `run ${run}: the command of ${format} does not start with losat: ${words.join(' ')}`);
      const args = words.slice(1).map((word) => (word === query.name || word === subject.name ? readableName(word) : word));
      const cli = spawnSync(NATIVE, args, { cwd: directory, maxBuffer: 1 << 28, timeout: 60_000 });
      if (cli.status !== 0) {
        const kept = keepEvidence(walker, run, files, { [`web.${format}.out`]: stored.get(format) ?? '', [`native.${format}.stderr`]: cli.stderr ?? '' });
        throw new StepFailure(
          'native-refuses',
          `run ${run}: the run completed, but its command of outfmt ${format} fails in the CLI (${cli.status}): ${String(cli.stderr).slice(0, 400)}\n${words.join(' ')} (files in ${kept})`,
        );
      }
      const web = stored.get(format);
      const written = [query.name, subject.name].reduce<Buffer>((output, name) => withName(output, name, readableName(name)), cli.stdout);
      if (web === undefined || !web.equals(written)) {
        const kept = keepEvidence(walker, run, files, { [`web.${format}.out`]: web ?? '', [`native.${format}.out`]: written });
        throw new StepFailure(
          `native-bytes:${format}`,
          `run ${run}: the stored outfmt ${format} (${web?.length ?? 'none'} bytes) differs from the CLI's (${written.length} bytes) for ${words.join(' ')} (files in ${kept})`,
        );
      }
      walker.counts.compared += 1;
    }
  } finally {
    rmSync(directory, { recursive: true, force: true });
  }
  return stored;
}

/**
 * Keeps a failed comparison's inputs and outputs in the walk's output folder: each input under
 * uploadableName() of its own name, with names.json mapping the kept names back. Returns the folder.
 */
function keepEvidence(walker: Walker, run: number, inputs: Record<Role, CliFile>, outputs: Record<string, string | Uint8Array>): string {
  const folder = join(walker.outDir, `run-${run}-${Date.now()}`);
  mkdirSync(folder, { recursive: true });
  const names: Record<string, string> = {};
  for (const file of Object.values(inputs)) {
    const kept = uploadableName(file.name);
    writeFileSync(join(folder, kept), file.bytes);
    names[kept] = file.name;
  }
  for (const [name, bytes] of Object.entries(outputs)) writeFileSync(join(folder, name), bytes);
  writeFileSync(join(folder, 'names.json'), `${JSON.stringify(names, null, 1)}\n`);
  return folder;
}

const runOnce: StepBody = async (walker) => {
  const { page } = walker;
  await showTab(page, 'search');
  await settle(page);
  const before = await submitted(walker);
  const { runs, refused } = await pressRun(walker, before);
  if (refused !== undefined) return `refused: ${refused}`;
  const ended = [];
  for (const [at, run] of runs.entries()) {
    await verifyRun(walker, run, before, at);
    ended.push(`${run} ${await page.getByTestId(`run-${run}-option`).getAttribute('data-status')}`);
  }
  const drained = await drain(walker);
  return `runs ${ended.join(', ')}${drained}`;
};

/** Sweep 2: checks the runs that 'start' left running, as runOnce checks its own. */
export async function drain(walker: Walker): Promise<string> {
  const notes: string[] = [];
  while (walker.pending.length > 0) {
    const { runs, before } = walker.pending.shift()!;
    for (const [at, run] of runs.entries()) {
      await verifyRun(walker, run, before, at);
      notes.push(`${run} ${await walker.page.getByTestId(`run-${run}-option`).getAttribute('data-status')}`);
    }
  }
  return notes.length === 0 ? '' : `; started earlier: ${notes.join(', ')}`;
}

/** Sweep 2: Run LOSAT, and the next steps act while the runs go on. */
const startRun: StepBody = async (walker) => {
  const { page } = walker;
  await showTab(page, 'search');
  await settle(page);
  const before = await submitted(walker);
  const { runs, refused } = await pressRun(walker, before);
  if (refused !== undefined) return `refused: ${refused}`;
  walker.pending.push({ runs, before });
  // Back to the form at once, as a user who goes on editing does (half of the time).
  return `started ${runs.join(', ')}`;
};

const FILTER_VALUES = Object.freeze({
  evalue: ['1e-5', '0.001', '10', '1e-50', 'abc', '', ' 2 ', '-1'],
  bits: ['50', '0', '1000', 'abc', '', '30.5'],
  subject: ['ns1', 'fs1', 'pq', '<b>', 'zzz', '配列', '', 'S'],
});

/** Sweep 2: the results' filters and sorting, on the run shown. */
const filter: StepBody = async (walker, draws) => {
  const { page } = walker;
  await showTab(page, 'results');
  if ((await page.getByTestId('view-filters').count()) === 0) return 'no results shown';
  const action = draws.pick(['evalue', 'bits', 'subject', 'reset', 'sort', 'hits-only'] as const);
  if (action === 'reset') {
    await page.getByTestId('filter-clear').click();
    return 'reset';
  }
  if (action === 'sort') {
    const sorts = page.locator('[data-testid*="-sort-"]:visible');
    const count = await sorts.count();
    if (count === 0) return 'no sort shown';
    const button = sorts.nth(draws.index(count));
    const id = await button.getAttribute('data-testid');
    await button.click();
    return `sort ${id}`;
  }
  if (action === 'hits-only') {
    const box = page.locator('[data-testid="filter-hits-only"]');
    if ((await box.count()) === 0) return 'no hits-only box';
    await box.first().click();
    return 'hits-only toggled';
  }
  const value = draws.pick(FILTER_VALUES[action]);
  await page.getByTestId(`filter-${action}`).fill(value);
  if (draws.next() < 0.5) await page.getByTestId('filter-apply').click();
  else await page.getByTestId(`filter-${action}`).press('Enter');
  return `${action} ${JSON.stringify(value)}`;
};

/** Sweep 2: accessions typed in a box and fetched from a stubbed source. */
const fetchStep: StepBody = async (walker, draws) => {
  const { page } = walker;
  await showTab(page, 'search');
  await settle(page);
  const role = draws.pick(ROLES);
  const alphabet = alphabetOf(walker.program, role);
  // Mostly the role's alphabet; sometimes the other's, or one that no source has.
  const pool = draws.next() < 0.85 ? FETCH_ACCESSIONS[alphabet] : FETCH_ACCESSIONS[alphabet === 'nucleotide' ? 'protein' : 'nucleotide'];
  const accessions = [draws.pick(pool)];
  if (draws.next() < 0.4) accessions.push(draws.pick(pool));
  if (draws.next() < 0.15) accessions.push(FETCH_MISSING[alphabet]);
  const text = accessions.join(draws.next() < 0.5 ? '\n' : '\n\n') + (draws.next() < 0.5 ? '\n' : '');
  await page.getByTestId(`${role}-input`).fill(text);
  walker.model = withPaste(walker.model, role, '');
  await expect(page.getByTestId(`${role}-fetch-row`).or(page.getByTestId(`${role}-fetch-groups`)).first()).toBeVisible({ timeout: SETTLE_TIMEOUT });
  const choose = page.getByTestId(`${role}-fetch-source`);
  let source = 'groups';
  if ((await choose.count()) > 0) {
    const options = await choose.locator('option').evaluateAll((list) => list.map((option) => (option as HTMLOptionElement).value));
    source = draws.pick(options);
    await choose.selectOption(source);
  }
  walker.fetching = new Set([...accessions.map((a) => a.toUpperCase()), ...RACE.keys()]);
  try {
    const one = page.getByTestId(`${role}-fetch`);
    if ((await one.count()) > 0 && (await one.isVisible())) {
      await one.click();
    } else {
      const groups = page.locator(`[data-testid^="${role}-fetch-group-"][data-testid$="-button"]`);
      const count = await groups.count();
      for (let i = 0; i < count; i++) await groups.nth(0).click().catch(() => undefined);
    }
    // Done when the box holds FASTA, or an error is shown.
    await expect
      .poll(
        async () => {
          const value = await page.getByTestId(`${role}-input`).inputValue();
          if (value.startsWith('>')) return 'fasta';
          if ((await page.getByTestId(`${role}-fetch-error`).count()) > 0) return 'error';
          return 'waiting';
        },
        { timeout: SETTLE_TIMEOUT },
      )
      .not.toBe('waiting')
      .catch(() => {
        throw new StepFailure('fetch-stuck', `the Fetch of ${accessions.join(' ')} from ${source} did not end in 30 s`);
      });
  } finally {
    walker.fetching = undefined;
  }
  const value = await page.getByTestId(`${role}-input`).inputValue();
  const onlyAccessions = accessionLines(value) !== undefined;
  walker.model = withPaste(walker.model, role, onlyAccessions ? '' : value);
  await expect
    .poll(async () => (await sourceCards(page, role)).length, { timeout: SETTLE_TIMEOUT })
    .toBe(walker.model[role].sources.length)
    .catch(async () => {
      throw new StepFailure('fetch-model', `after the Fetch the ${role} has ${(await sourceCards(page, role)).length} inputs; the box holds ${JSON.stringify(value.slice(0, 80))}`);
    });
  await settle(page);
  const error = page.getByTestId(`${role}-fetch-error`);
  const said = (await error.count()) > 0 ? ` error ${JSON.stringify(((await error.textContent()) ?? '').trim().slice(0, 120))}` : '';
  return `${role} ${accessions.join(' ')} from ${source}: ${onlyAccessions ? 'not written' : `${value.length} bytes`}${said}`;
};

/** Sweep 2: the tab is hidden for a while and shown again (as a phone or another tab does). */
const hide: StepBody = async (walker, draws) => {
  const { page } = walker;
  const ms = draws.pick([300, 1500, 3000]);
  await page.evaluate(() => (window as unknown as { __walkSetVisible: (v: boolean) => void }).__walkSetVisible(false));
  await page.waitForTimeout(ms);
  await page.evaluate(() => (window as unknown as { __walkSetVisible: (v: boolean) => void }).__walkSetVisible(true));
  await page.waitForTimeout(300);
  const notice = page.getByTestId('resume-notice');
  let note = `${ms} ms`;
  if ((await notice.count()) > 0) {
    note += `: ${JSON.stringify(((await notice.textContent()) ?? '').trim().replace(/\s+/g, ' ').slice(0, 160))}`;
    if (draws.next() < 0.5 && (await page.getByTestId('resume-dismiss').count()) > 0) {
      await page.getByTestId('resume-dismiss').click();
      note += ' dismissed';
    }
  }
  return note;
};


// --- sweep 3 ----------------------------------------------------------------------------------

/** Sweep 3: a clean form (every field at its default, the options as given) in a mode. */
async function cleanForm(walker: Walker, programId: string, extraText: string): Promise<void> {
  const { page } = walker;
  await showTab(page, 'search');
  await settle(page);
  await page.getByTestId(`program-${programId}`).check();
  await described(page);
  // Sweep 4: Restore defaults keeps the task; BLASTP's PSI-BLAST task is another program for the walk.
  if (programId === 'blastp' && (await page.getByTestId('param-task-blastp').count()) > 0) {
    await page.getByTestId('param-task-blastp').check();
    await described(page);
  }
  walker.program = programId;
  await settle(page);
  await openParameters(page);
  await page.getByTestId('restore-defaults').click();
  await page.getByTestId('param-extra').fill(extraText);
  await settle(page);
}

/** Sweep 3: the inputs of both roles replaced by pasted texts. */
async function setInputs(walker: Walker, texts: Readonly<Record<Role, string>>): Promise<void> {
  const { page } = walker;
  for (const role of ROLES) {
    while (walker.model[role].sources.length > 0) {
      await page.getByTestId(`${role}-source-0-remove`).click();
      walker.model = withoutSource(walker.model, role, 0);
      await settle(page);
    }
    await page.getByTestId(`${role}-input`).fill(texts[role]);
    walker.model = withPaste(walker.model, role, texts[role]);
    await expect.poll(async () => (await sourceCards(page, role)).length, { timeout: SETTLE_TIMEOUT }).toBe(walker.model[role].sources.length);
  }
  await settle(page);
}

function lettersOf(alphabet: string, seed: number, length: number): string {
  let state = seed;
  let out = '';
  for (let i = 0; i < length; i++) {
    state = (Math.imul(state, 1103515245) + 12345) >>> 0;
    out += alphabet[(state >>> 16) % alphabet.length];
  }
  return out;
}

const AA = 'ACDEFGHIKLMNPQRSTVWY';

/** The native CLI on the command that the page shows for a failed run (`losat blastp -query query.fa ...`): standard output and the -out file, the error. */
function nativeFailed(walker: Walker, command: string, query: string, subject: string): { status: number | null; stdout: Buffer; file: Buffer; stderr: string; words: string[] } | undefined {
  if (NATIVE === undefined) return undefined;
  const words = parseShellWords(command);
  const directory = join(walker.outDir, `failrun-${Date.now()}`);
  mkdirSync(directory, { recursive: true });
  const names = [words[words.indexOf('-query') + 1] ?? 'query.fa', words[words.indexOf('-subject') + 1] ?? 'subject.fa'];
  writeFileSync(join(directory, names[0]!), query);
  writeFileSync(join(directory, names[1]!), subject);
  const a = spawnSync(NATIVE, words.slice(1), { cwd: directory, maxBuffer: 1 << 28, timeout: 120_000 });
  spawnSync(NATIVE, [...words.slice(1), '-out', 'out.txt'], { cwd: directory, maxBuffer: 1 << 28, timeout: 120_000 });
  let file = Buffer.alloc(0);
  try {
    file = readFileSync(join(directory, 'out.txt'));
  } catch {
    // no file
  }
  return { status: a.status, stdout: a.stdout, file, stderr: String(a.stderr), words };
}

const FAIL_OUTFMTS = Object.freeze(['', '6', '7', '6 qseqid sseqid', '0', '10']);

/** Sweep 3: a run that fails on a later query batch keeps the outputs written before the error (D10, D15); same bytes as the CLI. */
const failrun: StepBody = async (walker, draws) => {
  const { page } = walker;
  const variant = draws.pick(['empty-batch', 'reader-error'] as const);
  const outfmt = draws.pick(FAIL_OUTFMTS);
  const dir = join(REPOSITORY, 'web/adapter/tests/fixtures/failed_outputs');
  let query: string;
  let subject: string;
  let message: string;
  if (variant === 'empty-batch') {
    query = readFileSync(join(dir, 'later_batch.q.faa'), 'utf8');
    subject = readFileSync(join(dir, 'later_batch.s.faa'), 'utf8');
    message = 'Sequence contains no data';
  } else {
    // Ten records of 1100 letters fill BLASTP's first batch of 10000; the eleventh has a bad line.
    const protein = lettersOf(AA, 11, 1100);
    const copy = (i: number) => protein.slice(0, 1000 - 7 * i) + lettersOf(AA, 100 + i, 100 + 7 * i);
    query = Array.from({ length: 10 }, (_, i) => `>q${i + 1} walk\n${copy(i)}\n`).join('') + `>bad\nMKV%%%%\n>q12\n${protein.slice(0, 200)}\n`;
    subject = `>s1\n${protein.slice(0, 600)}\n`;
    message = "there's a line that doesn't look like plausible data";
  }
  await cleanForm(walker, 'blastp', outfmt === '' ? '' : outfmt.includes(' ') ? `-outfmt "${outfmt}"` : `-outfmt ${outfmt}`);
  await setInputs(walker, { query, subject });
  const before = await submitted(walker);
  const { runs, refused } = await pressRun(walker, before);
  if (refused !== undefined) return `refused: ${refused}`;
  const run = runs[0]!;
  const status = await runStatus(page, run);
  walker.counts[status as 'completed' | 'failed' | 'cancelled'] += 1;
  if (status !== 'failed') throw new StepFailure('failrun-not-failed', `run ${run} (${variant}, outfmt ${JSON.stringify(outfmt)}) ended ${status}, not failed`);
  await pickRun(page, run);
  const text = ((await page.getByTestId('results-status').textContent()) ?? '').replace(/\s+/g, ' ').trim();
  if (!text.includes(`Run ${run} failed:`) || !text.includes(message)) throw new StepFailure('failrun-message', `run ${run} says ${JSON.stringify(text)}; expected the CLI's ${JSON.stringify(message)}`);
  // The command that the page shows (when it shows outputs) is what the CLI runs; else the walk's own words.
  const commandShown = (await page.getByTestId('result-command').count()) > 0 ? ((await page.getByTestId('result-command').first().textContent()) ?? '').trim() : '';
  const command = commandShown !== '' ? commandShown : `losat blastp -query query.fa -subject subject.fa${outfmt === '' ? '' : ` -outfmt '${outfmt}'`}`;
  const cli = nativeFailed(walker, command, query, subject);
  if (cli !== undefined && !cli.stderr.includes(message)) throw new StepFailure('failrun-native-message', `the CLI says ${JSON.stringify(cli.stderr)}; the test expected ${JSON.stringify(message)} for ${command}`);
  if (cli !== undefined && !text.includes(cli.stderr.trim().replace(/^Error: /, ''))) {
    throw new StepFailure('failrun-words', `run ${run} says ${JSON.stringify(text)}; the CLI's error is ${JSON.stringify(cli.stderr)}`);
  }
  const outputs = page.getByTestId('results-failed-outputs');
  const shown = (await outputs.count()) > 0;
  const kept = cli !== undefined ? cli.stdout.length > 0 : undefined;
  if (kept === true && !shown) throw new StepFailure('failrun-outputs-lost', `run ${run} (${variant}, outfmt ${JSON.stringify(outfmt)}): the CLI writes ${cli!.stdout.length} bytes before its error; the page shows no outputs: ${JSON.stringify(text)}`);
  if (kept === false && shown) throw new StepFailure('failrun-outputs-invented', `run ${run} (${variant}): the CLI writes nothing before its error; the page shows outputs`);
  let note = `${variant} outfmt ${JSON.stringify(outfmt)}: ${JSON.stringify(text.slice(0, 100))}`;
  if (shown) {
    const output = (await outputs.getByTestId('result-output').textContent()) ?? '';
    const [download] = await Promise.all([page.waitForEvent('download'), outputs.getByTestId('export-output').click()]);
    const saved = readFileSync((await download.path())!);
    if (saved.toString('utf8') !== output) throw new StepFailure('failrun-export', `run ${run}: the exported file is not what the page shows`);
    if (cli !== undefined) {
      if (!saved.equals(cli.stdout)) {
        writeFileSync(join(walker.outDir, `failrun-web-${run}.out`), saved);
        throw new StepFailure('failrun-bytes', `run ${run} (${variant}, outfmt ${JSON.stringify(outfmt)}): the kept output (${saved.length} bytes) differs from the CLI's standard output (${cli.stdout.length} bytes)`);
      }
      if (!saved.equals(cli.file)) throw new StepFailure('failrun-bytes-out', `run ${run} (${variant}): the kept output differs from the CLI's -out file`);
      walker.counts.compared += 1;
    }
    note += ` kept ${saved.length} bytes`;
  }
  // Download All of the failed run and the run's details must not throw or offer outputs the CLI did not write.
  if ((await page.getByTestId('results-download-all').count()) > 0 && (await page.getByTestId('results-download-all').isEnabled())) {
    await page.getByTestId('results-download-all').click();
    const items = await page.getByTestId('results-download-menu').locator('[data-testid^="results-download-"]').evaluateAll((l) => l.map((e) => e.getAttribute('data-testid')));
    note += ` download-all: ${items.join(',')}`;
    await page.keyboard.press('Escape');
  }
  // The walk's next runs search again: the inputs of the mode, and no -outfmt.
  await showTab(page, 'search');
  await page.getByTestId('param-extra').fill('');
  const fit: Record<Role, string> = {
    query: pickFor(walker.fixtures.texts, [], alphabetOf(walker.program, 'query'), 0, 0).text,
    subject: pickFor(walker.fixtures.texts, [], alphabetOf(walker.program, 'subject'), 0, 0.99).text,
  };
  await setInputs(walker, fit);
  return note;
};

const PRINTED = Object.freeze(['-h', '-help', '-help-full', '--help', '-xmlhelp', '-version', '-version-full', '-version-full-xml', '-version-full-json']);

/** Sweep 3: a help or version word as the command line runs it (D14), with the text saved, in a mode (and combined with inputs or not). */
const printed: StepBody = async (walker, draws) => {
  const { page } = walker;
  const id = draws.pick(PROGRAMS);
  const word = draws.pick(PRINTED);
  const withInputs = draws.next() < 0.3;
  await cleanForm(walker, id, word);
  if (!withInputs) await setInputs(walker, { query: '', subject: '' });
  // A printed word makes one run whatever the inputs (D20, S3-2's fix in draft.ts runCount). Run LOSAT's label never shows an older
  // argv's count meanwhile (D33, S4-8), so the step presses without a wait.
  const before = { ...(await submitted(walker)), expectedRuns: 1 };
  const { runs, refused } = await pressRun(walker, before, true);
  if (refused !== undefined) {
    await showTab(page, 'search');
    await page.getByTestId('param-extra').fill('');
    await settle(page);
    return `${id} ${word}: refused: ${refused}`;
  }
  const run = runs[0]!;
  const status = await runStatus(page, run);
  walker.counts[status as 'completed' | 'failed' | 'cancelled'] += 1;
  // The runs that the page lists, against those that Run LOSAT's label promised (one: S3-2).
  const listed = await page.locator('[data-testid^="run-"][data-testid$="-option"]').count();
  if (listed !== walker.runs) {
    throw new StepFailure('run-count', `printed ${id} ${word}: Run LOSAT promised ${runs.length} run(s); the page lists ${listed} runs in all, the walk counted ${walker.runs}`);
  }
  if (status !== 'completed') {
    await pickRun(page, run);
    throw new StepFailure('printed-failed', `${id} ${word}: run ${run} ${status}: ${((await page.getByTestId('results-status').textContent()) ?? '').trim()}`);
  }
  await pickRun(page, run);
  await page.getByTestId('results-view-outputs').click();
  const tab = page.getByTestId('format-printed');
  if ((await tab.count()) === 0) throw new StepFailure('printed-no-tab', `${id} ${word}: the Outputs have no Help or Version tab`);
  const command = ((await page.getByTestId('result-command').textContent()) ?? '').trim();
  const [download] = await Promise.all([page.waitForEvent('download'), page.getByTestId('export-printed').click()]);
  const saved = readFileSync((await download.path())!);
  const name = download.suggestedFilename();
  const shown = ((await page.getByTestId('printed-output').textContent()) ?? '');
  if (shown.replace(/\s+/g, ' ').trim() !== saved.toString('utf8').replace(/\s+/g, ' ').trim()) throw new StepFailure('printed-shown', `${id} ${word}: the text shown is not the text saved`);
  if (/BLAST\+|BLAST \+/.test(saved.toString('utf8')) && !word.includes('help')) walker.notes.push(`${id} ${word}: the text says BLAST+ (check it is a BLAST+ comparison)`);
  if (NATIVE !== undefined) {
    const words = parseShellWords(command);
    const directory = join(walker.outDir, `printed-${Date.now()}`);
    mkdirSync(directory, { recursive: true });
    const cli = spawnSync(NATIVE, words.slice(1), { cwd: directory, maxBuffer: 1 << 26, timeout: 60_000 });
    if (cli.status !== 0 || !saved.equals(cli.stdout)) {
      writeFileSync(join(directory, 'web.out'), saved);
      throw new StepFailure('printed-bytes', `${id} ${word}: the saved text (${saved.length} bytes, ${name}) differs from the CLI's standard output (${cli.stdout.length} bytes, rc ${cli.status}) for ${command} (files in ${directory})`);
    }
    walker.counts.compared += 1;
  }
  // The word does not stay in Additional options: the walk's next runs search.
  await showTab(page, 'search');
  await page.getByTestId('param-extra').fill('');
  await settle(page);
  return `${id} ${word}${withInputs ? ' with inputs' : ''}: ${name}, ${saved.length} bytes`;
};

const LOGFILES = Object.freeze(['walk.log', './walk.log', 'a b.log', 'sub/dir/walk.log', 'dir/', '.', 'walk.log/', '../walk.log', "it's.log", '日本語.log', '-x.log', 'a'.repeat(260)]);

/** Sweep 3: `-logfile` with names of every shape (D11): the run must give the CLI's bytes, or the CLI's refusal. */
const logfile: StepBody = async (walker, draws) => {
  const { page } = walker;
  await showTab(page, 'search');
  await settle(page);
  await openParameters(page);
  // Only -logfile is under test: the form's other fields and options (which the walk may have made invalid) go back to their defaults.
  await page.getByTestId('restore-defaults').click();
  await settle(page);
  const name = draws.pick(LOGFILES);
  const quoted = /[\s']/.test(name) ? (name.includes("'") ? `"${name}"` : `'${name}'`) : name;
  await page.getByTestId('param-extra').fill(`-logfile ${quoted}`);
  await formChecked(page);
  const validation = ((await page.getByTestId('argv-validation').textContent()) ?? '').trim();
  const state = await page.getByTestId('argv-validation').getAttribute('data-state');
  let cliNote = '';
  if (NATIVE !== undefined) {
    // What does the CLI say for this name, on a tiny search?
    const directory = join(walker.outDir, `logfile-${Date.now()}`);
    mkdirSync(directory, { recursive: true });
    writeFileSync(join(directory, 'q.fa'), '>q\nACGTACGTACGTAGCTAGCTAGCATCGATCGATCGACTGACTAGCTAGCTAGCATGCATCGATCGATC\n');
    const cli = spawnSync(NATIVE, ['blastn', '-query', 'q.fa', '-subject', 'q.fa', '-logfile', name, '-outfmt', '6'], { cwd: directory, timeout: 60_000 });
    cliNote = ` cli rc ${cli.status}${cli.status === 0 ? '' : ` ${String(cli.stderr).trim().slice(0, 120)}`}`;
    if ((cli.status === 0) !== (state === 'ok') && !name.includes('..')) {
      throw new StepFailure('logfile-validation', `-logfile ${JSON.stringify(name)}: the CLI ${cli.status === 0 ? 'runs' : `refuses (${String(cli.stderr).trim().slice(0, 160)})`}; the form says ${state}: ${JSON.stringify(validation.slice(0, 200))}`);
    }
  }
  return `${JSON.stringify(name.slice(0, 40))}: ${state}${cliNote}`;
};

/**
 * A file that a run made for an input is named by that run (line WQA's D22: `losat-run3-blastn-megablast-20261123T101530Z.query.fa`), and
 * the engine writes the name where the command line writes a file name (outfmt 0 and 7 `Input:`, SAM's `CL:`): two runs of one form
 * differ there and nowhere else. The names are compared by the walk's own checks of each run (`filesOf`); here each becomes its role.
 * A name has no space, so outfmt 0, which wraps its lines at spaces, never splits one.
 */
const MADE_NAME = /losat-run\d+-[a-z0-9-]+-\d{8}T\d{6}Z\.(query|subject)\.fa/g;

function withoutMadeNames(bytes: Buffer): Buffer {
  return Buffer.from(bytes.toString('latin1').replace(MADE_NAME, '<made $1>'), 'latin1');
}

const twice: StepBody = async (walker) => {
  const { page } = walker;
  await showTab(page, 'search');
  await settle(page);
  const before = await submitted(walker);
  const first = await pressRun(walker, before);
  if (first.refused !== undefined) return `refused: ${first.refused}`;
  const second = await pressRun(walker, before);
  if (second.refused !== undefined) throw new StepFailure('twice', `the second Run LOSAT of the same form was refused: ${second.refused}`);
  if (second.runs.length !== first.runs.length) throw new StepFailure('twice', `the same form started ${first.runs.length} then ${second.runs.length} runs`);
  const notes = [];
  for (const [i, run] of first.runs.entries()) {
    const a = await verifyRun(walker, run, before, i);
    const b = await verifyRun(walker, second.runs[i]!, before, i);
    if (a !== undefined && b !== undefined) {
      for (const [format, bytes] of a) {
        if (!withoutMadeNames(bytes).equals(withoutMadeNames(b.get(format) ?? Buffer.alloc(0)))) {
          throw new StepFailure(`twice-bytes:${format}`, `runs ${run} and ${second.runs[i]} of the same form differ in outfmt ${format}`);
        }
      }
    }
    notes.push(`${run}=${second.runs[i]}`);
  }
  return `runs ${notes.join(', ')}${await drain(walker)}`;
};

const cancel: StepBody = async (walker) => {
  const { page } = walker;
  await showTab(page, 'search');
  await settle(page);
  const before = await submitted(walker);
  const { runs, refused } = await pressRun(walker, before);
  if (refused !== undefined) return `refused: ${refused}`;
  const group = page.getByTestId('run-status-cancel-group');
  const one = page.getByTestId('run-status-cancel');
  if ((await group.count()) > 0) await group.click().catch(() => undefined);
  else if ((await one.count()) > 0) await one.click().catch(() => undefined);
  const ended = [];
  for (const [at, run] of runs.entries()) {
    await verifyRun(walker, run, before, at);
    ended.push(`${run} ${await page.getByTestId(`run-${run}-option`).getAttribute('data-status')}`);
  }
  return `runs ${ended.join(', ')}${await drain(walker)}`;
};

// --- the page -------------------------------------------------------------------------------

const tab: StepBody = async (walker) => {
  const { page } = walker;
  const next = (await tabShown(page, 'search')) ? 'results' : 'search';
  await showTab(page, next);
  return next;
};

const view: StepBody = async (walker, draws) => {
  const { page } = walker;
  await showTab(page, 'results');
  if (walker.runs === 0) {
    await expect(page.getByTestId('results-empty')).toBeVisible();
    return 'no run';
  }
  const run = 1 + draws.index(walker.runs);
  const status = await runStatus(page, run);
  await pickRun(page, run);
  if (status !== 'completed') {
    await expect(page.getByTestId('results-status')).toHaveAttribute('data-phase', 'unavailable');
    return `run ${run} ${status}`;
  }
  try {
    await expect(page.getByTestId('results-hits')).toHaveAttribute('data-run', String(run), { timeout: SETTLE_TIMEOUT });
  } catch {
    const text = ((await page.getByTestId('results-status').textContent().catch(() => '')) ?? '').trim();
    throw new StepFailure('results-unread', `run ${run} completed, but its results were not shown: ${text}`);
  }
  const views = ['hits', 'details', 'outputs'] as const;
  const chosen = draws.pick(views);
  const testid = { hits: 'results-view-hits', details: 'results-view-details', outputs: 'results-view-outputs' }[chosen];
  await page.getByTestId(testid).click();
  let note = `run ${run} ${chosen}`;
  if (chosen === 'outputs') {
    const formats = page.locator('[data-testid^="format-"]');
    const count = await formats.count();
    if (count > 0) {
      const button = formats.nth(draws.index(count));
      note += ` ${await button.getAttribute('data-testid')}`;
      await button.click();
    }
  } else if (chosen === 'hits') {
    const sorts = page.locator('[data-testid*="-sort-"]:visible');
    const count = await sorts.count();
    if (count > 0 && draws.next() < 0.6) {
      const button = sorts.nth(draws.index(count));
      note += ` ${await button.getAttribute('data-testid')}`;
      await button.click();
    }
    // The Dot Plot mounts only as its section comes into view; sometimes bring it there.
    if ((await page.getByTestId('results-dotplot').count()) > 0 && draws.next() < 0.3) {
      await showDotPlot(page);
      note += ' dotplot';
    }
  }
  return note;
};

const width: StepBody = async (walker, draws) => {
  const { page } = walker;
  const value = draws.pick(WIDTHS);
  await page.setViewportSize({ width: value, height: 900 });
  // The layout settles in a frame.
  await page.evaluate(() => new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve))));
  return `${value} px`;
};

const reloadPage: StepBody = async (walker) => {
  const { page } = walker;
  // Sweep 2: runs left running end with the page (its beforeunload is accepted).
  walker.pending.length = 0;
  await reload(page);
  await described(page);
  // LOSAT Web keeps nothing for the next visit (REQ-20): the page starts again, with no input and no run.
  for (const role of ROLES) {
    if ((await sourceCards(page, role)).length > 0) throw new StepFailure('reload', `the ${role} kept its inputs over a reload`);
  }
  await showTab(page, 'results');
  await expect(page.getByTestId('results-empty')).toBeVisible();
  await showTab(page, 'search');
  await start(walker);
  return walker.program;
};

// --- sweep 4 (not on dev): a local BLAST database as the subject, psiblast rounds, a search strategy file ---

/** Sweep 4's databases, made by the native makeblastdb from synthetic sequences (sweep4/scripts/makedata.py). */
const S4_DATA = '/home/kawato/losat-baselines/web-qa-20261119/sweep4/data';
const S4_DBS: Readonly<Record<'nucleotide' | 'protein', readonly string[]>> = Object.freeze({
  nucleotide: ['nuc5', 'nuc4', 'alias', 'masked', 'nuc5notax'],
  protein: ['prot5'],
});
const S4_FILTERS = Object.freeze(['none', 'taxids', 'negative_taxids', 'seqidlist', 'mask', 'none'] as const);

function s4Files(dir: string): string[] {
  return readdirSync(join(S4_DATA, dir)).filter((name) => statSync(join(S4_DATA, dir, name)).isFile());
}

/** Replaces the query inputs only (as setInputs does for both). */
async function setQueryOnly(walker: Walker, text: string): Promise<void> {
  const { page } = walker;
  while (walker.model.query.sources.length > 0) {
    await page.getByTestId('query-source-0-remove').click();
    walker.model = withoutSource(walker.model, 'query', 0);
    await settle(page);
  }
  await page.getByTestId('query-input').fill(text);
  walker.model = withPaste(walker.model, 'query', text);
  await expect.poll(async () => (await sourceCards(page, 'query')).length, { timeout: SETTLE_TIMEOUT }).toBe(walker.model.query.sources.length);
  await settle(page);
}

/** Presses Run LOSAT for a form whose subject is not the walk's model (a database): one run, or none with a message. */
async function pressRunOne(walker: Walker): Promise<{ run?: number; refused?: string }> {
  const { page } = walker;
  await showTab(page, 'search');
  await settle(page);
  if (await page.getByTestId('run-losat').isDisabled()) {
    return { refused: `Run LOSAT is disabled: ${((await page.getByTestId('argv-validation').textContent()) ?? '').trim().slice(0, 200)}` };
  }
  await page.getByTestId('run-losat').click();
  await expect
    .poll(async () => ((await tabShown(page, 'results')) ? 'started' : (await page.getByTestId('search-message').count()) > 0 ? 'refused' : 'waiting'), { timeout: 15_000 })
    .not.toBe('waiting')
    .catch(() => undefined);
  if (await tabShown(page, 'results')) {
    walker.runs += 1;
    return { run: walker.runs };
  }
  const message = page.getByTestId('search-message');
  if ((await message.count()) === 0) throw new StepFailure('silent-refusal', 'Run LOSAT started no run and said nothing');
  walker.counts.refused += 1;
  return { refused: ((await message.textContent()) ?? '').trim() };
}

/** Runs the commands that Run details shows in a directory of the given files; throws on a byte difference. */
async function s4Compare(walker: Walker, run: number, files: Readonly<Record<string, Buffer | string>>, runFiles?: Readonly<Record<string, Buffer>>): Promise<string> {
  const { page } = walker;
  // Run details of a database run has no subject input line: read the commands only.
  await pickRun(page, run);
  await expect(page.getByTestId('results-hits')).toHaveAttribute('data-run', String(run), { timeout: SETTLE_TIMEOUT });
  await page.getByTestId('results-view-details').click();
  const details = { commands: new Map<string, string[]>() };
  for (const format of [...FORMATS.map(String), 'custom']) {
    const command = page.getByTestId(`run-command-${format}`);
    if ((await command.count()) > 0) details.commands.set(format, parseShellWords(((await command.textContent()) ?? '').trim()));
  }
  const { outputs, warnings } = await storedOutputs(page, run);
  const stored = new Map<string, Buffer>(FORMATS.map((format) => [String(format), outputs[format]]));
  if (details.commands.has('custom')) {
    const custom = await customOutput(page);
    if (custom !== undefined) stored.set('custom', custom);
  }
  const offered = await offeredInput(page, 'query');
  if (NATIVE === undefined) return 'no native';
  let compared = 0;
  for (const [format, words0] of details.commands) {
    const words = [...words0];
    const env: Record<string, string> = { ...(process.env as Record<string, string>) };
    delete env['BLASTDB'];
    while (words.length > 0 && /^[A-Z_]+=/.test(words[0]!)) {
      const [k, ...v] = words.shift()!.split('=');
      env[k!] = v.join('=');
    }
    if (words[0] !== 'losat') throw new StepFailure('command', `run ${run}: the command of ${format} does not start with losat: ${words0.join(' ')}`);
    const directory = join(walker.outDir, `s4-run-${run}-${format}-${Date.now()}`);
    mkdirSync(directory, { recursive: true });
    for (const [name, bytes] of Object.entries(files)) {
      mkdirSync(dirname(join(directory, name)), { recursive: true });
      writeFileSync(join(directory, name), bytes);
    }
    const qName = words[words.indexOf('-query') + 1];
    if (offered !== undefined && qName !== undefined) writeFileSync(join(directory, qName), offered.bytes);
    const cli = spawnSync(NATIVE, words.slice(1), { cwd: directory, env, maxBuffer: 1 << 28, timeout: 120_000 });
    if (cli.status !== 0) throw new StepFailure('native-refuses', `run ${run}: completed in the Web; its command of outfmt ${format} fails in the CLI (${cli.status}): ${String(cli.stderr).slice(0, 300)}\n${words0.join(' ')}`);
    const web = stored.get(format);
    if (web === undefined || !web.equals(cli.stdout)) {
      writeFileSync(join(directory, `web.${format}.out`), web ?? '');
      writeFileSync(join(directory, `native.${format}.out`), cli.stdout);
      throw new StepFailure(`native-bytes:${format}`, `run ${run}: the stored outfmt ${format} (${web?.length ?? 'none'} bytes) differs from the CLI's (${cli.stdout.length}) for ${words0.join(' ')} (files in ${directory})`);
    }
    if (format === '6' && String(cli.stderr).trim() !== warnings.trim()) {
      throw new StepFailure('native-warnings', `run ${run}: the Web's warnings ${JSON.stringify(warnings.slice(0, 200))} differ from the CLI's ${JSON.stringify(String(cli.stderr).slice(0, 200))} for ${words0.join(' ')}`);
    }
    for (const [name, bytes] of Object.entries(runFiles ?? {})) {
      let native: Buffer | undefined;
      try {
        native = readFileSync(join(directory, name));
      } catch {
        native = undefined;
      }
      if (native === undefined || !native.equals(bytes)) {
        writeFileSync(join(directory, `web.file.${name}`), bytes);
        throw new StepFailure('native-run-file', `run ${run}: the run's file ${name} (${bytes.length} bytes) differs from the CLI's (${native?.length ?? 'none'}) for ${words0.join(' ')} (files in ${directory})`);
      }
    }
    compared += 1;
    walker.counts.compared += 1;
  }
  return `compared ${compared}`;
}

/** The run's own files (Outputs, "files" tab): name -> bytes. */
async function s4RunFiles(page: Page, run: number): Promise<Record<string, Buffer>> {
  await pickRun(page, run);
  await page.getByTestId('results-view-outputs').click();
  const files: Record<string, Buffer> = {};
  if ((await page.getByTestId('format-run-files').count()) === 0) return files;
  await page.getByTestId('format-run-files').click();
  for (let i = 0; i < 8; i++) {
    const button = page.getByTestId(`run-file-download-${i}`);
    if ((await button.count()) === 0) break;
    const name = ((await page.getByTestId(`run-file-${i}`).getByTestId('run-file-name').textContent()) ?? '').trim();
    const [download] = await Promise.all([page.waitForEvent('download'), button.click()]);
    files[name] = readFileSync((await download.path())!);
  }
  return files;
}

/** Sweep 4: the subject is a local database (files picked), with a filter or a mask, on the form as the walk left it; then back to FASTA. */
const database: StepBody = async (walker, draws) => {
  const { page } = walker;
  await showTab(page, 'search');
  await settle(page);
  const kind = alphabetOf(walker.program, 'subject') as 'nucleotide' | 'protein';
  const queryKind = alphabetOf(walker.program, 'query');
  const db = draws.pick(S4_DBS[kind]);
  const filter = draws.pick(S4_FILTERS);
  // A query that hits the database, pasted; the fields stay as the walk left them, Additional options are cleared.
  const query = readFileSync(join(S4_DATA, queryKind === 'nucleotide' ? 'qn.fa' : 'qp.fa'), 'utf8');
  await openParameters(page);
  await page.getByTestId('param-extra').fill('');
  await setQueryOnly(walker, query);
  await page.getByTestId('subject-source-database').check();
  const names = s4Files(db);
  await page.getByTestId('subject-db-files-input').setInputFiles(names.map((name) => join(S4_DATA, db, name)));
  await expect(page.getByTestId('subject-db-scanning')).toHaveCount(0, { timeout: SETTLE_TIMEOUT });
  const files: Record<string, Buffer> = Object.fromEntries(names.map((name) => [name, readFileSync(join(S4_DATA, db, name))]));
  let note = `${db} ${filter}`;
  if (filter !== 'none') {
    const details = page.getByTestId('subject-db-filters');
    if (!(await details.evaluate((element) => (element as HTMLDetailsElement).open))) await page.getByTestId('subject-db-filters-toggle').click();
    if (filter === 'taxids') await page.getByTestId('db-filter-taxids').fill('9606');
    else if (filter === 'negative_taxids') await page.getByTestId('db-filter-negative_taxids').fill('9606');
    else if (filter === 'seqidlist') {
      const list = kind === 'nucleotide' ? 'ids.txt' : 'pids.txt';
      await page.getByTestId('db-filter-seqidlist-input').setInputFiles(join(S4_DATA, list));
      files[list] = readFileSync(join(S4_DATA, list));
    } else if (filter === 'mask' && (await page.getByTestId('db-mask-mode').count()) > 0) {
      await page.getByTestId('db-mask-mode').selectOption(draws.pick(['soft', 'hard'] as const));
      await page.getByTestId('db-mask-algorithm').fill(kind === 'nucleotide' ? '11' : '21');
    }
  }
  await formChecked(page);
  const { run, refused } = await pressRunOne(walker);
  if (refused !== undefined) note += ` refused: ${refused.slice(0, 160)}`;
  else {
    const status = await runStatus(page, run!);
    walker.counts[status as 'completed' | 'failed' | 'cancelled'] += 1;
    if (status === 'failed') {
      await pickRun(page, run!);
      const text = ((await page.getByTestId('results-status').textContent()) ?? '').trim();
      // A database whose mask algorithm it does not hold fails in the CLI too; the walk notes it and checks the words by hand.
      walker.notes.push(`database run ${run} (${db} ${filter}) failed: ${text.slice(0, 200)}`);
      note += ` run ${run} failed: ${text.slice(0, 120)}`;
    } else if (status === 'completed') note += ` run ${run} ${await s4Compare(walker, run!, files)}`;
  }
  // Back to the FASTA subject: the walk's subject inputs are as they were.
  await showTab(page, 'search');
  if ((await page.getByTestId('subject-db-filters').count()) > 0 && filter !== 'none') {
    const clear = page.getByTestId('db-filter-seqidlist-remove');
    if ((await clear.count()) > 0) await clear.click();
    if (filter === 'taxids') await page.getByTestId('db-filter-taxids').fill('');
    if (filter === 'negative_taxids') await page.getByTestId('db-filter-negative_taxids').fill('');
    if (filter === 'mask' && (await page.getByTestId('db-mask-mode').count()) > 0) await page.getByTestId('db-mask-mode').selectOption('none');
  }
  await page.getByTestId('subject-source-fasta').check();
  await settle(page);
  return note;
};

/** Sweep 4: BLASTP's PSI-BLAST with 1 to 3 rounds (and sometimes -out_pssm), on the walk's protein inputs; compared with the CLI. */
const psiround: StepBody = async (walker, draws) => {
  const { page } = walker;
  await showTab(page, 'search');
  await settle(page);
  if (walker.program !== 'blastp' && walker.program !== 'psiblast') {
    await page.getByTestId('program-blastp').check();
    await described(page);
    await settle(page);
    walker.program = await checkedProgram(page);
    // the walk's inputs may be nucleotide: protein inputs that hit
    const fit: Record<Role, string> = {
      query: pickFor(walker.fixtures.texts, [], 'protein', 0, 0).text,
      subject: pickFor(walker.fixtures.texts, [], 'protein', 0, 0.99).text,
    };
    await setInputs(walker, fit);
  }
  await page.getByTestId('param-task-psiblast').check();
  await described(page);
  await settle(page);
  walker.program = await checkedProgram(page);
  await openParameters(page);
  const rounds = draws.pick(['1', '2', '3', '2', '3'] as const);
  await page.getByTestId('param-num_iterations').fill(rounds);
  const pssm = draws.pick([false, true]);
  if (pssm) {
    await page.getByTestId('param-out_pssm').fill('walk.pssm');
    await page.getByTestId('param-out_ascii_pssm').fill('walk.ascii');
  }
  await formChecked(page);
  const before = await submitted(walker);
  const { runs, refused } = await pressRun(walker, before);
  let note = `rounds ${rounds}${pssm ? ' +pssm' : ''}`;
  if (refused !== undefined) note += ` refused: ${refused.slice(0, 160)}`;
  for (const [at, run] of runs.entries()) {
    const status = await runStatus(page, run);
    if (status !== 'completed') {
      await verifyRun(walker, run, before, at);
      continue;
    }
    walker.counts.completed += 1;
    // the page's round picker holds as many rounds as outfmt 0 reports
    await pickRun(page, run);
    await expect(page.getByTestId('results-hits')).toHaveAttribute('data-run', String(run), { timeout: SETTLE_TIMEOUT });
    await page.getByTestId('results-view-hits').click();
    await page.getByTestId('results-round').waitFor({ timeout: 5_000 }).catch(() => undefined);
    const picker = await page.getByTestId('results-round').evaluateAll((list) => list.map((select) => (select as HTMLSelectElement).options.length));
    const runFiles = pssm ? await s4RunFiles(page, run) : {};
    // the inputs: the walk's model gives their bytes (the run's own made names come from Download All)
    const shown = (await runDetails(page, run)).inputs;
    const files = await filesOf(walker, run, before, at, shown);
    const given: Record<string, Buffer> = {};
    if (files !== undefined) for (const role of ROLES) given[files[role].name] = Buffer.from(files[role].bytes);
    note += ` run ${run} ${await s4Compare(walker, run, given, runFiles)} picker ${picker.join(',') || 'none'}`;
    const { outputs } = await storedOutputs(page, run);
    // the picker is the shown query's (the first): its rounds in outfmt 0 are the headings before the second query
    // outfmt 0 prints "Results from round N" before each query's "Query=" line: count the rounds whose next query is the first
    const roundsOf = new Map<string, Set<string>>();
    let round = '';
    let firstName: string | undefined;
    for (const line of outputs[0].toString('utf8').split('\n')) {
      const r = /^Results from round (\d+)/.exec(line);
      if (r !== null) round = r[1]!;
      else if (line.startsWith('Query= ')) {
        firstName ??= line;
        if (round !== '') (roundsOf.get(line) ?? roundsOf.set(line, new Set()).get(line)!).add(round);
      }
    }
    const headings = firstName === undefined ? 0 : (roundsOf.get(firstName)?.size ?? 0);
    if ((picker[0] ?? 0) > 1 || headings > 1) {
      if ((picker[0] ?? 0) !== headings) throw new StepFailure('psi-rounds', `run ${run}: the round picker has ${picker[0] ?? 0} rounds; outfmt 0 reports ${headings}`);
    }
  }
  // Back to BLASTP's blastp task with the default rounds and no PSSM files.
  await showTab(page, 'search');
  await openParameters(page);
  await page.getByTestId('param-num_iterations').fill('1').catch(() => undefined);
  if (pssm) {
    await page.getByTestId('param-out_pssm').fill('').catch(() => undefined);
    await page.getByTestId('param-out_ascii_pssm').fill('').catch(() => undefined);
  }
  await page.getByTestId('param-task-blastp').check();
  await described(page);
  await settle(page);
  walker.program = await checkedProgram(page);
  return note;
};

/** Sweep 4: -export_search_strategy NAME on the form as the walk left it: the strategy file is the CLI's, byte for byte. */
const strategy: StepBody = async (walker, draws) => {
  const { page } = walker;
  await showTab(page, 'search');
  await settle(page);
  await openParameters(page);
  const name = draws.pick(['walk.asn', 'strategy.txt', 's p.asn']);
  const extra = page.getByTestId('param-extra');
  const kept = await extra.inputValue();
  await extra.fill(`${kept} -export_search_strategy ${name.includes(' ') ? `'${name}'` : name}`.trim());
  await formChecked(page);
  const before = await submitted(walker);
  const { runs, refused } = await pressRun(walker, before);
  let note = name;
  if (refused !== undefined) note += ` refused: ${refused.slice(0, 160)}`;
  for (const [at, run] of runs.entries()) {
    const status = await runStatus(page, run);
    if (status !== 'completed') {
      await verifyRun(walker, run, before, at);
      continue;
    }
    walker.counts.completed += 1;
    const runFiles = await s4RunFiles(page, run);
    if (runFiles[name] === undefined) throw new StepFailure('strategy-file', `run ${run}: no file ${name} among the run's files (${Object.keys(runFiles).join(', ')})`);
    const shown = (await runDetails(page, run)).inputs;
    const files = await filesOf(walker, run, before, at, shown);
    const given: Record<string, Buffer> = {};
    if (files !== undefined) for (const role of ROLES) given[files[role].name] = Buffer.from(files[role].bytes);
    note += ` run ${run} ${await s4Compare(walker, run, given, { [name]: runFiles[name] })}`;
  }
  await showTab(page, 'search');
  await openParameters(page);
  await extra.fill(kept);
  await settle(page);
  return note;
};

export const STEPS: Readonly<Record<WalkKind, StepBody>> = Object.freeze({
  mode,
  task,
  field,
  extra,
  restore,
  title,
  threads,
  paste,
  open: openFiles,
  remove,
  records,
  combine,
  region,
  run: runOnce,
  twice,
  cancel,
  tab,
  view,
  width,
  reload: reloadPage,
  start: startRun,
  filter,
  fetch: fetchStep,
  hide,
  failrun,
  printed,
  logfile,
  database,
  psiround,
  strategy,
});
