<script setup lang="ts">
// The dot plot of the selected query and subject (plan §5.7, design §11.1, REQ-12), drawn after
// the Owner's blast2dotplot.py (S13b, docs/web/ncbi_ui_mapping.md "Dot Plot"): the query along the
// top, the subject down the left side, the same scale on both axes, the script's ticks, grid and
// colours. Every HSP of the pair that the view filters show is a line from its start to its end
// with the coordinates of its record (the outfmt 6 coordinates); its colour says whether the two
// sequences run in the same direction and its opacity the class of its outfmt 6 `pident`. It
// computes nothing else: no comparison of the two sequences runs behind it.
//
// Zoom (Ctrl or ⌘ and the wheel, buttons, + and -), pan (drag, arrow keys) and selection (click,
// n and p) act on the same selection as the tables. The subject is chosen in the tool band (the
// Owner, 2026-11-02: chosen only by a Descriptions row, the plotted pair was a riddle) or by a
// Descriptions row: one selection. The wheel alone, a finger moving up or down and two fingers
// are left to the page (S13 screen review L4, WA2-AX-10); a finger moving sideways moves the
// plot. The grid and the HSPs are drawn on a base canvas, the HSPs by colour and opacity class,
// one stroke each; hover and selection on a canvas above it, so that they redraw cheaply. Input is
// gathered and drawn once per animation frame. A TBLASTN or BLASTX plot counts 3 nt per aa for its
// proportions (S13b decision 26).
import { computed, nextTick, onMounted, onUnmounted, ref, shallowRef, useId, watch } from 'vue';
import type { Candidates } from '../application/candidates';
import { sameHsp, type HspEntry, type HspId, type ResultsBrowser, type ResultsState } from '../application/results';
import { querySpan } from '../domain/result-index';
import { runInputRecord } from '../domain/run';
import {
  clipToBox,
  codonWeights,
  frameRange,
  fromPixelX,
  fromPixelY,
  fullView,
  lineNearView,
  panView,
  pickLine,
  plotSize,
  toPixelX,
  toPixelY,
  zoomView,
  type Box,
  type View,
} from '../domain/plot-geometry';
import { axisTicks, axisUnit, identityClass, IDENTITY_CLASSES, tickLabel, type AxisTicks } from '../domain/plot-scale';
import { withUnit } from '../domain/units';
import { allInCandidates, useAddToCandidates } from './add-to-candidates';
import { formatCount, formatCounted, framesLabel, framesPhrase, framesText } from './format';
import { usePreferredPlace } from './keep-in-place';

const props = defineProps<{
  results: ResultsBrowser;
  state: ResultsState;
  candidates: Candidates;
  /** The keys of the HSPs that the candidates have. */
  inCandidates: ReadonlySet<string>;
}>();
const emit = defineEmits<{ 'show-alignment': [id: HspId] }>();

/** blast2dotplot.py's colours: the same direction, opposite directions; grey for a BLASTN HSP of one letter. */
const COLORS = { forward: '#1f77b4', reverse: '#ff7f0e', unknown: '#7f7f7f' } as const;
const ORIENTATIONS = ['forward', 'reverse', 'unknown'] as const;
const ORIENTATION_TEXT = { forward: 'Forward', reverse: 'Reverse', unknown: 'Not in the record' } as const;
const GRID = '#d3d3d3';
const INK = '#000000';
const TEXT = '#1d2330';
/** The halo of the selected HSP (its legend entry is .plot-swatch-selected). */
const HALO = 'rgba(255, 196, 0, 0.75)';
/** Tick labels: at least 12 px (S13 screen review L4). */
const FONT = '12px system-ui, sans-serif';
const TITLE_FONT = '600 13px system-ui, sans-serif';
/** How far from a line a press picks it: a mouse's, and a finger's (WA2-AX-11: a short line was hard to hit). */
const PICK_PX = 8;
const TOUCH_PICK_PX = 16;
/**
 * How far a press moves before it is a drag, not a click: a mouse's, and a finger's, which wobbles
 * more and, moving, may be the page's (onPointerMove).
 */
const DRAG_PX = 3;
const TOUCH_DRAG_PX = 8;
/** The HSP popup's largest width (its CSS max-width, in rem) and its gap from the plot: it goes right of the plot where the stage has this room. */
const POPUP_MAX_REM = 20;
const POPUP_GAP_PX = 12;
/** How far a line's stroke reaches beyond the line: half the 3 px dash of a short HSP (the 2 px line reaches 1 px). */
const STROKE_REACH_PX = 1.5;
// Each axis's band, from the outside in: its title, the tick labels, the ticks.
const PAD = 4;
const TITLE_PX = 16;
const LABEL_PX = 14;
const GAP = 4;
const MAJOR_PX = 8;
const MINOR_PX = 4;
const AXIS_PX = PAD + TITLE_PX + GAP + LABEL_PX + GAP + MAJOR_PX;
const MARGIN = { left: AXIS_PX, top: AXIS_PX, right: 14, bottom: 10 } as const;

const figure = ref<HTMLElement>();
/** An empty line as wide as the plot's stage (its width is the room the plot has). */
const ruler = ref<HTMLElement>();
const base = ref<HTMLCanvasElement>();
const overlay = ref<HTMLCanvasElement>();
const popup = ref<HTMLElement>();
const popupTitle = useId();
const stageWidth = ref(600);

const loaded = computed(() => props.state.loaded);
const hsps = computed(() => props.state.hsps);
const query = computed(() => props.state.queries.find((q) => q.qIdx === props.state.qIdx));
const subject = computed(() => props.state.subjects.find((s) => s.sIdx === props.state.sIdx));
const queryLength = computed(() =>
  loaded.value === undefined ? 1 : (runInputRecord(loaded.value.run, 'query', props.state.qIdx ?? -1)?.length ?? query.value?.length ?? 1),
);
const subjectLength = computed(() => subject.value?.length ?? 1);
const queryId = computed(() => query.value?.id ?? '');
const subjectId = computed(() => subject.value?.first.sseqid ?? '');
const units = computed(() => loaded.value?.units ?? { query: '', subject: '' });
/** The query axis is as long as the Graphic Summary's bar (`querySpan`: a query without letters has its HSPs' positions). */
const querySpanned = computed(() => querySpan(loaded.value?.index, props.state.qIdx, props.state.round, queryLength.value));
const extent = computed(() => ({ x: querySpanned.value, y: Math.max(1, subjectLength.value) }));

const weights = computed(() => (loaded.value === undefined ? undefined : codonWeights(loaded.value.kinds.query, loaded.value.kinds.subject)));
const size = computed(() => plotSize(extent.value, stageWidth.value - MARGIN.left - MARGIN.right, weights.value));
const box = computed<Box>(() => ({ left: MARGIN.left, top: MARGIN.top, width: size.value.width, height: size.value.height }));

/** What a protein axis's title adds against a nucleotide axis while the axes are to scale (S13b decision 26). */
const scaleNote = (weight: number): string => (weight !== 1 && size.value.toScale ? `; drawn at ${withUnit(weight, 'nt')} per aa` : '');
/** A context that measures the query's axis title (in its font) before the first drawing. */
const measuring = document.createElement('canvas').getContext('2d');
if (measuring !== null) measuring.font = TITLE_FONT;
/** The query's axis title in the unit of the whole query (the longest it gets), its ID whole. */
const wholeXTitle = computed(() => `Query ${queryId.value} (${axisUnit(extent.value.x, units.value.query).name}${scaleNote(weights.value?.x ?? 1)})`);
/**
 * The title's width as the plot's own canvas measures it (`measureXTitle`), which takes the place of `measuring`'s:
 * Firefox can give the same title another width there (it cut the ID of a title that had been measured as fitting).
 */
const drawnXTitle = shallowRef<{ readonly title: string; readonly width: number }>();
/**
 * The width of that title. The canvas of a narrow plot (a protein against a long nucleotide sequence)
 * is widened to it, within the stage, so that the title is not cut.
 */
const xTitleWidth = computed(() => {
  const title = wholeXTitle.value;
  const width = drawnXTitle.value?.title === title ? drawnXTitle.value.width : (measuring?.measureText(title).width ?? 0);
  return Math.ceil(width) + 2 * PAD + 4;
});
const canvasWidth = computed(() => Math.max(MARGIN.left + size.value.width + MARGIN.right, Math.min(stageWidth.value, xTitleWidth.value)));
const canvasHeight = computed(() => MARGIN.top + size.value.height + MARGIN.bottom);

/** The HSPs as columns of numbers, and their batches: one per colour and opacity class (orientation × 4 + class). */
interface Segments {
  readonly list: readonly HspEntry[];
  readonly x0: Float64Array;
  readonly y0: Float64Array;
  readonly x1: Float64Array;
  readonly y1: Float64Array;
  readonly batch: Uint8Array;
  readonly batches: readonly Int32Array[];
}
/** The HSPs drawn on the base canvas: decoupled from table sort order so sorting does not redraw all segments. */
const baseHsps = shallowRef<readonly HspEntry[]>(props.state.hsps);
watch(
  () => props.state.ranges,
  () => {
    baseHsps.value = props.state.hsps;
  },
  { immediate: true, flush: 'sync' },
);
const segments = computed<Segments>(() => {
  const table = loaded.value?.index.table;
  const list = table === undefined ? [] : baseHsps.value;
  const n = list.length;
  const [x0, y0, x1, y1] = [new Float64Array(n), new Float64Array(n), new Float64Array(n), new Float64Array(n)];
  const batch = new Uint8Array(n);
  const counts = new Int32Array(ORIENTATIONS.length * 4);
  for (let i = 0; i < n; i++) {
    const hsp = list[i]!;
    x0[i] = table!.qStart[hsp.row]!;
    x1[i] = table!.qEnd[hsp.row]!;
    y0[i] = table!.sStart[hsp.row]!;
    y1[i] = table!.sEnd[hsp.row]!;
    const k = ORIENTATIONS.indexOf(hsp.orientation) * 4 + identityClass(hsp.fields.pident);
    batch[i] = k;
    counts[k]!++;
  }
  const batches = Array.from(counts, (count) => new Int32Array(count));
  const filled = new Int32Array(counts.length);
  for (let i = 0; i < n; i++) batches[batch[i]!]![filled[batch[i]!]!++] = i;
  return { list, x0, y0, x1, y1, batch, batches };
});
const selectedIndex = computed(() => {
  const id = props.state.hsp;
  return id === undefined ? -1 : segments.value.list.findIndex((hsp) => sameHsp(hsp.id, id));
});
const selected = computed(() => (selectedIndex.value < 0 ? undefined : segments.value.list[selectedIndex.value]));
/** The line under the plot that names the selected HSP. */
const selectedText = computed(() => {
  const hsp = selected.value;
  if (hsp === undefined) return '';
  const { qstart, qend, sstart, send } = hsp.fields;
  const frames = framesPhrase(hsp);
  return `Selected: HSP ${hsp.id.rank + 1}, query ${withUnit(`${qstart}–${qend}`, units.value.query)}, subject ${withUnit(`${sstart}–${send}`, units.value.subject)}${frames ? `, ${frames}` : ''}.`;
});
/**
 * n and p on the plot select an HSP: with the popup closed, which tells its HSP itself, the line
 * is told to a screen reader (WA2-AX-06), as the Graphic Summary tells its arrow keys.
 */
const stepped = ref(false);
const hasUnknown = computed(() => hsps.value.some((hsp) => hsp.orientation === 'unknown'));

// --- the view and the frame loop ---------------------------------------------------------------

const view = shallowRef<View>(fullView(extent.value));
/** The view that input asked for since the last frame. */
let pendingView: View | undefined;
const current = (): View => pendingView ?? view.value;
let hovered = -1;
let pointer: { x: number; y: number } | undefined;
/** The press in progress: where it last was, whether it moves the plot, its pointer, and whether it is a finger. */
let drag: { x: number; y: number; moved: boolean; id: number; touch: boolean } | undefined;
let frame = 0;
/** Frames drawn (`data-drawn`). */
let drawn = 0;
let baseDirty = true;
let hoverDirty = false;
let inView = true;
let pendingDraw = false;

/** Asks for a frame: the overlay and the popup are always redrawn, the base when `withBase`. */
function schedule(withBase: boolean): void {
  if (withBase) baseDirty = true;
  if (!inView) {
    pendingDraw = true;
    return;
  }
  if (frame === 0) frame = requestAnimationFrame(render);
}

function setView(next: View): void {
  pendingView = next;
  schedule(true);
}

function render(): void {
  frame = 0;
  if (pendingView !== undefined) {
    const next = pendingView;
    pendingView = undefined;
    const v = view.value;
    if (next.x0 !== v.x0 || next.x1 !== v.x1 || next.y0 !== v.y0 || next.y1 !== v.y1) {
      view.value = next;
      baseDirty = true;
      hoverDirty = pointer !== undefined;
    }
  }
  if (hoverDirty) {
    hoverDirty = false;
    hovered = pointer === undefined || drag?.moved ? -1 : pick(pointer.x, pointer.y);
    if (base.value !== undefined) base.value.style.cursor = drag?.moved ? 'grabbing' : hovered >= 0 ? 'pointer' : '';
  }
  if (baseDirty) {
    baseDirty = false;
    drawBase();
  }
  drawOverlay();
  placePopup();
  // What the canvas shows, for the measurements (tests/e2e/results-measure.spec.ts): the frames
  // drawn and the selected HSP drawn. Set here, not through Vue, so that they are in the page in
  // the frame that drew them.
  if (base.value !== undefined) {
    base.value.dataset['drawn'] = String(++drawn);
    base.value.dataset['drawnSelected'] = selected.value === undefined ? '' : `${selected.value.id.qIdx}:${selected.value.id.rank}`;
  }
}

/** Sizes a canvas for the screen's pixel ratio (only when its size changed: that clears it). */
function prepare(canvas: HTMLCanvasElement | undefined): CanvasRenderingContext2D | null {
  if (canvas === undefined) return null;
  const ratio = window.devicePixelRatio || 1;
  const w = Math.round(canvasWidth.value * ratio);
  const h = Math.round(canvasHeight.value * ratio);
  if (canvas.width !== w) canvas.width = w;
  if (canvas.height !== h) canvas.height = h;
  const context = canvas.getContext('2d');
  context?.setTransform(ratio, 0, 0, ratio, 0, 0);
  return context;
}

// --- drawing -------------------------------------------------------------------------------------

/** Measures the query's axis title with the canvas that draws it, before that canvas gets its size. */
function measureXTitle(): void {
  const context = base.value?.getContext('2d');
  if (context == null) return;
  context.font = TITLE_FONT;
  const [title, { width }] = [wholeXTitle.value, context.measureText(wholeXTitle.value)];
  if (drawnXTitle.value?.title !== title || drawnXTitle.value.width !== width) drawnXTitle.value = { title, width };
}

function drawBase(): void {
  measureXTitle();
  const context = prepare(base.value);
  if (context === null) return;
  const [W, H] = [canvasWidth.value, canvasHeight.value];
  const v = view.value;
  const b = box.value;
  context.clearRect(0, 0, W, H);
  context.fillStyle = '#ffffff';
  context.fillRect(0, 0, W, H);
  const sx = b.width / (v.x1 - v.x0);
  const sy = b.height / (v.y1 - v.y0);
  const xTicks = axisTicks(v.x0, v.x1, units.value.query, sx);
  const yTicks = axisTicks(v.y0, v.y1, units.value.subject, sy);
  const xs = (t: number) => Math.round(toPixelX(t, v, b)) + 0.5;
  const ys = (t: number) => Math.round(toPixelY(t, v, b)) + 0.5;
  const [xMinor, yMinor] = [xTicks.minor, yTicks.minor];

  // The grid at the major and minor ticks.
  context.lineWidth = 1;
  context.strokeStyle = GRID;
  context.beginPath();
  for (const t of [...xTicks.major, ...xMinor]) {
    context.moveTo(xs(t), b.top);
    context.lineTo(xs(t), b.top + b.height);
  }
  for (const t of [...yTicks.major, ...yMinor]) {
    context.moveTo(b.left, ys(t));
    context.lineTo(b.left + b.width, ys(t));
  }
  context.stroke();

  // The HSPs, batch by batch (colour and opacity set once), one stroke each, lines whose stroke
  // cannot reach the view left out. A stroke per line is 2 to 3 times faster than a path of thousands of lines that
  // overlap (2,995 repeats: 30 to 45 ms against 70 to 125 ms in Firefox and Chromium, W4b), and
  // overlapping lines of a lower identity darken each other, as the script's separate SVG lines
  // do. Their ends are square (SVG's default, as the script's).
  context.save();
  context.beginPath();
  context.rect(b.left, b.top, b.width, b.height);
  context.clip();
  context.lineWidth = 2;
  context.lineCap = 'butt';
  const s = segments.value;
  const [padX, padY] = [STROKE_REACH_PX / sx, STROKE_REACH_PX / sy];
  s.batches.forEach((members, k) => {
    if (members.length === 0) return;
    const opacity = IDENTITY_CLASSES[k & 3]!.opacity;
    context.strokeStyle = COLORS[ORIENTATIONS[k >> 2]!];
    context.globalAlpha = opacity;
    // An opaque line whose ends are on the same pixels as those of one drawn before it adds almost
    // nothing (it is 2 px wide): many HSPs of a repeat lie a fraction of a pixel apart. Leaving them
    // out halves the time of a zoom of 5,993 HSPs in Firefox (W4b). Translucent lines are all drawn:
    // they darken each other.
    const drawn = opacity === 1 ? new Set<string>() : undefined;
    for (const i of members) {
      const [ax, bx, ay, by] = [s.x0[i]!, s.x1[i]!, s.y0[i]!, s.y1[i]!];
      if (!lineNearView(ax, ay, bx, by, v, padX, padY)) continue;
      const [px0, py0, px1, py1] = [b.left + (ax - v.x0) * sx, b.top + (ay - v.y0) * sy, b.left + (bx - v.x0) * sx, b.top + (by - v.y0) * sy];
      if (drawn !== undefined) {
        const key = `${Math.round(px0)},${Math.round(py0)},${Math.round(px1)},${Math.round(py1)}`;
        if (drawn.has(key)) continue;
        drawn.add(key);
      }
      context.beginPath();
      segmentPath(context, px0, py0, px1, py1);
      context.stroke();
    }
  });
  context.restore();

  // The frame, the ticks outside it, their labels and the axis titles.
  context.strokeStyle = INK;
  context.lineWidth = 1;
  context.strokeRect(b.left - 0.5, b.top - 0.5, b.width + 1, b.height + 1);
  context.beginPath();
  for (const [ticks, length] of [
    [xTicks.major, MAJOR_PX],
    [xMinor, MINOR_PX],
  ] as const) {
    for (const t of ticks) {
      context.moveTo(xs(t), b.top - 1);
      context.lineTo(xs(t), b.top - 1 - length);
    }
  }
  for (const [ticks, length] of [
    [yTicks.major, MAJOR_PX],
    [yMinor, MINOR_PX],
  ] as const) {
    for (const t of ticks) {
      context.moveTo(b.left - 1, ys(t));
      context.lineTo(b.left - 1 - length, ys(t));
    }
  }
  context.stroke();

  context.fillStyle = TEXT;
  context.font = FONT;
  context.textAlign = 'center';
  context.textBaseline = 'bottom';
  const labelEdge = b.top - 1 - MAJOR_PX - GAP;
  const [xLabels, yLabels] = [labelled(context, xTicks, sx), labelled(context, yTicks, sy)];
  for (const t of xLabels) {
    const text = tickLabel(t, xTicks.unit);
    // End labels stay inside the canvas (S13 screen review L7); all sit above the ticks, off the frame.
    context.fillText(text, within(toPixelX(t, v, b), context.measureText(text).width, W), labelEdge);
  }
  for (const t of yLabels) {
    const text = tickLabel(t, yTicks.unit);
    context.save();
    context.translate(labelEdge, within(toPixelY(t, v, b), context.measureText(text).width, H));
    context.rotate(-Math.PI / 2);
    context.fillText(text, 0, 0);
    context.restore();
  }

  context.font = TITLE_FONT;
  context.textBaseline = 'top';
  const xTitle = axisTitle(context, 'Query', queryId.value, xTicks.unit.name, weights.value?.x ?? 1, W - 2 * PAD);
  context.fillText(xTitle, within(b.left + b.width / 2, context.measureText(xTitle).width, W), PAD);
  const yTitle = axisTitle(context, 'Subject', subjectId.value, yTicks.unit.name, weights.value?.y ?? 1, H - 2 * PAD);
  context.save();
  context.translate(PAD, within(b.top + b.height / 2, context.measureText(yTitle).width, H));
  context.rotate(-Math.PI / 2);
  context.fillText(yTitle, 0, 0);
  context.restore();
  // The titles and the tick labels as drawn, for the tests.
  if (base.value !== undefined) {
    base.value.dataset['titles'] = JSON.stringify([xTitle, yTitle]);
    base.value.dataset['ticks'] = JSON.stringify([xLabels.map((t) => tickLabel(t, xTicks.unit)), yLabels.map((t) => tickLabel(t, yTicks.unit))]);
  }
}

/**
 * An axis title, "Query <ID> (<unit>)". A protein axis against a nucleotide one says that it is
 * drawn at 3 nt per aa (S13b decision 26), unless the 120 px minimum changed its scale (the note
 * under the plot then says so). Where the room is short, the ID is cut and the unit kept (W4b
 * screen review M3: a phone lost the "(kbp)" of a long subject ID), and where even the cut ID
 * leaves no room for the note, the note is dropped and the unit kept (BLASTX: a short protein
 * subject against a long query has a short vertical axis).
 */
function axisTitle(context: CanvasRenderingContext2D, role: string, id: string, unit: string, weight: number, room: number): string {
  const noted = ` (${unit}${scaleNote(weight)})`;
  const tail = context.measureText(`${role} …${noted}`).width <= room ? noted : ` (${unit})`;
  return fitId(context, `${role} `, id, tail, room);
}

/** The hovered HSP drawn thicker, and the selected one wider on its halo. */
function drawOverlay(): void {
  const context = prepare(overlay.value);
  if (context === null) return;
  context.clearRect(0, 0, canvasWidth.value, canvasHeight.value);
  const b = box.value;
  context.save();
  context.beginPath();
  context.rect(b.left, b.top, b.width, b.height);
  context.clip();
  context.lineCap = 'round';
  const chosen = selectedIndex.value;
  if (hovered >= 0 && hovered !== chosen && hovered < segments.value.list.length) stroke(context, hovered, colorOf(hovered), 4);
  if (chosen >= 0) {
    stroke(context, chosen, HALO, 9);
    stroke(context, chosen, colorOf(chosen), 3.5);
  }
  context.restore();
}

const colorOf = (i: number): string => COLORS[ORIENTATIONS[segments.value.batch[i]! >> 2]!];

function stroke(context: CanvasRenderingContext2D, i: number, color: string, width: number): void {
  const [ax, ay, bx, by] = ends(i);
  context.strokeStyle = color;
  context.lineWidth = width;
  context.beginPath();
  segmentPath(context, ax, ay, bx, by);
  context.stroke();
}

/** A line, or a short dash where the HSP is shorter than a pixel or two (a dot with round caps). */
function segmentPath(context: CanvasRenderingContext2D, ax: number, ay: number, bx: number, by: number): void {
  if (Math.abs(bx - ax) + Math.abs(by - ay) < 1.5) {
    const [mx, my] = [(ax + bx) / 2, (ay + by) / 2];
    context.moveTo(mx - 1.5, my);
    context.lineTo(mx + 1.5, my);
  } else {
    context.moveTo(ax, ay);
    context.lineTo(bx, by);
  }
}

/** The major ticks that carry a label: every one, or every second, third… where labels would collide. */
function labelled(context: CanvasRenderingContext2D, ticks: AxisTicks, pxPerLetter: number): number[] {
  if (ticks.major.length < 2) return [...ticks.major];
  const widest = Math.max(...ticks.major.map((t) => context.measureText(tickLabel(t, ticks.unit)).width));
  const stride = Math.max(1, Math.ceil((widest + 10) / (ticks.steps.major * pxPerLetter)));
  return ticks.major.filter((t) => Math.round(t / ticks.steps.major) % stride === 0);
}

/** The centre of a text `width` px wide at `at`, moved so that the text stays within 0..`room` (2 px to spare). */
const within = (at: number, width: number, room: number): number => Math.max(width / 2 + 2, Math.min(room - width / 2 - 2, at));

/** `head`, `id` and `tail` in `room` px: the ID cut with an ellipsis where needed, else the whole text cut. */
function fitId(context: CanvasRenderingContext2D, head: string, id: string, tail: string, room: number): string {
  const whole = `${head}${id}${tail}`;
  if (context.measureText(whole).width <= room) return whole;
  let [low, high] = [0, id.length];
  while (low < high) {
    const mid = Math.ceil((low + high) / 2);
    if (context.measureText(`${head}${id.slice(0, mid)}…${tail}`).width <= room) low = mid;
    else high = mid - 1;
  }
  const cut = `${head}${id.slice(0, low)}…${tail}`;
  return context.measureText(cut).width <= room ? cut : fit(context, whole, room);
}

/** A text cut with an ellipsis to `room` px. */
function fit(context: CanvasRenderingContext2D, text: string, room: number): string {
  if (context.measureText(text).width <= room) return text;
  let [low, high] = [0, text.length];
  while (low < high) {
    const mid = Math.ceil((low + high) / 2);
    if (context.measureText(`${text.slice(0, mid)}…`).width <= room) low = mid;
    else high = mid - 1;
  }
  return `${text.slice(0, low)}…`;
}

/** The ends of an HSP's line in CSS pixels of the canvas, in a view. */
function ends(i: number, v = view.value): [number, number, number, number] {
  const s = segments.value;
  const b = box.value;
  return [toPixelX(s.x0[i]!, v, b), toPixelY(s.y0[i]!, v, b), toPixelX(s.x1[i]!, v, b), toPixelY(s.y1[i]!, v, b)];
}

/** The HSP whose line, as the frame shows it, is nearest to a point of the plot, within `reach` px, or -1. */
function pick(x: number, y: number, reach = PICK_PX): number {
  return pickLine(x, y, segments.value.list.length, (i) => ends(i), box.value, reach);
}

// --- zoom, pan and selection ---------------------------------------------------------------------

const centre = (v: View) => ({ x: (v.x0 + v.x1) / 2, y: (v.y0 + v.y1) / 2 });

function zoom(factor: number, at = centre(current())): void {
  setView(zoomView(current(), factor, at, extent.value));
}

function pan(dxPx: number, dyPx: number): void {
  const v = current();
  const b = box.value;
  setView(panView(v, (-dxPx / b.width) * (v.x1 - v.x0), (-dyPx / b.height) * (v.y1 - v.y0), extent.value));
}

function zoomToSelected(): void {
  const i = selectedIndex.value;
  if (i < 0) return;
  const s = segments.value;
  setView(frameRange({ x0: s.x0[i]!, x1: s.x1[i]!, y0: s.y0[i]!, y1: s.y1[i]! }, extent.value));
}

/** The position (query, subject) under a point of the canvas, kept inside the plot. */
function positionAt(x: number, y: number): { x: number; y: number } {
  const v = current();
  const b = box.value;
  const cx = Math.max(b.left, Math.min(b.left + b.width, x));
  const cy = Math.max(b.top, Math.min(b.top + b.height, y));
  return { x: fromPixelX(cx, v, b), y: fromPixelY(cy, v, b) };
}

/** The wheel zooms only with Ctrl or ⌘ held (a trackpad's pinch also holds Ctrl); otherwise the page scrolls. */
function onWheel(event: WheelEvent): void {
  if (!event.ctrlKey && !event.metaKey) return;
  event.preventDefault();
  const { x, y } = canvasPoint(event);
  zoom(event.deltaY < 0 ? 1.25 : 0.8, positionAt(x, y));
}

function canvasPoint(event: MouseEvent): { x: number; y: number } {
  const rect = base.value!.getBoundingClientRect();
  return { x: event.clientX - rect.left, y: event.clientY - rect.top };
}
function onPointerDown(event: PointerEvent): void {
  // A line chosen with the pointer is not told as n and p's (its popup shows it).
  stepped.value = false;
  const touch = event.pointerType === 'touch';
  // A second finger makes a pinch, the page's (touch-action): the first finger neither moves the plot nor taps.
  if (touch && drag !== undefined && drag.id !== event.pointerId) {
    drag = undefined;
    return;
  }
  drag = { x: event.clientX, y: event.clientY, moved: false, id: event.pointerId, touch };
  base.value?.setPointerCapture(event.pointerId);
}
/**
 * A press that moves drags the plot. A finger moves it only when it first moves more sideways than
 * up or down: one moving up or down scrolls the page (touch-action: pan-y), and the plot leaves it
 * from its first move, before the browser takes the finger with a pointercancel (WA2-AX-10: the
 * plot moved with the page by 7 to 10 % of its view).
 */
function onPointerMove(event: PointerEvent): void {
  pointer = canvasPoint(event);
  hoverDirty = true;
  if (drag !== undefined && drag.id === event.pointerId) {
    const dx = event.clientX - drag.x;
    const dy = event.clientY - drag.y;
    if (!drag.moved && Math.hypot(dx, dy) >= (drag.touch ? TOUCH_DRAG_PX : DRAG_PX)) {
      if (drag.touch && Math.abs(dx) <= Math.abs(dy)) drag = undefined;
      else drag.moved = true;
    }
    if (drag?.moved) {
      pan(dx, dy);
      drag.x = event.clientX;
      drag.y = event.clientY;
      return;
    }
  }
  schedule(false);
}
/** A press that did not move clicks: on a line it selects the HSP and opens its popup, elsewhere it closes the popup. */
function onPointerUp(event: PointerEvent): void {
  if (drag === undefined || drag.id !== event.pointerId) return;
  const { moved, touch } = drag;
  drag = undefined;
  hoverDirty = true;
  schedule(false);
  if (moved) return;
  const { x, y } = canvasPoint(event);
  const i = pick(x, y, touch ? TOUCH_PICK_PX : PICK_PX);
  if (i < 0) {
    popupOpen.value = false;
    return;
  }
  const id = segments.value.list[i]!.id;
  props.results.selectHsp(id);
  popupOpen.value = true;
  revealPopup = true;
}
function onPointerLeave(): void {
  pointer = undefined;
  hoverDirty = true;
  schedule(false);
}

// The canvas keeps its place while the reader is at the plot (keep-in-place.ts, the reader's place: the pointer over the
// plot, or the focus in it, and the canvas on the screen), as the views above it follow what is chosen on it (a line, n
// and p, a subject: the Alignments show the HSP's Range, the subject's heading, the alignment as it is read).
usePreferredPlace({ region: () => figure.value, anchor: () => base.value });

function step(offset: number): void {
  const list = hsps.value;
  if (list.length === 0) return;
  const id = props.state.hsp;
  const at = id === undefined ? -1 : list.findIndex((hsp) => sameHsp(hsp.id, id));
  const next = list[(Math.max(0, at) + offset + list.length) % list.length]!;
  props.results.selectHsp(next.id);
}

function onKey(event: KeyboardEvent): void {
  if (event.ctrlKey || event.metaKey || event.altKey) return;
  const actions: Record<string, () => void> = {
    '+': () => zoom(1.25),
    '=': () => zoom(1.25),
    '-': () => zoom(0.8),
    '0': () => setView(fullView(extent.value)),
    ArrowLeft: () => pan(40, 0),
    ArrowRight: () => pan(-40, 0),
    ArrowUp: () => pan(0, 40),
    ArrowDown: () => pan(0, -40),
    n: () => {
      stepped.value = true;
      step(1);
    },
    p: () => {
      stepped.value = true;
      step(-1);
    },
    Enter: () => openPopup(true),
  };
  if (event.key === 'Escape' && popupOpen.value) actions.Escape = () => closePopup(false);
  const action = actions[event.key];
  if (action === undefined) return;
  event.preventDefault();
  action();
}

// --- the HSP popup -------------------------------------------------------------------------------

const popupOpen = ref(false);
/** The popup's top right of the plot (placePopup); its left is always past the canvas. */
const popupTop = ref(0);
/**
 * The popup's height when it was last placed right of the plot, for the pair shown: kept, so that a
 * popup taller than the canvas stays under the plot whatever the scroll bar that this makes or ends
 * does to the stage's width.
 */
const popupHeight = ref(0);
const rootFontPx = Number.parseFloat(getComputedStyle(document.documentElement).fontSize) || 16;
/**
 * The popup is never over the plot, where it covered other lines and took their clicks (WA-RS-02):
 * it is right of the plot where the stage has room for it and the canvas is as tall as it, else under
 * the plot in the page's flow (phones, plots as wide as the stage, and short plots).
 */
const popupBelow = computed(
  () => popupHeight.value > canvasHeight.value || stageWidth.value - canvasWidth.value < POPUP_GAP_PX + POPUP_MAX_REM * rootFontPx,
);
/** The popup just opened: once placed, it is scrolled into view (a long plot may put it past the screen's edge). */
let revealPopup = false;

/** Opens the popup of the selected HSP; opened from the keyboard, the focus moves into it. */
function openPopup(byKeyboard: boolean): void {
  if (selected.value === undefined) return;
  stepped.value = false;
  popupOpen.value = true;
  revealPopup = true;
  schedule(false);
  if (byKeyboard) void nextTick(() => popup.value?.focus({ preventScroll: true }));
}

/** Closes the popup; closed from inside it, the focus goes back to the plot. */
function closePopup(refocus: boolean): void {
  popupOpen.value = false;
  if (refocus) base.value?.focus({ preventScroll: true });
}

function onPopupKey(event: KeyboardEvent): void {
  if (event.ctrlKey || event.metaKey || event.altKey) return;
  if (event.key === 'Escape') {
    event.preventDefault();
    closePopup(true);
  } else if (event.key === 'n' || event.key === 'p') {
    event.preventDefault();
    step(event.key === 'n' ? 1 : -1);
  }
}

/** Hands the HSP to the results screen, which shows its Range in the Alignments; the popup closes. */
function showAlignment(): void {
  const hsp = selected.value;
  if (hsp === undefined) return;
  popupOpen.value = false;
  emit('show-alignment', hsp.id);
}

const selectedAdded = computed(() => selected.value !== undefined && allInCandidates(props.inCandidates, [selected.value.id]));
const { add, refusedAt } = useAddToCandidates(props, selected);
/** Adds the selected HSP to the candidates; the popup stays open. */
function addSelected(): void {
  const hsp = selected.value;
  if (hsp !== undefined && !selectedAdded.value) add([hsp.id]);
}

/**
 * Puts the popup right of the plot level with the middle of the selected line's part in the frame
 * (a line out of view counts as the point of the frame nearest to its middle), within the canvas's
 * height; a popup taller than the canvas goes under the plot (popupBelow). A popup that just opened
 * is then scrolled into view.
 */
function placePopup(): void {
  const element = popup.value;
  const i = selectedIndex.value;
  if (!popupOpen.value || element === undefined || i < 0) return;
  if (!popupBelow.value) {
    const height = element.offsetHeight;
    if (height !== popupHeight.value) popupHeight.value = height;
    // Under the plot from the next frame on, which then scrolls it into view.
    if (height > canvasHeight.value) return schedule(false);
    const [ax, ay, bx, by] = ends(i);
    const b = box.value;
    const seen = clipToBox(ax, ay, bx, by, b);
    const middle = seen === undefined ? Math.max(b.top, Math.min(b.top + b.height, (ay + by) / 2)) : (seen[1] + seen[3]) / 2;
    const top = Math.round(Math.max(0, Math.min(canvasHeight.value - height, middle - height / 2)));
    if (top !== popupTop.value) popupTop.value = top;
  }
  if (revealPopup) {
    revealPopup = false;
    element.scrollIntoView({ block: 'nearest' });
  }
}

// --- life cycle ----------------------------------------------------------------------------------

// The observer reads the stage's width from its ruler, an empty line as wide as the stage, whose height the plot never
// changes. It observed the stage itself, which is as tall as the plot: the width it set changed the square plot's
// height, and so the stage's, in the same frame, and every change of the window's width ended with "ResizeObserver loop
// completed with undelivered notifications." (line WQA's sweep 2, S2-2, 2026-11-20). The ruler's width is the page's,
// and the plot's height decides whether the page scrolls: where scroll bars take space, the page's width followed the
// plot until the page always kept its scroll bar (styles.css, html; S2-2 review M1).
let observer: ResizeObserver | undefined;
let viewObserver: IntersectionObserver | undefined;
let mounted = false;
onMounted(() => {
  mounted = true;
  observer = new ResizeObserver((entries) => {
    const next = Math.floor(entries[0]?.contentRect.width ?? stageWidth.value);
    if (next > 0 && next !== stageWidth.value) stageWidth.value = next;
  });
  if (ruler.value !== undefined) {
    // A plot mounted in a hidden pane has no width (display: none): it is drawn once its observer finds it shown, at
    // the width that its ruler then has, never at a width made up for it.
    const width = Math.floor(ruler.value.getBoundingClientRect().width);
    if (width > 0) stageWidth.value = Math.max(200, width);
    else inView = false;
    observer.observe(ruler.value);
  }
  viewObserver = new IntersectionObserver(
    (entries) => {
      const visible = entries.some((entry) => entry.isIntersecting);
      inView = visible;
      if (visible && pendingDraw) {
        pendingDraw = false;
        schedule(false);
      }
    },
    { rootMargin: '50px 0px' },
  );
  if (figure.value !== undefined) viewObserver.observe(figure.value);
  base.value?.addEventListener('wheel', onWheel, { passive: false });
  schedule(true);
  // The first frame is drawn once Vue has applied the measured canvas size, before the browser shows the canvas blank.
  void nextTick(() => {
    if (!mounted || !inView) return;
    if (frame !== 0) {
      cancelAnimationFrame(frame);
      frame = 0;
    }
    render();
  });
});
onUnmounted(() => {
  mounted = false;
  observer?.disconnect();
  viewObserver?.disconnect();
  base.value?.removeEventListener('wheel', onWheel);
  if (frame !== 0) cancelAnimationFrame(frame);
});

// A new pair starts from the whole of both sequences, without a popup. (A key, not a getter of
// an array: a new array on every change of the state would count as a new pair.)
const pair = computed(() => [props.state.runId, props.state.qIdx, props.state.sIdx, extent.value.x, extent.value.y].join('|'));
watch(pair, () => {
  view.value = fullView(extent.value);
  pendingView = undefined;
  popupOpen.value = false;
  popupHeight.value = 0;
  schedule(true);
});
watch([segments, box, canvasWidth, units, queryId, subjectId], () => {
  hovered = -1;
  hoverDirty = pointer !== undefined;
  schedule(true);
});
// The popup follows the selection (n and p move it); with nothing selected it closes.
watch([selectedIndex, popupOpen], () => {
  if (selectedIndex.value < 0) popupOpen.value = false;
  schedule(false);
});

/** Midpoints and ends of the drawn HSPs in CSS pixels of the canvas, for tests (at most 200). */
const targets = computed(() => {
  const v = view.value;
  const list = segments.value.list;
  const out: { hsp: string; x: number; y: number; ends: number[] }[] = [];
  for (let i = 0; i < Math.min(200, list.length); i++) {
    const [ax, ay, bx, by] = ends(i, v);
    out.push({
      hsp: `${list[i]!.id.qIdx}:${list[i]!.id.rank}`,
      x: Math.round((ax + bx) / 2),
      y: Math.round((ay + by) / 2),
      ends: [ax, ay, bx, by].map((n) => Math.round(n * 10) / 10),
    });
  }
  return JSON.stringify(out);
});
const viewText = computed(() => [view.value.x0, view.value.x1, view.value.y0, view.value.y1].map((n) => Math.round(n)).join(','));

function pickSubject(event: Event): void {
  const sIdx = Number((event.target as HTMLSelectElement).value);
  props.results.selectSubject(sIdx);
}
</script>

<template>
  <figure ref="figure" class="dot-plot" data-testid="dotplot">
    <div class="plot-tools tool-band">
      <label class="plot-subject">
        <span>Subject</span>
        <select data-testid="dotplot-subject" @change="pickSubject">
          <option v-for="s in state.subjects" :key="s.sIdx" :value="s.sIdx" :selected="s.sIdx === state.sIdx">
            {{ s.first.sseqid }} · {{ withUnit(formatCount(s.length), units.subject) }} · {{ formatCounted(s.hspCount, 'HSP') }}
          </option>
        </select>
      </label>
      <button type="button" data-testid="dotplot-zoom-in" @click="zoom(1.5)">Zoom in</button>
      <button type="button" data-testid="dotplot-zoom-out" @click="zoom(1 / 1.5)">Zoom out</button>
      <button type="button" data-testid="dotplot-zoom-hsp" :disabled="!selected" @click="zoomToSelected">Zoom to HSP</button>
      <button type="button" data-testid="dotplot-reset" @click="setView(fullView(extent))">Whole sequences</button>
    </div>
    <figcaption class="plot-caption">
      <span class="plot-title" data-testid="dotplot-title">Plot of {{ queryId }} vs {{ subjectId }}</span>
      <span class="muted small"
        >Query {{ queryId }} ({{ withUnit(formatCount(queryLength), units.query) }}) against subject {{ subjectId }} ({{ withUnit(formatCount(subjectLength), units.subject) }}).</span
      >
    </figcaption>
    <div class="plot-stage">
      <div ref="ruler" class="plot-ruler" />
      <!-- As tall as the canvas, and the popup when it is under the plot. -->
      <div class="plot-layers" :style="{ width: `${canvasWidth}px` }">
        <canvas
          ref="base"
          class="plot-base"
          tabindex="0"
          role="application"
          :aria-label="`Dot plot of ${segments.list.length} HSPs. Use + and -, or Ctrl or ⌘ and the mouse wheel, to zoom; the arrow keys to move; n and p to select the next or previous HSP; Enter to show the selected HSP, and Escape to close it.`"
          :style="{ width: `${canvasWidth}px`, height: `${canvasHeight}px` }"
          data-testid="dotplot-canvas"
          :data-segments="segments.list.length"
          :data-selected="selected ? `${selected.id.qIdx}:${selected.id.rank}` : ''"
          :data-view="viewText"
          :data-plot="`${size.width}x${size.height}`"
          :data-targets="targets"
          @pointerdown="onPointerDown"
          @pointermove="onPointerMove"
          @pointerup="onPointerUp"
          @pointercancel="drag = undefined"
          @pointerleave="onPointerLeave"
          @keydown="onKey"
          @blur="stepped = false"
        />
        <canvas ref="overlay" class="plot-overlay" aria-hidden="true" :style="{ width: `${canvasWidth}px`, height: `${canvasHeight}px` }" />
        <dialog
          v-if="popupOpen && selected"
          ref="popup"
          open
          class="plot-popup"
          :class="popupBelow ? 'below' : 'right'"
          tabindex="-1"
          :aria-labelledby="popupTitle"
          data-testid="dotplot-popup"
          :data-hsp="`${selected.id.qIdx}:${selected.id.rank}`"
          :data-place="popupBelow ? 'below' : 'right'"
          :style="popupBelow ? undefined : { left: `${canvasWidth + POPUP_GAP_PX}px`, top: `${popupTop}px` }"
          @keydown="onPopupKey"
        >
          <div aria-live="polite">
            <h4 :id="popupTitle">HSP {{ selected.id.rank + 1 }}</h4>
            <dl class="plot-popup-fields">
              <dt>Bit score</dt>
              <dd data-field="bitscore">{{ selected.fields.bitscore }}</dd>
              <dt>E value</dt>
              <dd data-field="evalue">{{ selected.fields.evalue }}</dd>
              <dt>Identity (%)</dt>
              <dd data-field="pident">{{ selected.fields.pident }}</dd>
              <dt>Query</dt>
              <dd data-field="query">{{ withUnit(`${selected.fields.qstart}–${selected.fields.qend}`, units.query) }}</dd>
              <dt>Subject</dt>
              <dd data-field="subject">{{ withUnit(`${selected.fields.sstart}–${selected.fields.send}`, units.subject) }}</dd>
              <template v-if="framesLabel(selected)">
                <dt>{{ framesLabel(selected) }}</dt>
                <dd data-field="frames">{{ framesText(selected, ' / ') }}</dd>
              </template>
              <dt>Orientation</dt>
              <dd data-field="orientation">{{ ORIENTATION_TEXT[selected.orientation] }}</dd>
            </dl>
          </div>
          <div class="plot-popup-actions">
            <button type="button" data-testid="dotplot-popup-alignment" @click="showAlignment">Show alignment</button>
            <button type="button" :aria-disabled="selectedAdded || undefined" data-testid="dotplot-popup-add" @click="addSelected">
              {{ selectedAdded ? 'In candidates' : 'Add to candidates' }}
            </button>
            <button type="button" data-testid="dotplot-popup-close" @click="closePopup(true)">Close</button>
          </div>
          <p v-if="refusedAt()" class="error" data-testid="dotplot-popup-add-problem">{{ refusedAt() }}</p>
        </dialog>
      </div>
    </div>
    <p v-if="!size.toScale" class="muted small plot-note" data-testid="dotplot-scale-note">
      Axes not to scale.
    </p>
    <ul class="plot-legend">
      <li><span class="plot-swatch" :style="{ background: COLORS.forward }" />Forward</li>
      <li><span class="plot-swatch" :style="{ background: COLORS.reverse }" />Reverse</li>
      <li v-if="hasUnknown"><span class="plot-swatch" :style="{ background: COLORS.unknown }" />One letter: strand unknown</li>
      <li class="plot-legend-group">
        Identity (%, whole part):
        <span v-for="item in IDENTITY_CLASSES" :key="item.label" class="plot-legend-item"
          ><span class="plot-swatch" :style="{ background: COLORS.forward, opacity: item.opacity }" />{{ item.label }}</span
        >
      </li>
      <li v-if="selected" data-testid="dotplot-legend-selected"><span class="plot-swatch plot-swatch-selected" />Selected HSP</li>
    </ul>
    <p v-if="selected" class="muted small" data-testid="dotplot-selected">{{ selectedText }}</p>
    <p class="visually-hidden" aria-live="polite" data-testid="dotplot-spoken">{{ stepped && !popupOpen ? selectedText : '' }}</p>
  </figure>
</template>
