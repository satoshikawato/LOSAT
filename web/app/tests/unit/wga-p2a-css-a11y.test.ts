// Checks the CSS tokens, contrast, layout clipping, target sizes, forced-colors, reduced-motion,
// non-orphaned label references, and safe dialog initial focus introduced by WGA-P2A.
import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { describe, expect, it } from 'vitest';

const uiDir = resolve(import.meta.dirname, '../../src/ui');
const stylesCss = readFileSync(resolve(uiDir, 'styles.css'), 'utf8');
const plotsCss = readFileSync(resolve(uiDir, 'plots.css'), 'utf8');
const formatArchiveVue = readFileSync(resolve(uiDir, 'FormatArchivePanel.vue'), 'utf8');
const toolInputsVue = readFileSync(resolve(uiDir, 'ToolInputs.vue'), 'utf8');
const toolCountsPickerVue = readFileSync(resolve(uiDir, 'ToolCountsPicker.vue'), 'utf8');
const replaceDialogVue = readFileSync(resolve(uiDir, 'ReplaceCountsDialog.vue'), 'utf8');

const rootBlock = stylesCss.slice(stylesCss.indexOf(':root {'), stylesCss.indexOf('\n}', stylesCss.indexOf(':root {')));

function ruleBlock(css: string, selectorPattern: RegExp): string {
  const match = selectorPattern.exec(css);
  expect(match, `expected selector matching ${selectorPattern}`).not.toBeNull();
  const start = match!.index;
  const open = css.indexOf('{', start);
  let depth = 1;
  let i = open + 1;
  while (i < css.length && depth > 0) {
    if (css[i] === '{') depth += 1;
    else if (css[i] === '}') depth -= 1;
    i += 1;
  }
  return css.slice(open, i);
}

describe('WGA-P2A CSS tokens, contrast, motion, forced-colors and target sizes', () => {
  it('defines --mono in :root and uses var(--mono) across monospace surfaces', () => {
    expect(rootBlock).toMatch(/--mono:\s*ui-monospace,\s*SFMono-Regular,\s*Menlo,\s*Consolas,\s*monospace;/);
    expect(stylesCss).not.toMatch(/font-family:\s*ui-monospace,\s*monospace;/);
    expect(ruleBlock(stylesCss, /\bcode\s*\{/)).toContain('font-family: var(--mono);');
    expect(ruleBlock(stylesCss, /textarea,\s*\npre\.output\s*\{/)).toContain('font-family: var(--mono);');
    expect(ruleBlock(stylesCss, /\.head pre\s*\{/)).toContain('font-family: var(--mono);');
    expect(ruleBlock(stylesCss, /\.record-id\s*\{/)).toContain('font-family: var(--mono);');
    expect(ruleBlock(stylesCss, /\.bf-paste-area\s*\{/)).toContain('font-family: var(--mono);');
  });

  it('uses #006fae for --accent and replaces stale blue shadow RGB values', () => {
    expect(rootBlock).toMatch(/--accent:\s*#006fae;/i);
    expect(stylesCss).not.toContain('rgba(37, 99, 235,');
    expect(stylesCss).not.toContain('rgba(0, 114, 178,');
    expect(ruleBlock(stylesCss, /\.region-selection\s*\{/)).toContain('rgba(0, 111, 174, 0.4)');
    expect(ruleBlock(stylesCss, /\.primary-action,\s*\n\.filter-submit\s*\{/)).toContain('rgba(0, 111, 174, 0.3)');
  });

  it('applies tabular-nums to dynamic progress lines and numeric counters', () => {
    for (const pattern of [
      /\.example-line\s*\{/,
      /\.counts-line\s*\{/,
      /\.source\[data-status='indexing'\],\s*\n\.source-status\s*\{/,
      /\.record-number\s*\{/,
      /\.pick-meta\s*\{/,
    ]) {
      expect(ruleBlock(stylesCss, pattern)).toContain('font-variant-numeric: tabular-nums;');
    }
    expect(ruleBlock(plotsCss, /\.plot-popup-fields dd\s*\{/)).toContain('font-variant-numeric: tabular-nums;');
  });

  it('sets color-scheme: light, visible .region-bar border, forced-colors rules, and reduced-motion transform reset', () => {
    expect(rootBlock).toContain('color-scheme: light;');

    const regionBar = ruleBlock(stylesCss, /\.region-bar\s*\{/);
    expect(regionBar).toContain('border: 1px solid var(--control-line);');
    expect(regionBar).toContain('box-sizing: border-box;');

    const forcedStyles = ruleBlock(stylesCss, /@media \(forced-colors: active\)\s*\{/);
    expect(forcedStyles).toMatch(/\.region-bar,\s*\n\s*\.help-toggle\s*\{[^}]*border:\s*1px solid CanvasText;/);

    const forcedPlots = ruleBlock(plotsCss, /@media \(forced-colors: active\)\s*\{/);
    expect(forcedPlots).toMatch(/\.graphic-swatch,\s*\n\s*\.plot-swatch\s*\{[^}]*forced-color-adjust:\s*none;/);

    const reducedMotion = ruleBlock(stylesCss, /@media \(prefers-reduced-motion: reduce\)\s*\{/);
    expect(reducedMotion).toMatch(/button:active:not\(:disabled, \[aria-disabled='true'\]\)\s*\{[^}]*transform:\s*none;/);
  });

  it('positions HelpTip row ancestors relatively (.make-db-line and .entry-label)', () => {
    expect(ruleBlock(stylesCss, /\.make-db-line\s*\{/)).toContain('position: relative;');
    expect(ruleBlock(stylesCss, /\.entry-label\s*\{/)).toContain('position: relative;');
  });

  it('enforces 24x24px minimum target sizing across all viewports and non-stretching wrapped tabs', () => {
    expect(ruleBlock(stylesCss, /details > summary\s*\{/)).toContain('min-height: 24px;');

    const helpToggle = ruleBlock(stylesCss, /\.help-toggle\s*\{/);
    expect(helpToggle).toContain('width: 24px;');
    expect(helpToggle).toContain('height: 24px;');

    const linkBtn = ruleBlock(stylesCss, /button\.link\s*\{/);
    expect(linkBtn).toContain('min-height: 24px;');

    expect(ruleBlock(stylesCss, /\.mode label\s*\{/)).toContain('min-height: 24px;');
    expect(ruleBlock(stylesCss, /\.subject-source-option\s*\{/)).toContain('min-height: 24px;');
    expect(ruleBlock(stylesCss, /\.bf-radio-option\s*\{/)).toContain('min-height: 24px;');

    const narrowMedia = ruleBlock(stylesCss, /@media \(max-width: 800px\)\s*\{/);
    expect(narrowMedia).toMatch(/button\.link\s*\{[^}]*min-height:\s*24px;/);
    expect(narrowMedia).toMatch(/\.tabs button\s*\{[^}]*flex:\s*0 1 auto;/);
  });
});

describe('WGA-P2A Vue component accessibility and overflow guards', () => {
  it('wraps #bf-session-select and #bf-outfmt in .select-clip inside FormatArchivePanel.vue', () => {
    expect(formatArchiveVue).toMatch(/<span class="select-clip">\s*<select\s+id="bf-session-select"/);
    expect(formatArchiveVue).toMatch(/<span class="select-clip">\s*<select\s+id="bf-outfmt"/);
    expect(ruleBlock(stylesCss, /\.bf-outfmt-row > \.select-clip\s*\{/)).toContain('min-width: 0;');
  });

  it('avoids orphaned label[for] references in ToolInputs.vue and ToolCountsPicker.vue when no counts exist', () => {
    expect(toolInputsVue).not.toMatch(/<label[^>]+for="wm-(?:convert|ustat)-select"/);
    expect(toolInputsVue).toContain(":is=\"hasCounts ? 'label' : 'span'\"");
    expect(toolInputsVue).toContain(":for=\"hasCounts ? 'wm-convert-select' : undefined\"");
    expect(toolInputsVue).toContain(":for=\"hasCounts ? 'wm-ustat-select' : undefined\"");
    expect(toolInputsVue).toContain(":id=\"hasCounts ? undefined : 'wm-convert-label'\"");
    expect(toolInputsVue).toContain(":id=\"hasCounts ? undefined : 'wm-ustat-label'\"");
    expect(toolCountsPickerVue).toContain(':id="`wm-${prefix}-choose`"');
    expect(toolCountsPickerVue).toContain(':aria-labelledby="hasCounts ? undefined : `wm-${prefix}-choose wm-${prefix}-label`"');
  });

  it('places autofocus on the non-destructive Cancel button in ReplaceCountsDialog.vue', () => {
    expect(replaceDialogVue).toMatch(/<button[^>]*autofocus[^>]*data-testid="replace-counts-cancel"/);
    expect(replaceDialogVue).not.toMatch(/<button[^>]*autofocus[^>]*data-testid="replace-counts-confirm"/);
  });
});
