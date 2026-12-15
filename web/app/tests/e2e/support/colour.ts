// Colours as the browser draws them: a computed colour in any CSS form (rgb(), color(srgb …),
// color-mix()) read back from a canvas, and the page's accent (`--accent` in styles.css).
import { expect, type Page } from '@playwright/test';

/** A CSS colour as 0-255 red, green and blue, and its alpha from 0 to 1 (two decimals). */
export async function rgba(page: Page, colour: string): Promise<number[]> {
  return page.evaluate((text) => {
    const context = document.createElement('canvas').getContext('2d')!;
    context.fillStyle = text;
    context.fillRect(0, 0, 1, 1);
    const [r, g, b, a] = context.getImageData(0, 0, 1, 1).data;
    return [r!, g!, b!, Math.round((a! / 255) * 100) / 100];
  }, colour);
}

/** The page's accent colour. */
export async function accent(page: Page): Promise<number[]> {
  return rgba(page, await page.evaluate(() => getComputedStyle(document.documentElement).getPropertyValue('--accent').trim()));
}

/** Expects `colour` to be the accent (within a canvas' rounding of a colour with alpha), at `alpha`. */
export function expectAccent(colour: readonly number[], accentColour: readonly number[], alpha: number, what: string): void {
  for (let i = 0; i < 3; i++) expect(Math.abs(colour[i]! - accentColour[i]!), `${what}: ${colour.join(',')}`).toBeLessThanOrEqual(2);
  expect(colour[3], what).toBeCloseTo(alpha, 1);
}
