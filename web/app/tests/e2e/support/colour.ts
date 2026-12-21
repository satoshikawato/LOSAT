// Colours as the browser draws them: a computed colour in any CSS form (rgb(), color(srgb …),
// color-mix()) read back from a canvas, and the page's accent (`--accent` in styles.css).
import { expect, type Page } from '@playwright/test';

/**
 * A CSS colour as 0-255 red, green and blue, and its alpha from 0 to 1 (two decimals). The three are read from the colour
 * drawn without its alpha: a canvas keeps them multiplied by it, in whole numbers, and gives them back up to 1 / alpha
 * away (3 of 255 at an alpha of 0.25 on macOS, where the products are cut, not rounded).
 */
export async function rgba(page: Page, colour: string): Promise<number[]> {
  return page.evaluate((text) => {
    const drawn = (style: string) => {
      const context = document.createElement('canvas').getContext('2d')!;
      context.fillStyle = style;
      context.fillRect(0, 0, 1, 1);
      return context.getImageData(0, 0, 1, 1).data;
    };
    const [r, g, b] = drawn(`rgb(from ${text} r g b / 1)`);
    return [r!, g!, b!, Math.round((drawn(text)[3]! / 255) * 100) / 100];
  }, colour);
}

/** The page's accent colour. */
export async function accent(page: Page): Promise<number[]> {
  return rgba(page, await page.evaluate(() => getComputedStyle(document.documentElement).getPropertyValue('--accent').trim()));
}

/** Expects `colour` to be the accent (within the rounding of its three numbers), at `alpha`. */
export function expectAccent(colour: readonly number[], accentColour: readonly number[], alpha: number, what: string): void {
  for (let i = 0; i < 3; i++) expect(Math.abs(colour[i]! - accentColour[i]!), `${what}: ${colour.join(',')}`).toBeLessThanOrEqual(1);
  expect(colour[3], what).toBeCloseTo(alpha, 1);
}
