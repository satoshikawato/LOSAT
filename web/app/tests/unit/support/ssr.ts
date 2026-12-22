// Draws a component to HTML in Node (Vue's server renderer) and reads what a user would see in
// its boxes: the tests of a form whose state lives in a draft, without a browser.
import { createSSRApp, type Component } from 'vue';
import { renderToString } from 'vue/server-renderer';
import { expect } from 'vitest';
import type { ParameterField as FieldSpec } from '../../../src/domain/programs';
import type { FormModel } from '../../../src/ui/form-model';
import ParameterField from '../../../src/ui/ParameterField.vue';

/** The HTML of a component drawn with these props. */
export function renderHtml(component: Component, props: Record<string, unknown>): Promise<string> {
  return renderToString(createSSRApp(component, props));
}

/** The HTML of one form row (ParameterField) of a form model. */
export function renderField(model: FormModel, field: FieldSpec): Promise<string> {
  return renderHtml(ParameterField, { model, field });
}

/** The form model's field of an option, as its form shows it. */
export function modelField(model: FormModel, flag: string): FieldSpec {
  const field = (model.sections ?? []).flatMap((section) => section.fields).find((f) => f.flag === flag);
  expect(field, `expected a field of ${flag} in the form`).toBeDefined();
  return field!;
}

/** What a user sees of one option's row: the box's text, its placeholder, and whether it is marked changed (♦). */
export async function shownField(model: FormModel, flag: string, testid: string): Promise<{ value: string; placeholder?: string; changed: boolean }> {
  const html = await renderField(model, modelField(model, flag));
  const placeholder = inputPlaceholder(html, testid);
  return { value: inputValue(html, testid), ...(placeholder === undefined ? {} : { placeholder }), changed: html.includes('changed-mark') };
}

/** The `<input>` tag with this test ID. */
export function inputTag(html: string, testid: string): string {
  const match = new RegExp(`<input\\b[^>]*data-testid="${testid}"[^>]*>`).exec(html);
  expect(match, `expected <input data-testid="${testid}"> in ${html}`).not.toBeNull();
  return match![0];
}

/** The text in the `<input>` with this test ID ('' for an empty box). */
export function inputValue(html: string, testid: string): string {
  const tag = inputTag(html, testid);
  const value = /\bvalue="([^"]*)"/.exec(tag);
  if (value !== null) return value[1]!;
  if (/\bvalue(?:\s|>)/.test(tag)) return '';
  throw new Error(`expected a value attribute on ${tag}`);
}

/** The placeholder of the `<input>` with this test ID. */
export function inputPlaceholder(html: string, testid: string): string | undefined {
  return /\bplaceholder="([^"]*)"/.exec(inputTag(html, testid))?.[1];
}

/** The text of the `<option>` with this test ID. */
export function optionText(html: string, testid: string): string {
  const match = new RegExp(`<option\\b[^>]*data-testid="${testid}"[^>]*>([^<]*)</option>`).exec(html);
  expect(match, `expected <option data-testid="${testid}"> in ${html}`).not.toBeNull();
  return match![1]!.trim();
}
