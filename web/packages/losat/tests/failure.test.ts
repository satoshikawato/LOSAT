// The words of a failure (domain/failure.ts): failureText and toError never throw, whatever a reason is (line WQA's D49b,
// 2026-12-04): a failure path that reports a reason must not itself throw.
import { describe, expect, it } from 'vitest';
import { failureText, toError, UNREADABLE_FAILURE } from '../src/domain/index.ts';

const revoked = (): object => {
  const { proxy, revoke } = Proxy.revocable({}, {});
  revoke();
  return proxy;
};
const throwingMessage = (): Error =>
  Object.defineProperty(new Error('x'), 'message', {
    get: () => {
      throw new Error('getter');
    },
  });
const throwingName = (): Error =>
  Object.defineProperty(new Error('x'), 'name', {
    get: () => {
      throw new Error('getter');
    },
  });
const noPrototype = (): object => Object.create(null) as object;

describe('failureText', () => {
  it('reads an Error, a string, null and an object', () => {
    expect(failureText(new RangeError('too far'))).toEqual({ name: 'RangeError', message: 'too far' });
    expect(failureText('plain')).toEqual({ name: 'Error', message: 'plain' });
    expect(failureText(null)).toEqual({ name: 'Error', message: 'null' });
    expect(failureText({ a: 1 })).toEqual({ name: 'Error', message: '[object Object]' });
  });

  it.each([
    ['a revoked Proxy', revoked],
    ['an Error whose message getter throws', throwingMessage],
    ['an Error whose name getter throws', throwingName],
    ['an object without a prototype', noPrototype],
  ])('does not throw for %s', (_label, make) => {
    expect(failureText(make())).toEqual({ name: 'Error', message: UNREADABLE_FAILURE });
  });
});

describe('toError', () => {
  it('returns an Error itself', () => {
    const error = new TypeError('kept');
    expect(toError(error)).toBe(error);
  });

  it('makes an Error of the words of any other reason', () => {
    expect(toError('plain').message).toBe('plain');
    expect(toError(null).message).toBe('null');
    expect(toError('plain')).toBeInstanceOf(Error);
  });

  it('keeps an Error whose getters throw (it is an Error), without reading it', () => {
    const error = throwingMessage();
    expect(toError(error)).toBe(error);
  });

  it.each([
    ['a revoked Proxy', revoked],
    ['an object without a prototype', noPrototype],
  ])('does not throw for %s and gives UNREADABLE_FAILURE', (_label, make) => {
    const error = toError(make());
    expect(error).toBeInstanceOf(Error);
    expect(error.message).toBe(UNREADABLE_FAILURE);
  });
});
