// The words of a failure (domain/failure.ts): failureText and toError never throw, whatever a reason is (line WQA's D49b,
// 2026-12-04): a failure path that reports a reason must not itself throw.
import { describe, expect, it } from 'vitest';
import { failureName, failureString, failureText, isInstanceOf, toError, UNREADABLE_FAILURE } from '../src/domain/index.ts';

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
    ['an object without a prototype', noPrototype],
  ])('does not throw for %s', (_label, make) => {
    expect(failureText(make())).toEqual({ name: 'Error', message: UNREADABLE_FAILURE });
  });

  it('keeps the message of an Error whose name getter throws, and the name of one whose message getter throws', () => {
    expect(failureText(throwingName())).toEqual({ name: 'Error', message: 'x' });
    expect(failureText(throwingMessage())).toEqual({ name: 'Error', message: UNREADABLE_FAILURE });
    const named = Object.defineProperty(new RangeError('x'), 'message', {
      get: () => {
        throw new Error('getter');
      },
    });
    expect(failureText(named)).toEqual({ name: 'RangeError', message: UNREADABLE_FAILURE });
  });
});

describe('failureString', () => {
  it('is String(reason): "Name: message" for an Error', () => {
    expect(failureString(new RangeError('too far'))).toBe('RangeError: too far');
    expect(failureString('plain')).toBe('plain');
    expect(failureString(null)).toBe('null');
  });

  it.each([
    ['a revoked Proxy', revoked],
    ['an object without a prototype', noPrototype],
    ['an Error whose message getter throws', throwingMessage],
  ])('does not throw for %s', (_label, make) => {
    expect(failureString(make())).toBe(UNREADABLE_FAILURE);
  });
});

describe('failureName and isInstanceOf', () => {
  it('read the name of an object, and never throw', () => {
    expect(failureName(new RangeError('x'))).toBe('RangeError');
    expect(failureName({ name: 'NotFoundError' })).toBe('NotFoundError');
    expect(failureName('NotFoundError')).toBeUndefined();
    expect(failureName(null)).toBeUndefined();
    expect(failureName(revoked())).toBeUndefined();
    expect(failureName(throwingName())).toBeUndefined();
    // A function reason has a name too (as the old `?.name` reads gave).
    expect(failureName(function NotFoundError() {})).toBe('NotFoundError');
    expect(isInstanceOf(new TypeError('x'), Error)).toBe(true);
    expect(isInstanceOf('x', Error)).toBe(false);
    expect(isInstanceOf(revoked(), Error)).toBe(false);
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
