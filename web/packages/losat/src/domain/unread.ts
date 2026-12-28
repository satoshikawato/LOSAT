/**
 * Whether the data of a `message` event says that the message arrived but could not be read, for one because the browser had
 * no memory for its copy. WebKit and Firefox give a `messageerror` event for such a message. Chromium reads a message when
 * its `data` is asked for, and gives null in a `message` event (seen in Chromium and WebKit, 2026-12-27; Firefox by its
 * source). No message of LOSAT's workers is null or undefined, so each side takes this as it takes a `messageerror`.
 */
export function isUnread(data: unknown): data is null | undefined {
  return data === null || data === undefined;
}
