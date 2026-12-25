// The proxy of the end-to-end tests (tests/e2e/support/network-log.ts) keeps the whole body of each request, whatever it
// answers and however late the body comes: a browser may send it in a packet of its own after the headers. With the site
// down, the proxy ended the connection as the site refused it, before the body had come, and the control test of
// privacy-update.spec.ts missed the marker in it (WebKit, web run 51841355143, 2026-12-26).
import { once } from 'node:events';
import { createServer, type Server } from 'node:http';
import { connect, type AddressInfo } from 'node:net';
import { setTimeout as pause } from 'node:timers/promises';
import { afterEach, beforeEach, describe, expect, it } from 'vitest';
import { Markers, NetworkLog, REPORTS } from '../e2e/support/network-log';
import { E2E_ORIGIN } from '../e2e/support/origin';

const MARKER = 'privatemarkerword';
const MARKER_IN_BODY = { check: 'marker', seenBy: 'proxy', what: expect.stringContaining(`${MARKER} in the body`) as string };

let net: NetworkLog;
let site: Server;
beforeEach(async () => {
  net = await NetworkLog.start(new Markers([MARKER]));
  // A site that answers as soon as the headers have come, and closes the connection.
  site = createServer((_, response) => response.writeHead(405, { Connection: 'close' }).end());
  site.listen(0, '127.0.0.1');
  await once(site, 'listening');
  net.serveFrom(`http://127.0.0.1:${(site.address() as AddressInfo).port}`, []);
});
afterEach(async () => {
  await net.stop();
  site.close();
});

/** Posts `body` to `url` through the proxy, its headers first and the body once the proxy could have answered them; returns the answer. */
async function post(url: string, body: string): Promise<string> {
  const socket = connect(Number(new URL(net.proxy.server).port), '127.0.0.1');
  let answer = '';
  socket.on('data', (chunk: Buffer) => (answer += chunk.toString()));
  // The proxy may have closed the connection as the body is sent.
  socket.on('error', () => undefined);
  const closed = new Promise((resolve) => socket.on('close', resolve));
  socket.write(`POST ${url} HTTP/1.1\r\nHost: ${new URL(url).host}\r\nConnection: close\r\nContent-Length: ${body.length}\r\n\r\n`);
  await Promise.race([closed, pause(200)]);
  socket.write(body);
  await closed;
  return answer.split('\r\n')[0]!;
}

describe('a body that comes after its headers is kept', () => {
  it('with the site down, whose answer stays empty', async () => {
    site.close();
    await once(site, 'close');
    expect(await post(`${E2E_ORIGIN}/leak/`, MARKER)).toBe('');
    expect(net.take()).toContainEqual(MARKER_IN_BODY);
  });

  it('with a site that answers before the body', async () => {
    expect(await post(`${E2E_ORIGIN}/leak/`, MARKER)).toContain('405');
    expect(net.take()).toContainEqual(MARKER_IN_BODY);
  });

  it('for another site, which the proxy refuses', async () => {
    expect(await post('http://elsewhere.example/', MARKER)).toContain('403');
    expect(net.take()).toContainEqual(MARKER_IN_BODY);
  });

  it("for a script that the test serves at the site's address", async () => {
    net.serveScript('/script.js', '');
    expect(await post(`${E2E_ORIGIN}/script.js`, MARKER)).toContain('200');
    expect(net.take()).toContainEqual(MARKER_IN_BODY);
  });

  it("for a report of the site's policy", async () => {
    const report = { 'csp-report': { 'effective-directive': 'img-src', 'blocked-uri': 'http://elsewhere.example/' } };
    expect(await post(`${E2E_ORIGIN}${REPORTS}`, JSON.stringify(report))).toContain('204');
    expect(net.take()).toEqual([expect.objectContaining({ check: 'allow-list', seenBy: 'policy' })]);
  });
});
