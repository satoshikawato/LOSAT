// The proxy of the end-to-end tests (tests/e2e/support/network-log.ts) keeps the whole body of each request, whatever it
// answers and however late the body comes: a browser may send it in a packet of its own after the headers. With the site
// down, the proxy ended the connection as the site refused it, before the body had come, and the control test of
// privacy-update.spec.ts missed the marker in it (WebKit, web run 51841355143, 2026-12-26).
//
// It keeps the requests of its own browser only. The port of a site that a test has stopped is free, and the proxy of a
// test that starts then can get it: the requests for the stopped site came to that proxy, which reported them as those of
// its own test (Firefox, web run 51845497656, 2026-12-26).
import { once } from 'node:events';
import { createServer, type Server } from 'node:http';
import { connect, type AddressInfo } from 'node:net';
import { setTimeout as pause } from 'node:timers/promises';
import { afterEach, beforeEach, describe, expect, it } from 'vitest';
import { BROWSERS_OWN, Markers, NetworkLog, REPORTS } from '../e2e/support/network-log';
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

/** Posts `body` to `url` through the proxy of `through`, its headers first and the body once the proxy could have answered them; returns the answer. */
async function post(url: string, body: string, through = net): Promise<string> {
  const socket = connect(Number(new URL(through.proxy.server).port), '127.0.0.1');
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

/** Asks `through` for a tunnel to `host`, as a browser does for https. */
async function tunnel(through: NetworkLog, host: string): Promise<void> {
  const socket = connect(Number(new URL(through.proxy.server).port), '127.0.0.1');
  socket.resume();
  socket.write(`CONNECT ${host} HTTP/1.1\r\nHost: ${host}\r\n\r\n`);
  await once(socket, 'close');
}

/** Asks `through` for `url` as a browser asks its proxy, with the header lines `more`; returns the answer. */
async function ask(through: NetworkLog, url: string, more = ''): Promise<string> {
  const socket = connect(Number(new URL(through.proxy.server).port), '127.0.0.1');
  let answer = '';
  socket.on('data', (chunk: Buffer) => (answer += chunk.toString()));
  socket.write(`GET ${url} HTTP/1.1\r\nHost: ${new URL(url).host}\r\nConnection: close\r\n${more}\r\n`);
  await once(socket, 'close');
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

describe("a proxy that has the port of another test's stopped site", () => {
  let other: NetworkLog;
  beforeEach(async () => {
    other = await NetworkLog.start(new Markers([MARKER]));
    other.serveFrom(`http://127.0.0.1:${new URL(net.proxy.server).port}`, []);
  });
  afterEach(() => other.stop());

  it('is a site that is down to the other test, and reports nothing of it to its own', async () => {
    expect(await ask(other, `${E2E_ORIGIN}/release.json`, 'If-None-Match: "a"\r\n')).toBe('');
    expect(await ask(other, `${E2E_ORIGIN}/sw.js`, 'Service-Worker: script\r\nIf-None-Match: "b"\r\n')).toBe('');
    expect(net.take()).toEqual([]);
  });

  it('reports to the other test what its browser sent', async () => {
    expect(await ask(other, `${E2E_ORIGIN}/leak/`, `X-Note: ${MARKER}\r\n`)).toBe('');
    expect(other.take()).toContainEqual(expect.objectContaining({ check: 'marker', seenBy: 'proxy' }));
    expect(net.take()).toEqual([]);
  });

  it('still reports what its own browser asks of that address', async () => {
    expect(await ask(net, `${net.proxy.server}/release.json`)).toContain('403');
    expect(net.take()).toEqual([expect.objectContaining({ check: 'allow-list', seenBy: 'proxy' })]);
  });
});

describe('the tunnels that a browser opens for itself', () => {
  it('are left out for that browser alone, by their whole address; the reports of the policy still name the host', async () => {
    const edge = await NetworkLog.start(new Markers([MARKER]), BROWSERS_OWN['msedge']);
    try {
      await tunnel(edge, 'edge.microsoft.com:443');
      expect(edge.take()).toEqual([]);
      for (const host of ['edge.microsoft.com:8443', 'losat.edge.microsoft.com:443', 'elsewhere.example:443']) {
        await tunnel(edge, host);
        expect(edge.take(), host).toEqual([expect.objectContaining({ check: 'allow-list', seenBy: 'proxy' })]);
      }
      const report = { 'csp-report': { 'effective-directive': 'connect-src', 'blocked-uri': 'https://edge.microsoft.com/' } };
      await post(`${E2E_ORIGIN}${REPORTS}`, JSON.stringify(report), edge);
      expect(edge.take()).toEqual([expect.objectContaining({ check: 'allow-list', seenBy: 'policy' })]);
    } finally {
      await edge.stop();
    }
    await tunnel(net, 'edge.microsoft.com:443');
    expect(net.take()).toEqual([expect.objectContaining({ check: 'allow-list', seenBy: 'proxy' })]);
  });
});
