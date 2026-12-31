// The code of the site's Worker. Cloudflare runs it only for a request that no file of the site answers (its default, asset
// first): a visit to LOSAT Web gets its files without it, as fast as from a Worker without code, and not as a request that
// counts against the account's daily limit of Worker requests.
//
// It gives the host's own answer, "not found", with `Cache-Control: no-store`. The rules of web/app/public/_headers hold for
// a path, whatever the status: without this, a script that is missing for the seconds in which a release is published got
// 404 with the `immutable` of /assets/*. Chromium keeps such a 404, and the page then stayed empty, also after a reload.

export default {
  async fetch(request, env) {
    const answer = await env.ASSETS.fetch(request);
    const headers = new Headers(answer.headers);
    headers.set('Cache-Control', 'no-store');
    return new Response(answer.body, { status: answer.status, headers });
  },
};
