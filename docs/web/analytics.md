# LOSAT Web usage statistics (GA4)

How LOSAT Web counts visits: what it sends, when, how the event reaches Google Analytics 4 (GA4), and
what the maintainer sets up. The form, an event posted to the site itself and passed on by a small
Worker, was chosen over a Google script in an iframe (plan §5.10; the maintainer confirmed it on
2026-12-21).

## What is sent, and when

Only after the visitor allows it, the page posts one event to its own site:

```text
POST /api/visit
Content-Type: application/json

{"v":1,"release":"<release ID>","client":"<random client ID>"}
```

- `release` is the ID of the page's release: 16 hex digits, from `<meta name="losat-release">`.
- `client` is two random numbers from 1 to 2147483648 joined by a period, as `1503238553.92`: the form
  that GA4's Measurement Protocol recommends ("Two positive numbers, joined by a period",
  [reference](https://developers.google.com/analytics/devguides/collection/protocol/ga4/reference?client_type=gtag),
  read on 2026-12-21). It is made with `crypto.getRandomValues` at the moment of consent, holds no time and nothing
  of the visitor, and is kept in this browser, so that a returning visitor is counted as one user.
- One request per page load, and one at the moment of consent: no retry, no queue, no other event, no
  error report. The request carries no credentials and no referrer. A request that is blocked, refused
  or made offline is silent and changes nothing else.
- Never sent: sequences, headers, file names, results, notes, settings, the size or number of any of
  them, the page's address or title. No page of LOSAT Web loads a Google script or gets a Google
  cookie.

The visit counter (below) passes the event on to GA4's Measurement Protocol as

```json
{"client_id": "<client>",
 "consent": {"ad_user_data": "DENIED", "ad_personalization": "DENIED"},
 "events": [{"name": "app_visit", "params": {"release_id": "<release>"}}]}
```

and writes nothing of the visitor's request into it: no address, browser name, cookie or referrer, and no
country. Whether Cloudflare itself adds the visitor's address on the way is not checked yet
(["The visitor's address"](#the-visitors-address)).

## Which builds measure

Only a build made with the environment variable `LOSAT_WEB_ANALYTICS_ENDPOINT=/api/visit`. It writes
`<meta name="losat-analytics" content="/api/visit">` into `index.html`
([`web/app/build/analytics.ts`](../../web/app/build/analytics.ts)); the tag counts in the release's ID,
so the site with it and the site without it are two releases. In any other build the tag is absent: the
page shows nothing about usage statistics, reads no stored choice, makes no client ID and sends nothing.
A value other than `/api/visit` fails the build, except the empty value, which counts as not set.
[`check_web_dist.mjs`](../../web/tools/check_web_dist.mjs) accepts the tag only in that exact form, once.

`web-deploy.yml` takes the value from the repository variable `LOSAT_WEB_ANALYTICS_ENDPOINT` for
`production` and `dry-run`. A `preview` has no visit counter, so it is built without the value and asks
nobody. On any other address of the production site (a second domain, `workers.dev`) the page does ask, its
event gets the 404 of a path that is no file, and nothing is counted.

## Consent and withdrawal

[`web/app/src/application/analytics.ts`](../../web/app/src/application/analytics.ts) holds the rules:

- Without a stored choice the page asks, and sends nothing until the visitor allows it.
- The choice is kept in `localStorage['losat-web:analytics']`:
  `{"v":1,"consent":"granted","client":"<client ID>"}` or `{"v":1,"consent":"denied"}`. Anything else there
  counts as no choice.
- A refusal, also one that withdraws a consent, replaces the stored text and with it the client ID;
  nothing more is sent. A new consent makes a new client ID.
- When the browser cannot store the choice (storage disabled or full, some private windows), nothing is
  sent, the footer says so, and the next visit asks again.
- The choice holds without a network and after an update to another release. The visits without a network are
  not counted, also not later; after an "Allow" given without one, the first visit counted is the next page load
  with a network. A browser whose release did not ask yet gets the question after its update.

## How long the data are kept

- In the browser: the choice, with its client ID, stays until the visitor withdraws the consent or clears the
  site's data. It has no end date.
- At Google: an event and its client ID stay as long as the property's data retention says, 2 or 14 months, and
  are then deleted once a month. The setting "only affects explorations and funnel reports": the standard
  reports keep their totals, and in an exploration a date range longer than the retention shows nothing for the
  extra time ([Data retention](https://support.google.com/analytics/answer/7667196), read on 2026-12-21). So with
  2 months, Total users per release, if read in an exploration (["Reading the numbers"](#reading-the-numbers)),
  go back 2 months only. "Do not allow" ends the sending, but deletes nothing that Google already has.
- With GA4's switch "Reset user data on new activity" on, each visit starts the time of the client ID again: that
  of a visitor who keeps coming back is never deleted
  ([Data retention](https://support.google.com/analytics/answer/7667196), read on 2026-12-21).

## Not decided

To settle before the site asks anybody (["The site"](#3-the-site)):

- The data retention in GA4, 2 or 14 months, and "Reset user data on new activity", on or off. With 2 months,
  an exploration reaches back 2 months only.
- The words of the notice. They say nothing of how long the data are kept.
- A legal check of the words and of this way to ask: none was made.
- What of the visitor's address reaches Google: to be looked at (["The visitor's address"](#the-visitors-address)),
  and whether the data centre that `Cf-Ray` names is acceptable.
- A limit on the requests to the path (["The visit counter"](#the-visit-counter)).

## Where the page asks

- **The notice**, above the tabs, until the visitor answers. It reads: "May LOSAT count your visits? If you
  allow it, each time you open this page it sends three things through this site to Google Analytics: that
  the page was opened, its version, and a random number that this browser keeps, so that your visits count
  as those of one visitor." and "Your inputs, your results and the names of your files are never sent with
  them. You can change your answer at any time under "Usage statistics" at the bottom of this page.", with
  the buttons "Allow" and "Do not allow". It stands in the page's flow, covers nothing and takes no focus.
- **The footer**, only after an answer: "Usage statistics: on" or "Usage statistics: off". Opened, it shows
  the same question, text and buttons (without "You can change your answer ..."), so that the answer can be
  changed at any time. A screen reader is told the footer's line after each answer.
- **Other tabs** follow: an answer given in one tab (the browser's `storage` event) holds in the others,
  and "Allow" in a second tab makes no second client ID.
- **When the browser cannot keep the answer**, the footer reads "Usage statistics: off. This browser could
  not keep your answer, so LOSAT will ask again at your next visit."
- A build without the tag shows none of this: no notice, no footer line.

The words are in [`web/app/src/ui/analytics-text.ts`](../../web/app/src/ui/analytics-text.ts).

## The visit counter

[`web/visit/worker.ts`](../../web/visit/worker.ts) is a Cloudflare Worker of its own, `losat-web-visit`,
on the one route `losat.app/api/visit` ([`web/visit/wrangler.json`](../../web/visit/wrangler.json)). The
site itself stays a set of files without code on the server, and neither deployment changes the other.

- Cloudflare runs a Worker on a route before the Worker of the site's custom domain: "Routes can
  `fetch()` Custom Domains and take precedence if configured on the same hostname"
  ([Routes](https://developers.cloudflare.com/workers/configuration/routing/routes/), read on
  2026-12-21).
- `POST` only; another method gets 405 with `Allow: POST`.
- 400, and nothing passed on, unless the `Origin` header is the site's own origin, the content type is
  `application/json`, and the body is at most 512 bytes and exactly the text above: no other key, value,
  order or white space (`parseVisitBody` in
  [`web/app/src/domain/analytics.ts`](../../web/app/src/domain/analytics.ts), which the page uses too).
- 204 for an event. The Worker passes it on after the answer, and drops a failure. Without its two
  secrets it passes nothing on and still answers 204.
- It keeps and logs nothing: Workers Logs, invocation logs and traces are off, and it has no
  `workers.dev` address and no preview address.
- The `Origin` check keeps pages of other sites from posting through a visitor's browser. It does not
  prove who sent a request: anyone can post a well-formed event with a made-up client ID, which adds to
  the count.
- Each request to the path is one Worker request, also one that is refused. The free plan allows 100,000 a
  day for all Workers of the account together. A flood of requests to the path therefore stops the counting,
  and every other Worker of the account, until midnight UTC; the site's files are still served.
  Nothing limits the requests yet. Cloudflare's rate limiting rules could: the free plan has one, on a path,
  that counts over 10 seconds and then blocks an address for 10 seconds
  ([Rate limiting rules](https://developers.cloudflare.com/waf/rate-limiting-rules/), read on 2026-12-21).
  It counts by address, so it stops a flood from a few addresses, not one from many. It was not tried.

[`web-visit-deploy.yml`](../../.github/workflows/web-visit-deploy.yml) deploys it, by hand only: a dry run
by default, production only from `main` or a `v*` tag. After a production deployment it asks the live
route with a `GET` (405) and with a body that is no event (400). It never posts a valid event.

### The visitor's address

Cloudflare can tell the host that a Worker asks which address the visitor has, in `CF-Connecting-IP`. The
Worker sets this header to an address of Cloudflare's own. Cloudflare's documentation says that a Worker can do
so for a host outside Cloudflare
([HTTP headers](https://developers.cloudflare.com/fundamentals/reference/http-headers/), read on 2026-12-21),
but **what arrives there has not been looked at yet**. Until it has, do not say that Google does not get the
address, and do not let the site ask: the notice names everything that is sent, and an address is not named.
How to look is step 3 of ["Cloudflare"](#2-cloudflare).

Two more headers come with every request of a Worker to a host, and are expected there: `CF-Worker`, the name
of the zone that owns the Worker (`losat.app`), and `Cf-Ray`, which ends with the code of the data centre that
handled the request, such as `SJC`
([HTTP headers](https://developers.cloudflare.com/fundamentals/reference/http-headers/), read on 2026-12-21).
The data centre is near the visitor but is no address and no country; the same two headers reach Google's host.
Whether that is acceptable is for the maintainer to decide.

## What the maintainer sets up

Google first, then Cloudflare, then the site. The two values from Google go into Cloudflare only: never
into the repository, GitHub, an issue or a chat.

### 1. Google Analytics

At <https://analytics.google.com/>:

1. Admin > Create > Property: a name and the time zone, then the business questions, then Create.
2. Admin > Data collection and modification > Data streams > Add stream > Web: `losat.app` and a name;
   turn Enhanced measurement off; Create stream. Copy the Measurement ID (`G-...`): it is
   `GA4_MEASUREMENT_ID`.
3. In that stream: Measurement Protocol API secrets > Create, with any nickname. Copy the Secret value: it
   is `GA4_API_SECRET`.
4. Admin > Data display > Custom definitions > Create custom dimensions: scope Event, event parameter
   `release_id`. Without it the reports cannot show visits per release.
5. Admin > Data collection and modification > Data collection: leave Google signals off.
6. Admin > Data collection and modification > Data retention: set "Event data retention" and "Reset user data on
   new activity" as decided (["Not decided"](#not-decided)).

### 2. Cloudflare

The site must already be deployed with `losat.app` as its custom domain (`web-deploy.yml`, repository
variable `LOSAT_WEB_DOMAINS`): the route needs the DNS record that the custom domain makes.

1. The API token in the repository secret `CLOUDFLARE_API_TOKEN` also needs Workers Routes: Edit for the
   zone `losat.app`. Cloudflare's token template "Edit Cloudflare Workers" has it.
2. GitHub > Actions > "Web visit counter deploy" > Run workflow, on `main`: once with `dry-run`, then with
   `production`. The run ends with the check of the live route.
3. Look at what arrives. This needs three things: the maintainer's Cloudflare login (a token of the account,
   in the shell as `CLOUDFLARE_API_TOKEN`; without a login or a token `wrangler deploy` stops and asks for
   it), a clone, and a host that shows the request it got, run by us: a server with an https address that
   Cloudflare does not proxy and that writes down the headers of each request (not a public request-bin
   service, which keeps them).
   1. In the clone, and without a commit, put the host's https address into `MEASUREMENT_PROTOCOL_URL` of
      `web/visit/worker.ts`, and deploy it in `web/visit` with the version that the workflow uses
      (`WRANGLER_VERSION` in `web-visit-deploy.yml`): `npx wrangler@4.176.0 deploy`. Set both secrets as in
      step 4, with the value `test`. From now on the changed Worker is live on `losat.app/api/visit` and sends
      every event posted to it to the test host. No page posts to it yet (the repository variable is not set).
   2. From a computer whose public address you know, post one event:

      ```bash
      curl -i https://losat.app/api/visit -H 'Origin: https://losat.app' -H 'Content-Type: application/json' \
        --data '{"v":1,"release":"0123456789abcdef","client":"1.1"}'
      ```

      The answer is 204.
   3. Read the headers that the host wrote down. Expected: `Content-Type`, `Content-Length`, `Host`,
      `CF-Connecting-IP` with an address of Cloudflare's own, `CF-Worker: losat.app` and a `Cf-Ray` that ends
      with a data centre code. No header may hold the computer's address (also not in `X-Forwarded-For` or
      `X-Real-IP`), `curl`, a cookie, a referrer or a country code. The code in `Cf-Ray` is a data centre
      near the computer, not a country. If something else is there, the Worker has to change.
   4. Run the workflow with `production` again, in either case: it puts the repository's Worker back, so that
      the changed one does not stay live. Step 4 then replaces the two values. Judge what arrived
      (["Not decided"](#not-decided)) after that.
4. <https://dash.cloudflare.com/> > Workers & Pages > `losat-web-visit` > Settings > Variables and Secrets >
   Add: type **Secret**, name `GA4_MEASUREMENT_ID`, and its value; Add variable, type **Secret**, name
   `GA4_API_SECRET`, and its value; Deploy.

Both must have the type Secret, also the Measurement ID, which is not secret in itself: a later
deployment removes variables of the type Text, but "Secrets are never deleted by a deployment"
([Wrangler commands](https://developers.cloudflare.com/workers/wrangler/commands/workers/), `--keep-vars`,
read on 2026-12-21).

Leave Cloudflare Web Analytics off for `losat.app`: it is another product, which can add a script to the
pages.

### 3. The site

Only when everything under ["Not decided"](#not-decided) is decided, and what arrives has been looked at.

1. GitHub > Settings > Secrets and variables > Actions > Variables > New repository variable:
   `LOSAT_WEB_ANALYTICS_ENDPOINT` with the value `/api/visit`.
2. Deploy the site with `web-deploy.yml`, `production`.
3. Open <https://losat.app/>, allow usage statistics, and look for `app_visit` in GA4's Realtime report,
   under "Event count by Event name". GA4 answers every request without an error, so a wrong Measurement ID
   or secret shows only as an event that does not come.

### To stop

- **The counting, for everybody and at once**: delete one of the two secrets in Cloudflare and select Deploy.
  The pages still ask and still send; the visit counter drops the event.
- **The question**: delete the repository variable and deploy the site again. This does not reach every browser
  at once: a browser that keeps LOSAT for use without a network stays on its release, and goes on asking and
  sending, until its user chooses "Update". Delete a secret too.

New words of the notice reach the browsers in the same way: those that keep a release show its words until they
are updated.

## Reading the numbers

Read the event count of `app_visit` per `release_id`, and for visitors **Total users**, not Active users: GA4
counts a visitor of a website as active only with an engaged session, a `first_visit` event or an
`engagement_time_msec` parameter
([User metrics](https://support.google.com/analytics/answer/12253918), read on 2026-12-21), and `app_visit`
brings none of them, so that number can stay at 0. Google's page also says that "in Google Analytics, you'll
only see active users in your reporting", so Total users needs a place of its own, an exploration or a report
that the maintainer changes; neither was tried. An exploration is bound by the data retention (["How long the
data are kept"](#how-long-the-data-are-kept)). GA4 is made for pages that carry
Google's own script, and Google says that with the Measurement Protocol alone "only partial reporting may
be available"
([Measurement Protocol](https://developers.google.com/analytics/devguides/collection/protocol/ga4), read on
2026-12-21): sessions, engagement, traffic sources and countries stay empty or incomplete, every device counts
as a desktop (Google's default for web streams when no device information comes), and the Realtime report may
not count every user. Visitors who do not allow it are not counted at all.

## Code and tests

| Part | File |
|---|---|
| The event, the stored choice | `web/app/src/domain/analytics.ts` |
| When the page asks and sends | `web/app/src/application/analytics.ts` |
| Storage, the tags of the page, the request | `web/app/src/infra/browser/analytics.ts` (port: `web/app/src/ports/analytics.ts`) |
| The notice, the footer's setting, their question and words | `web/app/src/ui/AnalyticsConsent.vue`, `AnalyticsSetting.vue`, `AnalyticsChoice.vue`, `analytics-text.ts` |
| The tag of a build | `web/app/build/analytics.ts` |
| The visit counter | `web/visit/worker.ts`, `web/visit/wrangler.json` |
| The check of the live route | `web/tools/check_visit_counter.mjs` |
| Tests | `web/app/tests/unit/analytics.test.ts`, `analytics-build.test.ts`, `visit-worker.test.ts`; `web/app/tests/e2e/analytics.spec.ts`; `web/tools/test_web_deploy_tools.js` |
