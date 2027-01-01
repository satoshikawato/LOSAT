# LOSAT Web: counting visits with Google Analytics

The site https://losat.app counts its visits with Google Analytics 4 (GA4). It loads Google's standard tag (gtag.js) with
the tag's default settings.

Only a site built with a measurement ID does this. Its page has one sentence at the bottom that says so, with a link to
Google's description of how it uses the data. Every other build (tests, a build of your own) has neither the sentence nor
the tag, and loads nothing from Google.

## What goes to Google

LOSAT gives the tag the measurement ID and nothing else. By default the tag then sends:

| What | Google's page |
|---|---|
| With every event: the page's address and title, the address of the page before it, the language, the screen size | [Automatically collected events](https://support.google.com/analytics/answer/9234069) |
| The browser, the operating system and the kind of device. Google also works out an approximate place, such as the country and the city, from the IP address | [Data collection](https://support.google.com/analytics/answer/11593727), [user dimensions](https://support.google.com/analytics/answer/9268042) |
| A random number that stands for this browser | [Data collection](https://support.google.com/analytics/answer/11593727) |
| Events: the first visit, the start of a session, a view of the page, how long the page was in use | [Automatically collected events](https://support.google.com/analytics/answer/9234069) |

GA4's "enhanced measurement" is on for losat.app. With it the tag also looks for these
([Google's page](https://support.google.com/analytics/answer/9216061)):

| Event | What Google says it holds |
|---|---|
| a change of the browser's history | the page's address, as a view of the page |
| scrolling to the end of the page | how long the page was in use |
| a press on a link to another site | the link's address, id and classes |
| a press on a link to a file | the file's name, the link's address, text, id and classes |
| the use of a form | the form's id, name and address, the text of its button |
| a search on the site | the search term, where the page's address holds one |
| a YouTube video in the page | its title and address (LOSAT has none) |

Measured on 2026-12-21 with Google's script for losat.app in Chromium, Firefox and WebKit, every request caught before it left
the computer: the events held the page's address and title, the address and the words of the pressed links (licences, Google's
page), the address of a form and the kind of its first field, times, the language, the screen size and the random number that stands for the browser. The requests also named the browser and the operating system. Sequences, their headers (with an e-mail address, a phone number and a postal address in one), file names, job
titles, database names, accessions and search options were in none of them, as text, encoded or hashed.

Sequences, their names, file names, job titles, search options and results do not go to Google. The tag runs in LOSAT's page and
reads the page's address and title and the links that are pressed in it, so LOSAT puts nothing of the user's into these: the
address and the title are always the same, and a file that is saved from LOSAT is no link of the page.

Keep "User-provided data collection" off in the GA4 property (Admin > Data collection and modification > Data collection,
[Google's page](https://support.google.com/analytics/answer/14077171)). With it on, the tag may look for e-mail addresses, phone
numbers and postal addresses in the page, and a sequence's header on the page can hold one.

The tag keeps two cookies for losat.app, each for 2 years by default
([Google's page](https://support.google.com/analytics/answer/11397207)): `_ga` tells one browser from another, and `_ga_<id>`
(the measurement ID without `G-`) holds the session.

LOSAT does not wait for the tag. Where it is blocked, or without a network, everything works as before and the visit is not
counted.

## Where it is turned on and off

The measurement ID stands in `web/deploy/site.ts` (`analyticsId`). `web/deploy/build.mjs` gives it to the build of `main`, which
Cloudflare publishes at losat.app after a push to `main` ([how](../../web/deploy/README.md)), and to no other. The preview on which
that build is checked first holds it too. It is no secret: the page shows it to everyone. The visits are in
[Google Analytics](https://analytics.google.com/), under Reports.

To stop, set `analyticsId` to `''` there and bring the change to `main`: the push publishes the site without the tag.

A browser that keeps LOSAT for use without a network opens the release that it keeps until its user presses `Update`
([plan](../losat_web_gui_plan.md), 5.9), so it starts and stops counting only then. To end the counting in these browsers too,
delete the web stream in GA4 (Admin > Data collection and modification > Data streams > the stream > Delete stream). A deleted
stream cannot be restored ([Google's page](https://support.google.com/analytics/answer/9304776)).

For a build of your own, set the environment variable `LOSAT_WEB_GA_MEASUREMENT_ID` for `npm run build` in `web/app`. A value that
is not a measurement ID stops the build.

## Where it is in the code

- `web/app/build/analytics.ts` puts the ID into `index.html`; `web/tools/check_web_dist.mjs` checks it there before a deploy.
- `web/app/src/infra/browser/analytics.ts` loads the tag; `web/app/src/ui/PageFooter.vue` has the sentence.
- `web/app/public/_headers` names Google's hosts in the Content-Security-Policy, the same for every build.
