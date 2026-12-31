// Cloudflare Workers Static Assets configuration for LOSAT Web (`cf` CLI).
//
// Built static files in `web/app/dist/` (including `public/_headers`, `/engine/*.wasm.gzip`, and
// license texts) are deployed with a Worker that has code for missing files only (missing-file.mjs). output.mjs puts the
// files, that code and this configuration together, and deploy.mjs publishes them:
//   - Preview:    `cf previews deploy --prebuilt --preview-name <name>`
//   - Production: `cf deploy --prebuilt`
//
// `site.ts` names the Worker and its domain. Production answers at that domain only
// (`workersDev: false`). A preview has no domain: it answers at its own `workers.dev` URL, where
// Cloudflare sends `X-Robots-Tag: noindex`.

import { SITE } from './site.ts';

interface ConfigContext {
  readonly isPreview?: boolean;
  readonly mode?: string;
}

export default ({ isPreview = false }: ConfigContext = {}) => ({
  worker: {
    name: SITE.worker,
    compatibilityDate: '2026-11-26',
    previewUrls: true,
    workersDev: isPreview,
    ...(isPreview ? {} : { domains: [SITE.domain] }),
    assets: {
      htmlHandling: 'auto-trailing-slash',
      notFoundHandling: 'none',
    },
  },
});
