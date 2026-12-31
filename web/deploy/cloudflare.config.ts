// Cloudflare Workers Static Assets configuration for LOSAT Web (`cf` CLI).
//
// Built static files in `web/app/dist/` (including `public/_headers`, `/engine/*.wasm.gzip`, and
// license texts) are deployed as an assets-only Worker with:
//   - Preview:    `cf previews deploy ../app/dist --preview-name <name>`
//   - Production: `cf deploy ../app/dist`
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
