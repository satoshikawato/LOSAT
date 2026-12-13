- LOSAT Web: add `Cache-Control: public, max-age=31536000, immutable` for hashed `/assets/*` bundles
  and static `/fonts/*` files in `web/app/public/_headers`, preload the primary Latin Inter WOFF2
  weights (`400` and `600`, `crossorigin`) in `web/app/index.html`, and declare
  `<meta name="color-scheme" content="light" />` so browser controls match the light theme before CSS
  loads.
