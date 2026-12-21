- Tests: the Web E2E tests use Playwright 1.66.0 instead of 1.65.1.
- CI: Dependabot proposes `@playwright/test` in a pull request of its own, so the other npm updates merge without it, and
  no longer proposes jiff 1.1, which reads more `TZ` rules otherwise than glibc than jiff 1.0.2 does.
