// The license files that the site carries at its root (build/notices.ts writes them), as the footer links them.
export const LICENSE_LINKS: readonly { readonly label: string; readonly path: string }[] = [
  { label: 'LOSAT', path: '/LICENSE.txt' },
  { label: 'Third-party notices', path: '/THIRD_PARTY_NOTICES.txt' },
  { label: 'Rust crates', path: '/THIRD_PARTY_LICENSES.txt' },
  { label: 'JavaScript packages', path: '/THIRD_PARTY_LICENSES_NPM.txt' },
  { label: 'Fonts', path: '/THIRD_PARTY_LICENSES_FONTS.txt' },
];
