// A <picture> follows the light or dark setting of the reader's system, as on GitHub.
// The manual also has a theme menu; here its images follow the theme chosen there.
(() => {
  const root = document.documentElement;
  const darkImages = document.querySelectorAll('picture > source');
  const update = () => {
    const dark = getComputedStyle(root).colorScheme === 'dark';
    for (const source of darkImages) source.media = dark ? 'all' : 'not all';
  };
  new MutationObserver(update).observe(root, { attributeFilter: ['class'] });
  update();
})();
