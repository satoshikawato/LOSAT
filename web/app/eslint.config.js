// Dependency direction (docs/losat_web_gui_plan.md §3.3):
//   ui -> application -> ports <- infra, and domain depends on nothing.
// Only the composition root (src/main.ts, src/composition.ts) may import every layer.
// The package `losat` (web/packages/losat, the engine host) has the same layers: `losat/domain`
// is a domain that every layer may import, `losat/ports` a port, and `losat` itself (its infra)
// only infra and the composition root may import.
import tseslint from 'typescript-eslint';
import pluginVue from 'eslint-plugin-vue';

const layer = (name) => [`**/${name}`, `**/${name}/**`];
const restrict = (files, forbidden) => ({
  files,
  rules: {
    'no-restricted-imports': [
      'error',
      {
        // The package's infra (`losat`) belongs with infra; `**/ports` also matches `losat/ports`.
        paths: forbidden.includes('infra')
          ? [{ name: 'losat', message: 'This layer must not depend on "infra" (the package\'s is `losat`; see docs/losat_web_gui_plan.md §3.3).' }]
          : [],
        patterns: forbidden.map((name) => ({
          group: name === 'vue' ? ['vue'] : layer(name),
          message: `This layer must not depend on "${name}" (see docs/losat_web_gui_plan.md §3.3).`,
        })),
      },
    ],
  },
});

// What a template ref holds: an element, a component, or what the page calls of one (a type with a function in it).
const ON_PAGE =
  'TSTypeReference[typeName.name=/^((HTML|SVG).*Element|Element|InstanceType)$/], TSTypeLiteral:has(TSMethodSignature, TSFunctionType)';

// In the e2e tests: a condition that holds where the build has the engine, and a statement that leaves the test out.
const ENGINE_BUILD =
  ":matches(Identifier[name='BUILD_HAS_ENGINE']:not(UnaryExpression[operator='!'] > Identifier), BinaryExpression[operator=/^!==?$/][left.name='ENGINE'])";
const LEAVES_OUT = ':matches(ReturnStatement:not([argument]), ExpressionStatement[expression.callee.property.name=/^(skip|fixme)$/])';

// CodeQL's js/incomplete-multi-character-sanitization and js/bad-tag-filter flag a `replace` that takes tags or comments
// out of HTML, in tests too. It scans this folder on dev each night, not on pull requests: dev's nightly run failed on
// alerts #56-#60, and on #61-#69, which another pull request brought three hours after their repair (2026-12-27).
const tagReplace = {
  selector: "CallExpression[callee.property.name=/^replace(All)?$/][arguments.0.regex.pattern=/^<.|<!--|<\\[\\^/]",
  message:
    'CodeQL flags a regular expression that takes tags or comments out of HTML: use htmlShownText (src/domain/outfmt0-html.ts) for the text that a page shows, withoutTags (src/domain/made-outfmt0.ts), or withoutComments (tests/unit/results.test.ts) for HTML that keeps its tags.',
};

export default tseslint.config(
  { ignores: ['dist/**', 'node_modules/**', 'test-results/**', 'playwright-report/**'] },
  ...tseslint.configs.recommended,
  ...pluginVue.configs['flat/essential'],
  // The root of this configuration's tsconfig; the application's unit tests lint with both configurations.
  { languageOptions: { parserOptions: { tsconfigRootDir: import.meta.dirname } } },
  {
    files: ['**/*.vue'],
    languageOptions: { parserOptions: { parser: tseslint.parser } },
    rules: {
      'vue/no-v-html': 'error',
    },
  },
  restrict(['src/domain/**'], ['application', 'ports', 'infra', 'ui', 'vue']),
  restrict(['src/ports/**'], ['application', 'infra', 'ui', 'vue']),
  restrict(['src/application/**'], ['infra', 'ui', 'vue']),
  restrict(['src/infra/**'], ['application', 'ui', 'vue']),
  restrict(['src/ui/**'], ['infra']),
  { files: ['**/*.{ts,mjs,js,vue}'], rules: { 'no-restricted-syntax': ['error', tagReplace] } },
  // Firefox refuses `new BroadcastChannel()` where the site's data is blocked, and the page did not start (line WQA's
  // sweep, D5, 2026-11-19): the application opens its channels with siteChannel, which tells no other tab then.
  {
    files: ['src/**'],
    ignores: ['src/infra/browser/site-channel.ts'],
    rules: {
      'no-restricted-syntax': [
        'error',
        tagReplace,
        {
          selector: "NewExpression[callee.name='BroadcastChannel']",
          message: "The browser refuses a BroadcastChannel where the site's data is blocked: open it with siteChannel (src/infra/browser/site-channel.ts).",
        },
        {
          // Vue sets a template ref to null as its element leaves the page: a ref typed without null hid a test for
          // undefined alone from the type check, and the Graphic Summary's drawing threw after Escape closed its popover.
          selector: `CallExpression[callee.name=/^(ref|shallowRef)$/]:matches([arguments.length=0], [arguments.0.type='Identifier'][arguments.0.name='undefined']) > TSTypeParameterInstantiation > :matches(${ON_PAGE}, TSUnionType:has(> :matches(${ON_PAGE})))`,
          message: 'A template ref is null while its element is not in the page: type it with null and start it there, ref<HTMLElement | null>(null).',
        },
        {
          // `x instanceof Error ? x.message : ...` throws for a reason that is a revoked Proxy or has a throwing getter, in
          // the very path that reports it (line WQA's D49b, 2026-12-04): failureText never throws.
          selector:
            "ConditionalExpression[test.type='BinaryExpression'][test.operator='instanceof'][test.right.name='Error'][consequent.type='MemberExpression'][consequent.property.name='message']",
          message: 'Use failureText from losat/domain: it reads a failure\'s name and message and never throws.',
        },
        {
          // `x instanceof Error ? x : new Error(String(x))` throws for a revoked Proxy reason: toError never throws.
          selector:
            "ConditionalExpression[test.type='BinaryExpression'][test.operator='instanceof'][test.right.name='Error'][test.left.type='Identifier'][consequent.type='Identifier']:not([consequent.name='undefined'])",
          message: 'Use toError from losat/domain: it returns the Error or one with the reason\'s words and never throws.',
        },
        {
          // `x instanceof Error && x.name === ...` and `x instanceof Error ? x.name : ...` throw for a reason with a throwing
          // `name` getter or a revoked Proxy, in the path that reports it (line WQA's D49b, 2026-12-04): failureName and
          // failureText never throw.
          selector:
            "ConditionalExpression[test.type='BinaryExpression'][test.operator='instanceof'][test.right.name='Error'][consequent.type='MemberExpression'][consequent.property.name='name'], LogicalExpression[operator='&&'][left.type='BinaryExpression'][left.operator='instanceof'][left.right.name='Error'] > MemberExpression.right[property.name='name'], LogicalExpression[operator='&&'][left.type='BinaryExpression'][left.operator='instanceof'][left.right.name='Error'] > BinaryExpression.right > MemberExpression.left[property.name='name']",
          message: 'Use failureName/failureText from losat/domain: they read a failure\'s name and never throw.',
        },
      ],
    },
  },
  // The e2e tests take `test` from tests/e2e/support/test.ts, which puts the WebKit pages'
  // wake lock stand-in in place.
  {
    files: ['tests/e2e/**'],
    ignores: ['tests/e2e/support/test.ts'],
    rules: {
      'no-restricted-imports': [
        'error',
        {
          paths: [
            {
              name: '@playwright/test',
              importNames: ['test'],
              message: 'Import test from tests/e2e/support/test.ts.',
            },
          ],
        },
      ],
      // web.yml runs on the FakeEngine build only the tests tagged for it: a test that leaves itself out where the build
      // has the engine, without the tag, would run nowhere in CI. The usual forms: a skip under that condition (but one
      // that asks for the native CLI too, which those jobs have), an `if` with a return or a skip, and a test that a
      // file has only without the engine. This list replaces the one above for these files, so it holds tagReplace too.
      'no-restricted-syntax': [
        'error',
        tagReplace,
        ...[
          `CallExpression[callee.property.name=/^(skip|fixme)$/] > .arguments:first-child:not(:has(Identifier[name='NATIVE']))${ENGINE_BUILD}`,
          `CallExpression[callee.property.name=/^(skip|fixme)$/] > .arguments:first-child:not(:has(Identifier[name='NATIVE'])) ${ENGINE_BUILD}`,
          `IfStatement[test.name='BUILD_HAS_ENGINE'] > .consequent${LEAVES_OUT}`,
          `IfStatement[test.name='BUILD_HAS_ENGINE'] > BlockStatement.consequent > ${LEAVES_OUT}:first-child`,
          "Program > IfStatement[test.operator='!'][test.argument.name='BUILD_HAS_ENGINE']",
        ].map((selector) => ({
          selector,
          message: 'Tag the test with fakeEngineOnly(reason) (tests/e2e/support/fake-engine.ts): CI runs no other test on the FakeEngine build.',
        })),
        {
          // Tab alone passes the buttons by in WebKit on macOS, where only a run by hand has the browser tests.
          selector: "CallExpression[callee.object.property.name='keyboard'][callee.property.name='press'] > Literal[value=/^(Shift\\+)?Tab$/]",
          message: 'Move with tabForward or tabBack (tests/e2e/support/keyboard.ts): Tab alone passes buttons by in WebKit on macOS.',
        },
        {
          // WebKit now and then never ends a page's first navigation (navigate.ts says how often): engine-download.spec.ts
          // called page.goto itself, and a CI run failed on it (run 52992486186, 2026-12-31).
          selector: 'CallExpression[callee.property.name=/^(goto|reload)$/]',
          message: 'Open a page with navigate or reload (tests/e2e/support/navigate.ts): WebKit now and then never ends a navigation, and they make it once more.',
        },
      ],
    },
  },
);
