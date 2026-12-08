// Dependency direction (web/AGENTS.md rule 5), as in the application:
//   infra -> ports -> domain, and domain depends on nothing.
// The package imports nothing of the application and no UI framework.
import tseslint from 'typescript-eslint';

const layer = (name) => [`**/${name}`, `**/${name}/**`];
const restrict = (files, forbidden) => ({
  files,
  rules: {
    'no-restricted-imports': [
      'error',
      {
        patterns: [
          ...forbidden.map((name) => ({
            group: layer(name),
            message: `This layer must not depend on "${name}" (see web/AGENTS.md rule 5).`,
          })),
          { group: ['**/app', '**/app/**', 'vue'], message: 'The package must not depend on the application or Vue.' },
        ],
      },
    ],
  },
});

export default tseslint.config(
  { ignores: ['dist/**', 'node_modules/**'] },
  ...tseslint.configs.recommended,
  // The root of this configuration's tsconfig; the application's unit tests lint with both configurations.
  { languageOptions: { parserOptions: { tsconfigRootDir: import.meta.dirname } } },
  restrict(['src/domain/**'], ['ports', 'infra']),
  restrict(['src/ports/**'], ['infra']),
  restrict(['src/infra/**'], []),
  // Firefox refuses `new BroadcastChannel()` where the site's data is blocked, on the page and in every worker, and every
  // search failed: the thread workers and the keeper signal the main thread on the
  // generation's shared buffer (signals.ts). Only the test hooks of test builds open one.
  {
    files: ['src/**'],
    rules: {
      'no-restricted-syntax': [
        'error',
        {
          selector:
            "NewExpression[callee.name='BroadcastChannel']:not(IfStatement[test.name='__LOSAT_TEST_HOOKS__'] *, ConditionalExpression[test.name='__LOSAT_TEST_HOOKS__'] *)",
          message: 'The browser refuses a BroadcastChannel where the site\'s data is blocked: signal on a shared buffer (src/infra/engine-worker/signals.ts).',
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
);
