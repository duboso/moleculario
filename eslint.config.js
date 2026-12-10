import js from '@eslint/js';
import globals from 'globals';

// Lint scope: the IUPAC nomenclature modules and their tests. Other parts of the app keep their
// current style until they are revised.
export default [
  {
    files: ['src/modules/nomenclature.js', 'src/modules/nomenclature/**/*.js', 'tests/nomenclature*.mjs'],
    languageOptions: {
      ecmaVersion: 2022,
      sourceType: 'module',
      globals: { ...globals.browser, ...globals.node }
    },
    rules: {
      ...js.configs.recommended.rules,
      'no-unused-vars': ['error', { args: 'none', caughtErrors: 'none' }],
      'no-shadow': 'off',
      'prefer-const': 'error',
      eqeqeq: 'error'
    }
  }
];
