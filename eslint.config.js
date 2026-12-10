import js from '@eslint/js';
import globals from 'globals';

// Lint scope: the IUPAC nomenclature, 2D layout and 3D geometry modules, with their tests and scripts. Other
// parts of the app keep their current style until they are revised.
export default [
  {
    files: [
      'src/modules/nomenclature.js',
      'src/modules/nomenclature/**/*.js',
      'tests/nomenclature*.mjs',
      'src/modules/geometry.js',
      'src/modules/layout2d/**/*.js',
      'src/modules/geometry3d/**/*.js',
      'tests/geometry*.mjs',
      'tests/layout2d*.mjs',
      'tests/support/geometry*-snapshot.mjs',
      'scripts/geometry*-snapshot.mjs'
    ],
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
