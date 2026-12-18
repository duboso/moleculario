// Builds tests/fixtures/nomenclature-bluebook.tsv, the Blue Book part of the nomenclature bench: the
// name under each example figure of the IUPAC 2013 recommendations, with its structure.
//   node scripts/bluebook-examples.mjs <folder> <opsin.jar>
//   node scripts/bluebook-examples.mjs <folder> --names     only lists the names found
// <folder> holds the chapters as served at https://iupac.qmul.ac.uk/BlueBook/ (P1.html … P10.html,
// P6a.html); the structures come from the names, read by OPSIN (https://github.com/dan2097/opsin),
// as the figures are images. Names OPSIN cannot read (fragments, prefixes, general formulas,
// text) are left out. Each line: SMILES, section, name, 1 when the name is marked as a PIN.
import { readFileSync, writeFileSync, readdirSync } from 'node:fs';
import { join } from 'node:path';
import { spawnSync } from 'node:child_process';

const [folder, jar] = process.argv.slice(2);
if (!folder || !jar) {
  console.error('uso: node scripts/bluebook-examples.mjs <pasta com P1.html…> <opsin.jar>');
  process.exit(2);
}

const SUPERSCRIPTS = '⁰¹²³⁴⁵⁶⁷⁸⁹';
const GREEK =
  'alpha beta gamma delta epsilon zeta eta theta iota kappa lambda mu nu xi omicron pi rho sigmaf sigma tau upsilon phi chi psi omega'.split(
    ' '
  );
const ENTITIES = {
  amp: '&',
  lt: '<',
  gt: '>',
  quot: '"',
  nbsp: ' ',
  prime: '′',
  Prime: '″',
  ndash: '–',
  minus: '−',
  middot: '·',
  ...Object.fromEntries(
    GREEK.flatMap((letter, k) => [
      [letter, String.fromCodePoint(0x3b1 + k)],
      [letter[0].toUpperCase() + letter.slice(1), String.fromCodePoint(0x391 + k)]
    ])
  )
};
function unescape(text) {
  return text.replace(/&(#x[0-9a-f]+|#\d+|\w+);/gi, (whole, code) => {
    if (code[0] === '#')
      return String.fromCodePoint(code[1] === 'x' ? parseInt(code.slice(2), 16) : Number(code.slice(1)));
    return ENTITIES[code] ?? whole;
  });
}
/* The text of an HTML fragment: superscript digits kept as superscripts (λ⁵, 3a¹). */
function clean(fragment) {
  return unescape(
    fragment
      .replace(/<sup>(.*?)<\/sup>/gs, (_, inner) =>
        /^\d+$/.test(inner) ? [...inner].map(d => SUPERSCRIPTS[d]).join('') : inner
      )
      .replace(/<[^>]+>/g, '')
  )
    .replace(/[\u0091‘]/g, '‘')
    .replace(/[\u0092’]/g, '’')
    .replace(/\s+/g, ' ')
    .trim();
}
// Annotations after a name: (PIN), (PIN, P-25.3.1.3), (preferred prefix), (not …), (see …).
const ANNOTATION =
  /\s*\((?:[^()]|\([^()]*\))*\b(?:PIN|preferred|not|see|P-\d|IUPAC|name|prefix|retained|formerly|CAS|also|nomenclature|traditional|acceptable|general|only)\b(?:[^()]|\([^()]*\))*\)\s*$/;

/* [{section, name, pin}] for the figures of one chapter. */
function examples(text) {
  // Section headings: <b>P-24.5.1</b>, <b><a name="240501">P-24.5.1</a></b>.
  const marks = [...text.matchAll(/<b>\s*(?:<a[^>]*>)?\s*(P-\d+(?:\.\d+)*)\s*(?:<\/a>)?\s*<\/b>/g)].map(m => [
      m.index,
      m[1]
    ]),
    out = [];
  let section = null,
    k = 0;
  for (const image of text.matchAll(/<img[^>]*>/g)) {
    while (k < marks.length && marks[k][0] < image.index) section = marks[k++][1];
    const after = text.slice(image.index + image[0].length, image.index + image[0].length + 3000),
      stop = after.search(/<img|<\/center>|<p>|<table|<\/td>/i),
      parts = (stop >= 0 ? after.slice(0, stop) : after)
        .split(/<br\s*\/?>/i)
        .map(clean)
        .filter(Boolean);
    if (!parts.length) continue;
    let name = parts[0];
    const pin = /\((?:[^()]*\b)?PIN\b/.test(name);
    for (
      let stripped = name.replace(ANNOTATION, '');
      stripped !== name;
      stripped = name.replace(ANNOTATION, '')
    )
      name = stripped;
    // An enumerator before the name: (1), (23), (a).
    name = name
      .replace(/^\((?:\d+[a-z]?|[a-z])\)\s+/, '')
      .replace(/\s*\b(?:PIN|preferred IUPAC name)\s*$/, '')
      .replace(/^[;, ]+|[;, ]+$/g, '');
    if (name && name.length <= 300 && section) out.push({ section, name, pin });
  }
  return out;
}

const chapter = file => Number(/^P(\d+)/.exec(file)[1]) * 10 + (file.includes('a.') ? 1 : 0);
const files = readdirSync(folder)
  .filter(file => /^P\d+a?\.html$/.test(file))
  .sort((a, b) => chapter(a) - chapter(b));
const seen = new Set(),
  found = [];
for (const file of files)
  for (const example of examples(readFileSync(join(folder, file), 'utf8')))
    if (!seen.has(example.name)) {
      seen.add(example.name);
      found.push(example);
    }

// With --names in place of the jar, only the names found: section, name, PIN.
if (jar === '--names') {
  for (const { section, name, pin } of found) console.log([section, name, pin ? 1 : 0].join('\t'));
  process.exit(0);
}
// OPSIN reads one name per line and writes one SMILES per line, empty when it cannot read it.
const result = spawnSync('java', ['-jar', jar, '-osmi'], {
  input: found.map(example => example.name).join('\n') + '\n',
  encoding: 'utf8',
  maxBuffer: 1 << 28
});
if (result.status !== 0) {
  console.error(result.stderr);
  process.exit(1);
}
const structures = result.stdout.split('\n');
const lines = [];
for (const [k, { section, name, pin }] of found.entries()) {
  const smiles = structures[k]?.trim();
  // Only molecules: no attachment points (*) of substituent groups.
  if (smiles && !smiles.includes('*')) lines.push([smiles, section, name, pin ? 1 : 0].join('\t'));
}
writeFileSync(
  new URL('../tests/fixtures/nomenclature-bluebook.tsv', import.meta.url),
  '# Exemplos do Blue Book (IUPAC 2013): SMILES, seção, nome, 1 se PIN. Gerado por scripts/bluebook-examples.mjs.\n' +
    lines.join('\n') +
    '\n'
);
console.log(`${found.length} nomes nas figuras, ${lines.length} com estrutura.`);
