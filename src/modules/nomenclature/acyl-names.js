/* The names of the groups formed from an acid, an amide, a hydrazide or a cation, and the names of the compounds
   they come from: propanoil ← ácido propanoico, acetamido ← acetamida, azanioil ← azânio (P-65.1.7,
   P-66.1.1.4.4, P-66.3.2.3, P-73.6). Only spellings: no name is read here. */
import { MONONUCLEAR_CATION_STEMS, normalizeEnclosingMarks, IUPAC_MULTIPLIERS } from './lexicon.js';
import { retainedChainParent } from './suffixes.js';
import { acylPrefix, acylaminoPrefix } from './name-tree.js';
import { isSimplePrefixName } from './prefix-spellings.js';
/* The acid an acyl group comes from: propanoil ← ácido propanoico, acetil ← ácido acético. */
export function acidNameFromAcylPrefix(acyl) {
  if (/^[\d,]*['′].*\)$/.test(acyl)) {
    const unit = acidNameFromAcylPrefix(acyl.slice(0, -1));
    return unit && unit + ')';
  }
  // P-65.2.1.5: the acyl groups of carbonic acid and its analogues.
  if (acyl === 'carbonil') return 'ácido carbonico';
  if (/^carbono(?:tio|seleno|teluro)il$/.test(acyl))
    return 'O,O-ácido ' + acyl.slice(0, -'il'.length) + 'ico';
  // P-65.5.1: and that of oxamic acid.
  if (/carbamoil$|^oxamoil$/.test(acyl)) return 'ácido ' + acyl.slice(0, -'oil'.length) + 'ico';
  if (/carbono(?:fluor|clor|brom|iod|az|cian)idoil$/.test(acyl))
    return 'ácido ' + acyl.slice(0, -'oil'.length) + 'ico';
  // P-65.2.1.4: carbonocianidotioil.
  if (/carbono(?:fluor|clor|brom|iod|az|cian)ido(?:tio|seleno|teluro)il$/.test(acyl))
    return 'O-ácido ' + acyl.slice(0, -'il'.length) + 'ico';
  // P-65.1.7.2.2: etanimidoil, benzenocarboximidoil, etanohidrazonoil.
  if (/(?:imid|hidrazon)oil$/.test(acyl)) return 'ácido ' + acyl.slice(0, -'oil'.length) + 'ico';
  // P-65.3.2.2.2: metanossulfonil, 4-metilbenzeno-1-sulfonil, ciclo-hexanossulfinil, seleninil.
  if (/(?:sulf|selen|telur)[io]nil$/.test(acyl)) return 'ácido ' + acyl.slice(0, -'il'.length) + 'ico';
  if (acyl.endsWith('carbonil')) return 'ácido ' + acyl.slice(0, -'carbonil'.length) + 'carboxilico';
  // P-65.1.7.2.1: the acyl groups of retained acids end in "-il" (acetil ← ácido acético).
  for (const retained of RETAINED_ACYL_NAMES)
    if (acyl.endsWith(retained)) return 'ácido ' + acyl.slice(0, -'il'.length) + 'ico';
  // P-65.1.7.2.3: a thioacyl group comes from the O-acid, -CS-OH.
  if (/(?:tio|seleno|teluro)il$/.test(acyl)) return 'O-ácido ' + acyl.slice(0, -'il'.length) + 'ico';
  if (acyl.endsWith('oil')) return 'ácido ' + acyl.slice(0, -'il'.length) + 'ico';
  return null;
}
/* P-73.6 (1): a cationic substituent group, "<cation>il": a mononuclear cation (azanioil, trimetilfosfanioil,
   dimetilsulfanioil, P-73.1.1.1), an aminium (N,N-dimetilmetanaminioil, P-73.1.2) or a guanidinium
   (guanidinioil, P-73.1.2.1), the free valence at the cationic center, the nitrogen atom N of a guanidinium.
   The other Portuguese spelling, "-iumil", is read as this one (lexicon.js), and "guanidinio" too, the
   name of the cation as a prefix. The internal name of the cation, or null. */
export const MONONUCLEAR_CATION_NAMES = Object.values(MONONUCLEAR_CATION_STEMS).map(stem => stem + 'io');
export function cationNameOfCationylPrefix(name) {
  const text = normalizeEnclosingMarks(name);
  if (/guanidinio(?:il)?$/.test(text)) return text.replace(/il$/, '');
  if (!/ioil(?:ideno)?$/.test(text)) return null;
  const cation = text.replace(/il(?:ideno)?$/, '');
  return /[ai]minio$/.test(cation) || MONONUCLEAR_CATION_NAMES.some(parent => cation.endsWith(parent))
    ? cation
    : null;
}
/* P-73.6: a group of a cationic ring is named and read as the carboxylate of the ring, whose suffix takes the
   locant of the free valence: 1-metilpiridin-1-io-4-carboxilato, 1-metilpiridin-1-io-4-il. */
export const RING_CATIONYL = /(?:-io|-1-ilio)-[^-()]+(?:\([^()]*\))?-il$/;
export const ringCationylName = carboxylate => {
  const name = carboxylate?.replace(/carboxilato$/, 'il');
  return name && name !== carboxylate && RING_CATIONYL.test(name) ? name : null;
};
/* P-65.1.7: the acyl group of a carboxylic acid, and the number of acid groups it has lost:
   -oic acid → -oyl, -carboxylic acid → -carbonyl, a retained -ic acid → -yl (acetyl, oxalyl);
   butanedioic acid → butanedioyl (2). Null for other acids (peroxy acids, sulfonic acids…). */
const CHALCOGEN_ACID_ENDING =
  /(?:sulf|selen|telur)[io]n(?:ico|o?(?:(?:di)?(?:imid|hidrazon|tio|seleno|teluro)o?)+ico)$/;
export function acylGroupFromAcidName(acidName) {
  if (!/^(?:O(?:,O)*-)?ácido /.test(acidName ?? '')) return null;
  const body = acidName.slice(acidName.indexOf(' ') + 1);
  // P-15.3: the acid multiplied by a central group, 5,5′-oxidi(benzeno-1,3-dicarbonil).
  if (/^[\d,]*′.*\)$/.test(body)) {
    const unit = acylGroupFromAcidName('ácido ' + body.slice(0, -1));
    return unit && { ...unit, name: unit.name + ')' };
  }
  // P-65.2.1.5: carbonil, carbonotioil, dimetilcarbamoil, carbonocloridoil.
  if (body === 'carbonico') return { name: 'carbonil', count: 2 };
  if (/^carbono(?:tio|seleno|teluro)ico$/.test(body))
    return { name: body.slice(0, -'ico'.length) + 'il', count: 2 };
  if (/carbamico$|carbono(?:fluor|clor|brom|iod|az|cian)idico$/.test(body))
    return { name: body.slice(0, -'ico'.length) + 'oil', count: 1 };
  const multiplied = ending => {
    for (const [count, multiplier] of Object.entries(IUPAC_MULTIPLIERS))
      if (body.endsWith(multiplier + ending)) return +count;
    return 1;
  };
  // P-65.2.1.5: carbonimidoil, carbonohidrazonoil.
  if (/(?:^|[a-z)\]}])carbon(?:imid|ohidrazon)ico$/.test(body))
    return { name: body.slice(0, -'ico'.length) + 'oil', count: 2 };
  // P-65.3.2.2.2, P-65.3.2.3: of the acids of sulfur, selenium and tellurium and their analogues
  // (metanossulfonimidoil, benzenosseleninil).
  const [chalcogenSuffix] = CHALCOGEN_ACID_ENDING.exec(body) ?? [];
  if (chalcogenSuffix)
    return {
      name: body.slice(0, -'ico'.length) + (/(?:imid|hidrazon)ico$/.test(body) ? 'oil' : 'il'),
      count: multiplied(chalcogenSuffix)
    };
  // P-65.1.7.2.2: the acyl groups of imidic and hydrazonic acids.
  const [nitrogenSuffix] = /(?:carbox|carbo)?(?:imid|hidrazon)ico$/.exec(body) ?? [];
  if (nitrogenSuffix)
    return { name: body.slice(0, -'ico'.length) + 'oil', count: multiplied(nitrogenSuffix) };
  if (body.endsWith('carboxilico'))
    return { name: body.slice(0, -'carboxilico'.length) + 'carbonil', count: multiplied('carboxilico') };
  // P-65.5.1: brometo de oxamoíla.
  if (body === 'oxamico') return { name: 'oxamoil', count: 1 };
  const retained = [1, 2].flatMap(length => [1, 2].map(count => retainedChainParent('acid', length, count)));
  const retainedAcid = retained.find(entry => entry && body.endsWith(entry.name));
  if (retainedAcid) return { name: body.slice(0, -'ico'.length) + 'il', count: retainedAcid.count };
  if (body.endsWith('oico') && !body.endsWith('peroxoico'))
    return { name: body.slice(0, -'ico'.length) + 'il', count: multiplied('oico') };
  return null;
}
/* The substituent prefix of a monocarboxylic acid's acyl group (acetil, 3-cloropropanoil); it is
   simple when the acid is unsubstituted. */
/* P-65.3.2.2.2: the element of the central atom of an acid named by a suffix, by its ending. */
const CENTER_OF_STEM = { sulf: 'S', sele: 'Se', telu: 'Te' };
export const acidCenterElement = acidName =>
  CENTER_OF_STEM[CHALCOGEN_ACID_ENDING.exec(acidName)?.[0].slice(0, 4)] ?? 'C';
export function acylPrefixFromAcidName(acidName) {
  const acyl = acylGroupFromAcidName(acidName);
  return acyl?.count === 1 ? acylPrefix(acyl.name, !isSimplePrefixName(acyl.name)) : null;
}
/* The ends of an amide or hydrazide name of two parts: (metanosulfonamido), (etanosulfonodiimidamido), (etanohidrazonamido),
   (metanimidohidrazido), (hidrazinacarbohidrazido), (hidrazinacarboxamido). */
const COMPOUND_AMIDO =
  /(?:hidrazinacarbox|sulf[io]n(?:o?(?:di)?imid)?|tio|seleno|teluro|hidrazon)amido$|(?:imido|carbo|sulf[io]no)hidrazido$/;
/* An acylamido or acylhydrazido prefix; it is compound when its amide is substituted, and enclosed
   too on a sulfonamide, whose name has two parts ((metanosulfonamido), P-66.1.1.4.4). */
export function acylaminoPrefixNamed(name) {
  // So it is with "tio" (P-66.1.4.4: 4-(ethanethioamido)benzamide).
  return acylaminoPrefix(name, !/^[a-z]+(amido|hidrazido)$/.test(name) || COMPOUND_AMIDO.test(name));
}
/* P-66.1.1.4.4: the acylamido prefix of an amide: -amide → -amido (propanamido); acetamido is
   retained. It is simple when the amide is unsubstituted (no locant or enclosing mark). */
export function acylaminoPrefixFromAmideName(amideName) {
  if (!amideName?.endsWith('amida')) return null;
  const name = amideName.slice(0, -1) + 'o';
  return acylaminoPrefixNamed(name);
}
/* P-66.3.2.3: the acylhydrazido prefix of a hydrazide: -hidrazida → -hidrazido (acetohidrazido,
   N-etilacetohidrazido), simple when the hydrazide is unsubstituted. */
export function acylhydrazidoPrefixFromHydrazideName(hydrazideName) {
  if (!hydrazideName?.endsWith('hidrazida') || hydrazideName.includes('N′')) return null;
  return acylaminoPrefixNamed(hydrazideName.slice(0, -1) + 'o');
}
/* Whether a prefix is of a hydrazonamide, of an imidohydrazide or of the hydrazide of hydrazine or diazene, not of
   another amide or hydrazide that the group has. */
export const isHydrazonamido = prefix => /hidrazonamido$/.test(prefix?.name ?? '');
export const isImidohydrazido = prefix =>
  /(?:imido|(?:hidrazina|diazeno)carbo)hidrazido$/.test(prefix?.name ?? '');
/* The acylamido prefix of an acyl prefix, through its amide (-oyl → -amide, -carbonyl → -carboxamide). */
/* P-66.1.1.4.4: retained acylamino prefix. */
/* Acyl groups of the retained acids (formil, acetil, oxalil; P-65.1.7.2.1). */
const RETAINED_ACYL_NAMES = Object.freeze(
  [1, 2]
    .flatMap(length => [1, 2].map(count => retainedChainParent('acid', length, count)))
    .filter(Boolean)
    .map(acid => acid.name.replace(/ico$/, 'il'))
);
export function acylPrefixNamed(name) {
  return acylPrefix(name, !isSimplePrefixName(name));
}
