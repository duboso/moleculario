import test from 'node:test';
import assert from 'node:assert/strict';
import { ChargeModel, implicitH } from '../src/modules/chemistry.js';
import { MAX_BONDS, MAX_LAYOUT_ATOMS, MAX_SEARCH_CHARS, norm } from '../src/modules/constants.js';
import { findRings, validateGraph } from '../src/modules/graph.js';
import { createNomenclature } from '../src/modules/nomenclature.js';
import { parseSMILES } from '../src/modules/smiles.js';

let nomenclature;
const MoleculeIO = {
  validateGraph,
  parseSMILES: value => parseSMILES(value, nomenclature.normalizeNonStereogenicTetrahedralMarks)
};
nomenclature = createNomenclature({ ChargeModel, MoleculeIO });

function namingGraphFromSmiles(smiles) {
  const graph = MoleculeIO.parseSMILES(smiles);
  graph.atoms.forEach((atom, id) => {
    atom.id = id;
    atom.x = 0;
    atom.y = 0;
  });
  return graph;
}

function primaryAmine(carbonCount, attachmentLocant = 1) {
  const atoms = Array.from({ length: carbonCount }, (_, i) => ({ id: 10 + i, el: 'C', q: 0 }));
  atoms.push({ id: 90, el: 'N', q: 0 });
  const bonds = Array.from({ length: carbonCount - 1 }, (_, i) => ({ a: 10 + i, b: 11 + i, o: 1 }));
  bonds.push({ a: 90, b: 10 + attachmentLocant - 1, o: 1 });
  return { atoms, bonds };
}

test('primary amines keep the carbon count and suffix locant', () => {
  assert.equal(nomenclature.nameSimplePrimaryAmine(primaryAmine(3)), 'propan-1-amina');
  assert.equal(nomenclature.nameSimplePrimaryAmine(primaryAmine(4)), 'butan-1-amina');
  assert.equal(nomenclature.nameSimplePrimaryAmine(primaryAmine(4, 2)), 'butan-2-amina');
});

test('the amine canonicalizer repairs the former amino-prefix form', () => {
  assert.equal(nomenclature.canonicalizePrincipalAmineName('1-aminobutano'), 'butan-1-amina');
  assert.equal(nomenclature.canonicalizePrincipalAmineName('2-aminobutano'), 'butan-2-amina');
});

test('the simple primary-amine rule declines branched carbon skeletons', () => {
  const graph = primaryAmine(4);
  graph.bonds[1] = { a: 11, b: 13, o: 1 };
  graph.bonds.push({ a: 10, b: 12, o: 1 });
  assert.equal(nomenclature.nameSimplePrimaryAmine(graph), null);
});

test('the full naming module parses and names a simple amine graph', () => {
  const graph = nomenclature.parseIUPACName('butan-1-amina');
  assert.ok(graph);
  assert.equal(nomenclature.nameMoleculeIUPAC(graph), 'butan-1-amina');
});

test('simple ethers and secondary amines use substitutive names', () => {
  const cases = [
    ['CCOCC', 'etoxietano'],
    ['COC', 'metoximetano'],
    ['CCNCC', 'N-etiletanamina']
  ];
  for (const [smiles, expected] of cases) {
    const graph = namingGraphFromSmiles(smiles);
    assert.equal(nomenclature.nameMoleculeIUPAC(graph), expected);
    assert.ok(nomenclature.parseIUPACName(expected));
  }
});

test('core characteristic-group priorities generate names that the parser rebuilds', () => {
  const cases = [
    ['NC(=O)CCO', '3-hidroxipropanamida'],
    ['N#CCC=O', '3-oxopropanonitrila'],
    ['O=CC(=O)O', 'ácido 2-oxoetanoico'],
    ['CC(=O)OC', 'etanoato de metila'],
    ['CC(=O)Cl', 'cloreto de etanoíla'],
    ['CCS', 'etanotiol'],
    ['CC(C)O', 'propan-2-ol'],
    ['CC=CC#N', 'but-2-enonitrila']
  ];
  for (const [smiles, expected] of cases) {
    const graph = namingGraphFromSmiles(smiles);
    assert.equal(nomenclature.nameMoleculeIUPAC(graph), expected, smiles);
    const reconstructed = nomenclature.parseIUPACName(expected);
    assert.ok(reconstructed, expected);
    reconstructed.atoms.forEach((atom, id) => { atom.id = id; });
    assert.equal(nomenclature.nameMoleculeIUPAC(reconstructed), expected, expected);
  }
});

test('acyclic secondary imides use an N-acyl primary-amide construction', () => {
  const cases = [
    ['O=CNC=O', 'N-metanoilmetanamida'],
    ['O=CNC(=O)C', 'N-metanoiletanamida'],
    ['CC(=O)NC(=O)C', 'N-etanoiletanamida'],
    ['CCC(=O)NC(=O)C', 'N-etanoilpropanamida'],
    ['CC(=O)NC(=O)CC', 'N-etanoilpropanamida'],
    ['CCCC(=O)NC(=O)CC', 'N-propanoilbutanamida']
  ];
  for (const [smiles, expected] of cases) {
    const graph = namingGraphFromSmiles(smiles);
    assert.equal(nomenclature.nameMoleculeIUPAC(graph), expected, smiles);
    const reconstructed = nomenclature.parseIUPACName(expected);
    assert.ok(reconstructed, expected);
    reconstructed.atoms.forEach((atom, id) => { atom.id = id; });
    assert.equal(nomenclature.nameMoleculeIUPAC(reconstructed), expected, expected);
  }
});

test('English N-acyl amide names and existing anhydride/imide paths remain readable', () => {
  for (const [input, expected] of [
    ['N-formylformamide', 'N-metanoilmetanamida'],
    ['N-formylacetamide', 'N-metanoiletanamida'],
    ['N-acetylacetamide', 'N-etanoiletanamida'],
    ['N-acetylethanamide', 'N-etanoiletanamida'],
    ['N-ethanoylpropanamide', 'N-etanoilpropanamida']
  ]) {
    const graph = nomenclature.parseIUPACName(input);
    assert.ok(graph, input);
    graph.atoms.forEach((atom, id) => { atom.id = id; });
    assert.equal(nomenclature.nameMoleculeIUPAC(graph), expected, input);
  }
  for (const [smiles, expected] of [
    ['CC(=O)OC(=O)C', 'anidrido etanoico'],
    ['CCC(=O)OC(=O)C', 'anidrido etanoico propanoico'],
    ['O=C1CCC(=O)N1', 'pirrolidin-2,5-diona']
  ]) {
    const graph = namingGraphFromSmiles(smiles);
    assert.equal(nomenclature.nameMoleculeIUPAC(graph), expected, smiles);
    const reconstructed = nomenclature.parseIUPACName(expected);
    assert.ok(reconstructed, expected);
    reconstructed.atoms.forEach((atom, id) => { atom.id = id; });
    assert.equal(nomenclature.nameMoleculeIUPAC(reconstructed), expected, expected);
  }
});

test('acyclic sulfides, sulfoxides and sulfones use sulfur substituent prefixes', () => {
  const cases = [
    ['CS(C)', '(metilsulfanil)metano'],
    ['CCSCC', '(etilsulfanil)etano'],
    ['CS(C)=O', '(metanosulfinil)metano'],
    ['CCS(=O)CCC', '1-(etanosulfinil)propano'],
    ['CS(=O)(=O)C', '(metanosulfonil)metano'],
    ['CCS(=O)(=O)CC', '(etanosulfonil)etano'],
    ['CC(=O)CCSCC', '4-(etilsulfanil)butan-2-ona'],
    ['CC(=O)CCS(=O)C', '4-(metanosulfinil)butan-2-ona'],
    ['CC(=O)CCS(=O)(=O)C', '4-(metanosulfonil)butan-2-ona'],
    ['CC(=O)CCS(=O)CCC', '4-(propanosulfinil)butan-2-ona'],
    ['CC(O)CCSCC', '4-(etilsulfanil)butan-2-ol'],
    ['CC(O)CCS(=O)(=O)C', '4-(metanosulfonil)butan-2-ol'],
    ['OCCS(=O)(=O)C', '2-(metanosulfonil)etan-1-ol']
  ];
  for (const [smiles, expected] of cases) {
    const graph = namingGraphFromSmiles(smiles);
    assert.equal(nomenclature.nameMoleculeIUPAC(graph), expected, smiles);
    const reconstructed = nomenclature.parseIUPACName(expected);
    assert.ok(reconstructed, expected);
    reconstructed.atoms.forEach((atom, id) => { atom.id = id; });
    assert.equal(nomenclature.nameMoleculeIUPAC(reconstructed), expected, expected);
  }
  for (const [input, expected] of [
    ['(methylsulfanyl)methane', '(metilsulfanil)metano'],
    ['(methanesulfinyl)methane', '(metanosulfinil)metano'],
    ['(ethanesulfonyl)ethane', '(etanosulfonil)etano'],
    ['1-(ethanesulfinyl)propane', '1-(etanosulfinil)propano'],
    ['1-(ethylsulfinyl)propane', '1-(etanosulfinil)propano'],
    ['4-(ethylsulfanyl)butan-2-one', '4-(etilsulfanil)butan-2-ona'],
    ['4-(methanesulfinyl)butan-2-one', '4-(metanosulfinil)butan-2-ona'],
    ['4-(methylsulfonyl)butan-2-one', '4-(metanosulfonil)butan-2-ona'],
    ['2-(methanesulfonyl)ethan-1-ol', '2-(metanosulfonil)etan-1-ol']
  ]) {
    const graph = nomenclature.parseIUPACName(input);
    assert.ok(graph, input);
    graph.atoms.forEach((atom, id) => { atom.id = id; });
    assert.equal(nomenclature.nameMoleculeIUPAC(graph), expected, input);
  }
});

test('primary sulfonamides and sulfinamides use the P-66.1.1.2 suffixes', () => {
  const cases = [
    ['CS(=O)(=O)N', 'metanosulfonamida'],
    ['CC(S(=O)N)CC', 'butano-2-sulfinamida'],
    ['CC(=O)CCS(=O)(=O)N', '3-oxobutano-1-sulfonamida'],
    ['NC(=O)CCS(=O)(=O)N', '3-sulfamoilpropanamida'],
    ['O=C(O)CCS(=O)(=O)N', 'ácido 3-sulfamoilpropanoico']
  ];
  for (const [smiles, expected] of cases) {
    const graph = namingGraphFromSmiles(smiles);
    assert.equal(nomenclature.nameMoleculeIUPAC(graph), expected, smiles);
    const reconstructed = nomenclature.parseIUPACName(expected);
    assert.ok(reconstructed, expected);
    reconstructed.atoms.forEach((atom, id) => { atom.id = id; });
    assert.equal(nomenclature.nameMoleculeIUPAC(reconstructed), expected, expected);
  }
  for (const [input, expected] of [
    ['methanesulfonamide', 'metanosulfonamida'],
    ['butane-2-sulfinamide', 'butano-2-sulfinamida'],
    ['3-sulfamoylpropanoic acid', 'ácido 3-sulfamoilpropanoico']
  ]) {
    const graph = nomenclature.parseIUPACName(input);
    assert.ok(graph, input);
    graph.atoms.forEach((atom, id) => { atom.id = id; });
    assert.equal(nomenclature.nameMoleculeIUPAC(graph), expected, input);
  }
});

test('primary carboxylic hydrazides follow the P-66.3.1 rules and rebuild the N–N group', () => {
  const cases = [
    ['O=CNN', 'formohidrazida', 'formohydrazide'],
    ['CC(=O)NN', 'acetohidrazida', 'acetohydrazide'],
    ['CCCCCC(=O)NN', 'pentanohidrazida', 'pentanehydrazide'],
    ['O=C(NN)C1CCCCC1', 'ciclohexanocarbohidrazida', 'cyclohexanecarbohydrazide'],
    ['O=C(N(C)N)C1CCCCC1', 'N-metilciclohexanocarbohidrazida', 'N-methylcyclohexanecarbohydrazide'],
    ['O=C(NN(C))C1CCCCC1', 'N′-metilciclohexanocarbohidrazida', "N'-methylcyclohexanecarbohydrazide"],
    ['O=C(NN)C1CC(C)CCC1', '3-metilciclohexanocarbohidrazida', '3-methylcyclohexanecarbohydrazide'],
    ['O=C(NN)c1ccccc1', 'benzohidrazida', 'benzohydrazide'],
    ['O=C(c1ccccc1)N(C)N', 'N-metilbenzohidrazida', 'N-methylbenzohydrazide'],
    ['O=C(c1ccccc1)NN(C)', 'N′-metilbenzohidrazida', "N'-methylbenzohydrazide"]
  ];
  for (const [smiles, expected, englishName] of cases) {
    const graph = namingGraphFromSmiles(smiles);
    assert.equal(nomenclature.nameMoleculeIUPAC(graph), expected, smiles);
    const reconstructed = nomenclature.parseIUPACName(expected);
    assert.ok(reconstructed, expected);
    reconstructed.atoms.forEach((atom, id) => { atom.id = id; });
    assert.equal(nomenclature.nameMoleculeIUPAC(reconstructed), expected, expected);

    const english = nomenclature.parseIUPACName(englishName);
    assert.ok(english, englishName);
    english.atoms.forEach((atom, id) => { atom.id = id; });
    assert.equal(nomenclature.nameMoleculeIUPAC(english), expected, englishName);
  }
  for (const [smiles, expected, englishName] of [
    ['CC(=O)N(C)N', 'N-metilacetohidrazida', 'N-methylacetohydrazide'],
    ['CC(=O)NN(C)C', 'N′,N′-dimetilacetohidrazida', "N',N'-dimethylacetohydrazide"],
    ['CC(=O)N(C)N(C)', 'N,N′-dimetilacetohidrazida', "N,N'-dimethylacetohydrazide"]
  ]) {
    const graph = namingGraphFromSmiles(smiles);
    assert.equal(nomenclature.nameMoleculeIUPAC(graph), expected, smiles);
    const reconstructed = nomenclature.parseIUPACName(expected);
    assert.ok(reconstructed, expected);
    reconstructed.atoms.forEach((atom, id) => { atom.id = id; });
    assert.equal(nomenclature.nameMoleculeIUPAC(reconstructed), expected, expected);

    const english = nomenclature.parseIUPACName(englishName);
    assert.ok(english, englishName);
    english.atoms.forEach((atom, id) => { atom.id = id; });
    assert.equal(nomenclature.nameMoleculeIUPAC(english), expected, englishName);
  }
  const systematicBenzene = nomenclature.parseIUPACName('benzenecarbohydrazide');
  assert.ok(systematicBenzene, 'benzenecarbohydrazide');
  systematicBenzene.atoms.forEach((atom, id) => { atom.id = id; });
  assert.equal(nomenclature.nameMoleculeIUPAC(systematicBenzene), 'benzohidrazida');
  assert.equal(nomenclature.parseIUPACName('ciclohexanohidrazida'), null);
});

test('retained formohydrazide names allow simple N and N′ substitution', () => {
  for (const [smiles, expected, englishName] of [
    ['O=CN(C)N', 'N-metilformohidrazida', 'N-methylformohydrazide'],
    ['O=CNN(C)', 'N′-metilformohidrazida', "N'-methylformohydrazide"],
    ['O=CN(C)N(C)', 'N,N′-dimetilformohidrazida', "N,N'-dimethylformohydrazide"],
    ['O=CNN(C)C', 'N′,N′-dimetilformohidrazida', "N',N'-dimethylformohydrazide"]
  ]) {
    const graph = namingGraphFromSmiles(smiles);
    assert.equal(nomenclature.nameMoleculeIUPAC(graph), expected, smiles);
    const reconstructed = nomenclature.parseIUPACName(expected);
    assert.ok(reconstructed, expected);
    reconstructed.atoms.forEach((atom, id) => { atom.id = id; });
    assert.equal(nomenclature.nameMoleculeIUPAC(reconstructed), expected, expected);

    const english = nomenclature.parseIUPACName(englishName);
    assert.ok(english, englishName);
    english.atoms.forEach((atom, id) => { atom.id = id; });
    assert.equal(nomenclature.nameMoleculeIUPAC(english), expected, englishName);
  }
});

test('acyclic skeletal replacement requires at least four isolated heterounits', () => {
  const graph = namingGraphFromSmiles('CCOCCOCCOCCOCC');
  const expected = '3,6,9,12-tetraoxatetradecano';
  assert.equal(nomenclature.nameMoleculeIUPAC(graph), expected);
  const reconstructed = nomenclature.parseIUPACName(expected);
  assert.ok(reconstructed);
  reconstructed.atoms.forEach((atom, id) => { atom.id = id; });
  assert.equal(nomenclature.nameMoleculeIUPAC(reconstructed), expected);
});

test('compound alkoxy naming retains hydroxyl groups on both sides of an ether', () => {
  const expected = '4-(1-hidroxipropoxi)butan-2-ol';
  const graph = namingGraphFromSmiles('CC(O)CCOC(O)CC');
  assert.equal(nomenclature.nameMoleculeIUPAC(graph), expected);
  const reconstructed = nomenclature.parseIUPACName(expected);
  assert.ok(reconstructed);
  reconstructed.atoms.forEach((atom, id) => { atom.id = id; });
  assert.equal(nomenclature.nameMoleculeIUPAC(reconstructed), expected);
});

test('hydroperoxides use peroxol suffixes or the hydroperoxy prefix', () => {
  const cases = [
    ['CCOO', 'etanoperoxol'],
    ['CCCOO', 'propano-1-peroxol'],
    ['CC(C)OO', 'propano-2-peroxol'],
    ['CC(=O)COO', '1-hidroperoxipropan-2-ona'],
    ['CC(O)COO', '1-hidroperoxipropan-2-ol']
  ];
  for (const [smiles, expected] of cases) {
    const graph = namingGraphFromSmiles(smiles);
    assert.equal(nomenclature.nameMoleculeIUPAC(graph), expected);
    const reconstructed = nomenclature.parseIUPACName(expected);
    assert.ok(reconstructed);
    reconstructed.atoms.forEach((atom, id) => { atom.id = id; });
    assert.equal(nomenclature.nameMoleculeIUPAC(reconstructed), expected);
  }
});

test('acyclic dialkyl peroxides use substitutive peroxy prefixes', () => {
  const cases = [
    ['CCOOC', '(metilperoxi)etano'],
    ['CCOOCC', '(etilperoxi)etano'],
    ['CC(C)OOC', '2-(metilperoxi)propano'],
    ['CCOOC(C)C', '2-(etilperoxi)propano'],
    ['c1ccccc1OOC', '(metilperoxi)benzeno'],
    ['OCCOOC', '2-(metilperoxi)etan-1-ol']
  ];
  for (const [smiles, expected] of cases) {
    const graph = namingGraphFromSmiles(smiles);
    assert.equal(nomenclature.nameMoleculeIUPAC(graph), expected);
    const reconstructed = nomenclature.parseIUPACName(expected);
    assert.ok(reconstructed);
    reconstructed.atoms.forEach((atom, id) => { atom.id = id; });
    assert.equal(nomenclature.nameMoleculeIUPAC(reconstructed), expected);
  }
});

test('common English dialkyl-peroxide names parse to localized names', () => {
  const cases = [
    ['(methylperoxy)ethane', '(metilperoxi)etano'],
    ['2-(methylperoxy)propane', '2-(metilperoxi)propano']
  ];
  for (const [englishName, expected] of cases) {
    const graph = nomenclature.parseIUPACName(englishName);
    assert.ok(graph, englishName);
    graph.atoms.forEach((atom, id) => { atom.id = id; });
    assert.equal(nomenclature.nameMoleculeIUPAC(graph), expected, englishName);
  }
});

test('peroxycarboxylic acids use the peroxoic acid suffix', () => {
  const cases = [
    ['CC(=O)O', 'ácido etanoico'],
    ['C(=O)OO', 'ácido metanoperoxoico'],
    ['CC(=O)OO', 'ácido etanoperoxoico'],
    ['CCC(=O)OO', 'ácido propanoperoxoico'],
    ['OOC(=O)C(=O)OO', 'ácido etanodiperoxoico'],
    ['C1CCCCC1C(=O)OO', 'ácido ciclohexanocarboperoxoico'],
    ['c1ccccc1C(=O)OO', 'ácido benzenocarboperoxoico'],
    ['Cc1ccccc1C(=O)OO', 'ácido 2-metilbenzenocarboperoxoico']
  ];
  for (const [smiles, expected] of cases) {
    const graph = namingGraphFromSmiles(smiles);
    assert.equal(nomenclature.nameMoleculeIUPAC(graph), expected);
    const reconstructed = nomenclature.parseIUPACName(expected);
    assert.ok(reconstructed);
    reconstructed.atoms.forEach((atom, id) => { atom.id = id; });
    assert.equal(nomenclature.nameMoleculeIUPAC(reconstructed), expected);
  }
});

test('a terminal peroxyacid group uses hydroperoxy and oxo prefixes with a senior acid', () => {
  const cases = [
    ['O=C(O)CC(=O)OO', 'ácido 3-hidroperoxi-3-oxopropanoico'],
    ['O=C(O)CCCCC(=O)OO', 'ácido 6-hidroperoxi-6-oxohexanoico']
  ];
  for (const [smiles, expected] of cases) {
    const graph = namingGraphFromSmiles(smiles);
    assert.equal(nomenclature.nameMoleculeIUPAC(graph), expected);

    const reconstructed = nomenclature.parseIUPACName(expected);
    assert.ok(reconstructed);
    reconstructed.atoms.forEach((atom, id) => { atom.id = id; });
    assert.equal(nomenclature.nameMoleculeIUPAC(reconstructed), expected);
  }
});

test('a peroxycarbonyl branch uses carbonoperoxoyl and round-trips', () => {
  const graph = namingGraphFromSmiles('O=C(O)c1ccccc1C(=O)OO');
  const expected = 'ácido 2-carbonoperoxoilbenzoico';
  assert.equal(nomenclature.nameMoleculeIUPAC(graph), expected);

  for (const input of [expected, '2-carbonoperoxoylbenzoic acid', '2-(hydroperoxycarbonyl)benzoic acid']) {
    const reconstructed = nomenclature.parseIUPACName(input);
    assert.ok(reconstructed, input);
    reconstructed.atoms.forEach((atom, id) => { atom.id = id; });
    assert.equal(nomenclature.nameMoleculeIUPAC(reconstructed), expected, input);
  }
});

test('common English systematic names parse to the same localized structures', () => {
  const cases = [
    ['ethane', 'etano'],
    ['ethanol', 'etanol'],
    ['ethaneperoxoic acid', 'ácido etanoperoxoico'],
    ['ethanediperoxoic acid', 'ácido etanodiperoxoico'],
    ['3-hydroperoxy-3-oxopropanoic acid', 'ácido 3-hidroperoxi-3-oxopropanoico'],
    ['6-hydroperoxy-6-oxohexanoic acid', 'ácido 6-hidroperoxi-6-oxohexanoico'],
    ['5-carbonoperoxoylpentanoic acid', 'ácido 6-hidroperoxi-6-oxohexanoico'],
    ['cyclohexanecarboperoxoic acid', 'ácido ciclohexanocarboperoxoico'],
    ['benzenecarboperoxoic acid', 'ácido benzenocarboperoxoico'],
    ['ethoxyethane', 'etoxietano'],
    ['N-ethylethanamine', 'N-etiletanamina'],
    ['ethaneperoxol', 'etanoperoxol'],
    ['1-hydroperoxypropan-2-one', '1-hidroperoxipropan-2-ona'],
    ['2-hydroxypropan-1-ol', 'propano-1,2-diol'],
    ['ethanoic acid', 'ácido etanoico'],
    ['but-1-ene', 'but-1-eno'],
    ['hexane-2,5-dione', 'hexano-2,5-diona'],
    ['but-1-yne', 'but-1-ino']
  ];
  for (const [englishName, expected] of cases) {
    const graph = nomenclature.parseIUPACName(englishName);
    assert.ok(graph, englishName);
    graph.atoms.forEach((atom, id) => { atom.id = id; });
    assert.equal(nomenclature.nameMoleculeIUPAC(graph), expected, englishName);
  }
});

test('branched N-alkyl groups prioritize the attachment locant and round-trip', () => {
  const expected = 'N,3-dimetil-N-(3-metilbutil)pentan-1-amina';
  const first = namingGraphFromSmiles('C(C)C(C)CCN(C)CCC(C)C');
  const equivalent = namingGraphFromSmiles('N(C)(CCC(C)C)CCC(C)CC');
  assert.equal(nomenclature.nameMoleculeIUPAC(first), expected);
  assert.equal(nomenclature.nameMoleculeIUPAC(equivalent), expected);
});

test('identical branched N-substituents use bis and round-trip', () => {
  const expected = '3-metil-N,N-bis(3-metilbutil)pentan-1-amina';
  const graph = namingGraphFromSmiles('C(C)C(C)CCN(CCC(C)C)CCC(C)C');
  assert.equal(nomenclature.nameMoleculeIUPAC(graph), expected);
  const reconstructed = nomenclature.parseIUPACName(expected);
  assert.ok(reconstructed);
  assert.equal(reconstructed.atoms.filter(atom => atom.el === 'C').length, 16);
  reconstructed.atoms.forEach((atom, id) => { atom.id = id; });
  assert.equal(nomenclature.nameMoleculeIUPAC(reconstructed), expected);
});

test('the SMILES parser and naming module share chemistry helpers', () => {
  const graph = MoleculeIO.parseSMILES('CCCN');
  assert.equal(graph.atoms.filter(atom => atom.el === 'C').length, 3);
  assert.equal(implicitH('C', 0, 1), 3);
  assert.equal(MAX_LAYOUT_ATOMS, 300);
  assert.equal(MAX_BONDS, 999);
  assert.equal(MAX_SEARCH_CHARS, 2000);
  assert.equal(norm('Amina'), 'amina');
  assert.deepEqual(findRings(2, [[0, 1]]), []);
});
