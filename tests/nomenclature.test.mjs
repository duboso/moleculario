import test from 'node:test';
import assert from 'node:assert/strict';
import { implicitH } from '../src/modules/chemistry.js';
import { MAX_BONDS, MAX_LAYOUT_ATOMS, MAX_SEARCH_CHARS, norm } from '../src/modules/constants.js';
import { findRings, validateGraph } from '../src/modules/graph.js';
import { createNomenclature } from '../src/modules/nomenclature.js';
import { parseSMILES } from '../src/modules/smiles.js';
import { createMoleculeView } from '../src/modules/nomenclature/perception.js';
import {
  analyzeCharacteristicGroups,
  describeSubstitutiveStructure
} from '../src/modules/nomenclature/substitutive.js';
import { renderSubstitutiveName } from '../src/modules/nomenclature/render.js';
import { buildSubstitutiveStructure } from '../src/modules/nomenclature/graph-builder.js';
import { namedGraphsEquivalent } from '../src/modules/nomenclature/verification.js';
import { fusedTemplateNamed } from '../src/modules/nomenclature/fused-rings.js';
import { citeLocant, internalSpelling } from '../src/modules/nomenclature/lexicon.js';
import { numberOrthoFusedSystem } from '../src/modules/nomenclature/fusion-numbering.js';
import { perceiveNamedRingSystem } from '../src/modules/nomenclature/ring-system-hydrides.js';

const nomenclature = createNomenclature();
const MoleculeIO = {
  validateGraph,
  parseSMILES: value => parseSMILES(value, nomenclature.normalizeNonStereogenicTetrahedralMarks)
};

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

test('primary amines are named by the general rules with their suffix locant', () => {
  assert.equal(nomenclature.nameMoleculeIUPAC(primaryAmine(1)), 'metanamina');
  assert.equal(nomenclature.nameMoleculeIUPAC(primaryAmine(3)), 'propan-1-amina');
  assert.equal(nomenclature.nameMoleculeIUPAC(primaryAmine(4)), 'butan-1-amina');
  assert.equal(nomenclature.nameMoleculeIUPAC(primaryAmine(4, 2)), 'butan-2-amina');
  const cyclic = primaryAmine(4);
  cyclic.bonds[1] = { a: 11, b: 13, o: 1 };
  cyclic.bonds.push({ a: 10, b: 12, o: 1 });
  assert.equal(nomenclature.nameMoleculeIUPAC(cyclic), 'ciclobutanamina');
  assert.equal(nomenclature.nameMoleculeIUPAC(namingGraphFromSmiles('CC(C)CN')), '2-metilpropan-1-amina');
  assert.equal(nomenclature.nameMoleculeIUPAC(namingGraphFromSmiles('CC(C)(C)N')), '2-metilpropan-2-amina');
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
    ['O=CC(=O)O', 'ácido oxoacético'],
    ['CC(=O)OC', 'acetato de metila'],
    ['CC(=O)Cl', 'cloreto de acetila'],
    ['CCS', 'etanotiol'],
    ['CC(C)O', 'propan-2-ol'],
    ['CC=CC#N', 'but-2-enonitrila']
  ];
  for (const [smiles, expected] of cases) {
    const graph = namingGraphFromSmiles(smiles);
    assert.equal(nomenclature.nameMoleculeIUPAC(graph), expected, smiles);
    const reconstructed = nomenclature.parseIUPACName(expected);
    assert.ok(reconstructed, expected);
    reconstructed.atoms.forEach((atom, id) => {
      atom.id = id;
    });
    assert.equal(nomenclature.nameMoleculeIUPAC(reconstructed), expected, expected);
  }
});

test('acyclic secondary imides use an N-acyl primary-amide construction', () => {
  const cases = [
    ['O=CNC=O', 'N-formilformamida'],
    ['O=CNC(=O)C', 'N-formilacetamida'],
    ['CC(=O)NC(=O)C', 'N-acetilacetamida'],
    ['CCC(=O)NC(=O)C', 'N-acetilpropanamida'],
    ['CC(=O)NC(=O)CC', 'N-acetilpropanamida'],
    ['CCCC(=O)NC(=O)CC', 'N-propanoilbutanamida']
  ];
  for (const [smiles, expected] of cases) {
    const graph = namingGraphFromSmiles(smiles);
    assert.equal(nomenclature.nameMoleculeIUPAC(graph), expected, smiles);
    const reconstructed = nomenclature.parseIUPACName(expected);
    assert.ok(reconstructed, expected);
    reconstructed.atoms.forEach((atom, id) => {
      atom.id = id;
    });
    assert.equal(nomenclature.nameMoleculeIUPAC(reconstructed), expected, expected);
  }
});

test('English N-acyl amide names and existing anhydride/imide paths remain readable', () => {
  for (const [input, expected] of [
    ['N-formylformamide', 'N-formilformamida'],
    ['N-formylacetamide', 'N-formilacetamida'],
    ['N-acetylacetamide', 'N-acetilacetamida'],
    ['N-acetylethanamide', 'N-acetilacetamida'],
    ['N-ethanoylpropanamide', 'N-acetilpropanamida']
  ]) {
    const graph = nomenclature.parseIUPACName(input);
    assert.ok(graph, input);
    graph.atoms.forEach((atom, id) => {
      atom.id = id;
    });
    assert.equal(nomenclature.nameMoleculeIUPAC(graph), expected, input);
  }
  for (const [smiles, expected] of [
    ['CC(=O)OC(=O)C', 'anidrido acético'],
    ['CCC(=O)OC(=O)C', 'anidrido acético propanoico'],
    ['O=C1CCC(=O)N1', 'pirrolidina-2,5-diona']
  ]) {
    const graph = namingGraphFromSmiles(smiles);
    assert.equal(nomenclature.nameMoleculeIUPAC(graph), expected, smiles);
    const reconstructed = nomenclature.parseIUPACName(expected);
    assert.ok(reconstructed, expected);
    reconstructed.atoms.forEach((atom, id) => {
      atom.id = id;
    });
    assert.equal(nomenclature.nameMoleculeIUPAC(reconstructed), expected, expected);
  }
});

test('acyclic sulfides, sulfoxides and sulfones use sulfur substituent prefixes', () => {
  const cases = [
    ['CS(C)', '(metilsulfanil)metano'],
    ['CCSCC', '(etilsulfanil)etano'],
    ['CS(C)=O', '(metanossulfinil)metano'],
    ['CCS(=O)CCC', '1-(etanossulfinil)propano'],
    ['CS(=O)(=O)C', '(metanossulfonil)metano'],
    ['CCS(=O)(=O)CC', '(etanossulfonil)etano'],
    ['CC(=O)CCSCC', '4-(etilsulfanil)butan-2-ona'],
    ['CC(=O)CCS(=O)C', '4-(metanossulfinil)butan-2-ona'],
    ['CC(=O)CCS(=O)(=O)C', '4-(metanossulfonil)butan-2-ona'],
    ['CC(=O)CCS(=O)CCC', '4-(propanossulfinil)butan-2-ona'],
    ['CC(O)CCSCC', '4-(etilsulfanil)butan-2-ol'],
    ['CC(O)CCS(=O)(=O)C', '4-(metanossulfonil)butan-2-ol'],
    ['OCCS(=O)(=O)C', '2-(metanossulfonil)etan-1-ol']
  ];
  for (const [smiles, expected] of cases) {
    const graph = namingGraphFromSmiles(smiles);
    assert.equal(nomenclature.nameMoleculeIUPAC(graph), expected, smiles);
    const reconstructed = nomenclature.parseIUPACName(expected);
    assert.ok(reconstructed, expected);
    reconstructed.atoms.forEach((atom, id) => {
      atom.id = id;
    });
    assert.equal(nomenclature.nameMoleculeIUPAC(reconstructed), expected, expected);
  }
  for (const [input, expected] of [
    ['(methylsulfanyl)methane', '(metilsulfanil)metano'],
    ['(methanesulfinyl)methane', '(metanossulfinil)metano'],
    ['(ethanesulfonyl)ethane', '(etanossulfonil)etano'],
    ['1-(ethanesulfinyl)propane', '1-(etanossulfinil)propano'],
    ['1-(ethylsulfinyl)propane', '1-(etanossulfinil)propano'],
    ['4-(ethylsulfanyl)butan-2-one', '4-(etilsulfanil)butan-2-ona'],
    ['4-(methanesulfinyl)butan-2-one', '4-(metanossulfinil)butan-2-ona'],
    ['4-(methylsulfonyl)butan-2-one', '4-(metanossulfonil)butan-2-ona'],
    ['2-(methanesulfonyl)ethan-1-ol', '2-(metanossulfonil)etan-1-ol']
  ]) {
    const graph = nomenclature.parseIUPACName(input);
    assert.ok(graph, input);
    graph.atoms.forEach((atom, id) => {
      atom.id = id;
    });
    assert.equal(nomenclature.nameMoleculeIUPAC(graph), expected, input);
  }
});

test('primary sulfonamides and sulfinamides use the P-66.1.1.2 suffixes', () => {
  const cases = [
    ['CS(=O)(=O)N', 'metanossulfonamida'],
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
    reconstructed.atoms.forEach((atom, id) => {
      atom.id = id;
    });
    assert.equal(nomenclature.nameMoleculeIUPAC(reconstructed), expected, expected);
  }
  for (const [input, expected] of [
    ['methanesulfonamide', 'metanossulfonamida'],
    ['butane-2-sulfinamide', 'butano-2-sulfinamida'],
    ['3-sulfamoylpropanoic acid', 'ácido 3-sulfamoilpropanoico']
  ]) {
    const graph = nomenclature.parseIUPACName(input);
    assert.ok(graph, input);
    graph.atoms.forEach((atom, id) => {
      atom.id = id;
    });
    assert.equal(nomenclature.nameMoleculeIUPAC(graph), expected, input);
  }
});

test('primary carboxylic hydrazides follow the P-66.3.1 rules and rebuild the N–N group', () => {
  const cases = [
    ['O=CNN', 'formohidrazida', 'formohydrazide'],
    ['CC(=O)NN', 'acetohidrazida', 'acetohydrazide'],
    ['CCCCCC(=O)NN', 'hexanohidrazida', 'hexanehydrazide'],
    ['C(CCCC)(=O)NN', 'pentanohidrazida', 'pentanehydrazide'],
    ['NCC(=O)NN', '2-aminoacetohidrazida', '2-aminoacetohydrazide'],
    ['C(CCC(=O)NN)(=O)NN', 'butanodi-hidrazida', 'butanedihydrazide'],
    ['C(C(=O)NN)(=O)NN', 'oxalohidrazida', 'oxalohydrazide'],
    ['C(C)(C(=O)NN)(C(=O)NN)C(=O)NN', 'etano-1,1,1-tricarbohidrazida', 'ethane-1,1,1-tricarbohydrazide'],
    [
      'CN(N)C(=O)c1ccc(cc1)C(=O)NNC',
      'N¹,N′⁴-dimetilbenzeno-1,4-dicarbohidrazida',
      "N1,N'4-dimethylbenzene-1,4-dicarbohydrazide"
    ],
    [
      'ClC(C(=O)N(N(C)C)C)C',
      '2-cloro-N,N′,N′-trimetilpropanohidrazida',
      "2-chloro-N,N',N'-trimethylpropanehydrazide"
    ],
    ['O=C(NN)C1CCCCC1', 'ciclo-hexanocarbohidrazida', 'cyclohexanecarbohydrazide'],
    ['O=C(N(C)N)C1CCCCC1', 'N-metilciclo-hexanocarbohidrazida', 'N-methylcyclohexanecarbohydrazide'],
    ['O=C(NN(C))C1CCCCC1', 'N′-metilciclo-hexanocarbohidrazida', "N'-methylcyclohexanecarbohydrazide"],
    ['O=C(NN)C1CC(C)CCC1', '3-metilciclo-hexano-1-carbohidrazida', '3-methylcyclohexane-1-carbohydrazide'],
    ['O=C(NN)c1ccccc1', 'benzohidrazida', 'benzohydrazide'],
    ['O=C(c1ccccc1)N(C)N', 'N-metilbenzohidrazida', 'N-methylbenzohydrazide'],
    ['O=C(c1ccccc1)NN(C)', 'N′-metilbenzohidrazida', "N'-methylbenzohydrazide"]
  ];
  for (const [smiles, expected, englishName] of cases) {
    const graph = namingGraphFromSmiles(smiles);
    assert.equal(nomenclature.nameMoleculeIUPAC(graph), expected, smiles);
    const reconstructed = nomenclature.parseIUPACName(expected);
    assert.ok(reconstructed, expected);
    reconstructed.atoms.forEach((atom, id) => {
      atom.id = id;
    });
    assert.equal(nomenclature.nameMoleculeIUPAC(reconstructed), expected, expected);

    const english = nomenclature.parseIUPACName(englishName);
    assert.ok(english, englishName);
    english.atoms.forEach((atom, id) => {
      atom.id = id;
    });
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
    reconstructed.atoms.forEach((atom, id) => {
      atom.id = id;
    });
    assert.equal(nomenclature.nameMoleculeIUPAC(reconstructed), expected, expected);

    const english = nomenclature.parseIUPACName(englishName);
    assert.ok(english, englishName);
    english.atoms.forEach((atom, id) => {
      atom.id = id;
    });
    assert.equal(nomenclature.nameMoleculeIUPAC(english), expected, englishName);
  }
  const systematicBenzene = nomenclature.parseIUPACName('benzenecarbohydrazide');
  assert.ok(systematicBenzene, 'benzenecarbohydrazide');
  systematicBenzene.atoms.forEach((atom, id) => {
    atom.id = id;
  });
  assert.equal(nomenclature.nameMoleculeIUPAC(systematicBenzene), 'benzohidrazida');
  assert.equal(nomenclature.parseIUPACName('ciclo-hexanohidrazida'), null);
  assertRoundTrip('N1(CCCCC1)C(=O)NN', 'piperidina-1-carbohidrazida');
  assertRoundTrip('n1ccccc1C(=O)NN', 'piridina-2-carbohidrazida');
  assertRoundTrip('C=CCC(=O)NN', 'but-3-enohidrazida');
});

test('hydrazides as prefixes, N′-acyl hydrazides and hydrazine with a suffix (P-66.3, P-68.3.1.2.4)', () => {
  for (const [smiles, expected, englishName] of [
    // P-66.3.2.1, P-66.3.2.2: hydrazinecarbonyl, or hydrazinyl and oxo on a chain.
    [
      'N(N)C(=O)C1=C(C=CC=C1)S(=O)(=O)O',
      'ácido 2-(hidrazinacarbonil)benzeno-1-sulfônico',
      '2-(hydrazinecarbonyl)benzene-1-sulfonic acid'
    ],
    ['N(N)C(CC(=O)O)=O', 'ácido 3-hidrazinil-3-oxopropanoico', '3-hydrazinyl-3-oxopropanoic acid'],
    ['NNC(=O)c1cc(C(=O)NN)cc(C(=O)O)c1', 'ácido 3,5-bis(hidrazinacarbonil)benzoico', null],
    // P-66.3.3.3: an acyl group on N′; the symmetric ones are not identical units (P-15.3).
    ['C(C1=CC=CC=C1)(=O)NNC(C1=CC=CC=C1)=O', 'N′-benzoilbenzohidrazida', 'N′-benzoylbenzohydrazide'],
    [
      'C(C)(=O)N(N(C(CC)=O)C)CC',
      'N′-acetil-N′-etil-N-metilpropanohidrazida',
      'N′-acetyl-N′-ethyl-N-methylpropanehydrazide'
    ],
    ['O=C(NC(=O)c1ccccc1)c1ccccc1', 'N-benzoilbenzamida', 'N-benzoylbenzamide'],
    // P-68.3.1.2.4, P-65.2.1.2: hydrazine as the parent of an attached suffix.
    ['N(N)C(=O)O', 'ácido hidrazinacarboxílico', 'hydrazinecarboxylic acid'],
    ['N(N)C(=O)N', 'hidrazinacarboxamida', 'hydrazinecarboxamide'],
    ['C1(=CC=CC=C1)NC(=O)NN', 'N-fenilhidrazinacarboxamida', 'N-phenylhydrazinecarboxamide'],
    [
      'CC(C)=NNC(=O)N',
      '2-(propan-2-ilideno)hidrazina-1-carboxamida',
      '2-(propan-2-ylidene)hydrazine-1-carboxamide'
    ],
    ['OC(=O)NNC(=O)O', 'ácido hidrazina-1,2-dicarboxílico', 'hydrazine-1,2-dicarboxylic acid'],
    ['NNC(=O)OCC', 'hidrazinacarboxilato de etila', null],
    // A formyl group on hydrazine is a hydrazide (P-66.3.1.2.1).
    ['C(=O)NNc1ccccc1', 'N′-fenilformohidrazida', null],
    // P-66.3.2.3: acylhydrazido prefixes, the free valence on N′; an acyl group on nitrogen 1 of
    // a hydrazinyl group.
    ['C(C)(=O)NNC1=CC=C(C(=O)O)C=C1', 'ácido 4-acetohidrazidobenzoico', '4-acetohydrazidobenzoic acid'],
    [
      'C(C)N(NC1=CC=C(C=C1)S(=O)(=O)O)C(C)=O',
      'ácido 4-(N-etilacetohidrazido)benzeno-1-sulfônico',
      '4-(N-ethylacetohydrazido)benzene-1-sulfonic acid'
    ],
    ['C(=O)NNCCC(=O)O', 'ácido 3-formohidrazidopropanoico', '3-formohydrazidopropanoic acid'],
    [
      'C(C)(=O)N(NCC)C1=CC=C(C(=O)O)C=C1',
      'ácido 4-(1-acetil-2-etilhidrazin-1-il)benzoico',
      '4-(1-acetyl-2-ethylhydrazin-1-yl)benzoic acid'
    ]
  ]) {
    assertRoundTrip(smiles, expected);
    if (!englishName) continue;
    const english = nomenclature.parseIUPACName(englishName);
    assert.ok(english, englishName);
    english.atoms.forEach((atom, id) => {
      atom.id = id;
    });
    assert.equal(nomenclature.nameMoleculeIUPAC(english), expected, englishName);
  }
});

test('nitroso, azido, isocyanato and isocyano prefixes (P-61.4, P-61.5, P-61.8, P-61.9)', () => {
  for (const [smiles, expected, englishName] of [
    ['N(=O)C1=CC=C(C=C1)N=O', '1,4-dinitrosobenzeno', '1,4-dinitrosobenzene'],
    ['OC(=O)CC(N=O)C', 'ácido 3-nitrosobutanoico', null],
    ['N(=[N+]=[N-])CCC1=CC=CC=C1', '(2-azidoetil)benzeno', '(2-azidoethyl)benzene'],
    ['N(=[N+]=[N-])C=1C(=CC2=CC=CC=C2C1)S(=O)(=O)O', 'ácido 3-azidonaftaleno-2-sulfônico', null],
    [
      'N(=[N+]=[N-])C1=CC(=C(C=C1)F)[N+](=O)[O-]',
      '4-azido-1-fluoro-2-nitrobenzeno',
      '4-azido-1-fluoro-2-nitrobenzene'
    ],
    ['NNc1ccc(N=[N+]=[N-])cc1', '(4-azidofenil)hidrazina', null],
    ['O=C(O)c1ccc(C[N+](=O)[O-])cc1', 'ácido 4-(nitrometil)benzoico', null],
    [
      'N(=C=O)C1CC(CC(C1)(C)CN=C=O)(C)C',
      '5-isocianato-1-(isocianatometil)-1,3,3-trimetilciclo-hexano',
      '5-isocyanato-1-(isocyanatomethyl)-1,3,3-trimethylcyclohexane'
    ],
    ['N(=[N+]=[N-])C1=CC=C(C=C1)N=C=O', '1-azido-4-isocianatobenzeno', '1-azido-4-isocyanatobenzene'],
    ['O=C=NCCCCCCN=C=O', '1,6-di-isocianatohexano', '1,6-diisocyanatohexane'],
    ['OC(=O)CCN=C=S', 'ácido 3-isotiocianatopropanoico', '3-isothiocyanatopropanoic acid'],
    ['[N+](#[C-])C1=CC=C(C(=O)O)C=C1', 'ácido 4-isocianobenzoico', '4-isocyanobenzoic acid']
  ]) {
    assertRoundTrip(smiles, expected);
    if (!englishName) continue;
    const english = nomenclature.parseIUPACName(englishName);
    assert.ok(english, englishName);
    english.atoms.forEach((atom, id) => {
      atom.id = id;
    });
    assert.equal(nomenclature.nameMoleculeIUPAC(english), expected, englishName);
  }
});

test('phosphonic acid as a functional parent (P-67.1.1)', () => {
  for (const [smiles, expected, englishName] of [
    ['OP(=O)O', 'ácido fosfônico', 'phosphonic acid'],
    ['OP(=O)(O)c1ccccc1', 'ácido fenilfosfônico', 'phenylphosphonic acid'],
    ['CCP(=O)(O)O', 'ácido etilfosfônico', 'ethylphosphonic acid'],
    ['ClCCP(=O)(O)O', 'ácido (2-cloroetil)fosfônico', '(2-chloroethyl)phosphonic acid'],
    ['N#CCCCCP(=O)(O)O', 'ácido (4-cianobutil)fosfônico', null],
    ['c1ccncc1P(=O)(O)O', 'ácido (piridin-3-il)fosfônico', null],
    ['c1cc2ccc(P(=O)(O)O)cc2nc1(I)', 'ácido (2-iodoquinolin-7-il)fosfônico', null],
    // P-15.3: several phosphonic acid groups make a multiplicative name.
    [
      'OP(=O)(O)c1ccc(P(=O)(O)O)cc1',
      'ácido (1,4-fenileno)bis(fosfônico)',
      '(1,4-phenylene)bis(phosphonic acid)'
    ],
    ['OP(=O)(O)CCP(=O)(O)O', 'ácido (etano-1,2-di-il)bis(fosfônico)', null],
    ['OP(=O)(O)CP(=O)(O)O', 'ácido metilenobis(fosfônico)', 'methylenebis(phosphonic acid)']
  ]) {
    assertRoundTrip(smiles, expected);
    if (!englishName) continue;
    const english = nomenclature.parseIUPACName(englishName);
    assert.ok(english, englishName);
    english.atoms.forEach((atom, id) => {
      atom.id = id;
    });
    assert.equal(nomenclature.nameMoleculeIUPAC(english), expected, englishName);
  }
});

test('silicon, phosphorus and boron mononuclear parents and substituent groups (P-21.1, P-29.3, P-68)', () => {
  for (const [smiles, expected, englishName] of [
    ['C[Si](C)(C)C', 'tetrametilsilano', 'tetramethylsilane'],
    ['CCP(C)C', 'etildi(metil)fosfano', 'ethyldi(methyl)phosphane'],
    ['CCP(C)CCC', 'etil(metil)(propil)fosfano', 'ethyl(methyl)(propyl)phosphane'],
    ['CC[SiH](C(C)C)C(C)C', 'etildi(propan-2-il)silano', 'ethyldi(propan-2-yl)silane'],
    ['CB(C)C', 'trimetilborano', null],
    ['Cl[SiH3]', 'clorossilano', null],
    ['c1ccc2oc(P)cc2c1', '(1-benzofuran-2-il)fosfano', '(1-benzofuran-2-yl)phosphane'],
    ['C[Si](C)(C)CCC1OCCO1', '[2-(1,3-dioxolan-2-il)etil]tri(metil)silano', null],
    ['SCCC[Si](OC)(OC)OC', '3-(trimetoxissilil)propano-1-tiol', '3-(trimethoxysilyl)propane-1-thiol'],
    ['OC(=O)CCPO', 'ácido 3-(hidroxifosfanil)propanoico', '3-(hydroxyphosphanyl)propanoic acid'],
    ['C[Si](C)(C)OCC(=O)O', 'ácido [(trimetilsilil)oxi]acético', null],
    ['c1cn([Si](C)(C)C)cn1', '1-(trimetilsilil)-1H-imidazol', null],
    // P-15.3: multiplied mononuclear parents, enclosed (dissilano is Si2H6, P-16.9.4).
    [
      'C[Si](C)(C)CC(C)[Si](C)(C)C',
      '(propano-1,2-di-il)bis(trimetilsilano)',
      '(propane-1,2-diyl)bis(trimethylsilane)'
    ],
    [
      '[SiH3]c1cc([SiH3])cc([SiH3])c1',
      '(benzeno-1,3,5-tri-il)tris(silano)',
      '(benzene-1,3,5-triyl)tris(silane)'
    ]
  ]) {
    assertRoundTrip(smiles, expected);
    if (!englishName) continue;
    const english = nomenclature.parseIUPACName(englishName);
    assert.ok(english, englishName);
    english.atoms.forEach((atom, id) => {
      atom.id = id;
    });
    assert.equal(nomenclature.nameMoleculeIUPAC(english), expected, englishName);
  }
  // Refused: silanol, silanamine, phosphinous and boronic acids (P-63.1, P-67.1, P-68.1), pseudo
  // ketones (P-64.1.2), siloxanes (P-21.2.3.1), Si-Si chains.
  for (const smiles of [
    'C[Si](C)(C)O',
    'C[Si](C)(C)N(C)C',
    'CP(C)O',
    'CB(O)O',
    'CC(=O)[SiH3]',
    '[SiH3]O[SiH3]',
    'C[SiH2][SiH3]'
  ])
    assert.equal(nomenclature.nameMoleculeIUPAC(namingGraphFromSmiles(smiles)), null, smiles);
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
    reconstructed.atoms.forEach((atom, id) => {
      atom.id = id;
    });
    assert.equal(nomenclature.nameMoleculeIUPAC(reconstructed), expected, expected);

    const english = nomenclature.parseIUPACName(englishName);
    assert.ok(english, englishName);
    english.atoms.forEach((atom, id) => {
      atom.id = id;
    });
    assert.equal(nomenclature.nameMoleculeIUPAC(english), expected, englishName);
  }
});

test('acyclic skeletal replacement requires at least four isolated heterounits', () => {
  const graph = namingGraphFromSmiles('CCOCCOCCOCCOCC');
  const expected = '3,6,9,12-tetraoxatetradecano';
  assert.equal(nomenclature.nameMoleculeIUPAC(graph), expected);
  const reconstructed = nomenclature.parseIUPACName(expected);
  assert.ok(reconstructed);
  reconstructed.atoms.forEach((atom, id) => {
    atom.id = id;
  });
  assert.equal(nomenclature.nameMoleculeIUPAC(reconstructed), expected);
});

test('compound alkoxy naming retains hydroxyl groups on both sides of an ether', () => {
  const expected = '4-(1-hidroxipropoxi)butan-2-ol';
  const graph = namingGraphFromSmiles('CC(O)CCOC(O)CC');
  assert.equal(nomenclature.nameMoleculeIUPAC(graph), expected);
  const reconstructed = nomenclature.parseIUPACName(expected);
  assert.ok(reconstructed);
  reconstructed.atoms.forEach((atom, id) => {
    atom.id = id;
  });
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
    reconstructed.atoms.forEach((atom, id) => {
      atom.id = id;
    });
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
    reconstructed.atoms.forEach((atom, id) => {
      atom.id = id;
    });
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
    graph.atoms.forEach((atom, id) => {
      atom.id = id;
    });
    assert.equal(nomenclature.nameMoleculeIUPAC(graph), expected, englishName);
  }
});

test('peroxycarboxylic acids use the peroxoic acid suffix', () => {
  const cases = [
    ['CC(=O)O', 'ácido acético'],
    ['C(=O)OO', 'ácido metanoperoxoico'],
    ['CC(=O)OO', 'ácido etanoperoxoico'],
    ['CCC(=O)OO', 'ácido propanoperoxoico'],
    ['OOC(=O)C(=O)OO', 'ácido etanodiperoxoico'],
    ['C1CCCCC1C(=O)OO', 'ácido ciclo-hexanocarboperoxoico'],
    ['c1ccccc1C(=O)OO', 'ácido benzenocarboperoxoico'],
    ['Cc1ccccc1C(=O)OO', 'ácido 2-metilbenzeno-1-carboperoxoico']
  ];
  for (const [smiles, expected] of cases) {
    const graph = namingGraphFromSmiles(smiles);
    assert.equal(nomenclature.nameMoleculeIUPAC(graph), expected);
    const reconstructed = nomenclature.parseIUPACName(expected);
    assert.ok(reconstructed);
    reconstructed.atoms.forEach((atom, id) => {
      atom.id = id;
    });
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
    reconstructed.atoms.forEach((atom, id) => {
      atom.id = id;
    });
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
    reconstructed.atoms.forEach((atom, id) => {
      atom.id = id;
    });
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
    ['cyclohexanecarboperoxoic acid', 'ácido ciclo-hexanocarboperoxoico'],
    ['benzenecarboperoxoic acid', 'ácido benzenocarboperoxoico'],
    ['ethoxyethane', 'etoxietano'],
    ['N-ethylethanamine', 'N-etiletanamina'],
    ['ethaneperoxol', 'etanoperoxol'],
    ['1-hydroperoxypropan-2-one', '1-hidroperoxipropan-2-ona'],
    ['2-hydroxypropan-1-ol', 'propano-1,2-diol'],
    ['ethanoic acid', 'ácido acético'],
    ['but-1-ene', 'but-1-eno'],
    ['hexane-2,5-dione', 'hexano-2,5-diona'],
    ['but-1-yne', 'but-1-ino']
  ];
  for (const [englishName, expected] of cases) {
    const graph = nomenclature.parseIUPACName(englishName);
    assert.ok(graph, englishName);
    graph.atoms.forEach((atom, id) => {
      atom.id = id;
    });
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
  reconstructed.atoms.forEach((atom, id) => {
    atom.id = id;
  });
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

function assertRoundTrip(smiles, expected) {
  const graph = namingGraphFromSmiles(smiles);
  assert.equal(nomenclature.nameMoleculeIUPAC(graph), expected, smiles);
  const reconstructed = nomenclature.parseIUPACName(expected);
  assert.ok(reconstructed, expected);
  reconstructed.atoms.forEach((atom, id) => {
    atom.id = id;
  });
  assert.equal(nomenclature.nameMoleculeIUPAC(reconstructed), expected, expected);
}

test('CIP stereodescriptors keep their case and survive the name round trip', () => {
  const cases = [
    ['C/C=C/C', '(2E)-but-2-eno'],
    ['C/C=C\\C', '(2Z)-but-2-eno'],
    ['C/C=C/C=C\\C', '(2Z,4E)-hexa-2,4-dieno'],
    ['C[C@H](O)CC', '(2S)-butan-2-ol'],
    ['C[C@@H](O)CC', '(2R)-butan-2-ol'],
    ['C[C@@H](N)C(=O)O', 'ácido (2R)-2-aminopropanoico'],
    ['C[C@H](Cl)[C@@H](C)Br', '(2R,3S)-2-bromo-3-clorobutano']
  ];
  for (const [smiles, expected] of cases) assertRoundTrip(smiles, expected);
});

test('parsed stereodescriptors build the named configuration', () => {
  const name = graph => {
    graph.atoms.forEach((atom, id) => {
      atom.id = id;
    });
    return nomenclature.nameMoleculeIUPAC(graph);
  };
  assert.equal(name(nomenclature.parseIUPACName('(2E)-but-2-ene')), '(2E)-but-2-eno');
  assert.equal(name(nomenclature.parseIUPACName('(2e)-but-2-eno')), '(2E)-but-2-eno');
  assert.equal(name(nomenclature.parseIUPACName('(2S)-butan-2-ol')), '(2S)-butan-2-ol');
  assert.equal(name(nomenclature.parseIUPACName('(S)-butan-2-ol')), '(2S)-butan-2-ol');
});

test('benzene parents with suffix groups are read back with their prefixes', () => {
  const cases = [
    ['Oc1ccc(Cl)cc1', '4-clorofenol'],
    ['Oc1ccccc1C', '2-metilfenol'],
    ['Oc1cc(Br)cc(Br)c1', '3,5-dibromofenol'],
    ['Nc1ccc(C)cc1', '4-metilanilina'],
    ['Oc1ccccc1O', 'benzeno-1,2-diol'],
    ['Oc1ccc(O)c(Cl)c1', '2-clorobenzeno-1,4-diol'],
    ['Nc1ccc(N)cc1', 'benzeno-1,4-diamina'],
    ['Sc1ccccc1', 'benzenotiol'],
    ['Sc1ccc(Cl)cc1', '4-clorobenzeno-1-tiol'],
    ['O=Cc1ccc(C=O)cc1', 'benzeno-1,4-dicarbaldeído']
  ];
  for (const [smiles, expected] of cases) assertRoundTrip(smiles, expected);
  assert.equal(nomenclature.parseIUPACName('clorofenol'), null);
});

test('the euphonic "a" precedes only consonant-initial unsaturation endings', () => {
  const cases = [
    ['C#CC=C', 'but-1-en-3-ino'],
    ['C#CCC=C', 'pent-1-en-4-ino'],
    ['C#CC#CC=C', 'hex-1-en-3,5-di-ino'],
    ['C=CC#CC=C', 'hexa-1,5-dien-3-ino'],
    ['C=CC=CC#C', 'hexa-1,3-dien-5-ino']
  ];
  for (const [smiles, expected] of cases) assertRoundTrip(smiles, expected);
});

test('paired chain-end suffixes omit their implied locants', () => {
  const cases = [
    ['O=CCC=O', 'propanodial'],
    ['O=CC(C)CC=O', '2-metilbutanodial'],
    ['N#CCCCCC#N', 'hexanodinitrila'],
    ['NC(=O)CCC(N)=O', 'butanodiamida'],
    ['N#CC=CC#N', 'but-2-enodinitrila'],
    ['O=CC=CC=O', 'but-2-enodial']
  ];
  for (const [smiles, expected] of cases) assertRoundTrip(smiles, expected);
  for (const [name, expected] of [
    ['propano-1,3-dial', 'propanodial'],
    ['hexanedinitrile', 'hexanodinitrila']
  ]) {
    const graph = nomenclature.parseIUPACName(name);
    graph.atoms.forEach((atom, id) => {
      atom.id = id;
    });
    assert.equal(nomenclature.nameMoleculeIUPAC(graph), expected, name);
  }
});

test('alkyl and alkoxy prefixes follow P-29.2 and P-63.2.2.2', () => {
  for (const [smiles, expected] of [
    ['CCCc1ccccc1', 'propilbenzeno'],
    ['CC(C)c1ccccc1', '(propan-2-il)benzeno'],
    ['CCCC(CCC)CCC', '4-propilheptano'],
    ['CCCCCOCC', '1-etoxipentano'],
    ['CCCCOCCCCC', '1-butoxipentano'],
    ['CC(C)OC(C)C', '2-[(propan-2-il)oxi]propano'],
    ['CC(C)COCCO', '2-(2-metilpropoxi)etan-1-ol']
  ])
    assertRoundTrip(smiles, expected);
});

test('multiplying prefixes and enclosing marks follow P-16.3 and P-16.5', () => {
  for (const [smiles, expected] of [
    ['CCCCC(CC(C)C)CC(CC(C)C)CCCC', '5,7-bis(2-metilpropil)undecano'],
    ['CCCCC(C(C)C)CC(C(C)C)CCCC', '5,7-di(propan-2-il)undecano'],
    ['CC(=O)CCN(C)CC', '4-[etil(metil)amino]butan-2-ona'],
    ['CC(=O)CCN(C(C)C)C(C)C', '4-[di(propan-2-il)amino]butan-2-ona'],
    ['CC(=O)CCN(C)C', '4-(dimetilamino)butan-2-ona'],
    ['FC(Cl)Br', 'bromo(cloro)(fluoro)metano'],
    ['FC(Cl)Cl', 'dicloro(fluoro)metano'],
    ['CC(C)SCCO', '2-[(propan-2-il)sulfanil]etan-1-ol']
  ])
    assertRoundTrip(smiles, expected);
  // Spellings outside P-16.5.1.3 are still read; a one-carbon group never takes an alkyl prefix.
  for (const [name, expected] of [
    ['4-(ethylmethylamino)butan-2-one', '4-[etil(metil)amino]butan-2-ona'],
    ['bromochlorofluoromethane', 'bromo(cloro)(fluoro)metano'],
    ['1-pentoxybutane', '1-butoxipentano']
  ]) {
    const graph = nomenclature.parseIUPACName(name);
    assert.ok(graph, name);
    graph.atoms.forEach((atom, id) => {
      atom.id = id;
    });
    assert.equal(nomenclature.nameMoleculeIUPAC(graph), expected, name);
  }
});

test('retained aniline and ring-attached nitriles, with Portuguese spelling', () => {
  for (const [smiles, expected] of [
    ['Nc1ccccc1', 'anilina'],
    ['CNc1ccccc1', 'N-metilanilina'],
    ['CCN(C)c1ccc(Cl)cc1', '4-cloro-N-etil-N-metilanilina'],
    ['N#Cc1ccccc1', 'benzonitrila'],
    ['N#Cc1ccc(Cl)cc1', '4-clorobenzonitrila'],
    ['N#CC1CCCCC1', 'ciclo-hexanocarbonitrila'],
    ['CS(=O)(=O)O', 'ácido metanossulfônico'],
    ['OS(=O)(=O)c1ccccc1', 'ácido benzenossulfônico'],
    ['Cc1ccc(S(=O)(=O)O)cc1', 'ácido 4-metilbenzeno-1-sulfônico'],
    ['OC(=O)C1CCCCC1', 'ácido ciclo-hexanocarboxílico'],
    ['CC(=O)Cl', 'cloreto de acetila'],
    ['CNC1CCCCC1', 'N-metilciclo-hexanamina']
  ])
    assertRoundTrip(smiles, expected);
  const graph = nomenclature.parseIUPACName('N-metilbenzenamina');
  graph.atoms.forEach((atom, id) => {
    atom.id = id;
  });
  assert.equal(nomenclature.nameMoleculeIUPAC(graph), 'N-metilanilina');
});

test('saturated heterocycles cite their principal characteristic group as a suffix (P-41, P-44.1.1)', () => {
  for (const [smiles, expected] of [
    ['OC1CCOCC1', 'oxan-4-ol'],
    ['NC1CCOCC1', 'oxan-4-amina'],
    ['OC1CNCCC1O', 'piperidina-3,4-diol'],
    ['OC1COCCO1', '1,4-dioxan-2-ol'],
    ['NC1CCC(O)CO1', '6-aminooxan-3-ol'],
    ['O=C1CC(O)CCO1', '4-hidroxioxan-2-ona'],
    ['O=C1CCC(=O)N1', 'pirrolidina-2,5-diona'],
    ['OC1(CO)CCOCC1', '4-(hidroximetil)oxan-4-ol'],
    ['C([C@@H]1[C@H]([C@@H]([C@H](C(O1)O)O)O)O)O', '(3R,4S,5S,6R)-6-(hidroximetil)oxano-2,3,4,5-tetrol']
  ])
    assertRoundTrip(smiles, expected);
  // The hydroxymethyl chain holds the only alcohol, so it is the parent (P-44.1.1): oxan-4-yl prefix.
  assertRoundTrip('OCC1CCOCC1', '(oxan-4-il)metanol');
});

test('skeletal replacement names are reserved for rings larger than ten members (P-22.2)', () => {
  assertRoundTrip('c1ccncc1', 'piridina');
  assertRoundTrip('C1CCCCCOCCCCC1', 'oxaciclododecano');
});

test('a ring nitrogen is skeletal: 2-methylpyridine is not named as a chain imine (P-22.2)', () => {
  assertRoundTrip('Cc1ccccn1', '2-metilpiridina');
});

test('numerical descriptors in brackets are not treated as enclosing marks', () => {
  assertRoundTrip('C1CC2CCC1C2', 'biciclo[2.2.1]heptano');
  const graph = nomenclature.parseIUPACName('bicyclo[2.2.2]octane');
  assert.ok(graph);
  graph.atoms.forEach((atom, id) => {
    atom.id = id;
  });
  assert.equal(nomenclature.nameMoleculeIUPAC(graph), 'biciclo[2.2.2]octano');
});

test('secondary and tertiary amines choose the parent by P-44 and P-45.2', () => {
  for (const [smiles, expected] of [
    ['CCNCCOCC', 'N-etil-2-etoxietan-1-amina'],
    ['CCNCCCl', '2-cloro-N-etiletan-1-amina'],
    ['CCOCCN(C)C', '2-etoxi-N,N-dimetiletan-1-amina'],
    ['ClCCNCCCl', '2-cloro-N-(2-cloroetil)etan-1-amina'],
    // P-45.2.3: locants in the order of citation, N lower than numerals ('N,2' before '2,N').
    ['CCOCCNCCCl', 'N-(2-cloroetil)-2-etoxietan-1-amina'],
    ['CCNC(C)COC', 'N-etil-1-metoxipropan-2-amina'],
    ['CCSCCN', '2-(etilsulfanil)etan-1-amina']
  ])
    assertRoundTrip(smiles, expected);
  const graph = nomenclature.parseIUPACName('N,N-bis(2-cloroetil)etanamina');
  graph.atoms.forEach((atom, id) => {
    atom.id = id;
  });
  assert.equal(nomenclature.nameMoleculeIUPAC(graph), '2-cloro-N-(2-cloroetil)-N-etiletan-1-amina');
});

test('esters use functional class names built from the acid name (P-65.6.3.2.1)', () => {
  for (const [smiles, expected] of [
    ['CCNCCOC(=O)C', 'acetato de 2-(etilamino)etila'],
    ['CC(=O)OCCN', 'acetato de 2-aminoetila'],
    ['CC(=O)OCCO', 'acetato de 2-hidroxietila'],
    ['CC(=O)OCCCl', 'acetato de 2-cloroetila'],
    ['CC(=O)OC(C)C', 'acetato de propan-2-ila'],
    ['ClCC(=O)OCC', 'cloroacetato de etila'],
    ['CCOC(=O)c1ccccc1', 'benzoato de etila'],
    ['O=C(OC)c1ccccc1O', '2-hidroxibenzoato de metila'],
    ['COC(=O)C1CCCCC1', 'ciclo-hexanocarboxilato de metila'],
    ['C[C@@H](N)C(=O)OC', '(2R)-2-aminopropanoato de metila']
  ])
    assertRoundTrip(smiles, expected);
  // An acid outranks the ester, which is then cited by prefixes on its chain carbon (P-65.6.3.3).
  assertRoundTrip('CCOC(=O)CC(=O)O', 'ácido 3-etoxi-3-oxopropanoico');
});

test('substituted alkyl groups on rings and mononuclear parents', () => {
  for (const [smiles, expected] of [
    ['ClCc1ccccc1', '(clorometil)benzeno'],
    ['FC(F)(F)c1ccccc1', '(trifluorometil)benzeno'],
    ['CCOCC1CCCCC1', '(etoximetil)ciclo-hexano'],
    ['NCCc1ccc(O)c(O)c1', '4-(2-aminoetil)benzeno-1,2-diol'],
    ['OCc1ccccc1', 'fenilmetanol'],
    ['NCc1ccccc1', '1-fenilmetanamina'],
    ['CNCc1ccccc1', '1-fenil-N-metilmetanamina'],
    ['ClCN', '1-clorometanamina']
  ])
    assertRoundTrip(smiles, expected);
});

test('the parent is one carbon component; everything else is a substituent at any depth (P-44.1)', () => {
  for (const [smiles, expected] of [
    ['CC(O)OCCNCC', '1-[2-(etilamino)etoxi]etan-1-ol'],
    ['OCCOCCNCC', '2-[2-(etilamino)etoxi]etan-1-ol'],
    ['CC(=O)CCOCCNCC', '4-[2-(etilamino)etoxi]butan-2-ona'],
    ['CCOCCOCC', '1,2-dietoxietano'],
    ['CCSCCOC', '1-(etilsulfanil)-2-metoxietano']
  ])
    assertRoundTrip(smiles, expected);
  // Every amine nitrogen is a principal group: the parent holds the most of them (P-44.1.1).
  assertRoundTrip('CCNCCNCC', 'N¹,N²-dietiletano-1,2-diamina');
});

test('polyamines and polyamides locate N-prefixes with superscript locants (P-62.2.4, P-66.1.1.3)', () => {
  for (const [smiles, expected] of [
    ['CCNCCCNC', 'N¹-etil-N³-metilpropano-1,3-diamina'],
    ['CCNC(CC)(NC)CCC', 'N³-etil-N′³-metilhexano-3,3-diamina'],
    ['CC(C)(N)CC(C)NC', 'N⁴,2-dimetilpentano-2,4-diamina'],
    ['CNC(CN)CCCN', 'N²-metilpentano-1,2,5-triamina'],
    ['CCNC(CNC)CCCN', 'N²-etil-N¹-metilpentano-1,2,5-triamina'],
    ['CN(C)CCN', 'N¹,N¹-dimetiletano-1,2-diamina'],
    ['NCCNCCN', 'N¹-(2-aminoetil)etano-1,2-diamina'],
    ['CN(C)CCN(C)CCN', 'N¹-(2-aminoetil)-N¹,N²,N²-trimetiletano-1,2-diamina'],
    ['Nc1ccc(Nc2ccccc2)cc1', 'N¹-fenilbenzeno-1,4-diamina'],
    ['c1ccccc1NC1CCCCC1', 'N-ciclo-hexilanilina'],
    ['CCCCNC1CC1', 'N-butilciclopropanamina'],
    ['CNC(=O)CCC(N)=O', 'N¹-metilbutanodiamida'],
    ['CNC(=O)CCCC(=O)NC', 'N¹,N⁵-dimetilpentanodiamida'],
    ['CNC(=O)CC(=O)NC', 'N¹,N³-dimetilpropanodiamida'],
    ['CNC(=O)C(=O)NC', 'N¹,N²-dimetiloxamida']
  ])
    assertRoundTrip(smiles, expected);
  // Nitrogen locants written with plain digits are read too.
  const read = nomenclature.parseIUPACName('N1,N1-dimethylethane-1,2-diamine');
  read.atoms.forEach((atom, id) => {
    atom.id = id;
  });
  assert.equal(nomenclature.nameMoleculeIUPAC(read), 'N¹,N¹-dimetiletano-1,2-diamina');
});

test('multiplicative names with composite or substituted central groups, stereodescriptors and N locants (P-15.3)', () => {
  for (const [smiles, expected] of [
    // P-15.3.1.2: composite central groups; arms cited from the central part, unit side lower.
    ['c1ccccc1COCc1ccccc1', '1,1′-[oxibis(metileno)]dibenzeno'],
    ['c1ccccc1OCCOc1ccccc1', '1,1′-[etano-1,2-di-ilbis(oxi)]dibenzeno'],
    ['c1ccccc1CCOCCc1ccccc1', '1,1′-[oxidi(etano-2,1-di-il)]dibenzeno'],
    ['c1ccccc1OCOc1ccccc1', '1,1′-[metilenobis(oxi)]dibenzeno'],
    ['Oc1ccc(cc1)Oc1ccc(cc1)Oc1ccc(O)cc1', '4,4′-[1,4-fenilenobis(oxi)]difenol'],
    // Substituted central groups.
    ['Oc1ccc(CC(C)(C)Cc2ccc(O)cc2)cc1', '4,4′-(2,2-dimetilpropano-1,3-di-il)difenol'],
    ['Oc1ccc(cc1)C(Cl)c1ccc(O)cc1', '4,4′-(clorometileno)difenol'],
    // P-93.5: descriptors of the central group and of the units (primed locants).
    ['c1ccccc1/C=C/c1ccccc1', '1,1′-[(1E)-eteno-1,2-di-il]dibenzeno'],
    ['C[C@H](O)CCOCC[C@H](C)O', '(2S,2′S)-4,4′-oxidi(butan-2-ol)'],
    ['C[C@@H](O)CCOCC[C@H](C)O', '(2R,2′S)-4,4′-oxidi(butan-2-ol)'],
    // P-15.3.2.2: units with N-prefixes, and free valences on a suffix nitrogen.
    ['CN(C)C(=O)CCSCCC(=O)N(C)C', '3,3′-sulfanodi-ilbis(N,N-dimetilpropanamida)'],
    ['CNc1ccc(Oc2ccc(NC)cc2)cc1', '4,4′-oxibis(N-metilanilina)'],
    ['Nc1ccc(NCNc2ccc(N)cc2)cc1', 'N¹,N¹′-metilenodi(benzeno-1,4-diamina)'],
    ['CC(=O)Nc1ccc(Oc2ccc(NC(C)=O)cc2)cc1', 'N,N′-[oxidi(4,1-fenileno)]diacetamida'],
    // A polyol with a substituted polyvalent group (P-65.6.3.3.3.1).
    ['CC(=O)OCC(O)COC(C)=O', 'diacetato de 2-hidroxipropano-1,3-di-ila']
  ])
    assertRoundTrip(smiles, expected);
});

test('esters of polyacids and polyols, and ester groups as prefixes (P-65.6.3.2, P-65.6.3.3)', () => {
  for (const [smiles, expected] of [
    // P-65.6.3.3.2: one acid, several organyl groups; locants only when they are needed.
    ['COC(=O)CCC(=O)OC', 'butanodioato de dimetila'],
    ['CCOC(=O)CCC(=O)OC', 'butanodioato de etila e metila'],
    ['CCOC(=O)CC(C)C(=O)OC', '2-metilbutanodioato de 4-etila e 1-metila'],
    ['CCOC(=O)C(C(=O)OCC)CC(C)C(=O)OC', 'butano-1,1,3-tricarboxilato de 1,1-dietila e 3-metila'],
    ['ClCCOC(=O)CC(=O)OCCCl', 'propanodioato de bis(2-cloroetila)'],
    ['COC(=O)c1ccc(cc1)C(=O)OC', 'benzeno-1,4-dicarboxilato de dimetila'],
    ['C[C@H](O)C(=O)OC', '(2S)-2-hidroxipropanoato de metila'],
    // P-65.6.3.3.3.1: one polyol, identical acids.
    ['CC(=O)OCCOC(C)=O', 'diacetato de etano-1,2-di-ila'],
    ['CC(=O)OCC(COC(C)=O)OC(C)=O', 'triacetato de propano-1,2,3-tri-ila'],
    ['ClCC(=O)OCCCOC(=O)CCl', 'bis(cloroacetato) de propano-1,3-di-ila'],
    ['CC(=O)Oc1ccc(OC(C)=O)cc1', 'diacetato de 1,4-fenileno'],
    // P-65.6.3.3.4.2: the senior acid is the anion; the senior alcohol component is the organyl.
    ['CC(=O)OCCOC(=O)CCC(=O)OC', 'butanodioato de 2-(acetiloxi)etila e metila'],
    ['CC(=O)OCCOC(=O)CC(=O)OCCOC(C)=O', 'propanodioato de bis[2-(acetiloxi)etila]'],
    ['O=C(Oc1ccccc1)c1cccc(OC(=O)c2ccccc2)c1', '3-(benzoiloxi)benzoato de fenila'],
    ['COC(=O)c1cccc(OC(=O)CCC(=O)Oc2cccc(C(=O)OC)c2)c1', 'butanodioato de bis[3-(metoxicarbonil)fenila]'],
    [
      'COC(=O)CCC(=O)Oc1ccc(OC(=O)CC(=O)OCC)cc1',
      'butanodioato de 4-[(3-etoxi-3-oxopropanoil)oxi]fenila e metila'
    ],
    ['CC(=O)Oc1ccc(cc1)-c1ccc(OC(C)=O)cn1', 'acetato de 6-[4-(acetiloxi)fenil]piridin-3-ila'],
    ['CC(=O)OCCc1ccccc1OC(C)=O', 'acetato de 2-[2-(acetiloxi)etil]fenila'],
    ['CC(=O)OCCc1ccccc1COC(C)=O', 'acetato de 2-{2-[(acetiloxi)metil]fenil}etila'],
    ['COC(=O)c1cc(Oc2cccc(c2)C(=O)OCC)ccc1Cl', '2-cloro-5-[3-(etoxicarbonil)fenoxi]benzoato de metila'],
    // P-65.1.2.3, P-65.6.3.2.3, P-66.1.1.4.3, P-66.1.1.4.4: one-carbon groups and acylamido.
    ['COC(=O)c1ccc(cc1)C(=O)O', 'ácido 4-(metoxicarbonil)benzoico'],
    ['NC(=O)c1ccc(C(=O)OC)cc1', '4-carbamoilbenzoato de metila'],
    ['CN(CC)C(=O)c1ccc(C(=O)O)cc1', 'ácido 4-[etil(metil)carbamoil]benzoico'],
    ['ClC(=O)c1ccc(C(=O)O)cc1', 'ácido 4-carbonocloridoilbenzoico'],
    ['OC(=O)c1ccc(N(C)C(C)=O)cc1', 'ácido 4-(N-metilacetamido)benzoico'],
    // P-63.2.2.2: phenoxy.
    ['OCCOc1ccc(Cl)cc1', '2-(4-clorofenoxi)etan-1-ol']
  ])
    assertRoundTrip(smiles, expected);
});

test('rings as substituents of chains and of other rings (P-29.2, P-32.1, P-44.1)', () => {
  for (const [smiles, expected] of [
    ['OCC1CCCCC1', 'ciclo-hexilmetanol'],
    ['C1CCCCC1CCO', '2-ciclo-hexiletan-1-ol'],
    ['CC(=O)C1CCCCC1', '1-ciclo-hexiletan-1-ona'],
    ['CC(=O)c1ccccc1', '1-feniletan-1-ona'],
    ['OCC1CCC(C)CC1', '(4-metilciclo-hexil)metanol'],
    ['OCc1ccc(C)cc1', '(4-metilfenil)metanol'],
    ['Nc1ccc(Cc2ccccc2)cc1', '4-(fenilmetil)anilina'],
    ['Oc1ccc(C2CCCCC2)cc1', '4-ciclo-hexilfenol'],
    ['CC(C)Cc1ccc(C(C)C(=O)O)cc1', 'ácido 2-[4-(2-metilpropil)fenil]propanoico'],
    ['c1ccccc1CCN(C)C', '2-fenil-N,N-dimetiletan-1-amina'],
    ['CCNCC1CCCCC1', 'N-(ciclo-hexilmetil)etanamina']
  ])
    assertRoundTrip(smiles, expected);
  // Identical rings joined directly form a ring assembly (P-28), the parent: biphenyl-4-ol.
  assert.equal(
    nomenclature.nameMoleculeIUPAC(namingGraphFromSmiles('Oc1ccc(-c2ccccc2)cc1')),
    '[1,1′-bifenil]-4-ol'
  );
});

test('subordinate nitrile, amide, acyl halide and ester groups are cited as prefixes', () => {
  for (const [smiles, expected] of [
    ['OC(=O)CCC#N', 'ácido 3-cianopropanoico'],
    ['OC(=O)c1ccc(C#N)cc1', 'ácido 4-cianobenzoico'],
    ['NC(=O)CCC#N', '3-cianopropanamida'],
    ['COC(=O)CCC#N', '3-cianopropanoato de metila'],
    ['OC(=O)CCC(N)=O', 'ácido 4-amino-4-oxobutanoico'],
    ['OC(=O)CCC(=O)NC', 'ácido 4-(metilamino)-4-oxobutanoico'],
    ['OC(=O)CCC(=O)Cl', 'ácido 4-cloro-4-oxobutanoico'],
    ['OC(=O)CCC(=O)OC', 'ácido 4-metoxi-4-oxobutanoico'],
    ['NC(=O)C[C@H](N)C(=O)O', 'ácido (2S)-2,4-diamino-4-oxobutanoico']
  ])
    assertRoundTrip(smiles, expected);
});

test('acylamino prefixes come from the amide name (P-66.1.1.4.4)', () => {
  for (const [smiles, expected] of [
    ['OC(=O)CCNC(C)=O', 'ácido 3-acetamidopropanoico'],
    ['OC(=O)CCNC(=O)CC', 'ácido 3-propanamidopropanoico'],
    ['OC(=O)CCNC(=O)C(C)OC', 'ácido 3-(2-metoxipropanamido)propanoico'],
    ['OC(=O)c1ccc(NC(=O)c2ccccc2)cc1', 'ácido 4-benzamidobenzoico'],
    ['CC(=O)Nc1ccc(O)cc1', 'N-(4-hidroxifenil)acetamida'],
    ['O=C(NCCCl)c1ccccc1', 'N-(2-cloroetil)benzamida'],
    ['CC(=O)NCCOC(=O)C', 'acetato de 2-acetamidoetila'],
    ['OCC(=O)NCCOC(=O)C', 'acetato de 2-(2-hidroxiacetamido)etila']
  ])
    assertRoundTrip(smiles, expected);
});

test('acyl and acyloxy prefixes are named from the acid (P-65.1.7, P-65.6.3.3)', () => {
  for (const [smiles, expected] of [
    ['OC(=O)c1ccc(C(C)=O)cc1', 'ácido 4-acetilbenzoico'],
    ['OC(=O)c1ccc(C(=O)c2ccccc2)cc1', 'ácido 4-benzoilbenzoico'],
    ['OC(=O)c1ccccc1OC(C)=O', 'ácido 2-(acetiloxi)benzoico'],
    ['OC(=O)CCOC(=O)c1ccccc1', 'ácido 3-(benzoiloxi)propanoico'],
    ['OCC(=O)OC(C)C(=O)O', 'ácido 2-[(hidroxiacetil)oxi]propanoico'],
    ['OC(=O)CCOC=O', 'ácido 3-(formiloxi)propanoico'],
    ['OCC(=O)NCC=O', '2-hidroxi-N-(2-oxoetil)acetamida'],
    ['CCOC=O', 'formato de etila']
  ])
    assertRoundTrip(smiles, expected);
  const aspirin = nomenclature.parseIUPACName('2-(acetyloxy)benzoic acid');
  assert.equal(nomenclature.nameMoleculeIUPAC(aspirin), 'ácido 2-(acetiloxi)benzoico');
});

test('the generator and the reader share one description of a substitutive name', () => {
  for (const [smiles, expected] of [
    ['CC(C)CC(=O)O', 'ácido 3-metilbutanoico'],
    ['C/C=C/C(O)CC', '(4E)-hex-4-en-3-ol'],
    ['C[C@@H](N)C(=O)O', 'ácido (2R)-2-aminopropanoico'],
    ['CNCc1ccccc1', '1-fenil-N-metilmetanamina'],
    ['OC(=O)c1ccc(Cl)cc1', 'ácido 4-clorobenzoico'],
    ['NNC(=O)c1ccccc1', 'benzohidrazida'],
    ['OC1CCC(C)CC1', '4-metilciclo-hexan-1-ol'],
    ['OC(=O)CCC#N', 'ácido 3-cianopropanoico']
  ]) {
    const graph = namingGraphFromSmiles(smiles);
    const view = createMoleculeView(graph);
    const description = describeSubstitutiveStructure(view, analyzeCharacteristicGroups(view));
    assert.ok(description, smiles);
    assert.equal(nomenclature.nameMoleculeIUPAC(graph), expected);
    // Rendering the description gives the internal spelling (unaccented, no junction hyphens).
    assert.equal(norm(renderSubstitutiveName(description)), internalSpelling(norm(expected)));
    // Building the structure from the same description gives back the input structure.
    assert.ok(namedGraphsEquivalent(graph, buildSubstitutiveStructure(description)), smiles);
  }
});

test('substituent prefixes are trees spelled by the citation rules (P-16, P-29, P-63.2.2)', async () => {
  const tree = await import('../src/modules/nomenclature/name-tree.js');
  const methyl = tree.alkylPrefix(1, 1),
    ethyl = tree.alkylPrefix(2, 1),
    chloro = tree.simplePrefix('cloro');
  // Interning: structurally equal prefixes are one object.
  assert.equal(tree.alkylPrefix(1, 1), methyl);
  assert.equal(tree.alkylPrefix(2, 1, [{ loc: 2, prefix: chloro }]).text, '2-cloroetil');
  assert.equal(tree.alkylPrefix(3, 2).text, 'propan-2-il');
  assert.equal(tree.chalcogenylPrefix(ethyl, 'oxi').text, 'etoxi');
  assert.equal(tree.chalcogenylPrefix(tree.alkylPrefix(5, 1), 'oxi').text, 'pentiloxi');
  assert.equal(tree.chalcogenylPrefix(tree.alkylPrefix(3, 2), 'oxi').text, '(propan-2-il)oxi');
  assert.equal(tree.chalcogenylPrefix(methyl, 'sulfanil').text, 'metilsulfanil');
  assert.equal(tree.aminoPrefix([methyl, ethyl]).text, 'etil(metil)amino');
  assert.equal(tree.aminoPrefix([methyl, methyl]).text, 'dimetilamino');
  // P-16.9.1: compound prefixes are multiplied with bis, simple ones with di.
  const chloroethyl = tree.alkylPrefix(2, 1, [{ loc: 2, prefix: chloro }]);
  assert.equal(chloroethyl.compound, true);
  assert.equal(tree.aminoPrefix([chloroethyl, chloroethyl]).text, 'bis(2-cloroetil)amino');
  assert.equal(tree.multipliedPrefix(tree.alkylPrefix(3, 2), 2), 'di(propan-2-il)');
  assert.equal(tree.multipliedPrefix(tree.simplePrefix('sulfanil'), 2), 'bis(sulfanil)');
  // P-14.3.4: no locants inside a one-carbon group; later unlocated prefixes are enclosed.
  const bromo = tree.simplePrefix('bromo'),
    fluoro = tree.simplePrefix('fluoro');
  assert.equal(
    tree.alkylPrefix(1, 1, [
      { loc: 1, prefix: chloro },
      { loc: 1, prefix: chloro },
      { loc: 1, prefix: fluoro }
    ]).text,
    'dicloro(fluoro)metil'
  );
  assert.equal(
    tree.ringPrefix(6, true, [
      { loc: 4, prefix: bromo },
      { loc: 2, prefix: methyl }
    ]).text,
    '4-bromo-2-metilfenil'
  );
});

test('prefix trees read from a name spell back to the same tree', async () => {
  const { IUPAC_PREFIXES, readPrefixTree } = await import('../src/modules/nomenclature/prefixes.js');
  const read = [
    ...new Set([
      ...Object.values(IUPAC_PREFIXES),
      'bis(2-cloroetil)amino',
      'etil(metil)amino',
      '2-metilpropoxi',
      '(propan-2-il)oxi',
      '4-clorofenil',
      '2-(etilamino)etil',
      'acetiloxi',
      '2-metoxipropanamido'
    ])
  ];
  for (const name of read) {
    const tree = readPrefixTree(name);
    assert.ok(tree, name);
    assert.equal(readPrefixTree(tree.text), tree, name);
  }
});

test('a class has a chain-end and an attached suffix, chosen by a general rule (P-65.1.2, P-66.1.1, P-66.5.1, P-66.6.1)', () => {
  for (const [smiles, expected] of [
    // On a ring: the attached suffix, with its locant when prefixes are cited (P-14.3.4).
    ['O=C(O)C1CCCCC1', 'ácido ciclo-hexanocarboxílico'],
    ['O=C1CCCCC1C(=O)O', 'ácido 2-oxociclo-hexano-1-carboxílico'],
    ['ClC1CCC(C#N)CC1', '4-clorociclo-hexano-1-carbonitrila'],
    ['O=CC1CCC(C=O)CC1', 'ciclo-hexano-1,4-dicarbaldeído'],
    ['NC(=O)c1ccccc1C(N)=O', 'benzeno-1,2-dicarboxamida'],
    ['N#Cc1ccc(C#N)cc1', 'benzeno-1,4-dicarbonitrila'],
    // On a chain, more than the two chain ends.
    ['OC(=O)CC(C(=O)O)CC(=O)O', 'ácido propano-1,2,3-tricarboxílico'],
    ['N#CCC(C#N)CC#N', 'propano-1,2,3-tricarbonitrila'],
    // Retained benzene names still apply (P-65.1.1.1).
    ['OC(=O)c1ccc(Cl)cc1', 'ácido 4-clorobenzoico']
  ])
    assertRoundTrip(smiles, expected);
});

test('ring perception finds ring systems, their rank and spiro atoms (P-23.2.2, P-24.1)', async () => {
  const { perceiveRings, isBenzeneRing } = await import('../src/modules/nomenclature/ring-perception.js');
  const perceive = smiles => {
    const graph = MoleculeIO.parseSMILES(smiles),
      adj = graph.atoms.map(() => []);
    for (const bond of graph.bonds) {
      adj[bond.a].push({ i: bond.b, o: bond.o });
      adj[bond.b].push({ i: bond.a, o: bond.o });
    }
    const heavy = new Set(graph.atoms.flatMap((atom, i) => (atom.el === 'H' ? [] : [i])));
    return { graph, adj, rings: perceiveRings(heavy, adj) };
  };
  const summary = smiles =>
    perceive(smiles).rings.systems.map(system => [system.atoms.size, system.rank, system.spiroAtoms.length]);
  assert.deepEqual(summary('CCCC'), []);
  assert.deepEqual(summary('C1CCCCC1'), [[6, 1, 0]]);
  assert.deepEqual(summary('C1CC2CCC1C2'), [[7, 2, 0]]); // bicyclo[2.2.1]heptane
  assert.deepEqual(summary('C1CCC2(CC1)CCCC2'), [[10, 2, 1]]); // spiro[4.5]decane
  assert.deepEqual(summary('c1ccccc1-c1ccccc1'), [
    [6, 1, 0],
    [6, 1, 0]
  ]); // biphenyl: two systems joined by a non-ring bond
  const benzene = perceive('c1ccccc1'),
    cyclohexene = perceive('C1=CCCCC1');
  assert.equal(isBenzeneRing(benzene.rings.systems[0].cycle, benzene.adj, benzene.graph.atoms), true);
  assert.equal(
    isBenzeneRing(cyclohexene.rings.systems[0].cycle, cyclohexene.adj, cyclohexene.graph.atoms),
    false
  );
  // A monocycle comes in ring order: consecutive atoms are bonded.
  const { adj, rings } = perceive('C1CCCCC1');
  const cycle = rings.systems[0].cycle;
  assert.ok(cycle.every((atom, k) => adj[atom].some(edge => edge.i === cycle[(k + 1) % cycle.length])));
});

test('the substitutive grammar reads the hydride ending of a name (P-31.1.4.2.4)', async () => {
  const { readHydrideEnding } = await import('../src/modules/nomenclature/substitutive-grammar.js');
  const chain = length => ({ length, cyclic: false, aromatic: false }),
    ring = length => ({ length, cyclic: true, aromatic: false });
  const read = (ending, hydride) => {
    const parent = readHydrideEnding(ending, hydride);
    return parent && [parent.kind, parent.doubles, parent.triples, parent.locants];
  };
  assert.deepEqual(read('ano', chain(4)), [null, [], [], []]);
  assert.deepEqual(read('-2-eno', chain(4)), [null, [2], [], []]);
  assert.deepEqual(read('a-1,3-dieno', chain(4)), [null, [1, 3], [], []]);
  assert.deepEqual(read('-1-en-3-ino', chain(4)), [null, [1], [3], []]);
  assert.deepEqual(read('-3-en-2-ol', chain(4)), ['alcohol', [3], [], [2]]);
  assert.deepEqual(read('an-2-ol', chain(3)), ['alcohol', [], [], [2]]);
  assert.deepEqual(read('anodial', chain(3)), ['aldehyde', [], [], [1, 3]]);
  assert.deepEqual(read('-2-enodioico', chain(5)), ['acid', [2], [], [1, 5]]);
  // Implied locants: propene, a monocycle, propanone, and a lone suffix on a symmetric parent.
  assert.deepEqual(read('eno', chain(3)), [null, [1], [], []]);
  assert.deepEqual(read('eno', ring(6)), [null, [1], [], []]);
  assert.deepEqual(read('anona', chain(3)), ['ketone', [], [], [2]]);
  assert.deepEqual(read('anol', ring(6)), ['alcohol', [], [], [1]]);
  // A cited locant is required where the position is not implied.
  assert.equal(read('eno', chain(5)), null);
  assert.equal(read('anol', chain(3)), null);
  // The linking vowel: kept before a consonant, elided before a vowel.
  assert.equal(read('ano-2-ol', chain(3)), null);
  assert.equal(read('an-1,2-diol', chain(3)), null);
  // A chain-end suffix cannot end the name of a ring.
  assert.equal(read('anoico', ring(6)), null);
  // A named hydride with its own final vowel and no equivalent positions (piperidina).
  const piperidine = { ...ring(6), namedSaturation: true, finalVowel: 'a', positionsEquivalent: false };
  assert.deepEqual(read('a-3,4-diol', piperidine), ['alcohol', [], [], [3, 4]]);
  assert.deepEqual(read('-4-ona', piperidine), ['ketone', [], [], [4]]);
  assert.equal(read('ol', piperidine), null);
});

test('English unsaturation endings are read like the Portuguese ones', () => {
  for (const [english, portuguese] of [
    ['buta-1,3-diene', 'buta-1,3-dieno'],
    ['but-3-yn-2-one', 'but-3-in-2-ona'],
    ['hexa-1,3,5-triene', 'hexa-1,3,5-trieno'],
    ['hepta-1,6-diyne', 'hepta-1,6-di-ino']
  ]) {
    const graph = nomenclature.parseIUPACName(english);
    assert.ok(graph, english);
    assert.ok(namedGraphsEquivalent(graph, nomenclature.parseIUPACName(portuguese)), english);
  }
});

test('locants implied by the substitution are omitted (P-14.3.4)', () => {
  const cases = [
    // P-14.3.4.2 (d): the multiple bond of any dinuclear chain.
    ['ClC=C', 'cloroeteno'],
    ['OC=C', 'etenol'],
    ['OC=CCl', '2-cloroeten-1-ol'],
    [String.raw`Br\C(=C(/I)\Br)\Cl`, '(1Z)-1,2-dibromo-1-cloro-2-iodoeteno'],
    // P-14.3.4.5: every substitutable hydrogen replaced by the same prefix.
    ['ClC(Cl)=C(Cl)Cl', 'tetracloroeteno'],
    ['FC(F)(F)C(F)(F)C(F)(F)C(=O)O', 'ácido heptafluorobutanoico'],
    ['FC(F)(F)C(F)(F)C(F)(F)C=O', 'heptafluorobutanal'],
    ['Clc1c(Cl)c(Cl)c(Cl)c(Cl)c1Cl', 'hexaclorobenzeno'],
    ['Clc1nc(Cl)c(Cl)c(Cl)c1Cl', 'pentacloropiridina'],
    ['Fc1c(F)c(F)c2c(F)c(F)c(F)c(F)c2c1F', 'octafluoronaftaleno'],
    ['ClC1(Cl)OOO1', 'diclorotrioxetano'],
    ['FC(F)(F)C(F)(F)c1ccccc1Cl', '1-cloro-2-(pentafluoroetil)benzeno'],
    ['FC(F)(F)C(F)(F)CO', '2,2,3,3,3-pentafluoropropan-1-ol'],
    ['FC(F)(F)Cc1ccccc1', '(2,2,2-trifluoroetil)benzeno'],
    ['FC(F)(F)C(F)(F)C(N)=O', '2,2,3,3,3-pentafluoropropanamida'],
    // P-14.3.4.6: every substitutable hydrogen of the parent at the same locant.
    ['ClC1OOO1', 'clorotrioxetano'],
    ['ClC1(F)OOO1', 'cloro(fluoro)trioxetano'],
    ['ClC(C(=O)O)C(=O)O', 'ácido cloropropanodioico'],
    ['c1ccccc1C#CCCl', '(3-cloroprop-1-in-1-il)benzeno'],
    // P-22.2.3.2.1: the locant 1 of a single heteroatom when the name cites other locants.
    ['S1CCCCCCCCCCC1', 'tiaciclododecano'],
    ['O1C=CC=CC=CC=CC=C1', '1-oxacicloundeca-2,4,6,8,10-pentaeno']
  ];
  for (const [smiles, name] of cases) {
    assert.equal(nomenclature.nameMoleculeIUPAC(namingGraphFromSmiles(smiles)), name, smiles);
    assert.ok(
      namedGraphsEquivalent(nomenclature.parseIUPACName(name), namingGraphFromSmiles(smiles)),
      'releitura de ' + name
    );
  }
  // A lone prefix without locant is not placed on a heteroatom of the ring.
  assert.equal(nomenclature.parseIUPACName('dicloroetano'), null);
});

test('mixed anhydrides cite their acids in alphanumerical order (P-65.7.1)', () => {
  assert.equal(
    nomenclature.nameMoleculeIUPAC(namingGraphFromSmiles('CC(=O)OC(=O)c1ccc(Cl)cc1')),
    'anidrido acético 4-clorobenzoico'
  );
  // The stereodescriptors of the second acid are read with its atoms.
  assert.equal(
    nomenclature.nameMoleculeIUPAC(namingGraphFromSmiles('C[C@H](C(=O)OC(=O)C)CC')),
    'anidrido acético (2S)-2-metilbutanoico'
  );
});

test('structures whose names are not provided yet are refused, not misnamed', () => {
  // P-67.1.1: below a senior acid, phosphonic acid is a phosphono prefix.
  assert.equal(
    nomenclature.nameMoleculeIUPAC(namingGraphFromSmiles('OC(=O)CCP(=O)(O)O')),
    'ácido 3-fosfonopropanoico'
  );
  // P-64: ketenes (ethenone) are not aldehydes.
  for (const smiles of ['O=C=C', 'CC=C=O'])
    assert.equal(nomenclature.nameMoleculeIUPAC(namingGraphFromSmiles(smiles)), null, smiles);
});

test('unsaturated substituent groups are named from the alkene or alkyne (P-32.1)', () => {
  const cases = [
    ['C=Cc1ccccc1', 'etenilbenzeno'],
    ['C#Cc1ccccc1', 'etinilbenzeno'],
    ['CC(=C)c1ccccc1', '(prop-1-en-2-il)benzeno'],
    ['C=CCC1CCCCC1O', '2-(prop-2-en-1-il)ciclo-hexan-1-ol'],
    ['Oc1ccc(C=C)cc1', '4-etenilfenol'],
    ['C=COc1ccccc1', '(eteniloxi)benzeno'],
    ['C=CCOc1ccccc1', '[(prop-2-en-1-il)oxi]benzeno'],
    // The substituent chain: longest, then most multiple bonds; the free valence at locant 1.
    ['C#CC=Cc1ccccc1', '(but-1-en-3-in-1-il)benzeno'],
    ['C=CC(C)(C)c1ccccc1', '(2-metilbut-3-en-2-il)benzeno'],
    // P-14.3.4.4: a substituted ethenyl group locates its free valence, unless no isomer exists.
    ['ClC=Cc1ccccc1', '(2-cloroeten-1-il)benzeno'],
    ['ClC(Cl)=C(Cl)c1ccccc1', '(tricloroetenil)benzeno'],
    ['ClC#Cc1ccccc1', '(cloroetinil)benzeno']
  ];
  for (const [smiles, name] of cases) {
    assert.equal(nomenclature.nameMoleculeIUPAC(namingGraphFromSmiles(smiles)), name, smiles);
    assert.ok(
      namedGraphsEquivalent(nomenclature.parseIUPACName(name), namingGraphFromSmiles(smiles)),
      'releitura de ' + name
    );
  }
  for (const [english, smiles] of [
    ['ethenylbenzene', 'C=Cc1ccccc1'],
    ['(prop-2-en-1-yl)benzene', 'C=CCc1ccccc1'],
    ['ethynylbenzene', 'C#Cc1ccccc1']
  ])
    assert.ok(
      namedGraphsEquivalent(nomenclature.parseIUPACName(english), namingGraphFromSmiles(smiles)),
      english
    );
});

test('substituent prefixes carry their own stereodescriptors (P-93.5)', () => {
  const cases = [
    ['C/C=C/c1ccccc1', '[(1E)-prop-1-en-1-il]benzeno'],
    ['C/C=C\\c1ccccc1', '[(1Z)-prop-1-en-1-il]benzeno'],
    ['C[C@H](Cl)c1ccccc1', '[(1S)-1-cloroetil]benzeno'],
    ['C[C@@H](Cl)c1ccccc1', '[(1R)-1-cloroetil]benzeno'],
    ['C/C=C/[C@H](C)c1ccccc1', '[(2S,3E)-pent-3-en-2-il]benzeno'],
    ['Oc1ccc([C@@H](C)CC)cc1', '4-[(2S)-butan-2-il]fenol'],
    ['OC(=O)c1ccc(cc1)/C=C/C', 'ácido 4-[(1E)-prop-1-en-1-il]benzoico'],
    // A contracted alkoxy prefix cites the descriptor of its alkyl group.
    ['C[C@H](Cl)OC1CCCCC1', '[(1S)-1-cloroetoxi]ciclo-hexano'],
    ['CC(C)[C@H](C)OC1CCCCC1', '{[(2S)-3-metilbutan-2-il]oxi}ciclo-hexano'],
    // Functional class names: the organyl group of an ester.
    ['C[C@H](Cl)COC(C)=O', 'acetato de (2S)-2-cloropropila'],
    ['C/C=C/COC(C)=O', 'acetato de (2E)-but-2-en-1-ila']
  ];
  for (const [smiles, name] of cases) {
    assert.equal(nomenclature.nameMoleculeIUPAC(namingGraphFromSmiles(smiles)), name, smiles);
    assert.ok(
      namedGraphsEquivalent(nomenclature.parseIUPACName(name), namingGraphFromSmiles(smiles)),
      'releitura de ' + name
    );
  }
  // Mirror-image and E/Z pairs read back to different structures.
  assert.ok(
    !namedGraphsEquivalent(
      nomenclature.parseIUPACName('[(1S)-1-cloroetil]benzeno'),
      nomenclature.parseIUPACName('[(1R)-1-cloroetil]benzeno')
    )
  );
  assert.ok(
    namedGraphsEquivalent(
      nomenclature.parseIUPACName('[(1S)-1-chloroethyl]benzene'),
      namingGraphFromSmiles('C[C@H](Cl)c1ccccc1')
    )
  );
  // R/S keep their case inside a name: lowercase r/s are pseudoasymmetric descriptors.
  assert.throws(() => nomenclature.parseIUPACName('[(1s)-1-cloroetil]benzeno'));
});

test('retained names of acids and their derivatives (P-65.1.1.1, P-66.1.1.1.2, P-66.5.1.2.1, P-66.6.1.2.1)', () => {
  const cases = [
    // Acetic acid and its derivatives take any substitution; locants are omitted on the acid,
    // but not on the amide, whose N positions are also substitutable (P-14.3.4).
    ['CC(=O)O', 'ácido acético'],
    ['ClCC(=O)O', 'ácido cloroacético'],
    ['FC(F)(F)C(=O)O', 'ácido trifluoroacético'],
    ['OC(=O)Cc1ccccc1', 'ácido fenilacético'],
    ['ClCC(N)=O', '2-cloroacetamida'],
    ['CC(=O)N(C)C', 'N,N-dimetilacetamida'],
    ['CC#N', 'acetonitrila'],
    ['Brc1cccc(CC#N)c1', '(3-bromofenil)acetonitrila'],
    ['CC=O', 'acetaldeído'],
    // Formic acid and its derivatives are not substituted on carbon; formamide only on N.
    ['O=CO', 'ácido fórmico'],
    ['C=O', 'formaldeído'],
    ['C#N', 'formonitrila'],
    ['CN(C)C=O', 'N,N-dimetilformamida'],
    // Oxalic acid and oxamide.
    ['OC(=O)C(=O)O', 'ácido oxálico'],
    ['NC(=O)C(=O)N', 'oxamida'],
    // Acyl groups of retained acids (P-65.1.7.2.1), and names derived from them.
    ['CC(=O)c1ccc(cc1)C(=O)O', 'ácido 4-acetilbenzoico'],
    ['CC(=O)Oc1ccccc1C(=O)O', 'ácido 2-(acetiloxi)benzoico'],
    ['O=CNCCC(=O)O', 'ácido 3-formamidopropanoico'],
    ['CCOC(C)=O', 'acetato de etila'],
    ['COC=O', 'formato de metila'],
    ['CC(=O)OC(C)=O', 'anidrido acético'],
    // Acyl halides are functional class names of the acyl group (P-65.5.1).
    ['CC(=O)Cl', 'cloreto de acetila'],
    ['ClCC(=O)Cl', 'cloreto de cloroacetila'],
    ['ClCCC(=O)Cl', 'cloreto de 3-cloropropanoíla'],
    ['O=C(Cl)c1ccccc1', 'cloreto de benzoíla'],
    ['O=C(Cl)C1CCCCC1', 'cloreto de ciclo-hexanocarbonila'],
    ['O=C(Cl)CCC(=O)Cl', 'dicloreto de butanodioíla'],
    ['O=C(Cl)C(=O)Cl', 'dicloreto de oxalila'],
    ['C[C@H](Cl)C(=O)Cl', 'cloreto de (2S)-2-cloropropanoíla']
  ];
  for (const [smiles, name] of cases) {
    assert.equal(nomenclature.nameMoleculeIUPAC(namingGraphFromSmiles(smiles)), name, smiles);
    assert.ok(
      namedGraphsEquivalent(nomenclature.parseIUPACName(name), namingGraphFromSmiles(smiles)),
      'releitura de ' + name
    );
  }
  // Systematic spellings are still read.
  for (const [name, smiles] of [
    ['ácido etanoico', 'CC(=O)O'],
    ['etanoato de etila', 'CCOC(C)=O'],
    ['cloreto de etanoíla', 'CC(=O)Cl'],
    ['etanodiamida', 'NC(=O)C(=O)N'],
    ['acetic acid', 'CC(=O)O']
  ])
    assert.ok(namedGraphsEquivalent(nomenclature.parseIUPACName(name), namingGraphFromSmiles(smiles)), name);
  // P-65.1.8: formic acid takes no prefixes that would make it another acid (carbonochloridic acid).
  assert.equal(nomenclature.parseIUPACName('ácido clorofórmico'), null);
  // A halide beside a more senior acid group is a prefix, not an acyl halide.
  assert.equal(
    nomenclature.nameMoleculeIUPAC(namingGraphFromSmiles('O=C(Cl)CCC(=O)O')),
    'ácido 4-cloro-4-oxobutanoico'
  );
});

test('several rings: the parent ring by P-44.1.2.2, P-44.2 and P-44.4.1', () => {
  const cases = [
    // More skeletal atoms, then more multiple bonds (benzene counts three).
    ['C1CCC(C1)c1ccccc1', 'ciclopentilbenzeno'],
    ['C1CCC(CC1)c1ccccc1', 'ciclo-hexilbenzeno'],
    ['C1CCC(CC1)C1CCCCCC1', 'ciclo-hexilciclo-heptano'],
    ['Cc1ccc(cc1)C1CCCCC1', '1-ciclo-hexil-4-metilbenzeno'],
    // The most principal groups first, then a ring before a chain.
    ['Oc1ccc(cc1)C1CCC(O)CC1', '4-(4-hidroxiciclo-hexil)fenol'],
    ['OCCC1CCC(O)CC1', '4-(2-hidroxietil)ciclo-hexan-1-ol'],
    ['OCC(O)CC1CCC(O)CC1', '3-(4-hidroxiciclo-hexil)propano-1,2-diol'],
    ['C1CCCCC1CCc1ccccc1', '(2-ciclo-hexiletil)benzeno']
  ];
  for (const [smiles, name] of cases) {
    assert.equal(nomenclature.nameMoleculeIUPAC(namingGraphFromSmiles(smiles)), name, smiles);
    assert.ok(
      namedGraphsEquivalent(nomenclature.parseIUPACName(name), namingGraphFromSmiles(smiles)),
      'releitura de ' + name
    );
  }
  // Two identical rings not joined directly take a multiplicative name (P-15.3).
  assertRoundTrip('C(c1ccccc1)c1ccccc1', '1,1′-metilenodibenzeno');
  // Rings of one skeleton hydrogenated differently form a hydro ring assembly (P-31.2.3.3.5): only a
  // benzene ring with one cyclohexane ring is named substitutively.
  assertRoundTrip(
    'C1CCC(CC1)c1ccccc1C1CCCCC1',
    '1¹,1²,1³,1⁴,1⁵,1⁶,3¹,3²,3³,3⁴,3⁵,3⁶-dodeca-hidro-1¹,2¹:2²,3¹-terfenila'
  );
  assertRoundTrip('C1CCC(CC1)c1ccccc1', 'ciclo-hexilbenzeno');
});

test('ring assemblies of two identical rings (P-28.2.1), as parents and as substituents', () => {
  // Hydro ring assemblies (P-31.2.3.3.5.1 (a)): the hydro prefixes after the junctions, one benzene
  // ring left.
  assertRoundTrip('C1CCCCC1c1ccc(cc1)-c1ccccc1', '1¹,1²,1³,1⁴,1⁵,1⁶-hexa-hidro-1¹,2¹:2⁴,3¹-terfenila');
  assertRoundTrip('C=1(CC=CCC1)C=1CCC(=CC1)C1=CC=CC=C1', '1²,1⁵,2²,2³-tetra-hidro-1¹,2¹:2⁴,3¹-terfenila');
  assertRoundTrip('C1=CC(=CCC1)c1ccccc1', '3,4-di-hidro-1,1′-bifenila');
  assertRoundTrip('OC1=CC=C(CC1)c1ccccc1', '2,3-di-hidro[1,1′-bifenil]-4-ol');
  assertRoundTrip('OC(=O)CC1=CC=C(CC1)c1ccccc1', 'ácido (2,3-di-hidro[1,1′-bifenil]-4-il)acético');
  assertRoundTrip('O=C1C=CC(C=C1)c1ccccc1', '[1,1′-bifenil]-4(1H)-ona');
  // No benzene ring left: the saturated assembly with "ene" endings, not provided.
  assert.equal(nomenclature.nameMoleculeIUPAC(namingGraphFromSmiles('C1CCC(=CC1)C1=CCCCC1')), null);
  const cases = [
    ['c1ccc(cc1)-c1ccccc1', '1,1′-bifenila'],
    ['C1CCC(CC1)C1CCCCC1', '1,1′-bi(ciclo-hexano)'],
    ['C1CC1C1CC1', '1,1′-bi(ciclopropano)'],
    ['CC1CCC(CC1)C1CCCCC1', '4-metil-1,1′-bi(ciclo-hexano)'],
    // Primed locants follow the unprimed ones (1 < 1′ < 2, P-14.3.5).
    ['Cc1ccccc1-c1ccccc1', '2-metil-1,1′-bifenila'],
    ['Clc1ccc(cc1)-c1ccc(Cl)cc1', '4,4′-dicloro-1,1′-bifenila'],
    // A ring assembly holds as many principal groups as its ring, and has more rings (P-44.2.1).
    ['Oc1ccc(cc1)-c1ccc(Cl)cc1', '4′-cloro[1,1′-bifenil]-4-ol'],
    ['Nc1ccc(cc1)-c1ccc(N)cc1', '[1,1′-bifenil]-4,4′-diamina'],
    ['OC(=O)c1ccc(cc1)-c1ccccc1', 'ácido [1,1′-bifenil]-4-carboxílico'],
    // The biphenylyl prefix: its brackets are part of its name, not a level of enclosure.
    ['OCc1ccc(cc1)-c1ccccc1', '([1,1′-bifenil]-4-il)metanol'],
    ['OCc1ccc(cc1)-c1ccc(Cl)cc1', '(4′-cloro[1,1′-bifenil]-4-il)metanol'],
    ['CC(C(=O)O)c1ccc(c(F)c1)-c1ccccc1', 'ácido 2-(2-fluoro[1,1′-bifenil]-4-il)propanoico'],
    ['OC(=O)c1ccc(OCc2ccc(cc2)-c2ccccc2)cc1', 'ácido 4-[([1,1′-bifenil]-4-il)metoxi]benzoico']
  ];
  for (const [smiles, name] of cases) {
    assert.equal(nomenclature.nameMoleculeIUPAC(namingGraphFromSmiles(smiles)), name, smiles);
    assert.ok(
      namedGraphsEquivalent(nomenclature.parseIUPACName(name), namingGraphFromSmiles(smiles)),
      'releitura de ' + name
    );
  }
  // English and the general-use spelling without junction locants are read.
  for (const [name, smiles] of [
    ['biphenyl', 'c1ccc(cc1)-c1ccccc1'],
    ["4'-chloro[1,1'-biphenyl]-4-ol", 'Oc1ccc(cc1)-c1ccc(Cl)cc1'],
    ['3-(biphenyl-4-yl)propanoic acid', 'OC(=O)CCc1ccc(cc1)-c1ccccc1'],
    ['4,4′-diclorobifenila', 'Clc1ccc(cc1)-c1ccc(Cl)cc1']
  ])
    assert.ok(namedGraphsEquivalent(nomenclature.parseIUPACName(name), namingGraphFromSmiles(smiles)), name);
});

test('linear phane structures are refused (P-52.2.5.3, stage G)', () => {
  // Seven nodes or more, four rings or ring systems or more, two of them terminal.
  for (const smiles of [
    'O(C1=CC=CC=C1)C1=CC=C(C=C1)OC1=CC=C(C=C1)OC1=CC=CC=C1',
    'N1=CC(=CC(=C1)C1=CC(=CC=C1)C1=CC(=CC=C1)C1=CC=CC=C1)C=1C=C(C=CC1)C=1C=C(C=CC1)C1=CC=CC=C1'
  ])
    assert.equal(nomenclature.nameMoleculeIUPAC(namingGraphFromSmiles(smiles)), null, smiles);
  // Fewer nodes: substitutive and multiplicative names (P-52.2.5.3, examples 1 and 2).
  assert.equal(
    nomenclature.nameMoleculeIUPAC(
      namingGraphFromSmiles('C1(=CC(=CC=C1)C=1C=NC=C(C1)C=1C=C(C=CC1)C1=CC=CC=C1)C1=CC=CC=C1')
    ),
    '3,5-bis([1,1′-bifenil]-3-il)piridina'
  );
  assert.equal(
    nomenclature.nameMoleculeIUPAC(namingGraphFromSmiles('O(c1ccccc1)c1ccccc1')),
    '1,1′-oxidibenzeno'
  );
});

test('ring assemblies of identical ring systems (P-28.2, P-28.3, P-28.4, P-28.6)', () => {
  const cases = [
    // Heteromonocycles, fused and von Baeyer systems; the junction locants lowest, then indicated
    // hydrogen at the front of the name (P-28.2.3).
    ['n1ccccc1-c1ccccn1', '2,2′-bipiridina'],
    ['O1C(=CC=CC1)C1=CC=CCO1', '6H,6′H-2,2′-bipirano'],
    ['n1(cccc1)-n1cccc1', '1,1′-bipirrol'],
    ['c1ccc2ccccc2c1-c1ccc2ccccc2c1', '1,2′-binaftaleno'],
    ['C1=CC2=CC=CC=C2N1C1=Cc2ccccc2N1', '1′H-1,2′-bi-indol'],
    ['C1CC2CCC1CC2C1CC2CCC1CC2', '2,2′-bi(biciclo[2.2.2]octano)'],
    // Ring assembly substituent groups (P-29.3), numbered like the assembly, then the free valence.
    ['OCc1ccc(nc1)-c1ccccn1', '([2,2′-bipiridin]-5-il)metanol'],
    ['OCc1ccc(cc1)-c1ccc(cc1)-c1ccccc1', '([1¹,2¹:2⁴,3¹-terfenil]-1⁴-il)metanol'],
    ['OCC1CCC(CC1)C1CCCCC1', '([1,1′-bi(ciclo-hexan)]-4-il)metanol'],
    ['c1ccc2ccccc2c1-c1c(C(=O)O)ccc2ccccc12', 'ácido [1,1′-binaftaleno]-2-carboxílico'],
    // Suffixes, the name in brackets (P-28.2.1).
    ['C=1(C(=CC=C2C=CC=CC12)C=1C(=C2C=CC=CC2=CC1)O)O', '[2,2′-binaftaleno]-1,1′-diol'],
    ['C=1(C(=CC=CC1O)O)C1=CC(=C(C(=C1)O)C1=CC=CC=C1)O', '[1¹,2¹:2⁴,3¹-terfenil]-1²,1⁶,2³,2⁵-tetrol'],
    ['OC1CCC(CC1)C1CCCCC1', '[1,1′-bi(ciclo-hexan)]-4-ol'],
    // Three or more components: composite locants (P-28.3.1, P-28.3.2).
    ['c1ccc(cc1)-c1ccc(cc1)-c1ccccc1', '1¹,2¹:2⁴,3¹-terfenila'],
    ['C1CC1C1CC1C1CC1', '1¹,2¹:2²,3¹-terciclopropano'],
    ['Oc1ccc(cc1)-c1ccccc1-c1ccccc1', '[1¹,2¹:2²,3¹-terfenil]-1⁴-ol'],
    ['c1ccc(cc1)-c1ccc(cc1)-c1ccc(cc1)-c1ccccc1', '1¹,2¹:2⁴,3¹:3⁴,4¹-quaterfenila'],
    // A branched assembly: the longest unbranched one, with the lowest junction locants (P-28.6).
    ['c1ccc(cc1)-c1cc(-c2ccccc2)cc(-c2ccccc2)c1', '2⁵-fenil-1¹,2¹:2³,3¹-terfenila'],
    ['c1ccccc1-c1c(-c2ccccc2)cccc1-c1ccccc1', '2³-fenil-1¹,2¹:2²,3¹-terfenila'],
    // Skeletal replacement: "a" prefixes in front of the hydrocarbon assembly (P-28.4).
    ['C1(COCCCCCCCCCCC1)C1COCCCCCCCCCCC1', '3,3′-dioxa-1,1′-bi(ciclotetradecano)'],
    ['C1(SCCCCCCCCCCCC1)C1COCCCCCCCCCCC1', '3′-oxa-2-tia-1,1′-bi(ciclotetradecano)'],
    ['C12C(CC(NC1)CC2)C2C1NCC(C2)CC1', '5,6′-diaza-2,2′-bi(biciclo[2.2.2]octano)'],
    ['C1(COCCCCCCCC1)C1COCCC(CCCCC1)C1CCOCCCCCCC1', '1³,2³,3⁴-trioxa-1¹,2¹:2⁶,3¹-tercicloundecano']
  ];
  for (const [smiles, name] of cases) {
    assert.equal(nomenclature.nameMoleculeIUPAC(namingGraphFromSmiles(smiles)), name, smiles);
    assert.ok(
      namedGraphsEquivalent(nomenclature.parseIUPACName(name), namingGraphFromSmiles(smiles)),
      'releitura de ' + name
    );
  }
  // Hydro ring assemblies (P-31.2.3.3.5.1 (b), P-31.2.3.3.5.2): junctions, then indicated
  // hydrogen, then hydro prefixes.
  for (const [smiles, name] of [
    ['C1C(=CCC2=CC=CC=C12)C1C=C2C=CC=CC2=CC1', '1,2′,3′,4-tetra-hidro-2,2′-binaftaleno'],
    ['C1(=CC=CC2=CC=CC=C12)C1CC2=CC=CC=C2CC1', '1′,2′,3′,4′-tetra-hidro-1,2′-binaftaleno'],
    ['N1C(=CC2CCCCC12)C=1NC2CCCCC2C1', '3a,3′a,4,4′,5,5′,6,6′,7,7′,7a,7′a-dodeca-hidro-1H,1′H-2,2′-bi-indol'],
    ['N1C(CCCC1)C1=NC=CC=C1', '1,2,3,4,5,6-hexa-hidro-2,2′-bipiridina'],
    ['N1C(=CC=CC1)C=1CCC(=NC1)C1=CCN=CC1', '1¹,1⁶,2³,2⁴,3²,3⁵-hexa-hidro-1²,2⁵:2²,3⁴-terpiridina']
  ])
    assertRoundTrip(smiles, name);
  // Indicated hydrogen that the junction makes unnecessary is not read (not 1,1′-bi-1H-pyrrole).
  assert.throws(() => nomenclature.parseIUPACName('1H,1′H-1,1′-bipirrol'), /hidrogênio indicado/);
});

test('fused ring systems with retained names (P-25.1.1, P-25.2.1), as parents and as substituents', () => {
  const cases = [
    ['c1ccc2ccccc2c1', 'naftaleno'],
    ['c1ccc2cc3ccccc3cc2c1', 'antraceno'],
    ['c1ccc2c(c1)ccc1ccccc12', 'fenantreno'],
    ['c1cc2cccccc2c1', 'azuleno'],
    ['C1=Cc2ccccc2C1', '1H-indeno'],
    ['c1ccc2c(c1)Cc1ccccc1-2', '9H-fluoreno'],
    ['c1ccc2[nH]ccc2c1', '1H-indol'],
    ['c1ccc2ncccc2c1', 'quinolina'],
    ['c1ccc2cnccc2c1', 'isoquinolina'],
    ['c1nc2[nH]cnc2cn1', '9H-purina'],
    ['c1ccc2c(c1)[nH]c1ccccc12', '9H-carbazol'],
    ['c1ccc2nc3ccccc3cc2c1', 'acridina'],
    ['O1c2ccccc2Cc2ccccc12', '9H-xanteno'],
    // Substituents and suffixes, with the numbering of the template (P-25.3.3).
    ['Oc1cccc2ccccc12', 'naftalen-1-ol'],
    ['Oc1ccc2ccccc2c1', 'naftalen-2-ol'],
    ['Oc1cccc2cccnc12', 'quinolin-8-ol'],
    ['OC(=O)c1ccc2ccccc2c1', 'ácido naftaleno-2-carboxílico'],
    ['CNc1ccc2ccccc2c1', 'N-metilnaftalen-2-amina'],
    ['NC1=NC=NC2=C1N=CN2', '9H-purin-6-amina'],
    ['c1ccc(cc1)C1c2ccccc2-c2ccccc12', '9-fenil-9H-fluoreno'],
    // P-31.2, P-31.1.4.2.4: hydro prefixes, without locants on a saturated system.
    ['c1ccc2c(c1)CCCC2', '1,2,3,4-tetra-hidronaftaleno'],
    ['C1CCC2CCCCC2C1', 'deca-hidronaftaleno'],
    ['OC1CCCc2ccccc21', '1,2,3,4-tetra-hidronaftalen-1-ol'],
    // P-58.2: ketones, with added hydrogen when the suffix needs it.
    ['O=C1C=CC(=O)c2ccccc21', 'naftaleno-1,4-diona'],
    ['O=C1c2ccccc2C(=O)c2ccccc12', 'antraceno-9,10-diona'],
    ['O=C1C=Cc2ccccc21', '1H-inden-1-ona'],
    ['O=C1CCc2ccccc21', '2,3-di-hidro-1H-inden-1-ona'],
    ['O=C1CCCc2ccccc21', '3,4-di-hidronaftalen-1(2H)-ona'],
    ['O=C1CCC(=O)c2ccccc21', '2,3-di-hidronaftaleno-1,4-diona'],
    ['O=C1C=CC2CCCCC2=C1', '5,6,7,8-tetra-hidronaftalen-2(4aH)-ona'],
    ['OC(=O)C12CCCCC1=CC=CC2', 'ácido 1,3,4,5-tetra-hidronaftaleno-4a(2H)-carboxílico'],
    ['O=c1ccc2ccccc2[nH]1', 'quinolin-2(1H)-ona'],
    // P-66.2.1: cyclic imides as pseudoketones.
    ['O=C1N(c3ccccc3)C(=O)c2ccccc21', '2-fenil-1H-isoindol-1,3(2H)-diona'],
    ['O=C1NC(=O)C2CCCCC12', 'hexa-hidro-1H-isoindol-1,3(2H)-diona'],
    ['CN1C=NC2=C1C(=O)N(C(=O)N2C)C', '1,3,7-trimetil-3,7-di-hidro-1H-purina-2,6-diona'],
    // Fused substituent groups; indicated hydrogen at the free valence when it can be (P-66.2.2).
    ['OCCc1ccc2ccccc2c1', '2-(naftalen-2-il)etan-1-ol'],
    ['CC(=O)Nc1ccc2ccccc2c1', 'N-(naftalen-2-il)acetamida'],
    ['OC(=O)Cc1c[nH]c2ccccc12', 'ácido (1H-indol-3-il)acético'],
    ['COc1ccc2cc(ccc2c1)C(C)C(=O)O', 'ácido 2-(6-metoxinaftalen-2-il)propanoico'],
    ['OC(=O)CC1CCCc2ccccc21', 'ácido (1,2,3,4-tetra-hidronaftalen-1-il)acético'],
    ['O=C(O)CN1C(=O)c2ccccc2C1=O', 'ácido (1,3-dioxo-1,3-di-hidro-2H-isoindol-2-il)acético']
  ];
  for (const [smiles, name] of cases) {
    assert.equal(nomenclature.nameMoleculeIUPAC(namingGraphFromSmiles(smiles)), name, smiles);
    assert.ok(
      namedGraphsEquivalent(nomenclature.parseIUPACName(name), namingGraphFromSmiles(smiles)),
      'releitura de ' + name
    );
  }
  // A name without indicated hydrogen takes the lowest locants possible (indeno is 1H-indene).
  for (const [name, smiles] of [
    ['indeno', 'C1=Cc2ccccc2C1'],
    ['deca-hidronaftaleno', 'C1CCC2CCCCC2C1'],
    ['4a,8a-di-hidronaftaleno', 'C1=CC2C=CC=CC2C=C1']
  ])
    assert.ok(namedGraphsEquivalent(nomenclature.parseIUPACName(name), namingGraphFromSmiles(smiles)), name);
});

test('graphs are compared whatever Kekulé structure was drawn, also in a partly hydrogenated system', () => {
  // The benzene ring of 1H-indene in its two Kekulé structures.
  assert.ok(
    namedGraphsEquivalent(
      namingGraphFromSmiles('C1C=CC2=CC=CC=C12'),
      namingGraphFromSmiles('C1C=CC2=C1C=CC=C2')
    )
  );
  // A different double bond in the five-membered ring is another structure (2H-indene).
  assert.ok(
    !namedGraphsEquivalent(
      namingGraphFromSmiles('C1C=CC2=CC=CC=C12'),
      namingGraphFromSmiles('C1=C2C=CC=CC2=CC1')
    )
  );
});

test('systematic fusion names of bicyclic systems (P-25.2.2.4, P-25.3.1.3, P-25.3.3)', () => {
  const cases = [
    // Benzo names: the heteroatom locants of the fused system before "benzo", 1 in the heterocycle.
    ['c1ccc2occc2c1', '1-benzofurano'],
    ['c1ccc2c(c1)cco2', '1-benzofurano'],
    ['c1ccc2sccc2c1', '1-benzotiofeno'],
    ['c1ccc2ocnc2c1', '1,3-benzoxazol'],
    ['c1ccc2scnc2c1', '1,3-benzotiazol'],
    ['c1ccc2[nH]cnc2c1', '1H-1,3-benzimidazol'],
    ['c1ccc2c(c1)cno2', '1,2-benzoxazol'],
    ['c1ccc2nsnc2c1', '2,1,3-benzotiadiazol'],
    ['c1ccc2[nH]nnc2c1', '1H-1,2,3-benzotriazol'],
    ['C1=Cc2ccccc2OC1', '2H-1-benzopirano'],
    ['c1ccc2c(c1)C=COC2', '1H-2-benzopirano'],
    ['C1Oc2ccccc2O1', '2H-1,3-benzodioxol'],
    ['c1ccc2c(c1)C=CC=CN2', '1H-1-benzazepina'],
    // Two components: the base by P-25.3.1.3, the descriptor with the lowest letter and locants.
    ['c1cnc2sccc2c1', 'tieno[2,3-b]piridina'],
    ['c1cnc2[nH]ccc2c1', '1H-pirrolo[2,3-b]piridina'],
    ['c1ccn2ccnc2c1', 'imidazo[1,2-a]piridina'],
    ['c1cnc2ncncc2c1', 'pirido[2,3-d]pirimidina'],
    ['c1cc2cncnc2[nH]1', '7H-pirrolo[2,3-d]pirimidina'],
    ['c1coc2ccoc12', 'furo[3,2-b]furano'],
    ['c1cc2ccsc2s1', 'tieno[2,3-b]tiofeno'],
    ['c1cnc2ocnc2c1', '[1,3]oxazolo[5,4-b]piridina'],
    ['c1nnc2ccccn12', '[1,2,4]triazolo[4,3-a]piridina'],
    ['CC1Cc2cccnc2C1', '6-metil-6,7-di-hidro-5H-ciclopenta[b]piridina'],
    // Naphthyridines keep their retained names (Table 2.8).
    ['c1cc2ncccc2nc1', '1,5-naftiridina'],
    // Hydro prefixes, suffixes and substituent groups.
    ['C1CCc2ccccc2O1', '3,4-di-hidro-2H-1-benzopirano'],
    ['c1ccc2c(c1)OCCO2', '2,3-di-hidro-1,4-benzodioxina'],
    ['C1CCC2OCCCC2C1', 'octa-hidro-2H-1-benzopirano'],
    ['O=c1ccc2ccccc2o1', '2H-1-benzopiran-2-ona'],
    ['O=c1cc(-c2ccccc2)oc2ccccc12', '2-fenil-4H-1-benzopiran-4-ona'],
    ['O=C1Nc2ccccc2O1', '1,3-benzoxazol-2(3H)-ona'],
    ['OC(=O)c1cc2ccccc2o1', 'ácido 1-benzofurano-2-carboxílico'],
    ['CC(=O)Nc1nc2ccccc2s1', 'N-(1,3-benzotiazol-2-il)acetamida'],
    ['Cc1nnc2ccccn12', '3-metil[1,2,4]triazolo[4,3-a]piridina'],
    ['OCc1cnc2ocnc2c1', '([1,3]oxazolo[5,4-b]piridin-6-il)metanol'],
    [
      'CN(C)C(=O)Cc1c(nc2ccc(C)cn12)-c1ccc(C)cc1',
      'N,N-dimetil-2-[6-metil-2-(4-metilfenil)imidazo[1,2-a]piridin-3-il]acetamida'
    ]
  ];
  for (const [smiles, name] of cases) {
    assert.equal(nomenclature.nameMoleculeIUPAC(namingGraphFromSmiles(smiles)), name, smiles);
    assert.ok(
      namedGraphsEquivalent(nomenclature.parseIUPACName(name), namingGraphFromSmiles(smiles)),
      'releitura de ' + name
    );
  }
  // A bicycle with a ring of fewer than five members keeps its von Baeyer name (P-52.2.4.3).
  assert.equal(
    nomenclature.nameMoleculeIUPAC(namingGraphFromSmiles('C1CC2OC2CC1')),
    '7-oxabiciclo[4.1.0]heptano'
  );
});

test('fusion names of three or more rings: base component, prefixes and orientation (P-25.3.1 to P-25.3.5)', () => {
  const cases = [
    ['c1ccc2c(c1)oc1ccccc12', 'dibenzo[b,d]furano'],
    ['c1ccc2c(c1)sc1ccccc12', 'dibenzo[b,d]tiofeno'],
    ['c1ccc2c(c1)[nH]c1cnccc12', '9H-pirido[3,4-b]indol'],
    ['c1ccc2cc3ncccc3cc2c1', 'benzo[g]quinolina'],
    ['c1ccc2c(c1)ccc1occc12', 'nafto[2,1-b]furano'],
    ['c1ccc2c(c1)oc1ncccc12', '[1]benzofuro[2,3-b]piridina'],
    ['O=c1ccc2cc3ccoc3cc2o1', '7H-furo[3,2-g][1]benzopiran-7-ona'],
    ['c1ccc2c(c1)C=Cc1ccccc1N2', '5H-dibenzo[b,f]azepina'],
    ['C1=Nc2ccccc2Nc2ccccc12', '5H-dibenzo[b,e][1,4]diazepina'],
    // Multiparent names (P-25.3.4.1.1).
    ['c1cc2cc3occc3cc2o1', 'benzo[1,2-b:4,5-b′]difurano'],
    ['c1cc2ccc3ccsc3c2s1', 'benzo[2,1-b:3,4-b′]ditiofeno'],
    // Retained names (Table 2.8), the numbering of phenanthrolines from the fused system.
    ['c1cnc2c(c1)ccc1cccnc12', '1,10-fenantrolina'],
    ['Cc1ccc2ccc3ccc(C)nc3c2n1', '2,9-dimetil-1,10-fenantrolina'],
    ['c1ccc2c(c1)Nc1ccccc1S2', '10H-fenotiazina'],
    ['CN(C)CCCN1c2ccccc2Sc2ccc(Cl)cc21', '3-(2-cloro-10H-fenotiazin-10-il)-N,N-dimetilpropan-1-amina'],
    [
      'CN(C)CCCN1c2ccccc2CCc2ccccc21',
      '3-(10,11-di-hidro-5H-dibenzo[b,f]azepin-5-il)-N,N-dimetilpropan-1-amina'
    ]
  ];
  for (const [smiles, name] of cases) {
    assert.equal(nomenclature.nameMoleculeIUPAC(namingGraphFromSmiles(smiles)), name, smiles);
    assert.ok(
      namedGraphsEquivalent(nomenclature.parseIUPACName(name), namingGraphFromSmiles(smiles)),
      'releitura de ' + name
    );
  }
});

test('the orientation of a fused system gives the numbering of the retained names (P-25.3.3)', () => {
  // Every retained system without a traditional numbering; anthracene, phenanthrene, carbazole,
  // acridine, xanthene and purine keep theirs (P-25.3.3) and are left out.
  const names =
    'pentaleno indeno naftaleno azuleno heptaleno bifenileno fluoreno criseno tetraceno trifenileno pentaceno indol isoindol indazol indolizina pirrolizina quinolina isoquinolina quinolizina cinolina quinazolina quinoxalina ftalazina pteridina fenazina fenantridina fenotiazina fenoxazina 1,8-naftiridina'.split(
      ' '
    );
  const spell = (template, locantOf) =>
    template.locants
      .map((_, k) => k)
      .map(k => [locantOf(k), template.elements[k] === 'C' ? '' : template.elements[k]])
      .sort((a, b) => a[0] - b[0])
      .map(([locant, el]) => el + locant)
      .join(' ');
  for (const name of names) {
    const template = fusedTemplateNamed(name),
      numbered = numberOrthoFusedSystem(
        template.locants.map((_, k) => k),
        k => template.neighbors[k],
        k => template.elements[k]
      );
    assert.ok(numbered, name);
    const locants = new Map(numbered.positions.map(item => [item.atom, item.locant]));
    assert.equal(
      spell(template, k => locants.get(k)),
      spell(template, k => template.locants[k]),
      name
    );
  }
});

test('retained names of saturated heteromonocycles (P-22.2.1, Table 2.3)', () => {
  const cases = [
    ['C1CNCCN1', 'piperazina'],
    ['C1COCCN1', 'morfolina'],
    ['C1CSCCN1', 'tiomorfolina'],
    ['C1CNCN1', 'imidazolidina'],
    ['C1CNNC1', 'pirazolidina'],
    ['CN1CCOCC1', '4-metilmorfolina'],
    ['CN1CCN(CC1)c1ccccc1', '1-fenil-4-metilpiperazina'],
    ['OC(=O)CN1CCOCC1', 'ácido (morfolin-4-il)acético'],
    // More heteroatoms make the senior ring (P-44.2.1.2): morpholine, not pyridine, is the parent.
    ['n1ccccc1N1CCOCC1', '4-(piridin-2-il)morfolina']
  ];
  for (const [smiles, name] of cases) {
    assert.equal(nomenclature.nameMoleculeIUPAC(namingGraphFromSmiles(smiles)), name, smiles);
    assert.ok(
      namedGraphsEquivalent(nomenclature.parseIUPACName(name), namingGraphFromSmiles(smiles)),
      'releitura de ' + name
    );
  }
  // The Hantzsch–Widman name of a ring with a retained name is not read.
  assert.equal(nomenclature.parseIUPACName('1,4-oxazinano'), null);
});

test('rings joined through a ring heteroatom, and groups on a ring nitrogen (P-29.3, P-65.1.2.2, P-66.1.3)', () => {
  // A hydro ring assembly (P-31.2.3.3.5.1 (b)), its indicated hydrogen the fewest the junction
  // at N1 allows.
  assertRoundTrip('C1CCN(CC1)c1ccccn1', '3,4,5,6-tetra-hidro-2H-1,2′-bipiridina');
  const cases = [
    // A ring heteroatom with the free valence on a ring parent.
    ['OC(=O)c1ccc(cc1)N1CCCCC1', 'ácido 4-(piperidin-1-il)benzoico'],
    ['OC(=O)c1ccc(cc1)-n1cccc1', 'ácido 4-(1H-pirrol-1-il)benzoico'],
    [
      'CN1CCN(CC1)C1=Nc2cc(Cl)ccc2Nc2ccccc12',
      '8-cloro-11-(4-metilpiperazin-1-il)-5H-dibenzo[b,e][1,4]diazepina'
    ],
    // Suffixes on a ring nitrogen, like on any parent atom.
    ['OC(=O)N1CCCC1', 'ácido pirrolidina-1-carboxílico'],
    ['NC(=O)N1CCCCC1', 'piperidina-1-carboxamida'],
    ['N#CN1CCCCC1', 'piperidina-1-carbonitrila'],
    ['O=CN1CCCCC1', 'piperidina-1-carbaldeído'],
    ['CCOC(=O)N1CCOCC1', 'morfolina-4-carboxilato de etila'],
    ['OC(=O)n1ccc2ccccc21', 'ácido 1H-indol-1-carboxílico'],
    ['NC(=O)N1c2ccccc2C=Cc2ccccc21', '5H-dibenzo[b,f]azepina-5-carboxamida'],
    // P-66.1.3: an N-acyl group on a ring nitrogen is a pseudoketone.
    ['CC(=O)N1CCCCC1', '1-(piperidin-1-il)etan-1-ona'],
    ['O=C(c1ccccc1)N1CCCC1', 'fenil(pirrolidin-1-il)metanona'],
    ['O=C(n1ccnc1)n1ccnc1', 'di(1H-imidazol-1-il)metanona']
  ];
  for (const [smiles, name] of cases) {
    assert.equal(nomenclature.nameMoleculeIUPAC(namingGraphFromSmiles(smiles)), name, smiles);
    assert.ok(
      namedGraphsEquivalent(nomenclature.parseIUPACName(name), namingGraphFromSmiles(smiles)),
      'releitura de ' + name
    );
  }
});

test('von Baeyer systems: descriptor and numbering of P-23, as parents and substituents', () => {
  const cases = [
    ['C1CC2CCC1C2', 'biciclo[2.2.1]heptano'],
    ['C1C2CC3CC1CC(C2)C3', 'triciclo[3.3.1.1^3,7]decano'],
    ['C12C3C4C1C5C2C3C45', 'pentaciclo[4.2.0.0^2,5.0^3,8.0^4,7]octano'],
    ['C1CC2CCN1CC2', '1-azabiciclo[2.2.2]octano'],
    ['C1CC2CCC1O2', '7-oxabiciclo[2.2.1]heptano'],
    // Unsaturation (P-31.1.4.2.4), suffixes and prefixes take the general rules.
    ['C1=CC2C=CC1C2', 'biciclo[2.2.1]hepta-2,5-dieno'],
    ['CC1=CCC2CC1C2(C)C', '2,6,6-trimetilbiciclo[3.1.1]hept-2-eno'],
    ['CC1(C)C2CCC1(C)C(=O)C2', '1,7,7-trimetilbiciclo[2.2.1]heptan-2-ona'],
    ['CN1C2CCC1CC(O)C2', '8-metil-8-azabiciclo[3.2.1]octan-3-ol'],
    ['NC12CC3CC(CC(C3)C1)C2', 'triciclo[3.3.1.1^3,7]decan-1-amina'],
    ['C[C@@]12CC[C@@H](C1(C)C)C[C@@H]2O', '(1R,2S,4R)-1,7,7-trimetilbiciclo[2.2.1]heptan-2-ol'],
    // As substituents (P-32.1.3).
    ['OC(=O)c1ccccc1C1CC2CC1C=C2', 'ácido 2-(biciclo[2.2.1]hept-5-en-2-il)benzoico'],
    ['CC(=O)NC12CC3CC(CC(C3)C1)C2', 'N-(triciclo[3.3.1.1^3,7]decan-1-il)acetamida'],
    // A fusion name is preferred when there is one (P-52.2.4.3).
    ['C1CCC2CCCCC2C1', 'deca-hidronaftaleno']
  ];
  for (const [smiles, name] of cases) {
    assert.equal(nomenclature.nameMoleculeIUPAC(namingGraphFromSmiles(smiles)), name, smiles);
    assert.ok(
      namedGraphsEquivalent(nomenclature.parseIUPACName(name), namingGraphFromSmiles(smiles)),
      'releitura de ' + name
    );
  }
});

test('the descriptors of the Blue Book examples of P-23 and P-24 are found again from their skeletons', () => {
  for (const name of [
    'triciclo[4.3.1.1^2,5]undecano',
    'tetraciclo[5.3.2.1^2,4.0^3,6]tridecano',
    'triciclo[4.4.1.1^1,5]dodecano',
    'tetraciclo[5.5.2.2^2,6.1^8,12]heptadecano',
    'pentaciclo[3.3.0.0^2,4.0^3,7.0^6,8]octano',
    'tetraciclo[4.4.2.2^2,5.2^7,10]hexadecano',
    'tetraciclo[6.3.3.2^3,6.1^2,6]heptadecano',
    'tetraciclo[7.4.3.2^3,7.1^3,7]nonadecano',
    'tetraciclo[2.2.0.0^2,6.0^3,5]hexano',
    '3,6,8-trioxabiciclo[3.2.2]nonano',
    '2-oxa-4-tiabiciclo[3.2.1]octano',
    'espiro[4.5]decano',
    'dispiro[3.2.3^7.2^4]dodecano',
    'dispiro[4.1.4^7.2^5]tridecano',
    'dispiro[5.1.8^8.2^6]octadecano',
    'trispiro[2.2.2.2^9.2^6.3^3]hexadecano',
    'trispiro[2.2.2^6.2.2^11.2^3]pentadecano',
    'trispiro[3.0.3^5.1.3^10.1^4]tetradecano',
    'pentaspiro[2.0.2^4.1.1.2^10.0.2^13.1^8.2^3]octadecano',
    '6-oxaespiro[4.5]decano',
    '9-oxa-6-azaespiro[4.5]decano',
    '7-tia-9-azaespiro[4.5]decano',
    '6,7,13,14-tetraoxadispiro[4.2.4^8.2^5]tetradecano'
  ]) {
    const graph = nomenclature.parseIUPACName(name);
    assert.ok(graph, 'leitura de ' + name);
    graph.atoms.forEach((atom, id) => {
      atom.id = id;
    });
    assert.equal(nomenclature.nameMoleculeIUPAC(graph), name);
  }
  // An example of P-23.2.6.2.4 that is not a PIN: the system has a bridged fused name
  // (P-52.2.5.2), but its von Baeyer descriptor is still found from the skeleton.
  const graph = nomenclature.parseIUPACName('triciclo[5.5.1.0^3,11]tridecano'),
    neighbors = atom =>
      graph.bonds.flatMap(bond => (bond.a === atom ? [bond.b] : bond.b === atom ? [bond.a] : []));
  assert.equal(
    perceiveNamedRingSystem(
      graph.atoms.map((_, k) => k),
      neighbors,
      atom => graph.atoms[atom].el
    ).stem,
    'triciclo[5.5.1.0^3,11]tridec'
  );
  graph.atoms.forEach((atom, id) => {
    atom.id = id;
  });
  assert.equal(nomenclature.nameMoleculeIUPAC(graph), 'dodeca-hidro-2,7-metanociclopenta[9]anuleno');
});

test('bridged fused ring systems (P-25.4): Blue Book examples read and named again', () => {
  for (const name of [
    // P-25.4.3.2.1, P-25.4.3.4.1: divalent symmetric bridges; indicated hydrogen before the name.
    '9,10-etanoantraceno',
    '1,4-etanonaftaleno',
    '4a,8a-etanonaftaleno',
    '9H-9,10-etanoacridina',
    '1,5-metanoindol',
    '1H-1,4-etanotioxanteno',
    '1H-3a,7-etanoazuleno',
    '6,9-epoxi-1,4-metanobenzo[8]anuleno',
    '1,4:6,9-dimetanodibenzo[b,e][1,4]dioxina',
    // P-25.4.3.2.2: composite bridges, their locants in the order the name implies.
    '1,4:8,5-bis(epoximetano)antraceno',
    '2H-3,5-(epoximetano)furo[3,4-b]pirano',
    '7H-5,3-(epoximetano)furo[2,3-c]pirano',
    // P-25.4.3.3: the lowest attachment locants, as a set, then in order of citation.
    '5,8-epoxi-1,3-metanoantraceno',
    '1,4-etano-5,8-metanoantraceno',
    '1,4-epoxi-5,8-metanonaftaleno',
    // P-25.4.3.4.2: the fused system to be bridged.
    '1H-1,3-propanociclobuta[a]indeno',
    '2,6:5,7-dimetanoindeno[7,1-bc]furano',
    '6,12-epoxi-5,13-metanobenzo[4,5]ciclo-hepta[1,2-f][2]benzopirano',
    '1,7-etano-4,1,2-benzoxadiazina',
    '1,12-etenobenzo[4,5]ciclo-hepta[1,2,3-de]naftaleno',
    '1,4-di-hidro-1,4-etanoantraceno',
    // P-44.2.2.2.4: bridged fused systems compared.
    '4,7-metanociclopenta[a]indeno',
    '2H-1,4:5,8-dimetanobenzo[7]anuleno',
    '1H-3,10a-metanofenantreno',
    '1,4:5,8-diepoxiantraceno',
    '4,7-metanoazuleno',
    '1,3-metanonaftaleno',
    '5,1-(epoxietano)octaleno',
    '1,5-(metanooximetano)octaleno',
    '5,1-(epoximetanossulfano)octaleno',
    '1,4-epoxi-5,8-etanonaftaleno',
    '1,4-(epoximetano)-5,8-metanonaftaleno',
    '3a,7a-etano-1-benzofurano',
    '1H,3H-3a,7a-etano-2-benzotiofeno',
    '2H-6,8a-metanofuro[2,3-b]oxepina',
    '1H-3a,6-epoxiazuleno',
    // P-25.4.2.1.2–5, P-25.4.4.1: bridges of a monocycle.
    '9,10-[1,2]benzenoantraceno',
    '10,5-[2,3]furanobenzo[g]quinolina',
    '12H-5,10-[2,5]epipiranobenzo[g]quinolina',
    '5,12:6,11-di[1,2]benzenodibenzo[a,e][8]anuleno',
    '9H,13H-9,10-[3,4]epipirroloacridina',
    '11H-9,10-[1,2]epiciclopenta-antraceno',
    // P-25.4.4.1: a composite bridge with a ring and a bridge of a fused system, its fusion atoms
    // numbered with letters (13a, 17a).
    '6,13-(metano[1,2]benzenometano)pentaceno',
    '6b,12b-[1,8]naftalenoacenaftileno[1,2-a]acenaftileno',
    // P-25.4.2.2: polyvalent bridges, the yl locants cited before the ylidene ones.
    '3aH-3,4,10-(epimetanodi-ililideno)benzo[f]azuleno',
    '1,9-(meteno)benzo[c]benzo[3,4]azeto[1,2-a]azeto',
    // P-25.4.1.9, P-25.4.3.1, P-25.4.5.1: dependent bridges, cited first and numbered last (the
    // Blue Book prints 13,16-epoxy-1,4:5,8-diepoxy-9,10-[1,2]benzenoanthracene, against the
    // alphabetical order of P-25.4.3.1); (e) the fewest polyvalent bridges.
    '13,16-epoxi-9,10-[1,2]benzeno-1,4:5,8-diepoxiantraceno',
    '6,12-metano-1,8,10,3-(epipropano[1,1,2,3]tetrail)antraceno',
    // P-25.7.1.3.3: indicated hydrogen before the whole name.
    '2H,7H-4a,7-etano-1-benzopirano',
    '1H-3a,7-etanoazuleno',
    '1H-1,4-etanotioxanteno',
    '6,9-epoxi-1,4-metanobenzo[8]anuleno',
    '7H-5,3-(epoximetano)furo[2,3-c]pirano'
  ]) {
    const graph = nomenclature.parseIUPACName(name);
    assert.ok(graph, 'leitura de ' + name);
    graph.atoms.forEach((atom, id) => {
      atom.id = id;
    });
    assert.equal(nomenclature.nameMoleculeIUPAC(graph), name);
  }
});

test('bridged fused ring systems as parents and substituents (P-25.4.4, P-31.2)', () => {
  const cases = [
    ['C1CC2c3ccccc3C1c1ccccc12', '9,10-di-hidro-9,10-etanoantraceno'],
    ['C1=CC2c3ccccc3C1c1ccccc12', '9,10-di-hidro-9,10-etenoantraceno'],
    ['C1=CC2OC1c1ccccc12', '1,4-di-hidro-1,4-epoxinaftaleno'],
    ['C1=CC2CC1c1ccccc12', '1,4-di-hidro-1,4-metanonaftaleno'],
    ['C1=CC2COC1c1ccccc12', '1,4-di-hidro-1,4-(epoximetano)naftaleno'],
    // Saturated: bridged fused names are preferred to von Baeyer names (P-52.2.5.2).
    ['C1CCC23CCCCC2(C1)CC3', 'octa-hidro-4a,8a-etanonaftaleno'],
    ['C1CC2CC1C1CCCCC12', 'deca-hidro-1,4-metanonaftaleno'],
    // Bridge atoms numbered after the fused system, from the higher bridgehead (P-25.4.4).
    ['OC(=O)C1CC2c3ccccc3C1c1ccccc21', 'ácido 9,10-di-hidro-9,10-etanoantraceno-11-carboxílico'],
    ['O=C1CC2c3ccccc3C1c1ccccc21', '9,10-di-hidro-9,10-etanoantracen-11-ona'],
    ['OCc1ccc2c(c1)C1CCC2c2ccccc12', '(9,10-di-hidro-9,10-etanoantracen-2-il)metanol'],
    // Bridges of a ring (P-25.4.2.1.3): triptycene and its derivatives.
    ['c1ccc2c(c1)C1c3ccccc3C2c2ccccc12', '9,10-di-hidro-9,10-[1,2]benzenoantraceno'],
    ['COc1ccc2c(c1)C1c3ccccc3C2c2ccccc12', '2-metoxi-9,10-di-hidro-9,10-[1,2]benzenoantraceno'],
    ['OCCC12c3ccccc3C(c3ccccc31)c1ccccc12', '2-[9,10-[1,2]benzenoantracen-9(10H)-il]etan-1-ol'],
    ['c1ccc2cc3c(cc2c1)C1c2ccccc2C3c2ccccc12', '5,12-di-hidro-5,12-[1,2]benzenotetraceno'],
    // Composite bridges with a ring (P-25.4.2.3): the senior simple bridge cited first.
    ['C1c2ccc(cc2)CC2c3ccccc3C1c1ccccc12', '9,10-di-hidro-9,10-(metano[1,4]benzenometano)antraceno'],
    ['O1c2ccc(cc2)C2c3ccccc3C1c1ccccc12', '9,10-di-hidro-9,10-(epoxi[1,4]benzeno)antraceno'],
    ['C1c2occc2C2c3ccccc3C1c1ccccc12', '9,10-di-hidro-9,10-([3,2]furanometano)antraceno'],
    // A ring with "epi" inside a composite bridge (P-25.4.2.3.2: [ethano([2,5]epipyrrolo)methano]).
    [
      'C1Cc2ccc([nH]2)CC2c3ccccc3C1c1ccccc12',
      '9,10-di-hidro-13H-9,10-[etano([2,5]epipirrolo)metano]antraceno'
    ],
    // P-25.4.2.2.1: a one-atom polyvalent bridge, its double bond with those of the ring system,
    // whatever Kekulé structure is drawn.
    ['C1=C2C=CC1c1ccccc12', '1H-1,4-(meteno)naftaleno'],
    ['C1=C2C=CC1c1ccccc21', '1H-1,4-(meteno)naftaleno'],
    ['N1=C2C=CC1c1ccccc12', '1H-1,4-(azeno)naftaleno'],
    ['C1C=C2c3ccccc3C1c1ccccc12', '9H-9,10-(epietanililideno)antraceno'],
    // P-25.4.2.3: composite bridges of polyvalent simple bridges, "epi" only on the first one; a
    // double bond between two simple bridges makes them polyvalent ((azenometeno)).
    ['C1OC=C2c3ccccc3C1c1ccccc12', '9H-9,10-(metanooximeteno)antraceno'],
    ['C1=CN=C2c3ccccc3C1c1ccccc12', '10H-9,10-(azenoeteno)antraceno'],
    ['N1=C2c3ccccc3C(=C1)c1ccccc12', '9,10-(azenometeno)antraceno'],
    ['C1=NC2c3ccccc3C1c1ccccc12', '9,10-di-hidro-9,10-(azenometeno)antraceno'],
    // P-25.4.3.4.2 (a): the fused system with the most rings, not an anthracene with a
    // naphthalene bridge (nor with a polyvalent benzene bridge, P-25.4.2.2.2, below).
    ['c1ccc2c(c1)C1c3ccccc3C2c2ccc3ccccc3c12', '7,12-di-hidro-7,12-[1,2]benzenotetrafeno']
  ];
  for (const [smiles, name] of cases) {
    assert.equal(nomenclature.nameMoleculeIUPAC(namingGraphFromSmiles(smiles)), name, smiles);
    assert.ok(
      namedGraphsEquivalent(nomenclature.parseIUPACName(name), namingGraphFromSmiles(smiles)),
      'releitura de ' + name
    );
  }
});

test('a polyvalent ring bridge is read; the system is named from the fused system with most rings', () => {
  const graph = nomenclature.parseIUPACName('1,4,5,8-(epibenzeno[1,2,3,4]tetrail)antraceno');
  assert.ok(graph);
  graph.atoms.forEach((atom, id) => {
    atom.id = id;
  });
  assert.equal(
    nomenclature.nameMoleculeIUPAC(graph),
    '3,11,6,9-(epiprop[1]eno[1,1,3]tri-il[3]ilideno)ciclo-hepta[def]fenantreno'
  );
});

test('spiro systems of monocycles (P-24.2, P-31.1.5.1)', () => {
  const cases = [
    ['C1CCC2(CC1)CCCC2', 'espiro[4.5]decano'],
    ['C1CCC2(C1)C=CCCC2', 'espiro[4.5]dec-6-eno'],
    ['O=C1CCC2(CC1)OCCO2', '1,4-dioxaespiro[4.5]decan-8-ona'],
    ['C1CC2(C1)CCC1(CC1)CC2', 'dispiro[2.2.3^6.2^3]undecano'],
    ['NC1CCC2(CC1)CC2', 'espiro[2.5]octan-6-amina'],
    ['OC(=O)CC1CCC2(CC1)OCCO2', 'ácido (1,4-dioxaespiro[4.5]decan-8-il)acético']
  ];
  for (const [smiles, name] of cases) {
    assert.equal(nomenclature.nameMoleculeIUPAC(namingGraphFromSmiles(smiles)), name, smiles);
    assert.ok(
      namedGraphsEquivalent(nomenclature.parseIUPACName(name), namingGraphFromSmiles(smiles)),
      'releitura de ' + name
    );
  }
});

test('spiro systems with a polycyclic component (P-24.3 – P-24.6): Blue Book examples', () => {
  const cases = [
    // P-24.5.1: different components in alphanumerical order, the second primed.
    ['C1CCC2(CC1)C=Cc1ccccc21', 'espiro[ciclo-hexano-1,1′-indeno]'],
    ['C1CNCCC12c1ccccc1Oc1ccccc21', 'espiro[piperidina-4,9′-xanteno]'],
    ['C1NCNC12C=Nc3ccccc3N2', '1′H-espiro[imidazolidina-4,2′-quinoxalina]'],
    // P-24.5.3: locants of a component name in brackets; P-24.5.4: von Baeyer components.
    ['S1Sc2ccccc2C12Sc3ccccc3S2', 'espiro[[1,2]benzoditiol-3,2′-[1,3]benzoditiol]'],
    ['C1CC2CCC1CC21CC3CCC(C3)C1', 'espiro[biciclo[2.2.2]octano-2,3′-biciclo[3.2.1]octano]'],
    // P-24.3: identical components, "espirobi"; indicated hydrogen before the whole name, the
    // lower locant of the spiro atom unprimed (P-24.3.3).
    ['C1=Cc2ccccc2C11C=Cc2ccccc21', '1,1′-espirobi[indeno]'],
    ['C12(N=Cc3ccccc31)N=Cc1ccccc21', '1,1′-espirobi[isoindol]'],
    ['C1c2ccccc2C=CC11Cc2ccccc2C=C1', '1H,1′H-2,2′-espirobi[naftaleno]'],
    ['S1c2ccccc2CC11Cc2ccccc2S1', '3H,3′H-2,2′-espirobi[[1]benzotiofeno]'],
    ['O1c2ccccc2C=CC12C=COc1ccccc21', '2,4′-espirobi[[1]benzopirano]'],
    // P-31.2.3.3.3: hydro prefixes, suffixes (the final vowel elided inside the bracket), added
    // hydrogen, primed prefix locants and stereodescriptors.
    ['C1CC2(CCCCC2)c2ccccc12', '2′,3′-di-hidroespiro[ciclo-hexano-1,1′-indeno]'],
    ['OC1CCC2(CC1)C=Cc1ccccc21', 'espiro[ciclo-hexano-1,1′-inden]-4-ol'],
    ['O=C1CC2(CCCCC2)c2ccccc12', 'espiro[ciclo-hexano-1,1′-inden]-3′(2′H)-ona'],
    ['C[C@H]1C[C@@]2(CCCC2)c2ccccc12', '(3′S)-3′-metil-2′,3′-di-hidroespiro[ciclopentano-1,1′-indeno]'],
    // As a substituent: the brackets of the spiro name do not count in the nesting (P-16.5.4).
    ['OC(=O)CC1=CC2(CCCCC2)c2ccccc12', 'ácido (espiro[ciclo-hexano-1,1′-inden]-3′-il)acético'],
    // P-24.5.3: heteroatom locants as a set, then in the order cited; a component name with its own
    // bracketed locants.
    ['C=1ON=CC=2C1C=CC1(C2)C=C2C(=COC=N2)C=C1', 'espiro[[3,1]benzoxazina-7,6′-[2,3]benzoxazina]'],
    ['O1C2(OC=3COC=CC31)OC=CC3=C2OCO3', '2′H,4H-2,4′-espirobi[[1,3]dioxolo[4,5-c]pirano]'],
    // P-24.3.4, P-24.5.2, P-24.5.4: "a" prefixes before the whole name, after the spiro atoms.
    ['C12CC3(CC(OC1)C2)CC2COC(C3)C2', '6,6′-dioxa-3,3′-espirobi[biciclo[3.2.1]octano]'],
    ['C12C3(CC(CO1)C2)C2SCC(C3)C2', '6-oxa-6′-tia-2,2′-espirobi[biciclo[2.2.1]heptano]'],
    ['C1CC2CCC1C1(S2)c2ccccc2-c2ccccc12', '3-tiaespiro[biciclo[2.2.2]octano-2,9′-fluoreno]'],
    // P-24.4: three identical components, "dispiroter", locants with two primes.
    ['C12CC3(CC2C1)CC1C2(C1C3)C3CCCC32', '3,3′:6′,6′′-dispiroter[biciclo[3.1.0]hexano]'],
    [
      'C1C2(C=CC3=CC=CC=C13)CC1=CC3(C=CC1=CC2)CC2=CC=CC=C2C=C3',
      '1H,1′H,1′′H,3′H-2,2′:7′,2′′-dispiroter[naftaleno]'
    ],
    ['C12C3(CCCC2O1)CC1C2(C1CC3)C3CCCCC32', '7-oxa-2,3′:7′,7′′-dispiroter[biciclo[4.1.0]heptano]'],
    // P-24.6: unbranched, different components in turn from the terminal one earlier in order.
    [
      'C12(C=CC3=CC=CC=C13)CCC1(CC2)C2=CC=CC=C2C=2C=CC=CC21',
      'dispiro[fluoreno-9,1′-ciclo-hexano-4′,1′′-indeno]'
    ],
    [
      'C12(CCCCC1)C=C1C(OCC3(C1)CC1(CC3)CCCCC1)=C2',
      '2′′H,4′′H-trispiro[ciclo-hexano-1,1′-ciclopentano-3′,3′′-ciclopenta[b]pirano-6′′,1′′′-ciclo-hexano]'
    ],
    [
      'C12(C=CC3=CC=CC=C13)C1CC3(C(C2)N1)C1=CC=CC=C1C=1C=CC=CC13',
      '7′-azadispiro[fluoreno-9,2′-biciclo[2.2.1]heptano-5′,1′′-indeno]'
    ],
    [
      'O1C2(C=CC=C1)OCC1(OC2)C2OCC(O1)C2',
      '3,6-dioxadispiro[biciclo[2.2.1]heptano-2,2′-[1,4]dioxano-5′,2′′-pirano]'
    ]
  ];
  for (const [smiles, name] of cases) {
    assert.equal(nomenclature.nameMoleculeIUPAC(namingGraphFromSmiles(smiles)), name, smiles);
    assert.ok(
      namedGraphsEquivalent(nomenclature.parseIUPACName(name), namingGraphFromSmiles(smiles)),
      'releitura de ' + name
    );
  }
});

/* Names that must be generated from the SMILES and read back to the same structure. */
function assertNamesRoundTrip(cases) {
  for (const [smiles, name] of cases) {
    assert.equal(nomenclature.nameMoleculeIUPAC(namingGraphFromSmiles(smiles)), name, smiles);
    assert.ok(
      namedGraphsEquivalent(nomenclature.parseIUPACName(name), namingGraphFromSmiles(smiles)),
      'releitura de ' + name
    );
  }
}

test('numerical terms above twenty (P-14.2.1, P-21.2.1)', () => {
  assertNamesRoundTrip([
    ['C'.repeat(21), 'henicosano'],
    ['C'.repeat(22), 'docosano'],
    ['C'.repeat(30), 'triacontano'],
    ['O' + 'C'.repeat(24), 'tetracosan-1-ol']
  ]);
});

test('heteroatom locants are omitted when only one arrangement exists, saturated rings too (P-22.2.2.1.4)', () => {
  assertNamesRoundTrip([['C1NNNN1', 'tetrazolidina']]);
  assert.ok(nomenclature.parseIUPACName('pentazolidina'));
});

test('stereodescriptors of ring prefixes and of the units of a multiplicative name (P-93.5)', () => {
  assertNamesRoundTrip([
    ['CN1CCC[C@H]1c1cccnc1', '3-[(2S)-1-metilpirrolidin-2-il]piridina'],
    ['C[C@@H]1CCCC[C@H]1CC(=O)O', 'ácido [(1S,2R)-2-metilciclo-hexil]acético'],
    ['OC(=O)c1ccc(cc1)[C@@H]1CCCO1', 'ácido 4-[(2S)-oxolan-2-il]benzoico'],
    ['CC[C@H](C)c1ccc(Oc2ccc(cc2)[C@@H](C)CC)cc1', '1,1′-oxibis{4-[(2S)-butan-2-il]benzeno}']
  ]);
});

test('fused parents with stereodescriptors and letter locants on prefixes (P-25.3.1.3, P-93.5)', () => {
  assertNamesRoundTrip([
    ['CC12CCCCC1CCCC2', '4a-metildeca-hidronaftaleno'],
    ['C[C@@]12CCCC[C@H]1CCC(=O)C2', '(4aS,8aS)-8a-metilocta-hidronaftalen-2(1H)-ona']
  ]);
});

test('compound locants of multiple bonds in ring systems (P-31.1.4.2.4)', () => {
  assertNamesRoundTrip([
    ['C1CCC2=C(C1)CC2', 'biciclo[4.2.0]oct-1(6)-eno'],
    ['C1=C2CCC1CC2', 'biciclo[2.2.1]hept-1(7)-eno']
  ]);
  assert.equal(nomenclature.parseIUPACName('biciclo[4.2.0]oct-1(5)-eno'), null);
  assert.equal(nomenclature.parseIUPACName('hex-1(3)-eno'), null);
});

test('esters of a polyol with a composite polyvalent group (P-65.6.3.3.3.1, P-65.6.3.3.4.2)', () => {
  assertNamesRoundTrip([
    ['CC(=O)OCCOCCOC(=O)C', 'diacetato de oxidi(etano-2,1-di-ila)'],
    ['CC(=O)OCCCc1ccccc1CCCOC(=O)C', 'diacetato de 1,2-fenilenodi(propano-3,1-di-ila)'],
    ['CC(=O)OCCOC(=O)CC(=O)OCCOC(=O)C', 'propanodioato de bis[2-(acetiloxi)etila]']
  ]);
});

test('composite central groups with arms of several groups, and heterocyclic central groups (P-15.3.1.2)', () => {
  assertNamesRoundTrip([
    ['OCCOc1ccc(Oc2ccc(OCCO)cc2)cc1', '2,2′-[oxibis(4,1-fenilenooxi)]di(etan-1-ol)'],
    ['OC(=O)c1ccc(cc1)Cc1ccc(o1)Cc1ccc(cc1)C(=O)O', 'ácido 4,4′-[furano-2,5-di-ilbis(metileno)]dibenzoico'],
    ['OC(=O)c1ccc(cc1)c1ccc(o1)c1ccc(cc1)C(=O)O', 'ácido 4,4′-(furano-2,5-di-il)dibenzoico']
  ]);
});

test('hydrocarbons with systematic names and all-carbon fusion names (P-25.1.2, P-25.3.2.4, P-25.3.8.1)', () => {
  assertNamesRoundTrip([
    ['c1ccc2cc3c(ccc4ccccc43)cc2c1', 'tetrafeno'],
    ['c1ccc2cc3c(ccc4cc5ccccc5cc43)cc2c1', 'pentafeno'],
    ['c1ccc2cc3cc4cc5cc6ccccc6cc5cc4cc3cc2c1', 'hexaceno'],
    ['C1=CC=CC=CC2=CC=CC=CC=C12', 'octaleno'],
    // An [n]annulene base; two monocyclic hydrocarbons without descriptor.
    ['C1=CC=C2C(=C1)C=CC=CC2', '5H-benzo[7]anuleno'],
    ['c1ccc2c(c1)CCCCC2', '6,7,8,9-tetra-hidro-5H-benzo[7]anuleno'],
    ['C1=CC2=CC=CC=CC=C2C1', '1H-ciclopenta[8]anuleno'],
    ['c1ccc2c(c1)C=Cc1ccccc1C=C2', 'dibenzo[a,e][8]anuleno'],
    // (b) more rings, (g) more rings in a horizontal row.
    ['C1=CC=C2C=C3C=CC=CC3=CC2=CC=C1', 'ciclo-octa[b]naftaleno'],
    ['c1ccc2c(c1)ccc1cc3cc4ccccc4cc3cc12', 'benzo[a]tetraceno']
  ]);
});

test('higher-order attached components (P-25.3.4.1.1, P-25.3.4.2, P-25.3.5.4, P-25.3.8)', () => {
  assertNamesRoundTrip([
    ['c1ccc2c(c1)C=Cc1cc3ccccc3cc1C=C2', 'benzo[5,6]ciclo-octa[1,2-b]naftaleno'],
    // Naphthalene, not a benzo name, as the component of the benzene ring (P-25.3.5.4).
    ['c1ccc2c(c1)ccc1occc12', 'nafto[2,1-b]furano']
  ]);
  // Blue Book names, read and named again.
  for (const name of [
    'ciclopenta[4,5]pirrolo[2,3-c]piridina',
    'dibenzo[4,5:6,7]ciclo-octa[1,2-c]furano',
    'furo[3′,4′:5,6]pirazino[2,3-c]piridazina',
    'pirido[1″,2″:1′,2′]imidazo[4′,5′:5,6]pirazino[2,3-b]fenazina',
    'furo[2′,3′:4,5]pirrolo[2,3-b]imidazo[4,5-e]pirazina',
    'nafto[2′,1′:3,4]fenantro[1,2-b]tiofeno',
    '10H-furo[3′,2′:4,5]indeno[2,1-b]piridina',
    'pirrolo[3′,2′:4,5]ciclo-hepta[1,2-b]quinolina',
    'pirazolo[4′,3′:6,7]oxepino[4,5-b]indol',
    '10H-furo[3′,2′:5,6]pirido[3,4-a]carbazol',
    '5H-benzo[6,7]ciclo-hepta[4′,5′]indeno[1′,2′:3,4]fluoreno[2,1-b]furano'
  ])
    assert.equal(nomenclature.nameMoleculeIUPAC(nomenclature.parseIUPACName(name)), name);
});

test('peri-fused hydrocarbons with interior atoms (P-25.1.1, P-25.3.3.3)', () => {
  assertNamesRoundTrip([
    ['c1cc2ccc3cccc4ccc(c1)c2c34', 'pireno'],
    ['Brc1ccc2ccc3cccc4ccc1c2c34', '1-bromopireno'],
    ['C1CC2CCc3cccc4ccc(C1)c2c34', '1,2,3,3a,4,5-hexa-hidropireno'],
    ['C1CC2CCC3CCCC4CCC(C1)C2C34', 'hexadeca-hidropireno'],
    ['C1C=Cc2cccc3cccc1c23', '1H-fenaleno'],
    ['O=C1C=Cc2cccc3cccc1c23', '1H-fenalen-1-ona'],
    ['c1cc2cccc3c4cccc5cccc(c(c1)c23)c54', 'perileno'],
    ['c1cc2ccc3ccc4ccc5ccc6ccc1c1c2c3c4c5c61', 'coroneno'],
    ['c1ccc2c(c1)ccc1c2ccc2c3ccccc3ccc12', 'piceno']
  ]);
  // The interior atoms take the locant of the nearest peripheral atom with a superscript.
  assert.deepEqual(fusedTemplateNamed('pireno').locants.map(citeLocant).slice(-2).sort(), ['3a¹', '5a¹']);
  assert.equal(citeLocant(fusedTemplateNamed('fenaleno').locants.at(-1)), '3a¹');
});

test('retained peri-fused systems of Table 2.7 and 2.8, numbered as any fused system (P-25.1.1, P-25.2.1)', () => {
  assertNamesRoundTrip([
    ['C1Cc2cccc3cccc1c23', '1,2-di-hidroacenaftileno'],
    ['c1ccc2c(c1)-c1cccc3cccc-2c13', 'fluoranteno'],
    ['c1ccc2c(c1)cc1ccc3cc4c5ccccc5cc5ccc6cc2c1c3c6c54', 'pirantreno'],
    ['C1=CC2=CC3=CC=CC3=CC2=C1', 's-indaceno'],
    ['c1cc2cccc3NC=Nc(c1)c23', '1H-perimidina'],
    ['c1ccc2c(c1)Sc1ccccc1S2', 'tiantreno'],
    ['c1ccc2c(c1)Oc1ccccc1S2', 'fenoxatiina'],
    // Interior atoms in hydro prefixes and substituent locants (P-25.3.3.3).
    ['C1CC2CCC3CCCC4C=CC(C1)C2C34', '1,2,3,3a,3a¹,4,5,5a,5a¹,6,7,8,8a,10a-tetradeca-hidropireno'],
    ['CC12C3CCCC1CCCC2CCC3', '3a¹-metildodeca-hidro-1H-fenaleno']
  ]);
  for (const name of [
    'aceantrileno',
    '4,5-di-hidroacefenantrileno',
    'pleiadeno',
    'rubiceno',
    'ovaleno',
    'as-indaceno'
  ])
    assert.equal(nomenclature.nameMoleculeIUPAC(nomenclature.parseIUPACName(name)), name);
  // The interior atom of acenaphthylene (8b in the earlier numbering) takes a superscript locant.
  assert.equal(citeLocant(fusedTemplateNamed('acenaftileno').locants.at(-1)), '2a¹');
});

test('choice of base location, attached components and citation order (P-25.3.4.2)', () => {
  for (const name of [
    // P-25.3.4.2.1: no higher-order component; the most first-order ones; the most identical.
    'ciclopenta[h]indeno[2,1-f]nafto[2,3-a]azuleno',
    'dibenzo[c,g]fenantreno',
    'dinafto[1,2-c:2′,1′-m]piceno',
    // P-25.3.4.2.2: senior attached components, outwards.
    '8H-ciclopenta[3,4]nafto[1,2-d][1,3]oxazol',
    '7H-pirrolo[2″,1″:1′,2′]isoquinolino[4′,3′:4,5]ciclopenta[1,2-b]acridina',
    'nafto[2′,1′:3,4]fenantro[1,2-b]tiofeno',
    // P-25.3.4.2.3: alphabetical order; heteroatom locants break ties.
    'furo[2′,3′:4,5]pirrolo[2,3-b]imidazo[4,5-e]pirazina',
    '1H-ciclopropa[b]diciclopenta[2,3:6,7]oxepino[4,5-e]piridina',
    '2H-[1,2]oxazolo[5,4-c][1,3]oxazolo[3,2-a]piridina',
    // P-25.3.4.2.4: lowest letters, then locants, order by order.
    'furo[3,2-h]pirrolo[3,4-a]carbazol',
    '10H-furo[3′,2′:5,6]pirido[3,4-a]carbazol',
    'pirrolo[3′,2′:4,5]ciclo-hepta[1,2-b]quinolina',
    '7H-indeno[7′,1′:5,6,7]ciclo-octa[1,2,3-de]quinolina',
    'pirano[2″,3″:6′,7′]tiepino[4′,5′:4,5]furo[3,2-c]pirazol'
  ])
    assert.equal(nomenclature.nameMoleculeIUPAC(nomenclature.parseIUPACName(name)), name);
});

test('identical components (P-25.3.6) and multiparent names, peri-fused too (P-25.3.7)', () => {
  // Read, then named back as written: the examples of the Blue Book.
  for (const name of [
    'ditieno[2′,3′:3,4;2″,3″:6,7]ciclo-hepta[1,2-d]imidazol',
    'ciclopenta[b]dibenzo[3,4:6,7]ciclo-hepta[1,2-e]piridina',
    '2H,9H-bis([1,3]benzodioxolo)[4,5,6-cd:5′,6′-f]indol',
    'bis(pirimido[5′,4′:4,5]pirrolo)[2,3-c:3′,2′-e]piridazina',
    'furo[3,4-b]furo[3′,2′:4,5]furo[2,3-e]piridina',
    'antra[2,1,9-def:6,5,10-d′e′f′]di-isoquinolina',
    'pirazino[2,1,6-cd:3,4,5-c′d′]dipirrolizina',
    'fenantro[4,5-bcd:1,2-c′]difurano',
    'furo[3,2-b:4,5-b′]difurano',
    'benzo[1,2-c:3,4-c′]bis([1,2,5]oxadiazol)'
  ])
    assert.equal(nomenclature.nameMoleculeIUPAC(nomenclature.parseIUPACName(name)), name);
});

test('fused and ring-system central groups of multiplicative names (P-15.3, P-29.6)', () => {
  assertNamesRoundTrip([
    ['OCCc1ccc2cc(CCO)ccc2c1', '2,2′-(naftaleno-2,6-di-il)di(etan-1-ol)'],
    ['O=C(O)c1ccc(c2ccc3cc(c4ccc(C(=O)O)cc4)ccc3c2)cc1', 'ácido 4,4′-(naftaleno-2,6-di-il)dibenzoico'],
    ['OCCc1ccc2[nH]c(CCO)cc2c1', '2,2′-(1H-indol-2,5-di-il)di(etan-1-ol)'],
    // A fusion atom has a letter locant.
    ['OCCC12CCCCC1(CCO)CCCC2', '2,2′-(deca-hidronaftaleno-4a,8a-di-il)di(etan-1-ol)']
  ]);
});

test('ring groups with a double free valence end in -ilideno (P-29.2, P-31.1.4.2.4)', () => {
  assertNamesRoundTrip([
    ['OC(=O)C=C1CCCCC1', 'ácido ciclo-hexilidenoacético'],
    ['OCC(=C1CCCCC1)C', '2-ciclo-hexilidenopropan-1-ol'],
    ['O=C1CCC(=CC#N)CC1', '(4-oxociclo-hexilideno)acetonitrila'],
    ['OCC=C1CCNCC1', '2-(piperidin-4-ilideno)etan-1-ol'],
    // The atom of the free valence takes the indicated hydrogen.
    ['OC(=O)C=C1C=COC=C1', 'ácido (4H-piran-4-ilideno)acético'],
    ['OC(=O)C=C1c2ccccc2-c2ccccc21', 'ácido (9H-fluoren-9-ilideno)acético'],
    ['OC(=O)C=C1CCc2ccccc12', 'ácido (2,3-di-hidro-1H-inden-1-ilideno)acético']
  ]);
});

test('peri-fusion names: all the sides of the base, no fusion carbon locants of the prefix (P-25.3.1.3, P-25.3.8.4)', () => {
  assertNamesRoundTrip([
    // Benzo[a]pyrene: tetraphene, with more rings in its horizontal row, is the base (P-25.3.2.4).
    ['C1=CC=C2C3=C4C(=CC2=C1)C=CC5=C4C(=CC=C5)C=C3', 'benzo[pqr]tetrafeno'],
    ['c1cc2ccc3cncc4ccc(c1)c2c34', 'nafto[2,1,8-def]isoquinolina']
  ]);
  // Blue Book names, read and named again; an interior nitrogen atom is numbered after the
  // periphery (P-25.3.3.2).
  for (const name of [
    'nafto[2,1,8-def]quinolina',
    'nafto[2,1,8-mna]acridina',
    '6H-pirrolo[3,2,1-de]acridina',
    'quinolizino[4,5,6-bc]quinazolina',
    '1H-[1,4]oxazino[3,4,5-cd]pirrolizina',
    'ciclopenta[ij]pentaleno[2,1,6-cde]azuleno',
    'dibenzo[cd,lm]perileno',
    '7H-benzo[de]antraceno'
  ])
    assert.equal(nomenclature.nameMoleculeIUPAC(nomenclature.parseIUPACName(name)), name);
  // Small rings are components when two rings have five or more members (P-25.0).
  for (const name of ['nafto[1,8a-b]azirina', '1H-ciclobuta[de]naftaleno'])
    assert.equal(nomenclature.nameMoleculeIUPAC(nomenclature.parseIUPACName(name)), name);
  // A bridged system is not a fused one: two of its rings share two bonds (P-25.0).
  assert.equal(
    nomenclature.nameMoleculeIUPAC(nomenclature.parseIUPACName('triciclo[4.4.1.1^1,5]dodecano')),
    'triciclo[4.4.1.1^1,5]dodecano'
  );
});

test('ionic suffixes: anions and cations of characteristic groups and parent hydrides (P-72, P-73)', () => {
  for (const [smiles, expected] of [
    // P-72.2.2.2: -oato, -carboxilato, -olato, -tiolato, -sulfonato; retained acetato, benzoato.
    ['CCC(=O)[O-]', 'propanoato'],
    ['CC(=O)[O-]', 'acetato'],
    ['c1ccccc1C(=O)[O-]', 'benzoato'],
    ['N1=C(C=CC=C1C(=O)[O-])C(=O)[O-]', 'piridina-2,6-dicarboxilato'],
    ['CC(C)[O-]', 'propan-2-olato'],
    ['[O-]c1ccccc1[O-]', 'benzeno-1,2-bis(olato)'],
    ['CCC[S-]', 'propano-1-tiolato'],
    ['CCS(=O)(=O)[O-]', 'etanossulfonato'],
    // P-65.6.2.3.1: an acid group beside the anion of another is a carboxy prefix.
    ['OC(=O)CCC(=O)[O-]', '3-carboxipropanoato'],
    // P-73.1.2: -amínio, -imínio, retained anilínio.
    ['C[N+](C)(C)CC', 'N,N,N-trimetiletanamínio'],
    ['C[N+](C)(C)c1ccccc1', 'N,N,N-trimetilanilínio'],
    ['C[NH+]=CC', 'N-metiletanimínio'],
    // P-73.1.1.2: -io on a skeletal atom.
    ['C[N+]1=CC=CC=C1', '1-metilpiridin-1-io'],
    ['C[N+]1=CSC=C1', '3-metil-1,3-tiazol-3-io'],
    ['[OH+]1CC[OH+]CC1', '1,4-dioxano-1,4-di-io'],
    ['C[N+]12CCC(CC1)C2', '1-metil-1-azabiciclo[2.2.1]heptan-1-io'],
    // P-73.2.2.1: -ílio, contracted on a saturated chain or monocycle at position 1 (P-29.2).
    ['[CH3+]', 'metílio'],
    ['[CH2+]CC', 'propílio'],
    ['C[CH+]C', 'propan-2-ílio'],
    ['[CH+]1CCC1', 'ciclobutílio'],
    ['[CH2+]C[CH2+]', 'propano-1,3-bis(ílio)'],
    ['O1[C+]=CC=C1', 'furan-2-ílio'],
    // P-72.2.2.1, P-72.2.2.2.3: -eto on a skeletal atom, -amineto, -imineto.
    ['[CH3-]', 'metaneto'],
    ['CC[CH-]C', 'butan-2-eto'],
    ['[CH-]1C=CC=C1', 'ciclopenta-2,4-dien-1-eto'],
    ['C(C[NH-])[NH-]', 'etano-1,2-bis(amineto)']
  ])
    assertRoundTrip(smiles, expected);
  // English names.
  for (const [english, expected] of [
    ['propan-2-olate', 'propan-2-olato'],
    ['benzene-1,2-bis(olate)', 'benzeno-1,2-bis(olato)'],
    ['N,N,N-trimethylethanaminium', 'N,N,N-trimetiletanamínio'],
    ['cyclohexanecarboxylate', 'ciclo-hexanocarboxilato'],
    ['propylium', 'propílio'],
    ['cyclopenta-2,4-dien-1-ide', 'ciclopenta-2,4-dien-1-eto'],
    ['ethanaminide', 'etanamineto']
  ])
    assert.equal(nomenclature.nameMoleculeIUPAC(nomenclature.parseIUPACName(english)), expected, english);
});

test('salts: "ânion de cátion" with the multipliers of the charges (P-72.2.2.3, P-77)', () => {
  for (const [smiles, expected] of [
    ['CC(=O)[O-].[Na+]', 'acetato de sódio'],
    ['C=1(C(=CC=CC1)[O-])[O-].[Na+].[Na+]', 'benzeno-1,2-bis(olato) de dissódio'],
    ['[I-].C[N+](C)(C)C', 'iodeto de N,N,N-trimetilmetanamínio'],
    ['CCC[O-].CCC[O-].[Mg+2]', 'bis(propan-1-olato) de magnésio'],
    ['CC(=O)[O-].CC(=O)[O-].[Ca+2]', 'diacetato de cálcio'],
    // bis where di would read as another anion (dicloroacetato).
    ['ClCC(=O)[O-].ClCC(=O)[O-].[Ca+2]', 'bis(cloroacetato) de cálcio'],
    ['[Cl-].[Cl-].[NH3+]CC[NH3+]', 'dicloreto de etano-1,2-bis(amínio)'],
    ['CC(=O)[O-].CC[NH3+]', 'acetato de etanamínio'],
    ['C(=O)(O)CCC(=O)[O-].[K+]', '3-carboxipropanoato de potássio'],
    ['[Cl-].C[N+]1=CSC=C1', 'cloreto de 3-metil-1,3-tiazol-3-io']
  ])
    assertRoundTrip(smiles, expected);
  // Not in their lowest ratio, or without an organic ion: no name here.
  for (const smiles of ['CC(=O)[O-].CC(=O)[O-].[Na+].[Na+]', '[Na+].[Cl-]'])
    assert.equal(nomenclature.nameMoleculeIUPAC(namingGraphFromSmiles(smiles)), null, smiles);
  for (const [english, expected] of [
    ['sodium acetate', 'acetato de sódio'],
    ['disodium benzene-1,2-bis(olate)', 'benzeno-1,2-bis(olato) de dissódio'],
    ['N-methylethaniminium chloride', 'cloreto de N-metiletanimínio'],
    // English esters are read as esters, not run together (ethylacetate).
    ['ethyl acetate', 'acetato de etila'],
    ['ethyl methyl propanedioate', 'propanodioato de etila e metila']
  ])
    assert.equal(nomenclature.nameMoleculeIUPAC(nomenclature.parseIUPACName(english)), expected, english);
});

test('refusals and seniority fixed with the ions (P-41, P-52.2.4.3)', () => {
  // Esters are senior to acid halides: the halide is a prefix (P-65.6.3.3.5).
  assertRoundTrip('ClC(=O)CCC(=O)OC', '4-cloro-4-oxobutanoato de metila');
  assertRoundTrip('ClC(=O)CCC(=O)Cl', 'dicloreto de butanodioíla');
  // An ion of an unsaturated ortho-fused system has a fusion name (quinolizin-5-io), not provided:
  // no von Baeyer name.
  for (const smiles of ['C1=CC=C[N+]2=C1C=CC=C2', '[S+]1=CCSC=CC2=C1C=CC=C2'])
    assert.equal(nomenclature.nameMoleculeIUPAC(namingGraphFromSmiles(smiles)), null, smiles);
  // A multiplicative ester is not read yet; its organyl groups are never dropped.
  for (const name of ['3,3′-oxidibenzoato de dimetila', 'ethyl methyl 3,3′-oxydibenzoate'])
    assert.equal(nomenclature.parseIUPACName(name), null, name);
  assert.equal(
    nomenclature.nameMoleculeIUPAC(nomenclature.parseIUPACName('bis[2-(acetyloxy)ethyl] propanedioate')),
    'propanodioato de bis[2-(acetiloxi)etila]'
  );
});
test('mononuclear cations, amine oxides and carboxy prefixes (P-73.1.1.1, P-62.5, P-74)', () => {
  // P-73.1.1.1: substituted mononuclear parent cations, prefixes after the first enclosed when
  // locants are omitted (P-16.5.1.3.1).
  for (const [smiles, name] of [
    ['C[S+](C)C', 'trimetilsulfânio'],
    ['C[P+](C)(C)C', 'tetrametilfosfânio'],
    ['C(C1=CC=CC=C1)(=O)[S+](C)C', 'benzoildi(metil)sulfânio'],
    ['C1CCCCC1C(=O)[O+](C)C', '(ciclo-hexanocarbonil)di(metil)oxidânio'],
    ['c1ccc(cc1)[P+](c1ccccc1)(c1ccccc1)C.[I-]', 'iodeto de trifenil(metil)fosfânio'],
    ['C[S+](C)CCC(=O)O.[Br-]', 'brometo de (2-carboxietil)di(metil)sulfânio'],
    // P-62.5: amine oxides, senior to cations and neutral classes; other amines are prefixes.
    ['C[N+](C)(C)[O-]', 'N,N-dimetilmetanamina N-óxido'],
    ['CN(C)CCCCC[N+](C)(C)[O-]', '5-(dimetilamino)-N,N-dimetilpentan-1-amina N-óxido'],
    ['NC(=O)c1cc(C(=O)O)cc(CC[NH2+][O-])c1', '2-(3-carbamoil-5-carboxifenil)etan-1-amina N-óxido'],
    // A carboxy group inside a substituent (P-65.1.2.3) and an enclosed cycloalkanecarbonyl.
    ['OC(=O)Cc1ccc(C(=O)O)cc1', 'ácido 4-(carboximetil)benzoico'],
    ['OC(=O)c1ccccc1C(=O)C1CCCCC1', 'ácido 2-(ciclo-hexanocarbonil)benzoico']
  ])
    assertRoundTrip(smiles, name);
  assert.equal(
    nomenclature.nameMoleculeIUPAC(nomenclature.parseIUPACName('N,N-dimethylmethanamine N-oxide')),
    'N,N-dimetilmetanamina N-óxido'
  );
  // Not provided, refused rather than misnamed: acylium (etenossulfinílio), amidinium and
  // guanidinium, two amine oxides, ring N-oxides (their PIN is not settled here).
  for (const smiles of [
    'C=C[S+]=O',
    'C[P+](C)=O',
    'O=[C+]CC[C+]=O',
    'CC#[N+]C',
    // A multiplicative name with hidrazina-1,2-diil: not provided.
    'N(NCCC(=O)N)CCC(=O)N',
    'c1ccccc1N=NC#N',
    // Hydrazonic acids and amidrazones (P-65.1.3.1, P-66.4.2), not "hidrazinilideno" prefixes.
    'C1(=CC=CC=C1)C(N)=NN',
    'C(CCC)(O)=NN',
    'CN(C=NN=C(C)C)C',
    'N#CCC#[NH+]',
    'NC(N)=[N+](C)C',
    'C[N+](C)([O-])CC[N+](C)(C)[O-]',
    '[O-][n+]1ccccc1'
  ])
    assert.equal(nomenclature.nameMoleculeIUPAC(namingGraphFromSmiles(smiles)), null, smiles);
});
test('zwitterions with cationic prefixes (P-74.1.3, P-73.6)', () => {
  // The anion is the parent; the cation is a prefix named from its cation, "-io" → "-iumil".
  for (const [smiles, name] of [
    ['C[N+](C)(C)CC(=O)[O-]', '(N,N-dimetilmetanaminiumil)acetato'],
    ['C[N+](C)(C)[C-](C)C', '2-(N,N-dimetilmetanaminiumil)propan-2-eto'],
    ['C[P+]([C-](C)C)(C)C', '2-(trimetilfosfaniumil)propan-2-eto'],
    ['C[O+]([C-](CC)CC)C', '3-(dimetiloxidaniumil)pentan-3-eto'],
    ['C[S+]([C-](CC)CC)C', '3-(dimetilsulfaniumil)pentan-3-eto'],
    ['[NH3+][C@@H](C(=O)[O-])CSC', '(2S)-2-azaniumil-3-(metilsulfanil)propanoato'],
    ['[NH3+]CCS(=O)(=O)[O-]', '2-azaniumiletano-1-sulfonato'],
    ['OCC[N+](C)(C)CC(=O)[O-]', '(2-hidroxi-N,N-dimetiletan-1-aminiumil)acetato'],
    // Italic locants are not letters in the alphanumerical order (P-14.5.2).
    ['C[N-]C[N+](C)(C)C', '1-(N,N-dimetilmetanaminiumil)-N-metilmetanamineto'],
    ['[O-]c1ccc(C[N+](C)(C)C)cc1', '4-[(N,N-dimetilmetanaminiumil)metil]fenolato']
  ])
    assertRoundTrip(smiles, name);
  for (const [english, name] of [
    ['(N,N-dimethylmethanaminiumyl)acetate', '(N,N-dimetilmetanaminiumil)acetato'],
    ['3-(dimethylsulfaniumyl)pentan-3-ide', '3-(dimetilsulfaniumil)pentan-3-eto']
  ])
    assert.equal(nomenclature.nameMoleculeIUPAC(nomenclature.parseIUPACName(english)), name, english);
  // P-74.1.1, P-74.1.2: a cationic ring atom in the parent, cited before the anionic suffix; the
  // skeletal ionic centers take low locants before the suffix, the anionic ones first.
  for (const [smiles, name] of [
    ['C[N+]1=C(C=C(C=C1C1=CC=CC=C1)C1=CC=CC=C1)C(=O)[O-]', '4,6-difenil-1-metilpiridin-1-io-2-carboxilato'],
    [
      'C1(=CC=CC=C1)[N-]C1=NN(C=[N+]1C1=CC=CC=C1)C1=CC=CC=C1',
      'N,1,4-trifenil-1H-1,2,4-triazol-4-io-3-amineto'
    ],
    ['C[N+]1=CC=CC(=C1)[O-]', '1-metilpiridin-1-io-3-olato'],
    ['C[N+]1(C)CCC([CH-]C1)', '1,1-dimetilpiperidin-1-io-3-eto'],
    // A ring substituent on the cationic atom does not make it a fusion atom.
    ['c1ccccc1[N+]1(C)CCCCC1', '1-fenil-1-metilpiperidin-1-io']
  ])
    assertRoundTrip(smiles, name);
  // Traditional names read in general nomenclature (P-73.1.1.1 Table 7.3; P-29.6.2.3 benzyl).
  for (const name of ['brometo de benziltrifenilfosfônio', 'benzyltriphenylphosphonium bromide'])
    assert.equal(
      nomenclature.nameMoleculeIUPAC(nomenclature.parseIUPACName(name)),
      'brometo de trifenil(fenilmetil)fosfânio',
      name
    );
  assert.equal(
    nomenclature.nameMoleculeIUPAC(nomenclature.parseIUPACName('tetrametilamônio')),
    'N,N,N-trimetilmetanamínio'
  );
  // P-68.3.1.2, P-68.3.1.3: hydrazine and diazene as parents (P-44.1.2: N is the senior atom)
  // and as prefixes; P-14.3.4.4: locants left out when no other isomer has these prefixes.
  for (const [smiles, name] of [
    ['NN', 'hidrazina'],
    ['N=N', 'diazeno'],
    ['c1ccccc1NN', 'fenilhidrazina'],
    ['CN(N)C', '1,1-dimetilhidrazina'],
    ['c1ccccc1NNC', '1-fenil-2-metilhidrazina'],
    ['C(CC)=NN', 'propilidenohidrazina'],
    ['CC(C)=NN=C(C)C', 'di(propan-2-ilideno)hidrazina'],
    ['CC(CC)=NN=C1CCCCC1', '(butan-2-ilideno)(ciclo-hexilideno)hidrazina'],
    ['c1ccccc1N=Nc1ccccc1', 'difenildiazeno'],
    ['c1ccccc1/N=N\\c1ccccc1', '(Z)-difenildiazeno'],
    ['C1(=CC=CC2=CC=CC=C12)N=NC1=CC2=CC=CC=C2C=C1', '(naftalen-1-il)(naftalen-2-il)diazeno'],
    ['c1ccncc1NN', '3-hidrazinilpiridina'],
    ['NNCC#N', 'hidrazinilacetonitrila'],
    ['N(N)CN', '1-hidrazinilmetanamina'],
    ['CC(C)=NNC1=C(C(=O)O)C=CC=C1', 'ácido 2-[(propan-2-ilideno)hidrazinil]benzoico'],
    ['OC(=O)C1CCC(CC1)=NNc1ccccc1', 'ácido 4-(fenilhidrazinilideno)ciclo-hexano-1-carboxílico'],
    ['OC(=O)CCNNC', 'ácido 3-(2-metilhidrazin-1-il)propanoico'],
    ['OC(=O)c1ccc(cc1)N=Nc1ccccc1', 'ácido 4-(fenildiazenil)benzoico'],
    ['CC(=NN)CC(=O)O', 'ácido 3-hidrazinilidenobutanoico']
  ])
    assertRoundTrip(smiles, name);
  for (const [english, name] of [
    ['1,1-dimethylhydrazine', '1,1-dimetilhidrazina'],
    ['(Z)-diphenyldiazene', '(Z)-difenildiazeno'],
    ['2-[(propan-2-ylidene)hydrazinyl]benzoic acid', 'ácido 2-[(propan-2-ilideno)hidrazinil]benzoico']
  ])
    assert.equal(nomenclature.nameMoleculeIUPAC(nomenclature.parseIUPACName(english)), name, english);
  // P-92.1.4: the same E/Z whichever ligand carries the directional bond.
  assertRoundTrip('F\\C(Cl)=C/Br', '(1E)-2-bromo-1-cloro-1-fluoroeteno');
  // P-73.1.2.1, P-73.7 (d): amidium and nitrilium cations; P-73.2.2.3: diazonium ions.
  for (const [smiles, name] of [
    ['C[N+](C(C1=CC=CC=C1)=O)(C)C', 'N,N,N-trimetilbenzamídio'],
    ['CC(=O)[NH3+]', 'acetamídio'],
    ['C1CCCCC1C(=O)[NH3+]', 'ciclo-hexanocarboxamídio'],
    ['C[N+](C(CC(=O)[N+](C)(C)C)=O)(C)C', 'N¹,N¹,N¹,N³,N³,N³-hexametilpropanobis(amídio)'],
    ['[NH3+]C1CC(CC1)CCC(=O)[NH3+]', '3-(3-azaniumilciclopentil)propanamídio'],
    ['C(C1=CC=CC=C1)#[NH+]', 'benzonitrílio'],
    ['C(CCC#[NH+])#[NH+]', 'butanobis(nitrílio)'],
    ['C1CCCCC1C#[NH+]', 'ciclo-hexanocarbonitrílio'],
    ['C[N+]#N', 'metanodiazônio'],
    ['O=C(C)C(C(C)=O)[N+]#N', '2,4-dioxopentano-3-diazônio'],
    ['C1(=CC=C(C=C1)[N+]#N)[N+]#N', 'benzeno-1,4-bis(diazônio)'],
    ['c1ccccc1[N+]#N.[Cl-]', 'cloreto de benzenodiazônio']
  ])
    assertRoundTrip(smiles, name);
  for (const [english, name] of [
    ['butanebis(nitrilium)', 'butanobis(nitrílio)'],
    ['N,N,N-trimethylbenzamidium', 'N,N,N-trimetilbenzamídio'],
    ['benzene-1,4-bis(diazonium)', 'benzeno-1,4-bis(diazônio)']
  ])
    assert.equal(nomenclature.nameMoleculeIUPAC(nomenclature.parseIUPACName(english)), name, english);
  // P-73.2.3.1: acylium cations, from the acyl group of the acid.
  for (const [smiles, name] of [
    ['[C+](C)=O', 'acetílio'],
    ['C1(CCCCC1)[C+]=O', 'ciclo-hexanocarbonílio'],
    ['NCC[C+]=O', '3-aminopropanoílio'],
    ['C[C+]=O.[Cl-]', 'cloreto de acetílio']
  ])
    assertRoundTrip(smiles, name);
  assert.equal(
    nomenclature.nameMoleculeIUPAC(nomenclature.parseIUPACName('cyclohexanecarbonylium')),
    'ciclo-hexanocarbonílio'
  );
  // P-73.7: the parent cation has the most cationic centers, then the senior element (N > P > S).
  for (const [smiles, name] of [
    ['C[S+](CCCCCC[P+](C)(C)C)C', '[6-(dimetilsulfaniumil)hexil]tri(metil)fosfânio'],
    ['C[S+](CCCCCC[N+](C)(C)C)C', '6-(dimetilsulfaniumil)-N,N,N-trimetilhexan-1-amínio']
  ])
    assertRoundTrip(smiles, name);
  // Not provided, refused: a ring cation outside the parent (P-73.6 ring prefix), two anions joined through the
  // cation (a multiplicative name), a cationic prefix on a cationic parent (P-73.7: the PIN is
  // 3-(3-azaniumylcyclopentyl)propanamidium), a hydrazinium (piperidin-1-aminium).
  for (const smiles of [
    'C[N+]1=CC=CC=C1[CH2-]',
    'C[N+](C)(CC(=O)[O-])CC(=O)[O-]',
    'N1([NH3+])CCCCC1.[Cl-]',
    // Two mononuclear centers of the senior element: a multiplicative name (P-73.5.1.1).
    'C[S+](C)CCCC[S+](C)C'
  ])
    assert.equal(nomenclature.nameMoleculeIUPAC(namingGraphFromSmiles(smiles)), null, smiles);
});
