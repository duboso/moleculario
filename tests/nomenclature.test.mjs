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
    ['CCCCCC(=O)NN', 'pentanohidrazida', 'pentanehydrazide'],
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
    ['ClC=Cc1ccccc1', '(2-cloroetenil)benzeno']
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
    ['C1CCC(CC1)c1ccccc1C1CCCCC1', '1,2-diciclo-hexilbenzeno'],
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
});

test('ring assemblies of two identical rings (P-28.2.1), as parents and as substituents', () => {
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
    ['C1CCCCC1c1ccc(cc1)-c1ccccc1', '4-ciclo-hexil-1,1′-bifenila'],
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
  // Three rings (terphenyl, P-28.3) are not provided yet.
  assert.equal(nomenclature.nameMoleculeIUPAC(namingGraphFromSmiles('c1ccc(cc1)-c1ccc(cc1)-c1ccccc1')), null);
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
  const cases = [
    // A ring heteroatom with the free valence on a ring parent.
    ['OC(=O)c1ccc(cc1)N1CCCCC1', 'ácido 4-(piperidin-1-il)benzoico'],
    ['C1CCN(CC1)c1ccccn1', '2-(piperidin-1-il)piridina'],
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
    'triciclo[5.5.1.0^3,11]tridecano',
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
