/* The atoms of the substituent groups that have no name of their own to be read from: the simple prefixes
   (hidroxi, nitro, isocianato), the links of the compound ones (oxi, sulfanil) and the alkanesulfinyl and
   alkanesulfonyl groups. The reader (prefixes.js) recognizes a prefix by these tables, and graph-builder.js builds
   it from them. */
import { IMIDIC_PREFIXES, HALOGENYL_GROUPS, CARBAMOYL_NAMES, CHALCOGEN_ACID_PREFIXES } from './name-tree.js';
import { REPLACEMENT_CHALCOGENS } from './suffixes.js';
import { IUPAC_STEMS } from './lexicon.js';
/* The tables have the groups of a longer chain with the free valence on an end only: they would grow with the
   square of the length. */
export const LONGEST_CHAIN_WITH_ANY_ATTACHMENT = 40;
/* P-65.1.3.1.2, P-65.1.3.2.2, P-65.1.3.3.2, P-66.4.2.3, P-66.4.3.4: the groups -C(=N…)-X of imidic and
   hydrazonic acids and of their amides and hydrazides, by the names that name-tree.js gives to each X and nitrogen group. */
const IMIDIC_PREFIX_STRUCTURES = Object.freeze(
  Object.fromEntries(
    Object.entries(IMIDIC_PREFIXES).map(([key, name]) => {
      const [single, double] = key.split('=');
      return [
        name,
        [
          ['C', -1, 1],
          [single[0], 0, 1],
          ...(single.length > 1 ? [[single[1], 1, 1]] : []),
          ['N', 0, 2],
          ...(double.length > 1 ? [[double[1], single.length + 1, 1]] : [])
        ]
      ];
    })
  )
);
/* The atoms each simple prefix stands for, attached at the parent atom, in the format of
   IUPAC_SUFFIX_STRUCTURES ([element, attached to, bond order, charge]). */
export const IUPAC_SIMPLE_PREFIX_STRUCTURES = Object.freeze({
  fluoro: [['F', -1, 1]],
  cloro: [['Cl', -1, 1]],
  bromo: [['Br', -1, 1]],
  iodo: [['I', -1, 1]],
  hidroxi: [['O', -1, 1]],
  oxo: [['O', -1, 2]],
  hidroperoxi: [
    ['O', -1, 1],
    ['O', 0, 1]
  ],
  amino: [['N', -1, 1]],
  imino: [['N', -1, 2]],
  ciano: [
    ['C', -1, 1],
    ['N', 0, 3]
  ],
  nitro: [
    ['N', -1, 1, 1],
    ['O', 0, 2],
    ['O', 0, 1, -1]
  ],
  // P-72.6.1, P-72.6.2: anionic groups.
  oxido: [['O', -1, 1, -1]],
  sulfido: [['S', -1, 1, -1]],
  carboxilato: [
    ['C', -1, 1],
    ['O', 0, 2],
    ['O', 0, 1, -1]
  ],
  sulfonato: [
    ['S', -1, 1],
    ['O', 0, 2],
    ['O', 0, 2],
    ['O', 0, 1, -1]
  ],
  sulfinato: [
    ['S', -1, 1],
    ['O', 0, 2],
    ['O', 0, 1, -1]
  ],
  fosfonato: [
    ['P', -1, 1],
    ['O', 0, 2],
    ['O', 0, 1, -1],
    ['O', 0, 1, -1]
  ],
  arsonato: [
    ['As', -1, 1],
    ['O', 0, 2],
    ['O', 0, 1, -1],
    ['O', 0, 1, -1]
  ],
  sulfanil: [['S', -1, 1]],
  // P-63.1.5, P-63.2.5: -SeH and -TeH.
  selanil: [['Se', -1, 1]],
  telanil: [['Te', -1, 1]],
  // P-63.3.1: -SSH, -SeSeH, -TeTeH.
  ...Object.fromEntries(
    [
      ['S', 'disulfanil'],
      ['Se', 'diselanil'],
      ['Te', 'ditelanil']
    ].map(([element, name]) => [
      name,
      [
        [element, -1, 1],
        [element, 0, 1]
      ]
    ])
  ),
  // P-61.4, P-61.5: -N=N⁺=N⁻ and -N=O.
  azido: [
    ['N', -1, 1],
    ['N', 0, 2, 1],
    ['N', 1, 2, -1]
  ],
  // P-61.4: diazometano, H2C=N⁺=N⁻.
  diazo: [
    ['N', -1, 2, 1],
    ['N', 0, 2, -1]
  ],
  nitroso: [
    ['N', -1, 1],
    ['O', 0, 2]
  ],
  // P-67.1.6: the aci-nitro group, =N⁺(OH)-O⁻.
  'hidroxi(oxo)-λ⁵-azanilideno': [
    ['N', -1, 2, 1],
    ['O', 0, 1, -1],
    ['O', 0, 1]
  ],
  // P-61.9: -N⁺≡C⁻.
  isociano: [
    ['N', -1, 1, 1],
    ['C', 0, 3, -1]
  ],
  // P-61.8: -N=C=O, -N=C=S, -N=C=Se.
  ...Object.fromEntries(
    [
      ['isocianato', 'O'],
      ['isotiocianato', 'S'],
      ['isoselenocianato', 'Se']
    ].map(([name, element]) => [
      name,
      [
        ['N', -1, 1],
        ['C', 0, 2],
        [element, 1, 2]
      ]
    ])
  ),
  // P-65.2.2: -O-C≡N, -S-C≡N, -Se-C≡N.
  ...Object.fromEntries(
    [
      ['cianato', 'O'],
      ['tiocianato', 'S'],
      ['selenocianato', 'Se'],
      ['telurocianato', 'Te']
    ].map(([name, element]) => [
      name,
      [
        [element, -1, 1],
        ['C', 0, 1],
        ['N', 1, 3]
      ]
    ])
  ),
  ...Object.fromEntries(
    Object.entries(CHALCOGEN_ACID_PREFIXES).flatMap(([element, names]) =>
      Object.entries(names).map(([oxo, name]) => [
        name,
        [[element, -1, 1], ...Array.from({ length: +oxo }, () => ['O', 0, 2]), ['O', 0, 1]]
      ])
    )
  ),
  carbamimidoil: [
    ['C', -1, 1],
    ['N', 0, 1],
    ['N', 0, 2]
  ],
  ...IMIDIC_PREFIX_STRUCTURES,
  sulfamoil: [
    ['S', -1, 1],
    ['N', 0, 1],
    ['O', 0, 2],
    ['O', 0, 2]
  ],
  fosfono: [
    ['P', -1, 1],
    ['O', 0, 2],
    ['O', 0, 1],
    ['O', 0, 1]
  ],
  ...Object.fromEntries(
    Object.entries(HALOGENYL_GROUPS).map(([name, [halogen, oxygens]]) => [
      name,
      [[halogen, -1, 1], ...Array.from({ length: oxygens }, () => ['O', 0, 2])]
    ])
  ),
  arsono: [
    ['As', -1, 1],
    ['O', 0, 2],
    ['O', 0, 1],
    ['O', 0, 1]
  ],
  estibono: [
    ['Sb', -1, 1],
    ['O', 0, 2],
    ['O', 0, 1],
    ['O', 0, 1]
  ],
  // P-67.1.4.2, P-68.1.4.2: -B(OH)2.
  borono: [
    ['B', -1, 1],
    ['O', 0, 1],
    ['O', 0, 1]
  ],
  // P-65.1.7.2, P-66.1.1.4.1.2: -CO-COOH and -CO-CO-NH2.
  oxalo: [
    ['C', -1, 1],
    ['O', 0, 2],
    ['C', 0, 1],
    ['O', 2, 2],
    ['O', 2, 1]
  ],
  oxamoil: [
    ['C', -1, 1],
    ['O', 0, 2],
    ['C', 0, 1],
    ['O', 2, 2],
    ['N', 2, 1]
  ],
  // P-65.1.2.3, P-66.1.1.4.3, P-65.5.3: -COOH, -CO-NH2 and -CO-X on a parent they cannot
  // be the suffix of.
  carboxi: [
    ['C', -1, 1],
    ['O', 0, 2],
    ['O', 0, 1]
  ],
  carbamoil: [
    ['C', -1, 1],
    ['O', 0, 2],
    ['N', 0, 1]
  ],
  // P-66.1.4.4, P-64.6.1: carbamothioyl; sulfanylidene, =S.
  ...Object.fromEntries(
    Object.entries(REPLACEMENT_CHALCOGENS).flatMap(([element, { ylidene }]) => [
      [ylidene, [[element, -1, 2]]],
      [
        CARBAMOYL_NAMES[element],
        [
          ['C', -1, 1],
          [element, 0, 2],
          ['N', 0, 1]
        ]
      ]
    ])
  ),
  // P-65.2.1.6: -CS-SH.
  ditiocarboxi: [
    ['C', -1, 1],
    ['S', 0, 2],
    ['S', 0, 1]
  ],
  // P-66.3.2.1: -CO-NH-NH2, from hydrazinecarboxylic acid.
  hidrazinacarbonil: [
    ['C', -1, 1],
    ['O', 0, 2],
    ['N', 0, 1],
    ['N', 2, 1]
  ],
  ...Object.fromEntries(
    [
      ['fluor', 'F'],
      ['clor', 'Cl'],
      ['brom', 'Br'],
      ['iod', 'I']
    ].map(([stem, element]) => [
      'carbono' + stem + 'idoil',
      [
        ['C', -1, 1],
        ['O', 0, 2],
        [element, 0, 1]
      ]
    ])
  ),
  carbonoperoxoil: [
    ['C', -1, 1],
    ['O', 0, 2],
    ['O', 0, 1],
    ['O', 2, 1]
  ]
});
/* P-65.3.2.3: the alkanesulfinyl and alkanesulfonyl groups, from the sulfinic and sulfonic acids: the chain,
   the locant of its bond to the sulfur atom and the number of oxygen atoms on it. */
export const IUPAC_SULFUR_ACYL_SUBSTITUENTS = Object.freeze(
  Object.fromEntries(
    Object.entries(IUPAC_STEMS).flatMap(([lengthText, stem]) => {
      const length = +lengthText,
        attachments = length > LONGEST_CHAIN_WITH_ANY_ATTACHMENT ? 1 : Math.ceil(length / 2);
      return Array.from({ length: attachments }, (_, k) => k + 1).flatMap(attachment =>
        [
          [1, 'sulfinil'],
          [2, 'sulfonil']
        ].map(([oxoCount, ending]) => [
          stem + 'ano' + (attachment === 1 ? '' : `-${attachment}-`) + ending,
          { length, attachment, oxoCount }
        ])
      );
    })
  )
);
/* The linking atoms of a chalcogenyl prefix (P-63.2.2, P-63.4.2.2, P-63.6, P-68.3): the group is
   attached to the entry `groupAt`; the bond from the parent has order `order`. */
export const IUPAC_CHALCOGENYL_LINKS = Object.freeze({
  oxi: { atoms: [['O', -1, 1]], groupAt: 0 },
  peroxi: {
    atoms: [
      ['O', -1, 1],
      ['O', 0, 1]
    ],
    groupAt: 1
  },
  // P-63.3.1: metildissulfanil.
  ...Object.fromEntries(
    [
      ['S', 'disulfanil'],
      ['Se', 'diselanil'],
      ['Te', 'ditelanil']
    ].map(([element, name]) => [
      name,
      {
        atoms: [
          [element, -1, 1],
          [element, 0, 1]
        ],
        groupAt: 1
      }
    ])
  ),
  sulfanil: { atoms: [['S', -1, 1]], groupAt: 0 },
  selanil: { atoms: [['Se', -1, 1]], groupAt: 0 },
  telanil: { atoms: [['Te', -1, 1]], groupAt: 0 },
  sulfinil: {
    atoms: [
      ['S', -1, 1],
      ['O', 0, 2]
    ],
    groupAt: 0
  },
  sulfonil: {
    atoms: [
      ['S', -1, 1],
      ['O', 0, 2],
      ['O', 0, 2]
    ],
    groupAt: 0
  },
  imino: { atoms: [['N', -1, 2]], groupAt: 0 }
});
