// Biblioteca interna de moléculas, usada pela busca do app e pelo retrato da nomenclatura. Guarda só
// o que a nomenclatura ainda não faz sozinha:
//   LIB           [nomes, SMILES, nome IUPAC]: estruturas que o app ainda não nomeia. O primeiro nome é o
//                 exibido; os demais (e os nomes em inglês) são sinônimos.
//   LIB_ALIASES   [sinônimos, nome IUPAC]: nomes alternativos (triviais, comerciais, em inglês) de
//                 estruturas que o app nomeia; a estrutura vem da leitura do nome IUPAC, que é o nome
//                 que o próprio app dá a ela. Um nome que o leitor já entende não entra aqui.
//   NAME_TO_IUPAC qualquer nome conhecido, normalizado → nome IUPAC.
// Quando a nomenclatura passar a nomear uma estrutura de LIB, ela sai de LIB e seus nomes alternativos
// passam para LIB_ALIASES (o teste library.test.mjs acusa isso).
import { norm } from './constants.js';

export const LIB = Object.freeze([
  [['ácido clorídrico', 'hcl', 'hydrochloric acid'], 'Cl', 'cloreto de hidrogênio'],
  [['ácido fosfórico', 'phosphoric acid'], 'OP(O)(O)=O', 'ácido fosfórico'],
  [['ácido nítrico', 'nitric acid'], 'O[N+](=O)[O-]', 'ácido nítrico'],
  [['ácido sulfúrico', 'sulfuric acid'], 'OS(=O)(=O)O', 'ácido sulfúrico'],
  [['bicarbonato', 'íon bicarbonato', 'bicarbonate'], 'O=C([O-])O', 'íon hidrogenocarbonato'],
  [['bicarbonato de sódio', 'sodium bicarbonate'], '[Na+].O=C([O-])O', 'hidrogenocarbonato de sódio'],
  [['brometo de potássio', 'potassium bromide'], '[K+].[Br-]', 'brometo de potássio'],
  [['carbonato', 'íon carbonato', 'carbonate'], 'O=C([O-])[O-]', 'íon carbonato'],
  [['carbonato de cálcio', 'calcium carbonate'], '[Ca+2].O=C([O-])[O-]', 'carbonato de cálcio'],
  [['cloreto de amônio', 'ammonium chloride'], '[NH4+].[Cl-]', 'cloreto de amônio'],
  [['cloreto de sódio', 'sal de cozinha', 'sodium chloride', 'nacl'], '[Na+].[Cl-]', 'cloreto de sódio'],
  [['dióxido de carbono', 'co2', 'carbon dioxide'], 'O=C=O', 'dióxido de carbono'],
  [['dióxido de enxofre', 'sulfur dioxide'], 'O=S=O', 'dióxido de enxofre'],
  [['dissulfeto de carbono', 'carbon disulfide'], 'S=C=S', 'dissulfeto de carbono'],
  [['íon amônio', 'amônio', 'ammonium'], '[NH4+]', 'íon amônio'],
  [['íon hidrônio', 'hidrônio', 'hydronium'], '[OH3+]', 'íon oxônio'],
  [['íon hidróxido', 'hidróxido', 'hydroxide'], '[OH-]', 'íon hidróxido'],
  [['nitrogênio', 'nitrogen', 'N2'], 'N#N', 'dinitrogênio'],
  [['oxigênio', 'oxygen', 'O2'], 'O=O', 'dioxigênio'],
  [['pentacloreto de fósforo', 'phosphorus pentachloride'], 'ClP(Cl)(Cl)(Cl)Cl', 'pentacloreto de fósforo'],
  [['peróxido de hidrogênio', 'água oxigenada', 'hydrogen peroxide'], 'OO', 'peróxido de hidrogênio'],
  [['trióxido de enxofre', 'sulfur trioxide'], 'O=S(=O)=O', 'trióxido de enxofre'],
  [['arginina', 'L-arginina', 'arginine', 'L-arginine'], 'N[C@@H](CCCNC(N)=N)C(=O)O'],
  [['ureia', 'urea'], 'NC(N)=O', 'ureia']
]);
export const LIB_ALIASES = Object.freeze([
  [['(S)-nicotina', 'nicotina', 'nicotine', '(S)-nicotine'], '3-[(2S)-1-metilpirrolidin-2-il]piridina'],
  [['1-butanol'], 'butan-1-ol'],
  [['1-buteno'], 'but-1-eno'],
  [['1-butino'], 'but-1-ino'],
  [['1-hexanol'], 'hexan-1-ol'],
  [['1-hexeno'], 'hex-1-eno'],
  [['1-hexino'], 'hex-1-ino'],
  [['1-pentanol'], 'pentan-1-ol'],
  [['1-penteno'], 'pent-1-eno'],
  [['1-propanol'], 'propan-1-ol'],
  [['1,3-butadieno'], 'buta-1,3-dieno'],
  [['1,3-propanodiol'], 'propano-1,3-diol'],
  [['1,4-butanodiol'], 'butano-1,4-diol'],
  [['2-butanol'], 'butan-2-ol'],
  [['2-butanona'], 'butan-2-ona'],
  [['2-buteno'], 'but-2-eno'],
  [['2-butino'], 'but-2-ino'],
  [['2-hexino'], 'hex-2-ino'],
  [['2-penteno'], 'pent-2-eno'],
  [['acetanilida', 'acetanilide'], 'N-fenilacetamida'],
  [['acetileno', 'acetylene'], 'etino'],
  [['acetofenona', 'acetophenone'], '1-feniletan-1-ona'],
  [['acetona', 'acetone'], 'propan-2-ona'],
  [['ácido adípico', 'adipic acid'], 'ácido hexanodioico'],
  [
    ['ácido aspártico', 'ácido L-aspártico', 'aspartic acid', 'L-aspartic acid'],
    'ácido (2S)-2-aminobutanodioico'
  ],
  [['ácido butírico', 'butyric acid'], 'ácido butanoico'],
  [['ácido cianídrico', 'hydrogen cyanide', 'HCN'], 'formonitrila'],
  [['ácido cítrico', 'citric acid'], 'ácido 2-hidroxipropano-1,2,3-tricarboxílico'],
  [
    ['ácido glutâmico', 'ácido L-glutâmico', 'glutamic acid', 'L-glutamic acid'],
    'ácido (2S)-2-aminopentanodioico'
  ],
  [['ácido lático', 'lactic acid'], 'ácido 2-hidroxipropanoico'],
  [['ácido málico', 'malic acid'], 'ácido 2-hidroxibutanodioico'],
  [['ácido malônico', 'malonic acid'], 'ácido propanodioico'],
  [['ácido pirúvico', 'pyruvic acid'], 'ácido 2-oxopropanoico'],
  [['ácido propiônico', 'propionic acid'], 'ácido propanoico'],
  [['ácido salicílico', 'salicylic acid'], 'ácido 2-hidroxibenzoico'],
  [['ácido succínico', 'succinic acid'], 'ácido butanodioico'],
  [['adamantano', 'adamantane'], 'triciclo[3.3.1.1^3,7]decano'],
  [['adenina', 'adenine'], '9H-purin-6-amina'],
  [['água', 'water', 'h2o'], 'oxidano'],
  [['alanina', 'L-alanina', 'alanine', 'L-alanine'], 'ácido (2S)-2-aminopropanoico'],
  [['álcool benzílico', 'benzyl alcohol'], 'fenilmetanol'],
  [['amônia', 'ammonia'], 'azano'],
  [['anisol', 'anisole'], 'metoxibenzeno'],
  [['asparagina', 'L-asparagina', 'asparagine', 'L-asparagine'], 'ácido (2S)-2,4-diamino-4-oxobutanoico'],
  [['aspirina', 'ácido acetilsalicílico', 'aspirin'], 'ácido 2-(acetiloxi)benzoico'],
  [['cafeína', 'caffeine'], '1,3,7-trimetil-3,7-di-hidro-1H-purina-2,6-diona'],
  [['catecol', 'pirocatecol', 'catechol'], 'benzeno-1,2-diol'],
  [['cianeto de metila'], 'acetonitrila'],
  [['cisteína', 'L-cisteína', 'cysteine', 'L-cysteine'], 'ácido (2R)-2-amino-3-sulfanilpropanoico'],
  [['citosina', 'cytosine'], '4-aminopirimidin-2(1H)-ona'],
  [['cloreto de benzila', 'benzyl chloride'], '(clorometil)benzeno'],
  [['cloreto de vinila', 'vinyl chloride'], 'cloroeteno'],
  [['clorofórmio', 'chloroform'], 'triclorometano'],
  [['cumeno', 'isopropilbenzeno', 'cumene'], '(propan-2-il)benzeno'],
  [['dietilamina', 'diethylamine'], 'N-etiletanamina'],
  [['dimethoxyethane', 'glyme'], '1,2-dimetoxietano'],
  [['dimetilamina', 'dimethylamine'], 'N-metilmetanamina'],
  [['dioxane', '1,4-dioxane'], '1,4-dioxano'],
  [['dmso', 'dimetilsulfóxido'], '(metanossulfinil)metano'],
  [['dopamina', 'dopamine'], '4-(2-aminoetil)benzeno-1,2-diol'],
  [['estireno', 'vinilbenzeno', 'styrene'], 'etenilbenzeno'],
  [['éter dietílico', 'diethyl ether'], 'etoxietano'],
  [['éter dimetílico', 'dimethyl ether'], 'metoximetano'],
  [['éter metil-etílico', 'ethyl methyl ether'], 'metoxietano'],
  [['etilamina', 'ethylamine'], 'etanamina'],
  [['etileno', 'ethylene'], 'eteno'],
  [['etilenoglicol', 'ethylene glycol'], 'etano-1,2-diol'],
  [['fenilacetileno', 'phenylacetylene'], 'etinilbenzeno'],
  [
    ['fenilalanina', 'L-fenilalanina', 'phenylalanine', 'L-phenylalanine'],
    'ácido (2S)-2-amino-3-fenilpropanoico'
  ],
  [['formiato de etila'], 'formato de etila'],
  [['formiato de metila'], 'formato de metila'],
  [['furan'], 'furano'],
  [['glicerol', 'glicerina', 'glycerol'], 'propano-1,2,3-triol'],
  [['glicina', 'glycine'], 'ácido aminoacético'],
  [['glicose', 'D-glicose', 'glucose', 'D-glucose'], '(3R,4S,5S,6R)-6-(hidroximetil)oxano-2,3,4,5-tetrol'],
  [['glutamina', 'L-glutamina', 'glutamine', 'L-glutamine'], 'ácido (2S)-2,5-diamino-5-oxopentanoico'],
  [['guanina', 'guanine'], '2-amino-1H-purin-6(9H)-ona'],
  [['hidroquinona', 'hydroquinone'], 'benzeno-1,4-diol'],
  [
    ['histidina', 'L-histidina', 'histidine', 'L-histidine'],
    'ácido (2S)-2-amino-3-(1H-imidazol-5-il)propanoico'
  ],
  [['ibuprofeno', 'ibuprofen'], 'ácido 2-[4-(2-metilpropil)fenil]propanoico'],
  [['imidazole'], '1H-imidazol'],
  [['indole'], '1H-indol'],
  [['isobutano', 'isobutane'], '2-metilpropano'],
  [['isoleucina', 'L-isoleucina', 'isoleucine', 'L-isoleucine'], 'ácido (2S,3S)-2-amino-3-metilpentanoico'],
  [['isopentano', 'isopentane'], '2-metilbutano'],
  [['isopreno', 'isoprene'], '2-metilbuta-1,3-dieno'],
  [['isopropanol', '2-propanol'], 'propan-2-ol'],
  [['leucina', 'L-leucina', 'leucine', 'L-leucine'], 'ácido (2S)-2-amino-4-metilpentanoico'],
  [['lisina', 'L-lisina', 'lysine', 'L-lysine'], 'ácido (2S)-2,6-diaminohexanoico'],
  [['m-cresol'], '3-metilfenol'],
  [['m-xileno', 'm-xylene'], '1,3-dimetilbenzeno'],
  [['metilamina', 'methylamine'], 'metanamina'],
  [
    ['metionina', 'L-metionina', 'methionine', 'L-methionine'],
    'ácido (2S)-2-amino-4-(metilsulfanil)butanoico'
  ],
  [['naphthalene'], 'naftaleno'],
  [['neopentano', 'neopentane'], '2,2-dimetilpropano'],
  [['o-cresol'], '2-metilfenol'],
  [['o-xileno', 'o-xylene'], '1,2-dimetilbenzeno'],
  [['p-cresol'], '4-metilfenol'],
  [['p-xileno', 'p-xylene'], '1,4-dimetilbenzeno'],
  [['paracetamol', 'acetaminophen'], 'N-(4-hidroxifenil)acetamida'],
  [['prolina', 'L-prolina', 'proline', 'L-proline'], 'ácido (2S)-pirrolidina-2-carboxílico'],
  [['propadieno', 'aleno', 'allene'], 'propa-1,2-dieno'],
  [['propileno'], 'propeno'],
  [['propilenoglicol', '1,2-propanodiol', 'propylene glycol'], 'propano-1,2-diol'],
  [['propionato de metila'], 'propanoato de metila'],
  [['propionitrila', 'propionitrile'], 'propanonitrila'],
  [['pyridine'], 'piridina'],
  [['pyrimidine'], 'pirimidina'],
  [['pyrrole'], '1H-pirrol'],
  [['resorcinol'], 'benzeno-1,3-diol'],
  [['salicilato de metila', 'methyl salicylate'], '2-hidroxibenzoato de metila'],
  [['serina', 'L-serina', 'serine', 'L-serine'], 'ácido (2S)-2-amino-3-hidroxipropanoico'],
  [['sulfeto de hidrogênio', 'hydrogen sulfide'], 'sulfano'],
  [['terc-butanol', 'tert-butanol', '2-metil-2-propanol'], '2-metilpropan-2-ol'],
  [['tetracloreto de carbono'], 'tetraclorometano'],
  [['tetrahidrofurano', 'thf'], 'oxolano'],
  [['thiophene'], 'tiofeno'],
  [['timina', 'thymine'], '5-metilpirimidina-2,4(1H,3H)-diona'],
  [['tirosina', 'L-tirosina', 'tyrosine', 'L-tyrosine'], 'ácido (2S)-2-amino-3-(4-hidroxifenil)propanoico'],
  [['tolueno', 'toluene'], 'metilbenzeno'],
  [['treonina', 'L-treonina', 'threonine', 'L-threonine'], 'ácido (2S,3R)-2-amino-3-hidroxibutanoico'],
  [['trietilamina', 'triethylamine'], 'N,N-dietiletanamina'],
  [['trimetilamina', 'trimethylamine'], 'N,N-dimetilmetanamina'],
  [
    ['triptofano', 'L-triptofano', 'tryptophan', 'L-tryptophan'],
    'ácido (2S)-2-amino-3-(1H-indol-3-il)propanoico'
  ],
  [['uracila', 'uracil'], 'pirimidina-2,4(1H,3H)-diona'],
  [['valina', 'L-valina', 'valine', 'L-valine'], 'ácido (2S)-2-amino-3-metilbutanoico'],
  [['vanilina', 'vanillin'], '4-hidroxi-3-metoxibenzaldeído'],
  [
    [
      'β-D-2-desoxirribofuranose',
      'desoxirribose',
      '2-desoxirribose',
      'deoxyribose',
      '2-deoxyribose',
      'beta-D-2-deoxyribose'
    ],
    '(2R,4S,5R)-5-(hidroximetil)oxolano-2,4-diol'
  ],
  [
    ['β-D-fructopiranose', 'frutose', 'D-frutose', 'fructose', 'D-fructose', 'beta-D-fructopyranose'],
    '(2R,3S,4R,5R)-2-(hidroximetil)oxano-2,3,4,5-tetrol'
  ],
  [
    ['β-D-ribofuranose', 'ribose', 'D-ribose', 'beta-D-ribose'],
    '(2R,3R,4S,5R)-5-(hidroximetil)oxolano-2,3,4-triol'
  ]
]);
// Nome IUPAC normalizado → nome comum (o primeiro da entrada), para mostrar o nome comum também quando a
// estrutura foi desenhada ou buscada pelo nome IUPAC.
export const IUPAC_TO_NAME = Object.freeze(
  Object.fromEntries(
    [
      ...LIB.flatMap(([names, , iupac]) => (iupac ? [[norm(iupac), names[0]]] : [])),
      ...LIB_ALIASES.map(([aliases, iupac]) => [norm(iupac), aliases[0]])
    ]
      .filter(([key, name]) => key !== norm(name))
      .reverse()
  )
);
export const NAME_TO_IUPAC = Object.freeze(
  Object.fromEntries([
    ...LIB.flatMap(([names, , iupac]) => (iupac ? names.map(name => [norm(name), iupac]) : [])),
    ...LIB_ALIASES.flatMap(([aliases, iupac]) => aliases.map(alias => [norm(alias), iupac]))
  ])
);
