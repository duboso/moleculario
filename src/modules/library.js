// Biblioteca interna de moléculas, usada pela busca do app:
//   LIB           [nomes, SMILES, nome IUPAC, só para busca]: estruturas que a nomenclatura não nomeia.
//   LIB_ALIASES   [nomes, nome IUPAC, só para busca]: nomes comuns de estruturas que o app nomeia; a
//                 estrutura vem da leitura do nome IUPAC, que é o nome que o próprio app dá a ela.
//   NAME_TO_IUPAC qualquer nome conhecido, normalizado → nome IUPAC.
// O app só mostra nomes em português: os de `nomes`, o primeiro como nome comum da molécula. Em "só para
// busca" ficam os nomes em inglês, as fórmulas e os nomes em português que o Red Book não aceita (óxido nitroso,
// tabela IX) ou de outra grafia (ácido arsenioso), que servem para reconhecer o que foi digitado e nunca
// aparecem na tela; um que o leitor já entende não entra.
import { norm } from './constants.js';

export const LIB = Object.freeze([
  [['ácido clorídrico'], 'Cl', 'cloreto de hidrogênio', ['hcl', 'hydrochloric acid']],
  [['cloreto de berílio'], 'Cl[Be]Cl', 'dicloreto de berílio'],
  [['difluoreto de xenônio'], 'F[Xe]F', 'difluoreto de xenônio'],
  [['dióxido de carbono'], 'O=C=O', 'dióxido de carbono', ['co2']],
  [['dióxido de enxofre'], 'O=S=O', 'dióxido de enxofre'],
  [['dissulfeto de carbono'], 'S=C=S', 'dissulfeto de carbono', ['carbon disulfide']],
  [['hexafluoreto de xenônio'], 'F[Xe](F)(F)(F)(F)F', 'hexafluoreto de xenônio'],
  [['nitrogênio'], 'N#N', 'dinitrogênio', ['nitrogen', 'N2']],
  [
    ['monóxido de nitrogênio'],
    '[N]=O',
    'monóxido de nitrogênio',
    ['óxido nítrico', 'óxido de nitrogênio', 'nitric oxide']
  ],
  // Red Book, tabela IX: dioxygen chloride.
  [['dióxido de cloro'], 'O=[Cl]=O', 'cloreto de dioxigênio', ['chlorine dioxide', 'dioxygen chloride']],
  [['dióxido de nitrogênio'], '[O-][N+]=O', 'dióxido de nitrogênio', ['nitrogen dioxide']],
  [['oxigênio'], 'O=O', 'dioxigênio', ['oxygen', 'O2']],
  [['peróxido de hidrogênio', 'água oxigenada'], 'OO', 'peróxido de hidrogênio', ['hydrogen peroxide']],
  [['tetrafluoreto de xenônio'], 'F[Xe](F)(F)F', 'tetrafluoreto de xenônio'],
  [['trióxido de enxofre'], 'O=S(=O)=O', 'trióxido de enxofre'],
  [['ácido fluorídrico'], 'F', 'fluoreto de hidrogênio', ['hf', 'hydrofluoric acid']],
  [['ácido bromídrico'], 'Br', 'brometo de hidrogênio', ['hbr', 'hydrobromic acid']],
  [['ácido iodídrico'], 'I', 'iodeto de hidrogênio', ['hydroiodic acid']],
  // Red Book, tabela IX: hydrogen azide e hydrogen trinitride(1−), lido com o sinal de menos ou com o hífen; os nomes de
  // ácido não estão nele. As duas formas de ressonância, como no óxido de dinitrogênio.
  [
    ['azida de hidrogênio'],
    'N=[N+]=[N-]',
    'azida de hidrogênio',
    [
      ...['ácido hidrazoico', 'ácido azotídrico', 'hydrogen azide', 'hydrazoic acid'],
      ...['trinitreto(1−) de hidrogênio', 'trinitreto(1-) de hidrogênio', 'trinitreto de hidrogênio'],
      ...['hydrogen trinitride(1−)', 'hydrogen trinitride(1-)']
    ]
  ],
  [['azida de hidrogênio'], '[NH-][N+]#N', 'azida de hidrogênio'],
  [['ácido isociânico'], 'N=C=O', 'ácido isociânico', ['isocyanic acid']],
  // Red Book, tabela IR-8.2.
  [['ácido isotiociânico'], 'N=C=S', 'ácido isotiociânico', ['isothiocyanic acid']],
  [['bromo'], 'BrBr', 'dibromo', ['bromine', 'Br2']],
  [['cloreto de alumínio'], 'Cl[Al](Cl)Cl', 'tricloreto de alumínio'],
  [['cloro'], 'ClCl', 'dicloro', ['chlorine', 'Cl2']],
  [['dióxido de silício'], 'O=[Si]=O', 'dióxido de silício'],
  [['enxofre'], 'S1SSSSSSS1', 'ciclo-octaenxofre', ['sulfur', 'S8']],
  [['flúor'], 'FF', 'difluor', ['fluorine', 'F2']],
  [['fluoreto de berílio'], 'F[Be]F', 'difluoreto de berílio'],
  [['fósforo branco'], 'P12P3P1P23', 'tetrafósforo', ['white phosphorus', 'P4']],
  [['hidrogênio'], '[H][H]', 'di-hidrogênio', ['hydrogen', 'H2']],
  [['iodo'], 'II', 'di-iodo', ['iodine', 'I2']],
  [['monocloreto de iodo'], 'ClI', 'monocloreto de iodo', ['iodine monochloride']],
  [['monofluoreto de cloro'], 'FCl', 'monofluoreto de cloro'],
  [['monóxido de carbono'], '[C-]#[O+]', 'monóxido de carbono', ['carbon monoxide']],
  [['monóxido de dicloro'], 'ClOCl', 'monóxido de dicloro'],
  [['óxido de dinitrogênio'], 'N#[N+][O-]', 'óxido de dinitrogênio'],
  [
    ['óxido de dinitrogênio'],
    '[N-]=[N+]=O',
    'óxido de dinitrogênio',
    ['óxido nitroso', 'monóxido de dinitrogênio', 'nitrous oxide', 'N2O']
  ],
  [['ozônio'], '[O-][O+]=O', 'trioxigênio', ['ozone', 'O3']],
  [
    ['pentaóxido de dinitrogênio'],
    'O=[N+]([O-])O[N+]([O-])=O',
    'pentaóxido de dinitrogênio',
    ['pentóxido de dinitrogênio', 'N2O5']
  ],
  [['sulfeto de carbonila'], 'O=C=S', 'sulfeto de carbonila', ['carbonyl sulfide']],
  [
    ['tetraóxido de dinitrogênio'],
    'O=[N+]([O-])[N+]([O-])=O',
    'tetraóxido de dinitrogênio',
    ['tetróxido de dinitrogênio', 'N2O4']
  ],
  [['difluoreto de oxigênio'], 'FOF', 'difluoreto de oxigênio'],
  [['dicloreto de enxofre'], 'ClSCl', 'dicloreto de enxofre'],
  [
    ['α-ciclodextrina', 'alfa-ciclodextrina'],
    'C([C@@H]1[C@@H]2[C@@H]([C@H]([C@H](O1)O[C@@H]3[C@H](O[C@@H]([C@@H]([C@H]3O)O)O[C@@H]4[C@H](O[C@@H]([C@@H]([C@H]4O)O)O[C@@H]5[C@H](O[C@@H]([C@@H]([C@H]5O)O)O[C@@H]6[C@H](O[C@@H]([C@@H]([C@H]6O)O)O[C@@H]7[C@H](O[C@H](O2)[C@@H]([C@H]7O)O)CO)CO)CO)CO)CO)O)O)O',
    'ciclomalto-hexaose',
    [
      'ciclodextrina',
      'ciclomaltohexaose',
      'cyclodextrin',
      'alpha-cyclodextrin',
      'α-cyclodextrin',
      'cyclomaltohexaose'
    ]
  ]
]);
export const LIB_ALIASES = Object.freeze([
  [['oxônio', 'íon oxônio'], 'oxidânio', ['hidrônio', 'íon hidrônio', 'hydronium']],
  [['ácido arsênico'], 'ácido arsórico', ['arsenic acid']],
  [['ácido arsenoso'], 'ácido arsoroso', ['ácido arsenioso', 'arsenous acid']],
  [['ácido ftálico'], 'ácido benzeno-1,2-dicarboxílico'],
  [['ácido glutárico'], 'ácido pentanodioico'],
  [['ácido maleico'], 'ácido (2Z)-but-2-enodioico'],
  [['anidrido ftálico'], '2-benzofurano-1,3-diona'],
  [['anidrido glutárico'], 'oxano-2,6-diona'],
  [['anidrido maleico'], 'furano-2,5-diona'],
  [['anidrido succínico'], 'oxolano-2,5-diona'],
  [['dicloreto de etileno'], '1,2-dicloroetano'],
  [['bicarbonato', 'íon bicarbonato'], 'hidrogenocarbonato', ['bicarbonate']],
  [['bicarbonato de sódio'], 'hidrogenocarbonato de sódio'],
  [['biureto'], 'diamida 2-imidodicarbônica', ['biuret']],
  [['brometo de cianogênio'], 'brometo carbononitrídico'],
  [['cloreto de cianogênio'], 'cloreto carbononitrídico'],
  [['N-nitrosodimetilamina', 'NDMA'], 'amida dimetilnitrosa', ['N-nitrosodimethylamine']],
  [['amônio', 'íon amônio'], 'azânio'],
  [['íon carbonato'], 'carbonato'],
  [['íon hidróxido'], 'hidróxido'],
  [['sal de cozinha'], 'cloreto de sódio', ['nacl']],
  [
    ['arginina', 'L-arginina'],
    'ácido (2S)-2-amino-5-(carbamimidoilamino)pentanoico',
    ['arginine', 'L-arginine']
  ],
  [['(S)-nicotina', 'nicotina'], '3-[(2S)-1-metilpirrolidin-2-il]piridina', ['nicotine', '(S)-nicotine']],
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
  [['acetanilida'], 'N-fenilacetamida', ['acetanilide']],
  [['acetofenona'], '1-feniletan-1-ona', ['acetophenone']],
  [['acetona'], 'propan-2-ona', ['acetone']],
  [['ácido adípico'], 'ácido hexanodioico'],
  [
    ['ácido aspártico', 'ácido L-aspártico'],
    'ácido (2S)-2-aminobutanodioico',
    ['aspartic acid', 'L-aspartic acid']
  ],
  [['ácido butírico'], 'ácido butanoico'],
  [['ácido cianídrico'], 'formonitrila', ['hydrogen cyanide', 'HCN']],
  [['ácido cítrico'], 'ácido 2-hidroxipropano-1,2,3-tricarboxílico'],
  [
    ['ácido glutâmico', 'ácido L-glutâmico'],
    'ácido (2S)-2-aminopentanodioico',
    ['glutamic acid', 'L-glutamic acid']
  ],
  [['ácido lático'], 'ácido 2-hidroxipropanoico'],
  [['ácido málico'], 'ácido hidroxibutanodioico'],
  [['ácido malônico'], 'ácido propanodioico'],
  [['ácido pirúvico'], 'ácido 2-oxopropanoico'],
  [['ácido propiônico'], 'ácido propanoico'],
  [['ácido salicílico'], 'ácido 2-hidroxibenzoico'],
  [['ácido sulfídrico'], 'sulfeto de hidrogênio', ['hydrosulfuric acid']],
  [['ácido succínico'], 'ácido butanodioico'],
  [['adenina'], '9H-purin-6-amina', ['adenine']],
  [['tetrafenilborato de sódio'], 'tetrafenilboranueto de sódio', ['sodium tetraphenylborate']],
  [[], 'água', ['h2o']],
  [['alanina', 'L-alanina'], 'ácido (2S)-2-aminopropanoico', ['alanine', 'L-alanine']],
  [['álcool benzílico'], 'fenilmetanol'],
  [['asparagina', 'L-asparagina'], 'ácido (2S)-2,4-diamino-4-oxobutanoico', ['asparagine', 'L-asparagine']],
  [['aspirina', 'ácido acetilsalicílico'], 'ácido 2-(acetiloxi)benzoico', ['aspirin']],
  [['cafeína'], '1,3,7-trimetil-3,7-di-hidro-1H-purina-2,6-diona', ['caffeine']],
  [['catecol', 'pirocatecol'], 'benzeno-1,2-diol', ['catechol']],
  [['cianeto de metila'], 'acetonitrila'],
  [['cisteína', 'L-cisteína'], 'ácido (2R)-2-amino-3-sulfanilpropanoico', ['cysteine', 'L-cysteine']],
  [['citosina'], '4-aminopirimidin-2(1H)-ona', ['cytosine']],
  [['α-clorotolueno'], '(clorometil)benzeno'],
  [['cloreto de vinila'], 'cloroeteno'],
  [['clorofórmio'], 'triclorometano', ['chloroform']],
  [['cumeno', 'isopropilbenzeno'], '(propan-2-il)benzeno', ['cumene']],
  [['dietilamina'], 'N-etiletanamina'],
  [[], '1,2-dimetoxietano', ['dimethoxyethane', 'glyme']],
  [['dimetilamina'], 'N-metilmetanamina'],
  [['dioxano'], '1,4-dioxano', ['dioxane']],
  [['dmso', 'dimetilsulfóxido'], '(metanossulfinil)metano'],
  [['dopamina'], '4-(2-aminoetil)benzeno-1,2-diol', ['dopamine']],
  [
    ['EDTA', 'ácido etilenodiaminotetracético'],
    'ácido 2,2′,2′′,2′′′-(etano-1,2-di-ildinitrilo)tetra-acético',
    ['ethylenediaminetetraacetic acid', 'edetic acid']
  ],
  // Configuração conferida no PubChem (CID 5284549).
  [
    ['dorzolamida'],
    '(4S,6S)-4-(etilamino)-6-metil-7,7-dioxo-4,5,6,7-tetra-hidro-7λ⁶-tieno[2,3-b]tiopirano-2-sulfonamida',
    ['dorzolamide']
  ],
  [['estireno', 'vinilbenzeno'], 'etenilbenzeno', ['styrene']],
  [['éter dietílico'], 'etoxietano'],
  [['éter dimetílico'], 'metoximetano'],
  [['éter metil-etílico'], 'metoxietano'],
  [['etilamina'], 'etanamina'],
  [['etileno'], 'eteno', ['ethylene']],
  [['etilenoglicol'], 'etano-1,2-diol', ['ethylene glycol']],
  [['fenilacetileno'], 'etinilbenzeno', ['phenylacetylene']],
  [
    ['fenilalanina', 'L-fenilalanina'],
    'ácido (2S)-2-amino-3-fenilpropanoico',
    ['phenylalanine', 'L-phenylalanine']
  ],
  [['formiato de etila'], 'formato de etila'],
  [['formiato de metila'], 'formato de metila'],
  [['glicerol', 'glicerina'], 'propano-1,2,3-triol', ['glycerol']],
  [['glicina'], 'ácido aminoacético', ['glycine']],
  [['glicose', 'D-glicose'], '(3R,4S,5S,6R)-6-(hidroximetil)oxano-2,3,4,5-tetrol', ['glucose', 'D-glucose']],
  [['glutamina', 'L-glutamina'], 'ácido (2S)-2,5-diamino-5-oxopentanoico', ['glutamine', 'L-glutamine']],
  [['guanina'], '2-amino-1,9-di-hidro-6H-purin-6-ona', ['guanine']],
  [['hidroquinona'], 'benzeno-1,4-diol', ['hydroquinone']],
  [
    ['histidina', 'L-histidina'],
    'ácido (2S)-2-amino-3-(1H-imidazol-5-il)propanoico',
    ['histidine', 'L-histidine']
  ],
  [['ibuprofeno'], 'ácido 2-[4-(2-metilpropil)fenil]propanoico', ['ibuprofen']],
  [['isobutano'], '2-metilpropano', ['isobutane']],
  [['isoleucina', 'L-isoleucina'], 'ácido (2S,3S)-2-amino-3-metilpentanoico', ['isoleucine', 'L-isoleucine']],
  [['isopentano'], '2-metilbutano', ['isopentane']],
  [['isopreno'], '2-metilbuta-1,3-dieno', ['isoprene']],
  [['isopropanol', '2-propanol'], 'propan-2-ol'],
  [['leucina', 'L-leucina'], 'ácido (2S)-2-amino-4-metilpentanoico', ['leucine', 'L-leucine']],
  [['lisina', 'L-lisina'], 'ácido (2S)-2,6-diamino-hexanoico', ['lysine', 'L-lysine']],
  [['m-cresol'], '3-metilfenol'],
  [['m-xileno'], '1,3-xileno', ['m-xylene']],
  [['metilamina'], 'metanamina'],
  [
    ['metionina', 'L-metionina'],
    'ácido (2S)-2-amino-4-(metilsulfanil)butanoico',
    ['methionine', 'L-methionine']
  ],
  // Configuração conferida no PubChem (CID 5288826).
  [
    ['morfina'],
    '(4R,4aR,7S,7aR,12bS)-3-metil-2,3,4,4a,7,7a-hexa-hidro-1H-4,12-metano[1]benzofuro[3,2-e]isoquinolina-7,9-diol',
    ['morphine']
  ],
  [['neopentano'], '2,2-dimetilpropano', ['neopentane']],
  [['o-cresol'], '2-metilfenol'],
  [['o-xileno'], '1,2-xileno', ['o-xylene']],
  [['p-cresol'], '4-metilfenol'],
  [['p-xileno'], '1,4-xileno', ['p-xylene']],
  [['paracetamol'], 'N-(4-hidroxifenil)acetamida', ['acetaminophen']],
  [['prolina', 'L-prolina'], 'ácido (2S)-pirrolidina-2-carboxílico', ['proline', 'L-proline']],
  [['trifluoreto de boro'], 'trifluoroborano'],
  [['tricloreto de nitrogênio'], 'amida dicloro-hipoclorosa'],
  [['trifluoreto de nitrogênio'], 'amida difluoro-hipofluorosa'],
  [['pentafluoreto de fósforo'], 'pentafluoro-λ⁵-fosfano'],
  [['tetrafluoreto de enxofre'], 'tetrafluoro-λ⁴-sulfano'],
  [['hexafluoreto de enxofre'], 'hexafluoro-λ⁶-sulfano'],
  [['trifluoreto de cloro'], 'trifluoro-λ³-clorano'],
  [['trifluoreto de bromo'], 'trifluoro-λ³-bromano'],
  [['pentafluoreto de bromo'], 'pentafluoro-λ⁵-bromano'],
  [['pentafluoreto de iodo'], 'pentafluoro-λ⁵-iodano'],
  [['heptafluoreto de iodo'], 'heptafluoro-λ⁷-iodano'],
  [['pentacloreto de fósforo'], 'pentacloro-λ⁵-fosfano'],
  [['propadieno', 'aleno'], 'propa-1,2-dieno', ['allene']],
  [['propileno'], 'propeno'],
  [['propilenoglicol', '1,2-propanodiol'], 'propano-1,2-diol', ['propylene glycol']],
  [['propionato de metila'], 'propanoato de metila'],
  [['propionitrila'], 'propanonitrila', ['propionitrile']],
  [['resorcinol'], 'benzeno-1,3-diol'],
  [['salicilato de metila'], '2-hidroxibenzoato de metila'],
  [['serina', 'L-serina'], 'ácido (2S)-2-amino-3-hidroxipropanoico', ['serine', 'L-serine']],
  [['terc-butanol', '2-metil-2-propanol'], '2-metilpropan-2-ol', ['tert-butanol']],
  [['tetracloreto de carbono'], 'tetraclorometano'],
  [['tetra-hidrofurano', 'tetrahidrofurano', 'thf'], 'oxolano'],
  [['timina'], '5-metilpirimidina-2,4(1H,3H)-diona', ['thymine']],
  [['tirosina', 'L-tirosina'], 'ácido (2S)-2-amino-3-(4-hidroxifenil)propanoico', ['tyrosine', 'L-tyrosine']],
  [['treonina', 'L-treonina'], 'ácido (2S,3R)-2-amino-3-hidroxibutanoico', ['threonine', 'L-threonine']],
  [['trietilamina'], 'N,N-dietiletanamina'],
  [['trimetilamina'], 'N,N-dimetilmetanamina'],
  [
    ['triptofano', 'L-triptofano'],
    'ácido (2S)-2-amino-3-(1H-indol-3-il)propanoico',
    ['tryptophan', 'L-tryptophan']
  ],
  [['uracila'], 'pirimidina-2,4(1H,3H)-diona', ['uracil']],
  [['valina', 'L-valina'], 'ácido (2S)-2-amino-3-metilbutanoico', ['valine', 'L-valine']],
  [['vanilina'], '4-hidroxi-3-metoxibenzaldeído', ['vanillin']],
  [
    ['β-D-2-desoxirribofuranose', 'desoxirribose', '2-desoxirribose'],
    '(2R,4S,5R)-5-(hidroximetil)oxolano-2,4-diol',
    ['deoxyribose', '2-deoxyribose', 'beta-D-2-deoxyribose']
  ],
  [
    ['β-D-fructopiranose', 'frutose', 'D-frutose'],
    '(2R,3S,4R,5R)-2-(hidroximetil)oxano-2,3,4,5-tetrol',
    ['fructose', 'D-fructose', 'beta-D-fructopyranose']
  ],
  [
    ['β-D-ribofuranose', 'ribose', 'D-ribose'],
    '(2R,3R,4S,5R)-5-(hidroximetil)oxolano-2,3,4-triol',
    ['beta-D-ribose']
  ],
  [['cloreto de metileno'], 'diclorometano'],
  [['cloreto de carbamoíla'], 'amida carbonoclorídica'],
  [['carbeno'], 'metilideno', ['metileno', 'carbene', 'methylene']],
  [['nitreno'], 'azanilideno', ['nitrene']]
]);
// Nomes que o leitor já entende e que a busca sugere enquanto se digita.
export const SUGGESTED_NAMES = Object.freeze([
  'ácido nítrico',
  'ácido sulfúrico',
  'amônia',
  'cloreto de benzila',
  'furano',
  '1H-imidazol',
  '1H-indol',
  'naftaleno',
  'piridina',
  'pirimidina',
  '1H-pirrol',
  'tiofeno'
]);
// Para a busca por fórmula (formula-index.js), além da biblioteca: moléculas comuns e os íons cujos sais ela conhece, com a
// carga. Todos são nomes que o leitor entende.
export const FORMULA_NAMES = Object.freeze([
  'água',
  'hidrazina',
  'hidroxilamina',
  'fosfano',
  'silano',
  'borano',
  'trióxido de enxofre',
  'tricloreto de fósforo',
  'tetracloreto de silício',
  'ácido carbônico',
  'ácido fosfórico',
  'ácido fosfônico',
  'ácido fosforoso',
  'ácido bórico',
  'ácido nitroso',
  'ácido sulfuroso',
  'ácido hipocloroso',
  'ácido cloroso',
  'ácido clórico',
  'ácido perclórico',
  'metano',
  'etano',
  'eteno',
  'etino',
  'propano',
  'propeno',
  'ciclopropano',
  'propino',
  'butano',
  '2-metilpropano',
  'but-1-eno',
  'but-2-eno',
  '2-metilpropeno',
  'ciclobutano',
  'buta-1,3-dieno',
  'pentano',
  '2-metilbutano',
  '2,2-dimetilpropano',
  'ciclopentano',
  'hexano',
  'ciclo-hexano',
  'heptano',
  'octano',
  'benzeno',
  'tolueno',
  'metanol',
  'etanol',
  'metoximetano',
  'propan-1-ol',
  'propan-2-ol',
  'metoxietano',
  'butan-1-ol',
  'butan-2-ol',
  '2-metilpropan-1-ol',
  '2-metilpropan-2-ol',
  'etoxietano',
  'etano-1,2-diol',
  'propano-1,2,3-triol',
  'fenol',
  'formaldeído',
  'acetaldeído',
  'oxirano',
  'propanal',
  'propan-2-ona',
  'ácido fórmico',
  'ácido acético',
  'formiato de metila',
  'ácido propanoico',
  'acetato de metila',
  'formiato de etila',
  'ácido butanoico',
  'acetato de etila',
  'ácido oxálico',
  'ácido benzoico',
  'metanamina',
  'etanamina',
  'N-metilmetanamina',
  'anilina',
  'ureia',
  'acetonitrila',
  'clorometano',
  'diclorometano',
  'triclorometano',
  'tetraclorometano'
]);
export const FORMULA_CATIONS = Object.freeze([
  ['lítio', 1],
  ['sódio', 1],
  ['potássio', 1],
  ['amônio', 1],
  ['prata', 1],
  ['cobre(1+)', 1],
  ['magnésio', 2],
  ['cálcio', 2],
  ['estrôncio', 2],
  ['bário', 2],
  ['zinco', 2],
  ['ferro(2+)', 2],
  ['cobre(2+)', 2],
  ['chumbo(2+)', 2],
  ['manganês(2+)', 2],
  ['níquel(2+)', 2],
  ['cobalto(2+)', 2],
  ['estanho(2+)', 2],
  ['mercúrio(2+)', 2],
  ['alumínio', 3],
  ['ferro(3+)', 3],
  ['cromo(3+)', 3]
]);
export const FORMULA_ANIONS = Object.freeze([
  ['fluoreto', 1],
  ['cloreto', 1],
  ['brometo', 1],
  ['iodeto', 1],
  ['hidreto', 1],
  ['hidróxido', 1],
  ['cianeto', 1],
  ['azida', 1],
  ['tiocianato', 1],
  ['nitrito', 1],
  ['nitrato', 1],
  ['hipoclorito', 1],
  ['clorito', 1],
  ['clorato', 1],
  ['perclorato', 1],
  ['permanganato', 1],
  ['hidrogenocarbonato', 1],
  ['hidrogenossulfato', 1],
  ['di-hidrogenofosfato', 1],
  ['acetato', 1],
  ['óxido', 2],
  ['peróxido', 2],
  ['sulfeto', 2],
  ['sulfito', 2],
  ['sulfato', 2],
  ['tiossulfato', 2],
  ['carbonato', 2],
  ['cromato', 2],
  ['dicromato', 2],
  ['hidrogenofosfato', 2],
  ['oxalato', 2],
  ['fosfato', 3]
]);
// Nome IUPAC normalizado → nome comum em português (o primeiro da entrada), para mostrar o nome comum também
// quando a estrutura foi desenhada ou buscada pelo nome IUPAC, ou por um nome em inglês.
export const IUPAC_TO_NAME = Object.freeze(
  Object.fromEntries(
    [
      ...LIB.map(([names, , iupac]) => [iupac, names[0]]),
      ...LIB_ALIASES.map(([names, iupac]) => [iupac, names[0]])
    ]
      .filter(([iupac, name]) => name && norm(iupac) !== norm(name))
      .map(([iupac, name]) => [norm(iupac), name])
      .reverse()
  )
);
// Nome comum em português normalizado → como ele se escreve.
export const COMMON_NAMES = Object.freeze(
  Object.fromEntries([...LIB, ...LIB_ALIASES].flatMap(([names]) => names.map(name => [norm(name), name])))
);
export const NAME_TO_IUPAC = Object.freeze(
  Object.fromEntries([
    ...LIB.flatMap(([names, , iupac, searched = []]) =>
      [...names, ...searched].map(name => [norm(name), iupac])
    ),
    ...LIB_ALIASES.flatMap(([names, iupac, searched = []]) =>
      [...names, ...searched].map(name => [norm(name), iupac])
    )
  ])
);
