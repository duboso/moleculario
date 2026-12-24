// Biblioteca interna de moléculas, usada pela busca do app:
//   LIB           [nomes, SMILES, nome IUPAC, só para busca]: estruturas que a nomenclatura não nomeia.
//   LIB_ALIASES   [nomes, nome IUPAC, só para busca]: nomes comuns de estruturas que o app nomeia; a
//                 estrutura vem da leitura do nome IUPAC, que é o nome que o próprio app dá a ela.
//   NAME_TO_IUPAC qualquer nome conhecido, normalizado → nome IUPAC.
// O app só mostra nomes em português: os de `nomes`, o primeiro como nome comum da molécula. Em "só para
// busca" ficam os nomes em inglês e as fórmulas, que servem para reconhecer o que foi digitado e nunca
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
  [['oxigênio'], 'O=O', 'dioxigênio', ['oxygen', 'O2']],
  [['peróxido de hidrogênio', 'água oxigenada'], 'OO', 'peróxido de hidrogênio', ['hydrogen peroxide']],
  [['tetrafluoreto de xenônio'], 'F[Xe](F)(F)F', 'tetrafluoreto de xenônio'],
  [['trióxido de enxofre'], 'O=S(=O)=O', 'trióxido de enxofre'],
  [['ácido fluorídrico'], 'F', 'fluoreto de hidrogênio', ['hf', 'hydrofluoric acid']],
  [['ácido bromídrico'], 'Br', 'brometo de hidrogênio', ['hbr', 'hydrobromic acid']],
  [['ácido iodídrico'], 'I', 'iodeto de hidrogênio', ['hydroiodic acid']],
  [['ácido isociânico'], 'N=C=O', 'ácido isociânico', ['isocyanic acid']],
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
  [['óxido nitroso'], 'N#[N+][O-]', 'monóxido de dinitrogênio'],
  [['óxido nitroso', 'gás hilariante'], '[N-]=[N+]=O', 'monóxido de dinitrogênio', ['nitrous oxide', 'N2O']],
  [['ozônio'], '[O-][O+]=O', 'trioxigênio', ['ozone', 'O3']],
  [['pentóxido de dinitrogênio'], 'O=[N+]([O-])O[N+]([O-])=O', 'pentóxido de dinitrogênio', ['N2O5']],
  [['sulfeto de carbonila'], 'O=C=S', 'sulfeto de carbonila', ['carbonyl sulfide']],
  [['tetróxido de dinitrogênio'], 'O=[N+]([O-])[N+]([O-])=O', 'tetróxido de dinitrogênio', ['N2O4']],
  [['tricloreto de nitrogênio'], 'ClN(Cl)Cl', 'tricloreto de nitrogênio'],
  [['trifluoreto de nitrogênio'], 'FN(F)F', 'trifluoreto de nitrogênio'],
  [['difluoreto de oxigênio'], 'FOF', 'difluoreto de oxigênio'],
  [['dicloreto de enxofre'], 'ClSCl', 'dicloreto de enxofre']
]);
export const LIB_ALIASES = Object.freeze([
  [['íon hidrônio', 'hidrônio', 'íon oxônio'], 'oxidânio', ['hydronium']],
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
  [['cloreto de benzila'], '(clorometil)benzeno'],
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
  [['carbeno'], 'metilideno', ['carbene']],
  [['nitreno'], 'azanilideno', ['nitrene']]
]);
// Nomes que o leitor já entende e que a busca sugere enquanto se digita.
export const SUGGESTED_NAMES = Object.freeze([
  'ácido nítrico',
  'ácido sulfúrico',
  'amônia',
  'furano',
  '1H-imidazol',
  '1H-indol',
  'naftaleno',
  'piridina',
  'pirimidina',
  '1H-pirrol',
  'sulfeto de hidrogênio',
  'tiofeno'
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
