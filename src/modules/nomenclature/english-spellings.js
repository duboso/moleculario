/* The spelling in English of each element of a Portuguese name (internal spelling). It serves only
   the reader of English names (english-names.js). The generator does not use it. */
import {
  IUPAC_BASE_PREFIX_SPELLINGS,
  IUPAC_COMPLEX_MULTIPLIERS,
  IUPAC_MULTIPLIERS,
  IUPAC_STEMS
} from './lexicon.js';

/* Portuguese morpheme (internal spelling: no accents, single s) and English one. */
export const MORPHEMES = new Map();
const add = (portuguese, english = portuguese) => MORPHEMES.set(portuguese, english);

// The last English spelling of each prefix in the table is the one it is written with.
for (const [spelling, internal] of Object.entries(IUPAC_BASE_PREFIX_SPELLINGS))
  if (!MORPHEMES.has(internal) || spelling !== internal) add(internal, spelling);
for (const [prefix, english] of [
  ['carbonoperoxoil', 'carbonoperoxoyl'],
  ['oxido', 'oxido']
])
  add(prefix, english);
for (const term of [...Object.values(IUPAC_MULTIPLIERS), ...Object.values(IUPAC_COMPLEX_MULTIPLIERS)])
  if (term) add(term);
for (const stem of Object.values(IUPAC_STEMS)) if (stem) add(stem);
add('met', 'meth');
add('et', 'eth');

const WORDS = `
  tolueno:toluene xileno:xylene anisol:anisole acetileno:acetylene chalcona:chalcone
  adamantano:adamantane adamantan cubano:cubane cuban benzil:benzyl benzilideno:benzylidene
  tercbutil:tert-butyl tercbutoxi:tert-butoxy tercbut:tert-but
  carbonimidoil:carbonimidoyl
  propanona:propanone ciclopentanona:cyclopentanone tetraona:tetrone pentaona:pentone hexaona:hexone
  tetraamina:tetramine pentaamina:pentamine hexaamina:hexamine trisilaoctano:trisilaoctane
  dioxina:dioxine oxatiina:oxathiine ditiina:dithiine selenal carbamoselenoil:carbamoselenoyl
  trisila:trisila tetrasila:tetrasila cianoa:cyano nonanotetrona:nonanetetrone
  butanona:butanone pentanona:pentanone hexanona:hexanone heptanona:heptanone octanona:octanone
  nonanona:nonanone decanona:decanone undecanona:undecanone dodecanona:dodecanone
  carbamotioilamino:carbamothioylamino boretano:boretane dioxin dioxino oxatiin:oxathiin oxatiino:oxathiino ditiin:dithiin ditiino:dithiino
  anoil:anoyl enoil:enoyl inoil:ynoyl triazina:triazine oxazina:oxazine tiazina:thiazine azina:azine
  azin azino triazin triazino oxazin oxazino tiazin:thiazin tiazino:thiazino diazin
  an en in:yn ano:ane eno:ene ino:yne a o:o il:yl ila:yl ileno:ylene ilideno:ylidene ilidino:ylidyne
  diil:diyl triil:triyl tetrail:tetrayl diila:diyl triila:triyl tetraila:tetrayl pentaila:pentayl
  pentail:pentayl hexail:hexayl diilideno:diylidene iltriil:yltriyl ol olato:olate al ona:one amina:amine
  amida:amide amido imina:imine nitrila:nitrile tiol:thiol tiolato:thiolate tiona:thione tial:thial
  tio:thio selenol selona:selone selenal seleno telurol:tellurol telona:tellone telanal:tellanal
  teluro:telluro oico:oic oato:oate oil:oyl oila:oyl   carboxilico:carboxylic
  carboxilato:carboxylate carbonila:carbonyl carbonil:carbonyl carboxamida:carboxamide carboxamido
  carbonitrila:carbonitrile carbaldeido:carbaldehyde carbohidrazida:carbohydrazide ohidrazida:ohydrazide
  hidrazida:hydrazide hidrazido:hydrazido carboperoxoico:carboperoxoic carboperoxotioico:carboperoxothioic carboperoxoselenoico:carboperoxoselenoic
  peroxotioico:peroxothioic peroxoselenoico:peroxoselenoic carboselenotioico:carboselenothioic carboselenotioato:carboselenothioate
  carboperoxoato:carboperoxoate
  peroxoico:peroxoic peroxoato:peroxoate carboximidamida:carboximidamide imidamida:imidamide
  carboximidamido imidamido carboximidico:carboximidic imidico:imidic carboximidoil:carboximidoyl
  imidoil:imidoyl imidoila:imidoyl carbotioico:carbothioic carbotioato:carbothioate
  carbotioamida:carbothioamide carbotialdeido:carbothialdehyde carbotioil:carbothioyl
  carboditioico:carbodithioic carboditioato:carbodithioate carboselenoico:carboselenoic
  carboselenoamida:carboselenoamide carboselenoato:carboselenoate carboteluroico:carbotelluroic
  carboteluroamida:carbotelluroamide tioico:thioic tioato:thioate tioamida:thioamide tioil:thioyl
  tioila:thioyl ditioico:dithioic ditioato:dithioate selenoico:selenoic selenoato:selenoate
  selenoamida:selenoamide selenoil:selenoyl teluroico:telluroic teluroato:telluroate
  teluroamida:telluroamide teluroil:telluroyl sulfonico:sulfonic sulfinico:sulfinic sulfonato:sulfonate
  sulfinato:sulfinate sulfonamida:sulfonamide sulfinamida:sulfinamide sulfonamido sulfinamido
  sulfonil:sulfonyl sulfinil:sulfinyl sulfonila:sulfonyl sulfinila:sulfinyl
  sulfonohidrazida:sulfonohydrazide sulfinohidrazida:sulfinohydrazide peroxol peroxolato:peroxolate
  tioperoxol:thioperoxol oxi:oxy peroxi:peroxy oxo epitio:epithio epi metoxi:methoxy etoxi:ethoxy
  propoxi:propoxy butoxi:butoxy fenoxi:phenoxy sulfan:sulfan sulfano:sulfane selano:selane telano:tellane
  sulfanilideno:sulfanylidene selanilideno:selanylidene telanilideno:tellanylidene
  sulfanodiil:sulfanediyl selanodiil:selanediyl telanodiil:tellanediyl disulfanodiil:disulfanediyl
  diselanodiil:diselanediyl azanodiil:azanediyl azanotriil:azanetriyl azanil:azanyl azan silano:silane
  silan silil:silyl sililo:silyl siloxano:siloxane silatiano:silathiane sila fosfano:phosphane
  fosfan:phosphan borano:borane boran bora fosfa:phospha germano:germane german estanano:stannane
  fosfonico:phosphonic fosfinico:phosphinic fosforico:phosphoric fosfonato:phosphonate
  fosfinato:phosphinate fosfato:phosphate fosforil:phosphoryl fosfonoil:phosphonoyl fosfinoil:phosphinoyl
  fosfinosico:phosphinous acetico:acetic formico:formic oxalico:oxalic benzoico:benzoic acetato:acetate
  formato:formate oxalato:oxalate benzoato:benzoate acetil:acetyl formil:formyl benzoil:benzoyl
  acetila:acetyl benzoila:benzoyl oxalil:oxalyl oxalila:oxalyl acetamida:acetamide formamida:formamide
  benzamida:benzamide formamido acetonitrila:acetonitrile benzonitrila:benzonitrile
  acetaldeido:acetaldehyde formaldeido:formaldehyde benzaldeido:benzaldehyde oxamida:oxamide oxamico:oxamic oxamato:oxamate
  carbamato:carbamate carbamico:carbamic carbonico:carbonic carbonato:carbonate ureia:urea
  guanidina:guanidine hidroxilamina:hydroxylamine hidrazina:hydrazine hidrazin:hydrazin
  hidrazinil:hydrazinyl hidrazinilideno:hydrazinylidene hidrazono:hydrazono hidrazinacarb:hydrazinecarb
  diazeno:diazene diazenocarb:diazenecarb diazenil:diazenyl diazen diazonio:diazonium amonia:ammonia agua:water aminio:aminium
  iminio:iminium azanio:azanium fosfanio:phosphanium oxidanio:oxidanium sulfanio:sulfanium
  selanio:selanium telanio:tellanium arsanio:arsanium estibanio:stibanium boranio:boranium
  aminioil:aminiumyl iminioil:iminiumyl azanioil:azaniumyl fosfanioil:phosphaniumyl sulfanioil:sulfaniumyl
  arsanioil:arsaniumyl estibanioil:stibaniumyl selanioil:selaniumyl telanioil:tellaniumyl oxidanioil:oxidaniumyl
  guanidinioil:guanidiniumyl nitrilio:nitrilium
  ilio:ylium io:ium anilinio:anilinium amineto:aminide imineto:iminide cloreto:chloride brometo:bromide
  iodeto:iodide fluoreto:fluoride sulfeto:sulfide seleneto:selenide oxide hidrogenio:hydrogen
  aluman galan:gallan indigan talan:thallan alumano:alumane galano:gallane indigano:indigane talano:thallane berilio:beryllium cadmio:cadmium
  zinco:zinc mercurio:mercury ferroceno:ferrocene rutenoceno:ruthenocene osmoceno:osmocene
  niqueloceno:nickelocene cromoceno:chromocene cobaltoceno:cobaltocene vanadoceno:vanadocene
  hidrogeno:hydrogen litio:lithium sodio:sodium potassio:potassium rubidio:rubidium cesio:caesium
  aluminio:aluminium galio:gallium escandio:scandium lantanio:lanthanum prata:silver radio:radium
  titanio:titanium vanadio:vanadium cromio:chromium manganes:manganese ferro:iron cobalto:cobalt
  niquel:nickel cobre:copper paladio:palladium estanho:tin cerio:cerium platina:platinum ouro:gold
  talio:thallium chumbo:lead bismuto:bismuth antimonio:antimony germanio:germanium
  magnesio:magnesium calcio:calcium estroncio:strontium bario:barium ciclo:cyclo biciclo:bicyclo
  espiro:spiro bi ter hidro:hydro desidro:dehydro oxa tia:thia aza selena telura:tellura benzeno:benzene benzen
  fenil:phenyl fenila:phenyl fenol:phenol fenolato:phenolate metoxido:methoxide etoxido:ethoxide propoxido:propoxide isopropoxido:isopropoxide
  butoxido:butoxide tercbutoxido:tert-butoxide fenoxido:phenoxide anilina:aniline anilino fenileno:phenylene
  bifenil:biphenyl bifenila:biphenyl terfenil:terphenyl terfenila:terphenyl quaterfenil:quaterphenyl
  quaterfenila:quaterphenyl fenetil:phenethyl benzil:benzyl metileno:methylene metilideno:methylidene
  piridina:pyridine piridin:pyridin piridino:pyrido pirido:pyrido pirazina:pyrazine pirazin:pyrazin
  pirimidina:pyrimidine pirimidin:pyrimidin piridazina:pyridazine piridazin:pyridazin pirrol:pyrrole
  pirrolo:pyrrolo pirazol:pyrazole pirazolo:pyrazolo imidazol:imidazole imidazo oxazol:oxazole
  tiazol:thiazole selenazol:selenazole telurazol:tellurazole oxadiazol:oxadiazole tiadiazol:thiadiazole
  triazol:triazole tetrazol:tetrazole oxazolo tiazolo:thiazolo oxadiazolo tiadiazolo:thiadiazolo triazolo
  tetrazolo selenazolo isoxazol:isoxazole isotiazol:isothiazole furano:furan furan furo tiofeno:thiophene
  tiofen:thiophen tieno:thieno selenofeno:selenophene selenofen:selenophen telurofeno:tellurophene
  telurofen:tellurophen pirano:pyran piran:pyran tiopirano:thiopyran tiopiran:thiopyran
  selenopirano:selenopyran selenopiran:selenopyran teluropirano:telluropyran teluropiran:telluropyran
  piperidina:piperidine piperidin piperidino piperazina:piperazine piperazin pirrolidina:pyrrolidine
  pirrolidin:pyrrolidin imidazolidina:imidazolidine imidazolidin pirazolidina:pyrazolidine
  pirazolidin:pyrazolidin morfolina:morpholine morfolin:morpholin tiomorfolina:thiomorpholine
  tiomorfolin:thiomorpholin selenomorfolina:selenomorpholine selenomorfolin:selenomorpholin
  naftaleno:naphthalene naftalen:naphthalen nafto:naphtho antraceno:anthracene antracen:anthracen
  antra:anthra fenantreno:phenanthrene fenantren:phenanthren fenantro:phenanthro azuleno:azulene azulen
  indeno:indene inden indol:indole indolo isoindol:isoindole isoindolo indazol:indazole indazolo
  indolizina:indolizine indolizin quinolizina:quinolizine quinolizin fluoreno:fluorene fluoren
  acenaftileno:acenaphthylene acenaftilen:acenaphthylen acenafto:acenaphtho fenaleno:phenalene
  fenalen:phenalen trifenileno:triphenylene trifenilen:triphenylen pireno:pyrene piren:pyren
  criseno:chrysene crisen:chrysen tetraceno:tetracene tetracen pentaceno:pentacene pentacen
  fluoranteno:fluoranthene fluoranten:fluoranthen aceantrileno:aceanthrylene
  acefenantrileno:acephenanthrylene pentaleno:pentalene pentalen heptaleno:heptalene heptalen
  octaleno:octalene octalen indaceno:indacene indacen bifenileno:biphenylene bifenilen:biphenylen
  piceno:picene picen perileno:perylene perilen:perylen coroneno:coronene pentafeno:pentaphene
  heliceno:helicene helicen hexafeno:hexaphene hexaceno:hexacene rubiceno:rubicene pleiadeno:pleiadene ovaleno:ovalene
  pirantreno:pyranthrene quinolina:quinoline quinolin isoquinolina:isoquinoline isoquinolin
  quinoxalina:quinoxaline quinoxalin quinazolina:quinazoline quinazolin cinolina:cinnoline
  cinolin:cinnolin ftalazina:phthalazine ftalazin:phthalazin naftiridina:naphthyridine
  naftiridin:naphthyridin pteridina:pteridine pteridin purina:purine purin carbazol:carbazole
  carbolina:carboline acridina:acridine acridin fenantridina:phenanthridine fenantridin:phenanthridin
  fenantrolina:phenanthroline fenantrolin:phenanthrolin perimidina:perimidine perimidin
  fenazina:phenazine fenazin:phenazin fenoxazina:phenoxazine fenoxazin:phenoxazin
  fenotiazina:phenothiazine fenotiazin:phenothiazin fenoxatiina:phenoxathiine fenoxatiin:phenoxathiin
  tiantreno:thianthrene tiantren:thianthren xanteno:xanthene xanten:xanthen tioxanteno:thioxanthene
  tioxanten:thioxanthen pirrolizina:pyrrolizine pirrolizin:pyrrolizin quinolo:quinolo quino:quino
  isoquino benz benzo dibenzo benzofurano:benzofuran benzofuran benzopirano:benzopyran benzopiran:benzopyran
  benzotiofeno:benzothiophene benzotiofen:benzothiophen benzodioxol:benzodioxole anuleno:annulene
  anulen:annulen ciclopenta:cyclopenta ciclohepta:cyclohepta cicloocta:cycloocta ciclobuta:cyclobuta
  ciclopropa:cyclopropa ciclohexa:cyclohexa irano:irane iran ireno:irene iren aziridina:aziridine
  aziridin azetidina:azetidine azetidin azepano:azepane azepan azepina:azepine azepin azocano:azocane
  azocan azocina:azocine azocin azonano:azonane azonan azonina:azonine azonin azecano:azecane azecan
  azecina:azecine azecin azirina:azirine azirin azepino azirino azocino oxirano:oxirane oxiran
  oxireno:oxirene oxiren oxetano:oxetane oxetan oxolano:oxolane oxolan oxano:oxane oxan oxepano:oxepane
  oxepan oxepina:oxepine oxepin oxepino oxocano:oxocane oxocan oxocina:oxocine oxocin oxonano:oxonane
  oxonan oxonina:oxonine oxonin oxecano:oxecane oxecan oxecina:oxecine olano:olane olan inano:inane inan
  epano:epane epan epina:epine epin ocano:ocane ocan ocina:ocine ocin onano:onane onan onina:onine onin
  ecano:ecane ecan ecina:ecine ecin etidina:etidine etidin olidina:olidine olidin ina:ine inina:inine
  inin irina:irine irin iridina:iridine iridin tiirano:thiirane tiiran:thiiran tietano:thietane
  tietan:thietan tiolano:thiolane tiolan:thiolan tiano:thiane tian:thian tiepano:thiepane tiepan:thiepan
  tiepina:thiepine tiepin:thiepin borol:borole borolano:borolane borolan boro borinano:borinane borinan
  borinina:borinine borinin silol:silole silolano:silolane silolan silinano:silinane silinan
  silina:siline silin sileto silolo siletano:siletane siletan silirano:silirane siliran silepano:silepane
  silepan fosfol:phosphole fosfolano:phospholane fosfolan:phospholan fosfinano:phosphinane
  fosfinan:phosphinan fosfinina:phosphinine fosfinin:phosphinin fosfolo:phospholo fosfindol:phosphindole
  fosfinolina:phosphinoline arsa ars arsol:arsole sel tel:tell selen telur:tellur ti:thi ox az
  fosf:phosph sil bor   eteno:ethene dioxol:dioxole ditiol:dithiole acilo sec
  terc:tert tert dispiro trispiro tetraspiro pentaspiro hexaspiro dispiroter benzimidazol:benzimidazole
  benzimidazo benzoxazol:benzoxazole benzoxazolo benzoxazina:benzoxazine benzoxazin
  benzazepina:benzazepine benzazepin benzoxepina:benzoxepine benzoxepin benzoxatiol:benzoxathiole
  benzoxadiazina:benzoxadiazine benzoxadisilina:benzoxadisiline benzoxadifosfepina:benzoxadiphosphepine
  hidroxila:hydroxyl hidroperoxila:hydroperoxyl tetrafeno:tetraphene pirimido:pyrimido pirazino:pyrazino piridazino:pyridazino
  acetohidrazida:acetohydrazide formohidrazida:formohydrazide acetohidrazido:acetohydrazido
  formohidrazido:formohydrazido formonitrila:formonitrile oxalonitrila:oxalonitrile tetrol nitrilo:nitrilo
  carbonotioil:carbonothioyl carbotiohidrazida:carbothiohydrazide carboselenaldeido:carboselenaldehyde
  carbonitrilio:carbonitrilium carboxamidio:carboxamidium trinaftileno:trinaphthylene
  isofosfinolina:isophosphinoline isofosfinolin:isophosphinolin isofosfindol:isophosphindole
  fosfantridina:phosphanthridine fosfinolizina:phosphinolizine fosfinolizino:phosphinolizino
  acridofosfina:acridophosphine selenantreno:selenanthrene telurantreno:telluranthrene
  fosfantreno:phosphanthrene silantreno:silanthrene borantreno:boranthrene fenoxasilina:phenoxasiline
  fenoselenazina:phenoselenazine fenotelurazina:phenotellurazine fenoxaselenina:phenoxaselenine
  fenoxatelurina:phenoxatellurine fenoxafosfinina:phenoxaphosphinine fenazafosfinina:phenazaphosphinine
  tetrazolidina:tetrazolidine tetrazina:tetrazine tetroxano:tetroxane sexi quater nonaceno:nonacene
  octaceno:octacene heptaceno:heptacene nonafeno:nonaphene octafeno:octaphene heptafeno:heptaphene
  glicina:glycine alanina:alanine acetamido eto:ide oxeto:oxete azeto:azete tieto:thiete
  dioxolano:dioxolane dioxolan ditiolano:dithiolane ditiolan:dithiolan meteno:methene azeno:azene
  fosfeno:phosphene azano:azane epimino epoxi:epoxy trimetil:trimethyl amidio:amidium
  acetamidio:acetamidium benzamidio:benzamidium
  fosfin:phosphin fosfon:phosphon fosforo:phosphoro fosfor:phosphor fosfono:phosphono fosfino:phosphino
  arsin arsino arson arsono arsor arsoro estibin:stibin estibino:stibino estibon:stibon estibono:stibono
  estibor:stibor estiboro:stiboro borin borono boronamid boron bor boro borico:boric nitr nitrito:nitrite nitrato:nitrate
  nitrico:nitric azin nitrid cianogenio:cyanogen sulfur sulfuro sulfuril:sulfuryl sulfato:sulfate sulfito:sulfite sulfon sulfono sulfin
  sulfino selenon selenono selenin selenino telurono:tellurono telurino:tellurino seleninil:seleninyl selenonil:selenonyl hipoclor:hypochlor
  hipobrom:hypobrom hipoiod:hypoiod hipofluor:hypofluor clor:chlor cloro:chloro brom iod nitroso:nitroso nitrosa:nitrous ico:ic oso:ous iodosil:iodosyl bromosil:bromosyl clorosil:chlorosyl iodil:iodyl percloril:perchloryl enoato:enoate
  fluorid clorid:chlorid bromid iodid azid cianid:cyanid isocianid:isocyanid
  cianatid:cyanatid isocianatid:isocyanatid tiocianatid:thiocyanatid isotiocianatid:isothiocyanatid
  fluorido clorido:chlorido bromido iodido azido cianido:cyanido isocianatido:isocyanatido
  isotiocianatido:isothiocyanatido amid imid imido hidrazid:hydrazid hidrazido:hydrazido hidrazon:hydrazon
  hidrazono:hydrazono carbono carbon carbam carbamo carbox carboxi:carboxy ditio:dithio
  tritio:trithio enoico:enoic inoico:ynoic oil:oyl oila:oyl ila:yl peroxo diperoxo tioperoxi:thioperoxy ditioperoxi:dithioperoxy
  cianamida:cyanamide nitramida:nitramide nitramido tiocianato:thiocyanato cianato:cyanato cianeto:cyanide azida:azide
  isocianato:isocyanate isotiocianato:isothiocyanate amonio:ammonium uronio:uronium hidroxido:hydroxide permanganato:permanganate cromato:chromate triazano:triazane
  triaz triazan formazano:formazan guanidinio:guanidinium ueto:uide guanidina:guanidine etenona:ethenone
  trioxidano:trioxidane trioxidan dioxidano:dioxidane dioxidan plumbano:plumbane plumban plumbil:plumbyl estibano:stibane estiban:stiban
  estibanil:stibanyl arsano:arsane arsan arsanil:arsanyl bismutano:bismuthane bismutan:bismuthan
  bismutanil:bismuthanyl germil:germyl estanil:stannyl estanan:stannan estana:stanna germa plumba estiba:stiba
  bisma iodano:iodane iodan bromano:bromane broman clorano:chlorane cloran:chloran fluorano:fluorane fluoran
  cloranio:chloranium bromanio:bromanium iodanio:iodanium fluoranio:fluoranium
  iodol:iodole clorol:chlorole bromol:bromole iodinano:iodinane bromirano:bromirane benziodol:benziodole
  benziodoxol:benziodoxole benziodadioxepina:benziodadioxepine benzodioxagermol:benzodioxagermole
  benzodioxabismol:benzodioxabismole benzoxabismol:benzoxabismole benzodioxaplumbepina:benzodioxaplumbepine
  benzoxadiarsepina:benzoxadiarsepine benzoxazafosfol:benzoxazaphosphole diazadifosfinina:diazadiphosphinine
  triazafosfinina:triazaphosphinine estanolano:stannolane estanolan:stannolan germol:germole
  germolano:germolane germina:germine germolan arsina:arsine acridarsina:acridarsine arsantridina:arsanthridine
  isoarsindol:isoarsindole isoarsinolina:isoarsinoline arsantreno:arsanthrene fenoxarsinina:phenoxarsinine
  fenoxestibinina:phenoxastibinine tetrafen:tetraphen pirilio:pyrylium tiopirilio:thiopyrylium
  selenopirilio:selenopyrylium teluropirilio:telluropyrylium xantilio:xanthylium tioxantilio:thioxanthylium
  selenoxantilio:selenoxanthylium teluroxantilio:telluroxanthylium hidrazinio:hydrazinium
  ato:ate ito:ite sulfam sulfamo silic hiposulfur:hyposulfur perclor:perchlor perbrom perfluor period fluor
  carbohidrazon:carbohydrazon carbohidrazonohidrazida:carbohydrazonohydrazide
  carbohidrazonamida:carbohydrazonamide enimid enimidato:enimidate
  estanoxano:stannoxane estanetano:stannethane estanilideno:stannylidene germilideno:germylidene
  plumbilideno:plumbylidene germinano:germinane germoxano:germoxane oxantreno:oxanthrene
  arsinolizina:arsinolizine fenazarsinina:phenazarsinine fenotiarsinina:phenothiarsinine
  oxidano:oxidane cianatoborono:cyanatoborono cianico:cyanic
`;
for (const entry of WORDS.split(/\s+/)) if (entry) add(...entry.split(':'));
// The word of an organyl or acyl group ends in "a" (acetato de etila, cloreto de formila).
for (const [portuguese, english] of [...MORPHEMES])
  if (portuguese.endsWith('il') && !MORPHEMES.has(portuguese + 'a')) add(portuguese + 'a', english);

/* Bond letters of fusion names ([cd], [jklm]). */
export const isFusionLetters = run =>
  ['ija', 'mna', 'as', 'ar'].includes(run) ||
  [...run].every((letter, k) => !k || Math.abs(letter.charCodeAt(0) - run.charCodeAt(k - 1)) === 1);
/* The function that divides a run of letters into elements of `vocabulary` (a Map by element): the fewest
   and then the longest first; null when it cannot be divided. */
export function dividerInto(vocabulary) {
  const divided = new Map();
  return run => {
    if (divided.has(run)) return divided.get(run);
    const best = Array(run.length + 1).fill(null);
    best[run.length] = [];
    for (let start = run.length - 1; start >= 0; start--)
      for (let end = run.length; end > start; end--) {
        const rest = best[end];
        if (!rest || !vocabulary.has(run.slice(start, end))) continue;
        if (!best[start] || rest.length + 1 < best[start].length)
          best[start] = [run.slice(start, end), ...rest];
      }
    divided.set(run, best[0]);
    return best[0];
  };
}
