import { MAX_BONDS, MAX_LAYOUT_ATOMS, MAX_SEARCH_CHARS, norm } from "./constants.js";
import { findRings } from "./graph.js";
import { implicitH } from "./chemistry.js";

export function createNomenclature({ChargeModel,MoleculeIO}) {
/* ================= Nomenclatura IUPAC local =================
   Parser e gerador compartilham dados de cadeias, locantes, substituintes e sufixos.
   Grafos ou padrões ainda não cobertos retornam null, sem forçar um palpite. */
const IUPAC_ROOTS=[['icos',20],['eicos',20],['nonadec',19],['octadec',18],['heptadec',17],['hexadec',16],['pentadec',15],['tetradec',14],['tridec',13],['dodec',12],['undec',11],['dec',10],['non',9],['oct',8],['hept',7],['hex',6],['pent',5],['but',4],['prop',3],['et',2],['met',1]];
const IUPAC_STEMS={1:'met',2:'et',3:'prop',4:'but',5:'pent',6:'hex',7:'hept',8:'oct',9:'non',10:'dec',11:'undec',12:'dodec',13:'tridec',14:'tetradec',15:'pentadec',16:'hexadec',17:'heptadec',18:'octadec',19:'nonadec',20:'icos'};
const IUPAC_PREFIXES={
  metil:'metil',methyl:'metil',etil:'etil',ethyl:'etil',propil:'propan-1-il',propyl:'propan-1-il',
  hidroxi:'hidroxi',hydroxy:'hidroxi',amino:'amino',fluoro:'fluoro',cloro:'cloro',chloro:'cloro',bromo:'bromo',iodo:'iodo',
  oxo:'oxo',metoxi:'metoxi',methoxy:'metoxi',etoxi:'etoxi',ethoxy:'etoxi',propoxi:'propoxi',propoxy:'propoxi',butoxi:'butoxi',butoxy:'butoxi',pentoxi:'pentoxi',pentoxy:'pentoxi',
  sulfanil:'sulfanil',sulfanyl:'sulfanil',sulfinil:'sulfinil',sulfinyl:'sulfinil',sulfonil:'sulfonil',sulfonyl:'sulfonil',sulfo:'sulfo',sulfino:'sulfino',
  hidroperoxi:'hidroperoxi',hydroperoxy:'hidroperoxi',
  carbonoperoxoil:'carbonoperoxoil',carbonoperoxoyl:'carbonoperoxoil',hydroperoxycarbonyl:'carbonoperoxoil',
  imino:'imino',phosphono:'fosfono',fosfono:'fosfono',nitro:'nitro',sulfamoil:'sulfamoil',sulfamoyl:'sulfamoil',acetamido:'acetamido',fenil:'fenil',phenyl:'fenil'
};
const IUPAC_ENGLISH_STEMS=Object.freeze([
  ['meth','met'],['eth','et'],['prop','prop'],['but','but'],['pent','pent'],['hex','hex'],['hept','hept'],['oct','oct'],['non','non'],['dec','dec'],
  ['undec','undec'],['dodec','dodec'],['tridec','tridec'],['tetradec','tetradec'],['pentadec','pentadec'],['hexadec','hexadec'],
  ['heptadec','heptadec'],['octadec','octadec'],['nonadec','nonadec'],['eicos','icos'],['icos','icos']
]);
const IUPAC_ENGLISH_TRANSLATIONS=Object.freeze([
  ...IUPAC_ENGLISH_STEMS.flatMap(([english,localized])=>[
    [english+'anoyl',localized+'anoil'],[english+'anamide',localized+'anamida'],
    [english+'ane',localized+'ano'],[english+'an',localized+'an'],[english+'ene',localized+'eno'],[english+'yne',localized+'ino']
  ]),
  ['acetamide','etanamida'],['formamide','metanamida'],['acetyl','etanoil'],['formyl','metanoil'],
  ['hydroperoxycarbonyl','carbonoperoxoil'],['carbonoperoxoyl','carbonoperoxoil'],['sulfanyl','sulfanil'],['sulfinyl','sulfinil'],['sulfonyl','sulfonil'],['hydroperoxy','hidroperoxi'],['peroxy','peroxi'],['hydroxy','hidroxi'],['methoxy','metoxi'],['ethoxy','etoxi'],
  ['methyl','metil'],['ethyl','etil'],['propyl','propan-1-il'],['phenyl','fenil'],['phenol','fenol'],['benzene','benzeno'],['cyclo','ciclo'],['thia','tia'],
  ['carboxylicacid','carboxilico'],['carboperoxoicacid','carboperoxoico'],['peroxoicacid','peroxoico'],['sulfonicacid','sulfonico'],['sulfinicacid','sulfinico'],['phosphonicacid','fosfonico'],['sulfamoyl','sulfamoil'],
  ['oicacid','oico'],['hydrazide','hidrazida'],['amine','amina'],['amide','amida'],['nitrile','nitrila'],['thiol','tiol'],['one','ona'],['-ene','-eno'],['-yne','-ino']
].sort((left,right)=>right[0].length-left[0].length));
function normalizeEnglishIUPACName(name){
  const source=norm(name).replace(/\s+/g,'').replace(/[’']/g,'′');let normalized='';
  for(let cursor=0;cursor<source.length;){
    const translation=IUPAC_ENGLISH_TRANSLATIONS.find(([token])=>source.startsWith(token,cursor));
    if(translation){normalized+=translation[1];cursor+=translation[0].length;}
    else normalized+=source[cursor++];
  }
  return normalized;
}
const IUPAC_AMINO_PREFIXES=Object.create(null);
const IUPAC_AZANILILIDENO_PREFIXES=Object.create(null);
const IUPAC_ALKOXY_PREFIXES=Object.create(null);
const IUPAC_PEROXY_PREFIXES=Object.create(null);
const IUPAC_SULFUR_SUBSTITUENTS=Object.create(null);
const IUPAC_SULFUR_ACYL_SUBSTITUENTS=Object.create(null);
function composeAminoPrefixName(alkylNames){
  const groups=alkylNames.slice().sort(comparePrefixNames),same=groups.every(name=>name===groups[0]);
  const simple=groups.every(name=>name==='metil'||name==='etil');
  return groups.length===1?groups[0]+'amino':same?(simple?'di'+groups[0]+'amino':'bis('+groups[0]+')amino'):groups.join('')+'amino';
}
function registerAminoPrefix(alkylNames){
  const groups=alkylNames.slice().sort(comparePrefixNames),name=composeAminoPrefixName(groups);
  IUPAC_AMINO_PREFIXES[name]=groups;
  IUPAC_PREFIXES[name.replace(/[^a-z0-9]/g,'')]=name;
  return name;
}
function registerAzanililidenoPrefix(alkylName){
  if(!alkylName)return null;
  const name=alkylName+'azanililideno';
  IUPAC_AZANILILIDENO_PREFIXES[name]=alkylName;
  IUPAC_PREFIXES[name.replace(/[^a-z0-9]/g,'')]=name;
  return name;
}
function alkoxyPrefixName(length,attachment){
  const stem=IUPAC_STEMS[length];if(!stem||!Number.isInteger(attachment)||attachment<1||attachment>length)return null;
  return length===1?'metoxi':length===2?'etoxi':attachment===1?stem+'oxi':stem+'an-'+attachment+'-iloxi';
}
function registerPeroxyPrefix(alkylName){
  if(!parseAlkylPrefixName(alkylName))return null;
  const name=alkylName+'peroxi';
  IUPAC_PEROXY_PREFIXES[name]=alkylName;
  IUPAC_PREFIXES[name.replace(/-/g,'')]=name;
  return name;
}
function prefixAlphaKey(name){
  return String(name).normalize('NFD').replace(/[\u0300-\u036f]/g,'').toLowerCase()
    .replace(/^\(?\d+(?:,\d+)*-/,'').replace(/[()\[\]{}]/g,'').replace(/[\d\s-]/g,'');
}
function comparePrefixNames(a,b){
  const byLetters=prefixAlphaKey(a).localeCompare(prefixAlphaKey(b),'pt');if(byLetters)return byLetters;
  const aLocants=(String(a).match(/\d+/g)||[]).map(Number),bLocants=(String(b).match(/\d+/g)||[]).map(Number);
  for(let i=0;i<Math.max(aLocants.length,bLocants.length);i++){
    const difference=(aLocants[i]??Infinity)-(bLocants[i]??Infinity);if(difference)return difference;
  }
  return String(a).localeCompare(String(b),'pt');
}
const IUPAC_ALKYL_PREFIXES=Object.create(null);
for(const[lengthText,stem]of Object.entries(IUPAC_STEMS)){
  const length=+lengthText;
  for(let attachment=1;attachment<=length;attachment++){
    const name=stem+'an-'+attachment+'-il';
    IUPAC_PREFIXES[name.replace(/-/g,'')]=name;
    IUPAC_ALKYL_PREFIXES[name]={length,attachment};
    const alkoxy=alkoxyPrefixName(length,attachment);
    IUPAC_PREFIXES[alkoxy.replace(/-/g,'')]=alkoxy;
    IUPAC_ALKOXY_PREFIXES[alkoxy]={length,attachment};
    registerPeroxyPrefix(length===1?'metil':length===2?'etil':name);
    if(attachment===1)IUPAC_PREFIXES[(length===1?'methoxy':length===2?'ethoxy':stem+'oxy')]=alkoxy;
    for(const[oxoCount,suffix]of [[0,'sulfanil'],[1,'sulfinil'],[2,'sulfonil']]){
      const sulfurPrefix=(length===1?'metil':length===2?'etil':name)+suffix;
      IUPAC_PREFIXES[sulfurPrefix.replace(/-/g,'')]=sulfurPrefix;
      IUPAC_SULFUR_SUBSTITUENTS[sulfurPrefix]={length,attachment,oxoCount};
      if(attachment===1){const english=(length===1?'methyl':length===2?'ethyl':stem+'yl')+(oxoCount===0?'sulfanyl':oxoCount===1?'sulfinyl':'sulfonyl');IUPAC_PREFIXES[english]=sulfurPrefix;}
    }
    if(attachment<=Math.ceil(length/2))for(const[oxoCount,suffix]of [[1,'sulfinil'],[2,'sulfonil']]){
      const acylPrefix=stem+'ano'+(attachment===1?'':'-'+attachment)+suffix;
      IUPAC_PREFIXES[acylPrefix.replace(/-/g,'')]=acylPrefix;
      IUPAC_SULFUR_ACYL_SUBSTITUENTS[acylPrefix]={length,attachment,oxoCount};
    }
  }
}
const IUPAC_ALKYLIDENE_PREFIXES=Object.create(null);
function alkylidenePrefixName(length,attachment){
  const stem=IUPAC_STEMS[length];if(!stem||!Number.isInteger(attachment)||attachment<1||attachment>length)return null;
  if(length===1)return'metilideno';
  if(length===2)return'etilideno';
  return attachment===1?stem+'ilideno':stem+'an-'+attachment+'-ilideno';
}
for(const[lengthText,stem]of Object.entries(IUPAC_STEMS)){
  const length=+lengthText;
  for(let attachment=1;attachment<=length;attachment++){
    const preferredAttachment=Math.min(attachment,length+1-attachment),name=alkylidenePrefixName(length,preferredAttachment);
    IUPAC_ALKYLIDENE_PREFIXES[name]={length,attachment:preferredAttachment};
    IUPAC_PREFIXES[name.replace(/-/g,'')]=name;
    const english=length===1?'methylidene':length===2?'ethylidene':preferredAttachment===1?stem+'ylidene':stem+'an-'+preferredAttachment+'-ylidene';
    IUPAC_PREFIXES[english.replace(/-/g,'')]=name;
    if(length===1)IUPAC_PREFIXES.methanylidene=name;
  }
}
const IUPAC_AMINO_ALKYL_GROUPS=['metil','etil',...Object.keys(IUPAC_ALKYL_PREFIXES).filter(name=>name!=='metan-1-il'&&name!=='etan-1-il')];
for(const name of IUPAC_AMINO_ALKYL_GROUPS)registerAminoPrefix([name]);
for(const left of ['metil','etil'])for(const right of ['metil','etil'])if(comparePrefixNames(left,right)<=0)registerAminoPrefix([left,right]);
function aminoPrefixGroupsFromName(name){
  if(!name.endsWith('amino'))return null;
  for(const group of IUPAC_AMINO_ALKYL_GROUPS)if(composeAminoPrefixName([group])===name)return[group];
  for(let i=0;i<IUPAC_AMINO_ALKYL_GROUPS.length;i++)for(let j=i;j<IUPAC_AMINO_ALKYL_GROUPS.length;j++){
    const groups=[IUPAC_AMINO_ALKYL_GROUPS[i],IUPAC_AMINO_ALKYL_GROUPS[j]];
    if(composeAminoPrefixName(groups)===name)return groups;
  }
  return null;
}
const IUPAC_PREFIX_TOKENS=Object.keys(IUPAC_PREFIXES).sort((a,b)=>b.length-a.length).join('|');
function parsePrefixNames(raw,allowUnlocated=false){
  const complexNames=new Map();
  let source=raw.replace(/(\d+(?:,\d+)*?)-\((\d+)-(hidroxi|hydroxy|metoxi|methoxy|bromo|cloro|chloro|fluoro|iodo)-?(?:fenil|phenyl)\)/gi,(whole,outer,inner,group)=>{
    const token='zzcomplex'+complexNames.size+'zz',canonical=group.toLowerCase().replace('hydroxy','hidroxi').replace('methoxy','metoxi').replace('chloro','cloro');
    complexNames.set(token,inner+'-'+canonical+'fenil');return outer+'-'+token;
  });
  const aminoSpans=[];
  for(let start=0;start<source.length;start++)if(source[start]==='('){
    let depth=1,end=start+1;
    for(;end<source.length&&depth;end++){if(source[end]==='(')depth++;else if(source[end]===')')depth--;}
    if(depth)continue;
    const close=end-1,groups=aminoPrefixGroupsFromName(source.slice(start+1,close));
    if(groups)aminoSpans.push({start,close,groups});
  }
  for(const span of aminoSpans.reverse()){
    const token='zzcomplex'+complexNames.size+'zz';
    complexNames.set(token,registerAminoPrefix(span.groups));
    source=source.slice(0,span.start+1)+token+source.slice(span.close);
  }
  const peroxySpans=[];
  for(let start=0;start<source.length;start++)if(source[start]==='('){
    let depth=1,end=start+1;
    for(;end<source.length&&depth;end++){if(source[end]==='(')depth++;else if(source[end]===')')depth--;}
    if(depth)continue;
    const close=end-1,contents=source.slice(start+1,close);
    if(contents.includes('(')||contents.includes(')')||!contents.endsWith('peroxi'))continue;
    const alkylName=contents.slice(0,-'peroxi'.length);
    if(parseAlkylPrefixName(alkylName))peroxySpans.push({start,close,alkylName});
  }
  for(const span of peroxySpans.reverse()){
    const token='zzcomplex'+complexNames.size+'zz',name=registerPeroxyPrefix(span.alkylName);
    if(!name)return null;
    complexNames.set(token,name);
    source=source.slice(0,span.start)+token+source.slice(span.close+1);
  }
  const alkylSpans=[];
  for(let start=0;start<source.length;start++)if(source[start]==='('){
    let depth=1,end=start+1;
    for(;end<source.length&&depth;end++){if(source[end]==='(')depth++;else if(source[end]===')')depth--;}
    if(depth)continue;
    const close=end-1,contents=source.slice(start+1,close);
    if(contents.includes('(')||contents.includes(')'))continue;
    const parsed=parseAlkylPrefixName(contents),compoundAlkoxy=parseCompoundAlkoxyPrefixName(contents);
    if((parsed&&parsed.prefixes.length)||(compoundAlkoxy&&compoundAlkoxy.prefixes.length))alkylSpans.push({start,close,contents});
  }
  for(const span of alkylSpans.reverse()){
    const token='zzcomplex'+complexNames.size+'zz';
    complexNames.set(token,span.contents);
    source=source.slice(0,span.start)+token+source.slice(span.close+1);
  }
  source=source.replace(/-/g,'');
  const aminoNames=Object.keys(IUPAC_AMINO_PREFIXES).sort((a,b)=>b.replace(/[^a-z0-9]/g,'').length-a.replace(/[^a-z0-9]/g,'').length);
  for(const name of aminoNames){
    const token='zzcomplex'+complexNames.size+'zz',literal=name.replace(/-/g,'').replace(/[.*+?^${}()|[\]\\]/g,'\\$&');
    if(new RegExp(literal).test(source)){complexNames.set(token,name);source=source.replace(new RegExp(literal,'g'),token);}
  }
  let s=source.trim();
  if(!s)return[];
  let depth=0;for(const ch of s){if(ch==='('){if(depth)return null;depth++;}else if(ch===')'){if(!depth)return null;depth--;}}if(depth)return null;
  const tokens=[...Object.keys(IUPAC_PREFIXES),...complexNames.keys()].sort((a,b)=>b.length-a.length).join('|');
  const re=allowUnlocated?new RegExp('(\\d+(?:,\\d+)*)?((?:tetrakis|pentakis|hexakis|heptakis|octakis|nonakis|decakis|bis|tris|tetra|tri|di)?)\\(?('+tokens+')\\)?','g'):new RegExp('(\\d+(?:,\\d+)*)(tetrakis|pentakis|hexakis|heptakis|octakis|nonakis|decakis|bis|tris|tetra|tri|di)?\\(?('+tokens+')\\)?','g');
  const out=[];let last=0,m,unlocated=0;
  while((m=re.exec(s))){
    if(s.slice(last,m.index))return null;
    const hasLocants=Boolean(m[1]),mult=m[2]||'',rawName=m[3],name=complexNames.get(rawName)||IUPAC_PREFIXES[rawName];
    if(!hasLocants)unlocated++;
    const expected=mult==='di'||mult==='bis'?2:mult==='tri'||mult==='tris'?3:mult==='tetra'||mult==='tetrakis'?4:mult==='pentakis'?5:mult==='hexakis'?6:mult==='heptakis'?7:mult==='octakis'?8:mult==='nonakis'?9:mult==='decakis'?10:1;
    const locs=hasLocants?m[1].split(',').map(Number):Array(expected).fill(1);
    if(!name||locs.some(x=>!Number.isInteger(x)||x<1)||locs.length!==expected)return null;
    for(const loc of locs)out.push({loc,name});
    last=re.lastIndex;
  }
  if(s.slice(last)||unlocated&&!allowUnlocated)return null;
  Object.defineProperty(out,'hasUnlocated',{value:unlocated>0});
  return out;
}
const IUPAC_MULTIPLIERS=Object.freeze({2:'di',3:'tri',4:'tetra',5:'penta',6:'hexa',7:'hepta',8:'octa',9:'nona',10:'deca',11:'undeca',12:'dodeca',13:'trideca',14:'tetradeca',15:'pentadeca',16:'hexadeca',17:'heptadeca',18:'octadeca',19:'nonadeca',20:'icosa'});
const IUPAC_MAX_MULTIPLIER_COUNT=Math.max(...Object.keys(IUPAC_MULTIPLIERS).map(Number));
const IUPAC_SUFFIX_BY_KIND=Object.freeze({
  alcohol:{1:'ol'},thiol:{1:'tiol'},ketone:{1:'ona'},amine:{1:'amina'},imine:{1:'imina'},
  hydroperoxide:{1:'peroxol'},
  peroxyAcid:{1:'peroxoico'},
  aldehyde:{1:'al'},polyAldehyde:{1:'carbaldeido'},amide:{1:'amida'},hydrazide:{1:'hidrazida'},nitrile:{1:'onitrila'},polyacid:{1:'carboxilico'},
  sulfonicAcid:{1:'sulfonico'},sulfinicAcid:{1:'sulfinico'},phosphonicAcid:{1:'fosfonico'},
  sulfonamide:{1:'sulfonamida'},sulfinamide:{1:'sulfinamida'}
});
for(const[count,multiplier]of Object.entries(IUPAC_MULTIPLIERS)){
  const n=Number(count);
  for(const[kind,suffixes]of Object.entries(IUPAC_SUFFIX_BY_KIND)){
    if(kind==='aldehyde'&&n>2)continue;
    if(kind==='peroxyAcid'&&n>2)continue;
    suffixes[n]=kind==='alcohol'?multiplier.replace(/a$/,'')+'ol':kind==='nitrile'?multiplier+'nitrila':multiplier+suffixes[1];
  }
}
const IUPAC_SUFFIX_COUNT=Object.fromEntries(Object.entries(IUPAC_SUFFIX_BY_KIND).flatMap(([kind,suffixes])=>Object.entries(suffixes).map(([count,suffix])=>[suffix,+count])));
const IUPAC_UNSATURATION_SUFFIX_INFO=Object.create(null);
for(const[countText,multiplier]of [[1,''],...Object.entries(IUPAC_MULTIPLIERS)]){
  const count=+countText,doubleSuffix=multiplier+'en',tripleSuffix=multiplier+'in';
  IUPAC_UNSATURATION_SUFFIX_INFO[doubleSuffix]={kind:'double',count};
  IUPAC_UNSATURATION_SUFFIX_INFO[tripleSuffix]={kind:'triple',count};
}
const IUPAC_UNSATURATION_SUFFIXES=Object.keys(IUPAC_UNSATURATION_SUFFIX_INFO).sort((a,b)=>b.length-a.length).join('|');
const IUPAC_SUFFIXES=Object.keys(IUPAC_SUFFIX_COUNT).sort((a,b)=>b.length-a.length).join('|');
const IUPAC_FUNCTIONAL_GROUP_SENIORITY=Object.freeze(['acid','peroxyAcid','sulfonicAcid','sulfinicAcid','phosphonicAcid','anhydride','ester','acidHalide','amide','sulfonamide','sulfinamide','hydrazide','imide','nitrile','aldehyde','ketone','alcohol','thiol','hydroperoxide','amine','imine']);
function suffixKind(suffix){
  if(suffix.endsWith('peroxol'))return'hydroperoxide';
  if(suffix.endsWith('peroxoico'))return'peroxyAcid';
  if(suffix.endsWith('hidrazida'))return'hydrazide';
  if(suffix.endsWith('sulfonamida'))return'sulfonamide';if(suffix.endsWith('sulfinamida'))return'sulfinamide';
  if(suffix.endsWith('tiol'))return'thiol';if(suffix.endsWith('ol'))return'alcohol';if(suffix.endsWith('ona'))return'ketone';
  if(suffix.endsWith('amina'))return'amine';if(suffix.endsWith('imina'))return'imine';if(suffix.endsWith('sulfonico'))return'sulfonicAcid';if(suffix.endsWith('sulfinico'))return'sulfinicAcid';
  if(suffix.endsWith('fosfonico'))return'phosphonicAcid';if(suffix.endsWith('carboxilico'))return'polyacid';if(suffix.endsWith('carbaldeido'))return'polyAldehyde';
  if(suffix.endsWith('amida'))return'amide';if(suffix.endsWith('nitrila')||suffix.endsWith('nitrile'))return'nitrile';if(suffix.endsWith('al'))return'aldehyde';
  return null;
}
function suffixNeedsLinkingVowel(suffix){return !/^[aeiou]/i.test(suffix);}
function parseLocantList(raw,expected=null){
  const locants=raw.split(',').map(Number);
  return locants.every(x=>Number.isInteger(x)&&x>=1)&&(!expected||locants.length===expected)?locants:null;
}
function parseUnsaturation(raw,rawLocants){
  const descriptor=IUPAC_UNSATURATION_SUFFIX_INFO[raw];if(!descriptor)return null;
  const locants=parseLocantList(rawLocants,descriptor.count);
  if(!locants||new Set(locants).size!==locants.length)return null;
  return{doubles:descriptor.kind==='double'?locants:[],triples:descriptor.kind==='triple'?locants:[]};
}
function parseExtendedUnsaturationTail(tail,n,cyclic){
  let source=tail,kind=null,locants=[];
  const locatedSuffix=new RegExp('^(.*?)-(\\d+(?:,\\d+)*)-('+IUPAC_SUFFIXES+')$').exec(source);
  if(locatedSuffix){
    kind=suffixKind(locatedSuffix[3]);locants=parseLocantList(locatedSuffix[2],IUPAC_SUFFIX_COUNT[locatedSuffix[3]]);
    if(!kind||!locants)return null;source=locatedSuffix[1];
  }else{
    const directSuffixes=[['onitrila','nitrile',[1]],['nitrile','nitrile',[1]],['amida','amide',[1]],['peroxoico','peroxyAcid',[1]],['oico','acid',[1]],['al','aldehyde',[1]],['ona','ketone',cyclic?[1]:(n===3||n===4)?[2]:null]];
    let found=false;
    for(const[suffix,candidateKind,defaultLocants]of directSuffixes)if(defaultLocants&&source.endsWith(suffix)){
      kind=candidateKind;locants=defaultLocants;source=source.slice(0,-suffix.length);found=true;break;
    }
    if(!found&&source.endsWith('o'))source=source.slice(0,-1);
  }
  const group='(\\d+(?:,\\d+)*)-('+IUPAC_UNSATURATION_SUFFIXES+')';
  const match=new RegExp('^(?:a-|-)?'+group+'(?:-'+group+')?$').exec(source);if(!match)return null;
  const first=parseUnsaturation(match[2],match[1]);if(!first)return null;
  const unsaturationGroups=[first];
  if(match[3]){const second=parseUnsaturation(match[4],match[3]);if(!second)return null;unsaturationGroups.push(second);}
  if(unsaturationGroups.length===2&&Boolean(unsaturationGroups[0].doubles.length)===Boolean(unsaturationGroups[1].doubles.length))return null;
  const doubles=unsaturationGroups.flatMap(group=>group.doubles),triples=unsaturationGroups.flatMap(group=>group.triples),bondLocants=[...doubles,...triples],maximum=cyclic?n:n-1;
  if(new Set(bondLocants).size!==bondLocants.length||bondLocants.some(loc=>loc<1||loc>maximum))return null;
  return{kind,doubles,triples,locants};
}
function parseParentTail(tail,n,cyclic){
  if(tail==='ano'||tail==='ane')return{kind:null,doubles:[],triples:[],locants:[]};
  if(cyclic&&tail==='anocarbohidrazida')return{kind:'ringHydrazide',doubles:[],triples:[],locants:[1]};
  if(cyclic&&tail.endsWith('hidrazida'))return null;
  if(cyclic&&tail==='anocarboxilico')return{kind:'ringacid',doubles:[],triples:[],locants:[1]};
  if(cyclic&&tail==='anocarboperoxoico')return{kind:'ringPeroxyAcid',doubles:[],triples:[],locants:[1]};
  if(cyclic&&tail==='anocarbaldeido')return{kind:'ringaldehyde',doubles:[],triples:[],locants:[1]};
  if(cyclic&&tail==='anocarboxamida')return{kind:'ringamide',doubles:[],triples:[],locants:[1]};
  if(tail==='anossulfonico')return{kind:'sulfonicAcid',doubles:[],triples:[],locants:[1]};
  if(tail==='anossulfinico')return{kind:'sulfinicAcid',doubles:[],triples:[],locants:[1]};
  if(tail==='anoicacid')return{kind:'acid',doubles:[],triples:[],locants:[1]};
  const acidMultiples=/^an(o?di)?oico$/.exec(tail);
  if(acidMultiples){const count=acidMultiples[1]?2:1;if(count>n)return null;return{kind:'acid',doubles:[],triples:[],locants:count===1?[1]:[1,n]};}
  if(tail==='anal'||tail==='analdehyde')return{kind:'aldehyde',doubles:[],triples:[],locants:[1]};
  if(tail==='anamida'||tail==='anamide')return{kind:'amide',doubles:[],triples:[],locants:[1]};
  if(tail==='anonitrila'||tail==='anenitrile')return{kind:'nitrile',doubles:[],triples:[],locants:[1]};
  let nitrileUnsaturation=new RegExp('^(?:a-|-)?(\\d+(?:,\\d+)*?)-('+IUPAC_UNSATURATION_SUFFIXES+')(?:onitrila|enitrila|enitrile|nitrila|nitrile)$').exec(tail);
  if(nitrileUnsaturation){const uns=parseUnsaturation(nitrileUnsaturation[2],nitrileUnsaturation[1]);return uns?{kind:'nitrile',...uns,locants:[1]}:null;}
  let m=new RegExp('^ano-(\\d+(?:,\\d+)*?)-('+IUPAC_SUFFIXES+')$').exec(tail);
  if(m&&suffixNeedsLinkingVowel(m[2])){const locants=parseLocantList(m[1],IUPAC_SUFFIX_COUNT[m[2]]);if(!locants)return null;return{kind:suffixKind(m[2]),doubles:[],triples:[],locants};}
  m=new RegExp('^an-(\\d+(?:,\\d+)*?)-('+IUPAC_SUFFIXES+')$').exec(tail);
  if(m){const locants=parseLocantList(m[1],IUPAC_SUFFIX_COUNT[m[2]]);if(!locants)return null;return{kind:suffixKind(m[2]),doubles:[],triples:[],locants};}
  m=new RegExp('^ano-(\\d+(?:,\\d+)*?)-(ol|diol|triol|tetrol|pentol)$').exec(tail);
  if(m){const locants=parseLocantList(m[1],IUPAC_SUFFIX_COUNT[m[2]]);if(!locants)return null;return{kind:'alcohol',doubles:[],triples:[],locants};}
  m=new RegExp('^an(o?)-?('+IUPAC_SUFFIXES+')$').exec(tail);
  if(m){
    const kind=suffixKind(m[2]),suffixCount=IUPAC_SUFFIX_COUNT[m[2]];
    if(suffixCount!==1&&!(kind==='peroxyAcid'&&suffixCount===2))m=null;
  }
  if(m){
    const kind=suffixKind(m[2]),suffixCount=IUPAC_SUFFIX_COUNT[m[2]];
    const locants=kind==='peroxyAcid'&&suffixCount===2?n>1?[1,n]:null:kind==='ketone'?(cyclic?[1]:(n===3||n===4)?[2]:null):[1];
    const unambiguousOmittedLocant=parentIsVertexTransitive(n,cyclic,[],[],[]);
    const omittedLocantAllowed=!m[1]||kind==='thiol'&&unambiguousOmittedLocant||kind==='hydroperoxide'&&unambiguousOmittedLocant||['sulfonamide','sulfinamide'].includes(kind)&&unambiguousOmittedLocant||kind==='hydrazide'||kind==='peroxyAcid';
    if(omittedLocantAllowed&&locants)return{kind,doubles:[],triples:[],locants};
  }
  m=new RegExp('^(?:a-|-)?(\\d+(?:,\\d+)*?)-('+IUPAC_UNSATURATION_SUFFIXES+')(?:o)?(?:-(\\d+(?:,\\d+)*?)-('+IUPAC_SUFFIXES+'))?$').exec(tail);
  if(m){
    const uns=parseUnsaturation(m[2],m[1]);if(!uns)return null;
    if(m[4]&&!m[3])return null;
    const locants=m[4]?parseLocantList(m[3],IUPAC_SUFFIX_COUNT[m[4]]):[];
    if(m[4]&&!locants)return null;
    return{kind:m[4]?suffixKind(m[4]):null,...uns,locants};
  }
  m=new RegExp('^(?:a-|-)?(\\d+(?:,\\d+)*?)-('+IUPAC_UNSATURATION_SUFFIXES+')oico$').exec(tail);
  if(m){const uns=parseUnsaturation(m[2],m[1]);return uns?{kind:'acid',...uns,locants:[1]}:null;}
  m=new RegExp('^(?:a-|-)?(\\d+(?:,\\d+)*?)-('+IUPAC_UNSATURATION_SUFFIXES+')al$').exec(tail);
  if(m){const uns=parseUnsaturation(m[2],m[1]);return uns?{kind:'aldehyde',...uns,locants:[1]}:null;}
  m=new RegExp('^(?:a-)?(\\d+(?:,\\d+)*?)('+IUPAC_UNSATURATION_SUFFIXES+')o?$').exec(tail);
  if(m){const uns=parseUnsaturation(m[2],m[1]);return uns?{kind:null,...uns,locants:[]}:null;}
  if(tail==='adieno'||tail==='a-1,3-dieno')return{kind:null,doubles:[1,3],triples:[],locants:[]};
  if(tail==='eno'&&(n<=3||cyclic))return{kind:null,doubles:[1],triples:[],locants:[]};
  if(tail==='ino'&&(n<=3||cyclic))return{kind:null,doubles:[],triples:[1],locants:[]};
  const extended=parseExtendedUnsaturationTail(tail,n,cyclic);if(extended)return extended;
  return null;
}
function compareNumberingScores(a,b){for(let i=0;i<Math.max(a.length,b.length);i++){const d=(a[i]??Infinity)-(b[i]??Infinity);if(d)return d;}return 0;}
const CIP_NUMBERING_PREFERENCE=Object.freeze({Z:0,R:0,M:0,r:0,E:1,S:1,P:1,s:1});
function stereochemicalDescriptorScore(descriptors){
  return descriptors.map(descriptor=>({priority:descriptor.priority===undefined?CIP_NUMBERING_PREFERENCE[descriptor.kind]:descriptor.priority,loc:descriptor.loc}))
    .filter(descriptor=>Number.isInteger(descriptor.loc)&&descriptor.priority!==undefined)
    .sort((a,b)=>a.priority-b.priority||a.loc-b.loc)
    .flatMap(descriptor=>[descriptor.priority,descriptor.loc]);
}
function stereochemicalNumberingScore(descriptors,atomMap,bondMap){
  const mapped=[];
  for(const descriptor of descriptors){
    if(!Number.isInteger(descriptor.loc)||CIP_NUMBERING_PREFERENCE[descriptor.kind]===undefined)continue;
    const loc=(descriptor.kind==='E'||descriptor.kind==='Z'?bondMap:atomMap).get(descriptor.loc);
    if(Number.isInteger(loc))mapped.push({priority:CIP_NUMBERING_PREFERENCE[descriptor.kind],loc});
  }
  return stereochemicalDescriptorScore(mapped);
}
function comparePrefixLocantTokens(a,b){
  const key=locant=>{
    const text=String(locant).trim();
    if(/^[a-z]$/i.test(text))return{rank:1,value:text.toUpperCase()};
    if(/^\d+$/.test(text))return{rank:3,value:Number(text)};
    return{rank:2,value:text};
  };
  const left=key(a),right=key(b),rankDifference=left.rank-right.rank;
  if(rankDifference)return rankDifference;
  if(left.value===right.value)return 0;
  if(typeof left.value==='number'&&typeof right.value==='number')return left.value-right.value;
  return String(left.value).localeCompare(String(right.value),'pt');
}
function comparePrefixLocants(a,b){
  const left=Array.isArray(a)?a:[a],right=Array.isArray(b)?b:[b];
  for(let i=0;i<Math.min(left.length,right.length);i++){
    const difference=comparePrefixLocantTokens(left[i],right[i]);if(difference)return difference;
  }
  return left.length-right.length;
}
function numberingScore(parent,prefixes,n,atomMap,bondMap,ignoreUnsaturation=false){
  const atomLoc=loc=>atomMap.get(loc),bondLoc=loc=>bondMap.get(loc);
  const suffix=(parent.locants||[]).map(atomLoc).sort((a,b)=>a-b);
  const unsaturation=ignoreUnsaturation?[]:[...(parent.doubles||[]),...(parent.triples||[])].map(bondLoc).sort((a,b)=>a-b);
  const doubleUnsaturation=ignoreUnsaturation?[]:(parent.doubles||[]).map(bondLoc).sort((a,b)=>a-b);
  const groups=new Map();for(const p of prefixes){if(!groups.has(p.name))groups.set(p.name,[]);groups.get(p.name).push(atomLoc(p.loc));}
  const names=[...groups.keys()].sort(comparePrefixNames),allLocants=[...groups.values()].flat().sort((a,b)=>a-b);
  const firstPrefix=names.length?groups.get(names[0]).sort((a,b)=>a-b):[];
  return[...suffix,0,...unsaturation,0,...doubleUnsaturation,0,...allLocants,0,...firstPrefix];
}
function hasPreferredNumbering(parent,prefixes,n,cyclic,ignoreUnsaturation=false,stereoDescriptors=[]){
  const atomIdentity=new Map(Array.from({length:n},(_,i)=>[i+1,i+1]));
  const bondIdentity=new Map(Array.from({length:n-1+(cyclic?1:0)},(_,i)=>[i+1,i+1]));
  const baseline=numberingScore(parent,prefixes,n,atomIdentity,bondIdentity,ignoreUnsaturation),baselineStereo=stereochemicalNumberingScore(stereoDescriptors,atomIdentity,bondIdentity),maps=[];
  if(cyclic){
    for(let start=0;start<n;start++)for(const direction of [1,-1]){
      const atomMap=new Map();for(let pos=1;pos<=n;pos++)atomMap.set(((start+direction*(pos-1)+n*2)%n)+1,pos);
      const bondMap=new Map();for(let loc=1;loc<=n;loc++){const a=atomMap.get(loc),b=atomMap.get(loc===n?1:loc+1);bondMap.set(loc,Math.abs(a-b)===1?Math.min(a,b):n);}
      maps.push([atomMap,bondMap]);
    }
  }else{
    const atomMap=new Map(Array.from({length:n},(_,i)=>[i+1,n-i]));
    const bondMap=new Map(Array.from({length:Math.max(0,n-1)},(_,i)=>[i+1,n-i-1]));
    maps.push([atomMap,bondMap]);
  }
  return maps.every(([atomMap,bondMap])=>{
    const structural=compareNumberingScores(numberingScore(parent,prefixes,n,atomMap,bondMap,ignoreUnsaturation),baseline);
    return structural>0||structural===0&&compareNumberingScores(stereochemicalNumberingScore(stereoDescriptors,atomMap,bondMap),baselineStereo)>=0;
  });
}
function validNamedParent(parent,n,cyclic){
  const maxBond=n-1+(cyclic?1:0),allBonds=[...(parent.doubles||[]),...(parent.triples||[])];
  if(allBonds.some(x=>!Number.isInteger(x)||x<1||x>maxBond)||new Set(parent.doubles||[]).size!==(parent.doubles||[]).length||new Set(parent.triples||[]).size!==(parent.triples||[]).length)return false;
  if((parent.doubles||[]).some(x=>(parent.triples||[]).includes(x)))return false;
  if((parent.locants||[]).some(x=>!Number.isInteger(x)||x<1||x>n))return false;
  if(parent.kind==='ketone'&&!cyclic&&(parent.locants||[]).some(x=>x<=1||x>=n))return false;
  return true;
}
function hasLongestNamedParent(parent,prefixes,n,cyclic){
  if(cyclic)return true;
  const simpleAlkyls={metil:{length:1,attachment:1},etil:{length:2,attachment:1}},suffixLocants=parent.locants||[];
  for(const p of prefixes){const branch=parseAlkylPrefixName(p.name)||IUPAC_ALKYL_PREFIXES[p.name]||simpleAlkyls[p.name];if(!branch)continue;
    const leftKeepsSuffix=suffixLocants.every(loc=>loc<=p.loc),rightKeepsSuffix=suffixLocants.every(loc=>loc>=p.loc);
    if(leftKeepsSuffix&&branch.attachment+p.loc>n)return false;
    if(rightKeepsSuffix&&branch.length-branch.attachment+1+n-p.loc+1>n)return false;
  }
  return true;
}
function addNameAtom(g,el){if(g.atoms.length>=MAX_LAYOUT_ATOMS)throw new Error('A estrutura está limitada a '+MAX_LAYOUT_ATOMS+' átomos.');const i=g.atoms.length;g.atoms.push({el,q:0,x:0,y:0});return i;}
function addNameBond(g,a,b,o=1){if(g.bonds.length>=MAX_BONDS)throw new Error('A estrutura está limitada a '+MAX_BONDS+' ligações.');g.bonds.push({a,b,o});}
function setNamedBondOrder(g,a,b,o){const bond=g.bonds.find(edge=>edge.a===a&&edge.b===b||edge.a===b&&edge.b===a);if(!bond)return false;bond.o=o;return true;}
function addNamedPrefix(g,at,name){
  const aryl=/^(?:(\d+)-)?(hidroxi|metoxi|bromo|cloro|fluoro|iodo)?fenil$/.exec(name);
  if(aryl||name==='fenil'){
    const ring=Array.from({length:6},()=>addNameAtom(g,'C'));
    addNameBond(g,at,ring[0]);
    for(let i=0;i<6;i++)addNameBond(g,ring[i],ring[(i+1)%6],i%2===0?2:1);
    if(aryl&&aryl[2]){
      const loc=+(aryl[1]||'1'),atom=ring[(loc-1)%6];
      if(!Number.isInteger(loc)||loc<1||loc>6)throw new Error('Locante interno inválido no substituinte fenil.');
      if(aryl[2]==='hidroxi'){const o=addNameAtom(g,'O');addNameBond(g,atom,o);}
      else if(aryl[2]==='metoxi'){const o=addNameAtom(g,'O'),c=addNameAtom(g,'C');addNameBond(g,atom,o);addNameBond(g,o,c);}
      else{const el={bromo:'Br',cloro:'Cl',fluoro:'F',iodo:'I'}[aryl[2]],x=addNameAtom(g,el);addNameBond(g,atom,x);}
    }
    return;
  }
  if(name==='acetamido'){
    const n=addNameAtom(g,'N'),carbonyl=addNameAtom(g,'C'),oxo=addNameAtom(g,'O'),methyl=addNameAtom(g,'C');
    addNameBond(g,at,n);addNameBond(g,n,carbonyl);addNameBond(g,carbonyl,oxo,2);addNameBond(g,carbonyl,methyl);return;
  }
  if(name==='sulfamoil'){
    const sulfur=addNameAtom(g,'S'),nitrogen=addNameAtom(g,'N');addNameBond(g,at,sulfur);addNameBond(g,sulfur,nitrogen);
    for(let i=0;i<2;i++){const oxo=addNameAtom(g,'O');addNameBond(g,sulfur,oxo,2);}return;
  }
  if(IUPAC_AMINO_PREFIXES[name]){
    const nitrogen=addNameAtom(g,'N');addNameBond(g,at,nitrogen);
    for(const alkylName of IUPAC_AMINO_PREFIXES[name])addNamedPrefix(g,nitrogen,alkylName);
    return;
  }
  if(IUPAC_AZANILILIDENO_PREFIXES[name]){
    const nitrogen=addNameAtom(g,'N');addNameBond(g,at,nitrogen,2);
    addNamedPrefix(g,nitrogen,IUPAC_AZANILILIDENO_PREFIXES[name]);
    return;
  }
  if(IUPAC_PEROXY_PREFIXES[name]){
    const alkyl=parseAlkylPrefixName(IUPAC_PEROXY_PREFIXES[name]);if(!alkyl)throw new Error('Grupo alquilperoxi inválido.');
    const first=addNameAtom(g,'O'),second=addNameAtom(g,'O'),chain=Array.from({length:alkyl.length},()=>addNameAtom(g,'C'));
    addNameBond(g,at,first);addNameBond(g,first,second);addNameBond(g,second,chain[alkyl.attachment-1]);
    for(let i=1;i<chain.length;i++)addNameBond(g,chain[i-1],chain[i]);
    for(const prefix of alkyl.prefixes)addNamedPrefix(g,chain[prefix.loc-1],prefix.name);
    return;
  }
  const alkyl=IUPAC_ALKYL_PREFIXES[name];
  if(alkyl){const chain=Array.from({length:alkyl.length},()=>addNameAtom(g,'C'));
    for(let i=1;i<chain.length;i++)addNameBond(g,chain[i-1],chain[i]);
    addNameBond(g,at,chain[alkyl.attachment-1]);
    return;
  }
  const systematicAlkyl=parseAlkylPrefixName(name);
  if(systematicAlkyl&&(systematicAlkyl.length>2||systematicAlkyl.prefixes.length)){
    const chain=Array.from({length:systematicAlkyl.length},()=>addNameAtom(g,'C'));
    for(let i=1;i<chain.length;i++)addNameBond(g,chain[i-1],chain[i]);
    addNameBond(g,at,chain[systematicAlkyl.attachment-1]);
    for(const prefix of systematicAlkyl.prefixes)addNamedPrefix(g,chain[prefix.loc-1],prefix.name);
    return;
  }
  const alkylidene=IUPAC_ALKYLIDENE_PREFIXES[name];
  if(alkylidene){const chain=Array.from({length:alkylidene.length},()=>addNameAtom(g,'C'));
    for(let i=1;i<chain.length;i++)addNameBond(g,chain[i-1],chain[i]);
    addNameBond(g,at,chain[alkylidene.attachment-1],2);
    return;
  }
  if(name==='metil'){const a=addNameAtom(g,'C');addNameBond(g,at,a);return;}
  if(name==='etil'){let prev=at;for(let i=0;i<2;i++){const a=addNameAtom(g,'C');addNameBond(g,prev,a);prev=a;}return;}
  if(name==='hidroxi'){const a=addNameAtom(g,'O');addNameBond(g,at,a);return;}
  if(name==='hidroperoxi'){const first=addNameAtom(g,'O'),terminal=addNameAtom(g,'O');addNameBond(g,at,first);addNameBond(g,first,terminal);return;}
  if(name==='carbonoperoxoil'){
    const carbonyl=addNameAtom(g,'C'),oxo=addNameAtom(g,'O'),proximal=addNameAtom(g,'O'),terminal=addNameAtom(g,'O');
    addNameBond(g,at,carbonyl);addNameBond(g,carbonyl,oxo,2);addNameBond(g,carbonyl,proximal);addNameBond(g,proximal,terminal);return;
  }
  if(name==='amino'){const a=addNameAtom(g,'N');addNameBond(g,at,a);return;}
  if(name==='imino'){const a=addNameAtom(g,'N');addNameBond(g,at,a,2);return;}
  if(name==='oxo'){const a=addNameAtom(g,'O');addNameBond(g,at,a,2);return;}
  if(name==='fosfono'){
    const phosphorus=addNameAtom(g,'P'),oxo=addNameAtom(g,'O'),hydroxy1=addNameAtom(g,'O'),hydroxy2=addNameAtom(g,'O');
    addNameBond(g,at,phosphorus);addNameBond(g,phosphorus,oxo,2);addNameBond(g,phosphorus,hydroxy1);addNameBond(g,phosphorus,hydroxy2);return;
  }
  if(IUPAC_ALKOXY_PREFIXES[name]){
    const{length,attachment}=IUPAC_ALKOXY_PREFIXES[name],o=addNameAtom(g,'O'),chain=Array.from({length},()=>addNameAtom(g,'C'));
    addNameBond(g,at,o);addNameBond(g,o,chain[attachment-1]);
    for(let i=1;i<chain.length;i++)addNameBond(g,chain[i-1],chain[i]);
    return;
  }
  const compoundAlkoxy=parseCompoundAlkoxyPrefixName(name);
  if(compoundAlkoxy){
    const{length,attachment,prefixes}=compoundAlkoxy,o=addNameAtom(g,'O'),chain=Array.from({length},()=>addNameAtom(g,'C'));
    addNameBond(g,at,o);addNameBond(g,o,chain[attachment-1]);
    for(let i=1;i<chain.length;i++)addNameBond(g,chain[i-1],chain[i]);
    for(const prefix of prefixes)addNamedPrefix(g,chain[prefix.loc-1],prefix.name);
    return;
  }
  if(name==='sulfanil'){const sulfur=addNameAtom(g,'S');addNameBond(g,at,sulfur);return;}
  if(name==='sulfo'||name==='sulfino'){
    const sulfur=addNameAtom(g,'S'),oxoCount=name==='sulfo'?2:1;addNameBond(g,at,sulfur);
    for(let i=0;i<oxoCount;i++){const oxygen=addNameAtom(g,'O');addNameBond(g,sulfur,oxygen,2);}
    const hydroxy=addNameAtom(g,'O');addNameBond(g,sulfur,hydroxy);return;
  }
  if(IUPAC_SULFUR_SUBSTITUENTS[name]){
    const{length,attachment,oxoCount}=IUPAC_SULFUR_SUBSTITUENTS[name],sulfur=addNameAtom(g,'S'),chain=Array.from({length},()=>addNameAtom(g,'C'));
    addNameBond(g,at,sulfur);addNameBond(g,sulfur,chain[attachment-1]);
    for(let i=1;i<chain.length;i++)addNameBond(g,chain[i-1],chain[i]);
    for(let i=0;i<oxoCount;i++){const oxygen=addNameAtom(g,'O');addNameBond(g,sulfur,oxygen,2);}
    return;
  }
  if(IUPAC_SULFUR_ACYL_SUBSTITUENTS[name]){
    const{length,attachment,oxoCount}=IUPAC_SULFUR_ACYL_SUBSTITUENTS[name],sulfur=addNameAtom(g,'S'),chain=Array.from({length},()=>addNameAtom(g,'C'));
    addNameBond(g,at,sulfur);addNameBond(g,sulfur,chain[attachment-1]);
    for(let i=1;i<chain.length;i++)addNameBond(g,chain[i-1],chain[i]);
    for(let i=0;i<oxoCount;i++){const oxygen=addNameAtom(g,'O');addNameBond(g,sulfur,oxygen,2);}
    return;
  }
  const el={fluoro:'F',cloro:'Cl',bromo:'Br',iodo:'I'}[name];
  if(el){const a=addNameAtom(g,el);addNameBond(g,at,a);return;}
  if(name==='nitro'){const n=addNameAtom(g,'N'),o1=addNameAtom(g,'O'),o2=addNameAtom(g,'O');addNameBond(g,at,n);addNameBond(g,n,o1,2);addNameBond(g,n,o2);g.atoms[n].q=1;g.atoms[o2].q=-1;}
}
function makeNamedChain(n,cyclic,parent,prefixes){
  const g={atoms:[],bonds:[]};
  for(let i=0;i<n;i++)addNameAtom(g,'C');
  for(let i=0;i<n-1;i++)addNameBond(g,i,i+1);
  if(cyclic&&n>2)addNameBond(g,n-1,0);
  for(const loc of parent.doubles||[]){const a=loc-1,b=(loc%n);if(loc<1||loc>n-1+(cyclic?1:0))throw new Error('Locante de ligação dupla fora da cadeia.');const bond=g.bonds.find(x=>(x.a===a&&x.b===b)||(x.a===b&&x.b===a));if(!bond)throw new Error('Locante de insaturação inválido.');bond.o=2;}
  for(const loc of parent.triples||[]){const a=loc-1,b=(loc%n);if(loc<1||loc>n-1+(cyclic?1:0))throw new Error('Locante de ligação tripla fora da cadeia.');const bond=g.bonds.find(x=>(x.a===a&&x.b===b)||(x.a===b&&x.b===a));if(!bond)throw new Error('Locante de insaturação inválido.');bond.o=3;}
  const valid=loc=>Number.isInteger(loc)&&loc>=1&&loc<=n;
  for(const p of prefixes){if(!valid(p.loc))throw new Error('Locante de substituinte fora da cadeia: '+p.loc+'.');addNamedPrefix(g,p.loc-1,p.name);}
  const positions=(parent.locants&&parent.locants.length?parent.locants:[1]);
  for(const loc of positions){if(!valid(loc))throw new Error('Locante de grupo funcional fora da cadeia: '+loc+'.');const at=loc-1;
    if(parent.kind==='alcohol'){const o=addNameAtom(g,'O');addNameBond(g,at,o);}
    else if(parent.kind==='hydroperoxide'){const first=addNameAtom(g,'O'),terminal=addNameAtom(g,'O');addNameBond(g,at,first);addNameBond(g,first,terminal);}
    else if(parent.kind==='thiol'){const s=addNameAtom(g,'S');addNameBond(g,at,s);}
    else if(parent.kind==='amine'){const a=addNameAtom(g,'N');addNameBond(g,at,a);}
    else if(parent.kind==='imine'){const nAtom=addNameAtom(g,'N');addNameBond(g,at,nAtom,2);}
    else if(parent.kind==='sulfonicAcid'||parent.kind==='sulfinicAcid'){
      const sulfur=addNameAtom(g,'S'),oxoCount=parent.kind==='sulfonicAcid'?2:1;addNameBond(g,at,sulfur);
      for(let i=0;i<oxoCount;i++){const oxo=addNameAtom(g,'O');addNameBond(g,sulfur,oxo,2);}
      const hydroxy=addNameAtom(g,'O');addNameBond(g,sulfur,hydroxy);
    }else if(parent.kind==='sulfonamide'||parent.kind==='sulfinamide'){
      const sulfur=addNameAtom(g,'S'),nitrogen=addNameAtom(g,'N'),oxoCount=parent.kind==='sulfonamide'?2:1;addNameBond(g,at,sulfur);addNameBond(g,sulfur,nitrogen);
      for(let i=0;i<oxoCount;i++){const oxo=addNameAtom(g,'O');addNameBond(g,sulfur,oxo,2);}
    }else if(parent.kind==='hydrazide'){
      const carbonyl=addNameAtom(g,'C'),oxo=addNameAtom(g,'O'),nitrogen=addNameAtom(g,'N'),terminalNitrogen=addNameAtom(g,'N');
      addNameBond(g,at,carbonyl);addNameBond(g,carbonyl,oxo,2);addNameBond(g,carbonyl,nitrogen);addNameBond(g,nitrogen,terminalNitrogen);
    }
    else if(parent.kind==='phosphonicAcid'){
      const phosphorus=addNameAtom(g,'P'),oxo=addNameAtom(g,'O'),hydroxy1=addNameAtom(g,'O'),hydroxy2=addNameAtom(g,'O');
      addNameBond(g,at,phosphorus);addNameBond(g,phosphorus,oxo,2);addNameBond(g,phosphorus,hydroxy1);addNameBond(g,phosphorus,hydroxy2);
    }else if(parent.kind==='polyacid'){
      const carbonyl=addNameAtom(g,'C'),oxo=addNameAtom(g,'O'),hydroxy=addNameAtom(g,'O');
      addNameBond(g,at,carbonyl);addNameBond(g,carbonyl,oxo,2);addNameBond(g,carbonyl,hydroxy);
    }else if(parent.kind==='polyAldehyde'){
      const carbonyl=addNameAtom(g,'C'),oxo=addNameAtom(g,'O');addNameBond(g,at,carbonyl);addNameBond(g,carbonyl,oxo,2);
    }
    else if(parent.kind==='ringacid'||parent.kind==='ringPeroxyAcid'||parent.kind==='ringaldehyde'||parent.kind==='ringamide'||parent.kind==='ringHydrazide'){
      const carbonyl=addNameAtom(g,'C'),oxo=addNameAtom(g,'O');addNameBond(g,at,carbonyl);addNameBond(g,carbonyl,oxo,2);
      if(parent.kind==='ringacid'){const hydroxy=addNameAtom(g,'O');addNameBond(g,carbonyl,hydroxy);}
      if(parent.kind==='ringPeroxyAcid'){const proximal=addNameAtom(g,'O'),terminal=addNameAtom(g,'O');addNameBond(g,carbonyl,proximal);addNameBond(g,proximal,terminal);}
      if(parent.kind==='ringamide'){const nitrogen=addNameAtom(g,'N');addNameBond(g,carbonyl,nitrogen);}
      if(parent.kind==='ringHydrazide'){const nitrogen=addNameAtom(g,'N'),terminalNitrogen=addNameAtom(g,'N');addNameBond(g,carbonyl,nitrogen);addNameBond(g,nitrogen,terminalNitrogen);}
    }else if(parent.kind==='peroxyAcid'){
      const oxo=addNameAtom(g,'O'),proximal=addNameAtom(g,'O'),terminal=addNameAtom(g,'O');
      addNameBond(g,at,oxo,2);addNameBond(g,at,proximal);addNameBond(g,proximal,terminal);
    }else if(parent.kind==='ketone'||parent.kind==='aldehyde'||parent.kind==='acid'||parent.kind==='amide'){
      const o=addNameAtom(g,'O');addNameBond(g,at,o,2);
      if(parent.kind==='acid'){const oh=addNameAtom(g,'O');addNameBond(g,at,oh);}
      if(parent.kind==='amide'){const a=addNameAtom(g,'N');addNameBond(g,at,a);}
    }else if(parent.kind==='nitrile'){const a=addNameAtom(g,'N');addNameBond(g,at,a,3);}
  }
  return g;
}
function validateNamedGraph(g){
  MoleculeIO.validateGraph(g);
  const sums=new Array(g.atoms.length).fill(0);
  for(const b of g.bonds){sums[b.a]+=b.o;sums[b.b]+=b.o;}
  for(let i=0;i<g.atoms.length;i++){
    const atom=g.atoms[i],charge=atom.q||0,hydrogens=implicitH(atom.el,charge,sums[i]);
    if(ChargeModel.inferFormalCharge(atom.el,sums[i]+hydrogens)!==charge)throw new Error('A estrutura produzida pelo nome tem valência inválida no átomo '+(i+1)+'.');
  }
  return g;
}
/* Digrafo CIP com duplicatas de ligações múltiplas/fechamentos de ciclo e comparação por regras de sequência. */
const CIP_ATOMIC_NUMBER={H:1,Li:3,B:5,C:6,N:7,O:8,F:9,Na:11,Mg:12,Si:14,P:15,S:16,Cl:17,K:19,Ca:20,Fe:26,Cu:29,Zn:30,Se:34,Br:35,I:53};
const CIP_STANDARD_MASS={H:1,Li:7,B:11,C:12,N:14,O:16,F:19,Na:23,Mg:24,Si:28,P:31,S:32,Cl:35,K:39,Ca:40,Fe:56,Cu:63,Zn:64,Se:80,Br:79,I:127};
const CIP_DOUBLE_SEQUENCE_RANK={Z:3,E:2};
const CIP_MAX_GRAPH_NODES=16000,CIP_GRAPH_CONTEXTS=new WeakMap();
const CIP_TREE_COMPARISONS=new WeakMap();
function cipGraphContext(g){
  let context=CIP_GRAPH_CONTEXTS.get(g);
  if(context)return context;
  const adj=g.atoms.map(()=>[]);
  for(const b of g.bonds){adj[b.a].push({i:b.b,o:b.o,bond:b});adj[b.b].push({i:b.a,o:b.o,bond:b});}
  context={g,adj,ligands:new Map(),stereoDescriptors:new Map(),doubleDescriptors:new Map(),resolvingDoubleBonds:new Set(),resolvingTetraCenters:new Set(),unresolvedComparisons:0,ligandComparisons:new WeakMap(),idToIndex:new Map(g.atoms.map((a,i)=>[a.id===undefined?i:a.id,i]))};
  CIP_GRAPH_CONTEXTS.set(g,context);
  return context;
}
function clearCipPriorityCaches(g){
  const context=CIP_GRAPH_CONTEXTS.get(g);if(!context)return;
  context.ligands.clear();context.stereoDescriptors.clear();context.doubleDescriptors.clear();context.ligandComparisons=new WeakMap();context.unresolvedComparisons=0;
}
function cipMultiplicity(order){return order===1.5?2:Math.max(1,Math.round(order));}
function cipHydrogenCount(atom,bondSum){
  if(Number.isInteger(atom.hx))return atom.hx;
  if(Number.isInteger(atom.hExplicit))return atom.hExplicit;
  return implicitH(atom.el,atom.q||0,bondSum);
}
function cipNode(context,atomIndex,depth,duplicate=false){
  const atom=atomIndex===null?null:context.g.atoms[atomIndex],el=atom?atom.el:'H',z=CIP_ATOMIC_NUMBER[el];
  if(!z)throw new Error('O elemento '+el+' ainda não é suportado nas prioridades estereoquímicas.');
  const mass=atom&&Number.isInteger(atom.isotope)&&atom.isotope>0?atom.isotope:(CIP_STANDARD_MASS[el]||0);
  return{z,mass,duplicateDepth:duplicate?depth:null,atom:atomIndex,children:[],doubleBonds:[]};
}
function compareCipTrees(a,b){
  if(a===b)return 0;
  const cached=CIP_TREE_COMPARISONS.get(a)?.get(b);
  if(cached!==undefined)return cached;
  let left=[a],right=[b];
  const layers=[];let result=0;
  while(left.length||right.length){
    const width=Math.max(left.length,right.length);
    for(let i=0;i<width;i++){const d=(left[i]?.z||0)-(right[i]?.z||0);if(d){result=d;break;}}
    if(result)break;
    layers.push([left,right]);
    const nextLeft=[],nextRight=[];
    for(const node of left)nextLeft.push(...node.children);
    for(const node of right)nextRight.push(...node.children);
    left=nextLeft;right=nextRight;
  }
  if(!result)for(const [l,r]of layers){
    for(let i=0;i<Math.min(l.length,r.length);i++)if(l[i].duplicateDepth!==null&&r[i].duplicateDepth!==null){
      const d=r[i].duplicateDepth-l[i].duplicateDepth;if(d){result=d;break;}
    }
    if(result)break;
  }
  if(!result)for(const [l,r]of layers){
    for(let i=0;i<Math.min(l.length,r.length);i++){const d=l[i].mass-r[i].mass;if(d){result=d;break;}}
    if(result)break;
  }
  if(!CIP_TREE_COMPARISONS.has(a))CIP_TREE_COMPARISONS.set(a,new WeakMap());
  if(!CIP_TREE_COMPARISONS.has(b))CIP_TREE_COMPARISONS.set(b,new WeakMap());
  CIP_TREE_COMPARISONS.get(a).set(b,result);CIP_TREE_COMPARISONS.get(b).set(a,-result);
  return result;
}
function cipTetraDescriptor(context,atomIndex){
  if(context.stereoDescriptors.has(atomIndex))return context.stereoDescriptors.get(atomIndex);
  if(context.resolvingTetraCenters.has(atomIndex)){context.unresolvedComparisons++;return null;}
  const atom=context.g.atoms[atomIndex];
  if(!atom.stereo)return null;
  const unresolvedAtStart=context.unresolvedComparisons;
  context.resolvingTetraCenters.add(atomIndex);
  try{
    const ranked=namedLigands(context.g,atomIndex,null,true);
    if(ranked.length!==4||ranked.some((item,i)=>i&&compareCipLigandTrees(context,item.tree,ranked[i-1].tree)===0))return null;
    const refs=atom.stereo.refs.map(ref=>ref===null?null:context.idToIndex.get(ref));
    if(refs.some(ref=>ref===undefined))return null;
    const permutation=refs.map(ref=>ranked.findIndex(item=>item.ref===ref));
    if(permutation.some(rank=>rank<0)||new Set(permutation).size!==4)return null;
    let inversions=0;
    for(let i=0;i<permutation.length;i++)for(let j=i+1;j<permutation.length;j++)if(permutation[i]>permutation[j])inversions++;
    const parity=atom.stereo.parity*(inversions%2?-1:1);
    let descriptor=parity>0?'S':'R';
    for(let i=0;i<ranked.length;i++)for(let j=i+1;j<ranked.length;j++){
      if(compareCipTrees(ranked[i].tree,ranked[j].tree)===0&&compareCipLigandTrees(context,ranked[i].tree,ranked[j].tree)!==0&&cipLigandsEnantiomorphic(context,ranked[i].tree,ranked[j].tree))descriptor=descriptor==='R'?'r':'s';
    }
    if(context.unresolvedComparisons!==unresolvedAtStart)return null;
    context.stereoDescriptors.set(atomIndex,descriptor);
    return descriptor;
  }finally{context.resolvingTetraCenters.delete(atomIndex);}
}
function hasEquivalentTetrahedralLigands(g,atomIndex){
  const context=cipGraphContext(g),unresolvedAtStart=context.unresolvedComparisons,ranked=namedLigands(g,atomIndex,null,true);
  if(ranked.length!==4)return false;
  let equivalent=false;
  for(let i=1;i<ranked.length;i++)if(compareCipLigandTrees(context,ranked[i-1].tree,ranked[i].tree)===0)equivalent=true;
  return equivalent&&context.unresolvedComparisons===unresolvedAtStart;
}
function normalizeNonStereogenicTetrahedralMarks(g){
  let removed=false,changed=true;
  while(changed){
    changed=false;
    for(let i=0;i<g.atoms.length;i++)if(g.atoms[i].stereo){
      let descriptor=null;
      try{descriptor=cipTetraDescriptor(cipGraphContext(g),i);}catch(_){continue;}
      let nonStereogenic=false;
      try{nonStereogenic=hasEquivalentTetrahedralLigands(g,i);}catch(_){continue;}
      if(descriptor||!nonStereogenic)continue;
      g.atoms[i].stereo=null;clearCipPriorityCaches(g);changed=true;removed=true;break;
    }
  }
  return removed;
}
function cipLigandsEnantiomorphic(context,a,b){
  if(compareCipTrees(a,b)!==0)return false;
  let left=[a],right=[b],different=0;
  while(left.length||right.length){
    const width=Math.max(left.length,right.length);
    for(let i=0;i<width;i++){
      const l=left[i],r=right[i];if(!l||!r)continue;
      if(l.duplicateDepth!==null||r.duplicateDepth!==null)continue;
      const leftBonds=l.doubleBonds||[],rightBonds=r.doubleBonds||[];
      for(let j=0;j<Math.max(leftBonds.length,rightBonds.length);j++){
        const ld=leftBonds[j]?cipDoubleDescriptor(context,leftBonds[j]):null,rd=rightBonds[j]?cipDoubleDescriptor(context,rightBonds[j]):null;
        if(ld!==rd)return false;
      }
      const ld=l.atom===null?null:cipTetraDescriptor(context,l.atom),rd=r.atom===null?null:cipTetraDescriptor(context,r.atom);
      if(ld||rd){if(!['R','S'].includes(ld)||!['R','S'].includes(rd)||ld===rd)return false;different++;}
    }
    const nextLeft=[],nextRight=[];
    for(const node of left)nextLeft.push(...node.children);
    for(const node of right)nextRight.push(...node.children);
    left=nextLeft;right=nextRight;
  }
  return different>0;
}
function cipDoubleDescriptor(context,bond){
  if(context.doubleDescriptors.has(bond))return context.doubleDescriptors.get(bond);
  if(context.resolvingDoubleBonds.has(bond)){context.unresolvedComparisons++;return null;}
  const unresolvedAtStart=context.unresolvedComparisons;
  context.resolvingDoubleBonds.add(bond);
  let descriptor=null;
  try{
    const high=namedDoublePriorities(context.g,bond,true);
    if(high){
      const left=Math.min(bond.a,bond.b),right=Math.max(bond.a,bond.b);
      const highSide=item=>{
        const opposite=item.center===bond.a?bond.b:bond.a;
        const marked=context.adj[item.center].find(edge=>edge.i!==opposite&&edge.bond.dir);
        if(!marked)return null;
        const bond0=marked.bond,fromCenter=bond0.a===item.center;
        const followsPath=item.center===left?!fromCenter:fromCenter;
        const scalar=(bond0.dir==='/'?1:-1)*(bond0.dirFrom===bond0.a?1:-1)*(followsPath?1:-1);
        return marked.i===item.ref?scalar:-scalar;
      };
      const leftItem=high.find(item=>item.center===left),rightItem=high.find(item=>item.center===right);
      if(leftItem&&rightItem){const a=highSide(leftItem),b=highSide(rightItem);
        if(a!==null&&b!==null)descriptor=a*b>0?'E':'Z';
      }
    }
  }finally{context.resolvingDoubleBonds.delete(bond);}
  if(context.unresolvedComparisons===unresolvedAtStart)context.doubleDescriptors.set(bond,descriptor);
  else descriptor=null;
  return descriptor;
}
function compareCipStereoTrees(context,a,b){
  let left=[a],right=[b];const stereocenters=[];
  while(left.length||right.length){
    const width=Math.max(left.length,right.length);
    for(let i=0;i<width;i++){
      const l=left[i],r=right[i];
      if(!l||!r)continue;
      const leftBonds=l.doubleBonds||[],rightBonds=r.doubleBonds||[];
      for(let j=0;j<Math.max(leftBonds.length,rightBonds.length);j++){
        const ld=leftBonds[j]?cipDoubleDescriptor(context,leftBonds[j]):null,rd=rightBonds[j]?cipDoubleDescriptor(context,rightBonds[j]):null;
        const d=(CIP_DOUBLE_SEQUENCE_RANK[ld]||1)-(CIP_DOUBLE_SEQUENCE_RANK[rd]||1);if(d)return d;
      }
      if(l.duplicateDepth!==null||r.duplicateDepth!==null)continue;
      const ld=l.atom===null?null:cipTetraDescriptor(context,l.atom),rd=r.atom===null?null:cipTetraDescriptor(context,r.atom);
      const leftMarked=l.atom!==null&&context.g.atoms[l.atom]?.stereo,rightMarked=r.atom!==null&&context.g.atoms[r.atom]?.stereo;
      if((leftMarked&&!ld)||(rightMarked&&!rd))return 0;
      const leftType=ld?(ld==='R'||ld==='S'?2:1):0,rightType=rd?(rd==='R'||rd==='S'?2:1):0;
      if(leftType!==rightType)return leftType-rightType;
      if(ld&&rd)stereocenters.push([ld,rd]);
    }
    const nextLeft=[],nextRight=[];
    for(const node of left)nextLeft.push(...node.children);
    for(const node of right)nextRight.push(...node.children);
    left=nextLeft;right=nextRight;
  }
  for(let i=0;i<stereocenters.length;i++)for(let j=i+1;j<stereocenters.length;j++){
    const likeLeft=stereocenters[i][0]===stereocenters[j][0],likeRight=stereocenters[i][1]===stereocenters[j][1];
    if(likeLeft!==likeRight)return likeLeft?1:-1;
  }
  for(const [l,r]of stereocenters)if((l==='r'||l==='s')&&(r==='r'||r==='s')&&l!==r)return l==='r'?1:-1;
  for(const [l,r]of stereocenters)if(l!==r)return l==='R'?1:-1;
  return 0;
}
function compareCipLigandTrees(context,a,b){
  if(a===b)return 0;
  const cacheable=context.resolvingDoubleBonds.size===0&&context.resolvingTetraCenters.size===0,cached=cacheable?context.ligandComparisons.get(a)?.get(b):undefined;
  if(cached!==undefined)return cached;
  const unresolvedAtStart=context.unresolvedComparisons;
  const constitutional=compareCipTrees(a,b);
  const stereo=constitutional?0:compareCipStereoTrees(context,a,b);
  const result=context.unresolvedComparisons===unresolvedAtStart?(constitutional||stereo):0;
  if(cacheable&&context.unresolvedComparisons===unresolvedAtStart){
    if(!context.ligandComparisons.has(a))context.ligandComparisons.set(a,new WeakMap());
    if(!context.ligandComparisons.has(b))context.ligandComparisons.set(b,new WeakMap());
    context.ligandComparisons.get(a).set(b,result);context.ligandComparisons.get(b).set(a,-result);
  }
  return result;
}
function cipPathFind(path,atomIndex){for(let p=path;p;p=p.parent)if(p.atom===atomIndex)return p;return null;}
function namedCipTree(context,root,center,budget,includeStereo=true){
  const startPath={atom:center,depth:0,parent:null},rootPath={atom:root,depth:1,parent:startPath};
  const tree=cipNode(context,root,1),nodes=[tree],queue=[{node:tree,path:rootPath,previous:center}];
  const seenDoubleBonds=new Set();
  const addNode=(parent,atomIndex,depth,duplicate=false)=>{
    if(--budget.left<0)throw new Error('A estrutura é complexa demais para ordenar prioridades estereoquímicas.');
    const child=cipNode(context,atomIndex,depth,duplicate);parent.children.push(child);nodes.push(child);return child;
  };
  if(--budget.left<0)throw new Error('A estrutura é complexa demais para ordenar prioridades estereoquímicas.');
  for(let p=0;p<queue.length;p++){
    const {node,path,previous}=queue[p];let bondSum=0;
    for(const edge of context.adj[node.atom])bondSum+=edge.o;
    for(const edge of context.adj[node.atom]){
      const other=edge.i,copies=cipMultiplicity(edge.o);
      if(edge.o===2&&!seenDoubleBonds.has(edge.bond)){node.doubleBonds.push(edge.bond);seenDoubleBonds.add(edge.bond);}
      if(other===previous){for(let k=1;k<copies;k++)addNode(node,other,path.parent.depth,true);continue;}
      const earlier=cipPathFind(path,other);
      if(earlier)addNode(node,other,earlier.depth,true);
      else{
        const child=addNode(node,other,path.depth+1);
        queue.push({node:child,path:{atom:other,depth:path.depth+1,parent:path},previous:node.atom});
      }
      for(let k=1;k<copies;k++)addNode(node,other,earlier?earlier.depth:path.depth+1,true);
    }
    const atom=context.g.atoms[node.atom],h=cipHydrogenCount(atom,bondSum);
    for(let k=0;k<h;k++)addNode(node,null,path.depth+1);
  }
  const cmp=includeStereo?(a,b)=>compareCipLigandTrees(context,a,b):compareCipTrees;
  for(let i=nodes.length-1;i>=0;i--)nodes[i].children.sort((a,b)=>-cmp(a,b));
  return tree;
}
function namedLigands(g,center,blocked=null,includeStereo=true){
  const context=cipGraphContext(g),cacheKey=center+':'+(blocked===null?'':blocked)+':'+(includeStereo?'stereo':'constitution');
  const cacheable=!includeStereo||(context.resolvingDoubleBonds.size===0&&context.resolvingTetraCenters.size===0);
  if(cacheable&&context.ligands.has(cacheKey))return context.ligands.get(cacheKey);
  const unresolvedAtStart=context.unresolvedComparisons;
  const atom=g.atoms[center],refs=[];let bondSum=0;
  for(const edge of context.adj[center]){bondSum+=edge.o;if(edge.i!==blocked)refs.push(edge.i);}
  const h=cipHydrogenCount(atom,bondSum);
  for(let k=0;k<h;k++)refs.push(null);
  const budget={left:CIP_MAX_GRAPH_NODES};
  const ranked=refs.map(ref=>({ref,tree:ref===null?cipNode(context,null,1):namedCipTree(context,ref,center,budget,includeStereo)}));
  const cmp=includeStereo?(a,b)=>compareCipLigandTrees(context,a,b):compareCipTrees;
  ranked.sort((a,b)=>-cmp(a.tree,b.tree));
  if(cacheable&&context.unresolvedComparisons===unresolvedAtStart)context.ligands.set(cacheKey,ranked);
  return ranked;
}
function namedTetraPriorities(g,center){
  const context=cipGraphContext(g),ranked=namedLigands(g,center).slice().sort((a,b)=>-compareCipLigandTrees(context,a.tree,b.tree));
  if(ranked.length!==4||ranked.some((x,i)=>i&&compareCipLigandTrees(context,x.tree,ranked[i-1].tree)===0))return null;
  return ranked;
}
function namedDoublePriorities(g,bond,includeStereo=true){
  if(bond.o!==2)return null;
  const context=cipGraphContext(g);
  const ranked=[];
  for(const center of [bond.a,bond.b]){
    const other=center===bond.a?bond.b:bond.a,ligands=namedLigands(g,center,other,includeStereo);
    const cmp=includeStereo?(a,b)=>compareCipLigandTrees(context,a,b):compareCipTrees;
    if(ligands.length!==2||cmp(ligands[0].tree,ligands[1].tree)===0||ligands[0].ref===null)return null;
    const substituentBond=g.bonds.find(b=>(b.a===center&&b.b===ligands[0].ref)||(b.b===center&&b.a===ligands[0].ref));
    if(!substituentBond||substituentBond.o!==1)return null;
    ranked.push({center,bond:substituentBond});
  }
  return ranked;
}
function applyIUPACStereo(g,descriptors,n,cyclic,parent){
  if(!descriptors.length)return g;
  const used=new Set();
  const resolved=descriptors.map(d=>{
    if(Number.isInteger(d.loc))return d;
    const candidates=[];
    if(['R','S','r','s'].includes(d.kind)){
      for(let i=0;i<n;i++)if(namedTetraPriorities(g,i))candidates.push(i+1);
    }else{
      for(const b of g.bonds)if(namedDoublePriorities(g,b)){
        const a=Math.min(b.a,b.b),c=Math.max(b.a,b.b),loc=a===0&&c===n-1&&cyclic?n:c;
        if(loc>=1&&loc<=n)candidates.push(loc);
      }
    }
    if(candidates.length!==1)throw new Error('O descritor '+d.kind+' sem locante exige uma única posição estereoquímica possível; informe o locante.');
    return{...d,loc:candidates[0]};
  });
  const directionConstraints=[];
  for(const d of resolved){
    if(d.loc<1||d.loc>n)throw new Error('Locante estereoquímico fora da cadeia: '+d.loc+'.');
    const isTetra=['R','S','r','s'].includes(d.kind),key=(isTetra?'tetra':'double')+':'+d.loc;if(used.has(key))throw new Error('Descritores estereoquímicos conflitantes ou repetidos no locante '+d.loc+'.');used.add(key);
    if(isTetra){
      const center=d.loc-1,ranked=namedTetraPriorities(g,center);
      if(!ranked)throw new Error('O locante '+d.loc+' não identifica um centro tetraédrico com quatro ligantes diferentes.');
      const refs=ranked.map(x=>x.ref);
      if(refs.filter(x=>x===null).length>1)throw new Error('O locante '+d.loc+' não identifica um centro estereogênico.');
      // Com ligantes em ordem CIP, paridade positiva representa S/s e negativa R/r.
      g.atoms[center].stereo={parity:d.kind.toUpperCase()==='R'?-1:1,refs};
      clearCipPriorityCaches(g);
      if(cipTetraDescriptor(cipGraphContext(g),center)!==d.kind)throw new Error('O descritor '+d.kind+' não corresponde à estereoquímica configurada no locante '+d.loc+'.');
      continue;
    }
    const start=d.loc-1,end=d.loc===n&&cyclic?0:d.loc;
    const db=g.bonds.find(b=>b.o===2&&((b.a===start&&b.b===end)||(b.a===end&&b.b===start)));
    if(!db||start===end)throw new Error('O locante '+d.loc+' não corresponde a uma ligação dupla da cadeia.');
    const high=namedDoublePriorities(g,db);
    if(!high)throw new Error('A ligação dupla no locante '+d.loc+' não permite distinguir E/Z pelos ligantes.');
    const left=Math.min(start,end),right=Math.max(start,end);
    const leftItem=high.find(item=>item.center===left),rightItem=high.find(item=>item.center===right);
    if(!leftItem||!rightItem)throw new Error('Não foi possível associar os ligantes prioritários à ligação dupla no locante '+d.loc+'.');
    const directionFactor=item=>{
      const fromCenter=item.bond.a===item.center;
      const followsPath=item.center===left?!fromCenter:fromCenter;
      return followsPath?1:-1;
    };
    directionConstraints.push({a:leftItem.bond,b:rightItem.bond,relation:(d.kind==='E'?1:-1)*directionFactor(leftItem)*directionFactor(rightItem)});
  }
  const directionGraph=new Map();
  for(const constraint of directionConstraints){
    if(constraint.a===constraint.b){if(constraint.relation!==1)throw new Error('Os descritores E/Z são incompatíveis com a estrutura indicada.');continue;}
    if(!directionGraph.has(constraint.a))directionGraph.set(constraint.a,[]);
    if(!directionGraph.has(constraint.b))directionGraph.set(constraint.b,[]);
    directionGraph.get(constraint.a).push({bond:constraint.b,relation:constraint.relation});
    directionGraph.get(constraint.b).push({bond:constraint.a,relation:constraint.relation});
  }
  const directions=new Map();
  for(const bond of directionGraph.keys())if(!directions.has(bond)){
    directions.set(bond,1);const todo=[bond];
    for(let p=0;p<todo.length;p++){
      const current=todo[p],direction=directions.get(current);
      for(const edge of directionGraph.get(current)){
        const expected=direction*edge.relation;
        if(directions.has(edge.bond)){if(directions.get(edge.bond)!==expected)throw new Error('Os descritores E/Z são incompatíveis com a estrutura indicada.');}
        else{directions.set(edge.bond,expected);todo.push(edge.bond);}
      }
    }
  }
  for(const[bond,direction]of directions){bond.dirFrom=bond.a;bond.dir=direction===1?'/':'\\';}
  clearCipPriorityCaches(g);
  return g;
}
function parseIUPACName(name){
  if(typeof name!=='string')throw new Error('O nome IUPAC deve ser texto.');
  if(name.length>MAX_SEARCH_CHARS)throw new Error('A entrada excede o limite de '+MAX_SEARCH_CHARS+' caracteres.');
  let raw=normalizeEnglishIUPACName(name);
  if(!raw)return null;
  raw=raw.replace(/^acido/i,'');
  const stereo=[];
  const descriptor=raw.match(/^\(((?:\d+[RSEZrsez]|[RSEZrsez])(?:,(?:\d+[RSEZrsez]|[RSEZrsez]))*)\)-/);
  if(descriptor){for(const part of descriptor[1].split(',')){const m=/^(\d+)?([RSEZrsez])$/.exec(part);if(!m)continue;stereo.push({loc:m[1]?+m[1]:null,kind:m[2]});}raw=raw.slice(descriptor[0].length);}
  raw=raw.replace(/^acido/i,'');
  let s=norm(raw);
  if(!s)return null;
  const nSubstituents=[],nPrimeSubstituents=[];
  let invalidNPrefix=false;
  const nMultiplierCounts={
    ...Object.fromEntries(Object.entries(IUPAC_MULTIPLIERS).map(([count,prefix])=>[prefix,+count])),
    bis:2,tris:3,tetrakis:4,pentakis:5,hexakis:6,heptakis:7,octakis:8,nonakis:9,decakis:10
  };
  const nMultiplierByCount=Object.fromEntries(Object.entries(IUPAC_MULTIPLIERS).map(([count,prefix])=>[+count,prefix]));
  const nMultiplierPattern=Object.keys(nMultiplierCounts).sort((a,b)=>b.length-a.length).join('|');
  const terminalAlkylNames=[...new Set(Object.values(IUPAC_STEMS).map(stem=>stem+'il'))].sort((a,b)=>b.length-a.length).join('|');
  const nAlkylNamePattern='(?:(?:\\d+(?:,\\d+)*-(?:'+terminalAlkylNames+')(?:-)?)*(?:'+terminalAlkylNames+'|[a-z]+an-\\d+-il))';
  const nSubstituentPattern=new RegExp('(^|-)((?:n(?:′)?|\\d+)(?:,(?:n(?:′)?|\\d+))*)-('+nMultiplierPattern+')?('+nAlkylNamePattern+'|\\('+nAlkylNamePattern+'\\))(?=-|[a-z])','g');
  s=s.replace(nSubstituentPattern,(whole,separator,rawLocants,multiplier,rawSubstituent)=>{
    const locants=rawLocants.split(','),count=nMultiplierCounts[multiplier]||1,substituent=rawSubstituent.replace(/^\(|\)$/g,'');
    if(!locants.some(locant=>locant==='n'||locant==='n′'))return whole;
    if(locants.length!==count||!parseAlkylPrefixName(substituent)){invalidNPrefix=true;return whole;}
    const carbonLocants=locants.filter(locant=>locant!=='n'&&locant!=='n′');
    for(const locant of locants)if(locant==='n')nSubstituents.push(substituent);else if(locant==='n′')nPrimeSubstituents.push(substituent);
    const remainingPrefix=carbonLocants.length?separator+carbonLocants.join(',')+'-'+(nMultiplierByCount[carbonLocants.length]||'')+rawSubstituent:'';
    return remainingPrefix;
  }).replace(/^-+|-+$/g,'').replace(/--+/g,'-');
  if(invalidNPrefix)return null;
  const finish=(g,n,cyclic,parent)=>{
    g=validateNamedGraph(g);
    if(nSubstituents.length||nPrimeSubstituents.length){
      const adj=g.atoms.map(()=>[]);for(const b of g.bonds){adj[b.a].push({i:b.b,o:b.o});adj[b.b].push({i:b.a,o:b.o});}
      const amineParentLocants=parent&&parent.kind==='amine'?(parent.locants&&parent.locants.length?parent.locants:[1]):[];
      const imineParentLocants=parent&&parent.kind==='imine'?(parent.locants&&parent.locants.length?parent.locants:[1]):[];
      const amineNs=amineParentLocants.length?g.atoms.map((a,i)=>a.el==='N'&&adj[i].some(e=>e.o===1&&amineParentLocants.includes(e.i+1))?i:-1).filter(i=>i>=0):[];
      const imineNs=imineParentLocants.length?g.atoms.map((a,i)=>a.el==='N'&&adj[i].some(e=>e.o>=1.75&&g.atoms[e.i].el==='C'&&imineParentLocants.includes(e.i+1))?i:-1).filter(i=>i>=0):[];
      const amideNs=g.atoms.map((a,i)=>a.el==='N'&&adj[i].some(e=>g.atoms[e.i].el==='C'&&adj[e.i].some(x=>g.atoms[x.i].el==='O'&&x.o>=1.75))?i:-1).filter(i=>i>=0);
      const freeAmineNs=g.atoms.map((a,i)=>a.el==='N'&&!amideNs.includes(i)&&adj[i].filter(e=>g.atoms[e.i].el!=='H').length===1&&adj[i].some(e=>g.atoms[e.i].el==='C'&&e.o===1)?i:-1).filter(i=>i>=0);
      const targets=amineNs.length?amineNs:imineNs.length?imineNs:amideNs.length?amideNs:freeAmineNs;
      const hydrazidePairs=amideNs.flatMap(proximal=>adj[proximal].filter(edge=>edge.o===1&&g.atoms[edge.i].el==='N').map(edge=>({proximal,terminal:edge.i})));
      if(nSubstituents.length){
        if(hydrazidePairs.length!==1&&targets.length!==1)return null;
        const target=hydrazidePairs.length===1?hydrazidePairs[0].proximal:targets[0];
        for(const substituent of nSubstituents)addNamedPrefix(g,target,substituent);
      }
      if(nPrimeSubstituents.length){
        if(hydrazidePairs.length!==1)return null;
        for(const substituent of nPrimeSubstituents)addNamedPrefix(g,hydrazidePairs[0].terminal,substituent);
      }
      g=validateNamedGraph(g);
    }
    return applyIUPACStereo(g,stereo,n,cyclic,parent);
  };
  if(s==='acetohidrazida'){
    const parent={kind:'hydrazide',doubles:[],triples:[],locants:[1]};
    return finish(makeNamedChain(1,false,parent,[]),1,false,parent);
  }
  if(s==='formohidrazida'){
    const graph={atoms:[],bonds:[]},carbonyl=addNameAtom(graph,'C'),oxo=addNameAtom(graph,'O'),nitrogen=addNameAtom(graph,'N'),terminalNitrogen=addNameAtom(graph,'N');
    addNameBond(graph,carbonyl,oxo,2);addNameBond(graph,carbonyl,nitrogen);addNameBond(graph,nitrogen,terminalNitrogen);
    return finish(graph,1,false,{kind:null,doubles:[],triples:[],locants:[]});
  }
  const replacementMultipliers=Object.fromEntries(Object.entries(IUPAC_MULTIPLIERS).map(([count,prefix])=>[prefix,+count]));
  const replacementMultiplierNames=Object.keys(replacementMultipliers).sort((a,b)=>b.length-a.length).join('|');
  const replacementElements={oxa:'O',tia:'S',thia:'S',aza:'N'};
  const parseReplacementDescriptors=(raw,n,cyclic)=>{
    const parts=raw.split('-');if(!raw||parts.length%2||parts.some(part=>!part))return null;
    const replacements=new Map();
    for(let part=0;part<parts.length;part+=2){
      if(!/^\d+(?:,\d+)*$/.test(parts[part]))return null;
      const match=new RegExp('^('+replacementMultiplierNames+')?(oxa|tia|thia|aza)$').exec(parts[part+1]);
      if(!match)return null;
      const locants=parseLocantList(parts[part],replacementMultipliers[match[1]]||1),element=replacementElements[match[2]];
      if(!locants||locants.some(loc=>loc>(n)||(!cyclic&&(loc<=1||loc>=n))||replacements.has(loc)))return null;
      for(const loc of locants)replacements.set(loc,element);
    }
    return replacements.size?replacements:null;
  };
  for(const[root,n]of IUPAC_ROOTS){
    const cyclicMarker='ciclo'+root,cyclicAt=s.lastIndexOf(cyclicMarker);
    if(cyclicAt>=0){
      const replacementText=s.slice(0,cyclicAt),singleUnlocated=/^(oxa|tia|thia|aza)$/.exec(replacementText),replacements=parseReplacementDescriptors(replacementText,n,true)||(singleUnlocated?new Map([[1,replacementElements[singleUnlocated[1]]]]):null),parent=parseParentTail(s.slice(cyclicAt+cyclicMarker.length),n,true);
      const cyclePrefixes=parsePrefixNames(replacementText,true);
      if(parent?.kind==='ringHydrazide'&&!stereo.length&&cyclePrefixes&&validNamedParent(parent,n,true)&&hasPreferredNumbering(parent,cyclePrefixes,n,true,false,stereo))
        return finish(makeNamedChain(n,true,parent,cyclePrefixes),n,true,parent);
      if(replacements&&parent&&!parent.kind){
        const graph={atoms:[],bonds:[]};for(let loc=1;loc<=n;loc++)addNameAtom(graph,replacements.get(loc)||'C');
        for(let loc=1;loc<=n;loc++)addNameBond(graph,loc-1,loc%n,1);
        for(const loc of parent.doubles||[])setNamedBondOrder(graph,loc-1,loc%n,2);
        for(const loc of parent.triples||[])setNamedBondOrder(graph,loc-1,loc%n,3);
        try{
          const named=finish(graph,n,true,parent),adjacency=graph.atoms.map(()=>[]);
          for(const bond of graph.bonds){adjacency[bond.a].push({i:bond.b,o:bond.o});adjacency[bond.b].push({i:bond.a,o:bond.o});}
          const legacySingleLocant=replacements.size===1&&replacements.has(1)&&/^1-(?:oxa|tia|thia|aza)$/.test(replacementText);
          if(named&&(nameSimpleCyclicReplacement(graph,graph.atoms,adjacency,graph.atoms.map((_,i)=>i))===s||legacySingleLocant))return named;
        }catch(error){continue;}
      }
    }
    const chainAt=s.lastIndexOf(root);if(chainAt<0)continue;
    const chainPrefixParts=s.slice(0,chainAt).split('-'),chainReplacementParts=[],isReplacementToken=token=>new RegExp('^(?:'+replacementMultiplierNames+')?(?:oxa|tia|thia|aza)$').test(token);
    while(chainPrefixParts.length>=2&&isReplacementToken(chainPrefixParts.at(-1))){
      const token=chainPrefixParts.pop(),locants=chainPrefixParts.pop();chainReplacementParts.unshift(locants,token);
    }
    const chainReplacements=parseReplacementDescriptors(chainReplacementParts.join('-'),n,false),chainPrefixes=parsePrefixNames(chainPrefixParts.join('-'),true),chainParent=parseParentTail(s.slice(chainAt+root.length),n,false);
    if(!chainReplacements||!chainPrefixes||!chainParent||chainParent.kind)continue;
    const graph={atoms:[],bonds:[]};for(let loc=1;loc<=n;loc++)addNameAtom(graph,chainReplacements.get(loc)||'C');
    for(let loc=1;loc<n;loc++)addNameBond(graph,loc-1,loc,1);
    for(const loc of chainParent.doubles||[])setNamedBondOrder(graph,loc-1,loc,2);
    for(const loc of chainParent.triples||[])setNamedBondOrder(graph,loc-1,loc,3);
    for(const prefix of chainPrefixes)addNamedPrefix(graph,prefix.loc-1,prefix.name);
    try{
      const named=finish(graph,n,false,chainParent),adjacency=graph.atoms.map(()=>[]);
      for(const bond of graph.bonds){adjacency[bond.a].push({i:bond.b,o:bond.o});adjacency[bond.b].push({i:bond.a,o:bond.o});}
      if(named&&nameSimpleAcyclicReplacement(graph,graph.atoms,adjacency,graph.atoms.map((_,i)=>i))===s)return named;
    }catch(error){continue;}
  }
  /* P-66.1.2: rebuild an N-acyl primary amide by joining its acid-derived acyl fragment to the amide nitrogen. */
  if(s.startsWith('n-')&&!stereo.length){
    const body=s.slice(2),imideGraphs=[];
    for(let cut=1;cut<body.length;cut++){
      const acylName=body.slice(0,cut),amideName=body.slice(cut);
      if(!acylName.endsWith('oil')||!amideName.endsWith('amida'))continue;
      const acidGraph=parseIUPACName('ácido '+acylName.slice(0,-3)+'oico'),amideGraph=parseIUPACName(amideName);
      if(!acidGraph||!amideGraph)continue;
      const graphAdj=graph=>{
        const result=graph.atoms.map(()=>[]);
        for(const bond of graph.bonds){result[bond.a].push({i:bond.b,o:bond.o});result[bond.b].push({i:bond.a,o:bond.o});}
        return result;
      };
      const acidAdj=graphAdj(acidGraph),amideAdj=graphAdj(amideGraph),acidEnds=[];
      for(let atom=0;atom<acidGraph.atoms.length;atom++)if(acidGraph.atoms[atom].el==='C'){
        const oxo=acidAdj[atom].filter(edge=>acidGraph.atoms[edge.i].el==='O'&&edge.o>=1.75),hydroxy=acidAdj[atom].filter(edge=>acidGraph.atoms[edge.i].el==='O'&&edge.o===1&&acidAdj[edge.i].length===1);
        if(oxo.length===1&&hydroxy.length===1)acidEnds.push({carbonyl:atom,hydroxy:hydroxy[0].i});
      }
      const amideNitrogens=[];
      for(let atom=0;atom<amideGraph.atoms.length;atom++)if(amideGraph.atoms[atom].el==='N'&&(amideGraph.atoms[atom].q||0)===0){
        const neighbors=amideAdj[atom].filter(edge=>amideGraph.atoms[edge.i].el!=='H');
        if(neighbors.length===1&&neighbors[0].o===1&&amideGraph.atoms[neighbors[0].i].el==='C'&&amideAdj[neighbors[0].i].some(edge=>amideGraph.atoms[edge.i].el==='O'&&edge.o>=1.75))amideNitrogens.push(atom);
      }
      if(acidEnds.length!==1||amideNitrogens.length!==1)continue;
      const {carbonyl,hydroxy}=acidEnds[0],nitrogen=amideNitrogens[0],joined={
        atoms:amideGraph.atoms.map((atom,id)=>({...atom,id})),
        bonds:amideGraph.bonds.map(bond=>({...bond}))
      },acidMap=new Map();
      for(let atom=0;atom<acidGraph.atoms.length;atom++)if(atom!==hydroxy){acidMap.set(atom,joined.atoms.length);joined.atoms.push({...acidGraph.atoms[atom],id:joined.atoms.length});}
      for(const bond of acidGraph.bonds)if(bond.a!==hydroxy&&bond.b!==hydroxy)joined.bonds.push({a:acidMap.get(bond.a),b:acidMap.get(bond.b),o:bond.o,dir:bond.dir,dirFrom:bond.dirFrom===undefined?undefined:acidMap.get(bond.dirFrom)});
      joined.bonds.push({a:nitrogen,b:acidMap.get(carbonyl),o:1});
      try{imideGraphs.push(validateNamedGraph(joined));}catch(error){/* invalid valence or unsupported parent combination */}
    }
    if(imideGraphs.length){
      const unique=imideGraphs.filter((graph,index)=>imideGraphs.slice(0,index).every(previous=>!namedGraphsEquivalent(previous,graph)));
      return unique.length===1?unique[0]:null;
    }
  }
  if(s.startsWith('anidrido')){
    const parts=s.slice('anidrido'.length),acidPairs=[];
    const single=parseIUPACName('ácido '+parts);if(single)acidPairs.push([single,single]);
    for(let cut=1;cut<parts.length;cut++){
      const left=parts.slice(0,cut),right=parts.slice(cut);if(!left.endsWith('oico')||!right.endsWith('oico'))continue;
      const a=parseIUPACName('ácido '+left),b=parseIUPACName('ácido '+right);if(a&&b)acidPairs.push([a,b]);
    }
    const acidEnds=graph=>{
      const adj=graph.atoms.map(()=>[]);for(const bond of graph.bonds){adj[bond.a].push({i:bond.b,o:bond.o});adj[bond.b].push({i:bond.a,o:bond.o});}
      for(let i=0;i<graph.atoms.length;i++)if(graph.atoms[i].el==='C'){
        const oxo=adj[i].find(edge=>graph.atoms[edge.i].el==='O'&&edge.o>=1.75),hydroxy=adj[i].find(edge=>graph.atoms[edge.i].el==='O'&&edge.o===1&&adj[edge.i].length===1);
        if(oxo&&hydroxy)return{carbonyl:i,hydroxy:hydroxy.i};
      }
      return null;
    };
    const combineAcids=(a,b)=>{
      const endsA=acidEnds(a),endsB=acidEnds(b);if(!endsA||!endsB)return null;
      const graph={atoms:a.atoms.map((atom,i)=>({...atom,id:i})),bonds:a.bonds.map(bond=>({...bond}))},bridge=endsA.hydroxy,mapB=new Map();
      for(let i=0;i<b.atoms.length;i++)if(i!==endsB.hydroxy){mapB.set(i,graph.atoms.length);graph.atoms.push({...b.atoms[i],id:graph.atoms.length});}
      for(const bond of b.bonds)if(bond.a!==endsB.hydroxy&&bond.b!==endsB.hydroxy)graph.bonds.push({a:mapB.get(bond.a),b:mapB.get(bond.b),o:bond.o,dir:bond.dir,dirFrom:bond.dirFrom===undefined?undefined:mapB.get(bond.dirFrom)});
      graph.bonds.push({a:bridge,b:mapB.get(endsB.carbonyl),o:1});
      try{return validateNamedGraph(graph);}catch(error){return null;}
    };
    const graphs=acidPairs.map(([a,b])=>combineAcids(a,b)).filter(Boolean);return graphs.length===1?graphs[0]:null;
  }
  const acylHalide=s.match(/^(.*?)(fluoretode|cloretode|brometode|iodetode)(.+?)oila$/);
  if(acylHalide){
    if(stereo.length)return null;
    const halide=({fluoretode:'F',cloretode:'Cl',brometode:'Br',iodetode:'I'})[acylHalide[2]],acidName='ácido '+acylHalide[1].replace(/-$/,'')+acylHalide[3]+'oico';
    const graph=parseIUPACName(acidName);if(!graph)return null;
    const adj=graph.atoms.map(()=>[]);for(const bond of graph.bonds){adj[bond.a].push({i:bond.b,o:bond.o});adj[bond.b].push({i:bond.a,o:bond.o});}
    const carbonyl=graph.atoms.findIndex((atom,i)=>atom.el==='C'&&adj[i].some(edge=>graph.atoms[edge.i].el==='O'&&edge.o>=1.75)&&adj[i].some(edge=>graph.atoms[edge.i].el==='O'&&edge.o===1));
    const hydroxy=carbonyl<0?null:adj[carbonyl].find(edge=>graph.atoms[edge.i].el==='O'&&edge.o===1&&adj[edge.i].length===1);if(!hydroxy)return null;
    graph.atoms[hydroxy.i].el=halide;return validateNamedGraph(graph);
  }
  const vonBaeyer=s.match(/^(.*?)(biciclo|bicyclo|triciclo|tricyclo|tetraciclo|tetracyclo|pentaciclo|pentacyclo|hexaciclo|hexacyclo)\[([^\]]+)\]([a-z]+?)(?:ano|ane)$/);
  if(vonBaeyer){
    const ranks={biciclo:2,bicyclo:2,triciclo:3,tricyclo:3,tetraciclo:4,tetracyclo:4,pentaciclo:5,pentacyclo:5,hexaciclo:6,hexacyclo:6},parsed=parseVonBaeyerDescriptor(vonBaeyer[3]),stem=IUPAC_STEMS[parsed?.total];
    if(parsed&&parsed.cycleRank===ranks[vonBaeyer[2]]&&parsed.total<=20&&stem===vonBaeyer[4]){
      const prefixParts=vonBaeyer[1].split('-'),replacementParts=[],substituentParts=[];
      const replacementToken=/^(?:(?:di|tri|tetra|penta|hexa|hepta|octa|nona|deca|undeca|dodeca|trideca|tetradeca|pentadeca|hexadeca|heptadeca|octadeca))?(?:oxa|tia|thia|aza)$/;
      let prefixValid=prefixParts.length===1&&prefixParts[0]==='';
      if(!prefixValid&&prefixParts.length%2===0){
        prefixValid=true;
        for(let partIndex=0;partIndex<prefixParts.length;partIndex+=2){
          if(!/^\d+(?:,\d+)*$/.test(prefixParts[partIndex])){prefixValid=false;break;}
          const pair=prefixParts.slice(partIndex,partIndex+2);
          (replacementToken.test(pair[1])?replacementParts:substituentParts).push(...pair);
        }
      }
      const replacementRaw=replacementParts.join('-'),replacementDescriptors=replacementRaw?parseReplacementDescriptors(replacementRaw,parsed.total,true):null;
      const substituentText=substituentParts.join('-'),prefixes=parsePrefixNames(substituentText,true);
      if(prefixValid&&(!replacementRaw||replacementDescriptors)&&prefixes&&prefixes.every(prefix=>Number.isInteger(prefix.loc)&&prefix.loc>=1&&prefix.loc<=parsed.total)){
        const graph=buildNamedVonBaeyer(parsed);
        if(graph){
          for(const[loc,element]of replacementDescriptors||[])graph.atoms[loc-1].el=element;
          for(const prefix of prefixes)addNamedPrefix(graph,prefix.loc-1,prefix.name);
          try{return finish(graph,parsed.total,true,{doubles:[],triples:[],locants:[]});}catch(error){/* invalid valence or unsupported substituent */}
        }
      }
    }
  }
  const esterName=/^(.*?)oatode(.+?)a$/i.exec(s);
  if(esterName){
    if(stereo.length)return null;
    const esterAlkyl=esterName[2];
    if(!parseAlkylPrefixName(esterAlkyl))return null;
    const acidGraph=parseIUPACName('ácido '+esterName[1]+'oico');
    if(!acidGraph)return null;
    const acidAdj=acidGraph.atoms.map(()=>[]);
    for(const b of acidGraph.bonds){acidAdj[b.a].push({i:b.b,o:b.o});acidAdj[b.b].push({i:b.a,o:b.o});}
    const carbonyl=acidGraph.atoms.findIndex((a,i)=>a.el==='C'&&acidAdj[i].some(e=>acidGraph.atoms[e.i].el==='O'&&e.o>=1.75)&&acidAdj[i].some(e=>acidGraph.atoms[e.i].el==='O'&&e.o===1));
    if(carbonyl<0)return null;
    const hydroxyl=acidAdj[carbonyl].find(e=>acidGraph.atoms[e.i].el==='O'&&e.o===1&&acidAdj[e.i].length===1);
    if(!hydroxyl)return null;
    addNamedPrefix(acidGraph,hydroxyl.i,esterAlkyl);
    return validateNamedGraph(acidGraph);
  }
  for(const heterocycle of allHeterocycleParents()){
    const ending=heterocycle.hydride.slice(heterocycle.name.length);
    const heterocycleName=new RegExp('^(.*?)'+heterocycle.name+'(?:'+ending+'|-(\\d+(?:,\\d+)*)-(ona|diona|triona))$').exec(s);
    if(heterocycleName){
      const prefixes=parsePrefixNames(heterocycleName[1],true),carbonylLocants=heterocycleName[2]?heterocycleName[2].split(',').map(Number):[];
      if(!prefixes||prefixes.some(p=>p.loc>heterocycle.size))continue;
      if(carbonylLocants.length!==({ona:1,diona:2,triona:3}[heterocycleName[3]]||0)||new Set(carbonylLocants).size!==carbonylLocants.length||carbonylLocants.some(loc=>loc<1||loc>heterocycle.size))continue;
      const graph=buildNamedHeterocycle(heterocycle,carbonylLocants);if(!graph)continue;
      for(const prefix of prefixes)addNamedPrefix(graph,prefix.loc-1,prefix.name);
      const parent=carbonylLocants.length?{kind:'ketone',doubles:[],triples:[],locants:carbonylLocants}:{doubles:[],triples:[],locants:[]};
      return finish(graph,heterocycle.size,true,parent);
    }
  }
  const systematicHantzsch=parseSystematicHantzschName(s);
  if(systematicHantzsch){
    const prefixes=parsePrefixNames(systematicHantzsch.prefixes,true);if(!prefixes||prefixes.some(prefix=>prefix.loc>systematicHantzsch.size))return null;
    const graph={atoms:[],bonds:[]};
    for(let loc=1;loc<=systematicHantzsch.size;loc++)addNameAtom(graph,systematicHantzsch.heteroAt.get(loc)||'C');
    for(let loc=0;loc<systematicHantzsch.size;loc++)addNameBond(graph,loc,(loc+1)%systematicHantzsch.size);
    for(const prefix of prefixes)addNamedPrefix(graph,prefix.loc-1,prefix.name);
    return finish(graph,systematicHantzsch.size,true,{doubles:[],triples:[],locants:[]});
  }
  const aromaticSuffixKinds=['polyacid','polyAldehyde','sulfonicAcid','sulfinicAcid','phosphonicAcid'];
  const aromaticSuffixes=aromaticSuffixKinds.flatMap(kind=>Object.keys(IUPAC_SUFFIX_BY_KIND[kind])).sort((a,b)=>b.length-a.length).join('|');
  const aromaticAttachedSuffix=new RegExp('^(.*?)benzeno-(\\d+(?:,\\d+)*)-('+aromaticSuffixes+')$').exec(s);
  if(aromaticAttachedSuffix){
    if(stereo.length)return null;
    const kind=suffixKind(aromaticAttachedSuffix[3]),prefixes=parsePrefixNames(aromaticAttachedSuffix[1],true),locants=parseLocantList(aromaticAttachedSuffix[2],IUPAC_SUFFIX_COUNT[aromaticAttachedSuffix[3]]),parent={kind,doubles:[1,3,5],triples:[],locants:locants||[]};
    if(aromaticSuffixKinds.includes(kind)&&prefixes&&locants&&locants.every(loc=>loc<=6)&&validNamedParent(parent,6,true)&&hasPreferredNumbering(parent,prefixes,6,true,false,stereo))
      return finish(makeNamedChain(6,true,parent,prefixes),6,true,parent);
  }
  if(s==='fenol')return finish(makeNamedChain(6,true,{kind:null,doubles:[1,3,5]},[{loc:1,name:'hidroxi'}]),6,true,{doubles:[1,3,5]});
  if(s==='benzenamina'||s==='aminobenzeno')return finish(makeNamedChain(6,true,{kind:null,doubles:[1,3,5]},[{loc:1,name:'amino'}]),6,true,{doubles:[1,3,5]});
  const benzoHydrazide=s.match(/^(.*?)benzohidrazida$/);
  if(benzoHydrazide){
    const prefixes=parsePrefixNames(benzoHydrazide[1],true),parent={kind:'ringHydrazide',doubles:[1,3,5],triples:[],locants:[1]};
    if(prefixes&&validNamedParent(parent,6,true)&&hasPreferredNumbering(parent,prefixes,6,true,false,stereo))
      return finish(makeNamedChain(6,true,parent,prefixes),6,true,parent);
  }
  const benzenecarbohydrazide=s.match(/^(.*?)benzenocarbohidrazida$/);
  if(benzenecarbohydrazide){
    const prefixes=parsePrefixNames(benzenecarbohydrazide[1],true),parent={kind:'ringHydrazide',doubles:[1,3,5],triples:[],locants:[1]};
    if(prefixes&&validNamedParent(parent,6,true)&&hasPreferredNumbering(parent,prefixes,6,true,false,stereo))
      return finish(makeNamedChain(6,true,parent,prefixes),6,true,parent);
  }
  const benzenecarboperoxoic=s.match(/^(.*?)benzenocarboperoxoico$/);
  if(benzenecarboperoxoic){
    const prefixes=parsePrefixNames(benzenecarboperoxoic[1],true),acidParent={kind:null,doubles:[],triples:[],locants:[1]};
    if(prefixes&&hasPreferredNumbering(acidParent,prefixes,6,true,true,stereo)){
      const aromaticParent={kind:null,doubles:[1,3,5],triples:[],locants:[]},graph=makeNamedChain(6,true,aromaticParent,prefixes);
      const carbonyl=addNameAtom(graph,'C'),oxo=addNameAtom(graph,'O'),proximal=addNameAtom(graph,'O'),terminal=addNameAtom(graph,'O');
      addNameBond(graph,0,carbonyl);addNameBond(graph,carbonyl,oxo,2);addNameBond(graph,carbonyl,proximal);addNameBond(graph,proximal,terminal);
      return finish(graph,6,true,acidParent);
    }
  }
  const benzoic=s.match(/^(.*?)(?:benzoico|benzenocarboxilico)$/);
  if(benzoic){
    const prefixes=parsePrefixNames(benzoic[1],true),acidParent={kind:null,doubles:[],triples:[],locants:[1]};
    if(prefixes&&validNamedParent(acidParent,6,true)&&(!prefixes.hasUnlocated||prefixes.length===1&&parentIsVertexTransitive(6,true,acidParent.doubles,acidParent.triples,acidParent.locants))&&hasPreferredNumbering(acidParent,prefixes,6,true,true,stereo)){
      const aromaticParent={kind:null,doubles:[1,3,5],triples:[],locants:[]},g=makeNamedChain(6,true,aromaticParent,prefixes);
      const carbonyl=addNameAtom(g,'C'),oxo=addNameAtom(g,'O'),hydroxy=addNameAtom(g,'O');
      addNameBond(g,0,carbonyl);addNameBond(g,carbonyl,oxo,2);addNameBond(g,carbonyl,hydroxy);
      return finish(g,6,true,acidParent);
    }
  }
  const aromaticCarbonyl=s.match(/^(.*?)(benzaldeido|benzamida)$/);
  if(aromaticCarbonyl){
    const prefixes=parsePrefixNames(aromaticCarbonyl[1],true),parent={kind:null,doubles:[1,3,5],triples:[],locants:[]},numberingParent={kind:null,doubles:[],triples:[],locants:[1]};
    if(prefixes&&hasPreferredNumbering(numberingParent,prefixes,6,true,true,stereo)){
      const g=makeNamedChain(6,true,parent,prefixes),carbonyl=addNameAtom(g,'C'),oxo=addNameAtom(g,'O');
      addNameBond(g,0,carbonyl);addNameBond(g,carbonyl,oxo,2);
      if(aromaticCarbonyl[2]==='benzamida'){const nitrogen=addNameAtom(g,'N');addNameBond(g,carbonyl,nitrogen);}
      return finish(g,6,true,numberingParent);
    }
  }
  const benz=s.match(/^(.*)benzeno$/);
  if(benz){let pref=parsePrefixNames(benz[1],true);const aromaticParent={kind:null,doubles:[],triples:[],locants:[]};if(pref&&(!pref.hasUnlocated||pref.length===1)&&hasPreferredNumbering(aromaticParent,pref,6,true,true,stereo)){const g=makeNamedChain(6,true,{kind:null,doubles:[1,3,5]},pref);return finish(g,6,true,aromaticParent);}}
  let nonPreferredCandidate=null;
  for(const[root,n]of IUPAC_ROOTS){
    let at=s.indexOf(root);
    while(at>=0){
      const rootAt=at;
      at=s.indexOf(root,rootAt+1);
      let cyclic=false,prefixEnd=rootAt;
      if(rootAt>=5&&s.slice(rootAt-5,rootAt)==='ciclo'){cyclic=true;prefixEnd=rootAt-5;}
      const prefixRaw=s.slice(0,prefixEnd),tail=s.slice(rootAt+root.length),parent=parseParentTail(tail,n,cyclic);
      if(!parent)continue;
      const prefixes=parsePrefixNames(prefixRaw,true);
      if(!prefixes)continue;
      if(prefixes.hasUnlocated&&prefixes.length&&!(n===1||(prefixes.length===1&&parentIsVertexTransitive(n,cyclic,parent.doubles,parent.triples,parent.locants))))continue;
      if(cyclic&&n<3)continue;
      if(!validNamedParent(parent,n,cyclic)||prefixes.some(p=>p.loc>n))continue;
      const longestParent=hasLongestNamedParent(parent,prefixes,n,cyclic),preferredNumbering=hasPreferredNumbering(parent,prefixes,n,cyclic,false,stereo);
      const graph=finish(makeNamedChain(n,cyclic,parent,prefixes),n,cyclic,parent);
      if(!longestParent||!preferredNumbering){
        if(!nonPreferredCandidate){
          const reasons=[];
          if(!longestParent)reasons.push('a cadeia principal indicada não é a mais longa');
          if(!preferredNumbering)reasons.push('a numeração não usa os menores locantes');
          graph.parseWarning='Aviso de nomenclatura: '+reasons.join(' e ')+'. A estrutura foi interpretada e desenhada.';
          nonPreferredCandidate=graph;
        }
        continue;
      }
      return graph;
    }
  }
  if(nonPreferredCandidate)return nonPreferredCandidate;
  return null;
}
/* Retained parent hydrides for common small saturated heterocycles. Larger
   rings use the systematic Hantzsch-Widman size stem and heteroatom prefix. */
const HETEROCYCLE_PARENTS=Object.freeze({
  'O:3':{name:'oxiran',hydride:'oxirano',size:3,hetero:'O'},'O:4':{name:'oxetan',hydride:'oxetano',size:4,hetero:'O'},'O:5':{name:'oxolan',hydride:'oxolano',size:5,hetero:'O'},'O:6':{name:'oxan',hydride:'oxano',size:6,hetero:'O'},
  'N:3':{name:'aziridin',hydride:'aziridina',size:3,hetero:'N'},'N:4':{name:'azetidin',hydride:'azetidina',size:4,hetero:'N'},'N:5':{name:'pirrolidin',hydride:'pirrolidina',size:5,hetero:'N'},'N:6':{name:'piperidin',hydride:'piperidina',size:6,hetero:'N'},
  'S:3':{name:'tiiran',hydride:'tiirano',size:3,hetero:'S'},'S:4':{name:'tietan',hydride:'tietano',size:4,hetero:'S'},'S:5':{name:'tiolan',hydride:'tiolano',size:5,hetero:'S'},'S:6':{name:'tian',hydride:'tiano',size:6,hetero:'S'}
});
const HETEROCYCLE_SIZE_STEMS=Object.freeze({7:'ep',8:'oc',9:'on',10:'ec'});
const HETEROCYCLE_PREFIXES=Object.freeze({N:'az',O:'ox',S:'ti'});
function heterocycleParent(element,size){
  const retained=HETEROCYCLE_PARENTS[element+':'+size];if(retained)return retained;
  const stem=HETEROCYCLE_SIZE_STEMS[size],prefix=HETEROCYCLE_PREFIXES[element];if(!stem||!prefix)return null;
  const name=prefix+stem+'an';return{name,hydride:name+'o',size,hetero:element};
}
function allHeterocycleParents(){
  const parents=Object.values(HETEROCYCLE_PARENTS);
  for(const element of Object.keys(HETEROCYCLE_PREFIXES))for(const size of Object.keys(HETEROCYCLE_SIZE_STEMS))parents.push(heterocycleParent(element,+size));
  return parents;
}
function buildNamedHeterocycle(parent,carbonylLocants=[]){
  const g={atoms:[],bonds:[]},cycle=[];
  for(let loc=1;loc<=parent.size;loc++)cycle.push(addNameAtom(g,loc===1?parent.hetero:'C'));
  for(let loc=0;loc<parent.size;loc++)addNameBond(g,cycle[loc],cycle[(loc+1)%parent.size]);
  for(const carbonylLocant of carbonylLocants){
    if(!Number.isInteger(carbonylLocant)||carbonylLocant<1||carbonylLocant>parent.size)return null;
    const o=addNameAtom(g,'O');addNameBond(g,cycle[carbonylLocant-1],o,2);
  }
  return g;
}
function buildNamedBicyclo(lengths){
  const [a,b,c]=lengths,total=a+b+c+2,g={atoms:[],bonds:[]};
  if(a<1||b<1||c<0||a<b||b<c||total>20)return null;
  for(let i=0;i<total;i++)addNameAtom(g,'C');
  const bridgeA=0,bridgeB=a+1,path1=[bridgeA],path2=[bridgeB],path3=[bridgeA];
  for(let i=0;i<a;i++)path1.push(i+1);
  path1.push(bridgeB);
  for(let i=0;i<b;i++)path2.push(a+2+i);
  path2.push(bridgeA);
  for(let i=0;i<c;i++)path3.push(a+b+2+i);
  path3.push(bridgeB);
  for(const path of [path1,path2,path3])for(let i=0;i<path.length-1;i++)addNameBond(g,path[i],path[i+1]);
  return g;
}
const HANTZSCH_ELEMENTS=Object.freeze(['O','S','N']);
const HANTZSCH_PREFIXES=Object.freeze({O:'oxa',S:'tia',N:'aza'});
function hantzschSaturatedEnding(size,heteroElements){
  const hasNitrogen=heteroElements.includes('N');
  if(size===3)return hasNitrogen?'iridina':'irano';
  if(size===4)return hasNitrogen?'etidina':'etano';
  if(size===5)return hasNitrogen?'olidina':'olano';
  if(size===6)return hasNitrogen?'inano':'ano';
  return({7:'epano',8:'ocano',9:'onano',10:'ecano'})[size]||null;
}
function hantzschHydrideName(size,locantsByElement){
  const elements=HANTZSCH_ELEMENTS.filter(element=>(locantsByElement.get(element)||[]).length);
  const total=elements.reduce((sum,element)=>sum+locantsByElement.get(element).length,0);
  if(total<2||size<3||size>10)return null;
  const ending=hantzschSaturatedEnding(size,elements);if(!ending)return null;
  const locants=elements.flatMap(element=>locantsByElement.get(element).slice().sort((a,b)=>a-b));
  const terms=elements.map(element=>{
    const count=locantsByElement.get(element).length,multiplier=count===1?'':IUPAC_MULTIPLIERS[count];
    return multiplier===undefined?null:(multiplier||'')+HANTZSCH_PREFIXES[element];
  });
  if(terms.some(term=>!term))return null;
  let prefix='';
  for(let i=0;i<terms.length;i++){
    let term=terms[i];
    if(term.endsWith('a')&&((terms[i+1]||ending)[0]||'').match(/[aeiou]/))term=term.slice(0,-1);
    prefix+=term;
  }
  return locants.join(',')+'-'+prefix+ending;
}
function parseSystematicHantzschName(name){
  if(!/\d+,\d+(?:,\d+)*-/.test(name))return null;
  const candidates=[];
  for(let size=3;size<=10;size++)for(let oxygens=0;oxygens<=size;oxygens++)for(let sulfurs=0;sulfurs+oxygens<=size;sulfurs++)for(let nitrogens=0;nitrogens+sulfurs+oxygens<=size;nitrogens++){
    const counts={O:oxygens,S:sulfurs,N:nitrogens},total=oxygens+sulfurs+nitrogens;if(total<2)continue;
    const placeholder=new Map(HANTZSCH_ELEMENTS.map(element=>[element,Array.from({length:counts[element]},(_,index)=>index+1)]));
    const generated=hantzschHydrideName(size,placeholder);if(!generated)continue;
    const suffix=generated.slice(generated.indexOf('-')+1),escaped=suffix.replace(/[.*+?^${}()|[\]\\]/g,'\\$&');
    const match=new RegExp('^(.*?)(\\d+(?:,\\d+)*-)'+escaped+'$').exec(name);if(!match)continue;
    const locants=match[2].slice(0,-1).split(',').map(Number);if(locants.length!==total||new Set(locants).size!==total||locants.some(loc=>loc<1||loc>size))continue;
    let offset=0;const heteroAt=new Map();
    for(const element of HANTZSCH_ELEMENTS)for(let count=0;count<counts[element];count++)heteroAt.set(locants[offset++],element);
    candidates.push({size,prefixes:match[1].replace(/-$/,''),heteroAt});
  }
  if(!candidates.length)return null;
  const signature=candidate=>candidate.size+'|'+[...candidate.heteroAt].sort((a,b)=>a[0]-b[0]).map(([loc,element])=>loc+':'+element).join(',')+'|'+candidate.prefixes;
  return new Set(candidates.map(signature)).size===1?candidates[0]:null;
}
function parseVonBaeyerDescriptor(descriptor){
  const parts=descriptor.split('.');if(parts.length<3)return null;
  const first=parts.slice(0,3).map(Number);if(first.some(value=>!Number.isInteger(value)||value<0)||first[0]<first[1]||first[1]<first[2]||first[0]<1||first[1]<1)return null;
  const bridges=[];
  for(const part of parts.slice(3)){
    const match=/^(\d+)\^\{?(\d+),(\d+)\}?$/.exec(part);if(!match)return null;
    const length=+match[1],a=+match[2],b=+match[3];if(a<1||b<=a)return null;
    bridges.push({length,a,b});
  }
  if(bridges.some((bridge,index)=>index&&bridges[index-1].length<bridge.length))return null;
  return{first,bridges,cycleRank:bridges.length+2,total:first.reduce((sum,value)=>sum+value,2)+bridges.reduce((sum,bridge)=>sum+bridge.length,0)};
}
function buildNamedVonBaeyer(parsed){
  if(!parsed||parsed.total>20||parsed.cycleRank>6)return null;
  const graph=buildNamedBicyclo(parsed.first);if(!graph)return null;
  // This path handles independent secondary bridges, whose heads belong to the numbered bicyclic base.
  const bicyclicSize=graph.atoms.length;
  for(const bridge of parsed.bridges){
    if(bridge.a>bicyclicSize||bridge.b>bicyclicSize||bridge.a===bridge.b)return null;
    let previous=bridge.a-1;
    for(let i=0;i<bridge.length;i++){
      const atom=addNameAtom(graph,'C');addNameBond(graph,previous,atom);previous=atom;
    }
    addNameBond(graph,previous,bridge.b-1);
  }
  return graph.atoms.length===parsed.total?graph:null;
}
/* Every naming rule records the exact source vertices and edges represented by its parent, suffixes and prefixes. */
function createIUPACCoverageLedger(atoms,edges,adj){
  const key=(a,b)=>a<b?a+','+b:b+','+a,sourceEdges=new Set(edges.map(edge=>key(edge.a,edge.c))),coveredAtoms=new Set(),coveredEdges=new Set();
  const markBond=(a,b)=>{const edgeKey=key(a,b);if(!sourceEdges.has(edgeKey))return false;coveredEdges.add(edgeKey);return true;};
  const markAtom=index=>{
    if(!Number.isInteger(index)||index<0||index>=atoms.length)return false;
    coveredAtoms.add(index);
    if(atoms[index].el!=='H')for(const edge of adj[index]||[])if(atoms[edge.i].el==='H'){
      coveredAtoms.add(edge.i);if(!markBond(index,edge.i))return false;
    }
    return true;
  };
  const markGroup=indices=>{
    const group=indices instanceof Set?indices:new Set(indices);
    for(const index of group)if(!markAtom(index))return false;
    for(const edge of edges)if(group.has(edge.a)&&group.has(edge.c)&&!markBond(edge.a,edge.c))return false;
    return true;
  };
  const markAttachedFragment=(fragment,anchors,expectedAnchor,expectedRoot)=>{
    const group=fragment instanceof Set?fragment:new Set(fragment),anchorSet=anchors instanceof Set?anchors:new Set(anchors),boundary=[];
    for(const edge of edges){
      if(group.has(edge.a)&&anchorSet.has(edge.c)||group.has(edge.c)&&anchorSet.has(edge.a))boundary.push(edge);
    }
    if(boundary.length!==1)return false;
    const edge=boundary[0],matches=(edge.a===expectedAnchor&&edge.c===expectedRoot)||(edge.c===expectedAnchor&&edge.a===expectedRoot);
    if(!matches||!markGroup(group))return false;
    return markBond(edge.a,edge.c);
  };
  const complete=()=>coveredAtoms.size===atoms.length&&edges.every(edge=>coveredEdges.has(key(edge.a,edge.c)));
  return{markAtom,markBond,markGroup,markAttachedFragment,complete,coveredAtoms,coveredEdges};
}
function iupacCoverageEdgesFromAdj(adj){
  const edges=[];for(let a=0;a<adj.length;a++)for(const edge of adj[a])if(a<edge.i)edges.push({a,c:edge.i,o:edge.o});return edges;
}
/* P-23: enumerate maximal simple rings, a main bridge, then independent secondary bridges. */
function nameSimpleVonBaeyerSystem(atoms,adj,edges,heavy){
  if(heavy.length<4||heavy.length>40||heavy.some(i=>!['C','N','O','S','F','Cl','Br','I'].includes(atoms[i].el)||(atoms[i].q||0)!==0)||edges.some(edge=>edge.o!==1))return null;
  const key=(a,b)=>a<b?a+','+b:b+','+a,all=new Set(heavy),degree=new Map(heavy.map(i=>[i,adj[i].filter(edge=>all.has(edge.i)).length])),queue=heavy.filter(i=>degree.get(i)<=1),core=new Set(heavy);
  for(let p=0;p<queue.length;p++){
    const atom=queue[p];if(!core.delete(atom))continue;
    for(const edge of adj[atom])if(core.has(edge.i)){const next=degree.get(edge.i)-1;degree.set(edge.i,next);if(next===1)queue.push(edge.i);}
  }
  if(core.size<4||core.size>20||[...core].some(atom=>!['C','N','O','S'].includes(atoms[atom].el)))return null;
  if(heavy.some(atom=>atoms[atom].stereo&&!core.has(atom)))return null;
  const stereocenters=[...core].filter(atom=>atoms[atom].stereo),cipGraph={atoms,bonds:edges.map(edge=>({a:edge.a,b:edge.c,o:edge.o,dir:edge.dir,dirFrom:edge.dirFrom}))};
  const coreEdges=[];for(const atom of core)for(const edge of adj[atom])if(core.has(edge.i)&&atom<edge.i)coreEdges.push({a:atom,b:edge.i,o:edge.o});
  const cycleRank=coreEdges.length-core.size+1;if(cycleRank<2||cycleRank>6)return null;
  const coreAdj=new Map([...core].map(atom=>[atom,adj[atom].filter(edge=>core.has(edge.i))]));
  const cycles=[],cycleKeys=new Set();let searchStates=0,searchOverflow=false;
  for(const start of [...core].sort((x,y)=>x-y)){
    const path=[start],visited=new Set(path);
    const walk=current=>{
      if(searchOverflow)return;if(++searchStates>100000){searchOverflow=true;return;}
      for(const edge of coreAdj.get(current)){
        if(edge.i===start&&path.length>=3){
          const edgeKeys=path.map((atom,index)=>key(atom,path[(index+1)%path.length])).sort(),signature=edgeKeys.join('|');
          if(!cycleKeys.has(signature)){cycleKeys.add(signature);cycles.push({path:path.slice(),edgeKeys:new Set(edgeKeys)});}continue;
        }
        if(edge.i<=start||visited.has(edge.i)||path.length>=core.size)continue;
        visited.add(edge.i);path.push(edge.i);walk(edge.i);path.pop();visited.delete(edge.i);
      }
    };
    walk(start);if(searchOverflow)return null;
  }
  if(!cycles.length)return null;
  const bridgePaths=cycle=>{
    const ring=new Set(cycle.path),found=[],signatures=new Set();let states=0,overflow=false;
    const save=path=>{const edgeKeys=path.slice(0,-1).map((atom,index)=>key(atom,path[index+1])).sort(),signature=edgeKeys.join('|');if(!signatures.has(signature)){signatures.add(signature);found.push(path.slice());}};
    for(const start of cycle.path){
      const path=[start],seen=new Set(path);
      const walk=current=>{
        if(overflow)return;if(++states>50000){overflow=true;return;}
        for(const edge of coreAdj.get(current)){
          if(ring.has(edge.i)){
            if(edge.i!==start&&!cycle.edgeKeys.has(key(current,edge.i)))save([...path,edge.i]);
            continue;
          }
          if(seen.has(edge.i)||path.length>=core.size)continue;
          seen.add(edge.i);path.push(edge.i);walk(edge.i);path.pop();seen.delete(edge.i);
        }
      };
      walk(start);if(overflow)return null;
    }
    return found;
  };
  const ringRoutes=(cycle,start,end)=>{
    const index=cycle.path.indexOf(start),target=cycle.path.indexOf(end),routes=[];
    for(const direction of [1,-1]){
      const route=[start];let cursor=index;
      while(cursor!==target&&route.length<=cycle.path.length){cursor=(cursor+direction+cycle.path.length)%cycle.path.length;route.push(cycle.path[cursor]);}
      if(route.at(-1)===end)routes.push(route);
    }
    return routes;
  };
  const extractSecondaryBridges=(baseAtoms,baseEdges)=>{
    const remaining=coreEdges.filter(edge=>!baseEdges.has(key(edge.a,edge.b))),residualAdj=new Map([...core].map(atom=>[atom,[]]));
    for(const edge of remaining){residualAdj.get(edge.a).push(edge);residualAdj.get(edge.b).push(edge);}
    const used=new Set(),bridges=[];
    for(const endpoint of baseAtoms)for(const firstEdge of residualAdj.get(endpoint)){
      const firstKey=key(firstEdge.a,firstEdge.b);if(used.has(firstKey))continue;
      const path=[endpoint];let current=endpoint,edge=firstEdge,guard=0;
      while(guard++<=core.size){
        const edgeKey=key(edge.a,edge.b);if(used.has(edgeKey))return null;used.add(edgeKey);
        const next=edge.a===current?edge.b:edge.a;path.push(next);
        if(baseAtoms.has(next)){if(next===endpoint)return null;bridges.push(path.slice());break;}
        const options=residualAdj.get(next);if(!options||options.length!==2)return null;
        const nextEdge=options.find(candidate=>key(candidate.a,candidate.b)!==edgeKey);if(!nextEdge)return null;
        current=next;edge=nextEdge;
      }
      if(guard>core.size+1)return null;
    }
    if(used.size!==remaining.length)return null;
    const covered=new Set(baseAtoms);
    for(const bridge of bridges)for(const atom of bridge.slice(1,-1)){if(covered.has(atom))return null;covered.add(atom);}
    return covered.size===core.size?bridges:null;
  };
  const branchLabel=(attachment,edge,blocked)=>{
    const atom=atoms[edge.i];if(edge.o!==1)return null;
    if(atom.el==='C')return describeAlkyl(edge.i,blocked,adj,atoms);
    if(atom.el==='O'){
      const other=adj[edge.i].filter(item=>item.i!==attachment&&atoms[item.i].el!=='H');
      if(!other.length)return'hidroxi';
      if(other.length===1&&atoms[other[0].i].el==='C'&&other[0].o===1){const alkyl=describeAlkyl(other[0].i,new Set([...blocked,edge.i]),adj,atoms);return alkoxyPrefixFromAlkyl(alkyl);}
    }
    if(atom.el==='N'&&adj[edge.i].filter(item=>atoms[item.i].el!=='H').length===1)return'amino';
    if(({F:1,Cl:1,Br:1,I:1})[atom.el]&&adj[edge.i].filter(item=>atoms[item.i].el!=='H').length===1)return({F:'fluoro',Cl:'cloro',Br:'bromo',I:'iodo'})[atom.el];
    return null;
  };
  const compareVectors=(left,right)=>{for(let i=0;i<Math.max(left.length,right.length);i++){const difference=(left[i]??Infinity)-(right[i]??Infinity);if(difference)return difference;}return 0;};
  const rankNames={2:'biciclo',3:'triciclo',4:'tetraciclo',5:'pentaciclo',6:'hexaciclo'},candidates=[];let assignmentStates=0;
  for(const cycle of cycles){
    const mains=bridgePaths(cycle);if(!mains)continue;
    for(const mainBridge of mains){
      const first=mainBridge[0],last=mainBridge.at(-1),baseAtoms=new Set([...cycle.path,...mainBridge.slice(1,-1)]),baseEdges=new Set([...cycle.edgeKeys,...mainBridge.slice(0,-1).map((atom,index)=>key(atom,mainBridge[index+1]))]);
      const secondary=extractSecondaryBridges(baseAtoms,baseEdges);if(!secondary||secondary.length!==cycleRank-2)continue;
      for(const start of [first,last]){
        const end=start===first?last:first,orientedMain=mainBridge[0]===start?mainBridge:mainBridge.slice().reverse(),routes=ringRoutes(cycle,start,end);
        if(routes.length!==2)continue;
        for(let longIndex=0;longIndex<2;longIndex++){
          const longRoute=routes[longIndex],otherRoute=routes[1-longIndex];if(longRoute.length<otherRoute.length)continue;
          const baseOrder=[...longRoute,...otherRoute.slice(1,-1).reverse(),...orientedMain.slice(1,-1)];
          if(baseOrder.length!==baseAtoms.size||new Set(baseOrder).size!==baseOrder.length)continue;
          if(++assignmentStates>20000)return null;
          const baseLocants=new Map(baseOrder.map((atom,index)=>[atom,index+1]));
          // P-23 separates bridge citation order from the order used to number bridge atoms.
          const bridgeLocants=bridge=>[baseLocants.get(bridge[0]),baseLocants.get(bridge.at(-1))].sort((a,b)=>a-b);
          const citedBridges=secondary.slice().sort((left,right)=>{
            const difference=(right.length-2)-(left.length-2);if(difference)return difference;
            return compareVectors(bridgeLocants(left),bridgeLocants(right));
          });
          const numberedBridges=secondary.slice().sort((left,right)=>{
            const leftLocants=bridgeLocants(left),rightLocants=bridgeLocants(right);
            return rightLocants[1]-leftLocants[1]||(right.length-left.length)||leftLocants[0]-rightLocants[0];
          });
          const bridgeDescriptors=citedBridges.map(bridge=>({length:bridge.length-2,locants:bridgeLocants(bridge)})),order=baseOrder.slice();let numberingValid=true;
          for(const bridge of numberedBridges){
            const locants=bridgeLocants(bridge);if(locants.some(loc=>!loc)){numberingValid=false;break;}
            const length=bridge.length-2;
            if(length){const oriented=baseLocants.get(bridge[0])>baseLocants.get(bridge.at(-1))?bridge:bridge.slice().reverse();order.push(...oriented.slice(1,-1));}
          }
          if(!numberingValid||order.length!==core.size||new Set(order).size!==core.size)continue;
          const positions=new Map(order.map((atom,index)=>[atom,index+1])),groups=new Map(),coverage=createIUPACCoverageLedger(atoms,edges,adj),accounted=new Set(core);let valid=true;
          for(const atom of core)if(!coverage.markAtom(atom))valid=false;
          for(const edge of coreEdges)if(!coverage.markBond(edge.a,edge.b))valid=false;
          for(const atom of core)for(const edge of adj[atom])if(!core.has(edge.i)&&atoms[edge.i].el!=='H'){
            const label=branchLabel(atom,edge,core);if(!label){valid=false;break;}
            if(!groups.has(label))groups.set(label,[]);groups.get(label).push(positions.get(atom));
            const fragment=new Set(collectConnectedAtoms(edge.i,core,adj,atoms));
            if(!coverage.markAttachedFragment(fragment,core,atom,edge.i)){valid=false;break;}
            for(const index of fragment)accounted.add(index);
          }
          if(!valid||heavy.some(atom=>!accounted.has(atom))||!coverage.complete())continue;
          const heteroByElement=new Map(HANTZSCH_ELEMENTS.map(element=>[element,order.map((atom,index)=>atoms[atom].el===element?index+1:null).filter(Number.isInteger)]));
          const allHeteroLocants=HANTZSCH_ELEMENTS.flatMap(element=>heteroByElement.get(element)).sort((a,b)=>a-b),perElementLocants=HANTZSCH_ELEMENTS.flatMap(element=>heteroByElement.get(element));
          const ringLengths=routes.map(route=>route.length-2).sort((a,b)=>b-a),mainLength=mainBridge.length-2,secondaryLengths=bridgeDescriptors.map(item=>item.length);
          const structuralScore=[-cycle.path.length,-mainLength,Math.abs(ringLengths[0]-ringLengths[1]),...secondaryLengths.map(length=>-length)];
          const substituentLocants=[...groups.values()].flat().sort((a,b)=>a-b),alpha=[...groups.keys()].sort(comparePrefixNames).map(prefixAlphaKey).join('|');
          const bridgeLocantSet=bridgeDescriptors.flatMap(item=>item.locants).sort((a,b)=>a-b),bridgeLocantSequence=bridgeDescriptors.flatMap(item=>item.locants);
          const descriptorScore=[...bridgeLocantSet,99,...bridgeLocantSequence,99,...allHeteroLocants,99,...perElementLocants,99,...substituentLocants];
          const groupPrefix=[...groups].sort((left,right)=>comparePrefixNames(left[0],right[0])).map(([name,locants])=>locants.sort((a,b)=>a-b).join(',')+'-'+(locants.length>1?(IUPAC_MULTIPLIERS[locants.length]||''):'')+name);
          const stereo=[];
          if(stereocenters.length){
            try{for(const atom of stereocenters){const kind=cipTetraDescriptor(cipGraphContext(cipGraph),atom);if(!kind){valid=false;break;}stereo.push({loc:positions.get(atom),kind});}}catch(error){valid=false;}
          }
          if(!valid)continue;
          candidates.push({structuralScore,descriptorScore,alpha,order,heteroByElement,bridgeDescriptors,mainLengths:ringLengths.concat(mainLength).sort((a,b)=>b-a),groupPrefix,stereo});
        }
      }
    }
  }
  if(!candidates.length)return null;
  candidates.sort((left,right)=>compareVectors(left.structuralScore,right.structuralScore)||compareVectors(left.descriptorScore,right.descriptorScore)||left.alpha.localeCompare(right.alpha,'pt'));
  const chosen=candidates[0],stem=IUPAC_STEMS[core.size];if(!stem)return null;
  const replacement=HANTZSCH_ELEMENTS.filter(element=>chosen.heteroByElement.get(element).length).map(element=>{
    const locants=chosen.heteroByElement.get(element),multiplier=locants.length>1?IUPAC_MULTIPLIERS[locants.length]:'';
    if(locants.length>1&&!multiplier)return null;
    return locants.join(',')+'-'+(multiplier||'')+HANTZSCH_PREFIXES[element];
  });
  if(replacement.some(part=>!part))return null;
  const secondary=chosen.bridgeDescriptors.map(item=>item.length+'^'+item.locants.join(','));
  const descriptor=[...chosen.mainLengths,...secondary].join('.');
  const prefix=[...chosen.groupPrefix,...replacement].join('-');
  const stereo=chosen.stereo.length?'('+chosen.stereo.sort((a,b)=>a.loc-b.loc).map(item=>item.loc+item.kind).join(',')+')-':'';
  return stereo+prefix+rankNames[cycleRank]+'['+descriptor+']'+stem+'ano';
}
function nameSimpleHeterocycle(atoms,adj,heavy,edges){
  const degree=atoms.map((_,i)=>adj[i].filter(e=>atoms[e.i].el!=='H').length),alive=new Set(heavy),queue=heavy.filter(i=>degree[i]<=1);
  for(let p=0;p<queue.length;p++){const u=queue[p];if(!alive.delete(u))continue;for(const e of adj[u])if(alive.has(e.i)&&--degree[e.i]===1)queue.push(e.i);}
  const ring=[...alive];if(ring.length<3)return null;
  const ringSet=new Set(ring),ringEdges=ring.reduce((n,i)=>n+adj[i].filter(e=>ringSet.has(e.i)).length,0)/2;
  if(ringEdges!==ring.length||ring.some(i=>adj[i].filter(e=>ringSet.has(e.i)).length!==2))return null;
  const hetero=ring.filter(i=>['O','N','S'].includes(atoms[i].el));if(!hetero.length||ring.some(i=>!['C','O','N','S'].includes(atoms[i].el)))return null;
  const polyheterocycle=hetero.length>1;
  if(polyheterocycle&&ring.length>10)return null;
  const parent=polyheterocycle?null:heterocycleParent(atoms[hetero[0]].el,ring.length);if(!polyheterocycle&&!parent)return null;
  const carbonyls=ring.filter(c=>adj[c].some(e=>atoms[e.i].el==='O'&&e.o>=1.75&&adj[e.i].filter(x=>atoms[x.i].el!=='H').length===1));
  if(carbonyls.length>3||polyheterocycle&&carbonyls.length||heavy.some(i=>(atoms[i].q||0)!==0)||ring.some(i=>adj[i].some(e=>ringSet.has(e.i)&&e.o!==1))||heavy.some(i=>atoms[i].stereo&&!ringSet.has(i)))return null;
  const routes=[];
  const seniority={O:0,S:1,N:2},seniorHetero=hetero.reduce((best,index)=>seniority[atoms[index].el]<seniority[atoms[best].el]?index:best,hetero[0]);
  const preferredStarts=hetero.filter(i=>atoms[i].el===atoms[seniorHetero].el);
  for(const start of preferredStarts)for(const first of adj[start].filter(e=>ringSet.has(e.i))){
    const order=[start];let prev=start,cur=first.i;
    while(cur!==start&&order.length<ring.length){order.push(cur);const next=adj[cur].find(e=>ringSet.has(e.i)&&e.i!==prev);if(!next)break;prev=cur;cur=next.i;}
    if(order.length===ring.length&&cur===start)routes.push(order);
  }
  if(routes.length<2)return null;
  const candidates=[];
  for(const order of routes){
    const coverage=createIUPACCoverageLedger(atoms,edges,adj),groups=new Map(),accounted=new Set(),carbonylLocants=carbonyls.map(carbonyl=>order.indexOf(carbonyl)+1).sort((a,b)=>a-b),heteroByElement=new Map(HANTZSCH_ELEMENTS.map(element=>[element,order.map((atom,loc)=>atoms[atom].el===element?loc+1:null).filter(Number.isInteger)])),heteroLocants=HANTZSCH_ELEMENTS.flatMap(element=>heteroByElement.get(element)),allHeteroLocants=heteroLocants.slice().sort((a,b)=>a-b);let valid=true;
    for(const atomIndex of order)if(!coverage.markAtom(atomIndex))valid=false;
    for(let p=0;p<order.length;p++)if(!coverage.markBond(order[p],order[(p+1)%order.length]))valid=false;
    for(let loc=0;loc<order.length&&valid;loc++)for(const edge of adj[order[loc]])if(!ringSet.has(edge.i)&&atoms[edge.i].el!=='H'){
      const atom=atoms[edge.i];let label=null;
      if(carbonyls.includes(order[loc])&&atom.el==='O'&&edge.o>=1.75){label='__carbonyl';accounted.add(edge.i);if(!coverage.markAtom(edge.i)||!coverage.markBond(order[loc],edge.i)){valid=false;break;}}
      else if(atom.el==='C'&&edge.o===1)label=describeAlkyl(edge.i,ringSet,adj,atoms);
      else if(atom.el==='C'&&edge.o===2)label=describeAlkylidene(edge.i,order[loc],ringSet,adj,atoms);
      else if(atom.el==='O'&&edge.o===1){
        const other=adj[edge.i].filter(x=>x.i!==order[loc]&&atoms[x.i].el!=='H');
        if(!other.length)label='hidroxi';
        else if(other.length===1&&atoms[other[0].i].el==='C'&&other[0].o===1){
          const alkyl=describeAlkyl(other[0].i,new Set([...ringSet,edge.i]),adj,atoms);
          label=alkoxyPrefixFromAlkyl(alkyl);
        }
      }else if(atom.el==='N'&&edge.o===1&&adj[edge.i].filter(x=>atoms[x.i].el!=='H').length===1)label='amino';
      else if(edge.o===1&&adj[edge.i].filter(x=>atoms[x.i].el!=='H').length===1)label=({F:'fluoro',Cl:'cloro',Br:'bromo',I:'iodo'})[atom.el]||null;
      if(!label){valid=false;break;}
      if(label!=='__carbonyl'){
        if(!groups.has(label))groups.set(label,[]);groups.get(label).push(loc+1);
        const fragment=new Set(collectConnectedAtoms(edge.i,ringSet,adj,atoms));
        if(!coverage.markAttachedFragment(fragment,ringSet,order[loc],edge.i)){valid=false;break;}
        for(const i of fragment)accounted.add(i);
      }
    }
    if(!valid)continue;
    if(heavy.some(i=>!ringSet.has(i)&&!accounted.has(i))||!coverage.complete())continue;
    const locants=[...groups.values()].flat().sort((a,b)=>a-b),score=[...allHeteroLocants,99,...heteroLocants,99,...carbonylLocants,99,...locants];
    const stereocenters=order.filter(i=>atoms[i].stereo),stereo=[];
    if(stereocenters.length){
      const cipGraph={atoms,bonds:edges.map(e=>({a:e.a,b:e.c,o:e.o,dir:e.dir,dirFrom:e.dirFrom}))};
      try{for(const i of stereocenters)stereo.push({loc:order.indexOf(i)+1,kind:cipTetraDescriptor(cipGraphContext(cipGraph),i)});}catch(error){continue;}
      if(stereo.some(item=>!item.kind))continue;
    }
    candidates.push({groups,carbonylLocants,heteroLocants,score,stereo,order});
  }
  if(!candidates.length)return null;
  candidates.sort((a,b)=>compareNumberingScores(a.score,b.score));
  const chosen=candidates[0],multipliers=IUPAC_MULTIPLIERS;
  const prefix=[...chosen.groups].sort((a,b)=>comparePrefixNames(a[0],b[0])).map(([label,locants])=>locants.sort((a,b)=>a-b).join(',')+'-'+(multipliers[locants.length]||'')+label).join('-');
  const carbonylSuffix={1:'ona',2:'diona',3:'triona'}[chosen.carbonylLocants.length]||null;if(chosen.carbonylLocants.length&&!carbonylSuffix)return null;
  let parentName;
  if(polyheterocycle){
    const byElement=new Map(HANTZSCH_ELEMENTS.map(element=>[element,chosen.order.map((atom,loc)=>atoms[atom].el===element?loc+1:null).filter(Number.isInteger)]));
    parentName=hantzschHydrideName(ring.length,byElement);if(!parentName)return null;
  }else parentName=chosen.carbonylLocants.length?parent.name+'-'+chosen.carbonylLocants.join(',')+'-'+carbonylSuffix:parent.hydride;
  const stereo=chosen.stereo.length?'('+chosen.stereo.sort((a,b)=>a.loc-b.loc).map(item=>item.loc+item.kind).join(',')+')-':'';
  return stereo+prefix+(prefix&&polyheterocycle?'-':'')+parentName;
}
function hasCyclicAmideOrLactone(atoms,adj){
  for(const carbon of atoms.map((a,i)=>a.el==='C'?i:-1).filter(i=>i>=0)){
    if(!adj[carbon].some(e=>atoms[e.i].el==='O'&&e.o>=1.75))continue;
    for(const group of adj[carbon].filter(e=>e.o===1&&(atoms[e.i].el==='N'||atoms[e.i].el==='O'))){
      if(atoms[group.i].el==='O'&&adj[group.i].filter(e=>atoms[e.i].el!=='H').length!==2)continue;
      const seen=new Set([group.i]),todo=[group.i];
      for(let p=0;p<todo.length;p++)for(const edge of adj[todo[p]])if(!(todo[p]===group.i&&edge.i===carbon)&&!seen.has(edge.i)){seen.add(edge.i);todo.push(edge.i);}
      if(seen.has(carbon))return true;
    }
  }
  return false;
}

function nameStructureIUPACCandidate(input){
  if(!input.atoms.length)return null;
  const sulfurAcylPrefixCache=new Map();
  const atoms=input.atoms.map(atom=>({...atom,stereo:atom.stereo?{...atom.stereo,refs:atom.stereo.refs.slice()}:null})),idx=new Map(atoms.map((a,i)=>[a.id,i])),adj=atoms.map(()=>[]),edges=[];
  for(const b of input.bonds){const a=idx.get(b.a),c=idx.get(b.b);if(a===undefined||c===undefined)continue;adj[a].push({i:c,o:b.o});adj[c].push({i:a,o:b.o});edges.push({a,c,o:b.o,dir:b.dir,dirFrom:b.dirFrom===b.a?a:b.dirFrom===b.b?c:undefined});}
  const cipGraph={atoms,bonds:edges.map(edge=>({a:edge.a,b:edge.c,o:edge.o,dir:edge.dir,dirFrom:edge.dirFrom}))};
  normalizeNonStereogenicTetrahedralMarks(cipGraph);
  const heavy=atoms.map((a,i)=>a.el==='H'?-1:i).filter(i=>i>=0);if(!heavy.length)return null;
  if(heavy.some(i=>atoms[i]._valenceWarning))return null;
  const seen=new Set([heavy[0]]),q=[heavy[0]];for(let h=0;h<q.length;h++)for(const e of adj[q[h]])if(atoms[e.i].el!=='H'&&!seen.has(e.i)){seen.add(e.i);q.push(e.i);}if(seen.size!==heavy.length)return null;
  const anhydrideName=nameSimpleAcidAnhydride(input);if(anhydrideName)return anhydrideName;
  const acyclicImideName=nameSimpleAcyclicImide(input);if(acyclicImideName)return acyclicImideName;
  const skeletalReplacementName=nameSimpleAcyclicReplacement(input,atoms,adj,heavy);if(skeletalReplacementName)return skeletalReplacementName;
  const heterocycleName=nameSimpleHeterocycle(atoms,adj,heavy,edges);if(heterocycleName)return heterocycleName;
  const cyclicReplacementName=nameSimpleCyclicReplacement(input,atoms,adj,heavy);if(cyclicReplacementName)return cyclicReplacementName;
  if(hasCyclicAmideOrLactone(atoms,adj))return null;
  const simpleNAmine=nameSimpleNAlkylAmine(atoms,adj,heavy);if(simpleNAmine)return simpleNAmine;
  const retainedHydrazideName=nameSimpleRetainedHydrazide(input);if(retainedHydrazideName)return retainedHydrazideName;
  const coverage=createIUPACCoverageLedger(atoms,edges,adj);
  const allCs=heavy.filter(i=>atoms[i].el==='C');if(!allCs.length||allCs.length>40)return null;
  let cs=allCs,cset=new Set(cs),cadj=new Map(cs.map(i=>[i,[]])),cedges=[];
  for(const e of edges)if(cset.has(e.a)&&cset.has(e.c)){cadj.get(e.a).push({i:e.c,o:e.o});cadj.get(e.c).push({i:e.a,o:e.o});cedges.push(e);}
  const dblOs=[],nitrileNs=[],thiolGroups=[],sulfurAcids=[],sulfurAmides=[],phosphonicAcids=[],imineGroups=[],peroxols=[],hydrazideGroups=[];
  const hydrogenCount=atom=>adj[atom].filter(edge=>atoms[edge.i].el==='H').length+
    implicitH(atoms[atom].el,atoms[atom].q||0,adj[atom].reduce((sum,edge)=>sum+edge.o,0));
  for(const carbon of cs)for(const firstEdge of adj[carbon].filter(edge=>atoms[edge.i].el==='O'&&edge.o===1)){
    const first=firstEdge.i;if((atoms[first].q||0)!==0)continue;
    const firstNeighbors=adj[first].filter(edge=>atoms[edge.i].el!=='H');
    if(firstNeighbors.length!==2||firstNeighbors.some(edge=>edge.i!==carbon&&atoms[edge.i].el!=='O'||edge.o!==1)||hydrogenCount(first)!==0)continue;
    const terminalEdge=firstNeighbors.find(edge=>edge.i!==carbon);if(!terminalEdge)continue;
    const terminal=terminalEdge.i,terminalNeighbors=adj[terminal].filter(edge=>atoms[edge.i].el!=='H');
    if((atoms[terminal].q||0)===0&&terminalNeighbors.length===1&&terminalNeighbors[0].i===first&&terminalNeighbors[0].o===1&&hydrogenCount(terminal)===1)
      peroxols.push({center:carbon,oxygens:[first,terminal]});
  }
  for(const c of cs){const ns=adj[c],heavyNs=ns.filter(e=>atoms[e.i].el!=='H');
    const dbO=ns.filter(e=>atoms[e.i].el==='O'&&e.o>=1.75),allSingleO=ns.filter(e=>atoms[e.i].el==='O'&&e.o<1.75);
    const singleO=allSingleO.filter(e=>adj[e.i].filter(x=>atoms[x.i].el!=='H').length===1),nSingle=ns.filter(e=>atoms[e.i].el==='N'&&e.o<1.75),nTriple=ns.filter(e=>atoms[e.i].el==='N'&&e.o>=2.75),halides=heavyNs.filter(e=>['F','Cl','Br','I'].includes(atoms[e.i].el)&&e.o===1);
    if(dbO.length){const carbonCount=heavyNs.filter(e=>atoms[e.i].el==='C').length;
      const esterO=allSingleO.filter(e=>{const bonded=adj[e.i].filter(x=>atoms[x.i].el!=='H');return bonded.length===2&&bonded.some(x=>x.i===c)&&bonded.some(x=>atoms[x.i].el==='C'&&x.i!==c);});
      const peroxyOxygens=allSingleO.flatMap(edge=>{
        const proximal=edge.i,neighbors=adj[proximal].filter(x=>atoms[x.i].el!=='H');
        if(edge.o!==1||neighbors.length!==2||!neighbors.some(x=>x.i===c&&x.o===1))return[];
        const terminalEdge=neighbors.find(x=>x.i!==c&&atoms[x.i].el==='O'&&x.o===1);if(!terminalEdge)return[];
        const terminalNeighbors=adj[terminalEdge.i].filter(x=>atoms[x.i].el!=='H');
        if((atoms[proximal].q||0)!==0||(atoms[terminalEdge.i].q||0)!==0||terminalNeighbors.length!==1||terminalNeighbors[0].i!==proximal||terminalNeighbors[0].o!==1||hydrogenCount(terminalEdge.i)!==1)return[];
        return[proximal,terminalEdge.i];
      });
      const isAcid=dbO.length===1&&allSingleO.length===1&&singleO.length===1&&!nSingle.length&&heavyNs.length===carbonCount+2;
      const isPeroxyAcid=dbO.length===1&&allSingleO.length===1&&peroxyOxygens.length===2&&!nSingle.length&&heavyNs.length===carbonCount+2;
      const isEster=dbO.length===1&&esterO.length===1&&!nSingle.length&&carbonCount>=1&&heavyNs.length===carbonCount+2;
      const hydrazideNitrogen=nSingle.length===1&&nSingle[0].o===1?nSingle[0].i:null;
      const attachedCarbon=heavyNs.find(edge=>atoms[edge.i].el==='C');
      const nitrogenNeighbors=hydrazideNitrogen===null?[]:adj[hydrazideNitrogen].filter(edge=>atoms[edge.i].el!=='H');
      const terminalNitrogenEdge=nitrogenNeighbors.find(edge=>atoms[edge.i].el==='N'&&edge.o===1);
      const terminalNitrogen=terminalNitrogenEdge?.i;
      const terminalNitrogenNeighbors=terminalNitrogen===undefined?[]:adj[terminalNitrogen].filter(edge=>atoms[edge.i].el!=='H');
      const proximalNSubRoots=nitrogenNeighbors.filter(edge=>edge.i!==c&&atoms[edge.i].el==='C'&&edge.o===1).map(edge=>edge.i);
      const terminalNSubRoots=terminalNitrogenNeighbors.filter(edge=>edge.i!==hydrazideNitrogen&&atoms[edge.i].el==='C'&&edge.o===1).map(edge=>edge.i);
      const proximalHydrazideBonds=nitrogenNeighbors.filter(edge=>edge.i===c||edge.i===terminalNitrogen);
      const terminalHydrazideBonds=terminalNitrogenNeighbors.filter(edge=>edge.i===hydrazideNitrogen);
      const isHydrazide=dbO.length===1&&!allSingleO.length&&nSingle.length===1&&carbonCount===1&&heavyNs.length===3&&attachedCarbon&&
        (atoms[hydrazideNitrogen].q||0)===0&&proximalNSubRoots.length<=1&&nitrogenNeighbors.length===2+proximalNSubRoots.length&&proximalHydrazideBonds.length===2&&
        nitrogenNeighbors.every(edge=>proximalHydrazideBonds.includes(edge)||proximalNSubRoots.includes(edge.i))&&terminalNitrogenEdge&&
        (atoms[terminalNitrogen].q||0)===0&&terminalNSubRoots.length<=2&&terminalNitrogenNeighbors.length===1+terminalNSubRoots.length&&terminalHydrazideBonds.length===1&&
        terminalNitrogenNeighbors.every(edge=>terminalHydrazideBonds.includes(edge)||terminalNSubRoots.includes(edge.i))&&
        hydrogenCount(hydrazideNitrogen)===1-proximalNSubRoots.length&&hydrogenCount(terminalNitrogen)===2-terminalNSubRoots.length;
      if(isHydrazide)hydrazideGroups.push({attachment:attachedCarbon.i,carbonyl:c,ox:dbO[0].i,nitrogen:hydrazideNitrogen,terminalNitrogen,proximalNSubRoots,terminalNSubRoots});
      const isAmide=dbO.length===1&&!allSingleO.length&&nSingle.length===1&&heavyNs.length===carbonCount+2&&!isHydrazide;
      const isAldehyde=dbO.length===1&&!allSingleO.length&&!nSingle.length&&carbonCount<=1&&heavyNs.length===carbonCount+1;
      const isKetone=dbO.length===1&&!allSingleO.length&&!nSingle.length&&carbonCount>=2&&heavyNs.length===carbonCount+1;
      const isAcidHalide=dbO.length===1&&!allSingleO.length&&!nSingle.length&&halides.length===1&&carbonCount<=1&&heavyNs.length===carbonCount+2;
      dblOs.push({c,ox:dbO.map(e=>e.i),singleO:singleO.map(e=>e.i),allSingleO:allSingleO.map(e=>e.i),peroxyOxygens,esterO:esterO.map(e=>e.i),nSingle:nSingle.map(e=>e.i),halides:halides.map(e=>e.i),carbonCount,isAcid,isPeroxyAcid,isEster,isAmide,isHydrazide,isAldehyde,isKetone,isAcidHalide});}
    if(nTriple.length)nitrileNs.push({c,ns:nTriple.map(e=>e.i)});
    for(const edge of ns.filter(e=>atoms[e.i].el==='N'&&e.o>=1.75)){
      const nitrogenNeighbors=adj[edge.i].filter(x=>atoms[x.i].el!=='H');
      if(nitrogenNeighbors.every(x=>atoms[x.i].el==='C')&&nitrogenNeighbors.filter(x=>x.o>=1.75).length===1&&nitrogenNeighbors.filter(x=>x.o===1&&atoms[x.i].el==='C').length<=1)
        imineGroups.push({c,n:edge.i,nSubRoots:nitrogenNeighbors.filter(x=>x.o===1&&atoms[x.i].el==='C').map(x=>x.i)});
    }
  }
  for(const sulfur of heavy.filter(i=>atoms[i].el==='S'&&(atoms[i].q||0)===0)){
    const neighbors=adj[sulfur].filter(e=>atoms[e.i].el!=='H'),carbons=neighbors.filter(e=>atoms[e.i].el==='C'&&e.o===1),oxo=neighbors.filter(e=>atoms[e.i].el==='O'&&e.o>=1.75),hydroxy=neighbors.filter(e=>atoms[e.i].el==='O'&&e.o===1&&adj[e.i].filter(x=>atoms[x.i].el!=='H').length===1);
    if(carbons.length===1&&hydroxy.length===1&&neighbors.length===carbons.length+oxo.length+hydroxy.length&&(oxo.length===1||oxo.length===2))
      sulfurAcids.push({sulfur,center:carbons[0].i,kind:oxo.length===2?'sulfonicAcid':'sulfinicAcid',oxygens:[...oxo.map(e=>e.i),...hydroxy.map(e=>e.i)]});
    const nitrogens=neighbors.filter(e=>atoms[e.i].el==='N'&&e.o===1);
    if(carbons.length===1&&nitrogens.length===1&&(oxo.length===1||oxo.length===2)&&neighbors.length===carbons.length+nitrogens.length+oxo.length){
      const nitrogen=nitrogens[0].i,nitrogenNeighbors=adj[nitrogen].filter(e=>atoms[e.i].el!=='H');
      if((atoms[nitrogen].q||0)===0&&nitrogenNeighbors.length===1&&nitrogenNeighbors[0].i===sulfur&&hydrogenCount(nitrogen)===2)
        sulfurAmides.push({sulfur,center:carbons[0].i,nitrogen,oxygens:oxo.map(e=>e.i),kind:oxo.length===2?'sulfonamide':'sulfinamide'});
    }
    if(carbons.length===1&&neighbors.length===1)thiolGroups.push({sulfur,center:carbons[0].i});
  }
  for(const phosphorus of heavy.filter(i=>atoms[i].el==='P'&&(atoms[i].q||0)===0)){
    const neighbors=adj[phosphorus].filter(e=>atoms[e.i].el!=='H'),carbons=neighbors.filter(e=>atoms[e.i].el==='C'&&e.o===1),oxo=neighbors.filter(e=>atoms[e.i].el==='O'&&e.o>=1.75),hydroxy=neighbors.filter(e=>atoms[e.i].el==='O'&&e.o===1&&adj[e.i].filter(x=>atoms[x.i].el!=='H').length===1);
    if(carbons.length===1&&oxo.length===1&&hydroxy.length===2&&neighbors.length===4)
      phosphonicAcids.push({phosphorus,center:carbons[0].i,oxygens:[...oxo.map(e=>e.i),...hydroxy.map(e=>e.i)]});
  }
  const esterGroups=dblOs.filter(x=>x.isEster),esterAuxCarbons=new Set();
  for(const ester of esterGroups){
    const oxygen=ester.esterO[0],alkylRoot=adj[oxygen].find(e=>e.i!==ester.c&&atoms[e.i].el==='C');
    if(!alkylRoot)return null;
    const alkylAtoms=collectAlkylAtoms(alkylRoot.i,new Set([oxygen]),adj,atoms);
    if(alkylAtoms.some(i=>adj[i].some(e=>!esterAuxCarbons.has(e.i)&&e.i!==oxygen&&atoms[e.i].el!=='C'&&atoms[e.i].el!=='H')))return null;
    for(const i of alkylAtoms)esterAuxCarbons.add(i);
    ester.alkylRoot=alkylRoot.i;ester.alkylAtoms=alkylAtoms;
  }
  const etherInfo=acyclicEtherLinks(allCs,adj,atoms,new Set(esterGroups.flatMap(group=>group.esterO)));
  // Linker selection compares component identity, so every bridge family must reuse this map.
  const sulfurLinkInfo=acyclicSulfurLinks(adj,atoms,etherInfo.componentOf),peroxideLinkInfo=acyclicPeroxideLinks(adj,atoms,etherInfo.componentOf);
  const linkerLinks=[...etherInfo.links,...sulfurLinkInfo.links,...peroxideLinkInfo.links];
  if(esterAuxCarbons.size){
    cs=allCs.filter(i=>!esterAuxCarbons.has(i));cset=new Set(cs);cadj=new Map(cs.map(i=>[i,[]]));cedges=[];
    for(const e of edges)if(cset.has(e.a)&&cset.has(e.c)){cadj.get(e.a).push({i:e.c,o:e.o});cadj.get(e.c).push({i:e.a,o:e.o});cedges.push(e);}
  }
  const oh=[];for(const i of heavy)if(atoms[i].el==='O'&&adj[i].some(e=>atoms[e.i].el==='C'&&e.o===1)&&adj[i].filter(e=>atoms[e.i].el!=='H').length===1)oh.push(adj[i].find(e=>atoms[e.i].el==='C').i);
  const cyclicAtoms=new Set(heavy),skeletalDegree=new Map(heavy.map(i=>[i,adj[i].filter(edge=>atoms[edge.i].el!=='H').length])),acyclicLeaves=heavy.filter(i=>skeletalDegree.get(i)<=1);
  for(let p=0;p<acyclicLeaves.length;p++){
    const atom=acyclicLeaves[p];if(!cyclicAtoms.delete(atom))continue;
    for(const edge of adj[atom])if(cyclicAtoms.has(edge.i)){const next=skeletalDegree.get(edge.i)-1;skeletalDegree.set(edge.i,next);if(next===1)acyclicLeaves.push(edge.i);}
  }
  const amideNitrogens=new Set([...dblOs.filter(group=>group.isAmide).flatMap(group=>group.nSingle),...hydrazideGroups.map(group=>group.nitrogen)]);
  const amineGroups=[];
  for(const nitrogen of heavy)if(atoms[nitrogen].el==='N'&&(atoms[nitrogen].q||0)===0){
    if(cyclicAtoms.has(nitrogen))continue;
    const neighbors=adj[nitrogen].filter(e=>atoms[e.i].el!=='H');
    if(neighbors.length<1||neighbors.length>3||neighbors.some(e=>atoms[e.i].el!=='C'||e.o!==1)||amideNitrogens.has(nitrogen)||nitrileNs.some(x=>x.ns.includes(nitrogen)))continue;
    amineGroups.push({nitrogen,roots:neighbors.map(e=>e.i)});
  }
  let amines=amineGroups.filter(group=>group.roots.length===1).map(group=>group.roots[0]),principalAmine=null;
  if(amineGroups.length===1&&amineGroups[0].roots.length>1){
    const group=amineGroups[0],options=group.roots.map(root=>({root,info:carbonParentGroupInfo(root,group.nitrogen,adj,atoms)}));
    const disjoint=options.every((option,i)=>options.slice(0,i).every(previous=>!previous.info||![...(option.info?.component||[])].some(atom=>previous.info.component.has(atom))));
    if(disjoint&&options.every(option=>option.info)){
      const compareParents=(a,b)=>Number(b.info.ringParent)-Number(a.info.ringParent)||b.info.parentLength-a.info.parentLength||b.info.unsaturationCount-a.info.unsaturationCount||a.info.attachmentLocant-b.info.attachmentLocant;
      options.sort(compareParents);
      const tied=options.filter(option=>compareParents(option,options[0])===0),sameParent=tied.every(option=>option.info.alkylName===tied[0].info.alkylName);
      if(sameParent){
        const selected=options[0],sideOptions=options.filter(option=>option!==selected);
        if(sideOptions.every(option=>option.info.alkylName)){
          principalAmine={nitrogen:group.nitrogen,attachment:selected.root,otherRoots:options.filter(option=>option!==selected).map(option=>option.root),nSubstituents:options.filter(option=>option!==selected).map(option=>option.info.alkylName),auxiliaryCarbons:new Set(options.filter(option=>option!==selected).flatMap(option=>[...option.info.component]))};
          amines=[selected.root];
        }
      }
    }
  }
  let principalImine=null;
  if(imineGroups.length===1&&imineGroups[0].nSubRoots.length===1){
    const group=imineGroups[0],root=group.nSubRoots[0],name=describeAlkyl(root,new Set([group.n]),adj,atoms),side=collectAlkylAtoms(root,new Set([group.n]),adj,atoms);
    if(name&&!side.includes(group.c))principalImine={nitrogen:group.n,root,name,auxiliaryCarbons:new Set(side)};
  }
  let kind=null,centers=[];
  const acids=dblOs.filter(x=>x.isAcid),esters=dblOs.filter(x=>x.isEster),amides=dblOs.filter(x=>x.isAmide),acidHalides=dblOs.filter(x=>x.isAcidHalide),nitriles=nitrileNs;
  const aldehydes=dblOs.filter(x=>x.isAldehyde),ketones=dblOs.filter(x=>x.isKetone);
  const functionalGroupCandidates={
    acid:acids.map(x=>x.c),peroxyAcid:dblOs.filter(x=>x.isPeroxyAcid).map(x=>x.c),sulfonicAcid:sulfurAcids.filter(x=>x.kind==='sulfonicAcid').map(x=>x.center),sulfinicAcid:sulfurAcids.filter(x=>x.kind==='sulfinicAcid').map(x=>x.center),phosphonicAcid:phosphonicAcids.map(x=>x.center),
    anhydride:[],ester:esters.map(x=>x.c),acidHalide:acidHalides.map(x=>x.c),amide:amides.map(x=>x.c),sulfonamide:sulfurAmides.filter(x=>x.kind==='sulfonamide').map(x=>x.center),sulfinamide:sulfurAmides.filter(x=>x.kind==='sulfinamide').map(x=>x.center),hydrazide:hydrazideGroups.map(x=>x.attachment),imide:[],nitrile:nitriles.map(x=>x.c),
    aldehyde:aldehydes.map(x=>x.c),ketone:ketones.map(x=>x.c),alcohol:oh,thiol:thiolGroups.map(x=>x.center),
    hydroperoxide:peroxols.map(x=>x.center),amine:amines,imine:imineGroups.map(x=>x.c)
  };
  for(const group of IUPAC_FUNCTIONAL_GROUP_SENIORITY){if(functionalGroupCandidates[group].length){kind=group;centers=functionalGroupCandidates[group].slice();break;}}
  let hydrazideParentCarbonNeighbors=[];
  if(kind==='hydrazide'){
    if(hydrazideGroups.length!==1)return null;
    const group=hydrazideGroups[0];hydrazideParentCarbonNeighbors=adj[group.attachment].filter(edge=>atoms[edge.i].el==='C'&&edge.i!==group.carbonyl);
    if(!centers.includes(group.attachment))return null;
    cs=cs.filter(i=>i!==group.carbonyl);cset=new Set(cs);cadj=new Map(cs.map(i=>[i,[]]));cedges=[];
    for(const edge of edges)if(cset.has(edge.a)&&cset.has(edge.c)){cadj.get(edge.a).push({i:edge.c,o:edge.o});cadj.get(edge.c).push({i:edge.a,o:edge.o});cedges.push(edge);}
  }
  let polycarboxyGroups=[],polyAldehydeGroups=[];
  if(kind==='acid'&&centers.length>2){
    const acidCenters=new Set(centers);
    polycarboxyGroups=acids.filter(group=>acidCenters.has(group.c)).map(group=>{
      const attachment=adj[group.c].find(edge=>edge.o===1&&atoms[edge.i].el==='C');
      return attachment?{...group,attachment:attachment.i}:null;
    });
    if(polycarboxyGroups.length!==centers.length||polycarboxyGroups.some(group=>!group||acidCenters.has(group.attachment)))return null;
    centers=polycarboxyGroups.map(group=>group.attachment);kind='polyacid';
  }
  if(kind==='aldehyde'&&centers.length>2){
    const aldehydeCenters=new Set(centers);
    polyAldehydeGroups=aldehydes.filter(group=>aldehydeCenters.has(group.c)).map(group=>{
      const attachment=adj[group.c].find(edge=>edge.o===1&&atoms[edge.i].el==='C');
      return attachment?{...group,attachment:attachment.i}:null;
    });
    if(polyAldehydeGroups.length!==centers.length||polyAldehydeGroups.some(group=>!group||aldehydeCenters.has(group.attachment)))return null;
    centers=polyAldehydeGroups.map(group=>group.attachment);kind='polyAldehyde';
  }
  if((kind==='acid'&&centers.length>2)||(kind==='ester'&&centers.length>1))return null;
  if(kind&&centers.length>IUPAC_MAX_MULTIPLIER_COUNT)return null;
  if(!kind){const vonBaeyer=nameSimpleVonBaeyerSystem(atoms,adj,edges,heavy);if(vonBaeyer)return vonBaeyer;}
  const etherAuxCarbons=new Set();
  if(linkerLinks.length){
    let parentComponent=null;
    if(centers.length){
      // Blue Book parent selection: maximize principal groups, then skeletal atoms (P-44.1/P-44.3).
      const counts=new Map();
      for(const center of centers){const component=etherInfo.componentOf.get(center);if(component)counts.set(component,(counts.get(component)||0)+1);}
      const linked=new Set(linkerLinks.flatMap(link=>link.components)),candidates=[...counts].filter(([component])=>linked.has(component));
      const componentPathScore=component=>{
        const carbonAdj=new Map([...component].map(atom=>[atom,adj[atom].filter(edge=>component.has(edge.i)&&atoms[edge.i].el==='C').map(edge=>edge.i)]));
        const edgeCount=[...carbonAdj.values()].reduce((sum,neighbors)=>sum+neighbors.length,0)/2;
        if(edgeCount!==component.size-1)return[counts.get(component)||0,component.size,0,0];
        const leaves=[...carbonAdj].filter(([,neighbors])=>neighbors.length<=1).map(([atom])=>atom),score=[0,0,0,0];
        for(let i=0;i<leaves.length;i++)for(let j=i;j<leaves.length;j++){
          const previous=new Map([[leaves[i],-1]]),todo=[leaves[i]];
          for(let p=0;p<todo.length;p++){const atom=todo[p];if(atom===leaves[j])break;for(const next of carbonAdj.get(atom))if(!previous.has(next)){previous.set(next,atom);todo.push(next);}}
          if(!previous.has(leaves[j]))continue;
          const path=[];for(let atom=leaves[j];atom!==-1;atom=previous.get(atom))path.push(atom);path.reverse();
          const groups=centers.filter(center=>path.includes(center)).length;
          let multiple=0,doubles=0;for(let p=0;p<path.length-1;p++){const bond=adj[path[p]].find(edge=>edge.i===path[p+1]);if(bond?.o>1){multiple++;if(bond.o<2.75)doubles++;}}
          const candidate=[groups,path.length,multiple,doubles];
          for(let p=0;p<candidate.length;p++){if(candidate[p]!==score[p]){if(candidate[p]>score[p])for(let q=0;q<score.length;q++)score[q]=candidate[q];break;}}
        }
        return score;
      };
      candidates.sort((left,right)=>{
        const a=componentPathScore(left[0]),b=componentPathScore(right[0]);
        for(let i=0;i<a.length;i++)if(a[i]!==b[i])return b[i]-a[i];
        return 0;
      });
      if(candidates.length)parentComponent=candidates[0][0];
      else if(counts.size===1)parentComponent=counts.keys().next().value;
    }else{
      const linkedComponents=[...new Set(linkerLinks.flatMap(link=>link.components))];
      const candidates=linkedComponents.filter(component=>linkedComponents.every(other=>other===component||linkerLinks.some(link=>link.components.includes(component)&&link.components.includes(other))));
      candidates.sort((a,b)=>b.size-a.size);parentComponent=candidates[0]||null;
    }
    if(parentComponent)for(const link of linkerLinks){
      const side=link.components[0]===parentComponent?link.components[1]:link.components[1]===parentComponent?link.components[0]:null;
      if(side)for(const atomIndex of side)etherAuxCarbons.add(atomIndex);
    }
    if(parentComponent&&centers.length)centers=centers.filter(center=>etherInfo.componentOf.get(center)===parentComponent);
  }
  const hydrazideAuxiliaryCarbons=kind==='hydrazide'?hydrazideGroups.flatMap(group=>[group.carbonyl,...group.proximalNSubRoots.flatMap(root=>collectAlkylAtoms(root,new Set([group.nitrogen]),adj,atoms)),...group.terminalNSubRoots.flatMap(root=>collectAlkylAtoms(root,new Set([group.terminalNitrogen]),adj,atoms))]):[];
  const auxiliaryCarbons=new Set([...esterAuxCarbons,...etherAuxCarbons,...polycarboxyGroups.map(group=>group.c),...polyAldehydeGroups.map(group=>group.c),...hydrazideAuxiliaryCarbons]),secondaryAmideCarbonyls=new Set();
  const aminePriority=IUPAC_FUNCTIONAL_GROUP_SENIORITY.indexOf('amine');
  const principalPriority=kind==='polyAldehyde'?'aldehyde':kind;
  if(kind&&centers.length&&IUPAC_FUNCTIONAL_GROUP_SENIORITY.indexOf(principalPriority)<aminePriority){
    const{componentOf}=carbonSkeletonComponents(cs,adj,atoms),principalComponents=new Set(centers.map(center=>componentOf.get(center)));
    if(principalComponents.size===1&&!principalComponents.has(undefined)){
      const principalComponent=principalComponents.values().next().value;
      const addDetachedAlkylRoots=(roots,blocked)=>{
        const sideRoots=roots.map(root=>({root,component:componentOf.get(root)}));
        if(!sideRoots.length||sideRoots.some((item,index)=>!item.component||item.component===principalComponent||sideRoots.slice(0,index).some(previous=>previous.component===item.component)))return;
        if(sideRoots.some(item=>!describeAlkyl(item.root,new Set([blocked]),adj,atoms)))return;
        for(const item of sideRoots)for(const carbon of collectAlkylAtoms(item.root,new Set([blocked]),adj,atoms))auxiliaryCarbons.add(carbon);
      };
      for(const group of amineGroups){
        const parentRoots=group.roots.filter(root=>componentOf.get(root)===principalComponent);
        if(parentRoots.length===1)addDetachedAlkylRoots(group.roots.filter(root=>root!==parentRoots[0]),group.nitrogen);
      }
      for(const group of imineGroups)if(componentOf.get(group.c)===principalComponent&&group.nSubRoots.length===1)
        addDetachedAlkylRoots(group.nSubRoots,group.n);
    }
  }
  if(kind==='amine'&&principalAmine)for(const i of principalAmine.auxiliaryCarbons)auxiliaryCarbons.add(i);
  if(kind==='imine'&&principalImine)for(const i of principalImine.auxiliaryCarbons)auxiliaryCarbons.add(i);
  for(const amide of amides){
    const nitrogen=amide.nSingle[0];
    if(kind==='amide'&&centers.includes(amide.c)){
      for(const edge of adj[nitrogen])if(edge.i!==amide.c&&atoms[edge.i].el==='C')for(const i of collectAlkylAtoms(edge.i,new Set([nitrogen]),adj,atoms))auxiliaryCarbons.add(i);
    }else if(kind==='acid'&&!centers.includes(amide.c)){
      const attachedCarbon=adj[nitrogen].find(e=>e.i!==amide.c&&atoms[e.i].el==='C');
      if(attachedCarbon){secondaryAmideCarbonyls.add(amide.c);auxiliaryCarbons.add(amide.c);for(const edge of adj[amide.c])if(edge.i!==nitrogen&&atoms[edge.i].el==='C')for(const i of collectAlkylAtoms(edge.i,new Set([amide.c]),adj,atoms))auxiliaryCarbons.add(i);}
    }
  }
  if(auxiliaryCarbons.size){
    cs=allCs.filter(i=>!auxiliaryCarbons.has(i));cset=new Set(cs);cadj=new Map(cs.map(i=>[i,[]]));cedges=[];
    for(const e of edges)if(cset.has(e.a)&&cset.has(e.c)){cadj.get(e.a).push({i:e.c,o:e.o});cadj.get(e.c).push({i:e.a,o:e.o});cedges.push(e);}
  }
  const core=new Set(cs),deg=new Map(cs.map(i=>[i,cadj.get(i).length]));let peel=cs.filter(i=>deg.get(i)<=1),removed=new Set();
  while(peel.length){const u=peel.pop();if(removed.has(u))continue;removed.add(u);for(const e of cadj.get(u)){if(!removed.has(e.i)){deg.set(e.i,deg.get(e.i)-1);if(deg.get(e.i)===1)peel.push(e.i);}}}
  const ringCore=cs.filter(i=>!removed.has(i));let ring=ringCore.length>=3&&ringCore.every(i=>cadj.get(i).filter(e=>ringCore.includes(e.i)).length===2)&&cedges.filter(e=>ringCore.includes(e.a)&&ringCore.includes(e.c)).length===ringCore.length;
  let aromatic=false;
  if(ring&&ringCore.length===6){
    const re=cedges.filter(e=>ringCore.includes(e.a)&&ringCore.includes(e.c)),allAromatic=re.length===6&&re.every(e=>e.o===1.5);
    const kekule=re.length===6&&re.every(e=>e.o===1||e.o===2)&&[...ringCore].every(i=>re.filter(e=>(e.a===i||e.c===i)&&e.o===2).length===1);
    aromatic=allAromatic||kekule;
  }
  let parentPath=null,isCycle=false,sideRingCore=null,sideRingAromatic=false;
  const principalAttachedToRing=centers.length>0&&centers.every(c=>adj[c].some(e=>ringCore.includes(e.i)));
  const ringIsPrincipal=ring&&(!centers.length||centers.every(c=>ringCore.includes(c))||principalAttachedToRing&&['acid','peroxyAcid','aldehyde','amide'].includes(kind));
  if(ringIsPrincipal){
    isCycle=true;const start=ringCore[0],neighbors=cadj.get(start).filter(e=>ringCore.includes(e.i));
    let cycle=[start],prev=start,cur=neighbors[0].i;
    while(cur!==start&&cycle.length<=ringCore.length){cycle.push(cur);const next=cadj.get(cur).find(e=>ringCore.includes(e.i)&&e.i!==prev);if(!next)break;prev=cur;cur=next.i;}
    if(cycle.length!==ringCore.length)return null;parentPath=cycle;
    if(kind==='hydrazide'&&centers.length===1&&ringCore.includes(centers[0])){
      const attachment=centers[0],group=hydrazideGroups[0],startAt=parentPath.indexOf(attachment);if(startAt<0)return null;
      const forward=[...parentPath.slice(startAt),...parentPath.slice(0,startAt)],reverse=[forward[0],...forward.slice(1).reverse()];
      const locantScore=path=>path.flatMap((atom,loc)=>adj[atom].some(edge=>atoms[edge.i].el!=='H'&&!path.includes(edge.i)&&edge.i!==group.carbonyl)?[loc+1]:[]).sort((a,b)=>a-b);
      const left=locantScore(forward),right=locantScore(reverse);let comparison=0;
      for(let i=0;i<Math.max(left.length,right.length);i++){comparison=(left[i]??Infinity)-(right[i]??Infinity);if(comparison)break;}
      parentPath=comparison<=0?forward:reverse;
    }
  }else{
    if(ring){sideRingCore=ringCore;sideRingAromatic=aromatic;aromatic=false;}
    isCycle=false;
    const pathCs=ring&&!ringIsPrincipal?cs.filter(i=>!ringCore.includes(i)):cs,pathSet=new Set(pathCs),pathAdj=new Map(pathCs.map(i=>[i,cadj.get(i).filter(e=>pathSet.has(e.i))])),pathEdges=cedges.filter(e=>pathSet.has(e.a)&&pathSet.has(e.c));
    if(pathEdges.length!==pathCs.length-1)return null;
    const leaves=pathCs.filter(i=>pathAdj.get(i).length<=1);if(!leaves.length)return null;
    let candidates=[];
    for(let i=0;i<leaves.length;i++)for(let j=i;j<leaves.length;j++){
      const start=leaves[i],end=leaves[j],prev=new Map([[start,-1]]),todo=[start];
      for(let h=0;h<todo.length;h++){const u=todo[h];if(u===end)break;for(const e of pathAdj.get(u))if(!prev.has(e.i)){prev.set(e.i,u);todo.push(e.i);}}
      if(!prev.has(end))continue;let path=[],u=end;while(u!==-1){path.push(u);u=prev.get(u);}path.reverse();
      candidates.push(path);
    }
    if(!candidates.length)return null;
    function pathUnsaturation(path){let multiple=0,doubles=0;for(let k=0;k<path.length-1;k++){const e=cadj.get(path[k]).find(x=>x.i===path[k+1]);if(e&&e.o>1){multiple++;if(e.o<2.75)doubles++;}}return{multiple,doubles};}
    function compareScores(a,b){for(let i=0;i<Math.max(a.length,b.length);i++){const d=(a[i]??999)-(b[i]??999);if(d)return d;}return 0;}
    function bestPathScore(path){const forward=orientationScore(path),reverse=orientationScore(path.slice().reverse());return compareScores(forward,reverse)<=0?forward:reverse;}
    function orientationPriorityScore(path){
      const suffix=centers.filter(center=>path.includes(center)).map(center=>path.indexOf(center)+1).sort((a,b)=>a-b),multiple=[],doubles=[];
      if(!aromatic){for(let k=0;k<path.length-1;k++){const edge=cadj.get(path[k]).find(item=>item.i===path[k+1]);if(edge&&edge.o>1){multiple.push(k+1);if(edge.o<2.75)doubles.push(k+1);}}}
      return[...suffix,99,...multiple,99,...doubles];
    }
    function bestPriorityScore(path){const forward=orientationPriorityScore(path),reverse=orientationPriorityScore(path.slice().reverse());return compareScores(forward,reverse)<=0?forward:reverse;}
    // Blue Book order: principal groups, chain length, unsaturation count/type, then locants.
    candidates.sort((a,b)=>{
      const principalGroupsA=centers.filter(center=>a.includes(center)).length,principalGroupsB=centers.filter(center=>b.includes(center)).length;
      if(principalGroupsA!==principalGroupsB)return principalGroupsB-principalGroupsA;
      const x=pathUnsaturation(a),y=pathUnsaturation(b);
      return b.length-a.length||y.multiple-x.multiple||y.doubles-x.doubles||compareScores(bestPriorityScore(a),bestPriorityScore(b))||compareScores(bestPathScore(a),bestPathScore(b));
    });parentPath=candidates[0];
  }
  let ringAcidCenter=null;
  if(kind==='alcohol'&&!isCycle)centers=centers.filter(center=>parentPath.includes(center));
  if(centers.some(c=>!parentPath.includes(c))){
    if(isCycle&&centers.length>1&&kind==='acid'&&centers.every(c=>adj[c].some(e=>ringCore.includes(e.i)))){
      const acidCenters=new Set(centers);
      polycarboxyGroups=acids.filter(group=>acidCenters.has(group.c)).map(group=>{
        const attachment=adj[group.c].find(edge=>edge.o===1&&ringCore.includes(edge.i));
        return attachment?{...group,attachment:attachment.i}:null;
      });
      if(polycarboxyGroups.length!==centers.length||polycarboxyGroups.some(group=>!group))return null;
      centers=polycarboxyGroups.map(group=>group.attachment);kind='polyacid';
    }else if(isCycle&&centers.length===1&&kind==='acid'&&centers.every(c=>adj[c].some(e=>ringCore.includes(e.i)))){
      ringAcidCenter=centers[0];const attach=adj[centers[0]].find(e=>ringCore.includes(e.i)).i;kind='ringacid';centers=[attach];
    }else if(isCycle&&centers.length===1&&kind==='peroxyAcid'&&centers.every(c=>adj[c].some(e=>ringCore.includes(e.i)))){
      ringAcidCenter=centers[0];const attach=adj[centers[0]].find(e=>ringCore.includes(e.i)).i;kind='ringPeroxyAcid';centers=[attach];
    }else if(isCycle&&centers.length>1&&kind==='aldehyde'&&centers.every(c=>adj[c].some(e=>ringCore.includes(e.i)))){
      const aldehydeCenters=new Set(centers);
      polyAldehydeGroups=aldehydes.filter(group=>aldehydeCenters.has(group.c)).map(group=>{
        const attachment=adj[group.c].find(edge=>edge.o===1&&ringCore.includes(edge.i));
        return attachment?{...group,attachment:attachment.i}:null;
      });
      if(polyAldehydeGroups.length!==centers.length||polyAldehydeGroups.some(group=>!group))return null;
      centers=polyAldehydeGroups.map(group=>group.attachment);kind='polyAldehyde';
    }else if(isCycle&&centers.length===1&&kind==='aldehyde'&&centers.every(c=>adj[c].some(e=>ringCore.includes(e.i)))){
      ringAcidCenter=centers[0];const attach=adj[centers[0]].find(e=>ringCore.includes(e.i)).i;kind='ringaldehyde';centers=[attach];
    }else if(isCycle&&centers.length===1&&kind==='amide'&&centers.every(c=>adj[c].some(e=>ringCore.includes(e.i)))){
      ringAcidCenter=centers[0];const attach=adj[centers[0]].find(e=>ringCore.includes(e.i)).i;kind='ringamide';centers=[attach];
    }else return null;
  }
  if(kind==='hydrazide'){
    const group=hydrazideGroups[0],attachedToRing=isCycle&&ringCore.includes(group.attachment);
    if(attachedToRing){
      const ringBonds=cedges.filter(edge=>ringCore.includes(edge.a)&&ringCore.includes(edge.c));
      if(!aromatic&&ringBonds.some(edge=>edge.o!==1))return null;
      kind='ringHydrazide';
    }else if(isCycle||sideRingCore||hydrazideParentCarbonNeighbors.length>1)return null;
  }
  if(kind==='acid'&&centers.length===2&&(!centers.includes(parentPath[0])||!centers.includes(parentPath[parentPath.length-1])))return null;
  if(kind==='peroxyAcid'&&(centers.length<1||centers.length>2||!centers.every(center=>center===parentPath[0]||center===parentPath[parentPath.length-1])))return null;
  if(parentPath.length>20)return null;
  function describeArylGroup(root,path){
    if(!sideRingCore||!sideRingAromatic||sideRingCore.length!==6||!sideRingCore.includes(root)||sideRingCore.some(i=>atoms[i].el!=='C'))return null;
    const ringSet=new Set(sideRingCore),neighbors=adj[root].filter(e=>ringSet.has(e.i));if(neighbors.length!==2)return null;
    const choices=[];
    for(const first of neighbors){
      const order=[root];let prev=root,cur=first.i;
      while(cur!==root&&order.length<6){order.push(cur);const next=adj[cur].find(e=>ringSet.has(e.i)&&e.i!==prev);if(!next)break;prev=cur;cur=next.i;}
      if(order.length!==6)continue;
      const groups=new Map(),blocked=new Set([...path,...sideRingCore]);let valid=true;
      for(let k=0;k<order.length;k++)for(const edge of adj[order[k]])if(!blocked.has(edge.i)&&atoms[edge.i].el!=='H'){
        const label=externalLabel(order[k],edge,[...path,...sideRingCore]);if(!label){valid=false;break;}
        if(!groups.has(label))groups.set(label,[]);groups.get(label).push(k+1);
      }
      if(!valid)continue;
      const score=[...groups].flatMap(([name,locs])=>locs.sort((a,b)=>a-b)).sort((a,b)=>a-b);
      choices.push({groups,score});
    }
    if(!choices.length)return null;
    choices.sort((a,b)=>compareNumberingScores(a.score,b.score));
    const groups=choices[0].groups,locantPrefix=[...groups].sort((a,b)=>comparePrefixNames(a[0],b[0])).map(([name,locs])=>locs.sort((a,b)=>a-b).join(',')+'-'+name).join('-');
    return locantPrefix+'fenil';
  }
  function sulfurAcylPrefix(root,sulfur,oxoCount,path,alkylName){
    const key=sulfur+':'+root+':'+oxoCount;if(sulfurAcylPrefixCache.has(key))return sulfurAcylPrefixCache.get(key);
    const suffix=oxoCount===1?'sulfinico':'sulfonico',acylSuffix=oxoCount===1?'sulfinil':'sulfonil',side=new Set(collectAlkylAtoms(root,new Set([...path,sulfur]),adj,atoms));
    const oxoAtoms=adj[sulfur].filter(edge=>atoms[edge.i].el==='O'&&edge.o>=1.75).map(edge=>edge.i);side.add(sulfur);for(const oxygen of oxoAtoms)side.add(oxygen);
    const fragment={atoms:[],bonds:[]},map=new Map();
    for(const source of side){map.set(source,fragment.atoms.length);fragment.atoms.push({...atoms[source],id:fragment.atoms.length,stereo:null});}
    for(const edge of edges)if(side.has(edge.a)&&side.has(edge.c))fragment.bonds.push({a:map.get(edge.a),b:map.get(edge.c),o:edge.o});
    const hydroxy=fragment.atoms.length;fragment.atoms.push({el:'O',q:0,id:hydroxy,x:0,y:0});fragment.bonds.push({a:map.get(sulfur),b:hydroxy,o:1});
    const acidName=nameStructureIUPAC(fragment);let prefix=null;
    if(acidName?.startsWith('ácido ')){
      let acidBody=acidName.slice('ácido '.length);
      if(acidBody.endsWith(suffix)){
        prefix=acidBody.slice(0,-suffix.length)+acylSuffix;
        prefix=prefix.replace(/-1-(sulfinil|sulfonil)$/,'$1');
      }
    }
    const result=prefix&&IUPAC_SULFUR_ACYL_SUBSTITUENTS[prefix]?prefix:alkylName+acylSuffix;
    sulfurAcylPrefixCache.set(key,result);return result;
  }
  function externalLabel(c,e,path){
    const atom=atoms[e.i],el=atom.el;
    if(el==='C'){
      if(e.o===1){
        const peroxyAcid=dblOs.find(group=>group.c===e.i&&group.isPeroxyAcid);
        const otherCarbonNeighbors=adj[c].filter(edge=>edge.i!==e.i&&atoms[edge.i].el==='C'&&edge.o===1).length;
        // P-65.1.4.2(1): use this compound prefix for a branch, not to turn
        // an end-of-chain group into a longer parent (method (2)).
        if(peroxyAcid&&peroxyAcid.peroxyOxygens.length===2&&(isCycle||otherCarbonNeighbors>=2))return'carbonoperoxoil';
        return sideRingCore&&sideRingCore.includes(e.i)?describeArylGroup(e.i,path):describeAlkyl(e.i,new Set(path),adj,atoms);
      }
      return e.o===2?describeAlkylidene(e.i,c,new Set(path),adj,atoms):null;
    }
    if(el==='O'){
      if(e.o===2)return'oxo';if(e.o!==1)return null;
      const other=adj[e.i].filter(x=>x.i!==c&&atoms[x.i].el!=='H');if(!other.length)return'hidroxi';
      if(other.length===1&&atoms[other[0].i].el==='O'&&other[0].o===1){
        const terminal=other[0].i,terminalNeighbors=adj[terminal].filter(x=>atoms[x.i].el!=='H');
        if((atom.q||0)===0&&(atoms[terminal].q||0)===0&&terminalNeighbors.length===1&&terminalNeighbors[0].i===e.i&&terminalNeighbors[0].o===1&&hydrogenCount(e.i)===0&&hydrogenCount(terminal)===1)return'hidroperoxi';
        if((atom.q||0)===0&&(atoms[terminal].q||0)===0&&terminalNeighbors.length===2&&terminalNeighbors.some(x=>x.i===e.i&&x.o===1)){
          const root=terminalNeighbors.find(x=>x.i!==e.i&&atoms[x.i].el==='C'&&x.o===1)?.i;
          if(root!==undefined){const alkyl=describeAlkyl(root,new Set([...path,e.i,terminal]),adj,atoms);if(alkyl)return registerPeroxyPrefix(alkyl);}
        }
      }
      if(other.length!==1||atoms[other[0].i].el!=='C'||other[0].o!==1)return null;
      const alkyl=describeAlkyl(other[0].i,new Set([...path,e.i]),adj,atoms);
      return alkoxyPrefixFromAlkyl(alkyl);
    }
    if(el==='N'){
      const ns=adj[e.i].filter(x=>atoms[x.i].el!=='H'),os=ns.filter(x=>atoms[x.i].el==='O'),carbon=ns.filter(x=>atoms[x.i].el==='C');
      if((atom.q||0)===0&&e.o===2&&ns.length===1&&ns[0].i===c)return'imino';
      if((atom.q||0)===0&&e.o===2&&carbon.length===ns.length&&ns.filter(x=>x.o===2&&x.i===c).length===1){
        const nSubRoots=carbon.filter(x=>x.i!==c&&x.o===1);
        if(nSubRoots.length===1){
          const alkylName=describeAlkyl(nSubRoots[0].i,new Set([e.i]),adj,atoms);
          if(alkylName)return registerAzanililidenoPrefix(alkylName);
        }
      }
      const nitroDoubleO=os.filter(x=>x.o===2),nitroSingleO=os.filter(x=>x.o===1);
      if(atom.q===1&&e.o===1&&ns.length===3&&carbon.length===1&&carbon[0].o===1&&nitroDoubleO.length===1&&(atoms[nitroDoubleO[0].i].q||0)===0&&nitroSingleO.length===1&&atoms[nitroSingleO[0].i].q===-1)return'nitro';
      const parentN=ns.find(x=>x.i===c),acylN=ns.find(x=>x.i!==c&&atoms[x.i].el==='C');
      if(atom.q===0&&e.o===1&&ns.length===2&&parentN?.o===1&&acylN?.o===1){
        const acyl=acylN.i,acylNeighbors=adj[acyl].filter(x=>atoms[x.i].el!=='H'),carbonylO=acylNeighbors.filter(x=>atoms[x.i].el==='O'&&x.o===2),side=acylNeighbors.filter(x=>atoms[x.i].el==='C'&&x.i!==e.i);
        if(acylNeighbors.length===3&&carbonylO.length===1&&side.length===1&&side[0].o===1){
          const sideName=describeAlkyl(side[0].i,new Set([acyl]),adj,atoms),length=1+collectAlkylAtoms(side[0].i,new Set([acyl]),adj,atoms).length;
          if(sideName&&length>=2&&length<=20){const stem=IUPAC_STEMS[length];if(length===2)return'acetamido';if(stem)return stem+'anamido';}
        }
      }
      if(atom.q===0&&e.o===1&&carbon.length===ns.length&&ns.every(x=>x.o===1)&&carbon.filter(x=>x.i===c).length===1){
        const otherGroups=carbon.filter(x=>x.i!==c).map(x=>describeAlkyl(x.i,new Set([e.i]),adj,atoms));
        if(otherGroups.every(Boolean))return otherGroups.length?registerAminoPrefix(otherGroups):'amino';
      }
      return null;
    }
    if(el==='S'){
      if((atom.q||0)!==0)return null;
      const ns=adj[e.i].filter(x=>atoms[x.i].el!=='H'),carbons=ns.filter(x=>atoms[x.i].el==='C'&&x.o===1),oxoCount=ns.filter(x=>atoms[x.i].el==='O'&&x.o>=1.75).length;
      const hydroxyCount=ns.filter(x=>atoms[x.i].el==='O'&&x.o===1&&adj[x.i].filter(y=>atoms[y.i].el!=='H').length===1).length;
      const nitrogens=ns.filter(x=>atoms[x.i].el==='N'&&x.o===1);
      if(carbons.length===1&&nitrogens.length===1&&oxoCount===2&&hydroxyCount===0&&ns.length===carbons.length+nitrogens.length+oxoCount){
        const nitrogen=nitrogens[0].i,nitrogenNeighbors=adj[nitrogen].filter(x=>atoms[x.i].el!=='H');
        if((atoms[nitrogen].q||0)===0&&nitrogenNeighbors.length===1&&nitrogenNeighbors[0].i===e.i&&hydrogenCount(nitrogen)===2)
          return kind==='sulfonamide'&&centers.includes(c)?null:'sulfamoil';
      }
      if(carbons.length===1&&carbons[0].i===c&&hydroxyCount===1&&(oxoCount===1||oxoCount===2)&&ns.length===carbons.length+hydroxyCount+oxoCount)return oxoCount===2?'sulfo':'sulfino';
      if(carbons.length===1&&carbons[0].i===c&&oxoCount===0&&ns.length===1)return'sulfanil';
      if(carbons.length===2&&carbons.some(x=>x.i===c)&&oxoCount<=2&&ns.length===carbons.length+oxoCount){
        const other=carbons.find(x=>x.i!==c),alkyl=describeAlkyl(other.i,new Set([...path,e.i]),adj,atoms);if(!alkyl)return null;
        if(oxoCount===0)return alkyl+'sulfanil';
        return sulfurAcylPrefix(other.i,e.i,oxoCount,path,alkyl);
      }
      return null;
    }
    if(el==='P'){
      if((atom.q||0)!==0)return null;
      const ns=adj[e.i].filter(x=>atoms[x.i].el!=='H'),carbons=ns.filter(x=>atoms[x.i].el==='C'&&x.o===1),oxo=ns.filter(x=>atoms[x.i].el==='O'&&x.o>=1.75),hydroxy=ns.filter(x=>atoms[x.i].el==='O'&&x.o===1&&adj[x.i].filter(y=>atoms[y.i].el!=='H').length===1);
      return carbons.length===1&&carbons[0].i===c&&oxo.length===1&&hydroxy.length===2&&ns.length===4?'fosfono':null;
    }
    const halogen={F:'fluoro',Cl:'cloro',Br:'bromo',I:'iodo'}[el];
    return halogen&&e.o===1&&adj[e.i].filter(x=>atoms[x.i].el!=='H').length===1?halogen:null;
  }
  function isDetachablePrefix(c,label){
    if(!centers.includes(c))return true;
    if(label==='oxo'&&['acid','amide','aldehyde','polyAldehyde','ketone'].includes(kind))return false;
    if(label==='hidroxi'&&['acid','alcohol'].includes(kind))return false;
    if(label==='amino'&&['amide','amine'].includes(kind))return false;
    return true;
  }
  function pathStereoDescriptors(path){
    const descriptors=[];
    for(let loc=1;loc<=path.length;loc++){
      const atomIndex=path[loc-1];if(atoms[atomIndex].stereo){
        let kind=null;try{kind=cipTetraDescriptor(cipGraphContext(cipGraph),atomIndex);}catch(_){/* unsupported descriptor is rejected after parent selection */}
        if(kind)descriptors.push({loc,kind});
      }
      const next=loc===path.length?(isCycle?path[0]:undefined):path[loc];
      if(next===undefined)continue;
      const bond=cipGraph.bonds.find(edge=>edge.o===2&&(edge.a===atomIndex&&edge.b===next||edge.b===atomIndex&&edge.a===next));
      if(bond){let kind=null;try{kind=cipDoubleDescriptor(cipGraphContext(cipGraph),bond);}catch(_){/* unsupported descriptor is rejected after parent selection */}
        if(kind)descriptors.push({loc,kind});}
    }
    return descriptors;
  }
  function orientationScore(path){
    const suffix=centers.filter(i=>path.includes(i)).map(i=>path.indexOf(i)+1).sort((a,b)=>a-b),uns=[],doubleUns=[];if(!aromatic){for(let k=0;k<path.length-1;k++){const e=cadj.get(path[k]).find(x=>x.i===path[k+1]);if(e&&e.o>1){uns.push(k+1);if(e.o<2.75)doubleUns.push(k+1);}}if(isCycle){const e=cadj.get(path[path.length-1]).find(x=>x.i===path[0]);if(e&&e.o>1){uns.push(path.length);if(e.o<2.75)doubleUns.push(path.length);}}}
    const groups=new Map();for(let k=0;k<path.length;k++)for(const e of adj[path[k]])if(atoms[e.i].el!=='H'&&!path.includes(e.i)){const label=externalLabel(path[k],e,path);if(label&&isDetachablePrefix(path[k],label)){if(!groups.has(label))groups.set(label,[]);groups.get(label).push(k+1);}}
    const names=[...groups.keys()].sort(comparePrefixNames),allLocants=[...groups.values()].flat().sort((a,b)=>a-b);
    const firstPrefix=names.length?groups.get(names[0]).sort((a,b)=>a-b):[];
    const stereoScore=stereochemicalDescriptorScore(pathStereoDescriptors(path));
    return[...suffix,99,...uns,99,...doubleUns,99,...allLocants,99,...firstPrefix,99,...stereoScore];
  }
  const candidates=[];
  if(isCycle){for(let k=0;k<parentPath.length;k++)for(const dir of [1,-1])candidates.push(Array.from({length:parentPath.length},(_,j)=>parentPath[(k+dir*j+parentPath.length*2)%parentPath.length]));}
  else candidates.push(parentPath,parentPath.slice().reverse());
  candidates.sort((a,b)=>{const x=orientationScore(a),y=orientationScore(b);for(let i=0;i<Math.max(x.length,y.length);i++){const d=(x[i]??999)-(y[i]??999);if(d)return d;}return 0;});
  parentPath=candidates[0];const pos=new Map(parentPath.map((i,k)=>[i,k+1]));
  for(const atomIndex of parentPath)if(!coverage.markAtom(atomIndex))return null;
  for(let k=0;k<parentPath.length-1;k++)if(!coverage.markBond(parentPath[k],parentPath[k+1]))return null;
  if(isCycle&&!coverage.markBond(parentPath[parentPath.length-1],parentPath[0]))return null;
  const tetraDescriptors=[];
  for(let i=0;i<atoms.length;i++)if(atoms[i].stereo){
    let descriptor;
    try{descriptor=cipTetraDescriptor(cipGraphContext(cipGraph),i);}catch(error){return null;}
    if(!descriptor){if(hasEquivalentTetrahedralLigands(cipGraph,i))continue;return null;}
    if(!pos.has(i))return null;
    tetraDescriptors.push({loc:pos.get(i),kind:descriptor});
  }
  const addStereoDescriptors=name=>{
    if(!name)return name;
    const labels=tetraDescriptors.map(d=>({loc:d.loc,kind:d.kind}));
    for(let k=0;k<parentPath.length-1;k++){
      const a=parentPath[k],b=parentPath[k+1],bond=cipGraph.bonds.find(e=>e.o===2&&((e.a===a&&e.b===b)||(e.a===b&&e.b===a)));
      if(!bond)continue;
      const descriptor=cipDoubleDescriptor(cipGraphContext(cipGraph),bond);
      if(descriptor)labels.push({loc:k+1,kind:descriptor});
    }
    if(isCycle){
      const a=parentPath[parentPath.length-1],b=parentPath[0],bond=cipGraph.bonds.find(e=>e.o===2&&((e.a===a&&e.b===b)||(e.a===b&&e.b===a)));
      if(bond){const descriptor=cipDoubleDescriptor(cipGraphContext(cipGraph),bond);if(descriptor)labels.push({loc:parentPath.length,kind:descriptor});}
    }
    if(!labels.length)return name;
    labels.sort((a,b)=>a.loc-b.loc||a.kind.localeCompare(b.kind));
    return'('+labels.map(d=>d.loc+d.kind).join(',')+')-'+name;
  };
  const doubleLoc=[],tripleLoc=[];for(let k=0;k<parentPath.length-1;k++){const e=cadj.get(parentPath[k]).find(x=>x.i===parentPath[k+1]);if(e&&e.o>=2.75)tripleLoc.push(k+1);else if(e&&e.o>=1.75)doubleLoc.push(k+1);}
  if(isCycle){const e=cadj.get(parentPath[parentPath.length-1]).find(x=>x.i===parentPath[0]);if(e){if(e.o>=2.75)tripleLoc.push(parentPath.length);else if(e.o>=1.75)doubleLoc.push(parentPath.length);}}
  if(dblOs.some(d=>!d.isAcid&&!d.isPeroxyAcid&&!d.isEster&&!d.isAmide&&!d.isHydrazide&&!d.isAldehyde&&!d.isKetone&&!d.isAcidHalide))return null;
  const hydrazideNSubstituents=[],hydrazideNPrimeSubstituents=[];
  if(kind==='hydrazide'||kind==='ringHydrazide')for(const group of hydrazideGroups){
    for(const root of group.proximalNSubRoots){const name=describeAlkyl(root,new Set([group.nitrogen]),adj,atoms);if(!name)return null;hydrazideNSubstituents.push(name);}
    for(const root of group.terminalNSubRoots){const name=describeAlkyl(root,new Set([group.terminalNitrogen]),adj,atoms);if(!name)return null;hydrazideNPrimeSubstituents.push(name);}
  }
  const consumed=new Set(),namedAtoms=new Set(parentPath),namedNitroAtoms=new Set(),parentSet=new Set(parentPath),nSubstituents=kind==='amine'&&principalAmine?principalAmine.nSubstituents.slice():kind==='imine'&&principalImine?[principalImine.name]:kind==='hydrazide'||kind==='ringHydrazide'?hydrazideNSubstituents.slice():[],nPrimeSubstituents=kind==='hydrazide'||kind==='ringHydrazide'?hydrazideNPrimeSubstituents.slice():[];
  const markNamed=i=>{consumed.add(i);namedAtoms.add(i);};
  const markNamedGroup=indices=>{
    const group=indices instanceof Set?indices:new Set(indices);
    for(const i of group)markNamed(i);
    if(!coverage.markGroup(group))return false;
    for(const edge of edges)if(group.has(edge.a)&&parentSet.has(edge.c)||group.has(edge.c)&&parentSet.has(edge.a))if(!coverage.markBond(edge.a,edge.c))return false;
    return true;
  };
  const principalCarbonyls=new Set();
  if(['acid','peroxyAcid','ester','amide','aldehyde','ketone','acidHalide'].includes(kind))for(const c of centers)principalCarbonyls.add(c);
  if(kind==='polyacid')for(const group of polycarboxyGroups)principalCarbonyls.add(group.c);
  if(kind==='polyAldehyde')for(const group of polyAldehydeGroups)principalCarbonyls.add(group.c);
  if((kind==='ringacid'||kind==='ringPeroxyAcid'||kind==='ringaldehyde'||kind==='ringamide')&&ringAcidCenter!==null)principalCarbonyls.add(ringAcidCenter);
  // P-65.1.4.2(2) lets a terminal peroxyacid carbonyl on the selected chain
  // be represented by separate hydroperoxy and oxo prefixes; coverage below
  // still rejects secondary carbonyl groups the name cannot fully describe.
  if(dblOs.some(d=>(d.isAcid||d.isEster||d.isAmide&&!secondaryAmideCarbonyls.has(d.c)||d.isAcidHalide)&&!principalCarbonyls.has(d.c)))return null;
  for(const d of dblOs)if(principalCarbonyls.has(d.c)){
    const represented=new Set([d.c,...d.ox]);
    if(d.isAcid)for(const i of d.singleO)represented.add(i);
    if(d.isPeroxyAcid)for(const i of d.peroxyOxygens)represented.add(i);
    if(d.isEster){for(const i of d.esterO)represented.add(i);for(const i of d.alkylAtoms||[])represented.add(i);}
    if(d.isAcidHalide)for(const i of d.halides)represented.add(i);
    if(d.isAmide)for(const i of d.nSingle){
      represented.add(i);
      for(const edge of adj[i])if(edge.i!==d.c&&atoms[edge.i].el==='C'){
        const alkylName=describeAlkyl(edge.i,new Set([i]),adj,atoms);if(!alkylName)return null;
        nSubstituents.push(alkylName);
        for(const atomIndex of collectAlkylAtoms(edge.i,new Set([i]),adj,atoms))represented.add(atomIndex);
      }
    }
    if(!markNamedGroup(represented))return null;
  }
  if(kind==='sulfonicAcid'||kind==='sulfinicAcid')for(const group of sulfurAcids.filter(item=>item.kind===kind&&centers.includes(item.center)))if(!markNamedGroup([group.center,group.sulfur,...group.oxygens]))return null;
  if(kind==='sulfonamide'||kind==='sulfinamide')for(const group of sulfurAmides.filter(item=>item.kind===kind&&centers.includes(item.center)))if(!markNamedGroup([group.center,group.sulfur,group.nitrogen,...group.oxygens]))return null;
  if(kind==='hydrazide'||kind==='ringHydrazide')for(const group of hydrazideGroups){
    const represented=[group.attachment,group.carbonyl,group.ox,group.nitrogen,group.terminalNitrogen];
    for(const root of group.proximalNSubRoots)represented.push(...collectAlkylAtoms(root,new Set([group.nitrogen]),adj,atoms));
    for(const root of group.terminalNSubRoots)represented.push(...collectAlkylAtoms(root,new Set([group.terminalNitrogen]),adj,atoms));
    if(!markNamedGroup(represented))return null;
  }
  if(kind==='phosphonicAcid')for(const group of phosphonicAcids.filter(item=>centers.includes(item.center)))if(!markNamedGroup([group.center,group.phosphorus,...group.oxygens]))return null;
  if(kind==='thiol')for(const group of thiolGroups.filter(item=>centers.includes(item.center)))if(!markNamedGroup([group.center,group.sulfur]))return null;
  if(kind==='hydroperoxide')for(const group of peroxols.filter(item=>centers.includes(item.center)))if(!markNamedGroup([group.center,...group.oxygens]))return null;
  if(kind==='imine')for(const group of imineGroups.filter(item=>centers.includes(item.c))){
    const represented=[group.c,group.n];
    if(principalImine&&principalImine.nitrogen===group.n)represented.push(...principalImine.auxiliaryCarbons);
    if(!markNamedGroup(represented))return null;
  }
  if(kind==='nitrile')for(const x of nitriles)if(centers.includes(x.c)&&!markNamedGroup([x.c,...x.ns]))return null;
  if(kind==='alcohol')for(const c of centers)for(const e of adj[c])if(atoms[e.i].el==='O'&&e.o===1&&adj[e.i].filter(x=>atoms[x.i].el!=='H').length===1&&!markNamedGroup([c,e.i]))return null;
  if(kind==='amine'){
    if(principalAmine){
      const represented=[principalAmine.nitrogen,principalAmine.attachment];
      for(const root of principalAmine.otherRoots)represented.push(...collectAlkylAtoms(root,new Set([principalAmine.nitrogen]),adj,atoms));
      if(!markNamedGroup(represented))return null;
    }else for(const c of centers)for(const e of adj[c])if(atoms[e.i].el==='N'&&e.o===1&&!markNamedGroup([c,e.i]))return null;
  }
  const suffixLocs=(kind==='alcohol'?oh:centers).map(i=>pos.get(i)).filter(Boolean).sort((a,b)=>a-b);
  if(kind==='hydrazide'&&(isCycle||sideRingCore||doubleLoc.length||tripleLoc.length||suffixLocs.length!==1||suffixLocs[0]!==1))return null;
  if(kind==='ringHydrazide'&&(!isCycle||!aromatic&&(doubleLoc.length||tripleLoc.length)||suffixLocs.length!==1||suffixLocs[0]!==1))return null;
  const esterGroup=kind==='ester'?esters[0]:null;
  const esterAlkylName=esterGroup?describeEsterOrganyl(esterGroup.alkylRoot,esterGroup.esterO[0],adj,atoms):'';
  if(kind==='ester'&&!esterAlkylName)return null;
  function labelAndAccount(c,e){
    const label=externalLabel(c,e,parentPath);if(!label)return null;
    const fragment=new Set(collectConnectedAtoms(e.i,parentSet,adj,atoms));
    if(!coverage.markAttachedFragment(fragment,parentSet,c,e.i))return null;
    for(const i of fragment){namedAtoms.add(i);if(label==='nitro')namedNitroAtoms.add(i);}
    return label;
  }
  if(isCycle&&aromatic){
    const substituents=[];
    for(let k=0;k<parentPath.length;k++){const c=parentPath[k];for(const e of adj[c])if(atoms[e.i].el!=='H'&&!parentPath.includes(e.i)&&!consumed.has(e.i)){
      const label=labelAndAccount(c,e);if(!label)return null;substituents.push({loc:k+1,name:label});
    }}
    if(heavy.some(i=>!namedAtoms.has(i)||((atoms[i].q||0)!==0&&!namedNitroAtoms.has(i)))||!coverage.complete())return null;
    const halideName=kind==='acidHalide'?({'F':'fluoreto','Cl':'cloreto','Br':'brometo','I':'iodeto'}[atoms[acidHalides.find(group=>centers.includes(group.c))?.halides[0]]?.el]||''):'';
    const ringName=renderName(substituents,'benzen',kind,suffixLocs,doubleLoc,tripleLoc,true,true,parentPath.length,esterAlkylName,nSubstituents,halideName,nPrimeSubstituents);if(!ringName)return null;
    return(kind==='acid'||kind==='peroxyAcid'||kind==='ringPeroxyAcid'||kind==='polyacid'||kind==='ringacid'||kind==='sulfonicAcid'||kind==='sulfinicAcid'||kind==='phosphonicAcid'?'ácido ':'')+addStereoDescriptors(ringName);
  }
  const substituents=[];
  for(let k=0;k<parentPath.length;k++){const c=parentPath[k];for(const e of adj[c])if(atoms[e.i].el!=='H'&&!parentPath.includes(e.i)&&!consumed.has(e.i)){
    const label=labelAndAccount(c,e);if(!label)return null;substituents.push({loc:k+1,name:label});
  }}
  if(heavy.some(i=>!namedAtoms.has(i)||((atoms[i].q||0)!==0&&!namedNitroAtoms.has(i)))||!coverage.complete())return null;
  let base;
  if(kind==='ringacid'&&aromatic)base='benzen';
  else{
    const omitSimpleUnsaturationLocant=!isCycle&&!kind&&substituents.length===0&&parentPath.length<=3&&doubleLoc.length+tripleLoc.length===1;
    base=parentBase(parentPath.length,isCycle,aromatic,doubleLoc,tripleLoc,omitSimpleUnsaturationLocant);
  }
  if(!base)return null;
  const halideName=kind==='acidHalide'?({'F':'fluoreto','Cl':'cloreto','Br':'brometo','I':'iodeto'}[atoms[acidHalides.find(group=>centers.includes(group.c))?.halides[0]]?.el]||''):'';
  const name=renderName(substituents,base,kind,suffixLocs,doubleLoc,tripleLoc,isCycle,aromatic,parentPath.length,esterAlkylName,nSubstituents,halideName,nPrimeSubstituents);if(!name)return null;
  return(kind==='acid'||kind==='peroxyAcid'||kind==='ringPeroxyAcid'||kind==='polyacid'||kind==='ringacid'||kind==='sulfonicAcid'||kind==='sulfinicAcid'||kind==='phosphonicAcid'?'ácido ':'')+addStereoDescriptors(name);
}
function namedGraphsEquivalent(source,candidate){
  const pairKey=(a,b)=>a<b?a+','+b:b+','+a;
  function prepare(graph){
    if(!graph||!Array.isArray(graph.atoms)||!Array.isArray(graph.bonds))return null;
    const idToIndex=new Map(graph.atoms.map((atom,i)=>[atom.id===undefined?i:atom.id,i]));
    if(idToIndex.size!==graph.atoms.length)return null;
    const atoms=graph.atoms.map((atom,i)=>({...atom,id:atom.id===undefined?i:atom.id,stereo:atom.stereo?{...atom.stereo,refs:atom.stereo.refs.slice()}:null}));
    const bonds=[];
    for(const bond of graph.bonds){
      const a=idToIndex.has(bond.a)?idToIndex.get(bond.a):bond.a,b=idToIndex.has(bond.b)?idToIndex.get(bond.b):bond.b;
      if(!Number.isInteger(a)||!Number.isInteger(b)||a<0||b<0||a>=atoms.length||b>=atoms.length||a===b)return null;
      const dirFrom=bond.dirFrom===undefined?undefined:(idToIndex.has(bond.dirFrom)?idToIndex.get(bond.dirFrom):bond.dirFrom);
      bonds.push({...bond,a,b,dirFrom});
    }
    const base={atoms,bonds};normalizeNonStereogenicTetrahedralMarks(base);
    const adj=atoms.map(()=>[]),bondSums=new Array(atoms.length).fill(0),bondByKey=new Map();
    for(const bond of bonds){const key=pairKey(bond.a,bond.b);if(bondByKey.has(key))return null;bondByKey.set(key,bond);adj[bond.a].push(bond.b);adj[bond.b].push(bond.a);bondSums[bond.a]+=bond.o;bondSums[bond.b]+=bond.o;}
    const implicitHydrogens=atoms.map((atom,i)=>{
      const h=Number.isInteger(atom.hx)?atom.hx:Number.isInteger(atom.hExplicit)?atom.hExplicit:implicitH(atom.el,atom.q||0,bondSums[i]);
      return Number.isInteger(h)&&h>=0?h:null;
    });
    if(implicitHydrogens.some(h=>h===null))return null;
    const totalHydrogens=atoms.map((atom,i)=>implicitHydrogens[i]+adj[i].filter(j=>atoms[j].el==='H').length);
    const aromaticBonds=new Set(),cycleEdges=new Set(),ringAdj=atoms.map(()=>[]);
    for(const ring of findRings(atoms.length,bonds.map(bond=>[bond.a,bond.b])))for(let k=0;k<ring.length;k++){
      const a=ring[k],b=ring[(k+1)%ring.length],key=pairKey(a,b);
      if(cycleEdges.has(key))continue;
      cycleEdges.add(key);ringAdj[a].push(b);ringAdj[b].push(a);
    }
    const ringSeen=new Uint8Array(atoms.length);
    for(let start=0;start<atoms.length;start++)if(ringAdj[start].length&&!ringSeen[start]){
      const component=[start];ringSeen[start]=1;
      for(let p=0;p<component.length;p++)for(const next of ringAdj[component[p]])if(!ringSeen[next]){ringSeen[next]=1;component.push(next);}
      const members=new Set(component),componentBonds=bonds.filter(bond=>members.has(bond.a)&&members.has(bond.b)&&cycleEdges.has(pairKey(bond.a,bond.b)));
      if(!componentBonds.length)continue;
      const allAromatic=componentBonds.every(bond=>bond.o===1.5);
      const kekulePattern=componentBonds.every(bond=>bond.o===1||bond.o===1.5||bond.o===2)&&component.every(i=>{
        const atom=atoms[i],expected=atom.el==='C'?1:atom.el==='N'?(totalHydrogens[i]>0&&(atom.q||0)===0?0:1):['O','S','Se'].includes(atom.el)?((atom.q||0)>0?1:0):atom.el==='P'?1:null;
        if(expected===null)return false;
        return componentBonds.filter(bond=>(bond.a===i||bond.b===i)&&bond.o===2).length===expected;
      });
      if(allAromatic||kekulePattern)for(const bond of componentBonds)aromaticBonds.add(pairKey(bond.a,bond.b));
    }
    const tetra=atoms.map((atom,i)=>{
      if(!atom.stereo)return null;
      try{return cipTetraDescriptor(cipGraphContext(base),i);}catch(_){return null;}
    });
    if(atoms.some((atom,i)=>atom.stereo&&!tetra[i]))return null;
    const doubleStereo=new Map();
    for(const bond of bonds)if(bond.o===2){
      let descriptor=null;
      try{descriptor=cipDoubleDescriptor(cipGraphContext(base),bond);}catch(_){return null;}
      if(descriptor)doubleStereo.set(pairKey(bond.a,bond.b),descriptor);
    }
    const nodes=atoms.map((atom,i)=>JSON.stringify([atom.el,atom.q||0,atom.isotope||0,totalHydrogens[i],Math.round((bondSums[i]+implicitHydrogens[i])*2)/2,tetra[i]||'']));
    const edgeLabels=new Map();
    for(const bond of bonds){
      const key=pairKey(bond.a,bond.b),order=aromaticBonds.has(key)?'aromatic':String(bond.o),stereo=aromaticBonds.has(key)?'':(doubleStereo.get(key)||'');
      edgeLabels.set(key,order+':'+stereo);
    }
    for(let i=0;i<implicitHydrogens.length;i++)for(let h=0;h<implicitHydrogens[i];h++){
      const hydrogen=nodes.length;nodes.push(JSON.stringify(['H',0,0,0,1,'']));edgeLabels.set(pairKey(i,hydrogen),'1:');
    }
    if(nodes.length>360)return null;
    const neighbors=nodes.map(()=>[]);
    for(const[key,label]of edgeLabels){const[a,b]=key.split(',').map(Number);neighbors[a].push({i:b,label});neighbors[b].push({i:a,label});}
    const labels=nodes.map((label,i)=>JSON.stringify([label,neighbors[i].length]));
    return{labels,neighbors,edgeLabels};
  }
  const left=prepare(source),right=prepare(candidate);
  if(!left||!right||left.labels.length!==right.labels.length)return false;
  const n=left.labels.length;
  function colorize(a,b){
    const unique=[...new Set([...a,...b])].sort(),ids=new Map(unique.map((value,i)=>[value,i]));
    return[a.map(value=>ids.get(value)),b.map(value=>ids.get(value))];
  }
  let[colorsA,colorsB]=colorize(left.labels,right.labels);
  function hist(colors){const counts=new Map();for(const color of colors)counts.set(color,(counts.get(color)||0)+1);return[...counts].sort((a,b)=>a[0]-b[0]).map(pair=>pair.join(':')).join('|');}
  if(hist(colorsA)!==hist(colorsB))return false;
  for(let round=0;round<n;round++){
    const signature=(graph,colors)=>graph.labels.map((label,i)=>label+'|'+graph.neighbors[i].map(edge=>edge.label+':'+colors[edge.i]).sort().join(','));
    const[nextA,nextB]=colorize(signature(left,colorsA),signature(right,colorsB));
    const stable=nextA.every((color,i)=>color===colorsA[i])&&nextB.every((color,i)=>color===colorsB[i]);
    colorsA=nextA;colorsB=nextB;
    if(hist(colorsA)!==hist(colorsB))return false;
    if(stable)break;
  }
  const targetsByColor=new Map();
  for(let j=0;j<n;j++){if(!targetsByColor.has(colorsB[j]))targetsByColor.set(colorsB[j],[]);targetsByColor.get(colorsB[j]).push(j);}
  const mapping=new Int32Array(n);mapping.fill(-1);const used=new Uint8Array(n),searchLimit=100000;let states=0;
  const edge=(graph,a,b)=>graph.edgeLabels.get(pairKey(a,b))??null;
  function compatible(i,j){
    if(left.labels[i]!==right.labels[j]||colorsA[i]!==colorsB[j]||used[j])return false;
    for(let k=0;k<n;k++)if(mapping[k]>=0&&edge(left,i,k)!==edge(right,j,mapping[k]))return false;
    return true;
  }
  function search(depth){
    if(depth===n)return true;
    if(++states>searchLimit)return false;
    let chosen=-1,options=null;
    for(let i=0;i<n;i++)if(mapping[i]<0){
      const available=targetsByColor.get(colorsA[i]).filter(j=>compatible(i,j));
      if(!available.length)return false;
      if(options===null||available.length<options.length){chosen=i;options=available;if(available.length===1)break;}
    }
    for(const j of options){mapping[chosen]=j;used[j]=1;if(search(depth+1))return true;used[j]=0;mapping[chosen]=-1;}
    return false;
  }
  return search(0);
}
/* Secondary guard for wrong locants or grammar-to-graph mappings after rule-level atom/bond coverage succeeds. */
function nameStructureIUPAC(input){
  const name=nameStructureIUPACCandidate(input);
  if(!name)return null;
  try{
    const reconstructed=parseIUPACName(name);
    return reconstructed&&namedGraphsEquivalent(input,reconstructed)?name:null;
  }catch(_){return null;}
}
function nameSimpleAcidAnhydride(input){
  const atoms=input.atoms,index=new Map(atoms.map((atom,i)=>[atom.id===undefined?i:atom.id,i])),adj=atoms.map(()=>[]),edges=[];
  for(const bond of input.bonds){const a=index.get(bond.a),b=index.get(bond.b);if(a===undefined||b===undefined)continue;adj[a].push({i:b,o:bond.o});adj[b].push({i:a,o:bond.o});edges.push({a,c:b,o:bond.o});}
  const carbonyls=atoms.map((atom,i)=>atom.el==='C'&&adj[i].filter(edge=>atoms[edge.i].el==='O'&&edge.o>=1.75).length===1?i:-1).filter(i=>i>=0);
  for(let oxygen=0;oxygen<atoms.length;oxygen++)if(atoms[oxygen].el==='O'&&(atoms[oxygen].q||0)===0){
    const neighbors=adj[oxygen].filter(edge=>atoms[edge.i].el!=='H');
    if(neighbors.length!==2||neighbors.some(edge=>edge.o!==1||!carbonyls.includes(edge.i)))continue;
    const sides=neighbors.map(({i:start})=>{
      const side=new Set([start]),todo=[start];
      for(let p=0;p<todo.length;p++)for(const edge of adj[todo[p]])if(edge.i!==oxygen&&atoms[edge.i].el!=='H'&&!side.has(edge.i)){side.add(edge.i);todo.push(edge.i);}
      return side;
    });
    if([...sides[0]].some(i=>sides[1].has(i)))continue;
    const covered=new Set([...sides[0],...sides[1],oxygen]);if(atoms.some((atom,i)=>atom.el!=='H'&&!covered.has(i)))continue;
    const coverage=createIUPACCoverageLedger(atoms,edges,adj);
    if(!coverage.markGroup(sides[0])||!coverage.markGroup(sides[1])||!coverage.markAtom(oxygen))continue;
    if(neighbors.some(edge=>!coverage.markBond(oxygen,edge.i))||!coverage.complete())continue;
    const acidNames=[];
    for(let k=0;k<2;k++){
      const oldSide=sides[k],oldCarbonyl=neighbors[k].i,map=new Map(),fragment={atoms:[],bonds:[]};
      for(const old of oldSide){map.set(old,fragment.atoms.length);fragment.atoms.push({...atoms[old],id:fragment.atoms.length});}
      for(const bond of input.bonds){const a=index.get(bond.a),b=index.get(bond.b);if(oldSide.has(a)&&oldSide.has(b))fragment.bonds.push({a:map.get(a),b:map.get(b),o:bond.o,dir:bond.dir,dirFrom:undefined});}
      const hydroxyl=fragment.atoms.length;fragment.atoms.push({el:'O',q:0,id:hydroxyl,x:0,y:0});fragment.bonds.push({a:map.get(oldCarbonyl),b:hydroxyl,o:1});
      const acidName=nameStructureIUPAC(fragment);if(!acidName||!acidName.startsWith('ácido ')){acidNames.length=0;break;}
      acidNames.push(acidName.slice('ácido '.length));
    }
    if(acidNames.length!==2)return null;
    acidNames.sort((a,b)=>a.localeCompare(b,'pt'));
    return'anidrido '+(acidNames[0]===acidNames[1]?acidNames[0]:acidNames.join(' '));
  }
  return null;
}
/* Conservative P-66.1.2 subset: neutral secondary imides with two linear, saturated alkanoyl groups. */
function nameSimpleAcyclicImide(input){
  const atoms=input.atoms||[],index=new Map(atoms.map((atom,i)=>[atom.id===undefined?i:atom.id,i])),adj=atoms.map(()=>[]),heavy=atoms.map((atom,i)=>atom.el==='H'?-1:i).filter(i=>i>=0);
  if(heavy.some(i=>atoms[i].stereo)||(input.bonds||[]).some(bond=>bond.dir))return null;
  for(const bond of input.bonds||[]){
    const a=index.get(bond.a),b=index.get(bond.b);if(a===undefined||b===undefined)return null;
    adj[a].push({i:b,o:bond.o});adj[b].push({i:a,o:bond.o});
  }
  const nitrogens=heavy.filter(atom=>atoms[atom].el==='N'&&(atoms[atom].q||0)===0);
  if(nitrogens.length!==1)return null;
  const nitrogen=nitrogens[0],neighbors=adj[nitrogen].filter(edge=>atoms[edge.i].el!=='H');
  if(neighbors.length!==2||neighbors.some(edge=>edge.o!==1||atoms[edge.i].el!=='C'))return null;
  const carbonyls=neighbors.map(edge=>edge.i);
  if(carbonyls.some(carbon=>adj[carbon].filter(edge=>atoms[edge.i].el==='O'&&edge.o>=1.75).length!==1))return null;
  const sides=carbonyls.map(start=>{
    const side=new Set([start]),todo=[start];
    for(let cursor=0;cursor<todo.length;cursor++)for(const edge of adj[todo[cursor]]){
      if(edge.i===nitrogen||atoms[edge.i].el==='H'||side.has(edge.i))continue;
      side.add(edge.i);todo.push(edge.i);
    }
    return side;
  });
  if([...sides[0]].some(atom=>sides[1].has(atom)))return null;
  const covered=new Set([...sides[0],...sides[1],nitrogen]);
  if(heavy.some(atom=>!covered.has(atom)))return null;
  const describeSide=(side,carbonyl,addition)=>{
    const carbons=[...side].filter(atom=>atoms[atom].el==='C'),oxygens=[...side].filter(atom=>atoms[atom].el==='O');
    if(!carbons.includes(carbonyl)||oxygens.length!==1||side.size!==carbons.length+1)return null;
    const oxo=adj[carbonyl].filter(edge=>side.has(edge.i)&&atoms[edge.i].el==='O'&&edge.o>=1.75);
    if(oxo.length!==1||oxo[0].i!==oxygens[0])return null;
    const carbonAdj=new Map(carbons.map(atom=>[atom,[]]));let carbonEdges=0;
    for(const atom of carbons)for(const edge of adj[atom])if(side.has(edge.i)&&atoms[edge.i].el==='C'){
      if(edge.o!==1)return null;
      carbonAdj.get(atom).push(edge.i);carbonEdges++;
    }
    if(carbonEdges!==2*(carbons.length-1)||[...carbonAdj.values()].some(list=>list.length>2)||carbonAdj.get(carbonyl).length!==(carbons.length>1?1:0))return null;
    const graph={atoms:[],bonds:[]},map=new Map();
    for(const atom of side){map.set(atom,graph.atoms.length);graph.atoms.push({...atoms[atom],id:graph.atoms.length,stereo:null});}
    for(const atom of side)for(const edge of adj[atom])if(side.has(edge.i)&&atom<edge.i)graph.bonds.push({a:map.get(atom),b:map.get(edge.i),o:edge.o});
    const added=graph.atoms.length;graph.atoms.push({el:addition==='amide'?'N':'O',q:0,id:added,x:0,y:0});graph.bonds.push({a:map.get(carbonyl),b:added,o:1});
    const name=nameStructureIUPAC(graph);if(!name)return null;
    if(addition==='amide')return name.endsWith('amida')?{name,carbons:carbons.length}:null;
    if(!name.startsWith('ácido '))return null;
    const acidBody=name.slice('ácido '.length);if(!acidBody.endsWith('oico'))return null;
    return{name:acidBody.slice(0,-4)+'oil',carbons:carbons.length};
  };
  const sidesNamed=sides.map((side,index)=>({side,carbonyl:carbonyls[index]}));
  const names=sidesNamed.map(({side,carbonyl})=>({acid:describeSide(side,carbonyl,'acid'),amide:describeSide(side,carbonyl,'amide')}));
  if(names.some(entry=>!entry.acid||!entry.amide))return null;
  let parent=0,acyl=1;
  if(names[1].amide.carbons>names[0].amide.carbons){parent=1;acyl=0;}
  else if(names[0].amide.carbons===names[1].amide.carbons){
    if(names[0].amide.name!==names[1].amide.name||names[0].acid.name!==names[1].acid.name)return null;
    parent=0;acyl=1;
  }
  return'N-'+names[acyl].acid.name+names[parent].amide.name;
}
function nameSimpleCyclicReplacement(input,atoms,adj,heavy){
  if(heavy.length<3||heavy.length>20||heavy.some(i=>!['C','N','O','S'].includes(atoms[i].el)||(atoms[i].q||0)!==0||atoms[i].stereo))return null;
  const heavySet=new Set(heavy),degree=new Map(heavy.map(i=>[i,adj[i].filter(edge=>heavySet.has(edge.i)).length]));
  if(heavy.some(i=>degree.get(i)!==2))return null;
  const bonds=iupacCoverageEdgesFromAdj(adj).filter(edge=>heavySet.has(edge.a)&&heavySet.has(edge.c));
  if(bonds.length!==heavy.length||bonds.some(edge=>![1,2,3].includes(edge.o)))return null;
  const hetero=heavy.filter(i=>atoms[i].el!=='C');if(!hetero.length)return null;
  const multipleHantzsch=heavy.length<=10&&hetero.length>1&&bonds.every(edge=>edge.o===1);
  if(heavy.length<=10&&!multipleHantzsch&&bonds.every(edge=>edge.o===1))return null;
  const seniority={O:0,S:1,N:2},bestElement=hetero.map(i=>atoms[i].el).sort((a,b)=>seniority[a]-seniority[b])[0];
  const starts=hetero.filter(i=>atoms[i].el===bestElement),candidates=[];
  for(const start of starts)for(const first of adj[start].filter(edge=>heavySet.has(edge.i))){
    const path=[start];let previous=start,current=first.i;
    while(current!==start&&path.length<heavy.length){path.push(current);const next=adj[current].find(edge=>heavySet.has(edge.i)&&edge.i!==previous);if(!next)break;previous=current;current=next.i;}
    if(path.length===heavy.length&&current===start)candidates.push(path);
  }
  if(!candidates.length)return null;
  const ringBond=(a,b)=>adj[a].find(edge=>edge.i===b);
  function descriptor(path){
    const byElement=new Map(HANTZSCH_ELEMENTS.map(element=>[element,path.map((atom,loc)=>atoms[atom].el===element?loc+1:null).filter(Number.isInteger)]));
    const heteroLocants=HANTZSCH_ELEMENTS.flatMap(element=>byElement.get(element)).sort((a,b)=>a-b),doubles=[],triples=[];
    for(let loc=0;loc<path.length;loc++){const edge=ringBond(path[loc],path[(loc+1)%path.length]);if(edge?.o===2)doubles.push(loc+1);else if(edge?.o===3)triples.push(loc+1);}
    return{byElement,heteroLocants,doubles,triples};
  }
  function compareDescriptors(left,right){
    let difference=compareNumberingScores(left.heteroLocants,right.heteroLocants);if(difference)return difference;
    for(const element of HANTZSCH_ELEMENTS){difference=compareNumberingScores(left.byElement.get(element),right.byElement.get(element));if(difference)return difference;}
    difference=compareNumberingScores([...left.doubles,...left.triples].sort((a,b)=>a-b),[...right.doubles,...right.triples].sort((a,b)=>a-b));
    return difference||compareNumberingScores(left.doubles,right.doubles)||compareNumberingScores(left.triples,right.triples);
  }
  candidates.sort((a,b)=>compareDescriptors(descriptor(a),descriptor(b)));
  const order=candidates[0],chosen=descriptor(order),stem=IUPAC_STEMS[heavy.length];
  if(!stem||HANTZSCH_ELEMENTS.some(element=>chosen.byElement.get(element).length>1&&!IUPAC_MULTIPLIERS[chosen.byElement.get(element).length]))return null;
  const parts=HANTZSCH_ELEMENTS.filter(element=>chosen.byElement.get(element).length).map(element=>{
    const locants=chosen.byElement.get(element),multiplier=locants.length>1?IUPAC_MULTIPLIERS[locants.length]:'';
    return (hetero.length===1?'':locants.join(',')+'-')+multiplier+HANTZSCH_PREFIXES[element];
  });
  const allEdges=iupacCoverageEdgesFromAdj(adj),coverage=createIUPACCoverageLedger(atoms,allEdges,adj);
  for(const atomIndex of order)if(!coverage.markAtom(atomIndex))return null;
  for(let k=0;k<order.length;k++)if(!coverage.markBond(order[k],order[(k+1)%order.length]))return null;
  if(!coverage.complete())return null;
  const base=parentBase(order.length,true,false,chosen.doubles,chosen.triples);
  if(!base)return null;
  return parts.join('-')+base+'o';
}
/* P-44.3: acyclic parent paths rank by heteroatom count, skeletal length, then O > S > N. */
function nameSimpleAcyclicReplacement(input,atoms,adj,heavy){
  if(heavy.length>20||heavy.some(i=>!['C','N','O','S'].includes(atoms[i].el)||(atoms[i].q||0)!==0||atoms[i].stereo))return null;
  const heavySet=new Set(heavy),heavyEdges=iupacCoverageEdgesFromAdj(adj).filter(edge=>heavySet.has(edge.a)&&heavySet.has(edge.c));
  // Blue Book P-51.4.1.1: acyclic skeletal replacement is reserved for chains
  // with at least four heterounits, and none may belong to a characteristic group.
  // This implementation counts isolated skeletal heteroatoms as units and
  // declines adjacent or functionalized heteroatoms it cannot classify safely.
  const heteroAtoms=heavy.filter(atom=>atoms[atom].el!=='C'),heteroSet=new Set(heteroAtoms);
  if(heteroAtoms.length<4||heteroAtoms.some(atom=>adj[atom].some(edge=>
    atoms[edge.i].el==='H'||!heavySet.has(edge.i)||edge.o!==1||heteroSet.has(edge.i))||
    implicitH(atoms[atom].el,atoms[atom].q||0,adj[atom].reduce((sum,edge)=>sum+edge.o,0))>0))return null;
  if(heavyEdges.length!==heavy.length-1||heavyEdges.some(edge=>![1,2,3].includes(edge.o)))return null;
  const degree=new Map(heavy.map(atom=>[atom,adj[atom].filter(edge=>heavySet.has(edge.i)).length]));
  if(heavy.some(atom=>degree.get(atom)>3))return null;
  const leaves=heavy.filter(atom=>degree.get(atom)===1);if(leaves.length<2)return null;
  const treePath=(start,end)=>{
    const previous=new Map([[start,-1]]),todo=[start];
    for(let p=0;p<todo.length;p++){const atom=todo[p];if(atom===end)break;for(const edge of adj[atom])if(heavySet.has(edge.i)&&!previous.has(edge.i)){previous.set(edge.i,atom);todo.push(edge.i);}}
    if(!previous.has(end))return null;const path=[];for(let atom=end;atom!==-1;atom=previous.get(atom))path.push(atom);return path.reverse();
  };
  const compareVectors=(left,right)=>{for(let i=0;i<Math.max(left.length,right.length);i++){const difference=(left[i]??Infinity)-(right[i]??Infinity);if(difference)return difference;}return 0;};
  const structuralScore=path=>{
    const counts={O:0,S:0,N:0};for(const atom of path)if(atoms[atom].el!=='C')counts[atoms[atom].el]++;
    const multiple=[],doubles=[];for(let p=0;p<path.length-1;p++){const edge=adj[path[p]].find(item=>item.i===path[p+1]);if(edge?.o>1){multiple.push(edge.o);if(edge.o<2.75)doubles.push(edge.o);}}
    return[-counts.O-counts.S-counts.N,-path.length,-counts.O,-counts.S,-counts.N,-multiple.length,-doubles.length];
  };
  const candidates=[];
  for(let i=0;i<leaves.length;i++)for(let j=i+1;j<leaves.length;j++){
    if(atoms[leaves[i]].el!=='C'||atoms[leaves[j]].el!=='C')continue;
    const path=treePath(leaves[i],leaves[j]);if(!path||!path.some(atom=>atoms[atom].el!=='C'))continue;
    const parentSet=new Set(path),doubles=[],triples=[],groups=new Map(),coverage=createIUPACCoverageLedger(atoms,iupacCoverageEdgesFromAdj(adj),adj),accounted=new Set(path);let valid=true;
    for(const atom of path)if(!coverage.markAtom(atom))valid=false;
    for(let p=0;p<path.length-1;p++){
      const edge=adj[path[p]].find(item=>item.i===path[p+1]);if(!edge||!coverage.markBond(path[p],path[p+1]))valid=false;
      if(edge?.o===2)doubles.push(p+1);else if(edge?.o===3)triples.push(p+1);
    }
    for(let loc=0;loc<path.length&&valid;loc++)for(const edge of adj[path[loc]])if(!parentSet.has(edge.i)&&atoms[edge.i].el!=='H'){
      if(atoms[path[loc]].el!=='C'||atoms[edge.i].el!=='C'||edge.o!==1){valid=false;break;}
      const label=describeAlkyl(edge.i,parentSet,adj,atoms);if(!label){valid=false;break;}
      if(!groups.has(label))groups.set(label,[]);groups.get(label).push(loc+1);
      const fragment=new Set(collectConnectedAtoms(edge.i,parentSet,adj,atoms));
      if(!coverage.markAttachedFragment(fragment,parentSet,path[loc],edge.i)){valid=false;break;}
      for(const atom of fragment)accounted.add(atom);
    }
    if(!valid||heavy.some(atom=>!accounted.has(atom))||!coverage.complete())continue;
    const reverse=path.slice().reverse();
    const numbering=order=>{
      const byElement=new Map(HANTZSCH_ELEMENTS.map(element=>[element,order.map((atom,loc)=>atoms[atom].el===element?loc+1:null).filter(Number.isInteger)]));
      const heteroLocants=HANTZSCH_ELEMENTS.flatMap(element=>byElement.get(element)).sort((a,b)=>a-b),perElement=HANTZSCH_ELEMENTS.flatMap(element=>byElement.get(element));
      const unsaturation=[],doubleLocants=[];for(let loc=0;loc<order.length-1;loc++){const edge=adj[order[loc]].find(item=>item.i===order[loc+1]);if(edge?.o>1){unsaturation.push(loc+1);if(edge.o<2.75)doubleLocants.push(loc+1);}}
      const orientedGroups=new Map([...groups].map(([name,locants])=>[name,locants.map(loc=>order===path?loc:path.length+1-loc)]));
      const substituents=[...orientedGroups.values()].flat().sort((a,b)=>a-b);
      return{order,byElement,groups:orientedGroups,score:[...heteroLocants,99,...perElement,99,...unsaturation,99,...doubleLocants,99,...substituents]};
    };
    const forward=numbering(path),backward=numbering(reverse),chosen=compareVectors(forward.score,backward.score)<=0?forward:backward;
    candidates.push({order:chosen.order,byElement:chosen.byElement,score:chosen.score,structural:structuralScore(path),groups:chosen.groups,doubles:chosen.order===path?doubles:doubles.map(loc=>path.length-1-loc).sort((a,b)=>a-b),triples:chosen.order===path?triples:triples.map(loc=>path.length-1-loc).sort((a,b)=>a-b)});
  }
  if(!candidates.length)return null;
  candidates.sort((left,right)=>compareVectors(left.structural,right.structural)||compareVectors(left.score,right.score));
  const chosen=candidates[0],stem=IUPAC_STEMS[chosen.order.length];if(!stem)return null;
  const replacement=HANTZSCH_ELEMENTS.filter(element=>chosen.byElement.get(element).length).map(element=>{
    const locants=chosen.byElement.get(element),multiplier=locants.length>1?IUPAC_MULTIPLIERS[locants.length]:'';
    if(locants.length>1&&!multiplier)return null;
    return locants.join(',')+'-'+(multiplier||'')+HANTZSCH_PREFIXES[element];
  });
  if(replacement.some(part=>!part))return null;
  const substituents=[...chosen.groups].sort((left,right)=>comparePrefixNames(left[0],right[0])).map(([name,locants])=>{
    const multiplier=locants.length>1?IUPAC_MULTIPLIERS[locants.length]:'';
    return locants.sort((a,b)=>a-b).join(',')+'-'+(multiplier||'')+name;
  });
  if(substituents.some(part=>!part))return null;
  const base=parentBase(chosen.order.length,false,false,chosen.doubles,chosen.triples);if(!base)return null;
  const prefix=[...substituents,...replacement].join('-');
  return(prefix?prefix:'')+base+'o';
}
function collectAlkylAtoms(start,blocked,adj,atoms){
  const group=[],seen=new Set([start]),todo=[start];
  while(todo.length){const u=todo.pop();group.push(u);for(const e of adj[u])if(atoms[e.i].el==='C'&&!blocked.has(e.i)&&!seen.has(e.i)){seen.add(e.i);todo.push(e.i);}}
  return group;
}
function collectConnectedAtoms(start,blocked,adj,atoms){
  if(start<0||blocked.has(start))return[];
  const group=[],seen=new Set([start]),todo=[start];
  while(todo.length){const u=todo.pop();group.push(u);for(const e of adj[u])if(atoms[e.i].el!=='H'&&!blocked.has(e.i)&&!seen.has(e.i)){seen.add(e.i);todo.push(e.i);}}
  return group;
}
function carbonSkeletonComponents(carbonAtoms,adj,atoms){
  const components=[],componentOf=new Map(),unseen=new Set(carbonAtoms);
  while(unseen.size){const root=unseen.values().next().value,component=new Set([root]),todo=[root];unseen.delete(root);
    for(let p=0;p<todo.length;p++)for(const edge of adj[todo[p]])if(atoms[edge.i].el==='C'&&unseen.has(edge.i)){unseen.delete(edge.i);component.add(edge.i);todo.push(edge.i);}
    components.push(component);for(const i of component)componentOf.set(i,component);
  }
  return{components,componentOf};
}
function acyclicEtherLinks(carbonAtoms,adj,atoms,excludedOxygens=new Set()){
  const{componentOf}=carbonSkeletonComponents(carbonAtoms,adj,atoms),links=[];
  for(let oxygen=0;oxygen<atoms.length;oxygen++)if(atoms[oxygen].el==='O'&&(atoms[oxygen].q||0)===0&&!excludedOxygens.has(oxygen)){
    const neighbors=adj[oxygen].filter(edge=>atoms[edge.i].el!=='H');
    if(neighbors.length!==2||neighbors.some(edge=>atoms[edge.i].el!=='C'||edge.o!==1))continue;
    const left=componentOf.get(neighbors[0].i),right=componentOf.get(neighbors[1].i);
    if(left&&right&&left!==right)links.push({oxygen,roots:neighbors.map(edge=>edge.i),components:[left,right]});
  }
  return{components:[...new Set(links.flatMap(link=>link.components))],componentOf,links};
}
/* P-63.3.1(1): represent R–O–O–R′ as an R′-peroxy prefix on parent R. */
function acyclicPeroxideLinks(adj,atoms,componentOf){
  const links=[];
  for(let first=0;first<atoms.length;first++)if(atoms[first].el==='O'&&(atoms[first].q||0)===0){
    for(const peroxideBond of adj[first].filter(edge=>edge.i>first&&atoms[edge.i].el==='O'&&edge.o===1)){
      const second=peroxideBond.i;if((atoms[second].q||0)!==0)continue;
      const firstNeighbors=adj[first].filter(edge=>atoms[edge.i].el!=='H'&&edge.i!==second);
      const secondNeighbors=adj[second].filter(edge=>atoms[edge.i].el!=='H'&&edge.i!==first);
      if(firstNeighbors.length!==1||secondNeighbors.length!==1)continue;
      const left=firstNeighbors[0],right=secondNeighbors[0];
      if(left.o!==1||right.o!==1||atoms[left.i].el!=='C'||atoms[right.i].el!=='C')continue;
      const leftComponent=componentOf.get(left.i),rightComponent=componentOf.get(right.i);
      if(leftComponent&&rightComponent&&leftComponent!==rightComponent)
        links.push({oxygens:[first,second],roots:[left.i,right.i],components:[leftComponent,rightComponent]});
    }
  }
  return{links};
}
function acyclicSulfurLinks(adj,atoms,componentOf){
  const links=[];
  for(let sulfur=0;sulfur<atoms.length;sulfur++)if(atoms[sulfur].el==='S'&&(atoms[sulfur].q||0)===0){
    const neighbors=adj[sulfur].filter(edge=>atoms[edge.i].el!=='H'),carbons=neighbors.filter(edge=>atoms[edge.i].el==='C'&&edge.o===1),oxo=neighbors.filter(edge=>atoms[edge.i].el==='O'&&edge.o>=1.75);
    if(carbons.length!==2||oxo.length>2||neighbors.length!==carbons.length+oxo.length)continue;
    const components=carbons.map(edge=>componentOf.get(edge.i));if(components[0]&&components[1]&&components[0]!==components[1])links.push({sulfur,components,oxoCount:oxo.length});
  }
  return{componentOf,links};
}
function carbonParentGroupInfo(root,nitrogen,adj,atoms){
  if(!adj[root].some(edge=>edge.i===nitrogen&&edge.o===1))return null;
  const component=new Set([root]),todo=[root];
  for(let p=0;p<todo.length;p++)for(const edge of adj[todo[p]])if(atoms[edge.i].el==='C'&&!component.has(edge.i)){component.add(edge.i);todo.push(edge.i);}
  const nitrogenAttachments=[...component].flatMap(i=>adj[i].some(edge=>edge.i===nitrogen)?[i]:[]);
  if(nitrogenAttachments.length!==1||nitrogenAttachments[0]!==root)return null;
  const carbonDegree=new Map([...component].map(i=>[i,adj[i].filter(edge=>component.has(edge.i)).length])),degree=new Map(carbonDegree);
  const edgeCount=[...component].reduce((sum,i)=>sum+degree.get(i),0)/2,unsaturations=[];
  for(const i of component)for(const edge of adj[i])if(i<edge.i&&component.has(edge.i)&&edge.o>1)unsaturations.push(edge.o);
  const ringCore=new Set(component),peel=[...component].filter(i=>degree.get(i)<=1);
  for(let p=0;p<peel.length;p++){
    const current=peel[p];if(!ringCore.delete(current))continue;
    for(const edge of adj[current])if(ringCore.has(edge.i)){
      const next=degree.get(edge.i)-1;degree.set(edge.i,next);if(next===1)peel.push(edge.i);
    }
  }
  const ringEdges=[...ringCore].reduce((sum,i)=>sum+adj[i].filter(edge=>ringCore.has(edge.i)).length,0)/2;
  const hasSimpleRing=ringCore.size>=3&&ringEdges===ringCore.size&&[...ringCore].every(i=>adj[i].filter(edge=>ringCore.has(edge.i)).length===2);
  let parentLength=0,ringParent=hasSimpleRing&&ringCore.has(root);
  if(ringParent)parentLength=ringCore.size;
  else if(edgeCount===component.size-1){
    const armDepth=edge=>{
      const stack=[[edge.i,root,1]];let greatest=0;
      while(stack.length){const[current,previous,depth]=stack.pop();greatest=Math.max(greatest,depth);
        for(const next of adj[current])if(component.has(next.i)&&next.i!==previous)stack.push([next.i,current,depth+1]);
      }
      return greatest;
    };
    const arms=adj[root].filter(edge=>component.has(edge.i)).map(armDepth).sort((a,b)=>b-a);
    parentLength=1+(arms[0]||0)+(arms[1]||0);
  }else return null;
  const alkylName=describeAlkyl(root,new Set([nitrogen]),adj,atoms),alkylInfo=parseAlkylPrefixName(alkylName||'');
  if(!alkylName||!alkylInfo)return null;
  if(!ringParent)parentLength=alkylInfo.length;
  return{component,ringCore,ringParent,parentLength,unsaturationCount:unsaturations.length,attachmentLocant:alkylInfo.attachment,alkylName,alkylInfo};
}
function describeAlkyl(start,blocked,adj,atoms){
  const group=collectAlkylAtoms(start,blocked,adj,atoms);
  const parentAttachments=adj[start].filter(e=>blocked.has(e.i)&&atoms[e.i].el!=='H');
  if(parentAttachments.length!==1||group.some(u=>u!==start&&adj[u].some(e=>blocked.has(e.i)&&atoms[e.i].el!=='H')))return null;
  if(!group.length||group.length>20||group.some(atom=>atoms[atom].el!=='C'||(atoms[atom].q||0)!==0||atoms[atom].stereo))return null;
  const groupSet=new Set(group),groupAdj=new Map(group.map(atom=>[atom,[]]));let edgeCount=0;
  for(const atom of group)for(const edge of adj[atom]){
    if(atoms[edge.i].el==='H'||blocked.has(edge.i))continue;
    if(!groupSet.has(edge.i)){
      if(atoms[edge.i].el==='O'&&edge.o===1&&(atoms[edge.i].q||0)===0&&adj[edge.i].filter(item=>atoms[item.i].el!=='H').length===1)continue;
      return null;
    }
    if(edge.o!==1)return null;
    if(atom<edge.i){edgeCount++;groupAdj.get(atom).push(edge.i);groupAdj.get(edge.i).push(atom);}
  }
  if(edgeCount!==group.length-1)return null;
  const leaves=group.filter(atom=>groupAdj.get(atom).length<=1),treePath=(from,to)=>{
    const previous=new Map([[from,-1]]),todo=[from];
    for(let p=0;p<todo.length;p++){
      const atom=todo[p];if(atom===to)break;
      for(const next of groupAdj.get(atom))if(!previous.has(next)){previous.set(next,atom);todo.push(next);}
    }
    if(!previous.has(to))return null;
    const path=[];for(let atom=to;atom!==-1;atom=previous.get(atom))path.push(atom);
    return path.reverse();
  };
  const compareVectors=(left,right)=>{
    for(let i=0;i<Math.max(left.length,right.length);i++){
      const difference=(left[i]??Infinity)-(right[i]??Infinity);if(difference)return difference;
    }
    return 0;
  };
  const candidates=[],seenPaths=new Set();
  for(let i=0;i<leaves.length;i++)for(let j=i;j<leaves.length;j++){
    const path=treePath(leaves[i],leaves[j]);if(!path||!path.includes(start))continue;
    const pathKey=path.join(',');if(seenPaths.has(pathKey))continue;seenPaths.add(pathKey);
    for(const order of [path,path.slice().reverse()]){
      const parentSet=new Set(order),branches=[];let valid=true;
      for(let loc=0;loc<order.length&&valid;loc++)for(const edge of adj[order[loc]]){
        if(parentSet.has(edge.i)||blocked.has(edge.i)||atoms[edge.i].el==='H')continue;
        if(atoms[edge.i].el==='O'&&edge.o===1&&(atoms[edge.i].q||0)===0&&adj[edge.i].filter(item=>atoms[item.i].el!=='H').length===1){branches.push({loc:loc+1,name:'hidroxi'});continue;}
        if(!groupSet.has(edge.i)||atoms[edge.i].el!=='C'){valid=false;break;}
        const side=describeAlkyl(edge.i,new Set([...blocked,...order]),adj,atoms);
        if(!side){valid=false;break;}
        branches.push({loc:loc+1,name:side});
      }
      if(!valid)continue;
      const locants=branches.map(branch=>branch.loc).sort((a,b)=>a-b),branchNames=branches.map(branch=>branch.name).sort(comparePrefixNames);
      candidates.push({order,branches,locants,branchNames,attachment:order.indexOf(start)+1});
    }
  }
  if(!candidates.length)return null;
  // Blue Book P-29.2: assign the lowest locant to the free valence before substituent locants.
  candidates.sort((left,right)=>right.order.length-left.order.length||right.branches.length-left.branches.length||left.attachment-right.attachment||compareVectors(left.locants,right.locants)||left.branchNames.map((name,index)=>comparePrefixNames(name,right.branchNames[index]||'')).find(difference=>difference)||compareVectors(left.order,right.order));
  const chosen=candidates[0];
  return formatAlkylSubstituentName(chosen.order.length,chosen.attachment,chosen.branches,false);
}
function formatAlkylSubstituentName(length,attachment,branches=[],terminal=false){
  const stem=IUPAC_STEMS[length];if(!stem||!Number.isInteger(attachment)||attachment<1||attachment>length)return null;
  const grouped=new Map();for(const branch of branches){if(!grouped.has(branch.name))grouped.set(branch.name,[]);grouped.get(branch.name).push(branch.loc);}
  const prefix=[...grouped].sort((left,right)=>comparePrefixNames(left[0],right[0])).map(([name,locants])=>{
    locants.sort((a,b)=>a-b);const count=locants.length,complex=name.includes('-');
    let multiplier='';
    if(count>1){
      if(complex)multiplier=({2:'bis',3:'tris',4:'tetrakis',5:'pentakis',6:'hexakis',7:'heptakis',8:'octakis',9:'nonakis',10:'decakis'})[count]||'';
      else multiplier=IUPAC_MULTIPLIERS[count]||'';
    }
    if(count>1&&!multiplier)return null;
    const cited=complex?'('+name+')':name;
    return locants.join(',')+'-'+multiplier+cited;
  });
  if(prefix.some(part=>!part))return null;
  let parent;
  if(length===1&&attachment===1)parent='metil';
  else if(length===2&&attachment===1)parent='etil';
  else if(terminal&&attachment===1)parent=stem+'il';
  else parent=stem+'an-'+attachment+'-il';
  return prefix.length?prefix.join('-')+parent:parent;
}
function parseAlkylPrefixName(name){
  if(typeof name!=='string'||!name)return null;
  const canonical=norm(name).replace(/\s+/g,'');
  const direct=IUPAC_ALKYL_PREFIXES[canonical];
  if(direct)return{length:direct.length,attachment:direct.attachment,prefixes:[]};
  const roots=Object.entries(IUPAC_STEMS).map(([length,stem])=>({length:+length,stem})).sort((a,b)=>b.stem.length-a.stem.length||b.length-a.length);
  for(const{length,stem}of roots){
    let rawPrefixes='',attachment=1,matched=false;
    const explicitSuffix=new RegExp(stem+'an-(\\d+)-il$').exec(canonical);
    if(explicitSuffix){rawPrefixes=canonical.slice(0,explicitSuffix.index);attachment=+explicitSuffix[1];matched=true;}
    else if(canonical.endsWith(stem+'il')){rawPrefixes=canonical.slice(0,-(stem.length+2));matched=true;}
    if(!matched||attachment<1||attachment>length)continue;
    const prefixes=rawPrefixes?parsePrefixNames(rawPrefixes,false):[];
    if(!prefixes||prefixes.some(prefix=>prefix.loc>length))continue;
    return{length,attachment,prefixes};
  }
  return null;
}
function describeEsterOrganyl(start,oxygen,adj,atoms){
  const alkyl=describeAlkyl(start,new Set([oxygen]),adj,atoms);if(!alkyl)return null;
  const parsed=parseAlkylPrefixName(alkyl);if(!parsed)return null;
  return parsed.attachment===1?formatAlkylSubstituentName(parsed.length,1,parsed.prefixes,true):alkyl;
}
/* P-29.3.2: an exocyclic double bond is represented by a carbon-only alkylidene prefix. */
function describeAlkylidene(start,parent,blocked,adj,atoms){
  if(atoms[start]?.el!=='C')return null;
  const parentEdges=adj[start].filter(edge=>edge.i===parent);if(parentEdges.length!==1||parentEdges[0].o!==2)return null;
  const group=collectAlkylAtoms(start,blocked,adj,atoms),groupSet=new Set(group);if(!group.length||group.length>20)return null;
  const groupAdj=new Map(group.map(atom=>[atom,[]]));let internalEdges=0;
  for(const atom of group)for(const edge of adj[atom]){
    if(atoms[edge.i].el==='H')continue;
    if(groupSet.has(edge.i)){
      if(edge.o!==1)return null;
      if(atom<edge.i){internalEdges++;groupAdj.get(atom).push(edge.i);groupAdj.get(edge.i).push(atom);}
    }else if(atom!==start||edge.i!==parent||edge.o!==2)return null;
  }
  if(internalEdges!==group.length-1||group.some(atom=>groupAdj.get(atom).length>2))return null;
  const ends=group.length===1?[start]:group.filter(atom=>groupAdj.get(atom).length===1);if(group.length>1&&ends.length!==2)return null;
  const chain=[ends[0]];let previous=-1;
  while(chain.length<group.length){const current=chain.at(-1),next=groupAdj.get(current).find(atom=>atom!==previous);if(next===undefined)return null;previous=current;chain.push(next);}
  if(chain.at(-1)!==ends.at(-1))return null;
  const locant=Math.min(chain.indexOf(start)+1,group.length+1-chain.indexOf(start));
  return alkylidenePrefixName(group.length,locant);
}
function alkoxyPrefixFromAlkyl(name){
  const parsed=parseAlkylPrefixName(name||'');if(!parsed)return null;
  const prefix=alkoxyPrefixName(parsed.length,parsed.attachment);
  if(!IUPAC_ALKOXY_PREFIXES[prefix])return null;
  return parsed.prefixes.length?formatAlkoxyPrefixName(parsed.prefixes,prefix):prefix;
}
function formatAlkoxyPrefixName(prefixes,alkoxy){
  const grouped=new Map();for(const prefix of prefixes){if(!grouped.has(prefix.name))grouped.set(prefix.name,[]);grouped.get(prefix.name).push(prefix.loc);}
  const parts=[...grouped].sort((left,right)=>comparePrefixNames(left[0],right[0])).map(([name,locants])=>{
    locants.sort((a,b)=>a-b);const count=locants.length,complex=name.includes('-');
    const multipliers=complex?{2:'bis',3:'tris',4:'tetrakis',5:'pentakis',6:'hexakis',7:'heptakis',8:'octakis',9:'nonakis',10:'decakis'}:IUPAC_MULTIPLIERS;
    const multiplier=count>1?multipliers[count]:'';if(count>1&&!multiplier)return null;
    return locants.join(',')+'-'+(multiplier||'')+(complex?'('+name+')':name);
  });
  return parts.some(part=>!part)?null:parts.join('-')+alkoxy;
}
function parseCompoundAlkoxyPrefixName(name){
  if(typeof name!=='string'||!name)return null;
  const canonical=norm(name).replace(/\s+/g,'');
  const candidates=Object.entries(IUPAC_PREFIXES).flatMap(([token,alkoxyName])=>{
    const info=IUPAC_ALKOXY_PREFIXES[alkoxyName];return info?[{token,info}]:[];
  }).sort((left,right)=>right.token.length-left.token.length);
  for(const{token,info}of candidates){
    if(!canonical.endsWith(token))continue;
    const rawPrefixes=canonical.slice(0,-token.length),prefixes=rawPrefixes?parsePrefixNames(rawPrefixes,false):[];
    if(!prefixes||!prefixes.length||prefixes.some(prefix=>prefix.loc>info.length))continue;
    return{...info,prefixes};
  }
  return null;
}
/* Neutral monoamines are partitioned by their N-bound carbon components; the senior parent becomes the amine suffix and the other components become N-prefixes. */
function nameSimpleNAlkylAmine(atoms,adj,heavy){
  if(heavy.some(i=>atoms[i].stereo||(atoms[i].q||0)!==0||!['C','N'].includes(atoms[i].el)))return null;
  const nitrogens=heavy.filter(i=>atoms[i].el==='N');if(nitrogens.length!==1)return null;
  const nitrogen=nitrogens[0],neighbors=adj[nitrogen].filter(edge=>atoms[edge.i].el!=='H');
  if(neighbors.length<2||neighbors.length>3||neighbors.some(edge=>atoms[edge.i].el!=='C'||edge.o!==1))return null;
  const options=neighbors.map(edge=>({root:edge.i,info:carbonParentGroupInfo(edge.i,nitrogen,adj,atoms)}));
  if(options.some(option=>!option.info||!option.info.alkylName))return null;
  if(options.some((option,i)=>options.slice(0,i).some(previous=>[...option.info.component].some(atom=>previous.info.component.has(atom)))))return null;
  const compareParents=(a,b)=>Number(b.info.ringParent)-Number(a.info.ringParent)||b.info.parentLength-a.info.parentLength||b.info.unsaturationCount-a.info.unsaturationCount||a.info.attachmentLocant-b.info.attachmentLocant;
  options.sort(compareParents);
  const parent=options[0],parentLength=parent.info.parentLength,attachment=parent.info.attachmentLocant,stem=IUPAC_STEMS[parentLength];
  if(!stem||parent.info.ringParent)return null;
  const substituents=new Map(),addSubstituent=(name,loc)=>{
    if(!substituents.has(name))substituents.set(name,[]);substituents.get(name).push(loc);
  };
  for(const prefix of parent.info.alkylInfo.prefixes)addSubstituent(prefix.name,prefix.loc);
  for(const option of options.slice(1)){
    const info=option.info.alkylInfo,name=formatAlkylSubstituentName(info.length,info.attachment,info.prefixes,true);
    if(!name)return null;addSubstituent(name,'N');
  }
  const prefixes=[...substituents].sort((a,b)=>comparePrefixNames(a[0],b[0])).map(([name,locants])=>{
    locants.sort(comparePrefixLocants);const complex=name.includes('-'),count=locants.length;
    const multipliers=complex?{2:'bis',3:'tris',4:'tetrakis',5:'pentakis',6:'hexakis'}:IUPAC_MULTIPLIERS;
    const multiplier=count>1?multipliers[count]:'';if(count>1&&!multiplier)return null;
    const cited=complex?'('+name+')':name;
    return locants.join(',')+'-'+multiplier+cited;
  });
  if(prefixes.some(prefix=>!prefix))return null;
  const parentName=parentLength<=2&&attachment===1?stem+'anamina':stem+'an-'+attachment+'-amina';
  const represented=new Set([nitrogen]);for(const option of options)for(const atomIndex of option.info.component)represented.add(atomIndex);
  const coverage=createIUPACCoverageLedger(atoms,iupacCoverageEdgesFromAdj(adj),adj);
  if(!coverage.markGroup(represented)||!coverage.complete())return null;
  return prefixes.length?prefixes.join('-')+parentName:parentName;
}
function parentBase(n,cyclic,aromatic,doubles,triples,omitSimpleUnsaturationLocant=false){
  if(aromatic)return'benzen';const stem=IUPAC_STEMS[n]||'pent',pre=cyclic?'ciclo':'',total=doubles.length+triples.length;
  if(doubles.some(loc=>!Number.isInteger(loc)||loc<1||loc>(cyclic?n:n-1))||triples.some(loc=>!Number.isInteger(loc)||loc<1||loc>(cyclic?n:n-1)))return null;
  if(new Set([...doubles,...triples]).size!==total)return null;
  const ending=(kind,count)=>{
    const end=kind==='double'?'en':'in';if(count===1)return end;
    const multiplier=IUPAC_MULTIPLIERS[count];return multiplier?multiplier+end:null;
  };
  if(doubles.length&&triples.length){
    const doubleEnding=ending('double',doubles.length),tripleEnding=ending('triple',triples.length);
    if(!doubleEnding||!tripleEnding)return null;
    return pre+stem+'a-'+doubles.join(',')+'-'+doubleEnding+'-'+triples.join(',')+'-'+tripleEnding;
  }
  if(doubles.length){
    const doubleEnding=ending('double',doubles.length);if(!doubleEnding)return null;
    if(doubles.length===1&&(omitSimpleUnsaturationLocant||cyclic&&doubles[0]===1))return pre+stem+doubleEnding;
    return pre+stem+(doubles.length===1?'-':'a-')+doubles.join(',')+'-'+doubleEnding;
  }
  if(triples.length){
    const tripleEnding=ending('triple',triples.length);if(!tripleEnding)return null;
    if(triples.length===1&&(omitSimpleUnsaturationLocant||cyclic&&triples[0]===1))return pre+stem+tripleEnding;
    return pre+stem+(triples.length===1?'-':'a-')+triples.join(',')+'-'+tripleEnding;
  }
  return pre+stem+'an';
}
function sameLocantSet(a,b){const x=a.slice().sort((u,v)=>u-v),y=b.slice().sort((u,v)=>u-v);return x.length===y.length&&x.every((loc,i)=>loc===y[i]);}
function parentNumberingSymmetries(n,cyclic,doubles,triples,suffixLocs){
  const candidates=[];
  if(cyclic){
    for(let shift=0;shift<n;shift++)for(const direction of [1,-1]){
      const atom=loc=>((shift+direction*(loc-1))%n+n)%n+1;
      const bond=loc=>{const a=atom(loc),b=atom(loc===n?1:loc+1),aNext=a===n?1:a+1,bNext=b===n?1:b+1;return b===aNext?a:a===bNext?b:null;};
      candidates.push({atom,bond});
    }
  }else{
    candidates.push({atom:loc=>loc,bond:loc=>loc});
    if(n>1)candidates.push({atom:loc=>n+1-loc,bond:loc=>n-loc});
  }
  return candidates.filter(map=>sameLocantSet(suffixLocs.map(map.atom),suffixLocs)&&sameLocantSet(doubles.map(map.bond),doubles)&&sameLocantSet(triples.map(map.bond),triples));
}
function parentIsVertexTransitive(n,cyclic,doubles,triples,suffixLocs){
  if(n<=1)return true;
  return new Set(parentNumberingSymmetries(n,cyclic,doubles,triples,suffixLocs).map(map=>map.atom(1))).size===n;
}
function canOmitSuffixLocantForSymmetry(n,cyclic,doubles,triples,locants){
  return locants.length===1&&parentIsVertexTransitive(n,cyclic,doubles,triples,[]);
}
function linkedSuffix(base,locants,suffix){
  return base+(suffixNeedsLinkingVowel(suffix)?'o':'')+'-'+locants.join(',')+'-'+suffix;
}
function buildPrefixEntries(groups,nSubstituents,nPrimeSubstituents,omitPrefixLocants){
  const nLocants=new Map(),addNLocant=(name,locant)=>{if(!nLocants.has(name))nLocants.set(name,[]);nLocants.get(name).push(locant);};
  for(const name of nSubstituents)addNLocant(name,'N');
  for(const name of nPrimeSubstituents)addNLocant(name,'N′');
  const nCounts=new Map([...nLocants].map(([name,locants])=>[name,locants.length]));
  if([...nCounts.values()].some(count=>count>IUPAC_MAX_MULTIPLIER_COUNT))return null;
  const prefixNames=new Set([...groups.keys(),...nCounts.keys()]);
  if([...prefixNames].some(name=>(groups.get(name)?.length||0)+(nCounts.get(name)||0)>IUPAC_MAX_MULTIPLIER_COUNT))return null;
  return [...prefixNames].map(name=>{
    const numericLocants=(groups.get(name)||[]).sort((a,b)=>a-b),nitrogenCount=nCounts.get(name)||0;
    const orderLocants=[...(nLocants.get(name)||[]),...numericLocants].sort(comparePrefixLocants),count=orderLocants.length;
    const citedName=/^(?:\d+(?:,\d+)*-)/.test(name)||/-\d+(?:,\d+)*-/.test(name)||name.endsWith('amino')&&name!=='amino'||name.endsWith('peroxi')&&name!=='hidroperoxi'||Boolean(IUPAC_SULFUR_SUBSTITUENTS[name]||IUPAC_SULFUR_ACYL_SUBSTITUENTS[name])?'('+name+')':/^[a-z]+an-\d+-il$/.test(name)?'('+name+')':name;
    const locantText=orderLocants.length&&!(omitPrefixLocants&&!nitrogenCount)?orderLocants.join(',')+'-':'';
    return{name,orderLocants,text:locantText+(IUPAC_MULTIPLIERS[count]||'')+citedName};
  }).sort((a,b)=>comparePrefixNames(a.name,b.name)||comparePrefixLocants(a.orderLocants,b.orderLocants));
}
function renderName(subs,base,kind,suffixLocs,doubles,triples,cyclic=false,aromatic=false,parentLength=0,esterAlkylName='',nSubstituents=[],acidHalideName='',nPrimeSubstituents=[]){
  const groups=new Map();for(const x of subs){if(!x.name)continue;if(!groups.has(x.name))groups.set(x.name,[]);groups.get(x.name).push(x.loc);}
  if([...groups.values()].some(locs=>locs.length>IUPAC_MAX_MULTIPLIER_COUNT))return null;
  const prefixCount=[...groups.values()].reduce((count,locants)=>count+locants.length,0)+nSubstituents.length+nPrimeSubstituents.length;
  const omitPrefixLocants=parentLength===1||(prefixCount===1&&parentIsVertexTransitive(parentLength,cyclic,doubles,triples,suffixLocs));
  const prefixEntries=buildPrefixEntries(groups,nSubstituents,nPrimeSubstituents,omitPrefixLocants);if(!prefixEntries)return null;
  let prefix=prefixEntries.map(entry=>entry.text).join('-');
  const hydride=base+'o';
  let body=hydride;
  if(kind==='ringacid')body=aromatic?'benzoico':base+'ocarboxílico';
  else if(kind==='ringHydrazide')body=aromatic?'benzohidrazida':base+'ocarbohidrazida';
  else if(kind==='ringPeroxyAcid')body=base+'ocarboperoxoico';
  else if(kind==='ester')body=base+'oato de '+esterAlkylName+'a';
  else if(kind==='ringaldehyde')body=aromatic?'benzaldeído':base+'ocarbaldeído';
  else if(kind==='ringamide')body=aromatic?'benzamida':base+'ocarboxamida';
  else if(kind==='acid'){const suffix={1:'oico',2:'odioico'}[suffixLocs.length];if(!suffix)return null;body=base+suffix;}
  else if(kind==='peroxyAcid'){
    const suffix=IUPAC_SUFFIX_BY_KIND.peroxyAcid[suffixLocs.length];if(!suffix)return null;
    body=base+'o'+suffix;
  }
  else if(kind==='polyacid'){const loc=suffixLocs.length?suffixLocs:[1],suffix=IUPAC_SUFFIX_BY_KIND.polyacid[loc.length];if(!suffix)return null;body=linkedSuffix(base,loc,suffix);}
  else if(kind==='polyAldehyde'){const loc=suffixLocs.length?suffixLocs:[1],suffix=IUPAC_SUFFIX_BY_KIND.polyAldehyde[loc.length];if(!suffix)return null;body=linkedSuffix(base,loc,suffix).replace(/carbaldeido$/,'carbaldeído');}
  else if(['sulfonicAcid','sulfinicAcid','phosphonicAcid'].includes(kind)){
    const loc=suffixLocs.length?suffixLocs:[1],ending=IUPAC_SUFFIX_BY_KIND[kind][loc.length];if(!ending)return null;
    body=linkedSuffix(base,loc,ending);
  }
  else if(['sulfonamide','sulfinamide'].includes(kind)){
    const loc=suffixLocs.length?suffixLocs:[1],suffix=IUPAC_SUFFIX_BY_KIND[kind][loc.length];if(!suffix)return null;
    body=prefixCount===0&&canOmitSuffixLocantForSymmetry(parentLength,cyclic,doubles,triples,loc)?base+'o'+suffix:linkedSuffix(base,loc,suffix);
  }
  else if(kind==='acidHalide')body=acidHalideName+' de '+base+'oíla';
  else if(kind==='hydrazide')body=parentLength===1&&groups.size===0?'acetohidrazida':base+'ohidrazida';
  else if(['aldehyde','amide','nitrile'].includes(kind)){
    const loc=suffixLocs.length?suffixLocs:[1],suffix=IUPAC_SUFFIX_BY_KIND[kind][loc.length];if(!suffix)return null;
    body=loc.length===1?base+suffix:linkedSuffix(base,loc,suffix);
  }
  else if(['ketone','alcohol','hydroperoxide','amine'].includes(kind)){const loc=suffixLocs.length?suffixLocs:[1],suffix=IUPAC_SUFFIX_BY_KIND[kind][loc.length];if(!suffix)return null;body=prefixCount===0&&canOmitSuffixLocantForSymmetry(parentLength,cyclic,doubles,triples,loc)?base+(suffixNeedsLinkingVowel(suffix)?'o':'')+suffix:linkedSuffix(base,loc,suffix);}
  else if(['thiol','imine'].includes(kind)){const loc=suffixLocs.length?suffixLocs:[1],suffix=IUPAC_SUFFIX_BY_KIND[kind][loc.length];if(!suffix)return null;body=prefixCount===0&&canOmitSuffixLocantForSymmetry(parentLength,cyclic,doubles,triples,loc)?base+(suffixNeedsLinkingVowel(suffix)?'o':'')+suffix:linkedSuffix(base,loc,suffix);}
  if(aromatic&&kind==='amine'&&suffixLocs.length===1&&suffixLocs[0]===1)body='benzenamina';
  if(aromatic&&kind==='alcohol'&&suffixLocs.length===1&&suffixLocs[0]===1){body='fenol';if(prefix==='1-hidroxi')prefix='';}
  return kind==='acidHalide'&&prefix?prefix+'-'+body:prefix+body;
}
function canonicalizePrincipalAmineName(name){
  if(typeof name!=='string')return name;
  const match=/^(\d+)-amino(met|et|prop|but|pent|hex|hept|oct|non|dec|undec|dodec|tridec|tetradec|pentadec|hexadec|heptadec|octadec|nonadec|icos|eicos)ano$/.exec(norm(name));
  return match?match[2]+'an-'+match[1]+'-amina':name;
}
function nameSimpleRetainedHydrazide(input){
  const atoms=input.atoms||[],bonds=input.bonds||[],index=new Map(atoms.map((atom,i)=>[atom.id===undefined?i:atom.id,i])),heavy=atoms.map((atom,i)=>atom.el==='H'?-1:i).filter(i=>i>=0);
  if(heavy.length<4||heavy.some(i=>!['C','O','N'].includes(atoms[i].el)||(atoms[i].q||0)!==0||atoms[i].stereo||atoms[i]._valenceWarning))return null;
  if(heavy.filter(i=>atoms[i].el==='O').length!==1||heavy.filter(i=>atoms[i].el==='N').length!==2)return null;
  const adj=atoms.map(()=>[]);
  for(const bond of bonds){const a=index.has(bond.a)?index.get(bond.a):bond.a,b=index.has(bond.b)?index.get(bond.b):bond.b;if(!Number.isInteger(a)||!Number.isInteger(b)||a<0||b<0||a>=atoms.length||b>=atoms.length)return null;adj[a].push({i:b,o:bond.o});adj[b].push({i:a,o:bond.o});}
  const hydrogenCount=atom=>adj[atom].filter(edge=>atoms[edge.i].el==='H').length+implicitH(atoms[atom].el,atoms[atom].q||0,adj[atom].reduce((sum,edge)=>sum+edge.o,0));
  for(const carbonyl of heavy.filter(i=>atoms[i].el==='C')){
    const neighbors=adj[carbonyl].filter(edge=>atoms[edge.i].el!=='H'),oxo=neighbors.filter(edge=>atoms[edge.i].el==='O'&&edge.o===2),nitrogenEdge=neighbors.find(edge=>atoms[edge.i].el==='N'&&edge.o===1);
    if(neighbors.length!==2||oxo.length!==1||!nitrogenEdge||hydrogenCount(carbonyl)!==1)continue;
    const nitrogen=nitrogenEdge.i,nitrogenNeighbors=adj[nitrogen].filter(edge=>atoms[edge.i].el!=='H'),terminalEdge=nitrogenNeighbors.find(edge=>atoms[edge.i].el==='N'&&edge.o===1);
    const terminalNitrogen=terminalEdge?.i,terminalNeighbors=terminalNitrogen===undefined?[]:adj[terminalNitrogen].filter(edge=>atoms[edge.i].el!=='H');
    const proximalNSubRoots=nitrogenNeighbors.filter(edge=>edge.i!==carbonyl&&edge.i!==terminalNitrogen&&atoms[edge.i].el==='C'&&edge.o===1).map(edge=>edge.i);
    const terminalNSubRoots=terminalNeighbors.filter(edge=>edge.i!==nitrogen&&atoms[edge.i].el==='C'&&edge.o===1).map(edge=>edge.i);
    if(!terminalEdge||proximalNSubRoots.length>1||nitrogenNeighbors.length!==2+proximalNSubRoots.length||
      !nitrogenNeighbors.some(edge=>edge.i===carbonyl&&edge.o===1)||!nitrogenNeighbors.some(edge=>edge.i===terminalNitrogen&&edge.o===1)||
      nitrogenNeighbors.some(edge=>edge.i!==carbonyl&&edge.i!==terminalNitrogen&&!proximalNSubRoots.includes(edge.i))||hydrogenCount(nitrogen)!==1-proximalNSubRoots.length||
      terminalNSubRoots.length>2||terminalNeighbors.length!==1+terminalNSubRoots.length||!terminalNeighbors.some(edge=>edge.i===nitrogen&&edge.o===1)||
      terminalNeighbors.some(edge=>edge.i!==nitrogen&&!terminalNSubRoots.includes(edge.i))||hydrogenCount(terminalNitrogen)!==2-terminalNSubRoots.length)continue;
    const nSubstituents=[],nPrimeSubstituents=[],represented=new Set([carbonyl,oxo[0].i,nitrogen,terminalNitrogen]);let valid=true;
    for(const[root,blocked,names]of [...proximalNSubRoots.map(root=>[root,new Set([nitrogen]),nSubstituents]),...terminalNSubRoots.map(root=>[root,new Set([terminalNitrogen]),nPrimeSubstituents])]){
      const name=describeAlkyl(root,blocked,adj,atoms),group=collectAlkylAtoms(root,blocked,adj,atoms);
      if(!name||!group.length){valid=false;break;}names.push(name);for(const atom of group)represented.add(atom);
    }
    if(!valid||represented.size!==heavy.length)continue;
    const prefixEntries=buildPrefixEntries(new Map(),nSubstituents,nPrimeSubstituents,false);if(!prefixEntries)continue;
    return prefixEntries.map(entry=>entry.text).join('-')+'formohidrazida';
  }
  return null;
}
function nameSimplePrimaryAmine(input){
  const atoms=input.atoms||[],bonds=input.bonds||[],index=new Map(atoms.map((atom,i)=>[atom.id===undefined?i:atom.id,i]));
  const heavy=atoms.map((atom,i)=>atom.el==='H'?-1:i).filter(i=>i>=0);
  if(heavy.length<2||heavy.some(i=>!['C','N'].includes(atoms[i].el)||(atoms[i].q||0)!==0||atoms[i].stereo||atoms[i]._valenceWarning))return null;
  const nitrogens=heavy.filter(i=>atoms[i].el==='N'),carbons=heavy.filter(i=>atoms[i].el==='C');
  if(nitrogens.length!==1||!IUPAC_STEMS[carbons.length]||heavy.length!==carbons.length+1)return null;
  const nitrogen=nitrogens[0],carbonAdj=new Map(carbons.map(i=>[i,[]]));let attachment=null,carbonEdges=0;
  for(const bond of bonds){const a=index.get(bond.a),b=index.get(bond.b);if(a===undefined||b===undefined)return null;
    if(atoms[a].el==='H'||atoms[b].el==='H')continue;
    if(bond.o!==1)return null;
    if(atoms[a].el==='C'&&atoms[b].el==='C'){carbonAdj.get(a).push(b);carbonAdj.get(b).push(a);carbonEdges++;}
    else if(a===nitrogen&&atoms[b].el==='C'&&attachment===null)attachment=b;
    else if(b===nitrogen&&atoms[a].el==='C'&&attachment===null)attachment=a;
    else return null;
  }
  if(attachment===null||carbonEdges!==carbons.length-1||[...carbonAdj.values()].some(neighbors=>neighbors.length>2))return null;
  const ends=carbons.filter(i=>carbonAdj.get(i).length===1);if(carbons.length>1&&ends.length!==2)return null;
  const chain=[carbons.length===1?carbons[0]:ends[0]];let previous=-1;
  while(chain.length<carbons.length){const current=chain[chain.length-1],next=carbonAdj.get(current).find(i=>i!==previous);if(next===undefined)return null;previous=current;chain.push(next);}
  if(chain.indexOf(attachment)<0)return null;
  const locant=Math.min(chain.indexOf(attachment)+1,carbons.length+1-chain.indexOf(attachment)-1),stem=IUPAC_STEMS[carbons.length];
  return carbons.length<=2?stem+'anamina':stem+'an-'+locant+'-amina';
}



function nameMoleculeIUPAC(input){
  const simplePrimaryAmine=nameSimplePrimaryAmine(input);
  if(simplePrimaryAmine)return simplePrimaryAmine;
  return canonicalizePrincipalAmineName(nameStructureIUPAC(input));
}

return Object.freeze({parseIUPACName,nameStructureIUPAC,nameStructureIUPACCandidate,canonicalizePrincipalAmineName,nameSimplePrimaryAmine,nameMoleculeIUPAC,normalizeNonStereogenicTetrahedralMarks});
}
