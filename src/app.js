
import {
  BL, rnd, PI, MAX_SEARCH_CHARS, MAX_LAYOUT_ATOMS, MAX_BONDS, MAX_3D_ATOMS,
  MAX_MEP_ATOMS, MAX_SMILES_BRANCH_DEPTH, EL, norm
} from './modules/constants.js';
import { ChargeModel, implicitH, implicitHForManualCharge } from './modules/chemistry.js';
import {
  createSeededRandom, moleculeSeed, findRings, moleculeGraphSignature as graphSignature,
  buildBondAngleTriplets, validateGraph
} from './modules/graph.js';
import { sub3, cross3, dot3, doubleBondMarkAt } from './modules/math3d.js';
import { layout2D, build3D } from './modules/geometry.js';
import { buildVibrationalModes } from './modules/vibrations.js';
import {
  gasteigerType, calculateGasteiger, buildGaussianCloud, buildIsosurfaceMesh, buildPotentialData
} from './modules/potential.js';
import { createNomenclature } from './modules/nomenclature.js';
import { parseSMILES as parseSMILESCore } from './modules/smiles.js';
import {
  calculationWorkerSource as CALCULATION_WORKER_SOURCE,
  potentialWorkerSource as POTENTIAL_WORKER_SOURCE,
  gifWorkerSource as GIF_WORKER_SOURCE
} from 'virtual:worker-sources';

(()=>{
'use strict';
const $=s=>document.querySelector(s),$$=s=>[...document.querySelectorAll(s)];
const vibrationModeButton=$('#btnVibrationMode'),vibrationModeOptions=$('#vibrationModeOptions'),currentVibrationMode=$('#currentVibrationMode');
let vibrationMode='off';
const VIBRATION_MODE_NAMES={off:'Desligado',individual:'Modos individuais',all:'Todos os modos'};
function syncVibrationMenu(){
  currentVibrationMode.textContent=VIBRATION_MODE_NAMES[vibrationMode];
  $$('[data-vibration-mode]').forEach(button=>{
    button.setAttribute('aria-pressed',String(button.dataset.vibrationMode===vibrationMode));
    button.disabled=vibrationModeButton.disabled;
  });
}
function setVibrationControlsDisabled(disabled){
  vibrationModeButton.disabled=disabled;
  $$('[data-vibration-mode]').forEach(button=>button.disabled=disabled);
  if(disabled){vibrationModeOptions.hidden=true;vibrationModeButton.setAttribute('aria-expanded','false');}
}
function setVibrationMode(mode){
  if(!Object.prototype.hasOwnProperty.call(VIBRATION_MODE_NAMES,mode))return;
  vibrationMode=mode;
  syncVibrationMenu();
  vibrationModeOptions.hidden=true;
  vibrationModeButton.setAttribute('aria-expanded','false');
}
const MAX_3D_EXPORT_RASTER=1600;
const GIF_FPS=20,GIF_TURNS=1,GIF_TURN_SECONDS=8.75;
const GIF_FRAME_COUNT=Math.round(GIF_FPS*GIF_TURNS*GIF_TURN_SECONDS),GIF_DURATION_SECONDS=GIF_FRAME_COUNT/GIF_FPS;
const norm=s=>s.normalize('NFD').replace(/[\u0300-\u036f]/g,'').toLowerCase().trim();
const escapeMarkup=s=>String(s).replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
function createInlineWorker(source){
  const url=URL.createObjectURL(new Blob([source],{type:'text/javascript'}));
  try{return{worker:new Worker(url),url};}
  catch(error){URL.revokeObjectURL(url);throw error;}
}
let tt;
const toastEl=$('#toast');
function placeToast(){
  const target=document.querySelector('dialog[open]')||document.body;
  if(toastEl.parentElement!==target)target.append(toastEl);
}
function restoreToast(){
  if(toastEl.parentElement?.tagName==='DIALOG'&&!toastEl.parentElement.open)placeToast();
}
$$('dialog').forEach(d=>d.addEventListener('close',restoreToast));
function toast(m){
  placeToast();
  toastEl.textContent=m;
  toastEl.style.opacity=1;
  clearTimeout(tt);
  tt=setTimeout(()=>toastEl.style.opacity=0,3800);
}

/* ================= Elementos ================= */
const hexToRgb=h=>{h=h.replace('#','');
  return[0,2,4].map(i=>parseInt(h.slice(i,i+2),16));
};
const ELEMENT_RGB=Object.freeze(Object.fromEntries(Object.entries(EL).map(([e,v])=>[e,Object.freeze(hexToRgb(v.c))])));
const UNKNOWN_ELEMENT_RGB=Object.freeze(hexToRgb('#ff69b4'));
const rgb=c=>`rgb(${c[0]|0},${c[1]|0},${c[2]|0})`;
const mixc=(a,b,t)=>a.map((v,i)=>v+(b[i]-v)*t);
const elRGB=e=>ELEMENT_RGB[e]||UNKNOWN_ELEMENT_RGB;
const LITTLE_ENDIAN_PIXELS=new Uint8Array(new Uint32Array([0x01020304]).buffer)[0]===0x04;
const rgbaToUint32=(r,g,b,a=255)=>LITTLE_ENDIAN_PIXELS?(((a<<24)|(b<<16)|(g<<8)|r)>>>0):(((r<<24)|(g<<16)|(b<<8)|a)>>>0);
function labelColor(e){if(e==='C')return'#222';
  const c=elRGB(e);
  const l=(.299*c[0]+.587*c[1]+.114*c[2])/255;
  return rgb(l>.6?mixc(c,[0,0,0],.55):c);
}

/* ================= Anéis (menor ciclo por ligação) ================= */
/* ================= Modelo da molécula (editor 2D) ================= */
let mol={atoms:[],bonds:[],nid:1},moleculeMetadata=null,iupacNameCache=null;
/* Keep cycle detection keyed to connectivity, not coordinates, charges, or bond orders. */
let amap=new Map(),adj=new Map(),rings=[],bpair=new Map(),ringTopologySignature=null;
const pk=(a,b)=>a<b?a+','+b:b+','+a;
let autoFormalCharges=true;
function reindex(){
  amap=new Map();
  adj=new Map();
  bpair=new Map();
  for(const a of mol.atoms){amap.set(a.id,a);
    adj.set(a.id,[]);
  }
  for(const b of mol.bonds){adj.get(b.a).push({n:b.b,b});
    adj.get(b.b).push({n:b.a,b});
    bpair.set(pk(b.a,b.b),b);
  }
  for(const a of mol.atoms){
    let bs=0;
    for(const e of adj.get(a.id))bs+=e.b.o;
    if(autoFormalCharges&&!a.qManual){
      if(a.qAuto){a.q=0;
        a.qAuto=false;
      }
      const neutralH=Number.isInteger(a.hExplicit)?a.hExplicit:implicitH(a.el,0,bs);
      const inferred=ChargeModel.inferFormalCharge(a.el,bs+neutralH);
      if(inferred===null){a.q=0;
        a.qAuto=false;
        a._valenceWarning=!(EL[a.el]&&EL[a.el].metal);
      }
      else{a._valenceWarning=false;
        a.q=inferred;
        a.qAuto=inferred!==0;
      }
      a._h=Number.isInteger(a.hExplicit)?a.hExplicit:implicitH(a.el,a.q,bs);
    }else if(a.qManual){
      a._h=Number.isInteger(a.hExplicit)?a.hExplicit:implicitHForManualCharge(a.el,a.q,bs);
      a._valenceWarning=!(EL[a.el]&&EL[a.el].metal)&&!ChargeModel.supportsFormalState(a.el,a.q,bs+a._h);
    }else{
      a._valenceWarning=false;
      a._h=Number.isInteger(a.hExplicit)?a.hExplicit:implicitH(a.el,a.q,bs);
    }
  }
  const topologySignature=mol.atoms.map(a=>a.id).join(',')+'#'+mol.bonds.map(b=>b.a+','+b.b).join('|');
  if(topologySignature!==ringTopologySignature){
    const idx=new Map(mol.atoms.map((a,i)=>[a.id,i]));
    rings=findRings(mol.atoms.length,mol.bonds.map(b=>[idx.get(b.a),idx.get(b.b)]))
      .map(r=>r.map(i=>mol.atoms[i].id)).sort((p,q)=>p.length-q.length);
    ringTopologySignature=topologySignature;
  }
  updateRingCenters();
}
function updateRingCenters(){
  for(const b of mol.bonds)b._c=null;
  for(const r of rings){let cx=0,cy=0;
    for(const id of r){const a=amap.get(id);
      cx+=a.x;
      cy+=a.y;
    }cx/=r.length;
    cy/=r.length;
    for(let k=0;k<r.length;k++){const b=bpair.get(pk(r[k],r[(k+1)%r.length]));
      if(b&&!b._c)b._c=[cx,cy];
    }}
}
function canAddAtoms(count=1){
  if(mol.atoms.length+count<=MAX_LAYOUT_ATOMS)return true;
  toast('A estrutura está limitada a '+MAX_LAYOUT_ATOMS+' átomos no editor 2D.');
  return false;
}
function canAddBonds(count=1){
  if(mol.bonds.length+count<=MAX_BONDS)return true;
  toast('A estrutura está limitada a '+MAX_BONDS+' ligações.');
  return false;
}
function addAtom(el,x,y){if(!canAddAtoms())return null;
  const a={id:mol.nid++,el,x,y,q:0,qManual:false,qAuto:false};
  mol.atoms.push(a);
  amap.set(a.id,a);
  if(!adj.has(a.id))adj.set(a.id,[]);
  return a;
}
function clearDrawBondStyle(bond){
  if(!bond)return;
  const center=amap.get(bond.stereoFrom);if(center)center.stereo=null;
  delete bond.stereoStyle;delete bond.stereoFrom;
}
function clearManualStereoWedges(centers=null){
  for(const b of mol.bonds)if(b.stereoStyle&&Number.isInteger(b.stereoFrom)&&(!centers||centers.has(b.stereoFrom))){
    delete b.stereoStyle;delete b.stereoFrom;
  }
}
function clearManualStereoWedgesForAtomMove(id){
  const centers=new Set([id]);
  for(const e of adj.get(id)||[])centers.add(e.n);
  clearManualStereoWedges(centers);
}
function clearStereoForAtom(id){
  const atom=amap.get(id);
  if(atom)atom.stereo=null;
}
function clearExplicitHydrogen(atom){if(atom&&Number.isInteger(atom.hExplicit))delete atom.hExplicit;}
function addBond(a,b,o){
  if(a===b)return;
  const ex=mol.bonds.find(t=>(t.a===a.id&&t.b===b.id)||(t.a===b.id&&t.b===a.id));
  if(ex){if(ex.o!==o){clearStereoForAtom(a.id);clearStereoForAtom(b.id);clearExplicitHydrogen(a);clearExplicitHydrogen(b);}
    if(ex.o!==o&&o!==1){delete ex.dir;delete ex.dirFrom;clearDrawBondStyle(ex);}
    ex.o=o;
    return ex;
  }
  if(mol.bonds.length>=MAX_BONDS){canAddBonds();return null;}
  clearStereoForAtom(a.id);clearStereoForAtom(b.id);
  clearExplicitHydrogen(a);clearExplicitHydrogen(b);
  const t={id:mol.nid++,a:a.id,b:b.id,o};
  mol.bonds.push(t);
  return t;
}
function stableTetraRefs(centerId){
  const center=amap.get(centerId),neighbors=adj.get(centerId)||[];
  if(!center||center.el!=='C'||neighbors.some(e=>e.b.o!==1))return null;
  const bondSum=neighbors.reduce((sum,e)=>sum+e.b.o,0),hydrogens=Number.isInteger(center._h)?center._h:implicitH(center.el,center.q||0,bondSum);
  if(hydrogens<0||hydrogens>1||neighbors.length+hydrogens!==4)return null;
  const refs=neighbors.map(e=>e.n).sort((a,b)=>a-b);
  if(hydrogens)refs.push(null);
  return refs;
}
function recalculateDrawBondStereo(bond,centerId){
  const center=amap.get(centerId),otherId=bond.a===centerId?bond.b:bond.a,refs=stableTetraRefs(centerId);
  if(!center||!refs||!refs.includes(otherId)){if(center)center.stereo=null;return false;}
  const coords=refs.map(ref=>{if(ref===null)return null;const atom=amap.get(ref);return atom?[atom.x-center.x,-(atom.y-center.y),0]:null;});
  if(coords.some((point,i)=>point===null&&refs[i]!==null)){center.stereo=null;return false;}
  const selected=refs.indexOf(otherId),depth=bond.stereoStyle==='solid'?1:-1;
  coords[selected][2]=depth;
  const hydrogen=refs.indexOf(null);
  if(hydrogen>=0){
    const sum=[0,0];let avg=0,count=0;
    for(const point of coords)if(point){const d=Math.hypot(point[0],point[1])||1;sum[0]+=point[0]/d;sum[1]+=point[1]/d;avg+=d;count++;}
    const length=Math.hypot(sum[0],sum[1]),radius=avg/(count||1)||BL;
    if(length>1e-6)coords[hydrogen]=[-sum[0]/length*radius,-sum[1]/length*radius,-depth];
    else{const wedge=coords[selected],wedgeLength=Math.hypot(wedge[0],wedge[1])||1;coords[hydrogen]=[-wedge[1]/wedgeLength*radius,wedge[0]/wedgeLength*radius,-depth];}
  }
  const u=sub3(coords[0],coords[3]),v=sub3(coords[1],coords[3]),w=sub3(coords[2],coords[3]),volume=dot3(u,cross3(v,w));
  center.stereo=Number.isFinite(volume)&&Math.abs(volume)>1e-7?{parity:volume>0?1:-1,refs}:null;
  return !!center.stereo;
}
function setDrawBondStyle(bond,style,centerId){
  if(!bond||bond.o!==1){toast('Cunhas e traços só podem ser aplicados a ligações simples.');return false;}
  const center=amap.get(centerId);
  if(!center||![bond.a,bond.b].includes(centerId))return false;
  const previousFrom=bond.stereoFrom,storedStyle=style==='wedge'?'solid':'hashed';
  bond.stereoStyle=storedStyle;bond.stereoFrom=centerId;
  if(previousFrom&&previousFrom!==centerId){const oldCenter=amap.get(previousFrom);if(oldCenter)oldCenter.stereo=null;}
  delete bond.dir;delete bond.dirFrom;
  for(const otherBond of mol.bonds)if(otherBond!==bond&&otherBond.stereoFrom===centerId){delete otherBond.stereoStyle;delete otherBond.stereoFrom;}
  recalculateDrawBondStereo(bond,centerId);
  return true;
}
function refreshManualStereoWedges(){
  const manual=mol.bonds.filter(b=>b.stereoStyle&&Number.isInteger(b.stereoFrom)).sort((a,b)=>a.id-b.id);
  for(const bond of manual)if(bond.stereoStyle&&Number.isInteger(bond.stereoFrom))setDrawBondStyle(bond,bond.stereoStyle==='solid'?'wedge':'hash',bond.stereoFrom);
}
function addDrawBond(a,b,o=bondOrder){
  const bond=addBond(a,b,o);
  if(bond&&bondStyle!=='normal'&&o===1)setDrawBondStyle(bond,bondStyle,a.id);
  return bond;
}
function removeAtom(id){for(const b of mol.bonds)if(b.a===id||b.b===id)clearExplicitHydrogen(amap.get(b.a===id?b.b:b.a));
  mol.bonds=mol.bonds.filter(b=>b.a!==id&&b.b!==id);
  for(const a of mol.atoms)if(a.stereo&&(a.id===id||a.stereo.refs.includes(id)))a.stereo=null;
  for(const b of mol.bonds)if(b.stereoFrom===id)clearDrawBondStyle(b);
  mol.atoms=mol.atoms.filter(a=>a.id!==id);
}
function removeBond(b){clearStereoForAtom(b.a);clearStereoForAtom(b.b);clearDrawBondStyle(b);clearExplicitHydrogen(amap.get(b.a));clearExplicitHydrogen(amap.get(b.b));mol.bonds=mol.bonds.filter(t=>t!==b);
}
const ser=()=>JSON.stringify(mol,(k,v)=>k[0]==='_'?undefined:v);
const undoS=[],redoS=[];
function pushUndo(){undoS.push(ser());
  if(undoS.length>100)undoS.shift();
  redoS.length=0;
}
function undo(){if(!undoS.length)return;
  drag=null;
  redoS.push(ser());
  mol=JSON.parse(undoS.pop());
  changed();
}
function redo(){if(!redoS.length)return;
  drag=null;
  undoS.push(ser());
  mol=JSON.parse(redoS.pop());
  changed();
}

const INORGANIC_FORMULA_EN={H:2.20,B:2.04,C:2.55,N:3.04,O:3.44,F:3.98,Si:1.90,P:2.19,S:2.58,Cl:3.16,Br:2.96,I:2.66,Se:2.55,Li:.98,Na:.93,K:.82,Mg:1.31,Ca:1,Fe:1.83,Zn:1.65,Cu:1.90};
const HYDRIDE_CENTERS=new Set(['B','C','N','Si','P']);
function hasOrganicCarbon(){
  const carbons=mol.atoms.filter(a=>a.el==='C');
  if(!carbons.length)return false;
  const carbonIds=new Set(carbons.map(a=>a.id));
  if(mol.bonds.some(b=>carbonIds.has(b.a)&&carbonIds.has(b.b)))return true;
  const cyanideOnly=carbons.every(a=>{
    const heavy=(adj.get(a.id)||[]).filter(e=>amap.get(e.n)?.el!=='H');
    return heavy.length===1&&amap.get(heavy[0].n)?.el==='N'&&heavy[0].b.o>=2.8;
  });
  if(cyanideOnly)return false;
  return carbons.some(a=>{
    if((a._h||0)>0)return true;
    return(adj.get(a.id)||[]).some(e=>{
      const other=amap.get(e.n);if(!other||other.el==='H'||other.el==='O'||EL[other.el]?.metal)return false;
      if(other.el==='N'&&e.b.o>=2.8)return false;
      return true;
    });
  });
}
function formulaParts(counts){
  const elements=Object.keys(counts),alpha=(a,b)=>a.localeCompare(b),byEN=(a,b)=>(INORGANIC_FORMULA_EN[a]??3)-(INORGANIC_FORMULA_EN[b]??3)||alpha(a,b);
  const fromOrder=order=>order.filter(el=>(counts[el]||0)>0).map(el=>[el,counts[el]]);
  if(hasOrganicCarbon()){
    const order=counts.C?['C'].concat(counts.H?['H']:[],elements.filter(el=>el!=='C'&&el!=='H').sort(alpha)):elements.sort(alpha);
    return fromOrder(order);
  }
  const cationAtoms=mol.atoms.filter(a=>EL[a.el]?.metal||(a.el!=='H'&&(a.q||0)>0&&!(adj.get(a.id)||[]).some(e=>amap.get(e.n)?.el!=='H'))),cationCounts={};
  for(const atom of cationAtoms)cationCounts[atom.el]=(cationCounts[atom.el]||0)+1;
  const cationHydrogens=cationAtoms.reduce((sum,atom)=>sum+(atom._h||0)+(adj.get(atom.id)||[]).filter(e=>amap.get(e.n)?.el==='H').length,0);
  const metals=elements.filter(el=>EL[el]?.metal).sort(alpha),positive=elements.filter(el=>!EL[el]?.metal&&el!=='H'&&cationCounts[el]).sort(alpha);
  const prefix=[...metals,...positive].map(el=>[el,cationCounts[el]||0]);
  const remaining={...counts};
  for(const[el,n]of prefix)remaining[el]=Math.max(0,(remaining[el]||0)-n);
  const central=mol.atoms.filter(a=>a.el!=='H'&&a.el!=='O'&&!EL[a.el]?.metal);
  let acidH=0;
  if(central.length)for(const oxygen of mol.atoms)if(oxygen.el==='O'&&(adj.get(oxygen.id)||[]).some(e=>{const other=amap.get(e.n);return other&&other.el!=='H'&&other.el!=='O'&&!EL[other.el]?.metal;})){
    acidH+=(oxygen._h||0)+(adj.get(oxygen.id)||[]).filter(e=>amap.get(e.n)?.el==='H').length;
  }
  if(acidH>0){
    const centers=Object.keys(remaining).filter(el=>el!=='H'&&el!=='O'&&(remaining[el]||0)>0).sort(byEN),parts=prefix.slice();
    const attachedCationH=Math.min(cationHydrogens,remaining.H||0),availableH=Math.max(0,(remaining.H||0)-attachedCationH);
    if(attachedCationH)parts.push(['H',attachedCationH]);
    parts.push(['H',Math.min(acidH,availableH)]);
    for(const el of centers)parts.push([el,remaining[el]]);
    const otherH=Math.max(0,availableH-acidH);
    if(otherH)parts.push(['H',otherH]);
    if(remaining.O)parts.push(['O',remaining.O]);
    return parts.filter(([,count])=>count>0);
  }
  if(prefix.length){
    const parts=prefix.slice(),h=Math.min(cationHydrogens,remaining.H||0),positiveO=positive.some(el=>el==='O');
    if(h&&positiveO)parts.unshift(['H',h]);
    else if(h)parts.push(['H',h]);
    remaining.H=Math.max(0,(remaining.H||0)-h);
    const rest=Object.keys(remaining).filter(el=>(remaining[el]||0)>0);
    const hydroxide=rest.length===2&&rest.includes('H')&&rest.includes('O')&&mol.atoms.some(a=>a.el==='O'&&((a.q||0)<0||metals.length>0)&&((a._h||0)>0||(adj.get(a.id)||[]).some(e=>amap.get(e.n)?.el==='H')));
    for(const el of hydroxide?['O','H']:rest.sort(byEN))if((remaining[el]||0)>0)parts.push([el,remaining[el]]);
    return parts.filter(([,count])=>count>0);
  }
  const nonHydrogen=elements.filter(el=>el!=='H');
  if(elements.length===2&&counts.H&&nonHydrogen.length===1&&HYDRIDE_CENTERS.has(nonHydrogen[0]))return fromOrder([nonHydrogen[0],'H']);
  return fromOrder(elements.slice().sort(byEN));
}
function stats(){
  const cnt={};
  let mw=0,q=0;
  for(const a of mol.atoms){cnt[a.el]=(cnt[a.el]||0)+1;
    mw+=(EL[a.el]||{m:0}).m;
    q+=a.q;
    if(a._h){cnt.H=(cnt.H||0)+a._h;
      mw+=a._h*EL.H.m;
    }}
  const f=formulaParts(cnt).map(([el,n])=>escapeMarkup(el)+(n>1?'<sub>'+n+'</sub>':'')).join('')+(q?'<sup>'+(Math.abs(q)>1?Math.abs(q):'')+(q>0?'+':'−')+'</sup>':'');
  return{f,mw};
}
/* Chemical identity for metadata and name caching; coordinates and wedge depiction are excluded. */
function moleculeGraphSignature(){return graphSignature(mol);}
function updateInfo2D(){
  if(!mol.atoms.length){$('#info2d').innerHTML='Editor vazio';
    return;
  }
  const s=stats(),bad=mol.atoms.filter(a=>a._valenceWarning).length;
  const signature=moleculeGraphSignature(),metadata=moleculeMetadata&&moleculeMetadata.signature===signature?moleculeMetadata:null;
  let iupac='';
  try{iupac=currentIUPACName(signature)||'';}catch(_){iupac='';}
  const commonName=metadata&&metadata.name?metadata.name:'';
  const nameParts=commonName&&iupac&&norm(commonName)!==norm(iupac)?[commonName,iupac]:[iupac||commonName].filter(Boolean);
  const names=nameParts.length?'<br><span>'+nameParts.map(escapeMarkup).join(' · ')+'</span>':'';
  $('#info2d').innerHTML='<b>'+s.f+'</b> · '+s.mw.toLocaleString('pt-BR',{minimumFractionDigits:2,maximumFractionDigits:2})+' g/mol'+names+(bad?' · <span style="color:#b42318">⚠ '+bad+' valência(s) fora do modelo automático</span>':'');
}
let geomRevision=0,geometryTaskStatus='idle',layoutTaskStatus='idle',layoutTaskId=0;
function changed({reindexStructure=true,refreshInfo=true}={}){
  hover=null;
  if(V.vibrating)stopVibrations(true);
  clearTimeout(t3);
  t3=0;
  clearTimeout(tRelax3D);
  tRelax3D=0;
  layoutTaskId++;
  layoutTaskStatus='idle';
  cancelActiveCalculation('A estrutura foi alterada.');
  if(V.relaxing)setRelaxing(false);
  latest3DRun++;
  geometryTaskStatus='idle';
  geomRevision++;
  if(reindexStructure)reindex();
  else updateRingCenters();
  refreshManualStereoWedges();
  if(!amap.has(keyboardAtomId))keyboardAtomId=mol.atoms[0]?.id??null;
  if(!amap.has(keyboardBondStartId))keyboardBondStartId=null;
  draw2D();
  if(refreshInfo)updateInfo2D();
  schedule3D();
}

/* ================= SMILES ================= */
/* Módulo interno: entrada única para a geração geométrica 3D. */
const Geometry3D=Object.freeze({
  build:(model,relax=false,seed=null,handlers={})=>runLocalCalculation('geometry',{
    model,relax,seed,randomSeed:moleculeSeed(model.atoms,model.bonds,true)
  },handlers)
});

/* ================= Canvas 2D (editor) ================= */
const c2=$('#c2d'),ctx=c2.getContext('2d',{alpha:false}),S2={w:0,h:0,dpr:1};
let keyboardAtomId=null,keyboardBondStartId=null,keyboardNavigationActive=false,draw2DFrame=0;
document.addEventListener('pointerdown',()=>{keyboardNavigationActive=false;},true);
document.addEventListener('keydown',()=>{keyboardNavigationActive=true;},true);
const view={s:1,x:0,y:0,r:0};
let viewFitPending=false;
const toS=(x,y)=>{
  const sx=x*view.s+view.x,sy=y*view.s+view.y,cx=S2.w/2,cy=S2.h/2,c=Math.cos(view.r),s=Math.sin(view.r),dx=sx-cx,dy=sy-cy;
  return[cx+dx*c-dy*s,cy+dx*s+dy*c];
};
const toM=(sx,sy)=>{
  if(!Number.isFinite(view.s)||view.s<=0)return[0,0];
  const cx=S2.w/2,cy=S2.h/2,c=Math.cos(view.r),s=Math.sin(view.r),dx=sx-cx,dy=sy-cy;
  return[(cx+dx*c+dy*s-view.x)/view.s,(cy-dx*s+dy*c-view.y)/view.s];
};
function normalizedWheelDelta(event){return event.deltaY*(event.deltaMode===1?33:event.deltaMode===2?100:1);}
function transformViewBetween(prevX,prevY,nextX,nextY,factor){
  const[mx,my]=toM(prevX,prevY),nextScale=Math.max(.2,Math.min(5,view.s*factor));
  const cx=S2.w/2,cy=S2.h/2,c=Math.cos(view.r),s=Math.sin(view.r),dx=nextX-cx,dy=nextY-cy;
  view.x=cx+dx*c+dy*s-mx*nextScale;
  view.y=cy-dx*s+dy*c-my*nextScale;
  view.s=nextScale;
}
let tool='draw',curEl='C',bondOrder=1,bondStyle='normal',ringSel={n:6,arom:true},hover=null,drag=null;
const touchPointers=new Map();
let pinchGesture=null;

function fitView(force=false){
  const rect=c2.parentElement.getBoundingClientRect();
  if(S2.w<=0||S2.h<=0||(!force&&(rect.width<=0||rect.height<=0))){viewFitPending=true;return;}
  viewFitPending=false;
  if(!mol.atoms.length){view.s=1;
    view.x=S2.w/2;
    view.y=S2.h/2;
    return;
  }
  let x0=1e9,y0=1e9,x1=-1e9,y1=-1e9;
  for(const a of mol.atoms){x0=Math.min(x0,a.x);
    x1=Math.max(x1,a.x);
    y0=Math.min(y0,a.y);
    y1=Math.max(y1,a.y);
  }
  const rawW=x1-x0+BL*2.2,rawH=y1-y0+BL*2.2,cos=Math.abs(Math.cos(view.r)),sin=Math.abs(Math.sin(view.r));
  const w=cos*rawW+sin*rawH,h=sin*rawW+cos*rawH;
  view.s=Math.min(S2.w/w,S2.h/h,1.5);
  view.x=S2.w/2-(x0+x1)/2*view.s;
  view.y=S2.h/2-(y0+y1)/2*view.s;
}
const hasLabel=a=>!(a.el==='C'&&a.q===0&&adj.get(a.id).length>0);
const labelFontSize=()=>Math.max(11,Math.min(26,17*view.s));
const bondLineWidth=()=>Math.max(1.5,2*view.s);
function labelLayout(a,x,y,fs){
  const mainFont='600 '+fs+'px system-ui,sans-serif',subFont='600 '+(fs*.7)+'px system-ui,sans-serif';
  const color=labelColor(a.el),runs=[];
  ctx.save();
  try{
    ctx.font=mainFont;
    const elementWidth=ctx.measureText(a.el).width,left=x-elementWidth/2;
    let right=x+elementWidth/2;
    runs.push({text:a.el,x,y,size:fs,align:'center',color});
    if(a._h>0){
      let direction=0;
      for(const edge of adj.get(a.id)||[])direction+=amap.get(edge.n).x-a.x;
      const hydrogenOnLeft=direction>0,count=a._h>1?String(a._h):'';
      ctx.font=mainFont;
      const hydrogenWidth=ctx.measureText('H').width;
      ctx.font=subFont;
      const countWidth=count?ctx.measureText(count).width:0;
      if(!hydrogenOnLeft){
        runs.push({text:'H',x:right,y,size:fs,align:'left',color});
        if(count)runs.push({text:count,x:right+hydrogenWidth,y:y+fs*.28,size:fs*.7,align:'left',color});
        right+=hydrogenWidth+countWidth;
      }else{
        if(count)runs.push({text:count,x:left,y:y+fs*.28,size:fs*.7,align:'right',color});
        runs.push({text:'H',x:left-countWidth,y,size:fs,align:'right',color});
      }
    }
    if(a.q!==0){
      const charge=(Math.abs(a.q)>1?Math.abs(a.q):'')+(a.q>0?'+':'−');
      runs.push({text:charge,x:right+1,y:y-fs*.4,size:fs*.7,align:'left',color});
    }
  }finally{
    ctx.restore();
  }
  return runs;
}
function drawLabel(a,x,y,fs){
  for(const run of labelLayout(a,x,y,fs)){
    ctx.font='600 '+run.size+'px system-ui,sans-serif';
    ctx.textAlign=run.align;
    ctx.textBaseline='middle';
    ctx.fillStyle=run.color;
    ctx.fillText(run.text,run.x,run.y);
  }
}
function stereoWedgeMap(){
  const out=new Map(),reserved=new Set(),manualCenters=new Set();
  for(const b of mol.bonds)if(b.stereoStyle&&Number.isInteger(b.stereoFrom)&&[b.a,b.b].includes(b.stereoFrom)){
    out.set(b.id,{center:b.stereoFrom,style:b.stereoStyle});reserved.add(b.id);manualCenters.add(b.stereoFrom);
  }
  for(const a of mol.atoms){if(!a.stereo||manualCenters.has(a.id))continue;
    const refs=a.stereo.refs,explicit=refs.filter(id=>id!==null),actual=(adj.get(a.id)||[]).map(e=>e.n).sort((x,y)=>x-y),expected=explicit.slice().sort((x,y)=>x-y);
    if(actual.length!==expected.length||actual.some((id,i)=>id!==expected[i]))continue;
    const candidates=mol.bonds.filter(b=>b.o===1&&(b.a===a.id||b.b===a.id)&&explicit.includes(b.a===a.id?b.b:b.a))
      .sort((x,y)=>(x._c?1:0)-(y._c?1:0)||x.id-y.id);
    for(const b of candidates){if(reserved.has(b.id))continue;
      const end=b.a===a.id?b.b:b.a,neighbors=refs.map(id=>{
        if(id===null)return null;
        const atom=amap.get(id);
        return atom?[atom.x-a.x,-(atom.y-a.y),0]:null;
      });
      if(neighbors.some((p,i)=>p===null&&refs[i]!==null))continue;
      const sums=[0,0];let avg=0,count=0;
      for(const p of neighbors)if(p){const d=Math.hypot(p[0],p[1])||1;sums[0]+=p[0]/d;sums[1]+=p[1]/d;avg+=d;count++;}
      if(refs.includes(null)){const h=[-sums[0],-sums[1]],l=Math.hypot(h[0],h[1]);
        if(l>1e-6){const r=avg/(count||1);neighbors[refs.indexOf(null)]=[h[0]/l*r,h[1]/l*r,0];}
        else neighbors[refs.indexOf(null)]=[0,0,0];
      }
      const k=refs.indexOf(end);if(k<0)continue;
      neighbors[k][2]=1;
      if(refs.includes(null))neighbors[refs.indexOf(null)][2]=-1;
      const u=sub3(neighbors[0],neighbors[3]),v=sub3(neighbors[1],neighbors[3]),w=sub3(neighbors[2],neighbors[3]),volume=dot3(u,cross3(v,w));
      if(Math.abs(volume)<1e-7)continue;
      out.set(b.id,{center:a.id,style:volume*a.stereo.parity>0?'solid':'hashed'});
      reserved.add(b.id);
      break;
    }
  }
  return out;
}
function bondGeometry(b,fs,wedge=null){
  const A=amap.get(b.a),B=amap.get(b.b);
  if(!A||!B)return[];
  let[x1,y1]=toS(A.x,A.y),[x2,y2]=toS(B.x,B.y);
  const len=Math.hypot(x2-x1,y2-y1);
  if(len<1)return[];
  const ux=(x2-x1)/len,uy=(y2-y1)/len,nx=-uy,ny=ux,rr=fs*.7;
  if(len>2*rr+4){
    if(hasLabel(A)){x1+=ux*rr;y1+=uy*rr;}
    if(hasLabel(B)){x2-=ux*rr;y2-=uy*rr;}
  }
  const lineWidth=bondLineWidth(),gap=Math.max(4,BL*.13*view.s),primitives=[];
  const line=(x1,y1,x2,y2,width=lineWidth)=>primitives.push({type:'line',x1,y1,x2,y2,width});
  const fill=points=>primitives.push({type:'fill',points});
  if(wedge){
    const forward=b.a===wedge.center,sx=forward?x1:x2,sy=forward?y1:y2,ex=forward?x2:x1,ey=forward?y2:y1,dx=ex-sx,dy=ey-sy,l=Math.hypot(dx,dy)||1,wx=-dy/l,wy=dx/l,width=Math.max(5,fs*.34);
    if(wedge.style==='solid'){
      fill([[sx+wx,sy+wy],[ex+wx*width/2,ey+wy*width/2],[ex-wx*width/2,ey-wy*width/2]]);
    }else{
      for(let j=1;j<=7;j++){
        const t=j/8,cx=sx+dx*t,cy=sy+dy*t,w=width*t;
        line(cx-wx*w/2,cy-wy*w/2,cx+wx*w/2,cy+wy*w/2,Math.max(1,fs*.065));
      }
    }
  }else if(b.o===1)line(x1,y1,x2,y2);
  else if(b.o===3){
    line(x1,y1,x2,y2);
    line(x1+nx*gap,y1+ny*gap,x2+nx*gap,y2+ny*gap);
    line(x1-nx*gap,y1-ny*gap,x2-nx*gap,y2-ny*gap);
  }else if(b._c){
    line(x1,y1,x2,y2);
    const[cx,cy]=toS(b._c[0],b._c[1]),sg=((cx-(x1+x2)/2)*nx+(cy-(y1+y2)/2)*ny)>=0?1:-1,sh=.14,dx=x2-x1,dy=y2-y1;
    line(x1+dx*sh+nx*gap*sg,y1+dy*sh+ny*gap*sg,x2-dx*sh+nx*gap*sg,y2-dy*sh+ny*gap*sg);
  }else{
    line(x1+nx*gap/2,y1+ny*gap/2,x2+nx*gap/2,y2+ny*gap/2);
    line(x1-nx*gap/2,y1-ny*gap/2,x2-nx*gap/2,y2-ny*gap/2);
  }
  return primitives;
}
function drawBond(b,fs,wedge=null){
  const primitives=bondGeometry(b,fs,wedge);
  if(!primitives.length)return;
  ctx.save();
  ctx.strokeStyle='#222';
  ctx.fillStyle='#222';
  for(const primitive of primitives){
    if(primitive.type==='fill'){
      ctx.beginPath();
      ctx.moveTo(primitive.points[0][0],primitive.points[0][1]);
      for(let i=1;i<primitive.points.length;i++)ctx.lineTo(primitive.points[i][0],primitive.points[i][1]);
      ctx.closePath();
      ctx.fill();
    }else{
      ctx.lineWidth=primitive.width;
      ctx.beginPath();
      ctx.moveTo(primitive.x1,primitive.y1);
      ctx.lineTo(primitive.x2,primitive.y2);
      ctx.stroke();
    }
  }
  ctx.restore();
}
function draw2D(){
  if(draw2DFrame){cancelAnimationFrame(draw2DFrame);draw2DFrame=0;}
  draw2DNow();
}
function queueDraw2D(){if(draw2DFrame)return;
  draw2DFrame=requestAnimationFrame(()=>{draw2DFrame=0;draw2DNow();});
}
function draw2DNow(){
  const W=S2.w,H=S2.h;
  if(!W)return;
  ctx.setTransform(S2.dpr,0,0,S2.dpr,0,0);
  ctx.fillStyle='#fff';
  ctx.fillRect(0,0,W,H);
  if(!mol.atoms.length&&!drag){ctx.fillStyle='#aab';
    ctx.font='15px system-ui';
    ctx.textAlign='center';
    ctx.textBaseline='middle';
    ctx.fillText('Clique para desenhar ou busque uma molécula acima',W/2,H/2);
  }
  const fs=labelFontSize();
  ctx.lineCap='round';
  ctx.lineWidth=bondLineWidth();
  ctx.strokeStyle='#222';
  if(hover&&hover.b){ctx.save();
    ctx.strokeStyle='rgba(43,108,176,.35)';
    ctx.lineWidth=10*Math.max(.8,view.s);
    const A=amap.get(hover.b.a),B=amap.get(hover.b.b),[a1,a2]=toS(A.x,A.y),[b1,b2]=toS(B.x,B.y);
    ctx.beginPath();
    ctx.moveTo(a1,a2);
    ctx.lineTo(b1,b2);
    ctx.stroke();
    ctx.restore();
    ctx.strokeStyle='#222';
  }
  const stereoWedges=stereoWedgeMap();
  for(const b of mol.bonds)drawBond(b,fs,stereoWedges.get(b.id));
  for(const a of mol.atoms){
    const[x,y]=toS(a.x,a.y);
    if(hover&&hover.a===a){ctx.fillStyle='rgba(43,108,176,.28)';
      ctx.beginPath();
      ctx.arc(x,y,Math.max(12,fs*.8),0,2*PI);
      ctx.fill();
    }
    if(document.activeElement===c2&&a.id===keyboardAtomId){
      ctx.save();
      ctx.beginPath();
      ctx.arc(x,y,Math.max(15,fs*.95),0,2*PI);
      ctx.strokeStyle=a.id===keyboardBondStartId?'#b45309':'#247c68';
      ctx.lineWidth=2.5;
      ctx.setLineDash(a.id===keyboardBondStartId?[4,3]:[]);
      ctx.stroke();
      ctx.restore();
    }
    if(hasLabel(a))drawLabel(a,x,y,fs);
    if(a._valenceWarning){const r=Math.max(6,fs*.28),wx=x-fs*.95,wy=y-fs*.72;
      ctx.save();
      ctx.fillStyle='#b42318';
      ctx.beginPath();
      ctx.arc(wx,wy,r,0,2*PI);
      ctx.fill();
      ctx.fillStyle='#fff';
      ctx.font='bold '+Math.max(10,fs*.62)+'px system-ui';
      ctx.textAlign='center';
      ctx.textBaseline='middle';
      ctx.fillText('!',wx,wy+.5);
      ctx.restore();
    }
  }
  if(drag&&drag.type==='tool'&&drag.moved&&(tool==='draw'||tool==='atom')){
    const st=drag.ha||null;
    let sx,sy;
    if(st)[sx,sy]=toS(st.x,st.y);
    else[sx,sy]=[drag.sx,drag.sy];
    const[mx,my]=toM(drag.cur[0],drag.cur[1]),sm=st?[st.x,st.y]:toM(drag.sx,drag.sy);
    const tgt=hitAtom(drag.cur[0],drag.cur[1]);
    let ex,ey;
    if(tgt&&tgt!==st)[ex,ey]=toS(tgt.x,tgt.y);
    else{const p=snapEnd(sm,mx,my);
      [ex,ey]=toS(p[0],p[1]);
    }
    ctx.save();
    ctx.setLineDash([5,4]);
    ctx.strokeStyle='#2b6cb0';
    ctx.beginPath();
    ctx.moveTo(sx,sy);
    ctx.lineTo(ex,ey);
    ctx.stroke();
    ctx.restore();
  }
}
function hitAtom(sx,sy){
  let best=null,bd=14;
  for(const a of mol.atoms){const[x,y]=toS(a.x,a.y),d=Math.hypot(x-sx,y-sy);
    if(d<bd){bd=d;
      best=a;
    }}
  return best;
}
function hitBond(sx,sy){
  let best=null,bd=8;
  for(const b of mol.bonds){
    const A=amap.get(b.a),B=amap.get(b.b);
    if(!A||!B)continue;
    const[x1,y1]=toS(A.x,A.y),[x2,y2]=toS(B.x,B.y),dx=x2-x1,dy=y2-y1,l2=dx*dx+dy*dy||1;
    let t=((sx-x1)*dx+(sy-y1)*dy)/l2;
    t=Math.max(0,Math.min(1,t));
    const d=Math.hypot(sx-(x1+t*dx),sy-(y1+t*dy));
    if(d<bd){bd=d;
      best=b;
    }
  }
  return best;
}
function announceKeyboardSelection(message=null){
  const status=$('#keyboardStatus2d'),atom=amap.get(keyboardAtomId);
  if(message){status.textContent=message;return;}
  if(!atom){status.textContent=mol.atoms.length?'Nenhum átomo selecionado.':'Editor vazio. Pressione Enter para adicionar um átomo no centro.';return;}
  const degree=(adj.get(atom.id)||[]).length;
  status.textContent='Átomo '+atom.el+' selecionado, '+degree+' ligação(ões).'+(keyboardBondStartId===atom.id?' Ponto inicial da nova ligação.':'');
}
function selectKeyboardNeighbor(dx,dy){
  if(!mol.atoms.length){announceKeyboardSelection('Editor vazio. Pressione Enter para adicionar um átomo no centro.');return;}
  const current=amap.get(keyboardAtomId);
  if(!current){keyboardAtomId=mol.atoms[0].id;announceKeyboardSelection();draw2D();return;}
  const[cx,cy]=toS(current.x,current.y);
  let best=null,bestScore=Infinity;
  for(const atom of mol.atoms){
    if(atom===current)continue;
    const[x,y]=toS(atom.x,atom.y),vx=x-cx,vy=y-cy,forward=vx*dx+vy*dy;
    if(forward<=0)continue;
    const distance=Math.hypot(vx,vy),lateral=Math.abs(vx*dy-vy*dx),score=distance+lateral*1.4;
    if(score<bestScore){best=atom;bestScore=score;}
  }
  if(!best){announceKeyboardSelection('Não há outro átomo nessa direção.');return;}
  keyboardAtomId=best.id;
  announceKeyboardSelection();
  draw2D();
}
function activateKeyboardTool(){
  const atom=amap.get(keyboardAtomId),[sx,sy]=atom?toS(atom.x,atom.y):[S2.w/2,S2.h/2],before=mol.atoms.length;
  onToolUp({ha:atom,hb:null,moved:false,sx,sy},sx,sy);
  if(mol.atoms.length>before)keyboardAtomId=mol.atoms[mol.atoms.length-1].id;
  else if(!amap.has(keyboardAtomId))keyboardAtomId=mol.atoms[0]?.id??null;
  announceKeyboardSelection();
  draw2D();
}
function startOrFinishKeyboardBond(){
  if(tool!=='draw'){activateKeyboardTool();return;}
  const atom=amap.get(keyboardAtomId);
  if(!atom){announceKeyboardSelection('Selecione um átomo antes de iniciar uma ligação.');return;}
  if(keyboardBondStartId===null){
    keyboardBondStartId=atom.id;
    announceKeyboardSelection('Início da ligação definido em '+atom.el+'. Use as setas para selecionar o destino e pressione Espaço novamente.');
    draw2D();
    return;
  }
  const start=amap.get(keyboardBondStartId);
  if(!start){keyboardBondStartId=null;announceKeyboardSelection('O átomo inicial não está mais disponível.');draw2D();return;}
  if(start.id===atom.id){announceKeyboardSelection('Escolha um átomo diferente como destino.');return;}
  pushUndo();
  addDrawBond(start,atom,bondOrder);
  keyboardBondStartId=null;
  changed();
  announceKeyboardSelection('Ligação criada entre '+start.el+' e '+atom.el+'.');
  draw2D();
}
c2.addEventListener('focus',()=>{
  if(keyboardNavigationActive&&!amap.has(keyboardAtomId))keyboardAtomId=mol.atoms[0]?.id??null;
  announceKeyboardSelection();
  draw2D();
});
c2.addEventListener('blur',()=>{keyboardBondStartId=null;draw2D();});
c2.addEventListener('keydown',event=>{
  if(event.altKey||event.ctrlKey||event.metaKey)return;
  const directions={ArrowLeft:[-1,0],ArrowRight:[1,0],ArrowUp:[0,-1],ArrowDown:[0,1]};
  if(directions[event.key]){event.preventDefault();hover=null;selectKeyboardNeighbor(...directions[event.key]);return;}
  if(event.key==='Home'||event.key==='End'){
    if(!mol.atoms.length)return;
    event.preventDefault();
    hover=null;keyboardAtomId=event.key==='Home'?mol.atoms[0].id:mol.atoms[mol.atoms.length-1].id;
    announceKeyboardSelection();draw2D();return;
  }
  if(event.key==='Enter'){event.preventDefault();activateKeyboardTool();return;}
  if(event.key===' '||event.key==='Spacebar'){event.preventDefault();startOrFinishKeyboardBond();return;}
  if(event.key==='Escape'){
    event.preventDefault();event.stopPropagation();
    if(keyboardBondStartId!==null){keyboardBondStartId=null;announceKeyboardSelection('Criação da ligação cancelada.');}
    else{keyboardAtomId=null;announceKeyboardSelection('Seleção limpa. Pressione Enter para adicionar um átomo com a ferramenta ativa.');}
    draw2D();return;
  }
  if((event.key==='Delete'||event.key==='Backspace')&&!hover&&amap.has(keyboardAtomId)){
    event.preventDefault();event.stopPropagation();
    pushUndo();removeAtom(keyboardAtomId);keyboardAtomId=null;keyboardBondStartId=null;changed();
    announceKeyboardSelection('Átomo apagado.');draw2D();
  }
});
function snapEnd(st,mx,my){
  const sx=Array.isArray(st)?st[0]:st.x,sy=Array.isArray(st)?st[1]:st.y;
  const a=Math.round(Math.atan2(my-sy,mx-sx)/(PI/6))*(PI/6);
  return[sx+BL*Math.cos(a),sy+BL*Math.sin(a)];
}
function freeAngle(a,forRing){
  const ns=adj.get(a.id).map(e=>({o:amap.get(e.n),b:e.b}));
  if(!ns.length)return forRing?-PI/2:-PI/6;
  const ang=ns.map(t=>Math.atan2(t.o.y-a.y,t.o.x-a.x));
  if(ns.length===1){
    if(forRing||ns[0].b.o===3)return ang[0]+PI;
    const cands=[ang[0]+2*PI/3,ang[0]-2*PI/3];
    let best=cands[0],bd=-1;
    for(const c of cands){const px=a.x+BL*Math.cos(c),py=a.y+BL*Math.sin(c);
      let md=1e9;
      for(const o of mol.atoms){if(o===a)continue;
        md=Math.min(md,Math.hypot(o.x-px,o.y-py));
      }
      if(md>bd){bd=md;
        best=c;
      }}
    return best;
  }
  const s=[...ang].sort((x,y)=>x-y);
  let bg=-1,bm=0;
  for(let i=0;i<s.length;i++){const nx=i+1<s.length?s[i+1]:s[0]+2*PI,g=nx-s[i];
    if(g>bg){bg=g;
      bm=s[i]+g/2;
    }}
  return bm;
}
function addSubstituent(a,el){
  if(!canAddAtoms()||!canAddBonds())return false;
  const ang=freeAngle(a,false),n=addAtom(el,a.x+BL*Math.cos(ang),a.y+BL*Math.sin(ang));
  addDrawBond(a,n,bondOrder);
  return true;
}
function cycleBond(b){const old=b.o;b.o=b.o===bondOrder?(b.o%3)+1:bondOrder;
  if(b.o!==old){clearExplicitHydrogen(amap.get(b.a));clearExplicitHydrogen(amap.get(b.b));}
  if(b.o!==old){clearStereoForAtom(b.a);clearStereoForAtom(b.b);}
  if(b.o!==1){clearDrawBondStyle(b);delete b.dir;delete b.dirFrom;}
}
function flippableRingBonds(b){
  const r=rings.find(r=>r.length===6&&r.includes(b.a)&&r.includes(b.b));
  if(!r)return null;
  const bs=r.map((id,k)=>bpair.get(pk(id,r[(k+1)%6])));
  if(bs.some(x=>!x)||!bs.every((x,k)=>(x.o===1||x.o===2)&&x.o!==bs[(k+1)%6].o))return null;
  if(!r.every(id=>adj.get(id).filter(e=>e.b.o===2).length===1))return null;
  return bs;
}
function flipRing(b){
  const bs=flippableRingBonds(b);
  if(!bs)return false;
  bs.forEach(x=>{clearStereoForAtom(x.a);clearStereoForAtom(x.b);clearExplicitHydrogen(amap.get(x.a));clearExplicitHydrogen(amap.get(x.b));x.o=3-x.o;if(x.o!==1){clearDrawBondStyle(x);delete x.dir;delete x.dirFrom;}});
  return true;
}
function makeRingPlan(d,mx,my){
  const{n,arom}=ringSel,st=2*PI/n,ord=(i,fl)=>{if(!arom)return 1;const order=i%2===0?2:1;return fl?3-order:order;};
  const vertices=[];let orders=[],sharedBond=null,flipBonds=null;
  if(d.hb){
    const A=amap.get(d.hb.a),B=amap.get(d.hb.b);if(!A||!B)return null;
    const l=Math.hypot(B.x-A.x,B.y-A.y)||BL,mxp=(A.x+B.x)/2,myp=(A.y+B.y)/2;
    let nx=-(B.y-A.y)/l,ny=(B.x-A.x)/l,side=0;
    for(const at of [A,B])for(const edge of adj.get(at.id)||[]){const other=amap.get(edge.n);if(!other||other===A||other===B)continue;side+=Math.sign((other.x-mxp)*nx+(other.y-myp)*ny);}
    if(side>0||(side===0&&(mx-mxp)*nx+(my-myp)*ny<0)){nx=-nx;ny=-ny;}
    const R=l/(2*Math.sin(PI/n)),ap=l/(2*Math.tan(PI/n)),cx=mxp+nx*ap,cy=myp+ny*ap;
    const tA=Math.atan2(A.y-cy,A.x-cx),tB=Math.atan2(B.y-cy,B.x-cx);
    let df=tB-(tA+st);df=Math.atan2(Math.sin(df),Math.cos(df));
    const dir=Math.abs(df)<.1?1:-1;
    sharedBond=d.hb;
    if(arom&&d.hb.o!==1&&d.hb.o!==2)return null;
    if(arom&&d.hb.o===1)flipBonds=flippableRingBonds(d.hb);
    const fl=arom&&(d.hb.o===2||!!flipBonds);
    vertices.push({atom:A},{atom:B});
    for(let k=2;k<n;k++){const t=tA+dir*k*st;vertices.push({x:cx+R*Math.cos(t),y:cy+R*Math.sin(t)});}
    orders=Array.from({length:n},(_,i)=>ord((i+n-1)%n,fl));
    orders[0]=flipBonds?3-d.hb.o:d.hb.o;
  }else if(d.ha){
    const a=d.ha,ang=freeAngle(a,true),R=BL/(2*Math.sin(PI/n)),cx=a.x+R*Math.cos(ang),cy=a.y+R*Math.sin(ang);
    const t0=Math.atan2(a.y-cy,a.x-cx),hasD=(adj.get(a.id)||[]).some(e=>e.b.o>=2);
    vertices.push({atom:a});
    for(let k=1;k<n;k++){const t=t0+k*st;vertices.push({x:cx+R*Math.cos(t),y:cy+R*Math.sin(t)});}
    orders=Array.from({length:n},(_,i)=>ord(i,hasD));
  }else{
    const R=BL/(2*Math.sin(PI/n));
    for(let k=0;k<n;k++){const t=-PI/2+k*st;vertices.push({x:mx+R*Math.cos(t),y:my+R*Math.sin(t)});}
    orders=Array.from({length:n},(_,i)=>ord(i,false));
  }
  const used=new Set(vertices.filter(v=>v.atom).map(v=>v.atom.id)),matches=[],snap=BL*.18;
  for(let i=0;i<vertices.length;i++)if(!vertices[i].atom)for(const atom of mol.atoms){
    if(atom.el!=='C'||used.has(atom.id))continue;
    const distance=Math.hypot(atom.x-vertices[i].x,atom.y-vertices[i].y);
    if(distance<=snap)matches.push({i,atom,distance});
  }
  matches.sort((a,b)=>a.distance-b.distance||a.i-b.i||a.atom.id-b.atom.id);
  for(const match of matches)if(!vertices[match.i].atom&&!used.has(match.atom.id)){vertices[match.i].atom=match.atom;used.add(match.atom.id);}
  const edges=[],newIds=vertices.map(v=>v.atom?v.atom.id:null),existingBonds=new Map(mol.bonds.map(b=>[pk(b.a,b.b),b])),flipSet=new Set(flipBonds||[]);
  for(let i=0;i<n;i++){
    const j=(i+1)%n,aId=newIds[i],bId=newIds[j],existing=aId!==null&&bId!==null?existingBonds.get(pk(aId,bId))||null:null;
    const postFlip=existing&&flipSet.has(existing)?3-existing.o:existing?.o;
    if(existing&&postFlip!==orders[i])return null;
    edges.push({a:i,b:j,o:orders[i],existing});
  }
  const newAtoms=vertices.filter(v=>!v.atom).length,newBonds=edges.filter(e=>!e.existing).length;
  return{vertices,edges,sharedBond,flipBonds,newAtoms,newBonds};
}
function addRing(plan){
  if(plan.flipBonds&&!flipRing(plan.sharedBond))return false;
  const vertices=plan.vertices.map(v=>v.atom||addAtom('C',v.x,v.y));
  if(vertices.some(v=>!v))return false;
  for(const edge of plan.edges){
    const a=vertices[edge.a],b=vertices[edge.b],existing=edge.existing;
    if(existing){if(existing.o!==edge.o)return false;continue;}
    if(!addBond(a,b,edge.o))return false;
  }
  return true;
}
function onToolUp(d,sx,sy){
  const[mx,my]=toM(sx,sy);
  if(tool==='erase'){
    if(d.ha){pushUndo();
      removeAtom(d.ha.id);
      changed();
    }else if(d.hb){pushUndo();
      removeBond(d.hb);
      changed();
    }return;
  }
  if(tool==='charge+'||tool==='charge-'){if(d.ha){pushUndo();
      clearExplicitHydrogen(d.ha);
      d.ha.q+=tool==='charge+'?1:-1;
      d.ha.qManual=true;
      d.ha.qAuto=false;
      changed();
    }return;
  }
  if(tool==='ring'){if(d.moved)return;
    const plan=makeRingPlan(d,mx,my);
    if(!plan){toast('Não foi possível encaixar o anel porque as ligações coincidentes têm ordens incompatíveis.');return;}
    if(!plan.newAtoms&&!plan.newBonds)return;
    if(!canAddAtoms(plan.newAtoms)||!canAddBonds(plan.newBonds))return;
    pushUndo();
    if(!addRing(plan))return;
    changed();
    return;
  }
  if(tool==='draw'||tool==='atom'){
    const el=tool==='atom'?curEl:'C';
    if(!d.moved){
      if(d.ha){if(tool==='draw'&&(!canAddAtoms()||!canAddBonds()))return;
        pushUndo();
        if(tool==='atom'){if(d.ha.el!==el){delete d.ha.hExplicit;
            d.ha.stereo=null;
          }
          d.ha.el=el;
          if(d.ha.qAuto){d.ha.q=0;
            d.ha.qAuto=false;
          }}else addSubstituent(d.ha,'C');
      }
      else if(d.hb){if(tool==='draw'){
          if(bondStyle!=='normal'){
            if(d.hb.o!==1){toast('Cunhas e traços só podem ser aplicados a ligações simples.');return;}
            pushUndo();
            const storedStyle=bondStyle==='wedge'?'solid':'hashed',centerId=d.hb.stereoStyle===storedStyle&&d.hb.stereoFrom?(d.hb.stereoFrom===d.hb.a?d.hb.b:d.hb.a):d.hb.a;
            setDrawBondStyle(d.hb,bondStyle,centerId);
          }else{pushUndo();if(d.hb.stereoStyle&&bondOrder===1)clearDrawBondStyle(d.hb);else cycleBond(d.hb);}
        }else return;
      }
      else{if(!canAddAtoms())return;
        pushUndo();
        addAtom(el,mx,my);
      }
      changed();
      return;
    }
    const endBefore=hitAtom(sx,sy),newAtoms=(d.ha?0:1)+(!endBefore||endBefore===d.ha?1:0);
    const needsBond=!endBefore||endBefore===d.ha||!d.ha||!bpair.has(pk(d.ha.id,endBefore.id));
    if(!canAddAtoms(newAtoms)||(needsBond&&!canAddBonds()))return;
    pushUndo();
    let start=d.ha;
    if(!start){const[x0,y0]=toM(d.sx,d.sy);
      start=addAtom(el,x0,y0);
    }
    const end=hitAtom(sx,sy);
    if(end&&end!==start)addDrawBond(start,end,bondOrder);
    else{const p=snapEnd(start,mx,my),n=addAtom(el,p[0],p[1]);
      addDrawBond(start,n,bondOrder);
    }
    changed();
  }
}
function updateChainDrag(d,sx,sy){
  const[mx,my]=toM(sx,sy),dx=mx-d.chainStartX,dy=my-d.chainStartY,distance=Math.hypot(dx,dy);
  const advance=BL*Math.cos(Math.PI/6),requested=Math.floor(distance/advance);
  const target=Math.min(requested,d.maxNew);
  if(requested>d.maxNew&&!d.limitNotified){toast('A estrutura está limitada a '+MAX_LAYOUT_ATOMS+' átomos e '+MAX_BONDS+' ligações.');d.limitNotified=true;}
  if(target>d.chainAtoms.length&&!d.pushed)rememberGestureUndo(d);
  let topologyChanged=false;
  while(d.chainAtoms.length<target){
    const previous=d.chainAtoms.length?d.chainAtoms[d.chainAtoms.length-1]:d.anchor;
    const atom=addAtom('C',previous.x,previous.y);
    addBond(previous,atom,1);
    d.chainAtoms.push(atom);
    topologyChanged=true;
  }
  while(d.chainAtoms.length>target){removeAtom(d.chainAtoms.pop().id);topologyChanged=true;}
  if(!d.pushed)return;
  geomRevision++;
  const baseAngle=Math.atan2(dy,dx);
  let x=d.chainStartX,y=d.chainStartY;
  for(let i=0;i<d.chainAtoms.length;i++){
    const angle=baseAngle+(i%2===0?-Math.PI/6:Math.PI/6);
    x+=BL*Math.cos(angle);y+=BL*Math.sin(angle);
    d.chainAtoms[i].x=x;d.chainAtoms[i].y=y;
  }
  if(topologyChanged)reindex();
  else updateRingCenters();
  queueDraw2D();
}
function rememberGestureUndo(d){
  d.before=ser();
  d.undoBefore=undoS.slice();
  d.redoBefore=redoS.slice();
  pushUndo();
  d.pushed=true;
}
function rollbackDragForPinch(){
  if(drag&&drag.before!==undefined){
    mol=JSON.parse(drag.before);
    undoS.splice(0,undoS.length,...drag.undoBefore);
    redoS.splice(0,redoS.length,...drag.redoBefore);
    geomRevision++;
    reindex();
  }
  drag=null;hover=null;
  c2.classList.remove('is-rotating-view');
  draw2D();
}
function startTouchPinch(){
  const ids=[...touchPointers.keys()].slice(0,2);
  if(ids.length<2)return;
  rollbackDragForPinch();
  const a=touchPointers.get(ids[0]),b=touchPointers.get(ids[1]);
  const midX=(a.x+b.x)/2,midY=(a.y+b.y)/2;
  pinchGesture={ids,distance:Math.max(1,Math.hypot(b.x-a.x,b.y-a.y)),midX,midY};
}
function updateTouchPinch(){
  if(!pinchGesture)return;
  const a=touchPointers.get(pinchGesture.ids[0]),b=touchPointers.get(pinchGesture.ids[1]);
  if(!a||!b)return;
  const distance=Math.max(1,Math.hypot(b.x-a.x,b.y-a.y)),midX=(a.x+b.x)/2,midY=(a.y+b.y)/2;
  transformViewBetween(pinchGesture.midX,pinchGesture.midY,midX,midY,distance/pinchGesture.distance);
  pinchGesture={...pinchGesture,distance,midX,midY};
  queueDraw2D();
}
c2.addEventListener('contextmenu',e=>e.preventDefault());
c2.addEventListener('pointerdown',e=>{
  c2.setPointerCapture(e.pointerId);
  const r=c2.getBoundingClientRect(),sx=e.clientX-r.left,sy=e.clientY-r.top;
  if(e.pointerType==='touch'){
    touchPointers.set(e.pointerId,{x:sx,y:sy});
    if(pinchGesture)return;
    if(touchPointers.size>=2){startTouchPinch();return;}
  }
  const ha=hitAtom(sx,sy),hb=ha?null:hitBond(sx,sy);
  keyboardAtomId=ha?ha.id:null;
  keyboardBondStartId=null;
  if(e.button===1||e.button===2||(tool==='select'&&!ha)){drag={type:'pan',sx,sy,vx:view.x,vy:view.y};
    return;
  }
  if(e.button!==0)return;
  if(tool==='rotate'){drag={type:'rotate',sx,sy,rotation:view.r};
    c2.classList.add('is-rotating-view');
    return;
  }
  if(tool==='chain'){
    if(mol.atoms.length>=MAX_LAYOUT_ATOMS){toast('A estrutura está limitada a '+MAX_LAYOUT_ATOMS+' átomos no editor 2D.');return;}
    if(mol.bonds.length>=MAX_BONDS){toast('A estrutura está limitada a '+MAX_BONDS+' ligações.');return;}
    const[mx,my]=toM(sx,sy),initialAtomCount=mol.atoms.length,rootIsNew=!ha;
    let anchor=ha||{x:mx,y:my};
    drag={type:'chain',anchor,chainStartX:anchor.x,chainStartY:anchor.y,chainAtoms:[],maxNew:Math.min(MAX_LAYOUT_ATOMS-initialAtomCount-(rootIsNew?1:0),MAX_BONDS-mol.bonds.length),pushed:false,limitNotified:false};
    if(rootIsNew){rememberGestureUndo(drag);anchor=addAtom('C',mx,my);drag.anchor=anchor;drag.chainStartX=anchor.x;drag.chainStartY=anchor.y;geomRevision++;}
    if(rootIsNew){reindex();draw2D();}
    return;
  }
  drag={type:'tool',sx,sy,ha,hb,moved:false,cur:[sx,sy]};
  if(tool==='select'&&ha){const[mx,my]=toM(sx,sy);
    drag.type='move';
    drag.ox=ha.x-mx;
    drag.oy=ha.y-my;
    drag.pushed=false;
  }
});
c2.addEventListener('pointermove',e=>{
  const r=c2.getBoundingClientRect(),sx=e.clientX-r.left,sy=e.clientY-r.top;
  if(e.pointerType==='touch'&&touchPointers.has(e.pointerId)){
    touchPointers.set(e.pointerId,{x:sx,y:sy});
    if(pinchGesture){if(pinchGesture.ids.includes(e.pointerId))updateTouchPinch();return;}
  }
  if(!drag){
    const ha=hitAtom(sx,sy),hb=ha?null:hitBond(sx,sy);
    if(!hover||hover.a!==ha||hover.b!==hb){hover=(ha||hb)?{a:ha,b:hb}:null;
      queueDraw2D();
    }
    return;
  }
  if(drag.type==='pan'){const dx=sx-drag.sx,dy=sy-drag.sy,c=Math.cos(view.r),s=Math.sin(view.r);
    view.x=drag.vx+dx*c+dy*s;
    view.y=drag.vy-dx*s+dy*c;
    queueDraw2D();
  }else if(drag.type==='rotate'){view.r=drag.rotation+(sx-drag.sx)*.01;
    queueDraw2D();
  }
  else if(drag.type==='chain'){
    updateChainDrag(drag,sx,sy);
  }
  else if(drag.type==='move'){
    geomRevision++;
    if(!drag.pushed)rememberGestureUndo(drag);
    const[mx,my]=toM(sx,sy);
    drag.ha.x=mx+drag.ox;
    drag.ha.y=my+drag.oy;
    updateRingCenters();
    queueDraw2D();
  }else{
    drag.cur=[sx,sy];
    if(Math.hypot(sx-drag.sx,sy-drag.sy)>6)drag.moved=true;
    if(drag.moved)queueDraw2D();
  }
});
c2.addEventListener('pointerup',e=>{
  const r=c2.getBoundingClientRect(),sx=e.clientX-r.left,sy=e.clientY-r.top;
  if(e.pointerType==='touch'&&touchPointers.has(e.pointerId)){
    touchPointers.set(e.pointerId,{x:sx,y:sy});
    if(pinchGesture){
      const endedPinch=pinchGesture.ids.includes(e.pointerId);
      if(endedPinch)updateTouchPinch();
      touchPointers.delete(e.pointerId);
      if(endedPinch)pinchGesture=null;
      hover=null;draw2D();return;
    }
    touchPointers.delete(e.pointerId);
  }
  if(!drag)return;
  const d=drag;
  drag=null;
  c2.classList.remove('is-rotating-view');
  if(d.type==='move'){
    if(d.pushed){clearManualStereoWedgesForAtomMove(d.ha.id);changed({reindexStructure:false});}
  }else if(d.type==='chain'){
    updateChainDrag(d,sx,sy);
    if(d.pushed)changed({reindexStructure:false});
  }
  else if(d.type==='tool'){d.moved=Math.hypot(sx-d.sx,sy-d.sy)>6;
    onToolUp(d,sx,sy);
  }
  hover=null;
  draw2D();
});
const cancel2DPointer=e=>{
  if(e&&e.pointerType==='touch')touchPointers.delete(e.pointerId);
  if(pinchGesture){
    if(!e||pinchGesture.ids.includes(e.pointerId))pinchGesture=null;
    hover=null;draw2D();return;
  }
  if(!drag)return;
  const moved=drag.type==='move'&&drag.pushed,movedAtomId=moved&&drag.ha?drag.ha.id:null,chainChanged=drag.type==='chain'&&drag.pushed;
  drag=null;hover=null;
  c2.classList.remove('is-rotating-view');
  if(chainChanged)changed({reindexStructure:false});
  else if(moved){clearManualStereoWedgesForAtomMove(movedAtomId);changed({reindexStructure:false});}
  draw2D();
};
c2.addEventListener('pointercancel',cancel2DPointer);
c2.addEventListener('lostpointercapture',cancel2DPointer);
c2.addEventListener('pointerleave',()=>{if(!drag&&hover){hover=null;
    draw2D();
  }});
c2.addEventListener('wheel',e=>{
  e.preventDefault();
  const r=c2.getBoundingClientRect(),sx=e.clientX-r.left,sy=e.clientY-r.top;
  const f=Math.exp(-normalizedWheelDelta(e)*.0015);
  transformViewBetween(sx,sy,sx,sy,f);
  draw2D();
},{passive:false});

/* ================= Visualizador 3D ================= */
const c3=$('#c3d'),g3=c3.getContext('2d',{alpha:false}),c3Buffer=document.createElement('canvas'),g3b=c3Buffer.getContext('2d'),S3={w:0,h:0,dpr:1};
const screen3DTarget={canvas:c3,context:g3,buffer:c3Buffer,bufferContext:g3b,surface:null,w:0,h:0,dpr:1};
const stereoRenderTargets=new WeakMap();
const I3=()=>[[1,0,0],[0,1,0],[0,0,1]];
const V={atoms:[],bonds:[],bondAngleTriplets:[],rad:3,R:I3(),zoom:1,px:0,py:0,style:'bs',showH:true,labels:false,bg:'dark',auto:false,showDipoles:false,showBondAngles:false,
  potentialMode:false,potentialData:null,potScale:15,potDielectric:1,relaxing:false,vibrating:false,stereo:false};
const PAULING={H:2.20,B:2.04,C:2.55,N:3.04,O:3.44,F:3.98,Si:1.90,P:2.19,S:2.58,Cl:3.16,Br:2.96,I:2.66,Se:2.55,Li:.98,Na:.93,K:.82,Mg:1.31,Ca:1.00,Fe:1.83,Zn:1.65,Cu:1.90};
let last3D=null,potentialBuildSerial=0;
let vibrationState=null,vibrationBase=null,vibrationBuildSerial=0;
function mul(A,B){const r=[[0,0,0],[0,0,0],[0,0,0]];
  for(let i=0;i<3;i++)for(let j=0;j<3;j++)for(let k=0;k<3;k++)r[i][j]+=A[i][k]*B[k][j];
  return r;
}
function rot3(ax,ay){const cy=Math.cos(ax),sy=Math.sin(ax),cx=Math.cos(ay),sx=Math.sin(ay);
  return mul([[cy,0,sy],[0,1,0],[-sy,0,cy]],[[1,0,0],[0,cx,-sx],[0,sx,cx]]);
}
function orth(R){
  const nz=v=>{const l=Math.hypot(v[0],v[1],v[2])||1;
    return v.map(x=>x/l);
  };
  const r0=nz(R[0]);
  const d=r0[0]*R[1][0]+r0[1]*R[1][1]+r0[2]*R[1][2];
  const r1=nz(R[1].map((x,i)=>x-d*r0[i]));
  return[r0,r1,[r0[1]*r1[2]-r0[2]*r1[1],r0[2]*r1[0]-r0[0]*r1[2],r0[0]*r1[1]-r0[1]*r1[0]]];
}
/* Módulo interno: cargas parciais, nuvem e grade de potencial. */
const PotentialMap=Object.freeze({
  classifyAtom:gasteigerType,
  calculateCharges:calculateGasteiger,
  buildCloud:buildGaussianCloud,
  buildMesh:buildIsosurfaceMesh,
  build:buildPotentialData
});
let potentialWorker=null,potentialWorkerUrl=null;
function cancelPotentialWorker(){
  if(potentialWorker){potentialWorker.terminate();
    potentialWorker=null;
  }
  if(potentialWorkerUrl){URL.revokeObjectURL(potentialWorkerUrl);
    potentialWorkerUrl=null;
  }
}
function makePotentialWorker(){return createInlineWorker(POTENTIAL_WORKER_SOURCE);}
function failPotentialBuild(serial,message){
  if(serial!==potentialBuildSerial)return;
  cancelPotentialWorker();
  V.potentialData=null;
  V.potentialMode=false;
  $('#chkPotential').checked=false;
  $('#potentialControls').style.display='none';
  $('#potentialLegend').style.display='none';
  $('#info3d').textContent=message;
  toast(message);
  draw3();
}
function updatePotentialColors(){
  const data=V.potentialData;
  if(!data)return;
  $('#potMin').textContent='−'+V.potScale;
  $('#potMax').textContent='+'+V.potScale;
  $('#potScaleValue').textContent='±'+V.potScale;
}
function schedulePotentialBuild(){
  cancelPotentialWorker();
  const model=last3D,serial=++potentialBuildSerial;
  if(!model||!V.potentialMode)return;
  if(model.atoms.length>MAX_MEP_ATOMS){failPotentialBuild(serial,'O mapa de potencial eletrostático está limitado a '+MAX_MEP_ATOMS+' átomos.');
    return;
  }
  $('#info3d').textContent='Calculando cargas parciais e mapa MEP… 0%';
  const complete=result=>{
    if(serial!==potentialBuildSerial||model!==last3D||!V.potentialMode)return;
    cancelPotentialWorker();
    V.potentialData=result;
    updatePotentialColors();
    const warning=result.unsupported.length?` · sem parâmetros: ${result.unsupported.join(', ')}`:'';
    $('#info3d').textContent=`MEP aproximado · PEOE–Gasteiger${warning}`;
    $('#potentialLegend').style.display='block';
    draw3();
  };
  if(typeof Worker==='undefined'){
    if(model.atoms.length>40){failPotentialBuild(serial,'Este navegador não oferece cálculo do MEP em segundo plano para moléculas deste tamanho.');
      return;
    }
    setTimeout(()=>{if(serial!==potentialBuildSerial||model!==last3D||!V.potentialMode)return;
      try{complete(PotentialMap.build(model));
      }catch(err){console.error(err);
        failPotentialBuild(serial,'Falha ao calcular o potencial eletrostático.');
      }},20);
    return;
  }
  try{
    const created=makePotentialWorker(),worker=created.worker;
    potentialWorker=worker;
    potentialWorkerUrl=created.url;
    worker.onmessage=e=>{
      if(serial!==potentialBuildSerial||model!==last3D||!V.potentialMode)return;
      if(e.data.type==='progress'){$('#info3d').textContent='Calculando cargas parciais e mapa MEP… '+e.data.value+'%';
        return;
      }
      if(e.data.type==='error'){failPotentialBuild(serial,e.data.message||'Falha ao calcular o potencial eletrostático.');
        return;
      }
      if(e.data.type==='result')complete(e.data.result);
    };
    worker.onerror=e=>{e.preventDefault();
      console.error(e.message);
      failPotentialBuild(serial,'Falha no cálculo do potencial eletrostático.');
    };
    worker.postMessage(model);
  }catch(err){
    cancelPotentialWorker();
    console.error(err);
    if(model.atoms.length<=40){setTimeout(()=>{if(serial!==potentialBuildSerial||model!==last3D||!V.potentialMode)return;
        try{complete(PotentialMap.build(model));
        }catch(e){console.error(e);
          failPotentialBuild(serial,'Falha ao calcular o potencial eletrostático.');
        }},20);
    }
    else failPotentialBuild(serial,'Não foi possível iniciar o cálculo do MEP em segundo plano.');
  }
}
function setPotentialMode(enabled){
  V.potentialMode=!!enabled;
  $('#potentialControls').style.display=V.potentialMode?'inline-flex':'none';
  $('#potentialLegend').style.display=V.potentialMode&&V.potentialData?'block':'none';
  if(V.potentialMode){if(V.potentialData){updatePotentialColors();
      draw3();
    }else schedulePotentialBuild();
  }
  else{potentialBuildSerial++;
    cancelPotentialWorker();
    draw3();
  }
}
function setMol3(m){
  if(V.vibrating)stopVibrations(false);
  cancelPotentialWorker();
  last3D=m;
  $('#btnRelax3D').disabled=!m;
  setVibrationControlsDisabled(!m);
  V.potentialData=null;
  potentialBuildSerial++;
  if(!m){V.atoms=[];
    V.bonds=[];
    V.bondAngleTriplets=[];
    V.potentialMode=false;
    $('#chkPotential').checked=false;
    $('#potentialControls').style.display='none';
    $('#potentialLegend').style.display='none';
    draw3();
    return;
  }
  V.atoms=m.atoms;
  V.bonds=m.bonds;
  V.bondAngleTriplets=V.showBondAngles?buildBondAngleTriplets(m.atoms,m.bonds):[];
  let r=0;
  for(const a of m.atoms)r=Math.max(r,Math.hypot(a.x,a.y,a.z)+((EL[a.el]||{rv:1.7}).rv));
  V.rad=Math.max(r,2.5);
  draw3();
  if(V.potentialMode)schedulePotentialBuild();
}
function setMol3Preview(m){
  cancelPotentialWorker();
  V.atoms=m.atoms;
  V.bonds=m.bonds;
  V.bondAngleTriplets=V.showBondAngles?buildBondAngleTriplets(m.atoms,m.bonds):[];
  V.potentialData=null;
  potentialBuildSerial++;
  if(V.potentialMode)$('#potentialLegend').style.display='none';
  let r=0;
  for(const a of m.atoms)r=Math.max(r,Math.hypot(a.x,a.y,a.z)+((EL[a.el]||{rv:1.7}).rv));
  V.rad=Math.max(r,2.5);
  draw3();
}

function stopVibrations(restore=true){
  if(!V.vibrating&&!vibrationBase&&!vibrationState)return;
  const base=vibrationBase;
  vibrationBuildSerial++;
  if(activeCalculation&&activeCalculation.kind==='vibrations')cancelActiveCalculation('Vibrações interrompidas.');
  vibrationState=null;
  vibrationBase=null;
  V.vibrating=false;
  setVibrationMode('off');
  $('#chkPotential').disabled=false;
  setRelaxing(false);
  if(restore&&base){setMol3(base);
    if(!V.potentialMode)$('#info3d').textContent='Geometria base restaurada';
  }
}
let calculationWorker=null,calculationWorkerUrl=null,activeCalculation=null,calculationJobId=0;
function createCalculationWorker(){return createInlineWorker(CALCULATION_WORKER_SOURCE);}
function ensureCalculationWorker(){
  if(calculationWorker)return calculationWorker;
  if(typeof Worker==='undefined')throw new Error('Este navegador não oferece trabalhadores locais.');
  const created=createCalculationWorker();
  const worker=created.worker,url=created.url;
  calculationWorker=worker;
  calculationWorkerUrl=url;
  worker.onerror=event=>{
    event.preventDefault();
    const task=activeCalculation&&activeCalculation.worker===worker?activeCalculation:null;
    if(task)activeCalculation=null;
    worker.terminate();
    if(calculationWorker===worker){
      calculationWorker=null;
      calculationWorkerUrl=null;
    }
    URL.revokeObjectURL(url);
    if(task)runLocalFallback(task.kind,task.payload,task.handlers,task.id).then(task.resolve,task.reject);
  };
  return worker;
}
function cancelActiveCalculation(reason='Cálculo cancelado.'){
  const task=activeCalculation;
  if(!task)return;
  activeCalculation=null;
  task.cancelled=true;
  if(task.worker){try{task.worker.postMessage({type:'cancel',id:task.id});}catch(_){}}
  task.reject(Object.assign(new Error(reason),{cancelled:true}));
}
function runLocalCalculation(kind,payload,handlers={}){
  cancelActiveCalculation('Cálculo substituído por uma operação mais recente.');
  const id=++calculationJobId;
  let worker;
  try{worker=ensureCalculationWorker();}
  catch(error){return runLocalFallback(kind,payload,handlers,id);}
  return new Promise((resolve,reject)=>{
    const task={id,kind,worker,payload,handlers,resolve,reject,cancelled:false};
    activeCalculation=task;
    worker.onmessage=event=>{
      const data=event.data;
      if(activeCalculation!==task||data.id!==id)return;
      if(data.type==='progress'){if(handlers.onProgress)handlers.onProgress(data.value);return;}
      if(data.type==='preview'){if(handlers.onPreview)handlers.onPreview(data.model,data.progress);return;}
      activeCalculation=null;
      if(data.type==='error')reject(new Error(data.message||'Falha no cálculo local.'));
      else if(data.type==='result')resolve(data.result);
    };
    try{worker.postMessage({type:'run',id,kind,payload});}
    catch(error){
      if(activeCalculation===task)activeCalculation=null;
      reject(error);
    }
  });
}
function runLocalFallback(kind,payload,handlers,id){
  return new Promise((resolve,reject)=>{
    const task={id,kind,worker:null,resolve,reject,cancelled:false};
    activeCalculation=task;
    Promise.resolve().then(async()=>{
      if(kind==='layout')return layout2D(payload.atoms,payload.bonds,createSeededRandom(payload.randomSeed));
      if(kind==='geometry')return build3D(payload.model,payload.relax,payload.seed,createSeededRandom(payload.randomSeed),()=>task.cancelled,handlers.onPreview);
      if(kind==='vibrations')return buildVibrationalModes(payload.model,()=>task.cancelled,handlers.onProgress);
      throw new Error('Cálculo local desconhecido.');
    }).then(result=>{
      if(activeCalculation!==task)return;
      activeCalculation=null;
      resolve(result);
    }).catch(error=>{
      if(activeCalculation!==task)return;
      activeCalculation=null;
      reject(error);
    });
  });
}
function disposeCalculationWorker(){
  cancelActiveCalculation('A página foi fechada.');
  if(calculationWorker)calculationWorker.terminate();
  if(calculationWorkerUrl)URL.revokeObjectURL(calculationWorkerUrl);
  calculationWorker=null;calculationWorkerUrl=null;
}
window.addEventListener('pagehide',disposeCalculationWorker);
function setAllModesFrame(s,elapsed){
  const dim=s.base.atoms.length*3,sum=new Float32Array(dim),amp=.12;
  for(let m=0;m<s.modes.length;m++){
    const mode=s.modes[m],phase=2*Math.PI*(.8+1.8*mode.freq)*elapsed+m*2.399963229728653,factor=amp*Math.sin(phase),disp=mode.disp;
    for(let k=0;k<dim;k++)sum[k]+=factor*disp[k];
  }
  let maxAtom=0;
  for(let i=0;i<s.base.atoms.length;i++)maxAtom=Math.max(maxAtom,Math.hypot(sum[3*i],sum[3*i+1],sum[3*i+2]));
  const scale=maxAtom>.32?.32/maxAtom:1;
  V.atoms=s.base.atoms.map((a,i)=>({el:a.el,q:a.q||0,x:a.x+scale*sum[3*i],y:a.y+scale*sum[3*i+1],z:a.z+scale*sum[3*i+2]}));
  V.bonds=s.base.bonds;
}
function updateVibrationFrame(now){
  const s=vibrationState;
  if(!s||!V.vibrating)return false;
  const elapsed=(now-s.start)/1000,allModes=vibrationMode==='all';
  let modeIndex=-1;
  if(allModes){
    setAllModesFrame(s,elapsed);
    if(s.lastMode!==-2){$('#info3d').textContent='Superposição: todos os '+s.modes.length+' modos · harmônicos aproximados';
      s.lastMode=-2;
    }
  }else{
    const duration=1600;
    modeIndex=Math.floor(elapsed*1000/duration)%s.modes.length;
    const local=(elapsed*1000%duration)/1000,mode=s.modes[modeIndex];
    const amp=.28,phase=2*Math.PI*(.8+1.8*mode.freq)*local,factor=amp*Math.sin(phase);
    V.atoms=s.base.atoms.map((a,i)=>({el:a.el,q:a.q||0,x:a.x+factor*mode.disp[3*i],y:a.y+factor*mode.disp[3*i+1],z:a.z+factor*mode.disp[3*i+2]}));
    if(modeIndex!==s.lastMode){$('#info3d').textContent='Modo vibracional '+(modeIndex+1)+' / '+s.modes.length+' · harmônico aproximado';
      s.lastMode=modeIndex;
    }
  }
  V.bonds=s.base.bonds;
  return true;
}
async function startVibrations(){
  if(!last3D)return;
  if(geometryTaskStatus!=='idle'){
    setVibrationMode('off');
    return toast('Aguarde o cálculo da geometria 3D.');
  }
  if(V.vibrating)stopVibrations(true);
  const base=last3D;
  cancelActiveCalculation('Cálculo substituído pelo cálculo dos modos vibracionais.');
  latest3DRun++;
  geometryTaskStatus='idle';
  const serial=++vibrationBuildSerial;
  vibrationBase=base;
  V.vibrating=true;
  $('#chkPotential').disabled=true;
  cancelPotentialWorker();
  V.potentialData=null;
  potentialBuildSerial++;
  if(V.potentialMode)$('#potentialLegend').style.display='none';
  draw3();
  $('#info3d').textContent='Calculando modos vibracionais…';
  try{
    const modes=await runLocalCalculation('vibrations',{model:base},{onProgress:p=>$('#info3d').textContent='Calculando modos vibracionais… '+p+'%'});
    if(serial!==vibrationBuildSerial||!V.vibrating)return;
    if(!modes||!modes.length){stopVibrations(true);
      toast('Não foram encontrados modos vibracionais internos.');
      return;
    }
    vibrationState={base,modes,start:performance.now(),lastMode:-1};
    if(!raf){lastAutoFrame=0;
      loop();
    }
  }catch(err){if(err.cancelled||serial!==vibrationBuildSerial||!V.vibrating)return;
    console.error(err);
    stopVibrations(true);
    toast(err.message||'Falha ao calcular os modos vibracionais.');
  }
}
function restartVibrationFrame(){
  if(!vibrationState||!V.vibrating)return;
  vibrationState.start=performance.now();
  vibrationState.lastMode=-1;
  updateVibrationFrame(vibrationState.start);
  draw3();
}

function drawBondAngleLabels(ctx,points,angles,project,visible,dpr,scale){
  if(!angles.length)return;
  ctx.setTransform(dpr,0,0,dpr,0,0);
  ctx.font=`bold ${Math.max(10,Math.min(13,scale*.34))}px system-ui`;
  ctx.textAlign='center';
  ctx.textBaseline='middle';
  ctx.lineCap='round';
  for(const[aIndex,centerIndex,bIndex]of angles){
    const a=points[aIndex],center=points[centerIndex],b=points[bIndex];
    if(!a||!center||!b||!visible(a)||!visible(center)||!visible(b))continue;
    const ax=a.x-center.x,ay=a.y-center.y,az=a.z-center.z;
    const bx=b.x-center.x,by=b.y-center.y,bz=b.z-center.z;
    const al=Math.hypot(ax,ay,az),bl=Math.hypot(bx,by,bz);
    if(al<1e-6||bl<1e-6)continue;
    const degrees=Math.acos(Math.max(-1,Math.min(1,(ax*bx+ay*by+az*bz)/(al*bl))))*180/PI;
    const pa=project(a),pc=project(center),pb=project(b);
    const aScreen=Math.hypot(pa.x-pc.x,pa.y-pc.y),bScreen=Math.hypot(pb.x-pc.x,pb.y-pc.y);
    if(aScreen<5||bScreen<5)continue;
    let start=Math.atan2(pa.y-pc.y,pa.x-pc.x),end=Math.atan2(pb.y-pc.y,pb.x-pc.x);
    let sweep=(end-start+2*PI)%(2*PI);
    if(sweep>PI){const tmp=start;start=end;end=tmp;sweep=2*PI-sweep;}
    const middle=start+sweep*.5,radius=Math.max(7,Math.min(16,Math.min(aScreen,bScreen)*.34));
    ctx.beginPath();
    ctx.arc(pc.x,pc.y,radius,start,start+sweep);
    ctx.strokeStyle='rgba(0,0,0,.88)';
    ctx.lineWidth=4;
    ctx.stroke();
    ctx.strokeStyle='#83f1e6';
    ctx.lineWidth=2;
    ctx.stroke();
    const label=Math.round(degrees)+'°',x=pc.x+Math.cos(middle)*(radius+11),y=pc.y+Math.sin(middle)*(radius+11),w=ctx.measureText(label).width+8,h=16;
    ctx.fillStyle='rgba(13,20,28,.94)';
    ctx.fillRect(x-w/2,y-h/2,w,h);
    ctx.strokeStyle='rgba(131,241,230,.95)';
    ctx.lineWidth=1;
    ctx.strokeRect(x-w/2,y-h/2,w,h);
    ctx.fillStyle='#f7ffff';
    ctx.fillText(label,x,y);
  }
}

function create3DRenderTarget(pixelWidth,pixelHeight,logicalWidth,logicalHeight,dpr=1,contextOptions={}){
  const canvas=document.createElement('canvas');
  canvas.width=Math.max(1,Math.round(pixelWidth));
  canvas.height=Math.max(1,Math.round(pixelHeight));
  const context=canvas.getContext('2d',contextOptions);
  const buffer=document.createElement('canvas');
  const bufferContext=buffer.getContext('2d');
  if(!context||!bufferContext)throw new Error('Não foi possível criar o canvas de exportação.');
  return{canvas,context,buffer,bufferContext,surface:null,w:logicalWidth,h:logicalHeight,dpr};
}

function getStereoRenderTargets(target,highQualityExport=false){
  let pair=stereoRenderTargets.get(target);
  const maxRaster=V.potentialMode?600:780;
  const dpr=target===screen3DTarget&&!highQualityExport?Math.min(target.dpr||1,Math.max(1,maxRaster/(.84*Math.max(target.w,target.h,1)))):target.dpr;
  const width=Math.max(1,Math.round(target.w*dpr)),height=Math.max(1,Math.round(target.h*dpr));
  if(!pair||pair[0].canvas.width!==width||pair[0].canvas.height!==height||pair[0].w!==target.w||pair[0].h!==target.h||pair[0].dpr!==dpr){
    pair=[0,1].map(()=>create3DRenderTarget(width,height,target.w,target.h,dpr,{willReadFrequently:true}));
    stereoRenderTargets.set(target,pair);
  }
  return pair;
}

function draw3(highQualityExport=false,target=screen3DTarget){
  if(target===screen3DTarget){queueDraw3();return;}
  draw3Now(highQualityExport,target);
}
function draw3Now(highQualityExport=false,target=screen3DTarget){
  if(!V.stereo){draw3Mono(highQualityExport,target);return;}
  const [left,right]=getStereoRenderTargets(target,highQualityExport);
  const viewRad=V.potentialMode&&V.potentialData?Math.max(V.rad,V.potentialData.cloud.radius):V.rad+(V.potentialMode?1.5:0);
  const eyeOffset=viewRad*.055;
  draw3Mono(highQualityExport,left,eyeOffset);
  draw3Mono(highQualityExport,right,-eyeOffset);
  const width=right.canvas.width,height=right.canvas.height;
  const leftPixels=left.context.getImageData(0,0,width,height).data,rightPixels=right.context.getImageData(0,0,width,height).data;
  const output=right.context.createImageData(width,height),pixels=output.data;
  for(let i=0;i<pixels.length;i+=4){
    pixels[i]=leftPixels[i];
    pixels[i+1]=rightPixels[i+1];
    pixels[i+2]=rightPixels[i+2];
    pixels[i+3]=255;
  }
  right.context.putImageData(output,0,0);
  target.context.setTransform(1,0,0,1,0,0);
  target.context.drawImage(right.canvas,0,0,target.canvas.width,target.canvas.height);
}
function draw3Mono(highQualityExport=false,target=screen3DTarget,eyeX=0){
  const canvas=target.canvas,ctx=target.context,buffer=target.buffer,bufferContext=target.bufferContext;
  const W=target.w,H=target.h;
  if(!W||!H)return;
  const at=V.atoms,dpr=target.dpr||1,pw=canvas.width,ph=canvas.height;
  const maxRaster=highQualityExport?Math.min(MAX_3D_EXPORT_RASTER,Math.max(pw,ph,1)):(V.potentialMode?600:780);
  const quality=highQualityExport?Math.min(1,maxRaster/Math.max(pw,ph,1)):Math.min(.84,maxRaster/Math.max(pw,ph,1));
  const rw=Math.max(1,Math.round(pw*quality)),rh=Math.max(1,Math.round(ph*quality));
  const sx=rw/pw,sy=rh/ph;
  if(buffer.width!==rw)buffer.width=rw;
  if(buffer.height!==rh)buffer.height=rh;
  const bg={dark:[20,24,31],light:[255,255,255],gray:[124,131,140]}[V.bg]||[20,24,31];
  ctx.setTransform(1,0,0,1,0,0);
  if(!at.length){
    ctx.fillStyle=rgb(bg);
    ctx.fillRect(0,0,pw,ph);
    ctx.setTransform(dpr,0,0,dpr,0,0);
    ctx.fillStyle=V.bg==='light'?'#888':'#9aa5b1';
    ctx.font='14px system-ui';
    ctx.textAlign='center';
    ctx.textBaseline='middle';
    ctx.fillText('Desenhe uma molécula no editor 2D',W/2,H/2);
    return;
  }

  const R=V.R,viewRad=V.potentialMode&&V.potentialData?Math.max(V.rad,V.potentialData.cloud.radius):V.rad+(V.potentialMode?1.5:0),sc=Math.min(W,H)/(2*viewRad)*.92*V.zoom,Dc=viewRad*4;
  const P=at.map(a=>({a,
    x:R[0][0]*a.x+R[0][1]*a.y+R[0][2]*a.z,
    y:R[1][0]*a.x+R[1][1]*a.y+R[1][2]*a.z,
    z:R[2][0]*a.x+R[2][1]*a.y+R[2][2]*a.z}));
  const visible=p=>V.showH||p.a.el!=='H',st=V.style;
  const atomRadius=a=>st==='sf'?(EL[a.el]||{rv:1.7}).rv:st==='sticks'?.20:.22*(EL[a.el]||{rv:1.7}).rv+.12;
  const bondRadius=st==='wire'?.035:st==='sticks'?.12:.14;
  const colors=P.map(p=>elRGB(p.a.el));
  if(!target.surface||target.surface.w!==rw||target.surface.h!==rh){
    const img=bufferContext.createImageData(rw,rh);
    target.surface={w:rw,h:rh,img,data:img.data,pixels32:new Uint32Array(img.data.buffer,img.data.byteOffset,img.data.byteLength/4),depth:new Float32Array(rw*rh),rayX:new Float32Array(rw),rayY:new Float32Array(rh),projectedMesh:null,projectedMeshSource:null};
  }
  const {img,data,pixels32,depth,rayX,rayY}=target.surface;
  depth.fill(Infinity);
  pixels32.fill(rgbaToUint32(bg[0],bg[1],bg[2]));
  const cx=W/2+V.px,cy=H/2+V.py;
  for(let x=0;x<rw;x++)rayX[x]=((x+.5)/(dpr*sx)-cx)/sc-eyeX;
  for(let y=0;y<rh;y++)rayY[y]=-((y+.5)/(dpr*sy)-cy)/sc;
  const LX=-.42,LY=-.52,LZ=.74,LL=Math.hypot(LX,LY,LZ),lx=LX/LL,ly=LY/LL,lz=LZ/LL;
  const project=p=>{const den=Math.max(.08,Dc-p.z),f=Dc/den;
    return{x:cx+(eyeX+(p.x-eyeX)*f)*sc,y:cy-p.y*sc*f};
  };
  const bounds=(x0,y0,x1,y1,pad)=>({
    x0:Math.max(0,Math.floor((Math.min(x0,x1)-pad)*dpr*sx)),
    x1:Math.min(rw-1,Math.ceil((Math.max(x0,x1)+pad)*dpr*sx)),
    y0:Math.max(0,Math.floor((Math.min(y0,y1)-pad)*dpr*sy)),
    y1:Math.min(rh-1,Math.ceil((Math.max(y0,y1)+pad)*dpr*sy))
  });
  const putPixel=(idx,t,hx,hy,hz,nx,ny,nz,br,bg0,bb,specular)=>{
    if(!(t<depth[idx]))return;
    depth[idx]=t;
    const ndl=Math.max(0,nx*lx+ny*ly+nz*lz);
    const vx=eyeX-hx,vy=-hy,vz=Dc-hz,vl=1/Math.sqrt(vx*vx+vy*vy+vz*vz||1);
    const vxn=vx*vl,vyn=vy*vl,vzn=vz*vl;
    const rx=2*ndl*nx-lx,ry=2*ndl*ny-ly,rz=2*ndl*nz-lz;
    const refl=Math.max(0,rx*vxn+ry*vyn+rz*vzn);
    const r2=refl*refl,r4=r2*r2,r8=r4*r4,r16=r8*r8;
    const shine=r16*r8*specular,lit=.30+.70*ndl,j=idx*4;
    data[j]=Math.min(255,br*lit+255*shine);
    data[j+1]=Math.min(255,bg0*lit+255*shine);
    data[j+2]=Math.min(255,bb*lit+255*shine);
    data[j+3]=255;
  };
  const renderSphere=(p,r,base,specular)=>{
    const sp=project(p),nearZ=p.z+r,den=Math.max(.08,Dc-nearZ),pad=sc*r*Dc/den+2;
    const b=bounds(sp.x,sp.y,sp.x,sp.y,pad);
    if(b.x0>b.x1||b.y0>b.y1)return;
    const ox=eyeX-p.x,oy=-p.y,oz=Dc-p.z,rr=r*r,cc=ox*ox+oy*oy+oz*oz-rr;
    for(let py=b.y0;py<=b.y1;py++){
      const ry=rayY[py],row=py*rw;
      for(let px=b.x0;px<=b.x1;px++){
        const rx=rayX[px],aa=rx*rx+ry*ry+Dc*Dc,hb=ox*rx+oy*ry-oz*Dc;
        const h=hb*hb-aa*cc;
        if(h<0)continue;
        const q=Math.sqrt(h);
        let t=(-hb-q)/aa;
        if(t<=1e-7)t=(-hb+q)/aa;
        const idx=row+px;
        if(t<=1e-7||t>=depth[idx])continue;
        const hx=eyeX+t*rx,hy=t*ry,hz=Dc-t*Dc,dx=hx-p.x,dy=hy-p.y,dz=hz-p.z,nn=Math.sqrt(dx*dx+dy*dy+dz*dz)||1;
        const nx=(hx-p.x)/nn,ny=(hy-p.y)/nn,nz=(hz-p.z)/nn;
        putPixel(idx,t,hx,hy,hz,nx,ny,nz,base[0],base[1],base[2],specular);
      }
    }
  };
  const renderCapsule=(a,b,r,ca,cb)=>{
    const pa=project(a),pb=project(b),nearZ=Math.max(a.z,b.z)+r,den=Math.max(.08,Dc-nearZ);
    const pad=sc*r*Dc/den+2,box=bounds(pa.x,pa.y,pb.x,pb.y,pad);
    if(box.x0>box.x1||box.y0>box.y1)return;
    const bax=b.x-a.x,bay=b.y-a.y,baz=b.z-a.z,baba=bax*bax+bay*bay+baz*baz;
    if(baba<1e-10)return;
    const oaX=eyeX-a.x,oaY=-a.y,oaZ=Dc-a.z,rr=r*r;
    for(let py=box.y0;py<=box.y1;py++){
      const ry=rayY[py],row=py*rw;
      for(let px=box.x0;px<=box.x1;px++){
        const rx=rayX[px],rdz=-Dc,rd2=rx*rx+ry*ry+Dc*Dc;
        const bard=bax*rx+bay*ry+baz*rdz,baoa=bax*oaX+bay*oaY+baz*oaZ;
        const rdoa=rx*oaX+ry*oaY+rdz*oaZ;
        const qa=baba*rd2-bard*bard,qb=baba*rdoa-baoa*bard;
        const qc=baba*(oaX*oaX+oaY*oaY+oaZ*oaZ)-baoa*baoa-rr*baba;
        const h=qb*qb-qa*qc;
        if(h<0||qa<=1e-12)continue;
        const root=Math.sqrt(h);
        let best=Infinity,bestU=0,bnx=0,bny=0,bnz=1;
        for(let ri=0;ri<2;ri++){
          const t=ri===0?(-qb-root)/qa:(-qb+root)/qa;
          if(t<=1e-7||t>=best)continue;
          const along=baoa+t*bard;
          if(along<0||along>baba)continue;
          const u=along/baba,hx=eyeX+t*rx,hy=t*ry,hz=Dc-t*Dc;
          const nx0=a.x+u*bax,ny0=a.y+u*bay,nz0=a.z+u*baz;
          const dx=hx-nx0,dy=hy-ny0,dz=hz-nz0,inv=1/Math.sqrt(dx*dx+dy*dy+dz*dz||1);
          best=t;
          bestU=u;
          bnx=dx*inv;
          bny=dy*inv;
          bnz=dz*inv;
        }
        const idx=row+px;
        if(best>=depth[idx]||!Number.isFinite(best))continue;
        const hx=eyeX+best*rx,hy=best*ry,hz=Dc-best*Dc;
        const cr=(ca[0]*(1-bestU)+cb[0]*bestU)*.72;
        const cg=(ca[1]*(1-bestU)+cb[1]*bestU)*.72;
        const cb0=(ca[2]*(1-bestU)+cb[2]*bestU)*.72;
        putPixel(idx,best,hx,hy,hz,bnx,bny,bnz,cr,cg,cb0,.10);
      }
    }
  };

  const potentialReady=V.potentialMode&&V.potentialData;
  const renderPotentialMesh=mesh=>{
    const positions=mesh.positions,normals=mesh.normals,potentials=mesh.potentials,indices=mesh.indices,vertexCount=positions.length/3;
    if(!vertexCount||!indices.length)return;
    let projected=target.surface.projectedMesh;
    if(target.surface.projectedMeshSource!==mesh||!projected||projected.length!==vertexCount*7){
      projected=new Float32Array(vertexCount*7);
      target.surface.projectedMesh=projected;
      target.surface.projectedMeshSource=mesh;
    }
    for(let i=0;i<vertexCount;i++){
      const i3=i*3,o=i*7,x=positions[i3],y=positions[i3+1],z=positions[i3+2];
      const px=R[0][0]*x+R[0][1]*y+R[0][2]*z,py=R[1][0]*x+R[1][1]*y+R[1][2]*z,pz=R[2][0]*x+R[2][1]*y+R[2][2]*z;
      const nx=R[0][0]*normals[i3]+R[0][1]*normals[i3+1]+R[0][2]*normals[i3+2],ny=R[1][0]*normals[i3]+R[1][1]*normals[i3+1]+R[1][2]*normals[i3+2],nz=R[2][0]*normals[i3]+R[2][1]*normals[i3+1]+R[2][2]*normals[i3+2];
      const cameraDepth=Math.max(.08,Dc-pz),factor=Dc/cameraDepth;
      projected[o]=(cx+(eyeX+(px-eyeX)*factor)*sc)*dpr*sx;
      projected[o+1]=(cy-py*sc*factor)*dpr*sy;
      projected[o+2]=cameraDepth/Dc;
      projected[o+3]=nx;projected[o+4]=ny;projected[o+5]=nz;projected[o+6]=potentials[i];
    }
    const scale=Math.max(.01,V.potScale*V.potDielectric),edge=(ax,ay,bx,by,x,y)=>(x-ax)*(by-ay)-(y-ay)*(bx-ax);
    for(let ti=0;ti<indices.length;ti+=3){
      const ia=indices[ti],ib=indices[ti+1],ic=indices[ti+2],oa=ia*7,ob=ib*7,oc=ic*7;
      const ax=projected[oa],ay=projected[oa+1],bx=projected[ob],by=projected[ob+1],cx0=projected[oc],cy0=projected[oc+1];
      const nxFace=projected[oa+3]+projected[ob+3]+projected[oc+3],nyFace=projected[oa+4]+projected[ob+4]+projected[oc+4],nzFace=projected[oa+5]+projected[ob+5]+projected[oc+5];
      const da=projected[oa+2],db=projected[ob+2],dc=projected[oc+2];
      const centerX=((ax/(dpr*sx)-cx)*da+(bx/(dpr*sx)-cx)*db+(cx0/(dpr*sx)-cx)*dc)/(3*sc)+eyeX*(1-(da+db+dc)/3);
      const centerY=((cy-ay/(dpr*sy))*da+(cy-by/(dpr*sy))*db+(cy-cy0/(dpr*sy))*dc)/(3*sc);
      const centerZ=Dc*(1-(da+db+dc)/3);
      if(nxFace*(eyeX-centerX)+nyFace*(-centerY)+nzFace*(Dc-centerZ)<=0)continue;
      const area=edge(ax,ay,bx,by,cx0,cy0);
      if(Math.abs(area)<1e-8)continue;
      const x0=Math.max(0,Math.floor(Math.min(ax,bx,cx0))),x1=Math.min(rw-1,Math.ceil(Math.max(ax,bx,cx0))-1);
      const y0=Math.max(0,Math.floor(Math.min(ay,by,cy0))),y1=Math.min(rh-1,Math.ceil(Math.max(ay,by,cy0))-1);
      if(x0>x1||y0>y1)continue;
      const invArea=1/area,e0dx=cy0-by,e1dx=ay-cy0,e2dx=by-ay,e0dy=bx-cx0,e1dy=cx0-ax,e2dy=ax-bx;
      const px0=x0+.5,py0=y0+.5;
      let rowE0=edge(bx,by,cx0,cy0,px0,py0),rowE1=edge(cx0,cy0,ax,ay,px0,py0),rowE2=edge(ax,ay,bx,by,px0,py0);
      for(let py=y0;py<=y1;py++){
        let e0=rowE0,e1=rowE1,e2=rowE2;
        const row=py*rw;
        for(let px=x0;px<=x1;px++){
          const w0=e0*invArea,w1=e1*invArea,w2=e2*invArea;
          if(w0>=-1e-6&&w1>=-1e-6&&w2>=-1e-6){
            const invDepth=w0/projected[oa+2]+w1/projected[ob+2]+w2/projected[oc+2];
            if(invDepth>0){
              const depthT=1/invDepth,idx=row+px;
              if(depthT<depth[idx]){
                const q0=(w0/projected[oa+2])/invDepth,q1=(w1/projected[ob+2])/invDepth,q2=1-q0-q1;
                let nx=projected[oa+3]*q0+projected[ob+3]*q1+projected[oc+3]*q2,ny=projected[oa+4]*q0+projected[ob+4]*q1+projected[oc+4]*q2,nz=projected[oa+5]*q0+projected[ob+5]*q1+projected[oc+5]*q2;
                const normalLength=Math.sqrt(nx*nx+ny*ny+nz*nz)||1;nx/=normalLength;ny/=normalLength;nz/=normalLength;
                const value=Math.max(-1,Math.min(1,(projected[oa+6]*q0+projected[ob+6]*q1+projected[oc+6]*q2)/scale));
                let cr,cg,cb;
                if(value<0){const f=-value;cr=Math.round(255+(215-255)*f);cg=Math.round(255+(48-255)*f);cb=Math.round(255+(39-255)*f);}
                else{cr=Math.round(255+(69-255)*value);cg=Math.round(255+(117-255)*value);cb=Math.round(255+(180-255)*value);}
                const hx=eyeX+rayX[px]*depthT,hy=rayY[py]*depthT,hz=Dc-Dc*depthT;
                putPixel(idx,depthT,hx,hy,hz,nx,ny,nz,cr,cg,cb,.13);
              }
            }
          }
          e0+=e0dx;e1+=e1dx;e2+=e2dx;
        }
        rowE0+=e0dy;rowE1+=e1dy;rowE2+=e2dy;
      }
    }
  };
  const renderMoleculeSurface=()=>{
  // Primeiro os cilindros das ligações e depois as esferas: o z-buffer resolve a oclusão por pixel,
  // independentemente da ordem de desenho, sem saltos quando a molécula gira.
  const wireConnected=st==='wire'?new Uint8Array(P.length):null;
  if(wireConnected)for(const bond of V.bonds){
    const a=P[bond.a],b=P[bond.b];
    if(a&&b&&visible(a)&&visible(b)){wireConnected[bond.a]=1;wireConnected[bond.b]=1;}
  }
  if(st!=='sf')for(const bond of V.bonds){
    const a=P[bond.a],b=P[bond.b];
      if(!a||!b||!visible(a)||!visible(b))continue;
    const axis=[b.x-a.x,b.y-a.y,b.z-a.z],al=Math.hypot(...axis)||1;
    axis[0]/=al;
      axis[1]/=al;
      axis[2]/=al;
    let side=[axis[1],-axis[0],0],sl=Math.hypot(...side);
    if(sl<1e-5){side=[1,0,0];
        sl=1;
      }
    side=side.map(v=>v/sl);
    const radius=st==='wire'?.035:bondRadius*(bond.o>1?(.84):1);
    const spacing=radius*1.35,offs=bond.o===1?[0]:bond.o===2?[-spacing*.5,spacing*.5]:[-spacing,0,spacing];
    for(const off of offs){
      const aa={x:a.x+side[0]*off,y:a.y+side[1]*off,z:a.z+side[2]*off};
      const bb={x:b.x+side[0]*off,y:b.y+side[1]*off,z:b.z+side[2]*off};
      renderCapsule(aa,bb,radius,colors[bond.a],colors[bond.b]);
    }
  }
  P.forEach((p,i)=>{
    if(!visible(p))return;
    if(st==='wire'){
      if(!wireConnected[i])renderSphere(p,.07,colors[i],.18);
    }else renderSphere(p,atomRadius(p.a),colors[i],.30);
  });
  };
  if(potentialReady){
    // A malha MEP é extraída uma vez; durante o giro só transformamos e rasterizamos triângulos.
    renderPotentialMesh(V.potentialData.mesh);
  }else renderMoleculeSurface();
  bufferContext.putImageData(img,0,0);
  ctx.setTransform(1,0,0,1,0,0);
  ctx.drawImage(buffer,0,0,pw,ph);
  draw3DOverlays(ctx,P,project,visible,dpr,sc);
}
function draw3DOverlays(ctx,P,project,visible,dpr,scale){
  if(V.showBondAngles)drawBondAngleLabels(ctx,P,V.bondAngleTriplets,project,visible,dpr,scale);
  if(V.showDipoles){
    ctx.setTransform(dpr,0,0,dpr,0,0);
    ctx.lineCap='round';
    ctx.lineJoin='round';
    for(const bond of V.bonds){
      const a=P[bond.a],b=P[bond.b];
      if(!a||!b||!visible(a)||!visible(b))continue;
      const ea=PAULING[a.a.el],eb=PAULING[b.a.el];
      if(ea===undefined||eb===undefined)continue;
      const deltaEN=Math.abs(ea-eb);
      if(deltaEN<.05)continue;
      const positive=ea<eb?a:b,negative=ea<eb?b:a;
      const p0=project(positive),p1=project(negative),dx=p1.x-p0.x,dy=p1.y-p0.y,pixelLen=Math.hypot(dx,dy);
      if(pixelLen<12)continue;
      const ux=dx/pixelLen,uy=dy/pixelLen,px=-uy,py=ux;
      const endInset=Math.min(pixelLen*.14,12);
      const tx=p0.x+ux*endInset,ty=p0.y+uy*endInset;
      const hx=p1.x-ux*endInset,hy=p1.y-uy*endInset;
      const arrowLen=Math.hypot(hx-tx,hy-ty);
      const head=Math.min(12,arrowLen*.55,Math.max(5.5,arrowLen*.24)),shaftW=Math.min(4.5,2.4+deltaEN*.75);
      const shaftEndX=hx-ux*head,shaftEndY=hy-uy*head;
      // Halo branco + contorno escuro mantêm o vetor legível em fundos e cores MEP variados.
      ctx.strokeStyle='rgba(0,0,0,.9)';
      ctx.lineWidth=shaftW+5.4;
      ctx.beginPath();
      ctx.moveTo(tx,ty);
      ctx.lineTo(shaftEndX,shaftEndY);
      ctx.stroke();
      ctx.strokeStyle='rgba(255,255,255,.98)';
      ctx.lineWidth=shaftW+2.5;
      ctx.beginPath();
      ctx.moveTo(tx,ty);
      ctx.lineTo(shaftEndX,shaftEndY);
      ctx.stroke();
      ctx.strokeStyle='#ffd84a';
      ctx.lineWidth=shaftW;
      ctx.beginPath();
      ctx.moveTo(tx,ty);
      ctx.lineTo(shaftEndX,shaftEndY);
      ctx.stroke();
      ctx.fillStyle='#ffd84a';
      ctx.strokeStyle='rgba(0,0,0,.92)';
      ctx.lineWidth=2.8;
      ctx.beginPath();
      ctx.moveTo(hx,hy);
      ctx.lineTo(hx-ux*head+px*head*.58,hy-uy*head+py*head*.58);
      ctx.lineTo(hx-ux*head-px*head*.58,hy-uy*head-py*head*.58);
      ctx.closePath();
      ctx.fill();
      ctx.stroke();
      ctx.strokeStyle='rgba(255,255,255,.98)';
      ctx.lineWidth=1;
      ctx.stroke();
      if(arrowLen>=15){
        const qx=tx-ux*5,qy=ty-uy*5;
        ctx.beginPath();
        ctx.arc(qx,qy,5.2,0,2*PI);
        ctx.fillStyle='#fff';
        ctx.fill();
        ctx.lineWidth=2;
        ctx.strokeStyle='rgba(0,0,0,.9)';
        ctx.stroke();
        ctx.font='bold 10px system-ui';
        ctx.textAlign='center';
        ctx.textBaseline='middle';
        ctx.fillStyle='#111';
        ctx.fillText('+',qx,qy+.2);
      }
    }
  }
  if(V.labels){
    ctx.setTransform(dpr,0,0,dpr,0,0);
    ctx.font=`bold ${Math.max(10,Math.min(18,scale*.45))}px system-ui`;
    ctx.textAlign='center';
    ctx.textBaseline='middle';
    ctx.lineWidth=3;
    ctx.strokeStyle='rgba(0,0,0,.7)';
    ctx.fillStyle='#fff';
    for(const p of P){if(!visible(p))continue;
      const q=project(p);
      ctx.strokeText(p.a.el,q.x,q.y);
      ctx.fillText(p.a.el,q.x,q.y);
    }
  }
}
function drawPotentialLegendOnCanvas(target){
  const ctx=target.context,dpr=target.dpr||1,W=target.w;
  const width=Math.min(220,W<=360?W-116:W-20),height=76,pad=9,x=W-width-10,y=10;
  if(width<150)return;
  const right=x+width-pad,barX=x+pad,barY=y+42,barW=width-pad*2,barH=12;
  ctx.setTransform(dpr,0,0,dpr,0,0);
  ctx.beginPath();
  ctx.moveTo(x+8,y);
  ctx.lineTo(x+width-8,y);
  ctx.quadraticCurveTo(x+width,y,x+width,y+8);
  ctx.lineTo(x+width,y+height-8);
  ctx.quadraticCurveTo(x+width,y+height,x+width-8,y+height);
  ctx.lineTo(x+8,y+height);
  ctx.quadraticCurveTo(x,y+height,x,y+height-8);
  ctx.lineTo(x,y+8);
  ctx.quadraticCurveTo(x,y,x+8,y);
  ctx.closePath();
  ctx.fillStyle='rgba(18,23,31,.88)';
  ctx.fill();
  ctx.strokeStyle='rgba(255,255,255,.13)';
  ctx.lineWidth=1;
  ctx.stroke();
  ctx.fillStyle='#f5f7fa';
  ctx.textAlign='left';
  ctx.textBaseline='alphabetic';
  ctx.font='600 11px system-ui';
  ctx.fillText('Potencial eletrostático',barX,y+19);
  ctx.font='10px system-ui';
  ctx.fillText('(kcal·mol⁻¹·e⁻¹)',barX,y+33);
  const gradient=ctx.createLinearGradient(barX,0,barX+barW,0);
  gradient.addColorStop(0,'#d73027');
  gradient.addColorStop(.5,'#ffffff');
  gradient.addColorStop(1,'#4575b4');
  ctx.fillStyle=gradient;
  ctx.fillRect(barX,barY,barW,barH);
  ctx.strokeStyle='rgba(255,255,255,.35)';
  ctx.strokeRect(barX,barY,barW,barH);
  ctx.font='10px system-ui';
  ctx.fillStyle='#f5f7fa';
  ctx.textBaseline='alphabetic';
  ctx.textAlign='left';
  ctx.fillText('−'+V.potScale,barX,y+68);
  ctx.textAlign='center';
  ctx.fillText('0',barX+barW/2,y+68);
  ctx.textAlign='right';
  ctx.fillText('+'+V.potScale,right,y+68);
}
const ptrs=new Map();
const MAX_3D_FPS=60,MIN_3D_FRAME_MS=1000/MAX_3D_FPS;
let lastPinch=null,draw3Queued=0,last3DScreenFrame=0;
function screen3DFrameReady(now){return !last3DScreenFrame||now-last3DScreenFrame>=MIN_3D_FRAME_MS-1.5;}
function queueDraw3(){if(draw3Queued)return;
  const draw=now=>{
    if(!screen3DFrameReady(now)){draw3Queued=requestAnimationFrame(draw);return;}
    draw3Queued=0;last3DScreenFrame=now;draw3Now(false,screen3DTarget);
  };
  draw3Queued=requestAnimationFrame(draw);
}
c3.addEventListener('contextmenu',e=>e.preventDefault());
c3.addEventListener('pointerdown',e=>{c3.setPointerCapture(e.pointerId);
  ptrs.set(e.pointerId,{x:e.clientX,y:e.clientY,btn:e.button,sh:e.shiftKey});
  lastPinch=null;
});
c3.addEventListener('pointermove',e=>{
  const p=ptrs.get(e.pointerId);
  if(!p)return;
  const dx=e.clientX-p.x,dy=e.clientY-p.y;
  p.x=e.clientX;
  p.y=e.clientY;
  if(ptrs.size===2){
    const[q1,q2]=[...ptrs.values()],d=Math.hypot(q1.x-q2.x,q1.y-q2.y),cx=(q1.x+q2.x)/2,cy=(q1.y+q2.y)/2;
    if(lastPinch){V.zoom=Math.max(.2,Math.min(10,V.zoom*d/lastPinch.d));
      V.px+=cx-lastPinch.cx;
      V.py+=cy-lastPinch.cy;
    }
    lastPinch={d,cx,cy};
    queueDraw3();
    return;
  }
  if(p.btn===2||p.btn===1||p.sh){V.px+=dx;
    V.py+=dy;
  }
  else V.R=orth(mul(rot3(dx*.01,dy*.01),V.R));
  queueDraw3();
});
const endP=e=>{ptrs.delete(e.pointerId);
  lastPinch=null;
};
c3.addEventListener('pointerup',endP);
c3.addEventListener('pointercancel',endP);
c3.addEventListener('lostpointercapture',endP);
c3.addEventListener('wheel',e=>{e.preventDefault();
  V.zoom=Math.max(.2,Math.min(10,V.zoom*Math.exp(-normalizedWheelDelta(e)*.0015)));
  queueDraw3();
},{passive:false});
c3.addEventListener('dblclick',()=>{V.R=I3();
  V.zoom=1;
  V.px=V.py=0;
  draw3();
});
c3.addEventListener('keydown',event=>{
  if(event.altKey||event.ctrlKey||event.metaKey)return;
  let handled=true;
  if(event.key==='Home'){
    V.R=I3();V.zoom=1;V.px=V.py=0;
    $('#keyboardStatus3d').textContent='Vista 3D reiniciada.';
  }else if(event.key.startsWith('Arrow')){
    const step=24;
    if(event.shiftKey){
      if(event.key==='ArrowLeft')V.px-=step;
      else if(event.key==='ArrowRight')V.px+=step;
      else if(event.key==='ArrowUp')V.py-=step;
      else V.py+=step;
      $('#keyboardStatus3d').textContent='Vista 3D deslocada.';
    }else{
      const angle=.12,ax=event.key==='ArrowLeft'?-angle:event.key==='ArrowRight'?angle:0,ay=event.key==='ArrowUp'?-angle:event.key==='ArrowDown'?angle:0;
      V.R=orth(mul(rot3(ax,ay),V.R));
      $('#keyboardStatus3d').textContent='Molécula 3D girada.';
    }
  }else if(event.key==='+'||event.key==='='||event.key==='Add'){
    V.zoom=Math.min(10,V.zoom*1.15);$('#keyboardStatus3d').textContent='Zoom aumentado.';
  }else if(event.key==='-'||event.key==='Subtract'){
    V.zoom=Math.max(.2,V.zoom/1.15);$('#keyboardStatus3d').textContent='Zoom reduzido.';
  }else handled=false;
  if(handled){event.preventDefault();draw3();}
});
let raf=0,lastAutoFrame=0;
function loop(now=performance.now()){
  raf=0;
  const rotating=V.auto&&!V.relaxing,vibrating=V.vibrating&&!!vibrationState;
  if(!rotating&&!vibrating){lastAutoFrame=0;
    return;
  }
  if(screen3DFrameReady(now)){
    let shouldDraw=false;
    // A rotação e as vibrações compartilham o limite de 60 quadros por segundo.
    if(rotating){
      const dt=lastAutoFrame?Math.min(50,now-lastAutoFrame):MIN_3D_FRAME_MS;
      V.R=orth(mul(rot3(.00072*dt,0),V.R));
      lastAutoFrame=now;
      shouldDraw=true;
    }
    if(vibrating)shouldDraw=updateVibrationFrame(now)||shouldDraw;
    if(shouldDraw){last3DScreenFrame=now;draw3Now(false,screen3DTarget);}
  }
  if((V.auto&&!V.relaxing)||(V.vibrating&&vibrationState))raf=requestAnimationFrame(loop);
}

/* ================= Geometria 3D ================= */
let t3=0,tRelax3D=0,autoRotationAfterRelax=null;
function setRelaxing(active){
  if(active){
    if(autoRotationAfterRelax===null)autoRotationAfterRelax=V.auto;
    V.relaxing=true;
    V.auto=false;
    if(raf)cancelAnimationFrame(raf);
    raf=0;
    lastAutoFrame=0;
  }else{
    V.relaxing=false;
    if(autoRotationAfterRelax!==null){V.auto=autoRotationAfterRelax;
      autoRotationAfterRelax=null;
    }
    if(V.auto&&!raf){lastAutoFrame=0;
      loop();
    }
  }
}
function schedule3D(){
  clearTimeout(t3);
  t3=0;
  clearTimeout(tRelax3D);
  tRelax3D=0;
  cancelActiveCalculation('Cálculo geométrico substituído.');
  if(V.relaxing)setRelaxing(false);
  latest3DRun++;
  geometryTaskStatus='scheduled';
  $('#btnRelax3D').disabled=true;
  setVibrationControlsDisabled(true);
  $('#info3d').textContent='Calculando 3D…';
  t3=setTimeout(()=>run3D(false),220);
}
let latest3DRun=0;
async function run3D(relax=false){
  const t0=performance.now(),runId=++latest3DRun,revision=geomRevision;
  geometryTaskStatus='running';
  setRelaxing(relax);
  if(relax){setVibrationControlsDisabled(true);
  }
  try{
    const stereoWedges=stereoWedgeMap(),atoms=mol.atoms.map(a=>({...a,stereo:a.stereo?{...a.stereo}:null})),atomById=new Map(atoms.map(a=>[a.id,a]));
    for(const[bondId,wedge]of stereoWedges){const bond=mol.bonds.find(b=>b.id===bondId),center=atomById.get(wedge.center);
      if(bond&&center&&center.stereo){center.stereo.wedgeRef=bond.a===center.id?bond.b:bond.a;center.stereo.wedgeSign=wedge.style==='solid'?1:-1;}
    }
    const model={atoms,bonds:mol.bonds.map(b=>({...b}))};
    const seed=relax?last3D:null,m=await Geometry3D.build(model,relax,seed,{
      onPreview:(preview,progress)=>{
        if(runId!==latest3DRun||revision!==geomRevision)return;
        setMol3Preview(preview);
        $('#info3d').textContent='Relaxando geometria 3D… '+progress+'%'+(V.potentialMode?' · MEP recalculado ao final':'');
      }
    });
    if(runId!==latest3DRun)return;
    if(revision!==geomRevision){setRelaxing(false);
      if(last3D)setMol3(last3D);
      else $('#btnRelax3D').disabled=true;
      return;
    }
    setRelaxing(false);
    setMol3(m);
    const summary=m?m.atoms.length+' átomos · '+m.bonds.length+' ligações · '+Math.round(performance.now()-t0)+' ms'+(relax?' · relaxada':''):'';
    $('#info3d').textContent=summary;
  }catch(err){if(err.cancelled||runId!==latest3DRun)return;
    setRelaxing(false);
    console.error(err);
    if(!relax)setMol3(null);
    else{
      $('#btnRelax3D').disabled=!last3D;
      setVibrationControlsDisabled(!last3D);
    }
    const msg=err&&err.message||'Erro ao gerar 3D';
    $('#info3d').textContent=msg;
    toast(msg);
  }finally{
    if(runId===latest3DRun)geometryTaskStatus='idle';
  }
}

/* ================= Carregar estruturas ================= */
/* Módulo interno: importação de SMILES e validação do grafo. */
function parseSMILES(s){return parseSMILESCore(s,normalizeNonStereogenicTetrahedralMarks);}
const MoleculeIO=Object.freeze({
  parseSMILES,
  validateGraph
});
function loadGraph(g,metadata=null){
  MoleculeIO.validateGraph(g);
  pushUndo();
  V.R=I3();V.zoom=1;V.px=V.py=0;
  mol={atoms:[],bonds:[],nid:1};
  const ids=g.atoms.map(a=>{const q=a.q||0;
    const t={id:mol.nid++,el:a.el,x:a.x,y:a.y,q,qManual:!!a.qManual||(!a.qAuto&&q!==0),qAuto:!!a.qAuto,stereo:null};
    if(Number.isInteger(a.hx))t.hExplicit=a.hx;
    mol.atoms.push(t);
    return t.id;
  });
  g.atoms.forEach((a,i)=>{if(a.stereo)mol.atoms[i].stereo={parity:a.stereo.parity,refs:a.stereo.refs.map(r=>r===null?null:ids[r])};});
  for(const b of g.bonds){const t={id:mol.nid++,a:ids[b.a],b:ids[b.b],o:b.o};
    if(b.dir){t.dir=b.dir;t.dirFrom=ids[b.dirFrom];}
    if(b.stereoStyle&&['solid','hashed'].includes(b.stereoStyle)&&Number.isInteger(b.stereoFrom)){t.stereoStyle=b.stereoStyle;t.stereoFrom=ids[b.stereoFrom];}
    mol.bonds.push(t);
  }
  changed({refreshInfo:false});
  moleculeMetadata=metadata?{...metadata,signature:moleculeGraphSignature()}:null;
  updateInfo2D();
  view.r=0;
  fitView();
  draw2D();
}
async function loadParsedSMILESGraph(g,metadata=null){
  const randomSeed=moleculeSeed(g.atoms,g.bonds);
  const taskId=++layoutTaskId;
  layoutTaskStatus='running';
  cancelPending3DForLayout();
  let pos;
  try{pos=await runLocalCalculation('layout',{atoms:g.atoms,bonds:g.bonds,randomSeed});}
  catch(error){if(taskId===layoutTaskId)layoutTaskStatus='idle';
    throw error;
  }
  if(taskId!==layoutTaskId)return;
  layoutTaskStatus='idle';
  loadGraph({atoms:g.atoms.map((a,i)=>({el:a.el,q:a.q,hx:a.hx,stereo:a.stereo,x:pos[i].x,y:pos[i].y})),bonds:g.bonds},metadata);
}
async function loadSMILES(s,metadata=null){
  if(typeof s!=='string')throw new Error('O SMILES deve ser texto.');
  if(s.length>MAX_SEARCH_CHARS)throw new Error('A entrada excede o limite de '+MAX_SEARCH_CHARS+' caracteres.');
  return loadParsedSMILESGraph(MoleculeIO.parseSMILES(s),metadata);
}
async function cleanUp(){
  if(!mol.atoms.length)return;
  if(mol.atoms.length>MAX_LAYOUT_ATOMS)return toast('A reorganização 2D está limitada a '+MAX_LAYOUT_ATOMS+' átomos.');
  const idx=new Map(mol.atoms.map((a,i)=>[a.id,i]));
  const atoms=mol.atoms.map(({el,q})=>({el,q})),bonds=mol.bonds.map(b=>{const t={a:idx.get(b.a),b:idx.get(b.b),o:b.o};
    if(b.dir){t.dir=b.dir;t.dirFrom=idx.get(b.dirFrom);}
    return t;
  });
  const revision=geomRevision,randomSeed=moleculeSeed(mol.atoms,mol.bonds),taskId=++layoutTaskId;
  layoutTaskStatus='running';
  cancelPending3DForLayout();
  let pos;
  try{pos=await runLocalCalculation('layout',{atoms,bonds,randomSeed});}
  catch(error){if(taskId===layoutTaskId)layoutTaskStatus='idle';
    throw error;
  }
  if(revision!==geomRevision||taskId!==layoutTaskId)return;
  layoutTaskStatus='idle';
  pushUndo();
  mol.atoms.forEach((a,i)=>{a.x=pos[i].x;
    a.y=pos[i].y;
  });
  clearManualStereoWedges();
  changed({reindexStructure:false});
  fitView();
  draw2D();
}

function cancelPending3DForLayout(){
  if(V.relaxing)setRelaxing(false);
  clearTimeout(t3);
  t3=0;
  clearTimeout(tRelax3D);
  tRelax3D=0;
  latest3DRun++;
  geometryTaskStatus='idle';
}

/* ================= Biblioteca interna ================= */
const LIB=[
  /* Substâncias inorgânicas, íons e sais */
  [["ácido cianídrico","hydrogen cyanide","HCN"],"C#N"],
  [["ácido clorídrico","hcl","hydrochloric acid"],"Cl"],
  [["ácido fosfórico","phosphoric acid"],"OP(O)(O)=O"],
  [["ácido nítrico","nitric acid"],"O[N+](=O)[O-]"],
  [["ácido sulfúrico","sulfuric acid"],"OS(=O)(=O)O"],
  [["água","water","h2o"],"O"],
  [["amônia","ammonia"],"N"],
  [["bicarbonato","íon bicarbonato","bicarbonate"],"O=C([O-])O"],
  [["bicarbonato de sódio","sodium bicarbonate"],"[Na+].O=C([O-])O"],
  [["brometo de potássio","potassium bromide"],"[K+].[Br-]"],
  [["carbonato","íon carbonato","carbonate"],"O=C([O-])[O-]"],
  [["carbonato de cálcio","calcium carbonate"],"[Ca+2].O=C([O-])[O-]"],
  [["cloreto de amônio","ammonium chloride"],"[NH4+].[Cl-]"],
  [["cloreto de sódio","sal de cozinha","sodium chloride","nacl"],"[Na+].[Cl-]"],
  [["dióxido de carbono","co2","carbon dioxide"],"O=C=O"],
  [["dióxido de enxofre","sulfur dioxide"],"O=S=O"],
  [["dissulfeto de carbono","carbon disulfide"],"S=C=S"],
  [["íon amônio","amônio","ammonium"],"[NH4+]"],
  [["íon hidrônio","hidrônio","hydronium"],"[OH3+]"],
  [["íon hidróxido","hidróxido","hydroxide"],"[OH-]"],
  [["nitrogênio","nitrogen","N2"],"N#N"],
  [["oxigênio","oxygen","O2"],"O=O"],
  [["pentacloreto de fósforo","phosphorus pentachloride"],"ClP(Cl)(Cl)(Cl)Cl"],
  [["peróxido de hidrogênio","água oxigenada","hydrogen peroxide"],"OO"],
  [["sulfeto de hidrogênio","hydrogen sulfide"],"S"],
  [["trióxido de enxofre","sulfur trioxide"],"O=S(=O)=O"],
  /* Hidrocarbonetos e derivados aromáticos */
  [["acetanilida","acetanilide"],"CC(=O)Nc1ccccc1"],
  [["acetofenona","acetophenone"],"CC(=O)c1ccccc1"],
  [["adamantano","adamantane"],"C1C2CC3CC1CC(C2)C3"],
  [["benzonitrila","benzonitrile"],"N#Cc1ccccc1"],
  [["bifenila","biphenyl"],"c1ccccc1-c1ccccc1"],
  [["catecol","pirocatecol","catechol"],"Oc1ccccc1O"],
  [["cloreto de benzila","benzyl chloride"],"ClCc1ccccc1"],
  [["estireno","vinilbenzeno","styrene"],"C=Cc1ccccc1"],
  [["fenilacetileno","phenylacetylene"],"C#Cc1ccccc1"],
  [["m-cresol","3-metilfenol"],"Cc1cccc(O)c1"],
  [["naftaleno","naphthalene"],"C1=CC=C2C=CC=CC2=C1"],
  [["o-cresol","2-metilfenol"],"Cc1ccccc1O"],
  [["p-cresol","4-metilfenol"],"Cc1ccc(O)cc1"],
  /* Heterociclos */
  [["1,4-dioxano","dioxane","1,4-dioxane"],"C1COCCO1"],
  [["furano","furan"],"C1=COC=C1"],
  [["imidazol","imidazole"],"c1ncc[nH]1"],
  [["indol","indole"],"C1=CC=C2C(=C1)C=CN2"],
  [["piridina","pyridine"],"C1=CC=NC=C1"],
  [["pirimidina","pyrimidine"],"c1cncnc1"],
  [["pirrol","pyrrole"],"C1=CNC=C1"],
  [["tiofeno","thiophene"],"C1=CSC=C1"],
  /* Compostos oxigenados, sulfurados e ácidos carboxílicos */
  [["ácido adípico","adipic acid"],"O=C(O)CCCCC(=O)O"],
  [["ácido cítrico","citric acid"],"O=C(O)CC(O)(CC(=O)O)C(=O)O"],
  [["ácido málico","malic acid"],"O=C(O)CC(O)C(=O)O"],
  [["ácido malônico","malonic acid"],"O=C(O)CC(=O)O"],
  [["ácido oxálico","oxalic acid"],"O=C(O)C(=O)O"],
  [["ácido succínico","succinic acid"],"O=C(O)CCC(=O)O"],
  [["dmso","dimetilsulfóxido"],"CS(C)=O"],
  /* Fármacos e moléculas bioativas */
  [["(S)-nicotina","nicotina","nicotine","(S)-nicotine"],"CN1CCC[C@H]1C2=CN=CC=C2"],
  [["aspirina","ácido acetilsalicílico","aspirin"],"CC(=O)OC1=CC=CC=C1C(=O)O"],
  [["cafeína","caffeine"],"CN1C=NC2=C1C(=O)N(C(=O)N2C)C"],
  [["dopamina","dopamine"],"NCCC1=CC(O)=C(O)C=C1"],
  [["ibuprofeno","ibuprofen"],"CC(C)CC1=CC=C(C=C1)C(C)C(=O)O"],
  [["paracetamol","acetaminophen"],"CC(=O)NC1=CC=C(O)C=C1"],
  /* Biomoléculas: aminoácidos, açúcares e bases nitrogenadas */
  [["ácido aspártico","ácido L-aspártico","aspartic acid","L-aspartic acid"],"N[C@@H](CC(=O)O)C(=O)O"],
  [["ácido glutâmico","ácido L-glutâmico","glutamic acid","L-glutamic acid"],"N[C@@H](CCC(=O)O)C(=O)O"],
  [["adenina","adenine"],"NC1=NC=NC2=C1N=CN2"],
  [["arginina","L-arginina","arginine","L-arginine"],"N[C@@H](CCCNC(N)=N)C(=O)O"],
  [["asparagina","L-asparagina","asparagine","L-asparagine"],"C([C@@H](C(=O)O)N)C(=O)N"],
  [["cisteína","L-cisteína","cysteine","L-cysteine"],"N[C@@H](CS)C(=O)O"],
  [["citosina","cytosine"],"NC1=NC(=O)NC=C1"],
  [["fenilalanina","L-fenilalanina","phenylalanine","L-phenylalanine"],"N[C@@H](CC1=CC=CC=C1)C(=O)O"],
  [["glicose","D-glicose","glucose","D-glucose"],"C([C@@H]1[C@H]([C@@H]([C@H](C(O1)O)O)O)O)O"],
  [["glutamina","L-glutamina","glutamine","L-glutamine"],"C(CC(=O)N)[C@@H](C(=O)O)N"],
  [["guanina","guanine"],"NC1=NC2=C(N=CN2)C(=O)N1"],
  [["histidina","L-histidina","histidine","L-histidine"],"N[C@@H](CC1=CN=CN1)C(=O)O"],
  [["isoleucina","L-isoleucina","isoleucine","L-isoleucine"],"CC[C@H](C)[C@@H](C(=O)O)N"],
  [["leucina","L-leucina","leucine","L-leucine"],"N[C@@H](CC(C)C)C(=O)O"],
  [["lisina","L-lisina","lysine","L-lysine"],"N[C@@H](CCCCN)C(=O)O"],
  [["metionina","L-metionina","methionine","L-methionine"],"CSCC[C@@H](C(=O)O)N"],
  [["prolina","L-prolina","proline","L-proline"],"O=C(O)[C@@H]1CCCN1"],
  [["serina","L-serina","serine","L-serine"],"N[C@@H](CO)C(=O)O"],
  [["timina","thymine"],"CC1=CNC(=O)NC1=O"],
  [["tirosina","L-tirosina","tyrosine","L-tyrosine"],"N[C@@H](CC1=CC=C(O)C=C1)C(=O)O"],
  [["treonina","L-treonina","threonine","L-threonine"],"C[C@H]([C@@H](C(=O)O)N)O"],
  [["triptofano","L-triptofano","tryptophan","L-tryptophan"],"C1=CC=C2C(=C1)C(=CN2)C[C@@H](C(=O)O)N"],
  [["uracila","uracil"],"O=C1NC=CC(=O)N1"],
  [["ureia","urea"],"NC(N)=O"],
  [["valina","L-valina","valine","L-valine"],"CC(C)[C@H](N)C(=O)O"],
  [["β-D-2-desoxirribofuranose","desoxirribose","2-desoxirribose","deoxyribose","2-deoxyribose","beta-D-2-deoxyribose"],"C1[C@@H]([C@@H](CO)O[C@H]1O)O"],
  [["β-D-fructopiranose","frutose","D-frutose","fructose","D-fructose","beta-D-fructopyranose"],"C1[C@H]([C@H]([C@@H]([C@](O1)(CO)O)O)O)O"],
  [["β-D-ribofuranose","ribose","D-ribose","beta-D-ribose"],"C([C@@H]1[C@H]([C@H]([C@@H](O1)O)O)O)O"],
];
const IUPAC_NAMES=Object.freeze({
  agua:'oxidano',propeno:'prop-1-eno',propadieno:'propa-1,2-dieno',butadieno:'buta-1,3-dieno',
  benzeno:'benzeno',tolueno:'metilbenzeno',fenol:'fenol',anilina:'benzenamina',naftaleno:'naftaleno',
  piridina:'piridina',indol:'1H-indol',furano:'furano',tiofeno:'tiofeno',pirrol:'1H-pirrol',tetrahidrofurano:'oxolano',
  isopropanol:'propan-2-ol',etilenoglicol:'etano-1,2-diol',glicerol:'propano-1,2,3-triol',
  formaldeido:'metanal',acetaldeido:'etanal',acetona:'propan-2-ona',
  'acido formico':'ácido metanoico','acido acetico':'ácido etanoico','acetato de etila':'etanoato de etila',
  'eter dietilico':'etoxietano','acido benzoico':'ácido benzoico','acido latico':'ácido 2-hidroxipropanoico',
  'acido citrico':'ácido 2-hidroxipropano-1,2,3-tricarboxílico',
  amonia:'azano',metilamina:'metanamina',trimetilamina:'N,N-dimetilmetanamina',ureia:'ureia',
  glicina:'ácido 2-aminoetanoico',alanina:'ácido (2S)-2-aminopropanoico',
  'dioxido de carbono':'dióxido de carbono','peroxido de hidrogenio':'peróxido de hidrogênio',
  'sulfeto de hidrogenio':'sulfano','acido sulfurico':'ácido sulfúrico','acido nitrico':'ácido nítrico',
  'acido fosforico':'ácido fosfórico','acido cloridrico':'cloreto de hidrogênio',cloroformio:'triclorometano',
  dmso:'metilsulfinilmetano','cloreto de sodio':'cloreto de sódio',adamantano:'adamantano',
  aspirina:'ácido 2-(acetiloxi)benzoico',paracetamol:'N-(4-hidroxifenil)etanamida',
  ibuprofeno:'ácido 2-[4-(2-metilpropil)fenil]propanoico',cafeina:'1,3,7-trimetilpurina-2,6-diona',
  '(s)-nicotina':'3-[(2S)-1-metilpirrolidin-2-il]piridina',dopamina:'4-(2-aminoetil)benzeno-1,2-diol',
  isobutano:'2-metilpropano',isopentano:'2-metilbutano',neopentano:'2,2-dimetilpropano',
  '1-buteno':'but-1-eno','2-buteno':'but-2-eno','1-penteno':'pent-1-eno','2-penteno':'pent-2-eno','1-hexeno':'hex-1-eno',
  '1-butino':'but-1-ino','2-butino':'but-2-ino','1-hexino':'hex-1-ino','2-hexino':'hex-2-ino',
  isopreno:'2-metilbuta-1,3-dieno',etilbenzeno:'etilbenzeno','o-xileno':'1,2-dimetilbenzeno',
  'm-xileno':'1,3-dimetilbenzeno','p-xileno':'1,4-dimetilbenzeno',estireno:'etenilbenzeno',
  cumeno:'propan-2-ilbenzeno',benzaldeido:'benzaldeído','alcool benzilico':'fenilmetanol',anisol:'metoxibenzeno',
  acetofenona:'1-feniletan-1-ona',fenilacetileno:'etinilbenzeno',bifenila:'bifenil',benzonitrila:'benzonitrila',
  'cloreto de benzila':'(clorometil)benzeno','o-cresol':'2-metilfenol','m-cresol':'3-metilfenol','p-cresol':'4-metilfenol',
  '1-propanol':'propan-1-ol','1-butanol':'butan-1-ol','2-butanol':'butan-2-ol',
  'terc-butanol':'2-metilpropan-2-ol','1-pentanol':'pentan-1-ol','1-hexanol':'hexan-1-ol',
  propilenoglicol:'propano-1,2-diol','1,3-propanodiol':'propano-1,3-diol',
  '1,4-butanodiol':'butano-1,4-diol','eter dimetilico':'metoximetano','eter metil-etilico':'metoxietano',
  '1,2-dimetoxietano':'1,2-dimetoxietano','1,4-dioxano':'1,4-dioxano',
  '2-butanona':'butan-2-ona','formiato de metila':'metanoato de metila',
  'acetato de metila':'etanoato de metila','propionato de metila':'propanoato de metila',
  'acido propionico':'ácido propanoico','acido butirico':'ácido butanoico','acido oxalico':'ácido etanodioico',
  'acido malonico':'ácido propanodioico','acido succinico':'ácido butanodioico','acido adipico':'ácido hexanodioico',
  'acido salicilico':'ácido 2-hidroxibenzoico','acido malico':'ácido 2-hidroxibutanodioico',
  'acido piruvico':'ácido 2-oxopropanoico','benzoato de metila':'benzoato de metila',
  'benzoato de etila':'benzoato de etila','salicilato de metila':'2-hidroxibenzoato de metila',
  'formiato de etila':'metanoato de etila',acetamida:'etanamida',propanamida:'propanamida',
  acetanilida:'N-feniletanamida',catecol:'benzeno-1,2-diol',resorcinol:'benzeno-1,3-diol',
  hidroquinona:'benzeno-1,4-diol',vanilina:'4-hidroxi-3-metoxibenzaldeído',
  nitrogenio:'dinitrogênio',oxigenio:'dioxigênio','acido cianidrico':'cianeto de hidrogênio',
  acetonitrila:'etanonitrila',propionitrila:'propanonitrila',etilamina:'etanamina',
  dimetilamina:'N-metilmetanamina',dietilamina:'N-etiletanamina',trietilamina:'N,N-dietiletanamina',
  pirimidina:'pirimidina',imidazol:'1H-imidazol','ion amonio':'íon amônio','ion hidroxido':'íon hidróxido',
  'ion hidronio':'íon oxônio',bicarbonato:'íon hidrogenocarbonato',carbonato:'íon carbonato',
  'cloreto de amonio':'cloreto de amônio','brometo de potassio':'brometo de potássio',
  'bicarbonato de sodio':'hidrogenocarbonato de sódio','carbonato de calcio':'carbonato de cálcio',
  'dioxido de enxofre':'dióxido de enxofre','trioxido de enxofre':'trióxido de enxofre',
  'dissulfeto de carbono':'dissulfeto de carbono','pentacloreto de fosforo':'pentacloreto de fósforo',
    'tetracloreto de carbono':'tetraclorometano','cloreto de vinila':'cloroeteno'
});
const LIB_ALIASES=Object.freeze([
  /* Sinônimos cujas estruturas o parser IUPAC atual já reconstrói. */
  [["1,2-dibromoetano","1,2-dibromoethane"],"1,2-dibromoetano"],
  [["1,2-dicloroetano","1,2-dichloroethane"],"1,2-dicloroetano"],
  [["1,2-dimetoxietano","dimethoxyethane","glyme"],"1,2-dimetoxietano"],
  [["acetaldeído","acetaldehyde"],"etanal"],
  [["acetamida","acetamide"],"etanamida"],
  [["acetato de etila","ethyl acetate"],"etanoato de etila"],
  [["acetato de metila","methyl acetate"],"etanoato de metila"],
  [["acetona","acetone"],"propan-2-ona"],
  [["acetonitrila","cianeto de metila","acetonitrile"],"etanonitrila"],
  [["ácido acético","acetic acid"],"ácido etanoico"],
  [["ácido benzoico","benzoic acid"],"ácido benzoico"],
  [["ácido butírico","ácido butanoico","butyric acid"],"ácido butanoico"],
  [["ácido fórmico","formic acid"],"ácido metanoico"],
  [["ácido lático","lactic acid"],"ácido 2-hidroxipropanoico"],
  [["ácido pirúvico","pyruvic acid"],"ácido 2-oxopropanoico"],
  [["ácido propiônico","ácido propanoico","propionic acid"],"ácido propanoico"],
  [["ácido salicílico","salicylic acid"],"ácido 2-hidroxibenzoico"],
  [["alanina","L-alanina","alanine","L-alanine"],"ácido (2S)-2-aminopropanoico"],
  [["álcool benzílico","benzyl alcohol"],"fenilmetanol"],
  [["anilina","aniline"],"benzenamina"],
  [["anisol","metoxibenzeno","anisole"],"metoxibenzeno"],
  [["benzaldeído","benzaldehyde"],"benzaldeído"],
  [["benzeno","benzene"],"benzeno"],
  [["benzoato de etila","ethyl benzoate"],"benzoato de etila"],
  [["benzoato de metila","methyl benzoate"],"benzoato de metila"],
  [["butadieno","1,3-butadieno","butadiene"],"buta-1,3-dieno"],
  [["cloreto de vinila","cloroeteno","vinyl chloride"],"cloroeteno"],
  [["clorofórmio","chloroform"],"triclorometano"],
  [["cumeno","isopropilbenzeno","cumene"],"propan-2-ilbenzeno"],
  [["dietilamina","diethylamine"],"N-etiletanamina"],
  [["dimetilamina","dimethylamine"],"N-metilmetanamina"],
  [["eteno","etileno","ethylene"],"eteno"],
  [["éter dietílico","diethyl ether"],"etoxietano"],
  [["éter dimetílico","dimethyl ether"],"metoximetano"],
  [["éter metil-etílico","methoxyethane","ethyl methyl ether"],"metoxietano"],
  [["etilamina","ethylamine"],"etanamina"],
  [["etilenoglicol","ethylene glycol"],"etano-1,2-diol"],
  [["etino","acetileno","acetylene"],"etino"],
  [["fenol","phenol"],"fenol"],
  [["formaldeído","formaldehyde"],"metanal"],
  [["formiato de etila","ethyl formate"],"metanoato de etila"],
  [["formiato de metila","methyl formate"],"metanoato de metila"],
  [["glicerol","glicerina","glycerol"],"propano-1,2,3-triol"],
  [["glicina","glycine"],"ácido 2-aminoetanoico"],
  [["hidroquinona","1,4-dihidroxibenzeno","hydroquinone"],"1,4-dihidroxibenzeno"],
  [["isobutano","2-metilpropano","isobutane"],"2-metilpropano"],
  [["isopentano","2-metilbutano","isopentane"],"2-metilbutano"],
  [["isopreno","isoprene"],"2-metilbuta-1,3-dieno"],
  [["isopropanol","2-propanol"],"propan-2-ol"],
  [["m-xileno","1,3-dimetilbenzeno","m-xylene"],"1,3-dimetilbenzeno"],
  [["metilamina","methylamine"],"metanamina"],
  [["neopentano","2,2-dimetilpropano","neopentane"],"2,2-dimetilpropano"],
  [["o-xileno","1,2-dimetilbenzeno","o-xylene"],"1,2-dimetilbenzeno"],
  [["p-xileno","1,4-dimetilbenzeno","p-xylene"],"1,4-dimetilbenzeno"],
  [["propadieno","aleno","allene"],"propa-1,2-dieno"],
  [["propeno","propileno","propene"],"prop-1-eno"],
  [["propilenoglicol","1,2-propanodiol","propylene glycol"],"propano-1,2-diol"],
  [["propionato de metila","methyl propanoate"],"propanoato de metila"],
  [["propionitrila","propanonitrila","propionitrile"],"propanonitrila"],
  [["resorcinol","1,3-dihidroxibenzeno"],"1,3-dihidroxibenzeno"],
  [["salicilato de metila","methyl salicylate"],"2-hidroxibenzoato de metila"],
  [["terc-butanol","tert-butanol","2-metil-2-propanol"],"2-metilpropan-2-ol"],
  [["tetrahidrofurano","thf"],"oxolano"],
  [["tolueno","toluene"],"metilbenzeno"],
  [["trietilamina","triethylamine"],"N,N-dietiletanamina"],
  [["trimetilamina","trimethylamine"],"N,N-dimetilmetanamina"],
  [["vanilina","vanillin"],"4-hidroxi-3-metoxibenzaldeído"],
]);
const NAME_TO_IUPAC=Object.freeze(Object.fromEntries([
  ...Object.entries(IUPAC_NAMES),
  ...LIB_ALIASES.flatMap(([aliases,iupac])=>aliases.map(alias=>[norm(alias),iupac]))
]));
function isSmilesTokenSequence(text){
  const value=text.trim();
  if(!value)return false;
  for(let i=0;i<value.length;){
    const c=value[i];
    if(c==='['){const end=value.indexOf(']',i+1);if(end<0)return true;i=end+1;continue;}
    if(value.startsWith('Cl',i)||value.startsWith('Br',i)){i+=2;continue;}
    if('BCNOPSFIbcnops'.includes(c)||/[0-9]/.test(c)||'%-=#:()./\\@+'.includes(c)){i++;continue;}
    return false;
  }
  return true;
}
const searchNames=[...new Set([...LIB.flatMap(m=>m[0]),...LIB_ALIASES.flatMap(([aliases])=>aliases),...Object.values(NAME_TO_IUPAC)])];
$('#molList').innerHTML=searchNames.map(name=>`<option value="${escapeMarkup(name)}">`).join('');
function searchMol(q){
  if(q.length>MAX_SEARCH_CHARS){toast('A busca excede o limite de '+MAX_SEARCH_CHARS+' caracteres.');return;}
  const nq=norm(q);
  if(!nq)return;
  const iupac=m=>norm(NAME_TO_IUPAC[norm(m[0][0])]||'');
  const hit=LIB.find(m=>m[0].some(x=>norm(x)===nq))||LIB.find(m=>iupac(m)===nq);
  if(hit){const name=hit[0][0],iupac=NAME_TO_IUPAC[norm(name)]||'';
    loadSMILES(hit[1],{name,iupac}).catch(e=>{if(!e.cancelled)toast('Não foi possível carregar a molécula ('+e.message+')');});
    return;
  }
  const mappedIUPAC=NAME_TO_IUPAC[nq];
  if(mappedIUPAC){
    let mappedGraph=null;
    try{mappedGraph=parseIUPACName(mappedIUPAC);}catch(error){mappedGraph=null;}
    if(mappedGraph){
      loadNamedGraph(mappedGraph,{name:q.trim(),iupac:mappedIUPAC,source:'parsed-name'}).catch(e=>{if(!e.cancelled)toast('Não foi possível interpretar esse nome ('+e.message+')');});
      return;
    }
  }
  let named;
  try{named=parseIUPACName(q);}catch(error){toast('Nome IUPAC inválido: '+error.message);return;}
  if(named){
    loadNamedGraph(named,{name:q.trim(),iupac:q.trim(),source:'parsed-name'}).catch(e=>{if(!e.cancelled)toast('Não foi possível interpretar esse nome ('+e.message+')');});
    return;
  }
  let parsedSMILES=null,smilesError=null;
  try{parsedSMILES=MoleculeIO.parseSMILES(q);}catch(error){smilesError=error;}
  if(parsedSMILES){
    loadParsedSMILESGraph(parsedSMILES).catch(e=>{if(!e.cancelled)toast('Não foi possível carregar esse SMILES ('+e.message+')');});
    return;
  }
  const findPartial=match=>LIB.find(m=>m[0].some(x=>match(norm(x)))||match(iupac(m)));
  const partialHit=nq.length>=3?(findPartial(name=>name.startsWith(nq))||findPartial(name=>name.includes(nq))):null;
  if(partialHit){const name=partialHit[0][0],iupac=NAME_TO_IUPAC[norm(name)]||'';
    toast('Mostrando resultado aproximado: '+name+'.');
    loadSMILES(partialHit[1],{name,iupac}).catch(e=>{if(!e.cancelled)toast('Não foi possível carregar a molécula ('+e.message+')');});
    return;
  }
  const partialAliasHit=nq.length>=3?LIB_ALIASES.find(([aliases,iupac])=>{
    const names=[...aliases,iupac].map(norm);
    return names.some(name=>name.startsWith(nq))||names.some(name=>name.includes(nq));
  }):null;
  if(partialAliasHit){
    const [aliases,iupac]=partialAliasHit,name=aliases[0];
    let aliasGraph=null;
    try{aliasGraph=parseIUPACName(iupac);}catch(error){aliasGraph=null;}
    if(aliasGraph){
      toast('Mostrando resultado aproximado: '+name+'.');
      loadNamedGraph(aliasGraph,{name,iupac,source:'parsed-name'}).catch(e=>{if(!e.cancelled)toast('Não foi possível interpretar esse nome ('+e.message+')');});
      return;
    }
  }
  if(nq.length<3){toast('A busca parcial exige pelo menos 3 caracteres; nenhum resultado exato foi encontrado.');return;}
  if(isSmilesTokenSequence(q))toast('SMILES inválido: '+smilesError.message);
  else toast('“'+q.trim()+'” não foi reconhecido como nome IUPAC nem como SMILES. Confira a raiz, os locantes e o sufixo do nome, ou informe um SMILES como CCO.');
}

const Nomenclature=createNomenclature({ChargeModel,MoleculeIO});
const {parseIUPACName,nameMoleculeIUPAC,canonicalizePrincipalAmineName,normalizeNonStereogenicTetrahedralMarks}=Nomenclature;
function currentIUPACName(signature=moleculeGraphSignature()){
  const metadata=moleculeMetadata&&moleculeMetadata.signature===signature?moleculeMetadata:null;
  if(metadata&&metadata.iupac&&metadata.source!=="parsed-name")return canonicalizePrincipalAmineName(metadata.iupac);
  if(iupacNameCache&&iupacNameCache.signature===signature)return iupacNameCache.name;
  const name=nameMoleculeIUPAC(mol);
  iupacNameCache={signature,name};
  return name;
}
async function loadNamedGraph(g,metadata){
  const parseWarning=g.parseWarning||'';
  MoleculeIO.validateGraph(g);
  const randomSeed=moleculeSeed(g.atoms,g.bonds),taskId=++layoutTaskId;
  layoutTaskStatus='running';cancelPending3DForLayout();
  let pos;
  try{pos=await runLocalCalculation('layout',{atoms:g.atoms,bonds:g.bonds,randomSeed});}
  catch(error){if(taskId===layoutTaskId)layoutTaskStatus='idle';throw error;}
  if(taskId!==layoutTaskId)return;
  layoutTaskStatus='idle';
  loadGraph({atoms:g.atoms.map((a,i)=>({...a,x:pos[i].x,y:pos[i].y})),bonds:g.bonds},metadata);
  if(parseWarning)toast(parseWarning);
}

/* ================= Interface ================= */
function refreshUI(){
  const setPressed=(button,pressed)=>{
    button.classList.toggle('on',pressed);
    button.setAttribute('aria-pressed',String(pressed));
  };
  $$('[data-tool]').forEach(b=>setPressed(b,b.dataset.tool===tool));
  c2.classList.toggle('rotate-view-active',tool==='rotate');
  c2.classList.toggle('chain-tool-active',tool==='chain');
  $$('[data-order]').forEach(b=>setPressed(b,tool==='draw'&&bondStyle==='normal'&&+b.dataset.order===bondOrder));
  $$('[data-bond-style]').forEach(b=>setPressed(b,tool==='draw'&&bondStyle===b.dataset.bondStyle));
  $$('[data-el]').forEach(b=>setPressed(b,tool==='atom'&&b.dataset.el===curEl));
  const moreElActive=tool==='atom'&&!['H','C','N','O'].includes(curEl);
  $('#moreElWrap').classList.toggle('on',moreElActive);
  $('#moreElSymbol').textContent=moreElActive?curEl:'';
  $$('[data-ring]').forEach(b=>setPressed(b,tool==='ring'&&((b.dataset.ring==='b'&&ringSel.arom)||(b.dataset.ring!=='b'&&!ringSel.custom&&!ringSel.arom&&+b.dataset.ring===ringSel.n))));
  $('#ringMenu').value='';
  $('#ringMenuWrap').classList.toggle('on',tool==='ring'&&!ringSel.arom&&(ringSel.custom||ringSel.n!==6));
}
$$('[data-tool]').forEach(b=>b.onclick=()=>{tool=b.dataset.tool;
  refreshUI();
});
$$('[data-order]').forEach(b=>b.onclick=()=>{bondOrder=+b.dataset.order;
  bondStyle='normal';
  tool='draw';
  refreshUI();
});
$$('[data-bond-style]').forEach(b=>b.onclick=()=>{bondStyle=b.dataset.bondStyle;
  bondOrder=1;
  tool='draw';
  refreshUI();
});
$$('[data-el]').forEach(b=>b.onclick=()=>{curEl=b.dataset.el;
  tool='atom';
  refreshUI();
});
$$('[data-ring]').forEach(b=>b.onclick=()=>{const v=b.dataset.ring;
  ringSel=v==='b'?{n:6,arom:true,custom:false}:{n:+v,arom:false,custom:false};
  tool='ring';
  refreshUI();
});
$('#ringMenu').onchange=e=>{
  const value=e.target.value;
  if(!value)return;
  if(value==='custom'){
    $('#ringAtomCount').value=String(ringSel.custom?ringSel.n:8);
    $('#dlgCustomRing').showModal();
    $('#ringAtomCount').focus();
    return;
  }
  ringSel={n:+value,arom:false,custom:false};
  tool='ring';
  refreshUI();
};
$('#dlgCustomRing').addEventListener('close',refreshUI);
$('#btnUseCustomRing').onclick=()=>{
  const input=$('#ringAtomCount'),n=input.valueAsNumber;
  if(!Number.isInteger(n)||n<3||n>MAX_LAYOUT_ATOMS){toast('Informe um número inteiro de 3 a '+MAX_LAYOUT_ATOMS+'.');input.focus();return;}
  ringSel={n,arom:false,custom:true};
  tool='ring';
  $('#dlgCustomRing').close();
  refreshUI();
};
$('#btnExtras').onclick=()=>{
  const button=$('#btnExtras'),panel=$('#extrasPanel'),open=panel.hidden;
  panel.hidden=!open;
  button.setAttribute('aria-expanded',String(open));
  button.classList.toggle('on',open);
};
document.addEventListener('pointerdown',event=>{
  const button=$('#btnExtras'),panel=$('#extrasPanel');
  if(!panel.contains(event.target)&&!button.contains(event.target)){
    panel.hidden=true;
    button.setAttribute('aria-expanded','false');
    button.classList.remove('on');
  }
});
function set3DMenu(name,open){
  const menus={vibration:['btnVibrationMenu','vibrationPanel'],view:['btnViewMenu','viewPanel']};
  for(const [key,[buttonId,panelId]] of Object.entries(menus)){
    const active=key===name&&open,button=$('#'+buttonId),panel=$('#'+panelId);
    panel.hidden=!active;
    button.setAttribute('aria-expanded',String(active));
    button.classList.toggle('on',active);
    if(key==='view'&&!active){
      $('#styleOptions').hidden=true;
      $('#btnStyleMenu').setAttribute('aria-expanded','false');
    }
    if(key==='vibration'&&!active){
      vibrationModeOptions.hidden=true;
      vibrationModeButton.setAttribute('aria-expanded','false');
    }
  }
}
$('#btnVibrationMenu').onclick=()=>set3DMenu('vibration',$('#vibrationPanel').hidden);
$('#btnViewMenu').onclick=()=>set3DMenu('view',$('#viewPanel').hidden);
$$('.panel-switch-button').forEach(link=>link.addEventListener('click',event=>{
  if(!window.matchMedia('(max-width:820px)').matches)return;
  event.preventDefault();
  document.body.classList.toggle('mobile-show-3d',link.getAttribute('href')==='#panel3d');
  scheduleCanvasResize();
}));
document.addEventListener('pointerdown',event=>{
  if(!vibrationModeButton.contains(event.target)&&!vibrationModeOptions.contains(event.target)){
    vibrationModeOptions.hidden=true;
    vibrationModeButton.setAttribute('aria-expanded','false');
  }
  const styleButton=$('#btnStyleMenu'),styleOptions=$('#styleOptions');
  if(!styleButton.contains(event.target)&&!styleOptions.contains(event.target)){
    styleOptions.hidden=true;
    styleButton.setAttribute('aria-expanded','false');
  }
  const menuIds=['vibrationPanel','viewPanel','btnVibrationMenu','btnViewMenu'];
  if(!menuIds.some(id=>$('#'+id).contains(event.target)))set3DMenu(null,false);
});
$('#moreEl').onchange=e=>{if(e.target.value){curEl=e.target.value;
    tool='atom';
    e.target.value='';
    refreshUI();
  }};
$('#btnUndo').onclick=undo;
$('#btnRedo').onclick=redo;
$('#btnClean').onclick=()=>cleanUp().catch(e=>{if(!e.cancelled)toast('Não foi possível reorganizar o desenho ('+e.message+')');});
function copyTextFallback(text){
  const area=document.createElement('textarea');
  area.value=text;
  area.setAttribute('readonly','');
  area.style.cssText='position:fixed;left:-9999px;opacity:0';
  document.body.appendChild(area);
  area.select();
  area.setSelectionRange(0,text.length);
  let ok=false;
  try{ok=document.execCommand('copy');}
  finally{area.remove();}
  return ok;
}
function closeExtrasPanel(){
  const button=$('#btnExtras'),panel=$('#extrasPanel');
  panel.hidden=true;
  button.setAttribute('aria-expanded','false');
  button.classList.remove('on');
}
$('#btnIUPAC').onclick=()=>{
  closeExtrasPanel();
  if(!mol.atoms.length){toast('Desenhe ou carregue uma estrutura primeiro.');return;}
  let name=null;
  try{name=currentIUPACName();}
  catch(e){toast('Não foi possível gerar o nome IUPAC ('+(e.message||'falha inesperada')+').');return;}
  if(!name){toast('Não foi possível gerar um nome dentro do escopo local deste app.');return;}
  const onCopied=()=>toast('Nome IUPAC copiado: '+name);
  const onFailed=()=>{
    if(copyTextFallback(name))onCopied();
    else toast('Não foi possível copiar o nome IUPAC.');
  };
  if(navigator.clipboard&&navigator.clipboard.writeText)navigator.clipboard.writeText(name).then(onCopied,onFailed);
  else onFailed();
};
$('#chkAutoCharge').onchange=e=>{autoFormalCharges=e.target.checked;
  changed();
};
$('#btnClear').onclick=()=>{if(!mol.atoms.length)return;
  pushUndo();
  mol={atoms:[],bonds:[],nid:1};
  changed();
  view.r=0;
  fitView();
  draw2D();
};
const STYLE_NAMES={bs:'Bolas e bastões',sticks:'Bastões',sf:'Esferas (CPK)',wire:'Fios'};
function syncStyleMenu(){
  $('#currentStyle').textContent=STYLE_NAMES[V.style];
  $$('[data-style-choice]').forEach(button=>button.setAttribute('aria-pressed',String(button.dataset.styleChoice===V.style)));
}
$('#btnStyleMenu').onclick=()=>{
  const button=$('#btnStyleMenu'),panel=$('#styleOptions'),open=panel.hidden;
  panel.hidden=!open;
  button.setAttribute('aria-expanded',String(open));
};
$$('[data-style-choice]').forEach(button=>button.onclick=()=>{
  V.style=button.dataset.styleChoice;
  syncStyleMenu();
  $('#styleOptions').hidden=true;
  $('#btnStyleMenu').setAttribute('aria-expanded','false');
  draw3();
});
syncStyleMenu();
$('#btnStereo').onclick=()=>{
  V.stereo=!V.stereo;
  $('#btnStereo').setAttribute('aria-pressed',String(V.stereo));
  if(!V.stereo)stereoRenderTargets.delete(screen3DTarget);
  draw3();
};
$('#chkH').onchange=e=>{V.showH=e.target.checked;
  draw3();
};
$('#chkLab').onchange=e=>{V.labels=e.target.checked;
  draw3();
};
const BG_MODES=['dark','light','gray'],BG_NAMES={dark:'escuro',light:'claro',gray:'cinza'};
function syncBackgroundButton(){
  const button=$('#btnCycleBackground'),mode=V.bg,next=BG_MODES[(BG_MODES.indexOf(mode)+1)%BG_MODES.length];
  const label='Fundo '+BG_NAMES[mode]+'; clique para alternar para '+BG_NAMES[next];
  button.dataset.bg=mode;
  button.title=label;
  button.setAttribute('aria-label',label);
}
$('#btnCycleBackground').onclick=()=>{
  V.bg=BG_MODES[(BG_MODES.indexOf(V.bg)+1)%BG_MODES.length];
  set3DMenu(null,false);
  syncBackgroundButton();
  draw3();
};
syncBackgroundButton();
$('#chkAuto').onchange=e=>{if(V.relaxing){autoRotationAfterRelax=e.target.checked;
    V.auto=false;
    return;
  }V.auto=e.target.checked;
  if(V.auto&&!raf){lastAutoFrame=0;
    loop();
  }else if(!V.auto){lastAutoFrame=0;
    draw3();
  }};
$('#btnReset').onclick=()=>{V.R=I3();
  V.zoom=1;
  V.px=V.py=0;
  draw3();
};
$('#chkPotential').onchange=e=>{if(e.target.checked){$('#chkDipoles').checked=false;
    V.showDipoles=false;
  }setPotentialMode(e.target.checked);
};
$('#chkDipoles').onchange=e=>{V.showDipoles=e.target.checked;
  if(e.target.checked&&$('#chkPotential').checked){$('#chkPotential').checked=false;
    setPotentialMode(false);
  }else draw3();
};
$('#chkAngles').onchange=e=>{V.showBondAngles=e.target.checked;
  V.bondAngleTriplets=V.showBondAngles?buildBondAngleTriplets(V.atoms,V.bonds):[];
  draw3();
};
vibrationModeButton.onclick=()=>{
  const open=vibrationModeOptions.hidden;
  vibrationModeOptions.hidden=!open;
  vibrationModeButton.setAttribute('aria-expanded',String(open));
};
$$('[data-vibration-mode]').forEach(button=>button.onclick=()=>{
  const mode=button.dataset.vibrationMode;
  setVibrationMode(mode);
  if(mode==='off'){stopVibrations(true);return;}
  if(V.vibrating){if(vibrationState)restartVibrationFrame();return;}
  startVibrations();
});
syncVibrationMenu();
setVibrationControlsDisabled(true);
$('#potScale').oninput=e=>{V.potScale=+e.target.value;
  updatePotentialColors();
  draw3();
};
$('#potDielectric').onchange=e=>{V.potDielectric=+e.target.value;
  updatePotentialColors();
  draw3();
};
$('#btnRelax3D').onclick=()=>{if(!last3D)return;
  if(V.vibrating)stopVibrations(true);
  clearTimeout(t3);
  t3=0;
  clearTimeout(tRelax3D);
  latest3DRun++;
  geometryTaskStatus='scheduled';
  setRelaxing(true);
  $('#btnRelax3D').disabled=true;
  $('#info3d').textContent='Relaxando geometria 3D (até 10 s)…';
  tRelax3D=setTimeout(()=>{tRelax3D=0;run3D(true);},20);
};
$('#searchForm').onsubmit=e=>{e.preventDefault();
  const q=$('#search').value.trim();
  if(q)searchMol(q);
};
$$('dialog .close').forEach(b=>b.onclick=()=>b.closest('dialog').close());
$('#btnCredits').onclick=()=>$('#dlgCredits').showModal();
function dl(name,data,type){
  const b=data instanceof Blob?data:new Blob([data],{type:type||'text/plain'});
  const a=document.createElement('a');
  a.href=URL.createObjectURL(b);
  a.download=name;
  document.body.appendChild(a);
  a.click();
  setTimeout(()=>{URL.revokeObjectURL(a.href);
    a.remove();
  },5000);
}
const svgNumber=value=>Number.isFinite(value)?String(Math.round(value*1000)/1000):'0';
function create2DSvg({width=S2.w,height=S2.h,pixelWidth=c2.width,pixelHeight=c2.height}={}){
  const W=width,H=height;
  if(!W||!H)throw new Error('O editor 2D ainda não está pronto.');
  if(!mol.atoms.length)throw new Error('Desenhe ou busque uma molécula antes de exportar.');
  const fs=labelFontSize(),parts=[];
  const line=(x1,y1,x2,y2,width)=>parts.push('<line x1="'+svgNumber(x1)+'" y1="'+svgNumber(y1)+'" x2="'+svgNumber(x2)+'" y2="'+svgNumber(y2)+'" stroke="#222" stroke-width="'+svgNumber(width)+'" stroke-linecap="round"/>');
  const stereoWedges=stereoWedgeMap();
  for(const b of mol.bonds){
    for(const primitive of bondGeometry(b,fs,stereoWedges.get(b.id))){
      if(primitive.type==='fill'){
        const p=primitive.points;
        parts.push('<path d="M '+svgNumber(p[0][0])+' '+svgNumber(p[0][1])+' L '+svgNumber(p[1][0])+' '+svgNumber(p[1][1])+' L '+svgNumber(p[2][0])+' '+svgNumber(p[2][1])+' Z" fill="#222"/>');
      }else line(primitive.x1,primitive.y1,primitive.x2,primitive.y2,primitive.width);
    }
  }
  for(const atom of mol.atoms){
    if(!hasLabel(atom))continue;
    const[x,y]=toS(atom.x,atom.y);
    for(const run of labelLayout(atom,x,y,fs)){
      const anchor=run.align==='center'?'middle':run.align==='left'?'start':'end';
      parts.push('<text x="'+svgNumber(run.x)+'" y="'+svgNumber(run.y)+'" fill="'+escapeMarkup(run.color)+'" font-family="system-ui,sans-serif" font-size="'+svgNumber(run.size)+'" font-weight="600" text-anchor="'+anchor+'" dominant-baseline="central">'+escapeMarkup(run.text)+'</text>');
    }
  }
  return '<svg xmlns="http://www.w3.org/2000/svg" width="'+svgNumber(pixelWidth)+'" height="'+svgNumber(pixelHeight)+'" viewBox="0 0 '+svgNumber(W)+' '+svgNumber(H)+'" role="img" aria-label="Estrutura molecular 2D"><title>Estrutura molecular 2D</title><rect width="100%" height="100%" fill="#fff"/>'+parts.join('')+'</svg>';
}
function create2DSvgForExport(){
  const width=Math.max(320,S2.w||800),height=Math.max(240,S2.h||600),scale=Math.max(1,Math.min(2,4096/Math.max(width,height)));
  const saved={w:S2.w,h:S2.h,s:view.s,x:view.x,y:view.y,r:view.r,pending:viewFitPending};
  S2.w=width;S2.h=height;
  try{
    fitView(true);
    return create2DSvg({width,height,pixelWidth:Math.round(width*scale),pixelHeight:Math.round(height*scale)});
  }finally{
    S2.w=saved.w;S2.h=saved.h;view.s=saved.s;view.x=saved.x;view.y=saved.y;view.r=saved.r;viewFitPending=saved.pending;
  }
}
function download2DSvg(){
  try{dl('molecula-2d.svg',create2DSvgForExport(),'image/svg+xml;charset=utf-8');}
  catch(error){console.error(error);toast(error.message||'Não foi possível exportar o SVG 2D.');}
}
function downloadCanvasPng(canvas,name){
  try{canvas.toBlob(blob=>{
    if(!blob){toast('Não foi possível exportar a imagem PNG.');
      return;
    }
    dl(name,blob,'image/png');
  },'image/png');
  }catch(error){console.error(error);
    toast('Não foi possível exportar a imagem PNG.');
  }
}
function download2DPng(){
  let svg;
  try{svg=create2DSvgForExport();}
  catch(error){console.error(error);toast(error.message||'Não foi possível preparar a imagem 2D.');return;}
  const url=URL.createObjectURL(new Blob([svg],{type:'image/svg+xml;charset=utf-8'})),image=new Image();
  image.onload=()=>{
    try{
      const canvas=document.createElement('canvas');
      canvas.width=image.naturalWidth||1600;canvas.height=image.naturalHeight||1200;
      const context=canvas.getContext('2d',{alpha:false});
      if(!context)throw new Error('Não foi possível criar o canvas de exportação.');
      context.fillStyle='#fff';context.fillRect(0,0,canvas.width,canvas.height);
      context.drawImage(image,0,0,canvas.width,canvas.height);
      downloadCanvasPng(canvas,'molecula-2d.png');
    }catch(error){console.error(error);toast(error.message||'Não foi possível exportar o PNG 2D.');}
    finally{URL.revokeObjectURL(url);}
  };
  image.onerror=()=>{URL.revokeObjectURL(url);toast('Não foi possível renderizar a estrutura 2D para PNG.');};
  image.src=url;
}
function downloadHighQuality3DPng(name){
  if(geometryTaskStatus!=='idle'){
    toast('Aguarde o cálculo da geometria 3D.');
    return;
  }
  if(!last3D){
    toast('Nenhum modelo 3D disponível para exportar.');
    return;
  }
  let exportCanvas=null,renderError=null;
  const exportWidth=S3.w||800,exportHeight=S3.h||600,exportDpr=S3.dpr||window.devicePixelRatio||1;
  const savedWidth=Math.max(1,Math.round(exportWidth*exportDpr)),savedHeight=Math.max(1,Math.round(exportHeight*exportDpr));
  const scale=Math.max(1,Math.min(2,MAX_3D_EXPORT_RASTER/Math.max(savedWidth,savedHeight,1)));
  try{
    const target=create3DRenderTarget(
      savedWidth*scale,savedHeight*scale,exportWidth,exportHeight,exportDpr*scale
    );
    draw3(true,target);
    if(V.potentialMode&&V.potentialData)drawPotentialLegendOnCanvas(target);
    exportCanvas=target.canvas;
  }catch(error){renderError=error;}
  if(renderError){console.error(renderError);toast('Não foi possível renderizar o PNG 3D em alta qualidade.');return;}
  downloadCanvasPng(exportCanvas,name);
}
function makeGifWorker(){return createInlineWorker(GIF_WORKER_SOURCE);}
async function exportVibrationGif(){
  const button=$('#expGif'),status=$('#gifStatus');
  if(button.disabled)return;
  const model=last3D;
  if(!model)return toast('Nenhum modelo 3D disponível');
  if(V.relaxing)return toast('Aguarde o fim do relaxamento 3D.');
  if(geometryTaskStatus!=='idle')return toast('Aguarde o cálculo da geometria 3D.');
  if(layoutTaskStatus!=='idle')return toast('Aguarde o cálculo do layout 2D.');
  if(V.vibrating&&!vibrationState)return toast('Aguarde o cálculo dos modos vibracionais.');
  if(V.vibrating&&vibrationState.base!==model)return toast('A geometria 3D mudou; reinicie as vibrações antes de exportar.');
  const activeVibration=V.vibrating?vibrationState:null,revision=geomRevision,runSerial=latest3DRun;
  const exportControls=[$('#expPng2'),$('#expSvg2'),$('#expPng3'),button];
  const exportControlStates=exportControls.map(control=>control.disabled);
  const viewerControls=$('.panel-3d .viewer-controls'),viewerControlsWasInert=viewerControls.inert,viewerControlsWasLocked=viewerControls.classList.contains('gif-export-lock');
  const canvasPointerEvents=c3.style.pointerEvents,canvasTabIndex=c3.tabIndex;
  const saved={
    atoms:V.atoms,bonds:V.bonds,bondAngleTriplets:V.bondAngleTriplets,rad:V.rad,R:V.R,zoom:V.zoom,px:V.px,py:V.py,
    auto:V.auto,showDipoles:V.showDipoles,showBondAngles:V.showBondAngles,
    potentialMode:V.potentialMode,potentialData:V.potentialData,potScale:V.potScale,potDielectric:V.potDielectric,
    relaxing:V.relaxing,vibrating:V.vibrating,vibrationState,vibrationBase,vibrationStart:vibrationState&&vibrationState.start,
    potentialControls:$('#potentialControls').style.display,potentialLegend:$('#potentialLegend').style.display,
    potentialDisabled:$('#chkPotential').disabled,info:$('#info3d').textContent,
    s3w:S3.w||800,s3h:S3.h||600
  };
  const pendingPotential=saved.potentialMode&&!saved.potentialData&&!saved.vibrating;
  let gifWorker=null,gifWorkerUrl=null,pendingReply=null,pausedAt=performance.now();
  exportControls.forEach(control=>control.disabled=true);
  viewerControls.classList.add('gif-export-lock');
  viewerControls.inert=true;
  if(viewerControls.contains(document.activeElement))document.activeElement.blur();
  c3.style.pointerEvents='none';
  c3.tabIndex=-1;
  c3.blur();
  ptrs.clear();lastPinch=null;
  status.textContent='Preparando modos vibracionais…';
  try{
    if(pendingPotential){potentialBuildSerial++;cancelPotentialWorker();}
    if(raf){cancelAnimationFrame(raf);raf=0;}
    if(draw3Queued){cancelAnimationFrame(draw3Queued);draw3Queued=0;}
    V.auto=false;
    V.relaxing=false;
    V.vibrating=false;
    V.potentialMode=false;
    $('#potentialLegend').style.display='none';
    lastAutoFrame=0;

    let modesState=activeVibration;
    if(!modesState){
      V.vibrating=true;
      vibrationBuildSerial++;
      const modes=await runLocalCalculation('vibrations',{model},{onProgress:p=>{status.textContent='Calculando modos vibracionais… '+p+'%';}});
      V.vibrating=false;
      if(!modes||!modes.length)throw new Error('Não foram encontrados modos vibracionais internos.');
      modesState={base:model,modes};
    }
    if(last3D!==model||geomRevision!==revision||latest3DRun!==runSerial)throw new Error('A geometria mudou durante a gravação.');

    const scale=480/Math.max(1,saved.s3w,saved.s3h);
    const width=Math.max(1,Math.round(saved.s3w*scale)),height=Math.max(1,Math.round(saved.s3h*scale));
    const gifTarget=create3DRenderTarget(width,height,width,height,1,{willReadFrequently:true});
    const fps=GIF_FPS,frameCount=GIF_FRAME_COUNT,turns=GIF_TURNS;
    const sampleIndices=[...new Set([0,.25,.5,.75,1].map(t=>Math.round((frameCount-1)*t)))],sampleFrames=new Map();
    const renderFrame=frame=>{
      const previousAtoms=V.atoms,previousBonds=V.bonds,previousRotation=V.R;
      try{
        const elapsed=frame/fps;
        setAllModesFrame(modesState,elapsed);
        const angle=2*PI*turns*frame/frameCount;
        V.R=orth(mul(rot3(angle,0),saved.R));
        draw3(true,gifTarget);
        return gifTarget.context.getImageData(0,0,width,height).data;
      }finally{
        V.atoms=previousAtoms;V.bonds=previousBonds;V.R=previousRotation;
      }
    };
    for(let i=0;i<sampleIndices.length;i++){
      if(last3D!==model||geomRevision!==revision||latest3DRun!==runSerial)throw new Error('A geometria mudou durante a gravação.');
      sampleFrames.set(sampleIndices[i],renderFrame(sampleIndices[i]));
      status.textContent='Ajustando paleta de cores… amostra '+(i+1)+' de '+sampleIndices.length;
      await new Promise(resolve=>setTimeout(resolve,0));
    }
    const created=makeGifWorker();gifWorker=created.worker;gifWorkerUrl=created.url;
    gifWorker.onmessage=event=>{
      const data=event.data;
      if(!pendingReply)return;
      if(data.type==='error'){const pending=pendingReply;pendingReply=null;pending.reject(new Error(data.message));}
      else if(data.type===pendingReply.type){const pending=pendingReply;pendingReply=null;pending.resolve(data);}
    };
    gifWorker.onerror=event=>{
      event.preventDefault();
      if(pendingReply){const pending=pendingReply;pendingReply=null;pending.reject(new Error(event.message||'Falha no codificador de GIF.'));}
    };
    const request=(type,message,transfer=[])=>new Promise((resolve,reject)=>{
      pendingReply={type,resolve,reject};
      gifWorker.postMessage(message,transfer);
    });
    const samples=sampleIndices.map(index=>sampleFrames.get(index).buffer);
    await request('ready',{type:'init',width,height,samples});
    for(let frame=0;frame<frameCount;frame++){
      if(last3D!==model||geomRevision!==revision||latest3DRun!==runSerial)throw new Error('A geometria mudou durante a gravação.');
      const rgba=sampleFrames.get(frame)||renderFrame(frame);
      sampleFrames.delete(frame);
      const delay=Math.max(1,Math.round(100/fps));
      const acknowledged=request('ack',{type:'frame',index:frame,pixels:rgba.buffer,delay},[rgba.buffer]);
      if(frame%8===0||frame===frameCount-1)status.textContent='Montando GIF… quadro '+(frame+1)+' de '+frameCount;
      await acknowledged;
      await new Promise(resolve=>setTimeout(resolve,0));
    }
    status.textContent='Finalizando o arquivo GIF…';
    const result=await request('complete',{type:'finish'});
    const turnLabel=GIF_TURNS===1?'volta':'voltas',durationLabel=GIF_DURATION_SECONDS.toLocaleString('pt-BR',{minimumFractionDigits:2,maximumFractionDigits:2});
    dl('molecula-vibrando-'+GIF_TURNS+'-'+turnLabel+'.gif',new Blob([result.buffer],{type:'image/gif'}));
    status.textContent='GIF de '+GIF_TURNS+' '+turnLabel+' exportado ('+durationLabel+' s; '+GIF_FPS+' fps).';
  }catch(error){
    console.error(error);
    status.textContent=error.message||'Não foi possível exportar o GIF.';
    toast(status.textContent);
  }finally{
    if(gifWorker)gifWorker.terminate();
    if(gifWorkerUrl)URL.revokeObjectURL(gifWorkerUrl);
    const sameModel=last3D===model&&geomRevision===revision;
    if(sameModel&&saved.vibrating&&saved.vibrationState)saved.vibrationState.start+=performance.now()-pausedAt;
    Object.assign(V,{
      R:saved.R,zoom:saved.zoom,px:saved.px,py:saved.py,
      auto:saved.auto,showDipoles:saved.showDipoles,showBondAngles:saved.showBondAngles,
      relaxing:sameModel?saved.relaxing:V.relaxing,vibrating:sameModel?saved.vibrating:V.vibrating
    });
    if(sameModel){
      Object.assign(V,{
        atoms:saved.atoms,bonds:saved.bonds,bondAngleTriplets:saved.bondAngleTriplets,rad:saved.rad,
        potentialMode:saved.potentialMode,potentialData:saved.potentialData,potScale:saved.potScale,potDielectric:saved.potDielectric
      });
      vibrationState=saved.vibrationState;vibrationBase=saved.vibrationBase;
      $('#potentialControls').style.display=saved.potentialControls;
      $('#potentialLegend').style.display=saved.potentialLegend;
      $('#chkPotential').disabled=saved.potentialDisabled;
      $('#info3d').textContent=saved.info;
    }
    viewerControls.inert=viewerControlsWasInert;
    viewerControls.classList.toggle('gif-export-lock',viewerControlsWasLocked);
    c3.style.pointerEvents=canvasPointerEvents;
    c3.tabIndex=canvasTabIndex;
    draw3();
    exportControls.forEach((control,index)=>control.disabled=exportControlStates[index]);
    if(sameModel&&pendingPotential&&V.potentialMode)schedulePotentialBuild();
    if((V.auto&&!V.relaxing)||(V.vibrating&&vibrationState)){lastAutoFrame=0;loop();}
  }
}
function setExportMenu(open){
  const menu=$('#exportMenu'),button=$('#btnExport');
  menu.hidden=!open;button.setAttribute('aria-expanded',String(open));
  if(open&&!$('#expGif').disabled)$('#gifStatus').textContent='';
}
$('#btnExport').onclick=()=>setExportMenu($('#exportMenu').hidden);
document.addEventListener('pointerdown',event=>{if(!$('#exportDropdown').contains(event.target))setExportMenu(false);});
document.addEventListener('keydown',event=>{if(event.key==='Escape'&&!$('#exportMenu').hidden)setExportMenu(false);});
$('#expPng2').onclick=()=>{download2DPng();setExportMenu(false);};
$('#expSvg2').onclick=()=>{download2DSvg();setExportMenu(false);};
$('#expPng3').onclick=()=>{downloadHighQuality3DPng('molecula-3d.png');setExportMenu(false);};
$('#expGif').onclick=exportVibrationGif;

document.addEventListener('keydown',e=>{
  if(/INPUT|TEXTAREA|SELECT/.test(e.target.tagName)||document.querySelector('dialog[open]'))return;
  const k=e.key.toLowerCase();
  if((e.ctrlKey||e.metaKey)&&k==='z'){e.preventDefault();
    e.shiftKey?redo():undo();
    return;
  }
  if((e.ctrlKey||e.metaKey)&&k==='y'){e.preventDefault();
    redo();
    return;
  }
  if(e.ctrlKey||e.metaKey||e.altKey)return;
  if(k==='delete'||k==='backspace'){if(hover){pushUndo();
      if(hover.a){const id=hover.a.id;removeAtom(id);if(keyboardAtomId===id)keyboardAtomId=null;}
      else if(hover.b)removeBond(hover.b);
      hover=null;
      changed();
    }return;
  }
  const em={c:'C',n:'N',o:'O',s:'S',p:'P',f:'F',l:'Cl',b:'Br',i:'I',h:'H'};
  if(k==='v')tool='select';
  else if(k==='d')tool='draw';
  else if(k==='e')tool='erase';
  else if('123'.includes(k)&&k.length===1){bondOrder=+k;bondStyle='normal';
    if(tool!=='draw'&&tool!=='atom')tool='draw';
  }
  else if(em[k]){curEl=em[k];
    tool='atom';
  }else return;
  refreshUI();
});

/* ================= Inicialização ================= */
function resizeAll(){
  for(const[cv,S]of[[c2,S2],[c3,S3]]){
    const r=cv.parentElement.getBoundingClientRect();
    S.dpr=window.devicePixelRatio||1;
    S.w=r.width;
    S.h=r.height;
    cv.width=Math.max(1,Math.round(r.width*S.dpr));
    cv.height=Math.max(1,Math.round(r.height*S.dpr));
  }
  screen3DTarget.w=S3.w;screen3DTarget.h=S3.h;screen3DTarget.dpr=S3.dpr;
  if(viewFitPending&&S2.w>0&&S2.h>0)fitView();
  draw2D();
  draw3();
}
let resizeFrame=0;
const scheduleCanvasResize=()=>{
  if(resizeFrame)return;
  resizeFrame=requestAnimationFrame(()=>{resizeFrame=0;resizeAll();});
};
let dprMediaQuery=null;
const watchDevicePixelRatio=()=>{
  if(!window.matchMedia)return;
  if(dprMediaQuery){
    if(dprMediaQuery.removeEventListener)dprMediaQuery.removeEventListener('change',handleDevicePixelRatioChange);
    else if(dprMediaQuery.removeListener)dprMediaQuery.removeListener(handleDevicePixelRatioChange);
  }
  dprMediaQuery=window.matchMedia('(resolution: '+(window.devicePixelRatio||1)+'dppx)');
  if(dprMediaQuery.addEventListener)dprMediaQuery.addEventListener('change',handleDevicePixelRatioChange);
  else if(dprMediaQuery.addListener)dprMediaQuery.addListener(handleDevicePixelRatioChange);
};
const handleDevicePixelRatioChange=()=>{scheduleCanvasResize();watchDevicePixelRatio();};
window.addEventListener('resize',()=>{scheduleCanvasResize();watchDevicePixelRatio();});
watchDevicePixelRatio();
const canvasResizeObserver=new ResizeObserver(scheduleCanvasResize);
$$('main .canvaswrap').forEach(w=>canvasResizeObserver.observe(w));
refreshUI();
resizeAll();

})();
