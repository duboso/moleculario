import { BL, EL, MAX_LAYOUT_ATOMS, MAX_3D_ATOMS, PI, rnd } from "./constants.js";
import { findRings } from "./graph.js";
import { sub3, cross3, dot3, doubleBondMarkAt } from "./math3d.js";

/* ================= Layout 2D (a partir do grafo) ================= */
function standardizeLayoutOrientation(atoms,bonds,distances,positions,preferredAxis=null){
  const n=atoms.length;
  if(n<2)return Array.from({length:n},(_,i)=>({x:positions[2*i]||0,y:positions[2*i+1]||0}));
  const adj=Array.from({length:n},()=>[]),heavy=[];
  for(let i=0;i<n;i++)if(atoms[i].el!=='H')heavy.push(i);
  for(const bond of bonds){
    adj[bond.a].push({i:bond.b,o:bond.o||1});
    adj[bond.b].push({i:bond.a,o:bond.o||1});
  }
  const heavyDegree=adj.map(ns=>ns.reduce((sum,e)=>sum+(atoms[e.i].el==='H'?0:1),0));
  const reach=new Float64Array(n);
  for(const i of heavy)for(const j of heavy){const d=distances[i*n+j];
    if(d>=0)reach[i]+=d;
  }
  const elementRank={F:9,Cl:9,Br:9,I:9,O:8,N:7,S:6,P:5,C:4,B:3};
  const priority=i=>(elementRank[atoms[i].el]||1)*100+(heavyDegree[i]===1?30:0)+(atoms[i].q?Math.min(10,Math.abs(atoms[i].q)):0);
  let anchor=null;
  for(let i=0;i<n;i++){
    if(atoms[i].el!=='C')continue;
    const doubleO=adj[i].filter(e=>atoms[e.i].el==='O'&&e.o>=1.75);
    if(!doubleO.length)continue;
    const singleO=adj[i].filter(e=>atoms[e.i].el==='O'&&e.o<1.75);
    const singleN=adj[i].filter(e=>atoms[e.i].el==='N'&&e.o<1.75);
    const carbonNeighbors=adj[i].filter(e=>atoms[e.i].el==='C'&&e.o<1.75);
    const acid=singleO.some(e=>heavyDegree[e.i]===1);
    const ester=singleO.some(e=>heavyDegree[e.i]>1);
    const score=acid?500:ester?480:singleO.length?460:singleN.length?440:400;
    let from,to;
    if(carbonNeighbors.length){
      carbonNeighbors.sort((a,b)=>reach[b.i]-reach[a.i]||priority(b.i)-priority(a.i)||a.i-b.i);
      from=carbonNeighbors[0].i;to=i;
    }else if(singleO.length){from=i;to=singleO[0].i;
    }else if(singleN.length){from=i;to=singleN[0].i;
    }else{from=doubleO[0].i;to=i;}
    const candidate={from,to,marker:doubleO[0].i,score,reach:reach[from]||0};
    if(!anchor||candidate.score>anchor.score||candidate.score===anchor.score&&(candidate.reach<anchor.reach||candidate.reach===anchor.reach&&candidate.from<anchor.from))anchor=candidate;
  }

  let cx=0,cy=0;
  for(let i=0;i<n;i++){cx+=positions[2*i];cy+=positions[2*i+1];}
  cx/=n;cy/=n;
  let sxx=0,syy=0,sxy=0;
  for(let i=0;i<n;i++){const x=positions[2*i]-cx,y=positions[2*i+1]-cy;
    sxx+=x*x;syy+=y*y;sxy+=x*y;
  }
  const hasPreferredAxis=Array.isArray(preferredAxis);
  let theta=hasPreferredAxis
    ?Math.atan2(positions[2*preferredAxis[1]+1]-positions[2*preferredAxis[0]+1],positions[2*preferredAxis[1]]-positions[2*preferredAxis[0]])
    :.5*Math.atan2(2*sxy,sxx-syy);
  if(anchor&&!hasPreferredAxis){
    theta=Math.atan2(positions[2*anchor.to+1]-positions[2*anchor.from+1],positions[2*anchor.to]-positions[2*anchor.from]);
  }else if(!hasPreferredAxis&&Math.hypot(sxx-syy,2*sxy)<(sxx+syy)*.08){
    let maxDistance=-1,pair=null;
    for(let p=0;p<heavy.length;p++)for(let q=p+1;q<heavy.length;q++){
      const i=heavy[p],j=heavy[q],d=distances[i*n+j];
      if(d>maxDistance){maxDistance=d;pair=[i,j];}
    }
    if(pair)theta=Math.atan2(positions[2*pair[1]+1]-positions[2*pair[0]+1],positions[2*pair[1]]-positions[2*pair[0]]);
  }
  const rotated=i=>{const x=positions[2*i]-cx,y=positions[2*i+1]-cy;
    return[x*Math.cos(theta)+y*Math.sin(theta),-x*Math.sin(theta)+y*Math.cos(theta)];
  };
  if(!anchor&&!hasPreferredAxis&&heavy.length){
    let right=null;
    for(const i of heavy){const p=rotated(i),candidate={i,score:priority(i),distance:Math.abs(p[0])};
      if(!right||candidate.score>right.score||candidate.score===right.score&&candidate.distance>right.distance)right=candidate;
    }
    if(right&&rotated(right.i)[0]<0)theta+=PI;
  }
  const ct=Math.cos(theta),st=Math.sin(theta),out=[];
  let marker=anchor?anchor.marker:null,markerY=0;
  if(anchor){const x=positions[2*marker]-cx,y=positions[2*marker+1]-cy;markerY=-x*st+y*ct;
  }else{
    let top=null;
    for(const i of heavy){const x=positions[2*i]-cx,y=positions[2*i+1]-cy,py=-x*st+y*ct,candidate={i,score:priority(i),distance:Math.abs(py),y:py};
      if(candidate.distance<.2)continue;
      if(!top||candidate.score>top.score||candidate.score===top.score&&candidate.distance>top.distance)top=candidate;
    }
    if(top)markerY=top.y;
  }
  const flipY=markerY>0?-1:1;
  for(let i=0;i<n;i++){const x=positions[2*i]-cx,y=positions[2*i+1]-cy;
    out.push({x:x*ct+y*st,y:flipY*(-x*st+y*ct)});
  }
  return out;
}
// Ciclos candidatos de menor comprimento por ligação. O percurso inclui macrociclos
// e preserva a ordem das arestas, inclusive quando dois ciclos usam os mesmos átomos.
function layoutCycles(neighbors,bonds){
  const cycles=[],keys=new Set();
  for(const [excluded,bond] of bonds.entries()){
    const previous=new Int16Array(neighbors.length).fill(-1);
    const queue=[bond.a];
    previous[bond.a]=bond.a;
    for(let h=0;h<queue.length&&previous[bond.b]<0;h++){
      for(const edge of neighbors[queue[h]]){
        if(edge.id===excluded||previous[edge.to]>=0)continue;
        previous[edge.to]=queue[h];
        queue.push(edge.to);
      }
    }
    if(previous[bond.b]<0)continue;
    const cycle=[];
    for(let i=bond.b;i!==bond.a;i=previous[i])cycle.push(i);
    cycle.push(bond.a);
    const key=cycle.map((a,i)=>{
      const b=cycle[(i+1)%cycle.length];
      return Math.min(a,b)*neighbors.length+Math.max(a,b);
    }).sort((a,b)=>a-b).join(',');
    if(keys.has(key))continue;
    keys.add(key);
    cycles.push(cycle);
  }
  return cycles.sort((a,b)=>a.length-b.length);
}
export function layout2D(atoms,bonds,random=rnd){
  const n=atoms.length;
  if(!n)return[];
  if(n>MAX_LAYOUT_ATOMS)throw new Error('O layout 2D está limitado a '+MAX_LAYOUT_ATOMS+' átomos para manter a interface responsiva.');

  // Toda a construção usa unidades de comprimento de ligação.
  const tau=2*PI, neighbors=atoms.map(()=>[]),distances=new Int16Array(n*n).fill(-1),reach=new Float64Array(n);
  for(const [id,{a,b,o}] of bonds.entries()){
    neighbors[a].push({to:b,id,o});
    neighbors[b].push({to:a,id,o});
  }
  const components=[];
  for(let s=0;s<n;s++){
    const queue=[s],offset=s*n,unseen=distances[s]<0;
    distances[offset+s]=0;
    for(let h=0;h<queue.length;h++){
      const u=queue[h],d=distances[offset+u];
      reach[s]+=d;
      for(const {to} of neighbors[u]){
        if(distances[offset+to]>=0)continue;
        distances[offset+to]=d+1;
        queue.push(to);
      }
    }
    if(unseen)components.push(queue);
  }
  const cycles=layoutCycles(neighbors,bonds);
  const markedDoubles=[];
  for(const {a,b,o} of bonds)if(o===2){
    const left=Math.min(a,b),right=Math.max(a,b);
    const l=doubleBondMarkAt(bonds,left,right,left),r=doubleBondMarkAt(bonds,right,left,left);
    if(l&&r&&l.sub!==r.sub)markedDoubles.push({left,right,l:l.sub,r:r.sub,sign:l.sign===r.sign?-1:1});
  }
  const linear=neighbors.map(list=>list.length===2&&(list.some(e=>e.o===3)||list.every(e=>e.o===2)));
  const p=new Array(n).fill(null);
  const point=(origin,angle,radius=1)=>({x:origin.x+radius*Math.cos(angle),y:origin.y+radius*Math.sin(angle)});
  const angle=(a,b)=>Math.atan2(b.y-a.y,b.x-a.x);
  const distance=(a,b)=>Math.hypot(a.x-b.x,a.y-b.y);
  const cross=(a,b,c)=>(b.x-a.x)*(c.y-a.y)-(b.y-a.y)*(c.x-a.x);
  const wrapped=a=>(a%tau+tau)%tau;
  const crosses=(a,b,c,d)=>cross(a,b,c)*cross(a,b,d)<-1e-8&&cross(c,d,a)*cross(c,d,b)<-1e-8;
  function segmentClearance(a,b,q){
    const dx=b.x-a.x,dy=b.y-a.y;
    const t=((q.x-a.x)*dx+(q.y-a.y)*dy)/(dx*dx+dy*dy);
    if(t<=.08||t>=.92||!Number.isFinite(t))return 0;
    const gap=Math.hypot(a.x+t*dx-q.x,a.y+t*dy-q.y);
    return 12*Math.max(0,.36-gap)**2+200*Math.max(0,.18-gap)**2;
  }
  function insideRing(q,ring){
    let inside=false;
    for(let i=0,j=ring.length-1;i<ring.length;j=i++){
      const a=p[ring[i]],b=p[ring[j]];
      if((a.y>q.y)!==(b.y>q.y)&&q.x<(b.x-a.x)*(q.y-a.y)/(b.y-a.y)+a.x)inside=!inside;
    }
    return inside;
  }

  function drawComponent(component){
    const member=new Set(component),edgeIds=bonds.map((b,id)=>member.has(b.a)?id:-1).filter(id=>id>=0);
    const rings=cycles.filter(ring=>member.has(ring[0]));
    const doubles=markedDoubles.filter(db=>member.has(db.left));
    const drawnRings=[];
    const ringAtoms=new Set(rings.flat());
    const backboneNeighbors=new Map();
    const unlabeledCarbon=i=>atoms[i].el==='C'&&!atoms[i].q;
    const atomGap=(a,b)=>{
      const hiddenA=unlabeledCarbon(a),hiddenB=unlabeledCarbon(b);
      if(hiddenA&&hiddenB)return .78;
      if(hiddenA||hiddenB)return .88;
      return 1;
    };
    const labelCost=(a,b)=>{
      const gap=distance(p[a],p[b]);
      const weight=unlabeledCarbon(a)&&unlabeledCarbon(b)?5:24;
      return weight*Math.max(0,atomGap(a,b)-gap)**2+60*Math.max(0,.42-gap)**2;
    };
    function bondCrosses(id,other){
      const {a,b}=bonds[id],{a:c,b:d}=bonds[other];
      return a!==c&&a!==d&&b!==c&&b!==d&&p[a]&&p[b]&&p[c]&&p[d]&&crosses(p[a],p[b],p[c],p[d]);
    }
    function stereoCost(){
      let cost=0;
      for(const {left,right,l,r,sign} of doubles){
        if(!p[left]||!p[right]||!p[l]||!p[r])continue;
        const area=cross(p[left],p[right],p[l])*cross(p[left],p[right],p[r])*sign;
        if(area<=0)cost+=40;
        else cost+=Math.max(0,.2-area);
      }
      return cost;
    }
    // Regulariza os ângulos dos centros fora de anéis, sem alterar a geometria das faces cíclicas.
    function acyclicAngleCost(i){
      if(ringAtoms.has(i)||!p[i])return 0;
      const attached=neighbors[i];
      if(attached.length<2||attached.length>4||attached.some(({to})=>!p[to]))return 0;
      const angleWeight=atoms[i].el==='C'&&attached.some(({o})=>o>=2)?6:2.2;
      const rays=attached.map(({to})=>wrapped(angle(p[i],p[to]))).sort((a,b)=>a-b);
      if(attached.length===2){
        const gap=rays[1]-rays[0],smaller=Math.min(gap,tau-gap),target=linear[i]?PI:2*PI/3;
        return angleWeight*(smaller-target)**2;
      }
      const target=tau/attached.length;
      let cost=0;
      for(let k=0;k<rays.length;k++){
        const gap=(rays[k+1]??rays[0]+tau)-rays[k];
        cost+=angleWeight*(gap-target)**2;
      }
      const spine=backboneNeighbors.get(i);
      if(attached.length===4&&spine?.length===2){
        const branches=attached.map(({to})=>to).filter(to=>!spine.includes(to));
        if(branches.length===2&&p[branches[0]]&&p[branches[1]]){
          const axisX=p[spine[1]].x-p[spine[0]].x,axisY=p[spine[1]].y-p[spine[0]].y;
          const side=branches.map(to=>axisX*(p[to].y-p[i].y)-axisY*(p[to].x-p[i].x));
          if(side[0]*side[1]>0)cost+=4;
          const branchRays=branches.map(to=>wrapped(angle(p[i],p[to]))),difference=Math.abs(branchRays[0]-branchRays[1]);
          cost+=3*(Math.min(difference,tau-difference)-PI)**2;
          const axisLength=Math.hypot(axisX,axisY)||1;
          for(const to of branches){
            const dx=p[to].x-p[i].x,dy=p[to].y-p[i].y,length=Math.hypot(dx,dy)||1;
            cost+=2*((dx*axisX+dy*axisY)/(length*axisLength))**2;
          }
        }
      }
      return cost;
    }
    function scorePlacement(entries){
      const fresh=new Set(entries.map(([i])=>i)),newEdges=new Set();
      for(const [i,q] of entries)p[i]=q;
      let cost=stereoCost();
      for(const [i,q] of entries){
        for(const j of component){
          if(!p[j]||j===i||fresh.has(j)&&j<i||distances[i*n+j]===1)continue;
          cost+=labelCost(i,j);
        }
        for(const ring of drawnRings)if(insideRing(q,ring))cost+=.35;
        for(const {id,to} of neighbors[i])if(p[to])newEdges.add(id);
        for(const id of edgeIds){
          const {a,b}=bonds[id];
          if(a!==i&&b!==i&&p[a]&&p[b]&&!fresh.has(a)&&!fresh.has(b))cost+=segmentClearance(p[a],p[b],q);
        }
      }
      const angleCenters=new Set();
      for(const [i] of entries){angleCenters.add(i);for(const {to} of neighbors[i])angleCenters.add(to);}
      for(const i of angleCenters)cost+=acyclicAngleCost(i);
      for(const id of newEdges){
        const {a,b}=bonds[id];
        cost+=6*(distance(p[a],p[b])-1)**2;
        for(const j of component)if(j!==a&&j!==b&&p[j])cost+=segmentClearance(p[a],p[b],p[j]);
        for(const other of edgeIds){
          if(other===id||newEdges.has(other)&&other<id)continue;
          if(bondCrosses(id,other))cost+=12;
        }
      }
      for(const [i] of entries)p[i]=null;
      return cost;
    }
    function commit(options){
      let winner=null,minimum=Infinity;
      for(const {entries,penalty=0} of options){
        const score=scorePlacement(entries)+penalty;
        if(score<minimum-1e-9){minimum=score;winner=entries;}
      }
      for(const [i,q] of winner)p[i]=q;
    }

    function polygonOptions(ring,anchor){
      const start=anchor<0?0:ring.indexOf(anchor);
      const order=ring.slice(start).concat(ring.slice(0,start));
      const step=tau/order.length,radius=.5/Math.sin(step/2);
      const directions=[];
      if(anchor<0)directions.push(0);
      else{
        const rays=neighbors[anchor].filter(e=>p[e.to]).map(e=>wrapped(angle(p[anchor],p[e.to]))).sort((a,b)=>a-b);
        if(!rays.length)directions.push(0);
        for(let i=0;i<rays.length;i++){
          const gap=(rays[i+1]??rays[0]+tau)-rays[i];
          if(gap<1e-8)continue;
          directions.push(rays[i]+gap/2);
          if(rays.length===1)directions.push(rays[i]+2*tau/5,rays[i]+3*tau/5);
        }
      }
      return directions.flatMap(direction=>[1,-1].map(sign=>{
        const base=p[order[0]]||{x:0,y:0},center=point(base,direction,radius);
        const entries=order.map((i,k)=>[i,point(center,direction+PI+sign*k*step,radius)]).filter(([i])=>!p[i]);
        return{entries};
      }));
    }

    function arcOptions(path){
      const start=p[path[0]],end=p[path[path.length-1]],steps=path.length-1;
      const chord=distance(start,end),axis=angle(start,end);
      // Uma sequência de lados iguais fecha no comprimento de corda dado.
      // Se os extremos já estiverem afastados demais, a menor deformação é reta.
      let lo=0,hi=tau/steps,segment=1;
      if(chord>=steps-1e-9){hi=0;segment=chord/steps;}
      for(let it=0;it<30&&hi>0;it++){
        const turn=(lo+hi)/2;
        const span=Math.sin(steps*turn/2)/Math.sin(turn/2);
        if(span>chord)lo=turn;
        else hi=turn;
      }
      const turn=(lo+hi)/2;
      return[turn,-turn].map(bend=>{
        const entries=[];
        let current=start;
        for(let k=0;k<steps-1;k++){
          current=point(current,axis+(k-(steps-1)/2)*bend,segment);
          entries.push([path[k+1],current]);
        }
        return{entries};
      });
    }
    function drawRing(ring){
      const anchors=ring.filter(i=>p[i]);
      if(anchors.length<=1){
        commit(polygonOptions(ring,anchors.length?anchors[0]:-1));
      }else{
        // Cada arco entre vértices já posicionados fecha sem mover a fusão.
        const start=ring.indexOf(anchors[0]);
        let path=[ring[start]];
        for(let k=1;k<=ring.length;k++){
          const i=ring[(start+k)%ring.length];
          path.push(i);
          if(!p[i])continue;
          if(path.length>2)commit(arcOptions(path));
          path=[i];
        }
      }
      drawnRings.push(ring);
    }

    function drawBranch(from,to,variant,flip=variant%2){
      const center=p[from],degree=neighbors[from].length;
      const rays=neighbors[from].filter(e=>p[e.to]).map(e=>wrapped(angle(center,p[e.to]))).sort((a,b)=>a-b);
      const options=[];
      const add=(direction,penalty)=>options.push({entries:[[to,point(center,direction)]],penalty});
      if(!rays.length){add(0,0);add(PI,0);}
      else if(rays.length===1){
        const base=rays[0];
        const angles=linear[from]?[PI]:degree===2||degree===3?[2*PI/3,-2*PI/3]:Array.from({length:degree-1},(_,i)=>(i+1)*tau/degree);
        if(flip)angles.reverse();
        for(const delta of angles)add(base+delta,0);
        if(!linear[from]&&variant>=2)for(const delta of angles){
          add(base+delta+PI/12,.08);
          add(base+delta-PI/12,.08);
        }
      }else{
        const free=degree-rays.length;
        for(let k=0;k<rays.length;k++){
          const gap=(rays[k+1]??rays[0]+tau)-rays[k];
          if(gap<1e-8)continue;
          const desired=Math.min(2*PI/3,gap/(free+1));
          for(let j=1;j<=free;j++){
            const delta=j*gap/(free+1);
            add(rays[k]+delta,.45*(tau/degree-desired)**2);
          }
          if(free>1)add(rays[k]+gap/2,.12+.45*(tau/degree-desired)**2);
        }
      }
      commit(options);
    }
    function drawCarbonylOxygenPair(center){
      if(rings.length||atoms[center].el!=='C'||neighbors[center].length!==3)return false;
      const attached=neighbors[center],placed=attached.filter(({to})=>p[to]),oxygenEdges=attached.filter(({to})=>atoms[to].el==='O');
      if(placed.length!==1||atoms[placed[0].to].el==='O'||oxygenEdges.length!==2||
          oxygenEdges.some(({to})=>p[to])||oxygenEdges.filter(({o})=>o>=1.75).length!==1)return false;
      const base=angle(p[center],p[placed[0].to]),directions=[base+tau/3,base-tau/3];
      const doubleO=oxygenEdges.find(({o})=>o>=1.75).to;
      const entries=(doubleDirection,singleDirection)=>[
        [doubleO,point(p[center],doubleDirection)],
        [oxygenEdges.find(({to})=>to!==doubleO).to,point(p[center],singleDirection)]
      ];
      const options=[
        {entries:entries(directions[0],directions[1])},
        {entries:entries(directions[1],directions[0])}
      ];
      // Com o esqueleto principal horizontal, favorece o oxigênio carbonílico
      // acima da cadeia quando as duas orientações têm custo geométrico igual.
      if(backbone.length)for(const option of options){
        const doublePoint=option.entries.find(([i])=>i===doubleO)[1];
        if(doublePoint.y>p[center].y)option.penalty=.08;
      }
      commit(options);
      return true;
    }
    function drawBackboneBranchPair(center){
      const spine=backboneNeighbors.get(center);
      if(!spine||spine.length!==2||!p[spine[0]]||!p[spine[1]]||neighbors[center].length!==4)return false;
      const branches=neighbors[center].map(({to})=>to).filter(to=>!spine.includes(to));
      if(branches.length!==2||branches.some(to=>p[to]))return false;
      const axis=angle(p[spine[0]],p[spine[1]]),directions=[axis+PI/2,axis-PI/2];
      commit([
        {entries:[[branches[0],point(p[center],directions[0])],[branches[1],point(p[center],directions[1])]]},
        {entries:[[branches[0],point(p[center],directions[1])],[branches[1],point(p[center],directions[0])]]}
      ]);
      return true;
    }

    function quality(){
      let cost=stereoCost();
      for(const i of component)for(const j of component)if(j>i&&distances[i*n+j]!==1)cost+=labelCost(i,j);
      for(const i of component)cost+=acyclicAngleCost(i);
      for(const [k,id] of edgeIds.entries()){
        const {a,b}=bonds[id];
        cost+=6*(distance(p[a],p[b])-1)**2;
        for(const j of component)if(j!==a&&j!==b)cost+=segmentClearance(p[a],p[b],p[j]);
        for(let m=k+1;m<edgeIds.length;m++)if(bondCrosses(id,edgeIds[m]))cost+=12;
      }
      for(const ring of rings){
        const ideal=PI-tau/ring.length;
        for(const [k,i] of ring.entries()){
          const prev=p[ring[(k+ring.length-1)%ring.length]],next=p[ring[(k+1)%ring.length]];
          const diff=wrapped(angle(p[i],prev)-angle(p[i],next));
          cost+=.18*(Math.min(diff,tau-diff)-ideal)**2;
        }
      }
      for(const i of component){
        if(neighbors[i].length<2)continue;
        const rays=neighbors[i].map(e=>wrapped(angle(p[i],p[e.to]))).sort((a,b)=>a-b);
        for(let k=0;k<rays.length;k++){
          const gap=(rays[k+1]??rays[0]+tau)-rays[k];
          cost+=1.5*Math.max(0,PI/3-gap)**2;
        }
      }
      return cost;
    }

    function relieveCrowding(force=false){
      const contacts=[];
      for(const i of component)for(const j of component)if(j>i&&distances[i*n+j]!==1)contacts.push([i,j,atomGap(i,j)]);
      if(!force&&!contacts.some(([i,j,gap])=>distance(p[i],p[j])<gap-.12))return;

      // A acomodação só é necessária em regiões congestionadas. Mantemos
      // comprimentos de ligação mais rígidos que as cordas dos anéis.
      const initial=component.map(i=>p[i]);
      const targets=edgeIds.map(id=>[bonds[id].a,bonds[id].b,1,24]);
      const ringCorners=new Set();
      for(const ring of rings){
        const chord=2*Math.cos(PI/ring.length);
        for(let k=0;k<ring.length;k++){
          const i=ring[k],j=ring[(k+2)%ring.length];
          const key=Math.min(i,j)*n+Math.max(i,j);
          if(ringCorners.has(key)||distances[i*n+j]===1)continue;
          ringCorners.add(key);
          targets.push([i,j,chord,1.3]);
        }
      }
      const gx=new Float64Array(n),gy=new Float64Array(n);
      const pull=(i,j,target,weight,repelOnly)=>{
        let x=p[j].x-p[i].x,y=p[j].y-p[i].y;
        const d=Math.hypot(x,y);
        if(repelOnly&&d>=target)return;
        if(d<1e-8){x=Math.cos(i+j);y=Math.sin(i+j);}
        else{x/=d;y/=d;}
        const force=weight*(d-target);
        gx[i]+=x*force; gy[i]+=y*force;
        gx[j]-=x*force; gy[j]-=y*force;
      };
      let bestCost=quality(),best=initial;
      for(let iteration=0;iteration<120;iteration++){
        gx.fill(0); gy.fill(0);
        for(const [i,j,target,weight] of targets)pull(i,j,target,weight,false);
        for(const [i,j,gap] of contacts)pull(i,j,gap,15,true);
        let maxStep=0;
        for(const [k,i] of component.entries()){
          if(backboneSet.has(i))continue;
          const {x,y}=p[i];
          const dx=gx[i]+.22*(initial[k].x-x),dy=gy[i]+.22*(initial[k].y-y);
          const scale=Math.min(.015,.12/(Math.hypot(dx,dy)||1));
          p[i]={x:x+scale*dx,y:y+scale*dy};
          maxStep=Math.max(maxStep,Math.abs(scale*dx),Math.abs(scale*dy));
        }
        if(iteration%10===9||maxStep<1e-5){
          const cost=quality();
          if(cost<bestCost){bestCost=cost;best=component.map(i=>p[i]);}
        }
        if(maxStep<1e-5)break;
      }
      for(const [k,i] of component.entries())p[i]=best[k];
    }

    function longestCarbonBackbone(){
      const heavy=component.filter(i=>atoms[i].el!=='H');
      if(!heavy.length)return[];
      const endpoints=heavy.filter(i=>atoms[i].el==='C');
      const targets=new Set(endpoints.length?endpoints:heavy);
      const farthest=start=>{
        const previous=new Int16Array(n).fill(-1),depth=new Int16Array(n).fill(-1),queue=[start];
        previous[start]=start;depth[start]=0;
        let end=start;
        for(let h=0;h<queue.length;h++){
          const current=queue[h];
          if(targets.has(current)&&depth[current]>depth[end])end=current;
          for(const {to} of neighbors[current])if(atoms[to].el!=='H'&&depth[to]<0){
            previous[to]=current;depth[to]=depth[current]+1;queue.push(to);
          }
        }
        return{end,previous};
      };
      const first=farthest(endpoints[0]??heavy[0]).end,second=farthest(first),path=[];
      for(let current=second.end;current!==first;current=second.previous[current]){
        if(current<0)return[];
        path.push(current);
      }
      path.push(first);
      return path.reverse();
    }
    const backbone=rings.length?[]:longestCarbonBackbone(),backboneSet=new Set(backbone),backbonePoints=[];
    for(let k=0;k<backbone.length;k++){
      const adjacent=[];
      if(k>0)adjacent.push(backbone[k-1]);
      if(k+1<backbone.length)adjacent.push(backbone[k+1]);
      backboneNeighbors.set(backbone[k],adjacent);
    }
    if(backbone.length){
      const needsZigzag=backbone.slice(1,-1).some(i=>!linear[i]);
      backbonePoints.push({x:0,y:0});
      for(let k=1;k<backbone.length;k++){
        let direction=needsZigzag?PI/6:0;
        if(k>1){
          const previousDirection=angle(backbonePoints[k-2],backbonePoints[k-1]);
          const center=backbone[k-1],target=linear[center]?PI:2*PI/3,backward=previousDirection+PI;
          const choices=[backward-target,backward+target];
          direction=Math.cos(choices[1])>Math.cos(choices[0])?choices[1]:choices[0];
        }
        backbonePoints.push(point(backbonePoints[k-1],direction));
      }
      if(backbonePoints.length>1){
        const start=backbonePoints[0],end=backbonePoints[backbonePoints.length-1];
        const rotation=-Math.atan2(end.y-start.y,end.x-start.x),ct=Math.cos(rotation),st=Math.sin(rotation);
        for(const q of backbonePoints){const x=q.x-start.x,y=q.y-start.y;q.x=start.x+x*ct-y*st;q.y=start.y+x*st+y*ct;}
      }
    }

    const rootCandidates=component.filter(i=>atoms[i].el!=='H').sort((a,b)=>reach[b]-reach[a]||a-b);
    const ringEdges=new Set();
    for(const ring of rings)for(let k=0;k<ring.length;k++){
      const next=ring[(k+1)%ring.length];
      ringEdges.add(neighbors[ring[k]].find(e=>e.to===next).id);
    }
    const pendingRank=atoms.map((a,i)=>neighbors[i].filter(e=>ringEdges.has(e.id)).length*component.length*2-reach[i]-(a.el==='H'?component.length**2:0));
    function drawRemaining(pending,variant){
      let branchOrdinal=0;
      while(component.some(i=>!p[i])){
        let ringIndex=-1,ringScore=-Infinity;
        for(const [k,ring] of pending.entries()){
          const count=ring.reduce((sum,i)=>sum+Number(Boolean(p[i])),0);
          if(!count)continue;
          const score=count*2+count/ring.length-ring.length*.02;
          if(score>ringScore+1e-9){ringIndex=k;ringScore=score;}
        }
        if(ringIndex>=0){
          drawRing(pending.splice(ringIndex,1)[0]);
          continue;
        }
        let pairedCenter=null;
        for(const center of backbone)if(p[center]&&drawBackboneBranchPair(center)){
          pairedCenter=center;
          break;
        }
        if(pairedCenter!==null){branchOrdinal+=2;continue;}
        let branch=null,rank=-Infinity;
        for(const from of component)if(p[from])for(const {to} of neighbors[from])if(!p[to]){
          const candidate=pendingRank[to];
          if(candidate>rank||candidate===rank&&variant%2){branch={from,to};rank=candidate;}
        }
        if(drawCarbonylOxygenPair(branch.from)){branchOrdinal+=2;continue;}
        const flip=rings.length?variant%2:(variant>>(branchOrdinal%4))&1;
        drawBranch(branch.from,branch.to,variant,flip);
        branchOrdinal++;
      }
    }
    let best=null,bestCost=Infinity;
    function consider(){
      const cost=quality();
      if(cost<bestCost-1e-9){bestCost=cost;best=component.map(i=>p[i]);}
      drawnRings.length=0;
      for(const i of component)p[i]=null;
    }
    // Árvores permitem explorar mais ordens de crescimento sem os custos de fechar anéis.
    const tries=component.length>100?4:rings.length?8:16;
    for(let variant=0;variant<tries;variant++){
      const pending=rings.slice();
      if(variant){
        for(let k=pending.length-1;k>0;k--){
          const j=Math.floor(random()*(k+1));
          [pending[k],pending[j]]=[pending[j],pending[k]];
        }
      }
      const first=variant&&pending.length?pending.find(ring=>ring.length<=rings[0].length+1):pending[0];
      if(first){
        drawRing(first);
        pending.splice(pending.indexOf(first),1);
      }else if(backbone.length){
        for(const [k,i] of backbone.entries())p[i]=backbonePoints[k];
      }else p[rootCandidates[variant%Math.max(1,rootCandidates.length)]??component[0]]={x:0,y:0};
      drawRemaining(pending,variant);
      consider();
      if(bestCost<1e-8)break;
    }
    for(const [k,i] of component.entries())p[i]=best[k];
    relieveCrowding();
    const crossed=edgeIds.some((id,k)=>edgeIds.slice(k+1).some(other=>bondCrosses(id,other)));
    const crowded=component.some(i=>component.some(j=>j>i&&distances[i*n+j]!==1&&distance(p[i],p[j])<.45))||
      edgeIds.some(id=>{
        const {a,b}=bonds[id];
        return component.some(i=>i!==a&&i!==b&&segmentClearance(p[a],p[b],p[i])>1.5);
      });
    consider();

    if((crossed||crowded)&&rings.length>=3){
      // Uma face externa convexa permite testar uma projeção baricêntrica
      // quando vários anéis de uma gaiola disputam a mesma região do desenho.
      const cyclicNeighbors=i=>neighbors[i].filter(e=>ringEdges.has(e.id)).map(e=>e.to);
      const linked=new Map(component.map(i=>[i,cyclicNeighbors(i)]).filter(([,list])=>list.length));
      const reachable=new Set(),queue=[rings[0][0]];
      reachable.add(queue[0]);
      for(let h=0;h<queue.length;h++)for(const j of linked.get(queue[h]))if(!reachable.has(j)){
        reachable.add(j);
        queue.push(j);
      }
      if(linked.size<=60&&reachable.size===linked.size)for(const boundary of rings.slice(0,6)){
        const fixed=new Set(boundary),interior=queue.filter(i=>!fixed.has(i));
        if(!interior.length)continue;
        drawRing(boundary);
        const center=boundary.reduce((sum,i)=>({x:sum.x+p[i].x/boundary.length,y:sum.y+p[i].y/boundary.length}),{x:0,y:0});
        for(const i of interior)p[i]=center;
        for(let sweep=0;sweep<90;sweep++)for(const i of interior){
          const list=linked.get(i);
          let x=0,y=0;
          for(const j of list){x+=p[j].x;y+=p[j].y;}
          p[i]={x:x/list.length,y:y/list.length};
        }
        const lengths=[...ringEdges].map(id=>distance(p[bonds[id].a],p[bonds[id].b]));
        const scale=lengths.reduce((sum,d)=>sum+d,0)/lengths.reduce((sum,d)=>sum+d*d,0);
        for(const i of queue)p[i]={x:p[i].x*scale,y:p[i].y*scale};
        drawRemaining(rings.filter(ring=>ring!==boundary),0);
        relieveCrowding(true);
        consider();
      }
    }
    return best;
  }

  const positions=new Float64Array(n*2);
  const drawings=components.map(component=>{
    const points=drawComponent(component),xs=points.map(q=>q.x),ys=points.map(q=>q.y);
    const x0=Math.min(...xs),y0=Math.min(...ys);
    return{component,points,x0,y0,width:Math.max(...xs)-x0,height:Math.max(...ys)-y0};
  });
  const margin=1.75;
  const rowWidth=Math.max(...drawings.map(d=>d.width+margin),Math.sqrt(drawings.reduce((sum,d)=>sum+(d.width+margin)*(d.height+margin),0))*1.5);
  let x=0,y=0,rowHeight=0;
  for(const {component,points,x0,y0,width,height} of drawings){
    if(x&&x+width+margin>rowWidth){x=0;y+=rowHeight+margin;rowHeight=0;}
    for(const [k,i] of component.entries()){
      positions[2*i]=(points[k].x-x0+x)*BL;
      positions[2*i+1]=(points[k].y-y0+y)*BL;
    }
    x+=width+margin;
    rowHeight=Math.max(rowHeight,height);
  }
  let preferredAxis=null;
  if(!cycles.length){
    let maximumDistance=-1;
    for(let i=0;i<n;i++)if(atoms[i].el==='C')for(let j=i+1;j<n;j++)if(atoms[j].el==='C'){
      const d=distances[i*n+j];
      if(d>maximumDistance){maximumDistance=d;preferredAxis=[i,j];}
    }
  }
  return standardizeLayoutOrientation(atoms,bonds,distances,positions,preferredAxis);
}

/* ================= Geometria 3D (otimizador por restrições) ================= */
export async function build3D(model,relax=false,seed=null,random=rnd,isCancelled=()=>false,onPreview=null){
  const A=model.atoms;
  if(!A.length)return null;
  const n0=A.length,idx=new Map(A.map((a,i)=>[a.id===undefined?i:a.id,i])),amap3=new Map(A.map((a,i)=>[a.id===undefined?i:a.id,a]));
  let sl=0;
  for(const b of model.bonds){const p=amap3.get(b.a),q=amap3.get(b.b);
    sl+=Math.hypot(p.x-q.x,p.y-q.y);
  }
  const sc=1.5/((model.bonds.length?sl/model.bonds.length:BL)||BL);
  let cx=0,cy=0;
  for(const a of A){cx+=a.x;
    cy+=a.y;
  }cx/=n0;
  cy/=n0;
  // Começa com profundidade real distribuída; o otimizador relaxa os comprimentos e ângulos.
  const el=A.map(a=>a.el),formalQ=A.map(a=>a.q||0),hc=A.map(a=>a._h||0),expectedN=n0+hc.reduce((s,x)=>s+x,0);
  if(expectedN>MAX_3D_ATOMS)throw new Error('A geometria 3D está limitada a '+MAX_3D_ATOMS+' átomos, incluindo hidrogênios implícitos.');
  const bonds=model.bonds.map(b=>{const t={a:idx.get(b.a),b:idx.get(b.b),o:b.o};
    if(b.dir){t.dir=b.dir;t.dirFrom=idx.get(b.dirFrom);}
    return t;
  });
  const bondSig=b=>Math.min(b.a,b.b)+':'+Math.max(b.a,b.b)+':'+b.o;
  const seedBonds=seed&&Array.isArray(seed.bonds)?seed.bonds.filter(b=>b.a<n0&&b.b<n0):[];
  const seedBondSet=new Set(seedBonds.map(bondSig)),currentBondSet=new Set(bonds.map(bondSig));
  const seedOK=!!seed&&Array.isArray(seed.atoms)&&seed.atoms.length===expectedN&&Array.isArray(seed.bonds)&&
    A.every((a,i)=>seed.atoms[i]&&seed.atoms[i].el===a.el&&(Number(seed.atoms[i].q)||0)===(Number(a.q)||0))&&
    seedBondSet.size===currentBondSet.size&&[...currentBondSet].every(k=>seedBondSet.has(k));
  const X=A.map((a,i)=>{const s=seedOK?seed.atoms[i]:null;
    return s?[s.x,s.y,s.z]:[(a.x-cx)*sc,-(a.y-cy)*sc,(random()-.5)*1.8];
  });
  const hIds=A.map(()=>[]);
  const nbh=A.map(()=>[]);
  for(const b of bonds){nbh[b.a].push({n:b.b,o:b.o});
    nbh[b.b].push({n:b.a,o:b.o});
  }
  const multi=i=>nbh[i].some(e=>e.o>=2);
  const HYB_GEO={1:{type:'sp',angle:180,single:.96,planar:true},2:{type:'sp2',angle:120,single:.97,planar:true},3:{type:'sp3',angle:109.5,single:1,planar:false}};
  const valenceElectrons={B:3,C:4,N:5,O:6,Si:4,P:5,S:6,Se:6};
  const hyb=A.map((a,i)=>{
    let d=0,t=0,bondOrder=hc[i];
    for(const e of nbh[i]){if(e.o===3)t++;
      else if(e.o===2)d++;
      bondOrder+=e.o;
    }
    const tot=nbh[i].length+hc[i],e=el[i];
    let h=3;
    if(t||d>=2){
      const nonbonding=valenceElectrons[e]-formalQ[i]-bondOrder;
      h=tot===2&&nonbonding>=2?2:1;
    }
    else if(d)h=2;
    else if(e==='N'&&tot<=3&&nbh[i].some(x=>multi(x.n)))h=2;
    else if((e==='O'||e==='S')&&nbh[i].length===2&&nbh[i].some(x=>multi(x.n)))h=2;
    if((e==='S'||e==='P')&&tot>=3)h=3;
    return h;
  });
  // hidrogênios explícitos
  for(let i=0;i<n0;i++){
    if(!hc[i])continue;
    let sx=0,sy=0;
    for(const e of nbh[i]){const dx=X[e.n][0]-X[i][0],dy=X[e.n][1]-X[i][1],l=Math.hypot(dx,dy)||1;
      sx+=dx/l;
      sy+=dy/l;
    }
    let ang=Math.atan2(-sy,-sx);
    if(Math.hypot(sx,sy)<.25)ang=random()*2*PI;
    for(let k=0;k<hc[i];k++){
      let t=ang,z;
      if(hyb[i]<3){if(hc[i]===2)t=ang+(k?1:-1)*PI/3;
        else if(hc[i]>2)t=ang+k*2*PI/hc[i];
        z=.02*(random()-.5);
      }
      else{t=ang+(random()-.5)*2.5;
        z=(random()-.5)*1.6;
      }
      const hi=X.length;
      el.push('H');
      hyb.push(0);
      formalQ.push(0);
      const hs=seedOK?seed.atoms[hi]:null;
      X.push(hs&&hs.el==='H'?[hs.x,hs.y,hs.z]:[X[i][0]+1.05*Math.cos(t),X[i][1]+1.05*Math.sin(t),X[i][2]+z]);
      bonds.push({a:i,b:hi,o:1});
      hIds[i].push(hi);
    }
  }
  for(let i=0;!seedOK&&i<n0;i++){const stereo=A[i].stereo;
    if(!stereo||!Number.isInteger(stereo.wedgeRef)||![-1,1].includes(stereo.wedgeSign))continue;
    const neighbor=idx.get(stereo.wedgeRef);
    if(!Number.isInteger(neighbor))continue;
    const depth=.9*stereo.wedgeSign;
    X[neighbor][2]=X[i][2]+depth;
    if(stereo.refs.includes(null)&&hIds[i].length)X[hIds[i][0]][2]=X[i][2]-depth;
  }
  const N=X.length,nb=X.map(()=>[]);
  for(const b of bonds){nb[b.a].push({n:b.b,o:b.o});
    nb[b.b].push({n:b.a,o:b.o});
  }
  const key=(i,j)=>i<j?i*N+j:j*N+i,cons=new Map();
  const setC=(i,j,d,k)=>cons.set(key(i,j),{i:Math.min(i,j),j:Math.max(i,j),d,k});
  const Rc=e=>(EL[e]||{rc:1}).rc,Rv=e=>(EL[e]||{rv:1.8}).rv;
  const rr=findRings(n0,bonds.filter(b=>b.a<n0&&b.b<n0).map(b=>[b.a,b.b]));
  const planar=rr.filter(r=>r.length>=5&&r.length<=7&&r.every(i=>(HYB_GEO[hyb[i]]||HYB_GEO[3]).planar&&hyb[i]===2));
  const pb=new Set();
  for(const r of planar)for(let k=0;k<r.length;k++)pb.add(key(r[k],r[(k+1)%r.length]));
  const blen=b=>{let d=Rc(el[b.a])+Rc(el[b.b]);
    if(pb.has(key(b.a,b.b)))return d*.94;
    if(b.o===2)d*=.88;
    else if(b.o===3)d*=.79;
    else d*=Math.sqrt((HYB_GEO[hyb[b.a]]||HYB_GEO[3]).single*(HYB_GEO[hyb[b.b]]||HYB_GEO[3]).single);
    return d;
  };
  for(const b of bonds)setC(b.a,b.b,blen(b),1);
  const BLen=(i,j)=>cons.get(key(i,j)).d;
  // Uma ligação pode ser eixo de rotação só se sua remoção separar
  // o grafo. A busca não depende do tamanho dos ciclos encontrados.
  const bridges=new Set(),visitOrder=new Int16Array(N).fill(-1);
  let nextVisit=0;
  function visitBridges(atom,parent){
    const start=nextVisit++;
    visitOrder[atom]=start;
    let lowest=start;
    for(const {n:neighbor} of nb[atom]){
      if(neighbor===parent)continue;
      if(visitOrder[neighbor]>=0)lowest=Math.min(lowest,visitOrder[neighbor]);
      else{
        const reached=visitBridges(neighbor,atom);
        if(reached>start)bridges.add(key(atom,neighbor));
        lowest=Math.min(lowest,reached);
      }
    }
    return lowest;
  }
  for(let i=0;i<N;i++)if(visitOrder[i]<0)visitBridges(i,-1);
  const linear=nb.map((list,i)=>hyb[i]===1&&list.length===2&&list.every(e=>bridges.has(key(i,e.n))));
  const linearAxes=[],linearVisited=new Set();
  for(let i=0;i<N;i++){
    if(!linear[i]||linearVisited.has(i))continue;
    let previous=nb[i].find(e=>!linear[e.n])?.n;
    if(previous===undefined)continue;
    const path=[previous],lengths=[0];
    let current=i;
    while(linear[current]&&!linearVisited.has(current)){
      linearVisited.add(current);
      path.push(current);
      lengths.push(lengths[lengths.length-1]+BLen(previous,current));
      const next=nb[current].find(e=>e.n!==previous).n;
      previous=current;current=next;
    }
    if(linear[current])continue;
    path.push(current);
    lengths.push(lengths[lengths.length-1]+BLen(previous,current));
    const mean=lengths.reduce((sum,d)=>sum+d,0)/lengths.length;
    linearAxes.push({path,offsets:lengths.map(d=>d-mean)});
  }
  const rotors=[];
  function branchBeyond(from,to){
    const visited=new Set([from,to]),queue=[to];
    for(let h=0;h<queue.length;h++)for(const {n:next} of nb[queue[h]]){
      if(!visited.has(next)){visited.add(next);queue.push(next);}
    }
    return queue;
  }
  function addRotor(left,right,leftInner,rightInner,leftRefs,rightRefs,kind,target=null){
    if(!leftRefs.length||!rightRefs.length)return false;
    if(!bridges.has(key(left,leftInner))||!bridges.has(key(right,rightInner)))return false;
    const sideRight=branchBeyond(rightInner,right);
    const sideLeft=branchBeyond(leftInner,left);
    const sign=sideRight.length<=sideLeft.length?1:-1;
    const moving=(sign===1?sideRight:sideLeft).filter(i=>i!==left&&i!==right);
    if(!moving.length)return false;
    const rotor={left,right,leftRefs,rightRefs,kind,target,moving,sign,contacts:[]};
    if(kind==='aryl')rotor.ringSides=[sideLeft,sideRight];
    rotors.push(rotor);
    return true;
  }
  // Tipos de torção flexível definidos pelas ligações e pelos vizinhos, sem tabelas de moléculas.
  const planarRingNeighbors=nb.map((list,i)=>list.filter(e=>pb.has(key(i,e.n))).map(e=>e.n));
  const flexiblePiBonds=new Set();
  for(const {a,b,o} of bonds){
    if(o!==1||el[a]!=='C'||el[b]!=='C'||!bridges.has(key(a,b)))continue;
    if(hyb[a]===3&&hyb[b]===3&&[a,b].every(i=>nb[i].length===4&&nb[i].every(e=>e.o===1))){
      const left=nb[a].filter(e=>e.n!==b).map(e=>e.n),right=nb[b].filter(e=>e.n!==a).map(e=>e.n);
      addRotor(a,b,b,a,left,right,'tetrahedral');
    }else if(planarRingNeighbors[a].length===2&&planarRingNeighbors[b].length===2){
      if(addRotor(a,b,b,a,planarRingNeighbors[a],planarRingNeighbors[b],'aryl'))flexiblePiBonds.add(key(a,b));
    }
  }
  const angOf=(c,a,b)=>{
    for(const r of rr)if(r.length<6&&r.includes(c)&&r.includes(a)&&r.includes(b)){const m=r.length;
      return m===3?60:m===4?90:(hyb[c]===2?108:105);
    }
    if(hyb[c]===1||hyb[c]===2)return (HYB_GEO[hyb[c]]||HYB_GEO[3]).angle;
    const e=el[c],t=nb[c].length;
    if(e==='N')return t>=4?109.5:107;
    if(e==='O')return t>=3?109.5:104.5;
    if(e==='S')return t>=4?109.5:98;
    if(e==='P')return t>=4?109.5:100;
    return 109.5;
  };
  const rad=PI/180;
  // Coplanaridade local por centro sp²: estes vínculos não prendem planos
  // distintos à mesma coordenada z.
  const localPlanarity=[];
  for(let c=0;c<N;c++)if(hyb[c]===2){const ligands=nb[c].map(e=>e.n);
    for(let a=0;a<ligands.length;a++)for(let b=a+1;b<ligands.length;b++)for(let d=b+1;d<ligands.length;d++){
      const refs=[ligands[a],ligands[b],ligands[d]],scale=refs.reduce((sum,i)=>sum+BLen(c,i),0)/3;
      localPlanarity.push({center:c,refs,scale:Math.max(.1,scale)});
    }
  }
  for(let c=0;c<N;c++){
    if(linear[c])continue;
    const ns=nb[c];
    for(let p=0;p<ns.length;p++)for(let q=p+1;q<ns.length;q++){
      const a=ns[p].n,b=ns[q].n;
      if(cons.has(key(a,b)))continue;
      const l1=BLen(c,a),l2=BLen(c,b),th=angOf(c,a,b)*rad;
      setC(a,b,Math.sqrt(l1*l1+l2*l2-2*l1*l2*Math.cos(th)),.9);
    }}
  for(const r of planar){
    const m=r.length;
    let s=0;
    for(let k=0;k<m;k++)s+=BLen(r[k],r[(k+1)%m]);
    s/=m;
    for(let p=0;p<m;p++)for(let q=p+1;q<m;q++){const kk=Math.min(q-p,m-(q-p));
      setC(r[p],r[q],s*Math.sin(kk*PI/m)/Math.sin(PI/m),1);
    }
  }
  for(const db of bonds)if(db.o===2){
    const left=Math.min(db.a,db.b),right=Math.max(db.a,db.b);
    const ml=doubleBondMarkAt(bonds,left,right,left),mr=doubleBondMarkAt(bonds,right,left,left);
    if(ml&&mr&&ml.sub!==mr.sub){const cis=ml.sign!==mr.sign,l1=BLen(left,ml.sub),l2=BLen(left,right),l3=BLen(right,mr.sub),Ax=l1*Math.cos(120*rad),Ay=l1*Math.sin(120*rad),Dx=l2-l3*Math.cos(120*rad),Dy=(cis?1:-1)*l3*Math.sin(120*rad);
      setC(ml.sub,mr.sub,Math.hypot(Ax-Dx,Ay-Dy),1.2);
    }
  }
  // A torção terminal dos cumulenos alterna com a quantidade de duplas:
  // pares são ortogonais; ímpares são coplanares. Em ciclos, onde não se
  // pode girar uma extremidade isoladamente, usamos uma distância cruzada.
  const doubleNeighbors=Array.from({length:n0},()=>[]);
  for(const b of bonds)if(b.o===2&&b.a<n0&&b.b<n0&&el[b.a]==='C'&&el[b.b]==='C'){
    doubleNeighbors[b.a].push(b.b);doubleNeighbors[b.b].push(b.a);
  }
  const visitedDouble=new Set();
  for(let start=0;start<n0;start++)if(hyb[start]===2&&doubleNeighbors[start].length===1){
    const path=[start],edges=[];let previous=-1,current=start,valid=true;
    while(true){
      const nexts=doubleNeighbors[current].filter(i=>i!==previous);
      if(nexts.length!==1){valid=false;break;}
      const next=nexts[0],edgeKey=key(current,next);
      if(visitedDouble.has(edgeKey)){valid=false;break;}
      edges.push({key:edgeKey,a:current,b:next});path.push(next);
      if(doubleNeighbors[next].length===1&&hyb[next]===2)break;
      if(doubleNeighbors[next].length!==2||hyb[next]!==1){valid=false;break;}
      previous=current;current=next;
    }
    for(const edge of edges)visitedDouble.add(edge.key);
    if(!valid||edges.length<2||hyb[path[path.length-1]]!==2)continue;
    const left=path[0],right=path[path.length-1],leftInner=path[1],rightInner=path[path.length-2];
    const leftSub=nb[left].find(e=>e.n!==leftInner)?.n,rightSub=nb[right].find(e=>e.n!==rightInner)?.n;
    if(!Number.isInteger(leftSub)||!Number.isInteger(rightSub)||leftSub===rightSub)continue;
    const backbone=edges.reduce((sum,edge)=>sum+BLen(edge.a,edge.b),0);
    const leftLength=BLen(left,leftSub),rightLength=BLen(right,rightSub);
    const leftAngle=angOf(left,leftInner,leftSub)*rad,rightAngle=angOf(right,rightInner,rightSub)*rad;
    const axial=backbone-leftLength*Math.cos(leftAngle)-rightLength*Math.cos(rightAngle);
    const leftRadial=leftLength*Math.sin(leftAngle),rightRadial=rightLength*Math.sin(rightAngle);
    let radialCos=0;
    if(edges.length%2){
      const ref=(i,k)=>k===2&&!seedOK?0:X[i][k],axis0=[ref(right,0)-ref(left,0),ref(right,1)-ref(left,1),ref(right,2)-ref(left,2)],axisLength=Math.hypot(...axis0)||1,axis=axis0.map(v=>v/axisLength);
      const radial=(center,sub)=>{const v=[ref(sub,0)-ref(center,0),ref(sub,1)-ref(center,1),ref(sub,2)-ref(center,2)],along=dot3(v,axis);return[v[0]-along*axis[0],v[1]-along*axis[1],v[2]-along*axis[2]];};
      const l=radial(left,leftSub),r=radial(right,rightSub),orientation=dot3(l,r);
      radialCos=Math.abs(orientation)>1e-8?Math.sign(orientation):1;
    }
    if(addRotor(left,right,leftInner,rightInner,[leftSub],[rightSub],'cumulene',radialCos))continue;
    if(cons.has(key(leftSub,rightSub)))continue;
    const target=Math.sqrt(Math.max(0,axial*axial+leftRadial*leftRadial+rightRadial*rightRadial-2*leftRadial*rightRadial*radialCos));
    setC(leftSub,rightSub,target,.9);
  }
  for(const b of bonds){
    const i=b.a,j=b.b;
    if(i>=n0||j>=n0||hyb[i]!==2||hyb[j]!==2||pb.has(key(i,j))||flexiblePiBonds.has(key(i,j)))continue;
    const ux=X[j][0]-X[i][0],uy=X[j][1]-X[i][1];
    for(const ea of nb[i]){const a=ea.n;
      if(a===j)continue;
      const sa=ux*(X[a][1]-X[i][1])-uy*(X[a][0]-X[i][0]);
      for(const eb of nb[j]){const c=eb.n;
        if(c===i||c===a)continue;
        const sb=ux*(X[c][1]-X[i][1])-uy*(X[c][0]-X[i][0]);
        if(Math.abs(sa)<1e-3||Math.abs(sb)<1e-3||cons.has(key(a,c)))continue;
        const cis=(sa>0)===(sb>0),l1=BLen(i,a),l2=BLen(i,j),l3=BLen(j,c);
        const Ax=l1*Math.cos(120*rad),Ay=l1*Math.sin(120*rad),Dx=l2-l3*Math.cos(120*rad),Dy=(cis?1:-1)*l3*Math.sin(120*rad);
        setC(a,c,Math.hypot(Ax-Dx,Ay-Dy),.8);
      }}
  }
  const Dm=new Int16Array(N*N).fill(-1);
  for(let s=0;s<N;s++){const q=[s];
    Dm[s*N+s]=0;
    for(let h=0;h<q.length;h++){const u=q[h];
      for(const e of nb[u])if(Dm[s*N+e.n]<0){Dm[s*N+e.n]=Dm[s*N+u]+1;
        q.push(e.n);
      }}}
  const rep=[];
  for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){
    if(cons.has(key(i,j)))continue;
    const dd=Dm[i*N+j];
    if(dd>=0&&dd<3)continue;
    rep.push({i,j,d:.75*(Rv(el[i])+Rv(el[j]))});
  }
  for(const rotor of rotors){
    if(rotor.kind==='cumulene')continue;
    const movingSet=new Set(rotor.moving),nearMoving=[],nearFixed=[];
    const fixedPivot=rotor.sign===1?rotor.left:rotor.right,movingPivot=rotor.sign===1?rotor.right:rotor.left;
    for(let i=0;i<N;i++){
      const moving=movingSet.has(i),pivot=moving?movingPivot:fixedPivot,d=Dm[pivot*N+i];
      if(d>=1&&d<=3&&i!==rotor.left&&i!==rotor.right)(moving?nearMoving:nearFixed).push(i);
    }
    for(const i of nearMoving)for(const j of nearFixed){
      const d=Dm[i*N+j];
      if(d<3||d>5)continue;
      // Atenuação para vizinhos próximos na topologia, onde a geometria
      // das ligações já determina parte da separação.
      const scale=d===3?.80:d===4?.88:1;
      rotor.contacts.push({i,j,clearance:scale*(Rv(el[i])+Rv(el[j]))});
    }
    if(rotor.kind==='tetrahedral'){
      const l=rotor.leftRefs.filter(i=>el[i]!=='H'),r=rotor.rightRefs.filter(i=>el[i]!=='H');
      if(l.length===1&&r.length===1)rotor.anti=[l[0],r[0]];
    }
  }
  const P=new Float64Array(N*3);
  X.forEach((p,i)=>{P[3*i]=p[0];
    P[3*i+1]=p[1];
    P[3*i+2]=p[2];
  });
  const position=i=>[P[3*i],P[3*i+1],P[3*i+2]];
  function projectLinearAxes(rate){
    for(const {path,offsets} of linearAxes){
      const center=[0,0,0],direction=[0,0,0];
      for(const [k,i] of path.entries())for(let dim=0;dim<3;dim++){
        const v=P[3*i+dim];
        center[dim]+=v/path.length;
        direction[dim]+=offsets[k]*v;
      }
      const length=Math.hypot(...direction);
      if(length<1e-10)continue;
      for(const [k,i] of path.entries())for(let dim=0;dim<3;dim++){
        const j=3*i+dim,goal=center[dim]+offsets[k]*direction[dim]/length;
        P[j]+=(goal-P[j])*rate;
      }
    }
  }
  function projectPlanarRings(rate){
    for(const ring of planar){
      // A normal vem da área orientada do polígono. Cada anel tem seu
      // próprio plano, que pode girar em relação ao de outro anel.
      const center=[0,0,0],normal=[0,0,0];
      for(const i of ring)for(let k=0;k<3;k++)center[k]+=P[3*i+k]/ring.length;
      const rays=ring.map(i=>sub3(position(i),center));
      for(let i=0;i<ring.length;i++){
        const area=cross3(rays[i],rays[(i+1)%ring.length]);
        for(let k=0;k<3;k++)normal[k]+=area[k];
      }
      const norm2=dot3(normal,normal);
      if(norm2<1e-10)continue;
      for(const [j,i] of ring.entries()){
        const amount=rate*dot3(rays[j],normal)/norm2;
        for(let k=0;k<3;k++)P[3*i+k]-=amount*normal[k];
      }
    }
  }
  function rotateBranch(atoms,origin,axis,delta){
    if(Math.abs(delta)<1e-6)return;
    const c=Math.cos(delta),s=Math.sin(delta);
    for(const i of atoms){
      const v=sub3(position(i),origin),turn=cross3(axis,v),along=dot3(v,axis)*(1-c);
      for(let k=0;k<3;k++)P[3*i+k]=origin[k]+c*v[k]+s*turn[k]+along*axis[k];
    }
  }
  function alignArylBranch(atoms,center,refs,direction){
    // A ligação externa ocupa a bissetriz do ângulo trigonal do
    // carbono do anel. Girar o ramo inteiro conserva a forma do anel.
    const rays=refs.map(i=>sub3(position(i),center));
    const lengths=rays.map(v=>Math.hypot(...v));
    if(lengths.some(d=>d<1e-8))return;
    const outward=rays[0].map((v,k)=>-v/lengths[0]-rays[1][k]/lengths[1]);
    const product=dot3(outward,direction);
    let axis=cross3(outward,direction),axisLength=Math.hypot(...axis);
    if(axisLength<1e-8){
      if(product>=0)return;
      axis=cross3(direction,rays[0]);
      axisLength=Math.hypot(...axis);
      if(axisLength<1e-8)return;
      rotateBranch(atoms,center,axis.map(v=>v/axisLength),PI);
      return;
    }
    rotateBranch(atoms,center,axis.map(v=>v/axisLength),Math.atan2(axisLength,product));
  }
  function orientRotor(rotor){
    const {left,right,leftRefs,rightRefs,kind,target,moving,sign,contacts}=rotor;
    const origin=position(left),axis=sub3(position(right),origin),length=Math.hypot(...axis);
    if(length<1e-8)return;
    for(let k=0;k<3;k++)axis[k]/=length;
    const rightCenter=position(right);
    if(kind==='aryl'){
      alignArylBranch(rotor.ringSides[0],origin,leftRefs,axis);
      alignArylBranch(rotor.ringSides[1],rightCenter,rightRefs,axis.map(v=>-v));
    }
    const radial=(i,center)=>{
      const v=sub3(position(i),center),along=dot3(v,axis);
      return v.map((value,k)=>value-along*axis[k]);
    };
    const l=leftRefs.map(i=>radial(i,origin)),r=rightRefs.map(i=>radial(i,rightCenter));
    const angleBetween=(a,b)=>Math.atan2(dot3(axis,cross3(a,b)),dot3(a,b));
    const phi=angleBetween(l[0],r[0]);
    let bestDelta=0;
    if(kind==='cumulene'){
      const wrap=(angle)=>Math.atan2(Math.sin(angle),Math.cos(angle));
      const desired=target===0?(phi<0?-PI/2:PI/2):target===1?0:PI;
      bestDelta=wrap(desired-phi);
    }else{
      // As distâncias entre os ramos podem ser avaliadas em função de
      // uma rotação rígida, sem reconstruir o restante da molécula.
      const contactTerms=contacts.map(({i,j,clearance})=>{
        const a=sub3(position(i),origin),b=sub3(position(j),origin),turn=cross3(axis,a),along=dot3(a,axis);
        const parallel=along*dot3(b,axis);
        return{clearance,base:dot3(a,a)+dot3(b,b)-2*parallel,c:dot3(a,b)-parallel,s:dot3(turn,b)*sign};
      });
      const stericCost=delta=>{
        const c=Math.cos(delta),s=Math.sin(delta);
        let sum=0;
        for(const term of contactTerms){
          const d=Math.sqrt(Math.max(0,term.base-2*(term.c*c+term.s*s)));
          sum+=Math.max(0,term.clearance-d)**2;
        }
        return sum;
      };
      let bestCost=Infinity;
      const consider=(delta,cost)=>{
        if(cost<bestCost-1e-9){bestCost=cost;bestDelta=delta;}
      };
      if(kind==='tetrahedral'){
        // A soma sobre os nove diedros é invariante à escolha do
        // primeiro ligante. Os mínimos se repetem a cada 120 graus.
        let c=0,s=0;
        for(const a of l)for(const b of r){
          const phase=3*angleBetween(a,b);
          c+=Math.cos(phase);s+=Math.sin(phase);
        }
        const delta=(PI-Math.atan2(s,c))/3;
        const anti=rotor.anti?angleBetween(l[leftRefs.indexOf(rotor.anti[0])],r[rightRefs.indexOf(rotor.anti[1])]):null;
        for(let k=-1;k<=1;k++){
          const candidate=delta+k*2*PI/3;
          const antiCost=anti===null?0:.20*(1+Math.cos(anti+candidate));
          consider(candidate,stericCost(candidate)+antiCost+.002*(1-Math.cos(candidate)));
        }
      }else{
        // A conjugação aproxima os planos e o impedimento estérico
        // pode afastá-los. Ambos os termos são contínuos e periódicos.
        const conjugationWeight=.4;
        const energy=delta=>stericCost(delta)+conjugationWeight*Math.sin(phi+delta)**2+.002*(1-Math.cos(delta));
        for(let k=-18;k<18;k++){
          const candidate=k*PI/18;
          consider(candidate,energy(candidate));
        }
        const coarse=bestDelta;
        for(let k=-5;k<=5;k++){
          const candidate=coarse+k*PI/180;
          consider(candidate,energy(candidate));
        }
      }
    }
    rotateBranch(moving,origin,axis,sign*bestDelta);
  }
  const orientRotors=()=>{for(const rotor of rotors)orientRotor(rotor);};
  const anchorP=new Float64Array(P),anchorCenter=[0,0,0];
  // Mantém a projeção inicial 3D alinhada ao desenho 2D, para que as cunhas
  // continuem indicando o mesmo lado quando a cena abre na vista padrão.
  for(let i=0;i<n0;i++)anchorP[3*i+2]=0;
  for(let i=0;i<n0;i++){anchorCenter[0]+=anchorP[3*i];
    anchorCenter[1]+=anchorP[3*i+1];
    anchorCenter[2]+=anchorP[3*i+2];
  }
  for(let k=0;k<3;k++)anchorCenter[k]/=n0;
  const norm3=v=>{const d=Math.hypot(v[0],v[1],v[2])||1;
    return v.map(x=>x/d);
  };
  const stereoConstraints=[];
  for(let i=0;i<n0;i++)if(A[i].stereo){const refs=A[i].stereo.refs.map(r=>r===null?hIds[i][0]:idx.get(r));
    if(refs.length===4&&refs.every(Number.isInteger)){const radii=refs.map(r=>Math.hypot(X[r][0]-X[i][0],X[r][1]-X[i][1],X[r][2]-X[i][2])),mean=radii.reduce((s,r)=>s+r,0)/4;
      stereoConstraints.push({refs,parity:A[i].stereo.parity,target:Math.max(.2,.42*mean*mean*mean)});
    }
  }
  const stereoPush=(stereo,rate=.55,maxStep=.2)=>{const [i,j,k,l]=stereo.refs;
    const p=r=>[P[3*r],P[3*r+1],P[3*r+2]],addScaled=(r,g,f)=>{P[3*r]+=g[0]*f;P[3*r+1]+=g[1]*f;P[3*r+2]+=g[2]*f;};
    const p0=p(i),p1=p(j),p2=p(k),p3=p(l),u=sub3(p0,p3),v=sub3(p1,p3),w=sub3(p2,p3),g0=cross3(v,w),g1=cross3(w,u),g2=cross3(u,v),g3=[-g0[0]-g1[0]-g2[0],-g0[1]-g1[1]-g2[1],-g0[2]-g1[2]-g2[2]],volume=dot3(u,g0),signed=volume*stereo.parity,norm2=[g0,g1,g2,g3].reduce((sum,g)=>sum+dot3(g,g),0);
    if(signed>=stereo.target||norm2<1e-10)return signed>=stereo.target-.04;
    const f=Math.min(maxStep,(stereo.target-signed)*rate/norm2)*stereo.parity;
    addScaled(i,g0,f);addScaled(j,g1,f);addScaled(k,g2,f);addScaled(l,g3,f);
    return false;
  };
  const localPlanarityData=constraint=>{
    const[c0,c1,c2]=constraint.refs,center=constraint.center;
    const u=[P[3*c0]-P[3*center],P[3*c0+1]-P[3*center+1],P[3*c0+2]-P[3*center+2]];
    const v=[P[3*c1]-P[3*center],P[3*c1+1]-P[3*center+1],P[3*c1+2]-P[3*center+2]];
    const w=[P[3*c2]-P[3*center],P[3*c2+1]-P[3*center+1],P[3*c2+2]-P[3*center+2]];
    const g0=cross3(v,w),g1=cross3(w,u),g2=cross3(u,v),g3=[-g0[0]-g1[0]-g2[0],-g0[1]-g1[1]-g2[1],-g0[2]-g1[2]-g2[2]];
    return{volume:dot3(u,g0),gradients:[g3,g0,g1,g2],norm2:[g0,g1,g2,g3].reduce((sum,g)=>sum+dot3(g,g),0)};
  };
  const localPlanarityPush=(constraint,rate=.55,maxStep=.16)=>{
    const data=localPlanarityData(constraint);
    if(data.norm2<1e-10)return;
    const f=Math.max(-maxStep,Math.min(maxStep,-rate*data.volume/data.norm2));
    [constraint.center,...constraint.refs].forEach((atom,index)=>{
      const g=data.gradients[index],offset=3*atom;
      P[offset]+=g[0]*f;P[offset+1]+=g[1]*f;P[offset+2]+=g[2]*f;
    });
  };
  let anchorI=0,anchorD=-1;
  for(let i=0;i<n0;i++){const d=Math.hypot(anchorP[3*i]-anchorCenter[0],anchorP[3*i+1]-anchorCenter[1],anchorP[3*i+2]-anchorCenter[2]);
    if(d>anchorD){anchorD=d;
      anchorI=i;
    }}
  let anchorJ=-1,anchorArea=0;
  const refU=norm3([anchorP[3*anchorI]-anchorCenter[0],anchorP[3*anchorI+1]-anchorCenter[1],anchorP[3*anchorI+2]-anchorCenter[2]]);
  for(let i=0;i<n0;i++)if(i!==anchorI){const v=[anchorP[3*i]-anchorCenter[0],anchorP[3*i+1]-anchorCenter[1],anchorP[3*i+2]-anchorCenter[2]],proj=dot3(v,refU),perp=[v[0]-proj*refU[0],v[1]-proj*refU[1],v[2]-proj*refU[2]],area=Math.hypot(...perp);
    if(cross3(refU,perp)[2]>1e-8&&area>anchorArea){anchorArea=area;
      anchorJ=i;
    }}
  const makeFrame=(pos,center)=>{
    let u=norm3([pos[3*anchorI]-center[0],pos[3*anchorI+1]-center[1],pos[3*anchorI+2]-center[2]]);
    let v=anchorJ>=0?[pos[3*anchorJ]-center[0],pos[3*anchorJ+1]-center[1],pos[3*anchorJ+2]-center[2]]:[0,0,0];
    let proj=dot3(v,u);
    v=[v[0]-proj*u[0],v[1]-proj*u[1],v[2]-proj*u[2]];
    if(Math.hypot(...v)<1e-8){let h=[-u[1],u[0],0];
      if(Math.hypot(...h)<1e-8)h=[0,1,0];
      const d=dot3(h,u);
      v=[h[0]-d*u[0],h[1]-d*u[1],h[2]-d*u[2]];
    }
    v=norm3(v);
    const w=norm3(cross3(u,v));
    v=norm3(cross3(w,u));
    return[u,v,w];
  };
  const anchorAxes=makeFrame(anchorP,anchorCenter);
  const alignCoords=pos=>{
    if(n0<2||anchorD<1e-8)return new Float64Array(pos);
    const center=[0,0,0];
    for(let i=0;i<n0;i++){center[0]+=pos[3*i];
      center[1]+=pos[3*i+1];
      center[2]+=pos[3*i+2];
    }
    for(let k=0;k<3;k++)center[k]/=n0;
    const axes=makeFrame(pos,center),out=new Float64Array(pos.length);
    for(let i=0;i<N;i++){
      const v=[pos[3*i]-center[0],pos[3*i+1]-center[1],pos[3*i+2]-center[2]],c=[dot3(v,axes[0]),dot3(v,axes[1]),dot3(v,axes[2])];
      for(let k=0;k<3;k++)out[3*i+k]=anchorCenter[k]+c[0]*anchorAxes[0][k]+c[1]*anchorAxes[1][k]+c[2]*anchorAxes[2][k];
    }
    return out;
  };
  const C=[...cons.values()],baseIters=Math.round(Math.max(220,Math.min(650,55000/N)));
  const RELAX_MAX_DURATION=10_000,RELAX_ENERGY_CHECK_MS=250,RELAX_ENERGY_PATIENCE_MS=1_800;
  const relaxStart=performance.now();
  let it=0,lastYield=relaxStart,lastPreview=relaxStart,lastEnergyCheck=relaxStart,lastEnergyImprovement=relaxStart,relaxConverged=false;
  // Energia de convergência do otimizador: resíduos geométricos ponderados, não energia molecular física.
  const measureRelaxEnergy=()=>{
    let energy=0;
    for(const c of C){const i3=3*c.i,j3=3*c.j,dx=P[j3]-P[i3],dy=P[j3+1]-P[i3+1],dz=P[j3+2]-P[i3+2],error=Math.hypot(dx,dy,dz)-c.d;
      energy+=c.k*error*error;
    }
    for(const r of rep){const i3=3*r.i,j3=3*r.j,dx=P[j3]-P[i3],dy=P[j3+1]-P[i3+1],dz=P[j3+2]-P[i3+2],overlap=Math.max(0,r.d-Math.hypot(dx,dy,dz));
      energy+=.25*overlap*overlap;
    }
    for(const constraint of localPlanarity){const data=localPlanarityData(constraint),normalized=data.volume/(constraint.scale*constraint.scale*constraint.scale);
      energy+=.15*normalized*normalized;
    }
    for(const stereo of stereoConstraints){const [i,j,k,l]=stereo.refs,p0=[P[3*i],P[3*i+1],P[3*i+2]],p1=[P[3*j],P[3*j+1],P[3*j+2]],p2=[P[3*k],P[3*k+1],P[3*k+2]],p3=[P[3*l],P[3*l+1],P[3*l+2]],u=sub3(p0,p3),v=sub3(p1,p3),w=sub3(p2,p3),signed=dot3(u,cross3(v,w))*stereo.parity,deficit=Math.max(0,stereo.target-signed)/stereo.target;
      energy+=.05*deficit*deficit;
    }
    return energy/Math.max(1,C.length+rep.length*.25+stereoConstraints.length*.05+localPlanarity.length*.15);
  };
  let bestRelaxEnergy=relax?measureRelaxEnergy():Infinity,bestRelaxP=relax?new Float64Array(P):null;
  while(!isCancelled()&&(relax?performance.now()-relaxStart<RELAX_MAX_DURATION&&!relaxConverged:it<baseIters)){
    const nz=!relax&&it<baseIters*.35?.42*(1-it/(baseIters*.35)):0;
    if(nz)for(let i=0;i<N;i++){const k=3*i;
      P[k]+=(random()-.5)*nz;
      P[k+1]+=(random()-.5)*nz;
      P[k+2]+=(random()-.5)*nz;
    }
    for(const c of C){
      const i3=3*c.i,j3=3*c.j;
      let dx=P[j3]-P[i3],dy=P[j3+1]-P[i3+1],dz=P[j3+2]-P[i3+2],d=Math.sqrt(dx*dx+dy*dy+dz*dz);
      if(d<1e-6){dx=random()-.5;
        dy=random()-.5;
        dz=random()-.5;
        d=Math.sqrt(dx*dx+dy*dy+dz*dz)||1;
      }
      const f=(d-c.d)/d*.5*c.k;
      P[i3]+=dx*f;
      P[i3+1]+=dy*f;
      P[i3+2]+=dz*f;
      P[j3]-=dx*f;
      P[j3+1]-=dy*f;
      P[j3+2]-=dz*f;
    }
    for(const r of rep){
      const i3=3*r.i,j3=3*r.j;
      let dx=P[j3]-P[i3],dy=P[j3+1]-P[i3+1],dz=P[j3+2]-P[i3+2],d=Math.sqrt(dx*dx+dy*dy+dz*dz);
      if(d>=r.d)continue;
      if(d<1e-6){dx=random()-.5;
        dy=random()-.5;
        dz=random()-.5;
        d=Math.sqrt(dx*dx+dy*dy+dz*dz)||1;
      }
      const f=(d-r.d)/d*.25;
      P[i3]+=dx*f;
      P[i3+1]+=dy*f;
      P[i3+2]+=dz*f;
      P[j3]-=dx*f;
      P[j3+1]-=dy*f;
      P[j3+2]-=dz*f;
    }
    for(const constraint of localPlanarity)localPlanarityPush(constraint);
    for(const stereo of stereoConstraints)stereoPush(stereo);
    projectLinearAxes(.9);
    projectPlanarRings(.8);
    if(it%16===15)orientRotors();
    it++;
    const now=performance.now();
    if(relax&&now-lastEnergyCheck>=RELAX_ENERGY_CHECK_MS){
      orientRotors();
      const energy=measureRelaxEnergy(),meaningfulDrop=Math.max(1e-9,bestRelaxEnergy*1e-5);
      if(energy<bestRelaxEnergy-meaningfulDrop){bestRelaxEnergy=energy;bestRelaxP=new Float64Array(P);lastEnergyImprovement=now;}
      if(now-lastEnergyImprovement>=RELAX_ENERGY_PATIENCE_MS)relaxConverged=true;
      lastEnergyCheck=now;
    }
    if(relax&&now-lastPreview>=180&&onPreview&&!isCancelled()){
      orientRotors();
      const Q=alignCoords(P);
      let px=0,py=0,pz=0;
      for(let i=0;i<N;i++){px+=Q[3*i];
        py+=Q[3*i+1];
        pz+=Q[3*i+2];
      }px/=N;
      py/=N;
      pz/=N;
      const preview={atoms:el.map((e,i)=>({el:e,q:formalQ[i]||0,x:Q[3*i]-px,y:Q[3*i+1]-py,z:Q[3*i+2]-pz})),bonds:bonds.map(b=>({a:b.a,b:b.b,o:b.o}))};
      const progress=Math.min(100,Math.round((now-relaxStart)/RELAX_MAX_DURATION*100));
      onPreview(preview,progress);
      lastPreview=now;
    }
    if(performance.now()-lastYield>=12){await new Promise(resolve=>setTimeout(resolve,0));
      lastYield=performance.now();
    }
  }
  if(isCancelled())return null;
  if(relax&&bestRelaxP)P.set(bestRelaxP);
  if(stereoConstraints.length){
    // Centros quirais em anéis fundidos podem competir com as restrições de
    // distância. Continue assentando os comprimentos e os volumes assinados
    // até estabilizar a configuração, com margem para esses sistemas rígidos.
    for(let pass=0;pass<128;pass++){
      for(const c of C){const i3=3*c.i,j3=3*c.j;
        let dx=P[j3]-P[i3],dy=P[j3+1]-P[i3+1],dz=P[j3+2]-P[i3+2],d=Math.sqrt(dx*dx+dy*dy+dz*dz)||1;
        const f=(d-c.d)/d*.5*c.k;
        P[i3]+=dx*f;P[i3+1]+=dy*f;P[i3+2]+=dz*f;
        P[j3]-=dx*f;P[j3+1]-=dy*f;P[j3+2]-=dz*f;
      }
      for(const constraint of localPlanarity)localPlanarityPush(constraint);
      projectLinearAxes(.9);
      projectPlanarRings(.8);
      let settled=true;
      for(const stereo of stereoConstraints)if(!stereoPush(stereo,.68,.24))settled=false;
      if(settled)break;
    }
  }
  projectLinearAxes(1);
  projectPlanarRings(1);
  orientRotors();
  const Q=alignCoords(P);
  let mx=0,my=0,mz=0;
  for(let i=0;i<N;i++){mx+=Q[3*i];
    my+=Q[3*i+1];
    mz+=Q[3*i+2];
  }mx/=N;
  my/=N;
  mz/=N;
  return{atoms:el.map((e,i)=>({el:e,q:formalQ[i]||0,x:Q[3*i]-mx,y:Q[3*i+1]-my,z:Q[3*i+2]-mz})),bonds:bonds.map(b=>({a:b.a,b:b.b,o:b.o}))};
}

