// Rotores: ligações simples que separam a molécula e em torno das quais um dos lados
// gira como corpo rígido. Tipos, definidos pelas ligações e pelos vizinhos (sem
// tabelas de moléculas): sp³–sp³ (conformação alternada, de preferência anti), entre
// dois átomos com pares isolados (S–S, N–N, O–O), entre
// dois anéis planos (conjugação contra impedimento estérico) e pontas de cumulenos.
import { PI } from '../constants.js';
import { cross3, dot3, sub3 } from '../math3d.js';
import { vanDerWaalsRadius } from './constraints.js';
import {
  acceptorStrength,
  acceptorsFor,
  attraction,
  donorStrength,
  rivalHydrogens
} from './hydrogen-bonds.js';
import { ENERGY, HYDROGEN_BOND, LONE_PAIR_ROTATION, ROTORS } from './parameters.js';
import { branchBeyond } from './topology.js';

// O perfil de rotação entre dois elementos com pares isolados. Se e Te seguem o S.
function lonePairProfile(a, b) {
  const like = e => (e === 'Se' || e === 'Te' ? 'S' : e);
  return LONE_PAIR_ROTATION[[like(a), like(b)].sort().join('-')];
}

export function createRotors(structure, key, bridges) {
  const rotors = [];
  // Gira o lado menor. `leftInner` e `rightInner` são os vizinhos de cada ponta ao
  // longo do eixo (a outra ponta, ou o átomo seguinte num cumuleno).
  function addRotor(left, right, leftInner, rightInner, leftRefs, rightRefs, kind, target = null) {
    if (!leftRefs.length || !rightRefs.length) return false;
    if (!bridges.has(key(left, leftInner)) || !bridges.has(key(right, rightInner))) return false;
    const sideRight = branchBeyond(structure, rightInner, right);
    const sideLeft = branchBeyond(structure, leftInner, left);
    const sign = sideRight.length <= sideLeft.length ? 1 : -1;
    const moving = (sign === 1 ? sideRight : sideLeft).filter(i => i !== left && i !== right);
    if (!moving.length) return false;
    const rotor = {
      left,
      right,
      leftRefs,
      rightRefs,
      kind,
      target,
      moving,
      sign,
      contacts: [],
      hydrogenBonds: []
    };
    if (kind === 'aryl') rotor.ringSides = [sideLeft, sideRight];
    rotors.push(rotor);
    return true;
  }
  return { rotors, addRotor };
}

// Ligações simples flexíveis: entre dois centros sp³ só com ligações simples, um deles
// com quatro ligantes (tetraédricas: C–C, C–O, C–N…); entre dois centros com pares
// isolados (S–S, N–N, O–O…), pelo perfil de rotação deles; entre um centro sp³ com quatro
// ligantes e um sp² com três (trigonais: metilas do tolueno e do ácido acético) ou com dois (metilas dos ésteres e do
// anisol, alternadas com a outra ligação do oxigênio, e das iminas, eclipsadas com a ligação dupla); e C–C
// entre dois anéis planos (arila). Devolve as ligações entre anéis tratadas como rotor, que não recebem o
// vínculo de conjugação.
export function addFlexibleBonds({ bonds, el, hyb, nb }, key, bridges, planarBonds, addRotor) {
  const planarRingNeighbors = nb.map((list, i) =>
    list.filter(e => planarBonds.has(key(i, e.n))).map(e => e.n)
  );
  const flexiblePiBonds = new Set();
  for (const { a, b, o } of bonds) {
    if (o !== 1 || el[a] === 'H' || el[b] === 'H' || !bridges.has(key(a, b))) continue;
    const saturated = i => hyb[i] === 3 && nb[i].length >= 2 && nb[i].every(e => e.o === 1),
      full = i => saturated(i) && nb[i].length === 4,
      planar = i => hyb[i] === 2 && nb[i].length >= 2,
      // Um oxigênio de éster: plano, com dois ligantes e só ligações simples.
      bent = i => planar(i) && nb[i].length === 2 && nb[i].every(e => e.o === 1),
      staggers = i => saturated(i) || bent(i);
    if (staggers(a) && staggers(b) && (full(a) || full(b))) {
      const left = nb[a].filter(e => e.n !== b).map(e => e.n),
        right = nb[b].filter(e => e.n !== a).map(e => e.n);
      addRotor(a, b, b, a, left, right, 'tetrahedral');
    } else if (saturated(a) && saturated(b) && lonePairProfile(el[a], el[b])) {
      const left = nb[a].filter(e => e.n !== b).map(e => e.n),
        right = nb[b].filter(e => e.n !== a).map(e => e.n);
      addRotor(a, b, b, a, left, right, 'lonePair', lonePairProfile(el[a], el[b]));
    } else if ((full(a) && planar(b)) || (full(b) && planar(a))) {
      // A ponta sp³ fica à esquerda; à direita, primeiro o vizinho da ligação múltipla,
      // que um substituinte da ponta sp³ eclipsa.
      const [sp3, sp2] = full(a) ? [a, b] : [b, a];
      const left = nb[sp3].filter(e => e.n !== sp2).map(e => e.n),
        right = nb[sp2]
          .filter(e => e.n !== sp3)
          .sort((x, y) => y.o - x.o)
          .map(e => e.n);
      addRotor(sp3, sp2, sp2, sp3, left, right, 'trigonal');
    } else if (
      el[a] === 'C' &&
      el[b] === 'C' &&
      planarRingNeighbors[a].length === 2 &&
      planarRingNeighbors[b].length === 2
    ) {
      if (addRotor(a, b, b, a, planarRingNeighbors[a], planarRingNeighbors[b], 'aryl'))
        flexiblePiBonds.add(key(a, b));
    }
  }
  return flexiblePiBonds;
}

// Pares de contato de cada rotor: átomos a até três ligações de cada pivô, de lados
// diferentes, separados por 3 a 5 ligações; a folga é atenuada para vizinhos próximos
// na topologia, onde a geometria das ligações já determina parte da separação.
export function addRotorContacts(structure, rotors, distances) {
  const { N, el } = structure;
  for (const rotor of rotors) {
    if (rotor.kind === 'cumulene') continue;
    const movingSet = new Set(rotor.moving),
      nearMoving = [],
      nearFixed = [];
    const fixedPivot = rotor.sign === 1 ? rotor.left : rotor.right,
      movingPivot = rotor.sign === 1 ? rotor.right : rotor.left;
    for (let i = 0; i < N; i++) {
      const moving = movingSet.has(i),
        pivot = moving ? movingPivot : fixedPivot,
        d = distances[pivot * N + i];
      if (d >= 1 && d <= 3 && i !== rotor.left && i !== rotor.right)
        (moving ? nearMoving : nearFixed).push(i);
    }
    // Ao lado de uma carbonila, um OH ou NH₂ do centro sp³ a eclipsa, com o H ao alcance do O (ácido lático, glicina). Numa amida,
    // não: é o NH dela que procura o par livre do outro lado.
    if (rotor.kind === 'trigonal') {
      const [end, ...rest] = rotor.rightRefs,
        isAmide = rest.some(i => el[i] === 'N' && donorStrength(structure, i));
      rotor.pull = rotor.leftRefs.map(i =>
        isAmide ? 0 : donorStrength(structure, i) * acceptorStrength(structure, end)
      );
    }
    // Um OH ou NH₂ que gira: o H procura os pares livres do outro lado.
    if (rotor.kind === 'tetrahedral' && HYDROGEN_BOND.donors[el[movingPivot]])
      for (const i of rotor.moving.filter(
        atom => el[atom] === 'H' && distances[movingPivot * N + atom] === 1
      ))
        for (const acceptor of acceptorsFor(structure, distances, i, movingPivot))
          if (!movingSet.has(acceptor.atom))
            rotor.hydrogenBonds.push({
              i,
              j: acceptor.atom,
              acceptor,
              pivot: movingPivot,
              rivals: rivalHydrogens(structure, acceptor.atom, movingPivot)
            });
    const isBonded = (i, j) => rotor.hydrogenBonds.some(bond => bond.i === i && bond.j === j);
    for (const i of nearMoving)
      for (const j of nearFixed) {
        if (isBonded(i, j)) continue;
        const d = distances[i * N + j];
        if (d < 3 || d > 5) continue;
        rotor.contacts.push({
          i,
          j,
          clearance: ROTORS.contactScale[d] * (vanDerWaalsRadius(el[i]) + vanDerWaalsRadius(el[j]))
        });
      }
    // Anti entre o único ramo pesado de cada ponta; numa ponta com um só substituinte
    // (o H de um OH, o de um NH em ponta), entre ele e o ramo pesado do outro lado.
    if (rotor.kind === 'tetrahedral') {
      const pick = refs => {
        const heavy = refs.filter(i => el[i] !== 'H');
        return heavy.length === 1 ? heavy[0] : refs.length === 1 ? refs[0] : null;
      };
      const l = pick(rotor.leftRefs),
        r = pick(rotor.rightRefs);
      if (l !== null && r !== null) {
        rotor.anti = [l, r];
        // Dois flúores em carbonos vizinhos preferem ficar próximos (gauche), a cerca de 70°.
        rotor.gauche = el[l] === 'F' && el[r] === 'F';
      }
    }
  }
}

const position = (P, i) => [P[3 * i], P[3 * i + 1], P[3 * i + 2]];

function rotateBranch(P, atoms, origin, axis, delta) {
  if (Math.abs(delta) < 1e-6) return;
  const c = Math.cos(delta),
    s = Math.sin(delta);
  for (const i of atoms) {
    const v = sub3(position(P, i), origin),
      turn = cross3(axis, v),
      along = dot3(v, axis) * (1 - c);
    for (let k = 0; k < 3; k++) P[3 * i + k] = origin[k] + c * v[k] + s * turn[k] + along * axis[k];
  }
}

// A ligação externa ocupa a bissetriz do ângulo trigonal do carbono do anel. Girar o
// ramo inteiro conserva a forma do anel.
function alignArylBranch(P, atoms, center, refs, direction) {
  const rays = refs.map(i => sub3(position(P, i), center));
  const lengths = rays.map(v => Math.hypot(...v));
  if (lengths.some(d => d < 1e-8)) return;
  const outward = rays[0].map((v, k) => -v / lengths[0] - rays[1][k] / lengths[1]);
  const product = dot3(outward, direction);
  let axis = cross3(outward, direction),
    axisLength = Math.hypot(...axis);
  if (axisLength < 1e-8) {
    if (product >= 0) return;
    axis = cross3(direction, rays[0]);
    axisLength = Math.hypot(...axis);
    if (axisLength < 1e-8) return;
    rotateBranch(
      P,
      atoms,
      center,
      axis.map(v => v / axisLength),
      PI
    );
    return;
  }
  rotateBranch(
    P,
    atoms,
    center,
    axis.map(v => v / axisLength),
    Math.atan2(axisLength, product)
  );
}

// Diedro a–left–right–b, em radianos.
function dihedral(P, [a, left, right, b]) {
  const origin = position(P, left),
    axis = sub3(position(P, right), origin),
    length = Math.hypot(...axis),
    normal = (i, center) => cross3(axis, sub3(position(P, i), center)),
    [m, n] = [normal(a, origin), normal(b, position(P, right))];
  return Math.atan2(dot3(axis, cross3(m, n)) / length, dot3(m, n));
}

// A preferência de cada rotor como termos de energia (`torsionEnergy`, em energy.js): alternada entre dois centros sp³,
// eclipsada com a ligação múltipla ao lado de um sp², e o ângulo em que `orientRotor` pôs os outros.
export function torsionsOf(P, rotors) {
  return rotors.flatMap(({ left, right, leftRefs, rightRefs, kind }) => {
    const ends = kind === 'trigonal' ? rightRefs.slice(0, 1) : rightRefs,
      weight = ENERGY.rotor / (leftRefs.length * ends.length);
    return leftRefs.flatMap(a =>
      ends.map(b => {
        const atoms = [a, left, right, b];
        if (kind === 'tetrahedral') return { atoms, fold: 3, phase: PI, weight };
        if (kind === 'trigonal') return { atoms, fold: 3, phase: 0, weight };
        return { atoms, fold: 1, phase: dihedral(P, atoms), weight };
      })
    );
  });
}

// Põe um rotor no seu melhor ângulo (rotação rígida do lado móvel). Devolve quanto ele girou, em radianos.
export function orientRotor(P, rotor) {
  const { left, right, leftRefs, rightRefs, kind, target, moving, sign, contacts, hydrogenBonds } = rotor;
  const origin = position(P, left),
    axis = sub3(position(P, right), origin),
    length = Math.hypot(...axis);
  if (length < 1e-8) return 0;
  for (let k = 0; k < 3; k++) axis[k] /= length;
  const rightCenter = position(P, right);
  if (kind === 'aryl') {
    alignArylBranch(P, rotor.ringSides[0], origin, leftRefs, axis);
    alignArylBranch(
      P,
      rotor.ringSides[1],
      rightCenter,
      rightRefs,
      axis.map(v => -v)
    );
  }
  const radial = (i, center) => {
    const v = sub3(position(P, i), center),
      along = dot3(v, axis);
    return v.map((value, k) => value - along * axis[k]);
  };
  const l = leftRefs.map(i => radial(i, origin)),
    r = rightRefs.map(i => radial(i, rightCenter));
  const angleBetween = (a, b) => Math.atan2(dot3(axis, cross3(a, b)), dot3(a, b));
  const phi = angleBetween(l[0], r[0]);
  let bestDelta = 0;
  if (kind === 'cumulene') {
    const wrap = angle => Math.atan2(Math.sin(angle), Math.cos(angle));
    const desired = target === 0 ? (phi < 0 ? -PI / 2 : PI / 2) : target === 1 ? 0 : PI;
    bestDelta = wrap(desired - phi);
  } else {
    // As distâncias entre os ramos são avaliadas em função de uma rotação rígida,
    // sem reconstruir o restante da molécula.
    const termOf = ({ i, j }) => {
      const a = sub3(position(P, i), origin),
        b = sub3(position(P, j), origin),
        turn = cross3(axis, a),
        along = dot3(a, axis);
      const parallel = along * dot3(b, axis);
      return {
        base: dot3(a, a) + dot3(b, b) - 2 * parallel,
        c: dot3(a, b) - parallel,
        s: dot3(turn, b) * sign
      };
    };
    const contactTerms = contacts.map(contact => ({ ...termOf(contact), clearance: contact.clearance })),
      gap = (i, j) => Math.hypot(...sub3(position(P, i), position(P, j))),
      bondTerms = hydrogenBonds
        .filter(({ pivot, rivals }) => !rivals.some(h => gap(h, pivot) < HYDROGEN_BOND.taken))
        .map(bond => ({ ...termOf(bond), acceptor: bond.acceptor }));
    const stericCost = delta => {
      const c = Math.cos(delta),
        s = Math.sin(delta);
      const distanceOf = term => Math.sqrt(Math.max(0, term.base - 2 * (term.c * c + term.s * s)));
      let sum = 0,
        gain = 0;
      for (const term of contactTerms) sum += Math.max(0, term.clearance - distanceOf(term)) ** 2;
      for (const term of bondTerms) gain = Math.max(gain, attraction(distanceOf(term), term.acceptor));
      return sum - HYDROGEN_BOND.weight * gain;
    };
    let bestCost = Infinity;
    const consider = (delta, cost) => {
      if (cost < bestCost - 1e-9) {
        bestCost = cost;
        bestDelta = delta;
      }
    };
    if (kind === 'trigonal') {
      // Um substituinte da ponta sp³ eclipsa o vizinho da ligação múltipla.
      l.forEach((a, k) => {
        const candidate = -angleBetween(a, r[0]);
        consider(
          candidate,
          stericCost(candidate) + ROTORS.rest * (1 - Math.cos(candidate)) - ROTORS.eclipsed * rotor.pull[k]
        );
      });
    } else if (kind === 'tetrahedral') {
      // A soma sobre os nove diedros é invariante à escolha do primeiro ligante. Os
      // mínimos se repetem a cada 120 graus.
      let c = 0,
        s = 0;
      for (const a of l)
        for (const b of r) {
          const phase = 3 * angleBetween(a, b);
          c += Math.cos(phase);
          s += Math.sin(phase);
        }
      const delta = (PI - Math.atan2(s, c)) / 3;
      const anti = rotor.anti
        ? angleBetween(l[leftRefs.indexOf(rotor.anti[0])], r[rightRefs.indexOf(rotor.anti[1])])
        : null;
      for (let k = -1; k <= 1; k++) {
        const candidate = delta + (k * 2 * PI) / 3;
        const antiCost =
          anti === null ? 0 : ROTORS.anti * (1 + (rotor.gauche ? -1 : 1) * Math.cos(anti + candidate));
        consider(candidate, stericCost(candidate) + antiCost + ROTORS.rest * (1 - Math.cos(candidate)));
      }
    } else {
      // A conjugação aproxima os planos, e o impedimento estérico pode afastá-los; entre pares isolados, vale o perfil de
      // rotação (`target`). Os termos são contínuos e periódicos: busca grossa a cada 10°, depois fina a 1°.
      const angles = kind === 'lonePair' ? l.flatMap(a => r.map(b => angleBetween(a, b))) : [],
        preference = delta =>
          kind === 'aryl'
            ? ROTORS.conjugation * Math.sin(phi + delta) ** 2
            : ROTORS.lonePair *
              angles.reduce(
                (sum, angle) =>
                  sum +
                  target.reduce((s, v, k) => s + (v / 2) * (1 + Math.cos((k + 1) * (angle + delta))), 0),
                0
              ),
        energy = delta => stericCost(delta) + preference(delta) + ROTORS.rest * (1 - Math.cos(delta));
      for (let k = -18; k < 18; k++) {
        const candidate = (k * PI) / 18;
        consider(candidate, energy(candidate));
      }
      const coarse = bestDelta;
      for (let k = -5; k <= 5; k++) {
        const candidate = coarse + (k * PI) / 180;
        consider(candidate, energy(candidate));
      }
    }
  }
  rotateBranch(P, moving, origin, axis, sign * bestDelta);
  return Math.abs(bestDelta);
}
