// Arranjo dos componentes de um sal: cátions e ânions alternados e, em volta deles, as moléculas neutras (a água de um
// hidrato). Cada componente é um bloco rígido, que só se desloca ou se espelha; os íons lineares com a
// carga numa ponta, como o cianeto, também giram. As cargas opostas se atraem, as iguais
// se afastam, e dois desenhos guardam entre si a folga de leitura.
//
// Os componentes entram um a um, cada um no lugar de menor energia entre os candidatos em volta dos que já estão no
// desenho, e o conjunto se acomoda a cada entrada. Os candidatos são testados numa ordem fixa, que começa pela
// horizontal: é ela que decide os empates.
import { ION_ARRANGEMENT } from './parameters.js';

const MIRRORS = [
  [1, 1],
  [-1, 1],
  [1, -1],
  [-1, -1]
];

const netCharge = (atoms, component) => component.reduce((sum, i) => sum + (atoms[i].q || 0), 0);

// Se há cátions e ânions entre os componentes.
export function isSalt(atoms, drawings) {
  const charges = drawings.map(({ component }) => netCharge(atoms, component));
  return charges.some(q => q > 0) && charges.some(q => q < 0);
}

// Cargas usadas no arranjo. O O⁻ e o =O de um mesmo centro são equivalentes por ressonância (carboxilato, nitro, sulfato,
// fosfato): dividem a carga por igual, em qualquer deles que ela tenha sido desenhada. O mesmo vale para o S.
function siteCharges({ atoms, neighbors }) {
  const charges = atoms.map(({ q }) => q || 0);
  for (const edges of neighbors) {
    const terminal = edges.filter(({ to }) => neighbors[to].length === 1),
      negative = terminal.filter(({ to, o }) => o === 1 && atoms[to].q === -1);
    if (!negative.length) continue;
    const { el } = atoms[negative[0].to],
      group = [...negative, ...terminal.filter(({ to, o }) => o === 2 && !atoms[to].q)].filter(
        ({ to }) => atoms[to].el === el
      ),
      shared = group.reduce((sum, { to }) => sum + charges[to], 0) / group.length;
    for (const { to } of group) charges[to] = shared;
  }
  return charges;
}

// Um componente como bloco: pontos em relação ao seu centro, com as cargas e a folga de cada átomo. Num componente
// neutro, os heteroátomos (ou, sem eles, todos os átomos) são atraídos pelos íons.
function createBlock(atoms, charges, { component, points }, index) {
  const center = { x: 0, y: 0 };
  for (const p of points) {
    center.x += p.x / points.length;
    center.y += p.y / points.length;
  }
  const net = netCharge(atoms, component),
    polar = component.some(i => atoms[i].el !== 'C' && atoms[i].el !== 'H');
  return {
    index,
    net,
    size: component.length,
    radius: Math.max(...points.map(p => Math.hypot(p.x - center.x, p.y - center.y))),
    x: 0,
    y: 0,
    sites: component.map((i, k) => {
      const { el, q } = atoms[i],
        hidden = el === 'C' && !q && component.length > 1;
      return {
        x: points[k].x - center.x,
        y: points[k].y - center.y,
        z: points[k].z,
        q: charges[i],
        polar: !net && (!polar || (el !== 'C' && el !== 'H')),
        gap: hidden ? ION_ARRANGEMENT.gap.hidden : ION_ARRANGEMENT.gap.labeled
      };
    })
  };
}

// Espelhada uma vez, uma gaiola em perspectiva é vista do outro lado.
const mirrored = (block, [sx, sy]) => ({
  ...block,
  sites: block.sites.map(site => ({
    ...site,
    x: site.x * sx,
    y: site.y * sy,
    z: site.z === undefined ? undefined : site.z * sx * sy
  }))
});

const chargedSite = ({ sites }) =>
  sites.reduce((best, site) => (Math.abs(site.q) > Math.abs(best.q) ? site : best));

// Se o bloco é um íon linear com a carga numa das pontas (cianeto, tiocianato).
function isPointer(block) {
  const { sites, net } = block,
    end = chargedSite(block);
  return (
    net !== 0 &&
    sites.length > 1 &&
    sites.filter(site => site.q).length === 1 &&
    sites.every(site => Math.abs(end.x * site.y - end.y * site.x) < 1e-3) &&
    sites.every(site => Math.hypot(site.x, site.y) < Math.hypot(end.x, end.y) + 1e-3)
  );
}

const turned = (block, cos, sin) => ({
  ...block,
  sites: block.sites.map(site => ({
    ...site,
    x: site.x * cos - site.y * sin,
    y: site.x * sin + site.y * cos
  }))
});

// As formas em que um bloco pode entrar no desenho.
function formsOf(block) {
  if (block.sites.length === 1) return [block];
  if (isPointer(block)) return ION_ARRANGEMENT.directions.map(([cos, sin]) => turned(block, cos, sin));
  return MIRRORS.map(mirror => mirrored(block, mirror));
}

// A camada em volta de um íon central de um só átomo: gira em torno dele até o primeiro íon ficar numa das direções de
// entrada, e os íons lineares ficam com a carga voltada para o centro. Íons de outras formas deixam a camada como está.
function straightened(shell, center) {
  if (center.sites.length > 1 || !shell.every(ion => ion.sites.length === 1 || isPointer(ion))) return shell;
  const placed = shell.map(ion => {
      const end = chargedSite(ion),
        dx = ion.x + end.x - center.x,
        dy = ion.y + end.y - center.y;
      return { ion, end, angle: Math.atan2(dy, dx), distance: Math.hypot(dx, dy) };
    }),
    step = Math.PI / 6,
    turn = Math.round(placed[0].angle / step) * step - placed[0].angle;
  return placed.map(({ ion, end, angle, distance }) => {
    const [vx, vy] = [Math.cos(angle + turn), Math.sin(angle + turn)],
      // Do átomo com carga ao centro do bloco.
      length = Math.hypot(end.x, end.y),
      [ux, uy] = length ? [-end.x / length, -end.y / length] : [vx, vy];
    return {
      ...turned(ion, ux * vx + uy * vy, ux * vy - uy * vx),
      x: center.x + vx * (distance + length),
      y: center.y + vy * (distance + length)
    };
  });
}

// Energia entre dois blocos; com `force`, soma nele a força sobre `a` (a de `b` é a oposta).
function interaction(a, b, force = null) {
  const { wall, steric, solvation, crowding, screening, cutoff } = ION_ARRANGEMENT;
  let energy = 0;
  if (Math.hypot(a.x - b.x, a.y - b.y) > a.radius + b.radius + cutoff) return 0;
  for (const p of a.sites)
    for (const s of b.sites) {
      const dx = a.x + p.x - b.x - s.x,
        dy = a.y + p.y - b.y - s.y,
        r = Math.max(1e-3, Math.sqrt(dx * dx + dy * dy));
      if (r > cutoff) continue;
      let strength = p.q * s.q + steric;
      if (p.polar && s.q) strength -= solvation * Math.abs(s.q);
      else if (s.polar && p.q) strength -= solvation * Math.abs(p.q);
      else if (p.polar && s.polar) strength += crowding;
      // Abaixo da folga, as cargas não se atraem mais do que nela.
      const gap = (p.gap + s.gap) / 2,
        reach = Math.max(r, gap / 2),
        attraction = (strength * Math.exp(-reach / screening)) / reach;
      energy += attraction;
      let push = reach === r ? attraction * (1 / r + 1 / screening) : 0;
      if (r < gap) {
        energy += wall * (gap - r) ** 2;
        push += 2 * wall * (gap - r);
      }
      if (force) {
        force.x += (push * dx) / r;
        force.y += (push * dy) / r;
      }
    }
  return energy;
}

// Energia de um lugar para `block`, com uma leve preferência por ficar na altura dos outros.
const placeEnergy = (block, others) =>
  others.reduce((sum, other) => sum + interaction(block, other), 0) +
  ION_ARRANGEMENT.vertical * Math.abs(block.y - others[0].y);

// Acomoda os blocos `free` entre si e com os `fixed`: descida com passo limitado, até as forças se anularem.
function settle(free, fixed) {
  const { steps, rate, maxStep, tolerance } = ION_ARRANGEMENT.settle;
  for (let step = 0; step < steps; step++) {
    const forces = free.map(() => ({ x: 0, y: 0 }));
    for (let i = 0; i < free.length; i++) {
      for (const other of fixed) interaction(free[i], other, forces[i]);
      for (let j = i + 1; j < free.length; j++) {
        const pair = { x: 0, y: 0 };
        interaction(free[i], free[j], pair);
        forces[i].x += pair.x;
        forces[i].y += pair.y;
        forces[j].x -= pair.x;
        forces[j].y -= pair.y;
      }
    }
    let largest = 0;
    free.forEach((block, i) => {
      const { x, y } = forces[i],
        length = Math.hypot(x, y),
        move = Math.min(maxStep, rate * length) / (length || 1);
      block.x += x * move;
      block.y += y * move;
      largest = Math.max(largest, length);
    });
    if (largest < tolerance) return;
  }
}

// O melhor lugar para `block` em volta dos blocos já postos: um dos seus átomos que atraem (`own`) à distância da folga de
// um átomo que os atrai (`target`), em cada direção e em cada uma das suas formas.
function bestPlace(block, placed) {
  const { directions } = ION_ARRANGEMENT;
  const attracts = (own, target) => (block.net ? own.q * target.q < 0 : own.polar && target.q);
  let best = null;
  for (const variant of formsOf(block))
    for (const host of placed)
      for (const target of host.sites)
        for (const own of variant.sites) {
          if (!attracts(own, target)) continue;
          const gap = (own.gap + target.gap) / 2;
          for (const [dx, dy] of directions) {
            const candidate = {
                ...variant,
                x: host.x + target.x + dx * gap - own.x,
                y: host.y + target.y + dy * gap - own.y
              },
              energy = placeEnergy(candidate, placed);
            if (!best || energy < best.energy - 1e-6) best = { block: candidate, energy };
          }
        }
  return best;
}

function totalEnergy(free, fixed) {
  let energy = 0;
  free.forEach((block, i) => {
    for (const other of [...fixed, ...free.slice(i + 1)]) energy += interaction(block, other);
    energy += ION_ARRANGEMENT.vertical * Math.abs(block.y - (fixed[0] ?? free[0]).y);
  });
  return energy;
}

// Quem entrou primeiro escolheu o lugar sem os outros: cada bloco de `free` volta a escolher, e a troca fica se a energia
// do conjunto cair. Devolve os blocos na mesma ordem. Com muitos blocos, fica a primeira escolha.
function reconsider(free, fixed) {
  if (free.length > ION_ARRANGEMENT.reconsidered) return free;
  let current = free,
    energy = totalEnergy(current, fixed);
  for (let round = 0; round < ION_ARRANGEMENT.rounds; round++) {
    let improved = false;
    for (let i = 0; i < current.length; i++) {
      const others = current.filter((_, k) => k !== i),
        place = bestPlace(current[i], [...fixed, ...others]);
      if (!place) continue;
      const trial = current.map((block, k) => ({ ...(k === i ? place.block : block) }));
      settle(trial, fixed);
      const trialEnergy = totalEnergy(trial, fixed);
      if (trialEnergy > energy - 1e-3) continue;
      current = trial;
      energy = trialEnergy;
      improved = true;
    }
    if (!improved) break;
  }
  return current;
}

// Põe os `entering` em volta dos blocos já postos, sempre o de melhor lugar primeiro. Os `fixed` não se movem.
function surround(entering, placed, fixed) {
  const waiting = [...entering],
    free = [...placed];
  while (waiting.length) {
    const options = waiting.map(ion => bestPlace(ion, [...fixed, ...free])),
      chosen = options.reduce((best, option, k) => {
        if (!option) return best;
        return best < 0 || option.energy < options[best].energy - 1e-6 ? k : best;
      }, -1);
    waiting.splice(chosen, 1);
    free.push(options[chosen].block);
    settle(free, fixed);
  }
  return free;
}

// Arranjo dos íons, com o central na frente. Em geral, todos disputam cada lugar.
//
// Num sal complexo, em que o íon central é o único de maior carga entre outros do mesmo sinal (o ferro entre os potássios de
// um cianoferrato), os de carga oposta formam antes uma camada em volta dele, e os outros ficam por fora. Enquanto ela se
// forma, a carga do centro é igual à da camada, para que nenhum íon escape.
function gatherIons([center, ...rest]) {
  const opposite = rest.filter(ion => ion.net * center.net < 0),
    same = rest.filter(ion => ion.net * center.net > 0);
  if (!same.length || same.some(ion => Math.abs(ion.net) === Math.abs(center.net)))
    return reconsider(surround(rest, [center], []), []);
  const total = opposite.reduce((sum, ion) => sum + Math.abs(ion.net), 0),
    scale = Math.max(1, total / Math.abs(center.net)),
    holder = { ...center, sites: center.sites.map(site => ({ ...site, q: site.q * scale })) },
    gathered = surround(opposite, [], [holder]);
  const shell = [center, ...straightened(gathered, center)];
  return [...shell, ...reconsider(surround(same, [], shell), shell)];
}

// Posições, em comprimentos de ligação, de cada ponto dos `drawings` de um sal, na mesma ordem.
export function arrangeSalt(molecule, drawings) {
  const charges = siteCharges(molecule),
    blocks = drawings.map((drawing, index) => createBlock(molecule.atoms, charges, drawing, index)),
    ions = blocks.filter(block => block.net),
    neutral = blocks.filter(block => !block.net);
  // O primeiro íon é o de maior carga e, entre iguais, o maior.
  ions.sort((a, b) => Math.abs(b.net) - Math.abs(a.net) || b.size - a.size || a.index - b.index);
  const cluster = gatherIons(ions),
    around = [];
  neutral.sort((a, b) => b.size - a.size || a.index - b.index);
  for (const block of neutral) {
    around.push(bestPlace(block, [...cluster, ...around]).block);
    settle(around, cluster);
  }
  const result = [];
  for (const block of [...cluster, ...reconsider(around, cluster)])
    result[block.index] = block.sites.map(({ x, y, z }) => ({ x: block.x + x, y: block.y + y, z }));
  return result;
}
