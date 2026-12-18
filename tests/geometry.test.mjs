import test from 'node:test';
import assert from 'node:assert/strict';
import { findRings, validateGraph } from '../src/modules/graph.js';
import { layout2D } from '../src/modules/geometry.js';
import { createNomenclature } from '../src/modules/nomenclature.js';
import { parseSMILES } from '../src/modules/smiles.js';

const nomenclature = createNomenclature();
const MoleculeIO = {
  validateGraph,
  parseSMILES: value => parseSMILES(value, nomenclature.normalizeNonStereogenicTetrahedralMarks)
};

function fromSmiles(smiles) {
  return MoleculeIO.parseSMILES(smiles);
}

function deterministicLayout(graph) {
  return layout2D(graph.atoms, graph.bonds);
}

function assertRegularAcyclicLayout(graph, points, label) {
  const cycles = findRings(
    graph.atoms.length,
    graph.bonds.map(({ a, b }) => [a, b])
  );
  assert.equal(cycles.length, 0, `${label}: expected an acyclic graph`);
  assert.equal(points.length, graph.atoms.length);
  assert.ok(
    points.every(point => Number.isFinite(point.x) && Number.isFinite(point.y)),
    `${label}: finite coordinates`
  );

  const neighbors = graph.atoms.map(() => []);
  for (const bond of graph.bonds) {
    neighbors[bond.a].push({ i: bond.b, order: bond.o });
    neighbors[bond.b].push({ i: bond.a, order: bond.o });
    const length = Math.hypot(points[bond.a].x - points[bond.b].x, points[bond.a].y - points[bond.b].y);
    assert.ok(length > 38 && length < 42, `${label}: bond ${bond.a}-${bond.b} has length ${length}`);
  }
  const visibleLabel = graph.atoms.map(
    (atom, i) => atom.el !== 'C' || (atom.q || 0) !== 0 || neighbors[i].length === 0
  );
  for (let i = 0; i < graph.atoms.length; i++)
    for (let j = i + 1; j < graph.atoms.length; j++) {
      if (
        !visibleLabel[i] ||
        !visibleLabel[j] ||
        graph.bonds.some(bond => (bond.a === i && bond.b === j) || (bond.a === j && bond.b === i))
      )
        continue;
      const gap = Math.hypot(points[i].x - points[j].x, points[i].y - points[j].y);
      assert.ok(
        gap >= 32,
        `${label}: visible labels at atoms ${i} and ${j} are too close (${gap.toFixed(1)})`
      );
    }

  const farthest = (start, candidates) => {
    const distances = new Int16Array(neighbors.length).fill(-1),
      queue = [start];
    distances[start] = 0;
    for (let head = 0; head < queue.length; head++) {
      const current = queue[head];
      for (const { i } of neighbors[current])
        if (distances[i] < 0) {
          distances[i] = distances[current] + 1;
          queue.push(i);
        }
    }
    let end = start;
    for (const i of candidates) if (distances[i] > distances[end]) end = i;
    return { end, distances };
  };
  const axisCandidates = graph.atoms.map((atom, i) => (atom.el === 'C' ? i : -1)).filter(i => i >= 0);
  const candidates = axisCandidates.length ? axisCandidates : graph.atoms.map((_, i) => i);
  const first = farthest(candidates[0], candidates).end,
    { end: last, distances } = farthest(first, candidates);
  if (distances[last] > 0) {
    const chord = Math.hypot(points[first].x - points[last].x, points[first].y - points[last].y);
    if (distances[last] > 1) {
      const extension = chord / (distances[last] * 40);
      assert.ok(extension > 0.75, `${label}: longest chain is folded (extension ${extension.toFixed(2)})`);
    }
    const verticalFraction = Math.abs(points[first].y - points[last].y) / chord;
    assert.ok(
      verticalFraction < 0.15,
      `${label}: carbon backbone is tilted (${(verticalFraction * 100).toFixed(1)}% vertical displacement)`
    );
  }

  for (let center = 0; center < neighbors.length; center++) {
    const attached = neighbors[center];
    if (attached.length === 2) {
      const linear = attached.some(edge => edge.order === 3) || attached.every(edge => edge.order === 2);
      if (linear) continue;
      const [a, b] = attached.map(edge => points[edge.i]);
      const origin = points[center];
      const u = [a.x - origin.x, a.y - origin.y],
        v = [b.x - origin.x, b.y - origin.y];
      const cosine = (u[0] * v[0] + u[1] * v[1]) / (Math.hypot(...u) * Math.hypot(...v));
      const angle = (Math.acos(Math.max(-1, Math.min(1, cosine))) * 180) / Math.PI;
      assert.ok(Math.abs(angle - 120) < 15, `${label}: atom ${center} has a ${angle.toFixed(1)}° bond angle`);
    } else if (attached.length === 3) {
      const rays = attached
        .map(({ i }) => {
          const dx = points[i].x - points[center].x,
            dy = points[i].y - points[center].y;
          return ((Math.atan2(dy, dx) * 180) / Math.PI + 360) % 360;
        })
        .sort((a, b) => a - b);
      const gaps = rays.map((ray, index) => (rays[index + 1] ?? rays[0] + 360) - ray);
      for (const gap of gaps) {
        assert.ok(
          Math.abs(gap - 120) < 25,
          `${label}: atom ${center} has a ${gap.toFixed(1)}° branch sector`
        );
      }
    }
  }
}

test('acyclic IUPAC and SMILES structures use regular, non-looping 2D geometry', () => {
  const cases = [
    ['ethane SMILES', fromSmiles('CC')],
    ['tertiary amine name', nomenclature.parseIUPACName('N,3-dimetil-N-(3-metilbutil)pentan-1-amina')],
    ['branched amine SMILES', fromSmiles('CCC(C)CN(C)CCC')],
    ['branched ester SMILES', fromSmiles('CCC(C)CCOC(=O)CCC')],
    ['bis-branched amine SMILES', fromSmiles('C(C)C(C)CCN(CCC(C)C)CCC(C)C')],
    ['citric acid SMILES', fromSmiles('O=C(O)CC(O)(CC(=O)O)C(=O)O')],
    ['isopropyl butanoate name', nomenclature.parseIUPACName('Butanoato de propan-2-ila')]
  ];

  for (const [label, graph] of cases) {
    assert.ok(graph, `${label}: graph parsed`);
    assertRegularAcyclicLayout(graph, deterministicLayout(graph), label);
  }
});

test('citric acid places the central hydroxyl and carboxyl branches on opposite sides of its backbone', () => {
  const graph = fromSmiles('O=C(O)CC(O)(CC(=O)O)C(=O)O');
  const points = deterministicLayout(graph);
  const neighbors = graph.atoms.map(() => []);
  for (const { a, b } of graph.bonds) {
    if (graph.atoms[a].el !== 'H' && graph.atoms[b].el !== 'H') {
      neighbors[a].push(b);
      neighbors[b].push(a);
    }
  }

  const center = graph.atoms.findIndex(
    (atom, i) =>
      atom.el === 'C' &&
      neighbors[i].length === 4 &&
      neighbors[i].filter(next => graph.atoms[next].el === 'C').length === 3
  );
  assert.notEqual(center, -1, 'citric acid has a four-coordinate central carbon');
  const spine = neighbors[center].filter(
    next => graph.atoms[next].el === 'C' && neighbors[next].length === 2
  );
  const hydroxyl = neighbors[center].find(
    next => graph.atoms[next].el === 'O' && neighbors[next].length === 1
  );
  const carboxyl = neighbors[center].find(
    next => graph.atoms[next].el === 'C' && neighbors[next].length === 3
  );
  assert.equal(spine.length, 2);
  assert.notEqual(hydroxyl, undefined);
  assert.notEqual(carboxyl, undefined);

  const axis = [points[spine[1]].x - points[spine[0]].x, points[spine[1]].y - points[spine[0]].y];
  const branchVectors = [hydroxyl, carboxyl].map(i => [
    points[i].x - points[center].x,
    points[i].y - points[center].y
  ]);
  const sides = branchVectors.map(([x, y]) => axis[0] * y - axis[1] * x);
  assert.ok(
    sides[0] * sides[1] < 0,
    'the two substituent branches occupy opposite sides of the backbone axis'
  );
  const axisLength = Math.hypot(...axis);
  for (const vector of branchVectors) {
    const alignment = Math.abs(
      (axis[0] * vector[0] + axis[1] * vector[1]) / (axisLength * Math.hypot(...vector))
    );
    assert.ok(
      alignment < 0.25,
      `a central branch should be nearly perpendicular to the backbone (alignment ${alignment.toFixed(2)})`
    );
  }
  assert.ok(points[hydroxyl].y > points[center].y, 'the central hydroxyl sits below the backbone');
  assert.ok(points[carboxyl].y < points[center].y, 'the central carboxyl branch sits above the backbone');

  for (const { a, b, o } of graph.bonds)
    if (o >= 1.75) {
      const carbonyl = graph.atoms[a].el === 'C' ? a : b;
      const oxygen = carbonyl === a ? b : a;
      assert.ok(graph.atoms[carbonyl].el === 'C' && graph.atoms[oxygen].el === 'O');
      assert.ok(
        points[oxygen].y < points[carbonyl].y,
        `carbonyl oxygen ${oxygen} sits above carbonyl carbon ${carbonyl}`
      );
    }
});

test('the fused, stereochemical macrocycle keeps its rings and finite 2D coordinates', () => {
  const smiles =
    'CC(C)(O1)C[C@@H](O)[C@]1(O2)[C@@H](C)[C@@H]3CC=C4[C@]3(C2)C(=O)C[C@H]5[C@H]4CC[C@@H](C6)[C@]5(C)Cc(n7)c6nc(C[C@@]89(C))c7C[C@@H]8CC[C@@H]%10[C@@H]9C[C@@H](O)[C@@]%11(C)C%10=C[C@H](O%12)[C@]%11(O)[C@H](C)[C@]%12(O%13)[C@H](O)C[C@@]%13(C)CO';
  const graph = fromSmiles(smiles);
  const stereoBefore = graph.atoms.map(atom =>
    atom.stereo ? [atom.stereo.parity, ...atom.stereo.refs] : null
  );
  const points = deterministicLayout(graph);
  const lengths = graph.bonds.map(({ a, b }) =>
    Math.hypot(points[a].x - points[b].x, points[a].y - points[b].y)
  );

  assert.equal(graph.atoms.length, 66);
  assert.equal(graph.bonds.length, 78);
  assert.equal(
    findRings(
      graph.atoms.length,
      graph.bonds.map(({ a, b }) => [a, b])
    ).length,
    13
  );
  assert.ok(points.every(point => Number.isFinite(point.x) && Number.isFinite(point.y)));
  assert.ok(Math.min(...lengths) > 37 && Math.max(...lengths) < 43);
  assert.deepEqual(
    graph.atoms.map(atom => (atom.stereo ? [atom.stereo.parity, ...atom.stereo.refs] : null)),
    stereoBefore
  );
});

function bondDirections(graph, points) {
  return graph.bonds
    .filter(({ a, b }) => graph.atoms[a].el !== 'H' && graph.atoms[b].el !== 'H')
    .map(({ a, b }) => (Math.atan2(points[b].y - points[a].y, points[b].x - points[a].x) * 180) / Math.PI);
}

// Distância, em graus, até a rede hexagonal 30° + k·60° (hexágonos com arestas
// verticais, cadeias em zigue-zague horizontal).
function latticeDeviation(direction) {
  const offset = (((direction - 30) % 60) + 60) % 60;
  return Math.min(offset, 60 - offset);
}

function longestCarbonPath(graph) {
  const neighbors = graph.atoms.map(() => []);
  for (const { a, b } of graph.bonds) {
    neighbors[a].push(b);
    neighbors[b].push(a);
  }
  const search = start => {
    const previous = new Int16Array(graph.atoms.length).fill(-1),
      queue = [start];
    previous[start] = start;
    for (let head = 0; head < queue.length; head++) {
      for (const next of neighbors[queue[head]])
        if (previous[next] < 0) {
          previous[next] = queue[head];
          queue.push(next);
        }
    }
    // Extremos de carbono, como a cadeia principal escolhida pelo layout.
    const carbons = queue.filter(atom => graph.atoms[atom].el === 'C');
    return { end: carbons[carbons.length - 1], previous };
  };
  const first = search(graph.atoms.findIndex(atom => atom.el === 'C')).end,
    { end, previous } = search(first),
    path = [end];
  while (path[path.length - 1] !== first) path.push(previous[path[path.length - 1]]);
  return path;
}

function pointInPolygon(point, polygon) {
  let inside = false;
  for (let i = 0, j = polygon.length - 1; i < polygon.length; j = i++) {
    const a = polygon[i],
      b = polygon[j];
    if (a.y > point.y !== b.y > point.y && point.x < ((b.x - a.x) * (point.y - a.y)) / (b.y - a.y) + a.x)
      inside = !inside;
  }
  return inside;
}

test('a zigzag chain with an odd number of bonds stays horizontal instead of tilting', () => {
  for (const smiles of ['CC(O)OCCNCC', 'CCCCCCCC', 'CCOCCOCCC']) {
    const graph = fromSmiles(smiles);
    const points = deterministicLayout(graph);
    for (const direction of bondDirections(graph, points)) {
      assert.ok(
        latticeDeviation(direction) < 1,
        `${smiles}: bond at ${direction.toFixed(1)}° leaves the zigzag lattice`
      );
    }
    // A cadeia principal, um zigue-zague a ±30°, ocupa só meia ligação na vertical.
    const chain = longestCarbonPath(graph);
    const ys = chain.map(atom => points[atom].y);
    assert.ok(
      Math.max(...ys) - Math.min(...ys) < 21,
      `${smiles}: the main chain spans more than half a bond vertically`
    );
  }
});

test('fused ring systems are aligned to the hexagonal lattice', () => {
  for (const smiles of [
    'c1ccccc1',
    'c1ccc2ccccc2c1',
    'c1ccc2c(c1)ccc1ccccc12',
    'CC12CCC3C(C1CCC2O)CCC4=CC(=O)CCC34C'
  ]) {
    const graph = fromSmiles(smiles);
    const points = deterministicLayout(graph);
    const deviations = bondDirections(graph, points).map(latticeDeviation);
    const mean = deviations.reduce((sum, value) => sum + value, 0) / deviations.length;
    assert.ok(mean < 6, `${smiles}: bonds deviate ${mean.toFixed(1)}° on average from the hexagonal lattice`);
  }
});

test('the crowded polycycle keeps its rings regular and its substituents outside every ring', () => {
  const smiles =
    'CC(C)(O1)C[C@@H](O)[C@@]1(O2)[C@@H](C)[C@@H]3CC=C4[C@]3(C2)C(=O)C[C@H]5[C@H]4CC[C@@H](C6)[C@]5(C)Cc(n7)c6nc(C[C@@]89(C))c7C[C@@H]8CC[C@@H]%10[C@@H]9C[C@@H](O)[C@@]%11(C)C%10=C[C@H](O%12)[C@]%11(O)[C@H](C)[C@]%12(O%13)[C@H](O)C[C@@]%13(C)CO';
  const graph = fromSmiles(smiles);
  const points = deterministicLayout(graph);
  const rings = findRings(
    graph.atoms.length,
    graph.bonds.map(({ a, b }) => [a, b])
  );
  const ringAtoms = new Set(rings.flat());
  const angleAt = (center, a, b) => {
    const u = [points[a].x - points[center].x, points[a].y - points[center].y];
    const v = [points[b].x - points[center].x, points[b].y - points[center].y];
    return (Math.acos((u[0] * v[0] + u[1] * v[1]) / (Math.hypot(...u) * Math.hypot(...v))) * 180) / Math.PI;
  };
  let total = 0,
    count = 0;
  for (const ring of rings) {
    const ideal = 180 - 360 / ring.length;
    for (const [k, atom] of ring.entries()) {
      const deviation = Math.abs(
        angleAt(atom, ring[(k + ring.length - 1) % ring.length], ring[(k + 1) % ring.length]) - ideal
      );
      assert.ok(
        deviation < 25,
        `ring ${ring.join('-')}: angle at atom ${atom} deviates ${deviation.toFixed(1)}°`
      );
      total += deviation;
      count++;
    }
    const polygon = ring.map(atom => points[atom]);
    for (let atom = 0; atom < graph.atoms.length; atom++) {
      if (ringAtoms.has(atom)) continue;
      assert.ok(
        !pointInPolygon(points[atom], polygon),
        `substituent atom ${atom} lies inside ring ${ring.join('-')}`
      );
    }
  }
  assert.ok(total / count < 4, `ring angles deviate ${(total / count).toFixed(1)}° on average`);
});

test('bicyclo[2.2.2] cages draw their third bridge bent inside the outer face, with substituents outside', () => {
  const cases = [
    ['quinine', 'COc1ccc2nccc(C(O)C3CC4CCN3CC4C=C)c2c1'],
    ['quinuclidine', 'C1CN2CCC1CC2'],
    ['trimethylbicyclooctane', 'CC1CC2CCC1(C)CC2C']
  ];
  const crosses = (a, b, c, d) => {
    const side = (p, q, r) => (q.x - p.x) * (r.y - p.y) - (q.y - p.y) * (r.x - p.x);
    return side(a, b, c) * side(a, b, d) < -1e-6 && side(c, d, a) * side(c, d, b) < -1e-6;
  };
  for (const [label, smiles] of cases) {
    const graph = fromSmiles(smiles);
    const points = deterministicLayout(graph);
    const { bonds } = graph;
    for (let i = 0; i < bonds.length; i++)
      for (let j = i + 1; j < bonds.length; j++) {
        const [a, b, c, d] = [bonds[i].a, bonds[i].b, bonds[j].a, bonds[j].b];
        if (new Set([a, b, c, d]).size < 4) continue;
        assert.ok(
          !crosses(points[a], points[b], points[c], points[d]),
          `${label}: bonds ${a}-${b} and ${c}-${d} cross`
        );
      }
    const rings = findRings(
      graph.atoms.length,
      bonds.map(({ a, b }) => [a, b])
    );
    const ringAtoms = new Set(rings.flat());
    for (const ring of rings) {
      const polygon = ring.map(atom => points[atom]);
      for (let atom = 0; atom < graph.atoms.length; atom++) {
        if (!ringAtoms.has(atom))
          assert.ok(
            !pointInPolygon(points[atom], polygon),
            `${label}: substituent atom ${atom} lies inside ring ${ring.join('-')}`
          );
      }
      // Uma ponte reta esconderia seus carbonos: o desenho pareceria uma única ligação.
      for (const [k, atom] of ring.entries()) {
        const previous = points[ring[(k + ring.length - 1) % ring.length]],
          next = points[ring[(k + 1) % ring.length]],
          center = points[atom];
        const u = [previous.x - center.x, previous.y - center.y],
          v = [next.x - center.x, next.y - center.y];
        const angle =
          (Math.acos((u[0] * v[0] + u[1] * v[1]) / (Math.hypot(...u) * Math.hypot(...v))) * 180) / Math.PI;
        assert.ok(angle < 165, `${label}: ring atom ${atom} is drawn straight (${angle.toFixed(1)}°)`);
      }
    }
  }
});

test('the N-methyl of morphine is drawn outside every ring, clear of other atoms', () => {
  const graph = fromSmiles('CN1CCC23C4C1CC5=C2C(=C(C=C5)O)OC3C(C=C4)O');
  const points = deterministicLayout(graph);
  const methyl = graph.atoms.findIndex(
    (atom, i) =>
      atom.el === 'C' &&
      graph.bonds.filter(({ a, b }) => a === i || b === i).length === 1 &&
      graph.bonds.some(
        ({ a, b }) => (a === i && graph.atoms[b].el === 'N') || (b === i && graph.atoms[a].el === 'N')
      )
  );
  assert.notEqual(methyl, -1, 'morphine has an N-methyl carbon');
  const rings = findRings(
    graph.atoms.length,
    graph.bonds.map(({ a, b }) => [a, b])
  );
  for (const ring of rings) {
    assert.ok(
      !pointInPolygon(
        points[methyl],
        ring.map(atom => points[atom])
      ),
      `the N-methyl lies inside ring ${ring.join('-')}`
    );
  }
  const bonded = new Set(graph.bonds.flatMap(({ a, b }) => (a === methyl ? [b] : b === methyl ? [a] : [])));
  for (let atom = 0; atom < graph.atoms.length; atom++) {
    if (atom === methyl || bonded.has(atom)) continue;
    const gap = Math.hypot(points[atom].x - points[methyl].x, points[atom].y - points[methyl].y);
    assert.ok(gap > 30, `the N-methyl is ${gap.toFixed(1)} px from atom ${atom}`);
  }
});
