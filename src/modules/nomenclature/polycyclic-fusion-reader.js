import { readLocant } from './lexicon.js';
import { readHeteromonocycleComponent } from './heteromonocycles.js';
import { LETTERS, MIN_ANNULENE, carbocyclePrefixSize, stemOfPrefix } from './fusion-names.js';
import {
  RETAINED_POLYCYCLE_PREFIXES,
  citedLocants,
  key,
  polycyclicFusionName,
  retainedPrefix
} from './polycyclic-fusion.js';
/* The fusion names of systems of three or more rings (polycyclic-fusion.js) read back: the components a name cites
   are fused as its descriptors say, and the system is the one whose own name is the text. Depends on no naming
   operation: `retained` is as in polycyclic-fusion.js. */

/* The component a prefix or base name stands for: {elements, bonds (pairs), locants (per atom:
   the `peripheral` peripheral ones in ring order, then the interior ones), peripheral, carbocycle}
   or null. */
function componentGraph(text, locants, asPrefix, retained) {
  const carbocycle = asPrefix ? carbocyclePrefixSize(text) : /^\[(\d+)\]anuleno$/.exec(text)?.[1];
  if (carbocycle) {
    if (locants || (!asPrefix && +carbocycle < MIN_ANNULENE)) return null;
    return ring(Array(+carbocycle).fill('C'), true);
  }
  const stems = asPrefix ? stemOfPrefix(text) : [text];
  for (const stem of stems) {
    const elements = readHeteromonocycleComponent(stem, locants);
    if (elements) return ring(elements, false);
  }
  // Retained names and benzo names.
  const names = [];
  if (asPrefix) {
    for (const [name, prefix] of Object.entries(RETAINED_POLYCYCLE_PREFIXES))
      if (prefix === text) names.push(name);
    names.push(text.replace(/o$/, 'a'), text.replace(/olo$/, 'ol'), text);
  } else names.push(text);
  for (const candidate of names) {
    const benzo = /^benz(o?)(.+)$/.exec(candidate);
    const tries = [];
    if (benzo && locants) {
      for (const stem of asPrefix ? stemOfPrefix(benzo[2]) : [benzo[2]])
        tries.push(locants.join(',') + '-benz' + benzo[1] + stem, locants.join(',') + '-benz' + stem);
    } else if (locants) tries.push(locants.join(',') + '-' + candidate);
    else tries.push(candidate);
    for (const name of tries) {
      const template = retained.templateNamed(name);
      if (
        template &&
        (!asPrefix ||
          retainedPrefix(template.name) === (locants && !benzo ? '[' + locants.join(',') + ']' : '') + text ||
          benzo)
      )
        return {
          elements: template.elements,
          bonds: template.bonds,
          locants: template.locants,
          peripheral: template.peripheralCount,
          carbocycle: false
        };
    }
  }
  return null;
}
function ring(elements, carbocycle) {
  return {
    elements,
    bonds: elements.map((_, k) => [k, (k + 1) % elements.length]),
    locants: elements.map((_, k) => k + 1),
    peripheral: elements.length,
    carbocycle
  };
}
const READ_CACHE = new Map();
/* The names of a system that are read: that of the rules first, then those with one base component where a
   multiparent name is preferred or with less senior components (P-25.5.2). */
const READ_FORMS = [{}, { singleBase: true }, { lessSenior: true }, { singleBase: true, lessSenior: true }];
/* The ring system a polycyclic fusion name (internal spelling, without indicated hydrogen)
   describes, as polycyclicFusionName names it ({name, periphery, fusion}), or null. */
export function readPolycyclicFusionName(text, retained) {
  if (READ_CACHE.has(text)) return READ_CACHE.get(text);
  let found = null;
  for (const { atoms, neighbors, elementOf } of polycyclicGraphs(text, retained)) {
    const nameAs = form => polycyclicFusionName(atoms, neighbors, elementOf, retained, form),
      form = READ_FORMS.find(form => nameAs(form)?.name === text);
    if (form) {
      // A system without a fusion name by the rules keeps the one read.
      found = nameAs({}) ?? nameAs(form);
      break;
    }
  }
  READ_CACHE.set(text, found);
  return found;
}
function* polycyclicGraphs(text, retained) {
  // Prefixes: [multiplier][[locants]]stem[descriptor], or bis(<component with the prefixes
  // attached to it>)[descriptor] (P-25.3.6.3); then the base: [[locants]]stem.
  const prefixes = [];
  let at = 0;
  for (;;) {
    PREFIX_ITEM.lastIndex = at;
    const match = PREFIX_ITEM.exec(text);
    if (match) {
      prefixes.push(match);
      at = PREFIX_ITEM.lastIndex;
      continue;
    }
    COMPOUND_ITEM.lastIndex = at;
    const compound = COMPOUND_ITEM.exec(text),
      expanded = compound && expandCompoundPrefix(compound);
    if (!expanded) break;
    prefixes.push(...expanded);
    at = COMPOUND_ITEM.lastIndex;
  }
  if (!prefixes.length) return;
  // A multiparent base (P-25.3.7.1): difurano, di[7]anuleno, bis([1,2,5]oxadiazol).
  const baseText = text.slice(at),
    multiplied = /^(bis|tris|tetrakis)\((.+)\)$/.exec(baseText) ?? /^(di|tri|tetra)(.+)$/.exec(baseText),
    parentSpec = multiplied && baseComponent(multiplied[2]);
  if (parentSpec) {
    const parent = componentGraph(parentSpec.stem, parentSpec.locants, false, retained),
      count = MULTIPLIER_COUNTS[multiplied[1]],
      last = prefixes.at(-1);
    if (parent && !last[1])
      for (const frame of multiparentFrames(last, count, parent, retained))
        yield* attachedGraphs(frame, prefixes.slice(0, -1), retained);
    if (parent && last[1] && prefixes.length === 2)
      yield* symmetricMultiparentGraphs(prefixes, count, parent, retained);
  }
  const baseSpec = baseComponent(baseText),
    base = baseSpec && componentGraph(baseSpec.stem, baseSpec.locants, false, retained);
  if (base) yield* attachedGraphs(baseFrame(base), prefixes, retained);
}
/* What the components attached first are fused to: {state ({elements, bonds}), parents ([{peripheral, ids (the atom of each
   position)}]), inter (the interparent component placed, {order, component, ids}, or null)}. */
const baseFrame = base => ({
  state: stateOf(base),
  parents: [{ peripheral: base.peripheral, ids: base.elements.map((_, k) => k) }],
  inter: null
});
const stateOf = ({ elements, bonds }) => ({
  elements: [...elements],
  bonds: new Set(bonds.map(([a, b]) => key(a, b))),
  placed: []
});
/* The structures of a frame with the components of these prefixes attached. */
function* attachedGraphs(frame, prefixes, retained) {
  const parsed = prefixes.map(readPrefix);
  if (parsed.includes(null)) return;
  const components = parsed.map(({ stem, locantText }) =>
    componentGraph(stem, locantText ? locantText.split(',').map(Number) : null, true, retained)
  );
  if (!components.includes(null)) yield* fusedGraphs(frame, parsed, components);
}

/* Every structure a frame and its parsed prefixes may stand for. The atoms of the frame come first, then the
   attached components from the base outward, each fused to the component cited after it of one
   order lower (P-25.3.4.2.3); a component is fused along a path of bonds, its atoms found from the
   locants cited (P-25.3.8.4 leaves fusion carbon atoms out in peri-fusion). */
function* fusedGraphs({ state: start, parents, inter }, parsed, components) {
  // The groups to fuse, in building order: [prefix index, group].
  const steps = [];
  for (let p = parsed.length - 1; p >= 0; p--) for (const group of parsed[p].groups) steps.push([p, group]);
  yield* fuseFrom(0, start);

  function* fuseFrom(step, state) {
    if (step === steps.length) {
      yield graphOf(state);
      return;
    }
    const [p, group] = steps[step],
      { order, groups } = parsed[p],
      component = components[p];
    // Only a monocyclic hydrocarbon leaves its own locants out (P-25.3.8.1).
    if (!group.own && !component.carbocycle) return;
    for (const { own, target } of fusionPlaces(p, group, component, state)) {
      const fused = fuse(state, component, own, target);
      if (!fused) continue;
      const last = step + 1 === steps.length || steps[step + 1][0] !== p;
      // The atoms of each component placed, by position (a multiplied one has none attached).
      if (last) fused.state.placed[p] = groups.length === 1 && { order, component, ids: fused.ids };
      yield* fuseFrom(step + 1, fused.state);
    }
  }
  /* The ways to fuse a group: {own (positions of the component), target (atoms)}, paths alike. */
  function* fusionPlaces(p, group, component, state) {
    const { order } = parsed[p];
    if (order === 1) {
      const on = parents[group.primes],
        target = on && positionsAlong(group.letters, on.peripheral)?.map(position => on.ids[position]);
      if (!target) return;
      for (const own of componentPaths(component, group.own, target.length - 1)) yield { own, target };
      return;
    }
    const parent =
      state.placed.find((entry, q) => q > p && entry?.order === order - 1) ?? (order === 2 ? inter : null);
    if (!parent) return;
    const longest = Math.max(group.own?.length ?? 0, group.parentLocants.length);
    for (
      let bondCount = longest - 1;
      bondCount < Math.min(component.elements.length, parent.component.elements.length);
      bondCount++
    )
      for (const path of componentPaths(parent.component, group.parentLocants, bondCount))
        for (const own of componentPaths(component, group.own, bondCount))
          yield { own, target: path.map(position => parent.ids[position]) };
  }
}
/* The positions along consecutive sides of a component, named by letters, or null. */
function positionsAlong(letters, peripheral) {
  const sides = [...letters].map(letter => LETTERS.indexOf(letter));
  return sides.some(
    (side, k) => side < 0 || side >= peripheral || (k && side !== (sides[k - 1] + 1) % peripheral)
  )
    ? null
    : [...sides, (sides.at(-1) + 1) % peripheral];
}
/* Sides with primes, the same on each ([d′e′f′]), as {letters, primes}, or null. */
function readSides(text) {
  const sides = [...text.matchAll(/([a-z])(′*)/g)],
    primes = new Set(sides.map(side => side[2].length));
  return /^(?:[a-z]′*)+$/.test(text) && primes.size === 1
    ? { letters: sides.map(side => side[1]).join(''), primes: [...primes][0] }
    : null;
}
/* The paths of `bondCount` bonds of a component whose cited locants are `cited` (P-25.3.8.4), as
   lists of positions; a monocyclic hydrocarbon citing none takes any of its paths, all alike. */
function componentPaths(component, cited, bondCount) {
  if (!cited)
    return bondCount < component.elements.length ? [Array.from({ length: bondCount + 1 }, (_, k) => k)] : [];
  const neighbors = component.elements.map(() => []);
  for (const [a, b] of component.bonds) {
    neighbors[a].push(b);
    neighbors[b].push(a);
  }
  const found = [],
    walk = path => {
      if (path.length === bondCount + 1) {
        const locants = citedLocants(path.map(position => component.locants[position]));
        if (locants.length === cited.length && locants.every((loc, k) => loc === cited[k])) found.push(path);
        return;
      }
      for (const next of neighbors[path.at(-1)]) if (!path.includes(next)) walk([...path, next]);
    };
  component.elements.forEach((_, position) => walk([position]));
  return found;
}
/* `component` fused by its positions `own` to the atoms `target` (a path of the structure built so
   far): {state, ids (the atom of each position)} or null. */
function fuse(state, component, own, target) {
  if (
    own.length !== target.length ||
    target.some((atom, k) => k && !state.bonds.has(key(target[k - 1], atom)))
  )
    return null;
  const elements = [...state.elements],
    bonds = new Set(state.bonds),
    ids = component.elements.map((el, k) => {
      const shared = own.indexOf(k);
      if (shared >= 0) return el === elements[target[shared]] ? target[shared] : -1;
      elements.push(el);
      return elements.length - 1;
    });
  if (ids.includes(-1)) return null;
  for (const [a, b] of component.bonds) bonds.add(key(ids[a], ids[b]));
  return { state: { elements, bonds, placed: [...state.placed] }, ids };
}
function graphOf({ elements, bonds }) {
  const neighborSets = elements.map(() => new Set());
  for (const bond of bonds) {
    const [a, b] = bond.split(',').map(Number);
    neighborSets[a].add(b);
    neighborSets[b].add(a);
  }
  return {
    atoms: elements.map((_, k) => k),
    neighbors: atom => [...neighborSets[atom]],
    elementOf: atom => elements[atom]
  };
}

// Not the "di[7]" of di[7]anuleno.
const PREFIX_ITEM = /(di|tri|tetra)?-?(?:\[(\d+(?:,\d+)*)\])?((?:a?s-)?[a-z]+?)\[([^\]]+)\](?!anuleno)/y,
  COMPOUND_ITEM = /(bis|tris|tetrakis)\(((?:[^()])+)\)\[([^\]]+)\]/y;
/* P-25.3.6.3: bis(X)[descriptor], X a component with the components attached to it, as the
   prefix matches it stands for: X's attached prefixes and its component once per descriptor set,
   each copy fused at its own set (the copies of the attached prefixes are found in building from
   the nearest component after them). Null when X is not such a chain. */
function expandCompoundPrefix([, multiplier, inner, descriptor]) {
  const count = MULTIPLIER_COUNTS[multiplier],
    attached = [];
  let at = 0;
  for (;;) {
    PREFIX_ITEM.lastIndex = at;
    const match = PREFIX_ITEM.exec(inner);
    if (!match) break;
    attached.push(match);
    at = PREFIX_ITEM.lastIndex;
  }
  const component = /^(?:\[(\d+(?:,\d+)*)\])?([a-z]+)$/.exec(inner.slice(at)),
    // Letters only are separated by commas, complete sets by colons or semicolons (P-25.3.6.1).
    sets = /^[a-z,]+$/.test(descriptor) ? descriptor.split(',') : descriptor.split(/[:;]/);
  if (!component || sets.length !== count) return null;
  // Each copy: its attached prefixes, then the component with one descriptor set, unprimed as
  // the first set is (the primes of the other sets only tell them apart, P-25.3.6.1).
  const unprimed = set => set.replace(/′/g, '');
  return sets.flatMap(set => [...attached, [null, undefined, component[1], component[2], unprimed(set)]]);
}
/* A prefix of a fusion name, `[, multiplier, locants, stem, descriptor]`, as {order, stem,
   locantText, groups}: one group per component it stands for, each {letters, primes (of its parent in a multiparent name),
   own} for a first-order component ([2,3-b], [b], [2,1,8-def], [pqr], [c,d′]) and {own, parentLocants} for a
   higher-order one ([4′,5′:5,6], [4,5]), `own` its own locants or null (P-25.3.8.1). The order
   follows from the primes: own locants carry one less than the order, those of the component fused
   to one less than that. */
function readPrefix([, multiplier, locantText, stem, descriptor]) {
  const count = multiplier ? { di: 2, tri: 3, tetra: 4 }[multiplier] : 1,
    locantList = text => {
      const items = text.split(',').map(item => /^(\d+[a-z]?)(′*)$/.exec(item));
      if (items.length < 2 || items.includes(null)) return null;
      return {
        locants: items.map(item => readLocant(item[1])),
        primes: new Set(items.map(item => item[2].length))
      };
    };
  let order, groups;
  if (/^(?:[a-z]′*)+(?:,(?:[a-z]′*)+)*$/.test(descriptor)) {
    order = 1;
    groups = descriptor.split(',').map(text => {
      const sides = readSides(text);
      return sides && { ...sides, own: null };
    });
  } else if (descriptor.includes('-')) {
    order = 1;
    groups = descriptor.split(':').map(group => {
      const [locs, text] = group.split('-'),
        list = locantList(locs),
        sides = readSides(text);
      return (
        list && sides && list.locants.length <= sides.letters.length + 1 && { ...sides, own: list.locants }
      );
    });
  } else if (descriptor.includes(';')) {
    // P-25.3.6.1: identical higher-order components, the own locants of each primed once more.
    const sets = descriptor.split(';').map(set => set.split(':').map(locantList)),
      primesOf = list => (list?.primes.size === 1 ? [...list.primes][0] : NaN);
    if (sets.some(set => set.length !== 2)) return null;
    const parentPrimes = primesOf(sets[0][1]);
    if (
      sets.some(
        ([own, parent], k) => primesOf(parent) !== parentPrimes || primesOf(own) !== parentPrimes + 1 + k
      )
    )
      return null;
    order = parentPrimes + 2;
    groups = sets.map(([own, parent]) => ({ own: own.locants, parentLocants: parent.locants }));
  } else {
    const parts = descriptor.split(':').map(locantList);
    if (parts.includes(null) || parts.some(part => part.primes.size !== 1)) return null;
    const primes = parts.map(part => [...part.primes][0]);
    if (parts.length === 2 && primes[0] === primes[1] + 1) {
      order = primes[1] + 2;
      groups = [{ own: parts[0].locants, parentLocants: parts[1].locants }];
    } else {
      if (primes.some(p => p !== primes[0])) return null;
      order = primes[0] + 2;
      groups = parts.map(part => ({ own: null, parentLocants: part.locants }));
    }
  }
  if (groups.length !== count || groups.includes(null)) return null;
  return { order, stem, locantText, groups };
}

/* The base component of a fusion name, [locants]stem or [n]anuleno: {stem, locants} or null. */
function baseComponent(text) {
  const match = /^-?(?:\[(\d+(?:,\d+)*)\])?((?:a?s-)?[a-z]+)$/.exec(text);
  if (!match) return null;
  const [, locantText, stem] = match,
    annulene = stem === 'anuleno' && locantText && !locantText.includes(',');
  if (annulene) return { stem: '[' + locantText + ']anuleno', locants: null };
  return { stem, locants: locantText ? locantText.split(',').map(Number) : null };
}
/* A multiparent name: the interparent component (the prefix match `[, , locants, stem, descriptor]`) with each parent
   fused along its sides; the k-th set of letters carries k − 1
   primes. The interparent locants are those of a path, its peri-fusion carbons left out
   (antra[2,1,9-def:…]: 2, 1, 9a, 9); an [n]annulene parent may have no letters (P-25.3.8.1:
   benzo[1,2:4,5]di[7]anuleno). Every frame (see baseFrame) the descriptor admits. */
function* multiparentFrames([, , interLocants, interStem, descriptor], count, parent, retained) {
  const component = componentGraph(
      interStem,
      interLocants ? interLocants.split(',').map(Number) : null,
      true,
      retained
    ),
    groups = component && parentGroups(descriptor, parent);
  if (!component || groups?.length !== count) return;
  const inter = { order: 1, component, ids: component.elements.map((_, k) => k) };
  yield* place(stateOf(component), []);
  function* place(state, parents) {
    if (parents.length === groups.length) {
      yield { state, parents, inter };
      return;
    }
    const { locants, own } = groups[parents.length];
    for (const path of componentPaths(component, locants, own.length - 1)) {
      const fused = fuse(state, parent, own, path);
      if (fused) yield* place(fused.state, [...parents, { peripheral: parent.peripheral, ids: fused.ids }]);
    }
  }
}
/* The descriptor "1,2-b:4,5-b′" as [{locants, own (the positions of each parent)}], or null. */
function parentGroups(descriptor, parent) {
  const groups = descriptor.split(':').map((group, k) => {
    const [, locantText, letters] = /^([^-]+?)(?:-((?:[a-z]′*)+))?$/.exec(group) ?? [],
      locants = locantText?.split(',').map(item => readLocant(item.replace(/′/g, ''))),
      sides = letters ? readSides(letters) : { letters: 'a', primes: k };
    if (!locants || locants.some(Number.isNaN) || (!letters && !parent.carbocycle)) return null;
    const own = sides?.primes === k ? positionsAlong(sides.letters, parent.peripheral) : null;
    return own && { locants, own };
  });
  return groups.includes(null) ? null : groups;
}
/* P-25.3.7.3: two parents, each on one of two identical interparent components fused to a third one
   (benzo[1′′,2′′:3,4;4′′,5′′:3′,4′]diciclobuta[1,2-b:1′,2′-c′]difurano). */
function* symmetricMultiparentGraphs([centerMatch, innerMatch], count, parent, retained) {
  const [center, inner] = [centerMatch, innerMatch].map(([, , locants, stem]) =>
      componentGraph(stem, locants ? locants.split(',').map(Number) : null, true, retained)
    ),
    groups = parentGroups(innerMatch[4], parent),
    joints = centerMatch[4]
      .split(';')
      .map(set =>
        set.split(':').map(list => list.split(',').map(item => readLocant(item.replace(/′/g, ''))))
      );
  if (!center || !inner || centerMatch[1] || MULTIPLIER_COUNTS[innerMatch[1]] !== count) return;
  if (count !== 2 || groups?.length !== count || joints.length !== count) return;
  if (joints.some(joint => joint.length !== 2 || joint.flat().some(Number.isNaN))) return;
  yield* place(stateOf(center), 0);
  function* place(state, k) {
    if (k === count) {
      yield graphOf(state);
      return;
    }
    const [central, side] = joints[k],
      { locants, own } = groups[k];
    for (const target of componentPaths(center, central, central.length - 1))
      for (const at of componentPaths(inner, side, side.length - 1)) {
        const joined = fuse(state, inner, at, target);
        if (!joined) continue;
        for (const path of componentPaths(inner, locants, own.length - 1)) {
          const fused = fuse(
            joined.state,
            parent,
            own,
            path.map(position => joined.ids[position])
          );
          if (fused) yield* place(fused.state, k + 1);
        }
      }
  }
}
const MULTIPLIER_COUNTS = { di: 2, tri: 3, tetra: 4, bis: 2, tris: 3, tetrakis: 4 };
