// Cunhas e traços desenhados à mão: cada um define a configuração (R/S) do átomo de onde parte.
import { hasStereoLonePair, implicitH } from '../../modules/chemistry.js';
import { BL } from '../../modules/constants.js';
import { isBridgeheadCenter } from '../../modules/fixed-nitrogen.js';
import { cross3, dot3, sub3 } from '../../modules/math3d.js';
import { toast } from '../dom.js';

export function createDrawnWedges(model) {
  /* Os ligantes de um centro que pode ser estereogênico, em ordem de id; null é o hidrogênio implícito ou o par
     livre (sulfóxidos, fosfanos). Uma ligação dupla só entra em S, P e análogos (P=O, S=O). */
  function stableTetraRefs(centerId) {
    const center = model.amap.get(centerId),
      neighbors = model.adj.get(centerId) || [];
    if (!center) return null;
    const bondSum = neighbors.reduce((sum, e) => sum + e.b.o, 0),
      hydrogens = Number.isInteger(center._h) ? center._h : implicitH(center.el, center.q || 0, bondSum),
      isBridgehead = () => isBridgeheadCenter(centerId, id => (model.adj.get(id) || []).map(e => e.n)),
      hidden =
        hydrogens + hasStereoLonePair({ ...center, hx: hydrogens }, neighbors.length, bondSum, isBridgehead);
    if (hidden > 1 || neighbors.length + hidden !== 4) return null;
    if (!['P', 'S', 'As', 'Se', 'Sb', 'Te'].includes(center.el) && neighbors.some(e => e.b.o !== 1))
      return null;
    const refs = neighbors.map(e => e.n).sort((a, b) => a - b);
    if (hidden) refs.push(null);
    return refs;
  }
  function recalculateDrawBondStereo(bond, centerId) {
    const center = model.amap.get(centerId),
      otherId = bond.a === centerId ? bond.b : bond.a,
      refs = stableTetraRefs(centerId);
    if (!center || !refs || !refs.includes(otherId)) {
      if (center) center.stereo = null;
      return false;
    }
    const coords = refs.map(ref => {
      if (ref === null) return null;
      const atom = model.amap.get(ref);
      return atom ? [atom.x - center.x, -(atom.y - center.y), 0] : null;
    });
    if (coords.some((point, i) => point === null && refs[i] !== null)) {
      center.stereo = null;
      return false;
    }
    const selected = refs.indexOf(otherId),
      depth = bond.stereoStyle === 'solid' ? 1 : -1;
    coords[selected][2] = depth;
    const hydrogen = refs.indexOf(null);
    if (hydrogen >= 0) {
      const sum = [0, 0];
      let avg = 0,
        count = 0;
      for (const point of coords)
        if (point) {
          const d = Math.hypot(point[0], point[1]) || 1;
          sum[0] += point[0] / d;
          sum[1] += point[1] / d;
          avg += d;
          count++;
        }
      const length = Math.hypot(sum[0], sum[1]),
        radius = avg / (count || 1) || BL;
      if (length > 1e-6)
        coords[hydrogen] = [(-sum[0] / length) * radius, (-sum[1] / length) * radius, -depth];
      else {
        const wedge = coords[selected],
          wedgeLength = Math.hypot(wedge[0], wedge[1]) || 1;
        coords[hydrogen] = [(-wedge[1] / wedgeLength) * radius, (wedge[0] / wedgeLength) * radius, -depth];
      }
    }
    const u = sub3(coords[0], coords[3]),
      v = sub3(coords[1], coords[3]),
      w = sub3(coords[2], coords[3]),
      volume = dot3(u, cross3(v, w));
    center.stereo =
      Number.isFinite(volume) && Math.abs(volume) > 1e-7 ? { parity: volume > 0 ? 1 : -1, refs } : null;
    return !!center.stereo;
  }
  function setDrawBondStyle(bond, style, centerId) {
    if (!bond || bond.o !== 1) {
      toast('Cunhas e traços só podem ser aplicados a ligações simples.');
      return false;
    }
    const center = model.amap.get(centerId);
    if (!center || ![bond.a, bond.b].includes(centerId)) return false;
    const previousFrom = bond.stereoFrom,
      storedStyle = style === 'wedge' ? 'solid' : 'hashed';
    bond.stereoStyle = storedStyle;
    bond.stereoFrom = centerId;
    if (previousFrom && previousFrom !== centerId) {
      const oldCenter = model.amap.get(previousFrom);
      if (oldCenter) oldCenter.stereo = null;
    }
    for (const otherBond of model.mol.bonds)
      if (otherBond !== bond && otherBond.stereoFrom === centerId) {
        delete otherBond.stereoStyle;
        delete otherBond.stereoFrom;
      }
    recalculateDrawBondStereo(bond, centerId);
    return true;
  }
  function refreshManualStereoWedges() {
    const manual = model.mol.bonds
      .filter(b => b.stereoStyle && Number.isInteger(b.stereoFrom))
      .sort((a, b) => a.id - b.id);
    for (const bond of manual)
      if (bond.stereoStyle && Number.isInteger(bond.stereoFrom))
        setDrawBondStyle(bond, bond.stereoStyle === 'solid' ? 'wedge' : 'hash', bond.stereoFrom);
  }
  function clearManualStereoWedges(centers = null) {
    for (const b of model.mol.bonds)
      if (b.stereoStyle && Number.isInteger(b.stereoFrom) && (!centers || centers.has(b.stereoFrom))) {
        delete b.stereoStyle;
        delete b.stereoFrom;
      }
  }
  function clearManualStereoWedgesForAtomMove(id) {
    const centers = new Set([id]);
    for (const e of model.adj.get(id) || []) centers.add(e.n);
    clearManualStereoWedges(centers);
  }
  return Object.freeze({
    setDrawBondStyle,
    refreshManualStereoWedges,
    clearManualStereoWedges,
    clearManualStereoWedgesForAtomMove
  });
}
