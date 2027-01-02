/* P-15.5.3, P-64.6.1: sulfur, selenium and tellurium in place of oxygen: the infix or prefix of an acid and its
   derivatives, the stem of an aldehyde, the suffix of a ketone and the prefix of the double-bonded atom. */
export const REPLACEMENT_CHALCOGENS = Object.freeze({
  S: { infix: 'tio', stem: 'ti', ketone: 'tiona', ylidene: 'sulfanilideno' },
  Se: { infix: 'seleno', stem: 'selen', ketone: 'selona', ylidene: 'selanilideno' },
  Te: { infix: 'teluro', stem: 'telan', ketone: 'telona', ylidene: 'telanilideno' }
});
