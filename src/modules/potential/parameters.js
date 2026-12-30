// Os parâmetros do mapa de potencial, ajustados ao potencial eletrostático B3LYP/6-31G* (no iodo, def2-SVP) na superfície de
// 0,001 e/bohr³ de 394 moléculas e íons pequenos (referências nos créditos). Energias em eV, distâncias em Å.

// A repulsão entre duas cargas unitárias a 1 Å, e a dureza de um átomo sem parâmetros.
export const COULOMB_EV = 20.904;
export const OTHER_HARDNESS = 12;

/* Por elemento: a dureza e a resistência que o átomo opõe à passagem de carga por uma ligação sua. */
export const ELEMENTS = {
  H: { hardness: 20.952, resistance: 0.553 },
  B: { hardness: 15.94, resistance: 25.858 },
  C: { hardness: 14.678, resistance: 4.974 },
  N: { hardness: 19.037, resistance: 0.174 },
  O: { hardness: 19.282, resistance: 0.679 },
  F: { hardness: 14.326, resistance: 1.018 },
  Si: { hardness: 24.024, resistance: 12.729 },
  P: { hardness: 23.608, resistance: 6.288 },
  S: { hardness: 14.344, resistance: 1.199 },
  Cl: { hardness: 12.931, resistance: 2.497 },
  Br: { hardness: 4.41, resistance: 4.717 },
  I: { hardness: 8.016, resistance: 3.432 }
};

/* Por tipo de átomo (atom-types.js): a eletronegatividade, numa escala em que só as diferenças contam, o dipolo, em e·Å, por
   unidade do vetor do lado oposto às ligações, e, nos átomos de uma ligação só, o quadrupolo no eixo dela, em e·Å². */
export const ATOMS = {
  H1: { electronegativity: -0.833, dipole: 0.038, quadrupole: 0.004 },
  B3: { electronegativity: -7.637, dipole: 0.0 },
  B4: { electronegativity: -9.03, dipole: 0.022 },
  C1: { electronegativity: 3.034, dipole: -0.259, quadrupole: -0.06 },
  C2: { electronegativity: 2.603, dipole: 0.0 },
  C3: { electronegativity: 0.706, dipole: -0.135 },
  C4: { electronegativity: -0.719, dipole: -0.038 },
  N1: { electronegativity: -0.264, dipole: -0.539, quadrupole: 0.353 },
  N2: { electronegativity: 2.978, dipole: -0.174 },
  N2p: { electronegativity: 3.695, dipole: 0.0 },
  N3: { electronegativity: 2.322, dipole: -0.094 },
  N3p: { electronegativity: 3.508, dipole: 0.0 },
  N4: { electronegativity: 2.016, dipole: -0.131 },
  O1: { electronegativity: 3.966, dipole: -0.201, quadrupole: 0.159 },
  O2: { electronegativity: 3.635, dipole: 0.002 },
  O3: { electronegativity: 2.458, dipole: 0.08 },
  F1: { electronegativity: 1.367, dipole: -0.092, quadrupole: 0.11 },
  Si4: { electronegativity: -11.996, dipole: 0.644 },
  P3: { electronegativity: -4.818, dipole: -0.231 },
  P4: { electronegativity: -6.887, dipole: -0.699 },
  P6: { electronegativity: -6.986, dipole: 0.0 },
  S1: { electronegativity: 5.244, dipole: 0.044, quadrupole: 0.305 },
  S2: { electronegativity: 2.171, dipole: 0.043 },
  S3: { electronegativity: 0.436, dipole: -0.08 },
  S4: { electronegativity: 0.593, dipole: -0.312 },
  Cl1: { electronegativity: 2.051, dipole: -0.041, quadrupole: 0.353 },
  Cl4: { electronegativity: 4.391, dipole: 0.001 },
  Br1: { electronegativity: 1.206, dipole: -0.053, quadrupole: 0.526 },
  I1: { electronegativity: 0.791, dipole: -0.041, quadrupole: 0.762 }
};

/* Por elemento: o raio da superfície de um átomo sozinho e o decaimento da densidade. */
export const SURFACE = {
  H: { radius: 1.202, decay: 0.366 },
  B: { radius: 1.578, decay: 0.621 },
  C: { radius: 1.537, decay: 0.5 },
  N: { radius: 1.79, decay: 0.189 },
  O: { radius: 1.7, decay: 0.135 },
  F: { radius: 1.552, decay: 0.149 },
  Si: { radius: 1.845, decay: 0.816 },
  P: { radius: 2.074, decay: 0.524 },
  S: { radius: 2.071, decay: 0.423 },
  Cl: { radius: 2.024, decay: 0.327 },
  Br: { radius: 2.157, decay: 0.381 },
  I: { radius: 2.363, decay: 0.456 }
};
