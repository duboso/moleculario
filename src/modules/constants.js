export const BL = 40;
export const rnd = Math.random;
export const PI = Math.PI;
export const MAX_SEARCH_CHARS = 2_000;
export const MAX_LAYOUT_ATOMS = 300;
export const MAX_BONDS = 999;
export const MAX_3D_ATOMS = 350;
export const MAX_MEP_ATOMS = 180;
export const MAX_SMILES_BRANCH_DEPTH = 300;
export const norm = value => value.normalize('NFD').replace(/[\u0300-\u036f]/g, '').toLowerCase().trim();

export const EL = {
  H:{m:1.008,rc:.31,rv:1.2,c:'#ffffff',val:[1]},B:{m:10.81,rc:.84,rv:1.92,c:'#ffb5b5',val:[3]},
  C:{m:12.011,rc:.76,rv:1.7,c:'#909090',val:[4]},N:{m:14.007,rc:.71,rv:1.55,c:'#3050f8',val:[3]},
  O:{m:15.999,rc:.66,rv:1.52,c:'#ff0d0d',val:[2]},F:{m:18.998,rc:.57,rv:1.47,c:'#90e050',val:[1]},
  Si:{m:28.086,rc:1.11,rv:2.1,c:'#f0c8a0',val:[4]},P:{m:30.974,rc:1.07,rv:1.8,c:'#ff8000',val:[3,5]},
  S:{m:32.06,rc:1.05,rv:1.8,c:'#ffff30',val:[2,4,6]},Cl:{m:35.45,rc:1.02,rv:1.75,c:'#1ff01f',val:[1]},
  Br:{m:79.904,rc:1.2,rv:1.85,c:'#a62929',val:[1]},I:{m:126.904,rc:1.39,rv:1.98,c:'#940094',val:[1]},
  Se:{m:78.971,rc:1.2,rv:1.9,c:'#ffa100',val:[2,4,6]},
  Li:{m:6.94,rc:1.28,rv:1.82,c:'#cc80ff',metal:1},Na:{m:22.99,rc:1.66,rv:2.27,c:'#ab5cf2',metal:1},
  K:{m:39.098,rc:2.03,rv:2.75,c:'#8f40d4',metal:1},Mg:{m:24.305,rc:1.41,rv:1.73,c:'#8aff00',metal:1},
  Ca:{m:40.078,rc:1.76,rv:2.31,c:'#3dff00',metal:1},Fe:{m:55.845,rc:1.32,rv:2,c:'#e06633',metal:1},
  Zn:{m:65.38,rc:1.22,rv:1.39,c:'#7d80b0',metal:1},Cu:{m:63.546,rc:1.32,rv:1.4,c:'#c88033',metal:1}
};
