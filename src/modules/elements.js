// Tabela dos elementos, a única do app: dados de cada elemento e massas dos isótopos.
// Fontes, citadas também nos créditos do app: massas atômicas da CIAAW (2024) e, nos elementos sem
// massa padrão, do PubChem; eletronegatividades de Pauling, revisadas por Allred, e raios de van der
// Waals de Bondi e de Mantina et al., completados com os do PubChem; raios covalentes de Cordero et al.
// (2008); cores do Jmol; massas isotópicas do NIST. Os raios sem valor publicado (covalente depois do
// Cm, de van der Waals nos últimos elementos) são estimados.

// Uma linha por elemento, em ordem de número atômico: símbolo, nome, massa atômica, eletronegatividade,
// raios covalente e de van der Waals (Å), cor, elétrons de valência e valências usuais. "-" é um dado
// que não existe. Os metais não têm valências usuais: o app não deduz os seus hidrogênios. Só alguns têm
// elétrons de valência, para a forma da molécula (C[Hg]C é linear).
const TABLE = `
H hidrogênio 1.008 2.2 0.31 1.2 ffffff 1 1
He hélio 4.003 - 0.28 1.4 d9ffff 2 0
Li lítio 6.94 0.98 1.28 1.82 cc80ff - -
Be berílio 9.012 1.57 0.96 1.53 c2ff00 2 -
B boro 10.81 2.04 0.84 1.92 ffb5b5 3 3
C carbono 12.011 2.55 0.76 1.7 909090 4 4
N nitrogênio 14.007 3.04 0.71 1.55 3050f8 5 3
O oxigênio 15.999 3.44 0.66 1.52 ff0d0d 6 2
F flúor 18.998 3.98 0.57 1.47 90e050 7 1
Ne neônio 20.18 - 0.58 1.54 b3e3f5 8 0
Na sódio 22.99 0.93 1.66 2.27 ab5cf2 - -
Mg magnésio 24.305 1.31 1.41 1.73 8aff00 - -
Al alumínio 26.982 1.61 1.21 1.84 bfa6a6 3 -
Si silício 28.085 1.9 1.11 2.1 f0c8a0 4 4
P fósforo 30.974 2.19 1.07 1.8 ff8000 5 3 5
S enxofre 32.06 2.58 1.05 1.8 ffff30 6 2 4 6
Cl cloro 35.45 3.16 1.02 1.75 1ff01f 7 1
Ar argônio 39.948 - 1.06 1.88 80d1e3 8 0
K potássio 39.098 0.82 2.03 2.75 8f40d4 - -
Ca cálcio 40.078 1 1.76 2.31 3dff00 - -
Sc escândio 44.956 1.36 1.7 2.11 e6e6e6 - -
Ti titânio 47.867 1.54 1.6 1.87 bfc2c7 - -
V vanádio 50.941 1.63 1.53 1.79 a6a6ab - -
Cr crômio 51.996 1.66 1.39 1.89 8a99c7 - -
Mn manganês 54.938 1.55 1.39 1.97 9c7ac7 - -
Fe ferro 55.845 1.83 1.32 1.94 e06633 - -
Co cobalto 58.933 1.88 1.26 1.92 f090a0 - -
Ni níquel 58.693 1.91 1.24 1.63 50d050 - -
Cu cobre 63.546 1.9 1.32 1.4 c88033 - -
Zn zinco 65.38 1.65 1.22 1.39 7d80b0 2 -
Ga gálio 69.723 1.81 1.22 1.87 c28f8f 3 -
Ge germânio 72.63 2.01 1.2 2.11 668f8f 4 4
As arsênio 74.922 2.18 1.19 1.85 bd80e3 5 3 5
Se selênio 78.971 2.55 1.2 1.9 ffa100 6 2 4 6
Br bromo 79.904 2.96 1.2 1.85 a62929 7 1
Kr criptônio 83.798 3 1.16 2.02 5cb8d1 8 0 2
Rb rubídio 85.468 0.82 2.2 3.03 702eb0 - -
Sr estrôncio 87.62 0.95 1.95 2.49 00ff00 - -
Y ítrio 88.906 1.22 1.9 2.19 94ffff - -
Zr zircônio 91.222 1.33 1.75 1.86 94e0e0 - -
Nb nióbio 92.906 1.6 1.64 2.07 73c2c9 - -
Mo molibdênio 95.95 2.16 1.54 2.09 54b5b5 - -
Tc tecnécio 96.906 1.9 1.47 2.09 3b9e9e - -
Ru rutênio 101.07 2.2 1.46 2.07 248f8f - -
Rh ródio 102.905 2.28 1.42 1.95 0a7d8c - -
Pd paládio 106.42 2.2 1.39 2.02 006985 - -
Ag prata 107.868 1.93 1.45 1.72 c0c0c0 - -
Cd cádmio 112.414 1.69 1.44 1.58 ffd98f 2 -
In índio 114.818 1.78 1.42 1.93 a67573 3 -
Sn estanho 118.71 1.96 1.39 2.17 668080 4 -
Sb antimônio 121.76 2.05 1.39 2.06 9e63b5 5 3 5
Te telúrio 127.6 2.1 1.38 2.06 d47a00 6 2 4 6
I iodo 126.904 2.66 1.39 1.98 940094 7 1
Xe xenônio 131.293 2.6 1.4 2.16 429eb0 8 0 2 4 6 8
Cs césio 132.905 0.79 2.44 3.43 57178f - -
Ba bário 137.327 0.89 2.15 2.68 00c900 - -
La lantânio 138.905 1.1 2.07 2.4 70d4ff - -
Ce cério 140.116 1.12 2.04 2.35 ffffc7 - -
Pr praseodímio 140.908 1.13 2.03 2.39 d9ffc7 - -
Nd neodímio 144.242 1.14 2.01 2.29 c7ffc7 - -
Pm promécio 144.913 - 1.99 2.36 a3ffc7 - -
Sm samário 150.36 1.17 1.98 2.29 8fffc7 - -
Eu európio 151.964 - 1.98 2.33 61ffc7 - -
Gd gadolínio 157.249 1.2 1.96 2.37 45ffc7 - -
Tb térbio 158.925 - 1.94 2.21 30ffc7 - -
Dy disprósio 162.5 1.22 1.92 2.29 1fffc7 - -
Ho hólmio 164.93 1.23 1.92 2.16 00ff9c - -
Er érbio 167.259 1.24 1.89 2.35 00e675 - -
Tm túlio 168.934 1.25 1.9 2.27 00d452 - -
Yb itérbio 173.045 - 1.87 2.42 00bf38 - -
Lu lutécio 174.967 1.27 1.87 2.21 00ab24 - -
Hf háfnio 178.486 1.3 1.75 2.12 4dc2ff - -
Ta tântalo 180.948 1.5 1.7 2.17 4da6ff - -
W tungstênio 183.84 2.36 1.62 2.1 2194d6 - -
Re rênio 186.207 1.9 1.51 2.17 267dab - -
Os ósmio 190.23 2.2 1.44 2.16 266696 - -
Ir irídio 192.217 2.2 1.41 2.02 175487 - -
Pt platina 195.084 2.28 1.36 2.09 d0d0e0 - -
Au ouro 196.967 2.54 1.36 1.66 ffd123 - -
Hg mercúrio 200.592 2 1.32 2.09 b8b8d0 2 -
Tl tálio 204.383 1.62 1.45 1.96 a6544d 3 -
Pb chumbo 207.2 2.33 1.46 2.02 575961 4 -
Bi bismuto 208.98 2.02 1.48 2.07 9e4fb5 5 -
Po polônio 208.982 2 1.4 1.97 ab5c00 6 -
At ástato 209.987 2.2 1.5 2.02 754f45 7 1
Rn radônio 222.018 - 1.5 2.2 428296 8 0 2
Fr frâncio 223.02 0.7 2.6 3.48 420066 - -
Ra rádio 226.025 0.9 2.21 2.83 007d00 - -
Ac actínio 227.028 1.1 2.15 2.6 70abfa - -
Th tório 232.038 1.3 2.06 2.37 00baff - -
Pa protactínio 231.036 1.5 2 2.43 00a1ff - -
U urânio 238.029 1.38 1.96 2.4 008fff - -
Np netúnio 237.048 1.36 1.9 2.21 0080ff - -
Pu plutônio 244.064 1.28 1.87 2.43 006bff - -
Am amerício 243.061 1.3 1.8 2.44 545cf2 - -
Cm cúrio 247.07 1.3 1.69 2.45 785ce3 - -
Bk berquélio 247.07 1.3 1.6 2.44 8a4fe3 - -
Cf califórnio 251.08 1.3 1.6 2.45 a136d4 - -
Es einstênio 252.083 1.3 1.6 2.45 b31fd4 - -
Fm férmio 257.095 1.3 1.6 2 b31fba - -
Md mendelévio 258.098 1.3 1.6 2 b30da6 - -
No nobélio 259.101 1.3 1.6 2 bd0d87 - -
Lr laurêncio 266.12 1.3 1.6 2 c70066 - -
Rf rutherfórdio 267.122 - 1.6 2 cc0059 - -
Db dúbnio 268.126 - 1.6 2 d1004f - -
Sg seabórgio 269.128 - 1.6 2 d90045 - -
Bh bóhrio 270.133 - 1.6 2 e00038 - -
Hs hássio 271.137 - 1.6 2 e6002e - -
Mt meitnério 278.157 - 1.6 2 eb0026 - -
Ds darmstádtio 282.166 - 1.6 2 e6e6e6 - -
Rg roentgênio 282.17 - 1.6 2 e6e6e6 - -
Cn copernício 286.179 - 1.6 2 e6e6e6 - -
Nh nihônio 286.183 - 1.6 2 e6e6e6 - -
Fl fleróvio 291.195 - 1.6 2 e6e6e6 - -
Mc moscóvio 286.19 - 1.6 2 e6e6e6 - -
Lv livermório 293.205 - 1.6 2 e6e6e6 - -
Ts tennesso 294.211 - 1.6 2 e6e6e6 - -
Og oganessônio 295.216 - 1.6 2 e6e6e6 - -
`;

// Os grupos R, que representam substituintes quaisquer. Os de números diferentes podem ser diferentes entre si.
export const R_GROUPS = Object.freeze(['R', ...Array.from({ length: 9 }, (_, i) => 'R' + (i + 1))]);
// O que está no lugar de um átomo ou grupo desconhecido tem, no 3D, o tamanho de um carbono.
const PLACEHOLDER = { m: 0, rc: 0.76, rv: 1.7, c: '#ff69b4' };

/* Por símbolo: número atômico (z), nome (name), massa (m), eletronegatividade (en, ausente se não
   houver), raios covalente (rc) e de van der Waals (rv), cor (c), elétrons de valência (ve), valências
   usuais (val) e, nos metais, `metal`. */
export const EL = Object.freeze({
  // O átomo qualquer do SMILES (*): não é um elemento, e não tem massa nem valência.
  '*': Object.freeze({ z: 0, name: 'átomo qualquer', ...PLACEHOLDER }),
  ...Object.fromEntries(
    R_GROUPS.map(symbol => [symbol, Object.freeze({ z: 0, name: 'grupo ' + symbol, ...PLACEHOLDER })])
  ),
  ...Object.fromEntries(
    TABLE.trim()
      .split('\n')
      .map((line, index) => {
        const [symbol, name, m, en, rc, rv, color, ve, ...val] = line.split(' ');
        const element = { z: index + 1, name, m: Number(m), rc: Number(rc), rv: Number(rv), c: '#' + color };
        if (en !== '-') element.en = Number(en);
        if (ve !== '-') element.ve = Number(ve);
        if (val[0] === '-') element.metal = 1;
        else element.val = val.map(Number);
        return [symbol, Object.freeze(element)];
      })
  )
});

/* Se o símbolo não é de um elemento, mas de um átomo ou grupo qualquer (*, R, R1). */
export const isPlaceholder = symbol => EL[symbol]?.z === 0;
/* O símbolo como se escreve: [letras, número sobrescrito]. O número de um grupo R vai em cima, porque embaixo ele diria
   quantos grupos há. */
export const symbolParts = symbol => (/^R\d$/.test(symbol) ? ['R', symbol[1]] : [symbol, '']);
const superscript = number => String(number).replace(/\d/g, digit => '⁰¹²³⁴⁵⁶⁷⁸⁹'[digit]);
/* O símbolo num texto corrido, com o número de massa, se indicado: R¹, ¹³C. */
export function symbolText(symbol, isotope = 0) {
  const [letters, number] = symbolParts(symbol);
  return (isotope ? superscript(isotope) : '') + letters + superscript(number);
}

// Os calcogênios e os halogênios que formam grupos orgânicos, do mais leve ao mais pesado, que é também a ordem
// de senioridade deles na nomenclatura (P-41, P-44.1.2).
export const CHALCOGENS = Object.freeze(['O', 'S', 'Se', 'Te']);
export const HALOGENS = Object.freeze(['F', 'Cl', 'Br', 'I']);

// Isótopos naturais e radionuclídeos de uso comum: número de massa e a diferença entre a massa e ele,
// em décimos de milésimo de unidade.
const ISOTOPES = `
H 1:78 2:141 3:160
He 3:160 4:26
Li 6:151 7:160
Be 7:169 9:122 10:135
B 10:129 11:93
C 11:114 12:0 13:34 14:32
N 13:57 14:31 15:1
O 15:31 16:-51 17:-9 18:-8
F 18:9 19:-16
Ne 20:-76 21:-62 22:-86
Na 22:-56 23:-102 24:-90
Mg 24:-150 25:-142 26:-174 28:-161
Al 26:-131 27:-185
Si 28:-231 29:-235 30:-262 32:-258
P 31:-262 32:-261 33:-283
S 32:-279 33:-285 34:-321 35:-310 36:-329
Cl 35:-311 36:-317 37:-341
Ar 36:-325 38:-373 40:-376
K 39:-363 40:-360 41:-382 42:-376
Ca 40:-374 42:-414 43:-412 44:-445 45:-438 46:-463 47:-455 48:-475
Sc 44:-406 45:-441 46:-448 47:-476
Ti 46:-474 47:-482 48:-521 49:-521 50:-552
V 48:-477 50:-528 51:-560
Cr 50:-540 51:-552 52:-595 53:-594 54:-611
Mn 52:-544 54:-596 55:-620
Fe 54:-604 55:-617 56:-651 57:-646 58:-667 59:-651
Co 55:-580 57:-637 58:-642 59:-668 60:-662
Ni 58:-647 60:-692 61:-689 62:-717 63:-703 64:-720
Cu 60:-626 61:-665 62:-674 63:-704 64:-702 65:-722 67:-723
Zn 64:-709 65:-708 66:-740 67:-729 68:-752 70:-747
Ga 66:-684 67:-718 68:-720 69:-744 71:-753
Ge 68:-719 70:-758 72:-779 73:-765 74:-788 76:-786
As 72:-732 74:-761 75:-784 76:-776
Se 73:-732 74:-775 75:-775 76:-808 77:-801 78:-827 79:-815 80:-835 82:-833
Br 75:-742 76:-755 77:-786 79:-817 81:-837 82:-832
Kr 78:-796 80:-836 81:-834 82:-865 83:-859 84:-885 85:-875 86:-894
Rb 82:-818 85:-882 86:-888 87:-908
Sr 82:-816 84:-866 85:-871 86:-907 87:-911 88:-944 89:-925 90:-923
Y 86:-851 88:-905 89:-942 90:-929
Zr 89:-911 90:-953 91:-944 92:-950 94:-937 96:-917
Nb 93:-936 95:-932
Mo 92:-932 94:-949 95:-942 96:-953 97:-940 98:-946 99:-923 100:-925
Tc 94:-903 99:-937
Ru 96:-924 98:-947 99:-941 100:-958 101:-944 102:-957 103:-937 104:-946 106:-927
Rh 103:-945 105:-943
Pd 102:-944 103:-939 104:-960 105:-949 106:-965 108:-961 110:-948
Ag 107:-949 109:-952 110:-939 111:-947
Cd 106:-935 108:-958 109:-950 110:-970 111:-958 112:-972 113:-956 114:-966 116:-952
In 111:-949 113:-959 115:-961
Sn 112:-952 113:-948 114:-972 115:-967 116:-983 117:-970 118:-984 119:-967 120:-978 122:-966 124:-947
Sb 121:-962 123:-958 124:-941 125:-947
Te 120:-959 121:-951 122:-970 123:-957 124:-972 125:-956 126:-967 128:-955 130:-938
I 120:-899 122:-924 123:-944 124:-938 125:-954 127:-955 129:-950 130:-933 131:-939 132:-920 133:-922 135:-900
Xe 124:-941 126:-957 127:-948 128:-965 129:-952 130:-965 131:-949 132:-958 133:-941 134:-946 135:-928 136:-928
Cs 131:-945 133:-945 134:-933 137:-929
Ba 130:-937 132:-949 133:-940 134:-955 135:-943 136:-954 137:-942 138:-948 140:-894
La 138:-929 139:-936 140:-905
Ce 136:-929 138:-940 140:-946 141:-917 142:-907 144:-863
Pr 141:-923 142:-900 143:-892
Nd 142:-923 143:-902 144:-899 145:-874 146:-869 148:-831 150:-791
Pm 147:-849 149:-817
Sm 144:-880 147:-851 148:-852 149:-828 150:-827 152:-803 153:-779 154:-778
Eu 151:-801 152:-782 153:-788 154:-770
Gd 152:-802 153:-782 154:-791 155:-774 156:-779 157:-760 158:-759 160:-729
Tb 159:-746 161:-724
Dy 156:-757 158:-756 160:-748 161:-731 162:-732 163:-713 164:-708 165:-683
Ho 165:-697 166:-677
Er 162:-712 164:-708 166:-697 167:-679 168:-676 169:-654 170:-645
Tm 169:-658 170:-642
Yb 168:-661 169:-648 170:-652 171:-637 172:-636 173:-618 174:-611 176:-574
Lu 175:-592 176:-573 177:-562
Hf 174:-600 176:-586 177:-568 178:-563 179:-542 180:-534
Ta 180:-525 181:-520 182:-498
W 180:-533 182:-518 183:-498 184:-491 186:-456 188:-415
Re 185:-470 186:-450 187:-442 188:-419
Os 184:-475 186:-462 187:-443 188:-442 189:-419 190:-416 191:-391 192:-385
Ir 191:-394 192:-374 193:-371
Pt 190:-401 192:-390 194:-373 195:-352 196:-350 198:-321
Au 197:-334 198:-318 199:-312
Hg 196:-342 197:-328 198:-332 199:-317 200:-317 201:-297 202:-294 203:-271 204:-265
Tl 201:-292 203:-277 204:-261 205:-256
Pb 204:-270 206:-255 207:-241 208:-233 210:-158 212:-81
Bi 209:-196 210:-159 212:-87 213:-56
Po 210:-171
At 211:-125
Rn 222:176
Fr 223:197
Ra 223:185 224:202 226:254
Ac 225:232 227:278
Th 227:277 228:287 229:318 230:331 232:381
Pa 231:359
U 233:396 234:410 235:439 236:456 238:508
Np 237:482
Pu 238:496 239:522 240:538 241:569 242:587 244:642
Am 241:568 243:614
Cm 244:628 248:723
Bk 249:750
Cf 252:816
Es 252:830
`;
const ISOTOPE_MASSES = new Map(
  ISOTOPES.trim()
    .split('\n')
    .flatMap(line => {
      const [symbol, ...items] = line.split(' ');
      return items.map(item => {
        const [number, excess] = item.split(':').map(Number);
        return [symbol + number, number + excess / 1e4];
      });
    })
);
/* A massa de um átomo: a do isótopo, se indicado (o número de massa, para um isótopo fora da tabela), ou
   a massa atômica do elemento. */
export const atomicMass = (symbol, isotope = 0) =>
  isotope ? (ISOTOPE_MASSES.get(symbol + isotope) ?? isotope) : EL[symbol].m;

/* O isótopo escrito como 37Cl, ³⁷Cl, Cl-37 ou cloro-37, em { symbol, isotope }, ou null. O número de massa vai do número de
   prótons a três vezes ele, o que inclui todos os isótopos conhecidos de uso comum e recusa enganos como 1C ou 130C. */
export function readIsotope(text) {
  const plain = text.normalize('NFKC').trim().toLowerCase(),
    match = plain.match(/^(\d+)\s*-?\s*(\p{L}+)$/u) ?? plain.match(/^(\p{L}+)\s*-?\s*(\d+)$/u);
  if (!match) return null;
  const [number, word] = /^\d/.test(match[1]) ? [match[1], match[2]] : [match[2], match[1]],
    isotope = Number(number),
    symbol =
      word === 'd' && isotope === 2
        ? 'H'
        : Object.keys(EL).find(key => EL[key].z && (key.toLowerCase() === word || EL[key].name === word));
  if (!symbol || isotope < EL[symbol].z || isotope > 3 * EL[symbol].z) return null;
  return { symbol, isotope };
}

/* O nome de um elemento no plural: "carbonos", "flúores", "níqueis", "manganeses". */
export const elementPlural = symbol =>
  isPlaceholder(symbol)
    ? symbol === '*'
      ? 'átomos quaisquer'
      : 'grupos ' + symbol
    : EL[symbol].name
        .replace(/[aeo]$/, '$&s')
        .replace(/or$/, 'ores')
        .replace(/el$/, 'eis')
        .replace(/ês$/, 'eses');
