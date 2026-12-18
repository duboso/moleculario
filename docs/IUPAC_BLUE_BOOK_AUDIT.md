# Nomenclatura IUPAC: cobertura do Blue Book e pendências

Referência: *Nomenclature of Organic Chemistry: IUPAC Recommendations and Preferred Names 2013* (Blue Book). Meta: cobrir o Blue Book inteiro, para que toda molécula desenhada receba o seu PIN. A organização do código está em `DEVELOPMENT.md` (seção "Nomenclatura IUPAC"); os critérios de cada regra estão comentados no código, com a regra P citada. Este arquivo diz o que está coberto, o que falta e o que ficou em dúvida; o histórico das mudanças está no `CHANGELOG.md`.

## Princípios

- Só regras gerais, com a regra P citada no código; nada de regra por molécula.
- Regra não implementada → nome recusado (`null`), nunca inventado. Todo nome gerado é relido e precisa reconstruir a mesma estrutura.
- Gerador e leitor compartilham a mesma descrição do nome e as mesmas tabelas (sufixos, prefixos, nomes retidos); uma classe nova entra pelos dois lados.
- Nomes em português, localizados a partir das formas do Blue Book; o leitor também aceita parte do inglês. A saída não é certificada como tradução oficial.
- Cada mudança é conferida contra o retrato da nomenclatura (`node scripts/nomenclature-snapshot.mjs [--full]`); o completo mede também o progresso, numa bancada fixa.

## O que está coberto

### Seleção e numeração

- **Grupo principal (P-41)** pela ordem de senioridade das classes suportadas; os demais grupos viram prefixos.
- **Hidreto parental (P-44, P-45):** critérios de P-44.1 a P-44.4 e P-45.2.1; candidatos empatados numerados e comparados pelos locantes (P-45.2.2, P-45.2.3) e pela ordem alfanumérica (P-45.5). Anéis que empatam até o fim são unidades idênticas (multiplicativa).
- **Numeração (P-31.1.4, P-14.4)** por listas de locantes comparadas em ordem; omissão de locantes (P-14.3.4); locantes com linha (P-14.3.5).
- **Tipo de nome (P-51):** substitutivo; multiplicativo quando preferido (P-51.3); classe funcional para ésteres, anidridos e haletos de acila; substituição esquelética acíclica com ≥ 4 heteroátomos isolados (P-51.4.1.1).

### Hidretos parentais

- **Cadeias** saturadas e insaturadas, termos numéricos gerados pela regra (P-14.2.1). **Mononucleares** (P-21.1): borano, silano, azano, fosfano, oxidano, sulfano, selano.
- **Monociclos** de carbono e benzeno; **heteromonociclos** de 3 a 10 átomos de C, O, S, N (P-22.2): nomes retidos (Tabelas 2.2 e 2.3), Hantzsch–Widman, hidrogênio indicado; acima de 10 átomos, nomes com "a".
- **Hidrogenação (P-31.2, P-14.7, P-58.2):** prefixos hidro, hidrogênio indicado e adicionado por uma regra única para fundidos e heteromonociclos (`3,4-di-hidro-2H-pirano`, `piridin-2(1H)-ona`, `5,6,7,8-tetra-hidronaftalen-2(4aH)-ona`).
- **Von Baeyer (P-23)** quando não há nome de fusão: pontes secundárias independentes e dependentes, heteroátomos por prefixos "a", insaturação com locante composto (`biciclo[4.2.0]oct-1(6)-eno`).
- **Espiro de monociclos (P-24.2):** mono e poliespiro, lineares e ramificados, com heteroátomos (`1,4-dioxaespiro[4.5]decan-8-ona`).
- **Espiro com componente policíclico (P-24.3 a P-24.6, `spiro-components.js`):**
  - componentes fundidos, monociclos (cicloalcano, heteromonociclo saturado ou mancude) e von Baeyer, unidos em cadeia;
  - diferentes em ordem alfanumérica: letras, depois locantes como conjunto e na ordem citada, e descritores von Baeyer na ordem citada (`espiro[ciclo-hexano-1,1′-indeno]`, `espiro[[3,1]benzoxazina-7,6′-[2,3]benzoxazina]`, `dispiro[fluoreno-9,1′-ciclo-hexano-4′,1′′-indeno]`, `trispiro[…]`);
  - idênticos: `1,1′-espirobi[indeno]`, `3,3′:6′,6′′-dispiroter[biciclo[3.1.0]hexano]`;
  - heteroátomos de componente von Baeyer ou de monociclo com mais de dez membros em prefixos "a" na frente do nome, depois dos átomos espiro na numeração (`3-tiaespiro[biciclo[2.2.2]octano-2,9′-fluoreno]`, `7′-azadispiro[…]`);
  - como modelo de fundido: hidrogênio indicado e prefixos hidro do conjunto mancude, vogal final elidida dentro do colchete (`espiro[ciclo-hexano-1,1′-inden]-4-ol`), locantes com até quatro linhas em prefixos, sufixos e estereodescritores;
  - os colchetes do nome não contam no aninhamento (P-16.5.4).
- **Locantes com linhas (P-14.3.5):** `4 < 4′ < 4′′ < 4a < 4′a < 4b`; a linha de um locante com letra vem depois do número (`4′a`).
- **Fundidos (P-25.1 a P-25.3):**
  - nomes retidos (Tabelas 2.7 e 2.8) com numeração fixa, e hidrocarbonetos sistemáticos (poliacenos, polifenos, polialenos, polifenilenos, polinaftilenos);
  - nomes de fusão de dois ou mais anéis, orto e peri, com componentes de ordem superior, idênticos e multiparente (`[1]benzofuro[2,3-b]piridina`, `nafto[2,1,8-def]quinolina`, `benzo[1,2-b:4,5-b′]difurano`);
  - numeração pela orientação (P-25.3.2.3.3) e por P-25.3.3, com átomos internos (`3a¹` no pireno);
  - anéis de 3 e 4 membros como componentes; [n]anulenos (`5H-benzo[7]anuleno`).
  - Os exemplos de P-25.3 dentro do escopo são lidos e gerados de volta iguais.
- **Fundidos com ponte (P-25.4)**, preferidos a von Baeyer também saturados (P-52.2.5.2):
  - pontes bivalentes independentes, como sequência de cadeias e anéis: acíclicas simples (`metano`, `prop[1]eno`, `epoxi`, `azano`), de monociclo (`[1,2]benzeno`, `[2,3]furano`, `[2,5]epipirano`), de fundido com nome próprio (`[1,8]naftaleno`, `[1,3]epindeno`, átomos de fusão `13a`) e compostas, também com anel (`(epoximetano)`, `(metano[1,2]benzenometano)`, `([3,2]furanometano)`);
  - pontes polivalentes de cadeia (`(meteno)`, `(azeno)`, `(epinitrilo)`, `(epimetanotri-il)`, `(epietanililideno)`, `(epietano[1,1,2]tri-il)`), compostas de pontes simples (`(metanooximeteno)`, `(azenoeteno)`, `(azenometeno)`) e de benzeno (`(epibenzeno[1,2,3,4]tetrail)`), o átomo com dupla para o fundido no sistema de duplas do conjunto, e pontes dependentes (citadas antes, numeradas depois);
  - escolha do fundido e das pontes por P-25.4.3.4.2 (a)–(j), P-25.4.3.3 e P-44.2.2.2.4, com as pontes lidas nas formas de Kekulé com o mínimo de duplas entre ponte e fundido; numeração das pontes por P-25.4.4 e P-25.4.5;
  - anel de ponte hidrogenado à parte (P-25.7.1.1);
  - exemplos: `9,10-di-hidro-9,10-etanoantraceno`, tripticeno `9,10-di-hidro-9,10-[1,2]benzenoantraceno`, `10,5-[2,3]furanobenzo[g]quinolina`.
  - Os exemplos de P-25.4 dentro do escopo são lidos e gerados de volta iguais.
- **Conjuntos de anéis idênticos (P-28):** de dois a seis componentes (benzeno, cicloalcanos, heteromonociclos, fundidos, von Baeyer e espiro), com locantes com linha ou compostos (`1¹,2¹:2⁴,3¹-terfenila`), hidrogênio indicado do conjunto na frente (P-28.2.3), prefixos "a" (P-28.4), ramificação (P-28.6), sufixos e grupos substituintes (`[2,2′-bipiridin]-5-il`, P-29.3); módulo `ring-assemblies.js`. Conjuntos hidrogenados (P-31.2.3.3.5): componentes do mesmo esqueleto, nomeados a partir do conjunto mancude com prefixos hidro e hidrogênio adicionado; junções, depois hidrogênio indicado, sufixos e hidro (`1,2′,3′,4-tetra-hidro-2,2′-binaftaleno`, `1²,1⁵,2²,2³-tetra-hidro-1¹,2¹:2⁴,3¹-terfenila`, `2,3-di-hidro[1,1′-bifenil]-4-ol`); benzeno com um só ciclo-hexano fica `ciclo-hexilbenzeno` (P-54.3).
- Todos os hidretos acima servem como parente (sufixos, prefixos, insaturação, estereodescritores) e como substituinte, inclusive `-ilideno` e por valência livre em heteroátomo de anel (`piperidin-1-il`).

### Grupos característicos

- **Sufixos** (tabela `IUPAC_SUFFIX_FORMS`, forma de fim de cadeia ou ligada, `-oico`/`-carboxílico`): ácidos carboxílicos, peroxicarboxílicos, sulfônicos, sulfínicos; ésteres, anidridos, haletos de acila; amidas, sulfonamidas e sulfinamidas primárias, hidrazidas, imidas; nitrilas, aldeídos, cetonas, álcoois, tióis, peroxóis, aminas.
- **Só prefixos:** éteres, peróxidos, sulfetos/sulfóxidos/sulfonas acíclicos, halogênios, nitro, e os grupos subordinados (`carboxi`, `alcoxicarbonil`, `carbamoil`, `ciano`, `sulfamoil`, acila, aciloxi, acilamino).
- **Aminas e amidas com vários N (P-62.2.4, P-66.1.1.3):** locantes N sobrescritos (`N¹,N¹-dimetiletano-1,2-diamina`).
- **Ésteres (P-65.6.3):** organilas como palavras, com locantes só quando necessários (`2-metilbutanodioato de 4-etila e 1-metila`); polióis (`diacetato de etano-1,2-di-ila`).
- **Nomes retidos:** ácidos fórmico, acético, oxálico, benzoico e derivados (P-65.1.1.1), `anilina`, `fenol`; lactonas, lactamas e imidas cíclicas como cetonas do heterociclo.
- **Íons (P-72, P-73):** sufixos aniônicos e catiônicos dos grupos característicos (`-oato`, `-carboxilato`, `-olato`, `-tiolato`, `-sulfonato`, `-amínio`, `-imínio`, `-amineto`), do esqueleto (`-io`, `-eto`) e de carbocátions (`-ílio`, contraído como o grupo substituinte em `propílio`). Ânion antes de cátion e cátion antes das classes neutras; ácido neutro ao lado de um ânion como prefixo `carboxi` (P-65.6.2.3.1).
- **Sais (P-72.2.2.3, P-77.3):** `ânion de cátion` com contraíons monoatômicos ou dois íons orgânicos, multiplicadores pelas cargas (`benzeno-1,2-bis(olato) de dissódio`, `bis(cloroacetato) de cálcio`), proporção mínima (`salts.js`).
- **N de anel ligado a carbonila** leva sufixo (`piperidina-1-carboxamida`) ou forma pseudocetona (`1-(piperidin-1-il)etan-1-ona`).

### Prefixos (`name-tree.js`)

- Alquila e insaturados (P-29.2, P-32.1), alcóxi e arilóxi (`fenoxi`), grupos de anel de todos os hidretos acima, amino substituído, acila, aciloxi, acilamino; citação com `di`/`bis` e marcas de agrupamento (P-16); ordem alfanumérica (P-14.5).

### Nomenclatura multiplicativa (P-15.3, P-51.3)

- Grupos centrais de tabela (`oxi`, `carbonil`, `metileno`…), cadeias, monociclos, heteromonociclos e fundidos, substituídos e compostos (`[oxibis(metileno)]`); unidades com prefixos em N e valências livres no N do sufixo (`N,N′-[oxidi(4,1-fenileno)]diacetamida`); estereodescritores das unidades e do grupo central.

### Estereoquímica

- CIP (P-92); R/S, r/s, E/Z no parente e nos prefixos (P-93.5), calculados na molécula inteira. Duplas em anéis com menos de 8 átomos não recebem E/Z.

### Grafia portuguesa

- Nome interno sem acentos; a grafia publicada dobra o s na junção (`metanossulfônico`, `dissódio`) e acentua (`carboxílico`, `aldeído`, `amínio`, `propílio`, `sódio`).
- Íons conforme a adaptação brasileira do Livro Vermelho (Toma et al., *Nomenclatura Básica de Química Inorgânica*, Blucher/USP 2014): cátion "-io", acentuado quando se liga direto ao radical (`azânio`, `etanamínio`; `piridin-1-io` depois de locante), carbocátion "-ílio", ânion "-eto" (`metaneto`, como `cloreto`, `acetileto`); sais "ânion de cátion".
- Hífen (Acordo Ortográfico, Base XVI) entre um multiplicador ou `ciclo` e o elemento que começa com h ou com a mesma vogal (`di-hidro`, `ciclo-hexano`, `tri-iodometano`); sem hífen entre vogais diferentes (`dieno`). As duas grafias são lidas.

## Limites técnicos

- Cadeias e anéis até 40 átomos; estruturas com mais de 40 átomos são recusadas; nome lido ≤ 2 000 caracteres; prefixos hidro até `icosa-hidro`.
- Verificação de equivalência: grafo ≤ 360 nós, busca ≤ 100 000 estados.
- Fundidos com ponte: no máximo 50 000 conjuntos de átomos de ponte examinados por sistema de anéis e 2 000 divisões de uma parte em pontes independente e dependentes; acima disso, o nome é recusado.
- Heteroátomos em anéis e na substituição esquelética: só O, S, N.
- Locantes com letra são guardados como números (4a = 4,05; a linha soma 0,5; o sobrescrito de átomo interno, 0,001 por ligação); o locante composto de uma ligação, 1(6), como 1 + 6/1000.

## Estado

Em 14/12/2026, na bancada fixa do retrato completo (20 000 estruturas, `tests/support/nomenclature-corpus.mjs`, refeita nesse dia com os exemplos do Blue Book): 13 556 nomeadas (67,8%). Exemplos do Blue Book: 1 394 de 2 437 (57%). Por capítulo: P-1 70%, P-2 73%, P-3 74%, P-4 65%, P-5 86%, P-6 46%, P-7 0,7%, P-9 76%, P-10 79%. Os subcapítulos com menos nomes: P-67 e P-68 (0%), P-7 (íons, radicais), P-21 (28%), P-28 (34%), P-66 (44%). Os isótopos (P-8) ficam de fora, porque o leitor de SMILES não os lê. Na parte gerada, as maiores lacunas: íons e sais (0%), outros heteroátomos (6%), nitroso, azido e isocianato (0%), hidrazidas (11%), conjuntos de anéis (44%), três grupos (52%). Depois do item 2 (espiro, 14/12): 13 552 nomeadas; os exemplos de P-24 que restam sem nome pedem λ, Si ou ramificação. Depois da etapa D3 (15/12, 0.10.12): 13 372 nomeadas (+143); conjuntos de anéis 83% (eram 43%), P-28 68% (eram 32%). Nos exemplos do Blue Book, saldo de −17: 17 ganharam nome e 11 mudaram, todos conforme o livro; 34 nomes que não eram o PIN passaram a ser recusados (29 fanos lineares, P-52.2.5.3; 5 conjuntos hidrogenados, P-31.2.3.3.5). Depois dos conjuntos hidrogenados (15/12, 0.10.13): 13 392 nomeadas (+20, nenhuma perdida); todos os exemplos de P-31.2.3.3.5 saem com o PIN. Depois da etapa E1 (15/12, também 0.10.13): 14 682 nomeadas (+1 290; 6 perdidas, cloretos de acila ao lado de ácido fosfônico, que não eram o PIN); íons 44% (eram 0%), P-7 23% (eram 0,7%). Depois da etapa E2a (cátions mononucleares e N-óxidos de aminas, 15/12, também 0.10.13): 14 799 nomeadas (+117; 2 perdidas, guanidínio e urônio, que tinham nome errado); íons 68%, P-7 26%. Depois de H1 (hidrazina, hidrazidas, 16/12, 0.10.14): 15 267 nomeadas (+468 desde E2a; nenhuma perdida). Depois do item 2 (prefixos de P-61, 16/12, 0.10.14): 16 617 nomeadas (83,1%; +1 350, nenhuma perdida); nitroso 92%, azido 89%, isocianato 91% (eram 0%), hidrazidas 88%, P-66 49%, P-68 15%. Depois de H2 (ácido fosfônico, silanos, fosfanos, boranos, 16/12, 0.10.14): 17 226 nomeadas (86,1%; +609, nenhuma perdida); ácido fosfônico 82% (era 10%), P-68 22%.

## Ordem de trabalho

Decidida em 11/12/2026: primeiro todas as pendências das fases já abertas, sem começar etapa nova enquanto houver alguma; depois as etapas novas.

1. Fundidos (C).
2. Espiro (D).
3. Estereoquímica (B).
4. Lacunas acíclicas (A), na ordem da lista.
5. Anéis só de heteroátomos e os demais itens de "Conjuntos e anéis" que não dependem de conjuntos gerais.
6. Organização do código.
7. Dúvidas em aberto.
8. Etapa D3: conjuntos de anéis gerais (P-28.3).
9. Etapa E: cargas, radicais e outros elementos.
10. Etapa F: leitura em inglês.
11. Etapas G a L.

Onde paramos (16/12/2026, publicado como 0.10.14): os itens 1 a 8, as etapas E1, E2a, E2b e E2c (íons, sais, zwitterions, acílio) estão feitos; da ordem por ganho abaixo, o item 1 (H1: hidrazina, hidrazidas, hidrazina com sufixo), o item 2 (prefixos de P-61) e a primeira parte do item 3 (H2: ácido fosfônico como parente funcional e multiplicativo, silano, fosfano e borano mononucleares, prefixos `silil`, `fosfanil`, `boranil`) também. Bancada: 17 226 de 20 000 (86,1%). Próximos passos: o resto do item 3 (listado nele), escolhendo primeiro pelo ganho na bancada (fósforo sem oxigênio e ésteres de P, Si e B em cadeia, Se), e depois o item 4. Antes, decidir a dúvida do prefixo de −B(OH)₂ (seção "Dúvidas em aberto").

Em 15/12/2026 a bancada tinha cerca de 5 200 estruturas sem nome. Por causa provável: fósforo ~730; Si, B, Se, Te, As e metais ~750; nitroso ~430, azido ~460, isocianato ~460 (prefixos de P-61, 0%); N–N acíclico ~460; estereodescritores ~340; íons ~330; sulfinamida e sulfonamida como prefixo ou no N de anel ~190; C=N fora de anel (iminas, amidinas) ~140; heteroátomo ligado a N ~120; imidas acíclicas ~100; tioácidos e tioamidas ~60; diversos ~600. Ordem combinada com o usuário, por ganho:

1. Terminar H1 (feitos em 16/12: hidrazida como prefixo, N′-acila, acil-hidrazido, hidrazina com sufixo): `hidrazina-1,2-diil` nos nomes multiplicativos, ácidos hidrazônicos e amidrazonas (P-65.1.3.1, P-66.4.2), `-ilideno` de cadeia com prefixos (`(fenil)metilideno`), N-amino em anel (`piperidin-1-amina`), duas unidades N–N.
2. Prefixos nitroso, azido e isocianato (P-61): feitos em 16/12, com isotiocianato e isociano. Faltam N-nitrosaminas (P-61.5.2), cianato e tiocianato, e a forma `-N⁻-N⁺≡N` do azido na comparação de grafos.
3. Etapa H: fosfanos, silanos, boranos e os outros parentes e prefixos de heteroátomos (P-21.2, P-29, P-68), o ácido fosfônico como parente (P-67). Feitos em 16/12 (H2): ácido fosfônico como parente funcional e em nomes multiplicativos (`ácido metilenobis(fosfônico)`), silano, fosfano e borano mononucleares como parentes e unidades multiplicativas, prefixos `silil`, `fosfanil`, `boranil`. Faltam: cadeias de Si, P e B (`dissilano`, `pentafosfano`) e anéis (`ciclododecassilano`), λ (`λ⁵-fosfanil`), silanol, silanamina, fosfanamina (P-68.2, P-68.3), ácidos fosfínico, fosfonoso, fosfinoso, borônico e borínico e seus ésteres (P-67.1, P-68.1), fosfitos, `di-hidroxiboranil`/`borono`, pseudocetonas (`1-sililetan-1-ona`), siloxanos e silazanos (P-21.2.3.1), substituição "a" em cadeias com Si/P/B (P-15.4.3.2.1), `fosfanotri-il` como grupo central, estereodescritor em parente mononuclear, e Se, Te, As, Ge.
4. Prefixos funcionais que faltam: sulfamoil e sulfinamoil, N–S e N–O em anel, iminas e amidinas, imidas acíclicas, substituição por S (tio).
5. Estereodescritores que faltam (E/Z de iminas e de anéis grandes), o resto da etapa E (cátion de anel como prefixo, prefixos aniônicos, N-óxidos restantes, urônio e guanidínio, λ nos íons, radicais) e os diversos.

### Situação por capítulo

"Parcial": há partes feitas e pendências listadas abaixo; "não iniciado": o capítulo ainda não foi lido nem auditado. O primeiro passo de cada etapa nova é ler o capítulo inteiro e listar aqui as suas regras.

- **P-1 Regras gerais** (P-10–P-16): parcial. Faltam operações subtrativas (`desidro`, `desoxi`, P-15.5; etapa E), aditivas (P-15.1), substituição esquelética além dos casos atuais (P-15.4), conjuntiva (P-15.6).
- **P-2 Hidretos parentais** (P-20–P-29): parcial. Faltam pontes polivalentes ramificadas e compostas com anel (C), poliespiro com componente policíclico e o resto de D, conjuntos gerais (D3), fanos e fulerenos (G), outros heteroátomos (H).
- **P-3 Grupos característicos e hidrogenação** (P-30–P-35): parcial; faltam os das classes pendentes (A, E).
- **P-4 Construção do nome** (P-41–P-46): parcial; faltam as classes não suportadas e a senioridade de ácidos de elementos (P-42, etapa H).
- **P-5 Escolha do PIN** (P-51–P-54): parcial; faltam os casos das classes pendentes.
- **P-6 Classes de compostos** (P-61–P-69): parcial. Faltam as lacunas de A, ácidos inorgânicos como parentes (P-67), elementos dos grupos 13 a 16 (P-68, etapa H), organometálicos (P-69, etapa I).
- **P-7 Radicais, íons e espécies relacionadas:** parcial (etapas E1 e E2a, 0.10.13; E2b, 0.10.14). Feitos: íons por sufixo (P-72.2.2.1 `-eto`, P-72.2.2.2 `-oato`/`-olato`/`-tiolato`/`-sulfonato`/`-amineto`/`-imineto`, P-73.1.1.2 `-io`, P-73.1.2 `-amínio`/`-imínio`, P-73.2.2.1 `-ílio`), senioridade entre íons (P-41) e sais com contraíons monoatômicos ou dois íons orgânicos (P-72.2.2.3, P-77.3); cátions mononucleares substituídos (P-73.1.1.1: `trimetilsulfânio`) e N-óxidos de aminas (P-62.5); zwitterions com o cátion como prefixo `-iumil` (P-74.1.3, P-73.6) ou como `-io` de anel no parente (P-74.1.1, P-74.1.2). Pendências na seção E abaixo.
- **P-8 Compostos isotopicamente modificados:** não iniciado (etapa J).
- **P-9 Configuração e conformação:** parcial. Faltam descritores auxiliares de P-92.5 (B), `rel`, `rac`, `cis`/`trans` relativos (P-93) e conformação (P-94; etapa K).
- **P-10 Produtos naturais:** não iniciado, salvo os aminoácidos (A); etapa L.

Etapas novas, depois da F: **G** fanos (P-26) e fulerenos (P-27); **H** elementos dos grupos 13 a 16, número de ligação não padrão (λ, P-14.1.3), ácidos inorgânicos como parentes (P-67, P-68); **I** organometálicos (P-69); **J** compostos isotopicamente modificados (P-8); **K** descritores relativos e conformação (P-9); **L** produtos naturais (P-10). Fora do Blue Book, e por isso fora da meta: coordenação (Red Book), polímeros, sais como nomes de mistura.

## Pendências

### A. Lacunas acíclicas

- Poliéster de um poliol com ânions diferentes (P-65.6.3.3.3.2, `methylene acetate formate`): recusado; falta a grafia portuguesa.
- Ésteres multiplicativos (P-65.6.3.3.4.1, `dimethyl ethane-1,2-diyl dibutanedioate`): hoje sai o nome com prefixo aciloxi.
- Sulfonamidas N-substituídas (`CS(=O)(=O)NC` → `null`), sulfinamida como prefixo, análogos Se/Te.
- Hidrazidas (P-66.3): feitas como sufixo, do mesmo jeito que as amidas, e como prefixo (`hidrazinacarbonil`, `hidrazinil`+`oxo`, acil-hidrazido), com acila no N′ (0.10.14). Faltam `hidrazinacarbonil` substituído, a acila no N, duas unidades N–N (`hidrazinacarbo-hidrazida`, P-66.3.5), o N′-ilideno (hidrazonas de hidrazidas), os N em anel e as tio-hidrazidas e hidrazono-hidrazidas (P-66.3.4, P-16.9). A leitura em inglês de heterociclos com sufixo (`piperidine-1-carboxamide`, `pyridine-2-carbohydrazide`) também está recusada, para todas as classes.
- Grupo principal num componente que não é o parente, como prefixo `carboxi` (`OC(=O)CCc1ccc(cc1)C(=O)O` → `null`).
- `ácido oxâmico` e prefixos `oxalo`/`oxamoil` (hoje `ácido amino(oxo)acético`); ácido fórmico com prefixos permitidos (`ácido nitrofórmico`); perácidos e tioácidos retidos.
- Aminoácidos (`glicina`, P-103), hoje `ácido aminoacético`.
- Imidas acíclicas com acila insaturada ou cíclica, ou N terciário.
- Peróxidos cíclicos e diaril, `peroxydibenzoic acid`, análogos mistos de calcogênios (P-63.3); peroxissulfônicos; carboperoxoicos de S/Se/Te.
- Sulfetos com estereo, vários centros de S, Se/Te; tiocetonas e calcogênio-análogos (`CC(=S)C` → `null`).
- Diazenos: feitos como parente e prefixo (`difenildiazeno`, `(Z)-difenildiazeno`, `fenildiazenil`, P-68.3.1.3). O nome tradicional `azobenzeno` ainda não é lido.
- Substituição esquelética acíclica além de heteroátomos isolados.
- Cetenos (P-64: `etenona`, `2-butil-hex-1-en-1-ona`, prefixo `oxoetenil`): recusados; antes eram tomados por aldeídos.
- P-14.3.4.4 em geral (locantes omitidos quando nenhum isômero resulta de mover os prefixos: `oxoetenil`, `clorodiazenil`): só os casos de P-14.3.4.2, .5 e .6 estão implementados. Locantes de sufixo implicados (`di(naftalen-2-il)etanodiona`; hoje `etano-1,2-diona`).
- P-14.3.4.5 e P-14.3.4.6 não se aplicam ainda a parentes com prefixos hidro ou hidrogênio adicionado, a sufixos com N substituível com prefixos de N, a unidades multiplicativas (`1,1′-metilenobis(pentafluorodissilano)`) nem a grupos substituintes de anel.

### B. Multiplicativa e estereoquímica

- Unidades nomeadas por classe funcional (ésteres).
- Descritores de pseudoassimetria em anéis (`1,4-dimetilciclo-hexano` cis/trans, decalina → `null`): falta calcular os descritores auxiliares de P-92.5 no dígrafo da raiz; o cálculo atual usa os descritores globais, circulares nesses casos. O descritor do PIN da decalina deve ser r/s (a confirmar).

### C. Sistemas fundidos (P-25)

- Pontes de fundido nomeado por fusão sistemática (`furo[3,2-b]piridino`), de fundido com átomos internos, ou ligadas por um átomo de fusão: recusadas.
- Pontes polivalentes de cadeia ramificada (o Blue Book não dá exemplo nem regra) e compostas com anel; pontes polivalentes de anéis além do benzeno (a grafia não é dada). `(fosfeno)` fica para a etapa H: o P de duas ligações de anel não recebe dupla na regra atual de hidrogenação.
- Fundidos com ponte com "a" de substituição esquelética (P-25.5.1.2: `2,3,9-trioxa-5,8-metanociclopenta[cd]azuleno`); heteroátomos de ponte fora de O, S, Se, N, P, Si, B.
- Senioridade dos componentes (P-44.2.2.2.3 (e)) entre sistemas fundidos empatados: hoje recusado.
- Poli-helicenos (P-25.1.2.6): o PIN é `hexa-heliceno`, com orientação e numeração próprias; hoje sai `benzo[c]nafto[1,2-g]fenantreno`. Falta a figura da numeração.
- Tetrafenileno: só aparece na lista de componentes de P-25.8.2, sem PIN nem numeração; sai von Baeyer.
- Anel de três membros peri-fundido (`ciclopropa[de]antraceno`, recusado); anéis de nove ou mais em sistemas de três ou mais anéis (`dibenzo[b,g][1,6]diazecina`, recusado); componentes com anéis maiores que dez. Dependem das formas permitidas para anéis de 3 a 8 membros e das formas distorcidas (P-25.3.2.3.1, P-25.3.2.3.2), que só aparecem em figuras.
- Componentes com heteroátomos além de N, O, S; nomes retidos da Tabela 2.8 com outros heteroátomos (fenarsazinina); substituição N→P/As (Tabela 2.9).

### D. Espiro

- Duplas num componente de nome saturado, citadas como terminação do nome inteiro (P-31.2.3.3.3: `4,5-dihydro-3H-spiro[[1]benzofuran-2,1′-cyclohexan]-2′-ene`): hoje recusado.
- Componentes fundidos com ponte.
- Poliespiro ramificado com componente policíclico (P-24.7: `trispiro[[1,3,5]tritiano-2,2′:4,2′′:6,2′′′-tris(biciclo[2.2.1]heptano)]`) e componentes já espirofundidos (P-24.7.4, chaves).
- Quatro ou mais componentes idênticos (só `espirobi` e `dispiroter` têm regra no texto).
- Átomos com número de ligação não padrão, inclusive no átomo espiro (P-24.8, `2λ⁴,2′-spirobi[[1,3,2]benzodioxathiole]`): estágio H. Hoje o anel com esse átomo fica sem nome; antes saíam nomes sem λ (`1-oxotiofeno`, `1,1-dioxo-1,2-tiazinano`).

### Conjuntos e anéis

- Conjuntos de anéis (D3), ainda faltando:
  - junções duplas (P-28.2.2: `1,1′-bi(ciclopentilideno)`) e as dionas de P-64.3.1;
  - conjuntos hidrogenados sem anel benzênico (P-31.2.3.3.5.1 (a): o conjunto saturado com terminações "eno", `1,1′-bi(ciclo-hexan)-1-eno`) e fundidos sem nenhuma dupla de anel (hidro sem locantes?), hoje recusados;
  - prefixos "a" de P, Si e outros elementos (etapa H);
  - conjuntos como unidade e grupo central multiplicativo (`multiplicative.js` ainda recusa);
  - mais de seis componentes (fanos, P-28.5, etapa G);
  - estruturas lineares de fano (P-52.2.5.3: sete nós ou mais, quatro anéis ou mais, dois terminais), hoje recusadas (`requiresLinearPhaneName` em `naming.js`), etapa G. Os ciclofanos de P-52.2.5.1 (1) ainda não são detectados.
- Conjuntos heterocíclicos com sufixo (`[2,2′-bipiridin]-4-ol` → `null`); `bi(cicloalcano)` com sufixo ou como substituinte.
- Anéis parcialmente hidrogenados como substituintes (`3,4-di-hidro-2H-piran-2-il`; `OCC1CCCC=C1` → `null`).
- Anéis só de heteroátomos (`N1NNNN1`, `pentazolidina`): lidos, mas a geração exige carbono no anel.

### E. Cargas, radicais, outros elementos

- Radicais (P-71): não iniciados. Prefixo `desidro`.
- Zwitterions (P-74): feitos (etapa E2b) os de P-74.1.3 com o cátion fora de anel como prefixo `-iumil` (P-73.6, método 1: o nome do cátion com "-io" trocado por "-iumil"): `(N,N-dimetilmetanaminiumil)acetato`, `2-azaniumil-3-(metilsulfanil)propanoato`, os ilídeos de P-74.2.1.1 (`2-(trimetilfosfaniumil)propan-2-eto`, `3-(dimetilsulfaniumil)pentan-3-eto`). Feitos também os com o centro catiônico no anel do parente (P-74.1.1, P-74.1.2: `4,6-difenil-1-metilpiridin-1-io-2-carboxilato`, `N,1,4-trifenil-1H-1,2,4-triazol-4-io-3-amineto`, `1,1-dimetilpiperidin-1-io-3-eto`). Faltam: os de cadeia (`1,2,2,2-tetrametil-hidrazin-2-io-1-eto`), os de sistemas fundidos e com λ, o cátion de anel como prefixo (`piridin-1-io-1-il`, `1-metilpiridin-1-io-4-il`, com numeração própria), o imínio como prefixo `-iumilideno` (`(propan-2-ilideno)oxidaniumil`, P-74.2.2.1), dois ânions unidos pelo cátion (nome multiplicativo), os dipolares de P-74.2.2 (diazo, azido, óxidos de nitrila) e os com boro (`-uido`).
- N-óxidos (P-62.5): os de aminas acíclicas estão feitos (etapa E2, 0.10.13). Faltam dois ou mais N-óxidos e N-óxido ao lado de outro íon (prefixo `oxo-λ⁵-azanil`), os de iminas e nitrilas (`N-metilpropan-2-imina N-óxido`, `acetonitrila óxido`) e os de nitrogênio de anel (`piridina 1-óxido`?): o PIN destes não foi encontrado no texto do Blue Book lido até agora, então continuam recusados.
- Prefixos iônicos (P-72.6, P-73.6): o catiônico `-iumil` está feito para cátions fora de anel num parente aniônico (zwitterions). Faltam os aniônicos (`carboxilato`, `oxido`, `sulfonato`, `-idil`) e os catiônicos num parente catiônico, que dependem da escolha do parente de P-72.7 e P-73.7 (`6-(dimetilsulfaniumil)-N,N,N-trimetil-hexan-1-amínio`, `3-(azaniumilmetil)pentano-1,5-bis(amínio)`).
- Escolha do parente catiônico (P-73.7): feitos os critérios (a) e (c) para amínios e cátions mononucleares fora de anel (`6-(dimetilsulfaniumil)-N,N,N-trimetilhexan-1-amínio`, `[6-(dimetilsulfaniumil)hexil]tri(metil)fosfânio`). Feito também o (d) para amídio e nitrílio com amínios (`3-(3-azaniumilciclopentil)propanamídio`). Faltam (b) ílio, cátions de anel com outros cátions (`2-(piperidin-1-io-3-il)propano-1,2-bis(amínio)`) e os multiplicativos (P-73.5.1.1: `(1,4-fenileno)bis(fosfânio)`). O exemplo `3-(azaniumylmethyl)pentane-1,5-bis(aminium)` depende de uma lacuna anterior: a amina neutra com três grupos que não cabem numa cadeia (`3-(aminometil)pentano-1,5-diamina`) também é recusada.
- Dúvida (P-45.2.3, amina com grupos no nitrogênio): para `CCOCC[N+](C)(C)CC[S+](C)C` o Blue Book (P-73.4) dá `2-ethoxy-N-{2-[(2-ethoxyethyl)(methyl)sulfaniumyl]ethyl}-N,N-dimethylethanaminium`; o app dá `N-(2-etoxietil)-2-[(2-etoxietil)(metil)sulfaniumil]-N,N-dimetiletan-1-amínio`, como já faz na amina neutra. Pela P-45.2.3 (locantes na ordem de citação; exemplo do próprio texto: ‘2,N,4’ é menor que ‘4,N,2’), ‘N,2,N,N’ é menor que ‘2,N,N,N’, então o nome do app segue a regra; o exemplo de P-73.4 ilustra outro ponto e parece não aplicá-la. Mantido; rever se aparecer outro exemplo.
- Leitura dos nomes tradicionais: feita para `amônio`, `fosfônio`, `oxônio`, `sulfônio` etc. (P-73.1.1.1, tabela 7.3) e `benzil` (P-29.6.2.3); relatado pelo usuário em 15/12/2026 com `brometo de benziltrifenilfosfônio`. Outros nomes tradicionais de grupos (`fenetil`, `tritil`, `isopropil`…) ainda não são lidos.
- Cátions mononucleares substituídos: feitos (etapa E2, 0.10.13: `trimetilsulfânio`, `trifenil(metil)fosfânio`). Faltam os cátions de cadeias heteroatômicas (`1,2,3-trimetiltrissulfan-2-io`, `pentametil-hidrazínio`), os com λ (`tetrafluoro(metil)-λ⁴-sulfânio`), o halônio (`acetil(metil)clorânio`) e os cátions com mais de um centro de tipos diferentes. Os parentes neutros mononucleares de P-68 (`trimetilfosfano`, `tetrametilsilano`) estão feitos (H2, 0.10.14).
- Amídio e nitrílio (P-73.1.2.1, tabela 7.4): feitos com as formas de cadeia, `carbox-` e retidas (`N,N,N-trimetilbenzamídio`, `N¹,N¹,N¹,N³,N³,N³-hexametilpropanobis(amídio)`, `benzonitrílio`, `butanobis(nitrílio)`); faltam o nitrílio com N-substituinte (`CC#[N+]C`), o amídio ou nitrílio com nitrila neutra (cyano), em zwitterions e como prefixo. Diazônio (P-73.2.2.3): feito (`benzenodiazônio`, `benzeno-1,4-bis(diazônio)`, `2,4-dioxopentano-3-diazônio`).
- Acílio (P-73.2.3.1): feito para carbono com um só grupo (`acetílio`, `ciclo-hexanocarbonílio`); faltam tioacila (`pentanotioílio`), `etenossulfinílio`, `dimetilfosfinoílio`, os policátions (`1,4-dioxobutano-1,4-bis(ílio)`) e P-73.2.3.2–4 (`acetamidílio`, `metoxílio`), cátions de amidinas, guanidinas, ureias e ácidos imídicos (`benzamidínio`, `guanidínio`, `urônio`, `(1-hidroxietilideno)di(metil)azânio`, P-73.1.2.2: hoje recusados), `-uido` (`trimetilboranuido`, P-72.3), cátions e ânions com λ, `-eto` com hidrogênio indicado ou adicionado (`piridin-1(2H)-eto`), carbânion de anel aromático sem hidrogênio (`benzeneto`), `-ilio` em heteroátomos (`2,5-dioxopirrolidin-1-ílio`), cargas ±2 num átomo (`propano-2,2-bis(ílio)`), ânions de ácidos imídicos (`1H-pirrol-2-carboximidato`; os ácidos imídicos neutros também faltam).
- Íons em sistemas fundidos com o átomo carregado no esqueleto (`quinolizin-5-io`, `indolizin-4-io`, P-25 com P-73.1.1.2): a percepção de fundidos não aceita átomo carregado. Hoje recusados, também quando o parente seria um sistema de von Baeyer insaturado.
- Ésteres multiplicativos (`3,3′-oxidibenzoato de dimetila`): nem gerados nem lidos.
- Ésteres de poliol (P-65.6.3.3.3.1) com estereodescritores ou com grupo polivalente que `namePolyvalentGroup` não nomeia (`hexano-1,2,3,4,5-pentaíla`): hoje saem pelo nome substitutivo com aciloxi (`acetato de 1,2,4,5-tetrakis(acetiloxi)hexan-3-ila`), que não é o PIN. Deveriam ser gerados como poliol, ou recusados.
- Sais: íons poliatômicos inorgânicos (`sulfato`, `hidrogenocarbonato`, amônio `NH4+`), mais de um tipo de cátion ou ânion (`propano-1,2,3-tricarboxilato de potássio e sódio`), o método "hidrogeno" para sais ácidos de oxoácidos inorgânicos (P-65.6.2.3.2), metais com mais de um estado de oxidação.
- Se, P, Si, B em anéis e cadeias (`CC[SeH]` → `null`), também nos prefixos "a" de von Baeyer e espiro.

### F. Leitura em inglês

- Nomes de anéis (`pyridine`, `naphthalene`, `1H-indole`, `2,2'-bipyridine`).
- Nomes de classe funcional (`acetyl chloride`, `acetic anhydride`); ésteres e sais já são lidos (`ethyl acetate`, `sodium acetate`). Nomes de íons em heterociclos em inglês (`1-methylpyridin-1-ium`) dependem dos nomes de anéis.

### Organização do código

- Leituras de classe funcional (ésteres, anidridos, haletos de acila, N-acilamidas) e substituição esquelética ainda usam expressões regulares próprias, fora de `substitutive-grammar.js`.
- Acila e acilamino ainda descritos pelo nome do ácido/amida de origem, não como árvore.
- Partes do código ainda leem `isCycle`/`parentPath` do parente; migrar para o modelo de hidreto parental à medida que novos tipos entrarem.

## Dúvidas em aberto

- **Fano linear só de cicloalcanos (P-14.6 contra P-52.2.5.1 (2)):** P-14.6 dá como PIN `1-[(cyclohexylmethoxy)methyl]-4-{[4-(cyclohexylmethyl)cyclohexyl]methyl}cyclohexane` (quatro anéis, nove nós), mas P-52.2.5.1 (2) não exige anel mancude nos fanos lineares, ao contrário dos ciclofanos. Mantida a regra escrita: o nome é recusado até a etapa G.
- **Conjunto de anéis contra outro sistema de anéis na escolha do parente (P-44.2.2.2):** o número de anéis e de átomos é comparado pelo conjunto inteiro (o terfenil, com 3 anéis, vence o naftaleno). P-44.2.2.2.7 pode ser lido como comparação por componente; nenhum exemplo do Blue Book na bancada decide. Mantido o total.
- **`(azenoepietheno)` (P-25.4.3.4.2 (h)):** o exemplo mantém "epi" na segunda ponte simples, contra P-25.4.2.3.1 ("unless cited first, the prefix 'epi' is omitted"), que os outros exemplos seguem (`epoxyethane[1,1,2]triyl`, `methanooxymetheno`). Adotada a regra: sai `(azenoeteno)`.
- **Numeração da primeira ponte simples de uma ponte polivalente composta:** P-25.4.2.3.2 manda numerar "na direção implicada pelo nome"; as seguintes, da ponta ligada à anterior (`epoxyethane[1,2,2]triyl`). Para a primeira, adotados os menores locantes de P-25.4.2.2.2, contando a valência que a liga à seguinte.

- **Nomes benzo como componente base (P-25.3.5):** implementado que um heterociclo com dois benzenos fundidos não forma nome benzo (`dibenzo[b,d]pirano`, exemplo do Blue Book) e que um benzeno que forma com outro anel um sistema de nome retido também não (`nafto[2,1-b]furano`). A regra geral do texto não foi lida por inteiro.
- **Hidrogênio indicado em exemplos peri do Blue Book** (`6H-quinolizino[3,4,5,6-ija]quinolina`, `2H,6H-quinolizino[3,4,5,6,7-defg]acridina`, `3a²H-benzo[3,4]pentaleno[2,1,6,5-jklm]fluoreno`): o app gera os mesmos nomes de fusão com o hidrogênio indicado de menores locantes que a estrutura admite (`1H-`, `2H,2a¹H-`, `1H-`). Parecem nomes herdados do CAS; mantida a regra geral (P-31.1.4.2.4).
- **Hidrogênio indicado num sufixo:** o Blue Book dá `1H-pirrol-2,5-diona` e `2-fenil-1H-isoindol-1,3(2H)-diona` (menores locantes), mas um resumo não confirmado dá `1,2-di-hidro-3H-indol-3-ona`. Implementado: menores locantes no parente; na valência livre de um prefixo (P-66.2.2, confirmado).
- **`6,6′,6′′,8,8′,8′′-hexaoxa-2,7′:2′,7′′-dispiroter[bicyclo[3.2.1]octane]` (P-24.4.3):** pela figura, numerar o terceiro componente pelo outro bicabeça dá o átomo espiro em 6′′, um conjunto de locantes espiro menor (P-24.4.2), e P-24.4.3 (b) manda manter a numeração do hidrocarboneto. Mantida a regra: sai `6,6′,7′′,8,8′,8′′-hexaoxa-2,7′:2′,6′′-dispiroter[…]`.
- **"spiro" depois de um prefixo "a":** o app escreve `1,4-dioxaespiro[4.5]decano` e lê também `dioxaspiro`. Confirmar com as recomendações em português.
- **`benzil` (P-29.6):** o app usa `fenilmetil`; confirmar qual é o PIN.
- **Prefixo de −B(OH)₂ (P-68.1):** `di-hidroxiboranil` (substitutivo, de `boranil`) ou `borono` (como `fosfono` para −P(=O)(OH)₂)? Não foi confirmado qual é o prefixo preferido. Enquanto isso, o hidroxi no boro é recusado num prefixo (`OC(=O)CCB(O)O` fica sem nome; antes desta decisão saía `ácido 3-(di-hidroxiboranil)propanoico`). Ver P-68.1 no texto do Blue Book e decidir. Indício a favor de `borono`: o exemplo `4-borono-2-nitrobenzoic acid` (P-68.1.5.2.3), marcado como PIN em `tests/fixtures/nomenclature-bluebook.tsv`. Falta confirmar no texto da regra, também para −B(OR)₂ e −BH(OH).
- **Elisão do "o" de `bi(cicloalcano)` antes de sufixo.**
- **Pontes bivalentes assimétricas** (`prop[1]eno`) entre dois locantes: o Blue Book só fixa a ordem para as simétricas e as compostas (P-25.4.3.2). Adotado: o primeiro locante é o da ponta em que a numeração própria da ponte começa, como nas compostas.
- **Exemplo `1H,15H-12,5-[2,3]epipiranoantra[2,3-f]isoindol` (P-25.7.1.3.3):** com a convenção de P-25.4.3.2.2 (locantes do fundido na ordem do nome da ponte), confirmada pelos outros exemplos, o O do pirano fica em 15, que não pode ter hidrogênio indicado. Adotada a convenção geral: sai `1H,14H-12,5-…`, e o nome impresso não é lido.
- **Critério (d) de P-25.4.3.4.2:** a posição dos menores locantes dos heteroátomos entre os critérios de P-44.2 segue a razão dada no exemplo `1,7-etano[4,1,2]benzoxadiazina`; a lista de P-44.2.2.2.3 foi lida só em resumo.

- **Anel com "epi" numa ponte composta:** o único exemplo do Blue Book é `[etano([2,5]epipirrolo)metano]` (P-25.4.2.3.2). Adotado o que ele mostra: o anel entre parênteses e a ponte inteira entre colchetes. Já os anéis sem "epi" ficam soltos (`(metano[1,2]benzenometano)`).
- **Senioridade entre dois anéis de uma ponte composta (P-25.4.2.3.1 (b)):** aplicados só mais anéis e depois mais átomos (P-44.2.1.2); o heteroátomo já decide antes, pelo critério (a).

- **Ordem de citação de `13,16-epoxy-1,4:5,8-diepoxy-9,10-[1,2]benzenoanthracene` (P-25.4.5.1):** o exemplo cita `diepoxy` antes de `[1,2]benzeno`, contra a ordem alfabética de P-25.4.3.1. Mantida a regra: sai `13,16-epoxi-9,10-[1,2]benzeno-1,4:5,8-diepoxiantraceno`.
- **Exemplo de ponte dependente `4,5,12-epimethanetriyl-2,9,7-epipropane[1,2,3]triylanthracene` (P-25.4.1.9):** a mesma estrutura também se descreve com uma ponte polivalente a menos, `6,12-metano-1,8,10,3-(epipropano[1,1,2,3]tetrail)antraceno`, que o critério (e) de P-25.4.3.4.2 prefere. Esse é o nome dado. O exemplo do Blue Book também não põe as pontes polivalentes entre parênteses, como pede P-25.4.2.2.1; o app usa parênteses.
- **Locantes de valência omitidos em pontes polivalentes:** o Blue Book omite em `epiethanylylidene` e cita em `epiethane[1,1,2]triyl` e `epipropane[1,2,3]triyl`. Adotado: omitidos com um átomo, ou com dois átomos e uma valência em cada.
- **Multiplicador de pontes polivalentes iguais:** adotado `bis(…)`, como para as compostas, porque o nome vem entre parênteses (P-25.4.3.1).

## Referências

- [P-1 a P-3: regras gerais, hidretos parentais](https://iupac.qmul.ac.uk/BlueBook/P1.html) (trocar `P1` por `P2`, `P3`).
- [P-4: construção de nomes (P-41, P-44, P-45)](https://iupac.qmul.ac.uk/BlueBook/P4.html)
- [P-5: seleção do tipo de nome (P-51)](https://iupac.qmul.ac.uk/BlueBook/P5.html)
- [P-6: classes funcionais (P-63 a P-65)](https://iupac.qmul.ac.uk/BlueBook/P6.html) e [P-66 a P-68](https://iupac.qmul.ac.uk/BlueBook/P6a.html)
- [P-7: radicais, íons e espécies relacionadas](https://iupac.qmul.ac.uk/BlueBook/P7.html)
- [P-9: estereoquímica](https://iupac.qmul.ac.uk/BlueBook/P9.html)
