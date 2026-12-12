# Guia de desenvolvimento

O projeto mantém duas formas do app:

- O código-fonte fica em `src/`, dividido por assunto para facilitar a leitura e a manutenção.
- O `index.html` na raiz é o arquivo pronto para distribuição e publicação. O navegador carrega esse arquivo sozinho; não precisa de Node.js nem de um servidor de módulos.

## Onde encontrar cada parte

| Caminho | O que contém |
| --- | --- |
| `src/app.js` | Interface, eventos e coordenação entre as partes do app |
| `src/ui/` | Partes da interface separadas do app: cores dos elementos (`colors.js`) e desenho do visualizador 3D (`viewer3d-render.js`) |
| `src/modules/library.js` | Biblioteca interna de moléculas (nomes, SMILES e nomes IUPAC), usada pela busca e pelo retrato da nomenclatura |
| `src/modules/formula.js` | Fórmula molecular, massa e carga |
| `src/modules/worker-client.js` | Cliente de um worker de pedido e resposta (usado pela nomenclatura) |
| `src/modules/graph.js` | Operações do grafo molecular e validação |
| `src/modules/chemistry.js` | Regras de valência e cargas |
| `src/modules/nomenclature.js` | Ponto de entrada da nomenclatura IUPAC (leitura e geração de nomes) |
| `src/modules/nomenclature/` | Implementação da nomenclatura, em camadas (ver abaixo) |
| `src/modules/geometry.js` | Ponto de entrada da geometria: reexporta `layout2D` e `build3D` |
| `src/modules/layout2d/` | Layout 2D a partir do grafo (ver abaixo) |
| `src/modules/geometry3d/` | Estrutura 3D por otimização com restrições (ver Geometria 3D) |
| `src/modules/math3d.js`, `vibrations.js` | Vetores e matrizes de rotação 3D; vibrações |
| `src/modules/bond-stereo.js` | Marcas / e \\ do SMILES em torno de uma ligação dupla (usadas pelo layout 2D e pela geometria 3D) |
| `src/modules/potential.js`, `smiles.js`, `constants.js` | Potencial eletrostático, SMILES e valores comuns (elementos: massa, eletronegatividade, raios, cor, valências) |
| `src/workers/` | Código dos workers de cálculo, potencial, GIF e nomenclatura |
| `src/index.template.html` | HTML e estilos usados como base para gerar a página |
| `scripts/build.mjs`, `scripts/page.mjs` | Junta a aplicação e os workers no HTML, insere a versão de `package.json` e recalcula o hash CSP (`page.mjs` monta a página; `build.mjs` grava o `index.html`) |
| `scripts/ui-check.mjs` | Conferência da interface num Chromium sem janela (ver abaixo) |
| `tests/` | Verificações das rotinas extraídas e do HTML gerado |
| `index.html` | Arquivo final que o GitHub Pages publica |

Edite os arquivos de `src/` e `scripts/`, não o JavaScript embutido em `index.html`. O HTML da raiz é recriado durante o build.

## Layout 2D

`layout2D` (`src/modules/layout2d/index.js`) desenha cada componente conexo por construção e é determinístico. Cada sistema de anéis é desenhado antes, isoladamente, como um molde; a construção parte do maior sistema (ou da cadeia principal), cresce por camadas e encaixa cada sistema alcançado como peça rígida. Todas as escolhas usam o mesmo modelo de energia. Os módulos de `src/modules/layout2d/`:

| Módulo | Papel |
| --- | --- |
| `index.js` | Etapas do layout: análise, desenho de cada componente, arranjo e orientação |
| `molecule.js` | Análise do grafo, feita uma vez: vizinhos, distâncias topológicas, componentes, ciclos, ligações duplas com E/Z |
| `component.js` | Desenho de um componente: estado compartilhado (`drawing`), montagem a partir dos moldes e escolha da melhor variante |
| `ringsystems.js` | Sistemas de anéis: identificação, candidatos a molde (construção de fusões e face externa) e encaixe |
| `rings.js` | Um anel: polígono regular ou arcos entre átomos já posicionados |
| `branches.js` | Átomos fora de anel: opções de posição de todos os vizinhos livres de um átomo, juntos |
| `backbone.js` | Cadeias: a principal de moléculas sem anéis, em zigue-zague, e a decomposição das partes acíclicas em cadeias |
| `energy.js` | Modelo de energia: termos, avaliação (completa ou só dos átomos novos) e gradiente |
| `placement.js` | Escolha da posição de menor energia entre as opções da construção |
| `relaxation.js` | Refinamento pelo gradiente e posições provisórias de substituintes |
| `packing.js` | Arranjo de vários componentes em linhas |
| `orientation.js` | Rotação e espelhamento finais |
| `plane.js` | Geometria plana (pontos, ângulos, polígonos) |
| `parameters.js` | Todos os pesos e limites, com o motivo de cada um |

Convenções:

- Orientação (`orientation.js`), feita para cada componente antes do arranjo: as candidatas são as rotações que alinham as ligações à rede hexagonal (30° + k·60°), com e sem espelhamento. A rede é definida pelos ângulos entre ligações; sem ângulos (etano, alcinos, CO2) ou sem rede, a cadeia principal (ou o eixo de inércia) fica na horizontal. Entre as candidatas, critérios em ordem, cada um só desempatando o anterior:
  1. cadeia principal de uma molécula sem anéis o mais horizontal possível, medida pela sua linha média (a reta pelos pontos médios das ligações), que não inclina o zigue-zague quando o número de ligações é ímpar;
  2. desenho mais largo (diferenças de largura abaixo de 1% empatam);
  3. grupo carbonílico de referência (ácido > éster > amida > cetona; entre iguais, o mais central) à direita do seu vizinho, e
  4. com o oxigênio acima do carbono;
  5. heteroátomo de maior prioridade à direita do centro, e
  6. acima do centro.
- Os ramos crescem por camadas: os átomos mais próximos do que foi desenhado primeiro são expandidos antes, para que cada substituinte ocupe o seu lugar antes de os ramos distantes chegarem perto.
- Ao expandir um átomo, todos os seus vizinhos livres são colocados juntos. Cada opção distribui os vizinhos (e as posições vazias de um centro com menos de três ligações, que fica em 120°) pelos setores livres, igualmente espaçados dentro de cada setor, em todas as atribuições; vizinhos terminais iguais (as metilas de uma terc-butila) não são permutados. A energia escolhe, sem regras particulares para carbonilas ou ramos da cadeia principal.
- As partes acíclicas são decompostas em cadeias: cada árvore de átomos fora de anel dá uma cadeia principal (o seu caminho mais longo, com os átomos de anel vizinhos como pontas), e cada ramo, outra. Toda cadeia segue o zigue-zague, haja anel ou não. Uma ponta escolhida entre átomos terminais intercambiáveis não define direção: por isso uma terc-butila ou um CF3 terminal ficam em cruz (setores iguais).
- Um sistema de anéis é o conjunto de átomos ligados por ligações cíclicas (fusões orto e peri, espiro e pontes). Seu molde é o melhor entre candidatos gerados por duas regras, cada um refinado com os substituintes em posições provisórias (que só ocupam espaço, para que sobre lugar para eles):
  - construção de fusões: a partir de cada anel inicial (os mais fundidos primeiro), o anel seguinte é sempre o que tem mais átomos já desenhados, como polígono regular ou como arcos entre esses átomos;
  - face externa, em sistemas com pontes (dois anéis com três ou mais átomos em comum, ou mais anéis que o número ciclomático) e em qualquer sistema em que a construção de fusões não evitou erros de leitura (gaiolas como o cubano e o prismano): um ciclo que deixa todo o resto do lado de dentro sem que as partes internas se entrelacem é desenhado como polígono regular, e o interior pela projeção baricêntrica (Tutte), que num grafo planar não cruza ligações. Assim o cubano sai como um quadrado dentro de outro.
- Erros de leitura antes da energia: na escolha do molde, na aceitação do refinamento e entre as variantes de construção, vence o desenho com menos erros de leitura (cruzamentos, substituintes dentro de anel, lado errado de uma ligação dupla E/Z); só com o mesmo número decide a energia. Ligações esticadas são preferíveis a um cruzamento. Quando todo desenho tem algum erro (na morfina, ou a ponte cruza o anel ou o N-metila fica dentro de um anel), decide a energia, e sai o desenho clássico.
- As posições provisórias dos substituintes evitam o interior dos anéis: ficam no maior setor livre que não seja o interior de um anel, como o substituinte definitivo.
- Quando um ramo chega a um sistema de anéis, a posição do átomo de encaixe e a do molde (com ou sem espelhamento) são escolhidas juntas. No fim, o desenho inteiro é refinado.

### Modelo de energia

Um único conjunto de termos (`energy.js`, pesos em `parameters.js`) é usado em três momentos: na escolha da posição de cada átomo (só os termos que envolvem os átomos novos, o que dá exatamente a diferença de energia), na comparação entre desenhos alternativos (todos os termos) e no refinamento (o gradiente dos termos contínuos).

- Termos contínuos: comprimento de ligação; ângulo interno de anel (polígono regular; em macrociclos, só uma corda 1-3); 120° (180° em átomo linear) num átomo de cadeia com dois vizinhos; setores entre ligações consecutivas iguais entre si, exceto o interior de um anel, que é um setor convexo (assim um substituinte fica na bissetriz), e nenhum setor abaixo de 60°; num carbono quaternário no meio de uma cadeia, cadeia a 120° e ramos opostos e simétricos; folga entre átomos não ligados; átomo encostado numa ligação.
- Termos discretos, só na avaliação: cruzamento de ligações, substituinte dentro de um anel, substituinte do lado errado de uma ligação dupla E/Z, cadeia fora do zigue-zague (em quatro átomos consecutivos de uma cadeia, o primeiro e o último do mesmo lado da ligação central). O zigue-zague é só uma preferência de estilo, com o menor peso.
- Os ângulos usam a penalidade 2w(1 − cos δ), igual a wδ² para desvios pequenos e limitada: um ângulo muito errado não pode custar mais que um cruzamento.
- Os pesos seguem uma ordem de gravidade, verificada em `tests/layout2d-energy.test.mjs`: átomos sobrepostos > cruzamento > ligação muito esticada > ângulo torto. Ligações são mais rígidas que ângulos de anel, e ângulos de anel mais que os setores dos substituintes: os anéis mantêm a forma e os substituintes se adaptam.
- O refinamento só é aceito se a energia total, com os termos discretos, cair.

### Retrato do layout 2D

`tests/fixtures/geometry-snapshot.json` guarda, para cada molécula de `tests/fixtures/geometry-corpus.txt` (uma por linha, `nome<TAB>SMILES`), as coordenadas do layout 2D e métricas de qualidade do desenho: cruzamentos, substituintes dentro de anel, desvios dos ângulos de anel e de cadeia, erro de comprimento de ligação, menor distância entre átomos não ligados e desvio da rede hexagonal. O teste `tests/geometry-snapshot.test.mjs` acusa qualquer molécula cujo desenho mudou. Reorganizações do código não devem mudar nenhum desenho; numa mudança intencional, confira as melhoras e pioras de cada molécula antes de gravar:

```sh
node scripts/geometry-snapshot.mjs            # lista as moléculas alteradas, com melhoras e pioras, e os totais
node scripts/geometry-snapshot.mjs --summary  # só os totais do corpus, antes e agora
node scripts/geometry-snapshot.mjs --update   # grava o comportamento atual
```

## Geometria 3D

`build3D` (`src/modules/geometry3d/build3d.js`) parte do desenho 2D, com profundidade aleatória (ou de uma geometria anterior com as mesmas ligações, usada como semente), e satisfaz vínculos de distância por projeções sucessivas. Os módulos de `src/modules/geometry3d/`:

| Arquivo | Papel |
| --- | --- |
| `build3d.js` | Etapas da construção e montagem do problema |
| `structure.js` | Estrutura de partida: hibridização, hidrogênios implícitos como átomos e coordenadas iniciais |
| `topology.js` | Anéis planos, pontes (ligações que separam a molécula), cadeias lineares e distâncias topológicas |
| `constraints.js` | Vínculos de distância: ligações, ângulos ideais, anéis planos, E/Z, cumulenos, conjugação, repulsão |
| `rotors.js` | Rotação rígida em torno de ligações simples que separam a molécula |
| `projections.js` | Eixos lineares, planos de anéis, coplanaridade de centros sp² e volume dos centros quirais |
| `relaxation.js` | Laço do otimizador e critérios de parada |
| `frame.js` | Alinhamento final ao referencial do desenho 2D |
| `parameters.js` | Todos os pesos, ângulos ideais e limites, com o motivo de cada um |

- A ordem em que os vínculos são definidos importa: quando dois valem para o mesmo par de átomos, fica o último, e alguns (E/Z, conjugação, cumulenos) só são definidos se o par ainda estiver livre.
- Os ângulos ideais vêm de uma tabela (`BOND_ANGLES` em `parameters.js`): anéis de 3, 4 e 5 átomos, hibridização e pares isolados de N, O, S e P.
- Modo rápido: número fixo de iterações, proporcional ao inverso do número de átomos.
- Relaxação: termina quando a energia de convergência (resíduos dos vínculos) passa um número fixo de iterações sem cair, de modo que o resultado não depende da velocidade da máquina. O teto de 10 s só impede que o app fique ocupado por muito tempo; quase nunca é alcançado. As prévias mostradas durante a relaxação não alteram o cálculo.

### Retrato da geometria 3D

`tests/fixtures/geometry3d-snapshot.json` guarda, para cada molécula do corpus do layout, o desenho 2D de entrada (gravado, para que mudanças no layout 2D não alterem este retrato), as coordenadas 3D do modo rápido e, para uma amostra, as da relaxação, com métricas: centros quirais invertidos, erro de comprimento de ligação, menor contato e planaridade dos anéis aromáticos. O retrato não passa as cunhas que o editor calcula, então as inversões de centros quirais que ele conta podem não ocorrer no app.

```sh
node scripts/geometry3d-snapshot.mjs            # lista os resultados alterados
node scripts/geometry3d-snapshot.mjs --update   # grava o comportamento atual (mantém o desenho 2D de entrada)
```

## Nomenclatura IUPAC

A nomenclatura segue o Blue Book da IUPAC (recomendações de 2013), sempre por regras gerais. Quando uma estrutura exige uma regra ainda não implementada, o nome é recusado (`null`), nunca inventado. Todo nome gerado só é aceito se, lido de volta, reconstruir a mesma estrutura.

| Arquivo em `src/modules/nomenclature/` | Papel |
| --- | --- |
| `naming.js` | Entradas: escolhe a operação de nomenclatura e confere o nome pela releitura |
| `perception.js` | Vista da molécula e percepção dos grupos característicos |
| `principal-group.js` | Grupo característico principal (P-41) e sua forma de sufixo |
| `parent-hydride.js` | Escolha do hidreto parental: componente, anel, conjunto de anéis ou cadeia (P-44); modelo do hidreto (cadeia, monociclo, benzeno, conjunto de dois anéis): posições, locantes (com linha, P-14.3.5), ligações e numerações que ele admite |
| `ring-perception.js` | Percepção de anéis: ligações de anel, sistemas de anéis, posto, átomos espiro, anel mancude/benzeno |
| `numbering.js` | Regras de numeração (P-31) |
| `substituents.js` | Prefixos substituintes descritos a partir da estrutura |
| `name-tree.js` | Prefixos como árvore (alquila, anel, alcóxi, amino, acila…), sua grafia e as regras de citação (P-16, P-14.5) |
| `substitutive.js` | Nomenclatura substitutiva: encadeia as etapas e monta a descrição do nome |
| `render.js` | Escreve o nome a partir da descrição |
| `substitutive-grammar.js` | Gramática do hidreto parental e do sufixo: radical, insaturação, vogal de ligação, sufixo e locantes implícitos |
| `parser.js`, `graph-builder.js` | Leitura de nomes (um leitor por operação de nomenclatura) e construção da estrutura a partir da descrição |
| `suffixes.js` | Tabela única dos sufixos (`IUPAC_SUFFIX_FORMS`): classe P-41, forma de citação, grafia, estrutura e propriedades de cada um |
| `lexicon.js`, `prefixes.js` | Raízes, prefixos, nomes retidos e a gramática dos prefixos |
| `esters.js` | Ésteres de polióis com ácidos iguais (P-65.6.3.3.3.1); os demais ésteres são o ácido como grupo principal, com as organilas no sufixo (`esterOrganyls`) |
| `functional-class.js`, `replacement.js` | Anidridos, haletos de acila e imidas; nomenclatura de substituição |
| `ring-system-hydrides.js` | Sistemas nomeados por descritor numérico, von Baeyer e espiro, como hidretos parentais e substituintes: prefixos "a" de heteroátomos (P-23.3, P-24.2.4), escolha entre as numerações do descritor, leitura dos nomes; um sistema é `{size, stem, replacement, elements, bonds, numberings}` |
| `von-baeyer.js` | Esqueletos de von Baeyer (P-23): anel e ponte principais, pontes secundárias, numeração e descritor (`biciclo[2.2.1]`, `triciclo[3.3.1.1^3,7]`), e o esqueleto a partir do descritor |
| `spiro.js` | Esqueletos espiro de monociclos (P-24.2): percurso de numeração a partir de um anel terminal, descritor (`espiro[4.5]`, `dispiro[4.1.4^7.2^5]`) e o esqueleto a partir do descritor |
| `heteromonocycles.js` | Heteromonociclos (P-22.2): nomes retidos e de Hantzsch–Widman, saturados e mancude, hidrogênio indicado e numeração; usado pelo hidreto parental, pelos prefixos e pelo leitor |
| `locants.js` | Comparação de listas de locantes e de chaves de numeração (módulo folha, sem importações) |
| `mononuclear.js` | Hidretos parentais mononucleares (P-21.1): azano, oxidano, sulfano… |
| `fused-rings.js` | Sistemas fundidos (P-25): moldes com numeração fixa (periferia e ligações de fusão) dos nomes retidos e, feitos quando pedidos, dos hidrocarbonetos de `hydrocarbon-series.js`; reconhecimento por isomorfismo com o sistema de anéis (as numerações admitidas são as simetrias do molde), hidrogênio indicado, prefixos hidro e hidrogênio adicionado; leitura dos nomes |
| `hydrocarbon-series.js` | Hidrocarbonetos fundidos construídos como grafos: os de nome sistemático (P-25.1.2: poliacenos, polifenos, polialenos, polifenilenos, polinaftilenos) e os retidos de numeração geral (piceno; pireno, fenaleno, perileno e coroneno numa rede de hexágonos); a numeração vem de `fusion-numbering.js` |
| `fusion-names.js` | Nomes de fusão sistemáticos (P-25.2.2.4, P-25.3) dos sistemas bicíclicos orto-fundidos sem nome retido: nomes benzo (1-benzofurano), de dois componentes com descritor (tieno[2,3-b]piridina) e de dois monociclos de carbono com base [n]anuleno (5H-benzo[7]anuleno); prefixos `ciclo…a`; a numeração do sistema (P-25.3.3) e a leitura desses nomes, que dão um molde a `fused-rings.js` |
| `fusion-numbering.js` | Numeração de sistemas orto-fundidos e orto e peri-fundidos (átomos internos de carbono com locante sobrescrito, P-25.3.3.3; heteroátomos internos numerados depois da periferia, P-25.3.3.2) pela orientação no plano (P-25.3.2.3, P-25.3.3): anéis numa rede de hexágonos (os de outro tamanho distorcidos), escolha das orientações (fila horizontal, quadrantes) e numeração da periferia no sentido horário; os critérios de P-25.3.3.1.2 escolhem entre elas |
| `polycyclic-fusion.js` | Nomes de fusão de três ou mais anéis: componente base (P-25.3.2.4) entre monociclos, nomes próprios e nomes benzo; os demais anéis como árvores de componentes anexados (`attachments`, P-25.3.4.2.2), de primeira ordem e de ordem superior, com locantes com linha (pirido[1″,2″:1′,2′]imidazo[4′,5′:5,6]pirazino[2,3-b]fenazina), cada um fundido ao seguinte por um caminho de ligações: uma na fusão orto, duas ou mais na peri (nafto[2,1,8-def]quinolina, benzo[pqr]tetrafeno); local da base e componentes escolhidos por P-25.3.4.2.1–2 (`locationKey`, `attachments`); componentes idênticos multiplicados (ditieno[…;…], bis(…), P-25.3.6); nomes de multiparente, orto ou peri (benzo[1,2-b:4,5-b′]difurano, antra[2,1,9-def:6,5,10-d′e′f′]di-isoquinolina); leitura, que monta os componentes da base para fora |
| `ring-matching.js` | Ligações duplas como emparelhamentos dos átomos de um sistema de anéis: emparelhamento máximo (sistema mancude), perfeito (uma forma de Kekulé) e ligações alternadas (módulo folha) |
| `multiplicative.js` | Nomenclatura multiplicativa (P-15.3, P-51.3): unidades idênticas, grupo central simples (cadeia, anel, fundido, von Baeyer), substituído ou composto, estereodescritores (unidades com linha, grupo central), locantes N; gerador e leitor |
| `cip.js` | Descritores estereoquímicos CIP |
| `verification.js` | Contabilidade de átomos e ligações e equivalência de grafos |
| `errors.js` | `NomenclatureError`, a recusa de um nome ou de uma estrutura |

No app, a nomenclatura roda num worker próprio (`src/workers/naming-worker.js`), tanto para dar nome à estrutura desenhada quanto para ler um nome digitado na busca; assim, um nome demorado não trava o editor nem interrompe o cálculo 3D. Só um pedido de nome fica em andamento por vez: se a estrutura mudar enquanto ele roda, o nome da estrutura atual é pedido em seguida, e um pedido já sem utilidade que passe de 400 ms é abandonado (o worker é recriado). O aviso "calculando o nome IUPAC…" só aparece se a espera passar de 200 ms.

O gerador e o leitor compartilham a mesma descrição de um nome substitutivo (hidreto parental, sufixo, prefixos e estereodescritores): `renderSubstitutiveName` a escreve e `buildSubstitutiveStructure` reconstrói a estrutura a partir dela. Os dados de sufixos, nomes retidos e prefixos ficam em tabelas únicas, usadas pelos dois lados.

Os grupos presos ao sufixo têm locante próprio na descrição: prefixos no N de aminas, amidas e hidrazidas (`nitrogenPrefixes`, com `N`, `N′`, `N1`, `N′3`, escritos como N¹) e organilas de ésteres (`esterOrganyls`, no locante do grupo ácido). O leitor os prende ao átomo do grupo do sufixo naquele locante (`completeNamedStructure`). Quando a P-44 deixa candidatos a pai empatados, todos são numerados e descritos, e a escolha segue a P-45 (`describeSubstitutiveStructure`).

Os prefixos da descrição são árvores (`name-tree.js`): um prefixo é descrito pelo que o compõe (uma alquila pelo comprimento, pelo locante da valência livre e pelos próprios prefixos; um alcóxi pela sua alquila; um amino pelos substituintes do N), e a grafia sai de um único lugar, com as regras de parênteses e multiplicadores. As mesmas árvores servem aos dois sentidos: o gerador as constrói a partir da estrutura (`substituents.js`), o leitor as lê do nome (`readPrefixTree`, em `prefixes.js`) e o montador as transforma em átomos (`addPrefix`, em `graph-builder.js`), por tipo de nó. A estrutura dos prefixos simples fica numa tabela (`IUPAC_SIMPLE_PREFIX_STRUCTURES`), no mesmo formato da tabela de sufixos.

Um sistema fundido é um tipo de hidreto parental com numeração fixa (`fused-rings.js`): o molde dá a ordem dos átomos e os locantes (com letra nos átomos de fusão, 4a, guardados como 4,05 para que as listas de locantes se comparem como números; `citeLocant`/`readLocant`; o locante composto de uma ligação dupla, 1(6), guardado como 1,006: `ringSystemBondLocant`, `citeBondLocant`, em `lexicon.js`), e as numerações que a estrutura admite são os isomorfismos do sistema de anéis com o molde. O estado de hidrogenação, num fundido ou num heteromonociclo parcialmente hidrogenado, é dividido entre hidrogênio indicado, hidrogênio adicionado e prefixos hidro por uma regra única (`hydrogenationSplits`, em `heteromonocycles.js`), a partir do emparelhamento dos átomos capazes de ligação dupla (`ring-matching.js`). A comparação de grafos (`namedGraphsEquivalent`) trata como alternada uma ligação de anel que é dupla em algumas formas de Kekulé e simples em outras, para que a forma desenhada não importe também num sistema parcialmente hidrogenado (1H-indeno, tetralina).

Os estereodescritores vêm da molécula inteira: cada vista (`createMoleculeView`, em `perception.js`) guarda a fonte dos descritores, `tetra(átomo)` e `double(a, b)`, e uma vista de um fragmento (a unidade de um nome multiplicativo) recebe a fonte da molécula (`fragmentStereodescriptors`). Assim um prefixo, uma unidade ou um parente fundido cita o descritor do centro na molécula, e não o que o centro teria no fragmento.

O leitor de nomes (`parseIUPACName`) separa os estereodescritores e os prefixos de N e tenta, em ordem, um leitor por operação de nomenclatura (`NAME_READERS`: nomes retidos, substituição esquelética, N-acilamidas, anidridos, haletos de acila, von Baeyer, ésteres, heterociclos, substitutivos). Cada leitor devolve `undefined` quando o nome não tem a sua forma, `null` quando tem mas não descreve estrutura válida, ou a estrutura. A parte final de um nome substitutivo (radical, insaturação, sufixo) é lida pela gramática de `substitutive-grammar.js`, comentada no topo do arquivo; novos hidretos parentais entram como novos radicais com seus campos (`namedSaturation`, `finalVowel`, `positionsEquivalent`), sem novo código de leitura.

Cada sufixo pertence a uma classe de grupo característico (P-41) e tem uma forma de citação. Uma classe com carbono tem duas formas: a que inclui o carbono do fim da cadeia (`-oico`, `-al`, `-amida`, `-nitrila`) e a que acrescenta o próprio carbono ao parente (`-carboxílico`, `-carbaldeído`, `-carboxamida`, `-carbonitrila`). A forma ligada é usada por uma regra geral quando o grupo está ligado a um anel ou quando há mais grupos do que pontas de cadeia. Para um sufixo novo, acrescente uma entrada à tabela; as demais tabelas de sufixos derivam dela.

### Recusas e erros

Uma recusa (um nome que não descreve estrutura válida, ou uma estrutura que exige uma regra ainda não implementada) é sinalizada com `NomenclatureError` (`errors.js`) ou com `null`. Um `catch` da nomenclatura só trata recusas: começa por `rethrowUnlessRefusal(error)`, que lança de novo qualquer outra exceção. Assim, um defeito no código (um `TypeError`, por exemplo) aparece nos testes e no console, em vez de se passar por um nome não implementado.

### Desempenho

O nome é calculado no navegador enquanto a estrutura é desenhada, então o custo deve crescer de forma polinomial com o tamanho da estrutura. Três cuidados mantêm isso:

- Numa escolha entre candidatos (cadeia principal, numeração, cadeia de um substituinte), cada critério é calculado uma vez por candidato, e os critérios caros (como nomear os ramos) só para os candidatos ainda empatados nos anteriores.
- A descrição de um substituinte é guardada para a estrutura (`describeAlkyl`, por `adj` e `atoms`, que não mudam depois de construídos; o nome da amida de um acilamino, no rotulador de prefixos), porque o mesmo grupo é descrito muitas vezes durante as comparações.
- A vista da molécula (`createMoleculeView`, que inclui a percepção estereoquímica) é construída uma vez por nome e passada às operações de nomenclatura.

`tests/nomenclature-performance.test.mjs` nomeia estruturas que antes levavam de 1 s a 18 s e falha se alguma passar de 2 s.

### Retrato da nomenclatura

`tests/fixtures/nomenclature-snapshot.json` guarda o nome gerado para cerca de 2 000 estruturas e a releitura de cerca de 2 000 nomes. O teste `tests/nomenclature-snapshot.test.mjs` acusa qualquer diferença. Reorganizações do código não devem mudar nenhum nome. Quando uma mudança de comportamento for intencional, grave o novo retrato e confira as diferenças antes:

```sh
node scripts/nomenclature-snapshot.mjs            # compara com o retrato rápido
node scripts/nomenclature-snapshot.mjs --full     # compara com o retrato completo (~25 000 estruturas, alguns minutos)
node scripts/nomenclature-snapshot.mjs --update   # grava o comportamento atual (acrescente --full para o completo)
node scripts/nomenclature-snapshot.mjs --all      # lista todas as diferenças (sem --all, mostra só as 50 primeiras)
```

Estruturas e nomes extras do retrato ficam em `tests/fixtures/nomenclature-extra-structures.txt`, um por linha.

## Conferir a interface

Os cálculos rodam em workers, e o app depende de canvas e do DOM: isso não é coberto pelos testes do Node. `scripts/ui-check.mjs` abre o `index.html` num Chromium sem janela e exercita a busca (biblioteca, SMILES e nomes), o nome IUPAC, o 3D, o anáglifo, o potencial, a relaxação e as vibrações. Termina com erro se o console do navegador registrar algum erro. Precisa do Chromium ou do Chrome (ou do caminho do executável em `CHROME`).

```sh
node scripts/ui-check.mjs            # resultado de cada etapa
node scripts/ui-check.mjs --hashes   # e a impressão digital dos canvases
```

Numa reorganização que não deve mudar o desenho, rode `--hashes` antes e depois e compare.

## Estilo do código

Todo o código de `src/`, `tests/` e `scripts/` é formatado com Prettier e conferido com ESLint. Ficam de fora `src/index.template.html` (a página, cujos espaços o build preserva) e `tests/fixtures/` (dados gerados).

```sh
npm run format    # formata
npm run lint      # aponta problemas
```

Cada módulo começa com um comentário que diz o que ele faz.

## Preparar o computador

Instale Node.js 18 ou mais recente. Depois, na pasta do projeto, execute uma vez:

```sh
npm ci
```

Isso instala a ferramenta usada somente para empacotar o app. Os visitantes do site não precisam instalar nada.

## Fazer e conferir uma alteração

Depois de editar os arquivos de `src/`, gere primeiro a versão publicável e confira em seguida:

```sh
npm run build
npm test
```

Os testes verificam o grafo, o SMILES, a química, a fórmula, a nomenclatura, o layout 2D e a geometria 3D, além do hash do CSP, da versão exibida e de o `index.html` corresponder ao código de `src/`: se você esquecer o `npm run build`, o teste acusa. O `index.html` não é minificado, de propósito: fica legível, como cópia do app que pode ser consultada. O build atualiza `index.html` com o app e os quatro workers em linha, calcula o hash CSP e mostra o novo hash no terminal.

Inclua no commit tanto os arquivos-fonte alterados quanto o `index.html` gerado. Assim, o histórico mostra o código organizado e o site continua pronto para ser servido como um arquivo estático.

## Publicar no GitHub Pages

1. Faça o build e os testes como acima.
2. Envie para o GitHub os arquivos de código-fonte, `package.json`, `package-lock.json`, `DEVELOPMENT.md` e o `index.html` gerado.
3. No repositório, abra **Settings → Pages**. Em **Build and deployment**, escolha **Deploy from a branch**; selecione a branch usada pelo projeto e a pasta `/(root)`.
4. O arquivo `index.html` da raiz é a entrada do site. Depois de cada atualização enviada à branch escolhida, o GitHub Pages publica a nova versão.
